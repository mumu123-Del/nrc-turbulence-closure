import { NRC_DESIGN, type NrcDesign } from './closures';
import { FftNd } from './fftnd';
import { shellFit, slopeLaw } from './closures3';
import { localSpeed } from './speedlaw';

// Incompressible Navier–Stokes on the 2π-periodic d-torus, any d ≥ 2,
//   ∂u/∂t = −P ∂_j(u_i u_j) + ν∇²u − D u,   ∇·u = 0,
// truncated to |k| ≤ K and integrated like the 2-D and 3-D solvers (exact
// viscosity and closure, RK4 otherwise). Both signs of every wavenumber are
// stored, so Σ|û|² over the modes is exactly E = ½⟨|u|²⟩.

export interface ClosureNd {
  prepare(solver: SolverNd, dt: number): void;
  damping(): Float64Array;
}

export interface OptionsNd {
  d: number;
  n: number;
  K: number;
  viscosity: number;
  closure?: ClosureNd | null;
}

export class SolverNd {
  readonly d: number;
  readonly n: number;
  readonly K: number;
  readonly viscosity: number;
  readonly closure: ClosureNd | null;
  readonly count: number;
  /** Wavenumber components of the stored modes, k[a][m]. */
  readonly k: Float64Array[];
  readonly k2: Float64Array;
  /** Shell of each mode: ceil(|k|). */
  readonly shell: Int32Array;
  /** Per component, interleaved re/im of the stored modes. */
  readonly state: Float64Array[];
  time = 0;
  dt = 0.01;
  speed = 0;

  private readonly fft: FftNd;
  private readonly at: Int32Array;
  private readonly minus: Int32Array;
  /** Position in the mode list of −k. */
  private readonly partner: Int32Array;
  private readonly re: Float64Array;
  private readonly im: Float64Array;
  private readonly physical: Float64Array[];
  private readonly pairs: [number, number][];
  private readonly slopes: Float64Array[][];
  private readonly stage: Float64Array[];

  constructor({ d, n, K, viscosity, closure = null }: OptionsNd) {
    if (n <= 3 * K) throw new Error(`Grid ${n} aliases the quadratic term at K=${K}`);
    this.d = d;
    this.n = n;
    this.K = K;
    this.viscosity = viscosity;
    this.closure = closure;
    this.fft = new FftNd(n, d);
    const size = n ** d;
    const list: { index: number; k: number[]; k2: number }[] = [];
    const top = Math.floor(K);
    const walk = (axis: number, k2: number, index: number, k: number[]) => {
      if (axis === d) {
        if (k2 > 0 && k2 <= K * K) list.push({ index, k: [...k], k2 });
        return;
      }
      for (let v = -top; v <= top; v++) {
        if (k2 + v * v > K * K) continue;
        walk(axis + 1, k2 + v * v, index * n + ((v + n) % n), [...k, v]);
      }
    };
    walk(0, 0, 0, []);
    // Ties are broken by the wavenumber itself, never by the grid index, so that a smaller truncation
    // of any grid is a prefix of a larger one.
    list.sort((x, y) => {
      if (x.k2 !== y.k2) return x.k2 - y.k2;
      for (let a = 0; a < d; a++) if (x.k[a] !== y.k[a]) return x.k[a] - y.k[a];
      return 0;
    });
    this.count = list.length;
    this.at = Int32Array.from(list, (m) => m.index);
    this.k = Array.from({ length: d }, (_, a) => Float64Array.from(list, (m) => m.k[a]));
    this.k2 = Float64Array.from(list, (m) => m.k2);
    this.shell = Int32Array.from(list, (m) => Math.ceil(Math.sqrt(m.k2) - 1e-9));
    // Grid index of −k.
    this.minus = new Int32Array(this.count);
    for (let m = 0; m < this.count; m++) {
      let index = 0;
      for (let a = 0; a < d; a++) index = index * n + ((n - this.k[a][m]) % n + n) % n;
      this.minus[m] = index;
    }
    const position = new Map<number, number>();
    this.at.forEach((index, m) => position.set(index, m));
    this.partner = Int32Array.from(this.minus, (index) => position.get(index) ?? -1);
    this.re = new Float64Array(size);
    this.im = new Float64Array(size);
    this.physical = Array.from({ length: d }, () => new Float64Array(size));
    this.pairs = [];
    for (let i = 0; i < d; i++) for (let j = i; j < d; j++) this.pairs.push([i, j]);
    const make = () => Array.from({ length: d }, () => new Float64Array(2 * this.count));
    this.state = make();
    this.slopes = [make(), make(), make(), make()];
    this.stage = make();
  }

  /** Loads a real field given on the grid; keeps its solenoidal, truncated part. */
  loadPhysical(u: Float64Array[]) {
    const { d, count, at, re, im, fft } = this;
    const scale = 1 / re.length;
    for (let a = 0; a < d; a++) this.state[a].fill(0);
    for (let a = 0; a < d; a += 2) {
      const b = a + 1 < d ? a + 1 : -1;
      re.set(u[a]);
      if (b >= 0) im.set(u[b]);
      else im.fill(0);
      fft.forward(re, im);
      for (let m = 0; m < count; m++) {
        const zr = re[at[m]];
        const zi = im[at[m]];
        const cr = re[this.minus[m]];
        const ci = -im[this.minus[m]];
        this.state[a][2 * m] = 0.5 * (zr + cr) * scale;
        this.state[a][2 * m + 1] = 0.5 * (zi + ci) * scale;
        if (b >= 0) {
          this.state[b][2 * m] = 0.5 * (zi - ci) * scale;
          this.state[b][2 * m + 1] = -0.5 * (zr - cr) * scale;
        }
      }
    }
    this.project(this.state);
    this.speed = 0;
  }

  /** The velocity on the grid; valid until the next call that transforms. */
  velocity(u: Float64Array[] = this.state): Float64Array[] {
    this.toPhysical(u);
    return this.physical;
  }

  /** Loads the solenoidal part of a given spectrum; extra modes are dropped. */
  setState(u: Float64Array[]) {
    for (let a = 0; a < this.d; a++) {
      this.state[a].fill(0);
      this.state[a].set(u[a].subarray(0, Math.min(u[a].length, 2 * this.count)));
    }
    this.symmetrize(this.state);
    this.project(this.state);
    this.speed = 0;
  }

  /** û(k) := (û(k) + conj û(−k))/2, so that the field is real. */
  private symmetrize(u: Float64Array[]) {
    for (const component of u) {
      for (let m = 0; m < this.count; m++) {
        const p = this.partner[m];
        if (p < m) continue;
        const re = 0.5 * (component[2 * m] + component[2 * p]);
        const im = 0.5 * (component[2 * m + 1] - component[2 * p + 1]);
        component[2 * m] = re;
        component[2 * m + 1] = im;
        component[2 * p] = re;
        component[2 * p + 1] = -im;
      }
    }
  }

  project(u: Float64Array[]) {
    const { d, count, k, k2 } = this;
    for (let m = 0; m < count; m++) {
      for (let part = 0; part < 2; part++) {
        let dot = 0;
        for (let a = 0; a < d; a++) dot += k[a][m] * u[a][2 * m + part];
        dot /= k2[m];
        for (let a = 0; a < d; a++) u[a][2 * m + part] -= k[a][m] * dot;
      }
    }
  }

  energy(from = 0, to = this.count) {
    let sum = 0;
    for (let m = from; m < to; m++) for (let a = 0; a < this.d; a++) sum += this.state[a][2 * m] ** 2 + this.state[a][2 * m + 1] ** 2;
    return 0.5 * sum;
  }

  /** ½Σ|k|²|û|²: half the mean squared velocity gradient. */
  gradient() {
    let sum = 0;
    for (let m = 0; m < this.count; m++) for (let a = 0; a < this.d; a++) sum += this.k2[m] * (this.state[a][2 * m] ** 2 + this.state[a][2 * m + 1] ** 2);
    return 0.5 * sum;
  }

  /** Energy in each shell (j − 1, j]. */
  shellEnergy(): Float64Array {
    const out = new Float64Array(Math.ceil(this.K) + 1);
    for (let m = 0; m < this.count; m++) for (let a = 0; a < this.d; a++) out[this.shell[m]] += 0.5 * (this.state[a][2 * m] ** 2 + this.state[a][2 * m + 1] ** 2);
    return out;
  }

  /** Power of the explicit term, Σ û*·N̂; zero for any state, by ∇·u = 0 and the symmetry of u_i u_j. */
  nonlinearPower(u: Float64Array[] = this.state) {
    const out = this.slopes[0];
    this.tendency(u, out);
    let sum = 0;
    for (let m = 0; m < this.count; m++) for (let a = 0; a < this.d; a++) sum += u[a][2 * m] * out[a][2 * m] + u[a][2 * m + 1] * out[a][2 * m + 1];
    return sum;
  }

  /** Energy each stored mode gains from the nonlinear term per unit time. */
  transfer(): Float64Array {
    const out = this.slopes[0];
    this.tendency(this.state, out);
    const gain = new Float64Array(this.count);
    for (let a = 0; a < this.d; a++) for (let i = 0; i < 2 * this.count; i++) gain[i >> 1] += this.state[a][i] * out[a][i];
    return gain;
  }

  maxSpeed() {
    this.toPhysical(this.state);
    let top = 0;
    for (let j = 0; j < this.physical[0].length; j++) {
      let v = 0;
      for (let a = 0; a < this.d; a++) v += this.physical[a][j] ** 2;
      top = Math.max(top, v);
    }
    return Math.sqrt(top);
  }

  advance(span: number, cfl = 1.6, maxStep = Infinity) {
    if (this.speed === 0) this.speed = this.maxSpeed();
    let left = span;
    let steps = 0;
    while (left > 1e-12 * span) {
      const limit = Math.min(maxStep, cfl / Math.max(1e-9, this.speed * this.K));
      this.dt = left / Math.ceil(left / limit - 1e-9);
      this.step();
      left -= this.dt;
      steps++;
    }
    return steps;
  }

  step() {
    const { state, stage, slopes, dt, count, d, k2 } = this;
    const [k1, kk2, kk3, k4] = slopes;
    this.closure?.prepare(this, dt);
    this.tendency(state, k1);
    const rate = this.closure?.damping();
    const full = new Float64Array(count);
    const half = new Float64Array(count);
    for (let m = 0; m < count; m++) {
      const decay = this.viscosity * k2[m] + (rate ? rate[m] : 0);
      full[m] = Math.exp(-decay * dt);
      half[m] = Math.exp(-0.5 * decay * dt);
    }
    for (let a = 0; a < d; a++) for (let i = 0; i < 2 * count; i++) stage[a][i] = half[i >> 1] * (state[a][i] + 0.5 * dt * k1[a][i]);
    this.tendency(stage, kk2);
    for (let a = 0; a < d; a++) for (let i = 0; i < 2 * count; i++) stage[a][i] = half[i >> 1] * state[a][i] + 0.5 * dt * kk2[a][i];
    this.tendency(stage, kk3);
    for (let a = 0; a < d; a++) for (let i = 0; i < 2 * count; i++) stage[a][i] = full[i >> 1] * state[a][i] + dt * half[i >> 1] * kk3[a][i];
    this.tendency(stage, k4);
    const s = dt / 6;
    for (let a = 0; a < d; a++) {
      for (let i = 0; i < 2 * count; i++) {
        const m = i >> 1;
        state[a][i] = full[m] * (state[a][i] + s * k1[a][i]) + 2 * s * half[m] * (kk2[a][i] + kk3[a][i]) + s * k4[a][i];
      }
    }
    this.time += dt;
  }

  isFinite() {
    return Number.isFinite(this.energy());
  }

  /** u on the grid, two real components per transform. */
  /** Inverse FFT of an arbitrary spectral state, in the solver's grid layout. */
  toPhysical(u: Float64Array[]) {
    const { d, count, at, re, im, fft, physical } = this;
    for (let a = 0; a < d; a += 2) {
      const b = a + 1 < d ? a + 1 : -1;
      re.fill(0);
      im.fill(0);
      for (let m = 0; m < count; m++) {
        const ar = u[a][2 * m];
        const ai = u[a][2 * m + 1];
        const br = b >= 0 ? u[b][2 * m] : 0;
        const bi = b >= 0 ? u[b][2 * m + 1] : 0;
        re[at[m]] = ar - bi;
        im[at[m]] = ai + br;
      }
      fft.inverse(re, im);
      physical[a].set(re);
      if (b >= 0) physical[b].set(im);
    }
  }

  /** −P ∂_j(u_i u_j), truncated. */
  /** Nonlinear, projected, truncated tendency of an arbitrary spectral state. */
  tendency(u: Float64Array[], out: Float64Array[]) {
    const { d, count, at, minus, re, im, fft, physical, pairs, k } = this;
    this.toPhysical(u);
    for (let a = 0; a < d; a++) out[a].fill(0);
    const scale = 1 / this.re.length;
    for (let p = 0; p < pairs.length; p += 2) {
      const [i, j] = pairs[p];
      const second = pairs[p + 1];
      for (let g = 0; g < re.length; g++) {
        re[g] = physical[i][g] * physical[j][g];
        im[g] = second ? physical[second[0]][g] * physical[second[1]][g] : 0;
      }
      fft.forward(re, im);
      for (let m = 0; m < count; m++) {
        const zr = re[at[m]];
        const zi = im[at[m]];
        const cr = re[minus[m]];
        const ci = -im[minus[m]];
        // P̂₁ = (Z + Z̃)/2, P̂₂ = (Z − Z̃)/(2i), with Z̃(k) = conj Z(−k)
        const p1r = 0.5 * (zr + cr) * scale;
        const p1i = 0.5 * (zi + ci) * scale;
        const p2r = 0.5 * (zi - ci) * scale;
        const p2i = -0.5 * (zr - cr) * scale;
        // N̂_i −= i k_j P̂_ij, and the same for (j, i) when i ≠ j
        const add = (x: number, y: number, pr: number, pi: number) => {
          for (const [row, col] of x === y ? [[x, y]] : [[x, y], [y, x]]) {
            out[row][2 * m] += k[col][m] * pi;
            out[row][2 * m + 1] -= k[col][m] * pr;
          }
        };
        add(i, j, p1r, p1i);
        if (second) add(second[0], second[1], p2r, p2i);
      }
    }
    this.project(out);
  }
}

/** Artificial viscosity of fixed order, D(k) = rate·(k/K)^2α. */
export class FixedClosureNd implements ClosureNd {
  private readonly rate: Float64Array;
  constructor(solverK: number, k2: Float64Array, order: number, rate: number) {
    this.rate = k2.map((v) => rate * (v / (solverK * solverK)) ** order);
  }
  prepare() {}
  damping() {
    return this.rate;
  }
}

/**
 * The closure of speedlaw.ts in any dimension: s = κ·√(K³E(K)) from the shell
 * energies, an absorbing layer of strength r0 = (p − γ/2)·s·ln(1/R).
 */
export class LocalClosureNd implements ClosureNd {
  speed = 0;
  slope = 0;
  private readonly design: NrcDesign;
  private readonly rate: Float64Array;
  private readonly profile: Float64Array;
  private readonly first: number;
  private readonly last: number;
  private shells: Float64Array | null = null;

  constructor(K: number, k2: Float64Array, design: Partial<NrcDesign> = {}) {
    this.design = { ...NRC_DESIGN, ...design };
    this.first = Math.max(1, Math.round(this.design.window[0] * K));
    this.last = Math.max(this.first + 2, Math.round(this.design.window[1] * K));
    this.profile = k2.map((v) => (v / (K * K)) ** this.design.order);
    this.rate = new Float64Array(k2.length);
  }

  prepare(solver: SolverNd, dt: number) {
    const { design, first, last } = this;
    const fresh = solver.shellEnergy();
    const rms = Math.sqrt(2 * solver.gradient());
    if (!(rms > 0)) return;
    const a = this.shells ? 1 - Math.exp((-dt * rms) / design.memory) : 1;
    this.shells = this.shells ? this.shells.map((v, i) => v + a * (fresh[i] - v)) : fresh;
    const centres: number[] = [];
    const content: number[] = [];
    for (let j = first; j <= last; j++) {
      centres.push(j - 0.5);
      content.push(this.shells[j]);
    }
    const estimate = localSpeed(centres, content, solver.K, design.kappa);
    if (!estimate) return;
    this.speed = estimate.speed;
    this.slope = estimate.slope;
    const r0 = (design.order - estimate.exponent / 2) * estimate.speed * design.attenuation;
    for (let m = 0; m < this.rate.length; m++) this.rate[m] = r0 * this.profile[m];
  }

  damping() {
    return this.rate;
  }
}

/**
 * SlopeClosure3 of closures3.ts in any dimension, with the constants fitted in three. `gain` multiplies
 * κ ∝ C^(−3/2): the Kolmogorov constants 1.72 in 3-D and 1.31 in 4-D (Gotoh et al. 2007) give 1.5.
 */
export class SlopeClosureNd implements ClosureNd {
  slope = 0;
  private readonly rate: Float64Array;

  constructor(private readonly K: number, private readonly k2: Float64Array, private readonly gain = 1) {
    this.rate = new Float64Array(k2.length);
  }

  prepare(solver: SolverNd) {
    const { K, k2, rate } = this;
    const shells = solver.shellEnergy();
    const { slope, level } = shellFit(shells, K);
    this.slope = slope;
    const { kappa, q } = slopeLaw(slope);
    let drained = 0;
    for (let m = 0; m < rate.length; m++) {
      rate[m] = k2[m] * (k2[m] / (K * K)) ** (q / 2);
      for (let a = 0; a < solver.d; a++) drained += rate[m] * (solver.state[a][2 * m] ** 2 + solver.state[a][2 * m + 1] ** 2);
    }
    const strength = drained > 0 ? (this.gain * kappa * K ** 2.5 * level ** 1.5) / drained : 0;
    for (let m = 0; m < rate.length; m++) rate[m] *= strength;
  }

  damping() {
    return this.rate;
  }
}
