import { SolverNd } from './solverNd';
import { modeBases, type HouseholderBasis } from './basis';

// Navier–Stokes in reduced solenoidal coordinates, any dimension d ≥ 2.
//
// A mode is stored as d−1 coefficients in the orthonormal basis of k⊥, rather than d
// Cartesian components. The nonlinear term is evaluated by SolverNd on the reconstructed
// field and projected back into the basis. Because the basis is orthonormal, inner products,
// energy and the energy budget are unchanged by the transformation. The basis is built by
// Householder reflections, so no Gram–Schmidt orthogonalisation is needed.

export interface BasisOptions {
  d: number;
  n: number;
  K: number;
  viscosity: number;
}

export class BasisSolverNd {
  readonly engine: SolverNd;
  readonly d: number;
  readonly n: number;
  readonly K: number;
  readonly viscosity: number;
  readonly count: number;
  readonly bases: HouseholderBasis[];
  readonly map: Int32Array[];
  /** Reduced state, one array per reduced coordinate, interleaved real/imaginary parts. */
  coeff: Float64Array[];
  time = 0;
  steps = 0;
  dt = 0.01;
  speed = 0;

  private readonly full: Float64Array[];
  private readonly slopes: Float64Array[][];
  private readonly stage: Float64Array[];
  private readonly rate: Float64Array;
  private readonly fullOut: Float64Array[];
  private readonly reducedOut: Float64Array[];
  private readonly scratchVector: Float64Array;
  private readonly scratchReflect: Float64Array;
  private readonly scratchExpanded: Float64Array;

  constructor({ d, n, K, viscosity }: BasisOptions) {
    this.d = d;
    this.n = n;
    this.K = K;
    this.viscosity = viscosity;
    this.engine = new SolverNd({ d, n, K, viscosity });
    this.count = this.engine.count;
    const built = modeBases(this.engine);
    this.bases = built.bases;
    this.map = built.map;
    this.coeff = Array.from({ length: d - 1 }, () => new Float64Array(2 * this.count));
    this.full = Array.from({ length: d }, () => new Float64Array(2 * this.count));
    this.slopes = Array.from({ length: 4 }, () => Array.from({ length: d - 1 }, () => new Float64Array(2 * this.count)));
    this.stage = Array.from({ length: d - 1 }, () => new Float64Array(2 * this.count));
    this.rate = this.engine.k2.map((k2) => viscosity * k2);
    this.fullOut = Array.from({ length: d }, () => new Float64Array(2 * this.count));
    this.reducedOut = Array.from({ length: d - 1 }, () => new Float64Array(2 * this.count));
    this.scratchVector = new Float64Array(d);
    this.scratchReflect = new Float64Array(d);
    this.scratchExpanded = new Float64Array(d);
  }

  /** Reconstruct Cartesian spectral components from the reduced state. */
  fullState(coeff: Float64Array[] = this.coeff) {
    for (let a = 0; a < this.d; a++) this.full[a].fill(0);
    for (let m = 0; m < this.count; m++) {
      const basis = this.bases[m];
      const { d, matrix } = basis;
      for (let part = 0; part < 2; part++) {
        const expanded = this.scratchExpanded;
        expanded.fill(0);
        for (let r = 0; r < d - 1; r++) expanded[this.map[m][r]] = coeff[r][2 * m + part];
        for (let a = 0; a < d; a++) {
          let sum = 0;
          for (let b = 0; b < d; b++) sum += matrix[a * d + b] * expanded[b];
          this.full[a][2 * m + part] = sum;
        }
      }
    }
    return this.full;
  }

  /** Cartesian components of an arbitrary solenoidal field, in reduced coordinates. */
  reducedState(full: Float64Array[]) {
    const coeff = Array.from({ length: this.d - 1 }, () => new Float64Array(2 * this.count));
    this.reducedInto(full, coeff);
    return coeff;
  }

  /** Writes Cartesian components into preallocated reduced coordinates. */
  private reducedInto(full: Float64Array[], coeff: Float64Array[]) {
    for (let m = 0; m < this.count; m++) {
      const basis = this.bases[m];
      for (let part = 0; part < 2; part++) {
        for (let a = 0; a < this.d; a++) this.scratchVector[a] = full[a][2 * m + part];
        basis.coordinatesInto(this.scratchVector, this.scratchExpanded, this.scratchReflect);
        for (let r = 0; r < this.d - 1; r++) coeff[r][2 * m + part] = this.scratchExpanded[r];
      }
    }
  }

  /** Loads a physical field, keeping only its truncated solenoidal part. */
  loadPhysical(u: Float64Array[]) {
    this.engine.loadPhysical(u);
    this.coeff = this.reducedState(this.engine.state);
    this.speed = 0;
  }

  /** Loads an arbitrary spectral state by first projecting it with SolverNd. */
  setState(u: Float64Array[]) {
    this.engine.setState(u);
    this.coeff = this.reducedState(this.engine.state);
    this.speed = 0;
  }

  private tendency(coeff: Float64Array[], out: Float64Array[]) {
    const full = this.fullState(coeff);
    this.engine.tendency(full, this.fullOut);
    this.reducedInto(this.fullOut, this.reducedOut);
    for (let r = 0; r < this.d - 1; r++) out[r].set(this.reducedOut[r]);
  }

  energy() {
    let sum = 0;
    for (const component of this.coeff) for (let i = 0; i < component.length; i++) sum += component[i] ** 2;
    return 0.5 * sum;
  }

  gradient() {
    let sum = 0;
    for (let m = 0; m < this.count; m++) for (const component of this.coeff) sum += this.engine.k2[m] * (component[2 * m] ** 2 + component[2 * m + 1] ** 2);
    return 0.5 * sum;
  }

  shellEnergy() {
    const out = new Float64Array(Math.ceil(this.K) + 1);
    for (let m = 0; m < this.count; m++) for (const component of this.coeff) out[this.engine.shell[m]] += 0.5 * (component[2 * m] ** 2 + component[2 * m + 1] ** 2);
    return out;
  }

  /** Power of the explicit term; zero for a solenoidal field, as in SolverNd. */
  nonlinearPower() {
    const out = this.slopes[0];
    this.tendency(this.coeff, out);
    let sum = 0;
    for (let r = 0; r < this.d - 1; r++) for (let i = 0; i < out[r].length; i++) sum += this.coeff[r][i] * out[r][i];
    return sum;
  }

  /** Energy gained by each mode from the nonlinear term. */
  transfer() {
    const out = this.slopes[0];
    this.tendency(this.coeff, out);
    const gain = new Float64Array(this.count);
    for (let r = 0; r < this.d - 1; r++) for (let i = 0; i < out[r].length; i++) gain[i >> 1] += this.coeff[r][i] * out[r][i];
    return gain;
  }

  velocity() {
    return this.engine.velocity(this.fullState());
  }

  maxSpeed() {
    const physical = this.velocity();
    let top = 0;
    for (let j = 0; j < physical[0].length; j++) {
      let speed = 0;
      for (let a = 0; a < this.d; a++) speed += physical[a][j] ** 2;
      top = Math.max(top, speed);
    }
    return Math.sqrt(top);
  }

  advance(span: number, cfl = 1.6, maxStep = Infinity) {
    if (this.speed === 0) this.speed = this.maxSpeed();
    let left = span;
    let steps = 0;
    while (left > 1e-12 * span) {
      this.dt = left / Math.ceil(left / Math.min(maxStep, cfl / Math.max(1e-9, this.speed * this.K)) - 1e-9);
      this.step();
      left -= this.dt;
      steps++;
    }
    return steps;
  }

  step() {
    const { coeff, stage, slopes, dt, count, d } = this;
    const [k1, k2, k3, k4] = slopes;
    this.tendency(coeff, k1);
    const full = new Float64Array(count);
    const half = new Float64Array(count);
    for (let m = 0; m < count; m++) {
      full[m] = Math.exp(-this.rate[m] * dt);
      half[m] = Math.exp(-0.5 * this.rate[m] * dt);
    }
    for (let r = 0; r < d - 1; r++) for (let i = 0; i < 2 * count; i++) stage[r][i] = half[i >> 1] * (coeff[r][i] + 0.5 * dt * k1[r][i]);
    this.tendency(stage, k2);
    for (let r = 0; r < d - 1; r++) for (let i = 0; i < 2 * count; i++) stage[r][i] = half[i >> 1] * coeff[r][i] + 0.5 * dt * k2[r][i];
    this.tendency(stage, k3);
    for (let r = 0; r < d - 1; r++) for (let i = 0; i < 2 * count; i++) stage[r][i] = full[i >> 1] * coeff[r][i] + dt * half[i >> 1] * k3[r][i];
    this.tendency(stage, k4);
    const s = dt / 6;
    for (let r = 0; r < d - 1; r++) for (let i = 0; i < 2 * count; i++) {
      const m = i >> 1;
      coeff[r][i] = full[m] * (coeff[r][i] + s * k1[r][i]) + 2 * s * half[m] * (k2[r][i] + k3[r][i]) + s * k4[r][i];
    }
    this.time += dt;
    this.steps++;
  }

  isFinite() {
    return Number.isFinite(this.energy());
  }
}
