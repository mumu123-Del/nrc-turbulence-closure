import { SpectralGrid, invariants, modeTable, type ModeTable } from './spectral';

// Two-dimensional vorticity equation on the 2π-periodic square:
//   ∂ω/∂t + J(ψ, ω) + βv = ν∇²ω − μω + F + Π,   ∇²ψ = ω,
// truncated to |k| ≤ K. Linear terms are integrated exactly, the rest with RK4.

export interface FlowConfig {
  viscosity: number;
  drag: number;
  beta: number;
  /** Cellular forcing −A·k_f[cos(k_f x) + cos(k_f y)]. */
  forcing: { wavenumber: number; amplitude: number } | null;
}

/** Subgrid closure Π. Diagonal closures only need `prepare` and `damping`. */
export interface Closure {
  readonly id: string;
  /** Called once per step with the resolved vorticity and J(ψ, ω). */
  prepare?(w: Float64Array, jac: Float64Array, dt: number): void;
  /** Adds an explicit tendency at every Runge–Kutta stage. */
  addTendency?(w: Float64Array, out: Float64Array): void;
  /** Rate per mode, applied as an exact exponential after the step. */
  damping?(): Float64Array;
}

export interface SolverOptions {
  flow: FlowConfig;
  /** Sharp isotropic cutoff, K < n/2. */
  K: number;
  /** Transform grid size, a power of two. */
  n: number;
  dt?: number;
  closure?: Closure | null;
}

export class VorticitySolver {
  readonly flow: FlowConfig;
  readonly K: number;
  readonly grid: SpectralGrid;
  readonly table: ModeTable;
  readonly closure: Closure | null;
  readonly state: Float64Array;
  dt: number;
  time = 0;
  /** Largest velocity at the start of the latest step. */
  private speed = 0;

  // Above n/3 the quadratic term aliases. Evaluating the last two stages on a
  // grid shifted by half a cell gives both grids a total RK4 weight of 1/2, so
  // the singly aliased contributions cancel to leading order (Rogallo 1981).
  private readonly shift: Float64Array | null;
  private readonly shifted: Float64Array;
  private readonly jac: Float64Array;
  private readonly force: Float64Array;
  private full: Float64Array;
  private half: Float64Array;
  private readonly k1: Float64Array;
  private readonly k2: Float64Array;
  private readonly k3: Float64Array;
  private readonly k4: Float64Array;
  private readonly stage: Float64Array;

  constructor({ flow, K, n, dt = 0.01, closure = null }: SolverOptions) {
    this.flow = flow;
    this.K = K;
    this.dt = dt;
    this.closure = closure;
    this.grid = new SpectralGrid(n, K);
    this.table = this.grid.table;
    const size = 2 * this.table.count;
    this.state = new Float64Array(size);
    this.jac = new Float64Array(size);
    this.shifted = new Float64Array(size);
    this.shift = n > 3 * K ? null : halfCellShift(this.table, n);
    this.force = forcingField(flow, this.table);
    this.full = this.propagator(dt);
    this.half = this.propagator(dt / 2);
    this.k1 = new Float64Array(size);
    this.k2 = new Float64Array(size);
    this.k3 = new Float64Array(size);
    this.k4 = new Float64Array(size);
    this.stage = new Float64Array(size);
  }

  /** Loads a state from any truncation; missing modes are zero, extra modes are dropped. */
  setState(w: Float64Array) {
    this.state.fill(0);
    this.state.set(w.subarray(0, Math.min(w.length, this.state.length)));
  }

  setTimeStep(dt: number) {
    if (dt === this.dt) return;
    this.dt = dt;
    this.full = this.propagator(dt);
    this.half = this.propagator(dt / 2);
  }

  maxSpeed() {
    this.grid.velocity(this.state, this.table.count);
    const { re, im } = this.grid;
    let top = 0;
    for (let j = 0; j < re.length; j++) top = Math.max(top, re[j] * re[j] + im[j] * im[j]);
    return Math.sqrt(top);
  }

  /**
   * Advances exactly `span`, choosing the step so that |u|·K·dt ≤ cfl. If the
   * flow accelerates on the way and the product passes 2.5, close to the RK4
   * stability limit of 2.83, the rest of the span is planned again.
   */
  advance(span: number, cfl = 2) {
    let left = span;
    let taken = 0;
    while (left > 1e-12 * span) {
      const limit = cfl / Math.max(1e-9, this.maxSpeed() * this.K);
      const planned = Math.max(1, Math.ceil(left / limit));
      this.setTimeStep(left / planned);
      let done = 0;
      while (done < planned) {
        this.step();
        done++;
        if (this.speed * this.K * this.dt > 2.5) break;
      }
      taken += done;
      left = done === planned ? 0 : left - done * this.dt;
    }
    return taken;
  }

  /** J(ψ, ω) on the regular or the half-cell-shifted grid. Returns max |u|. */
  jacobian(w: Float64Array, out: Float64Array, useShift: boolean) {
    const { grid, table, shift, shifted } = this;
    if (!useShift || !shift) return grid.jacobian(w, table.count, out, table.count);
    for (let i = 0; i < w.length; i += 2) {
      shifted[i] = w[i] * shift[i] - w[i + 1] * shift[i + 1];
      shifted[i + 1] = w[i] * shift[i + 1] + w[i + 1] * shift[i];
    }
    const speed = grid.jacobian(shifted, table.count, out, table.count);
    for (let i = 0; i < w.length; i += 2) {
      const a = out[i];
      const b = out[i + 1];
      out[i] = a * shift[i] + b * shift[i + 1];
      out[i + 1] = b * shift[i] - a * shift[i + 1];
    }
    return speed;
  }

  private tendency(w: Float64Array, out: Float64Array, stage: number) {
    const { jac, force, closure } = this;
    const speed = this.jacobian(w, jac, stage >= 2);
    if (stage === 0) {
      this.speed = speed;
      closure?.prepare?.(w, jac, this.dt);
    }
    for (let i = 0; i < out.length; i++) out[i] = force[i] - jac[i];
    closure?.addTendency?.(w, out);
  }

  // Integrating-factor RK4.
  step() {
    const { state, stage, k1, k2, k3, k4, full, half, dt } = this;
    const size = state.length;
    this.tendency(state, k1, 0);
    for (let i = 0; i < size; i += 2) {
      const a = state[i] + 0.5 * dt * k1[i];
      const b = state[i + 1] + 0.5 * dt * k1[i + 1];
      stage[i] = half[i] * a - half[i + 1] * b;
      stage[i + 1] = half[i] * b + half[i + 1] * a;
    }
    this.tendency(stage, k2, 1);
    for (let i = 0; i < size; i += 2) {
      stage[i] = half[i] * state[i] - half[i + 1] * state[i + 1] + 0.5 * dt * k2[i];
      stage[i + 1] = half[i] * state[i + 1] + half[i + 1] * state[i] + 0.5 * dt * k2[i + 1];
    }
    this.tendency(stage, k3, 2);
    for (let i = 0; i < size; i += 2) {
      stage[i] = full[i] * state[i] - full[i + 1] * state[i + 1] + dt * (half[i] * k3[i] - half[i + 1] * k3[i + 1]);
      stage[i + 1] = full[i] * state[i + 1] + full[i + 1] * state[i] + dt * (half[i] * k3[i + 1] + half[i + 1] * k3[i]);
    }
    this.tendency(stage, k4, 3);
    const s = dt / 6;
    for (let i = 0; i < size; i += 2) {
      const ar = state[i] + s * k1[i];
      const ai = state[i + 1] + s * k1[i + 1];
      const br = 2 * s * (k2[i] + k3[i]);
      const bi = 2 * s * (k2[i + 1] + k3[i + 1]);
      state[i] = full[i] * ar - full[i + 1] * ai + half[i] * br - half[i + 1] * bi + s * k4[i];
      state[i + 1] = full[i] * ai + full[i + 1] * ar + half[i] * bi + half[i + 1] * br + s * k4[i + 1];
    }
    const rate = this.closure?.damping?.();
    if (rate) {
      for (let m = 0; m < rate.length; m++) {
        const decay = Math.exp(-rate[m] * dt);
        state[2 * m] *= decay;
        state[2 * m + 1] *= decay;
      }
    }
    this.time += dt;
  }

  isFinite() {
    return Number.isFinite(invariants(this.state, this.table).enstrophy);
  }

  private propagator(dt: number) {
    const { viscosity, drag, beta } = this.flow;
    const { kx, k2, count } = this.table;
    const factor = new Float64Array(2 * count);
    for (let m = 0; m < count; m++) {
      const decay = Math.exp(-(viscosity * k2[m] + drag) * dt);
      const phase = (beta * kx[m] * dt) / k2[m];
      factor[2 * m] = decay * Math.cos(phase);
      factor[2 * m + 1] = decay * Math.sin(phase);
    }
    return factor;
  }
}

function halfCellShift(table: ModeTable, n: number) {
  const shift = new Float64Array(2 * table.count);
  for (let m = 0; m < table.count; m++) {
    const angle = ((table.kx[m] + table.ky[m]) * Math.PI) / n;
    shift[2 * m] = Math.cos(angle);
    shift[2 * m + 1] = Math.sin(angle);
  }
  return shift;
}

export function forcingField(flow: FlowConfig, table: ModeTable): Float64Array {
  const force = new Float64Array(2 * table.count);
  if (!flow.forcing) return force;
  const { wavenumber, amplitude } = flow.forcing;
  if (wavenumber > table.K) throw new Error(`Forcing wavenumber ${wavenumber} is beyond the cutoff ${table.K}`);
  for (let m = 0; m < table.count; m++) {
    const kx = table.kx[m];
    const ky = table.ky[m];
    if ((kx === wavenumber && ky === 0) || (kx === 0 && ky === wavenumber)) {
      force[2 * m] = -0.5 * amplitude * wavenumber;
    }
  }
  return force;
}

export function seededRandom(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Random-phase vorticity with energy concentrated near `peak`, normalised to `energy`. */
export function randomVorticity(seed: number, K: number, peak: number, energy: number): Float64Array {
  const table = modeTable(K);
  const random = seededRandom(seed);
  const w = new Float64Array(2 * table.count);
  for (let m = 0; m < table.count; m++) {
    const k = Math.sqrt(table.k2[m]);
    const amplitude = Math.sqrt(k ** 7 * Math.exp(-2.5 * (k / peak) ** 2));
    const phase = 2 * Math.PI * random();
    w[2 * m] = amplitude * Math.cos(phase);
    w[2 * m + 1] = amplitude * Math.sin(phase);
  }
  const scale = Math.sqrt(energy / invariants(w, table).energy);
  for (let i = 0; i < w.length; i++) w[i] *= scale;
  return w;
}
