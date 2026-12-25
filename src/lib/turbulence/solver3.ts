import { NRC_DESIGN, type NrcDesign } from './closures';
import { seededRandom } from './solver';
import { Grid3, prefix3, type Modes3 } from './spectral3';
import { localSpeed } from './speedlaw';

// Incompressible Navier–Stokes on the 2π-periodic cube, in rotational form,
//   ∂u/∂t = u × ω − ∇P + ν∇²u − (χ/η)u + F x̂ − D u,   ∇·u = 0,
// truncated to |k| ≤ K. Walls and terrain are the solid region χ = 1, imposed by
// volume penalisation. D is the subgrid closure, diagonal in Fourier space.
// Viscosity and closure are integrated exactly, everything else with RK4.

export type Vec3 = [Float64Array, Float64Array, Float64Array];
export const vec3 = (size: number): Vec3 => [new Float64Array(size), new Float64Array(size), new Float64Array(size)];

export interface Flow3 {
  viscosity: number;
  /** Uniform body force along x. */
  force?: number;
}

export interface Obstacle3 {
  /** Solid fraction at every grid point. */
  mask: Float64Array;
  /** Penalisation time; RK4 needs dt ≤ 2.78·eta. */
  eta: number;
}

export interface Closure3 {
  readonly id: string;
  /** Called once per step, after `solver.transfer` has been refreshed. */
  prepare(solver: Solver3, dt: number): void;
  /** Damping rate per mode. */
  damping(): Float64Array;
  /** Adds a tendency that is not diagonal in Fourier space, at every Runge–Kutta stage. */
  addTendency?(u: Vec3, out: Vec3): void;
  /** Energy per unit time removed by `addTendency` at the start of the latest step. */
  explicitDrain?: number;
}

export interface Options3 {
  n: number;
  K: number;
  flow: Flow3;
  obstacle?: Obstacle3 | null;
  closure?: Closure3 | null;
  dt?: number;
}

/** The box mean is its own conjugate, every other stored mode stands for two. */
const weight = (m: number) => (m === 0 ? 0.5 : 1);

export class Solver3 {
  readonly n: number;
  readonly K: number;
  readonly flow: Flow3;
  readonly obstacle: Obstacle3 | null;
  readonly closure: Closure3 | null;
  readonly grid: Grid3;
  readonly modes: Modes3;
  readonly count: number;
  readonly state: Vec3;
  /** Energy each mode gains from the nonlinear term per unit time, at the start of the latest step. */
  readonly transfer: Float64Array;
  /** Power budget at the start of the latest step: dE/dt of the explicit terms and its parts. */
  readonly power = { tendency: 0, nonlinear: 0, penalty: 0, forcing: 0 };
  dt: number;
  time = 0;
  /** Largest velocity at the start of the latest step. */
  speed = 0;

  private readonly physical: Float64Array[];
  private readonly vorticity: Vec3;
  private readonly slopes: [Vec3, Vec3, Vec3, Vec3];
  private readonly stage: Vec3;
  private readonly full: Float64Array;
  private readonly half: Float64Array;

  constructor({ n, K, flow, obstacle = null, closure = null, dt = 0.01 }: Options3) {
    if (n <= 3 * K) throw new Error(`Grid ${n} aliases the quadratic term at K=${K}`);
    this.n = n;
    this.K = K;
    this.flow = flow;
    this.obstacle = obstacle;
    this.closure = closure;
    this.dt = dt;
    this.grid = new Grid3(n, K);
    this.modes = this.grid.modes;
    this.count = this.modes.count;
    const size = 2 * this.count;
    this.state = vec3(size);
    this.transfer = new Float64Array(this.count);
    this.physical = Array.from({ length: 6 }, () => new Float64Array(n * n * n));
    this.vorticity = vec3(size);
    this.slopes = [vec3(size), vec3(size), vec3(size), vec3(size)];
    this.stage = vec3(size);
    this.full = new Float64Array(this.count);
    this.half = new Float64Array(this.count);
  }

  /** Loads a state from any truncation; missing modes are zero, extra modes are dropped. */
  setState(u: Vec3) {
    this.state.forEach((own, c) => {
      own.fill(0);
      own.set(u[c].subarray(0, Math.min(u[c].length, own.length)));
    });
    this.speed = 0;
  }

  /** Velocity on the grid, in buffers that stay valid until the next step. */
  physicalVelocity(): Vec3 {
    const { grid, state, count, physical: p } = this;
    grid.synthesize(state[0], state[1], count);
    p[0].set(grid.re);
    p[1].set(grid.im);
    grid.synthesize(state[2], null, count);
    p[2].set(grid.re);
    return [p[0], p[1], p[2]];
  }

  /** Replaces the state by the solenoidal, truncated part of a field given on the grid. */
  loadPhysical(u: Vec3) {
    const { grid, state, count } = this;
    grid.re.set(u[0]);
    grid.im.set(u[1]);
    grid.analyze(state[0], state[1], count);
    grid.re.set(u[2]);
    grid.im.fill(0);
    grid.analyze(state[2], null, count);
    this.project(state);
    this.speed = 0;
  }

  maxSpeed() {
    const [a, b, c] = this.physicalVelocity();
    let top = 0;
    for (let j = 0; j < a.length; j++) top = Math.max(top, a[j] * a[j] + b[j] * b[j] + c[j] * c[j]);
    return Math.sqrt(top);
  }

  /** Removes the component along k. */
  project(u: Vec3) {
    const { kx, ky, kz, k2 } = this.modes;
    for (let m = 1; m < this.count; m++) {
      for (let part = 0; part < 2; part++) {
        const i = 2 * m + part;
        const d = (kx[m] * u[0][i] + ky[m] * u[1][i] + kz[m] * u[2][i]) / k2[m];
        u[0][i] -= kx[m] * d;
        u[1][i] -= ky[m] * d;
        u[2][i] -= kz[m] * d;
      }
    }
  }

  /** Refreshes `power`, `transfer` and `speed` for the current state without stepping. */
  measure() {
    this.tendency(this.state, this.slopes[0], true);
  }

  /** Advances exactly `span` with |u|·K·dt ≤ cfl and dt ≤ maxStep. */
  advance(span: number, cfl = 2, maxStep = Infinity) {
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

  // Integrating-factor RK4.
  step() {
    const { state, stage, slopes, full, half, dt, count } = this;
    const [k1, k2, k3, k4] = slopes;
    this.tendency(state, k1, true);
    this.closure?.prepare(this, dt);
    this.closure?.addTendency?.(state, k1);
    const rate = this.closure?.damping();
    const k = this.modes.k2;
    for (let m = 0; m < count; m++) {
      const decay = this.flow.viscosity * k[m] + (rate ? rate[m] : 0);
      full[m] = Math.exp(-decay * dt);
      half[m] = Math.exp(-0.5 * decay * dt);
    }
    for (let c = 0; c < 3; c++) {
      for (let i = 0; i < 2 * count; i++) stage[c][i] = half[i >> 1] * (state[c][i] + 0.5 * dt * k1[c][i]);
    }
    this.tendency(stage, k2, false);
    this.closure?.addTendency?.(stage, k2);
    for (let c = 0; c < 3; c++) {
      for (let i = 0; i < 2 * count; i++) stage[c][i] = half[i >> 1] * state[c][i] + 0.5 * dt * k2[c][i];
    }
    this.tendency(stage, k3, false);
    this.closure?.addTendency?.(stage, k3);
    for (let c = 0; c < 3; c++) {
      for (let i = 0; i < 2 * count; i++) stage[c][i] = full[i >> 1] * state[c][i] + dt * half[i >> 1] * k3[c][i];
    }
    this.tendency(stage, k4, false);
    this.closure?.addTendency?.(stage, k4);
    const s = dt / 6;
    for (let c = 0; c < 3; c++) {
      for (let i = 0; i < 2 * count; i++) {
        const m = i >> 1;
        state[c][i] = full[m] * (state[c][i] + s * k1[c][i]) + 2 * s * half[m] * (k2[c][i] + k3[c][i]) + s * k4[c][i];
      }
    }
    this.time += dt;
  }

  isFinite() {
    return Number.isFinite(moments3(this.state, this.modes).energy);
  }

  /** Explicit terms: u × ω, penalisation and forcing, projected and truncated. */
  private tendency(u: Vec3, out: Vec3, first: boolean) {
    const { grid, modes, count, vorticity: w, physical: p } = this;
    const { kx, ky, kz } = modes;
    const [ux, uy, uz] = u;
    for (let m = 0; m < count; m++) {
      const a = 2 * m;
      const b = a + 1;
      // ω̂ = ik × û
      w[0][a] = -(ky[m] * uz[b] - kz[m] * uy[b]);
      w[0][b] = ky[m] * uz[a] - kz[m] * uy[a];
      w[1][a] = -(kz[m] * ux[b] - kx[m] * uz[b]);
      w[1][b] = kz[m] * ux[a] - kx[m] * uz[a];
      w[2][a] = -(kx[m] * uy[b] - ky[m] * ux[b]);
      w[2][b] = kx[m] * uy[a] - ky[m] * ux[a];
    }
    grid.synthesize(ux, uy, count);
    p[0].set(grid.re);
    p[1].set(grid.im);
    grid.synthesize(uz, w[0], count);
    p[2].set(grid.re);
    p[3].set(grid.im);
    grid.synthesize(w[1], w[2], count);
    p[4].set(grid.re);
    p[5].set(grid.im);
    const size = p[0].length;
    let top = 0;
    for (let j = 0; j < size; j++) {
      const a = p[0][j];
      const b = p[1][j];
      const c = p[2][j];
      const ox = p[3][j];
      const oy = p[4][j];
      const oz = p[5][j];
      p[3][j] = b * oz - c * oy;
      p[4][j] = c * ox - a * oz;
      p[5][j] = a * oy - b * ox;
      const speed = a * a + b * b + c * c;
      if (speed > top) top = speed;
    }
    if (first) {
      // The nonlinear term alone, for the spectral transfer the closures measure.
      this.speed = Math.sqrt(top);
      this.analyze(out);
      let total = 0;
      for (let m = 0; m < count; m++) {
        let gain = 0;
        for (let c = 0; c < 3; c++) gain += u[c][2 * m] * out[c][2 * m] + u[c][2 * m + 1] * out[c][2 * m + 1];
        this.transfer[m] = 2 * weight(m) * gain;
        total += this.transfer[m];
      }
      this.power.nonlinear = total;
    }
    const force = this.flow.force ?? 0;
    const mask = this.obstacle?.mask;
    const inverse = this.obstacle ? 1 / this.obstacle.eta : 0;
    let penalty = 0;
    let forcing = 0;
    if (mask || force !== 0) {
      for (let j = 0; j < size; j++) {
        const chi = mask ? mask[j] * inverse : 0;
        const a = p[0][j];
        const b = p[1][j];
        const c = p[2][j];
        penalty += chi * (a * a + b * b + c * c);
        forcing += force * a;
        p[3][j] += force - chi * a;
        p[4][j] -= chi * b;
        p[5][j] -= chi * c;
      }
    }
    this.analyze(out);
    this.project(out);
    if (first) {
      let total = 0;
      for (let m = 0; m < count; m++) {
        let gain = 0;
        for (let c = 0; c < 3; c++) gain += u[c][2 * m] * out[c][2 * m] + u[c][2 * m + 1] * out[c][2 * m + 1];
        total += 2 * weight(m) * gain;
      }
      this.power.tendency = total;
      this.power.penalty = penalty / size;
      this.power.forcing = forcing / size;
    }
  }

  private analyze(out: Vec3) {
    const { grid, count, physical: p } = this;
    grid.re.set(p[3]);
    grid.im.set(p[4]);
    grid.analyze(out[0], out[1], count);
    grid.re.set(p[5]);
    grid.im.fill(0);
    grid.analyze(out[2], null, count);
  }
}

/** Energy ½⟨|u|²⟩ and enstrophy ½⟨|ω|²⟩ of the modes [from, count). */
export function moments3(u: Vec3, modes: Modes3, count = modes.count, from = 0) {
  let energy = 0;
  let enstrophy = 0;
  for (let m = from; m < count; m++) {
    let p = 0;
    for (let c = 0; c < 3; c++) p += u[c][2 * m] * u[c][2 * m] + u[c][2 * m + 1] * u[c][2 * m + 1];
    p *= weight(m);
    energy += p;
    enstrophy += p * modes.k2[m];
  }
  return { energy, enstrophy };
}

/** Energy removed per unit time by a damping rate. */
export function drain3(u: Vec3, rate: Float64Array | null | undefined, count: number) {
  if (!rate) return 0;
  let total = 0;
  for (let m = 0; m < count; m++) {
    let p = 0;
    for (let c = 0; c < 3; c++) p += u[c][2 * m] * u[c][2 * m] + u[c][2 * m + 1] * u[c][2 * m + 1];
    total += 2 * weight(m) * rate[m] * p;
  }
  return total;
}

/** Shell-summed kinetic energy, index = round(|k|). */
export function spectrum3(u: Vec3, modes: Modes3, count = modes.count) {
  const spectrum = new Float64Array(Math.floor(modes.K) + 2);
  for (let m = 0; m < count; m++) {
    let p = 0;
    for (let c = 0; c < 3; c++) p += u[c][2 * m] * u[c][2 * m] + u[c][2 * m + 1] * u[c][2 * m + 1];
    spectrum[Math.round(Math.sqrt(modes.k2[m]))] += weight(m) * p;
  }
  return spectrum;
}

/** Artificial viscosity of fixed order: D(k) = rate·(k/K)^2α. α = 1 is a Laplacian. */
export class FixedClosure3 implements Closure3 {
  readonly id: string;
  private readonly rate: Float64Array;

  constructor(modes: Modes3, order: number, rate: number) {
    this.id = `fixed:${order}:${rate}`;
    this.rate = modes.k2.map((k2) => rate * (k2 / (modes.K * modes.K)) ** order);
  }

  prepare() {}

  damping() {
    return this.rate;
  }
}

/**
 * The non-reflecting cascade closure carried to three dimensions with its 2-D
 * design constants. Energy now cascades, and its speed through ln k grows as
 * k^(2/3), so a layer r0·(k/K)^2p transmits exp(−r0 / ((p − 1/3)·s(K))) and
 * r0 = (p − 1/3)·s(K)·ln(1/R). Nothing is returned to the large scales.
 */
export class CascadeClosure3 implements Closure3 {
  readonly id = 'adaptive';
  /** Cascade speed at the cutoff, an inverse time. */
  speed = 0;
  readonly steps = { measured: 0, floor: 0, ceiling: 0 };
  /** Both estimates of the speed at the cutoff, whichever one is in use, and the spectral slope. */
  readonly estimates = { flux: 0, local: 0, slope: 0 };
  private exponent = 2 / 3;
  private readonly shells: Float64Array;
  private readonly design: NrcDesign;
  private readonly profile: Float64Array;
  private readonly rate: Float64Array;
  private readonly shellEnd: number[];
  private readonly first: number;
  private readonly last: number;
  private flux = NaN;
  private density = NaN;

  /**
   * With `observe` the closure only measures: it never damps. `returnEnergy` is off by default in
   * three dimensions, so that every earlier result is unchanged; switch it on to match the 2-D closure.
   */
  constructor(modes: Modes3, design: Partial<NrcDesign> = {}, private readonly observe = false) {
    this.design = { ...NRC_DESIGN, returnEnergy: false, ...design };
    const K = modes.K;
    this.first = Math.max(1, Math.round(this.design.window[0] * K));
    this.last = Math.max(this.first + 1, Math.round(this.design.window[1] * K));
    this.shellEnd = Array.from({ length: this.last + 1 }, (_, k) => prefix3(modes, k));
    this.profile = modes.k2.map((k2) => (k2 / (K * K)) ** this.design.order);
    this.rate = new Float64Array(modes.count);
    this.shells = new Float64Array(this.last + 1).fill(NaN);
  }

  prepare(solver: Solver3, dt: number) {
    const { design, shellEnd, first, last } = this;
    const { state, modes, transfer } = solver;
    const K = modes.K;
    let gained = 0;
    let flux = 0;
    let density = 0;
    let m = 0;
    const energies = new Float64Array(last + 1);
    for (let k = 1; k <= last; k++) {
      const from = m;
      for (; m < shellEnd[k]; m++) gained += transfer[m];
      if (k < first) continue;
      // Energy per unit ln k, scaled so that flux / density is the speed at the cutoff.
      energies[k] = moments3(state, modes, m, from).energy;
      flux -= gained;
      density += (k - 0.5) * energies[k] * (k / K) ** (2 / 3);
    }
    const rms = Math.sqrt(2 * moments3(state, modes).enstrophy);
    if (!(rms > 0)) {
      this.rate.fill(0);
      return;
    }
    if (Number.isNaN(this.flux)) {
      this.flux = flux;
      this.density = density;
    } else {
      const a = 1 - Math.exp((-dt * rms) / design.memory);
      this.flux += a * (flux - this.flux);
      this.density += a * (density - this.density);
    }
    let measured = this.density > 0 ? this.flux / this.density : 0;
    this.estimates.flux = measured;
    {
      const a = Number.isNaN(this.shells[first]) ? 1 : 1 - Math.exp((-dt * rms) / design.memory);
      const centres: number[] = [];
      const content: number[] = [];
      for (let k = first; k <= last; k++) {
        this.shells[k] = Number.isNaN(this.shells[k]) ? energies[k] : this.shells[k] + a * (energies[k] - this.shells[k]);
        centres.push(k - 0.5);
        content.push(this.shells[k]);
      }
      const estimate = localSpeed(centres, content, K, design.kappa);
      this.estimates.local = estimate ? estimate.speed : 0;
      this.estimates.slope = estimate ? estimate.slope : 0;
      if (design.estimator === 'local') {
        measured = this.estimates.local;
        this.exponent = estimate ? estimate.exponent : 2 / 3;
      }
    }
    const low = design.floor * rms;
    const high = design.ceiling * rms;
    this.speed = Math.min(Math.max(measured, low), high);
    this.steps[measured < low ? 'floor' : measured > high ? 'ceiling' : 'measured']++;
    const r0 = this.observe ? 0 : (design.order - (design.estimator === 'local' ? this.exponent : 2 / 3) / 2) * this.speed * design.attenuation;
    if (design.returnEnergy) {
      // Energy per mode is w·Σ_c|û|², so removing the energy-weighted mean rate makes the closure
      // change the resolved total energy by nothing.
      let weighted = 0;
      let shaped = 0;
      for (let i = 0; i < this.rate.length; i++) {
        let p = 0;
        for (let c = 0; c < 3; c++) p += state[c][2 * i] ** 2 + state[c][2 * i + 1] ** 2;
        const w = i === 0 ? 0.5 : 1;
        weighted += w * p;
        shaped += w * p * this.profile[i];
      }
      const back = weighted > 0 ? shaped / weighted : 0;
      for (m = 0; m < this.rate.length; m++) this.rate[m] = r0 * (this.profile[m] - back);
    } else {
      for (m = 0; m < this.rate.length; m++) this.rate[m] = r0 * this.profile[m];
    }
  }

  damping() {
    return this.rate;
  }
}

export interface Terrain {
  /** Height of the flat floor and of the flat ceiling; the solid fills the rest of the period. */
  floor: number;
  ceiling: number;
  /** Gaussian hill standing on the floor. */
  hill?: { height: number; width: number; x: number; y: number };
}

/** Solid fraction of a channel with a hill, ramped over one cell at every surface. */
export function terrainMask(n: number, terrain: Terrain): Float64Array {
  const dx = (2 * Math.PI) / n;
  const mask = new Float64Array(n * n * n);
  const clamp = (v: number) => Math.min(1, Math.max(0, v));
  const wrap = (d: number) => d - 2 * Math.PI * Math.round(d / (2 * Math.PI));
  const { hill } = terrain;
  for (let ix = 0; ix < n; ix++) {
    for (let iy = 0; iy < n; iy++) {
      let surface = terrain.floor;
      if (hill) {
        const r2 = wrap(ix * dx - hill.x) ** 2 + wrap(iy * dx - hill.y) ** 2;
        surface += hill.height * Math.exp(-r2 / (2 * hill.width * hill.width));
      }
      for (let iz = 0; iz < n; iz++) {
        const z = iz * dx;
        mask[(ix * n + iy) * n + iz] = Math.max(clamp(0.5 + (surface - z) / dx), clamp(0.5 + (z - terrain.ceiling) / dx));
      }
    }
  }
  return mask;
}

/** Uniform stream plus random eddies of scale ~1/3, set to rest inside the solid. */
export function startOverTerrain(solver: Solver3, stream: number, rms: number, seed: number) {
  const { modes, state } = solver;
  const random = seededRandom(seed);
  const limit = prefix3(modes, 6);
  for (const u of state) u.fill(0);
  for (let m = 1; m < limit; m++) {
    const k = Math.sqrt(modes.k2[m]);
    const amplitude = k * Math.exp(-((k / 3) ** 2));
    for (const u of state) {
      u[2 * m] = amplitude * (random() - 0.5);
      u[2 * m + 1] = amplitude * (random() - 0.5);
    }
  }
  solver.project(state);
  const scale = rms / Math.sqrt(2 * moments3(state, modes).energy);
  for (const u of state) for (let i = 0; i < u.length; i++) u[i] *= scale;
  const field = solver.physicalVelocity();
  const mask = solver.obstacle?.mask;
  for (let j = 0; j < field[0].length; j++) {
    const open = mask ? 1 - mask[j] : 1;
    field[0][j] = open * (field[0][j] + stream);
    field[1][j] *= open;
    field[2][j] *= open;
  }
  solver.loadPhysical(field);
}
