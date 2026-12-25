import { SpectralGrid, exchange, modeTable, prefixCount, type ModeTable } from './spectral';
import { KAPPA, localSpeed } from './speedlaw';
import { forcingField, type Closure, type FlowConfig } from './solver';

/**
 * Design constants of the non-reflecting cascade closure (NRC), never adjusted
 * per case. They were fixed on seed 1 of three flows; only the ceiling was added
 * later, and it is inactive in every evaluated forecast. The derivation and the
 * held-out evaluation are in docs/turbulence.md.
 */
export const NRC_DESIGN = {
  /** Absorbing profile (k/K)^2p. */
  order: 8,
  /** ln(1/R), where R ≈ 1.8 % of the cascading enstrophy may reach the cutoff. */
  attenuation: 4,
  /** Test cutoffs, as fractions of K, where the cascade speed is measured. */
  window: [0.55, 0.75] as readonly [number, number],
  /** Averaging time of the measurement in units of 1/ω_rms. */
  memory: 4,
  /** Lower bound on the cascade speed in units of ω_rms. */
  floor: 0.1,
  /**
   * Upper bound in the same units: the rms strain rate, ω_rms/2, is the fastest
   * filaments can drift through ln k. Needed for smooth initial fields, where
   * the measurement divides rounding noise by almost nothing.
   */
  ceiling: 0.5,
  /**
   * How the cascade speed is obtained. 'flux' measures the enstrophy flux and
   * content (the original rule). 'local' uses s = κ·√(K³E(K)) from the spectrum
   * alone, with the layer strength r0 = (p − γ/2)·s·ln(1/R), see speedlaw.ts.
   */
  estimator: 'flux' as 'flux' | 'local',
  /** κ of the local estimator, s = κ·ω_K. */
  kappa: KAPPA,
  /**
   * Return the energy drained by the layer to the resolved scales (the −returned·k² term).
   * Switching it off is the control of docs/return-energy.md.
   */
  returnEnergy: true,
};

export type NrcDesign = typeof NRC_DESIGN;

/**
 * Treats the truncation as an open boundary in scale space. Enstrophy drifts
 * through ln k at the cascade speed s = flux / (dZ/d ln k), measured from the
 * resolved field. A layer r(k) = r0 (k/K)^2p transmits exp(−r0 / (p s)) to the
 * cutoff, so r0 = p·s·ln(1/R). The energy removed by the layer is returned as
 * negative viscosity: resolved energy is conserved exactly and enstrophy cannot
 * grow, because r/k² and k² are both increasing (Chebyshev's sum inequality).
 */
export class NonReflectingClosure implements Closure {
  readonly id = 'nrc';
  /** Measured cascade speed, an inverse time. */
  speed = 0;
  /** Steps on which the speed was measured, or held at one of its bounds. */
  readonly steps = { measured: 0, floor: 0, ceiling: 0 };
  private readonly table: ModeTable;
  private readonly design: NrcDesign;
  private readonly profile: Float64Array;
  private readonly rate: Float64Array;
  private readonly shellEnd: number[];
  private readonly first: number;
  private readonly last: number;
  private flux = NaN;
  private density = NaN;
  private readonly shells: Float64Array;
  private exponent = 0;
  /** Both estimates of the speed, the one that is not used included, for diagnosis. */
  readonly estimates = { flux: 0, local: 0, slope: 0 };

  constructor(K: number, design: Partial<NrcDesign> = {}) {
    this.table = modeTable(K);
    this.design = { ...NRC_DESIGN, ...design };
    const { order, window } = this.design;
    this.first = Math.max(1, Math.round(window[0] * K));
    this.last = Math.max(this.first + 1, Math.round(window[1] * K));
    this.shellEnd = Array.from({ length: this.last + 1 }, (_, k) => prefixCount(this.table, k));
    this.profile = this.table.k2.map((k2) => (k2 / (K * K)) ** order);
    this.rate = new Float64Array(this.table.count);
    this.shells = new Float64Array(this.last + 1).fill(NaN);
  }

  prepare(w: Float64Array, jac: Float64Array, dt: number) {
    const { table, design, profile, rate, shellEnd, first, last } = this;
    const { k2, count } = table;
    // Flux through, and enstrophy per unit ln k at, each test cutoff.
    let transfer = 0;
    let flux = 0;
    let density = 0;
    let m = 0;
    const energies = new Float64Array(last + 1);
    for (let k = 1; k <= last; k++) {
      let shell = 0;
      let kinetic = 0;
      for (; m < shellEnd[k]; m++) {
        const z = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
        transfer += 2 * (w[2 * m] * jac[2 * m] + w[2 * m + 1] * jac[2 * m + 1]);
        shell += z;
        kinetic += z / k2[m];
      }
      energies[k] = kinetic;
      if (k >= first) {
        flux += transfer;
        density += (k - 0.5) * shell;
      }
    }
    let enstrophy = 0;
    let drained = 0;
    for (m = 0; m < count; m++) {
      const z = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
      enstrophy += z;
      drained += (profile[m] * z) / k2[m];
    }
    if (!(enstrophy > 0)) {
      rate.fill(0);
      this.speed = 0;
      return;
    }
    const rms = Math.sqrt(2 * enstrophy);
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
      // Shell energies, smoothed like the flux, for the spectrum-only estimate.
      const a = Number.isNaN(this.shells[first]) ? 1 : 1 - Math.exp((-dt * rms) / design.memory);
      const centres: number[] = [];
      const content: number[] = [];
      for (let k = first; k <= last; k++) {
        this.shells[k] = Number.isNaN(this.shells[k]) ? energies[k] : this.shells[k] + a * (energies[k] - this.shells[k]);
        centres.push(k - 0.5);
        content.push(this.shells[k]);
      }
      const estimate = localSpeed(centres, content, this.table.K, design.kappa);
      this.estimates.local = estimate ? estimate.speed : 0;
      this.estimates.slope = estimate ? estimate.slope : 0;
      this.exponent = design.estimator === 'local' && estimate ? estimate.exponent : 0;
      if (design.estimator === 'local') measured = this.estimates.local;
    }
    const low = design.floor * rms;
    const high = design.ceiling * rms;
    this.speed = Math.min(Math.max(measured, low), high);
    this.steps[measured < low ? 'floor' : measured > high ? 'ceiling' : 'measured']++;
    const r0 = (design.order - this.exponent / 2) * this.speed * design.attenuation;
    const returned = design.returnEnergy ? drained / enstrophy : 0;
    for (m = 0; m < count; m++) rate[m] = r0 * (profile[m] - returned * k2[m]);
  }

  damping() {
    return this.rate;
  }
}

/** Σ over modes of 2|ω̂|²k^2q, i.e. ⟨|∇^q ω|²⟩. */
function moment(w: Float64Array, table: ModeTable, q: number) {
  let sum = 0;
  for (let m = 0; m < table.count; m++) {
    const z = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
    sum += z * table.k2[m] ** q;
  }
  return 2 * sum;
}

/** Leith (1996) with domain-averaged coefficient; C_L = 1/(π√A) for a spectrum Aη^{2/3}k⁻³. */
export class LeithClosure implements Closure {
  readonly id = 'leith';
  private readonly table: ModeTable;
  private readonly scale: number;
  private readonly rate: Float64Array;

  constructor(K: number, amplitude: number) {
    this.table = modeTable(K);
    this.scale = (1 / (Math.sqrt(amplitude) * K)) ** 3;
    this.rate = new Float64Array(this.table.count);
  }

  prepare(w: Float64Array) {
    const nu = this.scale * Math.sqrt(moment(w, this.table, 1));
    for (let m = 0; m < this.rate.length; m++) this.rate[m] = nu * this.table.k2[m];
  }

  damping() {
    return this.rate;
  }
}

/**
 * Jansen & Held (2014) biharmonic viscosity with energy backscatter, using the
 * semi-analytical coefficient of Guan & Hassanzadeh (arXiv:2504.09670) and
 * their C_B = 0.95. The spectral amplitude A must come from a DNS.
 */
export class JansenHeldClosure implements Closure {
  readonly id = 'jansen-held';
  private readonly table: ModeTable;
  private readonly scale: number;
  private readonly rate: Float64Array;

  constructor(K: number, amplitude: number, private readonly returned = 0.95) {
    this.table = modeTable(K);
    const c = (amplitude / 2) ** -0.25 * (1 - returned / Math.log(K)) ** (-1 / 6);
    this.scale = (c / K) ** 6;
    this.rate = new Float64Array(this.table.count);
  }

  prepare(w: Float64Array) {
    const nu = this.scale * Math.sqrt(moment(w, this.table, 2));
    const total = moment(w, this.table, 0);
    const back = total > 0 ? (this.returned * nu * moment(w, this.table, 1)) / total : 0;
    const { k2 } = this.table;
    for (let m = 0; m < this.rate.length; m++) this.rate[m] = (nu * k2[m] - back) * k2[m];
  }

  damping() {
    return this.rate;
  }
}

/**
 * Dual-balance closure (AFSC) from the turbulence/ directory of
 * mumu123-Del/Micaps-system: total dissipation A·k^2α whose parameters satisfy
 * the steady energy and enstrophy budgets. Ported with its original constants.
 * It is only defined for forced flows, and it starts here from its own fixed
 * point, so that no forecast is spent on adaptation.
 */
export class DualBalanceClosure implements Closure {
  readonly id = 'dual-balance';
  order = 2;
  amplitude = 1e-3;
  private readonly table: ModeTable;
  private readonly force: Float64Array;
  private readonly rate: Float64Array;
  private energySource = NaN;
  private enstrophySource = NaN;
  private calls = 0;

  constructor(K: number, private readonly flow: FlowConfig) {
    if (!flow.forcing) throw new Error('The dual-balance closure needs a forced flow');
    this.table = modeTable(K);
    this.force = forcingField(flow, this.table);
    this.rate = new Float64Array(this.table.count);
  }

  prepare(w: Float64Array) {
    const updates = this.calls === 0 ? 100 : Number(this.calls % 10 === 0);
    this.calls++;
    for (let i = 0; i < updates; i++) this.update(w);
    const { k2 } = this.table;
    for (let m = 0; m < this.rate.length; m++) {
      this.rate[m] = this.amplitude * k2[m] ** this.order - this.flow.viscosity * k2[m];
    }
  }

  damping() {
    return this.rate;
  }

  private update(w: Float64Array) {
    const { table, force, flow } = this;
    const input = exchange(w, force, table, 0, table.count);
    const energy = input.energy - flow.drag * moment(w, table, -1);
    const enstrophy = input.enstrophy - flow.drag * moment(w, table, 0);
    if (input.energy <= 1e-14) return;
    if (Number.isNaN(this.energySource)) {
      this.energySource = energy;
      this.enstrophySource = enstrophy;
    } else {
      this.energySource += 0.2 * (energy - this.energySource);
      this.enstrophySource += 0.2 * (enstrophy - this.enstrophySource);
    }
    if (this.energySource <= 0 || this.enstrophySource <= 0) {
      this.amplitude = Math.max(1e-9, 0.9 * this.amplitude);
      return;
    }
    const target = Math.max(1, this.enstrophySource / this.energySource);
    const meanSquare = (a: number) => moment(w, table, a) / moment(w, table, a - 1);
    let low = 0.5;
    let high = 4;
    for (let i = 0; i < 30; i++) {
      const middle = 0.5 * (low + high);
      if (meanSquare(middle) < target) low = middle;
      else high = middle;
    }
    this.order += 0.2 * (0.5 * (low + high) - this.order);
    const wanted = this.energySource / moment(w, table, this.order - 1);
    const log = (1 - 0.2) * Math.log(this.amplitude) + 0.2 * Math.log(wanted);
    this.amplitude = Math.min(10, Math.max(1e-9, Math.exp(log)));
  }
}

/**
 * Fixed fractional dissipation D(k) = A·k^2α, replacing molecular viscosity.
 * This is the artificial-viscosity control: A and α never change.
 */
export class FractionalClosure implements Closure {
  readonly id = 'fractional';
  private readonly rate: Float64Array;

  constructor(K: number, viscosity: number, readonly amplitude: number, readonly order: number) {
    this.rate = modeTable(K).k2.map((k2) => amplitude * k2 ** order - viscosity * k2);
  }

  damping() {
    return this.rate;
  }
}

export interface FluxBalanceOptions {
  /** Wavenumber of the forcing; the cascade range starts above it. */
  forcing: number;
  /** Cascading-invariant spectrum is sampled over [low·forcing, high·K]. */
  low?: number;
  high?: number;
  /** Averaging time of the flux measurement in units of 1/ω_rms. */
  memory?: number;
  /** Return the removed energy as negative viscosity, as NRC does. */
  returnEnergy?: boolean;
}

/**
 * Flux-balanced fractional closure. Same operator family as AFSC, D(k) = A·k^2α,
 * but both parameters come from the nonlinear interscale flux instead of the
 * steady budgets, which makes the closure predictive rather than self-consistent.
 *
 * Let Z(k) be the enstrophy in shell k and Π_Z(k) the outward enstrophy flux
 * through k, both measurable from the resolved field and J(ψ, ω). Fractional
 * dissipation removes 2A k^2α Z(k) per unit ln k. Two requirements fix both
 * parameters:
 *
 *   locality   2A k^2α Z(k) independent of k, so with Z ∝ k^−q:  α = q/2
 *   level      its mean over the cascade range equals the measured flux η
 *
 * A k^−3 enstrophy cascade (q = 1) therefore gives α = 1/2, and a k^−5/3 energy
 * cascade in three dimensions (q = 5/3) gives α = 5/6; neither is an input.
 */
export class FluxBalancedClosure implements Closure {
  readonly id = 'flux-balanced';
  /** Fitted spectral exponent q of the cascading invariant. */
  exponent = 0;
  order = 2;
  amplitude = 1e-3;
  /** Measured outward enstrophy flux. */
  flux = 0;
  private readonly table: ModeTable;
  private readonly rate: Float64Array;
  private readonly options: Required<FluxBalanceOptions>;
  private readonly low: number;
  private readonly high: number;
  private smoothed = NaN;

  constructor(K: number, private readonly viscosity: number, options: FluxBalanceOptions) {
    this.table = modeTable(K);
    this.options = { low: 2, high: 1 / 3, memory: 4, returnEnergy: false, ...options };
    this.low = Math.max(2, Math.round(this.options.low * options.forcing));
    this.high = Math.max(this.low + 2, Math.min(K - 1, Math.round(this.options.high * K)));
    this.rate = new Float64Array(this.table.count);
  }

  prepare(w: Float64Array, jac: Float64Array, dt: number) {
    const { table, low, high, options } = this;
    const shells = Math.floor(table.K) + 1;
    const density = new Float64Array(shells);
    const transfer = new Float64Array(shells);
    for (let m = 0; m < table.count; m++) {
      const shell = Math.ceil(Math.sqrt(table.k2[m]) - 1e-9);
      const z = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
      density[shell] += z;
      transfer[shell] += 2 * (w[2 * m] * jac[2 * m] + w[2 * m + 1] * jac[2 * m + 1]);
    }
    // Outward flux through k, then a least-squares slope of ln Z against ln k.
    let flux = 0;
    let count = 0;
    let sx = 0;
    let sy = 0;
    let sxx = 0;
    let sxy = 0;
    let sum = 0;
    let enstrophy = 0;
    for (let k = 1; k < shells; k++) {
      flux -= transfer[k];
      enstrophy += density[k];
      if (k < low || k > high || !(density[k] > 0)) continue;
      const x = Math.log(k);
      const y = Math.log(density[k]);
      count++;
      sx += x;
      sy += y;
      sxx += x * x;
      sxy += x * y;
      sum += flux;
    }
    if (count < 3 || !(enstrophy > 0)) return;
    const slope = (count * sxy - sx * sy) / (count * sxx - sx * sx);
    const eta = Math.max(0, sum / count);
    const rms = Math.sqrt(2 * enstrophy);
    if (Number.isNaN(this.smoothed)) this.smoothed = eta;
    else this.smoothed += (1 - Math.exp((-dt * rms) / options.memory)) * (eta - this.smoothed);
    this.flux = this.smoothed;
    this.exponent = -slope;
    this.order = Math.min(4, Math.max(0.5, this.exponent / 2));
    // Mean of k^2α Z over the range, so that 2A·mean equals the measured flux.
    let momentSum = 0;
    for (let k = low; k <= high; k++) momentSum += k ** (2 * this.order) * density[k];
    if (!(momentSum > 0)) return;
    this.amplitude = this.flux / (2 * (momentSum / count));
    const { k2 } = table;
    let returned = 0;
    if (options.returnEnergy) {
      let drained = 0;
      let total = 0;
      for (let m = 0; m < table.count; m++) {
        const z = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
        drained += (this.amplitude * k2[m] ** this.order * z) / k2[m];
        total += z;
      }
      returned = total > 0 ? drained / total : 0;
    }
    for (let m = 0; m < table.count; m++) {
      this.rate[m] = this.amplitude * k2[m] ** this.order - returned * k2[m] - this.viscosity * k2[m];
    }
  }

  damping() {
    return this.rate;
  }
}

/** Constant-rate k⁸ hyperviscosity; `rate` has to be tuned for every flow. */
export class HyperviscosityClosure implements Closure {
  readonly id = 'hyperviscosity';
  private readonly rate: Float64Array;

  constructor(K: number, rate: number) {
    this.rate = modeTable(K).k2.map((k2) => rate * (k2 / (K * K)) ** 4);
  }

  damping() {
    return this.rate;
  }
}

/** Dynamic Smagorinsky: local |S|, Germano–Lilly coefficient with domain averaging and clipping. */
export class DynamicSmagorinskyClosure implements Closure {
  readonly id = 'dynamic-smagorinsky';
  coefficient = 0;
  private readonly grid: SpectralGrid;
  private readonly table: ModeTable;
  private readonly testCount: number;
  private readonly width: number;
  private readonly testWidth: number;
  private readonly u: Float64Array;
  private readonly v: Float64Array;
  private readonly a: Float64Array;
  private readonly b: Float64Array;

  constructor(K: number, n: number) {
    this.grid = new SpectralGrid(n, K);
    this.table = this.grid.table;
    this.testCount = prefixCount(this.table, K / 2);
    this.width = Math.PI / K;
    this.testWidth = (2 * Math.PI) / K;
    this.u = new Float64Array(n * n);
    this.v = new Float64Array(n * n);
    this.a = new Float64Array(2 * this.table.count);
    this.b = new Float64Array(2 * this.table.count);
  }

  prepare(w: Float64Array) {
    const { table, testCount, width, testWidth } = this;
    const size = 2 * testCount;
    const pair = () => [new Float64Array(2 * table.count), new Float64Array(2 * table.count)] as const;
    const full = pair();
    const test = pair();
    const fluxFull = pair();
    const fluxTest = pair();
    this.strainFlux(w, table.count, full[0], full[1], testCount);
    this.strainFlux(w, testCount, test[0], test[1], testCount);
    this.advectiveFlux(w, table.count, fluxFull[0], fluxFull[1], testCount);
    this.advectiveFlux(w, testCount, fluxTest[0], fluxTest[1], testCount);
    let num = 0;
    let den = 0;
    for (let c = 0; c < 2; c++) {
      for (let i = 0; i < size; i++) {
        const model = testWidth ** 2 * test[c][i] - width ** 2 * full[c][i];
        num -= (fluxFull[c][i] - fluxTest[c][i]) * model;
        den += model * model;
      }
    }
    this.coefficient = den > 0 ? Math.max(0, num / den) : 0;
  }

  addTendency(w: Float64Array, out: Float64Array) {
    if (this.coefficient === 0) return;
    const { table, a, b } = this;
    const { kx, ky, count } = table;
    this.strainFlux(w, count, a, b, count);
    const s = this.coefficient * this.width ** 2;
    for (let m = 0; m < count; m++) {
      out[2 * m] -= s * (kx[m] * a[2 * m + 1] + ky[m] * b[2 * m + 1]);
      out[2 * m + 1] += s * (kx[m] * a[2 * m] + ky[m] * b[2 * m]);
    }
  }

  /** Spectral coefficients of |S|∇ω. */
  private strainFlux(w: Float64Array, inCount: number, fx: Float64Array, fy: Float64Array, outCount: number) {
    const { grid, table, u, v } = this;
    const { kx, ky, k2 } = table;
    for (let m = 0; m < inCount; m++) {
      const shear = (2 * kx[m] * ky[m]) / k2[m];
      const stretch = (ky[m] * ky[m] - kx[m] * kx[m]) / k2[m];
      fx[2 * m] = shear * w[2 * m];
      fx[2 * m + 1] = shear * w[2 * m + 1];
      fy[2 * m] = stretch * w[2 * m];
      fy[2 * m + 1] = stretch * w[2 * m + 1];
    }
    grid.synthesize(fx, fy, inCount);
    for (let j = 0; j < u.length; j++) u[j] = Math.hypot(grid.re[j], grid.im[j]);
    for (let m = 0; m < inCount; m++) {
      fx[2 * m] = -kx[m] * w[2 * m + 1];
      fx[2 * m + 1] = kx[m] * w[2 * m];
      fy[2 * m] = -ky[m] * w[2 * m + 1];
      fy[2 * m + 1] = ky[m] * w[2 * m];
    }
    grid.synthesize(fx, fy, inCount);
    for (let j = 0; j < v.length; j++) {
      grid.re[j] *= u[j];
      grid.im[j] *= u[j];
    }
    grid.analyze(fx, fy, outCount);
  }

  /** Spectral coefficients of uω. */
  private advectiveFlux(w: Float64Array, inCount: number, fx: Float64Array, fy: Float64Array, outCount: number) {
    const { grid, u, v } = this;
    grid.velocity(w, inCount);
    u.set(grid.re);
    v.set(grid.im);
    grid.synthesize(w, null, inCount);
    for (let j = 0; j < u.length; j++) {
      const s = grid.re[j];
      grid.re[j] = u[j] * s;
      grid.im[j] = v[j] * s;
    }
    grid.analyze(fx, fy, outCount);
  }
}
