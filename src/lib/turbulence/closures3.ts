import { CascadeClosure3, FixedClosure3, moments3, vec3, type Closure3, type Solver3, type Vec3 } from './solver3';
import { NRC_DESIGN } from './closures';
import { edqnmTransfer } from './edqnm';
import { Grid3, modes3, prefix3, type Modes3 } from './spectral3';

// Closures for three-dimensional turbulence beyond the cascade closure of solver3.ts.

/** Strain components xx, xy, xz, yy, yz, zz, and how often each occurs in S_ij S_ij. */
const PAIRS = [[0, 0], [0, 1], [0, 2], [1, 1], [1, 2], [2, 2]] as const;
const REPEAT = [1, 2, 2, 1, 2, 1];

/**
 * Dynamic Smagorinsky model: τ_ij = −2 C Δ²|S| S_ij with C from the Germano identity
 * (Germano et al. 1991), least squares after Lilly (1992), averaged over the box and
 * clipped at zero. The test filter is a sharp cutoff at K/2.
 */
export class DynamicSmagorinsky3 implements Closure3 {
  readonly id = 'dynamic';
  /** C·Δ², in units of length squared. */
  coefficient = 0;
  explicitDrain = 0;
  private readonly grid: Grid3;
  private readonly modes: Modes3;
  private readonly none: Float64Array;
  private readonly strain: Float64Array[];
  private readonly magnitude: Float64Array;
  private readonly hat: Float64Array[];

  constructor(K: number, n: number) {
    this.grid = new Grid3(n, K);
    this.modes = this.grid.modes;
    this.none = new Float64Array(this.modes.count);
    this.strain = PAIRS.map(() => new Float64Array(n ** 3));
    this.magnitude = new Float64Array(n ** 3);
    this.hat = PAIRS.map(() => new Float64Array(2 * this.modes.count));
  }

  /** Fills `strain` with S_ij and `magnitude` with |S| = √(2 S_ij S_ij). */
  private strainOf(u: Vec3, count: number) {
    const { grid, modes, strain, magnitude, hat } = this;
    const k = [modes.kx, modes.ky, modes.kz];
    PAIRS.forEach(([i, j], p) => {
      for (let m = 0; m < count; m++) {
        // Ŝ_ij = ½·i(k_j û_i + k_i û_j)
        hat[p][2 * m] = -0.5 * (k[j][m] * u[i][2 * m + 1] + k[i][m] * u[j][2 * m + 1]);
        hat[p][2 * m + 1] = 0.5 * (k[j][m] * u[i][2 * m] + k[i][m] * u[j][2 * m]);
      }
    });
    for (let p = 0; p < 6; p += 2) {
      grid.synthesize(hat[p], hat[p + 1], count);
      strain[p].set(grid.re);
      strain[p + 1].set(grid.im);
    }
    for (let j = 0; j < magnitude.length; j++) {
      let sum = 0;
      for (let p = 0; p < 6; p++) sum += REPEAT[p] * strain[p][j] ** 2;
      magnitude[j] = Math.sqrt(2 * sum);
    }
  }

  /** Coefficients of the six products a_p(x)·b(x), truncated to `count` modes. */
  private products(value: (p: number, j: number) => number, count: number) {
    const { grid, modes } = this;
    const out = PAIRS.map(() => new Float64Array(2 * modes.count));
    for (let p = 0; p < 6; p += 2) {
      for (let j = 0; j < grid.re.length; j++) {
        grid.re[j] = value(p, j);
        grid.im[j] = value(p + 1, j);
      }
      grid.analyze(out[p], out[p + 1], count);
    }
    return out;
  }

  private velocityProducts(u: Vec3, inCount: number, outCount: number) {
    const { grid } = this;
    const v = vec3(grid.re.length);
    grid.synthesize(u[0], u[1], inCount);
    v[0].set(grid.re);
    v[1].set(grid.im);
    grid.synthesize(u[2], null, inCount);
    v[2].set(grid.re);
    return this.products((p, j) => v[PAIRS[p][0]][j] * v[PAIRS[p][1]][j], outCount);
  }

  prepare(solver: Solver3) {
    const { modes, strain, magnitude } = this;
    const u = solver.state;
    const test = prefix3(modes, modes.K / 2);
    const full = this.velocityProducts(u, modes.count, test);
    const coarse = this.velocityProducts(u, test, test);
    this.strainOf(u, modes.count);
    const fine = this.products((p, j) => magnitude[j] * strain[p][j], test);
    this.strainOf(u, test);
    const filtered = this.products((p, j) => magnitude[j] * strain[p][j], test);
    let num = 0;
    let den = 0;
    for (let i = 0; i < 2 * test; i++) {
      const w = i < 2 ? 0.5 : 1;
      for (let p = 0; p < 6; p++) {
        // L_ij = CΔ²·M_ij with a test filter twice as wide; M is traceless, so the trace of L does not contribute.
        const M = 2 * (fine[p][i] - 4 * filtered[p][i]);
        num += REPEAT[p] * w * (full[p][i] - coarse[p][i]) * M;
        den += REPEAT[p] * w * M * M;
      }
    }
    this.coefficient = den > 0 ? Math.max(0, num / den) : 0;
    const probe = vec3(u[0].length);
    this.addTendency(u, probe);
    let work = 0;
    for (let c = 0; c < 3; c++) for (let i = 2; i < u[c].length; i++) work += 2 * u[c][i] * probe[c][i];
    this.explicitDrain = -work;
  }

  /** ∂_j(2 C Δ²|S| S_ij), solenoidal part. */
  addTendency(u: Vec3, out: Vec3) {
    if (this.coefficient === 0) return;
    const { modes, strain, magnitude, coefficient } = this;
    const { count, k2 } = modes;
    const k = [modes.kx, modes.ky, modes.kz];
    this.strainOf(u, count);
    const flux = this.products((p, j) => 2 * coefficient * magnitude[j] * strain[p][j], count);
    const at = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
    for (let m = 1; m < count; m++) {
      const re = [0, 0, 0];
      const im = [0, 0, 0];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
        re[i] -= k[j][m] * flux[at[i][j]][2 * m + 1];
        im[i] += k[j][m] * flux[at[i][j]][2 * m];
      }
      const pr = (k[0][m] * re[0] + k[1][m] * re[1] + k[2][m] * re[2]) / k2[m];
      const pi = (k[0][m] * im[0] + k[1][m] * im[1] + k[2][m] * im[2]) / k2[m];
      for (let i = 0; i < 3; i++) {
        out[i][2 * m] += re[i] - k[i][m] * pr;
        out[i][2 * m + 1] += im[i] - k[i][m] * pi;
      }
    }
  }

  damping() {
    return this.none;
  }
}

/** Energy per unit wavenumber in the outermost shell (K − 1, K]. */
export function cutoffEnergy(solver: Solver3) {
  const { modes, state } = solver;
  return moments3(state, modes, modes.count, prefix3(modes, modes.K - 1)).energy;
}

/**
 * Spectral eddy viscosity of Chollet & Lesieur (1981) for a k^−5/3 cascade:
 *   ν(k|K) = [0.267 + 9.21·exp(−3.03 K/k)]·√(E(K)/K).
 */
export class SpectralViscosity3 implements Closure3 {
  readonly id = 'chollet-lesieur';
  private readonly profile: Float64Array;
  private readonly rate: Float64Array;

  constructor(K: number) {
    const { k2 } = modes3(K);
    this.profile = k2.map((v) => (v > 0 ? v * (0.267 + 9.21 * Math.exp((-3.03 * K) / Math.sqrt(v))) : 0));
    this.rate = new Float64Array(k2.length);
  }

  prepare(solver: Solver3) {
    const scale = Math.sqrt(cutoffEnergy(solver) / solver.K);
    for (let m = 0; m < this.rate.length; m++) this.rate[m] = scale * this.profile[m];
  }

  damping() {
    return this.rate;
  }
}

/**
 * Power-law fit E(k) = level·(k/K)^−slope over the shells (K/2, K], where shells[k] is the energy
 * of the modes k − 1 < |k| ≤ k.
 */
export function shellFit(shells: ArrayLike<number>, K: number) {
  let count = 0;
  let sx = 0;
  let sy = 0;
  let sxx = 0;
  let sxy = 0;
  for (let k = Math.floor(K / 2) + 1; k <= K; k++) {
    if (!(shells[k] > 0)) return { slope: Infinity, level: 0 };
    const x = Math.log((k - 0.5) / K);
    const y = Math.log(shells[k]);
    count++;
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  const b = (count * sxy - sx * sy) / (count * sxx - sx * sx);
  return { slope: -b, level: Math.exp((sy - b * sx) / count) };
}

export function cutoffFit(solver: Solver3) {
  const { modes, state, K } = solver;
  const shells = new Float64Array(K + 1);
  for (let k = Math.floor(K / 2) + 1; k <= K; k++) shells[k] = moments3(state, modes, prefix3(modes, k), prefix3(modes, k - 1)).energy;
  return shellFit(shells, K);
}

/**
 * Spectral-dynamic model (Métais & Lesieur 1992; Lamballais, Métais & Lesieur 1998): the spectral
 * eddy viscosity rescaled for the measured slope n, and zero for n ≥ 3.
 *   ν = 0.31·C_K^(−3/2)·(5 − n)/(n + 1)·√(3 − n)·√(E(K)/K)·[1 + 34.5·exp(−3.03 K/k)],  C_K = 1.4.
 */
export class SpectralDynamic3 implements Closure3 {
  readonly id = 'spectral-dynamic';
  slope = 0;
  private readonly profile: Float64Array;
  private readonly rate: Float64Array;

  constructor(K: number) {
    const { k2 } = modes3(K);
    this.profile = k2.map((v) => (v > 0 ? v * (1 + 34.5 * Math.exp((-3.03 * K) / Math.sqrt(v))) : 0));
    this.rate = new Float64Array(k2.length);
  }

  prepare(solver: Solver3) {
    this.slope = cutoffFit(solver).slope;
    const n = Math.max(this.slope, 0);
    const plateau = n < 3 ? (0.31 * 1.4 ** -1.5 * (5 - n) * Math.sqrt(3 - n)) / (n + 1) : 0;
    const scale = plateau * Math.sqrt(cutoffEnergy(solver) / solver.K);
    for (let m = 0; m < this.rate.length; m++) this.rate[m] = scale * this.profile[m];
  }

  damping() {
    return this.rate;
  }
}

/** Constants of the balance closure, fixed on the design set (`tgv` and `iso-1`), see docs/subgrid-3d.md. */
export const BALANCE_DESIGN = {
  /** Lower edges w of the bands (w, K] whose energy balance sets the strength, as fractions of K. */
  window: [0.65, 0.85] as readonly [number, number],
  /** ν_e(k) ∝ (k/K)^q with q = gain·n + offset for a spectrum k^−n over (K/2, K]. */
  gain: 1.9,
  offset: -1.2,
  /** Averaging time of the measured strength in units of 1/ω_rms. */
  memory: 4,
  /** false drops the molecular share, to isolate its effect. */
  viscousShare: true,
  /** A fixed q instead of the measured one, to isolate its effect. */
  shape: null as number | null,
};

/**
 * Strength from an energy balance, shape from the spectral slope.
 *
 * What the nonlinear term carries into the band (w, K] leaves it through molecular viscosity or
 * into the unresolved scales. For a statistically steady band the subgrid drain is therefore
 *   Σ_band 2·ν_e(k)·k²·E(k) = Π(w) − Σ_band 2·ν·k²·E(k),
 * every term of which is resolved. The band's own energy change is neglected: inside the coarse
 * run it would turn the balance into an identity. ν_e(k) = A·(k/K)^q, and A follows.
 */
export class BalanceClosure3 implements Closure3 {
  readonly id = 'balance';
  slope = 0;
  /** ν_e at the cutoff. */
  strength = 0;
  private readonly design: typeof BALANCE_DESIGN;
  private readonly rate: Float64Array;
  private drain = NaN;
  private content = NaN;

  constructor(private readonly K: number, design: Partial<typeof BALANCE_DESIGN> = {}) {
    this.design = { ...BALANCE_DESIGN, ...design };
    this.rate = new Float64Array(modes3(K).count);
  }

  prepare(solver: Solver3, dt: number) {
    const { K, design } = this;
    const { modes, state, transfer, flow } = solver;
    const rms = Math.sqrt(2 * moments3(state, modes).enstrophy);
    if (!(rms > 0)) return;
    this.slope = cutoffFit(solver).slope;
    const q = design.shape ?? Math.min(16, Math.max(1, design.gain * Math.min(this.slope, 10) + design.offset));
    // Walk down from the cutoff, accumulating the balance of (w, K] for every w in the window.
    const low = Math.round(design.window[0] * K);
    const high = Math.round(design.window[1] * K);
    let drain = 0;
    let content = 0;
    let gained = 0;
    let viscous = 0;
    let shaped = 0;
    let m = modes.count;
    for (let w = K - 1; w >= low; w--) {
      const end = prefix3(modes, w);
      while (m > end) {
        m--;
        let p = 0;
        for (let c = 0; c < 3; c++) p += state[c][2 * m] ** 2 + state[c][2 * m + 1] ** 2;
        const loss = 2 * modes.k2[m] * p;
        gained += transfer[m];
        viscous += flow.viscosity * loss;
        shaped += loss * (modes.k2[m] / (K * K)) ** (q / 2);
      }
      if (w > high) continue;
      drain += gained - (design.viscousShare ? viscous : 0);
      content += shaped;
    }
    const a = Number.isNaN(this.drain) ? 1 : 1 - Math.exp((-dt * rms) / design.memory);
    if (Number.isNaN(this.drain)) this.drain = this.content = 0;
    this.drain += a * (drain - this.drain);
    this.content += a * (content - this.content);
    this.strength = this.content > 0 ? Math.max(0, this.drain / this.content) : 0;
    for (let i = 0; i < this.rate.length; i++) this.rate[i] = this.strength * modes.k2[i] * (modes.k2[i] / (K * K)) ** (q / 2);
  }

  damping() {
    return this.rate;
  }
}

/** Constants of the slope-aware closure, fitted to the exact subgrid loss of `iso-1` alone. */
export const SLOPE_DESIGN = {
  /** ln κ(n) = level + growth·n. */
  level: -2.83,
  growth: 0.55,
  /** q(n) = gain·n + offset. */
  gain: 1.9,
  offset: -1.2,
  /** Fixed values instead of the slope-dependent ones, to isolate their effect. */
  kappa: null as number | null,
  shape: null as number | null,
};

/** κ and q for a spectral slope, held at the ends of the fitted range outside it. */
export function slopeLaw(slope: number, design: typeof SLOPE_DESIGN = SLOPE_DESIGN) {
  const n = Math.min(Math.max(slope, 5 / 3), 6);
  return { kappa: design.kappa ?? Math.exp(design.level + design.growth * n), q: design.shape ?? design.gain * n + design.offset };
}

/**
 * Kovasznay's flux Π = κ·K^(5/2)·E(K)^(3/2) as the total subgrid drain, with κ and the shape of the
 * eddy viscosity ν_e ∝ (k/K)^q taken from the spectral slope n at the cutoff. Unlike a drain that is
 * locked to the resolved flux (BalanceClosure3) it falls faster than the energy near the cutoff, so
 * the tail has a stable level.
 */
export class SlopeClosure3 implements Closure3 {
  readonly id = 'slope';
  slope = 0;
  private readonly design: typeof SLOPE_DESIGN;
  private readonly rate: Float64Array;

  constructor(private readonly K: number, design: Partial<typeof SLOPE_DESIGN> = {}) {
    this.design = { ...SLOPE_DESIGN, ...design };
    this.rate = new Float64Array(modes3(K).count);
  }

  prepare(solver: Solver3) {
    const { K, design, rate } = this;
    const { modes, state } = solver;
    const { slope, level } = cutoffFit(solver);
    this.slope = slope;
    const { kappa, q } = slopeLaw(slope, design);
    const target = kappa * K ** 2.5 * level ** 1.5;
    let drained = 0;
    for (let m = 0; m < rate.length; m++) {
      rate[m] = modes.k2[m] * (modes.k2[m] / (K * K)) ** (q / 2);
      let p = 0;
      for (let c = 0; c < 3; c++) p += state[c][2 * m] ** 2 + state[c][2 * m + 1] ** 2;
      if (m > 0) drained += 2 * rate[m] * p;
    }
    const strength = drained > 0 ? target / drained : 0;
    for (let m = 0; m < rate.length; m++) rate[m] *= strength;
  }

  damping() {
    return this.rate;
  }
}

/**
 * Least-squares fit ln E = c − n·ln k − δ·k over the shells (K/3, K], with n ≥ 0 and δ ≥ 0: the
 * continuation of the spectrum beyond the cutoff used by Baerenzung et al. (2008).
 */
export function spectrumTail(shells: ArrayLike<number>, K: number) {
  const points: [number, number, number][] = [];
  for (let k = Math.floor(K / 3) + 1; k <= K; k++) if (shells[k] > 0) points.push([Math.log(k - 0.5), k - 0.5, Math.log(shells[k])]);
  if (points.length < 3) return null;
  const mean = (i: number) => points.reduce((sum, p) => sum + p[i], 0) / points.length;
  const [mx, mk, my] = [mean(0), mean(1), mean(2)];
  const cov = (i: number, a: number, j: number, b: number) => points.reduce((sum, p) => sum + (p[i] - a) * (p[j] - b), 0);
  const [xx, kk, xk, xy, ky] = [cov(0, mx, 0, mx), cov(1, mk, 1, mk), cov(0, mx, 1, mk), cov(0, mx, 2, my), cov(1, mk, 2, my)];
  const det = xx * kk - xk * xk;
  let n = -(xy * kk - ky * xk) / det;
  let delta = -(ky * xx - xy * xk) / det;
  // Both must be damping; if one is not, it is dropped and the other refitted alone.
  if (n < 0) [n, delta] = [0, -ky / kk];
  else if (delta < 0) [n, delta] = [-xy / xx, 0];
  if (n < 0 || delta < 0) return null;
  const c = my + n * mx + delta * mk;
  return (k: number) => Math.exp(c - n * Math.log(k) - delta * k);
}

/**
 * Subgrid drain from the EDQNM theory, solved at every step for the spectrum of the run itself,
 * continued beyond the cutoff by `spectrumTail`. After Chollet & Lesieur (1981) and Baerenzung,
 * Politano, Ponty & Pouquet (2008); λ is the textbook value and nothing is fitted to the
 * references. A net gain of a shell (backscatter) is set to zero.
 */
export class EdqnmClosure3 implements Closure3 {
  readonly id = 'edqnm';
  private readonly rate: Float64Array;
  private readonly shell: Int32Array;

  constructor(private readonly K: number, private readonly lambda?: number) {
    const { k2 } = modes3(K);
    this.rate = new Float64Array(k2.length);
    this.shell = Int32Array.from(k2, (v) => Math.ceil(Math.sqrt(v) - 1e-9));
  }

  prepare(solver: Solver3) {
    const { K, rate, shell } = this;
    const { modes, state } = solver;
    const shells = new Float64Array(K + 1);
    for (let k = 1; k <= K; k++) shells[k] = moments3(state, modes, prefix3(modes, k), prefix3(modes, k - 1)).energy;
    const tail = spectrumTail(shells, K);
    if (!tail) {
      rate.fill(0);
      return;
    }
    const spectrum = (k: number) => (k > K ? tail(k) : shells[Math.max(1, Math.ceil(k))]);
    const centres = Array.from({ length: K }, (_, i) => i + 0.5);
    const transfer = edqnmTransfer(spectrum, centres, { viscosity: solver.flow.viscosity, top: 4 * K, step: 0.5, beyond: K, lambda: this.lambda });
    // ν_e of each shell from its loss −T = 2ν_e k²E.
    const eddy = transfer.map((t, i) => (shells[i + 1] > 0 ? Math.max(0, -t / (2 * centres[i] ** 2 * shells[i + 1])) : 0));
    for (let m = 1; m < rate.length; m++) rate[m] = eddy[shell[m] - 1] * modes.k2[m];
  }

  damping() {
    return this.rate;
  }
}

/** Builds a three-dimensional closure from its command-line name. */
export function closure3(spec: string, K: number, n: number): Closure3 | null {
  const [kind, a, b] = spec.split(':');
  if (kind === 'none') return null;
  // `nrc:<gain>` scales the total extraction without changing the profile shape: the control for
  // the radial-mismatch experiment, where matching the true total must not fix a misplacement.
  if (kind === 'nrc') return new CascadeClosure3(modes3(K), a ? { attenuation: NRC_DESIGN.attenuation * Number(a) } : {});
  if (kind === 'dynamic') return new DynamicSmagorinsky3(K, n);
  if (kind === 'chollet-lesieur') return new SpectralViscosity3(K);
  if (kind === 'spectral-dynamic') return new SpectralDynamic3(K);
  if (kind === 'balance') return new BalanceClosure3(K, a === 'raw' ? { viscousShare: false } : a === 'shape' ? { shape: Number(b) } : {});
  if (kind === 'slope') return new SlopeClosure3(K, a === 'kappa' ? { kappa: Number(b) } : a === 'shape' ? { shape: Number(b) } : {});
  if (kind === 'edqnm') return new EdqnmClosure3(K, a ? Number(a) : undefined);
  if (kind === 'fixed') return new FixedClosure3(modes3(K), Number(a), Number(b));
  throw new Error(`Unknown closure "${spec}"`);
}
