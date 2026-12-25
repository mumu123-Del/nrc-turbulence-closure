import { moments3, type Closure3, type Solver3 } from './solver3';
import { prefix3, type Modes3 } from './spectral3';

/** Time interpolation of a per-shell truth profile. */
function interpolate(times: number[], rows: number[][], t: number) {
  let i = 0;
  while (i < times.length - 2 && times[i + 1] < t) i++;
  const t0 = times[i];
  const t1 = times[Math.min(i + 1, times.length - 1)];
  const w = t1 > t0 ? Math.min(1, Math.max(0, (t - t0) / (t1 - t0))) : 0;
  const a = rows[i];
  const b = rows[Math.min(i + 1, rows.length - 1)];
  return a.map((v, k) => v + w * ((b[k] ?? v) - v));
}

/**
 * Oracle that removes, in each shell, exactly the true subgrid loss over the step, using the exact
 * exponential integrator rather than the linearised rate L/(2E). A shell cannot lose more energy
 * than it holds, so the requested fraction is saturated at 1 − eps and the saturation is counted.
 * There is no arbitrary rate cap: the rate follows from the fraction actually removed.
 */
export class OracleExact3 implements Closure3 {
  readonly id = 'oracle-exact';
  readonly diagnostics = { shellSteps: 0, saturated: 0, maxRate: 0 };
  private readonly rate: Float64Array;
  private readonly ends: number[];

  constructor(
    private readonly modes: Modes3,
    private readonly times: number[],
    private readonly loss: number[][],
    private readonly eps = 1e-9,
  ) {
    this.rate = new Float64Array(modes.count);
    this.ends = Array.from({ length: modes.K + 1 }, (_, k) => prefix3(modes, k));
  }

  prepare(solver: Solver3, dt: number) {
    const { modes, rate, ends } = this;
    const target = interpolate(this.times, this.loss, solver.time);
    let m = 0;
    for (let k = 1; k <= modes.K; k++) {
      const from = m;
      m = ends[k];
      const energy = moments3(solver.state, modes, m, from).energy;
      const want = Math.max(0, target[k] ?? 0) * dt;
      let fraction = energy > 0 ? want / energy : 0;
      this.diagnostics.shellSteps++;
      if (fraction >= 1 - this.eps) {
        fraction = 1 - this.eps;
        this.diagnostics.saturated++;
      }
      // E exp(−2 r dt) = E (1 − fraction)
      const r = fraction > 0 ? -Math.log(1 - fraction) / (2 * dt) : 0;
      if (r > this.diagnostics.maxRate) this.diagnostics.maxRate = r;
      for (let q = from; q < m; q++) rate[q] = r;
    }
  }

  damping() {
    return this.rate;
  }
}

/**
 * Oracle that applies the true *damping rate* r_truth(k) = L_truth(k)/(2 E_truth(k)), where both
 * come from the DNS. No division by the model energy appears, so the rate stays of the order of the
 * truth (about 1 here) instead of being pushed to a cap when the model shell is depleted.
 *
 * `scale` rescales the whole profile by one scalar so the model's total drain equals the true total;
 * without it the true rate is applied as measured.
 */
export class OracleRate3 implements Closure3 {
  readonly id: string;
  readonly diagnostics = { maxRate: 0, scale: 1, maxScale: 0, maxTruthRate: 0 };
  private readonly rate: Float64Array;
  private readonly ends: number[];
  private readonly truthRate: number[][];

  constructor(
    private readonly modes: Modes3,
    private readonly times: number[],
    loss: number[][],
    weight: number[][],
    private readonly scale: boolean,
    private readonly lossRows: number[][] = loss,
  ) {
    this.id = scale ? 'oracle-rate' : 'oracle-rate-raw';
    this.rate = new Float64Array(modes.count);
    this.ends = Array.from({ length: modes.K + 1 }, (_, k) => prefix3(modes, k));
    // weight(k) = 2 Σ k² |û|² = 2 E(k) ⟨k²⟩, so L/(2E) = L ⟨k²⟩ / weight with ⟨k²⟩ ≈ k².
    this.truthRate = loss.map((row, i) =>
      row.map((v, k) => (k > 0 && weight[i][k] > 0 ? (v * k * k) / weight[i][k] : 0)),
    );
    // The truth rate itself divides by the DNS shell energy, which can be negligible early on.
    this.diagnostics.maxTruthRate = Math.max(...this.truthRate.flat().map(Math.abs));
  }

  prepare(solver: Solver3, _dt: number) {
    const { modes, rate, ends } = this;
    const profile = interpolate(this.times, this.truthRate, solver.time);
    const target = interpolate(this.times, this.lossRows, solver.time);
    let m = 0;
    let modelDrain = 0;
    let trueDrain = 0;
    for (let k = 1; k <= modes.K; k++) {
      const from = m;
      m = ends[k];
      const energy = moments3(solver.state, modes, m, from).energy;
      modelDrain += 2 * Math.max(0, profile[k]) * energy;
      trueDrain += Math.max(0, target[k] ?? 0);
    }
    const factor = this.scale ? (modelDrain > 0 ? trueDrain / modelDrain : 0) : 1;
    this.diagnostics.scale = factor;
    if (factor > this.diagnostics.maxScale) this.diagnostics.maxScale = factor;
    m = 0;
    for (let k = 1; k <= modes.K; k++) {
      const from = m;
      m = ends[k];
      const r = Math.max(0, profile[k]) * factor;
      if (r > this.diagnostics.maxRate) this.diagnostics.maxRate = r;
      for (let q = from; q < m; q++) rate[q] = r;
    }
  }

  damping() {
    return this.rate;
  }
}
