import { moments3, type Closure3, type Solver3 } from './solver3';
import { prefix3, type Modes3 } from './spectral3';

/**
 * A deployable layer whose radial *shape* is a fixed template learned once from the time-averaged
 * true subgrid loss of a design case, while its *magnitude* is set by the model's own state.
 *
 * This separates two questions that OracleDrain3 conflates:
 *   - oracle: r(k) = L_truth(k,t) / (2 E_model(k)) — instantaneous, per shell, exact;
 *   - template: a smooth time-averaged shape, with the total drain taken from the model's own
 *     flux, so no truth is needed at run time.
 *
 * `shape[k]` is normalised to sum 1 over k = 1..K. Two ways to place it:
 *   - 'drain': the drain of shell k is Λ·shape[k], i.e. r(k) = Λ·shape[k] / (2 E_model(k));
 *   - 'rate' : r(k) ∝ shape[k] directly, rescaled so the total drain is Λ.
 *
 * Λ is the energy flux the model itself carries into the layer, measured at `window`·K, smoothed
 * over `memory` eddy times. Negative template entries (net backscatter) are clamped to zero.
 */
export class ProfileTemplate3 implements Closure3 {
  readonly id: string;
  /** Total drain the closure is currently applying, an energy rate. */
  target = 0;
  private readonly rate: Float64Array;
  private readonly ends: number[];
  private readonly shape: number[];
  private flux = NaN;

  constructor(
    private readonly modes: Modes3,
    shape: number[],
    private readonly mode: 'drain' | 'rate' = 'drain',
    private readonly window = 0.65,
    private readonly memory = 4,
    private readonly cap = 200,
    /**
     * Diagnostic only: impose the total drain from a truth time series instead of the model's own
     * flux. Completes the 2x2 of shape (instantaneous / mean) x magnitude (truth / model).
     */
    private readonly truthTotal?: { times: number[]; values: number[] },
  ) {
    this.id = `template-${mode}`;
    this.rate = new Float64Array(modes.count);
    this.ends = Array.from({ length: modes.K + 1 }, (_, k) => prefix3(modes, k));
    const K = modes.K;
    const raw = Array.from({ length: K + 1 }, (_, k) => Math.max(0, shape[k] ?? 0));
    const sum = raw.reduce((a, b) => a + b, 0);
    this.shape = sum > 0 ? raw.map((v) => v / sum) : raw;
  }

  prepare(solver: Solver3, dt: number) {
    const { modes, rate, ends, shape, cap } = this;
    const K = modes.K;
    const w = Math.max(1, Math.min(K - 1, Math.round(this.window * K)));
    // Outward energy flux through w, from the model's own nonlinear transfer.
    let gained = 0;
    for (let m = 0; m < ends[w]; m++) gained += solver.transfer[m];
    const flux = -gained;
    const rms = Math.sqrt(2 * moments3(solver.state, modes).enstrophy);
    if (!(rms > 0) || !Number.isFinite(flux)) {
      rate.fill(0);
      this.target = 0;
      return;
    }
    if (Number.isNaN(this.flux)) this.flux = flux;
    else this.flux += (1 - Math.exp((-dt * rms) / this.memory)) * (flux - this.flux);
    let total = Math.max(0, this.flux);
    if (this.truthTotal) {
      const { times, values } = this.truthTotal;
      let i = 0;
      while (i < times.length - 2 && times[i + 1] < solver.time) i++;
      const t0 = times[i];
      const t1 = times[Math.min(i + 1, times.length - 1)];
      const w = t1 > t0 ? Math.min(1, Math.max(0, (solver.time - t0) / (t1 - t0))) : 0;
      total = Math.max(0, values[i] + w * ((values[Math.min(i + 1, values.length - 1)] ?? values[i]) - values[i]));
    }
    this.target = total;

    const energy = new Float64Array(K + 1);
    for (let k = 1; k <= K; k++) energy[k] = moments3(solver.state, modes, ends[k], ends[k - 1]).energy;

    if (this.mode === 'drain') {
      let m = 0;
      for (let k = 1; k <= K; k++) {
        const from = m;
        m = ends[k];
        const want = total * shape[k];
        const r = energy[k] > 1e-12 ? Math.min(cap, want / (2 * energy[k])) : 0;
        for (let q = from; q < m; q++) rate[q] = r;
      }
      rate[0] = 0;
      return;
    }
    // 'rate': place the template as a rate profile, then rescale to the same total drain.
    let m = 0;
    let drained = 0;
    for (let k = 1; k <= K; k++) {
      const from = m;
      m = ends[k];
      for (let q = from; q < m; q++) rate[q] = shape[k];
      drained += 2 * shape[k] * energy[k];
    }
    rate[0] = 0;
    const scale = drained > 1e-12 ? Math.min(cap, total / drained) : 0;
    for (let q = 0; q < rate.length; q++) rate[q] *= scale;
  }

  damping() {
    return this.rate;
  }
}

/** Time-averaged true loss profile of one case at one cutoff, clamped at zero and normalised. */
export function meanLossShape(rows: { cuts: { K: number; loss: number[] }[] }[], K: number) {
  const sum = new Array<number>(K + 1).fill(0);
  let count = 0;
  for (const row of rows) {
    const cut = row.cuts.find((c) => c.K === K);
    if (!cut) continue;
    for (let k = 1; k <= K; k++) sum[k] += Math.max(0, cut.loss[k] ?? 0);
    count++;
  }
  if (count === 0) throw new Error(`no truth rows at K=${K}`);
  const mean = sum.map((v) => v / count);
  const total = mean.reduce((a, b) => a + b, 0);
  return { shape: mean.map((v) => (total > 0 ? v / total : 0)), mean, count };
}
