import { moments3, type Closure3, type Solver3 } from './solver3';
import { prefix3, type Modes3 } from './spectral3';

/**
 * Diagnostic closure that drains, in every shell, exactly the subgrid loss measured from the DNS
 * truth at the same time. It therefore matches both the radial distribution and the magnitude of
 * the true drain, which no deployable closure can do. Used only to test whether matching both is
 * sufficient for forecast accuracy.
 *
 * `loss[t][k]` is the true energy loss rate of shell k (negative = backscatter). With
 * `allowBackscatter` false, negative entries are clamped to zero (a pure drain).
 */
export class OracleDrain3 implements Closure3 {
  readonly id: string;
  private readonly rate: Float64Array;
  private readonly ends: number[];
  private readonly shell: Int32Array;

  constructor(
    private readonly modes: Modes3,
    private readonly times: number[],
    private readonly loss: number[][],
    private readonly allowBackscatter = false,
    private readonly cap = 200,
  ) {
    this.id = allowBackscatter ? 'oracle-backscatter' : 'oracle';
    this.rate = new Float64Array(modes.count);
    this.ends = Array.from({ length: modes.K + 1 }, (_, k) => prefix3(modes, k));
    this.shell = Int32Array.from(modes.k2, (v) => Math.min(modes.K, Math.ceil(Math.sqrt(v) - 1e-9)));
  }

  prepare(solver: Solver3, _dt: number) {
    const { modes, rate, ends, shell } = this;
    const t = solver.time;
    // Linear interpolation of the truth profile in time.
    let i = 0;
    while (i < this.times.length - 2 && this.times[i + 1] < t) i++;
    const t0 = this.times[i];
    const t1 = this.times[Math.min(i + 1, this.times.length - 1)];
    const w = t1 > t0 ? Math.min(1, Math.max(0, (t - t0) / (t1 - t0))) : 0;
    const a = this.loss[i];
    const b = this.loss[Math.min(i + 1, this.loss.length - 1)];
    const target = a.map((v, k) => v + w * ((b[k] ?? v) - v));
    let m = 0;
    for (let k = 1; k <= modes.K; k++) {
      const from = m;
      m = ends[k];
      const energy = moments3(solver.state, modes, m, from).energy;
      let want = target[k] ?? 0;
      if (!this.allowBackscatter && want < 0) want = 0;
      // 2 r E = want  ⇒  r = want / (2E); cap to keep the explicit integrator stable.
      const r = energy > 1e-12 ? Math.max(-this.cap, Math.min(this.cap, want / (2 * energy))) : 0;
      for (let q = from; q < m; q++) rate[q] = r;
    }
    void shell;
  }

  damping() {
    return this.rate;
  }
}
