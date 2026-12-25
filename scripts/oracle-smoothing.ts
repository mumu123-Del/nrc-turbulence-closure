// Where on the ladder from "instantaneous exact drain" to "smooth mean template" does the forecast
// degrade? The oracle (docs/oracle-drain.md) is worse than NRC everywhere; the mean-shape template
// (docs/profile-template.md) fixes the spectrum. This varies only the *temporal* smoothing of the
// truth loss, keeping the radial distribution exact at every instant.
//
// Usage: node --import tsx scripts/oracle-smoothing.ts [n]
import { readFileSync, writeFileSync } from 'node:fs';
import { closure3 } from '../src/lib/turbulence/closures3';
import { OracleDrain3 } from '../src/lib/turbulence/oracle';
import { Solver3, spectrum3, type Closure3, type Vec3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const INTERVAL = 0.5;
const STORED = 21;
const CASES: Record<string, { viscosity: number; span: number; score: number }> = {
  tgv: { viscosity: 1 / 1600, span: 10, score: 6 },
  'iso-2': { viscosity: 0.004, span: 5, score: 2 },
  'thin-4': { viscosity: 0.002, span: 5, score: 2 },
};
const n = Number(process.argv[2] ?? 32);
const K = Math.floor(n / 3);
const modes = modes3(K);
const width = 2 * prefix3(modes3(STORED), STORED);
type Truth = { rows: { time: number; cuts: { K: number; loss: number[] }[] }[] };

/** Moving average of the truth loss over +-window model time units. */
function smooth(times: number[], loss: number[][], window: number) {
  if (window <= 0) return loss;
  return times.map((t, i) => {
    const near = times.map((s, j) => [s, j] as const).filter(([s]) => Math.abs(s - t) <= window);
    return loss[i].map((_, k) => near.reduce((a, [, j]) => a + (loss[j][k] ?? 0), 0) / near.length);
  });
}

const rows: object[] = [];
for (const id of Object.keys(CASES)) {
  const { viscosity, span, score } = CASES[id];
  const truth = JSON.parse(readFileSync(`results/subgrid/${id}.json`, 'utf8')) as Truth;
  const times = truth.rows.map((r) => r.time);
  const loss = truth.rows.map((r) => r.cuts.find((c) => c.K === K)!.loss);
  const raw = readFileSync(`data/3d/subgrid-${id}.bin`);
  const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const frame = (f: number) => [0, 1, 2].map((c) =>
    Float64Array.from(record.subarray((f * 3 + c) * width, (f * 3 + c) * width + 2 * modes.count))) as Vec3;
  const near = prefix3(modes, 0.75 * K);
  const variants: [string, () => Closure3 | null][] = [
    ['nrc', () => closure3('nrc', K, n)],
    ...[0, 0.5, 1, 2, 4].map((w) => [`oracle-w${w}`, () => new OracleDrain3(modes, times, smooth(times, loss, w))] as [string, () => Closure3 | null]),
  ];
  for (const [label, make] of variants) {
    const solver = new Solver3({ n, K, flow: { viscosity }, closure: make() });
    solver.setState(frame(0));
    for (let f = 1; f <= span / INTERVAL && solver.isFinite(); f++) {
      solver.advance(INTERVAL, 2, 0.04);
      if (Math.abs(solver.time - score) > 1e-6) continue;
      const target = frame(f);
      let difference = 0;
      let norm = 0;
      for (let c = 0; c < 3; c++) for (let i = 0; i < 2 * near; i++) {
        difference += (solver.state[c][i] - target[c][i]) ** 2;
        norm += target[c][i] ** 2;
      }
      const model = spectrum3(solver.state, modes);
      const exact = spectrum3(target, modes);
      let spectral = 0;
      for (let k = 1; k <= K; k++) spectral += Math.log(model[k] / exact[k]) ** 2;
      const row = { case: id, n, K, closure: label, error: Math.sqrt(difference / norm), spectrumError: Math.sqrt(spectral / K) };
      rows.push(row);
      console.log(`${id.padEnd(7)} ${label.padEnd(12)} err ${(100 * row.error).toFixed(1)}%  spec ${row.spectrumError.toFixed(2)}`);
    }
  }
}
writeFileSync(`results/oracle-smoothing-n${n}.json`, JSON.stringify({ case: 'oracle-smoothing', n, K, rows }, null, 1));
