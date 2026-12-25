// Why the 'drain' placement fails at 64^3 while 'rate' does not: it divides by the model's own
// shell energy, r = Lambda*shape/(2E), which explodes where the model has little energy and binds
// the rate cap. Diagnostic for docs/profile-template.md.
// Usage: node --import tsx scripts/template-cap.ts
import { writeFileSync } from 'node:fs';
import { readFileSync } from 'node:fs';
import { Solver3, type Vec3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';
import { ProfileTemplate3, meanLossShape } from '../src/lib/turbulence/template';
const n = Number(process.argv[2] ?? 64);
const K = Math.floor(n / 3), modes = modes3(K);
const truth = JSON.parse(readFileSync('results/subgrid/iso-1.json', 'utf8'));
const { shape } = meanLossShape(truth.rows, K);
const raw = readFileSync('data/3d/subgrid-iso-2.bin');
const rec = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
const width = 2 * prefix3(modes3(21), 21);
const frame = (f: number) => [0,1,2].map(c => Float64Array.from(rec.subarray((f*3+c)*width,(f*3+c)*width+2*modes.count))) as Vec3;
const rows: object[] = [];
const truthCase = JSON.parse(readFileSync('results/subgrid/iso-2.json', 'utf8'));
const tTimes = truthCase.rows.map((r: { time: number }) => r.time);
const tTotals = truthCase.rows.map((r: { cuts: { K: number; loss: number[] }[] }) =>
  r.cuts.find((c) => c.K === K)!.loss.reduce((a: number, b: number) => a + Math.max(0, b), 0));
for (const source of ['model', 'truth'] as const)
for (const mode of ['drain','rate'] as const) {
  const closure = new ProfileTemplate3(modes, shape, mode, 0.65, 4, 200,
    source === 'truth' ? { times: tTimes, values: tTotals } : undefined);
  const s = new Solver3({ n, K, flow: { viscosity: 0.004 }, closure });
  s.setState(frame(0));
  let capHits = 0, steps = 0, maxRate = 0;
  const orig = closure.prepare.bind(closure);
  closure.prepare = (solver, dt) => { orig(solver, dt); const r = closure.damping(); let mx = 0; for (const v of r) if (v > mx) mx = v; maxRate = Math.max(maxRate, mx); if (mx >= 199.9) capHits++; steps++; };
  for (let f = 1; f <= 4; f++) s.advance(0.5, 2, 0.04);
  const row = { case: 'iso-2', n, K, mode, source, steps, capHits, maxRate };
  rows.push(row);
  console.log(n, source, mode, 'steps', steps, 'capHits', capHits, 'maxRate', maxRate.toFixed(2));
}

writeFileSync(`results/template-cap-n${n}.json`, JSON.stringify({ case: 'template-cap', rows }, null, 1));
