// Guards the finding of docs/oracle-recheck.md: applying the true damping *rate* keeps the rate
// bounded, while converting the true *drain* into a model rate (1/E_model) does not.
// Run: node --import tsx scripts/oracle-recheck-regression.ts
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { OracleDrain3 } from '../src/lib/turbulence/oracle';
import { OracleExact3, OracleRate3 } from '../src/lib/turbulence/oracleStable';
import { Solver3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';
import type { Vec3 } from '../src/lib/turbulence/solver3';

const n = 32;
const K = Math.floor(n / 3);
const modes = modes3(K);
const truth = JSON.parse(readFileSync('results/subgrid/iso-1.json', 'utf8')) as {
  rows: { time: number; cuts: { K: number; loss: number[]; weight: number[] }[] }[];
};
const times = truth.rows.map((r) => r.time);
const cut = (r: { cuts: { K: number; loss: number[]; weight: number[] }[] }) => r.cuts.find((c) => c.K === K)!;
const loss = truth.rows.map((r) => cut(r).loss);
const weight = truth.rows.map((r) => cut(r).weight);

const raw = readFileSync('data/3d/subgrid-iso-1.bin');
const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
const width = 2 * prefix3(modes3(21), 21);
const initial = [0, 1, 2].map((c) =>
  Float64Array.from(record.subarray(c * width, c * width + 2 * modes.count))) as Vec3;

function run(closure: OracleDrain3 | OracleExact3 | OracleRate3) {
  const solver = new Solver3({ n, K, flow: { viscosity: 0.004 }, closure });
  solver.setState(initial);
  for (let t = 0.25; t <= 2 + 1e-9; t += 0.25) solver.advance(0.25, 2, 0.04);
  return { solver, diagnostics: (closure as { diagnostics?: Record<string, number> }).diagnostics };
}

const rate = run(new OracleRate3(modes, times, loss, weight, false));
const drain = run(new OracleDrain3(modes, times, loss));
const exact = run(new OracleExact3(modes, times, loss));

// The true rate is O(1); applying it directly must stay in that range.
assert.ok(rate.diagnostics!.maxRate < 20, `true-rate placement reached ${rate.diagnostics!.maxRate}`);
assert.ok(rate.solver.isFinite());
// Converting the true drain into a model rate hits the artificial cap.
const capped = Math.max(...drain.solver.closure!.damping());
assert.ok(capped >= 199, `1/E_model placement should saturate its cap, got ${capped}`);
// And asking for the exact drain is often impossible: the shell holds less than requested.
const fraction = exact.diagnostics!.saturated / exact.diagnostics!.shellSteps;
assert.ok(fraction > 0.05, `expected saturation, got ${fraction}`);
assert.ok(exact.diagnostics!.maxRate > 10 * rate.diagnostics!.maxRate);

console.log(JSON.stringify({
  trueRateMax: rate.diagnostics!.maxRate,
  drainCapReached: capped,
  exactSaturatedFraction: fraction,
  exactMaxRate: exact.diagnostics!.maxRate,
}));
console.log('oracle placement regression passed');
