// Recheck of the oracle verdict in docs/oracle-drain.md, which that document itself flags as open:
// "本文没有重做它的稳定积分版本，该结论待复核".
//
// OracleDrain3 converts the true shell loss into a rate, r = L/(2E_model), and caps it at 200. The
// cap binds on almost every step, so what is applied is not the true drain and the experiment does
// not test what it claims. Here the true drain is applied exactly, without any rate or cap: after
// each step shell k loses min(L(k,t)·dt, E_k) of energy by rescaling its modes. When L·dt exceeds
// the energy the coarse shell actually holds, the shell is emptied and the shortfall is recorded, so
// the run also reports how much of the true drain is *representable* on the coarse grid at all.
//
// Usage: node --import tsx scripts/oracle-exact.ts [n] [case…]
import { readFileSync, writeFileSync } from 'node:fs';
import { closure3 } from '../src/lib/turbulence/closures3';
import { Solver3, moments3, spectrum3, type Closure3, type Vec3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const INTERVAL = 0.5;
const STORED = 21;
const CASES: Record<string, { viscosity: number; span: number; score: number }> = {
  tgv: { viscosity: 1 / 1600, span: 10, score: 6 },
  'iso-1': { viscosity: 0.004, span: 5, score: 2 },
  'iso-2': { viscosity: 0.004, span: 5, score: 2 },
  'iso-3': { viscosity: 0.004, span: 5, score: 2 },
  'thin-4': { viscosity: 0.002, span: 5, score: 2 },
  'thin-5': { viscosity: 0.002, span: 5, score: 2 },
};
const n = Number(process.argv[2] ?? 32);
const wanted = process.argv.slice(3);
const ids = wanted.length ? wanted : ['iso-1', 'iso-2', 'iso-3', 'thin-4', 'tgv'];
const K = Math.floor(n / 3);
const modes = modes3(K);
const width = 2 * prefix3(modes3(STORED), STORED);
const ends = Array.from({ length: K + 1 }, (_, k) => prefix3(modes, k));
const shellOf = Int32Array.from(modes.k2, (v) => Math.min(K, Math.ceil(Math.sqrt(v) - 1e-9)));

type Truth = { rows: { time: number; cuts: { K: number; loss: number[] }[] }[] };
const truthOf = (id: string) => JSON.parse(readFileSync(`results/subgrid/${id}.json`, 'utf8')) as Truth;

/** True shell loss at time t, linearly interpolated, negative entries clamped to zero. */
function lossAt(rows: Truth['rows'], t: number) {
  let i = 0;
  while (i < rows.length - 2 && rows[i + 1].time < t) i++;
  const a = rows[i].cuts.find((c) => c.K === K)?.loss ?? [];
  const b = rows[Math.min(i + 1, rows.length - 1)].cuts.find((c) => c.K === K)?.loss ?? a;
  const t0 = rows[i].time;
  const t1 = rows[Math.min(i + 1, rows.length - 1)].time;
  const w = t1 > t0 ? Math.min(1, Math.max(0, (t - t0) / (t1 - t0))) : 0;
  return Array.from({ length: K + 1 }, (_, k) => Math.max(0, (a[k] ?? 0) + w * ((b[k] ?? 0) - (a[k] ?? 0))));
}

function frames(id: string) {
  const raw = readFileSync(`data/3d/subgrid-${id}.bin`);
  const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  return (f: number) => [0, 1, 2].map((c) =>
    Float64Array.from(record.subarray((f * 3 + c) * width, (f * 3 + c) * width + 2 * modes.count))) as Vec3;
}

interface Outcome {
  error: number; spectrumError: number; finite: boolean;
  requested: number; applied: number; emptiedShells: number; steps: number;
}

/** Removes exactly `want[k]` of energy from shell k by rescaling; returns what could not be removed. */
function drainExactly(solver: Solver3, want: number[]) {
  let requested = 0;
  let applied = 0;
  let emptied = 0;
  for (let k = 1; k <= K; k++) {
    const from = ends[k - 1];
    const to = ends[k];
    const energy = moments3(solver.state, modes, to, from).energy;
    requested += want[k];
    const take = Math.min(want[k], energy);
    applied += take;
    if (want[k] > energy && want[k] > 0) emptied++;
    if (energy <= 0 || take <= 0) continue;
    const factor = Math.sqrt(Math.max(0, 1 - take / energy));
    for (let m = from; m < to; m++) for (const u of solver.state) { u[2 * m] *= factor; u[2 * m + 1] *= factor; }
  }
  return { requested, applied, emptied };
}

function run(id: string, label: string, closure: Closure3 | null, oracle: boolean): Outcome {
  const { viscosity, span, score } = CASES[id];
  const rows = truthOf(id).rows;
  const frame = frames(id);
  const solver = new Solver3({ n, K, flow: { viscosity }, closure });
  solver.setState(frame(0));
  let requested = 0;
  let applied = 0;
  let emptied = 0;
  let steps = 0;
  let outcome: Outcome | null = null;
  while (solver.time < score - 1e-9 && solver.isFinite()) {
    const limit = Math.min(0.04, 2 / Math.max(1e-9, solver.maxSpeed() * K));
    solver.dt = Math.min(limit, score - solver.time);
    solver.step();
    steps++;
    if (oracle) {
      const want = lossAt(rows, solver.time).map((v) => v * solver.dt);
      const done = drainExactly(solver, want);
      requested += done.requested;
      applied += done.applied;
      emptied += done.emptied;
    }
    if (Math.abs(solver.time - score) < 1e-9) {
      const target = frame(Math.round(score / INTERVAL));
      const near = prefix3(modes, 0.75 * K);
      let difference = 0;
      let norm = 0;
      for (let c = 0; c < 3; c++) for (let i = 2; i < 2 * near; i++) {
        difference += (solver.state[c][i] - target[c][i]) ** 2;
        norm += target[c][i] ** 2;
      }
      const model = spectrum3(solver.state, modes);
      const exact = spectrum3(target, modes);
      let spectral = 0;
      for (let k = 1; k <= K; k++) spectral += Math.log(model[k] / exact[k]) ** 2;
      outcome = {
        error: Math.sqrt(difference / norm), spectrumError: Math.sqrt(spectral / K),
        finite: solver.isFinite(), requested, applied, emptiedShells: emptied, steps,
      };
    }
  }
  if (!outcome) throw new Error(`${id}/${label} never reached t=${score} (finite=${solver.isFinite()})`);
  return outcome;
}

const results: object[] = [];
for (const id of ids) {
  for (const [label, closure, oracle] of [
    ['none', null, false],
    ['nrc', closure3('nrc', K, n), false],
    ['oracle-exact', null, true],
  ] as [string, Closure3 | null, boolean][]) {
    const began = performance.now();
    const r = run(id, label, closure, oracle);
    results.push({ case: id, n, K, label, ...r, representable: r.requested > 0 ? r.applied / r.requested : null, seconds: (performance.now() - began) / 1000 });
    process.stderr.write(`${id} ${label} error ${r.error.toFixed(3)} spec ${r.spectrumError.toFixed(2)} representable ${r.requested > 0 ? (100 * r.applied / r.requested).toFixed(1) + '%' : '-'} emptied ${r.emptiedShells}\n`);
  }
}
writeFileSync(`results/oracle-exact-n${n}.json`, JSON.stringify({ n, K, results }, null, 1));
