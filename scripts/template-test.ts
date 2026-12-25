// Does a *deployable* layer shaped by the true loss profile help, when the oracle does not?
//
// The shape is a time-averaged template learned once from a design case; the magnitude comes from
// the model's own flux, so no truth is used at run time. Held-out cases never inform the template.
//
// Usage: node --import tsx scripts/template-test.ts [n] [design]
import { readFileSync, writeFileSync } from 'node:fs';
import { closure3 } from '../src/lib/turbulence/closures3';
import { OracleDrain3 } from '../src/lib/turbulence/oracle';
import { Solver3, spectrum3, type Closure3, type Vec3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';
import { ProfileTemplate3, meanLossShape } from '../src/lib/turbulence/template';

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
const design = process.argv[3] ?? 'iso-1';
const K = Math.floor(n / 3);
const modes = modes3(K);
const width = 2 * prefix3(modes3(STORED), STORED);

type Truth = { rows: { time: number; cuts: { K: number; loss: number[] }[] }[] };
const truth = (id: string) => JSON.parse(readFileSync(`results/subgrid/${id}.json`, 'utf8')) as Truth;
const template = meanLossShape(truth(design).rows, K);

function frames(id: string) {
  const raw = readFileSync(`data/3d/subgrid-${id}.bin`);
  const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  return (f: number) => [0, 1, 2].map((c) =>
    Float64Array.from(record.subarray((f * 3 + c) * width, (f * 3 + c) * width + 2 * modes.count))) as Vec3;
}

function run(id: string, label: string, make: () => Closure3 | null) {
  const { viscosity, span, score } = CASES[id];
  const frame = frames(id);
  const solver = new Solver3({ n, K, flow: { viscosity }, closure: make() });
  solver.setState(frame(0));
  const near = prefix3(modes, 0.75 * K);
  let out: Record<string, number> | null = null;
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
    const total = (s: Float64Array) => s.reduce((a, b) => a + b, 0);
    // Share of the model's own drain placed below the absorbing layer, the diagnostic of
    // docs/radial-mismatch.md, measured on the running model rather than on the truth field.
    const rate = solver.closure?.damping();
    let drainLow = 0;
    let drainAll = 0;
    if (rate) {
      const cut = Math.floor(0.85 * K);
      for (let m = 1; m < modes.count; m++) {
        let energy = 0;
        for (let c = 0; c < 3; c++) energy += solver.state[c][2 * m] ** 2 + solver.state[c][2 * m + 1] ** 2;
        const loss = 2 * rate[m] * energy;
        drainAll += loss;
        if (Math.sqrt(modes.k2[m]) <= cut) drainLow += loss;
      }
    }
    out = {
      error: Math.sqrt(difference / norm),
      spectrumError: Math.sqrt(spectral / K),
      energy: total(model) / total(exact),
      tail: total(model.subarray(Math.ceil(0.75 * K))) / total(exact.subarray(Math.ceil(0.75 * K))),
      drainBelowShare: drainAll > 0 ? drainLow / drainAll : 0,
    };
  }
  if (!out) throw new Error(`${id}/${label} did not reach t=${score} (finite=${solver.isFinite()})`);
  return { case: id, n, K, closure: label, ...out };
}

const rows: object[] = [];
for (const id of Object.keys(CASES)) {
  const held = id !== design;
  const t = truth(id);
  const times = t.rows.map((r) => r.time);
  const loss = t.rows.map((r) => r.cuts.find((c) => c.K === K)!.loss);
  const variants: [string, () => Closure3 | null][] = [
    ['none', () => null],
    ['nrc', () => closure3('nrc', K, n)],
    ['template-drain', () => new ProfileTemplate3(modes, template.shape, 'drain')],
    ['template-rate', () => new ProfileTemplate3(modes, template.shape, 'rate')],
    ['oracle', () => new OracleDrain3(modes, times, loss)],
    // Full cross: placement (drain / rate) x magnitude source (model / truth-varying / truth-constant).
    ...(['drain', 'rate'] as const).flatMap((place) => {
      const totals = loss.map((row) => row.reduce((x, y) => x + Math.max(0, y), 0));
      const mean = totals.reduce((x, y) => x + y, 0) / totals.length;
      return [
        [`x-${place}-truth`, () => new ProfileTemplate3(modes, template.shape, place, 0.65, 4, 200, { times, values: totals })],
        [`x-${place}-const`, () => new ProfileTemplate3(modes, template.shape, place, 0.65, 4, 200, { times, values: totals.map(() => mean) })],
      ] as [string, () => Closure3 | null][];
    }),
  ];
  for (const [label, make] of variants) {
    const row = { ...run(id, label, make), heldOut: held, design };
    rows.push(row);
    const r = row as unknown as Record<string, number>;
    console.log(`${id.padEnd(7)} ${label.padEnd(15)} err ${(100 * r.error).toFixed(1)}%  spec ${r.spectrumError.toFixed(2)}  E ${r.energy.toFixed(2)}  tail ${r.tail.toFixed(2)}  below ${(100 * r.drainBelowShare).toFixed(0)}%${held ? '' : '  [design]'}`);
  }
}
writeFileSync(`results/template-test-n${n}-${design}.json`, JSON.stringify({
  case: 'template-test', n, K, design, template: template.shape, templateSamples: template.count, rows,
}, null, 1));
