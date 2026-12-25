// Reproduces src/modules/turbulence/benchmark.json and the figures quoted in
// docs/turbulence.md. Usage: node --import tsx scripts/turbulence-benchmark.ts …
//
//   truth <flow> <seed>            512² DNS record
//   limit <flow> <seed>            the DNS restarted without its unresolved modes
//   run <flow>:<seeds> …           score every closure, one process per flow
//   score <flow>:<seeds>           print the scores of one flow only
//   check <flow> <seed>            error of the 512² record against a 1024² run
//   sensitivity <flow>:<seeds> …   effect of changing the NRC design constants
//   stability                      300 time units, with and without viscosity
//
// DNS records live in $TURBULENCE_DATA (default data/dns, which is committed).
import { fork } from 'node:child_process';
import { existsSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import {
  DualBalanceClosure, DynamicSmagorinskyClosure, HyperviscosityClosure, JansenHeldClosure, LeithClosure, NRC_DESIGN,
  NonReflectingClosure, type NrcDesign,
} from '../src/lib/turbulence/closures';
import { FLOWS, compare, horizon, spectralAmplitude, type FlowCase, type FlowId } from '../src/lib/turbulence/experiments';
import { VorticitySolver, randomVorticity, type Closure } from '../src/lib/turbulence/solver';
import { energySpectrum, invariants, modeTable, prefixCount } from '../src/lib/turbulence/spectral';

const DATA = process.env.TURBULENCE_DATA ?? 'data/dns';
const OUTPUT = 'src/modules/turbulence/benchmark.json';
const INTERVAL = 0.25;
const RECORD = 10;
const STORED = modeTable(64);
const FRAME = 2 * STORED.count;
const DNS = { K: 170, n: 512 };
const DNS_CFL = 1.4;
const GRIDS = [{ n: 64, K: 21, evalK: 20 }, { n: 128, K: 42, evalK: 32 }];
const RATES = [1, 3, 10, 30, 100];

const mean = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;
const standardError = (a: number[]) => {
  const m = mean(a);
  return Math.sqrt(a.reduce((x, y) => x + (y - m) ** 2, 0) / (a.length - 1) / a.length);
};
const round = (x: number, digits = 4) => (Number.isFinite(x) ? Number(x.toFixed(digits)) : null);
const percent = (x: number) => `${x > 0 ? '+' : ''}${(100 * x).toFixed(1)}%`;
const file = (flow: string, seed: number, tag: string) => join(DATA, `${flow}-${seed}-${tag}`);

function load(path: string) {
  if (!existsSync(path)) throw new Error(`${path} is missing; run the truth command first`);
  const raw = readFileSync(path);
  return new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
}

/** Resolved part (|k| ≤ 64) of frame `index` of a DNS record. */
const frameOf = (record: Float64Array, index: number) => record.subarray(index * FRAME, (index + 1) * FRAME);

function makeTruth(flow: FlowCase, seed: number) {
  mkdirSync(DATA, { recursive: true });
  const K = 85;
  let w = randomVorticity(seed * 101 + 7, K, flow.peak, flow.energy);
  if (flow.spinUp > 0) {
    // Only used to reach the large-scale statistical state cheaply.
    const spin = new VorticitySolver({ flow: flow.flow, K, n: 256, closure: new HyperviscosityClosure(K, 30) });
    spin.setState(w);
    for (let t = 0; t < flow.spinUp; t += INTERVAL) spin.advance(INTERVAL, DNS_CFL);
    w = spin.state;
  }
  const dns = new VorticitySolver({ flow: flow.flow, ...DNS });
  dns.setState(w);
  for (let t = 0; t < flow.settle; t += INTERVAL) dns.advance(INTERVAL, DNS_CFL);
  writeFileSync(file(flow.id, seed, 'full.bin'), new Uint8Array(dns.state.slice().buffer));
  const frames = RECORD / INTERVAL + 1;
  const record = new Float64Array(frames * FRAME);
  for (let f = 0; f < frames; f++) {
    if (f > 0) dns.advance(INTERVAL, DNS_CFL);
    record.set(dns.state.subarray(0, FRAME), f * FRAME);
  }
  writeFileSync(file(flow.id, seed, 'truth.bin'), new Uint8Array(record.buffer));
}

/** Valid time of the DNS itself when it only knows the modes |k| ≤ cut. */
function makeLimit(flow: FlowCase, seed: number) {
  const start = load(file(flow.id, seed, 'full.bin'));
  const truth = load(file(flow.id, seed, 'truth.bin'));
  const count = prefixCount(STORED, 32);
  const result = Object.fromEntries([42, 63].map((cut) => {
    const dns = new VorticitySolver({ flow: flow.flow, ...DNS });
    dns.setState(start.subarray(0, 2 * prefixCount(dns.table, cut)));
    const series = [1];
    while (series[series.length - 1] >= 0.9 && series.length <= flow.span / INTERVAL) {
      dns.advance(INTERVAL, DNS_CFL);
      series.push(compare(dns.state, frameOf(truth, series.length), count).correlation);
    }
    return [cut, horizon(series, INTERVAL, 0.9)];
  }));
  writeFileSync(file(flow.id, seed, 'limit.json'), JSON.stringify(result));
  console.log(flow.id, seed, result);
}

/** Restarts from the same state at twice the resolution. */
function check(flow: FlowCase, seed: number) {
  const truth = load(file(flow.id, seed, 'truth.bin'));
  const fine = new VorticitySolver({ flow: flow.flow, K: 341, n: 1024 });
  fine.setState(load(file(flow.id, seed, 'full.bin')));
  const frames = flow.lead / INTERVAL;
  for (let f = 1; f <= frames; f++) fine.advance(INTERVAL, DNS_CFL);
  const { error } = compare(frameOf(truth, frames), fine.state, prefixCount(STORED, 32));
  console.log(`${flow.id} ${seed}: 512² differs from 1024² by ${(100 * error).toFixed(2)}% at t = ${flow.lead}`);
}

/** The DNS information the published closures need. */
function amplitudeOf(flow: FlowCase, seeds: number[]) {
  const table = modeTable(DNS.K);
  const from = (flow.flow.forcing?.wavenumber ?? flow.peak) + 4;
  return mean(seeds.map((seed) => spectralAmplitude(load(file(flow.id, seed, 'full.bin')), table, flow.flow.viscosity, from, 48)));
}

interface Method {
  id: string;
  K: number;
  /** Initial modes beyond this wavenumber are removed. */
  initialCut?: number;
  closure: () => Closure | null;
}

function methodsFor(flow: FlowCase, n: number, K: number, amplitude: number): Method[] {
  const wide = n / 2 - 1;
  const forced: Method[] = flow.flow.forcing
    ? [{ id: 'dual-balance', K, closure: () => new DualBalanceClosure(K, flow.flow) }]
    : [];
  return [
    { id: 'none', K, closure: () => null },
    { id: 'dynamic-smagorinsky', K, closure: () => new DynamicSmagorinskyClosure(K, n) },
    ...forced,
    { id: 'leith', K, closure: () => new LeithClosure(K, amplitude) },
    { id: 'jansen-held', K, closure: () => new JansenHeldClosure(K, amplitude) },
    { id: 'nrc', K, closure: () => new NonReflectingClosure(K) },
    { id: 'nrc-wide', K: wide, closure: () => new NonReflectingClosure(wide) },
    { id: 'nrc-wide-same-start', K: wide, initialCut: K, closure: () => new NonReflectingClosure(wide) },
    { id: 'jansen-held-wide', K: wide, closure: () => new JansenHeldClosure(wide, amplitude) },
  ];
}

const hyperviscosity = (id: string, K: number, rate: number): Method => ({
  id, K, closure: () => new HyperviscosityClosure(K, rate),
});

function launch(flow: FlowCase, truth: Float64Array, origin: number, n: number, method: Method) {
  const solver = new VorticitySolver({ flow: flow.flow, K: method.K, n, closure: method.closure() });
  const cut = Math.min(method.K, method.initialCut ?? method.K);
  solver.setState(frameOf(truth, origin).subarray(0, 2 * prefixCount(STORED, cut)));
  return solver;
}

function score(flow: FlowCase, seeds: number[], n: number, evalK: number, method: Method) {
  const count = prefixCount(STORED, evalK);
  const table = modeTable(evalK);
  const frames = flow.span / INTERVAL;
  const [t90, first, errors, energy, enstrophy]: number[][] = [[], [], [], [], []];
  const model = new Float64Array(evalK + 1);
  const reference = new Float64Array(evalK + 1);
  const steps = { measured: 0, floor: 0, ceiling: 0 };
  let failures = 0;
  for (const seed of seeds) {
    const truth = load(file(flow.id, seed, 'truth.bin'));
    for (const start of flow.starts) {
      const origin = Math.round(start / INTERVAL);
      const solver = launch(flow, truth, origin, n, method);
      const series = [1];
      for (let f = 1; f <= frames && solver.isFinite(); f++) {
        solver.advance(INTERVAL);
        const target = frameOf(truth, origin + f);
        const s = compare(solver.state, target, count);
        series.push(s.correlation);
        if (Math.abs(f * INTERVAL - flow.lead) < 1e-9) errors.push(s.error);
        energySpectrum(solver.state, table, count).forEach((e, k) => (model[k] += e));
        energySpectrum(target, table, count).forEach((e, k) => (reference[k] += e));
      }
      if (!solver.isFinite()) {
        failures++;
        continue;
      }
      if (solver.closure instanceof NonReflectingClosure) {
        for (const key of ['measured', 'floor', 'ceiling'] as const) steps[key] += solver.closure.steps[key];
      }
      const a = invariants(solver.state, table, count);
      const b = invariants(frameOf(truth, origin + frames), table, count);
      energy.push(a.energy / b.energy - 1);
      enstrophy.push(a.enstrophy / b.enstrophy - 1);
      t90.push(horizon(series, INTERVAL, 0.9));
      if (start === 0) first.push(t90[t90.length - 1]);
    }
  }
  const taken = steps.measured + steps.floor + steps.ceiling;
  let spectral = 0;
  for (let k = 1; k <= evalK; k++) spectral += Math.log(model[k] / reference[k]) ** 2;
  return {
    errors,
    row: {
      id: method.id,
      K: method.K,
      samples: t90.length,
      failures,
      error: round(mean(errors)),
      errorSe: round(standardError(errors)),
      t90: round(mean(t90), 3),
      t90se: round(standardError(t90), 3),
      t90first: round(mean(first), 3),
      energyBias: round(mean(energy)),
      enstrophyBias: round(mean(enstrophy)),
      spectrumError: round(Math.sqrt(spectral / evalK), 3),
      /** Share of NRC steps on which the cascade speed sat at a bound. */
      floorShare: taken > 0 ? round(steps.floor / taken) : null,
      ceilingShare: taken > 0 ? round(steps.ceiling / taken) : null,
      /** Constant rate chosen for the tuned hyperviscosity. */
      rate: null as number | null,
      /** Initial states on which this method beats Jansen–Held. */
      wins: null as number | null,
      seconds: null as number | null,
    },
  };
}

interface Plan {
  id: FlowId;
  seeds: number[];
}

function scoreFlow({ id, seeds }: Plan) {
  const flow = FLOWS[id];
  const amplitude = amplitudeOf(flow, seeds);
  const grids = GRIDS.map(({ n, K, evalK }) => {
    if (flow.flow.forcing && flow.flow.forcing.wavenumber > K) throw new Error(`${id} is not resolved at K=${K}`);
    const evaluate = (method: Method) => {
      const result = score(flow, seeds, n, evalK, method);
      const r = result.row;
      console.log(`${id.padEnd(6)} ${n}² ${r.id.padEnd(25)} error ${r.error} ± ${r.errorSe}  T0.9 ${r.t90}  dE ${r.energyBias}  dZ ${r.enstrophyBias}  spectrum ${r.spectrumError}  floor ${r.floorShare}  ceiling ${r.ceilingShare}  failures ${r.failures}`);
      return result;
    };
    // The tuned baseline picks its rate on the evaluation samples themselves.
    const tune = (tunedId: string, cutoff: number) =>
      RATES.map((rate) => {
        const result = evaluate(hyperviscosity(`hyperviscosity-${rate}`, cutoff, rate));
        return { ...result, row: { ...result.row, id: tunedId, rate } };
      }).reduce((a, b) => ((b.row.error ?? Infinity) < (a.row.error ?? Infinity) ? b : a));
    const results = [
      ...methodsFor(flow, n, K, amplitude).map(evaluate),
      tune('hyperviscosity-tuned', K),
      tune('hyperviscosity-tuned-wide', n / 2 - 1),
    ];
    const reference = results.find((r) => r.row.id === 'jansen-held')!.errors;
    for (const { row, errors } of results) row.wins = errors.filter((e, i) => e < reference[i]).length;
    return { n, K, evalK, rows: results.map((r) => r.row) };
  });
  const limits = Object.fromEntries([42, 63].map((cut) => {
    const paths = seeds.map((s) => file(id, s, 'limit.json')).filter(existsSync);
    const values = paths.map((p) => (JSON.parse(readFileSync(p, 'utf8')) as Record<string, number>)[cut]);
    return [cut, values.length === seeds.length ? round(mean(values), 3) : null];
  }));
  return { id, seeds, lead: flow.lead, span: flow.span, amplitude: round(amplitude, 3)!, limits, grids };
}

function scoreInChild(plan: Plan) {
  return new Promise<ReturnType<typeof scoreFlow>>((resolve, reject) => {
    const child = fork(process.argv[1], ['score', `${plan.id}:${plan.seeds.join()}`]);
    child.once('message', (report) => resolve(report as ReturnType<typeof scoreFlow>));
    child.once('exit', (code) => reject(new Error(`Scoring ${plan.id} stopped with exit code ${code}`)));
  });
}

/** Seconds per time unit on one core, measured after everything else has finished. */
function cost(flow: FlowCase, truth: Float64Array, n: number, method: Method) {
  const solver = launch(flow, truth, 0, n, method);
  solver.advance(INTERVAL);
  const began = performance.now();
  for (let t = 0; t < 1; t += INTERVAL) solver.advance(INTERVAL);
  return (performance.now() - began) / 1000;
}

async function run(plans: Plan[]) {
  const flows = await Promise.all(plans.map(scoreInChild));
  for (const { id, seeds, amplitude, grids } of flows) {
    const truth = load(file(id, seeds[0], 'truth.bin'));
    for (const { n, K, rows } of grids) {
      const methods = new Map(methodsFor(FLOWS[id], n, K, amplitude).map((m) => [m.id, m]));
      cost(FLOWS[id], truth, n, methods.get('none')!);
      for (const row of rows) {
        const method = methods.get(row.id) ?? hyperviscosity(row.id, row.K, row.rate!);
        row.seconds = round(cost(FLOWS[id], truth, n, method), 3);
      }
    }
  }
  writeFileSync(OUTPUT, `${JSON.stringify({ design: NRC_DESIGN, dns: { ...DNS, viscosity: 1e-4 }, flows })}\n`);
  console.log(`wrote ${OUTPUT}`);
}

function sensitivity(plans: Plan[]) {
  const variants: [string, Partial<NrcDesign>][] = [
    ['p = 6', { order: 6 }],
    ['p = 12', { order: 12 }],
    ['ln(1/R) = 2', { attenuation: 2 }],
    ['ln(1/R) = 3', { attenuation: 3 }],
    ['ln(1/R) = 6', { attenuation: 6 }],
    ['ln(1/R) = 8', { attenuation: 8 }],
    ['ln(1/R) = 12', { attenuation: 12 }],
    ['window 0.45-0.65', { window: [0.45, 0.65] }],
    ['window 0.60-0.80', { window: [0.6, 0.8] }],
    ['memory 1', { memory: 1 }],
    ['memory 16', { memory: 16 }],
    ['floor 0.05', { floor: 0.05 }],
    ['floor 0.15', { floor: 0.15 }],
    ['no ceiling', { ceiling: Infinity }],
  ];
  for (const { id, seeds } of plans) {
    for (const K of [42, 63]) {
      const error = (design: Partial<NrcDesign>) =>
        score(FLOWS[id], seeds, 128, 32, { id: 'nrc', K, closure: () => new NonReflectingClosure(K, design) }).row.error!;
      const base = error({});
      const changes = variants.map(([label, design]) => `${label}: ${percent(error(design) / base - 1)}`);
      console.log(`${id} 128² K=${K} error ${base}; ${changes.join(', ')}`);
    }
  }
}

function stability() {
  for (const id of ['forced', 'small', 'beta'] as const) {
    for (const viscosity of [1e-4, 0]) {
      const flow = { ...FLOWS[id].flow, viscosity };
      const solver = new VorticitySolver({ flow, K: 31, n: 64, closure: new NonReflectingClosure(31) });
      solver.setState(randomVorticity(5, 31, 5, 0.5));
      let low = Infinity;
      let high = 0;
      for (let t = INTERVAL; t <= 300; t += INTERVAL) {
        solver.advance(INTERVAL);
        if (t <= 60) continue;
        const { energy } = invariants(solver.state, solver.table);
        low = Math.min(low, energy);
        high = Math.max(high, energy);
      }
      console.log(`${id} viscosity ${viscosity}: ${solver.isFinite() ? 'finite' : 'DIVERGED'}, energy ${low.toFixed(3)}-${high.toFixed(3)} for t > 60`);
    }
  }
}

const [command, ...args] = process.argv.slice(2);
const isFlow = (id: string): id is FlowId => Object.hasOwn(FLOWS, id);
const plans = args.flatMap((arg): Plan[] => {
  const [, id, seeds] = /^(\w+):(\d+(?:,\d+)*)$/.exec(arg) ?? [];
  return id && isFlow(id) ? [{ id, seeds: seeds.split(',').map(Number) }] : [];
});
const single = { truth: makeTruth, limit: makeLimit, check };
const many = {
  run,
  sensitivity,
  score: ([plan]: Plan[]) => {
    const report = scoreFlow(plan);
    process.send?.(report);
  },
};

if (command in single && isFlow(args[0]) && /^\d+$/.test(args[1])) {
  single[command as keyof typeof single](FLOWS[args[0]], Number(args[1]));
} else if (command in many && plans.length > 0 && plans.length === args.length) {
  void many[command as keyof typeof many](plans);
} else if (command === 'stability') {
  stability();
} else {
  console.error('usage: turbulence-benchmark.ts truth|limit|check <flow> <seed>');
  console.error('       turbulence-benchmark.ts run|score|sensitivity <flow>:<seed>,<seed>… …');
  console.error('       turbulence-benchmark.ts stability');
  console.error(`flows: ${Object.keys(FLOWS).join(', ')}`);
  process.exit(1);
}
