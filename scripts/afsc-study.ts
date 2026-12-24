// Completes the AFSC study in two dimensions.
// Usage: node --import tsx scripts/afsc-study.ts …
//
//   scan <128|256|512> [μ]  forced DNS; time-mean spectrum and fluxes (drag μ defaults to 0.1)
//   les                    128² steady state of every closure against the 512² DNS
//   forecast <flow>        forecast error of the AFSC variants, same protocol as the benchmark
//
// Reads the DNS records in $TURBULENCE_DATA (default data/dns). Prints JSON lines.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { FluxBalanceClosure } from '../src/lib/turbulence/afsc';
import { DualBalanceClosure, NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS, compare, type FlowId } from '../src/lib/turbulence/experiments';
import { VorticitySolver, randomVorticity, type Closure, type FlowConfig } from '../src/lib/turbulence/solver';
import { energySpectrum, invariants, modeTable, prefixCount, spectralFlux } from '../src/lib/turbulence/spectral';

const DATA = process.env.TURBULENCE_DATA ?? 'data/dns';
const FORCED: FlowConfig = { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } };
// Resolution and viscosity change together, so that K ≈ 1.5 k_d throughout.
const SCAN: Record<string, { K: number; viscosity: number; spin: number; span: number }> = {
  128: { K: 42, viscosity: 1.6e-3, spin: 80, span: 120 },
  256: { K: 85, viscosity: 4e-4, spin: 60, span: 60 },
  512: { K: 170, viscosity: 1e-4, spin: 0, span: 12 },
};
const STORED = modeTable(64);
const FRAME = 2 * STORED.count;
const log = (text: string) => process.stderr.write(`${text}\n`);
const emit = (result: object) => console.log(JSON.stringify(result));
const mean = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;

function load(name: string) {
  const raw = readFileSync(join(DATA, name));
  return new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
}

/** D(k) = A·k^2α with constant parameters, the control of the original study. */
function fixedOrder(K: number, order: number, amplitude: number): Closure {
  const rate = modeTable(K).k2.map((k2) => amplitude * k2 ** order);
  return { id: 'fixed', damping: () => rate };
}

function scan(size: string, drag: number) {
  const { K, viscosity, span } = SCAN[size];
  // Weaker drag needs a proportionally longer spin-up.
  const spin = size === '512' ? 0 : Math.max(SCAN[size].spin, 4 / drag);
  if (size === '512' && drag !== FORCED.drag) throw new Error('The 512² record was spun up with μ = 0.1');
  const flow = { ...FORCED, viscosity, drag };
  const solver = new VorticitySolver({ flow, K, n: Number(size) });
  // The 512² run continues a record that was already spun up for 44 time units.
  solver.setState(size === '512' ? load('forced-2-full.bin') : randomVorticity(2, Math.min(K, 40), 4, 1));
  for (let t = 0; t < spin; t += 1) solver.advance(1);
  const { table } = solver;
  const jac = new Float64Array(solver.state.length);
  const shells = Math.floor(K) + 1;
  const sums = { spectrum: new Float64Array(shells), enstrophyFlux: new Float64Array(shells), energyFlux: new Float64Array(shells) };
  const energy: number[] = [];
  const enstrophy: number[] = [];
  let dissipation = 0;
  const samples = span / 0.25;
  for (let i = 0; i < samples; i++) {
    solver.advance(0.25);
    solver.jacobian(solver.state, jac, false);
    const flux = spectralFlux(solver.state, jac, table);
    const spectrum = energySpectrum(solver.state, table);
    for (let k = 0; k < shells; k++) {
      sums.spectrum[k] += spectrum[k] / samples;
      sums.enstrophyFlux[k] += flux.enstrophy[k] / samples;
      sums.energyFlux[k] += flux.energy[k] / samples;
    }
    const now = invariants(solver.state, table);
    energy.push(now.energy);
    enstrophy.push(now.enstrophy);
    for (let m = 0; m < table.count; m++) {
      dissipation += (2 * viscosity * table.k2[m] * (solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2)) / samples;
    }
    if (i % 20 === 19) log(`scan ${size} t=${solver.time.toFixed(1)} E=${now.energy.toFixed(3)} Z=${now.enstrophy.toFixed(2)}`);
  }
  const half = samples / 2;
  emit({
    case: 'scan', n: Number(size), K, viscosity, drag, averaged: span, spinUp: size === '512' ? 44 : spin,
    energy: mean(energy), enstrophy: mean(enstrophy),
    // Stationarity: the two halves of the averaging window.
    energyHalves: [mean(energy.slice(0, half)), mean(energy.slice(half))],
    dissipation, dissipationWavenumber: (dissipation / viscosity ** 3) ** (1 / 6),
    spectrum: Array.from(sums.spectrum), enstrophyFlux: Array.from(sums.enstrophyFlux), energyFlux: Array.from(sums.energyFlux),
  });
}

function les() {
  const K = 42;
  const count = prefixCount(STORED, K);
  // Time-mean spectrum of the 512² DNS: three records of ten time units each.
  const truth = new Float64Array(65);
  const reference = { energy: 0, enstrophy: 0 };
  let frames = 0;
  for (const seed of [2, 3, 4]) {
    const record = load(`forced-${seed}-truth.bin`);
    for (let f = 0; f < record.length / FRAME; f++, frames++) {
      const state = record.subarray(f * FRAME, f * FRAME + 2 * count);
      energySpectrum(state, STORED, count).forEach((e, k) => (truth[k] += e));
      const now = invariants(state, STORED, count);
      reference.energy += now.energy;
      reference.enstrophy += now.enstrophy;
    }
  }
  const start = load('forced-2-full.bin');
  const closures: [string, () => Closure | null][] = [
    ['none', () => null],
    ['fixed α=2, A=1e-3', () => fixedOrder(K, 2, 1e-3)],
    ['fixed α=2, A=1e-7', () => fixedOrder(K, 2, 1e-7)],
    ['dual-balance', () => new DualBalanceClosure(K, FORCED)],
    ['afsc-flux', () => new FluxBalanceClosure(K)],
    ['nrc', () => new NonReflectingClosure(K)],
  ];
  for (const [id, make] of closures) {
    const closure = make();
    const solver = new VorticitySolver({ flow: FORCED, K, n: 128, closure });
    solver.setState(start);
    const spectrum = new Float64Array(65);
    const totals = { energy: 0, enstrophy: 0 };
    let samples = 0;
    for (let t = 0.5; t <= 60 && solver.isFinite(); t += 0.5) {
      solver.advance(0.5);
      if (t <= 20) continue;
      energySpectrum(solver.state, STORED, count).forEach((e, k) => (spectrum[k] += e));
      const now = invariants(solver.state, STORED, count);
      totals.energy += now.energy;
      totals.enstrophy += now.enstrophy;
      samples++;
    }
    const ratio = (from: number, to: number) => {
      let sum = 0;
      for (let k = from; k <= to; k++) sum += Math.log((spectrum[k] / samples) / (truth[k] / frames));
      return Math.exp(sum / (to - from + 1));
    };
    let squared = 0;
    for (let k = 1; k <= K; k++) squared += Math.log((spectrum[k] / samples) / (truth[k] / frames)) ** 2;
    emit({
      case: 'les', closure: id, finite: solver.isFinite(),
      energy: totals.energy / samples / (reference.energy / frames),
      enstrophy: totals.enstrophy / samples / (reference.enstrophy / frames),
      spectrumError: Math.sqrt(squared / K), inertial: ratio(8, 28), tail: ratio(36, 42),
      order: closure instanceof FluxBalanceClosure || closure instanceof DualBalanceClosure ? closure.order : null,
      capped: closure instanceof FluxBalanceClosure ? closure.steps.capped / closure.steps.total : null,
    });
    log(`les ${id} done`);
  }
}

function forecast(id: FlowId) {
  const { flow, starts, lead } = FLOWS[id];
  const K = 42;
  const count = prefixCount(STORED, 32);
  const seeds = id === 'beta' ? [1, 2] : [2, 3, 4];
  const methods: [string, () => Closure | null][] = [
    ['fixed α=2, A=1e-7', () => fixedOrder(K, 2, 1e-7)],
    ...(flow.forcing ? [['dual-balance', () => new DualBalanceClosure(K, flow)] as [string, () => Closure]] : []),
    ['afsc-flux', () => new FluxBalanceClosure(K)],
    ['nrc', () => new NonReflectingClosure(K)],
  ];
  for (const [method, make] of methods) {
    const errors: number[] = [];
    let capped = 0;
    let steps = 0;
    for (const seed of seeds) {
      const truth = load(`${id}-${seed}-truth.bin`);
      for (const start of starts) {
        const origin = Math.round(start / 0.25);
        const closure = make();
        const solver = new VorticitySolver({ flow, K, n: 128, closure });
        solver.setState(truth.subarray(origin * FRAME, origin * FRAME + 2 * prefixCount(STORED, K)));
        for (let t = 0; t < lead - 1e-9; t += 0.25) solver.advance(0.25);
        const target = Math.round((start + lead) / 0.25);
        errors.push(compare(solver.state, truth.subarray(target * FRAME, (target + 1) * FRAME), count).error);
        if (closure instanceof FluxBalanceClosure) {
          capped += closure.steps.capped;
          steps += closure.steps.total;
        }
      }
    }
    const average = mean(errors);
    const deviation = Math.sqrt(errors.reduce((s, e) => s + (e - average) ** 2, 0) / (errors.length - 1) / errors.length);
    emit({ case: 'forecast', flow: id, method, samples: errors.length, error: average, standardError: deviation, capped: steps ? capped / steps : null });
  }
}

const [command, argument] = process.argv.slice(2);
if (command === 'scan' && argument in SCAN) scan(argument, Number(process.argv[4] ?? FORCED.drag));
else if (command === 'les') les();
else if (command === 'forecast' && Object.hasOwn(FLOWS, argument ?? '')) forecast(argument as FlowId);
else {
  console.error('usage: afsc-study.ts scan <128|256|512> [drag] | les | forecast <decay|forced|small|beta>');
  process.exit(1);
}
