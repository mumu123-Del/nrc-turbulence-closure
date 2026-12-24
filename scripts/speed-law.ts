// Tests the dimension-free speed law s = κ·√(K³E(K)) of src/lib/turbulence/speedlaw.ts.
// Usage: node --import tsx scripts/speed-law.ts …
//
//   stored                  Λ(k) = s_flux/ω_k from the time-mean 2-D spectra in results/afsc.json
//   live2d                  both estimates inside a running 128² forced simulation
//   hit <n>                 forced isotropic turbulence on n³, both estimates, time-averaged
//   tgv <n>                 Taylor–Green vortex on n³ through the transition, both estimates
//   forecast <flow> <estimator> [κ]   128² forecast error with the flux or the local estimator
//
// Λ = Π_I / (I(k)·ω_k) = C(k)^(−3/2). A dimension-free law predicts Λ ≈ κ = 0.5 in 2-D and 3-D alike.
import { readFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS, compare } from '../src/lib/turbulence/experiments';
import { KAPPA } from '../src/lib/turbulence/speedlaw';
import { modeTable, prefixCount } from '../src/lib/turbulence/spectral';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { CascadeClosure3, Solver3, moments3, spectrum3, type Closure3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const TAU = 2 * Math.PI;
const emit = (r: object) => console.log(JSON.stringify(r));
const log = (t: string) => process.stderr.write(`${t}\n`);
const mean = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;

function stored() {
  const { scan } = JSON.parse(readFileSync('results/afsc.json', 'utf8')) as {
    scan: { n: number; drag?: number; K: number; dissipationWavenumber: number; spectrum: number[]; enstrophyFlux: number[] }[];
  };
  for (const run of scan) {
    const top = Math.floor(run.dissipationWavenumber / 3);
    const lambda: number[] = [];
    for (let k = 8; k <= top; k++) lambda.push(run.enstrophyFlux[k] / (k ** 4.5 * run.spectrum[k] ** 1.5));
    if (lambda.length < 4) continue;
    emit({ case: 'stored', dimension: 2, n: run.n, drag: run.drag ?? 0.1, range: [8, top], lambda: mean(lambda), low: Math.min(...lambda), high: Math.max(...lambda), kappa: KAPPA });
  }
}

function live2d() {
  const flow = { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } };
  const raw = readFileSync('data/dns/forced-2-full.bin');
  const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  for (const K of [42, 63]) {
    const closure = new NonReflectingClosure(K);
    const solver = new VorticitySolver({ flow, K, n: 128, closure });
    solver.setState(start);
    const ratio: number[] = [];
    const slope: number[] = [];
    for (let t = 0.25; t <= 30; t += 0.25) {
      solver.advance(0.25);
      if (t > 10 && closure.estimates.flux > 0) {
        ratio.push(closure.estimates.local / closure.estimates.flux);
        slope.push(closure.estimates.slope);
      }
    }
    emit({ case: 'live2d', dimension: 2, K, ratio: mean(ratio), low: Math.min(...ratio), high: Math.max(...ratio), slope: mean(slope) });
  }
}

/** Keeps the energy of the shells |k| ≤ 2.5 fixed, a standard way to force isotropic turbulence. */
function pinLowModes(solver: Solver3, energy: number) {
  const low = prefix3(solver.modes, 2.5);
  const now = moments3(solver.state, solver.modes, low).energy;
  const factor = Math.sqrt(energy / now);
  for (const u of solver.state) for (let i = 0; i < 2 * low; i++) u[i] *= factor;
}

function hit(n: number) {
  const K = Math.floor(n / 3);
  const closure = new CascadeClosure3(modes3(K), {}, true);
  const viscosity = n >= 128 ? 0.006 : 0.012;
  const solver = new Solver3({ n, K, flow: { viscosity }, closure });
  const state = solver.state;
  let seed = 7;
  const random = () => ((seed = (seed * 1664525 + 1013904223) >>> 0) / 4294967296);
  const stop = prefix3(solver.modes, 8);
  for (let m = 1; m < stop; m++) {
    const k = Math.sqrt(solver.modes.k2[m]);
    for (const u of state) {
      u[2 * m] = (k * k * Math.exp(-((k / 3) ** 2))) * (random() - 0.5);
      u[2 * m + 1] = (k * k * Math.exp(-((k / 3) ** 2))) * (random() - 0.5);
    }
  }
  solver.project(state);
  const target = 0.5;
  pinLowModes(solver, target);
  const ratio: number[] = [];
  const slope: number[] = [];
  const spectrum = new Float64Array(K + 2);
  let samples = 0;
  const began = performance.now();
  for (let t = 1; t <= 60; t++) {
    solver.advance(0.5, 1.6, 0.05);
    pinLowModes(solver, target);
    if (t % 4 === 0) log(`hit ${n} t=${solver.time.toFixed(1)} E=${moments3(solver.state, solver.modes).energy.toFixed(3)} ratio=${(closure.estimates.local / closure.estimates.flux).toFixed(2)} ${((performance.now() - began) / 60000).toFixed(1)} min`);
    if (solver.time < 15) continue;
    if (closure.estimates.flux > 0) {
      ratio.push(closure.estimates.local / closure.estimates.flux);
      slope.push(closure.estimates.slope);
    }
    spectrum3(solver.state, solver.modes).forEach((e, k) => (spectrum[k] += e));
    samples++;
  }
  solver.measure();
  const dissipation = 2 * viscosity * moments3(solver.state, solver.modes).enstrophy;
  emit({
    case: 'hit', dimension: 3, n, K, viscosity, kEta: K * (viscosity ** 3 / dissipation) ** 0.25, ratio: mean(ratio), low: Math.min(...ratio), high: Math.max(...ratio),
    slope: mean(slope), spectrum: Array.from(spectrum, (e) => e / samples),
  });
}

/** Measures at several imaginary cutoffs at once, and damps nothing. */
class Observers implements Closure3 {
  readonly id = 'observers';
  readonly closures: CascadeClosure3[];
  private readonly none: Float64Array;
  /** `solverK` is the cutoff of the solver that carries the observers: the damping array must match it. */
  constructor(readonly cutoffs: number[], solverK: number) {
    this.closures = cutoffs.map((K) => new CascadeClosure3(modes3(K), {}, true));
    this.none = new Float64Array(modes3(solverK).count);
  }
  prepare(solver: Solver3, dt: number) {
    for (const closure of this.closures) closure.prepare(solver, dt);
  }
  damping() {
    return this.none;
  }
}

function tgv(n: number) {
  const K = Math.floor(n / 3);
  // Cutoffs at which the spectrum of the finest run is still in its inertial range.
  const cutoffs = n >= 128 ? [16, 20, 24, 30] : [K];
  const closure = new Observers(cutoffs, K);
  const solver = new Solver3({ n, K, flow: { viscosity: 1 / 1600 }, closure });
  const u = solver.physicalVelocity();
  const dx = TAU / n;
  for (let ix = 0; ix < n; ix++) for (let iy = 0; iy < n; iy++) for (let iz = 0; iz < n; iz++) {
    const j = (ix * n + iy) * n + iz;
    u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
    u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
    u[2][j] = 0;
  }
  solver.loadPhysical(u);
  const rows: object[] = [];
  for (let t = 1; t <= 28; t++) {
    solver.advance(0.5, 2, 0.04);
    solver.measure();
    const dissipation = 2 * solver.flow.viscosity * moments3(solver.state, solver.modes).enstrophy;
    const at = closure.closures.map((c, i) => ({ K: cutoffs[i], flux: c.estimates.flux, local: c.estimates.local, slope: c.estimates.slope }));
    rows.push({ time: solver.time, dissipation, at });
    if (t % 4 === 0) log(`tgv ${n} t=${solver.time.toFixed(1)} diss=${dissipation.toFixed(4)} ` + at.map((x) => `K${x.K}:${x.flux.toFixed(2)}/${x.local.toFixed(2)}`).join(' '));
  }
  emit({ case: 'tgv', dimension: 3, n, K, cutoffs, rows });
}

function forecast(id: keyof typeof FLOWS, estimator: 'flux' | 'local', kappa: number) {
  const { flow, starts, lead } = FLOWS[id];
  const stored = modeTable(64);
  const frame = 2 * stored.count;
  const K = 42;
  const count = prefixCount(stored, 32);
  const errors: number[] = [];
  const ratio: number[] = [];
  for (const seed of id === 'beta' ? [1, 2] : [2, 3, 4]) {
    const raw = readFileSync(`data/dns/${id}-${seed}-truth.bin`);
    const truth = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
    for (const start of starts) {
      const origin = Math.round(start / 0.25);
      const closure = new NonReflectingClosure(K, { estimator, kappa });
      const solver = new VorticitySolver({ flow, K, n: 128, closure });
      solver.setState(truth.subarray(origin * frame, origin * frame + 2 * prefixCount(stored, K)));
      for (let t = 0; t < lead - 1e-9; t += 0.25) solver.advance(0.25);
      const target = Math.round((start + lead) / 0.25);
      errors.push(compare(solver.state, truth.subarray(target * frame, (target + 1) * frame), count).error);
      if (closure.estimates.flux > 0) ratio.push(closure.estimates.local / closure.estimates.flux);
    }
  }
  const average = mean(errors);
  const se = Math.sqrt(errors.reduce((x, e) => x + (e - average) ** 2, 0) / (errors.length - 1) / errors.length);
  emit({ case: 'forecast', dimension: 2, flow: id, estimator, kappa, samples: errors.length, error: average, standardError: se, localOverFlux: mean(ratio) });
}

const [command, argument] = process.argv.slice(2);
if (command === 'stored') stored();
else if (command === 'live2d') live2d();
else if (command === 'hit' && Number(argument) > 0) hit(Number(argument));
else if (command === 'tgv' && Number(argument) > 0) tgv(Number(argument));
else if (command === 'forecast' && Object.hasOwn(FLOWS, argument ?? '') && ['flux', 'local'].includes(process.argv[4])) forecast(argument as keyof typeof FLOWS, process.argv[4] as 'flux' | 'local', Number(process.argv[5] ?? KAPPA));
else {
  console.error('usage: speed-law.ts stored | live2d | hit <n> | tgv <n> | forecast <flow> <flux|local> [κ]');
  process.exit(1);
}
