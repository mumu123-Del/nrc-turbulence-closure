// Completes the AFSC study: long time-averaged runs in the statistically steady
// state, a resolution and Reynolds sweep, comparison with DNS and with published
// scaling laws, and the flux-balanced closure.
//
//   node --import tsx scripts/afsc-study.ts probe 512
//   node --import tsx scripts/afsc-study.ts case <n> <nu> <closure> [seed] [spin] [window]
//   node --import tsx scripts/afsc-study.ts report
//
// Each case writes data/afsc/<case>.json; docs/afsc.md quotes only those files.
import { mkdirSync, readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import {
  DualBalanceClosure, FluxBalancedClosure, FractionalClosure, NonReflectingClosure,
} from '../src/lib/turbulence/closures';
import { VorticitySolver, forcingField, randomVorticity, type Closure, type FlowConfig } from '../src/lib/turbulence/solver';
import { exchange, invariants, modeTable, type ModeTable } from '../src/lib/turbulence/spectral';

const OUT = process.env.AFSC_DATA ?? 'data/afsc';
// AFSC's own setup: forcing at k_f = 4, large-scale drag μ = 0.1.
const FORCING = { wavenumber: 4, amplitude: 1 };
const DRAG = 0.1;
const CFL = 2.4;
const STEP = 0.25;
const CLOSURES = ['dns', 'afsc', 'flux', 'flux-return', 'fixed2', 'nrc'] as const;
type ClosureId = (typeof CLOSURES)[number];

function closureOf(id: ClosureId, K: number, flow: FlowConfig): Closure | null {
  switch (id) {
    case 'dns':
      return null;
    case 'afsc':
      return new DualBalanceClosure(K, flow);
    case 'flux':
      return new FluxBalancedClosure(K, flow.viscosity, { forcing: FORCING.wavenumber });
    case 'flux-return':
      return new FluxBalancedClosure(K, flow.viscosity, { forcing: FORCING.wavenumber, returnEnergy: true });
    case 'fixed2':
      // AFSC's own baseline: fixed α = 2 and A = 10⁻³.
      return new FractionalClosure(K, flow.viscosity, 1e-3, 2);
    case 'nrc':
      return new NonReflectingClosure(K);
  }
}

/** Shell sums of Σ|ω̂|²k^q over round(|k|), so index k is a wavenumber. */
function shellSum(w: Float64Array, table: ModeTable, q: number, size: number) {
  const out = new Float64Array(size);
  for (let m = 0; m < table.count; m++) {
    out[Math.round(Math.sqrt(table.k2[m]))] += (w[2 * m] ** 2 + w[2 * m + 1] ** 2) * table.k2[m] ** (q / 2);
  }
  return out;
}

/** Outward cumulative flux through each integer wavenumber, from J(ψ, ω). */
function shellFlux(w: Float64Array, jac: Float64Array, table: ModeTable, size: number) {
  const enstrophy = new Float64Array(size);
  const energy = new Float64Array(size);
  for (let m = 0; m < table.count; m++) {
    const shell = Math.ceil(Math.sqrt(table.k2[m]) - 1e-9);
    const transfer = 2 * (w[2 * m] * jac[2 * m] + w[2 * m + 1] * jac[2 * m + 1]);
    enstrophy[shell] -= transfer;
    energy[shell] -= transfer / table.k2[m];
  }
  for (let k = 1; k < size; k++) {
    enstrophy[k] += enstrophy[k - 1];
    energy[k] += energy[k - 1];
  }
  return { enstrophy, energy };
}

const leastSquares = (points: [number, number][]) => {
  const n = points.length;
  let sx = 0;
  let sy = 0;
  let sxx = 0;
  let sxy = 0;
  for (const [x, y] of points) {
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  return (n * sxy - sx * sy) / (n * sxx - sx * sx);
};

interface Result {
  n: number; K: number; nu: number; closure: ClosureId; seed: number;
  spin: number; window: number; snapshots: number; steps: number; seconds: number;
  lo: number; hi: number; octaves: number;
  /** Slope of ln E against ln k, with the scatter over eight time blocks. */
  slope: number; slopeSe: number;
  /** Kraichnan amplitudes of E = Aη^{2/3}k⁻³ and E = A'η^{2/3}k⁻³[ln(k/k_f)]^{-1/3}. */
  amplitude: number; amplitudeLog: number; amplitudeSe: number;
  eta: number; etaSe: number; epsilon: number;
  energy: number; enstrophy: number; umax: number; reynolds: number;
  /** k_max against the Batchelor scale k_B = (η/ν³)^{1/6}. */
  resolution: number;
  /** Steady-budget residuals, relative to the dissipation rate. */
  budgetEnstrophy: number; budgetEnergy: number;
  /** Spread of the measured enstrophy flux across the inertial range. */
  fluxSpread: number;
  closureOrder: number; closureAmplitude: number;
  spectrum: number[]; enstrophySpectrum: number[]; dissipation: number[];
  fluxEnstrophy: number[]; fluxEnergy: number[];
}

function study(n: number, nu: number, id: ClosureId, seed: number, spin: number, window: number): Result {
  const K = Math.floor(n / 3);
  const flow: FlowConfig = { viscosity: nu, drag: DRAG, beta: 0, forcing: FORCING };
  const closure = closureOf(id, K, flow);
  const solver = new VorticitySolver({ flow, K, n, closure });
  solver.setState(randomVorticity(seed * 101 + 7, K, FORCING.wavenumber, 1));
  const table = solver.table;
  const force = forcingField(flow, table);
  const size = K + 1;
  const began = performance.now();
  for (let t = 0; t < spin; t += STEP) solver.advance(STEP, CFL);

  const energySum = new Float64Array(size);
  const enstrophySum = new Float64Array(size);
  const dissipationSum = new Float64Array(size);
  const fluxEnstrophySum = new Float64Array(size);
  const fluxEnergySum = new Float64Array(size);
  const blocks: Float64Array[] = [];
  const etas: number[] = [];
  const jac = new Float64Array(solver.state.length);
  let snapshots = 0;
  let steps = 0;
  let energyMean = 0;
  let enstrophyMean = 0;
  let umax = 0;
  let orderMean = 0;
  let amplitudeMean = 0;
  let residualEnstrophy = 0;
  let residualEnergy = 0;
  const frames = Math.round(window / STEP);

  for (let f = 0; f < frames; f++) {
    const before = invariants(solver.state, table);
    const forcingBefore = exchange(solver.state, force, table, 0, table.count);
    steps += solver.advance(STEP, CFL);
    if (!solver.isFinite()) throw new Error(`${id} at n=${n}, ν=${nu} diverged at t=${solver.time}`);
    const after = invariants(solver.state, table);
    const forcingAfter = exchange(solver.state, force, table, 0, table.count);
    // Exact steady budgets: d/dt = forcing − drag − molecular − closure.
    solver.jacobian(solver.state, jac, false);
    const rate = closure?.damping?.() ?? null;
    let dragEnstrophy = 0;
    let molecularEnstrophy = 0;
    let closureEnstrophy = 0;
    let dragEnergy = 0;
    let molecularEnergy = 0;
    let closureEnergy = 0;
    for (let m = 0; m < table.count; m++) {
      const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
      dragEnstrophy += 2 * DRAG * z;
      molecularEnstrophy += 2 * nu * table.k2[m] * z;
      closureEnstrophy += 2 * (rate?.[m] ?? 0) * z;
      dragEnergy += (2 * DRAG * z) / table.k2[m];
      molecularEnergy += (2 * nu * table.k2[m] * z) / table.k2[m];
      closureEnergy += (2 * (rate?.[m] ?? 0) * z) / table.k2[m];
    }
    const input = 0.5 * (forcingBefore.enstrophy + forcingAfter.enstrophy);
    const inputEnergy = 0.5 * (forcingBefore.energy + forcingAfter.energy);
    const removed = dragEnstrophy + molecularEnstrophy + closureEnstrophy;
    const removedEnergy = dragEnergy + molecularEnergy + closureEnergy;
    residualEnstrophy += Math.abs((after.enstrophy - before.enstrophy) / STEP - (input - removed)) / removed;
    residualEnergy += Math.abs((after.energy - before.energy) / STEP - (inputEnergy - removedEnergy)) / removedEnergy;

    const energyShell = shellSum(solver.state, table, -2, size);
    const enstrophyShell = shellSum(solver.state, table, 0, size);
    const flux = shellFlux(solver.state, jac, table, size);
    for (let k = 0; k < size; k++) {
      energySum[k] += energyShell[k];
      enstrophySum[k] += enstrophyShell[k];
      fluxEnstrophySum[k] += flux.enstrophy[k];
      fluxEnergySum[k] += flux.energy[k];
      // Enstrophy removed per unit ln k, the quantity the cascade must supply.
    }
    for (let m = 0; m < table.count; m++) {
      const k = Math.round(Math.sqrt(table.k2[m]));
      const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
      dissipationSum[k] += 2 * k * z * ((rate?.[m] ?? 0) + nu * table.k2[m]);
    }
    energyMean += after.energy;
    enstrophyMean += after.enstrophy;
    umax = Math.max(umax, solver.maxSpeed());
    if (closure instanceof FluxBalancedClosure || closure instanceof DualBalanceClosure) orderMean += closure.order;
    if (closure instanceof FluxBalancedClosure || closure instanceof FractionalClosure || closure instanceof DualBalanceClosure) amplitudeMean += closure.amplitude;
    etas.push(dissipationSum.reduce((a, b, k) => (k >= 8 && k <= size / 3 ? a + b : a), 0) / (snapshots + 1));
    blocks.push(energyShell);
    snapshots++;
  }

  const seconds = (performance.now() - began) / 1000;
  const divide = (a: Float64Array) => Array.from(a, (v) => v / snapshots);
  const spectrum = divide(energySum);
  const dissipation = divide(dissipationSum);
  // Inertial range: above the forcing scale, below where dissipation dominates.
  const lo = 2 * FORCING.wavenumber;
  const hi = Math.max(lo + 2, Math.floor(K / 3));
  const range: number[] = [];
  for (let k = lo; k <= hi; k++) range.push(k);
  const eta = range.reduce((a, k) => a + dissipation[k], 0) / range.length;
  const points = range.filter((k) => spectrum[k] > 0).map((k) => [Math.log(k), Math.log(spectrum[k])] as [number, number]);
  const slope = leastSquares(points);
  const amplitudes = range.filter((k) => spectrum[k] > 0).map((k) => (spectrum[k] * k ** 3) / eta ** (2 / 3));
  const amplitudesLog = range
    .filter((k) => spectrum[k] > 0 && k > FORCING.wavenumber)
    .map((k) => (spectrum[k] * k ** 3 * Math.log(k / FORCING.wavenumber) ** (1 / 3)) / eta ** (2 / 3));
  const meanOf = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;
  const scatter = (a: number[]) => Math.sqrt(a.reduce((x, y) => x + (y - meanOf(a)) ** 2, 0) / a.length / Math.max(1, a.length - 1));
  // Eight time blocks give the sampling error of the fitted slope.
  const perBlock = Math.max(1, Math.floor(blocks.length / 8));
  const blockSlopes: number[] = [];
  for (let b = 0; b * perBlock < blocks.length; b++) {
    const chunk = blocks.slice(b * perBlock, b * perBlock + perBlock);
    if (chunk.length < 2) continue;
    const mean = new Float64Array(size);
    for (const c of chunk) for (let k = 0; k < size; k++) mean[k] += c[k] / chunk.length;
    const p = range.filter((k) => mean[k] > 0).map((k) => [Math.log(k), Math.log(mean[k])] as [number, number]);
    if (p.length > 2) blockSlopes.push(leastSquares(p));
  }
  const energy = energyMean / snapshots;
  const enstrophy = enstrophyMean / snapshots;
  const fluxEnstrophy = divide(fluxEnstrophySum);
  const inRange = range.map((k) => fluxEnstrophy[k]);
  return {
    n, K, nu, closure: id, seed, spin, window, snapshots, steps, seconds,
    lo, hi, octaves: Math.log2(hi / lo),
    slope, slopeSe: scatter(blockSlopes),
    amplitude: meanOf(amplitudes), amplitudeLog: meanOf(amplitudesLog), amplitudeSe: scatter(amplitudes),
    eta, etaSe: scatter(etas), epsilon: fluxEnstrophy.length ? divide(fluxEnergySum)[lo] : 0,
    energy, enstrophy, umax,
    reynolds: (Math.sqrt(2 * energy) * (2 * Math.PI) / FORCING.wavenumber) / nu,
    resolution: K / (eta / nu ** 3) ** (1 / 6),
    budgetEnstrophy: residualEnstrophy / snapshots,
    budgetEnergy: residualEnergy / snapshots,
    fluxSpread: eta > 0 ? (Math.max(...inRange) - Math.min(...inRange)) / eta : NaN,
    closureOrder: orderMean / snapshots,
    closureAmplitude: amplitudeMean / snapshots,
    spectrum: spectrum.map((v) => Number(v.toPrecision(6))),
    enstrophySpectrum: divide(enstrophySum).map((v) => Number(v.toPrecision(6))),
    dissipation: dissipation.map((v) => Number(v.toPrecision(6))),
    fluxEnstrophy: fluxEnstrophy.map((v) => Number(v.toPrecision(6))),
    fluxEnergy: divide(fluxEnergySum).map((v) => Number(v.toPrecision(6))),
  };
}

const key = (r: { n: number; nu: number; closure: string; seed: number }) =>
  `n${r.n}-nu${String(r.nu).replace('.', 'p')}-${r.closure}-s${r.seed}`;

const [command, ...args] = process.argv.slice(2);
if (command === 'probe') {
  const n = Number(args[0]);
  const K = Math.floor(n / 3);
  const solver = new VorticitySolver({ flow: { viscosity: 1e-4, drag: DRAG, beta: 0, forcing: FORCING }, K, n });
  solver.setState(randomVorticity(1, K, 4, 1));
  solver.advance(1, CFL);
  const began = performance.now();
  const steps = solver.advance(1, CFL);
  console.log(`n=${n} K=${K}: ${steps} steps and ${((performance.now() - began) / 1000).toFixed(1)} s per time unit, umax ${solver.maxSpeed().toFixed(2)}`);
} else if (command === 'case') {
  const [nText, nuText, id, seedText, spinText, windowText] = args;
  const n = Number(nText);
  const nu = Number(nuText);
  const closure = id as ClosureId;
  if (!n || !nu || !(CLOSURES as readonly string[]).includes(closure)) throw new Error(`bad case: ${args.join(' ')}`);
  const result = study(n, nu, closure, Number(seedText ?? 1), Number(spinText ?? 30), Number(windowText ?? 40));
  mkdirSync(OUT, { recursive: true });
  writeFileSync(join(OUT, `${key(result)}.json`), JSON.stringify(result));
  console.log(
    `${key(result)}: slope ${result.slope.toFixed(2)}±${result.slopeSe.toFixed(2)} over ${result.octaves.toFixed(1)} oct ` +
    `A ${result.amplitude.toFixed(2)} A' ${result.amplitudeLog.toFixed(2)} η ${result.eta.toFixed(3)} E ${result.energy.toFixed(3)} ` +
    `α ${result.closureOrder.toFixed(2)} kmax/kB ${result.resolution.toFixed(2)} Re ${result.reynolds.toFixed(0)} ` +
    `budget Z ${result.budgetEnstrophy.toExponential(1)} E ${result.budgetEnergy.toExponential(1)} ${result.seconds.toFixed(0)}s`
  );
} else if (command === 'report') {
  const rows = readdirSync(OUT).filter((f) => f.endsWith('.json'))
    .map((f) => JSON.parse(readFileSync(join(OUT, f), 'utf8')) as Result)
    .sort((a, b) => a.nu - b.nu || a.n - b.n || a.closure.localeCompare(b.closure));
  const text = (v: number | null, digits = 2, width = 6) => (v === null || !Number.isFinite(v) ? '—' : v.toFixed(digits)).padStart(width);
  console.log('n    nu       closure      oct  slope±se        A     A′      eta      E      Z   alpha   A_clos kmax/kB  budgetZ      s');
  for (const r of rows) {
    console.log(
      `${String(r.n).padEnd(5)}${r.nu.toExponential(0).padEnd(9)}${r.closure.padEnd(13)}${r.octaves.toFixed(1).padStart(3)}` +
      `${text(r.slope)}±${(r.slopeSe === null ? '—' : r.slopeSe.toFixed(2)).padEnd(6)}` +
      `${text(r.amplitude)}${text(r.amplitudeLog, 2, 7)}${text(r.eta, 3, 9)}${text(r.energy, 3, 7)}${text(r.enstrophy, 2, 7)}` +
      `${text(r.closureOrder)}${text(r.closureAmplitude, 2, 9)}${text(r.resolution)}${text(r.budgetEnstrophy, 1, 10)}${String(r.seconds.toFixed(0)).padStart(7)}`
    );
  }
} else {
  console.error(`usage: afsc-study.ts probe <n> | case <n> <nu> <${CLOSURES.join('|')}> [seed] [spin] [window] | report`);
  process.exit(1);
}

export { modeTable };
