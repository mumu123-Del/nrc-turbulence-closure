// Separates the shape (order p) of the 3-D absorbing layer from its total extraction strength.
//
// First runs the unmodified p = 8 closure and measures its time-averaged energy-weighted damping
// lambda_8. Then reruns the same forced flow for p = 1, 2, 4, 8 with the rate normalised at every
// step so its energy-weighted mean is exactly lambda_8. Any remaining difference is due to shape.
//
// Usage: node --import tsx scripts/order-control.ts [n] [span]
import { writeFileSync } from 'node:fs';
import { ConstantCutoffOrder3, FixedExtractionOrder3 } from '../src/lib/turbulence/orderControl';
import { seededRandom } from '../src/lib/turbulence/solver';
import { CascadeClosure3, Solver3, moments3, type Closure3 } from '../src/lib/turbulence/solver3';
import { prefix3 } from '../src/lib/turbulence/spectral3';

const n = Number(process.argv[2] ?? 32);
const span = Number(process.argv[3] ?? 40);
const K = Math.floor(n / 3);
const averageAfter = span / 2;
const lowModes = prefix3(new Solver3({ n, K, flow: { viscosity: 0.0001 } }).modes, 2.5);

function initialState(solver: Solver3) {
  const random = seededRandom(7);
  const { modes, state } = solver;
  for (let m = 1; m < prefix3(modes, 8); m++) {
    const k = Math.sqrt(modes.k2[m]);
    for (const u of state) {
      u[2 * m] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
      u[2 * m + 1] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
    }
  }
  solver.project(state);
  const scale = Math.sqrt(1 / moments3(state, modes).energy);
  for (const u of state) for (let i = 0; i < u.length; i++) u[i] *= scale;
}

function pin(solver: Solver3) {
  const factor = Math.sqrt(0.5 / moments3(solver.state, solver.modes, lowModes).energy);
  for (const u of solver.state) for (let i = 0; i < 2 * lowModes; i++) u[i] *= factor;
}

function weightedRate(solver: Solver3) {
  const rate = solver.closure?.damping();
  if (!rate) return 0;
  let weight = 0;
  let mean = 0;
  for (let m = 0; m < rate.length; m++) {
    let energy = 0;
    for (let c = 0; c < 3; c++) energy += solver.state[c][2 * m] ** 2 + solver.state[c][2 * m + 1] ** 2;
    weight += energy;
    mean += rate[m] * energy;
  }
  return weight > 0 ? mean / weight : 0;
}

function maxRate(solver: Solver3) {
  const rate = solver.closure?.damping();
  return rate ? Math.max(...rate) : 0;
}

interface Summary {
  p: number;
  mode: 'raw' | 'fixedMean' | 'fixedCutoff';
  targetLambda?: number;
  targetR0?: number;
  lambda?: number;
  r0?: number;
  slope: number;
  compensated: [number, number];
  fluxVariation: number;
  pileUp: number;
  tailFraction: number;
  spectrum: number[];
  flux: number[];
}

function run(p: number, mode: Summary['mode'], target?: number): Summary {
  const modes = new Solver3({ n, K, flow: { viscosity: 0.0001 } }).modes;
  const closure: Closure3 = mode === 'raw'
    ? new CascadeClosure3(modes, { order: p })
    : mode === 'fixedMean'
      ? new FixedExtractionOrder3(modes, p, target!)
      : new ConstantCutoffOrder3(modes, p, target!);
  const solver = new Solver3({ n, K, flow: { viscosity: 0.0001 }, closure });
  initialState(solver);
  pin(solver);
  const shells = K + 1;
  const sumE = new Float64Array(shells);
  const sumPi = new Float64Array(shells);
  const transferShell = new Float64Array(shells);
  let sumLambda = 0;
  let sumR0 = 0;
  let lambdaSamples = 0;
  let samples = 0;
  for (let t = 0.5; t <= span + 1e-9; t += 0.5) {
    solver.advance(0.5, 1.6, 0.05);
    pin(solver);
    solver.measure();
    if (t > averageAfter) {
      const e = new Float64Array(shells);
      const transfer = solver.transfer;
      for (let m = 0; m < solver.modes.count; m++) {
        const shell = Math.round(Math.sqrt(solver.modes.k2[m]));
        if (shell >= shells) continue;
        let energy = 0;
        for (const u of solver.state) energy += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
        e[shell] += energy;
        sumPi[shell] += transfer[m];
      }
      for (let k = 0; k < shells; k++) {
        sumE[k] += e[k];
      }
      for (let m2 = 0; m2 < solver.modes.count; m2++) {
        const shell = Math.round(Math.sqrt(solver.modes.k2[m2]));
        if (shell < shells) transferShell[shell] += transfer[m2];
      }
      sumLambda += weightedRate(solver);
      sumR0 += maxRate(solver);
      lambdaSamples++;
      samples++;
    }
  }
  const E = Array.from(sumE, (v) => v / samples);
  const Pi: number[] = [];
  let cumulative = 0;
  for (let k = 0; k < shells; k++) {
    cumulative -= transferShell[k] / samples;
    Pi.push(cumulative);
  }
  const lo = 3;
  const hi = Math.max(lo + 1, Math.floor(K / 2));
  const xs = Array.from({ length: hi - lo + 1 }, (_, i) => Math.log(lo + i));
  const ys = xs.map((_, i) => Math.log(E[lo + i]));
  const mx = xs.reduce((a, b) => a + b, 0) / xs.length;
  const my = ys.reduce((a, b) => a + b, 0) / ys.length;
  const slope = xs.reduce((s, x, i) => s + (x - mx) * (ys[i] - my), 0) / xs.reduce((s, x) => s + (x - mx) ** 2, 0);
  const comp = (k: number) => E[k] * k ** (5 / 3) / Math.max(Pi[k], 1e-12) ** (2 / 3);
  const fluxWindow = Pi.slice(lo, hi + 1);
  const earlyEnergy = (a: number, b: number) => E.slice(a, b + 1).reduce((s, v) => s + v, 0);
  return {
    p, mode, targetLambda: mode === 'fixedMean' ? target : undefined, targetR0: mode === 'fixedCutoff' ? target : undefined, lambda: sumLambda / lambdaSamples, r0: sumR0 / lambdaSamples, slope,
    compensated: [comp(lo), comp(hi)],
    fluxVariation: Math.max(...fluxWindow) / Math.min(...fluxWindow) - 1,
    pileUp: earlyEnergy(Math.floor(0.6 * K), K) / earlyEnergy(lo, hi),
    tailFraction: earlyEnergy(Math.floor(0.8 * K), K) / earlyEnergy(3, K),
    spectrum: E, flux: Pi,
  };
}

const baseline = run(8, 'raw');
const targetLambda = baseline.lambda!;
const targetR0 = baseline.r0!;
const results: Summary[] = [baseline];
for (const p of [1, 2, 4, 8]) results.push(run(p, 'fixedCutoff', targetR0));
const output = { case: 'order-control', control: 'constant rate at the cutoff', n, K, span, averageAfter, targetLambda, targetR0, results };
writeFileSync(`results/order-control-n${n}.json`, JSON.stringify(output, null, 1));
for (const r of results) {
  console.log(`p=${r.p} ${r.mode.padEnd(13)} λ=${r.lambda!.toFixed(3)} r0=${(r as Summary & {r0?: number}).r0?.toFixed(3)} slope=${r.slope.toFixed(2)} comp=${r.compensated[0].toFixed(2)}→${r.compensated[1].toFixed(2)} fluxVar=${(100 * r.fluxVariation).toFixed(0)}% pile=${r.pileUp.toFixed(2)} tail=${r.tailFraction.toFixed(2)}`);
}
