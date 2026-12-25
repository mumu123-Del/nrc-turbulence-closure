// Scans the three independent knobs of the absorbing layer (strength rK, start, curvature p) on the
// forced nearly-inviscid 3-D flow used in docs/order-control.md. Writes after every run so a partial
// scan can be inspected or resumed.
//
// Usage: node --import tsx scripts/layer-scan.ts [n] [span] [grid]
//   grid: "quick" (9 points) or "full" (27 points, default)
import { existsSync, readFileSync, writeFileSync } from 'node:fs';
import { TwoParameterLayer3 } from '../src/lib/turbulence/layer2';
import { seededRandom } from '../src/lib/turbulence/solver';
import { CascadeClosure3, Solver3, moments3, type Closure3 } from '../src/lib/turbulence/solver3';
import { prefix3 } from '../src/lib/turbulence/spectral3';

const n = Number(process.argv[2] ?? 32);
const span = Number(process.argv[3] ?? 36);
const grid = process.argv[4] ?? 'full';
const K = Math.floor(n / 3);
const averageAfter = span / 2;
const outPath = `results/layer-scan-n${n}.json`;
const modes = new Solver3({ n, K, flow: { viscosity: 0.0001 } }).modes;
const lowModes = prefix3(modes, 2.5);

function initialState(solver: Solver3) {
  const random = seededRandom(7);
  for (let m = 1; m < prefix3(solver.modes, 8); m++) {
    const k = Math.sqrt(solver.modes.k2[m]);
    for (const u of solver.state) {
      u[2 * m] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
      u[2 * m + 1] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
    }
  }
  solver.project(solver.state);
  const scale = Math.sqrt(1 / moments3(solver.state, solver.modes).energy);
  for (const u of solver.state) for (let i = 0; i < u.length; i++) u[i] *= scale;
}

function pin(solver: Solver3) {
  const factor = Math.sqrt(0.5 / moments3(solver.state, solver.modes, lowModes).energy);
  for (const u of solver.state) for (let i = 0; i < 2 * lowModes; i++) u[i] *= factor;
}

interface Row {
  label: string;
  rK: number | null;
  start: number | null;
  p: number | null;
  slope: number;
  plateau: [number, number];
  fluxVariation: number;
  pileUp: number;
  resolvedEnergy: number;
  tailEnergy: number;
  closureDissipation: number;
  spectrum: number[];
  flux: number[];
}

function measure(label: string, closure: Closure3, rK: number | null, start: number | null, p: number | null): Row {
  const solver = new Solver3({ n, K, flow: { viscosity: 0.0001 }, closure });
  initialState(solver);
  pin(solver);
  const shells = K + 1;
  const sumE = new Float64Array(shells);
  const sumT = new Float64Array(shells);
  let sumDiss = 0;
  let samples = 0;
  for (let t = 0.5; t <= span + 1e-9; t += 0.5) {
    solver.advance(0.5, 1.6, 0.05);
    pin(solver);
    if (t <= averageAfter) continue;
    solver.measure();
    const rate = closure.damping();
    const e = new Float64Array(shells);
    let diss = 0;
    for (let m = 0; m < solver.modes.count; m++) {
      const shell = Math.round(Math.sqrt(solver.modes.k2[m]));
      if (shell >= shells) continue;
      let energy = 0;
      for (const u of solver.state) energy += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
      e[shell] += energy;
      sumT[shell] += solver.transfer[m];
      if (rate) diss += 2 * rate[m] * energy;
    }
    for (let k = 0; k < shells; k++) sumE[k] += e[k];
    sumDiss += diss;
    samples++;
  }
  const E = Array.from(sumE, (v) => v / samples);
  const flux: number[] = [];
  let cumulative = 0;
  for (let k = 0; k < shells; k++) {
    cumulative -= sumT[k] / samples;
    flux.push(cumulative);
  }
  // Longest stretch of shells whose flux stays within 20%, starting no lower than k = 3.
  let best: [number, number] = [3, 3];
  for (let a = 3; a < K; a++) {
    for (let b = a; b < K; b++) {
      const window = flux.slice(a, b + 1);
      if (Math.min(...window) <= 0 || Math.max(...window) > 1.2 * Math.min(...window)) break;
      if (b - a > best[1] - best[0]) best = [a, b];
    }
  }
  const [lo, hi] = best;
  const xs: number[] = [];
  const ys: number[] = [];
  for (let k = lo; k <= hi; k++) if (E[k] > 0) { xs.push(Math.log(k)); ys.push(Math.log(E[k])); }
  const mx = xs.reduce((a, b) => a + b, 0) / Math.max(xs.length, 1);
  const my = ys.reduce((a, b) => a + b, 0) / Math.max(ys.length, 1);
  const den = xs.reduce((s, x) => s + (x - mx) ** 2, 0);
  const slope = den > 0 ? xs.reduce((s, x, i) => s + (x - mx) * (ys[i] - my), 0) / den : NaN;
  const band = (a: number, b: number) => E.slice(a, b + 1).reduce((s, v) => s + v, 0);
  const window = flux.slice(lo, hi + 1);
  return {
    label, rK, start, p, slope, plateau: best,
    fluxVariation: Math.min(...window) > 0 ? Math.max(...window) / Math.min(...window) - 1 : Infinity,
    pileUp: band(Math.floor(0.6 * K), K) / band(3, Math.floor(K / 2)),
    resolvedEnergy: band(3, Math.floor(K / 2)),
    tailEnergy: band(Math.floor(0.8 * K), K),
    closureDissipation: sumDiss / samples,
    spectrum: E, flux,
  };
}

const stored = existsSync(outPath) ? JSON.parse(readFileSync(outPath, 'utf8')) : { n, K, span, rows: [] as Row[] };
const rows: Row[] = stored.rows;
const has = (label: string) => rows.some((r) => r.label === label);
const save = () => writeFileSync(outPath, JSON.stringify({ n, K, span, grid, rows }, null, 1));

if (!has('baseline-p8')) {
  rows.push(measure('baseline-p8', new CascadeClosure3(modes), null, null, 8));
  save();
  console.log('baseline done');
}
const baseline = rows.find((r) => r.label === 'baseline-p8')!;
const rKs = grid === 'quick' ? [17] : [8, 17, 34];
const starts = grid === 'quick' ? [0.5, 0.65, 0.8] : [0.5, 0.65, 0.8];
const ps = grid === 'quick' ? [1, 2, 4] : [1, 2, 4];
for (const rK of rKs) for (const start of starts) for (const p of ps) {
  const label = `rK${rK}-s${start}-p${p}`;
  if (has(label)) continue;
  const row = measure(label, new TwoParameterLayer3(modes, rK, start, p), rK, start, p);
  rows.push(row);
  save();
  console.log(`${label} slope=${row.slope.toFixed(2)} plateau=${row.plateau} pile=${row.pileUp.toFixed(2)} resolved=${(row.resolvedEnergy / baseline.resolvedEnergy).toFixed(2)} tail=${row.tailEnergy.toFixed(3)} diss=${row.closureDissipation.toFixed(3)}`);
}
console.log(`wrote ${outPath} (${rows.length} rows)`);
