// Tests the conjecture of docs/absorbing-layer.md: the local cascade speed rises through the
// absorbing layer in two dimensions and falls in three because only the 2-D closure returns the
// drained energy to the resolved scales.
//
// 2 x 2 factorial: {2-D forced flow, 3-D Taylor–Green vortex} x {return on, return off}.
// If the conjecture holds, the sign of the speed profile follows the return flag, not the dimension.
//
// Usage: node --import tsx scripts/return-energy.ts profiles
//        node --import tsx scripts/return-energy.ts forecast     (2-D forecast error, return on/off)
import { readFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS, compare } from '../src/lib/turbulence/experiments';
import { seededRandom } from '../src/lib/turbulence/solver';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { energySpectrum, invariants, modeTable, prefixCount, spectralFlux } from '../src/lib/turbulence/spectral';
import { CascadeClosure3, Solver3, moments3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const emit = (r: object) => console.log(JSON.stringify(r));
const log = (t: string) => process.stderr.write(`${t}\n`);
const mean = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;

/** 2-D forced flow at 128², K = 42: the speed Π/(k·Σ|ω̂|²) per shell, in the closure's normalisation. */
function twoD(returnEnergy: boolean, seeds: number[]) {
  const K = 42, n = 128, span = 24, interval = 0.25;
  const flow = FLOWS.forced.flow;
  const table = modeTable(K);
  const sum = new Float64Array(K + 1);
  const count = new Float64Array(K + 1);
  let energy = 0;
  let samples = 0;
  let speed = 0;
  for (const seed of seeds) {
    const raw = readFileSync(`data/dns/forced-${seed}-full.bin`);
    const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
    const closure = new NonReflectingClosure(K, { returnEnergy });
    const solver = new VorticitySolver({ flow, K, n, closure });
    solver.setState(start);
    const jac = new Float64Array(solver.state.length);
    for (let t = interval; t <= span + 1e-9; t += interval) {
      solver.advance(interval);
      if (t < span / 3) continue;
      solver.jacobian(solver.state, jac, false);
      const flux = spectralFlux(solver.state, jac, table).enstrophy;
      energySpectrum(solver.state, table).forEach((v, k) => {
        if (k < 1 || k > K || !(v > 0)) return;
        // Enstrophy content per unit ln k of the shell: k·E(k)·k² = k·Σ|ω̂|².
        sum[k] += flux[k] / (k * v * k * k);
        count[k]++;
      });
      energy += solver.state.reduce((s, v) => s + v * v, 0) * 0.5 / Math.sqrt(K);
      speed += closure.speed;
      samples++;
    }
  }
  const rows = [];
  for (let k = 1; k <= K; k++) if (count[k] > 0) rows.push({ k, fraction: k / K, speed: sum[k] / count[k] });
  const base = rows.find((r) => r.fraction >= 0.6)!.speed;
  return {
    dimension: 2, returnEnergy, seeds, samples, closureSpeed: speed / samples,
    profile: rows.map((r) => ({ ...r, ratio: r.speed / base })),
  };
}

/** 3-D Taylor–Green vortex at 64³, Re = 1600, t = 6–12: Π/(k·E·(k/K)^(2/3)) per shell. */
function threeD(returnEnergy: boolean) {
  const TAU = 2 * Math.PI;
  const n = 64, K = Math.floor(n / 3), viscosity = 1 / 1600;
  const closure = new CascadeClosure3(modes3(K), { returnEnergy });
  const solver = new Solver3({ n, K, flow: { viscosity }, closure });
  const u = solver.physicalVelocity();
  const dx = TAU / n;
  for (let ix = 0; ix < n; ix++) for (let iy = 0; iy < n; iy++) for (let iz = 0; iz < n; iz++) {
    const j = (ix * n + iy) * n + iz;
    u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
    u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
    u[2][j] = 0;
  }
  solver.loadPhysical(u);
  const sum = new Float64Array(K + 1);
  const count = new Float64Array(K + 1);
  let samples = 0;
  let finite = true;
  const began = performance.now();
  for (let t = 0.5; t <= 12 + 1e-9; t += 0.5) {
    solver.advance(0.5, 2, 0.04);
    if (!solver.isFinite()) { finite = false; break; }
    if (t < 6) continue;
    solver.measure();
    const { modes, transfer, state } = solver;
    const gained = new Float64Array(K + 1);
    const content = new Float64Array(K + 1);
    for (let m = 0; m < modes.count; m++) {
      const shell = Math.ceil(Math.sqrt(modes.k2[m]) - 1e-9);
      if (shell > K) continue;
      let e = 0;
      for (let c = 0; c < 3; c++) e += state[c][2 * m] ** 2 + state[c][2 * m + 1] ** 2;
      gained[shell] += transfer[m];
      content[shell] += e;
    }
    let flux = 0;
    for (let j = 1; j <= K; j++) {
      flux -= gained[j];
      const lo = Math.round(0.6 * K);
      if (j < lo || !(flux > 0) || !(content[j] > 0)) continue;
      sum[j] += flux / (j * content[j] * (j / K) ** (2 / 3));
      count[j]++;
    }
    samples++;
  }
  const rows = [];
  for (let k = 1; k <= K; k++) if (count[k] > 0) rows.push({ k, fraction: k / K, speed: sum[k] / count[k] });
  const base = rows.find((r) => r.fraction >= 0.6)!.speed;
  log(`3-D return=${returnEnergy} done in ${((performance.now() - began) / 1000).toFixed(0)} s`);
  return {
    dimension: 3, returnEnergy, samples, finite, closureSpeed: closure.speed,
    profile: rows.map((r) => ({ ...r, ratio: r.speed / base })),
  };
}

/** 2-D forecast error with the return switched on and off, same samples as the benchmark. */
function forecast(returnEnergy: boolean) {
  const K = 42, stored = modeTable(64), frame = 2 * stored.count, count = prefixCount(stored, 32);
  const errors: number[] = [];
  const perFlow: Record<string, number[]> = {};
  const energyBias: number[] = [];
  const tailRatio: number[] = [];
  const correlation: number[] = [];
  for (const id of ['decay', 'forced', 'small', 'beta'] as const) {
    const { flow, starts, lead } = FLOWS[id];
    for (const seed of id === 'beta' ? [1, 2] : [2, 3, 4]) {
      const raw = readFileSync(`data/dns/${id}-${seed}-truth.bin`);
      const truth = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
      for (const start of starts) {
        const origin = Math.round(start / 0.25);
        const closure = new NonReflectingClosure(K, { returnEnergy });
        const solver = new VorticitySolver({ flow, K, n: 128, closure });
        solver.setState(truth.subarray(origin * frame, origin * frame + 2 * prefixCount(stored, K)));
        for (let t = 0; t < lead - 1e-9; t += 0.25) solver.advance(0.25);
        const target = Math.round((start + lead) / 0.25);
        const reference = truth.subarray(target * frame, (target + 1) * frame);
        const s = compare(solver.state, reference, count);
        errors.push(s.error);
        (perFlow[id] ??= []).push(s.error);
        correlation.push(s.correlation);
        // Resolved energy at the scoring time against the truncated truth.
        energyBias.push(invariants(solver.state, solver.table, count).energy / invariants(reference, stored, count).energy - 1);
        // Share of the resolved energy above 0.75 of the evaluation cutoff, against the truth.
        const high = prefixCount(stored, 24);
        const above = (field: Float64Array, table: typeof stored) => {
          let total = 0;
          for (let m = high; m < count; m++) total += (field[2 * m] ** 2 + field[2 * m + 1] ** 2) / table.k2[m];
          return total;
        };
        tailRatio.push(above(solver.state, solver.table) / above(reference, stored));
      }
    }
  }
  return {
    case: 'forecast', dimension: 2, returnEnergy, samples: errors.length, error: mean(errors),
    perFlow: Object.fromEntries(Object.entries(perFlow).map(([k, v]) => [k, mean(v)])),
    energyBias: mean(energyBias),
    tailRatio: mean(tailRatio),
    correlation: mean(correlation),
    errors,
  };
}

/** 2-D freely decaying turbulence at 128², K = 42, the decaying counterpart of the forced 2-D cell. */
function twoDDecay(returnEnergy: boolean) {
  const K = 42, n = 128, span = 20, interval = 0.25;
  const flow = FLOWS.decay.flow;
  const table = modeTable(K);
  const sum = new Float64Array(K + 1);
  const count = new Float64Array(K + 1);
  let samples = 0;
  let speed = 0;
  const raw = readFileSync('data/dns/decay-2-full.bin');
  const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const closure = new NonReflectingClosure(K, { returnEnergy });
  const solver = new VorticitySolver({ flow, K, n, closure });
  solver.setState(start);
  const jac = new Float64Array(solver.state.length);
  for (let t = interval; t <= span + 1e-9; t += interval) {
    solver.advance(interval);
    if (t < span / 2) continue;
    solver.jacobian(solver.state, jac, false);
    const flux = spectralFlux(solver.state, jac, table).enstrophy;
    energySpectrum(solver.state, table).forEach((v, k) => {
      if (k < 1 || k > K || !(v > 0)) return;
      sum[k] += flux[k] / (k * v * k * k);
      count[k]++;
    });
    speed += closure.speed;
    samples++;
  }
  const rows = [];
  for (let k = 1; k <= K; k++) if (count[k] > 0) rows.push({ k, fraction: k / K, speed: sum[k] / count[k] });
  const base = rows.find((r) => r.fraction >= 0.6)!.speed;
  return { dimension: 2, flow: 'decay', returnEnergy, samples, closureSpeed: speed / samples, profile: rows.map((r) => ({ ...r, ratio: r.speed / base })) };
}

/** 3-D statistically steady forced turbulence at 64³, K = 21: the forced counterpart of Taylor–Green. */
function threeDForced(returnEnergy: boolean) {
  const n = 64, K = Math.floor(n / 3), viscosity = 0.006;
  const closure = new CascadeClosure3(modes3(K), { returnEnergy });
  const solver = new Solver3({ n, K, flow: { viscosity }, closure });
  const modes = solver.modes;
  const random = seededRandom(7);
  for (let m = 1; m < prefix3(modes, 8); m++) {
    const k = Math.sqrt(modes.k2[m]);
    for (const u of solver.state) {
      u[2 * m] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
      u[2 * m + 1] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
    }
  }
  solver.project(solver.state);
  const low = prefix3(modes, 2.5);
  const pin = () => {
    const factor = Math.sqrt(0.5 / moments3(solver.state, modes, low).energy);
    for (const u of solver.state) for (let i = 0; i < 2 * low; i++) u[i] *= factor;
  };
  pin();
  const sum = new Float64Array(K + 1);
  const count = new Float64Array(K + 1);
  let samples = 0;
  let finite = true;
  const began = performance.now();
  for (let t = 0.5; t <= 30 + 1e-9; t += 0.5) {
    solver.advance(0.5, 1.6, 0.05);
    pin();
    if (!solver.isFinite()) { finite = false; break; }
    if (t < 15) continue;
    solver.measure();
    const gained = new Float64Array(K + 1);
    const content = new Float64Array(K + 1);
    for (let m = 1; m < modes.count; m++) {
      const shell = Math.ceil(Math.sqrt(modes.k2[m]) - 1e-9);
      if (shell > K) continue;
      let e = 0;
      for (let c = 0; c < 3; c++) e += solver.state[c][2 * m] ** 2 + solver.state[c][2 * m + 1] ** 2;
      gained[shell] += solver.transfer[m];
      content[shell] += e;
    }
    let flux = 0;
    for (let j = 1; j <= K; j++) {
      flux -= gained[j];
      if (j < Math.round(0.6 * K) || !(flux > 0) || !(content[j] > 0)) continue;
      sum[j] += flux / (j * content[j] * (j / K) ** (2 / 3));
      count[j]++;
    }
    samples++;
  }
  const rows = [];
  for (let k = 1; k <= K; k++) if (count[k] > 0) rows.push({ k, fraction: k / K, speed: sum[k] / count[k] });
  const base = rows.find((r) => r.fraction >= 0.6)!.speed;
  log(`3-D forced return=${returnEnergy} done in ${((performance.now() - began) / 1000).toFixed(0)} s, samples ${samples}`);
  return { dimension: 3, flow: 'forced', returnEnergy, samples, finite, closureSpeed: closure.speed, profile: rows.map((r) => ({ ...r, ratio: r.speed / base })) };
}

/** How large the energy-return term actually is, relative to the absorbing profile. */
function magnitude(returnEnergy: boolean) {
  const K = 42, order = 8, n = 128;
  const flow = FLOWS.forced.flow;
  const raw = readFileSync('data/dns/forced-2-full.bin');
  const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const closure = new NonReflectingClosure(K, { returnEnergy });
  const solver = new VorticitySolver({ flow, K, n, closure });
  solver.setState(start);
  solver.advance(10);
  const { k2, count } = solver.table;
  let drained = 0;
  let enstrophy = 0;
  for (let m = 0; m < count; m++) {
    const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
    enstrophy += z;
    drained += ((k2[m] / (K * K)) ** order * z) / k2[m];
  }
  const returned = drained / enstrophy;
  return {
    case: 'return-magnitude', K, order, returnEnergy,
    // Fraction by which the return lowers the damping at the cutoff, and the value of the pure
    // profile at 0.6K for comparison.
    atCutoff: returned * K * K,
    profileAt06: 0.6 ** (2 * order),
    returnOverProfileAt06: (returned * (0.6 * K) ** 2) / 0.6 ** (2 * order),
  };
}

const command = process.argv[2];
if (command === 'profiles') {
  emit(twoD(true, [2, 3, 4]));
  emit(twoD(false, [2, 3, 4]));
  emit(threeD(false));
  emit(threeD(true));
} else if (command === 'magnitude') {
  emit(magnitude(true));
} else if (command === 'cross') {
  emit(twoDDecay(false));
  emit(threeDForced(false));
  emit(threeDForced(true));
} else if (command === 'forecast') {
  const on = forecast(true);
  const off = forecast(false);
  const paired = on.errors.map((e, i) => off.errors[i] - e);
  // samples on which switching the return off gives the smaller error
  const offBetter = paired.filter((d) => d < 0).length;
  const spread = Math.sqrt(paired.reduce((s, d) => s + (d - mean(paired)) ** 2, 0) / (paired.length - 1));
  const pairedCorrelation = on.correlation - off.correlation;
  void pairedCorrelation;
  emit({ ...on, errors: undefined });
  emit({ ...off, errors: undefined });
  emit({
    case: 'forecast-paired', dimension: 2, samples: paired.length,
    meanDifference: mean(paired), standardError: spread / Math.sqrt(paired.length),
    t: mean(paired) / (spread / Math.sqrt(paired.length)),
    offBetter, perFlow: { on: on.perFlow, off: off.perFlow },
    correlation: { on: on.correlation, off: off.correlation },
    energyBias: { on: on.energyBias, off: off.energyBias },
    tailRatio: { on: on.tailRatio, off: off.tailRatio },
  });
} else {
  console.error('usage: return-energy.ts profiles | cross | forecast | magnitude');
  process.exit(1);
}
