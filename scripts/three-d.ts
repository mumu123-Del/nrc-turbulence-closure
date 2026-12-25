// Three-dimensional verification of the solver and of the closures.
// Usage: node --import tsx scripts/three-d.ts …
//
//   verify                  identities and exact solutions on small grids (part of npm test)
//   identity                time-integrated energy budget over terrain for three step sizes
//   wall <n> <eta>          decaying shear flow between two walls against the exact solution
//   reference               128³ flow over a hill; writes data/3d/terrain-reference.bin
//   les <n> <closure>…      coarse runs from the reference's initial state, scored against it
//   tgv <n> <closure>       Taylor–Green vortex at Re = 1600
//
// A closure is `none`, `adaptive` (flux-measured speed), `local` (speed from the spectrum
// alone), `observe` (measures both speeds, damps nothing) or `fixed:<order>:<rate at the cutoff>`.
// TERRAIN_CASE=rough selects the flow over the hill with half the viscosity.
// Every command prints one JSON object per result on stdout.
import assert from 'node:assert/strict';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { Fft3 } from '../src/lib/turbulence/fft3';
import {
  CascadeClosure3, FixedClosure3, Solver3, drain3, moments3, spectrum3, startOverTerrain, terrainMask,
  type Closure3, type Terrain, type Vec3,
} from '../src/lib/turbulence/solver3';
import { closure3 } from '../src/lib/turbulence/closures3';
import { edqnmTransfer } from '../src/lib/turbulence/edqnm';
import { TwoParameterLayer3 } from '../src/lib/turbulence/layer2';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const TAU = 2 * Math.PI;
const TERRAIN: Terrain = { floor: 0.6, ceiling: TAU - 0.4, hill: { height: 1, width: 0.5, x: 2, y: Math.PI } };
// TERRAIN_CASE=rough halves the viscosity of the default flow over the hill.
const ROUGH = process.env.TERRAIN_CASE === 'rough';
const CASE = { viscosity: ROUGH ? 0.002 : 0.004, eta: 0.02, stream: 1, eddies: 0.5, seed: 1, span: 6, interval: 0.5, stored: 21 };
const REFERENCE = ROUGH ? 'data/3d/terrain-reference-rough.bin' : 'data/3d/terrain-reference.bin';
const log = (text: string) => process.stderr.write(`${text}\n`);
const emit = (result: object) => console.log(JSON.stringify(result));

function closureFor(spec: string, K: number, n: number): Closure3 | null {
  const [kind, order, rate] = spec.split(':');
  // The closures of closures3.ts under their own names.
  if (['dynamic', 'chollet-lesieur', 'spectral-dynamic', 'slope', 'edqnm'].includes(kind)) return closure3(spec, K, n);
  if (kind === 'none') return null;
  // `adaptive:<ln(1/R)>` changes the transmission of the absorbing layer; the default is the 2-D value 4.
  // `adaptive:<attenuation>:<order>` additionally sets the layer exponent.
  if (kind === 'adaptive') return new CascadeClosure3(modes3(K), { ...(order ? { attenuation: Number(order) } : {}), ...(rate ? { order: Number(rate) } : {}) });
  // `layer2:<rK>:<start>:<p>` is the three-knob layer of layer2.ts (strength, start, curvature).
  if (kind === 'layer2') {
    const parts = spec.split(':').map(Number);
    return new TwoParameterLayer3(modes3(K), parts[1], parts[2], parts[3]);
  }
  if (kind === 'local') return new CascadeClosure3(modes3(K), { estimator: 'local' });
  if (kind === 'observe') return new CascadeClosure3(modes3(K), {}, true);
  if (kind === 'fixed' && Number(order) > 0 && Number(rate) > 0) return new FixedClosure3(modes3(K), Number(order), Number(rate));
  throw new Error(`Unknown closure "${spec}"`);
}

function terrainSolver(n: number, spec: string, force = 0) {
  const K = Math.floor(n / 3);
  return new Solver3({
    n, K,
    flow: { viscosity: CASE.viscosity, force },
    obstacle: { mask: terrainMask(n, TERRAIN), eta: CASE.eta },
    closure: closureFor(spec, K, n),
  });
}

/** Powers of the current state; call after `measure()` or right after a step started from it. */
function budget(solver: Solver3) {
  const { energy, enstrophy } = moments3(solver.state, solver.modes);
  return {
    time: solver.time,
    energy,
    enstrophy,
    bulk: solver.state[0][0],
    viscous: 2 * solver.flow.viscosity * enstrophy,
    closure: drain3(solver.state, solver.closure?.damping(), solver.count) + (solver.closure?.explicitDrain ?? 0),
    penalty: solver.power.penalty,
    forcing: solver.power.forcing,
  };
}

function reference() {
  mkdirSync('data/3d', { recursive: true });
  const solver = terrainSolver(128, 'none');
  startOverTerrain(solver, CASE.stream, CASE.eddies, CASE.seed);
  const stored = prefix3(solver.modes, CASE.stored);
  const frames = CASE.span / CASE.interval + 1;
  const record = new Float64Array(frames * 6 * stored);
  const series: ReturnType<typeof budget>[] = [];
  const began = performance.now();
  for (let f = 0; f < frames; f++) {
    const steps = f > 0 ? solver.advance(CASE.interval, 2, CASE.eta) : 0;
    solver.state.forEach((u, c) => record.set(u.subarray(0, 2 * stored), (f * 3 + c) * 2 * stored));
    solver.measure();
    series.push(budget(solver));
    writeFileSync(REFERENCE, new Uint8Array(record.buffer, 0, (f + 1) * 6 * stored * 8));
    log(`reference t=${solver.time.toFixed(1)} steps=${steps} E=${series[f].energy.toFixed(4)} umax=${solver.speed.toFixed(2)} ${((performance.now() - began) / 60000).toFixed(1)} min`);
  }
  emit({ case: 'terrain', n: 128, K: solver.K, setup: CASE, terrain: TERRAIN, series, spectrum: Array.from(spectrum3(solver.state, solver.modes)) });
}

function les(n: number, specs: string[]) {
  const raw = readFileSync(REFERENCE);
  const record = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const stored = modes3(CASE.stored).count;
  const frames = record.length / (6 * stored);
  const frame = (f: number): Vec3 => [0, 1, 2].map((c) => record.subarray((f * 3 + c) * 2 * stored, (f * 3 + c + 1) * 2 * stored)) as Vec3;
  for (const spec of specs) {
    const solver = terrainSolver(n, spec);
    const { modes, K } = solver;
    const scored = prefix3(modes, 0.75 * K);
    // The same wavenumbers on every grid, for grid convergence.
    const common = prefix3(modes, 7.5);
    solver.setState(frame(0));
    const rows: object[] = [];
    let finite = true;
    const began = performance.now();
    for (let f = 1; f < frames && finite; f++) {
      solver.advance(CASE.interval, 2, CASE.eta);
      finite = solver.isFinite();
      if (!finite) break;
      const truth = frame(f);
      const relative = (count: number) => {
        let difference = 0;
        let norm = 0;
        for (let c = 0; c < 3; c++) {
          for (let i = 2; i < 2 * count; i++) {
            difference += (solver.state[c][i] - truth[c][i]) ** 2;
            norm += truth[c][i] ** 2;
          }
        }
        return Math.sqrt(difference / norm);
      };
      const tail = moments3(solver.state, modes, modes.count, scored).energy / moments3(truth, modes, modes.count, scored).energy;
      const resolved = moments3(solver.state, modes, scored, 1).energy / moments3(truth, modes, scored, 1).energy;
      rows.push({ time: solver.time, error: relative(scored), common: relative(common), energy: resolved, tail, bulk: solver.state[0][0] / truth[0][0] });
    }
    solver.measure();
    const closure = solver.closure;
    emit({
      case: 'terrain', viscosity: CASE.viscosity, n, K, closure: spec, finite, rows,
      drain: budget(solver),
      steps: closure instanceof CascadeClosure3 ? closure.steps : null,
      seconds: (performance.now() - began) / 1000,
    });
    log(`les ${n} ${spec} done`);
  }
}

function taylorGreen(n: number, spec: string) {
  const K = Math.floor(n / 3);
  const solver = new Solver3({ n, K, flow: { viscosity: 1 / 1600 }, closure: closureFor(spec, K, n) });
  const u = solver.physicalVelocity();
  const dx = TAU / n;
  for (let ix = 0; ix < n; ix++) {
    for (let iy = 0; iy < n; iy++) {
      for (let iz = 0; iz < n; iz++) {
        const j = (ix * n + iy) * n + iz;
        u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
        u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
        u[2][j] = 0;
      }
    }
  }
  solver.loadPhysical(u);
  const series: (ReturnType<typeof budget> & { floor: number; estimates?: { flux: number; local: number; slope: number } })[] = [];
  for (let t = 0; t <= 40; t++) {
    if (t > 0) solver.advance(0.25, 2, 0.04);
    solver.measure();
    // Steps so far on which the adaptive closure sat at its lower bound.
    const cascade = solver.closure instanceof CascadeClosure3 ? solver.closure : null;
    series.push({ ...budget(solver), floor: cascade ? cascade.steps.floor : 0, ...(cascade ? { estimates: { ...cascade.estimates } } : {}) });
    if (t % 4 === 0) log(`tgv ${n} ${spec} t=${solver.time.toFixed(2)} E=${series[t].energy.toFixed(5)} dissipation=${(series[t].viscous + series[t].closure).toExponential(3)}`);
  }
  const closure = solver.closure;
  emit({
    case: 'tgv', n, K, closure: spec, finite: solver.isFinite(), series,
    steps: closure instanceof CascadeClosure3 ? closure.steps : null,
    spectrum: Array.from(spectrum3(solver.state, solver.modes)),
  });
}

/** u = sin(π(z − floor)/H)·exp(−νπ²t/H²) is exact between no-slip walls. */
function wall(n: number, eta: number) {
  const viscosity = 0.2;
  const channel: Terrain = { floor: 1, ceiling: TAU - 0.6 };
  const height = channel.ceiling - channel.floor;
  const solver = new Solver3({ n, K: Math.floor(n / 3), flow: { viscosity }, obstacle: { mask: terrainMask(n, channel), eta } });
  const dx = TAU / n;
  const shape = (z: number) => (z > channel.floor && z < channel.ceiling ? Math.sin((Math.PI * (z - channel.floor)) / height) : 0);
  const u = solver.physicalVelocity();
  for (let j = 0; j < u[0].length; j++) {
    u[0][j] = shape((j % n) * dx);
    u[1][j] = 0;
    u[2][j] = 0;
  }
  solver.loadPhysical(u);
  solver.advance(0.5, 2, eta);
  const early = moments3(solver.state, solver.modes).energy;
  solver.advance(0.5, 2, eta);
  const late = moments3(solver.state, solver.modes).energy;
  const exactRate = (viscosity * Math.PI ** 2) / height ** 2;
  const profile = solver.physicalVelocity()[0];
  let difference = 0;
  let norm = 0;
  for (let iz = 0; iz < n; iz++) {
    const exact = shape(iz * dx) * Math.exp(-exactRate * solver.time);
    difference += (profile[iz] - exact) ** 2;
    norm += exact ** 2;
  }
  emit({ case: 'wall', n, eta, rateError: Math.log(early / late) / exactRate - 1, profileError: Math.sqrt(difference / norm) });
}

/** ΔE against the Simpson integral of the instantaneous powers; the gap falls as dt⁴. */
function identity() {
  const make = () => terrainSolver(32, 'fixed:4:3', 0.1);
  const start = make();
  startOverTerrain(start, CASE.stream, CASE.eddies, CASE.seed);
  start.advance(0.5, 2, CASE.eta);
  const results: { dt: number; residual: number }[] = [];
  for (const dt of [0.02, 0.01, 0.005]) {
    const solver = make();
    solver.setState(start.state);
    solver.dt = dt;
    const steps = Math.round(0.4 / dt);
    const before = moments3(solver.state, solver.modes).energy;
    const net: number[] = [];
    const lost: number[] = [];
    const sample = (b: ReturnType<typeof budget>) => {
      net.push(b.forcing - b.penalty - b.viscous - b.closure);
      lost.push(b.penalty + b.viscous + b.closure);
    };
    for (let i = 0; i < steps; i++) {
      const state = budget(solver);
      solver.step();
      sample({ ...state, penalty: solver.power.penalty, forcing: solver.power.forcing });
    }
    solver.measure();
    sample(budget(solver));
    const simpson = (v: number[]) => (dt / 3) * v.reduce((sum, x, i) => sum + x * (i === 0 || i === steps ? 1 : i % 2 ? 4 : 2), 0);
    const residual = (moments3(solver.state, solver.modes).energy - before - simpson(net)) / simpson(lost);
    results.push({ dt, residual });
  }
  const instant = (() => {
    start.measure();
    const p = start.power;
    return {
      nonlinear: p.nonlinear / start.transfer.reduce((sum, t) => sum + Math.abs(t), 0),
      budget: (p.tendency - p.forcing + p.penalty) / (Math.abs(p.forcing) + p.penalty),
    };
  })();
  const order = results.slice(1).map((r, i) => Math.log2(Math.abs(results[i].residual / r.residual)));
  emit({ case: 'identity', n: 32, instant, results, order });
  return { instant, results, order };
}

function verify() {
  {
    // EDQNM conserves energy for any spectrum and reproduces the textbook Kolmogorov constant.
    const ks = Array.from({ length: 80 }, (_, j) => 0.25 + 0.5 * j);
    const T = edqnmTransfer((k) => k ** 4 * Math.exp(-0.6 * k), ks, { viscosity: 0, top: 40, step: 0.5 });
    const size = T.reduce((a, t) => a + Math.abs(t), 0);
    assert.ok(Math.abs(T.reduce((a, t) => a + t, 0)) < 1e-12 * size, 'EDQNM conservation');
    const loss = edqnmTransfer((k) => (k < 1 ? 0 : k ** (-5 / 3)), ks.slice(0, 32), { viscosity: 0, top: 160, step: 0.5, beyond: 16 });
    const constant = (-0.5 * loss.reduce((a, t) => a + t, 0)) ** (-2 / 3);
    assert.ok(Math.abs(constant - 1.43) < 0.08, `Kolmogorov constant ${constant}`);
  }
  for (const spec of ['dynamic', 'chollet-lesieur', 'spectral-dynamic', 'slope', 'edqnm']) {
    // Each closure removes exactly the energy it reports: dE/dt = −(viscous + closure).
    const solver = new Solver3({ n: 32, K: 10, flow: { viscosity: 0.004 }, closure: closure3(spec, 10, 32) });
    startOverTerrain(solver, 0, 0.8, 5);
    solver.advance(1, 2, 0.05);
    const before = moments3(solver.state, solver.modes).energy;
    solver.dt = 1e-4;
    solver.step();
    const after = moments3(solver.state, solver.modes);
    const lost = drain3(solver.state, solver.closure!.damping(), solver.count) + (solver.closure!.explicitDrain ?? 0) + 2 * 0.004 * after.enstrophy;
    assert.ok(lost > 0 && Math.abs((before - after.energy) / 1e-4 / lost - 1) < 2e-3, `${spec}: energy budget ${(before - after.energy) / 1e-4} against ${lost}`);
  }
  {
    const n = 8;
    const fft = new Fft3(n);
    const re = Float64Array.from({ length: n ** 3 }, (_, i) => Math.sin(1.7 * i));
    const im = Float64Array.from({ length: n ** 3 }, (_, i) => Math.cos(0.3 * i * i));
    const [r0, i0] = [re.slice(), im.slice()];
    fft.forward(re, im);
    for (const [kx, ky, kz] of [[1, 2, 3], [0, 0, 5], [7, 1, 0]]) {
      let a = 0;
      let b = 0;
      for (let x = 0; x < n; x++) for (let y = 0; y < n; y++) for (let z = 0; z < n; z++) {
        const phase = (-TAU * (kx * x + ky * y + kz * z)) / n;
        const j = (x * n + y) * n + z;
        a += r0[j] * Math.cos(phase) - i0[j] * Math.sin(phase);
        b += r0[j] * Math.sin(phase) + i0[j] * Math.cos(phase);
      }
      const j = (kx * n + ky) * n + kz;
      assert.ok(Math.abs(a - re[j]) < 1e-10 && Math.abs(b - im[j]) < 1e-10, 'FFT differs from the direct sum');
    }
    fft.inverse(re, im);
    assert.ok(re.every((v, i) => Math.abs(v / n ** 3 - r0[i]) < 1e-12), 'FFT round trip');
  }
  {
    // A single shear mode decays at exactly ν|k|².
    const solver = new Solver3({ n: 16, K: 5, flow: { viscosity: 0.1 } });
    const u = solver.physicalVelocity();
    for (let j = 0; j < u[0].length; j++) u[0][j] = Math.sin(((j % 16) * TAU) / 16);
    solver.loadPhysical(u);
    solver.advance(1, 2, 0.05);
    assert.ok(Math.abs(moments3(solver.state, solver.modes).energy - 0.25 * Math.exp(-0.2)) < 1e-12);
  }
  {
    // The Taylor–Green vortex starts with E = 1/8 and ½⟨ω²⟩ = 3/8.
    const solver = new Solver3({ n: 16, K: 5, flow: { viscosity: 0 } });
    const u = solver.physicalVelocity();
    for (let j = 0; j < u[0].length; j++) {
      const [x, y, z] = [Math.floor(j / 256), Math.floor(j / 16) % 16, j % 16].map((i) => (i * TAU) / 16);
      u[0][j] = Math.sin(x) * Math.cos(y) * Math.cos(z);
      u[1][j] = -Math.cos(x) * Math.sin(y) * Math.cos(z);
      u[2][j] = 0;
    }
    solver.loadPhysical(u);
    const { energy, enstrophy } = moments3(solver.state, solver.modes);
    assert.ok(Math.abs(energy - 0.125) < 1e-12 && Math.abs(enstrophy - 0.375) < 1e-12);
  }
  const { instant, order } = identity();
  assert.ok(Math.abs(instant.nonlinear) < 1e-12, `nonlinear term changes energy: ${instant.nonlinear}`);
  assert.ok(Math.abs(instant.budget) < 1e-12, `energy budget does not close: ${instant.budget}`);
  assert.ok(order.every((p) => p > 3.5), `budget converges with order ${order}`);
  {
    // The adaptive closure keeps an under-resolved flow over terrain finite and within its bounds.
    const solver = terrainSolver(32, 'adaptive');
    startOverTerrain(solver, CASE.stream, CASE.eddies, CASE.seed);
    const before = moments3(solver.state, solver.modes).energy;
    solver.advance(1, 2, CASE.eta);
    const closure = solver.closure as CascadeClosure3;
    const rms = Math.sqrt(2 * moments3(solver.state, solver.modes).enstrophy);
    assert.ok(solver.isFinite() && moments3(solver.state, solver.modes).energy < before);
    assert.ok(closure.speed >= 0.099 * rms && closure.speed <= 0.501 * rms);
  }
  log('three-dimensional verification passed');
}

const [command, ...args] = process.argv.slice(2);
if (command === 'verify') verify();
else if (command === 'identity') identity();
else if (command === 'reference') reference();
else if (command === 'wall' && Number(args[0]) > 0 && Number(args[1]) > 0) wall(Number(args[0]), Number(args[1]));
else if (command === 'les' && Number(args[0]) > 0 && args.length > 1) les(Number(args[0]), args.slice(1));
else if (command === 'tgv' && Number(args[0]) > 0 && args.length === 2) taylorGreen(Number(args[0]), args[1]);
else {
  console.error('usage: three-d.ts verify | identity | reference | wall <n> <eta> | les <n> <closure>… | tgv <n> <closure>');
  process.exit(1);
}
