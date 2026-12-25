// Navier–Stokes and the closures in d = 2, 3, 4 dimensions, one solver for all.
// Usage: node --import tsx scripts/higher-d.ts …
//
//   verify                       identities and exact solutions in every dimension (part of npm test)
//   reference <n> <viscosity>    4-D decaying turbulence on n⁴; writes data/4d/reference-<n>.bin
//   les <n> <closure>…           coarse 4-D runs from the reference, scored against it
//   subgrid <d> <n> <viscosity> <seed>   exact subgrid loss against the laws fitted in 3-D
//   timing                       seconds per step of each grid
//
// A closure is `none`, `local` (speed from the spectrum, speedlaw.ts) or `fixed:<order>:<rate at K>`.
import assert from 'node:assert/strict';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { FftNd } from '../src/lib/turbulence/fftnd';
import { Solver3, moments3 } from '../src/lib/turbulence/solver3';
import { FixedClosureNd, LocalClosureNd, SlopeClosureNd, SolverNd, type ClosureNd } from '../src/lib/turbulence/solverNd';
import { seededRandom } from '../src/lib/turbulence/solver';
import { shellFit, slopeLaw } from '../src/lib/turbulence/closures3';

const TAU = 2 * Math.PI;
const log = (t: string) => process.stderr.write(`${t}\n`);
const emit = (r: object) => console.log(JSON.stringify(r));

/** Random solenoidal field with E(k) ∝ k⁴·exp(−2k²/k₀²), normalised to the energy `energy`. */
function randomField(solver: SolverNd, seed: number, energy: number, peak: number) {
  const random = seededRandom(seed);
  const u = Array.from({ length: solver.d }, () => new Float64Array(2 * solver.count));
  for (let m = 0; m < solver.count; m++) {
    const k = Math.sqrt(solver.k2[m]);
    const amplitude = k * Math.exp(-((k / peak) ** 2));
    for (const component of u) {
      component[2 * m] = amplitude * (random() - 0.5);
      component[2 * m + 1] = amplitude * (random() - 0.5);
    }
  }
  solver.setState(u);
  const scale = Math.sqrt(energy / solver.energy());
  for (const component of solver.state) for (let i = 0; i < component.length; i++) component[i] *= scale;
  solver.speed = 0;
}

function closureFor(spec: string, n: number, K: number, d: number): ClosureNd | null {
  const [kind, order, rate] = spec.split(':');
  if (kind === 'none') return null;
  const probe = new SolverNd({ d, n, K, viscosity: 0 });
  if (kind === 'slope') return new SlopeClosureNd(K, probe.k2, order ? Number(order) : 1);
  if (kind === 'local') return new LocalClosureNd(K, probe.k2);
  if (kind === 'fixed' && Number(order) > 0 && Number(rate) > 0) return new FixedClosureNd(K, probe.k2, Number(order), Number(rate));
  throw new Error(`Unknown closure "${spec}"`);
}

function verify() {
  // The FFT against the direct sum, in 2, 3 and 4 dimensions.
  for (const [n, d] of [[8, 2], [4, 3], [4, 4]] as const) {
    const fft = new FftNd(n, d);
    const size = n ** d;
    const re = Float64Array.from({ length: size }, (_, i) => Math.sin(1.7 * i));
    const im = Float64Array.from({ length: size }, (_, i) => Math.cos(0.3 * i * i));
    const [r0, i0] = [re.slice(), im.slice()];
    fft.forward(re, im);
    for (const target of [1, 5, size - 3]) {
      const k: number[] = [];
      let rest = target;
      for (let a = 0; a < d; a++) {
        k.unshift(rest % n);
        rest = Math.floor(rest / n);
      }
      let sr = 0;
      let si = 0;
      for (let j = 0; j < size; j++) {
        let phase = 0;
        let r = j;
        for (let a = d - 1; a >= 0; a--) {
          phase += k[a] * (r % n);
          r = Math.floor(r / n);
        }
        phase = (-TAU * phase) / n;
        sr += r0[j] * Math.cos(phase) - i0[j] * Math.sin(phase);
        si += r0[j] * Math.sin(phase) + i0[j] * Math.cos(phase);
      }
      assert.ok(Math.abs(sr - re[target]) < 1e-9 && Math.abs(si - im[target]) < 1e-9, `FFT differs from the direct sum for d = ${d}`);
    }
    fft.inverse(re, im);
    assert.ok(re.every((v, i) => Math.abs(v / size - r0[i]) < 1e-12), `FFT round trip d = ${d}`);
  }
  for (const [d, n, K] of [[2, 16, 5], [3, 16, 5], [4, 16, 5]] as const) {
    // A shear mode u_0 = sin x_1 decays at exactly ν|k|² = ν.
    const solver = new SolverNd({ d, n, K, viscosity: 0.1 });
    const u = Array.from({ length: d }, () => new Float64Array(n ** d));
    for (let j = 0; j < n ** d; j++) u[0][j] = Math.sin((Math.floor(j / n ** (d - 2)) % n * TAU) / n);
    solver.loadPhysical(u);
    assert.ok(Math.abs(solver.energy() - 0.25) < 1e-12, 'shear energy');
    solver.advance(1, 1.6, 0.05);
    assert.ok(Math.abs(solver.energy() - 0.25 * Math.exp(-0.2)) < 1e-11, `shear decay, d = ${d}`);
    // The explicit term does no work on any divergence-free field.
    const turbulent = new SolverNd({ d, n, K, viscosity: 0 });
    randomField(turbulent, 3, 0.5, 2.5);
    const power = turbulent.nonlinearPower();
    let scale = 0;
    for (let m = 0; m < turbulent.count; m++) for (let a = 0; a < d; a++) scale += Math.abs(turbulent.state[a][2 * m]) + Math.abs(turbulent.state[a][2 * m + 1]);
    assert.ok(Math.abs(power) < 1e-12 * Math.max(1, scale), `nonlinear power ${power} in d = ${d}`);
    // The field stays divergence-free.
    let divergence = 0;
    for (let m = 0; m < turbulent.count; m++) for (let part = 0; part < 2; part++) {
      let sum = 0;
      for (let a = 0; a < d; a++) sum += turbulent.k[a][m] * turbulent.state[a][2 * m + part];
      divergence = Math.max(divergence, Math.abs(sum));
    }
    assert.ok(divergence < 1e-12, `divergence ${divergence}`);
    // The energy budget: the loss over a step is ∫2νG dt, to second order in the step.
    const residuals = [0.02, 0.01].map((h) => {
      const s = new SolverNd({ d, n, K, viscosity: 0.05 });
      randomField(s, 5, 0.5, 2.5);
      s.dt = h;
      const before = s.energy();
      const powers: number[] = [];
      const steps = Math.round(0.2 / h);
      for (let i = 0; i < steps; i++) {
        powers.push(2 * 0.05 * s.gradient());
        s.step();
      }
      powers.push(2 * 0.05 * s.gradient());
      const drained = powers.reduce((x, p, i) => x + p * h * (i === 0 || i === steps ? 0.5 : 1), 0);
      return Math.abs(s.energy() - before + drained) / drained;
    });
    assert.ok(residuals[0] / residuals[1] > 3 && residuals[1] < 1e-3, `energy budget ${residuals}`);
  }
  {
    // In three dimensions the solver reproduces the dedicated 3-D solver.
    const n = 16;
    const K = 5;
    const field = Array.from({ length: 3 }, () => new Float64Array(n ** 3));
    const waves: [number, number, number][] = [[1, 0, 0], [0, 1, 1], [1, 1, 0], [0, 2, 1], [2, 0, 1]];
    for (let j = 0; j < n ** 3; j++) {
      const ix = Math.floor(j / (n * n));
      const iy = Math.floor(j / n) % n;
      const iz = j % n;
      waves.forEach(([a, b, c], q) => {
        const phase = (TAU * (a * ix + b * iy + c * iz)) / n + q;
        field[(q + 0) % 3][j] += 0.4 * Math.sin(phase + 1) + 0.2 * Math.cos(phase);
        field[(q + 1) % 3][j] -= 0.3 * Math.cos(phase - 1);
      });
    }
    const general = new SolverNd({ d: 3, n, K, viscosity: 0.02 });
    const dedicated = new Solver3({ n, K, flow: { viscosity: 0.02 } });
    general.loadPhysical(field);
    dedicated.loadPhysical([field[0].slice(), field[1].slice(), field[2].slice()]);
    assert.ok(Math.abs(general.energy() - moments3(dedicated.state, dedicated.modes).energy) < 1e-12, 'initial energy');
    general.dt = 0.01;
    dedicated.dt = 0.01;
    for (let i = 0; i < 30; i++) {
      general.step();
      dedicated.step();
    }
    const a = general.energy();
    const b = moments3(dedicated.state, dedicated.modes).energy;
    assert.ok(Math.abs(a / b - 1) < 1e-10, `3-D energies differ: ${a} ${b}`);
  }
  {
    // The unified closure runs in four dimensions and removes energy only at the top of the range.
    const probe = new SolverNd({ d: 4, n: 16, K: 5, viscosity: 0 });
    const solver = new SolverNd({ d: 4, n: 16, K: 5, viscosity: 0.01, closure: new LocalClosureNd(5, probe.k2) });
    randomField(solver, 9, 0.5, 2.5);
    const before = solver.energy();
    solver.advance(0.3, 1.6, 0.05);
    assert.ok(solver.isFinite() && solver.energy() < before);
  }
  log('higher-dimensional verification passed');
}

function timing() {
  for (const [d, n, K] of [[4, 16, 5], [4, 32, 10], [3, 32, 10]] as const) {
    const solver = new SolverNd({ d, n, K, viscosity: 0.01 });
    randomField(solver, 1, 0.5, 3);
    solver.dt = 0.01;
    solver.step();
    const began = performance.now();
    solver.step();
    emit({ d, n, K, modes: solver.count, secondsPerStep: (performance.now() - began) / 1000 });
  }
}

const REFERENCE = (n: number) => `data/4d/reference-${n}.bin`;
const CASE = { d: 4, energy: 0.5, peak: 2.5, seed: 11, interval: 0.25, span: 3, stored: 5 };

function reference(n: number, viscosity: number) {
  mkdirSync('data/4d', { recursive: true });
  const K = Math.floor((n - 1) / 3);
  const solver = new SolverNd({ d: CASE.d, n, K, viscosity });
  randomField(solver, CASE.seed, CASE.energy, CASE.peak);
  const keep = new SolverNd({ d: CASE.d, n: 16, K: CASE.stored, viscosity }).count;
  const frames = CASE.span / CASE.interval + 1;
  const record = new Float64Array(frames * CASE.d * 2 * keep);
  const series: object[] = [];
  const began = performance.now();
  for (let f = 0; f < frames; f++) {
    const steps = f > 0 ? solver.advance(CASE.interval) : 0;
    solver.state.forEach((u, a) => record.set(u.subarray(0, 2 * keep), (f * CASE.d + a) * 2 * keep));
    const dissipation = 2 * viscosity * solver.gradient();
    series.push({ time: solver.time, energy: solver.energy(), dissipation, kEta: K * (viscosity ** 3 / dissipation) ** 0.25, steps });
    writeFileSync(REFERENCE(n), new Uint8Array(record.buffer, 0, (f + 1) * CASE.d * 2 * keep * 8));
    log(`reference ${n} t=${solver.time.toFixed(2)} E=${solver.energy().toFixed(4)} K·η=${(series[f] as { kEta: number }).kEta.toFixed(2)} steps=${steps} ${((performance.now() - began) / 60000).toFixed(1)} min`);
  }
  emit({ case: 'reference', d: CASE.d, n, K, viscosity, setup: CASE, series });
}

function les(n: number, specs: string[], viscosity: number) {
  const K = Math.floor((n - 1) / 3);
  const raw = readFileSync(REFERENCE(32));
  const record = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const keep = new SolverNd({ d: CASE.d, n: 16, K: CASE.stored, viscosity }).count;
  const frames = record.length / (CASE.d * 2 * keep);
  const frame = (f: number) => Array.from({ length: CASE.d }, (_, a) => record.subarray((f * CASE.d + a) * 2 * keep, (f * CASE.d + a + 1) * 2 * keep));
  for (const spec of specs) {
    const solver = new SolverNd({ d: CASE.d, n, K, viscosity, closure: closureFor(spec, n, K, CASE.d) });
    solver.setState(frame(0));
    const scored = Math.round(0.75 * K);
    const near = solver.shell.findIndex((j) => j > scored);
    const rows: object[] = [];
    const began = performance.now();
    for (let f = 1; f < frames && solver.isFinite(); f++) {
      solver.advance(CASE.interval);
      const truth = frame(f);
      let difference = 0;
      let norm = 0;
      let tailModel = 0;
      let tailTruth = 0;
      for (let a = 0; a < CASE.d; a++) {
        for (let m = 0; m < solver.count; m++) {
          const dr = solver.state[a][2 * m] - truth[a][2 * m];
          const di = solver.state[a][2 * m + 1] - truth[a][2 * m + 1];
          const high = m >= near && near >= 0;
          if (!high) {
            difference += dr * dr + di * di;
            norm += truth[a][2 * m] ** 2 + truth[a][2 * m + 1] ** 2;
          } else {
            tailModel += solver.state[a][2 * m] ** 2 + solver.state[a][2 * m + 1] ** 2;
            tailTruth += truth[a][2 * m] ** 2 + truth[a][2 * m + 1] ** 2;
          }
        }
      }
      rows.push({ time: solver.time, error: Math.sqrt(difference / norm), tail: tailModel / tailTruth, energy: solver.energy() });
    }
    const closure = solver.closure as LocalClosureNd | null;
    emit({ case: 'les', d: CASE.d, n, K, closure: spec, finite: solver.isFinite(), rows, speed: closure && 'speed' in closure ? closure.speed : null, slope: closure && 'slope' in closure ? closure.slope : null, seconds: (performance.now() - began) / 1000 });
    log(`les ${n} ${spec} done`);
  }
}

/**
 * The exact subgrid loss at several cutoffs of a decaying flow, against the drain that the
 * three-dimensional laws κ(n) and q(n) predict. Nothing is fitted here.
 */
function subgrid(d: number, n: number, viscosity: number, seed: number) {
  const K = Math.floor((n - 1) / 3);
  const solver = new SolverNd({ d, n, K, viscosity });
  randomField(solver, seed, 0.5, 2.5);
  const cuts = [5, 6, 7].map((cut) => new SolverNd({ d, n, K: cut, viscosity }));
  for (let t = 1; t <= 6; t++) {
    solver.advance(0.5);
    const full = solver.transfer();
    for (const cut of cuts) {
      cut.setState(solver.state);
      const own = cut.transfer();
      const { slope, level } = shellFit(cut.shellEnergy(), cut.K);
      const { kappa, q } = slopeLaw(slope);
      const loss = new Float64Array(cut.K + 1);
      const shape = new Float64Array(cut.K + 1);
      for (let m = 0; m < cut.count; m++) {
        loss[cut.shell[m]] += own[m] - full[m];
        let p = 0;
        for (let a = 0; a < d; a++) p += cut.state[a][2 * m] ** 2 + cut.state[a][2 * m + 1] ** 2;
        shape[cut.shell[m]] += p * cut.k2[m] * (cut.k2[m] / cut.K ** 2) ** (q / 2);
      }
      const total = loss.reduce((x, y) => x + y, 0);
      const norm = shape.reduce((x, y) => x + y, 0);
      emit({
        case: 'subgrid', d, n, viscosity, seed, time: solver.time, K: cut.K, slope, loss: total,
        kappaMeasured: total / (cut.K ** 2.5 * level ** 1.5), kappaPredicted: kappa,
        share: Array.from(loss, (v) => v / total), sharePredicted: Array.from(shape, (v) => v / norm),
        kEta: K * (viscosity ** 3 / (2 * viscosity * solver.gradient())) ** 0.25,
      });
    }
  }
}

const [command, ...args] = process.argv.slice(2);
if (command === 'verify') verify();
else if (command === 'timing') timing();
else if (command === 'subgrid' && args.length === 4) subgrid(Number(args[0]), Number(args[1]), Number(args[2]), Number(args[3]));
else if (command === 'reference' && Number(args[0]) > 0 && Number(args[1]) > 0) reference(Number(args[0]), Number(args[1]));
else if (command === 'les' && Number(args[0]) > 0 && args.length > 2) les(Number(args[0]), args.slice(2), Number(args[1]));
else {
  console.error('usage: higher-d.ts verify | timing | reference <n> <viscosity> | les <n> <viscosity> <closure>…');
  process.exit(1);
}
