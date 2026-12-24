// Validation of the dimension-generic Navier–Stokes solver in d = 2, 3, 4, 5.
//
//   node --import tsx scripts/higher-d-validation.ts
//
// Checks, each written to data/higher-d/validation.json:
//   1. manufactured solution with a non-gradient nonlinear term: error and order in dt
//   2. spatial spectral convergence at fixed (negligible) dt
//   3. energy identity dE/dt = −ν⟨|∇u|²⟩ on a random band-limited field, for both
//      integrators: the default exponential Heun and the Adams–Bashforth variant
import { mkdirSync, writeFileSync } from 'node:fs';
import { NavierStokesND } from '../src/lib/nd/solver';

const NU = 0.05;
const SIGMA = 1;

/** u = a(t)G, G_i = sin(m x_{i+1}), a = e^{−σt}; forcing f = (ȧ + νm²a)G + a²N with N = (G·∇)G. */
function manufactured(d: number, n: number, dt: number, method: 'heun' | 'ab2', m = 1, T = 1) {
  const size = n ** d;
  const coord = (idx: number, axis: number) => (2 * Math.PI * (Math.floor(idx / n ** axis) % n)) / n;
  const solver = new NavierStokesND(d, n, NU);
  const field = (t: number) => {
    const a = Math.exp(-SIGMA * t);
    return Array.from({ length: d }, (_, i) => {
      const out = new Float64Array(size);
      for (let k = 0; k < size; k++) out[k] = a * Math.sin(m * coord(k, (i + 1) % d));
      return out;
    });
  };
  const force = (t: number) => {
    const a = Math.exp(-SIGMA * t);
    const da = -SIGMA * a;
    return Array.from({ length: d }, (_, i) => {
      const out = new Float64Array(size);
      for (let k = 0; k < size; k++) {
        const G = Math.sin(m * coord(k, (i + 1) % d));
        const N = m * Math.sin(m * coord(k, (i + 2) % d)) * Math.cos(m * coord(k, (i + 1) % d));
        out[k] = (da + NU * m * m * a) * G + a * a * N;
      }
      return out;
    });
  };
  solver.setVelocity(field(0));
  const steps = Math.round(T / dt);
  for (let k = 0; k < steps; k++) {
    if (method === 'heun') solver.step(dt, force);
    else solver.stepAB2(dt, force(solver.time));
  }
  solver.refresh();
  const exact = field(solver.time);
  let worst = 0;
  for (let i = 0; i < d; i++) {
    let e = 0;
    let q = 0;
    for (let k = 0; k < size; k++) {
      e += (solver.u[i][k] - exact[i][k]) ** 2;
      q += exact[i][k] ** 2;
    }
    worst = Math.max(worst, Math.sqrt(e / q));
  }
  return worst;
}

/** Relative error of the energy identity, worst over the run. */
function energyIdentity(d: number, n: number, dt: number, steps: number, method: 'heun' | 'ab2') {
  const nu = 0.01;
  const size = n ** d;
  let seed = 2024;
  const rand = () => {
    seed = (seed * 1664525 + 1013904223) >>> 0;
    return seed / 4294967296;
  };
  const modes: { k: number[]; a: number[]; b: number[]; amp: number }[] = [];
  const enumerate = (axis: number, cur: number[]) => {
    if (axis === d) {
      const k2 = cur.reduce((p, x) => p + x * x, 0);
      if (k2 > 0) modes.push({ k: cur.slice(), a: Array.from({ length: d }, () => rand() - 0.5), b: Array.from({ length: d }, () => rand() - 0.5), amp: 1 / k2 });
      return;
    }
    for (let v = -1; v <= 1; v++) enumerate(axis + 1, [...cur, v]);
  };
  enumerate(0, []);
  const field = Array.from({ length: d }, () => new Float64Array(size));
  for (let idx = 0; idx < size; idx++) {
    const x = Array.from({ length: d }, (_, a) => (2 * Math.PI * (Math.floor(idx / n ** a) % n)) / n);
    for (const m of modes) {
      const phase = m.k.reduce((p, kk, a) => p + kk * x[a], 0);
      for (let c = 0; c < d; c++) field[c][idx] += m.amp * (m.a[c] * Math.cos(phase) + m.b[c] * Math.sin(phase));
    }
  }
  const solver = new NavierStokesND(d, n, nu);
  solver.setVelocity(field);
  solver.refresh();
  const budget = () => {
    let e = 0;
    let dis = 0;
    for (let c = 0; c < d; c++) {
      for (let i = 0; i < size; i++) {
        const p = solver.re[c][i] ** 2 + solver.im[c][i] ** 2;
        e += p;
        dis += solver.k2[i] * p;
      }
    }
    return { E: e / (2 * size * size), D: dis / (size * size) };
  };
  let worst = 0;
  for (let k = 0; k < steps; k++) {
    const before = budget();
    if (method === 'heun') solver.step(dt);
    else solver.stepAB2(dt);
    solver.refresh();
    const after = budget();
    const rate = (after.E - before.E) / dt;
    const expected = -nu * 0.5 * (before.D + after.D);
    worst = Math.max(worst, Math.abs(rate - expected) / Math.abs(expected));
  }
  return worst;
}

const order = (a: number, b: number) => Math.log2(a / b);
const result: Record<string, unknown> = { nu: NU, sigma: SIGMA, date: new Date().toISOString().slice(0, 10) };

const temporal: Record<string, unknown>[] = [];
for (const [d, n] of [[2, 16], [3, 16], [4, 8]] as const) {
  for (const method of ['heun', 'ab2'] as const) {
    const e = [0.02, 0.01, 0.005].map((dt) => manufactured(d, n, dt, method));
    const row = { d, n, method, errors: e, order: [order(e[0], e[1]), order(e[1], e[2])] };
    temporal.push(row);
    console.log(`MMS d=${d} n=${n} ${method}: ${e.map((x) => x.toExponential(3)).join('  ')}  order ${row.order.map((x) => x.toFixed(2)).join(', ')}`);
  }
}
result.temporal = temporal;

const spatial: Record<string, unknown>[] = [];
for (const d of [2, 3]) {
  const errors = [4, 8, 16].map((n) => manufactured(d, n, 1 / 2000, 'heun', 2, 0.5));
  spatial.push({ d, m: 2, n: [4, 8, 16], errors });
  console.log(`spatial d=${d} m=2: n=4 ${errors[0].toExponential(2)}  n=8 ${errors[1].toExponential(2)}  n=16 ${errors[2].toExponential(2)}`);
}
result.spatial = spatial;

const energy: Record<string, unknown>[] = [];
for (const [d, n] of [[2, 16], [3, 16], [4, 8]] as const) {
  const dts = [0.002, 0.001, 0.0005];
  const heun = dts.map((dt) => energyIdentity(d, n, dt, Math.round(0.1 / dt), 'heun'));
  const ab2 = dts.map((dt) => energyIdentity(d, n, dt, Math.round(0.1 / dt), 'ab2'));
  energy.push({ d, n, dt: dts, heun, ab2, orderHeun: [order(heun[0], heun[1]), order(heun[1], heun[2])], orderAB2: [order(ab2[0], ab2[1]), order(ab2[1], ab2[2])] });
  console.log(`energy d=${d} n=${n}: heun ${heun.map((x) => x.toExponential(2)).join(' ')}  ab2 ${ab2.map((x) => x.toExponential(2)).join(' ')}`);
}
result.energy = energy;

mkdirSync('data/higher-d', { recursive: true });
writeFileSync('data/higher-d/validation.json', `${JSON.stringify(result, null, 2)}\n`);
console.log('wrote data/higher-d/validation.json');
