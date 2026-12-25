// node --import tsx scripts/turbulence-regression.ts
import assert from 'node:assert/strict';
import { closure3 } from '../src/lib/turbulence/closures3';
import { FluxBalanceClosure } from '../src/lib/turbulence/afsc';
import { KAPPA, localSpeed } from '../src/lib/turbulence/speedlaw';
import { DualBalanceClosure, JansenHeldClosure, NRC_DESIGN, NonReflectingClosure } from '../src/lib/turbulence/closures';
import { compare, horizon } from '../src/lib/turbulence/experiments';
import { VorticitySolver, forcingField, randomVorticity, seededRandom, type FlowConfig } from '../src/lib/turbulence/solver';
import { CascadeClosure3, Solver3 } from '../src/lib/turbulence/solver3';
import { ProfileTemplate3, meanLossShape } from '../src/lib/turbulence/template';
import { OracleDrain3 } from '../src/lib/turbulence/oracle';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';
import { SpectralGrid, exchange, invariants, modeTable, prefixCount } from '../src/lib/turbulence/spectral';
import { Solver3D, gridCoordinate, gridIndex, taylorGreen2D } from '../src/lib/threed/solver';
import { invariantSpace } from '../src/lib/turbulence/invariants';
import { NavierStokesND } from '../src/lib/nd/solver';

const inviscid: FlowConfig = { viscosity: 0, drag: 0, beta: 0, forcing: null };
const distance = (a: Float64Array, b: Float64Array) => Math.sqrt(a.reduce((s, v, i) => s + (v - b[i]) ** 2, 0));
const norm = (a: Float64Array) => Math.sqrt(a.reduce((s, v) => s + v * v, 0));

{
  // Smaller truncations are prefixes, so projections never need an index map.
  const small = modeTable(20);
  const large = modeTable(42);
  assert.equal(prefixCount(large, 20), small.count);
  for (let m = 0; m < small.count; m++) assert.deepEqual([large.kx[m], large.ky[m]], [small.kx[m], small.ky[m]]);
}

{
  // The Jacobian matches the direct convolution sum and conserves both invariants.
  const K = 8;
  const grid = new SpectralGrid(32, K);
  const { table } = grid;
  const w = randomVorticity(3, K, 4, 0.5);
  const jac = new Float64Array(w.length);
  grid.jacobian(w, table.count, jac, table.count);
  const field = new Map<string, [number, number]>();
  for (let m = 0; m < table.count; m++) {
    field.set(`${table.kx[m]},${table.ky[m]}`, [w[2 * m], w[2 * m + 1]]);
    field.set(`${-table.kx[m]},${-table.ky[m]}`, [w[2 * m], -w[2 * m + 1]]);
  }
  let worst = 0;
  for (let m = 0; m < table.count; m++) {
    let re = 0;
    let im = 0;
    for (const [key, p] of field) {
      const [px, py] = key.split(',').map(Number);
      const qx = table.kx[m] - px;
      const qy = table.ky[m] - py;
      const q = field.get(`${qx},${qy}`);
      if (!q) continue;
      const s = (px * qy - py * qx) / (px * px + py * py);
      re += s * (p[0] * q[0] - p[1] * q[1]);
      im += s * (p[0] * q[1] + p[1] * q[0]);
    }
    worst = Math.max(worst, Math.abs(re - jac[2 * m]), Math.abs(im - jac[2 * m + 1]));
  }
  assert.ok(worst < 1e-12, `Jacobian error ${worst}`);
  const budget = exchange(w, jac, table, 0, table.count);
  assert.ok(Math.abs(budget.enstrophy) < 1e-13 && Math.abs(budget.energy) < 1e-13);
}

{
  // Taylor–Green vortices decay at exactly 2ν + μ.
  const solver = new VorticitySolver({ flow: { ...inviscid, viscosity: 0.05, drag: 0.02 }, K: 10, n: 32, dt: 0.05 });
  const initial = solver.state;
  for (let m = 0; m < solver.table.count; m++) if (solver.table.k2[m] === 2) initial[2 * m] = 0.5;
  const before = initial.slice();
  for (let i = 0; i < 40; i++) solver.step();
  const expected = before.map((v) => v * Math.exp(-0.12 * 2));
  assert.ok(distance(solver.state, expected) < 1e-13);
}

{
  // The integrator is fourth-order accurate with every linear and forcing term active.
  const flow: FlowConfig = { viscosity: 1e-3, drag: 0.1, beta: 5, forcing: { wavenumber: 4, amplitude: 1 } };
  const start = randomVorticity(1, 20, 4, 0.5);
  const solve = (steps: number) => {
    const solver = new VorticitySolver({ flow, K: 20, n: 64, dt: 0.4 / steps });
    solver.setState(start);
    for (let i = 0; i < steps; i++) solver.step();
    return solver.state;
  };
  const exact = solve(512);
  const order = Math.log2(distance(solve(16), exact) / distance(solve(32), exact));
  assert.ok(Math.abs(order - 4) < 0.1, `convergence order ${order}`);
}

{
  // A long span must survive a flow that speeds up after the step was chosen.
  const flow: FlowConfig = { viscosity: 1e-4, drag: 0, beta: 0, forcing: { wavenumber: 4, amplitude: 6 } };
  const solver = new VorticitySolver({ flow, K: 31, n: 64, closure: new NonReflectingClosure(31) });
  solver.setState(randomVorticity(2, 31, 4, 0.05));
  const before = solver.maxSpeed();
  solver.advance(3);
  assert.ok(solver.isFinite() && solver.maxSpeed() > 2 * before);
  assert.ok(Math.abs(solver.time - 3) < 1e-9);
}

{
  // A smooth start leaves the measuring window empty; the cascade speed must stay physical.
  const flow: FlowConfig = { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } };
  const closure = new NonReflectingClosure(63);
  const solver = new VorticitySolver({ flow, K: 63, n: 128, closure });
  solver.setState(randomVorticity(1, 63, 4, 1));
  const start = invariants(solver.state, solver.table);
  for (let i = 0; i < 8; i++) {
    solver.advance(0.25);
    const now = invariants(solver.state, solver.table);
    assert.ok(closure.speed <= 0.51 * Math.sqrt(2 * now.enstrophy));
    assert.ok(now.energy > 0.5 * start.energy && now.energy < 2 * start.energy, `energy ${now.energy}`);
  }
}

{
  // Averaging the two shifted grids removes most of the aliasing at K = n/2 − 1.
  const K = 31;
  const w = randomVorticity(5, K, 12, 0.5);
  const wide = new VorticitySolver({ flow: inviscid, K, n: 64 });
  const exactGrid = new SpectralGrid(128, K);
  const exact = new Float64Array(w.length);
  const plain = new Float64Array(w.length);
  const shifted = new Float64Array(w.length);
  exactGrid.jacobian(w, exactGrid.table.count, exact, exactGrid.table.count);
  wide.jacobian(w, plain, false);
  wide.jacobian(w, shifted, true);
  const averaged = plain.map((v, i) => 0.5 * (v + shifted[i]));
  assert.ok(distance(plain, exact) / norm(exact) > 1e-3);
  assert.ok(distance(averaged, exact) < 0.2 * distance(plain, exact));
}

{
  // For any state the closure is energy neutral and never produces enstrophy.
  const K = 31;
  const table = modeTable(K);
  const grid = new SpectralGrid(64, 21);
  for (let seed = 1; seed <= 20; seed++) {
    const random = seededRandom(seed);
    const slope = 4 * random();
    const w = new Float64Array(2 * table.count).map((_, i) => (random() - 0.5) * table.k2[i >> 1] ** (-slope / 2));
    const jac = new Float64Array(w.length);
    grid.jacobian(w, grid.table.count, jac, grid.table.count);
    const closure = new NonReflectingClosure(K);
    closure.prepare(w, jac, 0.01);
    const rate = closure.damping();
    let energy = 0;
    let scale = 0;
    let enstrophy = 0;
    for (let m = 0; m < table.count; m++) {
      const z = w[2 * m] ** 2 + w[2 * m + 1] ** 2;
      energy += (rate[m] * z) / table.k2[m];
      scale += (Math.abs(rate[m]) * z) / table.k2[m];
      enstrophy += rate[m] * z;
    }
    assert.ok(Math.abs(energy) < 1e-12 * scale, `energy residual ${energy / scale}`);
    assert.ok(enstrophy >= 0, 'closure must not produce enstrophy');
  }
}

{
  // The layer transmits the designed fraction: exp(−2∫ r d ln k / s) = R.
  const { order, attenuation } = NRC_DESIGN;
  const speed = 0.7;
  const r0 = order * speed * attenuation;
  let integral = 0;
  const steps = 20000;
  for (let i = 0; i < steps; i++) integral += (r0 * Math.exp((2 * order * -10 * (i + 0.5)) / steps) * 10) / steps;
  assert.ok(Math.abs(Math.exp((-2 * integral) / speed) - Math.exp(-attenuation)) < 1e-5);
}

{
  // Inviscid, unforced: enstrophy decays monotonically while energy stays put.
  const solver = new VorticitySolver({ flow: inviscid, K: 31, n: 64, closure: new NonReflectingClosure(31) });
  solver.setState(randomVorticity(11, 31, 5, 0.5));
  const start = invariants(solver.state, solver.table);
  let previous = start.enstrophy;
  for (let i = 0; i < 40; i++) {
    solver.advance(0.25);
    const { enstrophy } = invariants(solver.state, solver.table);
    assert.ok(enstrophy <= previous * (1 + 1e-6), `enstrophy grew at t=${solver.time}`);
    previous = enstrophy;
  }
  const end = invariants(solver.state, solver.table);
  const drift = end.energy / start.energy - 1;
  console.log(`inviscid run to t = 10: energy ${(100 * drift).toFixed(3)}%, enstrophy ${(100 * (end.enstrophy / start.enstrophy - 1)).toFixed(1)}%`);
  assert.ok(Math.abs(drift) < 0.01);
  assert.ok(end.enstrophy < 0.7 * start.enstrophy);
}

{
  // The ported dual-balance closure closes both steady budgets of its source.
  const flow: FlowConfig = { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } };
  const solver = new VorticitySolver({ flow, K: 21, n: 64, closure: new NonReflectingClosure(21) });
  solver.setState(randomVorticity(3, 21, 4, 1));
  for (let i = 0; i < 120; i++) solver.advance(0.25);
  const closure = new DualBalanceClosure(21, flow);
  closure.prepare(solver.state);
  const rate = closure.damping();
  const { table, state } = solver;
  const input = exchange(state, forcingField(flow, table), table, 0, table.count);
  const residual = { energy: input.energy, enstrophy: input.enstrophy };
  for (let m = 0; m < table.count; m++) {
    const loss = 2 * (rate[m] + flow.viscosity * table.k2[m] + flow.drag) * (state[2 * m] ** 2 + state[2 * m + 1] ** 2);
    residual.enstrophy -= loss;
    residual.energy -= loss / table.k2[m];
  }
  assert.ok(closure.order > 0.51 && closure.order < 3.99, `order ${closure.order} is clipped`);
  assert.ok(Math.abs(residual.energy / input.energy) < 1e-3 && Math.abs(residual.enstrophy / input.enstrophy) < 1e-3);
}

{
  // Forecast skill against a small DNS; guards the closure against silent regressions.
  const flow: FlowConfig = { viscosity: 4e-4, drag: 0, beta: 0, forcing: null };
  const dns = new VorticitySolver({ flow, K: 85, n: 256 });
  dns.setState(randomVorticity(29, 40, 6, 0.5));
  dns.advance(3);
  const count = prefixCount(dns.table, 16);
  const start = dns.state.slice();
  const models = {
    none: new VorticitySolver({ flow, K: 21, n: 64 }),
    jansenHeld: new VorticitySolver({ flow, K: 21, n: 64, closure: new JansenHeldClosure(21, 1.5) }),
    nrc: new VorticitySolver({ flow, K: 31, n: 64, closure: new NonReflectingClosure(31) }),
  };
  for (const model of Object.values(models)) model.setState(start);
  dns.advance(2);
  const error = Object.fromEntries(
    Object.entries(models).map(([id, model]) => {
      model.advance(2);
      return [id, compare(model.state, dns.state, count).error];
    })
  );
  console.log('relative error at t = 2:', error);
  assert.ok(error.nrc < 0.8 * error.jansenHeld && error.nrc < 0.6 * error.none);
}

assert.ok(Math.abs(horizon([1, 0.95, 0.85], 0.5, 0.9) - 0.75) < 1e-12);


{
  // Any dimension: manufactured solution u = e^{−t}G with G_i = sin x_{i+1} and a
  // non-gradient nonlinear term, in 2, 3 and 4 dimensions. The first-order test
  // above is blind to nonlinearity, because the Taylor–Green vortex has none after
  // projection; this one does not, and the assertion below checks that it doesn't.
  const manufactured = (d: number, n: number) => {
    const nu = 0.05;
    const size = n ** d;
    const coord = (idx: number, axis: number) => (2 * Math.PI * (Math.floor(idx / n ** axis) % n)) / n;
    const solver = new NavierStokesND(d, n, nu);
    const field = (t: number) => Array.from({ length: d }, (_, i) => {
      const o = new Float64Array(size);
      for (let k = 0; k < size; k++) o[k] = Math.exp(-t) * Math.sin(coord(k, (i + 1) % d));
      return o;
    });
    const force = (t: number) => Array.from({ length: d }, (_, i) => {
      const o = new Float64Array(size);
      for (let k = 0; k < size; k++) {
        const G = Math.sin(coord(k, (i + 1) % d));
        const N = Math.sin(coord(k, (i + 2) % d)) * Math.cos(coord(k, (i + 1) % d));
        o[k] = (-Math.exp(-t) + nu * Math.exp(-t)) * G + Math.exp(-2 * t) * N;
      }
      return o;
    });
    solver.setVelocity(field(0));
    for (let k = 0; k < 100; k++) solver.step(0.01, force);
    solver.refresh();
    const exact = field(solver.time);
    let worst = 0;
    for (let i = 0; i < d; i++) {
      let e = 0;
      let nrm = 0;
      for (let k = 0; k < size; k++) {
        e += (solver.u[i][k] - exact[i][k]) ** 2;
        nrm += exact[i][k] ** 2;
      }
      worst = Math.max(worst, Math.sqrt(e / nrm));
    }
    return worst;
  };
  for (const [d, n] of [[2, 16], [3, 16], [4, 8]] as const) {
    const error = manufactured(d, n);
    assert.ok(error < 5e-4, `d=${d} manufactured-solution error ${error}`);
  }

{
  // Energy identity dE/dt = −ν⟨|∇u|²⟩ on a random band-limited field, in 2, 3 and 4
  // dimensions. The residual converges at second order in dt with the default
  // integrator; the Adams–Bashforth variant it replaced left a first-order residual.
  const residualAt = (d: number, n: number, dt: number, steps: number) => {
    const nu = 0.01;
    const size = n ** d;
    let seed = 2024;
    const rand = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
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
      solver.step(dt);
      solver.refresh();
      const after = budget();
      const rate = (after.E - before.E) / dt;
      const expected = -nu * 0.5 * (before.D + after.D);
      worst = Math.max(worst, Math.abs(rate - expected) / Math.abs(expected));
    }
    return worst;
  };
  for (const [d, n] of [[2, 16], [3, 16], [4, 8]] as const) {
    const error = residualAt(d, n, 0.001, 50);
    assert.ok(error < 1e-5, `d=${d} energy-identity residual ${error}`);
  }
}
  // Guard against the earlier blind spot: the projected nonlinear term must be
  // zero for Taylor–Green and non-zero for a non-gradient field.
  const tg = new Solver3D({ n: 16, viscosity: 0 });
  const [tu, tv, tw] = taylorGreen2D(16);
  tg.setVelocity(tu, tv, tw);
  tg.sync();
  const before = Float64Array.from(tg.U);
  tg.step(1e-3);
  tg.sync();
  const tgChange = Math.sqrt(tg.U.reduce((s, v, i) => s + (v - before[i]) ** 2, 0) / before.reduce((s, v) => s + v * v, 0));
  assert.ok(tgChange < 1e-15, `Taylor–Green should be a steady inviscid solution, changed by ${tgChange}`);
}

{
  // Three-dimensional solver: two exact solutions. Both are steady under the
  // projected nonlinear term, so this guards the linear and time terms only; the
  // block above tests the nonlinearity.
  const n = 16;
  const nu = 0.02;
  const size = n ** 3;
  const shear = new Float64Array(size);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) shear[gridIndex(n, x, y, z)] = Math.sin(gridCoordinate(y, n));
    }
  }
  const dt = 0.002;
  const solver = new Solver3D({ n, viscosity: nu });
  solver.setVelocity(shear, new Float64Array(size), new Float64Array(size));
  for (let i = 0; i < 250; i++) solver.step(dt);
  solver.sync();
  const decayed = shear.map((v) => v * Math.exp(-nu * solver.time));
  // The third component of these exact solutions is identically zero, so the
  // denominator needs a floor rather than a division by zero.
  const relative = (a: Float64Array, b: Float64Array) =>
    Math.sqrt(a.reduce((s, v, i) => s + (v - b[i]) ** 2, 0) / Math.max(1e-300, b.reduce((s, v) => s + v * v, 0)));
  assert.ok(relative(solver.U, decayed) < 1e-12, `shear flow error ${relative(solver.U, decayed)}`);
  assert.ok(solver.divergenceResidual() < 1e-14);

  const vortex = new Solver3D({ n, viscosity: nu });
  const [u, v, w] = taylorGreen2D(n);
  vortex.setVelocity(u, v, w);
  for (let i = 0; i < 250; i++) vortex.step(dt);
  vortex.sync();
  const [ue, ve, we] = taylorGreen2D(n, Math.exp(-2 * nu * vortex.time));
  const worst = Math.max(relative(vortex.U, ue), relative(vortex.V, ve), relative(vortex.W, we));
  assert.ok(worst < 1e-12, `Taylor–Green error ${worst}`);
  assert.ok(Math.abs(vortex.gradientSquare() / (2 * vortex.enstrophy()) - 1) < 1e-12);
}

assert.equal(horizon([1, 0.95, 0.93], 0.5, 0.9), 1);

{
  // The flux-based AFSC needs no forcing: it keeps a decaying flow finite, drains
  // enstrophy and stays inside its order bounds.
  const flow: FlowConfig = { viscosity: 0, drag: 0, beta: 0, forcing: null };
  const closure = new FluxBalanceClosure(31);
  const solver = new VorticitySolver({ flow, K: 31, n: 64, closure });
  solver.setState(randomVorticity(11, 31, 5, 0.5));
  const start = invariants(solver.state, solver.table);
  solver.advance(5);
  const end = invariants(solver.state, solver.table);
  assert.ok(solver.isFinite() && end.enstrophy < start.enstrophy && end.energy <= start.energy);
  assert.ok(closure.order >= FluxBalanceClosure.MIN_ORDER && closure.order <= FluxBalanceClosure.MAX_ORDER);
  assert.ok(closure.damping().every((rate) => rate >= 0));
}

{
  // The spectrum-only speed: exact on a power law, in any slope.
  const K = 42;
  const centres = Array.from({ length: 10 }, (_, i) => 23 + 0.9 * i);
  for (const n of [3, 5 / 3, 2.5]) {
    const found = localSpeed(centres, centres.map((k) => 1.5 * k ** -n), K)!;
    assert.ok(Math.abs(found.slope - n) < 1e-9 && Math.abs(found.exponent - (3 - n) / 2) < 1e-9);
    assert.ok(Math.abs(found.omega - Math.sqrt(1.5 * K ** (3 - n))) < 1e-9 && Math.abs(found.speed - KAPPA * found.omega) < 1e-12);
  }
  assert.equal(localSpeed([1, 2], [1, 1], K), null);
  // With it, NRC still conserves the resolved energy of a decaying flow and drains enstrophy.
  const flow: FlowConfig = { viscosity: 0, drag: 0, beta: 0, forcing: null };
  const closure = new NonReflectingClosure(31, { estimator: 'local' });
  const solver = new VorticitySolver({ flow, K: 31, n: 64, closure });
  solver.setState(randomVorticity(11, 31, 5, 0.5));
  const start = invariants(solver.state, solver.table);
  solver.advance(5);
  const end = invariants(solver.state, solver.table);
  assert.ok(solver.isFinite() && end.enstrophy < start.enstrophy && Math.abs(end.energy / start.energy - 1) < 0.02);
  assert.ok(closure.estimates.local > 0 && closure.estimates.flux > 0);
}

{
  // The mode-wise quadratic invariants of the Galerkin truncation: two in d = 2, one in d ≥ 3.
  // Small cases only; the full sweep is scripts/invariants.ts.
  const two = invariantSpace(2, 3, 20);
  assert.equal(two.dimension, 2, `d = 2 invariant dimension ${two.dimension}`);
  assert.equal(two.enstrophyProduction, 0n, 'enstrophy must be invariant in d = 2');
  const three = invariantSpace(3, 2, 20);
  assert.equal(three.dimension, 1, `d = 3 invariant dimension ${three.dimension}`);
  assert.equal(three.onlyEnergy, true, 'the d = 3 invariant must be the energy');
  assert.notEqual(three.enstrophyProduction, 0n, 'enstrophy cannot be invariant in d = 3');
  assert.equal(three.verified, 3, 'independent verification');
  // d = 4, 5, 6 need more samples than pairs and are too slow for a regression test;
  // they are covered by results/invariants/ and scripts/invariants.ts.
  // The closed forms of the absorbing layer: both must solve the transport ODE they were derived
  // from, dA/dkappa = -(2 r/s0) A^q, with q = 1 for the linear model and q = 2/3 for the
  // self-consistent one. This checks the algebra of docs/absorbing-layer.md, not the physics.
  const order = 8;
  const K = 42;
  const r0 = 6;
  const s0 = 1.2;
  const rate = (k: number) => r0 * (k / K) ** (2 * order);
  const steps = 200000;
  for (const [name, exponent, closed] of [
    ['linear', 1, (q: number) => Math.exp((-2 * q) / s0)],
    ['self-consistent', 2 / 3, (q: number) => Math.max(0, 1 - (2 * q) / (3 * s0)) ** 3],
  ] as const) {
    let A = 1;
    let Q = 0;
    let worst = 0;
    for (let i = 0; i < steps; i++) {
      const k = K * (0.5 + 0.5 * (i / steps));
      const dkappa = (0.5 * K) / k / steps;
      A -= ((2 * rate(k)) / s0) * A ** exponent * dkappa;
      Q += rate(k) * dkappa;
      // Compare only where the closed form is still meaningful.
      const target = closed(Q);
      if (i % 20000 === 19999 && target > 1e-6) worst = Math.max(worst, Math.abs(A / target - 1));
    }
    assert.ok(worst < 1e-4, `${name} closed form deviates by ${worst}`);
  }
  // The design rules: both reach the prescribed transmission at the cutoff.
  const R = Math.exp(-4);
  const linearRule = (p: number) => p * s0 * Math.log(1 / R);
  const selfConsistentRule = (p: number) => 3 * p * s0 * (1 - R ** (1 / 3));
  // Q(K) for r = r0 (k/K)^2p is r0/(2p).
  assert.ok(Math.abs(Math.exp((-2 * (linearRule(order) / (2 * order))) / s0) - R) < 1e-12);
  assert.ok(Math.abs((1 - (2 * (selfConsistentRule(order) / (2 * order))) / (3 * s0)) ** 3 - R) < 1e-12);
  assert.ok(selfConsistentRule(order) / linearRule(order) < 0.56);
}

{
  // The energy-return option of both cascade closures: the closure part alone changes the resolved
  // energy by nothing when it is on (to round-off) and only removes it when it is off; neither
  // variant ever produces enstrophy.
  const flow: FlowConfig = { viscosity: 0, drag: 0, beta: 0, forcing: null };
  for (const returnEnergy of [true, false]) {
    const closure = new NonReflectingClosure(31, { returnEnergy });
    const solver = new VorticitySolver({ flow, K: 31, n: 64, closure });
    solver.setState(randomVorticity(11, 31, 5, 0.5));
    solver.advance(2);
    // The rate has to be taken at the state it is evaluated on.
    const jac = new Float64Array(solver.state.length);
    solver.jacobian(solver.state, jac, false);
    closure.prepare(solver.state, jac, 0.01);
    const rate = closure.damping();
    let energy = 0;
    let enstrophy = 0;
    let scale = 0;
    for (let m = 0; m < solver.table.count; m++) {
      const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
      energy += (rate[m] * z) / solver.table.k2[m];
      enstrophy += rate[m] * z;
      scale += (Math.abs(rate[m]) * z) / solver.table.k2[m];
    }
    if (returnEnergy) assert.ok(Math.abs(energy) < 1e-10 * scale, `2-D energy residual ${energy / scale}`);
    else assert.ok(energy > 0.05 * scale, `2-D without return should drain energy, got ${energy / scale}`);
    assert.ok(enstrophy > 0, '2-D closure must never produce enstrophy');
  }
  for (const returnEnergy of [false, true]) {
    const closure = new CascadeClosure3(modes3(10), { returnEnergy });
    const solver3 = new Solver3({ n: 32, K: 10, flow: { viscosity: 0 }, closure });
    const random = seededRandom(5);
    for (let m = 1; m < prefix3(solver3.modes, 8); m++) {
      for (const u of solver3.state) {
        u[2 * m] = random() - 0.5;
        u[2 * m + 1] = random() - 0.5;
      }
    }
    solver3.project(solver3.state);
    solver3.advance(1, 2, 0.05);
    solver3.measure();
    closure.prepare(solver3, 0.01);
    const rate = closure.damping();
    let weighted = 0;
    let scale = 0;
    for (let m = 0; m < solver3.count; m++) {
      let p = 0;
      for (let c = 0; c < 3; c++) p += solver3.state[c][2 * m] ** 2 + solver3.state[c][2 * m + 1] ** 2;
      weighted += p * rate[m];
      scale += p * Math.abs(rate[m]);
    }
    if (returnEnergy) assert.ok(Math.abs(weighted) < 1e-10 * scale, `3-D energy residual ${weighted / scale}`);
    else assert.ok(weighted > 0.05 * scale, `3-D without return should drain energy, got ${weighted / scale}`);
  }
}

{
  // `nrc:<gain>` must scale the whole profile by exactly <gain> and leave the default unchanged.
  const plain = closure3('nrc', 21, 64)!;
  const scaled = closure3('nrc:0.25', 21, 64)!;
  const solver = new Solver3({ n: 64, K: 21, flow: { viscosity: 0.004 }, closure: plain });
  const u = solver.physicalVelocity();
  const dx = (2 * Math.PI) / 64;
  for (let ix = 0; ix < 64; ix++) for (let iy = 0; iy < 64; iy++) for (let iz = 0; iz < 64; iz++) {
    const j = (ix * 64 + iy) * 64 + iz;
    u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
    u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
    u[2][j] = 0;
  }
  solver.loadPhysical(u);
  solver.advance(1, 2, 0.04);
  // Both closures see the same state; only the design constant differs.
  plain.prepare(solver, 0.01);
  scaled.prepare(solver, 0.01);
  const a = plain.damping();
  const b = scaled.damping();
  assert.ok(a.length === b.length && a.some((v) => v > 0));
  let worst = 0;
  for (let m = 0; m < a.length; m++) if (a[m] > 0) worst = Math.max(worst, Math.abs(b[m] / a[m] - 0.25));
  assert.ok(worst < 1e-12, `gain does not scale the profile uniformly: ${worst}`);
}

{
  // The oracle drain must extract exactly the prescribed loss in every shell.
  const n = 16;
  const K = 5;
  const modes = modes3(K);
  const target = Array.from({ length: K + 1 }, (_, k) => (k === 0 ? 0 : 0.01 * k));
  const closure = new OracleDrain3(modes, [0, 1], [target, target]);
  const solver = new Solver3({ n, K, flow: { viscosity: 0.01 }, closure });
  const random = seededRandom(3);
  for (let m = 1; m < modes.count; m++) {
    for (const u of solver.state) {
      u[2 * m] = random() - 0.5;
      u[2 * m + 1] = random() - 0.5;
    }
  }
  solver.project(solver.state);
  solver.measure();
  closure.prepare(solver, 0.01);
  const rate = closure.damping();
  const got = new Float64Array(K + 1);
  for (let m = 0; m < modes.count; m++) {
    const shell = Math.ceil(Math.sqrt(modes.k2[m]) - 1e-9);
    let energy = 0;
    for (const u of solver.state) energy += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
    got[shell] += 2 * rate[m] * energy;
  }
  for (let k = 1; k <= K; k++) {
    assert.ok(Math.abs(got[k] - target[k]) < 1e-12, `oracle shell ${k}: ${got[k]} vs ${target[k]}`);
  }
}

{
  // The profile template: normalisation, and both placements delivering the same total drain.
  const K = 10;
  const modes = modes3(K);
  const rows = [0.5, 1.5].map((time) => ({
    time,
    cuts: [{ K, loss: Array.from({ length: K + 1 }, (_, k) => (k === 0 ? 0 : k <= 6 ? 1 : -2)) }],
  }));
  const { shape, count } = meanLossShape(rows, K);
  assert.equal(count, 2);
  // Negative (backscatter) shells are clamped, and the rest sum to one.
  assert.ok(shape.slice(7).every((v) => v === 0));
  assert.ok(Math.abs(shape.reduce((a, b) => a + b, 0) - 1) < 1e-12);

  const totals: number[] = [];
  for (const mode of ['drain', 'rate'] as const) {
    const closure = new ProfileTemplate3(modes, shape, mode);
    const solver = new Solver3({ n: 32, K, flow: { viscosity: 0.004 }, closure });
    const random = seededRandom(11);
    for (let m = 1; m < modes.count; m++) {
      for (const u of solver.state) {
        u[2 * m] = random() - 0.5;
        u[2 * m + 1] = random() - 0.5;
      }
    }
    solver.project(solver.state);
    solver.measure();
    closure.prepare(solver, 0.01);
    const rate = closure.damping();
    let drain = 0;
    for (let m = 1; m < modes.count; m++) {
      let energy = 0;
      for (const u of solver.state) energy += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
      drain += 2 * rate[m] * energy;
      assert.ok(rate[m] >= 0, 'the template is a pure drain');
    }
    // Both placements are rescaled to the model's own flux, so the totals agree.
    totals.push(drain);
    assert.ok(Math.abs(drain - closure.target) < 1e-9 * Math.max(1, drain), `${mode} total ${drain} vs ${closure.target}`);
  }
  assert.ok(Math.abs(totals[0] - totals[1]) < 1e-9 * Math.max(1, totals[0]));
}

console.log('turbulence regression passed');
