// node --import tsx scripts/turbulence-regression.ts
import assert from 'node:assert/strict';
import { FluxBalanceClosure } from '../src/lib/turbulence/afsc';
import { DualBalanceClosure, JansenHeldClosure, NRC_DESIGN, NonReflectingClosure } from '../src/lib/turbulence/closures';
import { compare, horizon } from '../src/lib/turbulence/experiments';
import { VorticitySolver, forcingField, randomVorticity, seededRandom, type FlowConfig } from '../src/lib/turbulence/solver';
import { SpectralGrid, exchange, invariants, modeTable, prefixCount } from '../src/lib/turbulence/spectral';
import { Solver3D, gridCoordinate, gridIndex, taylorGreen2D } from '../src/lib/threed/solver';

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
  // Three-dimensional solver: two exact solutions, reproduced to round-off.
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

console.log('turbulence regression passed');
