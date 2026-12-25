// Validation and higher-dimensional runs of the dimension-free orthonormal solenoidal basis
// (O-SB) and its reduced-coordinate solver. Usage: node --import tsx scripts/basis-solver.ts …
//
//   verify                 basis algebra and solver identities in d = 2…6 (part of npm test)
//   compare <d> <n>        reduced solver against SolverNd and the independent NavierStokesND
//   run <d> <n> <viscosity>  decaying turbulence in arbitrary dimension, with spectra and budgets
//
// O-SB is a numerical tool, not a proof of regularity. It makes the divergence-free constraint
// hold by construction and reduces every mode from d to d−1 coordinates.
import assert from 'node:assert/strict';
import { mkdirSync, writeFileSync } from 'node:fs';
import { NavierStokesND } from '../src/lib/nd/solver';
import { HouseholderBasis, modeBases } from '../src/lib/turbulence/basis';
import { BasisSolverNd } from '../src/lib/turbulence/basisSolver';
import { SolverNd } from '../src/lib/turbulence/solverNd';
import { seededRandom } from '../src/lib/turbulence/solver';

const TAU = 2 * Math.PI;
const log = (text: string) => process.stderr.write(`${text}\n`);
const emit = (result: object) => console.log(JSON.stringify(result));

function randomSpectral(solver: SolverNd | BasisSolverNd, seed: number, energy: number, peak: number) {
  const random = seededRandom(seed);
  const d = solver.d;
  const count = solver.count;
  const k2 = solver instanceof BasisSolverNd ? solver.engine.k2 : solver.k2;
  const full = Array.from({ length: d }, () => new Float64Array(2 * count));
  for (let m = 0; m < count; m++) {
    const k = Math.sqrt(k2[m]);
    for (const component of full) {
      component[2 * m] = k * Math.exp(-((k / peak) ** 2)) * (random() - 0.5);
      component[2 * m + 1] = k * Math.exp(-((k / peak) ** 2)) * (random() - 0.5);
    }
  }
  if (solver instanceof BasisSolverNd) solver.setState(full);
  else solver.setState(full);
  const scale = Math.sqrt(energy / solver.energy());
  if (solver instanceof BasisSolverNd) {
    for (const component of solver.coeff) for (let i = 0; i < component.length; i++) component[i] *= scale;
  } else for (const component of solver.state) for (let i = 0; i < component.length; i++) component[i] *= scale;
  solver.speed = 0;
}

function verify() {
  // Basis algebra in dimensions where Gram–Schmidt would be needlessly delicate.
  for (const d of [2, 3, 4, 5, 6, 8]) {
    const random = seededRandom(100 + d);
    let worstOrthogonality = 0;
    let worstSolenoidal = 0;
    let worstProjection = 0;
    for (let trial = 0; trial < 20; trial++) {
      let k: number[] = Array.from({ length: d }, () => Math.round(6 * random()) - 3);
      if (!k.some((v) => v !== 0)) k = [1, ...k.slice(1)];
      const basis = new HouseholderBasis(k);
      const error = basis.error(k);
      worstOrthogonality = Math.max(worstOrthogonality, error.orthogonality);
      worstSolenoidal = Math.max(worstSolenoidal, error.solenoidal);
      const vector = Array.from({ length: d }, () => random() - 0.5);
      const projected = basis.project(vector);
      let dot = 0;
      for (let i = 0; i < d; i++) dot += projected[i] * k[i];
      worstProjection = Math.max(worstProjection, Math.abs(dot));
      const again = basis.project(projected);
      for (let i = 0; i < d; i++) worstProjection = Math.max(worstProjection, Math.abs(again[i] - projected[i]));
      const reconstructed = basis.reconstruct(basis.coordinates(vector));
      for (let i = 0; i < d; i++) worstProjection = Math.max(worstProjection, Math.abs(reconstructed[i] - projected[i]));
    }
    assert.ok(worstOrthogonality < 1e-12 && worstSolenoidal < 1e-12 && worstProjection < 1e-12, `basis d = ${d}: ${worstOrthogonality} ${worstSolenoidal} ${worstProjection}`);
    emit({ check: 'basis', d, worstOrthogonality, worstSolenoidal, worstProjection });
  }
  for (const [d, n] of [[2, 16], [3, 16], [4, 16], [5, 8], [6, 8]] as const) {
    const K = Math.floor((n - 1) / 3);
    const basis = new BasisSolverNd({ d, n, K, viscosity: 0.05 });
    randomSpectral(basis, 7, 0.5, 2.5);
    const initialEnergy = basis.energy();
    assert.ok(Math.abs(initialEnergy - 0.5) < 1e-12, `initial energy d = ${d}: ${initialEnergy}`);
    // A shear mode decays at exactly ν|k|², with no nonlinearity.
    const shear = new BasisSolverNd({ d, n, K, viscosity: 0.1 });
    const u = Array.from({ length: d }, () => new Float64Array(n ** d));
    for (let j = 0; j < n ** d; j++) u[0][j] = Math.sin((Math.floor(j / n ** (d - 2)) % n * TAU) / n);
    shear.loadPhysical(u);
    assert.ok(Math.abs(shear.energy() - 0.25) < 1e-12, `shear energy d = ${d}`);
    shear.advance(1, 1.6, 0.05);
    assert.ok(Math.abs(shear.energy() - 0.25 * Math.exp(-0.2)) < 1e-11, `shear decay d = ${d}`);
    // The explicit term does no work in reduced coordinates either.
    const power = basis.nonlinearPower();
    assert.ok(Math.abs(power) < 1e-11, `nonlinear power d = ${d}: ${power}`);
    // Energy budget over a short interval, trapezoidal in time.
    const residuals = [0.02, 0.01].map((h) => {
      const s = new BasisSolverNd({ d, n, K, viscosity: 0.05 });
      randomSpectral(s, 5, 0.5, 2.5);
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
    assert.ok(residuals[1] < 2e-3 && residuals[0] / residuals[1] > 2, `energy budget d = ${d}: ${residuals}`);
    emit({ check: 'solver', d, n, initialEnergy, nonlinearPower: power, budgetResiduals: residuals });
  }
  log('O-SB verification passed');
}

function compare(d: number, n: number) {
  const K = Math.floor((n - 1) / 3);
  const mine = new BasisSolverNd({ d, n, K, viscosity: 0.01 });
  randomSpectral(mine, 100 + d, 0.5, Math.min(2.5, K / 2));
  const distance = (a: Float64Array[], b: Float64Array[]) => {
    let difference = 0;
    let norm = 0;
    for (let c = 0; c < a.length; c++) for (let i = 0; i < a[c].length; i++) {
      difference += (a[c][i] - b[c][i]) ** 2;
      norm += b[c][i] ** 2;
    }
    return Math.sqrt(difference / norm);
  };
  const initial = mine.velocity().map((field) => field.slice());
  const reference = new SolverNd({ d, n, K, viscosity: 0.01 });
  reference.loadPhysical(initial);
  const independent = d <= 4 ? new NavierStokesND(d, n, 0.01) : null;

  // NavierStokesND's first grid index varies fastest, SolverNd's last one does.
  independent?.setVelocity(copy(initial).reverse());
  const initialIndependentDistance = independent ? distance(initial, copy(independent.u).reverse()) : null;
  const initialReferenceDistance = distance(initial, reference.velocity());
  mine.advance(0.3, 1.6, 0.006);
  reference.advance(0.3, 1.6, 0.006);
  if (independent) {
    for (let i = 0; i < 50; i++) independent.step(0.006);
    independent.refresh();
  }
  const basisVelocity = mine.velocity().map((field) => field.slice());
  emit({
    d, n, time: mine.time,
    reducedVersusCartesian: distance(basisVelocity, reference.velocity()),
    initialVersusIndependent: initialIndependentDistance,
    initialVersusCartesian: initialReferenceDistance,
    reducedVersusIndependent: independent ? distance(basisVelocity, copy(independent.u).reverse()) : null,
    energy: { reduced: mine.energy(), cartesian: reference.energy(), independent: independent ? independentEnergy(independent) : null },
  });
}

function independentEnergy(solver: NavierStokesND) {
  let sum = 0;
  for (const component of solver.u) for (const value of component) sum += value * value;
  return sum / (2 * solver.u[0].length);
}

const copy = (fields: Float64Array[]) => fields.map((field) => field.slice());

function run(d: number, n: number, viscosity: number, span = 3) {
  mkdirSync('results/basis', { recursive: true });
  const solver = new BasisSolverNd({ d, n, K: Math.floor((n - 1) / 3), viscosity });
  randomSpectral(solver, 1000 + d, 0.5, Math.min(2.5, solver.K / 2));
  const initialEnergy = solver.energy();
  const rows: object[] = [];
  const began = performance.now();
  for (let t = 0.25; t <= span + 1e-9; t += 0.25) {
    solver.advance(0.25, 1.6, 0.01);
    const dissipation = 2 * viscosity * solver.gradient();
    rows.push({
      time: solver.time, energy: solver.energy(), dissipation, kEta: solver.K * (viscosity ** 3 / dissipation) ** 0.25,
      spectrum: Array.from(solver.shellEnergy()), nonlinearPower: solver.nonlinearPower(), steps: solver.steps,
    });
    log(`O-SB d=${d} n=${n} t=${solver.time.toFixed(2)} E=${solver.energy().toFixed(5)} eps=${dissipation.toExponential(2)} ${((performance.now() - began) / 60000).toFixed(1)} min`);
  }
  const seconds = (performance.now() - began) / 1000;
  emit({ case: 'osb', d, n, viscosity, span, initialEnergy, rows, seconds });
  writeFileSync(`results/basis/d${d}-n${n}.json`, JSON.stringify({ d, n, viscosity, span, initialEnergy, rows, seconds }));
}

const [command, ...args] = process.argv.slice(2);
if (command === 'verify') verify();
else if (command === 'compare' && args.length === 2) compare(Number(args[0]), Number(args[1]));
else if (command === 'run' && args.length >= 3) run(Number(args[0]), Number(args[1]), Number(args[2]), args[3] ? Number(args[3]) : 3);
else {
  console.error('usage: basis-solver.ts verify | compare <d> <n> | run <d> <n> <viscosity>');
  process.exit(1);
}
