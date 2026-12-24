// Cross-checks SolverNd against the independently written NavierStokesND (src/lib/nd/solver.ts).
//
// The energy identity and the exact decay of a shear mode do not test the nonlinear term: a wrong
// coefficient or sign still conserves energy, and a shear mode has no nonlinearity at all. Two
// separate implementations that agree on a turbulent field do test it. As a measure of how much of
// the answer the nonlinear term decides, each run also reports the distance between the solution
// and the one obtained with the nonlinear term switched off.
//
// Usage: node --import tsx scripts/cross-check.ts
import { NavierStokesND } from '../src/lib/nd/solver';
import { seededRandom } from '../src/lib/turbulence/solver';
import { SolverNd } from '../src/lib/turbulence/solverNd';

const emit = (r: object) => console.log(JSON.stringify(r));
const copy = (fields: Float64Array[]) => fields.map((f) => f.slice());
// NavierStokesND makes its first grid index the fastest-varying one, SolverNd the slowest. The same flat
// array is therefore the same field if the components are listed in the opposite order.
const flip = (fields: Float64Array[]) => copy(fields).reverse();
const distance = (a: Float64Array[], b: Float64Array[]) => {
  let diff = 0;
  let norm = 0;
  for (let c = 0; c < a.length; c++) for (let i = 0; i < a[c].length; i++) { diff += (a[c][i] - b[c][i]) ** 2; norm += b[c][i] ** 2; }
  return Math.sqrt(diff / norm);
};

// [d, n, highest wavenumber of the initial field]. The two solvers truncate differently (a sphere
// |k| ≤ K here, a cube |k_i| ≤ n/3 there), so the initial field must stay far enough below the
// cutoff that the first two generations of the nonlinear interaction fit inside both.
const CASES = [[2, 32, 3], [3, 32, 3], [3, 16, 2], [4, 16, 2], [3, 16, 3]] as const;
for (const [d, n, K] of CASES) {
  const viscosity = 0.01;
  const mine = new SolverNd({ d, n, K: Math.floor((n - 1) / 3), viscosity });
  // A random solenoidal field with |k| ≤ 3, built in my spectral representation.
  const random = seededRandom(100 + d);
  const spectrum = Array.from({ length: d }, () => new Float64Array(2 * mine.count));
  for (let m = 0; m < mine.count; m++) {
    if (mine.k2[m] > K * K) continue;
    for (const component of spectrum) {
      component[2 * m] = random() - 0.5;
      component[2 * m + 1] = random() - 0.5;
    }
  }
  mine.setState(spectrum);
  const scale = Math.sqrt(0.5 / mine.energy());
  for (const component of mine.state) for (let i = 0; i < component.length; i++) component[i] *= scale;
  const initial = copy(mine.velocity());
  const initialEnergy = mine.energy();

  const theirs = new NavierStokesND(d, n, viscosity);
  theirs.setVelocity(flip(initial));
  // Linear control: the same field decaying under viscosity alone.
  const linear = new SolverNd({ d, n, K: Math.floor((n - 1) / 3), viscosity });
  linear.loadPhysical(copy(initial));
  const target = 0.3;
  const steps = 100;
  mine.dt = target / 50;
  for (let i = 0; i < 50; i++) mine.step();
  for (let i = 0; i < steps; i++) theirs.step(target / steps);
  theirs.refresh();
  // Viscous decay of every mode, exactly.
  for (let m = 0; m < linear.count; m++) {
    const decay = Math.exp(-viscosity * linear.k2[m] * target);
    for (const component of linear.state) { component[2 * m] *= decay; component[2 * m + 1] *= decay; }
  }
  const a = copy(mine.velocity());
  const b = flip(theirs.u);
  const c = copy(linear.velocity());
  emit({
    d, n, initialWavenumber: K, time: target, initialEnergy,
    energy: { mine: mine.energy(), linear: linear.energy() },
    // relative L2 distance of the velocity fields
    solverVersusSolver: distance(a, b),
    solverVersusLinear: distance(a, c),
  });
}
