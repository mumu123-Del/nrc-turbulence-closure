// Λ(k) = Π(k) / (k^(5/2)·E(k)^(3/2)) in forced, statistically steady 3-D turbulence, computed
// directly from the spectrum and the energy flux. It does not use any normalisation of a closure.
//
// Kovasznay's closure Π = C^(−3/2)·k^(5/2)·E^(3/2) predicts Λ = C^(−3/2) = κ. It is the same
// statement as the cascade-speed law of speedlaw.ts, which is why this is the test of that law
// in three dimensions in a developed state, not a transient.
//
// Forcing: the energy of the modes |k| ≤ 2.5 is held fixed (a standard isotropic forcing).
// Usage: node --import tsx scripts/kovasznay-3d.ts <n> <viscosity> <span>
import { Solver3, moments3 } from '../src/lib/turbulence/solver3';
import { prefix3 } from '../src/lib/turbulence/spectral3';
import { modes3 } from '../src/lib/turbulence/spectral3';
import { seededRandom } from '../src/lib/turbulence/solver';

const [n, viscosity, span] = [Number(process.argv[2] ?? 32), Number(process.argv[3] ?? 0.012), Number(process.argv[4] ?? 30)];
const K = Math.floor(n / 3);
const solver = new Solver3({ n, K, flow: { viscosity } });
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

const shells = K + 1;
const sumE = new Float64Array(shells);
const sumT = new Float64Array(shells);
let samples = 0;
const began = performance.now();
const warm = span * 0.5;
for (let t = 0.5; t <= span + 1e-9; t += 0.5) {
  solver.advance(0.5, 1.6, 0.05);
  pin();
  if (t < warm) continue;
  solver.measure();
  // energy spectrum per shell and the nonlinear transfer per shell
  const e = new Float64Array(shells);
  const tr = new Float64Array(shells);
  for (let m = 0; m < modes.count; m++) {
    const shell = Math.round(Math.sqrt(modes.k2[m]));
    if (shell >= shells) continue;
    let p = 0;
    for (const u of solver.state) p += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
    e[shell] += (m === 0 ? 0.5 : 1) * p;
    tr[shell] += solver.transfer[m];
  }
  let cum = 0;
  for (let k = 0; k < shells; k++) {
    cum += tr[k];
    sumT[k] += -cum; // energy flux out of shells ≤ k
  }
  for (let k = 0; k < shells; k++) sumE[k] += e[k];
  samples++;
  if (Math.round(t * 2) % 10 === 0) process.stderr.write(`t=${t.toFixed(1)} E=${moments3(solver.state, modes).energy.toFixed(4)} ${((performance.now() - began) / 60000).toFixed(1)} min\n`);
}
const E = Array.from(sumE, (v) => v / samples);
const Pi = Array.from(sumT, (v) => v / samples);
const lambda = E.map((e, k) => (k >= 2 && e > 0 && Pi[k] > 0 ? Pi[k] / (k ** 2.5 * e ** 1.5) : NaN));
const epsilon = Pi[K];
let fitN = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
for (let k = 2; k <= Math.floor(K / 2); k++) {
  if (!(E[k] > 0)) continue;
  const x = Math.log(k), y = Math.log(E[k]);
  fitN++; sx += x; sy += y; sxx += x * x; sxy += x * y;
}
const slope = (fitN * sxy - sx * sy) / (fitN * sxx - sx * sx);
console.log(JSON.stringify({ n, K, viscosity, span, samples, epsilon, slope: -slope, E, Pi, lambda }));
