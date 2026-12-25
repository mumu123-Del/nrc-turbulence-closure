// The exact enstrophy budget of a stationary LES, shell by shell:
//     Π(k) = Σ_{|k'| > k} 2 (r + ν|k'|² + μ) |ω̂|²  (+ the time derivative, which averages out)
// so the flux through any wavenumber inside the absorbing layer is fixed by what is damped above
// it. Two consequences: Π(K) = 0 whatever the closure, and an "effective speed" s = Π/I computed
// from the measured flux obeys dlnΠ/dκ = −2r/s identically, so it cannot explain the attenuation.
// Usage: node --import tsx scripts/flux-budget.ts [seed] [span] [cfl]
import { readFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS } from '../src/lib/turbulence/experiments';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { modeTable, spectralFlux } from '../src/lib/turbulence/spectral';

const [seed, span, cfl] = [Number(process.argv[2] ?? 2), Number(process.argv[3] ?? 24), Number(process.argv[4] ?? 2)];
const K = 42;
const flow = FLOWS.forced.flow;
const table = modeTable(K);
const raw = readFileSync(`data/dns/forced-${seed}-full.bin`);
const closure = new NonReflectingClosure(K);
const solver = new VorticitySolver({ flow, K, n: 128, closure });
solver.setState(new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length)));
const jac = new Float64Array(solver.state.length);
const flux = new Float64Array(K + 1);
const sink = new Float64Array(K + 1);
let samples = 0;
for (let t = 0.05; t <= span + 1e-9; t += 0.05) {
  solver.advance(0.05, cfl);
  if (t < span / 3) continue;
  solver.jacobian(solver.state, jac, false);
  const pi = spectralFlux(solver.state, jac, table).enstrophy;
  const rate = closure.damping();
  const above = new Float64Array(K + 1);
  for (let m = 0; m < table.count; m++) {
    const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
    const loss = 2 * (rate[m] + flow.viscosity * table.k2[m] + flow.drag) * z;
    // spectralFlux counts shell (k−1, k] as inside k
    const shell = Math.ceil(Math.sqrt(table.k2[m]) - 1e-9);
    for (let k = 0; k < Math.min(shell, K + 1); k++) above[k] += loss;
  }
  for (let k = 0; k <= K; k++) {
    flux[k] += pi[k];
    sink[k] += above[k];
  }
  samples++;
}
const rows = [];
for (let k = 20; k <= K; k++) rows.push({ k, flux: flux[k] / samples, dampedAbove: sink[k] / samples });
console.log(JSON.stringify({ case: 'flux-budget', K, seed, span, cfl, dt: solver.dt, samples, rows }));
