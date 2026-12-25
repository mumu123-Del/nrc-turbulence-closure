// Tests the transmission formula of the absorbing layer.
//
// The transport model ∂Z/∂t + ∂(sZ)/∂κ = −2 r Z predicts how the flux of enstrophy decays inside the
// layer: Π(j+1)/Π(j) = exp(−2 r̄_j Δκ / s). Nothing in it is fitted: r is the closure's own rate and
// s its measured speed. This compares the prediction with the flux that the nonlinear term actually
// carries through each shell of a statistically steady forced flow.
//
// Usage: node --import tsx scripts/transmission.ts <K> [estimator]     2-D forced flow
//        node --import tsx scripts/transmission.ts 3d <n>               3-D Taylor–Green vortex, energy flux
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { spectralFlux } from '../src/lib/turbulence/spectral';
import { readFileSync } from 'node:fs';
import { CascadeClosure3, Solver3 } from '../src/lib/turbulence/solver3';
import { modes3 } from '../src/lib/turbulence/spectral3';


function threeD(n: number) {
  const K3 = Math.floor(n / 3);
  const closure3 = new CascadeClosure3(modes3(K3));
  const solver3 = new Solver3({ n, K: K3, flow: { viscosity: 1 / 1600 }, closure: closure3 });
  const u = solver3.physicalVelocity();
  const dx = (2 * Math.PI) / n;
  for (let ix = 0; ix < n; ix++) for (let iy = 0; iy < n; iy++) for (let iz = 0; iz < n; iz++) {
    const j = (ix * n + iy) * n + iz;
    u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
    u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
    u[2][j] = 0;
  }
  solver3.loadPhysical(u);
  const lo = Math.round(0.6 * K3);
  const measured3 = new Float64Array(K3 + 1);
  const predicted3 = new Float64Array(K3 + 1);
  // Local cascade speed per shell, in the same normalisation the closure uses for its window value:
  // s(k) = Π(k) / [k·E(k)·(k/K)^(2/3)]. In 2-D this ratio rises through the absorbing layer; the
  // sign in 3-D is the open question in docs/HANDOFF.md.
  const speedSum = new Float64Array(K3 + 1);
  const speedSamples = new Float64Array(K3 + 1);
  let count = 0;
  for (let t = 0.5; t <= 12; t += 0.5) {
    solver3.advance(0.5, 2, 0.04);
    if (t < 6) continue;
    solver3.measure();
    const { modes, transfer, state } = solver3;
    const gained = new Float64Array(K3 + 1);
    const content = new Float64Array(K3 + 1);
    const drain = new Float64Array(K3 + 1);
    const rate = closure3.damping();
    for (let m = 0; m < modes.count; m++) {
      const shell = Math.ceil(Math.sqrt(modes.k2[m]) - 1e-9);
      let e = 0;
      for (let c = 0; c < 3; c++) e += state[c][2 * m] ** 2 + state[c][2 * m + 1] ** 2;
      e *= m === 0 ? 0.5 : 1;
      gained[shell] += transfer[m];
      content[shell] += e;
      drain[shell] += rate[m] * e;
    }
    // Π(j): energy that the nonlinear term has carried out of the modes ≤ j.
    const flux = new Float64Array(K3 + 1);
    let total = 0;
    for (let j = 1; j <= K3; j++) {
      total -= gained[j];
      flux[j] = total;
    }
    if (!(flux[lo] > 0) || !(closure3.speed > 0)) continue;
    for (let j = lo; j <= K3; j++) {
      if (!(content[j] > 0)) continue;
      speedSum[j] += flux[j] / (j * content[j] * (j / K3) ** (2 / 3)) / closure3.speed;
      speedSamples[j]++;
    }
    let chain = 1;
    for (let j = lo; j <= K3; j++) {
      if (j > lo) chain *= Math.exp((-2 * (content[j] > 0 ? drain[j] / content[j] : 0) * Math.log(j / (j - 1))) / (closure3.speed * (j / K3) ** (2 / 3)));
      measured3[j] += flux[j] / flux[lo];
      predicted3[j] += chain;
    }
    count++;
  }
  const rows3 = [];
  for (let j = lo; j <= K3; j += j < K3 - 4 ? 2 : 1) rows3.push({ k: j, fraction: j / K3, measured: measured3[j] / count, predicted: predicted3[j] / count });
  const speedProfile: { k: number; fraction: number; ratio: number }[] = [];
  for (let j = lo; j <= K3; j++) {
    if (speedSamples[j] > 0) speedProfile.push({ k: j, fraction: j / K3, ratio: speedSum[j] / speedSamples[j] });
  }
  console.log(JSON.stringify({ case: 'transmission', dimension: 3, n, K: K3, samples: count, designed: Math.exp(-4), rows: rows3, speedProfile }));
}

if (process.argv[2] === '3d') {
  threeD(Number(process.argv[3] ?? 64));
  process.exit(0);
}

const K = Number(process.argv[2] ?? 42);
const estimator = (process.argv[3] ?? 'flux') as 'flux' | 'local';
const flow = { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } };
const raw = readFileSync('data/dns/forced-2-full.bin');
const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
const closure = new NonReflectingClosure(K, { estimator });
const solver = new VorticitySolver({ flow, K, n: Math.max(128, 2 ** Math.ceil(Math.log2(3 * K + 1))), closure });
solver.setState(start);
const { table } = solver;
const jac = new Float64Array(solver.state.length);
const first = Math.round(0.6 * K);
const measured = new Float64Array(K + 1);
const predicted = new Float64Array(K + 1);
// Flux over content per unit ln k: the speed that the transport model assumes to be constant.
const effective = new Float64Array(K + 1);
let samples = 0;
for (let t = 0.25; t <= 50; t += 0.25) {
  solver.advance(0.25);
  if (t < 20) continue;
  solver.jacobian(solver.state, jac, false);
  const flux = spectralFlux(solver.state, jac, table).enstrophy;
  if (!(flux[first] > 0) || !(closure.speed > 0)) continue;
  const rate = closure.damping();
  // enstrophy-weighted mean rate of each shell
  const weight = new Float64Array(K + 1);
  const drain = new Float64Array(K + 1);
  for (let m = 0; m < table.count; m++) {
    const shell = Math.ceil(Math.sqrt(table.k2[m]) - 1e-9);
    const z = solver.state[2 * m] ** 2 + solver.state[2 * m + 1] ** 2;
    weight[shell] += z;
    drain[shell] += rate[m] * z;
  }
  let chain = 1;
  for (let j = first; j <= K; j++) {
    if (j > first) chain *= Math.exp((-2 * (weight[j] > 0 ? drain[j] / weight[j] : 0) * Math.log(j / (j - 1))) / closure.speed);
    measured[j] += flux[j] / flux[first];
    predicted[j] += chain;
    effective[j] += weight[j] > 0 ? flux[j] / (j * weight[j]) / closure.speed : 0;
  }
  samples++;
}
const rows = [];
for (let j = first; j <= K; j += j < K - 6 ? 3 : 1) rows.push({ k: j, fraction: j / K, measured: measured[j] / samples, predicted: predicted[j] / samples, effectiveSpeed: effective[j] / samples });
console.log(JSON.stringify({ case: 'transmission', dimension: 2, K, estimator, samples, designed: Math.exp(-4), rows }));
