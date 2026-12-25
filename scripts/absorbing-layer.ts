// Tests the self-consistent absorbing layer (docs/absorbing-layer.md).
//
// Theory. In the layer the cascading invariant I(k) (enstrophy per unit ln k in 2-D) obeys the
// steady balance dΠ/dκ = −2 r I with Π = s I, and the Kovasznay closure s = κ_c √I. Writing
// A = Π/Π₀ for the attenuation, the two relations give s = s₀ A^(1/3) and
//
//     dA/dκ = −(2 r/s₀) A^(2/3)   ⇒   A(k) = (1 − 2Q(k)/(3 s₀))³,   Q(k) = ∫ r dκ,
//
// against the linear (constant-speed) transport model A(k) = exp(−2Q/s₀). Both follow from the
// same layer; they differ at O(Q²), so a measurement decides between them. The self-consistency
// s/s₀ = A^(1/3) is a separate prediction that needs no layer model at all, and so is the spectral
// distortion E/E₀ = A^(2/3).
//
// Usage: node --import tsx scripts/absorbing-layer.ts <seeds>   e.g. "2,3,4"
import { readFileSync } from 'node:fs';
import { NonReflectingClosure, NRC_DESIGN } from '../src/lib/turbulence/closures';
import { FLOWS } from '../src/lib/turbulence/experiments';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { energySpectrum, modeTable, spectralFlux } from '../src/lib/turbulence/spectral';

const K = 42;
const N = 128;
const SPAN = 24;
const INTERVAL = 0.25;
const FIRST = Math.round(0.55 * K);
const LAST = Math.round(0.98 * K);
const flow = FLOWS.forced.flow;
const table = modeTable(K);
const shells = K + 1;

// The 512² DNS reference: time-mean spectrum and enstrophy flux (results/afsc.json).
const { scan } = JSON.parse(readFileSync('results/afsc.json', 'utf8')) as {
  scan: { n: number; drag?: number; spectrum: number[]; enstrophyFlux: number[] }[];
};
const dns = scan.find((r) => r.n === 512)!;
const dnsEnergy = Float64Array.from(dns.spectrum);
const dnsFlux = Float64Array.from(dns.enstrophyFlux);
const invariant = (energy: ArrayLike<number>, k: number) => k ** 3 * energy[k];

const seeds = (process.argv[2] ?? '2,3,4').split(',').map(Number);
const sumFlux = new Float64Array(shells);
const sumEnergy = new Float64Array(shells);
const sumR0 = new Float64Array(shells);
let samples = 0;

for (const seed of seeds) {
  const raw = readFileSync(`data/dns/forced-${seed}-full.bin`);
  const start = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const closure = new NonReflectingClosure(K);
  const solver = new VorticitySolver({ flow, K, n: N, closure });
  solver.setState(start);
  const jac = new Float64Array(solver.state.length);
  for (let t = INTERVAL; t <= SPAN + 1e-9; t += INTERVAL) {
    solver.advance(INTERVAL);
    if (t < SPAN / 3) continue;
    solver.jacobian(solver.state, jac, false);
    spectralFlux(solver.state, jac, table).enstrophy.forEach((v, k) => (sumFlux[k] += v));
    energySpectrum(solver.state, table).forEach((v, k) => (sumEnergy[k] += v));
    // r0 of the absorbing part only; the returned energy is the −b k² term and is excluded.
    sumR0[0] += NRC_DESIGN.order * closure.speed * NRC_DESIGN.attenuation;
    samples++;
  }
}

const flux = Array.from(sumFlux, (v) => v / samples);
const energy = Array.from(sumEnergy, (v) => v / samples);
const r0 = sumR0[0] / samples;
const order = NRC_DESIGN.order;

interface Row {
  k: number; fraction: number; q: number; s0: number; speed: number; attenuation: number;
  energyRatio: number; linear: number; selfConsistent: number;
}
const rows: Row[] = [];
for (let k = FIRST; k <= LAST; k++) {
  if (!(dnsFlux[k] > 0) || !(flux[k] > 0) || !(energy[k] > 0)) continue;
  // Q(k) = ∫ r dκ for r = r0 (k/K)^2p, measured from the start of the layer.
  const q = (r0 / (2 * order)) * ((k / K) ** (2 * order) - (FIRST / K) ** (2 * order));
  rows.push({
    k, fraction: k / K, q,
    s0: dnsFlux[k] / invariant(dnsEnergy, k),
    speed: flux[k] / invariant(energy, k),
    attenuation: flux[k] / dnsFlux[k],
    energyRatio: energy[k] / dnsEnergy[k],
    linear: 0, selfConsistent: 0,
  });
}

// The LES spectrum sits about 15 % below the DNS one already at the entrance of the layer, a bias
// this theory does not model. Every prediction is therefore normalised there, so that the test
// concerns the shape of the attenuation inside the layer. The two candidate speeds are the DNS one
// and the one the closure actually measures (the LES value averaged over its own window).
const first = rows[0];
const windowEnd = rows.filter((r) => r.fraction <= 0.75);
const speedClosure = windowEnd.reduce((s, r) => s + r.speed, 0) / windowEnd.length;
const speedDns = windowEnd.reduce((s, r) => s + r.s0, 0) / windowEnd.length;
const attenuation0 = first.attenuation;
const energy0 = first.energyRatio;
const speed0 = first.speed;
for (const r of rows) {
  const dq = r.q - first.q;
  r.linear = Math.exp((-2 * dq) / speedClosure);
  r.selfConsistent = Math.max(0, 1 - (2 * dq) / (3 * speedClosure)) ** 3;
}
const relative = (r: Row) => r.attenuation / attenuation0;
const rms = (f: (r: Row) => number) => Math.sqrt(rows.reduce((s, r) => s + f(r) ** 2, 0) / rows.length);
console.log(JSON.stringify({
  case: 'absorbing-layer', K, n: N, seeds, span: SPAN, samples, r0, order,
  window: [FIRST, LAST],
  speedClosure, speedDns,
  biasAtLayerStart: { flux: attenuation0, energy: energy0 },
  // Relative rms deviation of each prediction from the measurement, inside the layer.
  deviation: {
    linearWithClosureSpeed: rms((r) => r.linear / relative(r) - 1),
    selfConsistentWithClosureSpeed: rms((r) => r.selfConsistent / relative(r) - 1),
    linearWithDnsSpeed: rms((r) => Math.exp((-2 * (r.q - first.q)) / speedDns) / relative(r) - 1),
    speedRenormalisation: rms((r) => r.speed / speed0 / relative(r) ** (1 / 3) - 1),
    spectralDistortionTwoThirds: rms((r) => r.energyRatio / energy0 / relative(r) ** (2 / 3) - 1),
    spectralDistortionLinear: rms((r) => r.energyRatio / energy0 / relative(r) - 1),
  },
  // Design rule of the self-consistent layer, r0 = 3 p s (1 − R^(1/3)), against the shipped
  // r0 = p s ln(1/R). A value below 1 means the new theory asks for a weaker layer.
  designRatio: (3 * (1 - Math.exp(-NRC_DESIGN.attenuation / 3))) / NRC_DESIGN.attenuation,
  // Transmission the layer actually achieves at the cutoff, against the designed R.
  transmissionAtCutoff: rows[rows.length - 1].attenuation,
  rows,
}));
