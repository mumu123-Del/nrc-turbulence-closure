// The fair reference for the flux inside an LES: the flux carried by the DNS field truncated at the
// same K (only triads inside |k| ≤ K, exactly what the LES can represent). Comparing with the full
// DNS flux, as docs/absorbing-layer.md did, mixes the truncation itself into the closure error.
// Same seeds, same times. Usage: node --import tsx scripts/resolved-flux.ts
import { readFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS } from '../src/lib/turbulence/experiments';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { modeTable, spectralFlux } from '../src/lib/turbulence/spectral';

const stored = modeTable(64);
const frame = 2 * stored.count;
const load = (name: string) => {
  const raw = readFileSync(`data/dns/${name}.bin`);
  return new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
};
const K = 42;
const probes = [8, 12, 18, 23, 29, 32, 35, 38, 40, 41];
const table = modeTable(K);
const sums = { les: new Float64Array(K + 1), filtered: new Float64Array(K + 1), full: new Float64Array(65) };
let samples = 0;
const whole = new VorticitySolver({ flow: FLOWS.forced.flow, K: 64, n: 256 });
const perSeed: number[][] = [];
for (const seed of [2, 3, 4]) {
  const record = load(`forced-${seed}-truth`);
  const les = new VorticitySolver({ flow: FLOWS.forced.flow, K, n: 128, closure: new NonReflectingClosure(K) });
  const filtered = new VorticitySolver({ flow: FLOWS.forced.flow, K, n: 128 });
  les.setState(load(`forced-${seed}-full`));
  const jac = new Float64Array(les.state.length);
  const jacWhole = new Float64Array(frame);
  const seedLes = new Float64Array(K + 1);
  const seedRef = new Float64Array(K + 1);
  for (let f = 1; f < record.length / frame; f++) {
    les.advance(0.25);
    if (f * 0.25 < 4) continue;
    const truth = record.subarray(f * frame, (f + 1) * frame);
    les.jacobian(les.state, jac, false);
    spectralFlux(les.state, jac, table).enstrophy.forEach((v, k) => { sums.les[k] += v; seedLes[k] += v; });
    filtered.setState(truth.subarray(0, filtered.state.length));
    filtered.jacobian(filtered.state, jac, false);
    spectralFlux(filtered.state, jac, table).enstrophy.forEach((v, k) => { sums.filtered[k] += v; seedRef[k] += v; });
    whole.setState(truth);
    whole.jacobian(whole.state, jacWhole, false);
    spectralFlux(whole.state, jacWhole, whole.table).enstrophy.forEach((v, k) => (sums.full[k] += v));
    samples++;
  }
  perSeed.push(probes.map((k) => seedLes[k] / seedRef[k]));
}
console.log(JSON.stringify({
  case: 'resolved-flux', K, samples, window: [4, 10],
  rows: probes.map((k, i) => ({
    k,
    les: sums.les[k] / samples,
    filteredDns: sums.filtered[k] / samples,
    // triads up to |k| = 64 only: a lower bound on the full transfer near k = 64, adequate below 42
    dns64: sums.full[k] / samples,
    ratio: sums.les[k] / sums.filtered[k],
    seeds: perSeed.map((r) => r[i]),
  })),
}));
