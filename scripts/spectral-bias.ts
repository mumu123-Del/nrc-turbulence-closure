// Is the 128² LES spectrum really about 15 % below the DNS one (results/absorbing-layer.json)?
// That number compared the LES with a DNS average over a different time window. Here each LES run
// starts from a DNS state and is compared with the DNS record of the same seed at the same times.
// Usage: node --import tsx scripts/spectral-bias.ts
import { readFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS } from '../src/lib/turbulence/experiments';
import { VorticitySolver, type Closure } from '../src/lib/turbulence/solver';
import { energySpectrum, modeTable } from '../src/lib/turbulence/spectral';

const stored = modeTable(64);
const frame = 2 * stored.count;
const load = (name: string) => {
  const raw = readFileSync(`data/dns/${name}.bin`);
  return new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
};
const reference = JSON.parse(readFileSync('results/afsc.json', 'utf8')).scan.find((r: { n: number }) => r.n === 512).spectrum as number[];
const bands: [number, number][] = [[1, 3], [4, 4], [5, 11], [12, 23]];
const variants: [string, number, (K: number) => Closure | null, number?][] = [
  ['NRC K=42', 42, (K) => new NonReflectingClosure(K)],
  // three quarters of the layer strength, the size of the overestimate of the cascade speed
  ['NRC K=42, ln(1/R)=3', 42, (K) => new NonReflectingClosure(K, { attenuation: 3 })],
  ['NRC K=63', 63, (K) => new NonReflectingClosure(K)],
  ['no closure K=42', 42, () => null],
  ['NRC K=85 (256²)', 85, (K) => new NonReflectingClosure(K), 256],
  ['NRC K=127 (256²)', 127, (K) => new NonReflectingClosure(K), 256],
];
const rows = [];
for (const [name, K, make, n = 128] of variants) {
  const model = new Float64Array(65);
  const truth = new Float64Array(65);
  const window = new Float64Array(65);
  let samples = 0;
  for (const seed of [2, 3, 4]) {
    const record = load(`forced-${seed}-truth`);
    const solver = new VorticitySolver({ flow: FLOWS.forced.flow, K, n, closure: make(K) });
    solver.setState(load(`forced-${seed}-full`));
    for (let f = 1; f < record.length / frame; f++) {
      solver.advance(0.25);
      if (f * 0.25 < 4) continue;
      energySpectrum(solver.state, solver.table).forEach((v, k) => (model[k] += v));
      energySpectrum(record.subarray(f * frame, (f + 1) * frame), stored).forEach((v, k) => (truth[k] += v));
      samples++;
    }
  }
  reference.forEach((v, k) => (window[k] = v));
  const sum = (s: ArrayLike<number>, [a, b]: [number, number]) => {
    let t = 0;
    for (let k = a; k <= b; k++) t += s[k];
    return t;
  };
  rows.push({
    name,
    samples,
    sameTimes: bands.map((b) => sum(model, b) / sum(truth, b)),
    otherWindow: bands.map((b) => sum(model, b) / samples / sum(window, b)),
    dnsSameTimesOverWindow: bands.map((b) => sum(truth, b) / samples / sum(window, b)),
  });
}
console.log(JSON.stringify({ case: 'spectral-bias', bands, window: [4, 10], rows }));
