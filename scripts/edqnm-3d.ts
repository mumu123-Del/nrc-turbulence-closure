// EDQNM theory against the exact subgrid loss of the 128³ references. Nothing is fitted.
// Usage: node --import tsx scripts/edqnm-3d.ts check | compare <case>… | laws
import { readFileSync } from 'node:fs';
import { slopeLaw } from '../src/lib/turbulence/closures3';
import { edqnmTransfer } from '../src/lib/turbulence/edqnm';

/** Log-log interpolation of a shell spectrum given at integers. */
const interpolate = (shells: number[]) => (k: number) => {
  const i = Math.min(shells.length - 2, Math.max(1, Math.floor(k)));
  if (k < 0.5 || !(shells[i] > 0) || !(shells[i + 1] > 0)) return 0;
  return Math.exp(Math.log(shells[i]) + ((Math.log(k) - Math.log(i)) * Math.log(shells[i + 1] / shells[i])) / Math.log((i + 1) / i));
};
const sum = (a: number[]) => a.reduce((x, y) => x + y, 0);
const range = (from: number, to: number) => Array.from({ length: to - from + 1 }, (_, i) => from + i);

function check() {
  // Conservation: ∫T dk = 0 for any spectrum, compared with ∫|T| dk.
  const spectrum = (k: number) => k ** 4 * Math.exp(-0.5 * k);
  for (const step of [0.5, 0.25]) {
    const ks = range(0, 60 / step - 1).map((i) => (i + 0.5) * step);
    const T = edqnmTransfer(spectrum, ks, { viscosity: 0, top: 60, step });
    console.log(JSON.stringify({ check: 'conservation', step, residual: Math.abs(sum(T)) / sum(T.map(Math.abs)) }));
  }
  // Kolmogorov constant: E = k^(−5/3) from k = 1, flux through k, C = ε^(−2/3) for unit level.
  const inertial = (k: number) => (k < 1 ? 0 : k ** (-5 / 3));
  const step = 0.25;
  const ks = range(0, 24 / step - 1).map((i) => (i + 0.5) * step);
  const T = edqnmTransfer(inertial, ks, { viscosity: 0, top: 240, step });
  console.log(JSON.stringify({ check: 'kolmogorov constant', at: 24, value: (-sum(T) * step) ** (-2 / 3) }));
}

function compare(ids: string[]) {
  for (const id of ids) {
    const { viscosity, rows } = JSON.parse(readFileSync(`results/subgrid/${id}.json`, 'utf8')) as {
      viscosity: number; rows: { time: number; spectrum: number[]; cuts: { K: number; loss: number[]; weight: number[] }[] }[];
    };
    for (const row of rows) {
      if (row.time < 1) continue;
      const spectrum = interpolate(row.spectrum);
      for (const cut of row.cuts) {
        const ks = range(1, cut.K);
        // The outermost shell of the reference holds only k ≤ K, half of it.
        const loss = edqnmTransfer(spectrum, ks.map((k) => (k === cut.K ? k - 0.25 : k)), { viscosity, top: 42, step: 0.25, beyond: cut.K }).map((t, i) => (ks[i] === cut.K ? -0.5 * t : -t));
        const exact = cut.loss.slice(1);
        const mean = sum(exact) / exact.length;
        const theory = sum(loss);
        const total = sum(exact);
        // Agreement of the two normalised profiles.
        const r2 = 1 - sum(exact.map((v, i) => (v / total - loss[i] / theory) ** 2)) / sum(exact.map((v) => ((v - mean) / total) ** 2));
        console.log(JSON.stringify({ case: id, time: row.time, K: cut.K, exact: total, theory, profile: r2 }));
      }
    }
  }
}

/** κ and q that the theory implies for a pure power law k^−n through the cutoff. */
function laws() {
  const K = 21;
  for (const n of [5 / 3, 2, 2.5, 3, 3.5, 4, 5]) {
    const spectrum = (k: number) => (k < 1 ? 0 : (k / K) ** -n);
    const ks = range(1, K);
    const loss = edqnmTransfer(spectrum, ks.map((k) => k - 0.5), { viscosity: 0, top: 10 * K, step: 0.5, beyond: K }).map((t) => -t);
    const total = sum(loss);
    const eddy = loss.map((v, i) => v / (2 * (i + 0.5) ** 2 * spectrum(i + 0.5)));
    // Least-squares exponent of ν_e over the upper half of the resolved range.
    const upper = ks.filter((k) => k > K / 2 && eddy[k - 1] > 0);
    const mx = sum(upper.map((k) => Math.log(k))) / upper.length;
    const my = sum(upper.map((k) => Math.log(eddy[k - 1]))) / upper.length;
    const q = sum(upper.map((k) => (Math.log(k) - mx) * (Math.log(eddy[k - 1]) - my))) / sum(upper.map((k) => (Math.log(k) - mx) ** 2));
    const fitted = slopeLaw(n);
    console.log(JSON.stringify({ slope: n, kappa: total / K ** 2.5, kappaFitted: fitted.kappa, q, qFitted: fitted.q, plateau: eddy[Math.round(0.3 * K) - 1] / eddy[K - 1] }));
  }
}

const [command, ...ids] = process.argv.slice(2);
if (command === 'check') check();
else if (command === 'laws') laws();
else if (command === 'compare' && ids.length > 0) compare(ids);
else {
  console.error('usage: edqnm-3d.ts check | compare <case>… | laws');
  process.exit(1);
}

