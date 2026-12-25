// The two-dimensional counterpart of scripts/radial-mismatch.py: where does NRC remove enstrophy
// and energy, against where the truncation really loses them?
//
// The exact subgrid tendency of the filtered equation is Π = −(J_full − J_truncated), both computed
// from the same 512² DNS state, so nothing is modelled. Enstrophy lost by shell k is
//   Z(k) = Σ_{m∈k} 2 Re(ω̂*_m (Ĵ_full,m − Ĵ_trunc,m)),
// and the closure removes Σ 2 r_m |ω̂_m|² from the same shell.
//
// Enstrophy, not energy, is the right quantity here: in two dimensions enstrophy is what cascades,
// and the closure is energy-neutral by construction (its return term makes the net energy drain
// zero), so an energy-resolved comparison divides by a number that is zero by design.
//
// Usage: node --import tsx scripts/radial-2d.ts [flow] [seed]
import { existsSync, readFileSync, writeFileSync } from 'node:fs';
import { NonReflectingClosure } from '../src/lib/turbulence/closures';
import { FLOWS } from '../src/lib/turbulence/experiments';
import { VorticitySolver } from '../src/lib/turbulence/solver';
import { SpectralGrid, prefixCount } from '../src/lib/turbulence/spectral';

const flowId = (process.argv[2] ?? 'forced') as keyof typeof FLOWS;
const seed = Number(process.argv[3] ?? 2);
const DNS_K = 170;
const flow = FLOWS[flowId].flow;
const raw = readFileSync(`data/dns/${flowId}-${seed}-full.bin`);
const dnsState = new Float64Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));

const results = [];
for (const K of [21, 42, 63]) {
  const n = 4 * K >= 128 ? 256 : 128;
  // Full-resolution Jacobian, then the same field truncated at K.
  const full = new SpectralGrid(512, DNS_K);
  const jacFull = new Float64Array(2 * full.table.count);
  full.jacobian(dnsState, full.table.count, jacFull, full.table.count);
  const truncated = dnsState.slice(0, 2 * prefixCount(full.table, K));
  const grid = new SpectralGrid(n, K);
  const jacTrunc = new Float64Array(2 * grid.table.count);
  grid.jacobian(truncated, grid.table.count, jacTrunc, grid.table.count);
  const { k2, count } = grid.table;

  const solver = new VorticitySolver({ flow, K, n, closure: new NonReflectingClosure(K) });
  solver.setState(truncated);
  const closure = new NonReflectingClosure(K);
  closure.prepare(solver.state, jacTrunc, 0.01);
  const rate = closure.damping();

  const shells = K + 1;
  const loss = new Float64Array(shells);
  const drain = new Float64Array(shells);
  void drain;
  const enstrophyLoss = new Float64Array(shells);
  const enstrophyDrain = new Float64Array(shells);
  for (let m = 0; m < count; m++) {
    const shell = Math.ceil(Math.sqrt(k2[m]) - 1e-9);
    const wr = truncated[2 * m];
    const wi = truncated[2 * m + 1];
    const zr = wr * wr + wi * wi;
    const sgs = wr * (jacFull[2 * m] - jacTrunc[2 * m]) + wi * (jacFull[2 * m + 1] - jacTrunc[2 * m + 1]);
    loss[shell] += (2 * sgs) / k2[m];
    drain[shell] += (2 * rate[m] * zr) / k2[m];
    enstrophyLoss[shell] += 2 * sgs;
    enstrophyDrain[shell] += 2 * rate[m] * zr;
  }
  const totalLoss = enstrophyLoss.reduce((a, b) => a + b, 0);
  const totalDrain = enstrophyDrain.reduce((a, b) => a + b, 0);
  const layer = Math.round(0.85 * K);
  const share = (v: Float64Array, total: number, a: number, b: number) => {
    let s = 0;
    for (let k = a; k <= b; k++) s += v[k];
    return total > 0 ? s / total : NaN;
  };
  // Energy drains are reported only as a check that the closure is energy neutral.
  results.push({
    flow: flowId, seed, K, n, grid: `${n}²`,
    totalLoss, totalDrain, ratio: totalDrain / totalLoss,
    lossBelowLayer: share(enstrophyLoss, totalLoss, 1, layer),
    drainBelowLayer: share(enstrophyDrain, totalDrain, 1, layer),
    lossTop: share(enstrophyLoss, totalLoss, K - 2, K),
    drainTop: share(enstrophyDrain, totalDrain, K - 2, K),
    energyDrain: drain.reduce((a, b) => a + b, 0),
    energyDrainOverEnstrophyLoss: drain.reduce((a, b) => a + b, 0) / totalLoss,
    // Control for the choice of invariant: where the TRUE loss sits when weighted by energy instead
    // of enstrophy. If this is also concentrated at the top, the 2-D/3-D difference is one of
    // weighting rather than of dimension.
    trueEnergyLossBelowLayer: share(loss, loss.reduce((a, b) => a + b, 0), 1, layer),
    trueEnergyLossTop: share(loss, loss.reduce((a, b) => a + b, 0), K - 2, K),
    speed: closure.speed,
    enstrophyLoss: Array.from(enstrophyLoss), enstrophyDrain: Array.from(enstrophyDrain),
  });
}
// Merge into the committed file so that every flow and seed stays available.
const path = 'results/radial-2d.json';
const previous: { flow: string; seed: number }[] = existsSync(path)
  ? (JSON.parse(readFileSync(path, 'utf8')).results as { flow: string; seed: number }[])
  : [];
const merged = [...previous.filter((r) => !(r.flow === flowId && r.seed === seed)), ...results];
writeFileSync(path, JSON.stringify({ case: 'radial-2d', results: merged }, null, 1));
for (const r of results) {
  console.log(`K=${String(r.K).padStart(2)} n=${r.n} enstrophy ratio ${r.ratio.toFixed(2)}  below 0.85K: true ${r.lossBelowLayer.toFixed(2)} nrc ${r.drainBelowLayer.toFixed(2)}  top3: true ${r.lossTop.toFixed(2)} nrc ${r.drainTop.toFixed(2)}  energy drain ${r.energyDrainOverEnstrophyLoss.toExponential(1)}  true ENERGY loss below ${r.trueEnergyLossBelowLayer.toFixed(2)} top ${r.trueEnergyLossTop.toFixed(2)}`);
}
