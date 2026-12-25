// The mode-wise quadratic invariants of the Galerkin truncation, in any dimension.
// Usage: node --import tsx scripts/invariants.ts <d> <K> <samples>
//
// The result is exact integer arithmetic; see src/lib/turbulence/invariants.ts for the argument.
import { invariantSpace } from '../src/lib/turbulence/invariants';

const [d, K, samples] = process.argv.slice(2).map(Number) as [number, number, number];
if (!d || !K || !samples) {
  console.error('usage: invariants.ts <d> <K> <samples>');
  process.exit(1);
}
const result = invariantSpace(d, K, samples);
console.log(JSON.stringify({
  d: result.d, K: result.K, modes: result.modes, pairs: result.pairs, triads: result.triads,
  samples: result.samples, dimension: result.dimension, onlyEnergy: result.onlyEnergy,
  enstrophyProduction: String(result.enstrophyProduction), verified: result.verified,
  representative: result.representative,
  basisPreview: result.basis.map((vector) => vector.slice(0, 10).map(String)),
}));
