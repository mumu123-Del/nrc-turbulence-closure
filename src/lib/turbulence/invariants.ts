// The mode-wise quadratic invariants of the Fourier–Galerkin truncation, determined exactly.
//
// A quantity Q_w = Σ_{k≠0} w(k)|û_k|² with an even real weight w is an invariant of the truncated
// Euler equation iff the nonlinear production vanishes identically:
//     Σ_pairs w(k)·(prod_k + prod_{−k}) = 0,   prod_k = 2 Im(conj û_k · V_k),
//     V_k = Σ_{p+q=k} (q·û_p) û_q.
// The production is linear in w, so the invariant weights form a linear subspace. Sampling random
// integer fields gives exact integer rows of a matrix whose kernel contains that subspace; with
// enough samples the kernel is the subspace itself.
//
// Everything is BigInt, so the arithmetic is exact. The projection P_k never appears: for a
// diagonal weight the projected and unprojected productions agree, because P_k acts along k and
// the gradient of Q_w at mode k is orthogonal to k.
import { echelon, exactModes, kernel, randomExactField } from './certify';

export interface InvariantSpace {
  d: number;
  K: number;
  modes: number;
  pairs: number;
  triads: number;
  samples: number;
  /** Dimension of the space of invariant weights. */
  dimension: number;
  /** Whether every basis vector is constant, i.e. the only invariant is the energy. */
  onlyEnergy: boolean;
  /** Production of the enstrophy weight |k|² on an independent field: zero only in d = 2. */
  enstrophyProduction: bigint;
  /** Kernel vectors that give zero production on independent fields. */
  verified: number;
  /** The kernel basis, scaled to integers. */
  basis: bigint[][];
  /** Shell weights of the first basis vector, for inspection. */
  representative: { k: number[]; weight: string }[];
}

/** Triads (p, q, k) with modes[p] + modes[q] = modes[k], computed once and reused per sample. */
function triadsOf(modes: number[][], index: Map<string, number>) {
  const list: [number, number, number][] = [];
  for (let p = 0; p < modes.length; p++) {
    for (let q = 0; q < modes.length; q++) {
      const target = index.get(modes[p].map((v, a) => v + modes[q][a]).join(','));
      if (target !== undefined) list.push([p, q, target]);
    }
  }
  return list;
}

/** Per-mode production 2 Im(conj û_k · V_k) for one field, using a precomputed triad list. */
function production(field: { c: { re: bigint; im: bigint }[][] }, modes: number[][], triads: [number, number, number][], d: number) {
  const size = modes.length;
  const real: bigint[][] = Array.from({ length: size }, () => Array.from({ length: d }, () => 0n));
  const imaginary: bigint[][] = Array.from({ length: size }, () => Array.from({ length: d }, () => 0n));
  const c = field.c;
  for (const [p, q, t] of triads) {
    let qr = 0n;
    let qi = 0n;
    for (let a = 0; a < d; a++) {
      qr += BigInt(modes[q][a]) * c[p][a].re;
      qi += BigInt(modes[q][a]) * c[p][a].im;
    }
    for (let a = 0; a < d; a++) {
      real[t][a] += qr * c[q][a].re - qi * c[q][a].im;
      imaginary[t][a] += qr * c[q][a].im + qi * c[q][a].re;
    }
  }
  const production = new Array<bigint>(size).fill(0n);
  for (let m = 0; m < size; m++) {
    // Im(conj û · V) = Re(û)·Im(V) − Im(û)·Re(V)
    let dot = 0n;
    for (let a = 0; a < d; a++) dot += c[m][a].re * imaginary[m][a] - c[m][a].im * real[m][a];
    production[m] = 2n * dot;
  }
  return production;
}

/**
 * The space of invariant weights, from `samples` random fields. The rows of the sampled matrix are
 * the pair columns prod_k + prod_{−k}, and the kernel is computed exactly over ℚ.
 */
export function invariantSpace(d: number, K: number, samples: number, amplitude = 3): InvariantSpace {
  const { modes, k2, index } = exactModes(d, K);
  const triads = triadsOf(modes, index);
  const seen = new Set<number>();
  const pairs: { low: number; high: number; k2: number }[] = [];
  for (let m = 0; m < modes.length; m++) {
    if (seen.has(m)) continue;
    const partner = index.get(modes[m].map((v) => -v).join(','))!;
    seen.add(m);
    seen.add(partner);
    const low = Math.min(m, partner);
    pairs.push({ low, high: Math.max(m, partner), k2: k2[low] });
  }
  const rows: bigint[][] = [];
  for (let s = 1; s <= samples; s++) {
    const field = randomExactField(d, K, s, amplitude);
    const perMode = production(field, modes, triads, d);
    rows.push(pairs.map((pair) => perMode[pair.low] + perMode[pair.high]));
  }
  const basis = kernel(rows);
  const onlyEnergy = basis.length === 1 && basis[0].every((value) => value === basis[0][0]);
  // Independent verification: each basis vector must give exactly zero on fresh fields.
  let verified = 0;
  for (const seed of [901, 902, 903]) {
    const field = randomExactField(d, K, seed, amplitude);
    const perMode = production(field, modes, triads, d);
    const column = pairs.map((pair) => perMode[pair.low] + perMode[pair.high]);
    if (basis.every((vector) => vector.reduce((sum, value, i) => sum + value * column[i], 0n) === 0n)) verified++;
  }
  // Production of the enstrophy weight on an independent field.
  const enstrophyField = randomExactField(d, K, 999, amplitude);
  const enstrophyProduction = pairs.reduce(
    (sum, pair, i) => sum + BigInt(pair.k2) * (production(enstrophyField, modes, triads, d)[pair.low] + production(enstrophyField, modes, triads, d)[pair.high]),
    0n,
  );
  return {
    d, K, modes: modes.length, pairs: pairs.length, triads: triads.length, samples,
    dimension: basis.length, onlyEnergy, enstrophyProduction, verified, basis,
    representative: basis[0]
      ? pairs.slice(0, 6).map((pair, i) => ({ k: modes[pair.low], weight: String(basis[0][i]) }))
      : [],
  };
}
