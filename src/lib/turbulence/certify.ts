// Exact-arithmetic certificates for the Fourier–Galerkin truncation of the incompressible
// Navier–Stokes equation in d dimensions.
//
//   ∂û_k/∂t = −i P_k V_k − ν|k|² û_k,   V_k = Σ_{p+q=k} (q·û_p) û_q,   P_k = 1 − k kᵀ/|k|²,   |k| ≤ K.
//
// The coefficients are Gaussian integers (re, im), the field is Hermitian, and every sum below is
// computed in BigInt without rounding. The certificates therefore hold for the represented system
// exactly, not up to a tolerance. No division is needed: for any quadratic invariant the projection
// drops out because it acts along k and the invariant's gradient is orthogonal to k.

export interface Cx { re: bigint; im: bigint }
export const cx = (re: bigint | number, im: bigint | number = 0): Cx => ({ re: BigInt(re), im: BigInt(im) });
const add = (a: Cx, b: Cx): Cx => ({ re: a.re + b.re, im: a.im + b.im });
const neg = (a: Cx): Cx => ({ re: -a.re, im: -a.im });
const mul = (a: Cx, b: Cx): Cx => ({ re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re });
const conj = (a: Cx): Cx => ({ re: a.re, im: -a.im });
export const zeroCx = (): Cx => ({ re: 0n, im: 0n });

/** Fourier modes k ∈ Z^d with 0 < |k|² ≤ K², sorted so that −k comes in a fixed position. */
export function exactModes(d: number, K: number) {
  const modes: number[][] = [];
  const top = Math.floor(K);
  const walk = (axis: number, k: number[], k2: number) => {
    if (axis === d) {
      if (k2 > 0 && k2 <= K * K) modes.push([...k]);
      return;
    }
    for (let v = -top; v <= top; v++) if (k2 + v * v <= K * K) walk(axis + 1, [...k, v], k2 + v * v);
  };
  walk(0, [], 0);
  modes.sort((a, b) => a.reduce((s, v) => s + v * v, 0) - b.reduce((s, v) => s + v * v, 0) || (a.join(',') < b.join(',') ? -1 : 1));
  return { modes, k2: modes.map((k) => k.reduce((s, v) => s + v * v, 0)), index: new Map(modes.map((k, m) => [k.join(','), m])) };
}

export interface ExactField {
  d: number;
  K: number;
  modes: number[][];
  k2: number[];
  /** c[m][a] is the complex velocity of mode m in direction a. */
  c: Cx[][];
}

function stringSeed(seed: number) {
  let x = (seed * 2654435761) % 2147483647;
  return () => {
    x = (x * 48271) % 2147483647;
    return x / 2147483647;
  };
}

/** Random Hermitian field with integer coefficients in [−amplitude, amplitude]. */
export function randomExactField(d: number, K: number, seed: number, amplitude = 3): ExactField {
  const { modes, k2, index } = exactModes(d, K);
  const c: Cx[][] = modes.map(() => Array.from({ length: d }, zeroCx));
  const random = stringSeed(seed + 17 * d + 101 * K);
  const draw = () => BigInt(Math.floor(2 * amplitude * random()) - amplitude);
  modes.forEach((k, m) => {
    const partner = index.get(k.map((v) => -v).join(','))!;
    if (partner < m) return;
    for (let a = 0; a < d; a++) {
      const value = { re: draw(), im: draw() };
      c[m][a] = value;
      c[partner][a] = conj(value);
    }
  });
  // Remove the component along k, so that every mode is exactly divergence-free.
  modes.forEach((k, m) => {
    let dot = zeroCx();
    for (let a = 0; a < d; a++) dot = add(dot, mul(cx(k[a]), c[m][a]));
    for (let a = 0; a < d; a++) {
      // c_a := c_a − k_a (k·c)/|k|², cleared of the denominator by multiplying through by |k|²
      const shifted = add(mul(cx(k2[m]), c[m][a]), neg(mul(cx(k[a]), dot)));
      c[m][a] = shifted;
    }
  });
  return { d, K, modes, k2, c };
}

/** V_k = Σ_{p+q=k} (q·û_p) û_q, the unprojected nonlinear term divided by −i. */
export function nonlinearVectors(field: ExactField): Cx[][] {
  const { d, modes, c } = field;
  const { index } = exactModes(d, field.K);
  const V: Cx[][] = modes.map(() => Array.from({ length: d }, zeroCx));
  for (let p = 0; p < modes.length; p++) {
    for (let q = 0; q < modes.length; q++) {
      const k = modes[p].map((v, a) => v + modes[q][a]);
      const target = index.get(k.join(','));
      if (target === undefined) continue;
      let qc = zeroCx();
      for (let a = 0; a < d; a++) qc = add(qc, mul(cx(modes[q][a]), c[p][a]));
      for (let a = 0; a < d; a++) V[target][a] = add(V[target][a], mul(qc, c[q][a]));
    }
  }
  return V;
}

export interface Certificate {
  d: number;
  K: number;
  seed: number;
  modes: number;
  /** 2Σ_k Im(conj û_k · V_k): the energy production of the nonlinear term. Must be 0. */
  energyProduction: bigint;
  /** 2Σ_k |k|² Im(conj û_k · V_k): production of the H¹ norm ∫|∇u|². Zero only in d = 2. */
  gradientProduction: bigint;
  /** ∫|∇u|² itself, as an integer (BigInt). */
  gradientNorm: bigint;
  /** 3-D only: production of the helicity ∫u·ω. */
  helicityProduction: bigint | null;
  /** |gradientProduction| / gradientNorm^(3/2) as a floating-point reading of the exact values. */
  relativeGradientProduction: number;
}

export function certificates(d: number, K: number, seed: number, amplitude = 3): Certificate {
  const field = randomExactField(d, K, seed, amplitude);
  const V = nonlinearVectors(field);
  const { modes, k2, c } = field;
  let energyProduction = 0n;
  let gradientProduction = 0n;
  let gradientNorm = 0n;
  for (let m = 0; m < modes.length; m++) {
    let dot = zeroCx();
    for (let a = 0; a < d; a++) dot = add(dot, mul(conj(c[m][a]), V[m][a]));
    energyProduction += 2n * dot.im;
    gradientProduction += 2n * BigInt(k2[m]) * dot.im;
    for (let a = 0; a < d; a++) gradientNorm += BigInt(k2[m]) * (c[m][a].re * c[m][a].re + c[m][a].im * c[m][a].im);
  }
  let helicityProduction: bigint | null = null;
  if (d === 3) {
    helicityProduction = 0n;
    for (let m = 0; m < modes.length; m++) {
      const k = modes[m];
      // ω̂ = i k × û, and N̂ = −i V (the projection drops out of both terms below)
      const omega = [
        mul(cx(0, 1), { re: BigInt(k[1]) * c[m][2].re - BigInt(k[2]) * c[m][1].re, im: BigInt(k[1]) * c[m][2].im - BigInt(k[2]) * c[m][1].im }),
        mul(cx(0, 1), { re: BigInt(k[2]) * c[m][0].re - BigInt(k[0]) * c[m][2].re, im: BigInt(k[2]) * c[m][0].im - BigInt(k[0]) * c[m][2].im }),
        mul(cx(0, 1), { re: BigInt(k[0]) * c[m][1].re - BigInt(k[1]) * c[m][0].re, im: BigInt(k[0]) * c[m][1].im - BigInt(k[1]) * c[m][0].im }),
      ];
      const n0 = mul(cx(0, -1), V[m][0]);
      const n1 = mul(cx(0, -1), V[m][1]);
      const n2 = mul(cx(0, -1), V[m][2]);
      let term = zeroCx();
      term = add(term, mul(conj(n0), omega[0]));
      term = add(term, mul(conj(n1), omega[1]));
      term = add(term, mul(conj(n2), omega[2]));
      // conj(û) · (i k × N̂)
      const cross = [
        cx(BigInt(k[1]) * n2.re - BigInt(k[2]) * n1.re, BigInt(k[1]) * n2.im - BigInt(k[2]) * n1.im),
        cx(BigInt(k[2]) * n0.re - BigInt(k[0]) * n2.re, BigInt(k[2]) * n0.im - BigInt(k[0]) * n2.im),
        cx(BigInt(k[0]) * n1.re - BigInt(k[1]) * n0.re, BigInt(k[0]) * n1.im - BigInt(k[1]) * n0.im),
      ];
      for (let a = 0; a < 3; a++) term = add(term, mul(conj(c[m][a]), mul(cx(0, 1), cross[a])));
      helicityProduction += 2n * term.re;
    }
  }
  const size = Number(gradientNorm);
  const relative = gradientProduction === 0n ? 0 : Math.abs(Number(gradientProduction)) / size ** 1.5;
  return { d, K, seed, modes: modes.length, energyProduction, gradientProduction, gradientNorm, helicityProduction, relativeGradientProduction: relative };
}
