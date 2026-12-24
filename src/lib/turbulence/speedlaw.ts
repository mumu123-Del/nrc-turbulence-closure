/**
 * Scale-space transmission: the cascade speed from the spectrum alone.
 *
 * Let I be the invariant that cascades, Π_I(k) its flux through wavenumber k and
 * I(k) its content per unit ln k. The speed through ln k is s = Π_I / I(k).
 * With a locally constant Kolmogorov constant C, E(k) = C·Π^(2/3)·k^−n:
 *
 *   enstrophy cascade, d = 2: I(k) = k³E, Π = η, s = η^(1/3)/C
 *   energy cascade,    d ≥ 3: I(k) = kE,  Π = ε, s = ε^(1/3)k^(2/3)/C
 *
 * and in both cases the eddy turnover rate at scale 1/k is ω_k = √(k³E(k)), so
 *
 *   s = C^(−3/2) · ω_k.
 *
 * Nothing in the argument refers to the dimension. The speed grows with k as
 * ω_k ∝ k^γ, γ = (3 − n)/2 for a spectrum k^−n (γ = 0 for n = 3, 2/3 for 5/3),
 * so an absorbing layer r0·(k/K)^2p transmits
 *
 *   R = exp(−r0 / ((p − γ/2)·s(K)))   ⇒   r0 = (p − γ/2)·s(K)·ln(1/R).
 *
 * This replaces both the 2-D rule r0 = p·s·ln(1/R) and the 3-D rule
 * r0 = (p − 1/3)·s·ln(1/R), and it needs no flux measurement.
 */

/** C^(−3/2) for C ≈ 1.6, the Kraichnan–Batchelor constant measured in docs/afsc.md. */
export const KAPPA = 0.5;

export interface SpeedEstimate {
  /** Spectral slope n of E(k) ∝ k^−n over the window. */
  slope: number;
  /** Eddy turnover rate √(K³E(K)) with E extrapolated to the cutoff. */
  omega: number;
  /** κ·ω, the cascade speed at the cutoff. */
  speed: number;
  /** d ln s / d ln k = (3 − n)/2, limited to [0, 1]. */
  exponent: number;
}

/**
 * `centres[i]` is the wavenumber of shell i and `energy[i]` the energy in it per
 * unit wavenumber. Returns null if fewer than three shells carry energy.
 */
export function localSpeed(centres: ArrayLike<number>, energy: ArrayLike<number>, K: number, kappa = KAPPA): SpeedEstimate | null {
  let n = 0;
  let sx = 0;
  let sy = 0;
  let sxx = 0;
  let sxy = 0;
  for (let i = 0; i < centres.length; i++) {
    if (!(energy[i] > 0)) continue;
    const x = Math.log(centres[i]);
    const y = Math.log(energy[i]);
    n++;
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  if (n < 3) return null;
  const spread = n * sxx - sx * sx;
  if (!(spread > 1e-12)) return null;
  const b = (n * sxy - sx * sy) / spread;
  const a = (sy - b * sx) / n;
  const slope = Math.min(6, Math.max(1, -b));
  const atCutoff = Math.exp(a + b * Math.log(K));
  const omega = Math.sqrt(K ** 3 * atCutoff);
  return { slope: -b, omega, speed: kappa * omega, exponent: Math.min(1, Math.max(0, (3 - slope) / 2)) };
}

/** The dimensionless constant C(k) = Π^(2/3)-normalised spectrum, from a measured flux. */
export const kolmogorovConstant = (energy: number, k: number, flux: number, invariantPower: number) =>
  energy * k ** invariantPower / flux ** (2 / 3);
