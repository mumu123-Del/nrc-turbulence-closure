// Eddy-damped quasi-normal Markovian theory of three-dimensional isotropic turbulence
// (Orszag 1970; Leith 1971; Lesieur, Turbulence in Fluids, ch. VII): the energy transfer
//   T(k) = ∬ θ_kpq · k/(pq) · b(k,p,q) · E(q)·[k²E(p) − p²E(k)] dp dq,   b = (p/k)(xy + z³),
// over all triangles with sides k, p, q; x, y, z are the cosines of the angles opposite to them.
// θ = 1/(μ_k + μ_p + μ_q) with μ_k = λ·√(∫₀^k s²E(s)ds) + νk². λ = 0.36 is the textbook value.

export const LAMBDA = 0.36;

export interface EdqnmOptions {
  viscosity: number;
  /** Largest wavenumber of the spectrum. */
  top: number;
  /** Integration step in p and q. */
  step: number;
  /** Only triads with a side beyond this cutoff: the transfer to and from the subgrid scales. */
  beyond?: number;
  lambda?: number;
}

/** Transfer T at the given wavenumbers for the energy spectrum `spectrum(k)`. */
export function edqnmTransfer(spectrum: (k: number) => number, wavenumbers: number[], { viscosity, top, step, beyond = 0, lambda = LAMBDA }: EdqnmOptions) {
  // Everything that depends on one wavenumber only, on the midpoints (i + ½)·step.
  const size = Math.round(top / step);
  const E = Float64Array.from({ length: size }, (_, i) => spectrum((i + 0.5) * step));
  const rate = new Float64Array(size);
  let strain = 0;
  for (let i = 0; i < size; i++) {
    const s = (i + 0.5) * step;
    strain += s * s * E[i] * step;
    rate[i] = lambda * Math.sqrt(strain) + viscosity * s * s;
  }
  return wavenumbers.map((k) => {
    const Ek = spectrum(k);
    const own = rate[Math.min(size - 1, Math.floor(k / step))];
    let sum = 0;
    for (let i = 0; i < size; i++) {
      const p = (i + 0.5) * step;
      const from = Math.max(0, Math.ceil(Math.abs(k - p) / step - 0.5));
      const to = Math.min(size - 1, Math.floor((k + p) / step - 0.5));
      for (let j = from; j <= to; j++) {
        const q = (j + 0.5) * step;
        if ((p <= beyond && q <= beyond) || E[j] === 0) continue;
        const x = (p * p + q * q - k * k) / (2 * p * q);
        const y = (k * k + q * q - p * p) / (2 * k * q);
        const z = (k * k + p * p - q * q) / (2 * k * p);
        sum += ((x * y + z * z * z) / q) * E[j] * (k * k * E[i] - p * p * Ek) / (own + rate[i] + rate[j]);
      }
    }
    return sum * step * step;
  });
}
