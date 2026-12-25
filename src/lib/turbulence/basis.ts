// Dimension-free orthonormal solenoidal bases (O-SB).
//
// For every nonzero wavevector k choose the largest component a and the Householder
// reflection H = I − 2 vvᵀ/(vᵀv), v = k + sign(k_a)|k|e_a. Then Hk = −sign(k_a)|k|e_a,
// so the columns of H with index a removed form an orthonormal basis of k⊥. Coordinates
// in that basis are simply the other components of Hu. This works for every d ≥ 2 and
// needs no Gram–Schmidt process, whose conditioning deteriorates as d grows.

export class HouseholderBasis {
  readonly d: number;
  /** The removed coordinate, i.e. the largest component of k. */
  readonly axis: number;
  /** H, row major, with H = Hᵀ = H⁻¹. */
  readonly matrix: Float64Array;
  /** The actual coordinate represented by each reduced coordinate. */
  readonly map: Int32Array;

  constructor(k: ArrayLike<number>) {
    const d = k.length;
    if (d < 2) throw new Error('A solenoidal basis needs at least two dimensions');
    let axis = 0;
    let k2 = 0;
    for (let i = 0; i < d; i++) {
      k2 += k[i] * k[i];
      if (Math.abs(k[i]) > Math.abs(k[axis])) axis = i;
    }
    if (!(k2 > 0)) throw new Error('The zero wavevector has no solenoidal basis');
    const norm = Math.sqrt(k2);
    const sign = k[axis] >= 0 ? 1 : -1;
    const v = Float64Array.from(k as ArrayLike<number>);
    v[axis] += sign * norm;
    const vv = v.reduce((sum, x) => sum + x * x, 0);
    this.d = d;
    this.axis = axis;
    this.matrix = new Float64Array(d * d);
    for (let i = 0; i < d; i++) for (let j = 0; j < d; j++) {
      this.matrix[i * d + j] = (i === j ? 1 : 0) - (2 * v[i] * v[j]) / vv;
    }
    this.map = Int32Array.from({ length: d - 1 }, (_, r) => (r < axis ? r : r + 1));
  }

  /** H times a vector. */
  reflect(vector: ArrayLike<number>, out: Float64Array<ArrayBufferLike> = new Float64Array(this.d)) {
    for (let i = 0; i < this.d; i++) {
      let sum = 0;
      for (let j = 0; j < this.d; j++) sum += this.matrix[i * this.d + j] * vector[j];
      out[i] = sum;
    }
    return out;
  }

  /** Coordinates in the orthonormal basis of k⊥, writing into `out`. */
  coordinatesInto(vector: ArrayLike<number>, out: Float64Array<ArrayBufferLike>, scratch: Float64Array<ArrayBufferLike>) {
    this.reflect(vector, scratch);
    for (let r = 0; r < this.d - 1; r++) out[r] = scratch[this.map[r]];
    return out;
  }

  /** Coordinates in the orthonormal basis of k⊥. */
  coordinates(vector: ArrayLike<number>) {
    const reflected = this.reflect(vector);
    // Int32Array.map would truncate the floating-point coordinates to integers.
    return Array.from(this.map, (j) => reflected[j]);
  }

  /** Reconstruct a vector from its reduced coordinates. */
  reconstruct(coordinates: ArrayLike<number>) {
    const expanded = new Float64Array(this.d);
    for (let r = 0; r < this.d - 1; r++) expanded[this.map[r]] = coordinates[r];
    return this.reflect(expanded);
  }

  /** Orthogonal projection onto k⊥, without forming the projector explicitly. */
  project(vector: ArrayLike<number>) {
    return this.reconstruct(this.coordinates(vector));
  }

  /** Largest |BᵀB − I| and |Bᵀk| over the basis, for validation. */
  error(k: ArrayLike<number>) {
    let orthogonality = 0;
    let solenoidal = 0;
    for (let r = 0; r < this.d - 1; r++) {
      const column = this.map[r];
      let dot = 0;
      for (let i = 0; i < this.d; i++) dot += this.matrix[i * this.d + column] * k[i];
      solenoidal = Math.max(solenoidal, Math.abs(dot));
      for (let s = 0; s < this.d - 1; s++) {
        const other = this.map[s];
        let inner = 0;
        for (let i = 0; i < this.d; i++) inner += this.matrix[i * this.d + column] * this.matrix[i * this.d + other];
        orthogonality = Math.max(orthogonality, Math.abs(inner - (r === s ? 1 : 0)));
      }
    }
    return { orthogonality, solenoidal };
  }
}

/** Builds the basis of every stored mode of a SolverNd. */
export function modeBases(solver: { d: number; count: number; k: Float64Array[] }) {
  const bases: HouseholderBasis[] = [];
  const map: Int32Array[] = [];
  for (let m = 0; m < solver.count; m++) {
    const k = Array.from({ length: solver.d }, (_, a) => solver.k[a][m]);
    const basis = new HouseholderBasis(k);
    bases.push(basis);
    map.push(basis.map);
  }
  return { bases, map };
}
