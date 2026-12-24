import { Fft2 } from './fft';

// Vorticity is stored as interleaved complex coefficients of the half-plane
// modes 0 < |k| ≤ K, sorted by |k|. Any smaller sharp truncation is therefore a
// prefix of the same array, and every band is a contiguous slice.

export interface ModeTable {
  readonly K: number;
  readonly count: number;
  readonly kx: Float64Array;
  readonly ky: Float64Array;
  readonly k2: Float64Array;
}

const tables = new Map<number, ModeTable>();

export function modeTable(K: number): ModeTable {
  const cached = tables.get(K);
  if (cached) return cached;
  const modes: [number, number, number][] = [];
  const top = Math.floor(K);
  for (let kx = 0; kx <= top; kx++) {
    for (let ky = kx === 0 ? 1 : -top; ky <= top; ky++) {
      const k2 = kx * kx + ky * ky;
      if (k2 <= K * K) modes.push([kx, ky, k2]);
    }
  }
  modes.sort((a, b) => a[2] - b[2] || a[0] - b[0] || a[1] - b[1]);
  const table: ModeTable = {
    K,
    count: modes.length,
    kx: Float64Array.from(modes, (m) => m[0]),
    ky: Float64Array.from(modes, (m) => m[1]),
    k2: Float64Array.from(modes, (m) => m[2]),
  };
  tables.set(K, table);
  return table;
}

/** Number of modes with |k| ≤ cutoff. */
export function prefixCount(table: ModeTable, cutoff: number): number {
  const limit = cutoff * cutoff + 1e-9;
  let lo = 0;
  let hi = table.count;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (table.k2[mid] <= limit) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

export class SpectralGrid {
  readonly n: number;
  readonly table: ModeTable;
  readonly re: Float64Array;
  readonly im: Float64Array;
  private readonly fft: Fft2;
  private readonly pos: Int32Array;
  private readonly neg: Int32Array;

  constructor(n: number, K: number) {
    if (2 * K >= n) throw new Error(`Grid ${n} cannot represent |k| ≤ ${K}`);
    this.n = n;
    this.table = modeTable(K);
    this.fft = new Fft2(n);
    this.re = new Float64Array(n * n);
    this.im = new Float64Array(n * n);
    this.pos = new Int32Array(this.table.count);
    this.neg = new Int32Array(this.table.count);
    for (let m = 0; m < this.table.count; m++) {
      const kx = this.table.kx[m];
      const ky = this.table.ky[m];
      this.pos[m] = ((kx + n) % n) * n + ((ky + n) % n);
      this.neg[m] = ((n - kx) % n) * n + ((n - ky) % n);
    }
  }

  /** Leaves u in `re` and v in `im` on the physical grid. */
  velocity(w: Float64Array, count: number) {
    const { re, im, pos, neg, table } = this;
    const { kx, ky, k2 } = table;
    re.fill(0);
    im.fill(0);
    for (let m = 0; m < count; m++) {
      const a = w[2 * m] / k2[m];
      const b = w[2 * m + 1] / k2[m];
      const x = kx[m];
      const y = ky[m];
      re[pos[m]] = x * a - y * b;
      im[pos[m]] = x * b + y * a;
      re[neg[m]] = -(x * a + y * b);
      im[neg[m]] = x * b - y * a;
    }
    this.fft.inverse(re, im);
  }

  /** Two real fields per transform: f goes to `re`, g to `im`. */
  synthesize(f: Float64Array, g: Float64Array | null, count: number) {
    const { re, im, pos, neg } = this;
    re.fill(0);
    im.fill(0);
    for (let m = 0; m < count; m++) {
      const fr = f[2 * m];
      const fi = f[2 * m + 1];
      const gr = g ? g[2 * m] : 0;
      const gi = g ? g[2 * m + 1] : 0;
      re[pos[m]] = fr - gi;
      im[pos[m]] = fi + gr;
      re[neg[m]] = fr + gi;
      im[neg[m]] = gr - fi;
    }
    this.fft.inverse(re, im);
  }

  /** Inverse of `synthesize`; consumes `re` and `im`. */
  analyze(f: Float64Array, g: Float64Array | null, count: number) {
    const { re, im, pos, neg, n } = this;
    this.fft.forward(re, im);
    const scale = 0.5 / (n * n);
    for (let m = 0; m < count; m++) {
      const hr = re[pos[m]];
      const hi = im[pos[m]];
      const gr = re[neg[m]];
      const gi = im[neg[m]];
      f[2 * m] = (hr + gr) * scale;
      f[2 * m + 1] = (hi - gi) * scale;
      if (g) {
        g[2 * m] = (hi + gi) * scale;
        g[2 * m + 1] = (gr - hr) * scale;
      }
    }
  }

  /**
   * J(ψ, ω) = (∂xx − ∂yy)(uv) + ∂xy(v² − u²) with two complex transforms.
   * Alias-free for output |k| ≤ Kout when n > 2·Kin + Kout. Returns max |u|.
   */
  jacobian(w: Float64Array, inCount: number, out: Float64Array, outCount: number) {
    this.velocity(w, inCount);
    const { re, im } = this;
    let top = 0;
    for (let j = 0; j < re.length; j++) {
      const u = re[j];
      const v = im[j];
      const uu = u * u;
      const vv = v * v;
      re[j] = u * v;
      im[j] = vv - uu;
      if (uu + vv > top) top = uu + vv;
    }
    this.momentumCurl(out, outCount, 1);
    return Math.sqrt(top);
  }

  /** Reads uv in `re` and v² − u² in `im`, writes scale·J. */
  momentumCurl(out: Float64Array, outCount: number, factor: number) {
    const { re, im, pos, neg, n, table } = this;
    const { kx, ky } = table;
    this.fft.forward(re, im);
    const scale = (0.5 * factor) / (n * n);
    for (let m = 0; m < outCount; m++) {
      const hr = re[pos[m]];
      const hi = im[pos[m]];
      const gr = re[neg[m]];
      const gi = im[neg[m]];
      const x = kx[m];
      const y = ky[m];
      const p = (y * y - x * x) * scale;
      const q = -x * y * scale;
      out[2 * m] = p * (hr + gr) + q * (hi + gi);
      out[2 * m + 1] = p * (hi - gi) + q * (gr - hr);
    }
  }

  /** ∇·(f, g) for physical fluxes held in `re` and `im`. */
  divergence(out: Float64Array, outCount: number) {
    const { re, im, pos, neg, n, table } = this;
    const { kx, ky } = table;
    this.fft.forward(re, im);
    const scale = 0.5 / (n * n);
    for (let m = 0; m < outCount; m++) {
      const hr = re[pos[m]];
      const hi = im[pos[m]];
      const gr = re[neg[m]];
      const gi = im[neg[m]];
      const x = kx[m] * scale;
      const y = ky[m] * scale;
      // i·(kx F + ky G)
      out[2 * m] = -(x * (hi - gi) + y * (gr - hr));
      out[2 * m + 1] = x * (hr + gr) + y * (hi + gi);
    }
  }
}

/** Mean-square invariants: energy ½⟨|u|²⟩ and enstrophy ½⟨ω²⟩. */
export function invariants(w: Float64Array, table: ModeTable, count = table.count) {
  let energy = 0;
  let enstrophy = 0;
  for (let m = 0; m < count; m++) {
    const p = w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
    enstrophy += p;
    energy += p / table.k2[m];
  }
  return { energy, enstrophy };
}

/** Enstrophy exchange 2Re(ω̂* f̂) and energy exchange of a tendency f, summed over modes. */
export function exchange(w: Float64Array, f: Float64Array, table: ModeTable, from: number, to: number) {
  let enstrophy = 0;
  let energy = 0;
  for (let m = from; m < to; m++) {
    const t = 2 * (w[2 * m] * f[2 * m] + w[2 * m + 1] * f[2 * m + 1]);
    enstrophy += t;
    energy += t / table.k2[m];
  }
  return { enstrophy, energy };
}

/** Shell-summed kinetic energy spectrum, index = round(|k|). */
export function energySpectrum(w: Float64Array, table: ModeTable, count = table.count): Float64Array {
  const spectrum = new Float64Array(Math.floor(table.K) + 1);
  for (let m = 0; m < count; m++) {
    const shell = Math.round(Math.sqrt(table.k2[m]));
    if (shell < spectrum.length) {
      spectrum[shell] += (w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1]) / table.k2[m];
    }
  }
  return spectrum;
}

/** Cumulative outward fluxes through each integer wavenumber for J = u·∇ω. */
export function spectralFlux(w: Float64Array, jac: Float64Array, table: ModeTable, count = table.count) {
  const size = Math.floor(table.K) + 1;
  const energy = new Float64Array(size);
  const enstrophy = new Float64Array(size);
  for (let m = 0; m < count; m++) {
    const shell = Math.ceil(Math.sqrt(table.k2[m]) - 1e-9);
    const t = 2 * (w[2 * m] * jac[2 * m] + w[2 * m + 1] * jac[2 * m + 1]);
    enstrophy[shell] += t;
    energy[shell] += t / table.k2[m];
  }
  for (let k = 1; k < size; k++) {
    enstrophy[k] += enstrophy[k - 1];
    energy[k] += energy[k - 1];
  }
  return { energy, enstrophy };
}
