import { Fft3 } from './fft3';

// A real field is stored as the complex coefficients of half of the modes
// |k| ≤ K; the other half follows from f̂(−k) = f̂(k)*. Modes are sorted by |k|,
// so any smaller truncation is a prefix. Mode 0 is the box mean.

export interface Modes3 {
  readonly K: number;
  readonly count: number;
  readonly kx: Float64Array;
  readonly ky: Float64Array;
  readonly kz: Float64Array;
  readonly k2: Float64Array;
}

const tables = new Map<number, Modes3>();

export function modes3(K: number): Modes3 {
  const cached = tables.get(K);
  if (cached) return cached;
  const top = Math.floor(K);
  const list: [number, number, number, number][] = [];
  for (let x = 0; x <= top; x++) {
    for (let y = -top; y <= top; y++) {
      for (let z = -top; z <= top; z++) {
        if (x === 0 && (y < 0 || (y === 0 && z < 0))) continue;
        const k2 = x * x + y * y + z * z;
        if (k2 <= K * K) list.push([k2, x, y, z]);
      }
    }
  }
  list.sort((a, b) => a[0] - b[0] || a[1] - b[1] || a[2] - b[2] || a[3] - b[3]);
  const table: Modes3 = {
    K,
    count: list.length,
    k2: Float64Array.from(list, (m) => m[0]),
    kx: Float64Array.from(list, (m) => m[1]),
    ky: Float64Array.from(list, (m) => m[2]),
    kz: Float64Array.from(list, (m) => m[3]),
  };
  tables.set(K, table);
  return table;
}

/** Number of modes with |k| ≤ cutoff. */
export function prefix3(table: Modes3, cutoff: number): number {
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

export class Grid3 {
  readonly n: number;
  readonly modes: Modes3;
  readonly re: Float64Array;
  readonly im: Float64Array;
  private readonly fft: Fft3;
  private readonly pos: Int32Array;
  private readonly neg: Int32Array;

  constructor(n: number, K: number) {
    if (2 * K >= n) throw new Error(`Grid ${n} cannot represent |k| ≤ ${K}`);
    this.n = n;
    this.modes = modes3(K);
    this.fft = new Fft3(n);
    this.re = new Float64Array(n * n * n);
    this.im = new Float64Array(n * n * n);
    const { count, kx, ky, kz } = this.modes;
    this.pos = new Int32Array(count);
    this.neg = new Int32Array(count);
    for (let m = 0; m < count; m++) {
      this.pos[m] = (((kx[m] + n) % n) * n + ((ky[m] + n) % n)) * n + ((kz[m] + n) % n);
      this.neg[m] = (((n - kx[m]) % n) * n + ((n - ky[m]) % n)) * n + ((n - kz[m]) % n);
    }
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
    const scale = 0.5 / (n * n * n);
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
}
