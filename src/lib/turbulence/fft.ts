// Batched Stockham radix-4/2 FFT for n×n arrays (n a power of two).
// Spectral data stay transposed ([kx][ky]) so each 2-D transform is two
// contiguous passes and one in-place transpose, which V8 compiles well.

function transpose(a: Float64Array, n: number) {
  const block = 16;
  for (let bi = 0; bi < n; bi += block) {
    for (let bj = bi; bj < n; bj += block) {
      const iEnd = Math.min(bi + block, n);
      const jEnd = Math.min(bj + block, n);
      for (let i = bi; i < iEnd; i++) {
        for (let j = bi === bj ? i + 1 : bj; j < jEnd; j++) {
          const p = i * n + j;
          const q = j * n + i;
          const t = a[p];
          a[p] = a[q];
          a[q] = t;
        }
      }
    }
  }
}

export class Fft2 {
  readonly n: number;
  private readonly cos: Float64Array;
  private readonly sin: Float64Array;
  private readonly workRe: Float64Array;
  private readonly workIm: Float64Array;
  private readonly evenStages: boolean;

  constructor(n: number) {
    if (!Number.isInteger(n) || n < 4 || (n & (n - 1)) !== 0) {
      throw new Error(`FFT size must be a power of two ≥ 4, got ${n}`);
    }
    this.n = n;
    this.cos = new Float64Array(n);
    this.sin = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      this.cos[j] = Math.cos((2 * Math.PI * j) / n);
      this.sin[j] = -Math.sin((2 * Math.PI * j) / n);
    }
    this.workRe = new Float64Array(n * n);
    this.workIm = new Float64Array(n * n);
    this.evenStages = Math.ceil(Math.log2(n) / 2) % 2 === 0;
  }

  /** Physical [y][x] → spectral [kx][ky], not normalised. */
  forward(re: Float64Array, im: Float64Array) {
    this.transform(re, im);
  }

  /** Spectral [kx][ky] → physical [y][x], not normalised. */
  inverse(re: Float64Array, im: Float64Array) {
    this.transform(im, re);
  }

  private transform(re: Float64Array, im: Float64Array) {
    const { n, workRe, workIm } = this;
    if (this.evenStages) {
      this.pass(re, im, workRe, workIm);
      transpose(re, n);
      transpose(im, n);
      this.pass(re, im, workRe, workIm);
    } else {
      this.pass(re, im, workRe, workIm);
      transpose(workRe, n);
      transpose(workIm, n);
      this.pass(workRe, workIm, re, im);
    }
  }

  // Transforms along the first axis. An even stage count leaves the result in
  // (xr, xi), an odd count leaves it in (yr, yi).
  private pass(xr: Float64Array, xi: Float64Array, yr: Float64Array, yi: Float64Array) {
    const n = this.n;
    let len = n;
    let stride = 1;
    while (len > 1) {
      if (len % 4 === 0) {
        this.radix4(xr, xi, yr, yi, len / 4, stride);
        len /= 4;
        stride *= 4;
      } else {
        this.radix2(xr, xi, yr, yi, len / 2, stride);
        len /= 2;
        stride *= 2;
      }
      let t = xr;
      xr = yr;
      yr = t;
      t = xi;
      xi = yi;
      yi = t;
    }
  }

  private radix2(
    xr: Float64Array, xi: Float64Array, yr: Float64Array, yi: Float64Array, half: number, stride: number
  ) {
    const { n, cos, sin } = this;
    const run = stride * n;
    for (let p = 0; p < half; p++) {
      const wr = cos[p * stride];
      const wi = sin[p * stride];
      const a = p * run;
      const b = a + half * run;
      const c = 2 * p * run;
      const d = c + run;
      for (let j = 0; j < run; j++) {
        const ar = xr[a + j];
        const ai = xi[a + j];
        const br = xr[b + j];
        const bi = xi[b + j];
        yr[c + j] = ar + br;
        yi[c + j] = ai + bi;
        const er = ar - br;
        const ei = ai - bi;
        yr[d + j] = er * wr - ei * wi;
        yi[d + j] = er * wi + ei * wr;
      }
    }
  }

  private radix4(
    xr: Float64Array, xi: Float64Array, yr: Float64Array, yi: Float64Array, quarter: number, stride: number
  ) {
    const { n, cos, sin } = this;
    const run = stride * n;
    const gap = quarter * run;
    for (let p = 0; p < quarter; p++) {
      const w1r = cos[p * stride];
      const w1i = sin[p * stride];
      const w2r = cos[2 * p * stride];
      const w2i = sin[2 * p * stride];
      const w3r = cos[3 * p * stride];
      const w3i = sin[3 * p * stride];
      const a = p * run;
      const b = a + gap;
      const c = b + gap;
      const d = c + gap;
      const o0 = 4 * p * run;
      const o1 = o0 + run;
      const o2 = o1 + run;
      const o3 = o2 + run;
      for (let j = 0; j < run; j++) {
        const ar = xr[a + j];
        const ai = xi[a + j];
        const br = xr[b + j];
        const bi = xi[b + j];
        const cr = xr[c + j];
        const ci = xi[c + j];
        const dr = xr[d + j];
        const di = xi[d + j];
        const spr = ar + cr;
        const spi = ai + ci;
        const smr = ar - cr;
        const smi = ai - ci;
        const tpr = br + dr;
        const tpi = bi + di;
        const tmr = br - dr;
        const tmi = bi - di;
        yr[o0 + j] = spr + tpr;
        yi[o0 + j] = spi + tpi;
        const e1r = smr + tmi;
        const e1i = smi - tmr;
        const e2r = spr - tpr;
        const e2i = spi - tpi;
        const e3r = smr - tmi;
        const e3i = smi + tmr;
        yr[o1 + j] = e1r * w1r - e1i * w1i;
        yi[o1 + j] = e1r * w1i + e1i * w1r;
        yr[o2 + j] = e2r * w2r - e2i * w2i;
        yi[o2 + j] = e2r * w2i + e2i * w2r;
        yr[o3 + j] = e3r * w3r - e3i * w3i;
        yi[o3 + j] = e3r * w3i + e3i * w3r;
      }
    }
  }
}
