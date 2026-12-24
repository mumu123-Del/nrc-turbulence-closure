// Radix-2 FFT of n×n×n complex arrays (n a power of two), index = (ix·n + iy)·n + iz.
// Every pass transforms the first axis of a block shaped [n][batch], so the inner
// loops always run over contiguous memory.
export class Fft3 {
  readonly n: number;
  private readonly cos: Float64Array;
  private readonly sin: Float64Array;
  private readonly reversed: Int32Array;

  constructor(n: number) {
    if (!Number.isInteger(n) || n < 4 || (n & (n - 1)) !== 0) {
      throw new Error(`FFT size must be a power of two ≥ 4, got ${n}`);
    }
    this.n = n;
    this.cos = new Float64Array(n / 2);
    this.sin = new Float64Array(n / 2);
    for (let j = 0; j < n / 2; j++) {
      this.cos[j] = Math.cos((2 * Math.PI * j) / n);
      this.sin[j] = -Math.sin((2 * Math.PI * j) / n);
    }
    const bits = Math.log2(n);
    this.reversed = new Int32Array(n);
    for (let p = 0; p < n; p++) {
      let r = 0;
      for (let b = 0; b < bits; b++) r |= ((p >> b) & 1) << (bits - 1 - b);
      this.reversed[p] = r;
    }
  }

  /** Σ f(x)·exp(−ik·x), not normalised. */
  forward(re: Float64Array, im: Float64Array) {
    const n = this.n;
    const slab = n * n;
    this.axis(re, im, 0, slab);
    for (let i = 0; i < n; i++) this.axis(re, im, i * slab, n);
    for (let i = 0; i < n; i++) {
      swapLastAxes(re, i * slab, n);
      swapLastAxes(im, i * slab, n);
      this.axis(re, im, i * slab, n);
      swapLastAxes(re, i * slab, n);
      swapLastAxes(im, i * slab, n);
    }
  }

  /** Σ f̂(k)·exp(+ik·x), not normalised. */
  inverse(re: Float64Array, im: Float64Array) {
    this.forward(im, re);
  }

  private axis(re: Float64Array, im: Float64Array, offset: number, batch: number) {
    const { n, cos, sin, reversed } = this;
    for (let p = 0; p < n; p++) {
      const q = reversed[p];
      if (q <= p) continue;
      const a = offset + p * batch;
      const b = offset + q * batch;
      for (let j = 0; j < batch; j++) {
        let t = re[a + j];
        re[a + j] = re[b + j];
        re[b + j] = t;
        t = im[a + j];
        im[a + j] = im[b + j];
        im[b + j] = t;
      }
    }
    for (let half = 1; half < n; half <<= 1) {
      const stride = n / (2 * half);
      for (let start = 0; start < n; start += 2 * half) {
        for (let p = 0; p < half; p++) {
          const wr = cos[p * stride];
          const wi = sin[p * stride];
          const a = offset + (start + p) * batch;
          const b = a + half * batch;
          for (let j = 0; j < batch; j++) {
            const xr = re[b + j] * wr - im[b + j] * wi;
            const xi = re[b + j] * wi + im[b + j] * wr;
            re[b + j] = re[a + j] - xr;
            im[b + j] = im[a + j] - xi;
            re[a + j] += xr;
            im[a + j] += xi;
          }
        }
      }
    }
  }
}

function swapLastAxes(a: Float64Array, offset: number, n: number) {
  for (let j = 0; j < n; j++) {
    for (let k = j + 1; k < n; k++) {
      const p = offset + j * n + k;
      const q = offset + k * n + j;
      const t = a[p];
      a[p] = a[q];
      a[q] = t;
    }
  }
}
