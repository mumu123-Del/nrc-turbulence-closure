// Radix-2 FFT of the n^d complex array with index Σ i_a·n^(d−1−a), any d ≥ 1.
// Each pass transforms the first axis, where the batch (the other d−1 axes) is
// contiguous, and then rotates the layout so that the next axis comes first.
export class FftNd {
  readonly size: number;
  private readonly rest: number;
  private readonly cos: Float64Array;
  private readonly sin: Float64Array;
  private readonly reversed: Int32Array;
  private readonly tempRe: Float64Array;
  private readonly tempIm: Float64Array;

  constructor(readonly n: number, readonly d: number) {
    if (!Number.isInteger(n) || n < 4 || (n & (n - 1)) !== 0) throw new Error(`FFT size must be a power of two ≥ 4, got ${n}`);
    this.size = n ** d;
    this.rest = n ** (d - 1);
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
    this.tempRe = new Float64Array(this.size);
    this.tempIm = new Float64Array(this.size);
  }

  /** Σ f(x)·exp(−ik·x), not normalised. */
  forward(re: Float64Array, im: Float64Array) {
    const { n, d, rest, tempRe, tempIm } = this;
    for (let axis = 0; axis < d; axis++) {
      this.first(re, im);
      // [i0][rest] → [rest][i0]
      for (let i = 0; i < n; i++) {
        const base = i * rest;
        for (let r = 0; r < rest; r++) {
          tempRe[r * n + i] = re[base + r];
          tempIm[r * n + i] = im[base + r];
        }
      }
      re.set(tempRe);
      im.set(tempIm);
    }
  }

  /** Σ f̂(k)·exp(+ik·x), not normalised. */
  inverse(re: Float64Array, im: Float64Array) {
    this.forward(im, re);
  }

  private first(re: Float64Array, im: Float64Array) {
    const { n, rest, cos, sin, reversed } = this;
    for (let p = 0; p < n; p++) {
      const q = reversed[p];
      if (q <= p) continue;
      const a = p * rest;
      const b = q * rest;
      for (let j = 0; j < rest; j++) {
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
          const a = (start + p) * rest;
          const b = a + half * rest;
          for (let j = 0; j < rest; j++) {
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
