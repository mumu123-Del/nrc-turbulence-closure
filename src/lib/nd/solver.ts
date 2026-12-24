// Incompressible Navier–Stokes in any dimension d on the periodic cube [0, 2π)^d.
//
//   ∂u/∂t = P[−(u·∇)u + f] + ν∇²u,   ∇·u = 0,   P = I − k kᵀ/|k|²
//
// Pseudo-spectral in every direction, 2/3-rule dealiasing, Leray projection done
// per wavevector (valid for any d), exact viscous decay and exponential
// Adams–Bashforth 2 for the forcing. The code path has no dimension-specific
// branch: the same routine runs in 2, 3, 4, … dimensions.

export function fftAxis(re: Float64Array, im: Float64Array, n: number, axis: number, d: number, inverse: boolean) {
  const stride = n ** axis;
  const total = n ** d;
  const bits = Math.round(Math.log2(n));
  const rev = new Int32Array(n);
  for (let i = 0; i < n; i++) {
    let r = 0;
    for (let b = 0; b < bits; b++) r = (r << 1) | ((i >> b) & 1);
    rev[i] = r;
  }
  const cosT = new Float64Array(n);
  const sinT = new Float64Array(n);
  for (let t = 0; t < n; t++) {
    cosT[t] = Math.cos((2 * Math.PI * t) / n);
    sinT[t] = (inverse ? 1 : -1) * Math.sin((2 * Math.PI * t) / n);
  }
  const lr = new Float64Array(n);
  const li = new Float64Array(n);
  for (let base = 0; base < total; base++) {
    // A line starts where the axis coordinate is zero.
    if (Math.floor(base / stride) % n !== 0) continue;
    for (let i = 0; i < n; i++) {
      const at = base + i * stride;
      lr[rev[i]] = re[at];
      li[rev[i]] = im[at];
    }
    for (let len = 2; len <= n; len <<= 1) {
      const half = len >> 1;
      const step = n / len;
      for (let start = 0; start < n; start += len) {
        for (let j = 0; j < half; j++) {
          const t = j * step;
          const a = start + j;
          const b = a + half;
          const br = lr[b] * cosT[t] - li[b] * sinT[t];
          const bi = lr[b] * sinT[t] + li[b] * cosT[t];
          lr[b] = lr[a] - br;
          li[b] = li[a] - bi;
          lr[a] += br;
          li[a] += bi;
        }
      }
    }
    const scale = inverse ? 1 / n : 1;
    for (let i = 0; i < n; i++) {
      const at = base + i * stride;
      re[at] = lr[i] * scale;
      im[at] = li[i] * scale;
    }
  }
}

export class NavierStokesND {
  readonly d: number;
  readonly n: number;
  readonly size: number;
  readonly viscosity: number;
  /** Physical velocity components. */
  readonly u: Float64Array[];
  /** Spectral velocity, real and imaginary parts per component. */
  readonly re: Float64Array[];
  readonly im: Float64Array[];
  /** Wavevector components per axis and |k|². */
  readonly kvec: Float64Array[];
  readonly k2: Float64Array;
  readonly dealias: Float64Array;
  time = 0;
  steps = 0;
  private started = false;
  private readonly historyRe: Float64Array[];
  private readonly historyIm: Float64Array[];
  private readonly gRe: Float64Array[];
  private readonly gIm: Float64Array[];

  constructor(d: number, n: number, viscosity: number) {
    if (!Number.isInteger(n) || (n & (n - 1)) !== 0) throw new Error('n must be a power of two');
    this.d = d;
    this.n = n;
    this.size = n ** d;
    this.viscosity = viscosity;
    const alloc = () => new Float64Array(this.size);
    this.u = Array.from({ length: d }, alloc);
    this.re = Array.from({ length: d }, alloc);
    this.im = Array.from({ length: d }, alloc);
    this.historyRe = Array.from({ length: d }, alloc);
    this.historyIm = Array.from({ length: d }, alloc);
    this.gRe = Array.from({ length: d }, alloc);
    this.gIm = Array.from({ length: d }, alloc);
    this.kvec = Array.from({ length: d }, alloc);
    this.k2 = alloc();
    this.dealias = alloc();
    for (let idx = 0; idx < this.size; idx++) {
      let rem = idx;
      let s2 = 0;
      let kmax = 0;
      for (let a = 0; a < d; a++) {
        const c = rem % n;
        rem = Math.floor(rem / n);
        const k = c <= n / 2 ? c : c - n;
        this.kvec[a][idx] = k;
        s2 += k * k;
        kmax = Math.max(kmax, Math.abs(k));
      }
      this.k2[idx] = s2;
      this.dealias[idx] = kmax <= Math.floor(n / 3) ? 1 : 0;
    }
  }

  /** Sets the physical velocity; components are given in order. */
  setVelocity(components: Float64Array[]) {
    for (let a = 0; a < this.d; a++) {
      this.re[a].set(components[a]);
      this.im[a].fill(0);
      fftAxisAll(this.re[a], this.im[a], this.n, this.d, false);
    }
    this.projectSpectral(this.re, this.im);
    this.started = false;
    this.refresh();
  }

  /** Physical-space velocity from the spectral state. */
  refresh() {
    for (let a = 0; a < this.d; a++) {
      this.u[a].set(this.re[a]);
      const scratch = Float64Array.from(this.im[a]);
      fftAxisAll(this.u[a], scratch, this.n, this.d, true);
    }
  }

  /** ∂_j u_i for all i, j in physical space, from the spectral state. */
  private gradients(): Float64Array[][] {
    const out: Float64Array[][] = [];
    for (let i = 0; i < this.d; i++) {
      const row: Float64Array[] = [];
      for (let j = 0; j < this.d; j++) {
        const re = new Float64Array(this.size);
        const im = new Float64Array(this.size);
        for (let idx = 0; idx < this.size; idx++) {
          // i k_j û_i
          re[idx] = -this.kvec[j][idx] * this.im[i][idx];
          im[idx] = this.kvec[j][idx] * this.re[i][idx];
        }
        fftAxisAll(re, im, this.n, this.d, true);
        row.push(re);
      }
      out.push(row);
    }
    return out;
  }

  /** Leray projection of a spectral vector field, in place. */
  private projectSpectral(re: Float64Array[], im: Float64Array[]) {
    for (let idx = 0; idx < this.size; idx++) {
      const s = this.k2[idx];
      const m = this.dealias[idx];
      if (s === 0 || m === 0) {
        for (let a = 0; a < this.d; a++) {
          re[a][idx] *= m;
          im[a][idx] *= m;
        }
        continue;
      }
      let dotRe = 0;
      let dotIm = 0;
      for (let a = 0; a < this.d; a++) {
        dotRe += this.kvec[a][idx] * re[a][idx];
        dotIm += this.kvec[a][idx] * im[a][idx];
      }
      dotRe /= s;
      dotIm /= s;
      for (let a = 0; a < this.d; a++) {
        re[a][idx] = m * (re[a][idx] - this.kvec[a][idx] * dotRe);
        im[a][idx] = m * (im[a][idx] - this.kvec[a][idx] * dotIm);
      }
    }
  }

  /** Spectral residual g = P[−(u·∇)u + f] for the current state; stored in gRe/gIm. */
  private residual(force: Float64Array[] | null) {
    const grads = this.gradients();
    for (let i = 0; i < this.d; i++) {
      // Advective term in physical space, then to spectral space.
      const adv = new Float64Array(this.size);
      for (let j = 0; j < this.d; j++) {
        const uj = this.u[j];
        const g = grads[i][j];
        for (let idx = 0; idx < this.size; idx++) adv[idx] += uj[idx] * g[idx];
      }
      const advIm = new Float64Array(this.size);
      fftAxisAll(adv, advIm, this.n, this.d, false);
      for (let idx = 0; idx < this.size; idx++) {
        this.gRe[i][idx] = -adv[idx] * this.dealias[idx];
        this.gIm[i][idx] = -advIm[idx] * this.dealias[idx];
      }
      if (force) {
        const fr = Float64Array.from(force[i]);
        const fi = new Float64Array(this.size);
        fftAxisAll(fr, fi, this.n, this.d, false);
        for (let idx = 0; idx < this.size; idx++) {
          this.gRe[i][idx] += fr[idx];
          this.gIm[i][idx] += fi[idx];
        }
      }
    }
    // Projection removes the gradient part, i.e. the pressure.
    this.projectSpectral(this.gRe, this.gIm);
  }

  /**
   * Exponential Heun (Hochbruck–Ostermann), second order without history:
   *   a = e^{Lh}u + hφ₁(Lh)N(u);   u⁺ = e^{Lh}u + h[φ₁ − φ₂]N(u) + hφ₂N(a),
   * with L = −ν|k|², φ₁(z) = (e^z − 1)/z, φ₂(z) = (e^z − 1 − z)/z².
   * Costs two nonlinear evaluations per step. The forcing is evaluated at the
   * stage times, so `forceAt(t)` must return the forcing at any time. This is the
   * default integrator; the energy budget converges at second order.
   */
  step(dt: number, forceAt: ((t: number) => Float64Array[]) | null = null) {
    const t0 = this.time;
    const n1Re: Float64Array[] = [];
    const n1Im: Float64Array[] = [];
    this.residual(forceAt ? forceAt(t0) : null);
    for (let i = 0; i < this.d; i++) {
      n1Re.push(Float64Array.from(this.gRe[i]));
      n1Im.push(Float64Array.from(this.gIm[i]));
    }
    const u0Re = this.re.map((x) => Float64Array.from(x));
    const u0Im = this.im.map((x) => Float64Array.from(x));
    const coefficients = (idx: number, i: number) => {
      const z = -this.viscosity * this.k2[idx] * dt;
      const e = Math.exp(z);
      const p1 = Math.abs(z) < 1e-6 ? 1 + z / 2 : (e - 1) / z;
      const p2 = Math.abs(z) < 1e-4 ? 0.5 + z / 6 : (e - 1 - z) / (z * z);
      void i;
      return { e, p1, p2 };
    };
    // Stage a = e^{Lh}u + hφ₁N(u); written into the spectral state temporarily.
    for (let i = 0; i < this.d; i++) {
      for (let idx = 0; idx < this.size; idx++) {
        const c = coefficients(idx, i);
        this.re[i][idx] = c.e * u0Re[i][idx] + dt * c.p1 * n1Re[i][idx];
        this.im[i][idx] = c.e * u0Im[i][idx] + dt * c.p1 * n1Im[i][idx];
      }
    }
    this.refresh();
    this.residual(forceAt ? forceAt(t0 + dt) : null);
    for (let i = 0; i < this.d; i++) {
      for (let idx = 0; idx < this.size; idx++) {
        const c = coefficients(idx, i);
        this.re[i][idx] = c.e * u0Re[i][idx] + dt * ((c.p1 - c.p2) * n1Re[i][idx] + c.p2 * this.gRe[i][idx]);
        this.im[i][idx] = c.e * u0Im[i][idx] + dt * ((c.p1 - c.p2) * n1Im[i][idx] + c.p2 * this.gIm[i][idx]);
      }
    }
    this.started = false;
    this.time = t0 + dt;
    this.steps++;
    this.refresh();
  }

  /**
   * Exponential Adams–Bashforth 2, kept for comparison. Its energy budget is
   * first order in dt; prefer `step`, which is second order in both.
   */
  stepAB2(dt: number, force: Float64Array[] | null = null) {
    this.residual(force);
    const rate = this.viscosity;
    for (let i = 0; i < this.d; i++) {
      for (let idx = 0; idx < this.size; idx++) {
        const z = -rate * this.k2[idx] * dt;
        const decay = Math.exp(z);
        const p1 = Math.abs(z) < 1e-6 ? 1 + z / 2 : (decay - 1) / z;
        const psi = Math.abs(z) < 1e-4 ? 0.5 + z / 6 : (decay - 1 - z) / (z * z);
        const aRe = this.gRe[i][idx];
        const aIm = this.gIm[i][idx];
        const bRe = this.historyRe[i][idx];
        const bIm = this.historyIm[i][idx];
        const eRe = this.started ? psi * (aRe - bRe) : 0;
        const eIm = this.started ? psi * (aIm - bIm) : 0;
        this.re[i][idx] = decay * this.re[i][idx] + dt * (p1 * aRe + eRe);
        this.im[i][idx] = decay * this.im[i][idx] + dt * (p1 * aIm + eIm);
        this.historyRe[i][idx] = aRe;
        this.historyIm[i][idx] = aIm;
      }
    }
    this.started = true;
    this.time += dt;
    this.steps++;
    this.refresh();
  }
}

/** Full d-dimensional transform: one 1-D pass per axis. */
export function fftAxisAll(re: Float64Array, im: Float64Array, n: number, d: number, inverse: boolean) {
  for (let axis = 0; axis < d; axis++) fftAxis(re, im, n, axis, d, inverse);
}
