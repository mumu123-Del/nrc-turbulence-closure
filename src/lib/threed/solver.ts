// Three-dimensional incompressible Navier–Stokes on a triply periodic box,
// pseudo-spectral in space, with terrain and no-slip walls imposed by volume
// penalisation (Brinkman): a mask χ(x) relaxes the velocity towards a prescribed
// solid velocity inside obstacles.
//
//   ∂u/∂t = P[−ω×u − χ(x)(u − u_s)/η + f] + ν∇²u,   ∇·u = 0
//
// P is the Leray projector applied spectrally, so the Lamb-vector gradient
// ∇(u²/2) and the pressure drop out together and the velocity stays divergence
// free to round-off. Viscosity and the subgrid term are integrated exactly, the
// rest with second-order Adams–Bashforth: one nonlinear evaluation per step.

export class Fft3 {
  readonly n: number;
  private readonly wr: Float64Array;
  private readonly wi: Float64Array;
  private readonly rev: Int32Array;

  constructor(n: number) {
    if (!Number.isInteger(n) || n < 2 || (n & (n - 1)) !== 0) throw new Error(`FFT size must be a power of two, got ${n}`);
    this.n = n;
    this.wr = new Float64Array(n);
    this.wi = new Float64Array(n);
    for (let t = 0; t < n; t++) {
      this.wr[t] = Math.cos((2 * Math.PI * t) / n);
      this.wi[t] = Math.sin((2 * Math.PI * t) / n);
    }
    const bits = Math.round(Math.log2(n));
    this.rev = new Int32Array(n);
    for (let i = 0; i < n; i++) {
      let r = 0;
      for (let b = 0; b < bits; b++) r = (r << 1) | ((i >> b) & 1);
      this.rev[i] = r;
    }
  }

  forward(re: Float64Array, im: Float64Array) {
    this.axes(re, im, -1);
  }

  /** Normalised so that inverse(forward(x)) = x. */
  inverse(re: Float64Array, im: Float64Array) {
    this.axes(re, im, 1);
    const scale = 1 / this.n ** 3;
    for (let i = 0; i < re.length; i++) {
      re[i] *= scale;
      im[i] *= scale;
    }
  }

  private axes(re: Float64Array, im: Float64Array, sign: number) {
    const { n } = this;
    for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) this.line(re, im, (z * n + y) * n, 1, sign);
    for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) this.line(re, im, z * n * n + x, n, sign);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) this.line(re, im, y * n + x, n * n, sign);
  }

  private line(re: Float64Array, im: Float64Array, offset: number, stride: number, sign: number) {
    const { n, rev, wr, wi } = this;
    for (let i = 0; i < n; i++) {
      const j = rev[i];
      if (i >= j) continue;
      const a = offset + i * stride;
      const b = offset + j * stride;
      const tr = re[a];
      re[a] = re[b];
      re[b] = tr;
      const ti = im[a];
      im[a] = im[b];
      im[b] = ti;
    }
    for (let len = 2; len <= n; len <<= 1) {
      const half = len >> 1;
      const step = n / len;
      for (let base = 0; base < n; base += len) {
        for (let j = 0; j < half; j++) {
          const t = j * step;
          const cr = wr[t];
          const ci = sign * wi[t];
          const a = offset + (base + j) * stride;
          const b = a + half * stride;
          const br = re[b] * cr - im[b] * ci;
          const bi = re[b] * ci + im[b] * cr;
          re[b] = re[a] - br;
          im[b] = im[a] - bi;
          re[a] += br;
          im[a] += bi;
        }
      }
    }
  }
}

export interface Solid {
  /** 1 inside the obstacle, 0 in the fluid. */
  mask: Float64Array;
  /** Velocity imposed inside the obstacle. */
  velocity: [Float64Array, Float64Array, Float64Array];
  /** Penalisation time scale η; the slip error scales like √η. */
  eta: number;
}

/**
 * Represents a solid mask on the resolved grid. A sharp indicator contains every
 * wavenumber up to the grid scale, so χ·u would alias in a pseudo-spectral
 * solver; keeping only |k| ≤ cutoff makes the product of two band-limited fields
 * alias-free under the 2/3 rule. The result is clamped back to [0, 1].
 */
export function bandLimitedMask(n: number, cutoff: number, mask: Float64Array): Float64Array {
  const size = n ** 3;
  const re = Float64Array.from(mask);
  const im = new Float64Array(size);
  const fft = new Fft3(n);
  fft.forward(re, im);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) {
        const i = (z * n + y) * n + x;
        const ax = x <= n / 2 ? x : x - n;
        const ay = y <= n / 2 ? y : y - n;
        const az = z <= n / 2 ? z : z - n;
        if (ax * ax + ay * ay + az * az > cutoff ** 2) {
          re[i] = 0;
          im[i] = 0;
        }
      }
    }
  }
  fft.inverse(re, im);
  for (let i = 0; i < size; i++) re[i] = Math.min(1, Math.max(0, re[i]));
  return re;
}

export interface Closure3D {
  readonly id: string;
  /** Called once per step, after the nonlinear term is known. */
  prepare(solver: Solver3D, dt: number): void;
  /** Per-mode rate, applied exactly as exp(−rate·dt). */
  damping(): Float64Array;
}

export interface Solver3DOptions {
  n: number;
  viscosity: number;
  /** Steady body force in physical space; projected once at construction. */
  force?: [Float64Array, Float64Array, Float64Array] | null;
  solid?: Solid | null;
  /** Dealiasing cutoff; the default is the 2/3 rule. */
  cutoff?: number;
  closure?: Closure3D | null;
}

export class Solver3D {
  readonly n: number;
  readonly size: number;
  readonly viscosity: number;
  readonly cutoff: number;
  readonly fft: Fft3;
  readonly kx: Float64Array;
  readonly ky: Float64Array;
  readonly kz: Float64Array;
  readonly k2: Float64Array;
  readonly dealias: Float64Array;
  /** Spectral velocity, real and imaginary parts. */
  readonly ur: Float64Array;
  readonly ui: Float64Array;
  readonly vr: Float64Array;
  readonly vi: Float64Array;
  readonly wr: Float64Array;
  readonly wi: Float64Array;
  /** Physical-space velocity of the current step. */
  readonly U: Float64Array;
  readonly V: Float64Array;
  readonly W: Float64Array;
  /** Physical-space vorticity of the current step. */
  readonly Ox: Float64Array;
  readonly Oy: Float64Array;
  readonly Oz: Float64Array;
  /** Shell-summed kinetic energy, index round(|k|), with Σ = E. */
  readonly shellEnergy: Float64Array;
  /** Shell-summed outward nonlinear energy flux, index round(|k|). */
  readonly shellFlux: Float64Array;
  closure: Closure3D | null;
  /**
   * The mask the solver actually uses, after it has been represented on the
   * resolved grid. Manufactured-solution tests must force with this array, not
   * with their own copy, or the two disagree by the clamping of the filter.
   */
  readonly solidMask: Float64Array | null;
  time = 0;
  steps = 0;
  /** Energy removed by the penalisation during the last step, per unit mass. */
  penalisationWork = 0;
  forcingWork = 0;

  private readonly solid: Solid | null;
  private forceHat: [Float64Array, Float64Array][] | null;
  private forcePhysical: [Float64Array, Float64Array, Float64Array] | null;
  private readonly orx: Float64Array;
  private readonly oxi: Float64Array;
  private readonly ory: Float64Array;
  private readonly oyi: Float64Array;
  private readonly orz: Float64Array;
  private readonly ozi: Float64Array;
  private readonly rx: Float64Array;
  private readonly ry: Float64Array;
  private readonly rz: Float64Array;
  private readonly previous: Float64Array[];
  private readonly hatA: Float64Array[];
  private readonly hatB: Float64Array[];
  private readonly saved: Float64Array[];
  private readonly damping: Float64Array;
  private started = false;
  private stale = true;

  constructor({ n, viscosity, force = null, solid = null, cutoff, closure = null }: Solver3DOptions) {
    this.n = n;
    this.size = n ** 3;
    this.viscosity = viscosity;
    this.cutoff = cutoff ?? Math.floor(n / 3);
    this.fft = new Fft3(n);
    this.solid = solid && { ...solid, mask: bandLimitedMask(n, this.cutoff, solid.mask) };
    this.solidMask = this.solid?.mask ?? null;
    this.forcePhysical = force;
    this.closure = closure;
    const allocate = () => new Float64Array(this.size);
    this.kx = allocate();
    this.ky = allocate();
    this.kz = allocate();
    this.k2 = allocate();
    this.dealias = allocate();
    this.ur = allocate();
    this.ui = allocate();
    this.vr = allocate();
    this.vi = allocate();
    this.wr = allocate();
    this.wi = allocate();
    this.U = allocate();
    this.V = allocate();
    this.W = allocate();
    this.Ox = allocate();
    this.Oy = allocate();
    this.Oz = allocate();
    this.orx = allocate();
    this.oxi = allocate();
    this.ory = allocate();
    this.oyi = allocate();
    this.orz = allocate();
    this.ozi = allocate();
    this.rx = allocate();
    this.ry = allocate();
    this.rz = allocate();
    this.damping = allocate();
    this.shellEnergy = new Float64Array(Math.floor((this.cutoff * Math.sqrt(3)) + 1));
    this.shellFlux = new Float64Array(this.shellEnergy.length);
    for (let z = 0; z < n; z++) {
      for (let y = 0; y < n; y++) {
        for (let x = 0; x < n; x++) {
          const i = (z * n + y) * n + x;
          const ax = x <= n / 2 ? x : x - n;
          const ay = y <= n / 2 ? y : y - n;
          const az = z <= n / 2 ? z : z - n;
          this.kx[i] = ax;
          this.ky[i] = ay;
          this.kz[i] = az;
          this.k2[i] = ax * ax + ay * ay + az * az;
          this.dealias[i] = this.k2[i] <= this.cutoff ** 2 ? 1 : 0;
        }
      }
    }
    this.previous = Array.from({ length: 6 }, () => new Float64Array(this.size));
    this.hatA = Array.from({ length: 6 }, () => new Float64Array(this.size));
    this.hatB = Array.from({ length: 6 }, () => new Float64Array(this.size));
    this.saved = Array.from({ length: 6 }, () => new Float64Array(this.size));
    if (force) {
      const project = (component: Float64Array) => {
        const re = Float64Array.from(component);
        const im = allocate();
        this.fft.forward(re, im);
        return [re, im] as [Float64Array, Float64Array];
      };
      this.forceHat = [project(force[0]), project(force[1]), project(force[2])];
      this.projectVector(this.forceHat[0][0], this.forceHat[0][1], this.forceHat[1][0], this.forceHat[1][1], this.forceHat[2][0], this.forceHat[2][1]);
    } else {
      this.forceHat = null;
    }
  }

  /** Replaces the body force; needed by manufactured-solution tests. */
  setForce(fx: Float64Array, fy: Float64Array, fz: Float64Array) {
    if (!this.forceHat) {
      const allocate = () => new Float64Array(this.size);
      this.forceHat = [[allocate(), allocate()], [allocate(), allocate()], [allocate(), allocate()]];
      this.forcePhysical = [fx, fy, fz];
    } else {
      this.forcePhysical![0] = fx;
      this.forcePhysical![1] = fy;
      this.forcePhysical![2] = fz;
    }
    const components = [fx, fy, fz];
    for (let c = 0; c < 3; c++) {
      const [re, im] = this.forceHat[c];
      re.set(components[c]);
      im.fill(0);
      this.fft.forward(re, im);
    }
    this.projectVector(this.forceHat[0][0], this.forceHat[0][1], this.forceHat[1][0], this.forceHat[1][1], this.forceHat[2][0], this.forceHat[2][1]);
  }

  /** Leray projection plus dealiasing of a spectral vector. */
  private projectVector(ar: Float64Array, ai: Float64Array, br: Float64Array, bi: Float64Array, cr: Float64Array, ci: Float64Array) {
    const { kx, ky, kz, k2, dealias } = this;
    for (let i = 0; i < k2.length; i++) {
      const m = dealias[i];
      const s = k2[i];
      if (s === 0 || m === 0) {
        ar[i] *= m;
        ai[i] *= m;
        br[i] *= m;
        bi[i] *= m;
        cr[i] *= m;
        ci[i] *= m;
        continue;
      }
      const dotR = (kx[i] * ar[i] + ky[i] * br[i] + kz[i] * cr[i]) / s;
      const dotI = (kx[i] * ai[i] + ky[i] * bi[i] + kz[i] * ci[i]) / s;
      ar[i] = m * (ar[i] - kx[i] * dotR);
      ai[i] = m * (ai[i] - kx[i] * dotI);
      br[i] = m * (br[i] - ky[i] * dotR);
      bi[i] = m * (bi[i] - ky[i] * dotI);
      cr[i] = m * (cr[i] - kz[i] * dotR);
      ci[i] = m * (ci[i] - kz[i] * dotI);
    }
  }

  /** Sets the state from a physical-space velocity field. */
  setVelocity(u: Float64Array, v: Float64Array, w: Float64Array) {
    const pairs: [Float64Array, Float64Array, Float64Array][] = [
      [this.ur, this.ui, u],
      [this.vr, this.vi, v],
      [this.wr, this.wi, w],
    ];
    for (const [re, im, source] of pairs) {
      re.set(source);
      im.fill(0);
      this.fft.forward(re, im);
    }
    this.projectVector(this.ur, this.ui, this.vr, this.vi, this.wr, this.wi);
    this.started = false;
    this.refreshPhysical();
  }

  /** Brings U, V, W and the vorticity up to date with the spectral state. */
  /** Refreshes U, V, W and the vorticity before they are read directly. */
  sync() {
    this.ensurePhysical();
  }

  private ensurePhysical() {
    if (this.stale) this.refreshPhysical();
  }

  private refreshPhysical() {
    const { fft, ur, ui, vr, vi, wr, wi, U, V, W, Ox, Oy, Oz, orx, oxi, ory, oyi, orz, ozi, kx, ky, kz } = this;
    orx.set(ur);
    oxi.set(ui);
    fft.inverse(orx, oxi);
    U.set(orx);
    ory.set(vr);
    oyi.set(vi);
    fft.inverse(ory, oyi);
    V.set(ory);
    orz.set(wr);
    ozi.set(wi);
    fft.inverse(orz, ozi);
    W.set(orz);
    for (let i = 0; i < this.size; i++) {
      // ω̂ = i(k × û): multiplying by i swaps the parts and negates the new real one.
      const bxR = ky[i] * wr[i] - kz[i] * vr[i];
      const bxI = ky[i] * wi[i] - kz[i] * vi[i];
      const byR = kz[i] * ur[i] - kx[i] * wr[i];
      const byI = kz[i] * ui[i] - kx[i] * wi[i];
      const bzR = kx[i] * vr[i] - ky[i] * ur[i];
      const bzI = kx[i] * vi[i] - ky[i] * ui[i];
      orx[i] = -bxI;
      oxi[i] = bxR;
      ory[i] = -byI;
      oyi[i] = byR;
      orz[i] = -bzI;
      ozi[i] = bzR;
    }
    fft.inverse(orx, oxi);
    Ox.set(orx);
    fft.inverse(ory, oyi);
    Oy.set(ory);
    fft.inverse(orz, ozi);
    Oz.set(orz);
  }

  /**
   * P[−ω×u − χ(u−u_s)/η + f] for the current state, and the shell diagnostics the
   * closure needs. Leaves the result in `into` (six arrays, real and imaginary).
   */
  private residual(into: Float64Array[]) {
    const { size, ur, ui, vr, vi, wr, wi, U, V, W, Ox, Oy, Oz, fft, solid, forcePhysical } = this;
    this.ensurePhysical();
    const eta = solid?.eta ?? 1;
    let penalisation = 0;
    let forcing = 0;
    const rx = this.rx;
    const ry = this.ry;
    const rz = this.rz;
    for (let i = 0; i < size; i++) {
      let ax = -(Oy[i] * W[i] - Oz[i] * V[i]);
      let ay = -(Oz[i] * U[i] - Ox[i] * W[i]);
      let az = -(Ox[i] * V[i] - Oy[i] * U[i]);
      if (solid) {
        const chi = solid.mask[i] / eta;
        if (chi !== 0) {
          const dx = U[i] - solid.velocity[0][i];
          const dy = V[i] - solid.velocity[1][i];
          const dz = W[i] - solid.velocity[2][i];
          ax -= chi * dx;
          ay -= chi * dy;
          az -= chi * dz;
          penalisation += chi * (dx * U[i] + dy * V[i] + dz * W[i]);
        }
      }
      if (forcePhysical) {
        ax += forcePhysical[0][i];
        ay += forcePhysical[1][i];
        az += forcePhysical[2][i];
        forcing += forcePhysical[0][i] * U[i] + forcePhysical[1][i] * V[i] + forcePhysical[2][i] * W[i];
      }
      rx[i] = ax;
      ry[i] = ay;
      rz[i] = az;
    }
    this.penalisationWork = penalisation / size;
    this.forcingWork = forcing / size;
    const [pr, pi2] = [this.orx, this.oxi];
    const [qr, qi] = [this.ory, this.oyi];
    const [sr, si] = [this.orz, this.ozi];
    pr.set(rx);
    pi2.fill(0);
    fft.forward(pr, pi2);
    qr.set(ry);
    qi.fill(0);
    fft.forward(qr, qi);
    sr.set(rz);
    si.fill(0);
    fft.forward(sr, si);
    this.projectVector(pr, pi2, qr, qi, sr, si);
    for (let c = 0; c < 3; c++) {
      into[2 * c].set(c === 0 ? pr : c === 1 ? qr : sr);
      into[2 * c + 1].set(c === 0 ? pi2 : c === 1 ? qi : si);
    }
    // Shell energy and the outward advective flux, for the closure and diagnostics.
    this.shellEnergy.fill(0);
    this.shellFlux.fill(0);
    const norm = 1 / size ** 2;
    for (let i = 0; i < size; i++) {
      if (this.dealias[i] === 0) continue;
      const shell = Math.round(Math.sqrt(this.k2[i]));
      this.shellEnergy[shell] += 0.5 * norm * (ur[i] ** 2 + ui[i] ** 2 + vr[i] ** 2 + vi[i] ** 2 + wr[i] ** 2 + wi[i] ** 2);
      let transfer = ur[i] * into[0][i] + ui[i] * into[1][i] + vr[i] * into[2][i] + vi[i] * into[3][i] + wr[i] * into[4][i] + wi[i] * into[5][i];
      // Only the advective part carries energy across scales; the body force is
      // an input at its own wavenumber, not a transfer.
      if (this.forceHat) {
        transfer -= ur[i] * this.forceHat[0][0][i] + ui[i] * this.forceHat[0][1][i]
          + vr[i] * this.forceHat[1][0][i] + vi[i] * this.forceHat[1][1][i]
          + wr[i] * this.forceHat[2][0][i] + wi[i] * this.forceHat[2][1][i];
      }
      this.shellFlux[shell] -= norm * transfer;
    }
    for (let k = 1; k < this.shellFlux.length; k++) this.shellFlux[k] += this.shellFlux[k - 1];
  }

  /**
   * Exponential Heun (Hochbruck–Ostermann), second order and without history:
   *   a  = e^{Lh}u + hφ₁(Lh)N(u)
   *   u⁺ = e^{Lh}u + h[(φ₁ − φ₂)N(u) + φ₂N(a)]
   * with L = −(νk² + r) per mode, φ₁(z) = (e^z − 1)/z, φ₂(z) = (e^z − 1 − z)/z².
   * Two nonlinear evaluations per step. An Adams–Bashforth variant left a
   * first-order residual in dE/dt = −ν⟨|∇u|²⟩; this scheme does not.
   */
  step(dt: number, forceAt: ((t: number) => [Float64Array, Float64Array, Float64Array]) | null = null) {
    const { hatA, hatB, saved } = this;
    const state = [this.ur, this.ui, this.vr, this.vi, this.wr, this.wi];
    for (let c = 0; c < 6; c++) saved[c].set(state[c]);
    // A time-dependent forcing must be supplied at both stage times.
    if (forceAt) this.setForce(...forceAt(this.time));
    this.residual(hatA);
    this.closure?.prepare(this, dt);
    const rate = this.closure?.damping() ?? this.damping;
    this.exponentialStage(dt, rate, saved, hatA, hatA, 0);
    this.stale = true;
    if (forceAt) this.setForce(...forceAt(this.time + dt));
    this.residual(hatB);
    this.exponentialStage(dt, rate, saved, hatA, hatB, 1);
    this.stale = true;
    this.time += dt;
    this.steps++;
  }

  /**
   * mode 0 is the predictor u ← e^{Lh}u⁰ + hφ₁N₁; mode 1 the corrector
   * u ← e^{Lh}u⁰ + h[(φ₁−φ₂)N₁ + φ₂N₂].
   */
  private exponentialStage(dt: number, rate: Float64Array, base: Float64Array[], n1: Float64Array[], n2: Float64Array[], mode: 0 | 1) {
    const state = [this.ur, this.ui, this.vr, this.vi, this.wr, this.wi];
    for (let c = 0; c < 6; c++) {
      const u = state[c];
      const u0 = base[c];
      const a = n1[c];
      const b = n2[c];
      for (let i = 0; i < u.length; i++) {
        const z = -(this.viscosity * this.k2[i] + rate[i]) * dt;
        const e = Math.exp(z);
        const p1 = Math.abs(z) < 1e-6 ? 1 + z / 2 : (e - 1) / z;
        const p2 = Math.abs(z) < 1e-4 ? 0.5 + z / 6 : (e - 1 - z) / (z * z);
        u[i] = mode === 0 ? e * u0[i] + dt * p1 * a[i] : e * u0[i] + dt * ((p1 - p2) * a[i] + p2 * b[i]);
      }
    }
  }

  /** ½⟨|u|²⟩ from the grid, unambiguous about normalisation. */
  energy() {
    this.ensurePhysical();
    let sum = 0;
    for (let i = 0; i < this.size; i++) sum += this.U[i] ** 2 + this.V[i] ** 2 + this.W[i] ** 2;
    return sum / (2 * this.size);
  }

  /** ½⟨|ω|²⟩ from the grid. */
  enstrophy() {
    this.ensurePhysical();
    let sum = 0;
    for (let i = 0; i < this.size; i++) sum += this.Ox[i] ** 2 + this.Oy[i] ** 2 + this.Oz[i] ** 2;
    return sum / (2 * this.size);
  }

  maxSpeed() {
    this.ensurePhysical();
    let top = 0;
    for (let i = 0; i < this.size; i++) top = Math.max(top, this.U[i] ** 2 + this.V[i] ** 2 + this.W[i] ** 2);
    return Math.sqrt(top);
  }

  /** ⟨|∇u|²⟩ spectrally; equals ⟨|ω|²⟩ for periodic divergence-free fields. */
  gradientSquare() {
    const norm = 1 / this.size ** 2;
    let sum = 0;
    for (let i = 0; i < this.size; i++) {
      sum += this.k2[i] * (this.ur[i] ** 2 + this.ui[i] ** 2 + this.vr[i] ** 2 + this.vi[i] ** 2 + this.wr[i] ** 2 + this.wi[i] ** 2);
    }
    return norm * sum;
  }

  /** ‖∇·u‖/‖u‖, both spectral. */
  divergenceResidual() {
    const { kx, ky, kz, ur, ui, vr, vi, wr, wi, size } = this;
    let div = 0;
    let vel = 0;
    for (let i = 0; i < size; i++) {
      const dr = kx[i] * ur[i] + ky[i] * vr[i] + kz[i] * wr[i];
      const di = kx[i] * ui[i] + ky[i] * vi[i] + kz[i] * wi[i];
      div += dr * dr + di * di;
      vel += ur[i] ** 2 + ui[i] ** 2 + vr[i] ** 2 + vi[i] ** 2 + wr[i] ** 2 + wi[i] ** 2;
    }
    return Math.sqrt(div / Math.max(vel, 1e-300));
  }

  isFinite() {
    return Number.isFinite(this.energy());
  }
}

/** Fixed fractional dissipation A·k^2α: the artificial-viscosity control. */
export class FixedFractional3D implements Closure3D {
  readonly id: string;
  private readonly rate: Float64Array;

  constructor(n: number, cutoff: number, readonly amplitude: number, readonly order: number) {
    this.id = `fixed-${order}`;
    this.rate = new Float64Array(n ** 3);
    for (let z = 0; z < n; z++) {
      for (let y = 0; y < n; y++) {
        for (let x = 0; x < n; x++) {
          const i = (z * n + y) * n + x;
          const ax = x <= n / 2 ? x : x - n;
          const ay = y <= n / 2 ? y : y - n;
          const az = z <= n / 2 ? z : z - n;
          const k2 = ax * ax + ay * ay + az * az;
          this.rate[i] = k2 <= cutoff ** 2 ? amplitude * k2 ** order : 0;
        }
      }
    }
  }

  prepare() {}

  damping() {
    return this.rate;
  }
}

export interface FluxOptions3D {
  /** Inertial range as fractions of the cutoff, [low, high]. */
  range?: [number, number];
  /** Averaging time of the flux measurement in units of the eddy time. */
  memory?: number;
}

/**
 * Flux-balanced fractional dissipation for the three-dimensional energy cascade.
 *
 * Ê(k) is the shell energy and Π(k) the outward nonlinear flux, both measured
 * from the resolved field. Fractional dissipation removes 2A k^2α Ê(k) per unit
 * ln k, so locality fixes the order and the level fixes the amplitude:
 *
 *   Ê ∝ k^−q  ⇒  α = q/2,     A = ε / (2⟨k^2α Ê⟩)
 *
 * A Kolmogorov cascade (q = 5/3) therefore gives α = 5/6 without being told so.
 */
export class FluxBalanced3D implements Closure3D {
  readonly id = 'flux';
  order = 1;
  amplitude = 0;
  flux = 0;
  private readonly rate: Float64Array;
  private readonly shells: number;
  private readonly range: [number, number];
  private readonly memory: number;
  private smoothed = NaN;

  constructor(private readonly solver: Solver3D, options: FluxOptions3D = {}) {
    this.rate = new Float64Array(solver.size);
    this.shells = solver.shellEnergy.length;
    this.range = options.range ?? [0.25, 0.6];
    this.memory = options.memory ?? 4;
  }

  prepare(solver: Solver3D, dt: number) {
    const { shellEnergy, shellFlux, cutoff, k2, dealias } = solver;
    const lo = Math.max(2, Math.round(this.range[0] * cutoff));
    const hi = Math.max(lo + 2, Math.round(this.range[1] * cutoff));
    const points: [number, number][] = [];
    let flux = 0;
    let count = 0;
    for (let k = lo; k <= hi && k < this.shells; k++) {
      if (!(shellEnergy[k] > 0)) continue;
      points.push([Math.log(k), Math.log(shellEnergy[k])]);
      flux += shellFlux[k];
      count++;
    }
    if (count < 3) return;
    // Without a measurable inertial range the fit is noise: the flux and the
    // range energy are both round-off, so their ratio is meaningless. Keep the
    // previous dissipation rather than let a 10^-20 ratio clear the field.
    let total = 0;
    for (let k = 1; k < this.shells; k++) total += shellEnergy[k];
    let inRange = 0;
    for (let k = lo; k <= hi && k < this.shells; k++) inRange += shellEnergy[k];
    if (!(inRange > 1e-8 * total) || !(shellFlux[hi] > 0)) return;
    const n = points.length;
    let sx = 0;
    let sy = 0;
    let sxx = 0;
    let sxy = 0;
    for (const [x, y] of points) {
      sx += x;
      sy += y;
      sxx += x * x;
      sxy += x * y;
    }
    const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    const epsilon = Math.max(0, flux / count);
    const eddyTime = 1 / Math.max(1e-9, Math.sqrt(2 * solver.energy()));
    if (Number.isNaN(this.smoothed)) this.smoothed = epsilon;
    else this.smoothed += (1 - Math.exp(-dt / (this.memory * eddyTime))) * (epsilon - this.smoothed);
    this.flux = this.smoothed;
    this.order = Math.min(3, Math.max(0.25, -slope / 2));
    let moment = 0;
    for (let k = lo; k <= hi && k < this.shells; k++) moment += k ** (2 * this.order) * shellEnergy[k];
    if (!(moment > 0)) return;
    this.amplitude = this.flux / (2 * (moment / count));
    for (let i = 0; i < this.rate.length; i++) {
      this.rate[i] = dealias[i] === 0 ? 0 : this.amplitude * k2[i] ** this.order;
    }
  }

  damping() {
    return this.rate;
  }
}

// --- fields and masks -------------------------------------------------------

const index = (n: number, x: number, y: number, z: number) => (z * n + y) * n + x;
const coordinate = (i: number, n: number) => (2 * Math.PI * i) / n;

/** Taylor–Green vortex: u = sin x cos y cos z, v = −cos x sin y cos z, w = 0. */
export function taylorGreen(n: number, amplitude = 1): [Float64Array, Float64Array, Float64Array] {
  const u = new Float64Array(n ** 3);
  const v = new Float64Array(n ** 3);
  const w = new Float64Array(n ** 3);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) {
        const a = coordinate(x, n);
        const b = coordinate(y, n);
        const c = coordinate(z, n);
        const i = index(n, x, y, z);
        u[i] = amplitude * Math.sin(a) * Math.cos(b) * Math.cos(c);
        v[i] = -amplitude * Math.cos(a) * Math.sin(b) * Math.cos(c);
      }
    }
  }
  return [u, v, w];
}

/**
 * Gaussian hill of height h and width s. The mask is smoothed over `cells` grid
 * spacings: a sharp indicator is not band limited, so χ·u would alias in a
 * pseudo-spectral solver.
 */
/** Two-dimensional Taylor–Green vortex: an exact solution of the 3-D equations, decaying as e^{−2νt}. */
export function taylorGreen2D(n: number, amplitude = 1): [Float64Array, Float64Array, Float64Array] {
  const u = new Float64Array(n ** 3);
  const v = new Float64Array(n ** 3);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      const cy = coordinate(y, n);
      for (let x = 0; x < n; x++) {
        const cx = coordinate(x, n);
        const i = index(n, x, y, z);
        u[i] = amplitude * Math.sin(cx) * Math.cos(cy);
        v[i] = -amplitude * Math.cos(cx) * Math.sin(cy);
      }
    }
  }
  return [u, v, new Float64Array(n ** 3)];
}

export function hillMask(n: number, height: number, width: number, centre = Math.PI, cells = 2): Float64Array {
  const mask = new Float64Array(n ** 3);
  const delta = (cells * 2 * Math.PI) / n;
  for (let z = 0; z < n; z++) {
    const hz = coordinate(z, n);
    for (let y = 0; y < n; y++) {
      const dy = coordinate(y, n) - centre;
      for (let x = 0; x < n; x++) {
        const dx = coordinate(x, n) - centre;
        const top = height * Math.exp(-(dx * dx + dy * dy) / (2 * width * width));
        mask[index(n, x, y, z)] = Math.min(1, Math.max(0, (top - hz) / delta + 0.5));
      }
    }
  }
  return mask;
}

/**
 * Walls at y ≤ y0 and y ≥ y1, so the flow is a channel; the upper lid can move.
 * The mask is smoothed over `cells` spacings for the same reason as the hill.
 */
export function channelSolid(n: number, y0: number, y1: number, eta: number, lidSpeed = 0, cells = 2): Solid {
  const mask = new Float64Array(n ** 3);
  const velocity: [Float64Array, Float64Array, Float64Array] = [new Float64Array(n ** 3), new Float64Array(n ** 3), new Float64Array(n ** 3)];
  const delta = (cells * 2 * Math.PI) / n;
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      const cy = coordinate(y, n);
      const chi = Math.min(1, Math.max(0, Math.max((y0 - cy) / delta + 0.5, (cy - y1) / delta + 0.5)));
      for (let x = 0; x < n; x++) {
        const i = index(n, x, y, z);
        mask[i] = chi;
        velocity[0][i] = chi > 0 && cy >= y1 ? lidSpeed : 0;
      }
    }
  }
  return { mask, velocity, eta };
}

/** An obstacle described only by its mask, with the solid at rest. */
export function maskSolid(n: number, mask: Float64Array, eta: number): Solid {
  return { mask, velocity: [new Float64Array(n ** 3), new Float64Array(n ** 3), new Float64Array(n ** 3)], eta };
}

export { coordinate as gridCoordinate, index as gridIndex };
