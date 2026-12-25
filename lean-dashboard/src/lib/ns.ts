/**
 * Galerkin Navier–Stokes on T³ = [0,2π]³, modes with max|k_i| ≤ N, k ≠ 0:
 *   ∂t u_p = -ν|p|² u_p - i Σ_q (p·u_q) P_p u_{p-q}
 * This is the finite system covered by `NS.gevrey_apriori` in the Lean development.
 */
export const LAMBDA = 47 / 125;
export const FAMILIES = ["random", "taylor-green", "shear"] as const;
export type Family = (typeof FAMILIES)[number];
export type Sample = { t: number; plain: number; weighted: number | null; radius: number | null };
export type Result = {
  family: Family;
  ratio: number;
  viscosity: number;
  seed: number;
  x0: number;
  gap: number;
  bound: number | null;
  nonlinearRatio: number;
  modes: number;
  samples: Sample[];
};

const N = 3;
const STEPS = 80;

type Vec = [number, number, number];

const wave: Vec[] = [];
for (let x = -N; x <= N; x++)
  for (let y = -N; y <= N; y++)
    for (let z = -N; z <= N; z++) if (x || y || z) wave.push([x, y, z]);
const M = wave.length;
const len = wave.map((k) => Math.hypot(...k));
const index = new Map(wave.map((k, i) => [k.join(), i]));
// pairs[p][q] = index of p - q, or -1 when it leaves the box (or is zero)
const pairs = wave.map((p) =>
  Int16Array.from(wave, (q) => index.get([p[0] - q[0], p[1] - q[1], p[2] - q[2]].join()) ?? -1),
);

/** state layout: 6 numbers per mode, (re x,y,z, im x,y,z) */
function nonlinearity(u: Float64Array, out: Float64Array) {
  for (let p = 0; p < M; p++) {
    const [px, py, pz] = wave[p];
    let ax = 0, ay = 0, az = 0, bx = 0, by = 0, bz = 0;
    const row = pairs[p];
    for (let q = 0; q < M; q++) {
      const r = row[q];
      if (r < 0) continue;
      const i = 6 * q, j = 6 * r;
      const cr = px * u[i] + py * u[i + 1] + pz * u[i + 2];
      const ci = px * u[i + 3] + py * u[i + 4] + pz * u[i + 5];
      ax += cr * u[j] - ci * u[j + 3];
      ay += cr * u[j + 1] - ci * u[j + 4];
      az += cr * u[j + 2] - ci * u[j + 5];
      bx += cr * u[j + 3] + ci * u[j];
      by += cr * u[j + 4] + ci * u[j + 1];
      bz += cr * u[j + 5] + ci * u[j + 2];
    }
    const k2 = px * px + py * py + pz * pz;
    const a = (ax * px + ay * py + az * pz) / k2;
    const b = (bx * px + by * py + bz * pz) / k2;
    out.set([ax - a * px, ay - a * py, az - a * pz, bx - b * px, by - b * py, bz - b * pz], 6 * p);
  }
}

/** right-hand side without viscosity: -i N(u) */
function forcing(u: Float64Array, out: Float64Array, work: Float64Array) {
  nonlinearity(u, work);
  for (let i = 0; i < 6 * M; i += 6)
    for (let c = 0; c < 3; c++) {
      out[i + c] = work[i + c + 3];
      out[i + c + 3] = -work[i + c];
    }
}

const size = (u: Float64Array, p: number) => {
  let s = 0;
  for (let c = 0; c < 6; c++) s += u[6 * p + c] ** 2;
  return Math.sqrt(s);
};

function rng(seed: number) {
  let s = seed >>> 0 || 1;
  return () => {
    s ^= s << 13; s >>>= 0;
    s ^= s >>> 17;
    s ^= s << 5; s >>>= 0;
    return s / 4294967296;
  };
}

/** real, divergence-free datum: each mode k comes with -k carrying the conjugate amplitude */
function datum(family: Family, seed: number) {
  const u = new Float64Array(6 * M);
  const add = (k: Vec, re: Vec, im: Vec) => {
    const k2 = k[0] ** 2 + k[1] ** 2 + k[2] ** 2;
    const project = (v: Vec) => {
      const d = (v[0] * k[0] + v[1] * k[1] + v[2] * k[2]) / k2;
      return v.map((x, i) => x - d * k[i]);
    };
    const a = project(re), b = project(im);
    u.set([...a, ...b], 6 * index.get(k.join())!);
    u.set([...a, ...b.map((x) => -x)], 6 * index.get(k.map((x) => 0 - x).join())!);
  };
  if (family === "shear") add([1, 0, 0], [0, 1, 0], [0, 0, 0]);
  else if (family === "taylor-green") {
    for (const sy of [1, -1])
      for (const sz of [1, -1]) add([1, sy, sz], [0, 0, 0], [-1 / 8, sy / 8, 0]);
  } else {
    const r = rng(seed);
    const g = (): Vec => [2 * r() - 1, 2 * r() - 1, 2 * r() - 1];
    for (let x = 0; x <= 1; x++)
      for (let y = -1; y <= 1; y++)
        for (let z = -1; z <= 1; z++)
          if (x > 0 || y > 0 || (y === 0 && z > 0)) add([x, y, z], g(), g());
  }
  return u;
}

export function evaluate(family: Family, ratio: number, viscosity: number, seed: number): Result {
  const u = datum(family, seed);
  let raw = 0;
  for (let p = 0; p < M; p++) raw += size(u, p) / len[p];
  const scale = (ratio * viscosity) / raw;
  for (let i = 0; i < u.length; i++) u[i] *= scale;
  const x0 = ratio * viscosity;
  const gap = viscosity - LAMBDA * x0;
  const applies = gap > 0;

  const work = new Float64Array(6 * M);
  nonlinearity(u, work);
  let num = 0, y = 0;
  for (let p = 0; p < M; p++) {
    num += size(work, p) / len[p];
    y += size(u, p) * len[p];
  }

  const T = 2 / viscosity;
  const dt = T / STEPS;
  const k1 = new Float64Array(6 * M), k2 = new Float64Array(6 * M), mid = new Float64Array(6 * M);
  const samples: Sample[] = [];
  const record = (t: number) => {
    const radius = applies ? (gap / (2 * Math.sqrt(viscosity))) * Math.sqrt(t) : null;
    let plain = 0, weighted = 0;
    for (let p = 0; p < M; p++) {
      const a = size(u, p) / len[p];
      plain += a;
      if (radius !== null) weighted += Math.exp(radius * len[p]) * a;
    }
    samples.push({ t, plain, weighted: radius === null ? null : weighted, radius });
  };
  record(0);
  // Heun scheme with the exact viscous integrating factor
  const decay = len.map((k) => Math.exp(-viscosity * k * k * dt));
  for (let n = 1; n <= STEPS; n++) {
    forcing(u, k1, work);
    for (let i = 0; i < u.length; i++) mid[i] = decay[(i / 6) | 0] * (u[i] + dt * k1[i]);
    forcing(mid, k2, work);
    for (let i = 0; i < u.length; i++) {
      const e = decay[(i / 6) | 0];
      u[i] = e * u[i] + (dt / 2) * (e * k1[i] + k2[i]);
    }
    if (u.some((v) => !Number.isFinite(v) || Math.abs(v) > 1e8))
      throw new Error("数值积分不稳定：请降低 ‖u₀‖₋₁/ν");
    record(n * dt);
  }
  return {
    family, ratio, viscosity, seed, x0, gap,
    bound: applies ? x0 * Math.exp(gap / (8 * viscosity)) : null,
    nonlinearRatio: num / (x0 * y),
    modes: M,
    samples,
  };
}
