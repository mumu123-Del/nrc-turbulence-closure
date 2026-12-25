// Server-side inference for the DA-OCEQ station head. Mirrors weather-sr/wsr/st_assim.py.

export type Num = number | null;
export type Layer = { w: number[][]; b: number[] };
export type Station = {
  id: string; lat: number; lon: number; elev: number; orog: number; lsm: number;
  dist: number[]; nElev: number[]; nLsm: number[]; nOrog: number[]; pairKm: number[][];
};
export type Case = {
  s: number; init: string; lead: number; obs: number; members: number[]; base: number[];
  d0: Num[]; bias: Num[]; ref: { da: number[]; static: number[]; explained: number[] };
};
export type Bundle = {
  oi: Record<"log_l1" | "log_l2" | "mix" | "log_lz" | "log_ls" | "e0" | "e1", number[]>;
  static: Layer[]; da: Layer[]; quantiles: number[];
  stations: Record<string, Station>; cases: Case[];
};

function erf(x: number): number {
  // Numerical Recipes erfc approximation, relative error < 1.2e-7
  const z = Math.abs(x);
  const t = 1 / (1 + 0.5 * z);
  const c = [-1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806, 0.27886807,
    -1.13520398, 1.48851587, -0.82215223, 0.17087277];
  let poly = 0;
  for (let i = c.length - 1; i >= 0; i--) poly = c[i] + t * poly;
  const r = 1 - t * Math.exp(-z * z + poly);
  return x >= 0 ? r : -r;
}

const gelu = (x: number) => 0.5 * x * (1 + erf(x / Math.SQRT2));
const softplus = (x: number) => (x > 30 ? x : Math.log1p(Math.exp(x)));
const clamp = (x: number, lo: number, hi: number) => Math.min(hi, Math.max(lo, x));

function mlp(layers: Layer[], input: number[]): number[] {
  return layers.reduce((v, layer, i) => {
    const out = layer.w.map((row, r) => row.reduce((s, w, c) => s + w * v[c], layer.b[r]));
    return i < layers.length - 1 ? out.map(gelu) : out;
  }, input);
}

/** Solve A x = b for symmetric positive definite A by Cholesky factorisation. */
export function choleskySolve(A: number[][], b: number[]): number[] {
  const n = b.length;
  const L = A.map(() => new Array<number>(n).fill(0));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let s = A[i][j];
      for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
      L[i][j] = i === j ? Math.sqrt(s) : s / L[j][j];
    }
  }
  const x = b.slice();
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < i; k++) x[i] -= L[i][k] * x[k];
    x[i] /= L[i][i];
  }
  for (let i = n - 1; i >= 0; i--) {
    for (let k = i + 1; k < n; k++) x[i] -= L[k][i] * x[k];
    x[i] /= L[i][i];
  }
  return x;
}

function assimilate(bundle: Bundle, st: Station, channels: Num[][]) {
  const est: number[] = [];
  const explained: number[] = [];
  const oi = bundle.oi;
  channels.forEach((values, c) => {
    for (let m = 0; m < 2; m++) {
      const p = c * 2 + m;
      const a = 1 / (1 + Math.exp(-oi.mix[p]));
      const L1 = Math.exp(oi.log_l1[p]), L2 = Math.exp(oi.log_l2[p]);
      const Lz = Math.exp(oi.log_lz[p]), Ls = Math.exp(oi.log_ls[p]);
      const matern = (km: number, len: number) => {
        const r = (Math.sqrt(3) * km) / len;
        return (1 + r) * Math.exp(-r);
      };
      const kernel = (km: number, dz: number, dl: number) =>
        (a * matern(km, L1) + (1 - a) * matern(km, L2)) * Math.exp(-dz / Lz - dl / Ls);
      const ok = values.map((v) => (v === null ? 0 : 1));
      const y = values.map((v) => (v ?? 0) / 3);
      const C = values.map((_, i) =>
        values.map((__, j) => {
          let v = kernel(st.pairKm[i][j], Math.abs(st.nElev[i] - st.nElev[j]), Math.abs(st.nLsm[i] - st.nLsm[j])) * ok[i] * ok[j];
          if (i === j) {
            const rough = Math.abs(st.nOrog[i] - st.nElev[i]) / 500;
            const noise = softplus(oi.e0[p] + oi.e1[p] * rough) + 1e-3;
            v += noise * ok[i] + (1 - ok[i]) + 1e-4;
          }
          return v;
        }),
      );
      const cq = values.map((_, i) =>
        kernel(st.dist[i], Math.abs(st.nElev[i] - st.elev), Math.abs(st.nLsm[i] - st.lsm)) * ok[i]);
      const w = choleskySolve(C, cq);
      est.push(w.reduce((s, wi, i) => s + wi * y[i], 0));
      explained.push(clamp(w.reduce((s, wi, i) => s + wi * cq[i], 0), 0, 1));
    }
  });
  return { est, explained };
}

function applyHead(members: number[], q: number[], shift: number, scale: number, tau: number) {
  const mean = members.reduce((a, b) => a + b, 0) / members.length;
  const order = members.map((_, i) => i).sort((i, j) => members[i] - members[j]);
  const rank = new Array<number>(members.length);
  order.forEach((member, r) => (rank[member] = r));
  return members.map((x, i) => mean + shift + scale * (x - mean) + tau * q[rank[i]]);
}

/** Fair (ensemble-size unbiased) CRPS. */
export function fairCrps(x: number[], y: number) {
  const M = x.length;
  const sorted = [...x].sort((a, b) => a - b);
  const spread = sorted.reduce((s, v, i) => s + v * (2 * i - M + 1), 0) / (M * (M - 1));
  return sorted.reduce((s, v) => s + Math.abs(v - y), 0) / M - spread;
}

/** radiusKm > 0 silences every neighbour closer than the radius (a simulated data void). */
export function infer(bundle: Bundle, c: Case, radiusKm: number) {
  const st = bundle.stations[String(c.s)];
  const silence = (v: Num[]) => v.map((x, i) => (st.dist[i] < radiusKm ? null : x));
  const [s0, s1, s2] = mlp(bundle.static, c.base);
  const shift0 = s0, scale0 = Math.exp(clamp(s1, -2, 1.5)), tau0 = softplus(s2);
  const { est, explained } = assimilate(bundle, st, [silence(c.d0), silence(c.bias)]);
  const trust = Math.max(...explained);
  const out = mlp(bundle.da, [...c.base, ...est, ...explained, ...est.map((e, i) => e * explained[i])]);
  const n = est.length;
  const shift = shift0 + 3 * est.reduce((s, e, i) => s + (out[i] + 0.25) * e, 0) + trust * out[n];
  const scale = scale0 * Math.exp(trust * clamp(out[n + 1], -2, 1.5));
  const tau = tau0 * Math.exp(trust * clamp(out[n + 2], -3, 3));
  return {
    raw: c.members,
    static: applyHead(c.members, bundle.quantiles, shift0, scale0, tau0),
    da: applyHead(c.members, bundle.quantiles, shift, scale, tau),
    explained: trust,
    used: st.dist.filter((d, i) => d >= radiusKm && (c.d0[i] !== null || c.bias[i] !== null)).length,
    nearestKm: Math.min(...st.dist.filter((d, i) => d >= radiusKm && (c.d0[i] !== null || c.bias[i] !== null))),
  };
}
