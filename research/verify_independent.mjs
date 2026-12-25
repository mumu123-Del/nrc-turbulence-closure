// Independent re-derivation of a certificate: no FFT, direct convolution, no shared code with certify.cpp,
// and a cruder (Frobenius) operator-norm bound.  Usage: node verify_independent.mjs [amp=3] [N=7] [h=0.005]
// Also checks the two inequalities of the theorem on random fields.  Exit 0 = everything holds.
const amp = Number(process.argv[2] ?? 3);
const N = Number(process.argv[3] ?? 7);
const h = Number(process.argv[4] ?? 0.005);
const M = 8, nu = 1, Ycap = 0.1, kappa = 0.999 * nu - Ycap;
const W = 2 * N + 1, NC = W ** 3, W2 = 4 * N + 1;
const id = (x, y, z) => ((x + N) * W + (y + N)) * W + (z + N);
const id2 = (x, y, z) => ((x + 2 * N) * W2 + (y + 2 * N)) * W2 + (z + 2 * N);
const K = [];
for (let x = -N; x <= N; x++) for (let y = -N; y <= N; y++) for (let z = -N; z <= N; z++) K.push([x, y, z]);

// a field is Float64Array(6*NC): per mode (re0, im0, re1, im1, re2, im2)
const mag = (f, i) => Math.hypot(f[6 * i], f[6 * i + 1], f[6 * i + 2], f[6 * i + 3], f[6 * i + 4], f[6 * i + 5]);
function norm(f, s) {
  let t = 0;
  for (let i = 0; i < NC; i++) {
    const [x, y, z] = K[i], l = Math.hypot(x, y, z);
    if (l) t += l ** s * mag(f, i);
  }
  return t;
}
const support = (f) => { const r = []; for (let i = 0; i < NC; i++) if (mag(f, i) > 0) r.push(i); return r; };

// acc[k] += sum_{p+q=k} i (u_p . q) v_q   (unprojected), k in the 2N cube
function convolve(acc, u, su, v, sv) {
  for (const i of su) {
    const [px, py, pz] = K[i], o = 6 * i;
    for (const j of sv) {
      const [qx, qy, qz] = K[j];
      const re = u[o] * qx + u[o + 2] * qy + u[o + 4] * qz;
      const im = u[o + 1] * qx + u[o + 3] * qy + u[o + 5] * qz;
      if (re === 0 && im === 0) continue;
      const r = 6 * id2(px + qx, py + qy, pz + qz), s = 6 * j;
      for (let c = 0; c < 6; c += 2) {
        // i * (re + i im) * (v_re + i v_im)
        acc[r + c] += -(re * v[s + c + 1] + im * v[s + c]);
        acc[r + c + 1] += re * v[s + c] - im * v[s + c + 1];
      }
    }
  }
}
function project(b, o, k) {
  const k2 = k[0] ** 2 + k[1] ** 2 + k[2] ** 2;
  for (let p = 0; p < 2; p++) {
    const d = (b[o + p] * k[0] + b[o + 2 + p] * k[1] + b[o + 4 + p] * k[2]) / k2;
    for (let c = 0; c < 3; c++) b[o + 2 * c + p] -= d * k[c];
  }
}

// Frobenius norm of P_k [ (a.khat) I + a khat^T ] P_q  >= its operator norm
function blockBound(a, o, k, q) {
  const kl = Math.hypot(...k), ql = Math.hypot(...q);
  const kh = k.map((v) => v / kl), qh = q.map((v) => v / ql);
  let total = 0;
  const ak = [0, 1].map((p) => a[o + p] * kh[0] + a[o + 2 + p] * kh[1] + a[o + 4 + p] * kh[2]);
  for (let col = 0; col < 3; col++) {
    const e = [0, 0, 0].map((_, r) => (r === col ? 1 : 0) - qh[r] * qh[col]); // P_q e_col
    const ke = kh[0] * e[0] + kh[1] * e[1] + kh[2] * e[2];
    for (let p = 0; p < 2; p++) {
      const w = [0, 1, 2].map((r) => ak[p] * e[r] + a[o + 2 * r + p] * ke);
      const d = w[0] * kh[0] + w[1] * kh[1] + w[2] * kh[2];
      for (let r = 0; r < 3; r++) total += (w[r] - d * kh[r]) ** 2;
    }
  }
  return Math.sqrt(total);
}
function columnSum(v, sv, q) {
  let s = 0;
  for (const i of sv) {
    const k = [K[i][0] + q[0], K[i][1] + q[1], K[i][2] + q[2]];
    if (k[0] || k[1] || k[2]) s += blockBound(v, 6 * i, k, q);
  }
  return s;
}

// ---- 1. the inequalities behind the theorem, on random divergence-free fields ----
let seed = 7;
const rnd = () => ((seed = (seed * 48271) % 2147483647) / 2147483647) * 2 - 1;
function randomField(R) {
  const f = new Float64Array(6 * NC);
  for (let i = 0; i < NC; i++) {
    const k = K[i];
    if (Math.max(...k.map(Math.abs)) > R || !(k[0] || k[1] || k[2])) continue;
    for (let c = 0; c < 6; c++) f[6 * i + c] = rnd() / (k[0] ** 2 + k[1] ** 2 + k[2] ** 2);
    project(f, 6 * i, k);
  }
  return f;
}
function chiMinus1OfB(acc) {
  let t = 0;
  for (let x = -2 * N; x <= 2 * N; x++) for (let y = -2 * N; y <= 2 * N; y++) for (let z = -2 * N; z <= 2 * N; z++) {
    if (!(x || y || z)) continue;
    const o = 6 * id2(x, y, z);
    project(acc, o, [x, y, z]);
    t += Math.hypot(acc[o], acc[o + 1], acc[o + 2], acc[o + 3], acc[o + 4], acc[o + 5]) / Math.hypot(x, y, z);
  }
  return t;
}
let worstQuad = 0, worstLin = 0;
for (let trial = 0; trial < 20; trial++) {
  const v = randomField(1 + (trial % 2)), w = randomField(1 + ((trial >> 1) % 2));
  const sv = support(v), sw = support(w);
  const ww = new Float64Array(6 * W2 ** 3);
  convolve(ww, w, sw, w, sw);
  worstQuad = Math.max(worstQuad, chiMinus1OfB(ww) / norm(w, 0) ** 2);
  const lin = new Float64Array(6 * W2 ** 3);
  convolve(lin, v, sv, w, sw);
  convolve(lin, w, sw, v, sv);
  let bound = 0;
  for (const j of sw) bound += mag(w, j) * columnSum(v, sv, K[j]); // = sum |q|^-1 |w_q| |q| S(q)
  worstLin = Math.max(worstLin, chiMinus1OfB(lin) / bound);
}
console.log(`lemma: max ||B(w,w)||_-1 / ||w||_0^2 = ${worstQuad.toFixed(4)} (must be <= 1)`);
console.log(`lemma: max linear term / column bound   = ${worstLin.toFixed(4)} (must be <= 1)`);
if (worstQuad > 1 || worstLin > 1) process.exit(1);

// ---- 2. recompute the Taylor-Green certificate ----
let v = new Float64Array(6 * NC);
for (const sx of [-1, 1]) for (const sy of [-1, 1]) for (const sz of [-1, 1]) {
  const o = 6 * id(sx, sy, sz);
  v[o + 1] = (-sx * amp) / 8;
  v[o + 3] = (sy * amp) / 8;
}
let t = 0, y = 0, Lambda = 0;
while (true) {
  const m1 = norm(v, -1);
  if (m1 + y < nu * (1 - 1e-9)) break;
  if (t > 4) { console.log("not certified: time limit"); process.exit(2); }
  const c = [v], sup = [], X0 = [];
  let rhoTail = 0, round = 0;
  for (let m = 0; m < M; m++) {
    sup[m] = support(c[m]);
    X0[m] = norm(c[m], 0);
    const acc = new Float64Array(6 * W2 ** 3);
    for (let a = 0; a <= m; a++) convolve(acc, c[a], sup[a], c[m - a], sup[m - a]);
    const next = new Float64Array(6 * NC);
    for (let x = -2 * N; x <= 2 * N; x++) for (let yy = -2 * N; yy <= 2 * N; yy++) for (let z = -2 * N; z <= 2 * N; z++) {
      if (!(x || yy || z)) continue;
      const o = 6 * id2(x, yy, z), k = [x, yy, z];
      project(acc, o, k);
      const b = Math.hypot(acc[o], acc[o + 1], acc[o + 2], acc[o + 3], acc[o + 4], acc[o + 5]);
      if (Math.max(Math.abs(x), Math.abs(yy), Math.abs(z)) > N) rhoTail += (b / Math.hypot(...k)) * (m >= 0 ? 1 : 0);
      else {
        const i = id(x, yy, z), k2 = x * x + yy * yy + z * z;
        for (let d = 0; d < 6; d++) next[6 * i + d] = -(h / (m + 1)) * (nu * k2 * c[m][6 * i + d] + acc[o + d]);
      }
    }
    round += 1e-13 * (norm(c[m], 1) + X0[m] / h + X0[m] ** 2) * NC;
    c.push(next);
  }
  X0[M] = norm(c[M], 0);
  let rho = rhoTail + round + nu * norm(c[M], 1);
  for (let a = 0; a <= M; a++) for (let b = 0; b <= M; b++) if (a + b >= M) rho += X0[a] * X0[b];

  const higher = X0.slice(1).reduce((s, x) => s + x, 0);
  const Q = Math.ceil((Math.SQRT2 * (X0[0] + higher)) / kappa) + 1;
  const s0 = support(v);
  let mu = 0;
  for (let x = 0; x <= Q; x++) for (let yy = -Q; yy <= Q; yy++) for (let z = -Q; z <= Q; z++) {
    if (x === 0 && (yy < 0 || (yy === 0 && z <= 0))) continue;
    const l = Math.hypot(x, yy, z);
    if (l > Q) continue;
    // Frobenius bound of a sum <= sum of bounds; higher Taylor terms use ||block|| <= sqrt(2)|a|, here 2|a|
    if (l * (2 * (X0[0] + higher)) - kappa * l * l <= mu) continue;
    mu = Math.max(mu, l * (columnSum(v, s0, [x, yy, z]) + 2 * higher) - kappa * l * l);
  }
  y = Math.exp(mu * h) * (y + rho * h) + 1e-12;
  Lambda += mu * h;
  if (!(y < Ycap)) { console.log(`not certified: error bound ${y} at t=${t}`); process.exit(2); }
  const nx = new Float64Array(6 * NC);
  for (let m = M; m >= 0; m--) for (let d = 0; d < 6 * NC; d++) nx[d] += c[m][d];
  v = nx;
  t += h;
}
console.log(JSON.stringify({ certified: true, ic: "tg", amp, N, h, T: +t.toFixed(6), vT_chi_m1: norm(v, -1), error_bound: y, Lambda }));
