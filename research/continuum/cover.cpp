// Uniform-in-amplitude global-regularity certificates for 3D Navier-Stokes (nu = 1),
// Taylor-Green data A*(sin x cos y cos z, -cos x sin y cos z, 0).  See PROOF.md.
//
// Symmetry class: u_x = sum a_k S C C, u_y = sum b_k C S C, u_z = sum c_k C C S,  k in N^3.
// In this class ||u||_s := sum_{k in N^3} |k|^s |(a,b,c)_k|  equals the Fourier l^1 norm.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <string>
#include <vector>
using std::vector;
typedef vector<double> Vec;
static const double U = 1.1102230246251565e-16;   // unit roundoff
static const double YCAP = 0.05;                   // bootstrap bound Y < 2 nu
static const double EPSV = 0.001;                 // viscosity fraction kept for integrability

// ---------------------------------------------------------------- transforms
struct Mat { int r, c; Vec t; };                   // stored transposed: t[c*r + row]
static void apply(const Mat& M, const double* in, double* out, int outer, int inner) {
  // out[o][row][i] = sum_c M[row][c] in[o][c][i]
  const int r = M.r, c = M.c;
  memset(out, 0, sizeof(double) * (size_t)outer * r * inner);
  for (int o = 0; o < outer; ++o) {
    if (inner == 1) {
      double* __restrict y = out + (size_t)o * r;
      for (int j = 0; j < c; ++j) {
        const double a = in[(size_t)o * c + j];
        const double* __restrict m = &M.t[(size_t)j * r];
        for (int i = 0; i < r; ++i) y[i] += a * m[i];
      }
    } else {
      for (int j = 0; j < c; ++j) {
        const double* __restrict x = in + ((size_t)o * c + j) * inner;
        for (int i = 0; i < r; ++i) {
          const double a = M.t[(size_t)j * r + i];
          double* __restrict y = out + ((size_t)o * r + i) * inner;
          for (int q = 0; q < inner; ++q) y[q] += a * x[q];
        }
      }
    }
  }
}

struct Grid {
  int N, n, H, K;          // modes 0..N (n=N+1), H midpoint nodes, product degrees 0..2N (K=2N+1)
  Mat sc, ss, ac, as;      // synthesis / analysis, cos and sin
  Vec w1, w2;
  explicit Grid(int N_) : N(N_), n(N_ + 1), H(2 * N_ + 2), K(2 * N_ + 1) {
    auto make = [&](int r, int c) { Mat m{r, c, Vec((size_t)r * c)}; return m; };
    sc = make(H, n); ss = make(H, n); ac = make(K, H); as = make(K, H);
    for (int j = 0; j < H; ++j) {
      const double x = M_PI * (j + 0.5) / H;
      for (int k = 0; k < n; ++k) { sc.t[(size_t)k * H + j] = cos(k * x); ss.t[(size_t)k * H + j] = sin(k * x); }
      for (int k = 0; k < K; ++k) {
        ac.t[(size_t)j * K + k] = (k ? 2.0 : 1.0) / H * cos(k * x);
        as.t[(size_t)j * K + k] = k ? 2.0 / H * sin(k * x) : 0.0;
      }
    }
    w1.resize((size_t)H * H * H); w2.resize((size_t)H * H * H);
  }
  void synth(const double* coef, double* phys, bool sx, bool sy, bool sz) {
    apply(sz ? ss : sc, coef, w1.data(), n * n, 1);
    apply(sy ? ss : sc, w1.data(), w2.data(), n, H);
    apply(sx ? ss : sc, w2.data(), phys, 1, H * H);
  }
  void anal(const double* phys, double* coef, bool sx, bool sy, bool sz) {
    apply(sz ? as : ac, phys, w1.data(), H * H, 1);
    apply(sy ? as : ac, w1.data(), w2.data(), H, K);
    apply(sx ? as : ac, w2.data(), coef, 1, K * K);
  }
};

// ---------------------------------------------------------------- fields
struct Field { Vec c[3]; };
static Field zeroField(int sz) { Field f; for (auto& v : f.c) v.assign(sz, 0.0); return f; }
static double norm_s(const Field& f, int n, int s) {
  double r = 0;
  for (int i = 0, id = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k, ++id) {
    const double m = std::sqrt(f.c[0][id] * f.c[0][id] + f.c[1][id] * f.c[1][id] + f.c[2][id] * f.c[2][id]);
    if (m == 0) continue;
    const double k2 = i * i + j * j + k * k, kk = std::sqrt(k2);
    r += s == 0 ? m : s == 1 ? m * kk : m / kk;
  }
  return r;
}

// projected divergence of the symmetric tensor T (xx,yy,zz,xy,xz,yz); inside part -> out, outside -> norm
static double project(const Grid& g, const vector<Vec>& T, Field& out) {
  const int K = g.K, N = g.N, n = g.n;
  double outside = 0;
  for (int i = 0, id = 0; i < K; ++i) for (int j = 0; j < K; ++j) for (int k = 0; k < K; ++k, ++id) {
    const int k2 = i * i + j * j + k * k;
    double a = i ? -i * T[0][id] + j * T[3][id] + k * T[4][id] : 0;
    double b = j ? i * T[3][id] - j * T[1][id] + k * T[5][id] : 0;
    double c = k ? i * T[4][id] + j * T[5][id] - k * T[2][id] : 0;
    if (k2) { const double d = (i * a + j * b + k * c) / k2; a -= d * i; b -= d * j; c -= d * k; }
    if (i <= N && j <= N && k <= N) {
      const int o = (i * n + j) * n + k;
      out.c[0][o] = a; out.c[1][o] = b; out.c[2][o] = c;
    } else outside += std::sqrt(a * a + b * b + c * c) / std::sqrt((double)k2);
  }
  return outside;
}

// ---------------------------------------------------------------- column norms of the linearisation
struct Mode { int p[3]; double v[3]; double mag; };
static void fourierModes(const Field& f, int n, double tailMax, vector<Mode>& out, double& tail) {
  vector<Mode> all;
  for (int i = 0, id = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k, ++id) {
    const double a = f.c[0][id], b = f.c[1][id], c = f.c[2][id], m = std::sqrt(a * a + b * b + c * c);
    if (m == 0) continue;
    const int mult = (i ? 2 : 1) * (j ? 2 : 1) * (k ? 2 : 1);
    for (int s = 0; s < 8; ++s) {
      if ((!i && (s & 1)) || (!j && (s & 2)) || (!k && (s & 4))) continue;
      const int x = s & 1 ? -1 : 1, y = s & 2 ? -1 : 1, z = s & 4 ? -1 : 1;
      all.push_back({{x * i, y * j, z * k}, {x * a / mult, y * b / mult, z * c / mult}, m / mult});
    }
  }
  std::sort(all.begin(), all.end(), [](const Mode& a, const Mode& b) { return a.mag < b.mag; });
  tail = 0; size_t s = 0;
  while (s < all.size() && tail + all[s].mag <= tailMax) tail += all[s++].mag;
  out.assign(all.begin() + s, all.end());
}

// Upper bound for || L_v e_q ||_{-1} over unit symmetric e_q (without the dropped tail).
struct Column {
  int N; vector<double> B; vector<int> touched; vector<char> mark; int dim = 0;
  explicit Column(int N_) : N(N_) {}
  double eval(const int q[3], const vector<Mode>& modes) {
    int lo[3], len[3];
    for (int d = 0; d < 3; ++d) { lo[d] = std::max(0, q[d] - N); len[d] = q[d] + N - lo[d] + 1; }
    const size_t vol = (size_t)len[0] * len[1] * len[2];
    if (mark.size() < vol) { mark.assign(vol, 0); B.resize(vol * 6); }
    touched.clear();
    // orthonormal polarisations W with W.q = 0 and W_i = 0 whenever q_i = 0
    double E[2][3] = {{0}}; int r = 0;
    int nz = (q[0] > 0) + (q[1] > 0) + (q[2] > 0);
    if (nz == 2) {
      int i = q[0] ? 0 : 1, j = q[2] ? 2 : 1; const double h = std::hypot((double)q[i], (double)q[j]);
      E[0][i] = -q[j] / h; E[0][j] = q[i] / h; r = 1;
    } else {
      const double h = std::hypot((double)q[0], (double)q[1]), Q = std::sqrt((double)(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]));
      E[0][0] = -q[1] / h; E[0][1] = q[0] / h;
      E[1][0] = -q[2] * q[0] / (h * Q); E[1][1] = -q[2] * q[1] / (h * Q); E[1][2] = h / Q; r = 2;
    }
    const int mq = 1 << nz;
    for (int s = 0; s < 8; ++s) {
      if ((!q[0] && (s & 1)) || (!q[1] && (s & 2)) || (!q[2] && (s & 4))) continue;
      const int sg[3] = {s & 1 ? -1 : 1, s & 2 ? -1 : 1, s & 4 ? -1 : 1};
      const int sq[3] = {sg[0] * q[0], sg[1] * q[1], sg[2] * q[2]};
      double w[2][3];
      for (int c = 0; c < 2; ++c) for (int d = 0; d < 3; ++d) w[c][d] = sg[d] * E[c][d];
      for (const Mode& m : modes) {
        const int k0 = sq[0] + m.p[0], k1 = sq[1] + m.p[1], k2 = sq[2] + m.p[2];
        if ((k0 | k1 | k2) < 0) continue;
        const int kk = k0 * k0 + k1 * k1 + k2 * k2;
        if (!kk) continue;
        const size_t id = ((size_t)(k0 - lo[0]) * len[1] + (k1 - lo[1])) * len[2] + (k2 - lo[2]);
        double* b = &B[id * 6];
        if (!mark[id]) { mark[id] = 1; touched.push_back((int)id); memset(b, 0, 48); }
        const double vk = m.v[0] * k0 + m.v[1] * k1 + m.v[2] * k2;   // v.k ; the 1/|k| cancels |k|
        for (int c = 0; c < r; ++c) {
          const double kw = w[c][0] * k0 + w[c][1] * k1 + w[c][2] * k2;
          for (int d = 0; d < 3; ++d) b[c * 3 + d] += vk * w[c][d] + m.v[d] * kw;
        }
      }
    }
    double total = 0;
    for (int id : touched) {
      mark[id] = 0;
      const int k[3] = {lo[0] + id / (len[1] * len[2]), lo[1] + (id / len[2]) % len[1], lo[2] + id % len[2]};
      const double kk = (double)k[0]*k[0] + (double)k[1]*k[1] + (double)k[2]*k[2];
      double* b = &B[(size_t)id * 6];
      for (int c = 0; c < r; ++c) {           // Leray projection, then divide by |k|
        const double d = (b[c*3]*k[0] + b[c*3+1]*k[1] + b[c*3+2]*k[2]) / kk;
        for (int e = 0; e < 3; ++e) b[c*3+e] -= d * k[e];
      }
      const double g11 = b[0]*b[0] + b[1]*b[1] + b[2]*b[2];
      double s2 = g11;
      if (r == 2) {
        const double g22 = b[3]*b[3] + b[4]*b[4] + b[5]*b[5], g12 = b[0]*b[3] + b[1]*b[4] + b[2]*b[5];
        s2 = 0.5 * (g11 + g22) + std::sqrt(0.25 * (g11 - g22) * (g11 - g22) + g12 * g12);
      }
      const int mk = (k[0] ? 2 : 1) * (k[1] ? 2 : 1) * (k[2] ? 2 : 1);
      total += mk * std::sqrt(s2 / kk);
    }
    return total / mq * (1 + 1e-9);
  }
};

struct SupTracker {
  struct Q { int q[3]; double a, val, D; bool has; };
  vector<Q> qs; int R = 0; double D = 0; long evals = 0;
  Column col;
  explicit SupTracker(int N) : col(N) {}
  void grow(int R2) {
    if (R2 <= R) return;
    for (int i = 0; i <= R2; ++i) for (int j = 0; j <= R2; ++j) for (int k = 0; k <= R2; ++k) {
      if ((i > 0) + (j > 0) + (k > 0) < 2) continue;
      const int s = i*i + j*j + k*k;
      if (s > R2 * R2 || (R > 0 && s <= R * R)) continue;
      qs.push_back({{i, j, k}, std::sqrt((double)s), 0, 0, false});
    }
    R = R2;
  }
  // bound on sup_q [ |q| (T_v(q) + extra) - c |q|^2 ]_+ where V = ||v||_0.
  // Symmetrised Leray estimate: |P_k[(a.k)b + (b.k)a]| <= |k||a||b|, hence T_v(q) <= ||v||_0.
  double sup(const Field& v, int n, double V, double extra, double c) {
    grow((int)std::ceil((V + extra) / c) + 1);
    vector<std::pair<double, int>> cand;
    double rest = 0;
    for (size_t i = 0; i < qs.size(); ++i) {
      const Q& q = qs[i];
      const double base = q.has ? std::min(V, q.val + (D - q.D)) : V;
      const double u = q.a * (base + extra) - c * q.a * q.a;
      if (u > 0) cand.push_back({u, (int)i});
    }
    if (cand.empty()) return 0;
    std::sort(cand.rbegin(), cand.rend());
    vector<Mode> modes; double tail = 0; bool built = false;
    double best = 0;
    for (auto& cd : cand) {
      if (cd.first <= std::max(best, rest) + 0.25) { rest = std::max(rest, cd.first); break; }
      if (!built) { fourierModes(v, n, 0.004 * V / (1 + V / 4), modes, tail); built = true; }
      Q& q = qs[cd.second];
      q.val = col.eval(q.q, modes) + tail; q.D = D; q.has = true; ++evals;
      const double u = q.a * (std::min(V, q.val) + extra) - c * q.a * q.a;
      best = std::max(best, u);
    }
    return std::max(best, rest);
  }
};

// ---------------------------------------------------------------- the certificate
struct Result { bool ok = false; double T = 0, Lambda = 0, y = 0, rho = 0, vend = 0; int steps = 0; long evals = 0; const char* why = "time"; };

static Result certify(double A0, double h, int N, int P, int M, double tol, double dtmax, bool verbose) {
  Grid g(N);
  const int n = g.n, sz = n * n * n, H3 = g.H * g.H * g.H, K3 = g.K * g.K * g.K;
  vector<Field> v0(P + 1, zeroField(sz));
  const int i111 = (n + 1) * n + 1;
  v0[0].c[0][i111] = A0; v0[0].c[1][i111] = -A0;
  if (P >= 1) { v0[1].c[0][i111] = 1; v0[1].c[1][i111] = -1; }
  vector<vector<Field>> c(P + 1, vector<Field>(M + 1, zeroField(sz)));
  vector<vector<Field>> ph(P + 1, vector<Field>(M, zeroField(H3)));
  vector<Vec> Tp(6, Vec(H3)), Tc(6, Vec(K3));
  Field nl = zeroField(sz);
  SupTracker tracker(N);
  Result res;
  double t = 0, y = 0;
  Vec hp(2 * P + 2, 1); for (int j = 1; j < (int)hp.size(); ++j) hp[j] = hp[j - 1] * h;
  const bool par[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
  const bool tpar[6][3] = {{0,0,0},{0,0,0},{0,0,0},{1,1,0},{1,0,1},{0,1,1}};
  const int ti[6][2] = {{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};
  Field prev = v0[0];
  double dt = dtmax;
  while (t < 2.0) {
    vector<Vec> n0(P + 1, Vec(M + 1, 0)), n1 = n0, outN = n0, roundN = n0;
    for (int j = 0; j <= P; ++j) c[j][0] = v0[j];
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j <= P; ++j) {
        n0[j][m] = norm_s(c[j][m], n, 0);
        for (int d = 0; d < 3; ++d) g.synth(c[j][m].c[d].data(), ph[j][m].c[d].data(), par[d][0], par[d][1], par[d][2]);
      }
      for (int j = 0; j <= P; ++j) {
        double mass = 0;                                    // sum ||c_ia||_0 ||c_lb||_0
        for (auto& v : Tp) std::fill(v.begin(), v.end(), 0.0);
        for (int i = 0; i <= j; ++i) for (int a = 0; a <= m; ++a) {
          const int l = j - i, b = m - a;
          mass += n0[i][a] * n0[l][b];
          for (int e = 0; e < 6; ++e) {
            const double* __restrict x = ph[i][a].c[ti[e][0]].data();
            const double* __restrict z = ph[l][b].c[ti[e][1]].data();
            double* __restrict o = Tp[e].data();
            for (int q = 0; q < H3; ++q) o[q] += x[q] * z[q];
          }
        }
        for (int e = 0; e < 6; ++e) g.anal(Tp[e].data(), Tc[e].data(), tpar[e][0], tpar[e][1], tpar[e][2]);
        outN[j][m] = project(g, Tc, nl);              // = sum of sym. parts, so <= mass/2
        // a priori rounding bound for the product coefficients (see PROOF.md, section 6)
        roundN[j][m] = 3.0 * 8.0 * (8.0 * (g.H + m + j + 8) * U) * mass * K3;
        for (int d = 0; d < 3; ++d) {
          int id = 0;
          for (int x = 0; x < n; ++x) for (int yy = 0; yy < n; ++yy) for (int z = 0; z < n; ++z, ++id)
            c[j][m + 1].c[d][id] = (-(double)(x*x + yy*yy + z*z) * c[j][m].c[d][id] - nl.c[d][id]) / (m + 1);
        }
        // arithmetic + divergence defect of the recurrence
        roundN[j][m] += 64 * U * (norm_s(c[j][m], n, 1) + norm_s(nl, n, -1));
      }
    }
    for (int j = 0; j <= P; ++j) { n0[j][M] = norm_s(c[j][M], n, 0); n1[j][M] = norm_s(c[j][M], n, 1); }
    // step size from the size of the last Taylor term
    double last = 0; for (int j = 0; j <= P; ++j) last += hp[j] * n1[j][M];
    dt = std::min(dtmax, std::pow(tol / std::max(last, 1e-300), 1.0 / M));
    // residual integral over [0, dt], |s| <= h
    Vec tp(2 * M + 3, 1); for (int m = 1; m < (int)tp.size(); ++m) tp[m] = tp[m - 1] * dt;
    double rho = 0;
    for (int j = 0; j <= P; ++j) for (int m = 0; m < M; ++m) rho += hp[j] * tp[m + 1] / (m + 1) * (outN[j][m] + roundN[j][m]);
    for (int j = 0; j <= P; ++j) rho += hp[j] * tp[M + 1] / (M + 1) * n1[j][M];
    for (int i = 0; i <= P; ++i) for (int l = 0; l <= P; ++l) for (int a = 0; a <= M; ++a) for (int b = 0; b <= M; ++b) {
      const int j = i + l, m = a + b;
      if (j <= P && m < M) continue;                  // already counted exactly
      rho += 0.5 * hp[j] * tp[m + 1] / (m + 1) * n0[i][a] * n0[l][b];
    }
    // how far v(t,s) moves from v0(t_start) within the step
    double move = 0, dev = 0;
    for (int m = 1; m <= M; ++m) move += tp[m] * n0[0][m];
    for (int j = 1; j <= P; ++j) for (int m = 0; m <= M; ++m) dev += hp[j] * tp[m] * n0[j][m];
    tracker.D += 0;                                   // drift of the base point is added below
    const double V = n0[0][0];
    const double mu = tracker.sup(v0[0], n, V, move + dev, (1 - EPSV) - 0.5 * YCAP);
    // jump / projection allowance at the step boundary
    double jump = 0; for (int j = 0; j <= P; ++j) jump += hp[j] * 64 * U * (M + 1) * n0[j][0] * n * n;
    y = std::exp(mu * dt) * (y + rho + jump) * (1 + 1e-12);
    res.Lambda += mu * dt; res.rho += rho; t += dt; ++res.steps;
    // advance
    double vend = 0;
    for (int j = 0; j <= P; ++j) {
      for (int d = 0; d < 3; ++d) for (int q = 0; q < sz; ++q) {
        double s = c[j][M].c[d][q];
        for (int m = M - 1; m >= 0; --m) s = s * dt + c[j][m].c[d][q];
        v0[j].c[d][q] = s;
      }
      vend += hp[j] * norm_s(v0[j], n, -1);
    }
    Field diff = v0[0];
    for (int d = 0; d < 3; ++d) for (int q = 0; q < sz; ++q) diff.c[d][q] -= prev.c[d][q];
    tracker.D += norm_s(diff, n, 0); prev = v0[0];
    res.T = t; res.y = y; res.vend = vend; res.evals = tracker.evals;
    if (verbose && res.steps % 10 == 0)
      fprintf(stderr, "t=%.4f dt=%.4f mu=%.2f Lam=%.3f y=%.2e V=%.2f vm1=%.3f dev=%.2e evals=%ld\n", t, dt, mu, res.Lambda, y, V, vend, dev, tracker.evals);
    if (!(y < YCAP)) { res.why = "error-bound"; return res; }
    if (vend + y < 1.998) { res.ok = true; res.why = "certified"; return res; }
    if (!std::isfinite(vend) || vend > 60) { res.why = "blew-up-series"; return res; }
    // hopeless cases: stop early
    if (res.Lambda > 25 || dt < 1e-5) { res.why = "lambda-or-dt"; return res; }
  }
  return res;
}

static std::string json(double A0, double h, int N, int P, int M, const Result& r) {
  char b[600];
  snprintf(b, sizeof b, "{\"A0\":%.17g,\"h\":%.17g,\"lo\":%.17g,\"hi\":%.17g,\"N\":%d,\"P\":%d,\"M\":%d,\"ok\":%s,\"T\":%.6f,\"Lambda\":%.4f,\"y\":%.4e,\"residual\":%.4e,\"vend\":%.5f,\"steps\":%d,\"evals\":%ld,\"why\":\"%s\"}",
           A0, h, A0 - h, A0 + h, N, P, M, r.ok ? "true" : "false", r.T, r.Lambda, r.y, r.rho, r.vend, r.steps, r.evals, r.why);
  return b;
}

#ifndef NO_MAIN
int main(int argc, char** argv) {
  double A = 3, h = 0, lo = 0, hi = 0, tol = 1e-9, dtmax = 0.02, budget = 1e9; int N = 7, P = 3, M = 7; bool cover = false, verbose = false;
  const char* out = nullptr;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&] { return atof(argv[++i]); };
    if (a == "--amp") A = next(); else if (a == "--h") h = next(); else if (a == "--N") N = (int)next();
    else if (a == "--P") P = (int)next(); else if (a == "--M") M = (int)next(); else if (a == "--tol") tol = next();
    else if (a == "--dtmax") dtmax = next(); else if (a == "--cover") { cover = true; lo = next(); hi = next(); }
    else if (a == "--v") verbose = true; else if (a == "--budget") budget = next(); else if (a == "--out") out = argv[++i];
  }
  const time_t t0 = time(nullptr);
  if (!cover) {
    Result r = certify(A, h, N, P, M, tol, dtmax, verbose);
    puts(json(A, h, N, P, M, r).c_str());
    return r.ok ? 0 : 2;
  }
  // cover [lo,hi] by certified intervals whose endpoints are exact multiples of 2^-16
  const double unit = 1.0 / 65536;
  double L = lo, step = h > 0 ? h : 0.05;
  FILE* f = out ? fopen(out, "a") : stdout;
  int Ncur = N;
  while (L < hi && difftime(time(nullptr), t0) < budget) {
    double hh = std::max(unit, std::floor(step / unit) * unit);
    hh = std::min(hh, std::ceil((hi - L) / 2 / unit) * unit);
    Result r = certify(L + hh, hh, Ncur, P, M, tol, dtmax, verbose);
    if (r.ok) {
      fprintf(f, "%s\n", json(L + hh, hh, Ncur, P, M, r).c_str()); fflush(f);
      L = L + 2 * hh;
      step = hh * (r.y < 0.4 * YCAP ? 1.7 : r.y < 0.7 * YCAP ? 1.2 : 0.8);
    } else {
      fprintf(stderr, "fail %s\n", json(L + hh, hh, Ncur, P, M, r).c_str());
      step = hh / 2;
      if (step < 0.0001) { if (Ncur < 19) { Ncur += 4; step = 0.002; } else break; }
    }
  }
  fprintf(stderr, "covered [%.6f, %.6f]\n", lo, L);
  return 0;
}
#endif
