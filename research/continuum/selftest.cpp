// Independent checks of the two computational kernels against brute force in full Fourier space.
#define NO_MAIN
#include "cover.cpp"
#include <complex>
#include <map>
#include <array>
#include <random>
typedef std::complex<double> cd;
typedef std::map<std::array<int,3>, std::array<cd,3>> Four;
// expand symmetric coefficients by evaluating the trigonometric products themselves (no reuse of cover.cpp logic)
static Four expand(const Field& f, int n) {
  Four r; const cd I(0, 1);
  auto wave = [&](int k, bool isSin) {            // sin kx or cos kx as exponentials
    std::vector<std::pair<int,cd>> v;
    if (k == 0) { if (!isSin) v.push_back({0, 1.0}); return v; }
    v.push_back({k, isSin ? 1.0 / (2.0 * I) : cd(0.5)}); v.push_back({-k, isSin ? -1.0 / (2.0 * I) : cd(0.5)}); return v;
  };
  for (int i = 0, id = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k, ++id)
    for (int d = 0; d < 3; ++d) { const double a = f.c[d][id]; if (a == 0) continue;
      for (auto& x : wave(i, d == 0)) for (auto& y : wave(j, d == 1)) for (auto& z : wave(k, d == 2)) r[{x.first, y.first, z.first}][d] += a * x.second * y.second * z.second; }
  return r;
}
static Four bilinear(const Four& u, const Four& v) {   // P(u . grad v)
  Four r;
  for (auto& a : u) for (auto& b : v) {
    const cd s = cd(0, 1) * (a.second[0] * (double)b.first[0] + a.second[1] * (double)b.first[1] + a.second[2] * (double)b.first[2]);
    std::array<int,3> k{a.first[0] + b.first[0], a.first[1] + b.first[1], a.first[2] + b.first[2]};
    for (int d = 0; d < 3; ++d) r[k][d] += s * b.second[d];
  }
  for (auto& m : r) { const auto& k = m.first; const double k2 = k[0]*k[0] + k[1]*k[1] + k[2]*k[2]; if (!k2) continue;
    const cd dot = (m.second[0] * (double)k[0] + m.second[1] * (double)k[1] + m.second[2] * (double)k[2]) / k2;
    for (int d = 0; d < 3; ++d) m.second[d] -= dot * (double)k[d]; }
  return r;
}
static double chi(const Four& f) { double s = 0; for (auto& m : f) { const auto& k = m.first; const double k2 = k[0]*k[0]+k[1]*k[1]+k[2]*k[2]; if (k2) s += std::sqrt((std::norm(m.second[0]) + std::norm(m.second[1]) + std::norm(m.second[2])) / k2); } return s; }
static std::mt19937 rng(12345);
static Field random(int n) {
  std::uniform_real_distribution<double> u(-1, 1); Field f = zeroField(n*n*n);
  for (int i = 0, id = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k, ++id) {
    if ((i>0)+(j>0)+(k>0) < 2) continue;
    double v[3] = { i ? u(rng) : 0, j ? u(rng) : 0, k ? u(rng) : 0 };
    const double d = (i*v[0] + j*v[1] + k*v[2]) / (i*i + j*j + k*k); v[0] -= d*i; v[1] -= d*j; v[2] -= d*k;
    for (int e = 0; e < 3; ++e) f.c[e][id] = v[e] / (1 + i*i + j*j + k*k);
  }
  return f;
}
int main() {
  double worst1 = 0, worst2 = -1e9, ratio = 0, sym = 0;
  for (int N = 1; N <= 4; ++N) {
    Grid g(N); const int n = g.n, H3 = g.H*g.H*g.H, K3 = g.K*g.K*g.K;
    Field f = random(n), ph = zeroField(H3), nl = zeroField(n*n*n);
    const bool par[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    const bool tp[6][3] = {{0,0,0},{0,0,0},{0,0,0},{1,1,0},{1,0,1},{0,1,1}}; const int ti[6][2] = {{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};
    for (int d = 0; d < 3; ++d) g.synth(f.c[d].data(), ph.c[d].data(), par[d][0], par[d][1], par[d][2]);
    vector<Vec> T(6, Vec(H3)), C(6, Vec(K3));
    for (int e = 0; e < 6; ++e) { for (int q = 0; q < H3; ++q) T[e][q] = ph.c[ti[e][0]][q] * ph.c[ti[e][1]][q]; g.anal(T[e].data(), C[e].data(), tp[e][0], tp[e][1], tp[e][2]); }
    const double outside = project(g, C, nl);
    Four F = expand(f, n), B = bilinear(F, F), mine = expand(nl, n);
    double l1 = 0; for (auto& m : F) l1 += std::sqrt(std::norm(m.second[0]) + std::norm(m.second[1]) + std::norm(m.second[2]));
    sym = std::max(sym, chi(B) / (0.5 * l1 * l1));
    if (std::fabs(l1 - norm_s(f, n, 0)) > 1e-12 * l1) return 2;
    double err = 0, outRef = 0;
    for (auto& m : B) { const auto& k = m.first; const bool in = std::abs(k[0])<=N && std::abs(k[1])<=N && std::abs(k[2])<=N;
      const double k2 = k[0]*k[0]+k[1]*k[1]+k[2]*k[2]; if (!k2) continue;
      if (!in) outRef += std::sqrt((std::norm(m.second[0])+std::norm(m.second[1])+std::norm(m.second[2]))/k2);
      else for (int d = 0; d < 3; ++d) err = std::max(err, std::abs(m.second[d] - (mine.count(k) ? mine[k][d] : cd(0)))); }
    worst1 = std::max({worst1, err, std::fabs(outside - outRef)});
    printf("N=%d nonlinear: inside max err %.2e, outside norm %.12f vs %.12f\n", N, err, outside, outRef);
    // column norms
    Column col(N); vector<Mode> modes; double tail; fourierModes(f, n, 0.0, modes, tail);
    for (int qx = 0; qx <= 2*N+2; ++qx) for (int qy = 0; qy <= 2*N+2; ++qy) for (int qz = 0; qz <= 2*N+2; ++qz) {
      if ((qx>0)+(qy>0)+(qz>0) < 2 || rng() % (N * N)) continue;
      const int q[3] = {qx, qy, qz}; const double bound = col.eval(q, modes);
      for (int trial = 0; trial < 12; ++trial) {
        std::uniform_real_distribution<double> u(-1, 1); double W[3] = { qx ? u(rng) : 0, qy ? u(rng) : 0, qz ? u(rng) : 0 };
        const double d = (qx*W[0] + qy*W[1] + qz*W[2]) / (qx*qx + qy*qy + qz*qz); for (int e = 0; e < 3; ++e) W[e] -= d * q[e];
        const double m = std::sqrt(W[0]*W[0] + W[1]*W[1] + W[2]*W[2]);
        const int nq = std::max({qx, qy, qz}) + 1; Field w = zeroField(nq*nq*nq);
        for (int e = 0; e < 3; ++e) w.c[e][(qx*nq + qy)*nq + qz] = W[e] / m;
        Four Wf = expand(w, nq), L = bilinear(F, Wf); for (auto& x : bilinear(Wf, F)) for (int e = 0; e < 3; ++e) L[x.first][e] += x.second[e];
        const double exact = chi(L);
        sym = std::max(sym, exact / l1);   // ||w||_0 = 1
        worst2 = std::max(worst2, exact - bound); ratio = std::max(ratio, exact / bound);
      }
    }
  }
  printf("symmetrised estimate: max ratio lhs/rhs = %.6f (must be <= 1)\n", sym);
  printf("nonlinear kernel max error: %.3e\ncolumn bound: max(exact - bound) = %.3e (must be <= 1e-9), tightest exact/bound = %.6f\n", worst1, worst2, ratio);
  return (worst1 < 1e-11 && worst2 <= 1e-9 && sym <= 1) ? 0 : 1;
}
