// VARIANT closing at ||u(T)||_{-1} < (125/47) nu instead of nu.
// Computer-assisted a posteriori regularity certificate for 3D incompressible Navier-Stokes
// on the torus [0,2pi]^3.  See docs/regularity-certificate.md for the theorem and proof.
//
//   g++ -O3 -march=native -fopenmp -ffp-contract=off certify.cpp -o certify
//   ./certify --ic tg --amp 8 --nu 1 --N 15 --M 8 --h 0.002
//
// Exit code 0 = certified, 2 = NOT certified (no claim either way).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <cstdint>
#include <ctime>

using cd = std::complex<double>;

static int N = 7, M = 8, G = 32, W = 15;   // cutoff |k|_inf<=N, Taylor degree, FFT grid, 2N+1
static size_t NC = 0, NG = 0;              // retained modes, grid points

struct FFT {
  int n; std::vector<cd> tw; std::vector<int> rev;
  void init(int n_) {
    n = n_; tw.resize(n / 2); rev.resize(n);
    for (int i = 0; i < n / 2; i++) tw[i] = cd(std::cos(2 * M_PI * i / n), std::sin(2 * M_PI * i / n));
    int bits = 0; while ((1 << bits) < n) bits++;
    for (int i = 0; i < n; i++) { int r = 0; for (int b = 0; b < bits; b++) if (i >> b & 1) r |= 1 << (bits - 1 - b); rev[i] = r; }
  }
  void line(cd* a, bool inv) const {
    for (int i = 0; i < n; i++) if (i < rev[i]) std::swap(a[i], a[rev[i]]);
    for (int len = 2; len <= n; len <<= 1) {
      int half = len / 2, step = n / len;
      for (int i = 0; i < n; i += len)
        for (int j = 0; j < half; j++) {
          cd w = inv ? tw[j * step] : std::conj(tw[j * step]);
          cd x = a[i + j + half];
          cd v(x.real() * w.real() - x.imag() * w.imag(), x.real() * w.imag() + x.imag() * w.real());
          cd u = a[i + j]; a[i + j] = u + v; a[i + j + half] = u - v;
        }
    }
  }
  void cube(std::vector<cd>& f, bool inv) const {
    for (int axis = 0; axis < 3; axis++) {
      size_t stride = axis == 2 ? 1 : (axis == 1 ? n : (size_t)n * n);
#pragma omp parallel
      {
        std::vector<cd> t(n);
#pragma omp for schedule(static)
        for (int a = 0; a < n; a++)
          for (int b = 0; b < n; b++) {
            size_t base = axis == 2 ? ((size_t)a * n + b) * n : (axis == 1 ? (size_t)a * n * n + b : (size_t)a * n + b);
            for (int i = 0; i < n; i++) t[i] = f[base + i * stride];
            line(t.data(), inv);
            for (int i = 0; i < n; i++) f[base + i * stride] = t[i];
          }
      }
    }
  }
} fft;

// mode table of the retained cube
static std::vector<int> KX, KY, KZ;
static std::vector<size_t> GIDX;   // position of retained mode on the FFT grid
static inline size_t gpos(int x, int y, int z) { return (((size_t)((x + G) % G) * G) + (y + G) % G) * G + (z + G) % G; }
static inline size_t cidx(int x, int y, int z) { return (((size_t)(x + N) * W) + (y + N)) * W + (z + N); }

typedef std::vector<cd> Field;   // 3*NC, component-major

static inline double vnorm(const Field& f, size_t i) { return std::sqrt(std::norm(f[i]) + std::norm(f[NC + i]) + std::norm(f[2 * NC + i])); }
// sum_k |k|^s |f_k|
static double wnorm(const Field& f, int s) {
  double sum = 0;
  for (size_t i = 0; i < NC; i++) {
    double k2 = (double)KX[i] * KX[i] + (double)KY[i] * KY[i] + (double)KZ[i] * KZ[i];
    if (k2 == 0) continue;
    double w = s == 0 ? 1.0 : (s == -1 ? 1.0 / std::sqrt(k2) : std::sqrt(k2));
    sum += w * vnorm(f, i);
  }
  return sum;
}

// Leray projection + Hermitian symmetrisation
static void project(Field& f) {
  for (size_t i = 0; i < NC; i++) {
    size_t j = NC - 1 - i;  // -k
    if (j < i) continue;
    for (int c = 0; c < 3; c++) { cd a = 0.5 * (f[c * NC + i] + std::conj(f[c * NC + j])); f[c * NC + i] = a; f[c * NC + j] = std::conj(a); }
  }
  for (size_t i = 0; i < NC; i++) {
    double k[3] = {(double)KX[i], (double)KY[i], (double)KZ[i]};
    double k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
    if (k2 == 0) { for (int c = 0; c < 3; c++) f[c * NC + i] = 0; continue; }
    cd d = (f[i] * k[0] + f[NC + i] * k[1] + f[2 * NC + i] * k[2]) / k2;
    for (int c = 0; c < 3; c++) f[c * NC + i] -= d * k[c];
  }
}

// ---------------- initial data -------------------------------------------------
static uint64_t rs = 1;
static double urand() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (double)(rs >> 11) / 9007199254740992.0 * 2 - 1; }

static void addmode(Field& f, int x, int y, int z, int c, cd v) { f[c * NC + cidx(x, y, z)] += v; }

static Field initial(const std::string& ic, double amp, uint64_t seed) {
  Field f(3 * NC, cd(0, 0));
  const cd I(0, 1);
  if (ic == "tg") {  // A (sin x cos y cos z, -cos x sin y cos z, 0)
    for (int sx : {-1, 1}) for (int sy : {-1, 1}) for (int sz : {-1, 1}) {
      addmode(f, sx, sy, sz, 0, -I * (double)sx * amp / 8.0);
      addmode(f, sx, sy, sz, 1, I * (double)sy * amp / 8.0);
    }
  } else if (ic == "abc") {  // Beltrami flow (exact NS solution; used as a test)
    for (int s : {-1, 1}) {
      addmode(f, 0, 0, s, 0, -I * (double)s * amp / 2.0); addmode(f, 0, 0, s, 1, amp / 2.0);
      addmode(f, s, 0, 0, 1, -I * (double)s * amp / 2.0); addmode(f, s, 0, 0, 2, amp / 2.0);
      addmode(f, 0, s, 0, 2, -I * (double)s * amp / 2.0); addmode(f, 0, s, 0, 0, amp / 2.0);
    }
  } else if (ic == "rand") {  // no symmetry: all modes 0<|k|^2<=3, seeded
    rs = seed * 2654435761u + 12345;
    for (int x = -1; x <= 1; x++) for (int y = -1; y <= 1; y++) for (int z = -1; z <= 1; z++) {
      if (!x && !y && !z) continue;
      for (int c = 0; c < 3; c++) { double a = urand(), b = urand(); addmode(f, x, y, z, c, cd(a, b)); }
    }
    project(f);
    double s = wnorm(f, 0);
    for (auto& v : f) v *= amp * std::sqrt(2.0) / s;  // same Wiener norm as TG with the same amp
  } else { fprintf(stderr, "unknown ic\n"); exit(1); }
  project(f);
  return f;
}

// ---------------- column bound S_v(q) ------------------------------------------
struct QMode { int x, y, z; double len; };
struct P { double x, y, z, n2; cd a, b, c; };

// Upper bound for || P_k [ (a.khat) I + a khat^T ] restricted to q^perp ||_2.
// (kx,ky,kz) = khat; (ax..),(bx..) = orthonormal basis e1,e2 of q^perp.
static inline double blockNorm(const P& p, double kx, double ky, double kz, double ax, double ay, double az, double bx, double by, double bz) {
  double s1 = kx * ax + ky * ay + kz * az, s2 = kx * bx + ky * by + kz * bz;
  cd al = p.a * kx + p.b * ky + p.c * kz;                      // a . khat
  cd b1 = p.a * ax + p.b * ay + p.c * az - al * s1;            // e1 . P_k a
  cd b2 = p.a * bx + p.b * by + p.c * bz - al * s2;
  double al2 = std::norm(al), bb = std::max(0.0, p.n2 - al2);
  double c1r = al.real() * b1.real() + al.imag() * b1.imag(), c1i = al.real() * b1.imag() - al.imag() * b1.real();  // conj(al) b1
  double c2r = al.real() * b2.real() + al.imag() * b2.imag(), c2i = al.real() * b2.imag() - al.imag() * b2.real();
  double g11 = al2 * (1 - s1 * s1) + 2 * s1 * c1r + s1 * s1 * bb;
  double g22 = al2 * (1 - s2 * s2) + 2 * s2 * c2r + s2 * s2 * bb;
  double g12r = -al2 * s1 * s2 + s2 * c1r + s1 * c2r + s1 * s2 * bb;
  double g12i = s2 * c1i - s1 * c2i;
  double df = g11 - g22;
  double top = 0.5 * (g11 + g22 + std::sqrt(df * df + 4 * (g12r * g12r + g12i * g12i)));
  return std::sqrt(std::max(0.0, top) + 1e-13 * p.n2);
}

// compare blockNorm with a brute-force power iteration on the 3x3 complex matrix
static int selftest() {
  rs = 99;
  double worstLo = 0, worstHi = 0;
  for (int trial = 0; trial < 20000; trial++) {
    double k[3], q[3], kl = 0, ql = 0;
    do { kl = ql = 0; for (int i = 0; i < 3; i++) { k[i] = std::round(urand() * 6); q[i] = std::round(urand() * 6); kl += k[i] * k[i]; ql += q[i] * q[i]; } } while (kl == 0 || ql == 0);
    for (int i = 0; i < 3; i++) { k[i] /= std::sqrt(kl); q[i] /= std::sqrt(ql); }
    cd a[3]; for (auto& v : a) { double r = urand(), m = urand(); v = cd(r, m); }
    P p{0, 0, 0, std::norm(a[0]) + std::norm(a[1]) + std::norm(a[2]), a[0], a[1], a[2]};
    double e1[3] = {std::fabs(q[0]) < 0.7 ? 1.0 : 0.0, std::fabs(q[0]) < 0.7 ? 0.0 : 1.0, 0};
    double d = e1[0] * q[0] + e1[1] * q[1], l = 0;
    for (int i = 0; i < 3; i++) { e1[i] -= d * q[i]; l += e1[i] * e1[i]; }
    for (auto& v : e1) v /= std::sqrt(l);
    double e2[3] = {q[1] * e1[2] - q[2] * e1[1], q[2] * e1[0] - q[0] * e1[2], q[0] * e1[1] - q[1] * e1[0]};
    double fast = blockNorm(p, k[0], k[1], k[2], e1[0], e1[1], e1[2], e2[0], e2[1], e2[2]);
    cd al = a[0] * k[0] + a[1] * k[1] + a[2] * k[2], M[3][3];
    for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) {
      cd v = 0;
      for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++)
        v += ((r == i) - k[r] * k[i]) * (al * (double)(i == j) + a[i] * k[j]) * ((j == c) - q[j] * q[c]);
      M[r][c] = v;
    }
    cd x[3] = {cd(.3, .1), cd(-.2, .5), cd(.7, -.4)}; double sig = 0;
    for (int it = 0; it < 400; it++) {
      cd y[3] = {0, 0, 0}, z[3] = {0, 0, 0};
      for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) y[r] += M[r][c] * x[c];
      for (int c = 0; c < 3; c++) for (int r = 0; r < 3; r++) z[c] += std::conj(M[r][c]) * y[r];
      double nx = std::sqrt(std::norm(x[0]) + std::norm(x[1]) + std::norm(x[2])), ny = std::sqrt(std::norm(y[0]) + std::norm(y[1]) + std::norm(y[2]));
      sig = ny / nx;
      double nz = std::sqrt(std::norm(z[0]) + std::norm(z[1]) + std::norm(z[2]));
      if (nz == 0) break;
      for (int c = 0; c < 3; c++) x[c] = z[c] / nz;
    }
    worstLo = std::max(worstLo, sig - fast);    // bound below the truth (must not happen)
    worstHi = std::max(worstHi, fast - sig);    // looseness (power iteration converges from below)
  }
  printf("selftest: max(true - bound) = %.3e (must be <= 1e-12), max(bound - power_iteration) = %.3e\n", worstLo, worstHi);
  return worstLo <= 1e-12 && worstHi < 1e-2 ? 0 : 1;
}

struct Column {
  // val[n] is a rigorous bound on S(q_n) for the field at path length at[n]; since S is sqrt2-Lipschitz in the
  // Wiener norm, val[n] + sqrt2 (path - at[n]) bounds S(q_n) now.  Only potential maximisers are re-evaluated.
  std::vector<QMode> q; std::vector<double> val, at; std::vector<P> ps; Field prev;
  double Q = 0, path = 0; long evals = 0;

  // || P_k [ (a.khat) I + a khat^T ] restricted to q^perp ||_2, k = p+q, a = v_p, summed over p.
  // Each norm is the largest singular value, from the closed-form top eigenvalue of the 2x2 Gram matrix.
  double eval(size_t n) const {
    double qx = q[n].x, qy = q[n].y, qz = q[n].z, iq = 1.0 / q[n].len, s = 0;
    // orthonormal basis e1, e2 of q^perp
    double hx = qx * iq, hy = qy * iq, hz = qz * iq;
    double tx = std::fabs(hx) < 0.7 ? 1 : 0, ty = 1 - tx;
    double d = tx * hx + ty * hy;
    double ax = tx - d * hx, ay = ty - d * hy, az = -d * hz, il = 1.0 / std::sqrt(ax * ax + ay * ay + az * az);
    ax *= il; ay *= il; az *= il;
    double bx = hy * az - hz * ay, by = hz * ax - hx * az, bz = hx * ay - hy * ax;
    for (const P& p : ps) {
      double kx = p.x + qx, ky = p.y + qy, kz = p.z + qz, k2 = kx * kx + ky * ky + kz * kz;
      if (k2 == 0) continue;
      double ik = 1.0 / std::sqrt(k2);
      kx *= ik; ky *= ik; kz *= ik;
      s += blockNorm(p, kx, ky, kz, ax, ay, az, bx, by, bz);
    }
    return s * (1 + 1e-10);
  }

  // returns max(0, max_q |q| (S_v(q) + sqrt2 higher) - kappa |q|^2), rigorously from above
  double mu(const Field& v, double sup0, double higher, double kappa) {
    double total = wnorm(v, 0);
    if (!prev.empty()) { Field d = v; for (size_t i = 0; i < 3 * NC; i++) d[i] -= prev[i]; path += wnorm(d, 0) * (1 + 1e-10); }
    prev = v;
    std::vector<std::pair<double, size_t>> order;
    for (size_t i = 0; i < NC; i++) { double n = vnorm(v, i); if (n > 0) order.push_back({n, i}); }
    std::sort(order.begin(), order.end());
    double tail = 0; size_t cut = 0;
    while (cut < order.size() && tail + order[cut].first < 0.004 * total) tail += order[cut++].first;
    ps.clear();
    for (size_t j = cut; j < order.size(); j++) {
      size_t i = order[j].second;
      ps.push_back({(double)KX[i], (double)KY[i], (double)KZ[i], order[j].first * order[j].first, v[i], v[NC + i], v[2 * NC + i]});
    }
    const double r2 = std::sqrt(2.0);
    double Qneed = r2 * sup0 / kappa + 1;
    if (Qneed > Q) {   // enlarge the q ball; new entries start from the trivial bound S <= sqrt2 ||v||_0
      double old = Q; Q = std::ceil(Qneed * 1.1) + 1;
      int R = (int)Q;
      for (int x = 0; x <= R; x++) for (int y = -R; y <= R; y++) for (int z = -R; z <= R; z++) {
        if (x == 0 && (y < 0 || (y == 0 && z <= 0))) continue;   // q ~ -q for real fields
        double l = std::sqrt((double)x * x + (double)y * y + (double)z * z);
        if (l <= Q && l > old) { q.push_back({x, y, z, l}); val.push_back(1e300); at.push_back(path); }
      }
    }
    auto bound = [&](size_t n) {
      double S = std::min(val[n] + r2 * (path - at[n]), r2 * total * (1 + 1e-10));
      return q[n].len * (S + r2 * higher) - kappa * q[n].len * q[n].len;
    };
    std::vector<std::pair<double, size_t>> ub(q.size());
    for (size_t n = 0; n < q.size(); n++) ub[n] = {bound(n), n};
    std::sort(ub.rbegin(), ub.rend());
    double best = 0; size_t pos = 0;
    while (pos < ub.size() && ub[pos].first > best * 1.02) {
      size_t end = std::min(ub.size(), pos + 128);
#pragma omp parallel for schedule(dynamic, 4) reduction(max : best)
      for (size_t j = pos; j < end; j++) {
        size_t n = ub[j].second;
        val[n] = eval(n) + r2 * tail; at[n] = path;
        best = std::max(best, bound(n));
      }
      evals += end - pos; pos = end;
    }
    // every q not re-evaluated has bound <= 1.02 best; |q| > Q gives |q| (sqrt2 sup0 - kappa |q|) < 0.
    double m = best;
    if (pos < ub.size()) m = std::max(m, ub[pos].first);
    return m;
  }
};

int main(int argc, char** argv) {
  std::string ic = "tg", out;
  double amp = 4, nu = 1, h = 0.002, Tmax = 4; uint64_t seed = 1; bool verbose = false;
  N = 7; M = 8;
  if (argc == 2 && std::string(argv[1]) == "--selftest") return selftest();
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "--ic") ic = next(); else if (a == "--amp") amp = std::stod(next());
    else if (a == "--nu") nu = std::stod(next()); else if (a == "--N") N = std::stoi(next());
    else if (a == "--M") M = std::stoi(next()); else if (a == "--h") h = std::stod(next());
    else if (a == "--Tmax") Tmax = std::stod(next()); else if (a == "--seed") seed = std::stoull(next());
    else if (a == "--out") out = next(); else if (a == "--verbose") verbose = true;
    else { fprintf(stderr, "unknown argument %s\n", a.c_str()); return 1; }
  }
  W = 2 * N + 1; NC = (size_t)W * W * W;
  G = 1; while (G < 4 * N + 2) G <<= 1;
  NG = (size_t)G * G * G;
  fft.init(G);
  KX.resize(NC); KY.resize(NC); KZ.resize(NC); GIDX.resize(NC);
  for (int x = -N; x <= N; x++) for (int y = -N; y <= N; y++) for (int z = -N; z <= N; z++) {
    size_t i = cidx(x, y, z); KX[i] = x; KY[i] = y; KZ[i] = z; GIDX[i] = gpos(x, y, z);
  }

  clock_t c0clock = clock(); time_t t0 = time(nullptr); (void)c0clock;
  std::vector<Field> c(M + 1, Field(3 * NC));
  c[0] = initial(ic, amp, seed);
  const double u0m1 = wnorm(c[0], -1), u0w = wnorm(c[0], 0);

  std::vector<std::vector<double>> U((size_t)3 * M, std::vector<double>());
  for (auto& u : U) u.resize(NG);
  std::vector<cd> buf(NG);
  std::vector<std::vector<cd>> prod(6, std::vector<cd>(NG));   // Fourier coefficients of u_i u_j
  const int PI[6] = {0, 1, 2, 0, 0, 1}, PJ[6] = {0, 1, 2, 1, 2, 2};

  // quadratic error term: ||P(w.grad w)||_{-1} <= (47/125)||w||_{-1}||w||_1 (lean: nonlinear_bound)
  const double Ycap = 0.25 * nu, kappa = 0.999 * nu - (47.0 / 125.0) * Ycap;
  double t = 0, y = 0, yres = 0, Lambda = 0, maxm1 = u0m1, maxw = u0w, maxrho = 0, intrho = 0, rhoRoundInt = 0;
  double tailShell = 0;
  Column col;
  bool ok = false; std::string reason = "Tmax reached";
  long steps = 0;
  std::string trace;

  while (true) {
    double m1 = wnorm(c[0], -1);
    maxm1 = std::max(maxm1, m1);
    if (m1 * (1 + 1e-10) + y < (125.0 / 47.0) * nu * (1 - 1e-9)) { ok = true; reason = "sharpened threshold 125/47 nu reached (lean/NS/Global.lean)"; break; }
    if (t >= Tmax) break;

    std::vector<double> X0(M + 1, 0);
    double rhoTail = 0, rhoRound = 0;
    for (int m = 0; m < M; m++) {
      X0[m] = wnorm(c[m], 0) * (1 + 1e-10);
      // c_m to physical space (two components / real fields per complex FFT)
      for (int comp = 0; comp < 3; comp += 2) {
        std::fill(buf.begin(), buf.end(), cd(0, 0));
        for (size_t i = 0; i < NC; i++) {
          cd v = c[m][comp * NC + i];
          if (comp == 0) v += cd(0, 1) * c[m][NC + i];
          buf[GIDX[i]] = v;
        }
        fft.cube(buf, true);
        if (comp == 0) for (size_t g = 0; g < NG; g++) { U[3 * m][g] = buf[g].real(); U[3 * m + 1][g] = buf[g].imag(); }
        else for (size_t g = 0; g < NG; g++) U[3 * m + 2][g] = buf[g].real();
      }
      // Taylor coefficient m of u_i u_j
      for (int pr = 0; pr < 6; pr += 2) {
#pragma omp parallel for schedule(static)
        for (size_t g = 0; g < NG; g++) {
          double s1 = 0, s2 = 0;
          for (int a = 0; a <= m; a++) {
            s1 += U[3 * a + PI[pr]][g] * U[3 * (m - a) + PJ[pr]][g];
            s2 += U[3 * a + PI[pr + 1]][g] * U[3 * (m - a) + PJ[pr + 1]][g];
          }
          buf[g] = cd(s1, s2);
        }
        fft.cube(buf, false);
        const double sc = 1.0 / (double)NG;
#pragma omp parallel for schedule(static)
        for (int x = 0; x < G; x++) for (int yy = 0; yy < G; yy++) for (int z = 0; z < G; z++) {
          size_t g = ((size_t)x * G + yy) * G + z;
          size_t gm = ((size_t)((G - x) % G) * G + (G - yy) % G) * G + (G - z) % G;
          prod[pr][g] = 0.5 * sc * (buf[g] + std::conj(buf[gm]));
          prod[pr + 1][g] = cd(0, -0.5 * sc) * (buf[g] - std::conj(buf[gm]));
        }
      }
      // B_m = P div(uu): inside the cube -> recursion, outside -> residual
      double tail = 0, bsum = 0;
#pragma omp parallel for schedule(static) reduction(+ : tail, bsum)
      for (int x = 0; x < G; x++) for (int yy = 0; yy < G; yy++) for (int z = 0; z < G; z++) {
        int kx = x <= G / 2 ? x : x - G, ky = yy <= G / 2 ? yy : yy - G, kz = z <= G / 2 ? z : z - G;
        if (!kx && !ky && !kz) continue;
        if (std::abs(kx) > 2 * N || std::abs(ky) > 2 * N || std::abs(kz) > 2 * N) continue;
        size_t g = ((size_t)x * G + yy) * G + z;
        double k[3] = {(double)kx, (double)ky, (double)kz}, k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
        cd xx = prod[0][g], y2 = prod[1][g], zz = prod[2][g], xy = prod[3][g], xz = prod[4][g], yz = prod[5][g];
        cd b[3] = {k[0] * xx + k[1] * xy + k[2] * xz, k[0] * xy + k[1] * y2 + k[2] * yz, k[0] * xz + k[1] * yz + k[2] * zz};
        for (auto& bb : b) bb = cd(-bb.imag(), bb.real());
        cd d = (b[0] * k[0] + b[1] * k[1] + b[2] * k[2]) / k2;
        for (int q = 0; q < 3; q++) b[q] -= d * k[q];
        double nb = std::sqrt((std::norm(b[0]) + std::norm(b[1]) + std::norm(b[2])) / k2);
        bsum += nb;
        bool inside = std::abs(kx) <= N && std::abs(ky) <= N && std::abs(kz) <= N;
        if (!inside) tail += nb;
        else {
          size_t i = cidx(kx, ky, kz);
          for (int q = 0; q < 3; q++) c[m + 1][q * NC + i] = -(h / (m + 1)) * (nu * k2 * c[m][q * NC + i] + b[q]);
        }
      }
      for (int q = 0; q < 3; q++) c[m + 1][q * NC + cidx(0, 0, 0)] = 0;
      rhoTail += tail * (1 + 1e-10);
      // rounding budget: FFT (Higham Thm 24.2, constant inflated), recursion arithmetic, div-free defect
      double conv = 0; for (int a = 0; a <= m; a++) conv += X0[a] * X0[m - a];
      double X1m = wnorm(c[m], 1);
      rhoRound += 9 * 1e-13 * std::sqrt((double)NG) * conv + 1e-14 * (nu * X1m + bsum + X0[m] / h);
    }
    X0[M] = wnorm(c[M], 0) * (1 + 1e-10);
    double rhoTime = nu * wnorm(c[M], 1);
    for (int a = 0; a <= M; a++) for (int b = 0; b <= M; b++) if (a + b >= M) rhoTime += X0[a] * X0[b];
    double rho = (rhoTail + rhoTime + rhoRound) * (1 + 1e-9);

    // column bound for the linearised operator
    double higher = 0; for (int m = 1; m <= M; m++) higher += X0[m];
    double sup0 = X0[0] + higher;
    double mu = col.mu(c[0], sup0, higher, kappa);
    mu *= (1 + 1e-9);

    double z = mu * h, growth = std::exp(z), phi = z > 1e-8 ? std::expm1(z) / z : 1 + z;
    double jump = 0; for (int m = 0; m <= M; m++) jump += 1e-14 * wnorm(c[m], -1);
    double y1 = (growth * y + rho * h * phi + jump) * (1 + 1e-12);
    if (!(y1 < Ycap)) { reason = "error bound exceeded cap"; break; }
    y = y1; yres = y1; Lambda += z * (1 + 1e-12);
    maxrho = std::max(maxrho, rho); intrho += rho * h; rhoRoundInt += rhoRound * h;

    // advance: v(t_n + h) = sum_m c_m
    Field nx(3 * NC, cd(0, 0));
    for (int m = M; m >= 0; m--) for (size_t i = 0; i < 3 * NC; i++) nx[i] += c[m][i];
    project(nx);
    c[0].swap(nx);
    t += h; steps++;
    double w0 = wnorm(c[0], 0); maxw = std::max(maxw, w0);
    if (steps % 10 == 1) {
      double shell = 0;
      for (size_t i = 0; i < NC; i++) if (std::max({std::abs(KX[i]), std::abs(KY[i]), std::abs(KZ[i])}) == N) shell += vnorm(c[0], i);
      tailShell = std::max(tailShell, shell / w0);
      char line[256];
      snprintf(line, sizeof line, "%s[%.5f,%.6g,%.6g,%.4g,%.4g,%.6g]", trace.empty() ? "" : ",", t, wnorm(c[0], -1), y, rho, mu, Lambda);
      trace += line;
      if (verbose) fprintf(stderr, "t=%.4f |v|-1=%.4f |v|0=%.4f y=%.3e rho=%.3e (tail %.2e time %.2e round %.2e) mu=%.3f L=%.2f shell=%.1e\n",
                           t, wnorm(c[0], -1), w0, y, rho, rhoTail, rhoTime, rhoRound, mu, Lambda, shell / w0);
    }
    if (difftime(time(nullptr), t0) > 3000) { reason = "wall-clock limit"; break; }
  }

  double vT = wnorm(c[0], -1);
  // radius of an open ball of initial data (chi^{-1} norm) that is also certified
  double room = std::min(Ycap, (125.0 / 47.0) * nu * (1 - 1e-9) - vT * (1 + 1e-10));
  double radius = ok ? std::max(0.0, (room - yres * (1 + 1e-9)) * std::exp(-Lambda) * 0.999) : 0;

  char json[2048];
  snprintf(json, sizeof json,
           "{\"certified\":%s,\"reason\":\"%s\",\"ic\":\"%s\",\"seed\":%llu,\"amp\":%.10g,\"nu\":%.10g,\"N\":%d,\"M\":%d,\"h\":%.10g,"
           "\"u0_chi_m1\":%.10g,\"u0_over_nu\":%.10g,\"u0_wiener\":%.10g,\"max_chi_m1\":%.10g,\"T\":%.10g,\"vT_chi_m1\":%.10g,"
           "\"error_bound\":%.6g,\"Lambda\":%.10g,\"ball_radius\":%.6g,\"max_residual\":%.6g,\"int_residual\":%.6g,\"int_rounding\":%.6g,"
           "\"max_shell_fraction\":%.3g,\"steps\":%ld,\"column_evals\":%ld,\"seconds\":%.0f",
           ok ? "true" : "false", reason.c_str(), ic.c_str(), (unsigned long long)seed, amp, nu, N, M, h, u0m1, u0m1 / nu, u0w, maxm1, t, vT,
           y, Lambda, radius, maxrho, intrho, rhoRoundInt, tailShell, steps, col.evals, difftime(time(nullptr), t0));
  printf("%s}\n", json);
  if (!out.empty()) {
    FILE* f = fopen(out.c_str(), "w");
    if (!f) { perror("out"); return 1; }
    fprintf(f, "%s,\"trace_columns\":[\"t\",\"v_chi_m1\",\"error_bound\",\"residual\",\"mu\",\"Lambda\"],\"trace\":[%s]}\n", json, trace.c_str());
    fclose(f);
  }
  return ok ? 0 : 2;
}
