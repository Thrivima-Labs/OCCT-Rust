// Benchmark for occt-math against OCCT 8.0.2 (pair: crates/occt-math/examples/bench.rs). Same inputs (splitmix64,
// seed 0x6d617468), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it
// directly,
//   make -C oracle bin/math_bench && oracle/bin/math_bench
#include "oracle.hxx"
#include <chrono>
#include <cstdio>
#include <math_BrentMinimum.hxx>
#include <math_DirectPolynomialRoots.hxx>
#include <math_Function.hxx>
#include <math_FunctionSetRoot.hxx>
#include <math_FunctionSetWithDerivatives.hxx>
#include <math_Gauss.hxx>
#include <math_GaussSingleIntegration.hxx>
#include <math_KronrodSingleIntegration.hxx>
#include <math_Matrix.hxx>
#include <math_NewtonFunctionSetRoot.hxx>
#include <math_SVD.hxx>
#include <math_Vector.hxx>
#include <vector>

static const int N = 256;
static volatile double sink;

template <class F> static void bench(const char *name, int reps, const F &f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int r = 0; r < reps; ++r)
      for (int i = 0; i < N; ++i) s += f(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double(reps) * N);
    if (ns < best) best = ns;
    sum = s;
  }
  sink = sum;
  std::printf("%-22s %10.1f  %.17g\n", name, best, sum);
}

struct Brent : math_Function {
  double p;
  bool Value(const double x, double &f) override { double d = x - p; f = d * d + 0.1 * d * d * d * d + 0.05 * std::sin(3.0 * x); return true; }
};
struct Expo : math_Function {
  double p;
  bool Value(const double x, double &f) override { f = std::exp(p * x) * std::cos(x); return true; }
};
// Circle x^2 + y^2 = p against y = exp(x) - 1... the same system as the golden case k = 0.
struct Sys : math_FunctionSetWithDerivatives {
  double p;
  int NbVariables() const override { return 2; }
  int NbEquations() const override { return 2; }
  bool Value(const math_Vector &X, math_Vector &F) override { math_Matrix D(1, 2, 1, 2); return Values(X, F, D); }
  bool Derivatives(const math_Vector &X, math_Matrix &D) override { math_Vector F(1, 2); return Values(X, F, D); }
  bool Values(const math_Vector &X, math_Vector &F, math_Matrix &D) override {
    double x = X(1), y = X(2);
    F(1) = x * x + y * y - p; F(2) = std::exp(x) + y - 1.0;
    D(1, 1) = 2.0 * x; D(1, 2) = 2.0 * y; D(2, 1) = std::exp(x); D(2, 2) = 1.0;
    return true;
  }
};

static std::vector<double> mats(oracle::Rng &g, int n) {
  std::vector<double> v(N * n * n);
  for (int k = 0; k < N; ++k)
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) v[(k * n + i) * n + j] = g.uniform(-1, 1) + (i == j ? n : 0.0);
  return v;
}

int main() {
  oracle::Rng g(0x6d617468u);
  std::vector<double> m3 = mats(g, 3), m6 = mats(g, 6), m20 = mats(g, 20);
  std::vector<double> rhs(N * 20);
  for (double &x : rhs) x = g.uniform(-5, 5);
  std::vector<double> q(N * 5), pp(N), st(N * 2);
  for (int i = 0; i < N; ++i) {
    double a = g.uniform(-3, 3), b = g.uniform(-3, 3), c = g.uniform(-3, 3), d = g.uniform(-3, 3);
    q[5 * i] = 1; q[5 * i + 1] = -(a + b + c + d); q[5 * i + 2] = a * b + a * c + a * d + b * c + b * d + c * d;
    q[5 * i + 3] = -(a * b * c + a * b * d + a * c * d + b * c * d); q[5 * i + 4] = a * b * c * d;
    pp[i] = g.uniform(0.5, 3);
    st[2 * i] = g.uniform(-1.5, 1.5); st[2 * i + 1] = g.uniform(-1.5, 1.5);
  }
  auto gauss = [&](const std::vector<double> &m, int n, int i) {
    math_Matrix a(1, n, 1, n);
    for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c) a(r + 1, c + 1) = m[(i * n + r) * n + c];
    math_Vector b(1, n), x(1, n);
    for (int r = 0; r < n; ++r) b(r + 1) = rhs[i * 20 + r];
    math_Gauss lu(a);
    lu.Solve(b, x);
    return x(1) + x(n);
  };
  bench("gauss_solve_3x3", 400, [&](int i) { return gauss(m3, 3, i); });
  bench("gauss_solve_6x6", 200, [&](int i) { return gauss(m6, 6, i); });
  bench("gauss_solve_20x20", 10, [&](int i) { return gauss(m20, 20, i); });
  bench("svd_solve_6x6", 40, [&](int i) {
    math_Matrix a(1, 6, 1, 6);
    for (int r = 0; r < 6; ++r) for (int c = 0; c < 6; ++c) a(r + 1, c + 1) = m6[(i * 6 + r) * 6 + c];
    math_Vector b(1, 6), x(1, 6);
    for (int r = 0; r < 6; ++r) b(r + 1) = rhs[i * 20 + r];
    math_SVD s(a);
    s.Solve(b, x);
    return x(1) + x(6);
  });
  bench("quartic_roots", 400, [&](int i) {
    math_DirectPolynomialRoots r(q[5 * i], q[5 * i + 1], q[5 * i + 2], q[5 * i + 3], q[5 * i + 4]);
    double s = r.NbSolutions();
    for (int k = 1; k <= r.NbSolutions(); ++k) s += r.Value(k);
    return s;
  });
  bench("brent_minimum", 100, [&](int i) {
    Brent f; f.p = pp[i];
    math_BrentMinimum b(1e-10, 100, 1e-12);
    b.Perform(f, pp[i] - 1.0, pp[i], pp[i] + 1.0);
    return b.Location();
  });
  bench("function_set_root_2x2", 40, [&](int i) {
    Sys f; f.p = pp[i];
    math_Vector tol(1, 2, 1e-10), s0(1, 2);
    s0(1) = st[2 * i]; s0(2) = st[2 * i + 1];
    math_FunctionSetRoot r(f, tol, 100);
    r.Perform(f, s0);
    return r.IsDone() ? r.Root()(1) : 0.0;
  });
  bench("newton_set_root_2x2", 40, [&](int i) {
    Sys f; f.p = pp[i];
    math_Vector tol(1, 2, 1e-10), s0(1, 2);
    s0(1) = st[2 * i]; s0(2) = st[2 * i + 1];
    math_NewtonFunctionSetRoot r(f, tol, 1e-10, 100);
    r.Perform(f, s0);
    return r.IsDone() ? r.Root()(1) : 0.0;
  });
  bench("gauss_integration_10", 200, [&](int i) {
    Expo f; f.p = pp[i];
    math_GaussSingleIntegration gi(f, 0.0, 2.0, 10);
    return gi.Value();
  });
  bench("kronrod_adaptive_15", 20, [&](int i) {
    Expo f; f.p = pp[i];
    math_KronrodSingleIntegration ki(f, 0.0, 6.0, 15, 1e-12, 50);
    return ki.Value();
  });
}
