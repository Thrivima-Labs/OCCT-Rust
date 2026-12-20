// Benchmark for occt-gp against OCCT 8.0.2 (pair: crates/occt-gp/examples/bench.rs). Same inputs (splitmix64, seed
// 0xbe7c), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it directly,
//   make -C oracle bin/gp_bench && oracle/bin/gp_bench
#include "oracle.hxx"
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <chrono>
#include <cstdio>
#include <gp_Ax3.hxx>
#include <gp_Trsf.hxx>
#include <vector>

static const int N = 1024;
static volatile double sink;

// A template, not std::function, so the call inlines like the Rust closure does.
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
  std::printf("%-22s %8.2f  %.17g\n", name, best, sum);
}

int main() {
  oracle::Rng r(0xbe7cu);
  auto u = [&](double a, double b) { return r.uniform(a, b); };
  // Sequenced: the evaluation order of constructor arguments is unspecified in C++.
  auto pnt = [&] { double x = u(-100, 100), y = u(-100, 100), z = u(-100, 100); return gp_Pnt(x, y, z); };
  auto dir = [&] { double x = u(0.1, 1), y = u(-1, 1), z = u(-1, 1); return gp_Dir(x, y, z); };
  std::vector<gp_Trsf> T(N);
  std::vector<gp_Pnt> P(N);
  std::vector<gp_Ax3> A(N);
  std::vector<gp_Ax2> B(N);
  // Semi-angles from memory: a literal would let the inlined Rust side fold cos/tan at compile time.
  std::vector<double> U(N), W(N), SA(N, 0.5);
  for (int i = 0; i < N; ++i) {
    gp_Trsf rot, sc;
    gp_Pnt c = pnt();
    gp_Dir d = dir();
    rot.SetRotation(gp_Ax1(c, d), u(-3, 3));
    gp_Pnt c2 = pnt();
    sc.SetScale(c2, u(0.5, 2));
    rot.Multiply(sc);
    T[i] = rot;
    P[i] = pnt();
    gp_Pnt o = pnt();
    gp_Dir n = dir();
    double x1 = u(-1, 1), x2 = u(0.1, 1), x3 = u(-1, 1);
    gp_Dir x(x1, x2, x3);
    A[i] = gp_Ax3(o, n, x);
    B[i] = A[i].Ax2();
    U[i] = u(-3, 3);
    W[i] = u(-1, 1);
  }
  const int R = 2000;
  bench("trsf_multiply", R, [&](int i) { gp_Trsf t = T[i]; t.Multiply(T[(i + 1) & (N - 1)]); return t.TranslationPart().X(); });
  bench("trsf_apply_pnt", R, [&](int i) { return P[i].Transformed(T[i]).X(); });
  bench("ax3_transform", R, [&](int i) { return A[i].Transformed(T[i]).XDirection().X(); });
  bench("elslib_plane_value", R, [&](int i) { return ElSLib::PlaneValue(U[i], W[i], A[i]).X(); });
  bench("elslib_cylinder_value", R, [&](int i) { return ElSLib::CylinderValue(U[i], W[i], A[i], 3.0).X(); });
  bench("elslib_cone_value", R, [&](int i) { return ElSLib::ConeValue(U[i], W[i], A[i], 3.0, SA[i]).X(); });
  bench("elslib_sphere_value", R, [&](int i) { return ElSLib::SphereValue(U[i], W[i], A[i], 3.0).X(); });
  bench("elslib_torus_value", R, [&](int i) { return ElSLib::TorusValue(U[i], W[i], A[i], 5.0, 2.0).X(); });
  auto d1 = [](const gp_Pnt &p, const gp_Vec &a, const gp_Vec &b) { return p.X() + a.Y() + b.Z(); };
  bench("elslib_plane_d1", R, [&](int i) { gp_Pnt p; gp_Vec a, b; ElSLib::PlaneD1(U[i], W[i], A[i], p, a, b); return d1(p, a, b); });
  bench("elslib_cylinder_d1", R, [&](int i) { gp_Pnt p; gp_Vec a, b; ElSLib::CylinderD1(U[i], W[i], A[i], 3.0, p, a, b); return d1(p, a, b); });
  bench("elslib_cone_d1", R, [&](int i) { gp_Pnt p; gp_Vec a, b; ElSLib::ConeD1(U[i], W[i], A[i], 3.0, SA[i], p, a, b); return d1(p, a, b); });
  bench("elslib_sphere_d1", R, [&](int i) { gp_Pnt p; gp_Vec a, b; ElSLib::SphereD1(U[i], W[i], A[i], 3.0, p, a, b); return d1(p, a, b); });
  bench("elslib_torus_d1", R, [&](int i) { gp_Pnt p; gp_Vec a, b; ElSLib::TorusD1(U[i], W[i], A[i], 5.0, 2.0, p, a, b); return d1(p, a, b); });
  bench("elclib_line_param", R, [&](int i) { return ElCLib::LineParameter(A[i].Axis(), P[i]); });
  bench("elclib_circle_param", R, [&](int i) { return ElCLib::CircleParameter(B[i], P[i]); });
  bench("elclib_ellipse_param", R, [&](int i) { return ElCLib::EllipseParameter(B[i], 5.0, 2.0, P[i]); });
  bench("elclib_hyperbola_param", R, [&](int i) { return ElCLib::HyperbolaParameter(B[i], 5.0, 2.0, P[i]); });
  bench("elclib_parabola_param", R, [&](int i) { return ElCLib::ParabolaParameter(B[i], P[i]); });
  return 0;
}
