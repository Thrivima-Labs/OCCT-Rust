// Timing of IntAna in OCCT 8.0.2, the C++ side of crates/occt-intana/examples/bench.rs. Same inputs (splitmix64,
// seed 0x1a7abe, N surfaces/curves per op near the origin: at even i in general position, at odd i coaxial on one
// shared axis so the closed-form branches (circles, lines, points) run too), same loops. Prints
// "<op> <ns/op> <checksum>", best of 5 runs; the checksums must equal the Rust ones.
//   make -C oracle bin/intana_bench && oracle/bin/intana_bench
#include "oracle.hxx"
#include <IntAna_IntConicQuad.hxx>
#include <IntAna_IntQuadQuad.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <IntAna_Quadric.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Elips.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <chrono>
#include <cstdio>
#include <functional>
#include <vector>

using oracle::Rng;
static const int N = 256;

struct G {
  Rng r{0x1a7abe};
  double u(double a, double b) { return r.uniform(a, b); }
  gp_Pnt pnt() { double x = u(-1, 1), y = u(-1, 1), z = u(-1, 1); return gp_Pnt(x, y, z); }
  gp_Dir dir() { double x = u(-1, 1), y = u(-1, 1), z = u(-1, 1); return gp_Dir(x, y, z); }
  bool coax = false;
  gp_Ax1 axis;
  gp_Ax3 ax3() {
    gp_Pnt p = coax ? gp_Pnt(axis.Location().XYZ() + u(-1, 1) * axis.Direction().XYZ()) : pnt();
    gp_Dir n = coax ? axis.Direction() : dir();
    gp_Dir v = dir();
    return gp_Ax3(p, n, v);
  }
  gp_Ax2 ax2() { gp_Pnt p = pnt(); gp_Dir n = dir(); gp_Dir v = dir(); return gp_Ax2(p, n, v); }
  gp_Pln pln() { return gp_Pln(ax3()); }
  gp_Cylinder cyl() { gp_Ax3 a = ax3(); return gp_Cylinder(a, u(0.5, 2)); }
  gp_Sphere sph() { gp_Ax3 a = ax3(); return gp_Sphere(a, u(0.5, 2)); }
  gp_Cone cone() { gp_Ax3 a = ax3(); double ang = u(0.2, 1.2); return gp_Cone(a, ang, u(0, 1)); }
  gp_Torus tor() { gp_Ax3 a = ax3(); double R = u(2, 3); return gp_Torus(a, R, u(0.3, 1)); }
  gp_Lin lin() { gp_Pnt p = pnt(); return gp_Lin(p, dir()); }
  gp_Circ circ() { gp_Ax2 a = ax2(); return gp_Circ(a, u(0.5, 2)); }
  gp_Elips elips() { gp_Ax2 a = ax2(); double m = u(0.3, 1); return gp_Elips(a, m * u(1, 3), m); }
};

static double qqg(const IntAna_QuadQuadGeo &q) {
  if (!q.IsDone()) return -1;
  double s = q.NbSolutions() + 10 * (int)q.TypeInter();
  if (q.TypeInter() == IntAna_Point && q.NbSolutions() > 0) s += q.Point(1).X();
  return s;
}
static double icq(const IntAna_IntConicQuad &q) {
  if (!q.IsDone() || q.IsParallel() || q.IsInQuadric()) return -1;
  double s = q.NbPoints();
  if (q.NbPoints() > 0) s += q.Point(1).X() + q.ParamOnConic(1);
  return s;
}
static double iqq(const IntAna_IntQuadQuad &q) {
  if (!q.IsDone() || q.IdenticalElements()) return -1;
  double s = q.NbCurve() + 10 * q.NbPnt();
  for (int i = 1; i <= q.NbCurve(); ++i) { double a, b; q.Curve(i).Domain(a, b); s += b - a; }
  return s;
}

static void bench(const char *name, int reps, const std::function<double(int)> &f) {
  double best = 1e300, sum = 0;
  for (int k = 0; k < 5; ++k) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int rep = 0; rep < reps; ++rep)
      for (int i = 0; i < N; ++i) s += f(i);
    double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (reps * N);
    if (ns < best) best = ns;
    sum = s / reps;
  }
  std::printf("%-14s %10.1f %.16e\n", name, best, sum);
}

int main() {
  G g;
  std::vector<gp_Pln> P1, P2;
  std::vector<gp_Cylinder> C1, C2;
  std::vector<gp_Sphere> S1, S2;
  std::vector<gp_Cone> K1, K2;
  std::vector<gp_Torus> T1, T2;
  std::vector<gp_Lin> L;
  std::vector<gp_Circ> O;
  std::vector<gp_Elips> E;
  for (int i = 0; i < N; ++i) {
    g.coax = i % 2 == 1;
    gp_Pnt o = g.pnt();
    g.axis = gp_Ax1(o, g.dir());
    P1.push_back(g.pln()); P2.push_back(g.pln());
    C1.push_back(g.cyl()); C2.push_back(g.cyl());
    S1.push_back(g.sph()); S2.push_back(g.sph());
    K1.push_back(g.cone()); K2.push_back(g.cone());
    T1.push_back(g.tor()); T2.push_back(g.tor());
    L.push_back(g.lin()); O.push_back(g.circ()); E.push_back(g.elips());
  }
  const double ta = 1e-12, t = 1e-7;
  const int R = 200;
  bench("pln_pln", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(P1[i], P2[i], ta, t)); });
  bench("pln_cyl", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(P1[i], C1[i], ta, t, 0)); });
  bench("pln_sph", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(P1[i], S1[i])); });
  bench("pln_cone", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(P1[i], K1[i], ta, t)); });
  bench("cyl_cyl", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(C1[i], C2[i], t)); });
  bench("cyl_sph", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(C1[i], S1[i], t)); });
  bench("cyl_cone", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(C1[i], K1[i], t)); });
  bench("sph_sph", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(S1[i], S2[i], t)); });
  bench("sph_cone", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(S1[i], K1[i], t)); });
  bench("cone_cone", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(K1[i], K2[i], t)); });
  bench("pln_tor", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(P1[i], T1[i], t)); });
  bench("cyl_tor", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(C1[i], T1[i], t)); });
  bench("cone_tor", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(K1[i], T1[i], t)); });
  bench("sph_tor", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(S1[i], T1[i], t)); });
  bench("tor_tor", R, [&](int i) { return qqg(IntAna_QuadQuadGeo(T1[i], T2[i], t)); });
  bench("icq_lin_cyl", R, [&](int i) { return icq(IntAna_IntConicQuad(L[i], IntAna_Quadric(C1[i]))); });
  bench("icq_lin_pln", R, [&](int i) { return icq(IntAna_IntConicQuad(L[i], P1[i], ta, t, 0)); });
  bench("icq_circ_sph", R, [&](int i) { return icq(IntAna_IntConicQuad(O[i], IntAna_Quadric(S1[i]))); });
  bench("icq_circ_pln", R, [&](int i) { return icq(IntAna_IntConicQuad(O[i], P1[i], ta, t)); });
  bench("icq_elips_cone", R, [&](int i) { return icq(IntAna_IntConicQuad(E[i], IntAna_Quadric(K1[i]))); });
  bench("iqq_cyl_cyl", 20, [&](int i) { return iqq(IntAna_IntQuadQuad(C1[i], IntAna_Quadric(C2[i]), t)); });
  bench("iqq_cyl_sph", 20, [&](int i) { return iqq(IntAna_IntQuadQuad(C1[i], IntAna_Quadric(S1[i]), t)); });
  bench("iqq_cone_cone", 20, [&](int i) { return iqq(IntAna_IntQuadQuad(K1[i], IntAna_Quadric(K2[i]), t)); });
  bench("iqq_cone_sph", 20, [&](int i) { return iqq(IntAna_IntQuadQuad(K1[i], IntAna_Quadric(S1[i]), t)); });
  return 0;
}
