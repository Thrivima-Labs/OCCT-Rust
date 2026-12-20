// Benchmark for occt-convert against OCCT 8.0.2 (pair: crates/occt-convert/examples/bench.rs). Same inputs
// (splitmix64, seed 0xc0b5), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden:
//   make -C oracle bin/convert_bench && oracle/bin/convert_bench
#include "oracle.hxx"
#include <Convert_CircleToBSplineCurve.hxx>
#include <Convert_CompBezierCurvesToBSplineCurve.hxx>
#include <Convert_EllipseToBSplineCurve.hxx>
#include <Convert_HyperbolaToBSplineCurve.hxx>
#include <Convert_SphereToBSplineSurface.hxx>
#include <Convert_TorusToBSplineSurface.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_BSplineCurveToBezierCurve.hxx>
#include <GeomConvert_CompCurveToBSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <chrono>
#include <cstdio>
#include <gp_Circ2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <vector>

static const int N = 1024;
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
  std::printf("%-26s %9.2f  %.17e\n", name, best, sum);
}

static occ::handle<Geom_BSplineCurve> randomCurve(oracle::Rng &r, double x0) {
  const int deg = 3, nk = 20;
  NCollection_Array1<double> K(1, nk);
  NCollection_Array1<int> M(1, nk);
  double k = 0;
  for (int i = 1; i <= nk; ++i) { K(i) = k; k += r.uniform(0.5, 1.5); M(i) = (i == 1 || i == nk) ? deg + 1 : 1; }
  int np = nk + deg - 1;
  NCollection_Array1<gp_Pnt> P(1, np);
  for (int i = 1; i <= np; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); P(i) = gp_Pnt(x, y, z); }
  P(1) = gp_Pnt(x0, 0, 0);
  P(np) = gp_Pnt(x0 + 1, 0, 0);
  return new Geom_BSplineCurve(P, K, M, deg);
}

int main() {
  oracle::Rng r(0xc0b5u);
  std::vector<double> a(N), b(N), c(N), d(N);
  for (int i = 0; i < N; ++i) {
    a[i] = r.uniform(-3, 3);
    b[i] = r.uniform(0.5, 6);
    c[i] = r.uniform(1, 10);
    d[i] = r.uniform(0.1, 0.9);
  }
  gp_Ax2d ax(gp_Pnt2d(1, 2), gp_Dir2d(0.6, 0.8));
  bench("circle_arc_tgt", 20, [&](int i) {
    Convert_CircleToBSplineCurve cv(gp_Circ2d(ax, c[i]), a[i], a[i] + b[i], Convert_TgtThetaOver2);
    return cv.Pole(2).X();
  });
  bench("circle_arc_polynomial", 20, [&](int i) {
    Convert_CircleToBSplineCurve cv(gp_Circ2d(ax, c[i]), a[i], a[i] + b[i], Convert_Polynomial);
    return cv.Pole(2).X();
  });
  bench("ellipse_arc_quasiangular", 20, [&](int i) {
    Convert_EllipseToBSplineCurve cv(gp_Elips2d(ax, c[i], c[i] * d[i]), a[i], a[i] + b[i], Convert_QuasiAngular);
    return cv.Pole(2).X();
  });
  bench("hyperbola_arc", 20, [&](int i) {
    Convert_HyperbolaToBSplineCurve cv(gp_Hypr2d(ax, c[i], c[i] * d[i]), a[i] * 0.5, a[i] * 0.5 + 1);
    return cv.Pole(2).X();
  });
  gp_Ax3 a3(gp_Pnt(1, 2, 3), gp_Dir(0, 0.6, 0.8), gp_Dir(1, 0, 0));
  bench("sphere_patch", 20, [&](int i) {
    Convert_SphereToBSplineSurface cv(gp_Sphere(a3, c[i]), a[i], a[i] + b[i], -d[i], d[i]);
    return cv.Pole(2, 2).X();
  });
  bench("torus_full", 20, [&](int i) {
    Convert_TorusToBSplineSurface cv(gp_Torus(a3, c[i], c[i] * d[i]));
    return cv.Pole(2, 2).X();
  });
  std::vector<NCollection_Array1<gp_Pnt>> bez;
  for (int k = 0; k < 4; ++k) {
    NCollection_Array1<gp_Pnt> P(1, 4);
    for (int j = 1; j <= 4; ++j) P(j) = gp_Pnt(k * 3 + j - 1, r.uniform(-1, 1), r.uniform(-1, 1));
    if (k > 0) P(1) = bez.back()(4);
    bez.push_back(P);
  }
  bench("comp_bezier_curves", 20, [&](int i) {
    Convert_CompBezierCurvesToBSplineCurve cv(1e-6 * (1 + i % 2));
    for (auto &p : bez) cv.AddCurve(p);
    cv.Perform();
    return (double)cv.NbPoles();
  });
  occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(1, 2, 3), gp_Dir(0, 0.6, 0.8), gp_Dir(1, 0, 0)), 4);
  bench("curve_to_bspline_circle", 10, [&](int i) {
    occ::handle<Geom_TrimmedCurve> t = new Geom_TrimmedCurve(circ, a[i], a[i] + b[i]);
    return GeomConvert::CurveToBSplineCurve(t)->Pole(2).X();
  });
  occ::handle<Geom_CylindricalSurface> cyl = new Geom_CylindricalSurface(a3, 3);
  bench("surface_to_bspline_cyl", 10, [&](int i) {
    occ::handle<Geom_RectangularTrimmedSurface> t = new Geom_RectangularTrimmedSurface(cyl, a[i], a[i] + b[i], -c[i], c[i]);
    return GeomConvert::SurfaceToBSplineSurface(t)->Pole(2, 2).X();
  });
  occ::handle<Geom_BSplineCurve> bs = randomCurve(r, 0);
  bench("split_bspline_curve", 10, [&](int i) {
    double u1 = 1 + d[i], u2 = 1 + d[i] + b[i] * 2;
    return GeomConvert::SplitBSplineCurve(bs, u1, u2, 1e-9)->Pole(2).X();
  });
  bench("bspline_to_bezier", 5, [&](int i) {
    GeomConvert_BSplineCurveToBezierCurve cv(bs);
    return cv.Arc(1 + i % cv.NbArcs())->Pole(2).X();
  });
  occ::handle<Geom_BSplineCurve> bs2 = randomCurve(r, 1), bs3 = randomCurve(r, 2);
  bench("comp_curve_3", 5, [&](int i) {
    GeomConvert_CompCurveToBSplineCurve cc(bs);
    cc.Add(bs2, 1e-7, true, i % 2 == 0, 0);
    cc.Add(bs3, 1e-7);
    return cc.BSplineCurve()->Pole(2).X();
  });
}
