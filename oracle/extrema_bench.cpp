// Benchmark for occt-extrema (and occt-geom's GeomAdaptor_Surface) against OCCT 8.0.2 (pair:
// crates/occt-extrema/examples/bench.rs). Same objects, same inputs (splitmix64, seed 0xe7b3), same loops:
//  - adaptor_d0/d1_<kind>: GeomAdaptor_Surface D0 / D1 on each elementary surface and a bicubic B-spline surface;
//  - extpc_<kind>: Extrema_ExtPC(P, GeomAdaptor_Curve) per curve kind (adaptor built once);
//  - extps_<kind>: Extrema_ExtPS(P, GeomAdaptor_Surface, 1e-9, 1e-9) per elementary kind;
//  - projlib_*: GeomProjLib::Curve2d of a circle / B-spline lying in a plane, GeomProjLib::ProjectOnPlane (keep).
// Prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it directly,
//   make -C oracle bin/extrema_bench && oracle/bin/extrema_bench
#include "oracle.hxx"
#include <Extrema_ExtPC.hxx>
#include <Extrema_ExtPS.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomProjLib.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <gp_Pnt2d.hxx>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

static const int N = 1024;
static volatile double sink;

template <class F> static void bench(const std::string &name, int reps, const F &f) {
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
  std::printf("%-28s %10.2f  %.17g\n", name.c_str(), best, sum);
}

int main() {
  oracle::Rng r(0xe7b3u);
  gp_Pnt O(1, -2, 0.5);
  gp_Ax2 A2(O, gp_Dir(1, 2, 3));
  gp_Ax3 A3(A2);
  // a clamped cubic B-spline curve, 20 knots, poles in [-10, 10]^3
  const int deg = 3, nk = 20;
  NCollection_Array1<double> K(1, nk);
  NCollection_Array1<int> M(1, nk);
  for (int i = 1; i <= nk; ++i) { K(i) = i - 1; M(i) = (i == 1 || i == nk) ? deg + 1 : 1; }
  const int np = nk + deg - 1;
  NCollection_Array1<gp_Pnt> P(1, np);
  for (int i = 1; i <= np; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); P(i) = gp_Pnt(x, y, z); }
  occ::handle<Geom_BSplineCurve> bs = new Geom_BSplineCurve(P, K, M, deg);
  NCollection_Array1<gp_Pnt> BP(1, 6);
  for (int i = 1; i <= 6; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); BP(i) = gp_Pnt(x, y, z); }
  occ::handle<Geom_BezierCurve> bz = new Geom_BezierCurve(BP);
  // a bicubic B-spline surface, 8 x 8 knots
  const int nks = 8, nps = nks + deg - 1;
  NCollection_Array1<double> KS(1, nks);
  NCollection_Array1<int> MS(1, nks);
  for (int i = 1; i <= nks; ++i) { KS(i) = i - 1; MS(i) = (i == 1 || i == nks) ? deg + 1 : 1; }
  NCollection_Array2<gp_Pnt> SP(1, nps, 1, nps);
  for (int i = 1; i <= nps; ++i)
    for (int j = 1; j <= nps; ++j) SP(i, j) = gp_Pnt(i, j, r.uniform(-1, 1));
  occ::handle<Geom_BSplineSurface> bss = new Geom_BSplineSurface(SP, KS, KS, MS, MS, deg, deg);

  std::vector<double> us(N), vs(N);
  std::vector<gp_Pnt> pts(N);
  for (int i = 0; i < N; ++i) { us[i] = r.uniform(0, 6.283185307179586); vs[i] = r.uniform(-1, 1); }
  for (int i = 0; i < N; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); pts[i] = gp_Pnt(x, y, z); }

  const char *sk[] = {"plane", "cylinder", "cone", "sphere", "torus", "bspline"};
  occ::handle<Geom_Surface> surfs[] = {new Geom_Plane(A3), new Geom_CylindricalSurface(A3, 3), new Geom_ConicalSurface(A3, 0.4, 3),
                                       new Geom_SphericalSurface(A3, 3), new Geom_ToroidalSurface(A3, 5, 2), bss};
  for (int k = 0; k < 6; ++k) {
    GeomAdaptor_Surface ad(surfs[k]);
    bool b = k == 5;
    bench(std::string("adaptor_d0_") + sk[k], 200, [&](int i) {
      double u = b ? us[i] : us[i], v = b ? vs[i] + 1 : vs[i];
      gp_Pnt p = ad.Value(u, v);
      return p.X() + p.Y() + p.Z();
    });
    bench(std::string("adaptor_d1_") + sk[k], 200, [&](int i) {
      double u = us[i], v = b ? vs[i] + 1 : vs[i];
      gp_Pnt p; gp_Vec du, dv;
      ad.D1(u, v, p, du, dv);
      return p.X() + du.Y() + dv.Z();
    });
  }

  const char *ck[] = {"line", "circle", "ellipse", "bezier", "bspline"};
  occ::handle<Geom_Curve> curves[] = {new Geom_Line(gp_Ax1(O, A2.Direction())), new Geom_Circle(A2, 3), new Geom_Ellipse(A2, 5, 2), bz, bs};
  const int creps[] = {200, 50, 20, 2, 1};
  for (int k = 0; k < 5; ++k) {
    GeomAdaptor_Curve ad(curves[k]);
    bench(std::string("extpc_") + ck[k], creps[k], [&](int i) {
      Extrema_ExtPC e(pts[i], ad);
      double s = 0;
      if (e.IsDone()) { s += e.NbExt(); for (int j = 1; j <= e.NbExt(); ++j) s += e.SquareDistance(j); }
      return s;
    });
  }
  for (int k = 0; k < 5; ++k) {
    GeomAdaptor_Surface ad(surfs[k]);
    bench(std::string("extps_") + sk[k], 50, [&](int i) {
      Extrema_ExtPS e(pts[i], ad, 1e-9, 1e-9);
      double s = 0;
      if (e.IsDone()) { s += e.NbExt(); for (int j = 1; j <= e.NbExt(); ++j) s += e.SquareDistance(j); }
      return s;
    });
  }

  // ProjLib: curves in the plane z = 0 of A3, projected to its parameter space; a B-spline projected onto it.
  occ::handle<Geom_Plane> pl = new Geom_Plane(A3);
  occ::handle<Geom_Curve> cin = new Geom_Circle(A2, 3);
  NCollection_Array1<gp_Pnt> PP(1, np);
  for (int i = 1; i <= np; ++i) PP(i) = pl->Value(P(i).X(), P(i).Y());
  occ::handle<Geom_Curve> bin = new Geom_BSplineCurve(PP, K, M, deg);
  bench("projlib_curve2d_circle", 20, [&](int i) {
    occ::handle<Geom2d_Curve> c = GeomProjLib::Curve2d(cin, pl);
    return c->Value(us[i]).X();
  });
  bench("projlib_curve2d_bspline", 5, [&](int i) {
    occ::handle<Geom2d_Curve> c = GeomProjLib::Curve2d(bin, pl);
    return c->Value(us[i]).Y();
  });
  bench("projlib_onplane_bspline", 5, [&](int i) {
    occ::handle<Geom_Curve> c = GeomProjLib::ProjectOnPlane(bs, pl, A3.Direction(), true);
    return c->Value(us[i]).Z();
  });
  return 0;
}
