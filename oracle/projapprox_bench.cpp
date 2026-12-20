// Benchmark for occt-projapprox against OCCT 8.0.2 (pair: crates/occt-projapprox/examples/bench.rs).
// Same splitmix64 inputs (seed 0xd1a7b001), same loops; prints "<op> <ns/op> <checksum>" with best of 5 runs.
//   make -C oracle bin/projapprox_bench && oracle/bin/projapprox_bench
#include "oracle.hxx"
#include <Adaptor3d_CurveOnSurface.hxx>
#include <Approx_CurvilinearParameter.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dConvert_ApproxCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomLib_CheckCurveOnSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <ProjLib_CompProjectedCurve.hxx>
#include <ProjLib_ComputeApprox.hxx>
#include <ProjLib_ComputeApproxOnPolarSurface.hxx>
#include <ProjLib_PrjResolve.hxx>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

static const int N = 24;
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
  std::printf("%-26s %11.0f  %.17e\n", name, best, sum);
}

static double sum2(const occ::handle<Geom2d_BSplineCurve> &c) {
  double s = 0;
  for (int i = 1; i <= c->NbPoles(); ++i) s += c->Pole(i).X() + c->Pole(i).Y();
  return s;
}
static double sum3(const occ::handle<Geom_BSplineCurve> &c) {
  double s = 0;
  for (int i = 1; i <= c->NbPoles(); ++i) s += c->Pole(i).X() + c->Pole(i).Y() + c->Pole(i).Z();
  return s;
}

struct Case {
  occ::handle<Geom_BSplineSurface> bsurf;
  occ::handle<Geom_BSplineCurve> c_on_bsurf;
  occ::handle<Geom2d_BSplineCurve> c2d_on_bsurf;
  occ::handle<Geom_BSplineCurve> c_on_cyl;
  occ::handle<Geom_CylindricalSurface> cyl;
  occ::handle<Geom_Plane> plane;
  double line_t1, line_t2;
  gp_Pnt line_p3;
  gp_Dir line_d3;
  gp_Pnt2d line_p2;
  gp_Dir2d line_d2;
  gp_Pnt prj_p;
  gp_Dir prj_d;
  double prj_u0, prj_v0;
  gp_Pnt seg_a;
  gp_Dir seg_d;
  double seg_len;
};

int main() {
  oracle::Rng r(0xd1a7b001u);
  std::vector<Case> cs;
  cs.reserve(N);

  const int deg = 3, np = 5, nku = 3;
  NCollection_Array1<double> ku(1, nku);
  NCollection_Array1<int> mu(1, nku);
  ku(1) = 0.0; ku(2) = 0.5; ku(3) = 1.0;
  mu(1) = 4; mu(2) = 1; mu(3) = 4;

  for (int k = 0; k < N; ++k) {
    Case c;
    NCollection_Array2<gp_Pnt> sp(1, np, 1, np);
    for (int i = 1; i <= np; ++i)
      for (int j = 1; j <= np; ++j)
        sp(i, j) = gp_Pnt((i - 1) * 2.0, (j - 1) * 2.0, r.uniform(-1.0, 1.0));
    c.bsurf = new Geom_BSplineSurface(sp, ku, ku, mu, mu, deg, deg);

    NCollection_Array1<gp_Pnt2d> p2(1, np);
    NCollection_Array1<gp_Pnt> p3(1, np);
    for (int i = 1; i <= np; ++i) {
      double t = (i - 1) / double(np - 1);
      double u = 0.15 + 0.7 * t;
      double v = 0.2 + 0.6 * t + r.uniform(-0.08, 0.08);
      p2(i) = gp_Pnt2d(u, v);
      gp_Pnt spnt = c.bsurf->Value(u, v);
      double ox = r.uniform(-0.05, 0.05);
      double oy = r.uniform(-0.05, 0.05);
      double oz = r.uniform(-0.05, 0.05);
      p3(i) = gp_Pnt(spnt.X() + ox, spnt.Y() + oy, spnt.Z() + oz);
    }
    c.c2d_on_bsurf = new Geom2d_BSplineCurve(p2, ku, mu, deg, false);
    c.c_on_bsurf = new Geom_BSplineCurve(p3, ku, mu, deg, false);

    double rad = r.uniform(2.0, 6.0);
    gp_Ax3 ax0(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
    c.cyl = new Geom_CylindricalSurface(ax0, rad);
    c.plane = new Geom_Plane(ax0);

    NCollection_Array1<gp_Pnt> pc(1, np);
    for (int i = 1; i <= np; ++i) {
      double t = (i - 1) / double(np - 1);
      double u = 0.2 + 2.0 * t;
      double v = r.uniform(-2.0, 2.0);
      pc(i) = c.cyl->Value(u, v);
    }
    c.c_on_cyl = new Geom_BSplineCurve(pc, ku, mu, deg, false);

    c.line_t1 = 0.0;
    c.line_t2 = r.uniform(2.0, 6.0);
    double lx = r.uniform(-3.0, 3.0), ly = r.uniform(-3.0, 3.0), lz = r.uniform(-0.5, 0.5);
    double ang = r.uniform(-3.0, 3.0);
    c.line_p3 = gp_Pnt(lx, ly, lz);
    c.line_d3 = gp_Dir(std::cos(ang), std::sin(ang), 0.1 * std::sin(2.0 * ang));
    double p2x = r.uniform(-3.0, 3.0), p2y = r.uniform(-3.0, 3.0);
    c.line_p2 = gp_Pnt2d(p2x, p2y);
    c.line_d2 = gp_Dir2d(std::cos(ang), std::sin(ang));

    double pu = r.uniform(0.25, 0.75), pv = r.uniform(0.25, 0.75);
    gp_Pnt pp = c.bsurf->Value(pu, pv);
    double px = r.uniform(-0.05, 0.05), py = r.uniform(-0.05, 0.05), pz = r.uniform(-0.1, 0.1);
    c.prj_p = gp_Pnt(pp.X() + px, pp.Y() + py, pp.Z() + pz);
    double dx = r.uniform(-1.0, 1.0), dy = r.uniform(-1.0, 1.0), dz = r.uniform(-1.0, 1.0);
    c.prj_d = gp_Dir(dx, dy, dz);
    c.prj_u0 = pu + r.uniform(-0.05, 0.05);
    c.prj_v0 = pv + r.uniform(-0.05, 0.05);

    double u0 = r.uniform(0.15, 0.3), v0 = r.uniform(0.15, 0.3);
    double u1 = r.uniform(0.7, 0.85), v1 = r.uniform(0.7, 0.85);
    c.seg_a = c.bsurf->Value(u0, v0);
    gp_Pnt b = c.bsurf->Value(u1, v1);
    gp_Vec ab(c.seg_a, b);
    c.seg_len = ab.Magnitude();
    c.seg_d = gp_Dir(ab);
    cs.push_back(c);
  }

  bench("ComputeApprox_Cyl", 2, [&](int i) {
    occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(cs[i].c_on_cyl);
    occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(cs[i].cyl);
    ProjLib_ComputeApprox ca(hc, hs, 1e-4);
    double s = ca.Tolerance();
    if (!ca.BSpline().IsNull()) s += sum2(ca.BSpline());
    return s;
  });

  bench("PolarSurface_BSpline", 2, [&](int i) {
    occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(cs[i].c_on_bsurf);
    occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(cs[i].bsurf);
    ProjLib_ComputeApproxOnPolarSurface p;
    p.SetTolerance(1e-3);
    p.SetMaxSegments(50);
    p.Perform(hc, hs);
    double s = p.Tolerance();
    if (!p.BSpline().IsNull()) s += sum2(p.BSpline());
    return s;
  });

  bench("CheckCOS_LinePlane", 200, [&](int i) {
    const Case &c = cs[i];
    occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(c.plane);
    occ::handle<Geom2d_Curve> c2 = new Geom2d_Line(c.line_p2, c.line_d2);
    occ::handle<Geom_Curve> c3 = new Geom_Line(gp_Ax1(c.line_p3, c.line_d3));
    occ::handle<Geom2dAdaptor_Curve> h2 = new Geom2dAdaptor_Curve(c2, c.line_t1, c.line_t2);
    occ::handle<GeomAdaptor_Curve> h3 = new GeomAdaptor_Curve(c3, c.line_t1, c.line_t2);
    occ::handle<Adaptor3d_CurveOnSurface> hcos = new Adaptor3d_CurveOnSurface(h2, hs);
    GeomLib_CheckCurveOnSurface chk(h3, 1e-7);
    chk.Perform(hcos);
    return chk.MaxDistance() + chk.MaxParameter();
  });

  bench("CheckCOS_BSpline", 10, [&](int i) {
    const Case &c = cs[i];
    occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(c.bsurf);
    occ::handle<Geom2dAdaptor_Curve> h2 = new Geom2dAdaptor_Curve(c.c2d_on_bsurf, 0.0, 1.0);
    occ::handle<GeomAdaptor_Curve> h3 = new GeomAdaptor_Curve(c.c_on_bsurf, 0.0, 1.0);
    occ::handle<Adaptor3d_CurveOnSurface> hcos = new Adaptor3d_CurveOnSurface(h2, hs);
    GeomLib_CheckCurveOnSurface chk(h3, 1e-7);
    chk.Perform(hcos);
    return chk.MaxDistance() + chk.MaxParameter();
  });

  bench("Geom2dConvert_Approx", 20, [&](int i) {
    Geom2dConvert_ApproxCurve ap(cs[i].c2d_on_bsurf, 1e-4, GeomAbs_C1, 20, 8);
    double s = ap.MaxError();
    if (ap.HasResult() && !ap.Curve().IsNull()) s += sum2(ap.Curve());
    return s;
  });

  bench("CurvilinearParameter_3D", 5, [&](int i) {
    occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(cs[i].c_on_bsurf);
    Approx_CurvilinearParameter cp(hc, 1e-3, GeomAbs_C1, 8, 12);
    double s = cp.HasResult() ? cp.MaxError3d() : 0.0;
    if (cp.HasResult() && !cp.Curve3d().IsNull()) s += sum3(cp.Curve3d());
    return s;
  });

  bench("PrjResolve", 200, [&](int i) {
    const Case &c = cs[i];
    GeomAdaptor_Surface hs(c.bsurf);
    GeomAdaptor_Curve hc(new Geom_Line(gp_Ax1(c.prj_p, c.prj_d)), -2.0, 2.0);
    ProjLib_PrjResolve pr(hc, hs, 1);
    pr.Perform(0.0, c.prj_u0, c.prj_v0, gp_Pnt2d(1e-7, 1e-7), gp_Pnt2d(0, 0), gp_Pnt2d(1, 1), 1e-10, true);
    if (!pr.IsDone()) return 0.0;
    auto sol = pr.Solution();
    return sol.X() + sol.Y();
  });

  bench("CompProjectedCurve", 5, [&](int i) {
    const Case &c = cs[i];
    occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(c.bsurf);
    occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(new Geom_Line(gp_Ax1(c.seg_a, c.seg_d)), 0.0, c.seg_len);
    ProjLib_CompProjectedCurve cp(hs, hc, 1e-5, 1e-5, -1.0);
    double s = (double)cp.NbCurves();
    for (int k = 1; k <= cp.NbCurves(); ++k) {
      double ud, uf;
      cp.Bounds(k, ud, uf);
      s += ud + uf + cp.MaxDistance(k);
    }
    return s;
  });

  return 0;
}
