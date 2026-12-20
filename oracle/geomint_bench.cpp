// Benchmark pair for crates/occt-geomint/examples/bench.rs (same splitmix64 inputs, best of 5, equal checksums).
#include "oracle.hxx"

#include <GeomAdaptor_Surface.hxx>
#include <GeomInt_IntSS.hxx>
#include <GeomInt_WLApprox.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <IntPatch_Intersection.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <NCollection_Array2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cmath>
#include <cstdio>

using oracle::Rng;

static double curve_sum(const occ::handle<Geom_Curve>& c) {
  if (auto b = occ::down_cast<Geom_BSplineCurve>(c)) {
    double s = b->Degree() + b->NbPoles();
    for (int i = 1; i <= b->NbPoles(); ++i) {
      gp_Pnt p = b->Pole(i);
      s += p.X() + p.Y() + p.Z();
    }
    return s;
  }
  double f = c->FirstParameter(), l = c->LastParameter();
  if (!std::isfinite(f)) f = -1.0;
  if (!std::isfinite(l)) l = 1.0;
  gp_Pnt p = c->Value(0.5 * (f + l));
  return p.X() + p.Y() + p.Z();
}

static occ::handle<Geom_BezierSurface> make_bez(Rng& rng, bool tilt) {
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i) {
    for (int j = 1; j <= 4; ++j) {
      double u = (i - 1.0) / 3.0 - 0.5;
      double v = (j - 1.0) / 3.0 - 0.5;
      double x = 4.0 * u;
      double y = 4.0 * v;
      double z = 1.5 * rng.uniform(-1.0, 1.0);
      if (tilt) {
        double tx = x, tz = z;
        x = tx * 0.6 - tz * 0.8;
        z = tx * 0.8 + tz * 0.6;
      }
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  }
  return new Geom_BezierSurface(poles);
}

template <typename Fn>
static void bench(const char* name, int iters, Fn fn) {
  double best = 1e30;
  double sum = 0.0;
  for (int run = 0; run < 5; ++run) {
    sum = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iters; ++i) sum += fn(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best) best = ns;
  }
  std::printf("%-24s %10.1f ns/op   checksum %.12e\n", name, best, sum);
}

int main() {
  Rng rng(0x6E01BEEFull);
  gp_Ax3 z0(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  occ::handle<Geom_Surface> pln = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0.7), gp_Dir(0, 0, 1)));
  occ::handle<Geom_Surface> sph = new Geom_SphericalSurface(z0, 2.5);
  occ::handle<Geom_Surface> c1 = new Geom_CylindricalSurface(z0, 2.0);
  occ::handle<Geom_Surface> c2 = new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2);
  occ::handle<Geom_Surface> pln_t = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0.1), gp_Dir(0.1, -0.2, 1.0)));
  occ::handle<Geom_Surface> b1 = make_bez(rng, false);
  occ::handle<Geom_Surface> b2 = make_bez(rng, true);

  // Synthetic 50-point walking line.
  occ::handle<IntSurf_LineOn2S> lon = new IntSurf_LineOn2S();
  for (int k = 0; k < 50; ++k) {
    double t = (double)k / 49.0;
    IntSurf_PntOn2S p;
    p.SetValue(gp_Pnt(3.0 * t + std::sin(2.0 * t), 2.0 * t * t + 0.5 * std::cos(2.0 * t), 0.3 * std::sin(4.0 * t)),
               2.0 * t, 1.5 * t + 0.1 * std::cos(2.5 * t), -t, 0.8 * t);
    lon->Add(p);
  }
  occ::handle<IntPatch_WLine> wl_syn = new IntPatch_WLine(lon, false);

  // Precomputed cyl/cyl walking line for direct WLApprox bench.
  occ::handle<GeomAdaptor_Surface> hc1 = new GeomAdaptor_Surface(c1);
  occ::handle<GeomAdaptor_Surface> hc2 = new GeomAdaptor_Surface(c2);
  occ::handle<Adaptor3d_TopolTool> d1 = new Adaptor3d_TopolTool(hc1);
  occ::handle<Adaptor3d_TopolTool> d2 = new Adaptor3d_TopolTool(hc2);
  IntPatch_Intersection ip;
  ip.SetTolerances(1e-7, 1e-7, 0.001, 0.1);
  ip.Perform(hc1, d1, hc2, d2, 1e-7, 1e-7, true, false, true);
  occ::handle<IntPatch_WLine> wl_cc = occ::down_cast<IntPatch_WLine>(ip.Line(1));

  const double tol = 1e-7;
  bench("intss_plane_sphere", 200, [&](int) {
    GeomInt_IntSS iss(pln, sph, tol, true, false, false);
    double s = 0.0;
    for (int i = 1; i <= iss.NbLines(); ++i) s += curve_sum(iss.Line(i));
    return s;
  });
  bench("intss_cyl_cyl", 20, [&](int) {
    GeomInt_IntSS iss(c1, c2, tol, true, true, true);
    double s = 0.0;
    for (int i = 1; i <= iss.NbLines(); ++i) s += curve_sum(iss.Line(i));
    return s;
  });
  bench("intss_plane_bezier", 20, [&](int) {
    GeomInt_IntSS iss(pln_t, b1, tol, true, true, true);
    double s = 0.0;
    for (int i = 1; i <= iss.NbLines(); ++i) s += curve_sum(iss.Line(i));
    return s;
  });
  bench("intss_bezier_bezier", 10, [&](int) {
    GeomInt_IntSS iss(b1, b2, tol, true, true, true);
    double s = 0.0;
    for (int i = 1; i <= iss.NbLines(); ++i) s += curve_sum(iss.Line(i));
    return s;
  });
  bench("wl_approx_line", 50, [&](int) {
    GeomInt_WLApprox app;
    app.SetParameters(1e-5, 1e-5, 4, 8, 0, 30, true, Approx_ChordLength);
    app.Perform(wl_syn, true, true, false, 1, 50);
    const auto& m = app.Value(1);
    return m.Degree() + m.NbPoles() + app.TolReached3d() + app.TolReached2d();
  });
  bench("wl_approx_cyl_cyl", 20, [&](int) {
    GeomInt_WLApprox app;
    app.SetParameters(1e-7, 1e-7, 4, 8, 0, 30, true, Approx_ChordLength);
    app.Perform(hc1, hc2, wl_cc, true, true, true, 1, wl_cc->NbPnts());
    const auto& m = app.Value(1);
    return m.Degree() + m.NbPoles() + app.TolReached3d() + app.TolReached2d();
  });
  return 0;
}
