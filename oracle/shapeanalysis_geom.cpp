// Oracle for ShapeAnalysis static period utils, ShapeAnalysis_Curve, ShapeAnalysis_Surface,
// and ShapeAnalysis_WireOrder.
#include "oracle.hxx"

#include <Bnd_Box.hxx>
#include <Bnd_Box2d.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_Sequence.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis.hxx>
#include <ShapeAnalysis_Curve.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <ShapeAnalysis_WireOrder.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_XY.hxx>
#include <gp_XYZ.hxx>

#include <cmath>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::Rng;
using oracle::str;

static void emit_adjust_period(Out& out, Rng& rng) {
  double pi2 = 2.0 * M_PI;
  // Edge cases
  struct EC { double val, to, p; };
  EC ecs[] = {
    {0.0, 0.0, pi2},
    {M_PI, 0.0, pi2},
    {M_PI + 1e-12, 0.0, pi2},
    {-M_PI - 1e-12, 0.0, pi2},
    {10.0 * pi2 + 0.3, 0.0, pi2},
    {-5.0 * pi2 - 1.2, 1.0, pi2},
    {3.5, 0.0, 1e-120},
    {3.5, 0.0, 0.0},
    {3.5, 0.0, -pi2},
  };
  for (auto& e : ecs) {
    double r = ShapeAnalysis::AdjustByPeriod(e.val, e.to, e.p);
    out.case_("{\"op\":\"adjust_by_period\",\"in\":" + arr({e.val, e.to, e.p}) +
              ",\"out\":" + num(r) + "}");
  }
  for (int i = 0; i < 300; ++i) {
    double val = rng.uniform(-50.0, 50.0);
    double to = rng.uniform(-20.0, 20.0);
    double p = rng.uniform(0.05, 15.0);
    double r = ShapeAnalysis::AdjustByPeriod(val, to, p);
    double rt = ShapeAnalysis::AdjustToPeriod(val, to - 0.5 * p, to + 0.5 * p);
    out.case_("{\"op\":\"adjust_period\",\"in\":" + arr({val, to, p}) +
              ",\"by\":" + num(r) + ",\"to\":" + num(rt) + "}");
  }
}

static void emit_curve_ops(Out& out, Rng& rng) {
  ShapeAnalysis_Curve sac;
  gp_Ax2 ax2(gp_Pnt(1.0, -0.5, 0.25), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0));
  occ::handle<Geom_Curve> line = new Geom_Line(gp_Pnt(0.0, 1.0, -1.0), gp_Dir(1.0, 2.0, -0.5));
  occ::handle<Geom_Curve> circ = new Geom_Circle(ax2, 3.0);
  occ::handle<Geom_Curve> elip = new Geom_Ellipse(ax2, 4.0, 2.0);
  NCollection_Array1<gp_Pnt> bez_poles(1, 4);
  bez_poles(1) = gp_Pnt(0, 0, 0);
  bez_poles(2) = gp_Pnt(1, 2, 0.5);
  bez_poles(3) = gp_Pnt(3, 1.5, -0.5);
  bez_poles(4) = gp_Pnt(4, 0, 0);
  occ::handle<Geom_Curve> bez = new Geom_BezierCurve(bez_poles);

  const char* names[] = {"line", "circle", "ellipse", "bezier"};
  occ::handle<Geom_Curve> curves[] = {line, circ, elip, bez};
  double cfs[] = {-5.0, 0.0, 0.0, 0.0};
  double cls[] = {5.0, 2.0 * M_PI, 2.0 * M_PI, 1.0};

  for (int ci = 0; ci < 4; ++ci) {
    for (int i = 0; i < 60; ++i) {
      gp_Pnt q(rng.uniform(-6, 6), rng.uniform(-6, 6), rng.uniform(-4, 4));
      gp_Pnt proj;
      double par = 0.0;
      double d = sac.Project(curves[ci], q, 1e-6, proj, par, cfs[ci], cls[ci], true);
      out.case_("{\"op\":\"curve_proj\",\"kind\":" + str(names[ci]) +
                ",\"q\":" + arr({q.X(), q.Y(), q.Z()}) +
                ",\"out\":" + arr({d, par, proj.X(), proj.Y(), proj.Z()}) + "}");
    }
    gp_XYZ n(0, 0, 0);
    bool pl = ShapeAnalysis_Curve::IsPlanar(curves[ci], n, 1e-6);
    bool cl = ShapeAnalysis_Curve::IsClosed(curves[ci], 1e-6);
    bool pe = ShapeAnalysis_Curve::IsPeriodic(curves[ci]);
    out.case_("{\"op\":\"curve_props\",\"kind\":" + str(names[ci]) +
              ",\"pl\":" + (pl ? "1" : "0") + ",\"n\":" + arr({n.X(), n.Y(), n.Z()}) +
              ",\"cl\":" + (cl ? "1" : "0") + ",\"pe\":" + (pe ? "1" : "0") + "}");
  }

  // IsPlanar points
  for (int i = 0; i < 40; ++i) {
    NCollection_Array1<gp_Pnt> pts(1, 5);
    std::vector<double> flat;
    bool make_planar = (i % 2 == 0);
    for (int j = 1; j <= 5; ++j) {
      double x = rng.uniform(-5, 5);
      double y = rng.uniform(-5, 5);
      double z = make_planar ? (0.3 * x - 0.7 * y + 1.2) : rng.uniform(-3, 3);
      pts(j) = gp_Pnt(x, y, z);
      flat.push_back(x); flat.push_back(y); flat.push_back(z);
    }
    gp_XYZ n(0, 0, 0);
    bool pl = ShapeAnalysis_Curve::IsPlanar(pts, n, 1e-6);
    out.case_("{\"op\":\"is_planar_pts\",\"pts\":" + arr(flat) +
              ",\"pl\":" + (pl ? "1" : "0") + ",\"n\":" + arr({n.X(), n.Y(), n.Z()}) + "}");
  }

  // FillBndBox (approx & exact) on 2D circle & bezier
  occ::handle<Geom2d_Curve> c2d = new Geom2d_Circle(gp_Ax2d(gp_Pnt2d(1.0, -2.0), gp_Dir2d(1.0, 0.0)), 2.5);
  for (int i = 0; i < 30; ++i) {
    double f = rng.uniform(0.0, 3.0);
    double l = f + rng.uniform(0.2, 3.5);
    bool exact = (i % 2 == 1);
    Bnd_Box2d b;
    sac.FillBndBox(c2d, f, l, 20, exact, b);
    double x0, y0, x1, y1;
    b.Get(x0, y0, x1, y1);
    out.case_("{\"op\":\"fill_bnd_box\",\"f\":" + num(f) + ",\"l\":" + num(l) +
              ",\"exact\":" + (exact ? "1" : "0") +
              ",\"out\":" + arr({x0, y0, x1, y1}) + "}");
  }

  // SelectForwardSeam
  for (int i = 0; i < 20; ++i) {
    double x1 = rng.uniform(-5, 5), y1 = rng.uniform(-5, 5);
    double x2 = rng.uniform(-5, 5), y2 = rng.uniform(-5, 5);
    double dx = (i % 4 == 0) ? 1.0 : (i % 4 == 1) ? -1.0 : 0.0;
    double dy = (i % 4 == 2) ? 1.0 : (i % 4 == 3) ? -1.0 : 0.0;
    occ::handle<Geom2d_Curve> l1 = new Geom2d_Line(gp_Pnt2d(x1, y1), gp_Dir2d(dx, dy));
    occ::handle<Geom2d_Curve> l2 = new Geom2d_Line(gp_Pnt2d(x2, y2), gp_Dir2d(dx, dy));
    int s = sac.SelectForwardSeam(l1, l2);
    out.case_("{\"op\":\"select_seam\",\"in\":" + arr({x1, y1, x2, y2, dx, dy}) +
              ",\"out\":" + std::to_string(s) + "}");
  }

  // ValidateRange on circle & line & bezier
  for (int i = 0; i < 20; ++i) {
    double f = rng.uniform(-2, 8), l = rng.uniform(-2, 8);
    double f1 = f, l1 = l;
    bool ok1 = sac.ValidateRange(circ, f1, l1, 1e-6);
    out.case_("{\"op\":\"validate_range\",\"kind\":\"circle\",\"in\":" + arr({f, l}) +
              ",\"ok\":" + (ok1 ? "1" : "0") + ",\"out\":" + arr({f1, l1}) + "}");
  }
}

static void emit_surface_ops(Out& out, Rng& rng) {
  gp_Ax3 ax3(gp_Pnt(0.5, -0.25, 0.75), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0));
  occ::handle<Geom_Surface> pln = new Geom_Plane(ax3);
  occ::handle<Geom_Surface> cyl = new Geom_CylindricalSurface(ax3, 2.5);
  occ::handle<Geom_Surface> cone = new Geom_ConicalSurface(ax3, 0.4, 1.5);
  occ::handle<Geom_Surface> sph = new Geom_SphericalSurface(ax3, 3.0);
  occ::handle<Geom_Surface> tor = new Geom_ToroidalSurface(ax3, 4.0, 1.0);
  NCollection_Array2<gp_Pnt> bp(1, 3, 1, 3);
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j)
      bp(i, j) = gp_Pnt((i - 1) * 2.0, (j - 1) * 2.0, 0.5 * std::sin((double)(i + j)));
  occ::handle<Geom_Surface> bez = new Geom_BezierSurface(bp);

  const char* names[] = {"plane", "cylinder", "cone", "sphere", "torus", "bezier"};
  occ::handle<Geom_Surface> surfs[] = {pln, cyl, cone, sph, tor, bez};
  for (int si = 0; si < 6; ++si) {
    occ::handle<ShapeAnalysis_Surface> sas = new ShapeAnalysis_Surface(surfs[si]);
    int nbs = sas->NbSingularities(1e-3);
    bool uc = sas->IsUClosed(1e-6);
    bool vc = sas->IsVClosed(1e-6);
    std::vector<double> sing;
    for (int k = 1; k <= nbs; ++k) {
      double pr, fp, lp; gp_Pnt p3; gp_Pnt2d f2, l2; bool uid;
      sas->Singularity(k, pr, p3, f2, l2, fp, lp, uid);
      sing.push_back(pr);
      sing.push_back(p3.X()); sing.push_back(p3.Y()); sing.push_back(p3.Z());
      sing.push_back(uid ? 1.0 : 0.0);
    }
    out.case_("{\"op\":\"surf_meta\",\"kind\":" + str(names[si]) +
              ",\"nbs\":" + std::to_string(nbs) +
              ",\"uc\":" + (uc ? "1" : "0") + ",\"vc\":" + (vc ? "1" : "0") +
              ",\"sing\":" + arr(sing) + "}");
    for (int i = 0; i < 40; ++i) {
      double u0, u1, v0, v1;
      sas->Bounds(u0, u1, v0, v1);
      double ru0 = std::isfinite(u0) && std::abs(u0) < 100 ? u0 : -3.0;
      double ru1 = std::isfinite(u1) && std::abs(u1) < 100 ? u1 : 3.0;
      double rv0 = std::isfinite(v0) && std::abs(v0) < 100 ? v0 : -2.0;
      double rv1 = std::isfinite(v1) && std::abs(v1) < 100 ? v1 : 2.0;
      double u = rng.uniform(ru0, ru1);
      double v = rng.uniform(rv0, rv1);
      gp_Pnt q = surfs[si]->Value(u, v);
      if (i >= 20) q.SetCoord(q.X() + rng.uniform(-0.2, 0.2), q.Y() + rng.uniform(-0.2, 0.2), q.Z() + rng.uniform(-0.2, 0.2));
      gp_Pnt2d uv = sas->ValueOfUV(q, 1e-6);
      double gap = sas->Gap();
      out.case_("{\"op\":\"surf_uv\",\"kind\":" + str(names[si]) +
                ",\"q\":" + arr({q.X(), q.Y(), q.Z()}) +
                ",\"uv\":" + arr({uv.X(), uv.Y()}) +
                ",\"gap\":" + num(gap) + "}");
    }
  }
}

static void emit_wire_order(Out& out, Rng& rng) {
  for (int i = 0; i < 120; ++i) {
    int mode = i % 3; // 0: 3D, 1: 2D, 2: Both
    bool keep_loops = (i % 6 >= 3);
    int n = 3 + (i % 5);
    ShapeAnalysis_WireOrder wo(mode != 1, 1e-6, mode == 2);
    wo.KeepLoopsMode() = keep_loops;
    std::vector<double> data;
    std::vector<gp_XYZ> pts;
    for (int j = 0; j < n; ++j) {
      double ang = 2.0 * M_PI * j / n;
      pts.push_back(gp_XYZ(std::cos(ang), std::sin(ang), (i % 4 == 0) ? 0.0 : 0.2 * j));
    }
    // Shuffle & randomly flip edges
    std::vector<int> perm(n);
    for (int j = 0; j < n; ++j) perm[j] = j;
    for (int j = n - 1; j > 0; --j) {
      int k = (int)(rng.next() % (uint64_t)(j + 1));
      std::swap(perm[j], perm[k]);
    }
    for (int j = 0; j < n; ++j) {
      int idx = perm[j];
      gp_XYZ a = pts[idx];
      gp_XYZ b = pts[(idx + 1) % n];
      if (i % 5 == 0 && j == n - 1) b = b + gp_XYZ(0.5, 0.5, 0.0); // open / gap
      if (rng.next() & 1) std::swap(a, b);
      if (mode == 0) {
        wo.Add(a, b);
        data.push_back(a.X()); data.push_back(a.Y()); data.push_back(a.Z());
        data.push_back(b.X()); data.push_back(b.Y()); data.push_back(b.Z());
      } else if (mode == 1) {
        wo.Add(gp_XY(a.X(), a.Y()), gp_XY(b.X(), b.Y()));
        data.push_back(a.X()); data.push_back(a.Y());
        data.push_back(b.X()); data.push_back(b.Y());
      } else {
        wo.Add(a, b, gp_XY(a.X(), a.Y()), gp_XY(b.X(), b.Y()));
        data.push_back(a.X()); data.push_back(a.Y()); data.push_back(a.Z());
        data.push_back(b.X()); data.push_back(b.Y()); data.push_back(b.Z());
      }
    }
    wo.Perform(true);
    wo.SetChains(1e-5);
    std::vector<double> ord, gaps;
    for (int j = 1; j <= n; ++j) {
      ord.push_back(wo.Ordered(j));
      gaps.push_back(wo.Gap(j));
    }
    int nbc = wo.NbChains();
    std::vector<double> chains;
    for (int j = 1; j <= nbc; ++j) {
      int c1, c2; wo.Chain(j, c1, c2);
      chains.push_back(c1); chains.push_back(c2);
    }
    out.case_("{\"op\":\"wire_order\",\"mode\":" + std::to_string(mode) +
              ",\"kl\":" + (keep_loops ? "1" : "0") +
              ",\"n\":" + std::to_string(n) +
              ",\"data\":" + arr(data) +
              ",\"stat\":" + std::to_string(wo.Status()) +
              ",\"ord\":" + arr(ord) +
              ",\"gaps\":" + arr(gaps) +
              ",\"chains\":" + arr(chains) + "}");
  }
}

int main() {
  Out out;
  out.begin("shapeanalysis_geom");
  Rng rng(0x5EED'0002'2002'BB02ull);
  emit_adjust_period(out, rng);
  emit_curve_ops(out, rng);
  emit_surface_ops(out, rng);
  emit_wire_order(out, rng);
  out.end();
  return 0;
}
