// GCPnts (TKGeomBase) on every adaptor kind the topology layers use: GeomAdaptor_Curve and BRepAdaptor_Curve on 3D
// curve edges (lines, conics, Bezier, B-splines periodic or not, trimmed, offset curves; some moved by a location),
// Geom2dAdaptor_Curve and BRepAdaptor_Curve(E, F) (Adaptor3d_CurveOnSurface) on pcurves of faces of every surface
// kind. Ops per adaptor: Length (whole, with tolerance, on a sub-range), AbscissaPoint (plain, with tolerance, with a
// guess), UniformAbscissa (by abscissa and by number, whole and sub-range), QuasiUniformAbscissa, UniformDeflection
// (with and without control), QuasiUniformDeflection (C0 and C2), TangentialDeflection (three settings).
// Case: {"in": brep text, "k": 0 (3D edge) | 1 (face + pcurve edges), "ops": [{"o", "ad", "a", "r" | "x":1}]}.
// "ad": 0 GeomAdaptor_Curve / Geom2dAdaptor_Curve, 1 BRepAdaptor_Curve (edge, or edge on face), with "ei" the edge
// index for k = 1. "r": [done, n, params..., x y z per point] (Length: [value]; AbscissaPoint: [done, param]).
#include "badapt_common.hxx"
#include <BRepAdaptor_Curve.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GCPnts_QuasiUniformAbscissa.hxx>
#include <GCPnts_QuasiUniformDeflection.hxx>
#include <GCPnts_TangentialDeflection.hxx>
#include <GCPnts_UniformAbscissa.hxx>
#include <GCPnts_UniformDeflection.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <TopoDS_Iterator.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <chrono>
#include <map>

using namespace ba;

static std::string ops;
static int nops = 0, nthrow = 0;

static std::map<std::string, double> tm;
template <class F> static void op(const char *name, int ad, int ei, const V &a, F &&f) {
  if (std::getenv("GC_DEBUG")) std::fprintf(stderr, "op %s ad %d ei %d\n", name, ad, ei);
  auto t0 = std::chrono::steady_clock::now();
  struct T { const char *n; std::chrono::steady_clock::time_point t0; ~T() { tm[n] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); } } tt{name, t0};
  std::string s = std::string("{\"o\":\"") + name + "\",\"ad\":" + std::to_string(ad) + ",\"ei\":" + std::to_string(ei) +
                  ",\"a\":" + oracle::arr(a);
  try {
    V r = f();
    s += ",\"r\":" + oracle::arr(r);
  } catch (const Standard_Failure &) {
    s += ",\"x\":1";
    ++nthrow;
  }
  ops += (nops++ ? ",\n" : "") + s + "}";
}

static gp_Pnt P(const gp_Pnt &p) { return p; }
static gp_Pnt P(const gp_Pnt2d &p) { return gp_Pnt(p.X(), p.Y(), 0); }

template <class T> static V seq(const T &g, bool done) {
  V r{(double)done};
  if (!done) return r;
  int n = g.NbPoints();
  r.push_back(n);
  // Long sequences: every s-th parameter and the last (golden size).
  int st = n > 256 ? n / 128 : 1;
  for (int i = 1; i <= n; ++i)
    if ((i - 1) % st == 0 || i == n) r.push_back(g.Parameter(i));
  return r;
}
template <class T> static V seqp(const T &g, bool done) {
  V r = seq(g, done);
  if (!done || g.NbPoints() > 64) return r;  // points only for short sequences (golden size)
  for (int i = 1; i <= g.NbPoints(); ++i) put(r, P(g.Value(i)));
  return r;
}

/// The ops on one adaptor (3D or 2D).
template <class C> static void run(Rng &r, const C &c, int ad, int ei, bool skipUA = false) {
  double f = c.FirstParameter(), l = c.LastParameter();
  if (Precision::IsInfinite(f) || Precision::IsInfinite(l)) return;
  double a = r.uniform(f, l), b = r.uniform(f, l);
  if (a > b) std::swap(a, b);
  if (b - a < 1e-6) { a = f; b = l; }
  double L = 0;
  try { L = GCPnts_AbscissaPoint::Length(c); } catch (const Standard_Failure &) { L = 0; }
  op("len", ad, ei, {}, [&] { return V{GCPnts_AbscissaPoint::Length(c)}; });
  double tl = r.next() % 2 ? 1e-6 : 1e-3;
  op("lent", ad, ei, {tl}, [&] { return V{GCPnts_AbscissaPoint::Length(c, tl)}; });
  op("lenr", ad, ei, {a, b}, [&] { return V{GCPnts_AbscissaPoint::Length(c, a, b)}; });
  if (!(L > 1e-9) || L > 1e6) return;
  {
    double ab = L * r.uniform(-0.9, 0.9), u0 = r.uniform(f, l);
    if (r.next() % 4 == 0) u0 = f;
    op("ap", ad, ei, {ab, u0}, [&] { GCPnts_AbscissaPoint g(c, ab, u0); return V{(double)g.IsDone(), g.IsDone() ? g.Parameter() : 0.0}; });
    double tol = r.next() % 2 ? 1e-7 : 1e-4;
    op("apt", ad, ei, {tol, ab, u0}, [&] { GCPnts_AbscissaPoint g(tol, c, ab, u0); return V{(double)g.IsDone(), g.IsDone() ? g.Parameter() : 0.0}; });
    double ab2 = L * r.uniform(0.01, 0.5), ui = r.uniform(f, l);
    op("apg", ad, ei, {ab2, f, ui}, [&] { GCPnts_AbscissaPoint g(c, ab2, f, ui); return V{(double)g.IsDone(), g.IsDone() ? g.Parameter() : 0.0}; });
    op("apgt", ad, ei, {ab2, f, ui, tol}, [&] { GCPnts_AbscissaPoint g(c, ab2, f, ui, tol); return V{(double)g.IsDone(), g.IsDone() ? g.Parameter() : 0.0}; });
  }
  {
    double k = 2 + (double)(r.next() % 14);
    double ab = L / k * r.uniform(0.9, 1.1);
    double tol = r.next() % 3 == 0 ? -1 : 1e-5;
    int n = 2 + (int)(r.next() % 14);
    // UniformAbscissa on a curve on surface: hours per op (AdvCompute integrates with 2^13 subintervals per
    // root-finder step on each C1 interval); not generated.
    switch (skipUA ? 4 : r.next() % 4) {
      case 4: break;
      case 0: op("ua", ad, ei, {ab, tol}, [&] { GCPnts_UniformAbscissa g(c, ab, tol); return seq(g, g.IsDone()); }); break;
      case 1: op("uar", ad, ei, {ab, a, b, tol}, [&] { GCPnts_UniformAbscissa g(c, ab, a, b, tol); return seq(g, g.IsDone()); }); break;
      case 2: op("uan", ad, ei, {(double)n, tol}, [&] { GCPnts_UniformAbscissa g(c, n, tol); return seq(g, g.IsDone()); }); break;
      default: op("uanr", ad, ei, {(double)n, a, b, tol}, [&] { GCPnts_UniformAbscissa g(c, n, a, b, tol); return seq(g, g.IsDone()); });
    }
    op("qua", ad, ei, {(double)n, a, b}, [&] { GCPnts_QuasiUniformAbscissa g(c, n, a, b); return seq(g, g.IsDone()); });
  }
  {
    static const double rel[] = {1e-1, 1e-2, 3e-3, 1e-3};
    double d = L * rel[r.next() % 4];
    op("ud", ad, ei, {d, 1}, [&] { GCPnts_UniformDeflection g(c, d, true); return seqp(g, g.IsDone()); });
    op("udr", ad, ei, {d, a, b, 0}, [&] { GCPnts_UniformDeflection g(c, d, a, b, false); return seqp(g, g.IsDone()); });
    op("qud", ad, ei, {d, 0}, [&] { GCPnts_QuasiUniformDeflection g(c, d, GeomAbs_C0); return seqp(g, g.IsDone()); });
    op("qudr", ad, ei, {d, a, b, 4}, [&] { GCPnts_QuasiUniformDeflection g(c, d, a, b, GeomAbs_C2); return seqp(g, g.IsDone()); });
  }
  {
    static const double angs[] = {0.5, 0.1, 0.05};
    static const double defs[] = {1e-1, 1e-2, 1e-3};
    for (int t = 1; t < 3; ++t) {
      double an = angs[r.next() % 3], de = L * defs[r.next() % 3];
      int mn = (int)(r.next() % 3 == 0 ? 2 + r.next() % 20 : 2);
      double ut = r.next() % 2 ? 1e-9 : 1e-6, ml = r.next() % 3 == 0 ? L * 1e-3 : 1e-7;
      bool rng = t == 2;
      op("td", ad, ei, {an, de, (double)mn, ut, ml, (double)rng, a, b}, [&] {
        GCPnts_TangentialDeflection g = rng ? GCPnts_TangentialDeflection(c, a, b, an, de, mn, ut, ml)
                                            : GCPnts_TangentialDeflection(c, an, de, mn, ut, ml);
        return seqp(g, true);
      });
    }
  }
}

/// Hand-made hard curves: zero length, tiny ranges and radii, cusps under an offset (undefined derivative),
/// two-pole rational B-splines.
static std::vector<std::pair<occ::handle<Geom_Curve>, std::pair<double, double>>> specials() {
  std::vector<std::pair<occ::handle<Geom_Curve>, std::pair<double, double>>> v;
  auto add = [&](const occ::handle<Geom_Curve> &c, double f, double l) { v.push_back({c, {f, l}}); };
  NCollection_Array1<gp_Pnt> p0(1, 3);
  p0(1) = p0(2) = p0(3) = gp_Pnt(1, 2, 3);
  add(new Geom_BezierCurve(p0), 0, 1);
  add(new Geom_Line(gp_Pnt(1, 1, 1), gp_Dir(1, 2, 3)), 0.5, 0.5 + 1e-9);
  add(new Geom_Line(gp_Pnt(1, 1, 1), gp_Dir(1, 2, 3)), -3, 7);
  add(new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1e-8), 0, 2 * M_PI);
  add(new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 1)), 3), 1, 1 + 1e-6);
  NCollection_Array1<gp_Pnt> p1(1, 4);
  p1(1) = gp_Pnt(0, 0, 0); p1(2) = gp_Pnt(0, 0, 0); p1(3) = gp_Pnt(2, 1, 0); p1(4) = gp_Pnt(3, -1, 0);
  occ::handle<Geom_BezierCurve> cusp = new Geom_BezierCurve(p1);
  add(cusp, 0, 1);
  add(new Geom_OffsetCurve(cusp, 0.3, gp_Dir(0, 0, 1)), 0, 1);
  add(new Geom_OffsetCurve(cusp, -0.3, gp_Dir(0, 0, 1)), 0, 1);
  NCollection_Array1<gp_Pnt> p2(1, 2);
  p2(1) = gp_Pnt(0, 0, 0); p2(2) = gp_Pnt(4, 0, 3);
  NCollection_Array1<double> w(1, 2); w(1) = 1; w(2) = 3;
  NCollection_Array1<double> k(1, 2); k(1) = 0; k(2) = 2;
  NCollection_Array1<int> m(1, 2); m(1) = m(2) = 2;
  add(new Geom_BSplineCurve(p2, w, k, m, 1), 0, 2);
  add(new Geom_BSplineCurve(p2, k, m, 1), 0.5, 2);
  NCollection_Array1<gp_Pnt> p3(1, 5);
  for (int i = 1; i <= 5; ++i) p3(i) = gp_Pnt(i, (i % 2) * 1e-12, 0);  // nearly straight
  add(new Geom_BezierCurve(p3), 0, 1);
  NCollection_Array1<gp_Pnt> p4(1, 5);
  NCollection_Array1<double> k4(1, 3); NCollection_Array1<int> m4(1, 3);
  for (int i = 1; i <= 5; ++i) p4(i) = gp_Pnt(i, i * i % 3, 0);
  k4(1) = 0; k4(2) = 1; k4(3) = 2; m4(1) = m4(3) = 3; m4(2) = 2;  // C0 at the middle knot
  add(new Geom_BSplineCurve(p4, k4, m4, 2), 0, 2);
  add(new Geom_BSplineCurve(p4, k4, m4, 2), 0.3, 1.7);
  return v;
}

int main(int argc, char **argv) {
  int ncase3 = argc > 1 ? atoi(argv[1]) : 250, ncase2 = argc > 2 ? atoi(argv[2]) : 120;
  oracle::Out out;
  out.begin("brepb2_gcpnts");
  Rng r(0x9c9a75);
  for (int ci = 0; ci < ncase3 + ncase2; ++ci) {
    ops.clear();
    nops = 0;
    if (std::getenv("GC_DEBUG")) std::fprintf(stderr, "case %d\n", ci);
    std::string text;
    if (ci < ncase3) {
      int fam = (int)(r.next() % 10);
      TopoDS_Shape e1;
      for (;;) {
        try { e1 = curveEdge(r, fam); break; } catch (const Standard_Failure &) {}
      }
      TopoDS_Shape e0 = place(r, e1);
      TopoDS_Shape s = roundTrip(e0, text);
      TopoDS_Edge E = TopoDS::Edge(s);
      double f, l;
      occ::handle<Geom_Curve> C = BRep_Tool::Curve(E, f, l);
      if (C.IsNull()) { --ci; continue; }
      GeomAdaptor_Curve gc(C, f, l);
      run(r, gc, 0, -1);
      BRepAdaptor_Curve bc(E);
      run(r, bc, 1, -1);
      out.case_("{\"in\":" + jstr(text) + ",\"k\":0,\"fam\":" + std::to_string(fam) + ",\"ops\":[\n" + ops + "]}");
    } else {
      TopoDS_Shape s = roundTrip(faceWithPcurves(r), text);
      std::vector<TopoDS_Shape> it;
      for (TopoDS_Iterator i(s); i.More(); i.Next()) it.push_back(i.Value());
      TopoDS_Face F = TopoDS::Face(it[0]);
      for (size_t k = 1; k < it.size(); ++k) {
        TopoDS_Edge E = TopoDS::Edge(it[k]);
        double f, l;
        occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(E, F, f, l);
        Geom2dAdaptor_Curve g2(pc, f, l);
        run(r, g2, 0, (int)k);
        BRepAdaptor_Curve cs(E, F);
        run(r, cs, 1, (int)k, true);
      }
      out.case_("{\"in\":" + jstr(text) + ",\"k\":1,\"ops\":[\n" + ops + "]}");
    }
  }
  for (auto &sc : specials()) {
    ops.clear();
    nops = 0;
    BRep_Builder B;
    TopoDS_Edge E0;
    B.MakeEdge(E0, sc.first, 1e-7);
    B.Range(E0, sc.second.first, sc.second.second);
    std::string text;
    TopoDS_Edge E = TopoDS::Edge(roundTrip(E0, text));
    double f, l;
    occ::handle<Geom_Curve> C = BRep_Tool::Curve(E, f, l);
    GeomAdaptor_Curve gc(C, f, l);
    run(r, gc, 0, -1);
    BRepAdaptor_Curve bc(E);
    run(r, bc, 1, -1);
    out.case_("{\"in\":" + jstr(text) + ",\"k\":0,\"fam\":-1,\"ops\":[\n" + ops + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_gcpnts: %d throws\n", nthrow);
  for (auto &k : tm) std::fprintf(stderr, "%s %.3f s\n", k.first.c_str(), k.second);
}
