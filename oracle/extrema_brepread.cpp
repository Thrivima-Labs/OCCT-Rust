// Oracle for occt_topo::brep_tools::read on the geometry kinds the reader gained with occt-extrema's work:
// 2D parabolas, Bezier, B-spline (rational, periodic) and offset curves as pcurves, and rectangular trimmed and
// offset surfaces (planes and others) as face surfaces. Each case is a compound of faces built with BRep_Builder
// (edges carrying only pcurves), written with BRepTools::Write; the outputs are read back by OCCT from that text:
// per face (explorer order) the surface kind and D0 at 3 (u, v); per edge of the face the pcurve kind, its range,
// and D1 at 4 parameters; plus BRep_Tool::IsClosed / UVPoints (which go through IsPlane / the trimmed plane).
#include "extrema_common.hxx"
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax22d.hxx>
#include <sstream>

using namespace ext;

namespace {
int kind2d(const occ::handle<Geom2d_Curve> &c) {
  if (c.IsNull()) return -1;
  if (!occ::down_cast<Geom2d_Line>(c).IsNull()) return 0;
  if (!occ::down_cast<Geom2d_Circle>(c).IsNull()) return 1;
  if (!occ::down_cast<Geom2d_Parabola>(c).IsNull()) return 4;
  if (!occ::down_cast<Geom2d_TrimmedCurve>(c).IsNull()) return 5;
  if (!occ::down_cast<Geom2d_OffsetCurve>(c).IsNull()) return 6;
  if (!occ::down_cast<Geom2d_BSplineCurve>(c).IsNull()) return 7;
  if (!occ::down_cast<Geom2d_BezierCurve>(c).IsNull()) return 8;
  return 9;
}
int kindS(const occ::handle<Geom_Surface> &s) {
  if (!occ::down_cast<Geom_Plane>(s).IsNull()) return 0;
  if (!occ::down_cast<Geom_CylindricalSurface>(s).IsNull()) return 1;
  if (!occ::down_cast<Geom_SphericalSurface>(s).IsNull()) return 3;
  if (!occ::down_cast<Geom_RectangularTrimmedSurface>(s).IsNull()) return 10;
  if (!occ::down_cast<Geom_OffsetSurface>(s).IsNull()) return 11;
  return 9;
}

gp_Pnt2d p2(Rng &r) { return gp_Pnt2d(r.uniform(-3, 3), r.uniform(-3, 3)); }
gp_Dir2d d2(Rng &r) {
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1);
    if (x * x + y * y > 1e-2) return gp_Dir2d(x, y);
  }
}

occ::handle<Geom2d_Curve> genPCurve(Rng &r, double &f, double &l) {
  switch (r.next() % 6) {
    case 0: { // parabola
      gp_Dir2d x = d2(r);
      gp_Ax22d a(p2(r), x, r.next() % 2 ? gp_Dir2d(-x.Y(), x.X()) : gp_Dir2d(x.Y(), -x.X()));
      f = r.uniform(-2, 0); l = r.uniform(0.1, 2);
      return new Geom2d_Parabola(a, r.uniform(0.1, 3));
    }
    case 1: { // Bezier
      int n = 2 + (int)(r.next() % 6);
      NCollection_Array1<gp_Pnt2d> P(1, n); NCollection_Array1<double> W(1, n);
      for (int i = 1; i <= n; ++i) { P(i) = p2(r); W(i) = r.uniform(0.3, 3); }
      f = 0; l = 1;
      if (r.next() % 2) return new Geom2d_BezierCurve(P, W);
      return new Geom2d_BezierCurve(P);
    }
    case 2: case 3: { // B-spline, periodic or not, rational or not
      int deg = 1 + (int)(r.next() % 4);
      bool per = r.next() % 3 == 0;
      int nk = 2 + (int)(r.next() % 5);
      NCollection_Array1<double> K(1, nk); NCollection_Array1<int> M(1, nk);
      double k = r.uniform(-3, 3);
      for (int i = 1; i <= nk; ++i) { K(i) = k; k += r.uniform(0.2, 2); M(i) = 1 + (int)(r.next() % deg); }
      if (per) M(nk) = M(1); else M(1) = M(nk) = deg + 1;
      int np = BSplCLib::NbPoles(deg, per, M);
      if (np < 2 || (per && np < deg + 1)) { f = 0; l = 1; return new Geom2d_Line(p2(r), d2(r)); }
      NCollection_Array1<gp_Pnt2d> P(1, np); NCollection_Array1<double> W(1, np);
      for (int i = 1; i <= np; ++i) { P(i) = p2(r); W(i) = r.uniform(0.3, 3); }
      f = K(1); l = K(nk);
      if (r.next() % 2) return new Geom2d_BSplineCurve(P, W, K, M, deg, per);
      return new Geom2d_BSplineCurve(P, K, M, deg, per);
    }
    case 4: { // offset of a circle or line
      occ::handle<Geom2d_Curve> b;
      if (r.next() % 2) b = new Geom2d_Circle(gp_Ax2d(p2(r), d2(r)), r.uniform(1, 3));
      else b = new Geom2d_Line(p2(r), d2(r));
      f = r.uniform(-2, 0); l = r.uniform(0.1, 2);
      return new Geom2d_OffsetCurve(b, r.uniform(-0.5, 0.5));
    }
    default: { // trimmed parabola
      gp_Dir2d x = d2(r);
      occ::handle<Geom2d_Curve> b = new Geom2d_Parabola(gp_Ax22d(p2(r), x, gp_Dir2d(-x.Y(), x.X())), r.uniform(0.1, 3));
      f = r.uniform(-2, 0); l = r.uniform(0.1, 2);
      return new Geom2d_TrimmedCurve(b, f, l);
    }
  }
}

std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

occ::handle<Geom_Surface> genSurface(Rng &r) {
  occ::handle<Geom_Surface> b;
  switch (r.next() % 3) {
    case 0: b = new Geom_Plane(ax3(r)); break;
    case 1: b = new Geom_CylindricalSurface(ax3(r), r.uniform(1, 10)); break;
    default: b = new Geom_SphericalSurface(ax3(r), r.uniform(1, 10)); break;
  }
  int kind = (int)(r.next() % 4);
  double off = r.uniform(-0.5, 2), off2 = r.uniform(0.1, 1);
  try {
  switch (kind) {
    case 0: return b;
    case 1: return new Geom_RectangularTrimmedSurface(b, -1.0, 2.0, -0.5, 1.0);
    case 2: return new Geom_OffsetSurface(b, off, true);
    default: return new Geom_RectangularTrimmedSurface(new Geom_OffsetSurface(b, off2, true), -1.0, 2.0, -0.5, 1.0);
  }
  } catch (const Standard_Failure &) {
    return b;
  }
}
} // namespace

int main() {
  Writer w("extrema_brepread");
  Rng r(0xB4E9u);
  for (int k = 0; k < 120; ++k) {
    BRep_Builder B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    int nf = 1 + (int)(r.next() % 3);
    for (int fi = 0; fi < nf; ++fi) {
      TopoDS_Face F;
      B.MakeFace(F, genSurface(r), 1e-7);
      TopoDS_Wire W;
      B.MakeWire(W);
      int ne = 1 + (int)(r.next() % 4);
      for (int ei = 0; ei < ne; ++ei) {
        double f = 0, l = 1;
        occ::handle<Geom2d_Curve> pc = genPCurve(r, f, l);
        TopoDS_Edge E;
        B.MakeEdge(E);
        B.UpdateEdge(E, pc, F, 1e-7);
        B.Range(E, F, f, l);
        B.Add(W, E);
      }
      B.Add(F, W);
      B.Add(C, F);
    }
    std::ostringstream os;
    BRepTools::Write(C, os);
    std::string text = os.str();
    // Output: read back by OCCT itself
    TopoDS_Shape S;
    std::istringstream is(text);
    BRep_Builder B2;
    BRepTools::Read(S, is, B2);
    V o;
    for (TopExp_Explorer ef(S, TopAbs_FACE); ef.More(); ef.Next()) {
      TopoDS_Face F = TopoDS::Face(ef.Current());
      occ::handle<Geom_Surface> s = BRep_Tool::Surface(F);
      put(o, (double)kindS(s));
      double u1, u2, v1, v2;
      s->Bounds(u1, u2, v1, v2);
      for (double t : {0.1, 0.4, 0.8}) {
        double u = Precision::IsInfinite(u1) || Precision::IsInfinite(u2) ? t : u1 + t * (u2 - u1);
        double v = Precision::IsInfinite(v1) || Precision::IsInfinite(v2) ? -t : v1 + t * (v2 - v1);
        item(o, [&](V &tt) { put(tt, s->Value(u, v)); });
      }
      for (TopExp_Explorer ee(F, TopAbs_EDGE); ee.More(); ee.Next()) {
        TopoDS_Edge E = TopoDS::Edge(ee.Current());
        double f, l;
        occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(E, F, f, l);
        put(o, (double)kind2d(pc), f, l, BRep_Tool::IsClosed(E, F) ? 1.0 : 0.0);
        gp_Pnt2d a, b;
        BRep_Tool::UVPoints(E, F, a, b);
        put(o, a.X(), a.Y(), b.X(), b.Y());
        if (!pc.IsNull())
          for (int i = 0; i <= 3; ++i) {
            double u = f + (l - f) * i / 3.0;
            item(o, [&](V &tt) { gp_Pnt2d p; gp_Vec2d d; pc->D1(u, p, d); put(tt, p.X(), p.Y(), d.X(), d.Y()); });
          }
      }
    }
    std::string s = "{\"op\":\"brep\",\"brep\":" + jstr(text) + ",\"a\":[],\"r\":" + oracle::arr(o) + "}";
    w.out.case_(s);
    w.counts["brep"]++;
  }
  return 0;
}
