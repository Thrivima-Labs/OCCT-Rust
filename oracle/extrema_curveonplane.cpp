// Oracle for BRep_Tool::CurveOnPlane through BRep_Tool::CurveOnSurface(E, S, L): edges without pcurves, built
// with BRep_Builder on every curve kind (extrema_common.hxx encoding), on planes and rectangular trimmed planes,
// with edge and surface locations (sometimes scaled).
//
// Case inputs: plane kind (0 Geom_Plane, 1 Geom_RectangularTrimmedSurface on it), plane Ax3, edge range f l,
// edge location and surface location (gp_Trsf as gp_common.hxx writes it), then the curve encoding.
// Outputs: null flag, First, Last; when not null the 2D curve's kind code (0 line, 1 circle, 2 ellipse,
// 3 hyperbola, 4 parabola, 5 trimmed, 6 offset, 7 B-spline, 8 Bezier), its First/LastParameter, and Value + D1
// at 7 parameters spread over [First, Last].
#include "extrema_common.hxx"
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>

using namespace ext;

namespace {
int kind2d(const occ::handle<Geom2d_Curve> &c) {
  if (!occ::down_cast<Geom2d_Line>(c).IsNull()) return 0;
  if (!occ::down_cast<Geom2d_Circle>(c).IsNull()) return 1;
  if (!occ::down_cast<Geom2d_Ellipse>(c).IsNull()) return 2;
  if (!occ::down_cast<Geom2d_Hyperbola>(c).IsNull()) return 3;
  if (!occ::down_cast<Geom2d_Parabola>(c).IsNull()) return 4;
  if (!occ::down_cast<Geom2d_TrimmedCurve>(c).IsNull()) return 5;
  if (!occ::down_cast<Geom2d_OffsetCurve>(c).IsNull()) return 6;
  if (!occ::down_cast<Geom2d_BSplineCurve>(c).IsNull()) return 7;
  if (!occ::down_cast<Geom2d_BezierCurve>(c).IsNull()) return 8;
  return 9;
}

// A rigid motion (or none, or with a scale).
gp_Trsf genLoc(Rng &r) {
  gp_Trsf t;
  switch (r.next() % 6) {
    case 0: case 1: break;
    case 2: t.SetTranslation(gp_Vec(r.uniform(-50, 50), r.uniform(-50, 50), r.uniform(-50, 50))); break;
    case 3: t.SetRotation(ax1(r), r.uniform(-7, 7)); break;
    case 4: t.SetDisplacement(ax3(r), ax3(r)); break;
    default: { t.SetRotation(ax1(r), r.uniform(-7, 7)); gp_Trsf s; s.SetScale(pnt(r), r.uniform(0.3, 3)); t.Multiply(s); break; }
  }
  return t;
}

// The plane: often the plane of the curve (or parallel to it), else any.
gp_Ax3 genPlane(Rng &r, const occ::handle<Geom_Curve> &c) {
  occ::handle<Geom_Curve> b = c;
  for (;;) {
    if (auto t = occ::down_cast<Geom_TrimmedCurve>(b)) { b = t->BasisCurve(); continue; }
    if (auto o = occ::down_cast<Geom_OffsetCurve>(b)) { b = o->BasisCurve(); continue; }
    break;
  }
  if (auto cn = occ::down_cast<Geom_Conic>(b)) {
    if (r.next() % 3 != 0) {
      gp_Ax3 a(cn->Position());
      if (r.next() % 2) a.Translate(r.uniform(-20, 20) * gp_Vec(a.Direction()));
      if (r.next() % 3 == 0) a.Rotate(a.Axis(), r.uniform(-3, 3));
      if (r.next() % 4 == 0) a.ZReverse();
      return a;
    }
  }
  if (auto l = occ::down_cast<Geom_Line>(b)) {
    if (r.next() % 2) { // a plane containing (or parallel to) the line
      gp_Dir d = l->Position().Direction();
      for (;;) {
        gp_Dir n = dir(r);
        if (!n.IsParallel(d, 1e-3)) return gp_Ax3(l->Position().Location(), d.Crossed(n), d);
      }
    }
  }
  return ax3(r);
}
} // namespace

int main() {
  Writer w("extrema_curveonplane");
  Rng r(0xC0F1A7u);
  static const char *fam[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "bspline_cp",
                              "trimmed", "offset"};
  static const int reps[] = {240, 300, 240, 100, 100, 200, 200, 160, 200, 40};
  for (int fi = 0; fi < 10; ++fi) {
    for (int k = 0; k < reps[fi]; ++k) {
      V enc;
      occ::handle<Geom_Curve> c;
      for (;;) {
        try { enc.clear(); genCurve(r, enc, fi); c = decode(enc); break; } catch (const Standard_Failure &) {}
      }
      int pk = (int)(r.next() % 3 == 0);
      gp_Ax3 pa = genPlane(r, c);
      double cf = c->FirstParameter(), cl = c->LastParameter();
      double ff = Precision::IsInfinite(cf) ? -30 : cf, ll = Precision::IsInfinite(cl) ? 30 : cl;
      double f = r.uniform(ff, ll), l = r.uniform(ff, ll);
      if (f > l) std::swap(f, l);
      switch (r.next() % 8) {
        case 0: f = ff; l = ll; break;
        case 1: if (c->IsPeriodic()) { f = r.uniform(-10, 10); l = f + r.uniform(0.1, 1.0) * c->Period(); } break;
        case 2: std::swap(f, l); break; // invalid range
        default: break;
      }
      gp_Trsf te = genLoc(r), ts = genLoc(r);
      V in;
      put(in, (double)pk, pa, f, l, te, ts);
      in.insert(in.end(), enc.begin(), enc.end());
      w(std::string(fam[fi]) + (pk ? "_rts" : "_plane"), in, [&] {
        occ::handle<Geom_Plane> gp = new Geom_Plane(pa);
        occ::handle<Geom_Surface> S = gp;
        if (pk) S = new Geom_RectangularTrimmedSurface(gp, -100.0, 100.0, -50.0, 50.0);
        BRep_Builder B;
        TopoDS_Edge E;
        B.MakeEdge(E, decode(enc), 1e-7);
        B.Range(E, f, l);
        E.Location(TopLoc_Location(te));
        double first = -1, last = -1;
        occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(E, S, TopLoc_Location(ts), first, last);
        V o;
        put(o, pc.IsNull() ? 1.0 : 0.0, first, last);
        if (!pc.IsNull()) {
          put(o, (double)kind2d(pc), pc->FirstParameter(), pc->LastParameter());
          for (int i = 0; i <= 6; ++i) {
            double u = first + (last - first) * i / 6.0;
            gp_Pnt2d p;
            gp_Vec2d v;
            pc->D1(u, p, v);
            put(o, p.X(), p.Y(), v.X(), v.Y());
          }
        }
        return o;
      });
    }
  }
  return 0;
}
