// Oracle for occt-extrema: Extrema_ExtPC (point-curve extrema on a GeomAdaptor_Curve) and
// GeomAPI_ProjectPointOnCurve, for every curve kind (the curve encoding of geom_adaptor.cpp, in extrema_common.hxx).
//
// Case inputs: mode (0 ExtPC(P, C) on GeomAdaptor_Curve(c); 1 the same on GeomAdaptor_Curve(c, a, b); 2 ExtPC(P, C,
// a, b) on GeomAdaptor_Curve(c)), a, b, P, gcpnts (1 when the curve takes Extrema_CurveTool::DeflCurvIntervals's
// GCPnts_TangentialDeflection branch, which the port does not have), then the curve encoding.
// Outputs: IsDone; when done NbExt and per extremum (SquareDistance, IsMin, parameter, point); the trimmed square
// distances and end points; then GeomAPI_ProjectPointOnCurve (mode 0: Init(P, C); 1: Init(P, C, a, b)): NbPoints,
// and when > 0 LowerDistance, LowerDistanceParameter, NearestPoint. "e":1 when OCCT throws.
#include "extrema_common.hxx"
#include <Extrema_ExtPC.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <cstdlib>

using namespace ext;

namespace {
// Replicates the tests of Extrema_CurveTool::DeflCurvIntervals up to its GCPnts branch.
bool needsGCPnts(const GeomAdaptor_Curve &c) {
  GeomAbs_CurveType t = c.GetType();
  if (t != GeomAbs_OffsetCurve && t != GeomAbs_OtherCurve) return false;
  if (c.NbIntervals(GeomAbs_C2) > 1) return false;
  const int nbpnts = 23;
  double L = 0., tf = c.FirstParameter(), tl = c.LastParameter();
  gp_Pnt aP = c.Value(tf);
  for (int i = 2; i <= nbpnts; ++i) {
    double t = (tf * (nbpnts - i) + (i - 1) * tl) / (nbpnts - 1);
    L += aP.Distance(c.Value(t));
  }
  double dLdt = L / (tl - tf);
  if (L <= Precision::Confusion() || dLdt < 1.e-3 || (tl - tf) > 10000.) return false;
  double aDefl = std::max(0.01 * L / (2. * M_PI), 1.e-3);
  return !(aDefl > 1.e3);
}

gp_Dir anyDir(Rng &r) { return dir(r); }

// A point to project: near the curve, on special spots (axes, centres, foci, poles), or far away.
gp_Pnt genPoint(Rng &r, const occ::handle<Geom_Curve> &c, double f, double l) {
  double ff = Precision::IsInfinite(f) ? -20 : f, ll = Precision::IsInfinite(l) ? 20 : l;
  switch (r.next() % 12) {
    case 0: { // on the axis of a conic (infinitely many solutions for a circle)
      occ::handle<Geom_Curve> b = c;
      while (auto t = occ::down_cast<Geom_TrimmedCurve>(b)) b = t->BasisCurve();
      if (auto cn = occ::down_cast<Geom_Conic>(b)) {
        double k = (r.next() % 3 == 0) ? 0.0 : r.uniform(-30, 30);
        return cn->Location().Translated(k * gp_Vec(cn->Axis().Direction()));
      }
      break;
    }
    case 1: { // a focus / an apex
      occ::handle<Geom_Curve> b = c;
      while (auto t = occ::down_cast<Geom_TrimmedCurve>(b)) b = t->BasisCurve();
      if (auto e = occ::down_cast<Geom_Ellipse>(b)) return r.next() % 2 ? e->Focus1() : e->Focus2();
      if (auto p = occ::down_cast<Geom_Parabola>(b)) return r.next() % 2 ? p->Focus() : p->Location();
      if (auto h = occ::down_cast<Geom_Hyperbola>(b)) return r.next() % 2 ? h->Focus1() : h->Location();
      break;
    }
    case 2: { // a pole of a B-spline / Bezier
      occ::handle<Geom_Curve> b = c;
      while (auto t = occ::down_cast<Geom_TrimmedCurve>(b)) b = t->BasisCurve();
      if (auto bs = occ::down_cast<Geom_BSplineCurve>(b)) return bs->Pole(1 + (int)(r.next() % bs->NbPoles()));
      if (auto bz = occ::down_cast<Geom_BezierCurve>(b)) return bz->Pole(1 + (int)(r.next() % bz->NbPoles()));
      break;
    }
    case 3: // far away
      return gp_Pnt(r.uniform(-1e4, 1e4), r.uniform(-1e4, 1e4), r.uniform(-1e4, 1e4));
    default: break;
  }
  // near a point of the curve (at a knot sometimes), at a random distance
  double u = r.uniform(ff, ll);
  occ::handle<Geom_BSplineCurve> bs = occ::down_cast<Geom_BSplineCurve>(c);
  if (!bs.IsNull() && r.next() % 3 == 0) {
    u = bs->Knot(1 + (int)(r.next() % bs->NbKnots()));
    if (u < ff || u > ll) u = r.uniform(ff, ll);
  }
  if (r.next() % 8 == 0) u = (r.next() % 2) ? ff : ll;
  gp_Pnt p;
  try { p = c->Value(u); } catch (const Standard_Failure &) { p = gp_Pnt(0, 0, 0); }
  static const double ds[] = {0.0, 1e-9, 1e-6, 1e-3, 0.1, 1.0, 5.0, 30.0, 300.0};
  double d = ds[r.next() % 9];
  return p.Translated(d * gp_Vec(anyDir(r)));
}

void putExt(V &o, const Extrema_ExtPC &e) {
  put(o, e.IsDone() ? 1.0 : 0.0);
  if (e.IsDone()) {
    put(o, (double)e.NbExt());
    for (int i = 1; i <= e.NbExt(); ++i)
      put(o, e.SquareDistance(i), e.IsMin(i) ? 1.0 : 0.0, e.Point(i).Parameter(), e.Point(i).Value());
  }
  double d1, d2;
  gp_Pnt p1, p2;
  e.TrimmedSquareDistances(d1, d2, p1, p2);
  put(o, d1, d2, p1, p2);
}

void pcCase(Writer &w, Rng &r, const std::string &name, const V &enc, int mode) {
  occ::handle<Geom_Curve> c0;
  try { c0 = decode(enc); } catch (const Standard_Failure &) { return; }
  double f = c0->FirstParameter(), l = c0->LastParameter();
  double ff = Precision::IsInfinite(f) ? -20 : f, ll = Precision::IsInfinite(l) ? 20 : l;
  double a = f, b = l;
  if (mode != 0) {
    a = r.uniform(ff, ll);
    b = r.uniform(ff, ll);
    if (a > b) std::swap(a, b);
    if (b - a < 1e-6) b = ll;
    if (c0->IsPeriodic() && r.next() % 3 == 0) { a = r.uniform(-20, 20); b = a + r.uniform(0.2, 1.0) * c0->Period(); }
    if (mode == 2 && r.next() % 6 == 0) a = std::min(a, ff - 0.3 * (ll - ff)); // a range reaching past the curve
  }
  gp_Pnt P = genPoint(r, c0, mode == 1 ? a : f, mode == 1 ? b : l);
  double gc = 0.0;
  try {
    GeomAdaptor_Curve ad = mode == 1 ? GeomAdaptor_Curve(c0, a, b) : GeomAdaptor_Curve(c0);
    gc = needsGCPnts(ad) ? 1.0 : 0.0;
  } catch (const Standard_Failure &) {
  }
  V in;
  put(in, (double)mode, a, b, P, gc);
  in.insert(in.end(), enc.begin(), enc.end());
  if (std::getenv("EXT_DEBUG")) { std::fprintf(stderr, "CASE %s", name.c_str()); for (double x : in) std::fprintf(stderr, " %.17g", x); std::fprintf(stderr, "\n"); }
  w(name, in, [&] {
    occ::handle<Geom_Curve> c = decode(enc);
    V o;
    if (gc != 0.0) return o; // OCCT's answer is not compared (GCPnts not ported); keep the case for the count
    GeomAdaptor_Curve ad = mode == 1 ? GeomAdaptor_Curve(c, a, b) : GeomAdaptor_Curve(c);
    if (mode == 2) {
      Extrema_ExtPC e(P, ad, a, b);
      putExt(o, e);
    } else {
      Extrema_ExtPC e(P, ad);
      putExt(o, e);
    }
    if (mode != 2) {
      GeomAPI_ProjectPointOnCurve api;
      if (mode == 0) api.Init(P, c);
      else api.Init(P, c, a, b);
      put(o, (double)api.NbPoints());
      if (api.NbPoints() > 0) put(o, api.LowerDistance(), api.LowerDistanceParameter(), api.NearestPoint());
    }
    return o;
  });
}
} // namespace

int main() {
  Writer w("extrema_pc");
  Rng r(0xE7A9C0u);
  static const char *fam[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "bspline_cp",
                              "trimmed", "offset"};
  static const char *modes[] = {"full", "bounded", "range"};
  static const int reps[] = {60, 120, 120, 80, 80, 120, 160, 120, 120, 100};
  for (int fi = 0; fi < 10; ++fi) {
    for (int k = 0; k < reps[fi]; ++k) {
      for (int mode = 0; mode < 3; ++mode) {
        V enc;
        for (;;) {
          try { enc.clear(); genCurve(r, enc, fi); decode(enc); break; } catch (const Standard_Failure &) {}
        }
        pcCase(w, r, std::string(fam[fi]) + "_" + modes[mode], enc, mode);
      }
    }
  }
  return 0;
}
