// Oracle for occt-geom: Geom2dAdaptor_Curve (load, type, bounds, continuity, intervals, resolution, accessors,
// NbSamples, Geom2dAdaptor::MakeCurve, and sequences of evaluations on one adaptor, so the B-spline span cache is
// rebuilt, reused, dropped by a reload of the same curve, and bypassed at exactly First/Last; offset curves
// evaluate through their basis adaptor, with AdjustDerivative at cusps).
//
// Case inputs: mode (0 Load(C), 1 Load(C, f, l), 2 Load(C) then Trim(f, l)), f, l, nEvals, nEvals x (kind, u, n),
// then the curve description of geom2d_common.hxx.
// Outputs: a block of properties, then per evaluation a flag (1 = OCCT returned, 0 = it threw) and the values.
// Every item that can throw is flagged the same way, so one throw does not hide the rest of the case.
#include "geom2d_common.hxx"
#include <Geom2dAdaptor.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Precision.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab2d.hxx>
#include <cmath>
#include <exception>

using namespace gpo;

namespace {
template <class F> void item(V &o, F &&f) {
  V tmp;
  try {
    f(tmp);
  } catch (const Standard_Failure &) {
    o.push_back(0.0);
    return;
  } catch (const std::exception &) {  // std::bad_variant_access from the release accessors
    o.push_back(0.0);
    return;
  }
  o.push_back(1.0);
  o.insert(o.end(), tmp.begin(), tmp.end());
}

double kindCode(const occ::handle<Geom2d_Curve> &c) {
  if (c->IsInstance(STANDARD_TYPE(Geom2d_Line))) return 0;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_Circle))) return 1;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_Ellipse))) return 2;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_Hyperbola))) return 3;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_Parabola))) return 4;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_BezierCurve))) return 5;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_BSplineCurve))) return 6;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_TrimmedCurve))) return 7;
  if (c->IsInstance(STANDARD_TYPE(Geom2d_OffsetCurve))) return 8;
  return -1;
}

double fin(double x, double d) { return Precision::IsInfinite(x) ? d : x; }

void props(V &o, const Geom2dAdaptor_Curve &a) {
  put(o, (double)a.GetType(), a.FirstParameter(), a.LastParameter(), a.IsPeriodic() ? 1.0 : 0.0, a.Period());
  item(o, [&](V &t) { put(t, (double)a.Continuity()); });
  for (int s = 0; s <= 6; ++s) {
    GeomAbs_Shape S = (GeomAbs_Shape)s;
    item(o, [&](V &t) { put(t, (double)a.NbIntervals(S)); });
    item(o, [&](V &t) {
      int n = a.NbIntervals(S);
      NCollection_Array1<double> T(1, n + 1);
      a.Intervals(T, S);
      put(t, (double)T.Length());
      for (int i = T.Lower(); i <= T.Upper(); ++i) put(t, T(i));
    });
  }
  put(o, a.Resolution(1e-7), a.Resolution(0.37), a.Resolution(1e-3));
  item(o, [&](V &t) { put(t, (double)a.Degree()); });
  put(o, a.IsRational() ? 1.0 : 0.0);
  item(o, [&](V &t) { put(t, (double)a.NbPoles()); });
  item(o, [&](V &t) { put(t, (double)a.NbKnots()); });
  put(o, (double)a.NbSamples());
  item(o, [&](V &t) { gp_Lin2d l = a.Line(); put(t, l.Position()); });
  item(o, [&](V &t) { gp_Circ2d c = a.Circle(); put(t, c.Axis(), c.Radius()); });
  item(o, [&](V &t) { gp_Elips2d c = a.Ellipse(); put(t, c.Axis(), c.MajorRadius(), c.MinorRadius()); });
  item(o, [&](V &t) { gp_Hypr2d c = a.Hyperbola(); put(t, c.Axis(), c.MajorRadius(), c.MinorRadius()); });
  item(o, [&](V &t) { gp_Parab2d c = a.Parabola(); put(t, c.Axis(), c.Focal()); });
  // Bezier() / BSpline() return null handles (not exceptions) for other kinds.
  {
    occ::handle<Geom2d_BezierCurve> b = a.Bezier();
    if (b.IsNull()) put(o, 0.0); else put(o, 1.0, (double)b->NbPoles());
  }
  {
    occ::handle<Geom2d_BSplineCurve> b = a.BSpline();
    if (b.IsNull()) put(o, 0.0); else put(o, 1.0, (double)b->NbKnots());
  }
  {
    occ::handle<Geom2d_OffsetCurve> oc = occ::down_cast<Geom2d_OffsetCurve>(a.Curve());
    if (oc.IsNull()) put(o, 0.0); else put(o, 1.0, oc->Offset());
  }
  // Geom2dAdaptor::MakeCurve
  item(o, [&](V &t) {
    occ::handle<Geom2d_Curve> c = Geom2dAdaptor::MakeCurve(a);
    put(t, kindCode(c), c->FirstParameter(), c->LastParameter(), c->IsPeriodic() ? 1.0 : 0.0, c == a.Curve() ? 1.0 : 0.0);
    occ::handle<Geom2d_TrimmedCurve> tc = occ::down_cast<Geom2d_TrimmedCurve>(c);
    // (Geom2d_TrimmedCurve copies its basis, the port shares it immutably: only the kind is compared.)
    put(t, tc.IsNull() ? -1.0 : kindCode(tc->BasisCurve()));
    double f = fin(c->FirstParameter(), -10), l = fin(c->LastParameter(), 10);
    for (double s : {0.0, 0.3, 1.0}) {
      double u = f + s * (l - f);
      item(t, [&](V &q) { put(q, c->Value(u)); });
    }
  });
}

// ---- curves
/// A Bezier with a cusp at U = 0 (the first two poles equal), for AdjustDerivative.
occ::handle<Geom2d_Curve> cuspBezier(Rng &r, V &a) {
  int n = 3 + (int)(r.next() % 5);
  bool rat = r.next() % 3 == 0;
  std::vector<gp_Pnt2d> p;
  std::vector<double> w;
  gp_Pnt2d p0(r.uniform(-10, 10), r.uniform(-10, 10));
  for (int i = 0; i < n; ++i) p.push_back(i < 2 ? p0 : gp_Pnt2d(r.uniform(-10, 10), r.uniform(-10, 10)));
  if (r.next() % 3 == 0) p[2] = p0;  // D1 and D2 vanish
  for (int i = 0; i < n; ++i) w.push_back(r.uniform(0.3, 3));
  put(a, 5.0, (double)n);
  for (auto &q : p) put(a, q);
  put(a, rat ? 1.0 : 0.0);
  if (rat) { for (double x : w) put(a, x); return new Geom2d_BezierCurve(arr1(p), arr1(w)); }
  return new Geom2d_BezierCurve(arr1(p));
}

double offsetValue(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return -r.uniform(0.01, 20);
    default: return r.uniform(-20, 20);
  }
}

/// family: 0..4 elementary kinds (line, circle, ellipse, hyperbola, parabola), 5 bezier, 6 bspline, 7 trimmed,
/// 8 offset. Null on a construction failure (the caller retries).
occ::handle<Geom2d_Curve> genCurve(Rng &r, V &a, int family, int depth = 0) {
  try {
    if (family <= 4) {
      for (;;) {
        V t;
        occ::handle<Geom2d_Curve> c = elementary(r, t);
        if ((int)t[0] == family) { a = cat(a, t); return c; }
      }
    }
    if (family == 5) return bezier(r, a);
    if (family == 6) return bspline(r, a);
    if (family == 7) {
      V b;
      int k = (int)(r.next() % 7);
      occ::handle<Geom2d_Curve> basis = genCurve(r, b, k == 5 ? 5 : (k == 6 ? 6 : (k == 4 ? 6 : k)), depth + 1);
      if (basis.IsNull()) return nullptr;
      return trimmed(r, basis, b, a);
    }
    V b;
    occ::handle<Geom2d_Curve> basis;
    switch (r.next() % 9) {
      case 0: basis = genCurve(r, b, 1 + (int)(r.next() % 2), depth + 1); break;
      case 1: basis = genCurve(r, b, (int)(r.next() % 5), depth + 1); break;
      case 2: basis = bezier(r, b); break;
      case 3: case 4: basis = cuspBezier(r, b); break;
      case 5: basis = genCurve(r, b, 6, depth + 1); break;
      case 6: basis = genCurve(r, b, 7, depth + 1); break;
      case 7: basis = depth == 0 ? genCurve(r, b, 8, depth + 1) : cuspBezier(r, b); break;
      default: basis = genCurve(r, b, 6, depth + 1); break;
    }
    if (basis.IsNull()) return nullptr;
    double off = offsetValue(r);
    put(a, 8.0, off);
    a = cat(a, b);
    return new Geom2d_OffsetCurve(basis, off);
  } catch (const Standard_Failure &) {
    return nullptr;
  }
}

// ---- parameters
struct Params {
  double f, l, period;
  bool periodic;
  std::vector<double> knots;
};
double around(Rng &r, const Params &p) {
  double f = p.f, l = p.l;
  if (Precision::IsInfinite(f) || Precision::IsInfinite(l)) { f = -20; l = 20; }
  double w = l - f;
  switch (r.next() % 15) {
    case 0: return p.f;
    case 1: return p.l;
    case 2: case 3: if (!p.knots.empty()) return p.knots[r.next() % p.knots.size()]; return r.uniform(f, l);
    case 4: {
      if (p.knots.empty()) return r.uniform(f, l);
      double k = p.knots[r.next() % p.knots.size()];
      switch (r.next() % 4) {
        case 0: return std::nextafter(k, 1e300);
        case 1: return std::nextafter(k, -1e300);
        case 2: return k + 1e-12 * std::max(1.0, std::abs(k));
        default: return k - 1e-12 * std::max(1.0, std::abs(k));
      }
    }
    case 5: return r.uniform(f - 0.05 * w, l + 0.05 * w);
    case 6: if (p.periodic) return r.uniform(f, l) + (double)((int)(r.next() % 5) - 2) * p.period; return r.uniform(f, l);
    case 7: return (r.next() % 2) ? std::nextafter(p.f, 1e300) : std::nextafter(p.l, -1e300);
    case 8: return 0.0;
    default: return r.uniform(f, l);
  }
}

// The B-spline a curve evaluates through (itself, or the basis of a trimmed / offset curve), if any.
occ::handle<Geom2d_BSplineCurve> innerBS(const occ::handle<Geom2d_Curve> &c) {
  if (auto t = occ::down_cast<Geom2d_TrimmedCurve>(c)) return innerBS(t->BasisCurve());
  if (auto o = occ::down_cast<Geom2d_OffsetCurve>(c)) return innerBS(o->BasisCurve());
  return occ::down_cast<Geom2d_BSplineCurve>(c);
}

// One case: a curve, a load mode, a sequence of evaluations.
void seqCase(Writer &w, Rng &r, const std::string &name, const occ::handle<Geom2d_Curve> &c, const V &enc, int mode) {
  double f = c->FirstParameter(), l = c->LastParameter();
  bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
  double ff = inf ? -20 : f, ll = inf ? 20 : l;
  double bf = f, bl = l;
  Params p{f, l, 0.0, false, {}};
  bool probePeriodic = c->IsPeriodic();
  double probePeriod = probePeriodic ? c->LastParameter() - c->FirstParameter() : 0.0;
  occ::handle<Geom2d_BSplineCurve> ib = innerBS(c);
  if (!ib.IsNull())
    for (int i = 1; i <= ib->NbKnots(); ++i) p.knots.push_back(ib->Knot(i));
  try {
    Geom2dAdaptor_Curve probe(c);
    probePeriodic = probe.IsPeriodic();
    probePeriod = probe.Period();
  } catch (const Standard_Failure &) {
  }
  if (mode != 0) {
    double a = r.uniform(ff, ll), b = r.uniform(ff, ll);
    if (!p.knots.empty() && r.next() % 3 == 0) a = p.knots[r.next() % p.knots.size()];
    if (!p.knots.empty() && r.next() % 3 == 0) b = p.knots[r.next() % p.knots.size()];
    if (a > b) std::swap(a, b);
    if (r.next() % 12 == 0) { a = b + (r.next() % 2 ? 1e-8 : 1e-6); }  // within / beyond Confusion
    if (probePeriodic && r.next() % 4 == 0) { a = r.uniform(-20, 20); b = a + r.uniform(0.1, 1.5) * probePeriod; }
    if (r.next() % 10 == 0) { a = ff - r.uniform(0, 2); b = ll + r.uniform(0, 2); }  // beyond the curve
    bf = a; bl = b;
  }
  p.f = mode == 0 ? f : bf;
  p.l = mode == 0 ? l : bl;
  p.periodic = probePeriodic;
  p.period = probePeriodic ? probePeriod : 0.0;
  bool hasBS = !ib.IsNull();
  int nev = 12 + (int)(r.next() % 14);
  V a;
  put(a, (double)mode, bf, bl, (double)nev);
  std::vector<int> kinds(nev), ns(nev);
  std::vector<double> us(nev);
  bool sweep = r.next() % 2 == 0;
  double fs = Precision::IsInfinite(p.f) ? -20 : p.f, ls = Precision::IsInfinite(p.l) ? 20 : p.l;
  for (int i = 0; i < nev; ++i) {
    int k = (int)(r.next() % 20);
    kinds[i] = k < 3 ? 0 : k < 6 ? 1 : k < 9 ? 2 : k < 12 ? 3 : k < 15 ? 4 : k < 16 ? 5 : k < 17 ? 6 : k < 18 ? 7 : 8;
    int nn = 1 + (int)(r.next() % 5);
    // N < 0 at exactly First/Last of a B-spline makes LocalDN index before its local array (UB in OCCT): negative
    // orders are only asked of curves without a B-spline inside (N = 0 is valid everywhere).
    if (r.next() % 12 == 0) nn = hasBS ? 0 : -(int)(r.next() % 2);
    ns[i] = nn;
    if (sweep && r.next() % 3 != 0) us[i] = fs + (ls - fs) * (double)i / (double)(nev - 1);
    else us[i] = around(r, p);
    put(a, (double)kinds[i], us[i], (double)ns[i]);
  }
  a.insert(a.end(), enc.begin(), enc.end());
  w(name, a, [&] {
    occ::handle<Geom2dAdaptor_Curve> ad;
    if (mode == 0) ad = new Geom2dAdaptor_Curve(c);
    else if (mode == 1) ad = new Geom2dAdaptor_Curve(c, bf, bl);
    else ad = occ::down_cast<Geom2dAdaptor_Curve>(Geom2dAdaptor_Curve(c).Trim(bf, bl, 1e-9));
    V o;
    props(o, *ad);
    for (int i = 0; i < nev; ++i) {
      double u = us[i];
      switch (kinds[i]) {
        case 0: item(o, [&](V &t) { put(t, ad->Value(u)); }); break;
        case 1: item(o, [&](V &t) { gp_Pnt2d P; gp_Vec2d V1; ad->D1(u, P, V1); put(t, P, V1); }); break;
        case 2: item(o, [&](V &t) { gp_Pnt2d P; gp_Vec2d V1, V2; ad->D2(u, P, V1, V2); put(t, P, V1, V2); }); break;
        case 3: item(o, [&](V &t) { gp_Pnt2d P; gp_Vec2d V1, V2, V3; ad->D3(u, P, V1, V2, V3); put(t, P, V1, V2, V3); }); break;
        case 4: item(o, [&](V &t) { put(t, ad->DN(u, ns[i])); }); break;
        case 5: item(o, [&](V &t) { if (mode == 1) ad->Load(c, bf, bl); else if (mode == 0) ad->Load(c); else ad->Load(ad->Curve(), bf, bl); }); break;
        case 6: item(o, [&](V &t) { put(t, ad->IsClosed() ? 1.0 : 0.0); }); break;
        case 7: item(o, [&](V &t) {  // Trim(u, Last): evaluated at its exact First (the local path of a B-spline)
          occ::handle<Adaptor2d_Curve2d> tr = ad->Trim(u, ad->LastParameter(), 1e-9);
          gp_Pnt2d P; gp_Vec2d V1; tr->D1(u, P, V1);
          put(t, tr->FirstParameter(), tr->LastParameter(), P, V1);
        }); break;
        default: item(o, [&](V &t) {  // ShallowCopy: an empty cache on the copy
          occ::handle<Adaptor2d_Curve2d> cp = ad->ShallowCopy();
          gp_Pnt2d P; gp_Vec2d V1, V2; cp->D2(u, P, V1, V2);
          put(t, P, V1, V2);
        }); break;
      }
    }
    return o;
  });
}
}  // namespace

int main() {
  Writer w("adaptor2d");
  Rng r(0xADA2D0u);
  static const char *fam[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "trimmed", "offset"};
  static const char *modes[] = {"load", "bounded", "trim"};
  // weights: B-splines (the cache logic) and offsets (basis adaptor, AdjustDerivative) get the most cases
  static const int reps[] = {15, 15, 15, 15, 15, 50, 160, 80, 140};
  for (int fi = 0; fi < 9; ++fi) {
    for (int k = 0; k < reps[fi]; ++k) {
      for (int mode = 0; mode < 3; ++mode) {
        V enc;
        occ::handle<Geom2d_Curve> c;
        while (c.IsNull()) { enc.clear(); c = genCurve(r, enc, fi); }
        seqCase(w, r, std::string(fam[fi]) + "_" + modes[mode], c, enc, mode);
      }
    }
  }
  return 0;
}
