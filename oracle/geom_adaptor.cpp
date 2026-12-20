// Oracle for occt-geom: GeomAdaptor_Curve (load, type, bounds, continuity, intervals, resolution, accessors, and
// sequences of evaluations on one adaptor, so the B-spline span cache is rebuilt, reused, dropped by a reload of
// the same curve, and bypassed at exactly First/Last).
//
// Case inputs: mode (0 Load(C), 1 Load(C, f, l), 2 Load(C) then Trim(f, l)), f, l, nEvals, nEvals x (kind, u, n),
// then the curve encoding (same codes as geom_swept_common.hxx, copied here: 0 line, 1 circle, 2 ellipse,
// 3 hyperbola, 4 parabola, 5 trimmed, 6 offset, 7 bspline, 8 bezier).
// Outputs: a block of properties, then per evaluation a flag (1 = OCCT returned, 0 = it threw) and the values.
// Every item that can throw is flagged the same way, so one throw does not hide the rest of the case.
#include "gp_common.hxx"
#include <GeomAdaptor_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <BSplCLib.hxx>
#include <Precision.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <cmath>
#include <variant>
#include <vector>

using namespace gpo;

namespace {
// ---- reading an encoding (copied from geom_swept_common.hxx)
struct Rd {
  const V &v;
  size_t i = 0;
  double f() { return v.at(i++); }
  int n() { return (int)f(); }
  gp_XYZ xyz() { double x = f(), y = f(), z = f(); return gp_XYZ(x, y, z); }
  gp_Pnt pnt() { return gp_Pnt(xyz()); }
  gp_Dir dir() { gp_Dir d; gp_XYZ c = xyz(); *reinterpret_cast<gp_XYZ *>(&d) = c; return d; }
  gp_Ax1 ax1() { gp_Pnt p = pnt(); gp_Dir d = dir(); return gp_Ax1(p, d); }
  gp_Ax2 ax2() {
    gp_Pnt p = pnt(); gp_Dir n = dir(), x = dir(), y = dir();
    gp_Ax2 a;
    struct A2 { gp_Ax1 axis; gp_Dir vydir; gp_Dir vxdir; };
    A2 *r = reinterpret_cast<A2 *>(&a);
    r->axis = gp_Ax1(p, n); r->vydir = y; r->vxdir = x;
    return a;
  }
};

occ::handle<Geom_Curve> buildCurve(Rd &d) {
  switch (d.n()) {
    case 0: return new Geom_Line(d.ax1());
    case 1: { gp_Ax2 a = d.ax2(); double r = d.f(); return new Geom_Circle(a, r); }
    case 2: { gp_Ax2 a = d.ax2(); double r1 = d.f(), r2 = d.f(); return new Geom_Ellipse(a, r1, r2); }
    case 3: { gp_Ax2 a = d.ax2(); double r1 = d.f(), r2 = d.f(); return new Geom_Hyperbola(a, r1, r2); }
    case 4: { gp_Ax2 a = d.ax2(); double f = d.f(); return new Geom_Parabola(a, f); }
    case 5: {
      double u1 = d.f(), u2 = d.f(); bool s = d.n(), adj = d.n();
      occ::handle<Geom_Curve> b = buildCurve(d);
      return new Geom_TrimmedCurve(b, u1, u2, s, adj);
    }
    case 6: {
      double off = d.f(); gp_Dir dir = d.dir(); bool nc = d.n();
      occ::handle<Geom_Curve> b = buildCurve(d);
      return new Geom_OffsetCurve(b, off, dir, nc);
    }
    case 7: {
      int deg = d.n(); bool per = d.n(), rat = d.n(); int nk = d.n();
      NCollection_Array1<double> k(1, nk); NCollection_Array1<int> m(1, nk);
      for (int i = 1; i <= nk; ++i) k(i) = d.f();
      for (int i = 1; i <= nk; ++i) m(i) = d.n();
      int np = d.n();
      NCollection_Array1<gp_Pnt> p(1, np); NCollection_Array1<double> w(1, np);
      for (int i = 1; i <= np; ++i) p(i) = d.pnt();
      if (rat) { for (int i = 1; i <= np; ++i) w(i) = d.f(); return new Geom_BSplineCurve(p, w, k, m, deg, per); }
      return new Geom_BSplineCurve(p, k, m, deg, per);
    }
    case 8: {
      int np = d.n(); bool rat = d.n();
      NCollection_Array1<gp_Pnt> p(1, np); NCollection_Array1<double> w(1, np);
      for (int i = 1; i <= np; ++i) p(i) = d.pnt();
      if (rat) { for (int i = 1; i <= np; ++i) w(i) = d.f(); return new Geom_BezierCurve(p, w); }
      return new Geom_BezierCurve(p);
    }
  }
  throw Standard_Failure("bad curve code");
}
occ::handle<Geom_Curve> decode(const V &e) { Rd d{e}; return buildCurve(d); }

// ---- generators (append an encoding to e)
double rad(Rng &r) { return r.next() % 6 == 0 ? r.uniform(1e-3, 1e-1) : r.uniform(0.5, 50); }
void genElem(Rng &r, V &e, int k) {
  switch (k) {
    case 0: put(e, 0.0, ax1(r)); break;
    case 1: put(e, 1.0, ax2(r), rad(r)); break;
    case 2: { double a = rad(r), b = rad(r); put(e, 2.0, ax2(r), std::max(a, b), std::min(a, b)); break; }
    case 3: put(e, 3.0, ax2(r), rad(r), rad(r)); break;
    default: put(e, 4.0, ax2(r), rad(r)); break;
  }
}
void encBS(V &e, const occ::handle<Geom_BSplineCurve> &c) {
  put(e, 7.0, (double)c->Degree(), c->IsPeriodic() ? 1.0 : 0.0, c->IsRational() ? 1.0 : 0.0, (double)c->NbKnots());
  for (int i = 1; i <= c->NbKnots(); ++i) put(e, c->Knot(i));
  for (int i = 1; i <= c->NbKnots(); ++i) put(e, (double)c->Multiplicity(i));
  put(e, (double)c->NbPoles());
  for (int i = 1; i <= c->NbPoles(); ++i) put(e, c->Pole(i));
  if (c->IsRational())
    for (int i = 1; i <= c->NbPoles(); ++i) put(e, c->Weight(i));
}
// A B-spline (geom_curve.cpp's generator, smaller degrees more often): periodic or not, clamped or not, interior
// multiplicities 1..degree (so every continuity C0..CN occurs), rational or not.
occ::handle<Geom_BSplineCurve> genBS(Rng &r, bool clampedOrPeriodic) {
  for (;;) {
    int deg;
    switch (r.next() % 10) {
      case 0: deg = 1; break;
      case 1: deg = 5 + (int)(r.next() % 4); break;
      case 2: deg = (r.next() % 3 == 0) ? 25 : 9 + (int)(r.next() % 6); break;
      default: deg = 2 + (int)(r.next() % 3); break;
    }
    bool periodic = r.next() % 4 == 0;
    int nk = 2 + (int)(r.next() % 7);
    NCollection_Array1<double> knots(1, nk);
    NCollection_Array1<int> mults(1, nk);
    double k = (r.next() % 3 == 0) ? 0.0 : r.uniform(-10, 10);
    double scale = (r.next() % 6 == 0) ? 1e4 : ((r.next() % 6 == 0) ? 1e-3 : 1.0);
    for (int i = 1; i <= nk; ++i) {
      knots(i) = k;
      k += scale * ((r.next() % 5 == 0) ? 1.0 : r.uniform(0.05, 3));
    }
    for (int i = 1; i <= nk; ++i) mults(i) = 1 + (int)(r.next() % deg);
    if (periodic) {
      mults(nk) = mults(1);
    } else if (clampedOrPeriodic || r.next() % 5 != 0) {
      mults(1) = mults(nk) = deg + 1;
    } else {
      mults(1) = 1 + (int)(r.next() % (deg + 1));
      mults(nk) = 1 + (int)(r.next() % (deg + 1));
    }
    int np = BSplCLib::NbPoles(deg, periodic, mults);
    if (np < 2 || np > 120) continue;
    if (periodic && np < deg + 1) continue;
    NCollection_Array1<gp_Pnt> poles(1, np);
    double ps = (r.next() % 8 == 0) ? 1e5 : 10.0;
    for (int i = 1; i <= np; ++i) poles(i) = gp_Pnt(r.uniform(-ps, ps), r.uniform(-ps, ps), r.uniform(-ps, ps));
    try {
      occ::handle<Geom_BSplineCurve> c;
      if (r.next() % 3 == 0) {
        NCollection_Array1<double> w(1, np);
        for (int i = 1; i <= np; ++i) w(i) = r.uniform(0.3, 3);
        c = new Geom_BSplineCurve(poles, w, knots, mults, deg, periodic);
      } else {
        c = new Geom_BSplineCurve(poles, knots, mults, deg, periodic);
      }
      // Unclamped ends can give First >= Last (OCCT accepts it); such curves are left out.
      if (c->FirstParameter() < c->LastParameter()) return c;
    } catch (const Standard_Failure &) {
    }
  }
}
void genBz(Rng &r, V &e, bool cusp = false) {
  int np = 2 + (int)(r.next() % 8);
  if (r.next() % 10 == 0) np = 20 + (int)(r.next() % 7);
  if (cusp && np < 3) np = 3;
  bool rat = r.next() % 3 == 0;
  put(e, 8.0, (double)np, (double)rat);
  gp_Pnt p0(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
  for (int i = 0; i < np; ++i) {
    if (i == 0 || (cusp && i == 1)) put(e, p0);
    else put(e, gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)));
  }
  if (rat) for (int i = 0; i < np; ++i) put(e, r.uniform(0.3, 3));
}
// A trimmed curve around the basis encoding `b`.
void genTrim(Rng &r, V &e, const V &b) {
  occ::handle<Geom_Curve> c = decode(b);
  double f = c->FirstParameter(), l = c->LastParameter();
  if (Precision::IsInfinite(f)) f = -20;
  if (Precision::IsInfinite(l)) l = 20;
  double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
  if (c->IsPeriodic() && r.next() % 3 == 0) { u1 = r.uniform(-20, 20); u2 = u1 + r.uniform(-8, 8); }
  if (u1 == u2) u2 = l;
  put(e, 5.0, u1, u2, (double)(r.next() % 4 != 0), (double)(r.next() % 3 != 0));
  e.insert(e.end(), b.begin(), b.end());
}
double offsetValue(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return -r.uniform(0.01, 20);
    default: return r.uniform(-20, 20);
  }
}

// family: 0..4 elementary, 5 bezier, 6 bspline, 7 periodic-or-clamped bspline, 8 trimmed, 9 offset
void genCurve(Rng &r, V &e, int family, int depth = 0) {
  if (family <= 4) { genElem(r, e, family); return; }
  if (family == 5) { genBz(r, e); return; }
  if (family == 6 || family == 7) { encBS(e, genBS(r, family == 7)); return; }
  if (family == 8) {
    V b;
    int k = (int)(r.next() % 10);
    if (depth > 0 && k >= 8) k = 6;
    genCurve(r, b, k == 8 ? 6 : k, depth + 1);
    genTrim(r, e, b);
    return;
  }
  // offset
  put(e, 6.0, offsetValue(r));
  gp_Dir d = dir(r);
  bool nc = r.next() % 2 == 0;
  switch (r.next() % 8) {
    case 0: { // planar conic with the offset direction along its normal (the usual use)
      gp_Ax2 a2 = ax2(r);
      put(e, a2.Direction(), (double)nc);
      if (r.next() % 2) put(e, 1.0, a2, rad(r));
      else { double a = rad(r), b = rad(r); put(e, 2.0, a2, std::max(a, b), std::min(a, b)); }
      break;
    }
    case 1: put(e, d, (double)nc); genElem(r, e, (int)(r.next() % 5)); break;
    case 2: put(e, d, (double)nc); genBz(r, e); break;
    case 3: put(e, d, (double)nc); genBz(r, e, true); break; // cusp at U = 0
    case 4: { put(e, d, (double)nc); V b; genCurve(r, b, 7, depth + 1); genTrim(r, e, b); break; }
    case 5: put(e, d, (double)nc); if (depth == 0) genCurve(r, e, 9, depth + 1); else genBz(r, e); break;
    default: put(e, d, (double)nc); genCurve(r, e, 7, depth + 1); break;
  }
}

// ---- outputs
void putShape(V &o, const gp_Ax2 &a) { put(o, a); }

template <class F> void item(V &o, F &&f) {
  V tmp;
  try {
    f(tmp);
  } catch (const Standard_Failure &) {
    o.push_back(0.0);
    return;
  } catch (const std::exception &) { // std::bad_variant_access from the release accessors
    o.push_back(0.0);
    return;
  }
  o.push_back(1.0);
  o.insert(o.end(), tmp.begin(), tmp.end());
}

void props(V &o, const GeomAdaptor_Curve &a) {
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
  put(o, a.Resolution(1e-7), a.Resolution(0.37));
  item(o, [&](V &t) { put(t, (double)a.Degree()); });
  put(o, a.IsRational() ? 1.0 : 0.0);
  item(o, [&](V &t) { put(t, (double)a.NbPoles()); });
  item(o, [&](V &t) { put(t, (double)a.NbKnots()); });
  item(o, [&](V &t) { gp_Lin l = a.Line(); put(t, l.Position()); });
  item(o, [&](V &t) { gp_Circ c = a.Circle(); put(t, c.Position(), c.Radius()); });
  item(o, [&](V &t) { gp_Elips c = a.Ellipse(); put(t, c.Position(), c.MajorRadius(), c.MinorRadius()); });
  item(o, [&](V &t) { gp_Hypr c = a.Hyperbola(); put(t, c.Position(), c.MajorRadius(), c.MinorRadius()); });
  item(o, [&](V &t) { gp_Parab c = a.Parabola(); put(t, c.Position(), c.Focal()); });
  item(o, [&](V &t) { put(t, (double)a.Bezier()->NbPoles()); });
  item(o, [&](V &t) { put(t, (double)a.BSpline()->NbKnots()); });
  item(o, [&](V &t) { put(t, a.OffsetCurve()->Offset()); });
}

// ---- parameters
struct Params {
  double f, l, period;
  bool periodic;
  std::vector<double> knots;
};
double around(Rng &r, const Params &p) {
  double f = p.f, l = p.l;
  bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
  if (inf) { f = -20; l = 20; }
  double w = l - f;
  switch (r.next() % 14) {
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
    default: return r.uniform(f, l);
  }
}

// The B-spline a curve evaluates through (itself, or the basis of a trimmed / offset curve), if any.
occ::handle<Geom_BSplineCurve> innerBS(const occ::handle<Geom_Curve> &c) {
  if (auto t = occ::down_cast<Geom_TrimmedCurve>(c)) return innerBS(t->BasisCurve());
  if (auto o = occ::down_cast<Geom_OffsetCurve>(c)) return innerBS(o->BasisCurve());
  return occ::down_cast<Geom_BSplineCurve>(c);
}

// One case: a curve, a load mode, a sequence of evaluations.
void seqCase(Writer &w, Rng &r, const std::string &name, const V &enc, int mode, bool allowNegN) {
  occ::handle<Geom_Curve> c0;
  try { c0 = decode(enc); } catch (const Standard_Failure &) { return; }
  double f = c0->FirstParameter(), l = c0->LastParameter();
  bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
  double ff = inf ? -20 : f, ll = inf ? 20 : l;
  // bounds for mode 1 / 2: inside the curve's range, at knots, or (rarely) reversed beyond Confusion (throws)
  double bf = f, bl = l;
  Params p{f, l, 0.0, false, {}};
  // A periodic trimmed curve with First > Last (kept by Geom without adjustment) makes Load throw: such cases
  // stay in (all "e":1); the parameters then come from the curve alone.
  bool probePeriodic = c0->IsPeriodic();
  double probePeriod = probePeriodic ? c0->Period() : 0.0;
  try {
    GeomAdaptor_Curve probe(c0);
    probePeriodic = probe.IsPeriodic();
    probePeriod = probe.Period();
    if (probe.GetType() == GeomAbs_BSplineCurve) {
      occ::handle<Geom_BSplineCurve> bs = probe.BSpline();
      for (int i = 1; i <= bs->NbKnots(); ++i) p.knots.push_back(bs->Knot(i));
    }
  } catch (const Standard_Failure &) {
  }
  if (mode != 0) {
    double a = r.uniform(ff, ll), b = r.uniform(ff, ll);
    if (!p.knots.empty() && r.next() % 3 == 0) a = p.knots[r.next() % p.knots.size()];
    if (!p.knots.empty() && r.next() % 3 == 0) b = p.knots[r.next() % p.knots.size()];
    if (a > b) std::swap(a, b);
    if (r.next() % 12 == 0) { a = b + (r.next() % 2 ? 1e-8 : 1e-6); } // within / beyond Confusion
    if (probePeriodic && r.next() % 4 == 0) { a = r.uniform(-20, 20); b = a + r.uniform(0.1, 1.5) * probePeriod; }
    bf = a; bl = b;
  }
  p.f = mode == 0 ? f : bf;
  p.l = mode == 0 ? l : bl;
  p.periodic = probePeriodic;
  p.period = probePeriodic ? probePeriod : 0.0;
  // A non-periodic B-spline whose last knot has multiplicity < degree + 1: at or beyond its LastParameter the
  // cache's span search (BSplCLib::LocateParameter on the flat knots) can step past SpanIndexMax, and
  // BSplCLib::BuildCache then reads poles past the end of the array (undefined behaviour). Such parameters are
  // left out (moved to the middle of the curve) unless they are exactly the adaptor's own Last of the B-spline
  // itself, which evaluates locally.
  double ubLimit = 1e300;
  bool selfBS = false;
  if (occ::handle<Geom_BSplineCurve> ib = innerBS(c0)) {
    selfBS = !occ::down_cast<Geom_BSplineCurve>(c0).IsNull() || !occ::down_cast<Geom_TrimmedCurve>(c0).IsNull();
    if (!ib->IsPeriodic() && ib->Multiplicity(ib->NbKnots()) < ib->Degree() + 1) {
      double bl = ib->LastParameter();
      ubLimit = bl - 1e-13 * std::max(1.0, std::abs(bl));
    }
  }
  auto safeU = [&](double u) {
    if (u < ubLimit) return u;
    if (selfBS && u == p.l) return u;
    occ::handle<Geom_BSplineCurve> ib = innerBS(c0);
    return 0.5 * (ib->FirstParameter() + ib->LastParameter());
  };
  // evaluations
  int nev = 12 + (int)(r.next() % 12);
  V a;
  put(a, (double)mode, bf, bl, (double)nev);
  std::vector<int> kinds(nev), ns(nev);
  std::vector<double> us(nev);
  bool sweep = r.next() % 2 == 0;
  double fs = Precision::IsInfinite(p.f) ? -20 : p.f, ls = Precision::IsInfinite(p.l) ? 20 : p.l;
  for (int i = 0; i < nev; ++i) {
    int k = (int)(r.next() % 16);
    kinds[i] = k < 3 ? 0 : k < 6 ? 1 : k < 9 ? 2 : k < 12 ? 3 : k < 14 ? 4 : k < 15 ? 5 : 6;
    int nn = 1 + (int)(r.next() % 5);
    // N < 0 at exactly First/Last of a B-spline makes LocalDN index before its local array (UB in OCCT): negative
    // orders are only asked of curves without a B-spline inside (N = 0 is valid everywhere).
    if (r.next() % 12 == 0) nn = allowNegN ? -(int)(r.next() % 2) : 0;
    ns[i] = nn;
    if (sweep && r.next() % 3 != 0) us[i] = fs + (ls - fs) * (double)i / (double)(nev - 1);
    else us[i] = around(r, p);
    us[i] = safeU(us[i]);
    put(a, (double)kinds[i], us[i], (double)ns[i]);
  }
  a.insert(a.end(), enc.begin(), enc.end());
  w(name, a, [&] {
    occ::handle<Geom_Curve> c = decode(enc);
    occ::handle<GeomAdaptor_Curve> ad;
    if (mode == 0) ad = new GeomAdaptor_Curve(c);
    else if (mode == 1) ad = new GeomAdaptor_Curve(c, bf, bl);
    else ad = occ::down_cast<GeomAdaptor_Curve>(GeomAdaptor_Curve(c).Trim(bf, bl, 1e-9));
    V o;
    props(o, *ad);
    for (int i = 0; i < nev; ++i) {
      double u = us[i];
      switch (kinds[i]) {
        case 0: item(o, [&](V &t) { put(t, ad->Value(u)); }); break;
        case 1: item(o, [&](V &t) { gp_Pnt P; gp_Vec V1; ad->D1(u, P, V1); put(t, P, V1); }); break;
        case 2: item(o, [&](V &t) { gp_Pnt P; gp_Vec V1, V2; ad->D2(u, P, V1, V2); put(t, P, V1, V2); }); break;
        case 3: item(o, [&](V &t) { gp_Pnt P; gp_Vec V1, V2, V3; ad->D3(u, P, V1, V2, V3); put(t, P, V1, V2, V3); }); break;
        case 4: item(o, [&](V &t) { put(t, ad->DN(u, ns[i])); }); break;
        case 5: item(o, [&](V &t) { if (mode == 1) ad->Load(c, bf, bl); else if (mode == 0) ad->Load(c); else ad->Load(ad->Curve(), bf, bl); }); break;
        default: item(o, [&](V &t) { put(t, ad->IsClosed() ? 1.0 : 0.0); }); break;
      }
    }
    return o;
  });
}
} // namespace

int main() {
  Writer w("geom_adaptor");
  Rng r(0xADA9705u);
  static const char *fam[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "bspline_cp",
                              "trimmed", "offset"};
  static const char *modes[] = {"load", "bounded", "trim"};
  // weights: B-splines (the cache logic) get the most cases
  static const int reps[] = {12, 12, 12, 12, 12, 40, 120, 80, 60, 70};
  for (int fi = 0; fi < 10; ++fi) {
    for (int k = 0; k < reps[fi]; ++k) {
      for (int mode = 0; mode < 3; ++mode) {
        V enc;
        for (;;) {
          try { enc.clear(); genCurve(r, enc, fi); break; } catch (const Standard_Failure &) {}
        }
        seqCase(w, r, std::string(fam[fi]) + "_" + modes[mode], enc, mode, fi <= 5);
      }
    }
  }
  return 0;
}
