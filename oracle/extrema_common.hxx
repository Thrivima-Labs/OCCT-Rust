// Shared by the occt-extrema oracles (oracle/extrema*.cpp): the curve encoding and generators of geom_adaptor.cpp
// (copied: codes 0 line, 1 circle, 2 ellipse, 3 hyperbola, 4 parabola, 5 trimmed, 6 offset, 7 bspline, 8 bezier),
// and output helpers.
#pragma once
#include "gp_common.hxx"
#include <BSplCLib.hxx>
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
#include <Precision.hxx>
#include <cmath>
#include <vector>

using namespace gpo;

namespace ext {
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

template <class F> void item(V &o, F &&f) {
  V tmp;
  try {
    f(tmp);
  } catch (const Standard_Failure &) {
    o.push_back(0.0);
    return;
  } catch (const std::exception &) {
    o.push_back(0.0);
    return;
  }
  o.push_back(1.0);
  o.insert(o.end(), tmp.begin(), tmp.end());
}
} // namespace ext
