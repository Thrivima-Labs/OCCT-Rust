// Shared by the occt-geom swept/trimmed/offset oracles (geom_swept.cpp, geom_offset*.cpp): curves and surfaces are
// described by a flat number list ("encoding") that both this file and the Rust tests (tests/swept_common) build
// from, so OCCT's constructor checks run inside the case (a throw becomes "e":1).
#pragma once
#include "gp_common.hxx"
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <gp_GTrsf2d.hxx>

namespace gso {
using namespace gpo;

// ---- reading an encoding
struct Rd {
  const V &v;
  size_t i = 0;
  double f() { return v.at(i++); }
  int n() { return (int)f(); }
  gp_XYZ xyz() { double x = f(), y = f(), z = f(); return gp_XYZ(x, y, z); }
  gp_Pnt pnt() { return gp_Pnt(xyz()); }
  // Directions are read back exactly: gp_Dir's constructor would renormalise, so set the coordinates directly.
  gp_Dir dir() { gp_Dir d; d.SetCoord(1, 0, 0); gp_XYZ c = xyz(); *reinterpret_cast<gp_XYZ *>(&d) = c; return d; }
  gp_Ax1 ax1() { gp_Pnt p = pnt(); gp_Dir d = dir(); return gp_Ax1(p, d); }
  gp_Ax2 ax2() {
    gp_Pnt p = pnt(); gp_Dir n = dir(), x = dir(), y = dir();
    gp_Ax2 a; a.SetLocation(p);
    // gp_Ax2 layout: axis (loc, dir), vydir, vxdir.
    struct A2 { gp_Ax1 axis; gp_Dir vydir; gp_Dir vxdir; };
    A2 *r = reinterpret_cast<A2 *>(&a);
    r->axis = gp_Ax1(p, n); r->vydir = y; r->vxdir = x;
    return a;
  }
  gp_Ax3 ax3() {
    gp_Pnt p = pnt(); gp_Dir n = dir(), x = dir(), y = dir();
    gp_Ax3 a;
    struct A3 { gp_Ax1 axis; gp_Dir vydir; gp_Dir vxdir; };
    A3 *r = reinterpret_cast<A3 *>(&a);
    r->axis = gp_Ax1(p, n); r->vydir = y; r->vxdir = x;
    return a;
  }
};

// ---- curves: 0 line(ax1) 1 circle(ax2 r) 2 ellipse(ax2 a b) 3 hyperbola(ax2 a b) 4 parabola(ax2 f)
//      5 trimmed(u1 u2 sense adjust, basis) 6 offset curve(offset dir notcheck, basis)
//      7 bspline(deg periodic rational nk [knots] [mults] np [poles] [weights]) 8 bezier(np rational [poles] [weights])
inline occ::handle<Geom_Curve> buildCurve(Rd &d) {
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

// ---- surfaces: 10 plane(ax3) 11 cylinder(ax3 r) 12 cone(ax3 ang r) 13 sphere(ax3 r) 14 torus(ax3 R r)
//      20 extrusion(dir, curve) 21 revolution(ax1, curve) 30 rect trimmed(mode u1 u2 v1 v2 us vs, basis)
//      40 offset surface(offset notcheck, basis)
inline occ::handle<Geom_Surface> buildSurface(Rd &d) {
  switch (d.n()) {
    case 10: return new Geom_Plane(d.ax3());
    case 11: { gp_Ax3 a = d.ax3(); double r = d.f(); return new Geom_CylindricalSurface(a, r); }
    case 12: { gp_Ax3 a = d.ax3(); double g = d.f(), r = d.f(); return new Geom_ConicalSurface(a, g, r); }
    case 13: { gp_Ax3 a = d.ax3(); double r = d.f(); return new Geom_SphericalSurface(a, r); }
    case 14: { gp_Ax3 a = d.ax3(); double r1 = d.f(), r2 = d.f(); return new Geom_ToroidalSurface(a, r1, r2); }
    case 20: { gp_Dir v = d.dir(); occ::handle<Geom_Curve> c = buildCurve(d); return new Geom_SurfaceOfLinearExtrusion(c, v); }
    case 21: { gp_Ax1 a = d.ax1(); occ::handle<Geom_Curve> c = buildCurve(d); return new Geom_SurfaceOfRevolution(c, a); }
    case 30: {
      int mode = d.n(); double u1 = d.f(), u2 = d.f(), v1 = d.f(), v2 = d.f(); bool us = d.n(), vs = d.n();
      occ::handle<Geom_Surface> b = buildSurface(d);
      if (mode == 0) return new Geom_RectangularTrimmedSurface(b, u1, u2, v1, v2, us, vs);
      if (mode == 1) return new Geom_RectangularTrimmedSurface(b, u1, u2, true, us);
      return new Geom_RectangularTrimmedSurface(b, v1, v2, false, vs);
    }
    case 40: {
      double off = d.f(); bool nc = d.n();
      occ::handle<Geom_Surface> b = buildSurface(d);
      return new Geom_OffsetSurface(b, off, nc);
    }
    case 50: {
      int ud = d.n(), vd = d.n(); bool up = d.n(), vp = d.n(), rat = d.n();
      int nuk = d.n();
      NCollection_Array1<double> uk(1, nuk); NCollection_Array1<int> um(1, nuk);
      for (int i = 1; i <= nuk; ++i) uk(i) = d.f();
      for (int i = 1; i <= nuk; ++i) um(i) = d.n();
      int nvk = d.n();
      NCollection_Array1<double> vk(1, nvk); NCollection_Array1<int> vm(1, nvk);
      for (int i = 1; i <= nvk; ++i) vk(i) = d.f();
      for (int i = 1; i <= nvk; ++i) vm(i) = d.n();
      int nu = d.n(), nv = d.n();
      NCollection_Array2<gp_Pnt> p(1, nu, 1, nv); NCollection_Array2<double> w(1, nu, 1, nv);
      for (int i = 1; i <= nu; ++i) for (int j = 1; j <= nv; ++j) p(i, j) = d.pnt();
      if (rat) {
        for (int i = 1; i <= nu; ++i) for (int j = 1; j <= nv; ++j) w(i, j) = d.f();
        return new Geom_BSplineSurface(p, w, uk, vk, um, vm, ud, vd, up, vp);
      }
      return new Geom_BSplineSurface(p, uk, vk, um, vm, ud, vd, up, vp);
    }
    case 51: {
      int nu = d.n(), nv = d.n(); bool rat = d.n();
      NCollection_Array2<gp_Pnt> p(1, nu, 1, nv); NCollection_Array2<double> w(1, nu, 1, nv);
      for (int i = 1; i <= nu; ++i) for (int j = 1; j <= nv; ++j) p(i, j) = d.pnt();
      if (rat) {
        for (int i = 1; i <= nu; ++i) for (int j = 1; j <= nv; ++j) w(i, j) = d.f();
        return new Geom_BezierSurface(p, w);
      }
      return new Geom_BezierSurface(p);
    }
  }
  throw Standard_Failure("bad surface code");
}

// ---- outputs
inline int curveCode(const occ::handle<Geom_Curve> &c) {
  if (c->IsInstance(STANDARD_TYPE(Geom_Line))) return 0;
  if (c->IsInstance(STANDARD_TYPE(Geom_Circle))) return 1;
  if (c->IsInstance(STANDARD_TYPE(Geom_Ellipse))) return 2;
  if (c->IsInstance(STANDARD_TYPE(Geom_Hyperbola))) return 3;
  if (c->IsInstance(STANDARD_TYPE(Geom_Parabola))) return 4;
  if (c->IsInstance(STANDARD_TYPE(Geom_TrimmedCurve))) return 5;
  if (c->IsInstance(STANDARD_TYPE(Geom_OffsetCurve))) return 6;
  if (c->IsInstance(STANDARD_TYPE(Geom_BSplineCurve))) return 7;
  if (c->IsInstance(STANDARD_TYPE(Geom_BezierCurve))) return 8;
  return -1;
}
/// A curve as code, bounds and D1 at three parameters inside (or around) its range.
inline void putCurve(V &o, const occ::handle<Geom_Curve> &c) {
  put(o, (double)curveCode(c), c->FirstParameter(), c->LastParameter());
  for (double t : {0.3, 1.1, -0.7}) { gp_Pnt p; gp_Vec v; c->D1(t, p, v); put(o, p, v); }
}
inline void putD3(V &o, const occ::handle<Geom_Surface> &s, double u, double v) {
  gp_Pnt p; gp_Vec a, b, c, e, f, g, h, i, j;
  s->D3(u, v, p, a, b, c, e, f, g, h, i, j);
  put(o, p, a, b, c, e, f, g, h, i, j);
}
inline void putProps(V &o, const occ::handle<Geom_Surface> &s) {
  double u1, u2, v1, v2;
  s->Bounds(u1, u2, v1, v2);
  put(o, u1, u2, v1, v2);
  put(o, (double)s->IsUClosed(), (double)s->IsVClosed(), (double)s->IsUPeriodic(), (double)s->IsVPeriodic());
  put(o, (double)s->Continuity(), (double)s->IsCNu(1), (double)s->IsCNv(2));
  put(o, s->IsUPeriodic() ? s->UPeriod() : 0.0, s->IsVPeriodic() ? s->VPeriod() : 0.0);
}
inline void putGTrsf2d(V &o, const gp_GTrsf2d &g) {
  for (int i = 1; i <= 2; ++i) for (int j = 1; j <= 3; ++j) o.push_back(g.Value(i, j));
}

// ---- generators (append an encoding to e)
inline double rad(Rng &r) { return r.next() % 6 == 0 ? r.uniform(1e-3, 1e-1) : r.uniform(0.5, 50); }
inline void genCurve(Rng &r, V &e, int depth = 0) {
  int k = (int)(r.next() % (depth == 0 ? 6 : 5));
  switch (k) {
    case 0: put(e, 0.0, ax1(r)); break;
    case 1: put(e, 1.0, ax2(r), rad(r)); break;
    case 2: { double a = rad(r), b = rad(r); put(e, 2.0, ax2(r), std::max(a, b), std::min(a, b)); break; }
    case 3: put(e, 3.0, ax2(r), rad(r), rad(r)); break;
    case 4: put(e, 4.0, ax2(r), rad(r)); break;
    default: {
      double u1 = r.uniform(-3, 3), u2 = r.uniform(-3, 3);
      put(e, 5.0, u1, u2, (double)(r.next() % 2), (double)(r.next() % 4 != 0));
      genCurve(r, e, depth + 1);
    }
  }
}
inline void genElementary(Rng &r, V &e) {
  switch (r.next() % 5) {
    case 0: put(e, 10.0, ax3(r)); break;
    case 1: put(e, 11.0, ax3(r), rad(r)); break;
    case 2: { double g = r.uniform(0.05, 1.4) * (r.next() % 2 ? 1 : -1); put(e, 12.0, ax3(r), g, rad(r)); break; }
    case 3: put(e, 13.0, ax3(r), rad(r)); break;
    default: { double a = rad(r), b = rad(r); put(e, 14.0, ax3(r), std::max(a, b), std::min(a, b)); break; }
  }
}
/// A revolution of a circle centred on the axis, in a plane containing it: poles at curve parameters 0 and pi.
inline void genPoleRevolution(Rng &r, V &e) {
  gp_Ax1 a = ax1(r);
  gp_Dir n;
  for (;;) { gp_Dir x = dir(r); if (!x.IsParallel(a.Direction(), 1e-2)) { n = a.Direction().Crossed(x); break; } }
  gp_Ax2 c(a.Location(), n, a.Direction());
  put(e, 21.0, a, 1.0, c, rad(r));
}
/// A Bezier curve: 2..6 poles, maybe rational; `cusp` doubles the first pole (D1 = 0 at U = 0).
inline void genBezier(Rng &r, V &e, bool cusp = false) {
  int np = 2 + (int)(r.next() % 5);
  if (cusp && np < 3) np = 3;
  bool rat = r.next() % 3 == 0;
  put(e, 8.0, (double)np, (double)rat);
  gp_Pnt p0 = pnt(r);
  for (int i = 0; i < np; ++i) put(e, (cusp && i == 1) || i == 0 ? p0 : pnt(r));
  if (rat) for (int i = 0; i < np; ++i) put(e, r.uniform(0.3, 3));
}
/// A non-periodic B-spline curve. kind 0: smooth (interior multiplicity < degree); 1: a C0 knot (multiplicity =
/// degree) with random poles; 2: a C0 knot whose neighbouring poles are collinear (G1).
inline void genBSpline(Rng &r, V &e, int kind = 0) {
  int deg = kind ? 2 + (int)(r.next() % 2) : 1 + (int)(r.next() % 4);
  if (kind == 0 && deg == 1) deg = 2;
  int nk = 2 + (int)(r.next() % 4);
  if (kind && nk < 3) nk = 3;
  std::vector<double> k(nk);
  std::vector<int> m(nk);
  double t = r.uniform(-2, 1);
  for (int i = 0; i < nk; ++i) { k[i] = t; t += r.uniform(0.2, 2); m[i] = i == 0 || i == nk - 1 ? deg + 1 : 1 + (int)(r.next() % (deg - 1 > 0 ? deg - 1 : 1)); }
  int c0 = kind ? 1 + (int)(r.next() % (nk - 2)) : -1;
  if (kind) m[c0] = deg;
  int np = -(deg + 1);
  for (int x : m) np += x;
  bool rat = r.next() % 3 == 0;
  put(e, 7.0, (double)deg, 0.0, (double)rat, (double)nk);
  for (double x : k) put(e, x);
  for (int x : m) put(e, (double)x);
  put(e, (double)np);
  std::vector<gp_Pnt> p(np);
  for (auto &x : p) x = pnt(r);
  if (kind == 2) {
    // The pole shared by both sides of the C0 knot is index sum(m[0..c0]) - deg - 1 + deg = sum(m[0..=c0]) - deg - 1.
    int s = 0;
    for (int i = 0; i <= c0; ++i) s += m[i];
    int j = s - deg - 1;
    if (j >= 1 && j + 1 < np) { gp_Vec d(p[j - 1], p[j]); p[j + 1] = p[j].Translated(d * r.uniform(0.3, 2)); }
  }
  for (auto &x : p) put(e, x);
  if (rat) for (int i = 0; i < np; ++i) put(e, kind == 2 ? 1.0 : r.uniform(0.3, 3));
}
/// Knots and multiplicities of a non-periodic flat-ended knot vector of degree `deg`; `c0` forces one interior
/// knot to multiplicity `deg`. Returns the pole count.
inline int genKnots(Rng &r, V &e, int deg, bool c0) {
  int nk = 2 + (int)(r.next() % 3);
  if (c0 && nk < 3) nk = 3;
  std::vector<double> k(nk);
  std::vector<int> m(nk);
  double t = r.uniform(-2, 1);
  for (int i = 0; i < nk; ++i) { k[i] = t; t += r.uniform(0.3, 2); m[i] = i == 0 || i == nk - 1 ? deg + 1 : 1 + (int)(r.next() % (deg > 1 ? deg - 1 : 1)); }
  if (c0) m[1 + (int)(r.next() % (nk - 2))] = deg;
  put(e, (double)nk);
  for (double x : k) put(e, x);
  for (int x : m) put(e, (double)x);
  int np = -(deg + 1);
  for (int x : m) np += x;
  return np;
}
/// A non-periodic B-spline surface with random poles (so no degenerate boundary); `c0` puts a C0 knot in U.
inline void genBSplineSurface(Rng &r, V &e, bool c0 = false) {
  int ud = r.next() % 6 == 0 ? 1 : 2 + (int)(r.next() % 2), vd = r.next() % 6 == 0 ? 1 : 2 + (int)(r.next() % 2);
  if (c0 && ud < 2) ud = 2;
  bool rat = r.next() % 3 == 0;
  put(e, 50.0, (double)ud, (double)vd, 0.0, 0.0, (double)rat);
  int nu = genKnots(r, e, ud, c0);
  int nv = genKnots(r, e, vd, false);
  put(e, (double)nu, (double)nv);
  gp_Pnt o = pnt(r);
  for (int i = 0; i < nu; ++i)
    for (int j = 0; j < nv; ++j) put(e, gp_Pnt(o.X() + 10 * i + r.uniform(-4, 4), o.Y() + 10 * j + r.uniform(-4, 4), o.Z() + r.uniform(-8, 8)));
  if (rat) for (int i = 0; i < nu * nv; ++i) put(e, r.uniform(0.5, 2));
}
/// A Bezier surface: 2..5 x 2..5 poles over a bumpy grid.
inline void genBezierSurface(Rng &r, V &e) {
  int nu = 2 + (int)(r.next() % 4), nv = 2 + (int)(r.next() % 4);
  bool rat = r.next() % 3 == 0;
  put(e, 51.0, (double)nu, (double)nv, (double)rat);
  gp_Pnt o = pnt(r);
  for (int i = 0; i < nu; ++i)
    for (int j = 0; j < nv; ++j) put(e, gp_Pnt(o.X() + 10 * i + r.uniform(-4, 4), o.Y() + 10 * j + r.uniform(-4, 4), o.Z() + r.uniform(-8, 8)));
  if (rat) for (int i = 0; i < nu * nv; ++i) put(e, r.uniform(0.5, 2));
}
}  // namespace gso
