// Shared by convert_geom.cpp (curves) and convert_geom_surf.cpp (surfaces), the oracles for occt-convert, GeomConvert / Geom2dConvert: curves and surfaces to B-splines, B-spline splitting,
// knot splitting, B-spline to Bezier pieces, composite curves.
//
// Geometry is written into "in" with a self-describing encoding that crates/occt-convert/tests/convert_geom.rs
// decodes the same way:
//   3D curve:  0 line [loc3 dir3] | 1 circle [ax2 r] | 2 ellipse [ax2 R r] | 3 hyperbola [ax2 R r]
//              | 4 parabola [ax2 focal] | 5 bezier [np rat poles (weights)] | 6 bspline [deg per rat np poles
//              (weights) nk knots mults] | 10 trimmed [u1 u2 basis]          (ax2 = loc3 dir3 xdir3)
//   2D curve:  same kinds, ax22d = [loc2 xdir2 sense], line [loc2 dir2], poles in 2D.
//   surface:   0 plane [ax3] | 1 cylinder [ax3 r] | 2 cone [ax3 ang r] | 3 sphere [ax3 r] | 4 torus [ax3 R r]
//              | 5 bezier [nu nv rat poles (weights)] | 6 bspline [udeg vdeg uper vper rat nu nv poles (weights)
//              nuk uknots umults nvk vknots vmults] | 7 revolution [loc3 dir3 curve] | 8 extrusion [dir3 curve]
//              | 10 rectangular trimmed [u1 u2 v1 v2 basis]                   (ax3 = 10 values, see rax3)
// Outputs: a B-spline curve is [deg per rat np poles weights nk knots mults] (weights always written), a
// B-spline surface [udeg vdeg uper vper rat nu nv poles weights nuk uknots umults nvk vknots vmults].
#pragma once
#include "convert_common.hxx"
#include <Geom2dConvert.hxx>
#include <Geom2dConvert_BSplineCurveKnotSplitting.hxx>
#include <Geom2dConvert_BSplineCurveToBezierCurve.hxx>
#include <Geom2dConvert_CompCurveToBSplineCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_BSplineCurveKnotSplitting.hxx>
#include <GeomConvert_BSplineCurveToBezierCurve.hxx>
#include <GeomConvert_BSplineSurfaceKnotSplitting.hxx>
#include <GeomConvert_BSplineSurfaceToBezierSurface.hxx>
#include <GeomConvert_CompCurveToBSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_HArray1.hxx>
#include <BSplCLib.hxx>
#include <memory>

using namespace cvo;

// ---------- reading the encodings back (the oracle builds geometry from the same arrays Rust reads) ----------

struct Rd {
  const V &a;
  size_t i = 0;
  double f() { return a[i++]; }
  int n() { return (int)a[i++]; }
  gp_Pnt p3() { double x = f(), y = f(), z = f(); return gp_Pnt(x, y, z); }
  gp_Dir d3() { double x = f(), y = f(), z = f(); return gp_Dir(x, y, z); }
  gp_Pnt2d p2() { double x = f(), y = f(); return gp_Pnt2d(x, y); }
  gp_Dir2d d2() { double x = f(), y = f(); return gp_Dir2d(x, y); }
  gp_Ax2 ax2() { gp_Pnt p = p3(); gp_Dir n = d3(); gp_Dir x = d3(); return gp_Ax2(p, n, x); }
  gp_Ax3 ax3() { gp_Ax3 a3 = cvo::ax3(a, i); i += 10; return a3; }
};

static occ::handle<Geom_Curve> curve3(Rd &r) {
  int k = r.n();
  switch (k) {
  case 0: { gp_Pnt p = r.p3(); gp_Dir d = r.d3(); return new Geom_Line(p, d); }
  case 1: { gp_Ax2 a = r.ax2(); double R = r.f(); return new Geom_Circle(a, R); }
  case 2: { gp_Ax2 a = r.ax2(); double R = r.f(), q = r.f(); return new Geom_Ellipse(a, R, q); }
  case 3: { gp_Ax2 a = r.ax2(); double R = r.f(), q = r.f(); return new Geom_Hyperbola(a, R, q); }
  case 4: { gp_Ax2 a = r.ax2(); double F = r.f(); return new Geom_Parabola(a, F); }
  case 5: {
    int np = r.n(), rat = r.n();
    NCollection_Array1<gp_Pnt> P(1, np);
    for (int j = 1; j <= np; ++j) P(j) = r.p3();
    if (!rat) return new Geom_BezierCurve(P);
    NCollection_Array1<double> W(1, np);
    for (int j = 1; j <= np; ++j) W(j) = r.f();
    return new Geom_BezierCurve(P, W);
  }
  case 6: {
    int deg = r.n(), per = r.n(), rat = r.n(), np = r.n();
    NCollection_Array1<gp_Pnt> P(1, np);
    for (int j = 1; j <= np; ++j) P(j) = r.p3();
    NCollection_Array1<double> W(1, np);
    if (rat) for (int j = 1; j <= np; ++j) W(j) = r.f();
    int nk = r.n();
    NCollection_Array1<double> K(1, nk);
    NCollection_Array1<int> M(1, nk);
    for (int j = 1; j <= nk; ++j) K(j) = r.f();
    for (int j = 1; j <= nk; ++j) M(j) = r.n();
    if (rat) return new Geom_BSplineCurve(P, W, K, M, deg, per != 0);
    return new Geom_BSplineCurve(P, K, M, deg, per != 0);
  }
  default: {
    double u1 = r.f(), u2 = r.f();
    occ::handle<Geom_Curve> b = curve3(r);
    return new Geom_TrimmedCurve(b, u1, u2);
  }
  }
}

static occ::handle<Geom2d_Curve> curve2(Rd &r) {
  int k = r.n();
  auto ax = [&](bool &sense) { gp_Pnt2d p = r.p2(); gp_Dir2d d = r.d2(); sense = r.n() != 0; return gp_Ax2d(p, d); };
  bool s;
  switch (k) {
  case 0: { gp_Pnt2d p = r.p2(); gp_Dir2d d = r.d2(); return new Geom2d_Line(p, d); }
  case 1: { gp_Ax2d a = ax(s); double R = r.f(); return new Geom2d_Circle(a, R, s); }
  case 2: { gp_Ax2d a = ax(s); double R = r.f(), q = r.f(); return new Geom2d_Ellipse(a, R, q, s); }
  case 3: { gp_Ax2d a = ax(s); double R = r.f(), q = r.f(); return new Geom2d_Hyperbola(a, R, q, s); }
  case 4: { gp_Ax2d a = ax(s); double F = r.f(); return new Geom2d_Parabola(a, F, s); }
  case 5: {
    int np = r.n(), rat = r.n();
    NCollection_Array1<gp_Pnt2d> P(1, np);
    for (int j = 1; j <= np; ++j) P(j) = r.p2();
    if (!rat) return new Geom2d_BezierCurve(P);
    NCollection_Array1<double> W(1, np);
    for (int j = 1; j <= np; ++j) W(j) = r.f();
    return new Geom2d_BezierCurve(P, W);
  }
  case 6: {
    int deg = r.n(), per = r.n(), rat = r.n(), np = r.n();
    NCollection_Array1<gp_Pnt2d> P(1, np);
    for (int j = 1; j <= np; ++j) P(j) = r.p2();
    NCollection_Array1<double> W(1, np);
    if (rat) for (int j = 1; j <= np; ++j) W(j) = r.f();
    int nk = r.n();
    NCollection_Array1<double> K(1, nk);
    NCollection_Array1<int> M(1, nk);
    for (int j = 1; j <= nk; ++j) K(j) = r.f();
    for (int j = 1; j <= nk; ++j) M(j) = r.n();
    if (rat) return new Geom2d_BSplineCurve(P, W, K, M, deg, per != 0);
    return new Geom2d_BSplineCurve(P, K, M, deg, per != 0);
  }
  default: {
    double u1 = r.f(), u2 = r.f();
    occ::handle<Geom2d_Curve> b = curve2(r);
    return new Geom2d_TrimmedCurve(b, u1, u2);
  }
  }
}

static occ::handle<Geom_Surface> surface(Rd &r) {
  int k = r.n();
  switch (k) {
  case 0: return new Geom_Plane(r.ax3());
  case 1: { gp_Ax3 a = r.ax3(); double R = r.f(); return new Geom_CylindricalSurface(a, R); }
  case 2: { gp_Ax3 a = r.ax3(); double ang = r.f(), R = r.f(); return new Geom_ConicalSurface(a, ang, R); }
  case 3: { gp_Ax3 a = r.ax3(); double R = r.f(); return new Geom_SphericalSurface(a, R); }
  case 4: { gp_Ax3 a = r.ax3(); double R = r.f(), q = r.f(); return new Geom_ToroidalSurface(a, R, q); }
  case 5: {
    int nu = r.n(), nv = r.n(), rat = r.n();
    NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
    for (int u = 1; u <= nu; ++u) for (int v = 1; v <= nv; ++v) P(u, v) = r.p3();
    if (!rat) return new Geom_BezierSurface(P);
    NCollection_Array2<double> W(1, nu, 1, nv);
    for (int u = 1; u <= nu; ++u) for (int v = 1; v <= nv; ++v) W(u, v) = r.f();
    return new Geom_BezierSurface(P, W);
  }
  case 6: {
    int ud = r.n(), vd = r.n(), up = r.n(), vp = r.n(), rat = r.n(), nu = r.n(), nv = r.n();
    NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
    for (int u = 1; u <= nu; ++u) for (int v = 1; v <= nv; ++v) P(u, v) = r.p3();
    NCollection_Array2<double> W(1, nu, 1, nv);
    if (rat) for (int u = 1; u <= nu; ++u) for (int v = 1; v <= nv; ++v) W(u, v) = r.f();
    int nuk = r.n();
    NCollection_Array1<double> UK(1, nuk);
    NCollection_Array1<int> UM(1, nuk);
    for (int j = 1; j <= nuk; ++j) UK(j) = r.f();
    for (int j = 1; j <= nuk; ++j) UM(j) = r.n();
    int nvk = r.n();
    NCollection_Array1<double> VK(1, nvk);
    NCollection_Array1<int> VM(1, nvk);
    for (int j = 1; j <= nvk; ++j) VK(j) = r.f();
    for (int j = 1; j <= nvk; ++j) VM(j) = r.n();
    if (rat) return new Geom_BSplineSurface(P, W, UK, VK, UM, VM, ud, vd, up != 0, vp != 0);
    return new Geom_BSplineSurface(P, UK, VK, UM, VM, ud, vd, up != 0, vp != 0);
  }
  case 7: {
    gp_Pnt p = r.p3(); gp_Dir d = r.d3();
    occ::handle<Geom_Curve> c = curve3(r);
    return new Geom_SurfaceOfRevolution(c, gp_Ax1(p, d));
  }
  case 8: {
    gp_Dir d = r.d3();
    occ::handle<Geom_Curve> c = curve3(r);
    return new Geom_SurfaceOfLinearExtrusion(c, d);
  }
  default: {
    double u1 = r.f(), u2 = r.f(), v1 = r.f(), v2 = r.f();
    occ::handle<Geom_Surface> b = surface(r);
    return new Geom_RectangularTrimmedSurface(b, u1, u2, v1, v2);
  }
  }
}

// ---------- writing results ----------

static void putB(V &o, const occ::handle<Geom_BSplineCurve> &c) {
  put(o, c->Degree()); put(o, c->IsPeriodic() ? 1 : 0); put(o, c->IsRational() ? 1 : 0);
  put(o, c->NbPoles());
  for (int i = 1; i <= c->NbPoles(); ++i) put(o, c->Pole(i));
  for (int i = 1; i <= c->NbPoles(); ++i) put(o, c->Weight(i));
  put(o, c->NbKnots());
  for (int i = 1; i <= c->NbKnots(); ++i) put(o, c->Knot(i));
  for (int i = 1; i <= c->NbKnots(); ++i) put(o, c->Multiplicity(i));
}
static void putB(V &o, const occ::handle<Geom2d_BSplineCurve> &c) {
  put(o, c->Degree()); put(o, c->IsPeriodic() ? 1 : 0); put(o, c->IsRational() ? 1 : 0);
  put(o, c->NbPoles());
  for (int i = 1; i <= c->NbPoles(); ++i) put(o, c->Pole(i));
  for (int i = 1; i <= c->NbPoles(); ++i) put(o, c->Weight(i));
  put(o, c->NbKnots());
  for (int i = 1; i <= c->NbKnots(); ++i) put(o, c->Knot(i));
  for (int i = 1; i <= c->NbKnots(); ++i) put(o, c->Multiplicity(i));
}
static void putS(V &o, const occ::handle<Geom_BSplineSurface> &s) {
  put(o, s->UDegree()); put(o, s->VDegree()); put(o, s->IsUPeriodic() ? 1 : 0); put(o, s->IsVPeriodic() ? 1 : 0);
  put(o, (s->IsURational() || s->IsVRational()) ? 1 : 0);
  put(o, s->NbUPoles()); put(o, s->NbVPoles());
  for (int u = 1; u <= s->NbUPoles(); ++u) for (int v = 1; v <= s->NbVPoles(); ++v) put(o, s->Pole(u, v));
  for (int u = 1; u <= s->NbUPoles(); ++u) for (int v = 1; v <= s->NbVPoles(); ++v) put(o, s->Weight(u, v));
  put(o, s->NbUKnots());
  for (int i = 1; i <= s->NbUKnots(); ++i) put(o, s->UKnot(i));
  for (int i = 1; i <= s->NbUKnots(); ++i) put(o, s->UMultiplicity(i));
  put(o, s->NbVKnots());
  for (int i = 1; i <= s->NbVKnots(); ++i) put(o, s->VKnot(i));
  for (int i = 1; i <= s->NbVKnots(); ++i) put(o, s->VMultiplicity(i));
}

// ---------- random geometry, written as encodings ----------

static void genKnots(oracle::Rng &r, V &e, int deg, bool per, int &np, double &kf, double &kl) {
  int nk;
  std::vector<int> m;
  if (per) {
    nk = deg + 2 + (int)(r.next() % 4);
    m.assign(nk, 1);
    for (int j = 1; j + 1 < nk; ++j) if (r.uniform(0, 1) < 0.2) m[j] = 1 + (int)(r.next() % deg);
    np = 0;
    for (int j = 0; j + 1 < nk; ++j) np += m[j];
  } else {
    nk = 2 + (int)(r.next() % 4);
    m.assign(nk, deg + 1);
    for (int j = 1; j + 1 < nk; ++j) m[j] = 1 + (int)(r.next() % deg);
    np = -deg - 1;
    for (int j = 0; j < nk; ++j) np += m[j];
  }
  V k(nk);
  k[0] = r.uniform(-3, 3);
  for (int j = 1; j < nk; ++j) k[j] = k[j - 1] + r.uniform(0.2, 1.5);
  kf = k[0];
  kl = k[nk - 1];
  put(e, nk);
  for (double x : k) put(e, x);
  for (int x : m) put(e, x);
}

// Random B-spline curve in `dim` dimensions; kf/kl its knot range.
static V genBSpline(oracle::Rng &r, int dim, bool allowPeriodic, double &kf, double &kl, bool allowRational = true) {
  int deg = 1 + (int)(r.next() % 5);
  bool per = allowPeriodic && r.uniform(0, 1) < 0.25;
  bool rat = allowRational && r.uniform(0, 1) < 0.4;
  V knots;
  int np;
  genKnots(r, knots, deg, per, np, kf, kl);
  V e = {6, (double)deg, per ? 1.0 : 0.0, rat ? 1.0 : 0.0, (double)np};
  for (int j = 0; j < np * dim; ++j) put(e, r.uniform(-10, 10));
  if (rat) for (int j = 0; j < np; ++j) put(e, r.uniform(0.5, 2));
  e.insert(e.end(), knots.begin(), knots.end());
  return e;
}
static V genBezier(oracle::Rng &r, int dim) {
  int np = 2 + (int)(r.next() % 7);
  bool rat = r.uniform(0, 1) < 0.4;
  V e = {5, (double)np, rat ? 1.0 : 0.0};
  for (int j = 0; j < np * dim; ++j) put(e, r.uniform(-10, 10));
  if (rat) for (int j = 0; j < np; ++j) put(e, r.uniform(0.5, 2));
  return e;
}
static void ax2v(oracle::Rng &r, V &e) {
  V a = rax3(r);
  e.insert(e.end(), a.begin(), a.begin() + 9);
}
static void ax22v(oracle::Rng &r, V &e) {
  double t = r.uniform(-M_PI, M_PI);
  put(e, r.uniform(-10, 10)); put(e, r.uniform(-10, 10)); put(e, std::cos(t)); put(e, std::sin(t));
  put(e, r.uniform(0, 1) < 0.3 ? 0.0 : 1.0);
}

// A random curve (trimmed or not); dim 2 or 3.
static V genCurve(oracle::Rng &r, int dim) {
  int kind = (int)(r.next() % 7);
  bool trim = r.uniform(0, 1) < 0.6 || kind == 0 || kind == 3 || kind == 4;
  V b;
  double a1 = 0, a2 = 1;
  switch (kind) {
  case 0:
    put(b, 0);
    for (int j = 0; j < dim; ++j) put(b, r.uniform(-10, 10));
    if (dim == 3) { gp_Dir d = rdir(r); put(b, d.X()); put(b, d.Y()); put(b, d.Z()); }
    else { double t = r.uniform(-M_PI, M_PI); put(b, std::cos(t)); put(b, std::sin(t)); }
    a1 = -20; a2 = 20;
    break;
  case 1: put(b, 1); dim == 3 ? ax2v(r, b) : ax22v(r, b); put(b, r.uniform(0.1, 20)); a1 = -7; a2 = 7; break;
  case 2: {
    put(b, 2); dim == 3 ? ax2v(r, b) : ax22v(r, b);
    double R = r.uniform(0.2, 20);
    put(b, R); put(b, r.uniform(0.01, 1) * R); a1 = -7; a2 = 7; break;
  }
  case 3: put(b, 3); dim == 3 ? ax2v(r, b) : ax22v(r, b); put(b, r.uniform(0.2, 20)); put(b, r.uniform(0.2, 20)); a1 = -3; a2 = 3; break;
  case 4: put(b, 4); dim == 3 ? ax2v(r, b) : ax22v(r, b); put(b, r.uniform(0.1, 10)); a1 = -10; a2 = 10; break;
  case 5: b = genBezier(r, dim); a1 = 0; a2 = 1; break;
  default: b = genBSpline(r, dim, true, a1, a2); break;
  }
  if (!trim) return b;
  double u1 = r.uniform(a1, a2), u2;
  if (kind == 1 || kind == 2) u2 = u1 + (r.uniform(0, 1) < 0.15 ? 2 * M_PI : r.uniform(0.05, 6.6));
  else if (r.uniform(0, 1) < 0.1) u2 = a2;
  else u2 = r.uniform(a1, a2);
  if (r.uniform(0, 1) < 0.05) u2 = u1;
  V e = {10, u1, u2};
  e.insert(e.end(), b.begin(), b.end());
  return e;
}

// A random B-spline surface (row-major poles).
static V genBSurface(oracle::Rng &r, bool allowPeriodic, double &uf, double &ul, double &vf, double &vl) {
  int ud = 1 + (int)(r.next() % 3), vd = 1 + (int)(r.next() % 3);
  bool up = allowPeriodic && r.uniform(0, 1) < 0.2, vp = allowPeriodic && r.uniform(0, 1) < 0.2;
  bool rat = r.uniform(0, 1) < 0.4;
  V uk, vk;
  int nu, nv;
  genKnots(r, uk, ud, up, nu, uf, ul);
  genKnots(r, vk, vd, vp, nv, vf, vl);
  V e = {6, (double)ud, (double)vd, up ? 1.0 : 0.0, vp ? 1.0 : 0.0, rat ? 1.0 : 0.0, (double)nu, (double)nv};
  for (int j = 0; j < nu * nv * 3; ++j) put(e, r.uniform(-10, 10));
  if (rat) for (int j = 0; j < nu * nv; ++j) put(e, r.uniform(0.5, 2));
  e.insert(e.end(), uk.begin(), uk.end());
  e.insert(e.end(), vk.begin(), vk.end());
  return e;
}

static V genSurface(oracle::Rng &r) {
  int kind = (int)(r.next() % 9);
  V b;
  double u1 = 0, u2 = 2 * M_PI, v1 = -5, v2 = 5;
  switch (kind) {
  case 0: put(b, 0); { V a = rax3(r); b.insert(b.end(), a.begin(), a.end()); } u1 = -10; u2 = 10; v1 = -10; v2 = 10; break;
  case 1: put(b, 1); { V a = rax3(r); b.insert(b.end(), a.begin(), a.end()); } put(b, r.uniform(0.1, 20)); break;
  case 2: put(b, 2); { V a = rax3(r); b.insert(b.end(), a.begin(), a.end()); } put(b, r.uniform(-1.4, 1.4)); put(b, r.uniform(0, 20)); break;
  case 3: put(b, 3); { V a = rax3(r); b.insert(b.end(), a.begin(), a.end()); } put(b, r.uniform(0.1, 20)); v1 = -M_PI / 2; v2 = M_PI / 2; break;
  case 4: {
    put(b, 4); V a = rax3(r); b.insert(b.end(), a.begin(), a.end());
    double R = r.uniform(1, 20);
    put(b, R); put(b, r.uniform(0.05, 0.95) * R); v1 = 0; v2 = 2 * M_PI; break;
  }
  case 5: {
    int nu = 2 + (int)(r.next() % 4), nv = 2 + (int)(r.next() % 4);
    bool rat = r.uniform(0, 1) < 0.4;
    b = {5, (double)nu, (double)nv, rat ? 1.0 : 0.0};
    for (int j = 0; j < nu * nv * 3; ++j) put(b, r.uniform(-10, 10));
    if (rat) for (int j = 0; j < nu * nv; ++j) put(b, r.uniform(0.5, 2));
    u1 = 0; u2 = 1; v1 = 0; v2 = 1;
    break;
  }
  case 6: b = genBSurface(r, true, u1, u2, v1, v2); break;
  case 7: {
    put(b, 7);
    for (int j = 0; j < 3; ++j) put(b, r.uniform(-5, 5));
    gp_Dir d = rdir(r); put(b, d.X()); put(b, d.Y()); put(b, d.Z());
    int m = (int)(r.next() % 3);
    V c;
    if (m == 0) { c = {0}; for (int j = 0; j < 3; ++j) put(c, r.uniform(-10, 10)); gp_Dir dd = rdir(r); put(c, dd.X()); put(c, dd.Y()); put(c, dd.Z()); v1 = -10; v2 = 10; }
    else if (m == 1) { c = {1}; ax2v(r, c); put(c, r.uniform(0.1, 10)); v1 = 0; v2 = 2 * M_PI; }
    else { c = genBSpline(r, 3, false, v1, v2); }
    b.insert(b.end(), c.begin(), c.end());
    break;
  }
  default: {
    put(b, 8);
    gp_Dir d = rdir(r); put(b, d.X()); put(b, d.Y()); put(b, d.Z());
    int m = (int)(r.next() % 3);
    V c;
    if (m == 0) { c = {1}; ax2v(r, c); put(c, r.uniform(0.1, 10)); u1 = 0; u2 = 2 * M_PI; }
    else if (m == 1) { c = genBezier(r, 3); u1 = 0; u2 = 1; }
    else { c = genBSpline(r, 3, false, u1, u2); }
    b.insert(b.end(), c.begin(), c.end());
    v1 = -10; v2 = 10;
    break;
  }
  }
  // Untrimmed: the closed or bounded kinds (sphere, torus, Bezier, B-spline, a revolution of a bounded curve).
  bool closedKind = kind == 3 || kind == 4 || kind == 5 || kind == 6 || (kind == 7 && b[7] != 0);
  if (closedKind && r.uniform(0, 1) < 0.3) return b;
  double a1, a2, c1, c2;
  auto pick = [&](double lo, double hi, double &x1, double &x2, bool angle) {
    double q = r.uniform(0, 1);
    if (angle && q < 0.3) { x1 = r.uniform(0, 1) < 0.5 ? 0 : r.uniform(-3, 3); x2 = x1 + 2 * M_PI; return; }
    if (q < 0.4) { x1 = lo; x2 = hi; return; }
    x1 = r.uniform(lo, hi); x2 = r.uniform(lo, hi);
    if (x2 < x1) std::swap(x1, x2);
    if (x2 - x1 < 1e-3) x2 = x1 + 0.5;
  };
  bool uang = kind == 1 || kind == 2 || kind == 3 || kind == 4 || kind == 7;
  bool vang = kind == 4 || (kind == 7 && b[7] == 1);
  pick(u1, u2, a1, a2, uang);
  if (kind == 3) { pick(-M_PI / 2, M_PI / 2, c1, c2, false); }
  else pick(v1, v2, c1, c2, vang);
  V e = {10, a1, a2, c1, c2};
  e.insert(e.end(), b.begin(), b.end());
  return e;
}

// Pole k (0-based) of an encoded B-spline / Bezier curve (dim 2 or 3), used to chain composite curves.
static size_t polesAt(const V &c) { return c[0] == 6 ? 5 : 3; }

