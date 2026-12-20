// Shared helpers for the Geom2d oracles (owned by occt-geom, geom2d part): 2D put overloads, generators, and a
// curve description that the Rust tests rebuild with the same constructor calls.
//
// Layouts: Ax2d = loc, dir; Ax22d = loc, xdir, ydir; Trsf2d = scale, form, matrix (2x2 row by row), loc.
// Curve description (input): kind, then
//   0 Line: ax2d | 1 Circle: ax22d, r | 2 Ellipse: ax22d, maj, min | 3 Hyperbola: ax22d, maj, min
//   4 Parabola: ax22d, focal
//   5 Bezier: n, poles (2n), rational, [weights (n)]
//   6 BSpline: np, poles (2np), rational, [weights (np)], nk, knots (nk), mults (nk), degree, periodic
//   7 Trimmed: u1, u2, sense, adjust, basis description (built with Geom2d_TrimmedCurve(basis, u1, u2, sense, adjust))
//   8 Offset: offset, basis description (Geom2d_OffsetCurve(basis, offset))
#pragma once
#include <gp_Ax22d.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Mat2d.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf2d.hxx>
#include <gp_Vec2d.hxx>
#include <gp_XY.hxx>
#include <vector>
namespace gpo {
using V = std::vector<double>;
void put(V &v, const gp_XY &p);
void put(V &v, const gp_Pnt2d &p);
void put(V &v, const gp_Vec2d &p);
void put(V &v, const gp_Dir2d &p);
void put(V &v, const gp_Mat2d &m);
void put(V &v, const gp_Ax2d &a);
void put(V &v, const gp_Ax22d &a);
void put(V &v, const gp_Trsf2d &t);
}  // namespace gpo
#include "gp_common.hxx"
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <NCollection_Array1.hxx>

namespace gpo {
inline void put(V &v, const gp_XY &p) { v.push_back(p.X()); v.push_back(p.Y()); }
inline void put(V &v, const gp_Pnt2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Vec2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Dir2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Mat2d &m) { for (int i = 1; i <= 2; ++i) for (int j = 1; j <= 2; ++j) v.push_back(m(i, j)); }
inline void put(V &v, const gp_Ax2d &a) { put(v, a.Location()); put(v, a.Direction()); }
inline void put(V &v, const gp_Ax22d &a) { put(v, a.Location()); put(v, a.XDirection()); put(v, a.YDirection()); }
inline void put(V &v, const gp_Trsf2d &t) { v.push_back(t.ScaleFactor()); v.push_back((double)t.Form()); put(v, t.HVectorialPart()); put(v, t.TranslationPart()); }

inline V cat(V a, const V &b) { a.insert(a.end(), b.begin(), b.end()); return a; }

inline gp_XY xy(Rng &r) { return gp_XY(coord(r), coord(r)); }
inline gp_Pnt2d pnt2d(Rng &r) { return gp_Pnt2d(xy(r)); }
inline gp_Vec2d vec2d(Rng &r) { return gp_Vec2d(xy(r)); }
inline gp_Dir2d dir2d(Rng &r) {
  switch (r.next() % 10) {
    case 0: { static const gp_Dir2d s[4] = {gp_Dir2d(1, 0), gp_Dir2d(0, 1), gp_Dir2d(-1, 0), gp_Dir2d(0, -1)}; return s[r.next() % 4]; }
    case 1: return gp_Dir2d(r.uniform(-1, 1), r.uniform(-1e-9, 1e-9));
    default:
      for (;;) {
        double x = r.uniform(-1, 1), y = r.uniform(-1, 1);
        if (x * x + y * y > 1e-3) return gp_Dir2d(x, y);
      }
  }
}
inline gp_Ax2d ax2d(Rng &r) { return gp_Ax2d(pnt2d(r), dir2d(r)); }
inline gp_Ax22d ax22d(Rng &r) { gp_Dir2d x = dir2d(r); return gp_Ax22d(pnt2d(r), x, r.next() % 3 != 0); }
inline double scale_factor(Rng &r) { return r.next() % 3 == 0 ? -r.uniform(0.1, 10) : r.uniform(0.1, 10); }
inline gp_Trsf2d trsf2d(Rng &r) {
  gp_Trsf2d t;
  switch (r.next() % 10) {
    case 0: break;
    case 1: t.SetRotation(pnt2d(r), angle(r)); break;
    case 2: t.SetTranslation(vec2d(r)); break;
    case 3: t.SetMirror(pnt2d(r)); break;
    case 4: t.SetMirror(ax2d(r)); break;
    case 5: t.SetScale(pnt2d(r), scale_factor(r)); break;
    case 6: t.SetTransformation(ax2d(r), ax2d(r)); break;
    case 7: { t.SetRotation(pnt2d(r), angle(r)); gp_Trsf2d s; s.SetScale(pnt2d(r), r.uniform(0.2, 5)); t.Multiply(s); break; }
    case 8: t.SetRotation(gp_Pnt2d(0, 0), angle(r)); break;
    default: t.SetTransformation(ax2d(r)); break;
  }
  return t;
}
inline double rad(Rng &r) {
  switch (r.next() % 6) {
    case 0: return r.uniform(1e-6, 1e-3);
    case 1: return r.uniform(1e3, 1e5);
    default: return r.uniform(0.1, 200);
  }
}
/// A parameter on a curve of the given bounds (infinite bounds: a finite range).
inline double param_in(Rng &r, double f, double l) {
  if (f < -1e50) f = -50;
  if (l > 1e50) l = 50;
  static const double sc[] = {0.46800651464815513, 0.52421466832561148, 1.8234198388525265, -2.9645729165234949,
                              1.7902839659624927, 1.0868350907699966, -5.5026343935898616, -3.2377979954365417};
  switch (r.next() % 10) {
    case 0: return f;
    case 1: return l;
    case 2: return sc[r.next() % 8];
    case 3: return f - r.uniform(0, l - f);  // outside (periodic wrap / extrapolation)
    case 4: return l + r.uniform(0, l - f);
    case 5: return 0.5 * (f + l);
    default: return r.uniform(f, l);
  }
}

// ---------------------------------------------------------------------------------------------------- curves
inline occ::handle<Geom2d_Curve> elementary(Rng &r, V &a) {
  switch (r.next() % 5) {
    case 0: { gp_Ax2d x = ax2d(r); put(a, 0.0, x); return new Geom2d_Line(x); }
    case 1: { gp_Ax22d x = ax22d(r); double R = r.next() % 8 == 0 ? 0.0 : rad(r); put(a, 1.0, x, R); return new Geom2d_Circle(x, R); }
    case 2: { gp_Ax22d x = ax22d(r); double M = rad(r), m = r.next() % 6 == 0 ? M : M * r.uniform(0, 1); put(a, 2.0, x, M, m); return new Geom2d_Ellipse(x, M, m); }
    case 3: { gp_Ax22d x = ax22d(r); double M = rad(r), m = rad(r); put(a, 3.0, x, M, m); return new Geom2d_Hyperbola(x, M, m); }
    default: { gp_Ax22d x = ax22d(r); double F = r.next() % 8 == 0 ? 0.0 : rad(r); put(a, 4.0, x, F); return new Geom2d_Parabola(x, F); }
  }
}

/// Knots/mults/poles for a valid B-spline (periodic or not).
struct BSplDesc {
  std::vector<gp_Pnt2d> poles;
  std::vector<double> weights, knots;
  std::vector<int> mults;
  int degree;
  bool periodic, rational;
};
inline BSplDesc bspl_desc(Rng &r, int maxdeg = 6) {
  BSplDesc d;
  d.degree = 1 + (int)(r.next() % maxdeg);
  d.periodic = r.next() % 3 == 0;
  d.rational = r.next() % 2 == 0;
  int nk = 2 + (int)(r.next() % 5);
  double k0 = r.next() % 3 == 0 ? 0.0 : r.uniform(-10, 10);
  double k = k0;
  for (int i = 0; i < nk; ++i) {
    d.knots.push_back(k);
    k += r.next() % 4 == 0 ? 1.0 : r.uniform(0.05, 3);
  }
  if (r.next() % 4 == 0) { d.knots.clear(); for (int i = 0; i < nk; ++i) d.knots.push_back(i); }
  for (int i = 0; i < nk; ++i) {
    int m = 1 + (int)(r.next() % d.degree);
    if (r.next() % 3 == 0) m = 1;
    d.mults.push_back(m);
  }
  int np = 0;
  if (d.periodic) {
    d.mults[nk - 1] = d.mults[0];
    for (int i = 0; i < nk - 1; ++i) np += d.mults[i];
    // Fewer poles than Degree + 1 makes KnotSequence read outside the knots (undefined behaviour in OCCT):
    // such curves become non-periodic.
    if (np < d.degree + 1) d.periodic = false;
  }
  if (!d.periodic) {
    d.mults[0] = d.mults[nk - 1] = d.degree + 1;
    np = 0;
    for (int m : d.mults) np += m;
    np -= d.degree + 1;
  }
  for (int i = 0; i < np; ++i) d.poles.push_back(r.next() % 6 == 0 ? gp_Pnt2d(r.uniform(-1, 1), r.uniform(-1, 1)) : pnt2d(r));
  for (int i = 0; i < np; ++i) d.weights.push_back(r.next() % 5 == 0 ? 1.0 : r.uniform(0.3, 3));
  return d;
}
template <class T> NCollection_Array1<T> arr1(const std::vector<T> &v) {
  NCollection_Array1<T> a(1, (int)v.size());
  for (int i = 0; i < (int)v.size(); ++i) a(i + 1) = v[i];
  return a;
}
inline void put_bspl(V &a, const BSplDesc &d) {
  put(a, 6.0, (double)d.poles.size());
  for (auto &p : d.poles) put(a, p);
  put(a, d.rational ? 1.0 : 0.0);
  if (d.rational) for (double w : d.weights) put(a, w);
  put(a, (double)d.knots.size());
  for (double k : d.knots) put(a, k);
  for (int m : d.mults) put(a, (double)m);
  put(a, (double)d.degree, d.periodic ? 1.0 : 0.0);
}
inline occ::handle<Geom2d_BSplineCurve> make_bspl(const BSplDesc &d) {
  if (d.rational)
    return new Geom2d_BSplineCurve(arr1(d.poles), arr1(d.weights), arr1(d.knots), arr1(d.mults), d.degree, d.periodic);
  return new Geom2d_BSplineCurve(arr1(d.poles), arr1(d.knots), arr1(d.mults), d.degree, d.periodic);
}
inline occ::handle<Geom2d_Curve> bezier(Rng &r, V &a) {
  int n = 2 + (int)(r.next() % 8);
  bool rat = r.next() % 2 == 0;
  std::vector<gp_Pnt2d> p;
  std::vector<double> w;
  for (int i = 0; i < n; ++i) p.push_back(pnt2d(r));
  for (int i = 0; i < n; ++i) w.push_back(r.uniform(0.3, 3));
  put(a, 5.0, (double)n);
  for (auto &q : p) put(a, q);
  put(a, rat ? 1.0 : 0.0);
  if (rat) { for (double x : w) put(a, x); return new Geom2d_BezierCurve(arr1(p), arr1(w)); }
  return new Geom2d_BezierCurve(arr1(p));
}
inline occ::handle<Geom2d_Curve> bspline(Rng &r, V &a) {
  BSplDesc d = bspl_desc(r);
  put_bspl(a, d);
  return make_bspl(d);
}
/// A trimmed curve over `basis` (whose description is `b`); u1/u2 inside or around the basis bounds.
inline occ::handle<Geom2d_Curve> trimmed(Rng &r, const occ::handle<Geom2d_Curve> &basis, const V &b, V &a) {
  double f = basis->FirstParameter(), l = basis->LastParameter();
  double u1 = param_in(r, f, l), u2 = param_in(r, f, l);
  if (r.next() % 8 == 0) u2 = u1;
  bool sense = r.next() % 3 != 0, adj = r.next() % 3 != 0;
  put(a, 7.0, u1, u2, sense ? 1.0 : 0.0, adj ? 1.0 : 0.0);
  a = cat(a, b);
  return new Geom2d_TrimmedCurve(basis, u1, u2, sense, adj);
}
}  // namespace gpo

namespace gpo {
/// Which kinds `curve2d` may produce.
enum Kinds { ELEM = 1, BEZ = 2, BSPL = 4, TRIM = 8, OFFS = 16 };

/// A random curve of the allowed kinds, its description appended to `a`. Construction failures (which are part of
/// the test) give a null handle; the caller records them as OCCT exceptions.
inline occ::handle<Geom2d_Curve> curve2d(Rng &r, V &a, int kinds, int depth = 0) {
  std::vector<int> ks;
  if (kinds & ELEM) ks.push_back(0);
  if (kinds & BEZ) ks.push_back(1);
  if (kinds & BSPL) ks.push_back(2);
  if ((kinds & TRIM) && depth < 2) ks.push_back(3);
  if ((kinds & OFFS) && depth < 2) ks.push_back(4);
  int k = ks[r.next() % ks.size()];
  try {
    switch (k) {
      case 0: return elementary(r, a);
      case 1: return bezier(r, a);
      case 2: return bspline(r, a);
      case 3: {
        V b;
        occ::handle<Geom2d_Curve> basis = curve2d(r, b, kinds & ~OFFS, depth + 1);
        if (basis.IsNull()) { put(a, 7.0, 0.0, 1.0, 1.0, 1.0); a = cat(a, b); return nullptr; }
        return trimmed(r, basis, b, a);
      }
      default: {
        V b;
        occ::handle<Geom2d_Curve> basis = curve2d(r, b, kinds, depth + 1);
        double off = r.next() % 6 == 0 ? 0.0 : (r.next() % 2 ? r.uniform(-5, 5) : coord(r));
        put(a, 8.0, off);
        a = cat(a, b);
        if (basis.IsNull()) return nullptr;
        return new Geom2d_OffsetCurve(basis, off);
      }
    }
  } catch (const Standard_Failure &) {
    return nullptr;
  }
}
}  // namespace gpo
