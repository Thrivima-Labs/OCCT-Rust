// Shared helpers for the occt-intana oracles (owned by the occt-intana port).
//
// Layouts (all flattened to doubles, the Rust tests in crates/occt-intana/tests rebuild them with the same parts):
//   Ax3   [loc(3), dir(3), xdir(3), ydir(3)]                  Ax2 likewise
//   Pln   [Ax3]            Cyl [Ax3, r]       Cone [Ax3, semi-angle, ref radius]
//   Sph   [Ax3, r]         Tor [Ax3, R, r]    Lin  [loc(3), dir(3)]
//   Circ  [Ax2, r]         Elips/Hypr [Ax2, R, r]             Parab [Ax2, focal]
//   QuadQuadGeo result: done, nbint, typeres, pt1..pt4, dir1..dir4, param1..param4, param1bis, param2bis,
//     commongen, pchar; then for each accessor (Point, Line, Circle, Ellipse, Parabola, Hyperbola) and each
//     n in 1..max(nbint,0)+1: -1 if it threw, else 1 and the flattened result.
#pragma once
#include "gp_common.hxx"
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <Precision.hxx>
#include <cmath>

namespace ia {
using gpo::put;
using gpo::V;
using oracle::Rng;

inline void putS(V &v, const gp_Pln &p) { put(v, p.Position()); }
inline void putS(V &v, const gp_Cylinder &c) { put(v, c.Position()); put(v, c.Radius()); }
inline void putS(V &v, const gp_Cone &c) { put(v, c.Position()); put(v, c.SemiAngle()); put(v, c.RefRadius()); }
inline void putS(V &v, const gp_Sphere &s) { put(v, s.Position()); put(v, s.Radius()); }
inline void putS(V &v, const gp_Torus &t) { put(v, t.Position()); put(v, t.MajorRadius()); put(v, t.MinorRadius()); }
inline void putS(V &v, const gp_Lin &l) { put(v, l.Location()); put(v, l.Direction()); }
inline void putS(V &v, const gp_Circ &c) { put(v, c.Position()); put(v, c.Radius()); }
inline void putS(V &v, const gp_Elips &e) { put(v, e.Position()); put(v, e.MajorRadius()); put(v, e.MinorRadius()); }
inline void putS(V &v, const gp_Hypr &h) { put(v, h.Position()); put(v, h.MajorRadius()); put(v, h.MinorRadius()); }
inline void putS(V &v, const gp_Parab &p) { put(v, p.Position()); put(v, p.Focal()); }

/// Runs f; on an OCCT exception pushes -1, else 1 and what f pushed.
template <class F> void guarded(V &v, F f) {
  V tmp;
  try {
    f(tmp);
  } catch (const Standard_Failure &) {
    v.push_back(-1);
    return;
  }
  v.push_back(1);
  v.insert(v.end(), tmp.begin(), tmp.end());
}

/// Exposes the protected state.
struct QQG : IntAna_QuadQuadGeo {
  void dump(V &v) const {
    put(v, done ? 1.0 : 0.0);
    put(v, (double)nbint);
    put(v, (double)typeres);
    put(v, pt1, pt2, pt3, pt4);
    put(v, dir1, dir2, dir3, dir4);
    put(v, param1, param2, param3, param4);
    put(v, param1bis, param2bis);
    put(v, myCommonGen ? 1.0 : 0.0);
    put(v, myPChar);
    int nmax = (nbint > 0 ? nbint : 0) + 1;
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { put(o, Point(n)); });
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { putS(o, Line(n)); });
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { putS(o, Circle(n)); });
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { putS(o, Ellipse(n)); });
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { putS(o, Parabola(n)); });
    for (int n = 1; n <= nmax; ++n) guarded(v, [&](V &o) { putS(o, Hyperbola(n)); });
  }
};

// ---------------------------------------------------------------------------------------------------------------
// Generators, weighted toward exact special positions.
// ---------------------------------------------------------------------------------------------------------------

inline double pick(Rng &r, std::initializer_list<double> l) { return *(l.begin() + r.next() % l.size()); }

/// A moderate coordinate: mostly in [-10, 10], sometimes exactly 0 or an integer, sometimes large.
inline double crd(Rng &r) {
  switch (r.next() % 10) {
    case 0: return 0.0;
    case 1: return (double)((int)(r.next() % 21) - 10);
    case 2: return r.uniform(-1e4, 1e4);
    default: return r.uniform(-10, 10);
  }
}
inline gp_Pnt pnt(Rng &r) { return gp_Pnt(crd(r), crd(r), crd(r)); }
/// A direction: axis-aligned, or nearly so, or random.
inline gp_Dir dir(Rng &r) {
  switch (r.next() % 6) {
    case 0: case 1: {
      static const gp_Dir s[6] = {gp_Dir(1, 0, 0), gp_Dir(0, 1, 0), gp_Dir(0, 0, 1), gp_Dir(-1, 0, 0), gp_Dir(0, -1, 0), gp_Dir(0, 0, -1)};
      return s[r.next() % 6];
    }
    case 2: { gp_Dir d(r.uniform(-1, 1), r.uniform(-1, 1), 0.0); return d; }
    default:
      for (;;) {
        double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
        if (x * x + y * y + z * z > 1e-2) return gp_Dir(x, y, z);
      }
  }
}
/// A frame with main direction n.
inline gp_Ax3 frame(Rng &r, const gp_Pnt &p, const gp_Dir &n) {
  for (;;) {
    gp_Dir x = dir(r);
    if (!n.IsParallel(x, 1e-2)) {
      gp_Ax3 a(p, n, x);
      if (r.next() % 4 == 0) a.YReverse();
      return a;
    }
  }
}
inline gp_Ax3 frame(Rng &r) { return frame(r, pnt(r), dir(r)); }
/// A direction at angle `ang` from n (rotated about a direction normal to n).
inline gp_Dir tilt(Rng &r, const gp_Dir &n, double ang) {
  gp_Ax3 f = frame(r, gp_Pnt(0, 0, 0), n);
  double phi = r.uniform(0, 2 * M_PI);
  gp_Dir axis(std::cos(phi) * f.XDirection().XYZ() + std::sin(phi) * f.YDirection().XYZ());
  return n.Rotated(gp_Ax1(gp_Pnt(0, 0, 0), axis), ang);
}
/// A point at distance d from p in a direction normal to n.
inline gp_Pnt offsetNormal(Rng &r, const gp_Pnt &p, const gp_Dir &n, double d) {
  gp_Ax3 f = frame(r, p, n);
  return gp_Pnt(p.XYZ() + d * f.XDirection().XYZ());
}
/// Small angles around the tolerances: exact 0, Angular() and neighbours, 1e-6, 2e-6, ...
inline double smallAng(Rng &r) {
  double a = Precision::Angular();
  return pick(r, {0.0, a * 0.5, a, a * 1.0000001, a * 2, 1e-10, 1e-8, 1e-6, 1.9e-6, 2.1e-6, 1e-4, 1e-3, 0.01});
}
/// A radius: mostly moderate, sometimes tiny or large.
inline double rad(Rng &r) {
  switch (r.next() % 8) {
    case 0: return pick(r, {1.0, 2.0, 0.5, 10.0});
    case 1: return r.uniform(1e-6, 1e-3);
    case 2: return r.uniform(100, 1e4);
    default: return r.uniform(0.1, 20);
  }
}
/// A cone semi-angle in (0, PI/2), sometimes negative, sometimes near the ends.
inline double coneAng(Rng &r) {
  double a;
  switch (r.next() % 7) {
    case 0: a = pick(r, {M_PI / 4, M_PI / 6, M_PI / 3, 0.1, 1.5}); break;
    // Angles where glibc's sincos and its separate sin/cos differ by 1 ulp (gp_common.hxx): tell apart the
    // places OCCT's binary calls sincos.
    case 6: a = pick(r, {0.46800651464815513, 0.52421466832561148, 1.0868350907699966, 2 * 0.46800651464815513, 2 * 0.52421466832561148}); break;
    case 1: a = pick(r, {1e-6, 1e-3, M_PI / 2 - 1e-3, M_PI / 2 - 1e-6}); break;
    default: a = r.uniform(0.01, 1.55);
  }
  return r.next() % 5 == 0 ? -a : a;
}
/// A tolerance: Confusion() mostly, sometimes others.
inline double tol(Rng &r) { return pick(r, {Precision::Confusion(), Precision::Confusion(), 1e-9, 1e-4, 0.0, 1e-2}); }
inline double tolang(Rng &r) { return pick(r, {Precision::Angular(), Precision::Angular(), 1e-9, 1e-4, 1e-2}); }
}  // namespace ia
