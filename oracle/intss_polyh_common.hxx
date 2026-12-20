// Shared by the IntPolyh oracle (oracle/intss_polyh.cpp) and its ASan build: pairs of faces whose surfaces
// intersect in the ways IntPolyh finds hard (several branches, closed loops, near tangency and tangency,
// coincidence, periodic surfaces, quadric/B-spline mixes, no intersection), written as .brep text and read back.
#pragma once
#include "badapt_common.hxx"
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_BSplineCurve.hxx>

namespace ph {
using oracle::Rng;

inline TopoDS_Face mkFace(const occ::handle<Geom_Surface> &s, double u1, double u2, double v1, double v2) {
  BRepBuilderAPI_MakeFace mf(s, u1, u2, v1, v2, 1e-7);
  return mf.IsDone() ? mf.Face() : TopoDS_Face();
}
inline TopoDS_Face mkFace(const occ::handle<Geom_Surface> &s) {
  double u1, u2, v1, v2;
  s->Bounds(u1, u2, v1, v2);
  return mkFace(s, u1, u2, v1, v2);
}

/// A clamped B-spline sheet over [0, L] x [0, L] (z = height field, amplitude `amp`, wavy when `waves`),
/// placed by `t`.
inline occ::handle<Geom_BSplineSurface> sheet(Rng &r, double L, double amp, bool waves, const gp_Trsf &t, bool rational = false) {
  int deg = 2 + (int)(r.next() % 2);
  int n = deg + 1 + (int)(r.next() % 5);
  int nk = n - deg + 1;
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  for (int i = 1; i <= nk; ++i) { k(i) = (i - 1) * L / (nk - 1); m(i) = 1; }
  m(1) = m(nk) = deg + 1;
  NCollection_Array2<gp_Pnt> p(1, n, 1, n);
  NCollection_Array2<double> w(1, n, 1, n);
  for (int i = 1; i <= n; ++i)
    for (int j = 1; j <= n; ++j) {
      double x = (i - 1) * L / (n - 1), y = (j - 1) * L / (n - 1);
      double z = waves ? amp * ((i + j) % 2 ? 1 : -1) * r.uniform(0.5, 1) : r.uniform(-amp, amp);
      p(i, j) = gp_Pnt(x, y, z).Transformed(t);
      w(i, j) = r.uniform(0.6, 1.6);
    }
  if (rational) return new Geom_BSplineSurface(p, w, k, k, m, m, deg, deg);
  return new Geom_BSplineSurface(p, k, k, m, m, deg, deg);
}

inline occ::handle<Geom_BezierSurface> bezier(Rng &r, double L, double amp, const gp_Trsf &t) {
  int nu = 3 + (int)(r.next() % 3), nv = 3 + (int)(r.next() % 3);
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j)
      p(i, j) = gp_Pnt((i - 1) * L / (nu - 1), (j - 1) * L / (nv - 1), r.uniform(-amp, amp)).Transformed(t);
  return new Geom_BezierSurface(p);
}

inline gp_Trsf rot(const gp_Ax1 &a, double ang) { gp_Trsf t; t.SetRotation(a, ang); return t; }
inline gp_Trsf tr(double x, double y, double z) { gp_Trsf t; t.SetTranslation(gp_Vec(x, y, z)); return t; }

/// Families of pairs.
///  0 sheet x vertical wavy sheet (several branches)    1 sheet x plane (closed loops on bumps)
///  2 sphere x plane (closed loop)                     3 cylinder x sheet
///  4 torus x plane through its centre (two circles)    5 sheet x plane nearly tangent to its top
///  6 sphere x tangent plane                           7 coincident sheets (and slightly shifted)
///  8 no intersection                                  9 Bezier x Bezier
/// 10 cylinder x cylinder (perpendicular, periodic)    11 cone x plane
/// 12 extrusion of a B-spline curve x sheet            13 revolution of a B-spline curve x plane
/// 14 rational sheet x sheet (tilted)                  15 sphere x sphere (circle)
/// 16 plane x plane through grid nodes (vertex start points: tangent zones)
/// 17 sheet x plane just outside its domain (found only on the enlarged zone)
/// 18 coincident or crossing planes on node-aligned grids
inline bool pair(Rng &r, int fam, TopoDS_Face &F1, TopoDS_Face &F2) {
  const double L = 10;
  gp_Trsf id;
  switch (fam) {
    case 0: {
      F1 = mkFace(sheet(r, L, r.uniform(0.5, 3), r.next() % 2, id));
      gp_Trsf t = tr(0, r.uniform(2, 8), -L / 2) * rot(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), M_PI / 2);
      F2 = mkFace(sheet(r, L, r.uniform(0.5, 3), true, t));
      break;
    }
    case 1: {
      F1 = mkFace(sheet(r, L, r.uniform(1, 4), true, id));
      double h = r.uniform(-1, 1);
      F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, h), gp_Dir(r.uniform(-0.1, 0.1), r.uniform(-0.1, 0.1), 1)), -2, 12, -2, 12);
      break;
    }
    case 2: {
      double R = r.uniform(2, 6);
      F1 = mkFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R));
      double h = r.uniform(-0.8, 0.8) * R;
      gp_Dir n(r.uniform(-0.5, 0.5), r.uniform(-0.5, 0.5), 1);
      F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, h), n), -2 * R, 2 * R, -2 * R, 2 * R);
      break;
    }
    case 3: {
      double R = r.uniform(1, 4);
      gp_Ax3 a(gp_Pnt(5, 5, -5), gp_Dir(r.uniform(-0.3, 0.3), r.uniform(-0.3, 0.3), 1));
      F1 = mkFace(new Geom_CylindricalSurface(a, R), 0, 2 * M_PI, 0, 10);
      F2 = mkFace(sheet(r, L, r.uniform(0.5, 2), r.next() % 2, id));
      break;
    }
    case 4: {
      double R = r.uniform(3, 6), rr = r.uniform(0.5, 2);
      F1 = mkFace(new Geom_ToroidalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R, rr));
      gp_Dir n(1, r.uniform(-0.05, 0.05), r.uniform(-0.05, 0.05));
      F2 = mkFace(new Geom_Plane(gp_Pnt(r.uniform(-0.5, 0.5), 0, 0), n), -10, 10, -10, 10);
      break;
    }
    case 5: {
      // A single bump; the plane sits just below (or at) its top.
      NCollection_Array2<gp_Pnt> p(1, 4, 1, 4);
      double hgt = r.uniform(1, 3);
      for (int i = 1; i <= 4; ++i)
        for (int j = 1; j <= 4; ++j)
          p(i, j) = gp_Pnt((i - 1) * L / 3, (j - 1) * L / 3, (i == 2 || i == 3) && (j == 2 || j == 3) ? hgt : 0);
      occ::handle<Geom_BezierSurface> s = new Geom_BezierSurface(p);
      F1 = mkFace(s);
      gp_Pnt top = s->Value(0.5, 0.5);
      double d = std::pow(10.0, -r.uniform(1, 6)) * (r.next() % 4 == 0 ? -1 : 1);
      F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, top.Z() - d), gp_Dir(0, 0, 1)), -1, 11, -1, 11);
      break;
    }
    case 6: {
      double R = r.uniform(2, 6);
      F1 = mkFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R));
      gp_Dir n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      gp_Pnt c(n.XYZ() * R);
      F2 = mkFace(new Geom_Plane(c, n), -R, R, -R, R);
      break;
    }
    case 7: {
      occ::handle<Geom_BSplineSurface> s = sheet(r, L, r.uniform(0.2, 2), r.next() % 2, id);
      F1 = mkFace(s);
      int k = (int)(r.next() % 3);
      if (k == 0) F2 = mkFace(s);
      else if (k == 1) {
        occ::handle<Geom_BSplineSurface> s2 = occ::down_cast<Geom_BSplineSurface>(s->Copy());
        s2->Translate(gp_Vec(0, 0, r.uniform(-1e-3, 1e-3)));
        F2 = mkFace(s2);
      } else {
        double u1, u2, v1, v2;
        s->Bounds(u1, u2, v1, v2);
        F2 = mkFace(s, u1 + r.uniform(0, 3), u2 - r.uniform(0, 3), v1 + r.uniform(0, 3), v2 - r.uniform(0, 3));
      }
      break;
    }
    case 8: {
      F1 = mkFace(sheet(r, L, r.uniform(0.5, 2), r.next() % 2, id));
      if (r.next() % 2)
        F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, r.uniform(3, 30)), gp_Dir(0, 0, 1)), 0, 10, 0, 10);
      else
        F2 = mkFace(sheet(r, L, 1, false, tr(r.uniform(11, 30), 0, 0)));
      break;
    }
    case 9: {
      F1 = mkFace(bezier(r, L, r.uniform(1, 4), id));
      gp_Trsf t = tr(r.uniform(-2, 2), r.uniform(-2, 2), 0) * rot(gp_Ax1(gp_Pnt(5, 5, 0), gp_Dir(0, 0, 1)), r.uniform(0, M_PI));
      F2 = mkFace(bezier(r, L, r.uniform(1, 4), t));
      break;
    }
    case 10: {
      double R1 = r.uniform(1, 3), R2 = r.uniform(1, 3);
      F1 = mkFace(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, -6), gp_Dir(0, 0, 1)), R1), 0, 2 * M_PI, 0, 12);
      gp_Dir d(1, r.uniform(-0.3, 0.3), r.uniform(-0.3, 0.3));
      F2 = mkFace(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(-6, r.uniform(-1, 1), 0), d), R2), 0, 2 * M_PI, 0, 12);
      break;
    }
    case 11: {
      double ang = r.uniform(0.2, 1.0);
      F1 = mkFace(new Geom_ConicalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), ang, r.uniform(0.5, 2)), 0, 2 * M_PI, -2, 8);
      gp_Dir n(r.uniform(-0.6, 0.6), r.uniform(-0.6, 0.6), 1);
      F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, r.uniform(0, 4)), n), -15, 15, -15, 15);
      break;
    }
    case 12: {
      int np = 5;
      NCollection_Array1<gp_Pnt> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt((i - 1) * 2.5, r.uniform(2, 8), r.uniform(-1, 1));
      NCollection_Array1<double> k(1, 3); NCollection_Array1<int> m(1, 3);
      k(1) = 0; k(2) = 1; k(3) = 2; m(1) = m(3) = 4; m(2) = 1;
      occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(p, k, m, 3);
      occ::handle<Geom_SurfaceOfLinearExtrusion> s = new Geom_SurfaceOfLinearExtrusion(c, gp_Dir(r.uniform(-0.2, 0.2), r.uniform(-0.2, 0.2), 1));
      F1 = mkFace(s, 0, 2, -6, 6);
      F2 = mkFace(sheet(r, L, r.uniform(0.5, 2), r.next() % 2, id));
      break;
    }
    case 13: {
      int np = 5;
      NCollection_Array1<gp_Pnt> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt(r.uniform(1, 5), 0, (i - 1) * 2.0);
      NCollection_Array1<double> k(1, 3); NCollection_Array1<int> m(1, 3);
      k(1) = 0; k(2) = 1; k(3) = 2; m(1) = m(3) = 4; m(2) = 1;
      occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(p, k, m, 3);
      occ::handle<Geom_SurfaceOfRevolution> s = new Geom_SurfaceOfRevolution(c, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)));
      F1 = mkFace(s, 0, r.next() % 2 ? 2 * M_PI : r.uniform(1, 5), 0, 2);
      gp_Dir n(r.uniform(-0.4, 0.4), r.uniform(-0.4, 0.4), 1);
      F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, r.uniform(1, 7)), n), -10, 10, -10, 10);
      break;
    }
    case 14: {
      F1 = mkFace(sheet(r, L, r.uniform(0.5, 2), false, id, true));
      gp_Trsf t = rot(gp_Ax1(gp_Pnt(5, 5, 0), gp_Dir(1, 0, 0)), r.uniform(0.2, 1.2));
      F2 = mkFace(sheet(r, L, r.uniform(0.5, 2), false, t, r.next() % 2));
      break;
    }
    case 16: {
      F1 = mkFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0, 10, 0, 10);
      double x = (double)(r.next() % 11);
      gp_Dir n = r.next() % 2 ? gp_Dir(1, 0, 0) : gp_Dir(1, 1, 0);
      F2 = mkFace(new Geom_Plane(gp_Ax3(gp_Pnt(x, 0, 0), n)), -10, 10, -5, 5);
      break;
    }
    case 17: {
      F1 = mkFace(sheet(r, L, r.uniform(0.5, 2), false, id));
      double x = r.next() % 2 ? L + r.uniform(0.01, 0.09) : -r.uniform(0.01, 0.09);
      F2 = mkFace(new Geom_Plane(gp_Ax3(gp_Pnt(x, 0, 0), gp_Dir(1, 0, 0))), -20, 20, -20, 20);
      break;
    }
    case 18: {
      F1 = mkFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0, 10, 0, 10);
      if (r.next() % 2) F2 = mkFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), r.uniform(-5, 5), 10, r.uniform(-5, 5), 10);
      else F2 = mkFace(new Geom_Plane(gp_Ax3(gp_Pnt(5, 5, 0), gp_Dir(0, 1, 1))), -8, 8, -8, 8);
      break;
    }
    default: {
      double R1 = r.uniform(2, 5), R2 = r.uniform(2, 5);
      F1 = mkFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R1));
      gp_Dir d(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      double dist = r.uniform(std::abs(R1 - R2) + 0.3, R1 + R2 - 0.3);
      F2 = mkFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(d.XYZ() * dist), gp_Dir(0, 1, 0)), R2));
      break;
    }
  }
  return !F1.IsNull() && !F2.IsNull();
}
}  // namespace ph
