// Shared by the occt-extrema2 oracles (oracle/extrema2*.cpp): faces on every surface kind weighted to the hard
// cases of point/surface extrema (swept surfaces of lines and conics in analytic and non-analytic positions,
// revolutions touching their axis, degenerate B-spline isos, symmetric B-spline bumps with near-equal minima,
// Bezier patches, periodic B-splines), query points (on the surface, along normals, on axes, near poles and seams,
// far away), and the output of Extrema_ExtPS-like results into ba::Rec records.
#pragma once
#include "badapt_common.hxx"
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_GenExtPS.hxx>
#include <Extrema_POnSurf.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SphericalSurface.hxx>

namespace e2 {
using gpo::V;
using gpo::put;
using oracle::Rng;
using ba::Rec;

inline TopoDS_Face mkFace(const occ::handle<Geom_Surface> &s, double u1, double u2, double v1, double v2) {
  BRepBuilderAPI_MakeFace mf(s, u1, u2, v1, v2, 1e-7);
  if (!mf.IsDone()) return TopoDS_Face();
  return mf.Face();
}

/// A conic or line in an axis system: 0 line, 1 circle, 2 ellipse, 3 hyperbola, 4 parabola.
inline occ::handle<Geom_Curve> conic(Rng &r, int t, const gp_Ax2 &a) {
  double r1 = r.uniform(0.5, 10), r2 = r.uniform(0.3, 1.0) * r1;
  switch (t) {
    case 0: return new Geom_Line(a.Location(), a.XDirection());
    case 1: return new Geom_Circle(a, r1);
    case 2: return new Geom_Ellipse(a, r1, r2);
    case 3: return new Geom_Hyperbola(a, r1, r2);
    default: return new Geom_Parabola(a, r.uniform(0.2, 5));
  }
}
inline void conicRange(Rng &r, int t, double &u1, double &u2) {
  if (t == 1 || t == 2) {
    u1 = r.uniform(-4, 4);
    u2 = r.next() % 3 == 0 ? u1 + 2 * M_PI : u1 + r.uniform(0.3, 2 * M_PI);
  } else if (t == 3) {
    u1 = r.uniform(-2, 1); u2 = u1 + r.uniform(0.2, 2.5);
  } else {
    u1 = r.uniform(-10, 5); u2 = u1 + r.uniform(0.5, 15);
  }
}

inline occ::handle<Geom_BezierSurface> bezier(Rng &r) {
  int nu = 2 + (int)(r.next() % 5), nv = 2 + (int)(r.next() % 5);
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  double sx = r.uniform(1, 8), sy = r.uniform(1, 8);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) {
      p(i, j) = gp_Pnt(i * sx + r.uniform(-1, 1), j * sy + r.uniform(-1, 1), r.uniform(-6, 6));
      w(i, j) = r.uniform(0.5, 2);
    }
  if (r.next() % 3 == 0) return new Geom_BezierSurface(p, w);
  return new Geom_BezierSurface(p);
}

/// A symmetric bicubic bump field: z = A cos(x) cos(y)-like poles, so a point above the middle has several
/// minima at (nearly) the same distance.
inline occ::handle<Geom_BSplineSurface> bumps(Rng &r) {
  int n = 5 + (int)(r.next() % 6);
  int deg = 2 + (int)(r.next() % 2);
  int nk = n - deg + 1;
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  for (int i = 1; i <= nk; ++i) { k(i) = i - 1; m(i) = 1; }
  m(1) = m(nk) = deg + 1;
  NCollection_Array2<gp_Pnt> p(1, n, 1, n);
  double h = r.uniform(0.5, 4), s = r.uniform(1, 4);
  for (int i = 1; i <= n; ++i)
    for (int j = 1; j <= n; ++j)
      p(i, j) = gp_Pnt((i - 1) * s, (j - 1) * s, ((i + j) % 2 ? h : -h));
  return new Geom_BSplineSurface(p, k, k, m, m, deg, deg);
}

/// A B-spline surface with the first U row of poles collapsed to one point (a pole: IsoIsDeg).
inline occ::handle<Geom_BSplineSurface> degenerate(Rng &r) {
  occ::handle<Geom_BSplineSurface> s = ba::bsurf(r);
  gp_Pnt c = s->Pole(1, 1);
  for (int j = 1; j <= s->NbVPoles(); ++j) s->SetPole(1, j, c);
  return s;
}

/// A U-periodic B-spline surface (a closed tube-like sheet).
inline occ::handle<Geom_BSplineSurface> periodicSurf(Rng &r) {
  int n = 5 + (int)(r.next() % 4), nv = 3 + (int)(r.next() % 3);
  int deg = 2 + (int)(r.next() % 2);
  NCollection_Array1<double> uk(1, n + 1);
  NCollection_Array1<int> um(1, n + 1);
  for (int i = 1; i <= n + 1; ++i) { uk(i) = i - 1; um(i) = 1; }
  NCollection_Array1<double> vk(1, 2);
  NCollection_Array1<int> vm(1, 2);
  vk(1) = 0; vk(2) = 1; vm(1) = vm(2) = nv;
  NCollection_Array2<gp_Pnt> p(1, n, 1, nv);
  double R = r.uniform(2, 8);
  for (int i = 1; i <= n; ++i)
    for (int j = 1; j <= nv; ++j) {
      double a = 2 * M_PI * (i - 1) / n;
      double rr = R * r.uniform(0.8, 1.2);
      p(i, j) = gp_Pnt(rr * cos(a), rr * sin(a), j * r.uniform(1, 3));
    }
  return new Geom_BSplineSurface(p, uk, vk, um, vm, deg, nv - 1, true, false);
}

/// Kind of face (for the query point generator): 0 other, 1 revolution-like with an axis, 2 sphere-like (poles).
struct FaceInfo {
  int kind = -1;
  bool hasAxis = false;
  gp_Ax1 axis;
};

/// A face on a random surface of family `fam`:
///  0..7  ba::face kinds (plane, cylinder, cone, sphere, torus, B-spline, prism, B-spline revolution)
///  8  Bezier patch                      9  extrusion of a line/conic (analytic and not)
/// 10  revolution of a line/conic in the axis plane (analytic) or off it   11  B-spline revolution touching the axis
/// 12  degenerate B-spline (pole row)    13  symmetric bumps (near-equal minima)  14  U-periodic B-spline
/// 15  offset of a B-spline              16  revolution of a B-spline (GeomAdaptor path)
inline TopoDS_Shape face(Rng &r, int fam, FaceInfo &info) {
  info.kind = fam;
  for (;;) {
    TopoDS_Face F;
    switch (fam) {
      case 8: {
        occ::handle<Geom_BezierSurface> s = bezier(r);
        F = r.next() % 2 ? mkFace(s, 0, 1, 0, 1) : mkFace(s, r.uniform(0, 0.4), r.uniform(0.6, 1), r.uniform(0, 0.4), r.uniform(0.6, 1));
        break;
      }
      case 9: {
        int t = (int)(r.next() % 5);
        gp_Ax2 a = ba::axes(r);
        occ::handle<Geom_Curve> c = conic(r, t, a);
        gp_Dir d;
        switch (r.next() % 4) {
          case 0: d = a.Direction(); break;                               // perpendicular to the conic's plane
          case 1: d = gp_Dir(a.XDirection().XYZ() * 0.3 + a.Direction().XYZ()); break; // oblique
          case 2: d = a.YDirection(); break;                              // in the plane: not analytic
          default: d = bndo::bdir(r);
        }
        if (t == 0 && d.IsParallel(a.XDirection(), 1e-3)) d = a.Direction();
        occ::handle<Geom_SurfaceOfLinearExtrusion> s = new Geom_SurfaceOfLinearExtrusion(c, d);
        double u1, u2;
        conicRange(r, t, u1, u2);
        double v1 = r.uniform(-10, 5), v2 = v1 + r.uniform(0.5, 20);
        F = mkFace(s, u1, u2, v1, v2);
        break;
      }
      case 10: {
        int t = (int)(r.next() % 5);
        gp_Ax2 a = ba::axes(r);
        occ::handle<Geom_Curve> c = conic(r, t, a);
        // The axis in the plane of the conic (analytic case) or tilted out of it.
        gp_Pnt o = a.Location().Translated(gp_Vec(a.XDirection()) * r.uniform(-3, 12) + gp_Vec(a.YDirection()) * r.uniform(-3, 3));
        gp_Dir ad = r.next() % 2 ? a.YDirection() : gp_Dir(a.YDirection().XYZ() + a.XDirection().XYZ() * r.uniform(-1, 1));
        if (r.next() % 4 == 0) ad = gp_Dir(ad.XYZ() + a.Direction().XYZ() * r.uniform(0.05, 1));
        if (t == 0 && ad.IsParallel(a.XDirection(), 1e-2)) ad = a.YDirection();
        occ::handle<Geom_SurfaceOfRevolution> s = new Geom_SurfaceOfRevolution(c, gp_Ax1(o, ad));
        double u1 = r.uniform(-1, 1), u2 = r.next() % 3 == 0 ? u1 + 2 * M_PI : u1 + r.uniform(0.3, 2 * M_PI);
        double v1, v2;
        conicRange(r, t, v1, v2);
        F = mkFace(s, std::max(0.0, u1), std::min(2 * M_PI, u2 > 2 * M_PI ? 2 * M_PI : u2), v1, v2);
        info.hasAxis = true;
        info.axis = gp_Ax1(o, ad);
        break;
      }
      case 11: case 16: {
        int np = 4 + (int)(r.next() % 3);
        NCollection_Array1<gp_Pnt> p(1, np);
        for (int i = 1; i <= np; ++i) p(i) = gp_Pnt(r.uniform(1, 6), 0, i * r.uniform(0.5, 3));
        if (fam == 11) { p(1).SetX(0); if (r.next() % 2) p(np).SetX(0); }
        int deg = 1 + (int)(r.next() % 3);
        int nk = np - deg + 1;
        NCollection_Array1<double> k(1, nk); NCollection_Array1<int> m(1, nk);
        for (int i = 1; i <= nk; ++i) { k(i) = i; m(i) = 1; }
        m(1) = m(nk) = deg + 1;
        occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(p, k, m, deg);
        occ::handle<Geom_SurfaceOfRevolution> s = new Geom_SurfaceOfRevolution(c, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)));
        double u2 = r.next() % 2 ? 2 * M_PI : r.uniform(0.5, 2 * M_PI);
        F = mkFace(s, 0, u2, c->FirstParameter(), c->LastParameter());
        info.hasAxis = true;
        info.axis = gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
        break;
      }
      case 12: {
        occ::handle<Geom_BSplineSurface> s = degenerate(r);
        double u1, u2, w1, w2; s->Bounds(u1, u2, w1, w2);
        F = mkFace(s, u1, u2, w1, w2);
        break;
      }
      case 13: {
        occ::handle<Geom_BSplineSurface> s = bumps(r);
        double u1, u2, w1, w2; s->Bounds(u1, u2, w1, w2);
        F = mkFace(s, u1, u2, w1, w2);
        break;
      }
      case 14: {
        occ::handle<Geom_BSplineSurface> s = periodicSurf(r);
        double u1, u2, w1, w2; s->Bounds(u1, u2, w1, w2);
        if (r.next() % 2) { u1 = r.uniform(u1 - 2, u2); u2 = u1 + r.uniform(1, u2 - u1); }
        F = mkFace(s, u1, u2, w1, w2);
        break;
      }
      case 15: {
        occ::handle<Geom_BSplineSurface> b = ba::bsurf(r);
        occ::handle<Geom_OffsetSurface> s = new Geom_OffsetSurface(b, r.uniform(-0.3, 0.3));
        double u1, u2, w1, w2; s->Bounds(u1, u2, w1, w2);
        F = mkFace(s, u1, u2, w1, w2);
        break;
      }
      default: {
        TopoDS_Shape sh = ba::face(r, fam);
        TopExp_Explorer ex(sh, TopAbs_FACE);
        if (ex.More()) F = TopoDS::Face(ex.Current());
        if (fam == 7 || fam == 1 || fam == 2) {
          BRepAdaptor_Surface a(F, false);
          if (a.GetType() == GeomAbs_SurfaceOfRevolution) { info.hasAxis = true; info.axis = a.AxeOfRevolution(); }
          if (a.GetType() == GeomAbs_Cylinder) { info.hasAxis = true; info.axis = a.Cylinder().Axis(); }
          if (a.GetType() == GeomAbs_Cone) { info.hasAxis = true; info.axis = a.Cone().Axis(); }
        }
        if (fam == 3) {
          BRepAdaptor_Surface a(F, false);
          if (a.GetType() == GeomAbs_Sphere) { info.hasAxis = true; info.axis = a.Sphere().Position().Axis(); }
        }
        break;
      }
    }
    if (!F.IsNull()) return F;
  }
}

inline double clampLo(double f) { return Precision::IsInfinite(f) ? -20.0 : f; }
inline double clampHi(double l) { return Precision::IsInfinite(l) ? 20.0 : l; }

/// Query points for one face: on the surface, along the normal on both sides, near the corners and seams, on
/// the axis (when there is one), and far away.
inline std::vector<gp_Pnt> points(Rng &r, const Adaptor3d_Surface &S, const FaceInfo &info, int n) {
  std::vector<gp_Pnt> out;
  double u1 = clampLo(S.FirstUParameter()), u2 = clampHi(S.LastUParameter());
  double v1 = clampLo(S.FirstVParameter()), v2 = clampHi(S.LastVParameter());
  for (int i = 0; i < n; ++i) {
    int m = (int)(r.next() % 10);
    double u = r.uniform(u1, u2), v = r.uniform(v1, v2);
    if (m == 6) { u = r.next() % 2 ? u1 : u2; }
    if (m == 7) { v = r.next() % 2 ? v1 : v2; }
    gp_Pnt p; gp_Vec du, dv;
    try { S.D1(u, v, p, du, dv); } catch (const Standard_Failure &) { out.push_back(gpo::pnt(r)); continue; }
    gp_Vec nrm = du ^ dv;
    double nm = nrm.Magnitude();
    double ext = std::max(1.0, p.Distance(S.Value(u1, v1)));
    switch (m) {
      case 0: out.push_back(p); break;
      case 1: case 2: case 6: case 7:
        if (nm > 1e-12) out.push_back(p.Translated(nrm * (r.uniform(-1, 1) * ext / nm)));
        else out.push_back(p.Translated(gp_Vec(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1))));
        break;
      case 3:
        if (info.hasAxis) { out.push_back(info.axis.Location().Translated(gp_Vec(info.axis.Direction()) * r.uniform(-15, 15))); break; }
        [[fallthrough]];
      case 4:
        out.push_back(p.Translated(gp_Vec(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3))));
        break;
      case 5:
        out.push_back(gp_Pnt(r.uniform(-200, 200), r.uniform(-200, 200), r.uniform(-200, 200)));
        break;
      default:
        if (nm > 1e-12) out.push_back(p.Translated(nrm * (r.uniform(-0.01, 0.01) / nm)));
        else out.push_back(p);
    }
  }
  return out;
}

/// The extrema of an Extrema_ExtPS-like object: done, then nb and (u, v, x, y, z, d2) per extremum.
template <class E> void putExt(V &o, const E &e) {
  put(o, e.IsDone() ? 1.0 : 0.0);
  if (!e.IsDone()) return;
  int n = e.NbExt();
  put(o, (double)n);
  for (int i = 1; i <= n; ++i) {
    const Extrema_POnSurf &p = e.Point(i);
    double u, v; p.Parameter(u, v);
    put(o, u, v, p.Value(), e.SquareDistance(i));
  }
}
}  // namespace e2
