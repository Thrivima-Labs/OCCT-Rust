// Shared by the occt-intss "tools" oracles (oracle/intss_tools*.cpp): JSON helpers, random quadrics and a set of
// surfaces of every kind (elementary, Bezier, B-spline, extrusion, revolution, offset, trimmed) written as a
// .brep face so the Rust test reads back the very same surface; OCCT queries the read-back surface too.
#pragma once
#include "oracle.hxx"
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace tools {
using oracle::num;
using oracle::Rng;

/// A flat list of numbers, appended to as values are produced.
struct V {
  std::vector<double> v;
  V &operator<<(double x) { v.push_back(x); return *this; }
  V &operator<<(const gp_Pnt &p) { return *this << p.X() << p.Y() << p.Z(); }
  V &operator<<(const gp_Vec &p) { return *this << p.X() << p.Y() << p.Z(); }
  V &operator<<(const gp_Dir &p) { return *this << p.X() << p.Y() << p.Z(); }
  V &operator<<(const gp_Pnt2d &p) { return *this << p.X() << p.Y(); }
  V &operator<<(const gp_Dir2d &p) { return *this << p.X() << p.Y(); }
  V &operator<<(const gp_Vec2d &p) { return *this << p.X() << p.Y(); }
  std::string str() const { return oracle::arr(v); }
};
inline std::string ints(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}
inline bool hasNaN(const std::vector<double> &v) {
  for (double x : v) if (std::isnan(x)) return true;
  return false;
}

inline gp_Dir rdir(Rng &r) {
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
    if (x * x + y * y + z * z > 0.05) return gp_Dir(x, y, z);
  }
}
/// A random frame: [loc, N, Vx] as given to gp_Ax3(P, N, Vx), then YReverse when indirect. 1 in 4 frames is the
/// standard one (axis-aligned special cases).
struct Frame {
  double p[3], n[3], vx[3];
  bool indirect;
  gp_Ax3 ax3() const {
    gp_Ax3 a(gp_Pnt(p[0], p[1], p[2]), gp_Dir(n[0], n[1], n[2]), gp_Dir(vx[0], vx[1], vx[2]));
    if (indirect) a.YReverse();
    return a;
  }
  std::string json() const {
    return oracle::arr({p[0], p[1], p[2], n[0], n[1], n[2], vx[0], vx[1], vx[2], indirect ? 1.0 : 0.0});
  }
};
inline Frame rframe(Rng &r, double span = 5) {
  Frame f;
  if (r.next() % 4 == 0) {
    double s[9] = {0, 0, 0, 0, 0, 1, 1, 0, 0};
    for (int i = 0; i < 3; ++i) { f.p[i] = s[i]; f.n[i] = s[3 + i]; f.vx[i] = s[6 + i]; }
  } else {
    gp_Dir n = rdir(r);
    gp_Dir v = rdir(r);
    while (n.IsParallel(v, 0.1)) v = rdir(r);
    for (int i = 0; i < 3; ++i) { f.p[i] = r.uniform(-span, span); }
    f.n[0] = n.X(); f.n[1] = n.Y(); f.n[2] = n.Z();
    f.vx[0] = v.X(); f.vx[1] = v.Y(); f.vx[2] = v.Z();
  }
  f.indirect = r.next() % 3 == 0;
  return f;
}

/// BRepTools::Write then BRepTools::Read of a face on S; returns the read-back surface.
inline Handle(Geom_Surface) roundTrip(const Handle(Geom_Surface) &S, std::string &text) {
  BRep_Builder B;
  TopoDS_Face F;
  B.MakeFace(F, S, 1e-7);
  std::ostringstream os;
  BRepTools::Write(F, os, false, false, TopTools_FormatVersion_CURRENT);
  text = os.str();
  TopoDS_Shape Sh;
  std::istringstream is(text);
  BRepTools::Read(Sh, is, B);
  TopExp_Explorer ex(Sh, TopAbs_FACE);
  return BRep_Tool::Surface(TopoDS::Face(ex.Current()));
}
inline std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

inline Handle(Geom_BSplineCurve) rbspline_curve(Rng &r, int deg, int nspans, double span) {
  int nk = nspans + 1;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  double t = 0;
  for (int i = 1; i <= nk; ++i) { knots(i) = t; t += r.uniform(0.3, 2.0); mults(i) = 1; }
  mults(1) = mults(nk) = deg + 1;
  int np = 0;
  for (int i = 1; i <= nk; ++i) np += mults(i);
  np -= deg + 1;
  NCollection_Array1<gp_Pnt> poles(1, np);
  for (int i = 1; i <= np; ++i)
    poles(i) = gp_Pnt(r.uniform(-span, span), i * span / np + r.uniform(-0.5, 0.5), r.uniform(-span, span));
  return new Geom_BSplineCurve(poles, knots, mults, deg);
}

inline Handle(Geom_BSplineSurface) rbspline_surface(Rng &r, int du, int dv, int nsu, int nsv, bool rational,
                                                    bool interior_mults, bool flat) {
  auto knots = [&](int ns, int deg, NCollection_Array1<double> &k, NCollection_Array1<int> &m) {
    double t = r.uniform(-2, 2);
    for (int i = 1; i <= ns + 1; ++i) {
      k(i) = t; t += r.uniform(0.2, 2.0);
      m(i) = (interior_mults && r.next() % 3 == 0) ? std::min(deg, 2) : 1;
    }
    m(1) = m(ns + 1) = deg + 1;
  };
  NCollection_Array1<double> uk(1, nsu + 1), vk(1, nsv + 1);
  NCollection_Array1<int> um(1, nsu + 1), vm(1, nsv + 1);
  knots(nsu, du, uk, um);
  knots(nsv, dv, vk, vm);
  int nu = -du - 1, nv = -dv - 1;
  for (int i = 1; i <= nsu + 1; ++i) nu += um(i);
  for (int i = 1; i <= nsv + 1; ++i) nv += vm(i);
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) {
      double z = flat ? 0.0 : r.uniform(-1, 1);
      poles(i, j) = gp_Pnt(i * 1.0 + r.uniform(-0.2, 0.2), j * 1.0 + r.uniform(-0.2, 0.2), z);
      w(i, j) = rational ? r.uniform(0.5, 2.0) : 1.0;
    }
  if (rational) return new Geom_BSplineSurface(poles, w, uk, vk, um, vm, du, dv);
  return new Geom_BSplineSurface(poles, uk, vk, um, vm, du, dv);
}

inline Handle(Geom_BezierSurface) rbezier_surface(Rng &r, int nu, int nv, bool rational) {
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) {
      poles(i, j) = gp_Pnt(i * 1.0 + r.uniform(-0.3, 0.3), j * 1.0 + r.uniform(-0.3, 0.3), r.uniform(-1, 1));
      w(i, j) = rational ? r.uniform(0.5, 2.0) : 1.0;
    }
  if (rational) return new Geom_BezierSurface(poles, w);
  return new Geom_BezierSurface(poles);
}

/// Surface kind `k` (0..13) with random parameters.
inline Handle(Geom_Surface) rsurface(Rng &r, int k, std::string &name) {
  gp_Ax3 a = rframe(r).ax3();
  switch (k) {
    case 0: name = "plane"; return new Geom_Plane(a);
    case 1: name = "cylinder"; return new Geom_CylindricalSurface(a, r.uniform(0.2, 5));
    case 2: {
      name = "cone";
      double ang = r.uniform(0.05, 1.4) * (r.next() % 2 ? 1 : -1);
      return new Geom_ConicalSurface(a, ang, r.next() % 4 == 0 ? 0.0 : r.uniform(0.1, 4));
    }
    case 3: name = "sphere"; return new Geom_SphericalSurface(a, r.uniform(0.2, 5));
    case 4: {
      name = "torus";
      double R = r.uniform(1, 6);
      return new Geom_ToroidalSurface(a, R, r.uniform(0.1, R * 0.9));
    }
    case 5: {
      name = "bezier";
      return rbezier_surface(r, 2 + (int)(r.next() % 6), 2 + (int)(r.next() % 6), r.next() % 3 == 0);
    }
    case 6: case 7: {
      name = "bspline";
      int du = 1 + (int)(r.next() % 4), dv = 1 + (int)(r.next() % 4);
      int nsu = 1 + (int)(r.next() % (k == 7 ? 12 : 4)), nsv = 1 + (int)(r.next() % (k == 7 ? 12 : 4));
      return rbspline_surface(r, du, dv, nsu, nsv, r.next() % 3 == 0, r.next() % 2 == 0, r.next() % 5 == 0);
    }
    case 8: {
      name = "extrusion";
      Handle(Geom_Curve) c;
      switch (r.next() % 3) {
        case 0: c = rbspline_curve(r, 1 + (int)(r.next() % 3), 1 + (int)(r.next() % 4), 3); break;
        case 1: c = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), rdir(r)), r.uniform(0.5, 3)); break;
        default: c = new Geom_Line(gp_Pnt(r.uniform(-1, 1), 0, 0), rdir(r)); break;
      }
      return new Geom_SurfaceOfLinearExtrusion(c, rdir(r));
    }
    case 9: {
      name = "revolution";
      Handle(Geom_Curve) c;
      switch (r.next() % 3) {
        case 0: c = rbspline_curve(r, 1 + (int)(r.next() % 3), 1 + (int)(r.next() % 4), 3); break;
        case 1: c = new Geom_Circle(gp_Ax2(gp_Pnt(5, 0, 0), gp_Dir(0, 1, 0)), r.uniform(0.5, 3)); break;
        default: c = new Geom_Line(gp_Pnt(3, 0, 0), gp_Dir(r.uniform(-1, 1), r.uniform(-1, 1), 1)); break;
      }
      return new Geom_SurfaceOfRevolution(c, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)));
    }
    case 10: {
      name = "offset";
      Handle(Geom_Surface) b = r.next() % 2 ? Handle(Geom_Surface)(rbspline_surface(r, 3, 3, 2, 2, false, false, false))
                                            : Handle(Geom_Surface)(new Geom_SphericalSurface(a, 3));
      return new Geom_OffsetSurface(b, r.uniform(-0.3, 0.3));
    }
    case 11: {
      name = "trimmed_cyl";
      double u1 = r.uniform(-1, 3), v1 = r.uniform(-3, 0);
      return new Geom_RectangularTrimmedSurface(new Geom_CylindricalSurface(a, r.uniform(0.5, 3)), u1,
                                                u1 + r.uniform(0.5, 5), v1, v1 + r.uniform(0.5, 6));
    }
    case 12: {
      name = "trimmed_bspline";
      Handle(Geom_BSplineSurface) b = rbspline_surface(r, 3, 2, 4, 3, false, false, false);
      double u1, u2, v1, v2;
      b->Bounds(u1, u2, v1, v2);
      double du = u2 - u1, dv = v2 - v1;
      return new Geom_RectangularTrimmedSurface(b, u1 + 0.2 * du, u2 - 0.1 * du, v1 + 0.15 * dv, v2 - 0.3 * dv);
    }
    default: {
      name = "trimmed_plane";
      return new Geom_RectangularTrimmedSurface(new Geom_Plane(a), -3.0, 2.0, -1.0, 4.0);
    }
  }
}
}  // namespace tools
