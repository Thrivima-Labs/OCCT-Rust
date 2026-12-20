// Shared helpers for the occt-classify oracles: a deterministic set of shapes (primitive solids, prisms and
// revolutions of planar faces with holes, B-spline profiles, faces read from OCCT's data/occ .brep files), the
// .brep round trip (every shape is written with BRepTools::Write and read back, so OCCT and the Rust port start from
// the very same text), and JSON helpers.
#pragma once
#include "oracle.hxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Pln.hxx>
#include <gp_Quaternion.hxx>
#include <NCollection_Array1.hxx>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace cls {
using oracle::Rng;
using oracle::num;
using V = std::vector<double>;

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
inline std::string arr(const V &v) { return oracle::arr(v); }
inline std::string iarr(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}

inline std::string write_brep(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_CURRENT);
  return os.str();
}
inline TopoDS_Shape read_brep(const std::string &t) {
  std::istringstream is(t);
  TopoDS_Shape s;
  BRep_Builder b;
  BRepTools::Read(s, is, b);
  return s;
}

/// A named shape and its .brep text; `shape` is the shape read back from `text`.
struct Named {
  std::string name;
  std::string text;
  TopoDS_Shape shape;
};
inline Named named(const std::string &n, const TopoDS_Shape &s) {
  Named r;
  r.name = n;
  r.text = write_brep(s);
  r.shape = read_brep(r.text);
  return r;
}

inline gp_Dir rdir(Rng &r) {
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
    double m = x * x + y * y + z * z;
    if (m > 0.05 && m < 1) return gp_Dir(x, y, z);
  }
}
/// Mostly the standard axes at integer points (exact hits on vertices and edges are then likely), sometimes a
/// random placement.
inline gp_Ax2 axes(Rng &r) {
  if (r.next() % 3 != 0) {
    gp_Pnt p((double)(int)r.uniform(-3, 3), (double)(int)r.uniform(-3, 3), (double)(int)r.uniform(-3, 3));
    switch (r.next() % 3) {
      case 0: return gp_Ax2(p, gp::DZ(), gp::DX());
      case 1: return gp_Ax2(p, gp::DX(), gp::DY());
      default: return gp_Ax2(p, gp::DY(), gp::DZ());
    }
  }
  gp_Pnt p(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
  gp_Dir n = rdir(r), x;
  for (;;) { x = rdir(r); if (!n.IsParallel(x, 1e-2)) break; }
  return gp_Ax2(p, n, x);
}
inline double len(Rng &r) { return r.next() % 2 ? (double)(1 + (int)r.uniform(0, 8)) : r.uniform(0.3, 9); }

/// A closed B-spline profile in the XY plane of `a` around (cx, cy) with radius about `rad` (periodic, degree 3).
inline occ::handle<Geom_BSplineCurve> bspline_loop(Rng &r, const gp_Ax2 &a, double cx, double cy, double rad) {
  const int n = 6 + (int)(r.next() % 4);
  NCollection_Array1<gp_Pnt> poles(1, n);
  for (int i = 1; i <= n; ++i) {
    double t = 2 * M_PI * (i - 1) / n;
    double rr = rad * r.uniform(0.7, 1.1);
    gp_Pnt p(cx + rr * std::cos(t), cy + rr * std::sin(t), 0);
    gp_Trsf tr;
    tr.SetTransformation(gp_Ax3(a));
    poles(i) = p.Transformed(tr.Inverted());
  }
  NCollection_Array1<double> knots(1, n + 1);
  NCollection_Array1<int> mults(1, n + 1);
  for (int i = 1; i <= n + 1; ++i) { knots(i) = (double)(i - 1); mults(i) = 1; }
  return new Geom_BSplineCurve(poles, knots, mults, 3, true);
}

inline gp_Pnt at(const gp_Ax2 &a, double x, double y) {
  return gp_Pnt(a.Location().XYZ() + x * a.XDirection().XYZ() + y * a.YDirection().XYZ());
}

/// A planar face in `a`: a w x h rectangle (or a polygon) with up to 3 holes (circles, an ellipse, a B-spline loop,
/// a square).
inline TopoDS_Face plate(Rng &r, const gp_Ax2 &a, double w, double h, int nholes) {
  TopoDS_Wire outer;
  if (r.next() % 3 == 0) {
    BRepBuilderAPI_MakePolygon mp;
    mp.Add(at(a, 0, 0));
    mp.Add(at(a, w, 0));
    mp.Add(at(a, w, h * 0.6));
    mp.Add(at(a, w * 0.5, h));
    mp.Add(at(a, 0, h * 0.6));
    mp.Close();
    outer = mp.Wire();
  } else {
    BRepBuilderAPI_MakePolygon mp(at(a, 0, 0), at(a, w, 0), at(a, w, h), at(a, 0, h), true);
    outer = mp.Wire();
  }
  BRepBuilderAPI_MakeFace mf(gp_Pln(gp_Ax3(a)), outer);
  for (int k = 0; k < nholes; ++k) {
    double cx = w * (k + 1) / (nholes + 1), cy = h * 0.45;
    double rad = std::min(w / (nholes + 1), h * 0.5) * 0.3;
    TopoDS_Wire hw;
    switch (r.next() % 4) {
      case 0: {
        gp_Circ c(gp_Ax2(at(a, cx, cy), a.Direction(), a.XDirection()), rad);
        hw = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c)).Wire();
        break;
      }
      case 1: {
        gp_Elips e(gp_Ax2(at(a, cx, cy), a.Direction(), a.XDirection()), rad, rad * 0.6);
        hw = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(e)).Wire();
        break;
      }
      case 2: {
        occ::handle<Geom_BSplineCurve> bs = bspline_loop(r, a, cx, cy, rad);
        hw = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(bs)).Wire();
        break;
      }
      default: {
        BRepBuilderAPI_MakePolygon mp(at(a, cx - rad, cy - rad), at(a, cx + rad, cy - rad), at(a, cx + rad, cy + rad),
                                      at(a, cx - rad, cy + rad), true);
        hw = mp.Wire();
      }
    }
    hw.Reverse();
    mf.Add(hw);
  }
  return mf.Face();
}

/// A planar face bounded by a B-spline loop (edges with B-spline 3D curves; pcurves computed on the plane).
inline TopoDS_Face bspline_face(Rng &r, const gp_Ax2 &a) {
  occ::handle<Geom_BSplineCurve> bs = bspline_loop(r, a, 0, 0, len(r) + 1);
  TopoDS_Wire w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(bs)).Wire();
  return BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3(a)), w).Face();
}

/// The solids: primitives (full and angle-limited), prisms of plates with holes, revolutions of plates.
inline std::vector<Named> solids(Rng &r, int rounds) {
  std::vector<Named> out;
  for (int k = 0; k < rounds; ++k) {
    try {
      out.push_back(named("box", BRepPrimAPI_MakeBox(axes(r), len(r), len(r), len(r)).Shape()));
      out.push_back(named("wedge", BRepPrimAPI_MakeWedge(axes(r), len(r) + 1, len(r), len(r) + 1, r.uniform(0, 1)).Shape()));
      out.push_back(named("cylinder", BRepPrimAPI_MakeCylinder(axes(r), len(r), len(r)).Shape()));
      out.push_back(named("cylinder_part", BRepPrimAPI_MakeCylinder(axes(r), len(r), len(r), r.uniform(0.5, 6)).Shape()));
      {
        double r1 = len(r), r2 = (k % 2) ? 0.0 : r1 * 0.5;
        out.push_back(named("cone", BRepPrimAPI_MakeCone(axes(r), r1, r2, len(r)).Shape()));
      }
      out.push_back(named("cone_part", BRepPrimAPI_MakeCone(axes(r), len(r), 0.0, len(r), r.uniform(0.5, 6)).Shape()));
      out.push_back(named("sphere", BRepPrimAPI_MakeSphere(axes(r), len(r)).Shape()));
      out.push_back(named("sphere_part", BRepPrimAPI_MakeSphere(axes(r), len(r), r.uniform(-1.5, -0.1), r.uniform(0.1, 1.5), r.uniform(0.5, 6)).Shape()));
      {
        double R = len(r) + 2;
        out.push_back(named("torus", BRepPrimAPI_MakeTorus(axes(r), R, R * r.uniform(0.1, 0.5)).Shape()));
        out.push_back(named("torus_part", BRepPrimAPI_MakeTorus(axes(r), R, R * 0.3, r.uniform(0.5, 6)).Shape()));
      }
      {
        gp_Ax2 a = axes(r);
        TopoDS_Face f = plate(r, a, len(r) + 4, len(r) + 3, 1 + (int)(r.next() % 3));
        gp_Vec d(a.Direction());
        d *= len(r);
        out.push_back(named("prism_holes", BRepPrimAPI_MakePrism(f, d).Shape()));
      }
      {
        gp_Ax2 a = axes(r);
        TopoDS_Face f = bspline_face(r, a);
        gp_Vec d(a.Direction());
        d *= len(r);
        out.push_back(named("prism_bspline", BRepPrimAPI_MakePrism(f, d).Shape()));
      }
      {
        // A plate in the XZ plane of `a`, off the Z axis, revolved about Z: planes, cylinders, cones, tori.
        gp_Ax2 a = axes(r);
        gp_Ax2 pa(gp_Pnt(a.Location().XYZ() + 2.0 * a.XDirection().XYZ()), a.YDirection().Reversed(), a.XDirection());
        TopoDS_Face f = plate(r, pa, len(r) + 2, len(r) + 2, (int)(r.next() % 2));
        double ang = (k % 2) ? 2 * M_PI : r.uniform(0.5, 5);
        out.push_back(named("revol", BRepPrimAPI_MakeRevol(f, gp_Ax1(a.Location(), a.Direction()), ang).Shape()));
      }
    } catch (Standard_Failure &) {
    }
  }
  return out;
}

/// Planar faces with holes (not part of a solid), some reversed, some moved.
inline std::vector<Named> plates(Rng &r, int n) {
  std::vector<Named> out;
  for (int k = 0; k < n; ++k) {
    try {
      gp_Ax2 a = axes(r);
      TopoDS_Shape f = (k % 4 == 3) ? bspline_face(r, a) : plate(r, a, len(r) + 4, len(r) + 3, (int)(r.next() % 4));
      if (k % 3 == 1) f.Reverse();
      if (k % 5 == 2) {
        gp_Trsf t;
        t.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), rdir(r)), r.uniform(0.1, 3));
        t.SetTranslationPart(gp_Vec(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5)));
        f.Move(TopLoc_Location(t));
      }
      out.push_back(named("plate", f));
    } catch (Standard_Failure &) {
    }
  }
  return out;
}

/// The faces of OCCT's data/occ files, each written alone (the text keeps its location).
inline std::vector<Named> data_faces(const char *file, int maxfaces, int stride) {
  std::vector<Named> out;
  std::string path = std::string(getenv("HOME")) + "/Documents/occt-rs-ref/occt-8.0.2/data/occ/" + file;
  std::ifstream in(path);
  if (!in) return out;
  TopoDS_Shape s;
  BRep_Builder b;
  BRepTools::Read(s, in, b);
  TopTools_IndexedMapOfShape faces;
  TopExp::MapShapes(s, TopAbs_FACE, faces);
  for (int i = 1; i <= faces.Extent() && (int)out.size() < maxfaces; i += stride) {
    out.push_back(named(std::string(file) + "#" + std::to_string(i), faces(i)));
  }
  return out;
}

inline int state_code(TopAbs_State s) { return (int)s; } // IN 0, OUT 1, ON 2, UNKNOWN 3
} // namespace cls
