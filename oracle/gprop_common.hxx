// Shared shape generator for the occt-gprop oracles (gprop.cpp: goldens, gprop_bench.cpp: timings): BRepPrimAPI
// primitives, prisms and revolutions of planar faces (polygons, arcs, B-spline edges), ThruSections lofts,
// B-spline and Bezier surface faces (bounded and natural restriction), located shapes, shells and compounds with
// shared solids. Every shape is written as .brep text and read back, so both sides start from the same bits.
#pragma once
#include "oracle.hxx"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepLib.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Edge.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Plane.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Trsf.hxx>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>

namespace gprop {
using oracle::Rng;

inline gp_Dir rdir(Rng &r) {
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
    double n = x * x + y * y + z * z;
    if (n > 0.05 && n <= 1) return gp_Dir(x, y, z);
  }
}
inline gp_Pnt rpnt(Rng &r, double s) { return gp_Pnt(r.uniform(-s, s), r.uniform(-s, s), r.uniform(-s, s)); }
inline gp_Ax2 rax2(Rng &r, double s) {
  gp_Dir n = rdir(r);
  gp_Dir x;
  for (;;) {
    x = rdir(r);
    if (std::abs(x.Dot(n)) < 0.9) break;
  }
  return gp_Ax2(rpnt(r, s), n, x);
}
inline gp_Trsf rtrsf(Rng &r) {
  gp_Trsf t;
  t.SetRotation(gp_Ax1(rpnt(r, 5), rdir(r)), r.uniform(-3, 3));
  gp_Trsf m;
  m.SetTranslation(gp_Vec(r.uniform(-20, 20), r.uniform(-20, 20), r.uniform(-20, 20)));
  return m.Multiplied(t);
}

/// Stores pcurves on planar faces that lack them (BRepLib::BuildPCurveForEdgeOnPlane), so the shape no longer
/// depends on BRep_Tool::CurveOnPlane.
inline void store_plane_pcurves(const TopoDS_Shape &s) {
  for (TopExp_Explorer fx(s, TopAbs_FACE); fx.More(); fx.Next()) {
    TopoDS_Face f = TopoDS::Face(fx.Current());
    TopLoc_Location l;
    if (BRep_Tool::Surface(f, l)->DynamicType() != STANDARD_TYPE(Geom_Plane)) continue;
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      bool stored = false;
      double a, b;
      BRep_Tool::CurveOnSurface(TopoDS::Edge(ex.Current()), f, a, b, &stored);
      if (!stored) BRepLib::BuildPCurveForEdgeOnPlane(TopoDS::Edge(ex.Current()), f);
    }
  }
}

/// True when some edge of a planar face has no stored pcurve (OCCT would compute it with CurveOnPlane).
inline bool needs_curve_on_plane(const TopoDS_Shape &s) {
  for (TopExp_Explorer fx(s, TopAbs_FACE); fx.More(); fx.Next()) {
    TopoDS_Face f = TopoDS::Face(fx.Current());
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      bool stored = false;
      double a, b;
      BRep_Tool::CurveOnSurface(TopoDS::Edge(ex.Current()), f, a, b, &stored);
      if (!stored) return true;
    }
  }
  return false;
}

/// A convex polygon (n vertices) in the plane of `ax`, radius about `rad`.
inline std::vector<gp_Pnt> polygon(Rng &r, const gp_Ax2 &ax, int n, double rad) {
  std::vector<gp_Pnt> p;
  double a0 = r.uniform(0, 1);
  for (int i = 0; i < n; ++i) {
    double a = a0 + 2 * M_PI * (i + r.uniform(0.1, 0.9)) / n;
    double rr = rad * r.uniform(0.7, 1.0);
    gp_Pnt q = ax.Location().Translated(gp_Vec(ax.XDirection()) * (rr * std::cos(a)) +
                                        gp_Vec(ax.YDirection()) * (rr * std::sin(a)));
    p.push_back(q);
  }
  return p;
}

inline TopoDS_Face polygon_face(const std::vector<gp_Pnt> &p) {
  BRepBuilderAPI_MakePolygon mp;
  for (auto &q : p) mp.Add(q);
  mp.Close();
  return BRepBuilderAPI_MakeFace(mp.Wire(), true).Face();
}

/// A clamped cubic B-spline through `ctrl` poles.
inline occ::handle<Geom_BSplineCurve> bspline(const std::vector<gp_Pnt> &ctrl) {
  int n = (int)ctrl.size();
  int deg = std::min(3, n - 1);
  NCollection_Array1<gp_Pnt> poles(1, n);
  for (int i = 0; i < n; ++i) poles(i + 1) = ctrl[i];
  int nk = n - deg + 1;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) {
    knots(i) = i - 1;
    mults(i) = 1;
  }
  mults(1) = mults(nk) = deg + 1;
  return new Geom_BSplineCurve(poles, knots, mults, deg);
}

/// A planar profile in the XZ plane (x in [x0, x0 + w]) whose top edge is an arc or a B-spline, for revolutions
/// about Z and prisms along Y.
inline TopoDS_Face profile_face(Rng &r, int top) {
  double x0 = r.uniform(1, 4), w = r.uniform(1, 4), h = r.uniform(1, 4);
  gp_Pnt a(x0, 0, 0), b(x0 + w, 0, 0), c(x0 + w, 0, h), d(x0, 0, h * r.uniform(0.6, 1.4));
  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(a, b).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(b, c).Edge());
  if (top == 0) {
    mw.Add(BRepBuilderAPI_MakeEdge(c, d).Edge());
  } else if (top == 1) {
    gp_Pnt m(0.5 * (c.X() + d.X()), 0, 0.5 * (c.Z() + d.Z()) + r.uniform(0.3, 1.0));
    mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(c, m, d).Value()).Edge());
  } else {
    std::vector<gp_Pnt> ctrl{c};
    int k = 2 + (int)(r.uniform(0, 3));
    for (int i = 1; i <= k; ++i) {
      double t = double(i) / (k + 1);
      ctrl.push_back(gp_Pnt(c.X() + t * (d.X() - c.X()), 0, c.Z() + t * (d.Z() - c.Z()) + r.uniform(-0.5, 1.0)));
    }
    ctrl.push_back(d);
    mw.Add(BRepBuilderAPI_MakeEdge(bspline(ctrl)).Edge());
  }
  mw.Add(BRepBuilderAPI_MakeEdge(d, a).Edge());
  return BRepBuilderAPI_MakeFace(mw.Wire(), true).Face();
}

inline occ::handle<Geom_BSplineSurface> bspline_surface(Rng &r, int nu, int nv, int du, int dv, bool rational) {
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) {
      poles(i, j) = gp_Pnt(i * 2.0 + r.uniform(-0.4, 0.4), j * 2.0 + r.uniform(-0.4, 0.4), r.uniform(-1.5, 1.5));
      w(i, j) = rational ? r.uniform(0.6, 1.6) : 1.0;
    }
  auto knots = [&](int n, int d, NCollection_Array1<double> &k, NCollection_Array1<int> &m) {
    int nk = n - d + 1;
    k.Resize(1, nk, false);
    m.Resize(1, nk, false);
    double t = 0;
    for (int i = 1; i <= nk; ++i) {
      k(i) = t;
      t += r.uniform(0.5, 1.5);
      m(i) = 1;
    }
    m(1) = m(nk) = d + 1;
  };
  NCollection_Array1<double> uk(1, 1), vk(1, 1);
  NCollection_Array1<int> um(1, 1), vm(1, 1);
  knots(nu, du, uk, um);
  knots(nv, dv, vk, vm);
  if (rational) return new Geom_BSplineSurface(poles, w, uk, vk, um, vm, du, dv);
  return new Geom_BSplineSurface(poles, uk, vk, um, vm, du, dv);
}

inline occ::handle<Geom_BezierSurface> bezier_surface(Rng &r, int nu, int nv) {
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j)
      poles(i, j) = gp_Pnt(i * 2.0 + r.uniform(-0.4, 0.4), j * 2.0 + r.uniform(-0.4, 0.4), r.uniform(-1.5, 1.5));
  return new Geom_BezierSurface(poles);
}

struct Case {
  std::string name;
  TopoDS_Shape shape;
};

/// Builds the case list; `per_kind` random cases of each kind.
inline std::vector<Case> make_cases(int per_kind, uint64_t seed) {
  Rng r(seed);
  std::vector<Case> out;
  BRep_Builder B;
  auto add = [&](const std::string &n, const TopoDS_Shape &s) { out.push_back({n, s}); };
  for (int i = 0; i < per_kind; ++i) {
    std::string k = std::to_string(i);
    add("box" + k, BRepPrimAPI_MakeBox(rax2(r, 10), r.uniform(0.5, 20), r.uniform(0.5, 20), r.uniform(0.5, 20)).Shape());
    add("cylinder" + k, BRepPrimAPI_MakeCylinder(rax2(r, 10), r.uniform(0.5, 10), r.uniform(0.5, 20)).Shape());
    add("cylinder_part" + k,
        BRepPrimAPI_MakeCylinder(rax2(r, 10), r.uniform(0.5, 10), r.uniform(0.5, 20), r.uniform(0.3, 6.0)).Shape());
    {
      gp_Ax2 ax = rax2(r, 10);
      double r1 = r.uniform(0.5, 10), r2 = (i % 3 == 0) ? 0.0 : r.uniform(0.5, 10), h = r.uniform(0.5, 20);
      if (std::abs(r1 - r2) < 0.1) r2 += 0.5;
      if (i % 2 == 0)
        add("cone" + k, BRepPrimAPI_MakeCone(ax, r1, r2, h).Shape());
      else
        add("cone_part" + k, BRepPrimAPI_MakeCone(ax, r1, r2, h, r.uniform(0.3, 6.0)).Shape());
    }
    add("sphere" + k, BRepPrimAPI_MakeSphere(rax2(r, 10), r.uniform(0.5, 10)).Shape());
    {
      double a1 = r.uniform(-1.5, 0.5), a2 = r.uniform(a1 + 0.3, 1.5);
      add("sphere_part" + k, BRepPrimAPI_MakeSphere(rax2(r, 10), r.uniform(0.5, 10), a1, a2, r.uniform(0.3, 6.0)).Shape());
    }
    {
      double R = r.uniform(2, 10), rr = r.uniform(0.3, 0.9) * R;
      add("torus" + k, BRepPrimAPI_MakeTorus(rax2(r, 10), R, rr).Shape());
      double R2 = r.uniform(2, 10), r2 = r.uniform(0.3, 0.9) * R2;
      add("torus_part" + k, BRepPrimAPI_MakeTorus(rax2(r, 10), R2, r2, r.uniform(0.3, 6.0)).Shape());
    }
    {
      gp_Ax2 ax = rax2(r, 10);
      TopoDS_Face f = polygon_face(polygon(r, ax, 3 + i % 5, r.uniform(1, 8)));
      gp_Vec v = gp_Vec(ax.Direction()) * r.uniform(0.5, 10) + gp_Vec(rdir(r)) * r.uniform(0, 3);
      TopoDS_Shape p = BRepPrimAPI_MakePrism(f, v).Shape();
      if (i % 4 == 3) {
        add("prism_raw" + k, p);  // pcurves on planes not stored: needs BRep_Tool::CurveOnPlane
      } else {
        store_plane_pcurves(p);
        add("prism" + k, p);
      }
    }
    {
      TopoDS_Face f = profile_face(r, i % 3);
      double ang = (i % 2 == 0) ? 2 * M_PI : r.uniform(0.5, 6.0);
      TopoDS_Shape s = BRepPrimAPI_MakeRevol(f, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), ang).Shape();
      store_plane_pcurves(s);
      add("revol" + std::to_string(i % 3) + "_" + k, s);
    }
    {
      TopoDS_Face f = profile_face(r, 1 + i % 2);
      TopoDS_Shape s = BRepPrimAPI_MakePrism(f, gp_Vec(r.uniform(-1, 1), r.uniform(1, 6), r.uniform(-1, 1))).Shape();
      store_plane_pcurves(s);
      add("prism_curved" + std::to_string(1 + i % 2) + "_" + k, s);
    }
    {
      // A loft through 2..3 sections: circles or polygons.
      BRepOffsetAPI_ThruSections ts(true, i % 2 == 0);
      int ns = 2 + i % 2;
      gp_Ax2 ax = rax2(r, 5);
      for (int j = 0; j < ns; ++j) {
        gp_Ax2 a = ax.Translated(gp_Vec(ax.Direction()) * (3.0 * j + r.uniform(0, 1)));
        if (i % 4 < 2) {
          ts.AddWire(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(a, r.uniform(1, 4))).Edge()).Wire());
        } else {
          BRepBuilderAPI_MakePolygon mp;
          Rng rr(seed + 7);  // same polygon angles for each section
          for (auto &q : polygon(rr, a, 4, 2.0 + j)) mp.Add(q);
          mp.Close();
          ts.AddWire(mp.Wire());
        }
      }
      ts.Build();
      if (ts.IsDone()) {
        TopoDS_Shape s = ts.Shape();
        store_plane_pcurves(s);
        add("loft" + k, s);
      }
    }
    {
      int du = 1 + i % 3, dv = 1 + (i + 1) % 3;
      occ::handle<Geom_BSplineSurface> bs = bspline_surface(r, du + 1 + i % 3, dv + 2, du, dv, i % 3 == 2);
      add("bsurf_face" + k, BRepBuilderAPI_MakeFace(bs, 1e-7).Face());
      TopoDS_Face nf;
      B.MakeFace(nf, bs, 1e-7);  // no wire: natural restriction path
      add("bsurf_natural" + k, nf);
    }
    {
      occ::handle<Geom_BezierSurface> bz = bezier_surface(r, 2 + i % 3, 2 + (i + 1) % 3);
      add("bezier_face" + k, BRepBuilderAPI_MakeFace(bz, 1e-7).Face());
    }
    {
      // A box moved by a location; a reversed cylinder.
      TopoDS_Shape b = BRepPrimAPI_MakeBox(rax2(r, 3), r.uniform(1, 9), r.uniform(1, 9), r.uniform(1, 9)).Shape();
      add("box_located" + k, b.Moved(TopLoc_Location(rtrsf(r))));
      TopoDS_Shape c = BRepPrimAPI_MakeCylinder(rax2(r, 3), r.uniform(1, 5), r.uniform(1, 9)).Shape();
      add("cylinder_reversed" + k, c.Reversed());
    }
    if (i < (per_kind + 1) / 2) {
      // Compound with shared solids: located copies (one reversed, one duplicate), and a free face.
      TopoDS_Shape s = (i % 2 == 0) ? BRepPrimAPI_MakeTorus(rax2(r, 3), 5, 2).Shape()
                                    : BRepPrimAPI_MakeCylinder(rax2(r, 3), r.uniform(1, 4), r.uniform(1, 8)).Shape();
      TopoDS_Compound c;
      B.MakeCompound(c);
      TopLoc_Location l1(rtrsf(r)), l2(rtrsf(r));
      B.Add(c, s);
      B.Add(c, s.Moved(l1));
      B.Add(c, s.Moved(l2).Reversed());
      B.Add(c, s.Moved(l1));
      TopExp_Explorer fx(BRepPrimAPI_MakeBox(4, 5, 6).Shape(), TopAbs_FACE);
      B.Add(c, fx.Current());
      add("compound_shared" + k, c);
      // Open shell (5 box faces) and a closed one in one compound.
      TopoDS_Shape box = BRepPrimAPI_MakeBox(rax2(r, 3), r.uniform(1, 9), r.uniform(1, 9), r.uniform(1, 9)).Shape();
      TopoDS_Shell open;
      B.MakeShell(open);
      int nf = 0;
      for (TopExp_Explorer ex(box, TopAbs_FACE); ex.More() && nf < 5; ex.Next(), ++nf) B.Add(open, ex.Current());
      TopoDS_Compound c2;
      B.MakeCompound(c2);
      B.Add(c2, open);
      TopExp_Explorer sx(BRepPrimAPI_MakeSphere(rax2(r, 3), r.uniform(1, 5)).Shape(), TopAbs_SHELL);
      B.Add(c2, sx.Current());
      add("shells" + k, c2);
    }
  }
  return out;
}

/// Writes `s` as .brep text (format V3, no triangulation) and reads it back.
inline std::string to_brep(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}
inline TopoDS_Shape from_brep(const std::string &text) {
  std::istringstream is(text);
  TopoDS_Shape s;
  BRep_Builder B;
  BRepTools::Read(s, is, B);
  return s;
}
}  // namespace gprop
