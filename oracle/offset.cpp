// Oracle for occt-offset (TKOffset: BRepOffset, BRepOffsetAPI).
// Compares offset surfaces, edge analysis, offset shapes, thick solids, and 2D wire offsets
// against OCCT 8.0.2.
//
// Build (-O2):
//   g++ -O2 -std=c++17 -ffp-contract=off -fno-fast-math -I~/.local/opt/occt-8.0.2/include/opencascade -Ioracle \
//     oracle/offset.cpp -L~/.local/opt/occt-8.0.2/lib -Wl,-rpath,$HOME/.local/opt/occt-8.0.2/lib \
//     -lTKOffset -lTKBO -lTKPrim -lTKFillet -lTKShHealing -lTKTopAlgo -lTKGeomAlgo -lTKBRep -lTKGeomBase -lTKG3d -lTKG2d -lTKMath -lTKernel \
//     -o oracle/bin/offset
// Build (ASan):
//   same with -fsanitize=address -g -O1 instead of -O2.

#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepOffset.hxx>
#include <BRepOffsetAPI_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffset_Analyse.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <ChFiDS_TypeOfConcavity.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using namespace oracle;

static std::string json_escape(const std::string &s) {
  std::string out;
  out.reserve(s.size() + 32);
  out += '"';
  for (char c : s) {
    switch (c) {
      case '\\': out += "\\\\"; break;
      case '"':  out += "\\\""; break;
      case '\n': out += "\\n"; break;
      case '\r': break;
      case '\t': out += "\\t"; break;
      default: out += c; break;
    }
  }
  out += '"';
  return out;
}

static std::string write_brep(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}

static int count_unique(const TopoDS_Shape &s, TopAbs_ShapeEnum t) {
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static std::string shape_summary(const TopoDS_Shape &s, bool include_brep = true) {
  GProp_GProps vprops, sprops, lprops;
  BRepGProp::VolumeProperties(s, vprops);
  BRepGProp::SurfaceProperties(s, sprops);
  BRepGProp::LinearProperties(s, lprops);
  BRepCheck_Analyzer chk(s);
  std::ostringstream os;
  os << "\"solids\":" << count_unique(s, TopAbs_SOLID)
     << ",\"shells\":" << count_unique(s, TopAbs_SHELL)
     << ",\"faces\":" << count_unique(s, TopAbs_FACE)
     << ",\"wires\":" << count_unique(s, TopAbs_WIRE)
     << ",\"edges\":" << count_unique(s, TopAbs_EDGE)
     << ",\"verts\":" << count_unique(s, TopAbs_VERTEX)
     << ",\"vol\":" << num(vprops.Mass())
     << ",\"area\":" << num(sprops.Mass())
     << ",\"len\":" << num(lprops.Mass())
     << ",\"valid\":" << (chk.IsValid() ? "true" : "false");
  if (include_brep) {
    os << ",\"brep\":" << json_escape(write_brep(s));
  }
  return os.str();
}

static TopoDS_Shape make_l_bracket(double w, double d, double h, double t) {
  // L-shaped profile in XY extruded along Z by h.
  BRepBuilderAPI_MakeWire mw;
  gp_Pnt p0(0, 0, 0);
  gp_Pnt p1(w, 0, 0);
  gp_Pnt p2(w, t, 0);
  gp_Pnt p3(t, t, 0);
  gp_Pnt p4(t, d, 0);
  gp_Pnt p5(0, d, 0);
  mw.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p4).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p4, p5).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p5, p0).Edge());
  TopoDS_Face f = BRepBuilderAPI_MakeFace(mw.Wire(), true).Face();
  return BRepPrimAPI_MakePrism(f, gp_Vec(0, 0, h)).Shape();
}

static TopoDS_Face find_face_with_normal(const TopoDS_Shape &s, gp_Dir target) {
  double best = -2.0;
  TopoDS_Face best_f;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopoDS_Face f = TopoDS::Face(ex.Current());
    Handle(Geom_Plane) pl = Handle(Geom_Plane)::DownCast(BRep_Tool::Surface(f));
    if (pl.IsNull()) continue;
    gp_Dir n = pl->Position().Direction();
    if (f.Orientation() == TopAbs_REVERSED) n.Reverse();
    double dot = n.Dot(target);
    if (dot > best) {
      best = dot;
      best_f = f;
    }
  }
  return best_f;
}

static TopoDS_Face find_cyl_cap_face(const TopoDS_Shape &s, double z_target) {
  double best_d = 1e30;
  TopoDS_Face best_f;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopoDS_Face f = TopoDS::Face(ex.Current());
    Handle(Geom_Plane) pl = Handle(Geom_Plane)::DownCast(BRep_Tool::Surface(f));
    if (pl.IsNull()) continue;
    double d = std::abs(pl->Location().Z() - z_target);
    if (d < best_d) {
      best_d = d;
      best_f = f;
    }
  }
  return best_f;
}

static TopoDS_Wire make_rect_wire(double x0, double y0, double x1, double y1) {
  BRepBuilderAPI_MakeWire mw;
  gp_Pnt p0(x0, y0, 0), p1(x1, y0, 0), p2(x1, y1, 0), p3(x0, y1, 0);
  mw.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p0).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_slot_wire(double len, double r) {
  // Rounded slot centered at origin: flat length `len` along X, semicircle radius `r`.
  double hx = 0.5 * len;
  gp_Pnt p0(-hx, -r, 0);
  gp_Pnt p1(hx, -r, 0);
  gp_Pnt p2(hx, r, 0);
  gp_Pnt p3(-hx, r, 0);
  gp_Pnt pr(hx + r, 0, 0);
  gp_Pnt pl(-hx - r, 0, 0);

  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p1, pr, p2).Value()).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p3, pl, p0).Value()).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_polygon_wire(const std::vector<std::pair<double, double>> &pts) {
  BRepBuilderAPI_MakeWire mw;
  size_t n = pts.size();
  for (size_t i = 0; i < n; ++i) {
    gp_Pnt a(pts[i].first, pts[i].second, 0);
    gp_Pnt b(pts[(i + 1) % n].first, pts[(i + 1) % n].second, 0);
    mw.Add(BRepBuilderAPI_MakeEdge(a, b).Edge());
  }
  return mw.Wire();
}

int main() {
  Out out;
  out.begin("offset");

  // -------------------------------------------------------------------------
  // 1. BRepOffset::Surface analytic tests
  // -------------------------------------------------------------------------
  {
    gp_Ax3 ax3(gp_Pnt(1.0, 2.0, 3.0), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0));
    auto emit_surf = [&](const std::string &kind, const Handle(Geom_Surface) &surf, double off) {
      BRepOffset_Status st = BRepOffset_Good;
      Handle(Geom_Surface) res = BRepOffset::Surface(surf, off, st);
      std::ostringstream os;
      os << "{\"op\":\"offset_surface\",\"kind\":" << str(kind)
         << ",\"offset\":" << num(off)
         << ",\"status\":" << static_cast<int>(st);
      if (auto p = Handle(Geom_Plane)::DownCast(res)) {
        gp_Pnt l = p->Location();
        os << ",\"type\":\"plane\",\"loc\":" << arr({l.X(), l.Y(), l.Z()});
      } else if (auto c = Handle(Geom_CylindricalSurface)::DownCast(res)) {
        os << ",\"type\":\"cylinder\",\"r\":" << num(c->Radius());
      } else if (auto cn = Handle(Geom_ConicalSurface)::DownCast(res)) {
        gp_Pnt l = cn->Location();
        os << ",\"type\":\"cone\",\"r\":" << num(cn->RefRadius())
           << ",\"ang\":" << num(cn->SemiAngle())
           << ",\"loc\":" << arr({l.X(), l.Y(), l.Z()});
      } else if (auto sp = Handle(Geom_SphericalSurface)::DownCast(res)) {
        os << ",\"type\":\"sphere\",\"r\":" << num(sp->Radius());
      } else if (auto t = Handle(Geom_ToroidalSurface)::DownCast(res)) {
        os << ",\"type\":\"torus\",\"r1\":" << num(t->MajorRadius())
           << ",\"r2\":" << num(t->MinorRadius());
      } else {
        os << ",\"type\":\"offset\"";
      }
      os << "}";
      out.case_(os.str());
    };

    Handle(Geom_Surface) pln = new Geom_Plane(ax3);
    Handle(Geom_Surface) cyl = new Geom_CylindricalSurface(ax3, 10.0);
    Handle(Geom_Surface) cone = new Geom_ConicalSurface(ax3, 0.3, 5.0);
    Handle(Geom_Surface) sph = new Geom_SphericalSurface(ax3, 8.0);
    Handle(Geom_Surface) tor = new Geom_ToroidalSurface(ax3, 20.0, 5.0);

    for (double d : {-12.0, -10.0, -8.0, -5.0, -2.5, 0.0, 1.5, 5.0}) {
      emit_surf("plane", pln, d);
      emit_surf("cylinder", cyl, d);
      emit_surf("cone", cone, d);
      emit_surf("sphere", sph, d);
      emit_surf("torus", tor, d);
    }
  }

  // -------------------------------------------------------------------------
  // 2. BRepOffset_Analyse concavity counts
  // -------------------------------------------------------------------------
  auto emit_analyse = [&](const std::string &name, const TopoDS_Shape &s) {
    BRepOffset_Analyse an(s, 1e-4);
    int n_convex = 0, n_concave = 0, n_tan = 0, n_free = 0, n_other = 0;
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> emap;
    TopExp::MapShapes(s, TopAbs_EDGE, emap);
    for (int i = 1; i <= emap.Extent(); ++i) {
      const TopoDS_Edge &e = TopoDS::Edge(emap(i));
      const auto &lst = an.Type(e);
      if (lst.IsEmpty()) continue;
      switch (lst.First().Type()) {
        case ChFiDS_Convex:     ++n_convex; break;
        case ChFiDS_Concave:    ++n_concave; break;
        case ChFiDS_Tangential: ++n_tan; break;
        case ChFiDS_FreeBound:  ++n_free; break;
        default:                ++n_other; break;
      }
    }
    std::ostringstream os;
    os << "{\"op\":\"analyse\",\"name\":" << str(name)
       << ",\"convex\":" << n_convex
       << ",\"concave\":" << n_concave
       << ",\"tangent\":" << n_tan
       << ",\"free\":" << n_free
       << ",\"other\":" << n_other << "}";
    out.case_(os.str());
  };
  emit_analyse("box", BRepPrimAPI_MakeBox(10, 20, 30).Shape());
  emit_analyse("cylinder", BRepPrimAPI_MakeCylinder(5, 15).Shape());
  emit_analyse("l_bracket", make_l_bracket(20, 20, 10, 5));

  // -------------------------------------------------------------------------
  // 3. BRepOffsetAPI_MakeOffsetShape (boxes, cylinders, spheres, L-bracket)
  // -------------------------------------------------------------------------
  auto emit_offset_shape = [&](const std::string &name,
                               const TopoDS_Shape &s,
                               double off,
                               GeomAbs_JoinType join,
                               const std::string &join_name,
                               bool include_brep = true) {
    std::ostringstream os;
    os << "{\"op\":\"offset_shape\",\"name\":" << str(name)
       << ",\"offset\":" << num(off)
       << ",\"join\":" << str(join_name);
    try {
      BRepOffsetAPI_MakeOffsetShape mk;
      mk.PerformByJoin(s, off, 1e-4, BRepOffset_Skin, false, false, join);
      if (!mk.IsDone() || mk.Shape().IsNull()) {
        os << ",\"e\":1}";
      } else {
        os << "," << shape_summary(mk.Shape(), include_brep) << "}";
      }
    } catch (Standard_Failure const &) {
      os << ",\"e\":1}";
    }
    out.case_(os.str());
  };

  TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(10.0, 25.0).Shape();
  TopoDS_Shape sph = BRepPrimAPI_MakeSphere(10.0).Shape();
  TopoDS_Shape lbrk = make_l_bracket(20.0, 20.0, 10.0, 5.0);

  emit_offset_shape("box_10x20x30", box, 2.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("box_10x20x30", box, 2.0, GeomAbs_Arc, "arc");
  emit_offset_shape("box_10x20x30", box, -2.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("box_10x20x30", box, -2.0, GeomAbs_Arc, "arc");
  emit_offset_shape("box_10x20x30", box, 0.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("box_10x20x30", box, -6.0, GeomAbs_Intersection, "intersection");

  emit_offset_shape("cyl_10x25", cyl, 2.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("cyl_10x25", cyl, 2.0, GeomAbs_Arc, "arc");
  emit_offset_shape("cyl_10x25", cyl, -2.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("cyl_10x25", cyl, -12.0, GeomAbs_Intersection, "intersection");

  emit_offset_shape("sphere_10", sph, 2.5, GeomAbs_Arc, "arc");
  emit_offset_shape("sphere_10", sph, -2.5, GeomAbs_Arc, "arc");
  emit_offset_shape("sphere_10", sph, -12.0, GeomAbs_Arc, "arc");

  emit_offset_shape("l_bracket", lbrk, -1.0, GeomAbs_Intersection, "intersection");
  emit_offset_shape("l_bracket", lbrk, 1.0, GeomAbs_Intersection, "intersection");

  // -------------------------------------------------------------------------
  // 4. BRepOffsetAPI_MakeThickSolid (boxes, cylinders, L-bracket, multi-face)
  // -------------------------------------------------------------------------
  auto emit_thick = [&](const std::string &name,
                        const TopoDS_Shape &s,
                        const NCollection_List<TopoDS_Shape> &closing,
                        double off,
                        GeomAbs_JoinType join,
                        const std::string &join_name) {
    std::ostringstream os;
    os << "{\"op\":\"thick_solid\",\"name\":" << str(name)
       << ",\"offset\":" << num(off)
       << ",\"join\":" << str(join_name)
       << ",\"n_closing\":" << closing.Extent();
    try {
      BRepOffsetAPI_MakeThickSolid mk;
      mk.MakeThickSolidByJoin(s, closing, off, 1e-4, BRepOffset_Skin, false, false, join);
      if (!mk.IsDone() || mk.Shape().IsNull()) {
        os << ",\"e\":1}";
      } else {
        os << "," << shape_summary(mk.Shape(), true) << "}";
      }
    } catch (Standard_Failure const &) {
      os << ",\"e\":1}";
    }
    out.case_(os.str());
  };

  {
    NCollection_List<TopoDS_Shape> top_only;
    top_only.Append(find_face_with_normal(box, gp_Dir(0, 0, 1)));
    emit_thick("box_top_open", box, top_only, -1.5, GeomAbs_Intersection, "intersection");
    emit_thick("box_top_open", box, top_only, -1.5, GeomAbs_Arc, "arc");
    emit_thick("box_top_open", box, top_only, 1.5, GeomAbs_Intersection, "intersection");
    emit_thick("box_top_open", box, top_only, 0.0, GeomAbs_Intersection, "intersection");
    emit_thick("box_top_open", box, top_only, -6.0, GeomAbs_Intersection, "intersection");

    NCollection_List<TopoDS_Shape> top_bot;
    top_bot.Append(find_face_with_normal(box, gp_Dir(0, 0, 1)));
    top_bot.Append(find_face_with_normal(box, gp_Dir(0, 0, -1)));
    emit_thick("box_tube", box, top_bot, -1.0, GeomAbs_Intersection, "intersection");
    emit_thick("box_tube", box, top_bot, 1.0, GeomAbs_Intersection, "intersection");

    NCollection_List<TopoDS_Shape> three_faces;
    three_faces.Append(find_face_with_normal(box, gp_Dir(0, 0, 1)));
    three_faces.Append(find_face_with_normal(box, gp_Dir(1, 0, 0)));
    three_faces.Append(find_face_with_normal(box, gp_Dir(0, 1, 0)));
    emit_thick("box_corner_open", box, three_faces, -1.0, GeomAbs_Intersection, "intersection");
  }
  {
    NCollection_List<TopoDS_Shape> cyl_top;
    cyl_top.Append(find_cyl_cap_face(cyl, 25.0));
    emit_thick("cyl_cup", cyl, cyl_top, -2.0, GeomAbs_Intersection, "intersection");
    emit_thick("cyl_cup", cyl, cyl_top, 2.0, GeomAbs_Intersection, "intersection");

    NCollection_List<TopoDS_Shape> cyl_both;
    cyl_both.Append(find_cyl_cap_face(cyl, 25.0));
    cyl_both.Append(find_cyl_cap_face(cyl, 0.0));
    emit_thick("cyl_tube", cyl, cyl_both, -2.0, GeomAbs_Intersection, "intersection");
    emit_thick("cyl_tube", cyl, cyl_both, 2.0, GeomAbs_Intersection, "intersection");
  }
  {
    NCollection_List<TopoDS_Shape> l_top;
    l_top.Append(find_face_with_normal(lbrk, gp_Dir(0, 0, 1)));
    emit_thick("l_bracket_open", lbrk, l_top, -1.0, GeomAbs_Intersection, "intersection");
    emit_thick("l_bracket_open", lbrk, l_top, 1.0, GeomAbs_Intersection, "intersection");
  }

  // -------------------------------------------------------------------------
  // 5. BRepOffsetAPI_MakeOffset (2D wire offsets)
  // -------------------------------------------------------------------------
  auto emit_wire_offset = [&](const std::string &name,
                              const TopoDS_Wire &w,
                              double off,
                              GeomAbs_JoinType join,
                              const std::string &join_name) {
    std::ostringstream os;
    os << "{\"op\":\"wire_offset\",\"name\":" << str(name)
       << ",\"offset\":" << num(off)
       << ",\"join\":" << str(join_name);
    try {
      BRepOffsetAPI_MakeOffset mk(w, join);
      mk.Perform(off);
      if (!mk.IsDone() || mk.Shape().IsNull()) {
        os << ",\"e\":1}";
      } else {
        GProp_GProps lp;
        BRepGProp::LinearProperties(mk.Shape(), lp);
        double area = 0.0;
        for (TopExp_Explorer ex(mk.Shape(), TopAbs_WIRE); ex.More(); ex.Next()) {
          TopoDS_Wire rw = TopoDS::Wire(ex.Current());
          BRepBuilderAPI_MakeFace mf(rw, true);
          if (mf.IsDone()) {
            GProp_GProps sp;
            BRepGProp::SurfaceProperties(mf.Face(), sp);
            area += sp.Mass();
          }
        }
        os << ",\"edges\":" << count_unique(mk.Shape(), TopAbs_EDGE)
           << ",\"verts\":" << count_unique(mk.Shape(), TopAbs_VERTEX)
           << ",\"len\":" << num(lp.Mass())
           << ",\"area\":" << num(area)
           << ",\"brep\":" << json_escape(write_brep(mk.Shape())) << "}";
      }
    } catch (Standard_Failure const &) {
      os << ",\"e\":1}";
    }
    out.case_(os.str());
  };

  TopoDS_Wire rect = make_rect_wire(0.0, 0.0, 20.0, 10.0);
  TopoDS_Wire slot = make_slot_wire(20.0, 5.0);
  TopoDS_Wire lpoly = make_polygon_wire({{0, 0}, {20, 0}, {20, 8}, {8, 8}, {8, 20}, {0, 20}});
  TopoDS_Wire hex;
  {
    std::vector<std::pair<double, double>> pts;
    for (int i = 0; i < 6; ++i) {
      double a = i * M_PI / 3.0;
      pts.push_back({10.0 * std::cos(a), 10.0 * std::sin(a)});
    }
    hex = make_polygon_wire(pts);
  }

  for (double d : {-6.0, -3.0, -1.5, 1.5, 3.0}) {
    emit_wire_offset("rect_20x10", rect, d, GeomAbs_Arc, "arc");
    emit_wire_offset("rect_20x10", rect, d, GeomAbs_Intersection, "intersection");
  }
  for (double d : {-6.0, -2.0, -1.0, 1.0, 2.5}) {
    emit_wire_offset("slot_20_r5", slot, d, GeomAbs_Arc, "arc");
    emit_wire_offset("slot_20_r5", slot, d, GeomAbs_Intersection, "intersection");
  }
  for (double d : {-2.0, -1.0, 1.0, 2.0}) {
    emit_wire_offset("lpoly", lpoly, d, GeomAbs_Arc, "arc");
    emit_wire_offset("lpoly", lpoly, d, GeomAbs_Intersection, "intersection");
  }
  for (double d : {-3.0, -1.5, 1.5, 3.0}) {
    emit_wire_offset("hexagon_r10", hex, d, GeomAbs_Arc, "arc");
    emit_wire_offset("hexagon_r10", hex, d, GeomAbs_Intersection, "intersection");
  }

  out.end();
  return 0;
}
