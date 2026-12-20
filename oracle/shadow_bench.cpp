// Copyright (c) 2026 occt-rs contributors
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.
//
// Out-of-process OCCT 8.0.2 oracle for occt-shadow Milestone 8.
// Builds 14 real-world multi-feature CAD regression parts, measures wall-clock
// build time, mass properties (BRepGProp), bounding box (BRepBndLib), topology
// counts, validity (BRepCheck_Analyzer), meshing (BRepMesh_IncrementalMesh),
// and serializes each shape as OCCT format-3 B-Rep text for direct occt-shapediff
// comparison (including Hausdorff distance) inside crates/occt-shadow.

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Poly_Triangulation.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_FormatVersion.hxx>
#include <GProp_GProps.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Plane.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

void json_escape(std::ostream& os, const std::string& s) {
  os << '"';
  for (unsigned char c : s) {
    switch (c) {
      case '"': os << "\\\""; break;
      case '\\': os << "\\\\"; break;
      case '\b': os << "\\b"; break;
      case '\f': os << "\\f"; break;
      case '\n': os << "\\n"; break;
      case '\r': os << "\\r"; break;
      case '\t': os << "\\t"; break;
      default:
        if (c < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof(buf), "\\u%04x", c);
          os << buf;
        } else {
          os << static_cast<char>(c);
        }
    }
  }
  os << '"';
}

int count_subshapes(const TopoDS_Shape& s, TopAbs_ShapeEnum kind) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, kind, m);
  return m.Extent();
}

TopoDS_Shape build_box_block() {
  return BRepPrimAPI_MakeBox(100.0, 60.0, 40.0).Solid();
}

TopoDS_Shape build_flanged_plate_bolt_circle() {
  TopoDS_Shape plate = BRepPrimAPI_MakeBox(gp_Pnt(-60.0, -60.0, 0.0), 120.0, 120.0, 10.0).Solid();
  // Central bore
  TopoDS_Shape bore = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, -1.0), gp_Dir(0.0, 0.0, 1.0)), 18.0, 12.0).Solid();
  BRepAlgoAPI_Cut cut0(plate, bore);
  cut0.Build();
  TopoDS_Shape cur = cut0.Shape();
  // 4-hole bolt circle at R=42, r=6
  const double R = 42.0;
  for (int i = 0; i < 4; ++i) {
    const double ang = i * (kPi * 0.5);
    const double x = R * std::cos(ang);
    const double y = R * std::sin(ang);
    TopoDS_Shape hole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, -1.0), gp_Dir(0.0, 0.0, 1.0)), 6.0, 12.0).Solid();
    BRepAlgoAPI_Cut cut(cur, hole);
    cut.Build();
    cur = cut.Shape();
  }
  return cur;
}

TopoDS_Shape build_l_bracket_bosses() {
  TopoDS_Shape base = BRepPrimAPI_MakeBox(80.0, 50.0, 10.0).Solid();
  TopoDS_Shape wall = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 10.0), 10.0, 50.0, 50.0).Solid();
  BRepAlgoAPI_Fuse f1(base, wall);
  f1.Build();
  TopoDS_Shape cur = f1.Shape();

  TopoDS_Shape b1 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(50.0, 15.0, 10.0), gp_Dir(0.0, 0.0, 1.0)), 8.0, 14.0).Solid();
  BRepAlgoAPI_Fuse f2(cur, b1);
  f2.Build();
  cur = f2.Shape();

  TopoDS_Shape b2 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(50.0, 35.0, 10.0), gp_Dir(0.0, 0.0, 1.0)), 8.0, 14.0).Solid();
  BRepAlgoAPI_Fuse f3(cur, b2);
  f3.Build();
  return f3.Shape();
}

TopoDS_Shape build_hollowed_enclosure_shell() {
  BRepPrimAPI_MakeBox mb(80.0, 60.0, 40.0);
  TopoDS_Shape box = mb.Solid();
  TopoDS_Face top = mb.TopFace();
  TopTools_ListOfShape faces;
  faces.Append(top);
  BRepOffsetAPI_MakeThickSolid ts;
  ts.MakeThickSolidByJoin(box, faces, -3.0, 1e-3, BRepOffset_Skin, Standard_False, Standard_False, GeomAbs_Intersection, Standard_False);
  return ts.Shape();
}

TopoDS_Shape build_stepped_shaft() {
  TopoDS_Shape s1 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 20.0, 30.0).Solid();
  TopoDS_Shape s2 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, 30.0), gp_Dir(0.0, 0.0, 1.0)), 14.0, 45.0).Solid();
  TopoDS_Shape s3 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, 75.0), gp_Dir(0.0, 0.0, 1.0)), 10.0, 25.0).Solid();
  BRepAlgoAPI_Fuse f1(s1, s2);
  f1.Build();
  BRepAlgoAPI_Fuse f2(f1.Shape(), s3);
  f2.Build();
  return f2.Shape();
}

TopoDS_Shape build_swept_elbow_pipe() {
  // 90-degree arc in XZ plane centered at (40, 0, 0) from (0, 0, 0) to (40, 0, 40)
  // n=(0,1,0), x=(-1,0,0) => y = n x x = (0,0,1), so u=0 -> (0,0,0), u=pi/2 -> (40,0,40).
  gp_Ax2 arc_ax(gp_Pnt(40.0, 0.0, 0.0), gp_Dir(0.0, 1.0, 0.0), gp_Dir(-1.0, 0.0, 0.0));
  gp_Circ arc_circ(arc_ax, 40.0);
  TopoDS_Edge arc_edge = BRepBuilderAPI_MakeEdge(arc_circ, 0.0, kPi * 0.5).Edge();
  TopoDS_Edge straight = BRepBuilderAPI_MakeEdge(gp_Pnt(40.0, 0.0, 40.0), gp_Pnt(70.0, 0.0, 40.0)).Edge();
  BRepBuilderAPI_MakeWire mw_spine;
  mw_spine.Add(arc_edge);
  mw_spine.Add(straight);
  TopoDS_Wire spine = mw_spine.Wire();

  // Circular profile in XY plane centered at (0, 0, 0), radius 10
  gp_Circ prof_circ(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 10.0);
  TopoDS_Wire prof_wire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(prof_circ).Edge()).Wire();
  TopoDS_Face prof_face = BRepBuilderAPI_MakeFace(prof_wire).Face();

  BRepOffsetAPI_MakePipe pipe(spine, prof_face);
  pipe.Build();
  return pipe.Shape();
}

TopoDS_Shape build_lofted_transition_nozzle() {
  gp_Circ c1(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 25.0);
  gp_Circ c2(gp_Ax2(gp_Pnt(0.0, 0.0, 50.0), gp_Dir(0.0, 0.0, 1.0)), 12.0);
  TopoDS_Wire w1 = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c1).Edge()).Wire();
  TopoDS_Wire w2 = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c2).Edge()).Wire();
  BRepOffsetAPI_ThruSections ts(Standard_True, Standard_True, 1e-6);
  ts.AddWire(w1);
  ts.AddWire(w2);
  ts.Build();
  return ts.Shape();
}

TopoDS_Shape build_boolean_manifold_block() {
  TopoDS_Shape blk = BRepPrimAPI_MakeBox(gp_Pnt(-30.0, -30.0, -20.0), 60.0, 60.0, 40.0).Solid();
  TopoDS_Shape cz = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, -25.0), gp_Dir(0.0, 0.0, 1.0)), 10.0, 50.0).Solid();
  TopoDS_Shape cx = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-35.0, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0)), 10.0, 70.0).Solid();
  TopoDS_Shape cy = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, -35.0, 0.0), gp_Dir(0.0, 1.0, 0.0)), 10.0, 70.0).Solid();
  BRepAlgoAPI_Cut c1(blk, cz);
  c1.Build();
  BRepAlgoAPI_Cut c2(c1.Shape(), cx);
  c2.Build();
  BRepAlgoAPI_Cut c3(c2.Shape(), cy);
  c3.Build();
  return c3.Shape();
}

TopoDS_Shape build_cylinder_sphere_cone_assy() {
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 25.0, 20.0).Solid();
  TopoDS_Shape cone = BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0.0, 0.0, 20.0), gp_Dir(0.0, 0.0, 1.0)), 25.0, 12.0, 25.0).Solid();
  TopoDS_Shape sph = BRepPrimAPI_MakeSphere(gp_Pnt(0.0, 0.0, 45.0), 14.0).Solid();
  BRepAlgoAPI_Fuse f1(cyl, cone);
  f1.Build();
  BRepAlgoAPI_Fuse f2(f1.Shape(), sph);
  f2.Build();
  return f2.Shape();
}

TopoDS_Shape build_offset_bracket() {
  TopoDS_Shape blk = BRepPrimAPI_MakeBox(40.0, 30.0, 15.0).Solid();
  BRepOffsetAPI_MakeOffsetShape off;
  off.PerformByJoin(blk, 2.5, 1e-3, BRepOffset_Skin, Standard_False, Standard_False, GeomAbs_Intersection, Standard_False);
  return off.Shape();
}

TopoDS_Shape build_torus_pulley_rim() {
  TopoDS_Shape rim = BRepPrimAPI_MakeTorus(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 30.0, 8.0).Solid();
  TopoDS_Shape hub = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, -6.0), gp_Dir(0.0, 0.0, 1.0)), 24.0, 12.0).Solid();
  TopoDS_Shape bore = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, -10.0), gp_Dir(0.0, 0.0, 1.0)), 8.0, 20.0).Solid();
  BRepAlgoAPI_Fuse f(rim, hub);
  f.Build();
  BRepAlgoAPI_Cut c(f.Shape(), bore);
  c.Build();
  return c.Shape();
}

TopoDS_Shape build_extruded_hex_nut() {
  const double R = 20.0;
  gp_Pnt pts[6];
  for (int i = 0; i < 6; ++i) {
    const double a = i * (kPi / 3.0);
    pts[i] = gp_Pnt(R * std::cos(a), R * std::sin(a), 0.0);
  }
  BRepBuilderAPI_MakeWire mw;
  for (int i = 0; i < 6; ++i) {
    mw.Add(BRepBuilderAPI_MakeEdge(pts[i], pts[(i + 1) % 6]).Edge());
  }
  TopoDS_Wire outer = mw.Wire();

  gp_Circ hole_c(gp_Ax2(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 9.0);
  TopoDS_Wire inner = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(hole_c).Edge()).Wire();
  inner.Reverse();

  BRepBuilderAPI_MakeFace mf(gp_Pln(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), outer);
  mf.Add(inner);
  TopoDS_Face f = mf.Face();
  BRepPrimAPI_MakePrism pr(f, gp_Vec(0.0, 0.0, 14.0));
  pr.Build();
  return pr.Shape();
}

TopoDS_Shape build_boolean_common_lens() {
  TopoDS_Shape s1 = BRepPrimAPI_MakeSphere(gp_Pnt(-18.0, 0.0, 0.0), 30.0).Solid();
  TopoDS_Shape s2 = BRepPrimAPI_MakeSphere(gp_Pnt(18.0, 0.0, 0.0), 30.0).Solid();
  BRepAlgoAPI_Common cm(s1, s2);
  cm.Build();
  return cm.Shape();
}

TopoDS_Shape build_wedge_rib_gusset() {
  TopoDS_Shape plate = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 0.0), 80.0, 50.0, 8.0).Solid();
  TopoDS_Shape rib = BRepPrimAPI_MakeWedge(gp_Ax2(gp_Pnt(10.0, 20.0, 8.0), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0)), 60.0, 10.0, 35.0, 5.0).Solid();
  TopoDS_Shape pocket = BRepPrimAPI_MakeBox(gp_Pnt(20.0, 5.0, 4.0), 40.0, 10.0, 10.0).Solid();
  BRepAlgoAPI_Fuse f(plate, rib);
  f.Build();
  BRepAlgoAPI_Cut c(f.Shape(), pocket);
  c.Build();
  return c.Shape();
}

TopoDS_Shape build_filleted_box_all_12() {
  TopoDS_Shape blk = BRepPrimAPI_MakeBox(40.0, 30.0, 20.0).Solid();
  BRepFilletAPI_MakeFillet mk(blk);
  TopTools_IndexedMapOfShape edges;
  TopExp::MapShapes(blk, TopAbs_EDGE, edges);
  for (int i = 1; i <= edges.Extent(); ++i) {
    mk.Add(3.0, TopoDS::Edge(edges(i)));
  }
  mk.Build();
  return mk.Shape();
}

TopoDS_Shape build_chamfered_plate_all_12() {
  TopoDS_Shape blk = BRepPrimAPI_MakeBox(50.0, 35.0, 12.0).Solid();
  BRepFilletAPI_MakeChamfer mk(blk);
  TopTools_IndexedMapOfShape edges;
  TopExp::MapShapes(blk, TopAbs_EDGE, edges);
  for (int i = 1; i <= edges.Extent(); ++i) {
    mk.Add(2.0, TopoDS::Edge(edges(i)));
  }
  mk.Build();
  return mk.Shape();
}

TopoDS_Shape build_unified_l_bracket_union() {
  TopoDS_Shape a = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 0.0), 40.0, 20.0, 10.0).Solid();
  TopoDS_Shape b = BRepPrimAPI_MakeBox(gp_Pnt(20.0, 0.0, 0.0), 20.0, 40.0, 10.0).Solid();
  BRepAlgoAPI_Fuse f(a, b);
  f.Build();
  ShapeUpgrade_UnifySameDomain usd(f.Shape(), Standard_True, Standard_True, Standard_False);
  usd.Build();
  return usd.Shape();
}

struct Case {
  const char* name;
  std::function<TopoDS_Shape()> build;
};

} // namespace

int main(int argc, char** argv) {
  int repeats = 3;
  bool include_brep = true;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--no-brep") == 0) include_brep = false;
    else if (std::strcmp(argv[i], "--repeats") == 0 && i + 1 < argc) {
      repeats = std::max(1, std::atoi(argv[++i]));
    }
  }

  const std::vector<Case> cases = {
      {"box_block", build_box_block},
      {"flanged_plate_bolt_circle", build_flanged_plate_bolt_circle},
      {"l_bracket_bosses", build_l_bracket_bosses},
      {"hollowed_enclosure_shell", build_hollowed_enclosure_shell},
      {"stepped_shaft", build_stepped_shaft},
      {"swept_elbow_pipe", build_swept_elbow_pipe},
      {"lofted_transition_nozzle", build_lofted_transition_nozzle},
      {"boolean_manifold_block", build_boolean_manifold_block},
      {"cylinder_sphere_cone_assy", build_cylinder_sphere_cone_assy},
      {"offset_bracket", build_offset_bracket},
      {"torus_pulley_rim", build_torus_pulley_rim},
      {"extruded_hex_nut", build_extruded_hex_nut},
      {"boolean_common_lens", build_boolean_common_lens},
      {"wedge_rib_gusset", build_wedge_rib_gusset},
      {"filleted_box_all_12", build_filleted_box_all_12},
      {"chamfered_plate_all_12", build_chamfered_plate_all_12},
      {"unified_l_bracket_union", build_unified_l_bracket_union},
  };

  std::cout << std::setprecision(17);
  std::cout << "{\n  \"occt_version\": \"8.0.2\",\n  \"repeats\": " << repeats << ",\n  \"cases\": [\n";
  for (size_t idx = 0; idx < cases.size(); ++idx) {
    const auto& c = cases[idx];
    TopoDS_Shape shape;
    std::string err;
    double best_ms = 1e30;
    for (int r = 0; r < repeats; ++r) {
      auto t0 = std::chrono::steady_clock::now();
      try {
        shape = c.build();
        err.clear();
      } catch (const Standard_Failure& e) {
        err = e.GetMessageString() ? e.GetMessageString() : "Standard_Failure";
      } catch (const std::exception& e) {
        err = e.what();
      }
      auto t1 = std::chrono::steady_clock::now();
      double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
      if (ms < best_ms) best_ms = ms;
    }

    std::cout << "    {\"name\": ";
    json_escape(std::cout, c.name);
    std::cout << ", \"time_ms\": " << best_ms;
    if (!err.empty() || shape.IsNull()) {
      std::cout << ", \"error\": ";
      json_escape(std::cout, err.empty() ? "null shape" : err);
      std::cout << "}";
    } else {
      GProp_GProps vprops, sprops;
      BRepGProp::VolumeProperties(shape, vprops);
      BRepGProp::SurfaceProperties(shape, sprops);
      Bnd_Box bb;
      BRepBndLib::Add(shape, bb);
      double xmin = 0, ymin = 0, zmin = 0, xmax = 0, ymax = 0, zmax = 0;
      if (!bb.IsVoid()) bb.Get(xmin, ymin, zmin, xmax, ymax, zmax);

      BRepCheck_Analyzer chk(shape, Standard_True);
      const bool valid = chk.IsValid() == Standard_True;

      const int solids = count_subshapes(shape, TopAbs_SOLID);
      const int shells = count_subshapes(shape, TopAbs_SHELL);
      const int faces = count_subshapes(shape, TopAbs_FACE);
      const int wires = count_subshapes(shape, TopAbs_WIRE);
      const int edges = count_subshapes(shape, TopAbs_EDGE);
      const int vertices = count_subshapes(shape, TopAbs_VERTEX);

      std::string brep_str;
      if (include_brep) {
        std::ostringstream oss;
        BRepTools::Write(shape, oss, false, false, TopTools_FormatVersion_VERSION_3);
        brep_str = oss.str();
      }

      // Mesh after writing BRep so the BRep stays clean (no triangulation noise).
      BRepMesh_IncrementalMesh mesher(shape, 0.5, Standard_False, 0.5, Standard_False);
      (void)mesher;
      int tri_count = 0;
      for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
        TopLoc_Location loc;
        Handle(Poly_Triangulation) tr = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
        if (!tr.IsNull()) tri_count += tr->NbTriangles();
      }

      std::cout << ", \"valid\": " << (valid ? "true" : "false")
                << ", \"volume\": " << vprops.Mass()
                << ", \"area\": " << sprops.Mass()
                << ", \"bbox\": [" << xmin << ", " << ymin << ", " << zmin << ", "
                << xmax << ", " << ymax << ", " << zmax << "]"
                << ", \"counts\": {\"solid\": " << solids
                << ", \"shell\": " << shells
                << ", \"face\": " << faces
                << ", \"wire\": " << wires
                << ", \"edge\": " << edges
                << ", \"vertex\": " << vertices << "}"
                << ", \"triangles\": " << tri_count;
      if (include_brep) {
        std::cout << ", \"brep\": ";
        json_escape(std::cout, brep_str);
      }
      std::cout << "}";
    }
    if (idx + 1 < cases.size()) std::cout << ",";
    std::cout << "\n";
  }
  std::cout << "  ]\n}\n";
  return 0;
}
