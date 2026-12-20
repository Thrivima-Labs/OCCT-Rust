// Differential test oracle for occt-brepfill (OCCT 8.0.2).
// Covers:
//   - BRepFill::{ComputeACR, InsertACR, Face, Shell}
//   - BRepFill_CompatibleWires & BRepFill_Generator
//   - BRepOffsetAPI_ThruSections (ruled & smooth, shell & solid, KPart, apex cone,
//     incompatible wires, open arcs, error cases)
//   - BRepOffsetAPI_MakePipe (Frenet, CorrectedFrenet, DiscreteTrihedron, face->solid,
//     vertex->wire, error cases)
//   - BRepOffsetAPI_MakePipeShell (CorrectedFrenet, Frenet, Fixed, ConstantBiNormal,
//     DiscreteTrihedron, MakeSolid, multi-section, SetLaw, Simulate, error cases)
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "oracle.hxx"

#include <Bnd_Box.hxx>
#include <BRep_Builder.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepFill.hxx>
#include <BRepFill_CompatibleWires.hxx>
#include <BRepFill_Generator.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <GProp_GProps.hxx>
#include <Law_Linear.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_Sequence.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>

static std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 32);
  out.push_back('"');
  for (unsigned char c : s) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (c < 0x20) {
          char b[8];
          std::snprintf(b, sizeof b, "\\u%04x", c);
          out += b;
        } else {
          out.push_back(static_cast<char>(c));
        }
    }
  }
  out.push_back('"');
  return out;
}

static std::string write_brep(const TopoDS_Shape& s) {
  std::ostringstream oss;
  BRepTools::Write(s, oss, false, false, TopTools_FormatVersion_VERSION_3);
  return oss.str();
}

static std::string shape_type_str(const TopoDS_Shape& s) {
  if (s.IsNull()) return "NULL";
  switch (s.ShapeType()) {
    case TopAbs_COMPOUND: return "COMPOUND";
    case TopAbs_COMPSOLID: return "COMPSOLID";
    case TopAbs_SOLID: return "SOLID";
    case TopAbs_SHELL: return "SHELL";
    case TopAbs_FACE: return "FACE";
    case TopAbs_WIRE: return "WIRE";
    case TopAbs_EDGE: return "EDGE";
    case TopAbs_VERTEX: return "VERTEX";
    default: return "SHAPE";
  }
}

static int count_shapes(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  if (s.IsNull()) return 0;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static std::string shape_json(const std::string& name, const std::string& kind,
                              bool ok, const TopoDS_Shape& s, int status = 0,
                              bool include_brep = true) {
  std::string j = "{\"name\":" + oracle::str(name)
                + ",\"kind\":" + oracle::str(kind)
                + ",\"ok\":" + (ok ? "true" : "false")
                + ",\"status\":" + std::to_string(status);
  if (ok && !s.IsNull()) {
    j += ",\"shape_type\":" + oracle::str(shape_type_str(s));
    j += ",\"nb_solids\":" + std::to_string(count_shapes(s, TopAbs_SOLID));
    j += ",\"nb_shells\":" + std::to_string(count_shapes(s, TopAbs_SHELL));
    j += ",\"nb_faces\":" + std::to_string(count_shapes(s, TopAbs_FACE));
    j += ",\"nb_edges\":" + std::to_string(count_shapes(s, TopAbs_EDGE));
    j += ",\"nb_vertices\":" + std::to_string(count_shapes(s, TopAbs_VERTEX));

    Bnd_Box box;
    BRepBndLib::Add(s, box, false);
    if (!box.IsVoid()) {
      double x0, y0, z0, x1, y1, z1;
      box.Get(x0, y0, z0, x1, y1, z1);
      j += ",\"bbox\":" + oracle::arr({x0, y0, z0, x1, y1, z1});
    }

    if (s.ShapeType() == TopAbs_SOLID) {
      GProp_GProps props;
      BRepGProp::VolumeProperties(s, props);
      gp_Pnt c = props.CentreOfMass();
      j += ",\"volume\":" + oracle::num(props.Mass());
      j += ",\"cog\":" + oracle::arr({c.X(), c.Y(), c.Z()});
      GProp_GProps sprops;
      BRepGProp::SurfaceProperties(s, sprops);
      j += ",\"area\":" + oracle::num(sprops.Mass());
    } else if (s.ShapeType() == TopAbs_SHELL || s.ShapeType() == TopAbs_FACE) {
      GProp_GProps sprops;
      BRepGProp::SurfaceProperties(s, sprops);
      gp_Pnt c = sprops.CentreOfMass();
      j += ",\"area\":" + oracle::num(sprops.Mass());
      j += ",\"cog\":" + oracle::arr({c.X(), c.Y(), c.Z()});
    } else if (s.ShapeType() == TopAbs_WIRE || s.ShapeType() == TopAbs_EDGE) {
      GProp_GProps lprops;
      BRepGProp::LinearProperties(s, lprops);
      gp_Pnt c = lprops.CentreOfMass();
      j += ",\"length\":" + oracle::num(lprops.Mass());
      j += ",\"cog\":" + oracle::arr({c.X(), c.Y(), c.Z()});
    }

    if (include_brep) {
      j += ",\"brep\":" + json_escape(write_brep(s));
    }
  }
  j += "}";
  return j;
}

static TopoDS_Wire make_rect_wire(double z, double half_x, double half_y, double cx = 0.0, double cy = 0.0) {
  gp_Pnt p1(cx - half_x, cy - half_y, z);
  gp_Pnt p2(cx + half_x, cy - half_y, z);
  gp_Pnt p3(cx + half_x, cy + half_y, z);
  gp_Pnt p4(cx - half_x, cy + half_y, z);
  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p4).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p4, p1).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_tri_wire(double z, double r) {
  gp_Pnt p1(r, 0.0, z);
  gp_Pnt p2(-0.5 * r, 0.8660254037844386 * r, z);
  gp_Pnt p3(-0.5 * r, -0.8660254037844386 * r, z);
  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p1).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_circle_wire(const gp_Ax2& ax, double r) {
  gp_Circ circ(ax, r);
  BRepBuilderAPI_MakeEdge me(circ);
  BRepBuilderAPI_MakeWire mw(me.Edge());
  return mw.Wire();
}

static TopoDS_Wire make_arc_wire(const gp_Ax2& ax, double r, double a1, double a2) {
  gp_Circ circ(ax, r);
  BRepBuilderAPI_MakeEdge me(circ, a1, a2);
  BRepBuilderAPI_MakeWire mw(me.Edge());
  return mw.Wire();
}

static TopoDS_Wire make_line_wire(const gp_Pnt& p1, const gp_Pnt& p2) {
  BRepBuilderAPI_MakeWire mw(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  return mw.Wire();
}

int main() {
  oracle::Out out;
  out.begin("brepfill");

  // -------------------------------------------------------------------------
  // 1. BRepFill helpers: ComputeACR, InsertACR, Face, Shell
  // -------------------------------------------------------------------------
  {
    TopoDS_Wire w = make_rect_wire(0.0, 2.0, 1.0);
    NCollection_Array1<double> acr(0, 4);
    BRepFill::ComputeACR(w, acr);
    std::vector<double> vals;
    for (int i = 0; i <= 4; ++i) vals.push_back(acr(i));
    out.case_("{\"name\":\"compute_acr_rect\",\"kind\":\"acr\",\"ok\":true,\"acr\":" + oracle::arr(vals) + "}");

    NCollection_Array1<double> cuts(1, 2);
    cuts(1) = 0.25;
    cuts(2) = 0.75;
    TopoDS_Wire w2 = BRepFill::InsertACR(w, cuts, 1.0e-7);
    out.case_(shape_json("insert_acr_rect", "insert_acr", true, w2, 0, false));
  }
  {
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0)).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 2, 3), gp_Pnt(4, 2, 3)).Edge();
    TopoDS_Face f = BRepFill::Face(e1, e2);
    out.case_(shape_json("brepfill_face_lines", "brepfill_face", !f.IsNull(), f, 0, true));
  }
  {
    BRepBuilderAPI_MakeWire mw1, mw2;
    mw1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(3, 0, 0)).Edge());
    mw1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(3, 0, 0), gp_Pnt(3, 2, 0)).Edge());
    mw2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 4), gp_Pnt(3, 0, 4)).Edge());
    mw2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(3, 0, 4), gp_Pnt(3, 2, 4)).Edge());
    TopoDS_Shell sh = BRepFill::Shell(mw1.Wire(), mw2.Wire());
    out.case_(shape_json("brepfill_shell_open", "brepfill_shell", !sh.IsNull(), sh, 0, true));
  }

  // -------------------------------------------------------------------------
  // 2. BRepFill_CompatibleWires & BRepFill_Generator
  // -------------------------------------------------------------------------
  {
    NCollection_Sequence<TopoDS_Shape> seq;
    seq.Append(make_rect_wire(0.0, 2.0, 2.0));
    seq.Append(make_tri_wire(5.0, 2.0));
    BRepFill_CompatibleWires cw(seq);
    cw.Perform(true);
    int nb_e0 = cw.IsDone() ? count_shapes(cw.Shape().Value(1), TopAbs_EDGE) : 0;
    int nb_e1 = cw.IsDone() ? count_shapes(cw.Shape().Value(2), TopAbs_EDGE) : 0;
    out.case_("{\"name\":\"compat_rect_tri\",\"kind\":\"compatible_wires\",\"ok\":"
              + std::string(cw.IsDone() ? "true" : "false")
              + ",\"status\":" + std::to_string(static_cast<int>(cw.GetStatus()))
              + ",\"nb_edges_0\":" + std::to_string(nb_e0)
              + ",\"nb_edges_1\":" + std::to_string(nb_e1) + "}");
  }
  {
    BRepFill_Generator gen;
    gen.AddWire(make_rect_wire(0.0, 2.0, 1.5));
    gen.AddWire(make_rect_wire(4.0, 1.0, 0.75));
    gen.Perform();
    out.case_(shape_json("generator_frustum", "generator",
                         gen.GetStatus() == BRepFill_ThruSectionErrorStatus_Done,
                         gen.Shell(), static_cast<int>(gen.GetStatus()), true));
  }

  // -------------------------------------------------------------------------
  // 3. BRepOffsetAPI_ThruSections
  // -------------------------------------------------------------------------
  {
    BRepOffsetAPI_ThruSections ts(false, true, 1.0e-6);
    ts.AddWire(make_rect_wire(0.0, 2.0, 2.0));
    ts.AddWire(make_rect_wire(10.0, 2.0, 2.0));
    ts.Build();
    out.case_(shape_json("thru_ruled_shell_box", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_rect_wire(0.0, 2.0, 2.0));
    ts.AddWire(make_rect_wire(10.0, 2.0, 2.0));
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_box", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_rect_wire(0.0, 3.0, 2.0));
    ts.AddWire(make_rect_wire(6.0, 1.5, 1.0));
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_frustum", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 5), gp_Dir(0, 0, 1)), 2.0));
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_cylinder", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 5), gp_Dir(0, 0, 1)), 1.0));
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_cone_frustum", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
    ts.AddVertex(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 5)).Vertex());
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_cone_apex", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
    ts.AddWire(make_tri_wire(0.0, 2.0));
    ts.AddWire(make_rect_wire(5.0, 1.5, 1.5));
    ts.Build();
    out.case_(shape_json("thru_ruled_solid_tri_rect", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(false, false, 1.0e-4);
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 4), gp_Dir(0, 0, 1)), 3.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 8), gp_Dir(0, 0, 1)), 1.0));
    ts.Build();
    out.case_(shape_json("thru_smooth_shell_3circles", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, false, 1.0e-4);
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 4), gp_Dir(0, 0, 1)), 3.0));
    ts.AddWire(make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 8), gp_Dir(0, 0, 1)), 1.0));
    ts.Build();
    out.case_(shape_json("thru_smooth_solid_3circles", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(false, false, 1.0e-4);
    ts.AddWire(make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0, 0.0, M_PI));
    ts.AddWire(make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 3), gp_Dir(0, 0, 1)), 3.0, 0.0, M_PI));
    ts.AddWire(make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 6), gp_Dir(0, 0, 1)), 1.5, 0.0, M_PI));
    ts.Build();
    out.case_(shape_json("thru_smooth_shell_3arcs", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  {
    BRepOffsetAPI_ThruSections ts(true, false, 1.0e-4);
    ts.AddWire(make_rect_wire(0.0, 2.0, 2.0));
    ts.AddWire(make_rect_wire(4.0, 3.0, 1.5));
    ts.AddWire(make_rect_wire(8.0, 1.0, 1.0));
    ts.Build();
    out.case_(shape_json("thru_smooth_solid_3rects", "thru_sections", ts.IsDone(),
                         ts.IsDone() ? ts.Shape() : TopoDS_Shape(),
                         static_cast<int>(ts.GetStatus()), true));
  }
  // Error cases for ThruSections
  {
    BRepOffsetAPI_ThruSections ts(false, true, 1.0e-6);
    ts.AddVertex(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 0)).Vertex());
    ts.AddVertex(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 5)).Vertex());
    ts.Build();
    out.case_(shape_json("thru_err_two_vertices", "thru_sections_err", ts.IsDone(),
                         TopoDS_Shape(), static_cast<int>(ts.GetStatus()), false));
  }
  {
    BRepOffsetAPI_ThruSections ts(false, true, 1.0e-6);
    ts.AddWire(make_rect_wire(0.0, 2.0, 2.0));
    ts.AddVertex(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 3)).Vertex());
    ts.AddWire(make_rect_wire(6.0, 2.0, 2.0));
    ts.Build();
    out.case_(shape_json("thru_err_middle_vertex", "thru_sections_err", ts.IsDone(),
                         TopoDS_Shape(), static_cast<int>(ts.GetStatus()), false));
  }

  // -------------------------------------------------------------------------
  // 4. BRepOffsetAPI_MakePipe
  // -------------------------------------------------------------------------
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5);
    BRepOffsetAPI_MakePipe mp(spine, prof, GeomFill_IsCorrectedFrenet, false);
    out.case_(shape_json("pipe_line_circle_corr_frenet", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5);
    BRepOffsetAPI_MakePipe mp(spine, prof, GeomFill_IsFrenet, false);
    out.case_(shape_json("pipe_line_circle_frenet", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5);
    BRepOffsetAPI_MakePipe mp(spine, prof, GeomFill_IsDiscreteTrihedron, false);
    out.case_(shape_json("pipe_line_circle_discrete", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Face prof = BRepBuilderAPI_MakeFace(make_rect_wire(0.0, 1.5, 1.0), true).Face();
    BRepOffsetAPI_MakePipe mp(spine, prof);
    out.case_(shape_json("pipe_line_face_solid", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(5, 0, 0), gp_Dir(0, 1, 0)), 1.0);
    BRepOffsetAPI_MakePipe mp(spine, prof, GeomFill_IsCorrectedFrenet, false);
    out.case_(shape_json("pipe_arc_circle_corr_frenet", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(5, 0, 0), gp_Dir(0, 1, 0)), 1.0);
    BRepOffsetAPI_MakePipe mp(spine, prof, GeomFill_IsFrenet, false);
    out.case_(shape_json("pipe_arc_circle_frenet", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    // Build rectangle in XZ plane at (5, 0, 0)
    BRepBuilderAPI_MakeWire mw;
    gp_Pnt q1(4.2, 0, -0.5), q2(5.8, 0, -0.5), q3(5.8, 0, 0.5), q4(4.2, 0, 0.5);
    mw.Add(BRepBuilderAPI_MakeEdge(q1, q2).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q2, q3).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q3, q4).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q4, q1).Edge());
    TopoDS_Face prof = BRepBuilderAPI_MakeFace(mw.Wire(), true).Face();
    BRepOffsetAPI_MakePipe mp(spine, prof);
    out.case_(shape_json("pipe_arc_face_solid", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 8));
    TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(gp_Pnt(2, 0, 0)).Vertex();
    BRepOffsetAPI_MakePipe mp(spine, v);
    out.case_(shape_json("pipe_line_vertex", "make_pipe", mp.IsDone(),
                         mp.IsDone() ? mp.Shape() : TopoDS_Shape(), 0, true));
  }
  {
    bool caught = false;
    try {
      TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 5));
      TopoDS_Shape box = BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Solid();
      BRepOffsetAPI_MakePipe mp(spine, box);
      (void)mp;
    } catch (const Standard_Failure&) {
      caught = true;
    }
    out.case_("{\"name\":\"pipe_err_solid_profile\",\"kind\":\"make_pipe_err\",\"ok\":"
              + std::string(caught ? "false" : "true") + ",\"caught\":"
              + std::string(caught ? "true" : "false") + "}");
  }

  // -------------------------------------------------------------------------
  // 5. BRepOffsetAPI_MakePipeShell
  // -------------------------------------------------------------------------
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(5, 0, 0), gp_Dir(0, 1, 0)), 1.0);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.SetMode(false); // CorrectedFrenet
    ps.Add(prof, false, false);
    ps.Build();
    out.case_(shape_json("pipeshell_arc_corr_frenet_shell", "make_pipe_shell", ps.IsDone(),
                         ps.IsDone() ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_arc_corr_frenet_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(5, 0, 0), gp_Dir(0, 1, 0)), 1.0);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.SetMode(true); // Frenet
    ps.Add(prof, false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_arc_frenet_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    BRepBuilderAPI_MakeWire mw;
    gp_Pnt q1(4.2, 0, -0.5), q2(5.8, 0, -0.5), q3(5.8, 0, 0.5), q4(4.2, 0, 0.5);
    mw.Add(BRepBuilderAPI_MakeEdge(q1, q2).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q2, q3).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q3, q4).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q4, q1).Edge());
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.SetMode(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0))); // Fixed
    ps.Add(mw.Wire(), false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_arc_fixed_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_arc_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0, 0.0, M_PI / 2.0);
    BRepBuilderAPI_MakeWire mw;
    gp_Pnt q1(4.2, 0, -0.5), q2(5.8, 0, -0.5), q3(5.8, 0, 0.5), q4(4.2, 0, 0.5);
    mw.Add(BRepBuilderAPI_MakeEdge(q1, q2).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q2, q3).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q3, q4).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(q4, q1).Edge());
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.SetMode(gp_Dir(0, 0, 1)); // ConstantBiNormal
    ps.Add(mw.Wire(), false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_arc_binormal_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Wire w1 = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0);
    TopoDS_Wire w2 = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 10), gp_Dir(0, 0, 1)), 1.0);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.Add(w1, false, false);
    ps.Add(w2, false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_multisec_2circles_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 10));
    TopoDS_Wire w1 = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.0);
    TopoDS_Wire w2 = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 5), gp_Dir(0, 0, 1)), 2.0);
    TopoDS_Wire w3 = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 10), gp_Dir(0, 0, 1)), 0.5);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.Add(w1, false, false);
    ps.Add(w2, false, false);
    ps.Add(w3, false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_multisec_3circles_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 8));
    TopoDS_Wire prof = make_circle_wire(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.0);
    occ::handle<Law_Linear> law = new Law_Linear();
    law->Set(0.0, 1.0, 8.0, 2.0);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.SetLaw(prof, law, false, false);
    ps.Build();
    bool ms_ok = ps.IsDone() && ps.MakeSolid();
    out.case_(shape_json("pipeshell_law_linear_solid", "make_pipe_shell", ms_ok,
                         ms_ok ? ps.Shape() : TopoDS_Shape(),
                         static_cast<int>(ps.GetStatus()), true));
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 8));
    TopoDS_Wire prof = make_rect_wire(0.0, 1.0, 1.0);
    BRepOffsetAPI_MakePipeShell ps(spine);
    ps.Add(prof, false, false);
    NCollection_List<TopoDS_Shape> sim;
    ps.Simulate(5, sim);
    out.case_("{\"name\":\"pipeshell_simulate_5\",\"kind\":\"pipeshell_simulate\",\"ok\":true,\"nb_sections\":"
              + std::to_string(sim.Extent()) + "}");
  }
  {
    TopoDS_Wire spine = make_line_wire(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 5));
    BRepOffsetAPI_MakePipeShell ps(spine);
    out.case_("{\"name\":\"pipeshell_err_empty\",\"kind\":\"pipeshell_err\",\"ok\":"
              + std::string(ps.IsReady() ? "true" : "false") + "}");
  }

  out.end();
  return 0;
}
