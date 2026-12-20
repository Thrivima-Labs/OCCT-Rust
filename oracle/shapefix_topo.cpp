// Oracle for ShapeFix topology: Wire, Face, Shell, Solid, FixSmallSolid, Shape,
// FreeBounds, SplitCommonVertex, ComposeShell.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_HArray2.hxx>
#include <Precision.hxx>
#include <ShapeBuild_ReShape.hxx>
#include <ShapeExtend_CompositeSurface.hxx>
#include <ShapeFix_ComposeShell.hxx>
#include <ShapeFix_Face.hxx>
#include <ShapeFix_FixSmallSolid.hxx>
#include <ShapeFix_FreeBounds.hxx>
#include <ShapeFix_Shape.hxx>
#include <ShapeFix_Shell.hxx>
#include <ShapeFix_Solid.hxx>
#include <ShapeFix_SplitCommonVertex.hxx>
#include <ShapeFix_Wire.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax3.hxx>
#include <gp_Pnt.hxx>

#include <sstream>
#include <string>
#include <vector>

using oracle::Out;
using oracle::str;

static std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 16);
  for (char c : s) {
    if (c == '\\') out += "\\\\";
    else if (c == '"') out += "\\\"";
    else if (c == '\n') out += "\\n";
    else if (c == '\r') out += "\\r";
    else out += c;
  }
  return out;
}

static std::string brep_str(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return str(json_escape(os.str()));
}

static TopoDS_Shape brep_roundtrip(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  std::istringstream is(os.str());
  TopoDS_Shape out;
  BRep_Builder b;
  BRepTools::Read(out, is, b);
  return out;
}

static int count_sub(const TopoDS_Shape& s, TopAbs_ShapeEnum st) {
  int n = 0;
  for (TopExp_Explorer ex(s, st); ex.More(); ex.Next()) ++n;
  return n;
}

static void emit_wire_fix(Out& out) {
  TopoDS_Edge e0 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(2, 0, 0)).Edge();
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(2, 0, 0), gp_Pnt(2, 2, 0)).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(2, 2, 0), gp_Pnt(0, 2, 0)).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 2, 0), gp_Pnt(0, 0, 0)).Edge();
  BRep_Builder b;
  TopoDS_Wire w;
  b.MakeWire(w);
  b.Add(w, e0); b.Add(w, e2); b.Add(w, e1); b.Add(w, e3);
  w.Closed(true);

  occ::handle<Geom_Plane> pln = new Geom_Plane(gp_Ax3());
  TopoDS_Face f = BRepBuilderAPI_MakeFace(pln, -5.0, 5.0, -5.0, 5.0, Precision::Confusion()).Face();
  TopoDS_Wire w_rt = TopoDS::Wire(brep_roundtrip(w));
  TopoDS_Face f_rt = TopoDS::Face(brep_roundtrip(f));

  ShapeFix_Wire sfw(w_rt, f_rt, 1e-4);
  bool reord = sfw.FixReorder();
  bool conn = sfw.FixConnected();
  out.case_("{\"op\":\"wire_reorder\",\"wire\":" + brep_str(w_rt)
            + ",\"face\":" + brep_str(f_rt)
            + ",\"reord\":" + (reord ? "1" : "0")
            + ",\"conn\":" + (conn ? "1" : "0")
            + ",\"nb_edges\":" + std::to_string(sfw.NbEdges())
            + ",\"st_reord_done\":" + (sfw.StatusReorder(ShapeExtend_DONE) ? "1" : "0") + "}");
}

static void emit_face_fix(Out& out) {
  BRepBuilderAPI_MakePolygon poly(gp_Pnt(0, 0, 0), gp_Pnt(0, 3, 0), gp_Pnt(3, 3, 0), gp_Pnt(3, 0, 0), true);
  TopoDS_Face f = BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Ax3()), poly.Wire(), false).Face();
  TopoDS_Face f_rt = TopoDS::Face(brep_roundtrip(f));

  ShapeFix_Face sff(f_rt);
  bool orient_fixed = sff.FixOrientation();
  out.case_("{\"op\":\"face_orient\",\"brep\":" + brep_str(f_rt)
            + ",\"fixed\":" + (orient_fixed ? "1" : "0")
            + ",\"nb_wires\":" + std::to_string(count_sub(sff.Face(), TopAbs_WIRE)) + "}");

  TopoDS_Face f_empty = BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Ax3()), -1.0, 1.0, -1.0, 1.0, Precision::Confusion()).Face();
  TopoDS_Face f_e_rt = TopoDS::Face(brep_roundtrip(f_empty));
  ShapeFix_Face sff2(f_e_rt);
  sff2.FixAddNaturalBoundMode() = 1;
  bool nb_added = sff2.FixAddNaturalBound();
  out.case_("{\"op\":\"face_natural_bound\",\"brep\":" + brep_str(f_e_rt)
            + ",\"added\":" + (nb_added ? "1" : "0")
            + ",\"nb_wires\":" + std::to_string(count_sub(sff2.Face(), TopAbs_WIRE)) + "}");
}

static void emit_shell_solid_fix(Out& out) {
  TopoDS_Shape box_rt = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape());
  TopExp_Explorer exs(box_rt, TopAbs_SHELL);
  TopoDS_Shell sh = TopoDS::Shell(exs.Current());
  BRep_Builder b;
  TopoDS_Shell bad_sh;
  b.MakeShell(bad_sh);
  int fi = 0;
  for (TopExp_Explorer exf(sh, TopAbs_FACE); exf.More(); exf.Next(), ++fi) {
    TopoDS_Face f = TopoDS::Face(exf.Current());
    if (fi == 0) f.Reverse();
    b.Add(bad_sh, f);
  }
  bad_sh.Closed(true);
  TopoDS_Shell bad_sh_rt = TopoDS::Shell(brep_roundtrip(bad_sh));

  ShapeFix_Shell sfsh(bad_sh_rt);
  bool sh_fixed = sfsh.FixFaceOrientation(bad_sh_rt, true, false);
  out.case_("{\"op\":\"shell_orient\",\"brep\":" + brep_str(bad_sh_rt)
            + ",\"fixed\":" + (sh_fixed ? "1" : "0")
            + ",\"nb_shells\":" + std::to_string(sfsh.NbShells())
            + ",\"nb_faces\":" + std::to_string(count_sub(sfsh.Shape(), TopAbs_FACE)) + "}");

  TopoDS_Shell rev_sh = sh;
  rev_sh.Reverse();
  TopoDS_Shell rev_sh_rt = TopoDS::Shell(brep_roundtrip(rev_sh));
  ShapeFix_Solid sfsol;
  TopoDS_Solid sol = sfsol.SolidFromShell(rev_sh_rt);
  TopExp_Explorer ex_sol_sh(sol, TopAbs_SHELL);
  int sol_ori = ex_sol_sh.More() ? (int)ex_sol_sh.Current().Orientation() : -1;
  out.case_("{\"op\":\"solid_from_shell\",\"brep\":" + brep_str(rev_sh_rt)
            + ",\"ori\":" + std::to_string(sol_ori)
            + ",\"nb_shells\":" + std::to_string(count_sub(sol, TopAbs_SHELL)) + "}");
}

static void emit_fix_small_solid(Out& out) {
  TopoDS_Shape big = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(2, 2, 2)).Shape();
  TopoDS_Shape small = BRepPrimAPI_MakeBox(gp_Pnt(5, 0, 0), gp_Pnt(5.1, 0.1, 0.1)).Shape();
  BRep_Builder b;
  TopoDS_Compound comp;
  b.MakeCompound(comp);
  b.Add(comp, big);
  b.Add(comp, small);
  TopoDS_Shape rt = brep_roundtrip(comp);

  for (int mode = 0; mode <= 2; ++mode) {
    TopoDS_Shape c = brep_roundtrip(comp);
    ShapeFix_FixSmallSolid fss;
    fss.SetFixMode(mode);
    fss.SetVolumeThreshold(0.05);
    fss.SetWidthFactorThreshold(0.2);
    occ::handle<ShapeBuild_ReShape> ctx = new ShapeBuild_ReShape;
    TopoDS_Shape res = fss.Remove(c, ctx);
    out.case_("{\"op\":\"fix_small_solid\",\"brep\":" + brep_str(rt)
              + ",\"mode\":" + std::to_string(mode)
              + ",\"nb_solids\":" + std::to_string(count_sub(res, TopAbs_SOLID)) + "}");
  }
}

static void emit_shape_fix(Out& out) {
  std::vector<TopoDS_Shape> shapes = {
    BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape(),
    BRepPrimAPI_MakeCylinder(1.0, 3.0).Shape(),
    BRepPrimAPI_MakeSphere(1.5).Shape(),
    BRepPrimAPI_MakeTorus(3.0, 0.8).Shape(),
  };
  for (const auto& raw : shapes) {
    TopoDS_Shape s = brep_roundtrip(raw);
    ShapeFix_Shape sfs(s);
    sfs.SetPrecision(1e-5);
    sfs.Perform();
    TopoDS_Shape r = sfs.Shape();
    out.case_("{\"op\":\"shape_fix\",\"brep\":" + brep_str(s)
              + ",\"n_solids\":" + std::to_string(count_sub(r, TopAbs_SOLID))
              + ",\"n_shells\":" + std::to_string(count_sub(r, TopAbs_SHELL))
              + ",\"n_faces\":" + std::to_string(count_sub(r, TopAbs_FACE))
              + ",\"n_edges\":" + std::to_string(count_sub(r, TopAbs_EDGE))
              + ",\"n_verts\":" + std::to_string(count_sub(r, TopAbs_VERTEX)) + "}");
  }
}

static void emit_free_bounds(Out& out) {
  TopoDS_Shape box = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 2.0, 2.0).Shape());
  BRep_Builder b;
  TopoDS_Shell open_sh;
  b.MakeShell(open_sh);
  int i = 0;
  for (TopExp_Explorer exf(box, TopAbs_FACE); exf.More(); exf.Next(), ++i) {
    if (i == 0) continue;
    b.Add(open_sh, exf.Current());
  }
  TopoDS_Shape rt = brep_roundtrip(open_sh);
  ShapeFix_FreeBounds fb(rt, 1e-4, false, false);
  out.case_("{\"op\":\"free_bounds\",\"brep\":" + brep_str(rt)
            + ",\"n_closed\":" + std::to_string(count_sub(fb.GetClosedWires(), TopAbs_WIRE))
            + ",\"n_open\":" + std::to_string(count_sub(fb.GetOpenWires(), TopAbs_WIRE)) + "}");
}

static void emit_split_common_vertex(Out& out) {
  TopoDS_Vertex v_shared;
  BRep_Builder b;
  b.MakeVertex(v_shared, gp_Pnt(0, 0, 0), Precision::Confusion());
  TopoDS_Vertex v_r = BRepBuilderAPI_MakeVertex(gp_Pnt(1, 0, 0)).Vertex();
  TopoDS_Vertex v_l = BRepBuilderAPI_MakeVertex(gp_Pnt(-1, 0, 0)).Vertex();
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(v_shared, v_r).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(v_r, v_shared).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(v_shared, v_l).Edge();
  TopoDS_Edge e4 = BRepBuilderAPI_MakeEdge(v_l, v_shared).Edge();
  TopoDS_Wire w1, w2;
  b.MakeWire(w1); b.Add(w1, e1); b.Add(w1, e2);
  b.MakeWire(w2); b.Add(w2, e3); b.Add(w2, e4);
  TopoDS_Face f;
  b.MakeFace(f, new Geom_Plane(gp_Ax3()), Precision::Confusion());
  b.Add(f, w1); b.Add(f, w2);
  TopoDS_Shape rt = brep_roundtrip(f);
  int before_v = count_sub(rt, TopAbs_VERTEX);
  ShapeFix_SplitCommonVertex scv;
  scv.Init(rt);
  scv.Perform();
  TopoDS_Shape r = scv.Shape();
  out.case_("{\"op\":\"split_common_vertex\",\"brep\":" + brep_str(rt)
            + ",\"before_v\":" + std::to_string(before_v)
            + ",\"after_v\":" + std::to_string(count_sub(r, TopAbs_VERTEX)) + "}");
}

static void emit_compose_shell(Out& out) {
  occ::handle<Geom_Plane> pln = new Geom_Plane(gp_Ax3());
  occ::handle<NCollection_HArray2<occ::handle<Geom_Surface>>> grid =
    new NCollection_HArray2<occ::handle<Geom_Surface>>(1, 1, 1, 1);
  grid->SetValue(1, 1, pln);
  occ::handle<ShapeExtend_CompositeSurface> cs = new ShapeExtend_CompositeSurface(grid);
  BRepBuilderAPI_MakePolygon poly(gp_Pnt(0, 0, 0), gp_Pnt(2, 0, 0), gp_Pnt(2, 2, 0), gp_Pnt(0, 2, 0), true);
  TopoDS_Face f = BRepBuilderAPI_MakeFace(pln, poly.Wire(), true).Face();
  TopoDS_Face f_rt = TopoDS::Face(brep_roundtrip(f));

  ShapeFix_ComposeShell cs_fix;
  cs_fix.SetContext(new ShapeBuild_ReShape);
  cs_fix.Init(cs, TopLoc_Location(), f_rt, 1e-4);
  bool ok = cs_fix.Perform();
  out.case_("{\"op\":\"compose_shell\",\"brep\":" + brep_str(f_rt)
            + ",\"ok\":" + (ok ? "1" : "0")
            + ",\"n_faces\":" + std::to_string(count_sub(cs_fix.Result(), TopAbs_FACE)) + "}");
}

int main() {
  Out out;
  out.begin("shapefix_topo");
  emit_wire_fix(out);
  emit_face_fix(out);
  emit_shell_solid_fix(out);
  emit_fix_small_solid(out);
  emit_shape_fix(out);
  emit_free_bounds(out);
  emit_split_common_vertex(out);
  emit_compose_shell(out);
  out.end();
  return 0;
}
