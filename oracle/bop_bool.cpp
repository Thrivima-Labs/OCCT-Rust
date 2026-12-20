// Oracle for OCCT 8.0.2 TKBO/{BOPAlgo,BRepAlgoAPI} full Booleans + History maps.
// Always uses SetRunParallel(false) for determinism.
// Prints JSON goldens to stdout.
#include "oracle.hxx"

#include <BOPAlgo_BOP.hxx>
#include <BOPAlgo_Builder.hxx>
#include <BOPAlgo_CellsBuilder.hxx>
#include <BOPAlgo_Operation.hxx>
#include <BOPAlgo_Section.hxx>
#include <BOPAlgo_Splitter.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRepTools_History.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>

#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

static int count_shapes(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  if (s.IsNull()) return 0;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 32);
  for (char c : s) {
    switch (c) {
      case '\\': out += "\\\\"; break;
      case '"': out += "\\\""; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default: out.push_back(c); break;
    }
  }
  return out;
}

static std::string shape_to_brep(const TopoDS_Shape& s) {
  if (s.IsNull()) return "";
  std::ostringstream oss;
  BRepTools::Write(s, oss, false, false, TopTools_FormatVersion_VERSION_3);
  return oss.str();
}

struct HistSummary {
  int vert_mod = 0, vert_gen = 0, vert_del = 0;
  int edge_mod = 0, edge_gen = 0, edge_del = 0;
  int face_mod = 0, face_gen = 0, face_del = 0;
  int solid_mod = 0, solid_gen = 0, solid_del = 0;
  std::vector<int> face_mod_counts;
  std::vector<int> face_gen_counts;
  std::vector<int> face_del_flags;
};

static HistSummary summarize_history(const std::vector<TopoDS_Shape>& inputs,
                                     const occ::handle<BRepTools_History>& h) {
  HistSummary hs;
  if (h.IsNull()) return hs;
  const TopAbs_ShapeEnum types[4] = {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID};
  for (const auto& inp : inputs) {
    if (inp.IsNull()) continue;
    for (int ti = 0; ti < 4; ++ti) {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
      TopExp::MapShapes(inp, types[ti], m);
      for (int i = 1; i <= m.Extent(); ++i) {
        const TopoDS_Shape& sub = m(i);
        int nm = h->Modified(sub).Extent();
        int ng = h->Generated(sub).Extent();
        int nd = h->IsRemoved(sub) ? 1 : 0;
        switch (ti) {
          case 0: hs.vert_mod += nm; hs.vert_gen += ng; hs.vert_del += nd; break;
          case 1: hs.edge_mod += nm; hs.edge_gen += ng; hs.edge_del += nd; break;
          case 2:
            hs.face_mod += nm; hs.face_gen += ng; hs.face_del += nd;
            hs.face_mod_counts.push_back(nm);
            hs.face_gen_counts.push_back(ng);
            hs.face_del_flags.push_back(nd);
            break;
          case 3: hs.solid_mod += nm; hs.solid_gen += ng; hs.solid_del += nd; break;
        }
      }
    }
  }
  return hs;
}

static void emit_int_vec(const std::vector<int>& v) {
  std::cout << '[';
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) std::cout << ',';
    std::cout << v[i];
  }
  std::cout << ']';
}

static bool g_first = true;

static void emit_result(const std::string& name,
                        const std::string& op,
                        bool has_errors,
                        bool has_warnings,
                        const TopoDS_Shape& res,
                        const std::vector<TopoDS_Shape>& inputs,
                        const occ::handle<BRepTools_History>& hist,
                        bool emit_brep) {
  if (!g_first) std::cout << ",\n";
  g_first = false;

  int n_solids = count_shapes(res, TopAbs_SOLID);
  int n_shells = count_shapes(res, TopAbs_SHELL);
  int n_faces = count_shapes(res, TopAbs_FACE);
  int n_edges = count_shapes(res, TopAbs_EDGE);
  int n_verts = count_shapes(res, TopAbs_VERTEX);

  double vol = 0.0, area = 0.0, length = 0.0;
  bool valid = false;
  if (!res.IsNull()) {
    if (n_solids > 0) {
      GProp_GProps gp;
      BRepGProp::VolumeProperties(res, gp);
      vol = gp.Mass();
    }
    if (n_faces > 0) {
      GProp_GProps gp;
      BRepGProp::SurfaceProperties(res, gp);
      area = gp.Mass();
    }
    if (n_edges > 0) {
      GProp_GProps gp;
      BRepGProp::LinearProperties(res, gp);
      length = gp.Mass();
    }
    BRepCheck_Analyzer chk(res);
    valid = chk.IsValid();
  }

  HistSummary hs = summarize_history(inputs, hist);

  std::cout << "  {\"name\":\"" << name << "\",\"op\":\"" << op
            << "\",\"err\":" << (has_errors ? "true" : "false")
            << ",\"warn\":" << (has_warnings ? "true" : "false")
            << ",\"solids\":" << n_solids
            << ",\"shells\":" << n_shells
            << ",\"faces\":" << n_faces
            << ",\"edges\":" << n_edges
            << ",\"verts\":" << n_verts
            << ",\"valid\":" << (valid ? "true" : "false")
            << ",\"vol\":" << oracle::num(vol)
            << ",\"area\":" << oracle::num(area)
            << ",\"len\":" << oracle::num(length) << ",\"hist\":{\"vm\":" << hs.vert_mod << ",\"vg\":" << hs.vert_gen
            << ",\"vd\":" << hs.vert_del << ",\"em\":" << hs.edge_mod
            << ",\"eg\":" << hs.edge_gen << ",\"ed\":" << hs.edge_del
            << ",\"fm\":" << hs.face_mod << ",\"fg\":" << hs.face_gen
            << ",\"fd\":" << hs.face_del << ",\"sm\":" << hs.solid_mod
            << ",\"sg\":" << hs.solid_gen << ",\"sd\":" << hs.solid_del
            << ",\"fmc\":";
  emit_int_vec(hs.face_mod_counts);
  std::cout << ",\"fgc\":";
  emit_int_vec(hs.face_gen_counts);
  std::cout << ",\"fdf\":";
  emit_int_vec(hs.face_del_flags);
  std::cout << "}";
  if (emit_brep && !res.IsNull()) {
    std::cout << ",\"brep\":\"" << json_escape(shape_to_brep(res)) << "\"";
  }
  std::cout << "}";
}

static void run_bop(const std::string& name,
                    const std::string& op_name,
                    BOPAlgo_Operation op,
                    const std::vector<TopoDS_Shape>& objs,
                    const std::vector<TopoDS_Shape>& tools,
                    bool emit_brep = false) {
  BOPAlgo_BOP bop;
  bop.SetRunParallel(false);
  bop.SetOperation(op);
  NCollection_List<TopoDS_Shape> lo, lt;
  for (const auto& s : objs) lo.Append(s);
  for (const auto& s : tools) lt.Append(s);
  bop.SetArguments(lo);
  bop.SetTools(lt);
  bop.Perform();
  std::vector<TopoDS_Shape> all = objs;
  all.insert(all.end(), tools.begin(), tools.end());
  emit_result(name, op_name, bop.HasErrors(), bop.HasWarnings(), bop.Shape(), all, bop.History(),
              emit_brep);
}

static void run_section(const std::string& name,
                        const TopoDS_Shape& s1,
                        const TopoDS_Shape& s2,
                        bool emit_brep = false) {
  BOPAlgo_Section sec;
  sec.SetRunParallel(false);
  sec.AddArgument(s1);
  sec.AddArgument(s2);
  sec.Perform();
  emit_result(name, "section", sec.HasErrors(), sec.HasWarnings(), sec.Shape(), {s1, s2},
              sec.History(), emit_brep);
}

static void run_splitter(const std::string& name,
                         const TopoDS_Shape& s1,
                         const TopoDS_Shape& s2,
                         bool emit_brep = false) {
  BOPAlgo_Splitter sp;
  sp.SetRunParallel(false);
  sp.AddArgument(s1);
  sp.AddTool(s2);
  sp.Perform();
  emit_result(name, "splitter", sp.HasErrors(), sp.HasWarnings(), sp.Shape(), {s1, s2},
              sp.History(), emit_brep);
}

static void run_all_ops(const std::string& prefix,
                        const TopoDS_Shape& s1,
                        const TopoDS_Shape& s2,
                        bool emit_brep = false) {
  run_bop(prefix + "_fuse", "fuse", BOPAlgo_FUSE, {s1}, {s2}, emit_brep);
  run_bop(prefix + "_cut", "cut", BOPAlgo_CUT, {s1}, {s2}, emit_brep);
  run_bop(prefix + "_common", "common", BOPAlgo_COMMON, {s1}, {s2}, emit_brep);
  run_section(prefix + "_section", s1, s2, false);
  run_splitter(prefix + "_splitter", s1, s2, false);
}

static void run_gf_and_cells(const TopoDS_Shape& b1, const TopoDS_Shape& b2) {
  {
    BOPAlgo_Builder gf;
    gf.SetRunParallel(false);
    gf.AddArgument(b1);
    gf.AddArgument(b2);
    gf.Perform();
    emit_result("box_box_gf", "gf", gf.HasErrors(), gf.HasWarnings(), gf.Shape(), {b1, b2},
                gf.History(), false);
  }
  {
    BOPAlgo_CellsBuilder cb;
    cb.SetRunParallel(false);
    cb.AddArgument(b1);
    cb.AddArgument(b2);
    cb.Perform();
    NCollection_List<TopoDS_Shape> take, avoid;
    take.Append(b1);
    take.Append(b2);
    cb.AddToResult(take, avoid, 1, true);
    emit_result("box_box_cells_common", "cells_common", cb.HasErrors(), cb.HasWarnings(),
                cb.Shape(), {b1, b2}, cb.History(), false);
  }
  {
    BOPAlgo_CellsBuilder cb;
    cb.SetRunParallel(false);
    cb.AddArgument(b1);
    cb.AddArgument(b2);
    cb.Perform();
    NCollection_List<TopoDS_Shape> take, avoid;
    take.Append(b1);
    avoid.Append(b2);
    cb.AddToResult(take, avoid, 0, false);
    emit_result("box_box_cells_cut", "cells_cut", cb.HasErrors(), cb.HasWarnings(), cb.Shape(),
                {b1, b2}, cb.History(), false);
  }
}

int main() {
  std::cout << "{\"cases\":[\n";

  // 1. Overlapping boxes
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(5, 5, 5), 10.0, 10.0, 10.0).Shape();
  run_all_ops("box_overlap", b1, b2, true);

  // 2. Partial-overlap boxes
  TopoDS_Shape bp2 = BRepPrimAPI_MakeBox(gp_Pnt(6, 0, 0), 8.0, 10.0, 10.0).Shape();
  run_all_ops("box_partial", b1, bp2, true);

  // 3. Coincident-face boxes (share x=10 face exactly)
  TopoDS_Shape bc2 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10.0, 10.0, 10.0).Shape();
  run_all_ops("box_coincident", b1, bc2, true);

  // 4. Cylinder through box (through-hole Cut)
  TopoDS_Shape box_h = BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape cyl_h = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -2), gp_Dir(0, 0, 1)), 2.5, 14.0).Shape();
  run_all_ops("cyl_through_box", box_h, cyl_h, true);

  // 5. Cylinder fused to box (boss Fuse)
  TopoDS_Shape cyl_boss = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 10), gp_Dir(0, 0, 1)), 2.5, 6.0).Shape();
  run_all_ops("cyl_boss_box", box_h, cyl_boss, false);

  // 6. Sphere-cone
  TopoDS_Shape sph = BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 5.0).Shape();
  TopoDS_Shape cone = BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, -6), gp_Dir(0, 0, 1)), 4.0, 1.0, 12.0).Shape();
  run_all_ops("sphere_cone", sph, cone, true);

  // 7. Box-sphere
  TopoDS_Shape sph2 = BRepPrimAPI_MakeSphere(gp_Pnt(5, 5, 5), 6.0).Shape();
  run_all_ops("box_sphere", b1, sph2, true);

  // 8. Rotated cylinder cutting box
  gp_Trsf rot;
  rot.SetRotation(gp_Ax1(gp_Pnt(0, 0, 5), gp_Dir(0, 1, 0)), 0.7);
  TopoDS_Shape cyl_r0 = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -3), gp_Dir(0, 0, 1)), 2.0, 16.0).Shape();
  TopoDS_Shape cyl_rot = BRepBuilderAPI_Transform(cyl_r0, rot, true).Shape();
  run_bop("rot_cyl_box_cut", "cut", BOPAlgo_CUT, {box_h}, {cyl_rot}, true);
  run_bop("rot_cyl_box_fuse", "fuse", BOPAlgo_FUSE, {box_h}, {cyl_rot}, false);
  run_bop("rot_cyl_box_common", "common", BOPAlgo_COMMON, {box_h}, {cyl_rot}, false);

  // 9. Disjoint boxes
  TopoDS_Shape bd2 = BRepPrimAPI_MakeBox(gp_Pnt(20, 0, 0), 5.0, 5.0, 5.0).Shape();
  run_all_ops("disjoint", b1, bd2, true);

  // 10. Multi-argument solids (3 boxes fused / cut)
  TopoDS_Shape mb1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape mb2 = BRepPrimAPI_MakeBox(gp_Pnt(5, 0, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape mb3 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10.0, 10.0, 10.0).Shape();
  run_bop("three_boxes_fuse", "fuse", BOPAlgo_FUSE, {mb1, mb2}, {mb3}, false);
  run_bop("three_boxes_cut", "cut", BOPAlgo_CUT, {mb1}, {mb2, mb3}, false);

  // 11. General Fuse & CellsBuilder
  run_gf_and_cells(b1, b2);

  // 12. Error cases
  {
    BOPAlgo_BOP bop;
    bop.SetRunParallel(false);
    bop.SetOperation(BOPAlgo_FUSE);
    bop.Perform();
    emit_result("err_too_few_args", "error", bop.HasErrors(), bop.HasWarnings(), bop.Shape(), {},
                bop.History(), false);
  }
  {
    BOPAlgo_BOP bop;
    bop.SetRunParallel(false);
    bop.SetOperation(BOPAlgo_UNKNOWN);
    bop.AddArgument(b1);
    bop.AddTool(b2);
    bop.Perform();
    emit_result("err_unknown_op", "error", bop.HasErrors(), bop.HasWarnings(), bop.Shape(), {},
                bop.History(), false);
  }
  {
    BOPAlgo_BOP bop;
    bop.SetRunParallel(false);
    bop.SetOperation(BOPAlgo_FUSE);
    TopoDS_Shape null_s;
    bop.AddArgument(b1);
    bop.AddTool(null_s);
    bop.Perform();
    emit_result("err_null_input", "error", bop.HasErrors(), bop.HasWarnings(), bop.Shape(), {},
                bop.History(), false);
  }
  {
    TopoDS_Shape face = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 5), gp_Dir(0, 0, 1)), 0, 10, 0, 10).Shape();
    BOPAlgo_BOP bop;
    bop.SetRunParallel(false);
    bop.SetOperation(BOPAlgo_FUSE);
    bop.AddArgument(b1);
    bop.AddTool(face);
    bop.Perform();
    emit_result("err_bop_not_allowed", "error", bop.HasErrors(), bop.HasWarnings(), bop.Shape(), {},
                bop.History(), false);
  }

  std::cout << "\n]}\n";
  return 0;
}
