// Oracle for OCCT 8.0.2 TKFillet/{BRepFilletAPI, ChFi3d} solid fillets & chamfers.
// Compares topology counts, validity, volume, surface area, COM, history maps,
// error cases, and full BRepTools::Write v3 geometry.
#include "oracle.hxx"

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepTools.hxx>
#include <ChFi3d_FilletShape.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <Standard_Failure.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRep_Tool.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
using EdgeFaceMap = NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>;

static int count_shapes(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  if (s.IsNull()) return 0;
  ShapeMap m;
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

static std::string emit_int_arr(const std::vector<int>& v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) s += ",";
    s += std::to_string(v[i]);
  }
  return s + "]";
}

template <typename Mk>
static std::string record_result(const std::string& op,
                                 const std::string& name,
                                 const TopoDS_Shape& input,
                                 Mk& mk,
                                 bool emit_brep = true) {
  std::ostringstream os;
  os << "{\"op\":" << oracle::str(op) << ",\"name\":" << oracle::str(name);
  bool ok = false;
  try {
    mk.Build();
    ok = mk.IsDone() && !mk.Shape().IsNull();
  } catch (const Standard_Failure&) {
    ok = false;
  } catch (...) {
    ok = false;
  }
  if (!ok) {
    os << ",\"ok\":false,\"e\":1}";
    return os.str();
  }

  const TopoDS_Shape& res = mk.Shape();
  std::vector<int> counts = {
      count_shapes(res, TopAbs_SOLID),
      count_shapes(res, TopAbs_SHELL),
      count_shapes(res, TopAbs_FACE),
      count_shapes(res, TopAbs_WIRE),
      count_shapes(res, TopAbs_EDGE),
      count_shapes(res, TopAbs_VERTEX),
  };

  bool valid = false;
  try {
    BRepCheck_Analyzer ana(res);
    valid = ana.IsValid();
  } catch (...) {
    valid = false;
  }

  double vol = 0.0, area = 0.0;
  gp_Pnt com(0, 0, 0);
  try {
    GProp_GProps vg, sg;
    BRepGProp::VolumeProperties(res, vg);
    BRepGProp::SurfaceProperties(res, sg);
    vol = vg.Mass();
    area = sg.Mass();
    com = vg.CentreOfMass();
  } catch (...) {
  }

  // History summary over input edges & faces
  int e_mod = 0, e_gen = 0, e_del = 0;
  int f_mod = 0, f_gen = 0, f_del = 0;
  try {
    ShapeMap edges;
    TopExp::MapShapes(input, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Shape& e = edges(i);
      e_mod += mk.Modified(e).Extent();
      e_gen += mk.Generated(e).Extent();
      if (mk.IsDeleted(e)) ++e_del;
    }
    ShapeMap faces;
    TopExp::MapShapes(input, TopAbs_FACE, faces);
    for (int i = 1; i <= faces.Extent(); ++i) {
      const TopoDS_Shape& f = faces(i);
      f_mod += mk.Modified(f).Extent();
      f_gen += mk.Generated(f).Extent();
      if (mk.IsDeleted(f)) ++f_del;
    }
  } catch (...) {
  }

  os << ",\"ok\":true"
     << ",\"valid\":" << (valid ? "true" : "false")
     << ",\"counts\":" << emit_int_arr(counts)
     << ",\"volume\":" << oracle::num(vol)
     << ",\"area\":" << oracle::num(area)
     << ",\"com\":" << oracle::arr({com.X(), com.Y(), com.Z()})
     << ",\"history\":{\"e_mod\":" << e_mod << ",\"e_gen\":" << e_gen << ",\"e_del\":" << e_del
     << ",\"f_mod\":" << f_mod << ",\"f_gen\":" << f_gen << ",\"f_del\":" << f_del << "}";
  if (emit_brep) {
    os << ",\"brep\":" << oracle::str(json_escape(shape_to_brep(res)));
  }
  os << "}";
  return os.str();
}

static bool edge_has_vertex(const TopoDS_Edge& e, const gp_Pnt& target, double tol = 1e-6) {
  TopoDS_Vertex v1, v2;
  TopExp::Vertices(e, v1, v2);
  if (v1.IsNull() || v2.IsNull()) return false;
  return BRep_Tool::Pnt(v1).Distance(target) < tol || BRep_Tool::Pnt(v2).Distance(target) < tol;
}

static bool edge_connects(const TopoDS_Edge& e, const gp_Pnt& a, const gp_Pnt& b, double tol = 1e-6) {
  TopoDS_Vertex v1, v2;
  TopExp::Vertices(e, v1, v2);
  if (v1.IsNull() || v2.IsNull()) return false;
  gp_Pnt p1 = BRep_Tool::Pnt(v1);
  gp_Pnt p2 = BRep_Tool::Pnt(v2);
  return (p1.Distance(a) < tol && p2.Distance(b) < tol) ||
         (p1.Distance(b) < tol && p2.Distance(a) < tol);
}

static TopoDS_Edge find_edge_between(const TopoDS_Shape& s, const gp_Pnt& a, const gp_Pnt& b) {
  ShapeMap edges;
  TopExp::MapShapes(s, TopAbs_EDGE, edges);
  for (int i = 1; i <= edges.Extent(); ++i) {
    const TopoDS_Edge& e = TopoDS::Edge(edges(i));
    if (edge_connects(e, a, b)) return e;
  }
  return TopoDS_Edge();
}

static std::vector<TopoDS_Edge> find_edges_at(const TopoDS_Shape& s, const gp_Pnt& v) {
  std::vector<TopoDS_Edge> res;
  ShapeMap edges;
  TopExp::MapShapes(s, TopAbs_EDGE, edges);
  for (int i = 1; i <= edges.Extent(); ++i) {
    const TopoDS_Edge& e = TopoDS::Edge(edges(i));
    if (edge_has_vertex(e, v)) res.push_back(e);
  }
  return res;
}

static TopoDS_Face find_face_normal_z(const TopoDS_Shape& s, double zval) {
  ShapeMap faces;
  TopExp::MapShapes(s, TopAbs_FACE, faces);
  for (int i = 1; i <= faces.Extent(); ++i) {
    const TopoDS_Face& f = TopoDS::Face(faces(i));
    ShapeMap verts;
    TopExp::MapShapes(f, TopAbs_VERTEX, verts);
    bool all_z = verts.Extent() > 0;
    for (int j = 1; j <= verts.Extent(); ++j) {
      if (std::abs(BRep_Tool::Pnt(TopoDS::Vertex(verts(j))).Z() - zval) > 1e-6) {
        all_z = false;
        break;
      }
    }
    if (all_z) return f;
  }
  return TopoDS_Face();
}

static TopoDS_Face first_adj_face(const TopoDS_Shape& s, const TopoDS_Edge& e) {
  EdgeFaceMap ef;
  TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, ef);
  const auto& list = ef.FindFromKey(e);
  return TopoDS::Face(list.First());
}

int main() {
  oracle::Out out;
  out.begin("fillet");

  TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(10.0, 30.0).Shape();

  // 1. Box 1-edge fillet (edge from (0,0,0) to (10,0,0), r = 2.0)
  {
    BRepFilletAPI_MakeFillet mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    mk.Add(2.0, e);
    out.case_(record_result("fillet", "box_1edge", box, mk));
  }

  // 2. Box 2-edge chain fillet (edges meeting at (10,0,0) along X and Y)
  {
    BRepFilletAPI_MakeFillet mk(box);
    mk.Add(2.0, find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)));
    mk.Add(2.0, find_edge_between(box, gp_Pnt(10, 0, 0), gp_Pnt(10, 20, 0)));
    out.case_(record_result("fillet", "box_2edge_chain", box, mk));
  }

  // 3. Box 3-edge corner fillet (3 edges meeting at (0,0,0), r = 2.0)
  {
    BRepFilletAPI_MakeFillet mk(box);
    for (const auto& e : find_edges_at(box, gp_Pnt(0, 0, 0))) {
      mk.Add(2.0, e);
    }
    out.case_(record_result("fillet", "box_3edge_corner", box, mk));
  }

  // 4. Box top face edges fillet (4 edges on z = 30, r = 2.0)
  {
    BRepFilletAPI_MakeFillet mk(box);
    TopoDS_Face top = find_face_normal_z(box, 30.0);
    ShapeMap edges;
    TopExp::MapShapes(top, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      mk.Add(2.0, TopoDS::Edge(edges(i)));
    }
    out.case_(record_result("fillet", "box_top_face", box, mk));
  }

  // 5. Box all 12 edges fillet (r = 1.5)
  {
    BRepFilletAPI_MakeFillet mk(box);
    ShapeMap edges;
    TopExp::MapShapes(box, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      mk.Add(1.5, TopoDS::Edge(edges(i)));
    }
    out.case_(record_result("fillet", "box_all_12", box, mk));
  }

  // 6. Cylinder top rim fillet (r = 2.0)
  {
    BRepFilletAPI_MakeFillet mk(cyl);
    TopoDS_Face top = find_face_normal_z(cyl, 30.0);
    ShapeMap edges;
    TopExp::MapShapes(top, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Edge& e = TopoDS::Edge(edges(i));
      if (!BRep_Tool::Degenerated(e)) mk.Add(2.0, e);
    }
    out.case_(record_result("fillet", "cyl_top_rim", cyl, mk));
  }

  // 7. Cylinder both rims fillet (r = 2.0)
  {
    BRepFilletAPI_MakeFillet mk(cyl);
    for (double zv : {0.0, 30.0}) {
      TopoDS_Face f = find_face_normal_z(cyl, zv);
      ShapeMap edges;
      TopExp::MapShapes(f, TopAbs_EDGE, edges);
      for (int i = 1; i <= edges.Extent(); ++i) {
        const TopoDS_Edge& e = TopoDS::Edge(edges(i));
        if (!BRep_Tool::Degenerated(e)) mk.Add(2.0, e);
      }
    }
    out.case_(record_result("fillet", "cyl_both_rims", cyl, mk));
  }

  // 8. Box + Cylinder fused concave corner fillet (r = 1.5)
  {
    TopoDS_Shape base = BRepPrimAPI_MakeBox(gp_Pnt(-10, -10, 0), gp_Pnt(10, 10, 10)).Shape();
    TopoDS_Shape boss = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 10), gp_Dir(0, 0, 1)), 5.0, 15.0).Shape();
    BRepAlgoAPI_Fuse fuse(base, boss);
    fuse.SetRunParallel(false);
    fuse.Build();
    TopoDS_Shape fused = fuse.Shape();
    BRepFilletAPI_MakeFillet mk(fused);
    ShapeMap edges;
    TopExp::MapShapes(fused, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Edge& e = TopoDS::Edge(edges(i));
      if (BRep_Tool::Degenerated(e)) continue;
      // Pick the circular edge at z == 10 with radius ~5
      double f, l;
      auto c = BRep_Tool::Curve(e, f, l);
      if (c.IsNull()) continue;
      gp_Pnt p = c->Value(0.5 * (f + l));
      double rad = std::hypot(p.X(), p.Y());
      if (std::abs(p.Z() - 10.0) < 1e-4 && std::abs(rad - 5.0) < 1e-4) {
        mk.Add(1.5, e);
      }
    }
    out.case_(record_result("fillet", "box_cyl_fused", fused, mk));
  }

  // 9. Variable-radius fillet on 1 box edge (r1 = 1.0 -> r2 = 3.0)
  {
    BRepFilletAPI_MakeFillet mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    mk.Add(1.0, 3.0, e);
    out.case_(record_result("fillet", "box_var_rad", box, mk));
  }

  // 10. Radius too big error case (r = 100.0)
  {
    BRepFilletAPI_MakeFillet mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    mk.Add(100.0, e);
    out.case_(record_result("fillet", "box_r_too_big", box, mk, false));
  }

  // 11. Chamfer box 1-edge symmetric (d = 2.0)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    mk.Add(2.0, e);
    out.case_(record_result("chamfer", "ch_box_1edge_sym", box, mk));
  }

  // 12. Chamfer box 1-edge two-distance (d1 = 1.5, d2 = 3.0)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    TopoDS_Face f = first_adj_face(box, e);
    mk.Add(1.5, 3.0, e, f);
    out.case_(record_result("chamfer", "ch_box_1edge_twodist", box, mk));
  }

  // 13. Chamfer box 1-edge distance-angle (d = 2.0, angle = pi/6)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    TopoDS_Face f = first_adj_face(box, e);
    mk.AddDA(2.0, M_PI / 6.0, e, f);
    out.case_(record_result("chamfer", "ch_box_1edge_distang", box, mk));
  }

  // 14. Chamfer box 3-edge corner symmetric (d = 2.0)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    for (const auto& e : find_edges_at(box, gp_Pnt(0, 0, 0))) {
      mk.Add(2.0, e);
    }
    out.case_(record_result("chamfer", "ch_box_3edge_corner", box, mk));
  }

  // 15. Chamfer box all 12 edges symmetric (d = 1.5)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    ShapeMap edges;
    TopExp::MapShapes(box, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      mk.Add(1.5, TopoDS::Edge(edges(i)));
    }
    out.case_(record_result("chamfer", "ch_box_all_12", box, mk));
  }

  // 16. Chamfer cylinder top rim symmetric (d = 2.0)
  {
    BRepFilletAPI_MakeChamfer mk(cyl);
    TopoDS_Face top = find_face_normal_z(cyl, 30.0);
    ShapeMap edges;
    TopExp::MapShapes(top, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Edge& e = TopoDS::Edge(edges(i));
      if (!BRep_Tool::Degenerated(e)) mk.Add(2.0, e);
    }
    out.case_(record_result("chamfer", "ch_cyl_top_rim_sym", cyl, mk));
  }

  // 17. Chamfer cylinder top rim two-distance (d1 = 1.5, d2 = 2.5)
  {
    BRepFilletAPI_MakeChamfer mk(cyl);
    TopoDS_Face top = find_face_normal_z(cyl, 30.0);
    ShapeMap edges;
    TopExp::MapShapes(top, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Edge& e = TopoDS::Edge(edges(i));
      if (!BRep_Tool::Degenerated(e)) mk.Add(1.5, 2.5, e, top);
    }
    out.case_(record_result("chamfer", "ch_cyl_top_rim_twodist", cyl, mk));
  }

  // 18. Chamfer cylinder top rim distance-angle (d = 2.0, angle = pi/6)
  {
    BRepFilletAPI_MakeChamfer mk(cyl);
    TopoDS_Face top = find_face_normal_z(cyl, 30.0);
    ShapeMap edges;
    TopExp::MapShapes(top, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
      const TopoDS_Edge& e = TopoDS::Edge(edges(i));
      if (!BRep_Tool::Degenerated(e)) mk.AddDA(2.0, M_PI / 6.0, e, top);
    }
    out.case_(record_result("chamfer", "ch_cyl_top_rim_distang", cyl, mk));
  }

  // 19. Chamfer too big error case (d = 100.0)
  {
    BRepFilletAPI_MakeChamfer mk(box);
    TopoDS_Edge e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
    mk.Add(100.0, e);
    out.case_(record_result("chamfer", "ch_box_d_too_big", box, mk, false));
  }

  out.end();
  return 0;
}
