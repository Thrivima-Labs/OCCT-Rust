// Shared by the BRepFeat oracles (feat_*.cpp): shape counts, .brep text, profile faces, face picking, and the
// JSON record of a feature's result.
#pragma once
#include "oracle.hxx"

#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

#include <cmath>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

static oracle::Out out;

static int count(const TopoDS_Shape &s, TopAbs_ShapeEnum t) {
  if (s.IsNull()) return 0;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static std::string brep_text(const TopoDS_Shape &s) {
  if (s.IsNull()) return "";
  std::ostringstream oss;
  BRepTools::Write(s, oss, false, false, TopTools_FormatVersion_VERSION_3);
  std::string r;
  for (char c : oss.str()) {
    if (c == '\\') r += "\\\\";
    else if (c == '"') r += "\\\"";
    else if (c == '\n') r += "\\n";
    else if (c == '\r') r += "\\r";
    else if (c == '\t') r += "\\t";
    else r += c;
  }
  return r;
}

static TopoDS_Face plane_face(const gp_Pnt &o, const gp_Dir &n, const TopoDS_Wire &w) {
  return BRepBuilderAPI_MakeFace(gp_Pln(o, n), w, true).Face();
}

static TopoDS_Face polygon(const std::vector<gp_Pnt> &pts, const gp_Dir &n) {
  BRepBuilderAPI_MakePolygon mp;
  for (auto &p : pts) mp.Add(p);
  mp.Close();
  return plane_face(pts[0], n, mp.Wire());
}

static TopoDS_Face disk(const gp_Pnt &c, const gp_Dir &n, double r) {
  TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(c, n), r)).Edge();
  return plane_face(c, n, BRepBuilderAPI_MakeWire(e).Wire());
}

static std::vector<TopoDS_Face> faces(const TopoDS_Shape &s, const std::function<bool(const TopoDS_Face &)> &keep) {
  std::vector<TopoDS_Face> v;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    if (keep(TopoDS::Face(e.Current()))) v.push_back(TopoDS::Face(e.Current()));
  return v;
}

static TopoDS_Shape compound(const std::vector<TopoDS_Face> &fs) {
  BRep_Builder b;
  TopoDS_Compound c;
  b.MakeCompound(c);
  for (auto &f : fs) b.Add(c, f);
  return c;
}

// A planar face whose vertices all have coordinate `k` (0 x, 1 y, 2 z) equal to `v`.
static bool flat_at(const TopoDS_Face &f, int k, double v) {
  if (BRepAdaptor_Surface(f).GetType() != GeomAbs_Plane) return false;
  for (TopExp_Explorer e(f, TopAbs_VERTEX); e.More(); e.Next()) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(e.Current()));
    if (std::fabs(p.Coord(k + 1) - v) > 1e-9) return false;
  }
  return true;
}

static void emit(const std::string &name, const std::function<void(std::string &)> &run) {
  std::string s = "{\"name\":" + oracle::str(name) + ",";
  try {
    run(s);
  } catch (Standard_Failure &) {
    s += "\"e\":1}";
  }
  out.case_(s);
}

// The record of a feature: done, Form's status, counts, validity, volume, area, FirstShape / LastShape, .brep.
template <typename Feat> static void result(std::string &s, Feat &mp) {
  const TopoDS_Shape &r = mp.IsDone() ? mp.Shape() : TopoDS_Shape();
  bool valid = false;
  double vol = 0, area = 0;
  if (!r.IsNull()) {
    valid = BRepCheck_Analyzer(r).IsValid();
    GProp_GProps gv, ga;
    BRepGProp::VolumeProperties(r, gv);
    BRepGProp::SurfaceProperties(r, ga);
    vol = gv.Mass();
    area = ga.Mass();
  }
  s += "\"done\":" + std::to_string(mp.IsDone() ? 1 : 0) + ",\"status\":" + std::to_string((int)mp.CurrentStatusError()) +
       ",\"solids\":" + std::to_string(count(r, TopAbs_SOLID)) + ",\"shells\":" + std::to_string(count(r, TopAbs_SHELL)) +
       ",\"faces\":" + std::to_string(count(r, TopAbs_FACE)) + ",\"edges\":" + std::to_string(count(r, TopAbs_EDGE)) +
       ",\"verts\":" + std::to_string(count(r, TopAbs_VERTEX)) + ",\"valid\":" + std::to_string(valid ? 1 : 0) +
       ",\"vol\":" + oracle::num(vol) + ",\"area\":" + oracle::num(area) +
       ",\"first\":" + std::to_string(mp.IsDone() ? mp.FirstShape().Extent() : 0) +
       ",\"last\":" + std::to_string(mp.IsDone() ? mp.LastShape().Extent() : 0) + ",\"brep\":\"" + brep_text(r) + "\"}";
}

