// Oracle for ShapeAnalysis_Wire::CheckSelfIntersectingEdge: every edge of the outer wire of planar faces bounded by
// a Bezier that loops over itself (once or twice), one that turns back without crossing, a plain arc, and random
// Beziers closed by a line. The edge's pcurve goes through Geom2dInt_GInter on the one curve.
// Case: {"name", "brep" (the face, BRepTools::Write format 3), "edges": [[result, done1, fail1, fail2, npts,
//        then per point u1, u2, x, y, z], ...]}.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Plane.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <NCollection_Sequence.hxx>
#include <ShapeAnalysis.hxx>
#include <ShapeAnalysis_Wire.hxx>
#include <ShapeExtend.hxx>
#include <Standard_Failure.hxx>
#include <NCollection_Array1.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>

#include <sstream>
#include <string>
#include <vector>

using oracle::Rng;

static oracle::Out out;

static std::string json_escape(const std::string &s) {
  std::string o;
  for (char c : s) {
    if (c == '\\') o += "\\\\";
    else if (c == '"') o += "\\\"";
    else if (c == '\n') o += "\\n";
    else if (c == '\r') o += "\\r";
    else o += c;
  }
  return o;
}

static void emit(const std::string &name, const TopoDS_Shape &made) {
  std::ostringstream os;
  BRepTools::Write(made, os, false, false, TopTools_FormatVersion_VERSION_3);
  std::string text = os.str();
  std::istringstream is(text);
  TopoDS_Shape s;
  BRep_Builder B;
  BRepTools::Read(s, is, B);
  TopoDS_Face face = TopoDS::Face(s);
  std::string r = "{\"name\":" + oracle::str(name) + ",\"brep\":" + oracle::str(json_escape(text)) + ",\"edges\":[";
  TopoDS_Wire w = ShapeAnalysis::OuterWire(face);
  ShapeAnalysis_Wire saw(w, face, 1e-6);
  for (int i = 1; i <= saw.NbEdges(); ++i) {
    NCollection_Sequence<IntRes2d_IntersectionPoint> p2;
    NCollection_Sequence<gp_Pnt> p3;
    bool res = saw.CheckSelfIntersectingEdge(i, p2, p3);
    std::vector<double> v{res ? 1.0 : 0.0, saw.LastCheckStatus(ShapeExtend_DONE1) ? 1.0 : 0.0,
                          saw.LastCheckStatus(ShapeExtend_FAIL1) ? 1.0 : 0.0,
                          saw.LastCheckStatus(ShapeExtend_FAIL2) ? 1.0 : 0.0, double(p2.Length())};
    for (int k = 1; k <= p2.Length(); ++k) {
      v.push_back(p2(k).ParamOnFirst());
      v.push_back(p2(k).ParamOnSecond());
      v.push_back(p3(k).X());
      v.push_back(p3(k).Y());
      v.push_back(p3(k).Z());
    }
    r += (i > 1 ? "," : "") + oracle::arr(v);
  }
  out.case_(r + "]}");
}

static TopoDS_Shape bezier_face(const std::vector<gp_Pnt> &pts) {
  NCollection_Array1<gp_Pnt> a(1, (int)pts.size());
  for (int i = 0; i < (int)pts.size(); ++i) a(i + 1) = pts[i];
  occ::handle<Geom_BezierCurve> c = new Geom_BezierCurve(a);
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(c).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(c->EndPoint(), c->StartPoint()).Edge();
  TopoDS_Wire w = BRepBuilderAPI_MakeWire(e1, e2).Wire();
  return BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), w).Face();
}

int main() {
  out.begin("shapeanalysis_selfedge");
  emit("looped cubic", bezier_face({gp_Pnt(0, 0, 0), gp_Pnt(8, 6, 0), gp_Pnt(-4, 6, 0), gp_Pnt(4, 0, 0)}));
  emit("twice looped quintic", bezier_face({gp_Pnt(0, 0, 0), gp_Pnt(10, 6, 0), gp_Pnt(-6, 6, 0), gp_Pnt(10, -6, 0),
                                            gp_Pnt(-6, -6, 0), gp_Pnt(4, 0, 0)}));
  emit("Bezier turning back", bezier_face({gp_Pnt(0, 0, 0), gp_Pnt(6, 4, 0), gp_Pnt(6, 8, 0), gp_Pnt(-3, 8, 0),
                                           gp_Pnt(-3, 3, 0)}));
  {
    occ::handle<Geom_TrimmedCurve> arc = GC_MakeArcOfCircle(gp_Pnt(0, 0, 0), gp_Pnt(3, 3, 0), gp_Pnt(6, 0, 0)).Value();
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(arc).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(6, 0, 0), gp_Pnt(0, 0, 0)).Edge();
    emit("arc and chord", BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e1, e2).Wire()).Face());
  }
  Rng r(0x5e1fed6e);
  for (int k = 0; k < 60; ++k) {
    int n = 4 + (int)(r.next() % 5);
    double s = (r.next() % 2) ? 1.0 : 10.0;
    std::vector<gp_Pnt> p;
    for (int i = 0; i < n; ++i) p.push_back(gp_Pnt(r.uniform(-s, s), r.uniform(-s, s), 0));
    try {
      emit("random Bezier " + std::to_string(k), bezier_face(p));
    } catch (Standard_Failure &) {
    }
  }
  out.end();
}
