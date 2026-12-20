// Oracle for OCCT 8.0.2 ShapeUpgrade_UnifySameDomain.
// Outputs JSON goldens to stdout. Build with ASan or -O2.
#include "oracle.hxx"

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools_History.hxx>
#include <GProp_GProps.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <sstream>
#include <string>

static int countSub(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static double shapeArea(const TopoDS_Shape& s) {
  GProp_GProps p;
  BRepGProp::SurfaceProperties(s, p);
  return p.Mass();
}

static double shapeVol(const TopoDS_Shape& s) {
  GProp_GProps p;
  BRepGProp::VolumeProperties(s, p);
  return p.Mass();
}

struct HistCounts {
  int f_mod = 0, f_rem = 0, e_mod = 0, e_rem = 0, v_mod = 0, v_rem = 0;
  int f_same = 0, e_same = 0, v_same = 0;
};

static HistCounts inspectHistory(const TopoDS_Shape& initS,
                                 const TopoDS_Shape& resS,
                                 const occ::handle<BRepTools_History>& h) {
  HistCounts c;
  if (h.IsNull()) return c;
  TopTools_IndexedMapOfShape resF, resE, resV;
  TopExp::MapShapes(resS, TopAbs_FACE, resF);
  TopExp::MapShapes(resS, TopAbs_EDGE, resE);
  TopExp::MapShapes(resS, TopAbs_VERTEX, resV);

  auto tally = [&](TopAbs_ShapeEnum t, const TopTools_IndexedMapOfShape& rm, int& mod, int& rem, int& same) {
    TopTools_IndexedMapOfShape im;
    TopExp::MapShapes(initS, t, im);
    for (int i = 1; i <= im.Extent(); ++i) {
      const TopoDS_Shape& s = im(i);
      if (rm.Contains(s)) same++;
      if (h->IsRemoved(s)) rem++;
      if (!h->Modified(s).IsEmpty()) mod++;
    }
  };
  tally(TopAbs_FACE, resF, c.f_mod, c.f_rem, c.f_same);
  tally(TopAbs_EDGE, resE, c.e_mod, c.e_rem, c.e_same);
  tally(TopAbs_VERTEX, resV, c.v_mod, c.v_rem, c.v_same);
  return c;
}

static void emitUsdCase(oracle::Out& out,
                        const std::string& name,
                        const TopoDS_Shape& initS,
                        bool unifyEdges,
                        bool unifyFaces,
                        bool concatBSplines,
                        double linTol,
                        double angTol,
                        bool allowInternal,
                        bool safeInput,
                        const TopoDS_Shape& keepShape = TopoDS_Shape()) {
  try {
    ShapeUpgrade_UnifySameDomain usd(initS, unifyEdges, unifyFaces, concatBSplines);
    usd.SetLinearTolerance(linTol);
    usd.SetAngularTolerance(angTol);
    usd.AllowInternalEdges(allowInternal);
    usd.SetSafeInputMode(safeInput);
    if (!keepShape.IsNull()) usd.KeepShape(keepShape);
    usd.Build();
    TopoDS_Shape res = usd.Shape();
    HistCounts hc = inspectHistory(initS, res, usd.History());

    std::ostringstream os;
    os << "{\"op\":\"usd\",\"name\":" << oracle::str(name)
       << ",\"unify_edges\":" << (unifyEdges ? "true" : "false")
       << ",\"unify_faces\":" << (unifyFaces ? "true" : "false")
       << ",\"concat_bsplines\":" << (concatBSplines ? "true" : "false")
       << ",\"lin_tol\":" << oracle::num(linTol)
       << ",\"ang_tol\":" << oracle::num(angTol)
       << ",\"allow_internal\":" << (allowInternal ? "true" : "false")
       << ",\"safe_input\":" << (safeInput ? "true" : "false")
       << ",\"in_f\":" << countSub(initS, TopAbs_FACE)
       << ",\"in_e\":" << countSub(initS, TopAbs_EDGE)
       << ",\"in_v\":" << countSub(initS, TopAbs_VERTEX)
       << ",\"out_f\":" << countSub(res, TopAbs_FACE)
       << ",\"out_e\":" << countSub(res, TopAbs_EDGE)
       << ",\"out_v\":" << countSub(res, TopAbs_VERTEX)
       << ",\"in_area\":" << oracle::num(shapeArea(initS))
       << ",\"out_area\":" << oracle::num(shapeArea(res))
       << ",\"in_vol\":" << oracle::num(shapeVol(initS))
       << ",\"out_vol\":" << oracle::num(shapeVol(res))
       << ",\"hist\":{\"f_mod\":" << hc.f_mod << ",\"f_rem\":" << hc.f_rem << ",\"f_same\":" << hc.f_same
       << ",\"e_mod\":" << hc.e_mod << ",\"e_rem\":" << hc.e_rem << ",\"e_same\":" << hc.e_same
       << ",\"v_mod\":" << hc.v_mod << ",\"v_rem\":" << hc.v_rem << ",\"v_same\":" << hc.v_same << "}}";
    out.case_(os.str());
  } catch (const Standard_Failure&) {
    std::ostringstream os;
    os << "{\"op\":\"usd\",\"name\":" << oracle::str(name) << ",\"e\":1}";
    out.case_(os.str());
  }
}

static TopoDS_Shape makeFusedBoxes() {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 10).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10, 10, 10).Shape();
  return BRepAlgoAPI_Fuse(b1, b2).Shape();
}

static TopoDS_Shape makeLBracket() {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 20, 5, 10).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(0, 5, 0), 5, 15, 10).Shape();
  return BRepAlgoAPI_Fuse(b1, b2).Shape();
}

static TopoDS_Shape makeSteppedBlock() {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 30, 10, 10).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 10), 20, 10, 10).Shape();
  TopoDS_Shape b3 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 20), 10, 10, 10).Shape();
  TopoDS_Shape f1 = BRepAlgoAPI_Fuse(b1, b2).Shape();
  return BRepAlgoAPI_Fuse(f1, b3).Shape();
}

static TopoDS_Shape makeCylHalves() {
  gp_Ax2 ax(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  TopoDS_Shape c1 = BRepPrimAPI_MakeCylinder(ax, 5.0, 10.0, M_PI).Shape();
  gp_Ax2 ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(-1, 0, 0));
  TopoDS_Shape c2 = BRepPrimAPI_MakeCylinder(ax2, 5.0, 10.0, M_PI).Shape();
  return BRepAlgoAPI_Fuse(c1, c2).Shape();
}

static TopoDS_Shape makeSplitEdgeBox() {
  TopoDS_Shape b = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 10).Shape();
  gp_Pln pln(gp_Pnt(5, 0, 0), gp_Dir(1, 0, 0));
  TopoDS_Shape cutFace = BRepBuilderAPI_MakeFace(pln, -20, 20, -20, 20).Shape();
  BRepAlgoAPI_Splitter splitter;
  TopTools_ListOfShape args, tools;
  args.Append(b);
  tools.Append(cutFace);
  splitter.SetArguments(args);
  splitter.SetTools(tools);
  splitter.Build();
  return splitter.Shape();
}

static TopoDS_Shape makeTiltedPlate(double tiltRad) {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 2).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10, 10, 2).Shape();
  gp_Trsf tr;
  tr.SetRotation(gp_Ax1(gp_Pnt(10, 0, 0), gp_Dir(0, 1, 0)), tiltRad);
  TopoDS_Shape b2r = BRepBuilderAPI_Transform(b2, tr, true).Shape();
  return BRepAlgoAPI_Fuse(b1, b2r).Shape();
}

static TopoDS_Shape makeOffsetStep(double zOffset) {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 5).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10, 10, 5.0 + zOffset).Shape();
  return BRepAlgoAPI_Fuse(b1, b2).Shape();
}

static TopoDS_Shape makeConcatBSplineWire() {
  NCollection_Array1<gp_Pnt> p1(1, 3), p2(1, 3);
  p1(1) = gp_Pnt(0, 0, 0); p1(2) = gp_Pnt(2, 1, 0); p1(3) = gp_Pnt(4, 0, 0);
  p2(1) = gp_Pnt(4, 0, 0); p2(2) = gp_Pnt(6, -1, 0); p2(3) = gp_Pnt(8, 0, 0);
  NCollection_Array1<double> k1(1, 2), k2(1, 2);
  k1(1) = 0; k1(2) = 1;
  k2(1) = 0; k2(2) = 1;
  NCollection_Array1<int> m1(1, 2), m2(1, 2);
  m1(1) = 3; m1(2) = 3;
  m2(1) = 3; m2(2) = 3;
  occ::handle<Geom_BSplineCurve> c1 = new Geom_BSplineCurve(p1, k1, m1, 2);
  occ::handle<Geom_BSplineCurve> c2 = new Geom_BSplineCurve(p2, k2, m2, 2);
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(c1).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(c2).Edge();
  BRepBuilderAPI_MakeWire mw(e1, e2);
  return mw.Shape();
}

int main() {
  oracle::Out out;
  out.begin("shapeupgrade_unify");

  double linDef = Precision::Confusion();
  double angDef = Precision::Angular();

  TopoDS_Shape fusedBoxes = makeFusedBoxes();
  emitUsdCase(out, "fused_boxes_default", fusedBoxes, true, true, false, linDef, angDef, false, true);
  emitUsdCase(out, "fused_boxes_faces_only", fusedBoxes, false, true, false, linDef, angDef, false, true);
  emitUsdCase(out, "fused_boxes_edges_only", fusedBoxes, true, false, false, linDef, angDef, false, true);
  emitUsdCase(out, "fused_boxes_unsafe_input", fusedBoxes, true, true, false, linDef, angDef, false, false);

  // KeepShape on one of the box edges
  TopTools_IndexedMapOfShape fbEdges;
  TopExp::MapShapes(fusedBoxes, TopAbs_EDGE, fbEdges);
  TopoDS_Shape keepE = fbEdges.Extent() >= 1 ? fbEdges(1) : TopoDS_Shape();
  emitUsdCase(out, "fused_boxes_keep_edge", fusedBoxes, true, true, false, linDef, angDef, false, true, keepE);
  emitUsdCase(out, "fused_boxes_allow_internal", fusedBoxes, true, true, false, linDef, angDef, true, true, keepE);

  TopoDS_Shape lBracket = makeLBracket();
  emitUsdCase(out, "l_bracket_default", lBracket, true, true, false, linDef, angDef, false, true);

  TopoDS_Shape stepped = makeSteppedBlock();
  emitUsdCase(out, "stepped_block_default", stepped, true, true, false, linDef, angDef, false, true);

  TopoDS_Shape cylHalves = makeCylHalves();
  emitUsdCase(out, "cyl_halves_default", cylHalves, true, true, false, linDef, angDef, false, true);

  TopoDS_Shape splitBox = makeSplitEdgeBox();
  emitUsdCase(out, "split_edge_box_default", splitBox, true, true, false, linDef, angDef, false, true);
  emitUsdCase(out, "split_edge_box_faces_only", splitBox, false, true, false, linDef, angDef, false, true);

  TopoDS_Shape tilted = makeTiltedPlate(0.01); // ~0.57 deg
  emitUsdCase(out, "tilted_plate_tight_ang", tilted, true, true, false, linDef, 1e-4, false, true);
  emitUsdCase(out, "tilted_plate_loose_ang", tilted, true, true, false, linDef, 0.05, false, true);

  TopoDS_Shape offsetStep = makeOffsetStep(0.005);
  emitUsdCase(out, "offset_step_tight_lin", offsetStep, true, true, false, 1e-5, angDef, false, true);
  emitUsdCase(out, "offset_step_loose_lin", offsetStep, true, true, false, 0.02, angDef, false, true);

  TopoDS_Shape bsplineWire = makeConcatBSplineWire();
  emitUsdCase(out, "bspline_wire_no_concat", bsplineWire, true, true, false, linDef, angDef, false, true);
  emitUsdCase(out, "bspline_wire_concat", bsplineWire, true, true, true, linDef, angDef, false, true);

  out.end();
  return 0;
}
