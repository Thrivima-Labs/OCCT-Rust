// Oracle for ShapeAnalysis topology: static utils, Edge, Wire, ShapeTolerance, ShapeContents,
// Shell, FreeBounds (shared), and TransferParameters / TransferParametersProj.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_HSequence.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis.hxx>
#include <ShapeAnalysis_Edge.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeAnalysis_ShapeContents.hxx>
#include <ShapeAnalysis_ShapeTolerance.hxx>
#include <ShapeAnalysis_Shell.hxx>
#include <ShapeAnalysis_TransferParametersProj.hxx>
#include <ShapeAnalysis_Wire.hxx>
#include <ShapeExtend_WireData.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>

#include <sstream>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::Rng;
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

// Round-trip a shape through BRepTools::Write / Read so OCCT and Rust run on the
// exact same serialized doubles (BRepTools::Write formats doubles with precision 15).
static TopoDS_Shape brep_roundtrip(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  std::istringstream is(os.str());
  TopoDS_Shape out;
  BRep_Builder b;
  BRepTools::Read(out, is, b);
  return out;
}

static void emit_shape_suite(Out& out, const char* name, const TopoDS_Shape& shape) {
  // ShapeTolerance
  ShapeAnalysis_ShapeTolerance st;
  double tmin = st.Tolerance(shape, -1, TopAbs_SHAPE);
  double tavg = st.Tolerance(shape, 0, TopAbs_SHAPE);
  double tmax = st.Tolerance(shape, 1, TopAbs_SHAPE);
  double fmax = st.Tolerance(shape, 1, TopAbs_FACE);
  double emax = st.Tolerance(shape, 1, TopAbs_EDGE);
  double vmax = st.Tolerance(shape, 1, TopAbs_VERTEX);
  int n_over = st.OverTolerance(shape, 1e-8, TopAbs_EDGE)->Length();
  int n_in_v = st.InTolerance(shape, 1e-9, 1e-6, TopAbs_VERTEX)->Length();

  // ShapeContents
  ShapeAnalysis_ShapeContents sc;
  sc.Perform(shape);
  std::vector<double> counts = {
    (double)sc.NbSolids(), (double)sc.NbShells(), (double)sc.NbFaces(),
    (double)sc.NbWires(), (double)sc.NbEdges(), (double)sc.NbVertices(),
    (double)sc.NbSolidsWithVoids(), (double)sc.NbBigSplines(), (double)sc.NbC0Surfaces(),
    (double)sc.NbC0Curves(), (double)sc.NbOffsetSurf(), (double)sc.NbIndirectSurf(),
    (double)sc.NbOffsetCurves(), (double)sc.NbTrimmedCurve2d(), (double)sc.NbTrimmedCurve3d(),
    (double)sc.NbBSplibeSurf(), (double)sc.NbBezierSurf(), (double)sc.NbTrimSurf(),
    (double)sc.NbWireWitnSeam(), (double)sc.NbWireWithSevSeams(), (double)sc.NbFaceWithSevWires(),
    (double)sc.NbNoPCurve(), (double)sc.NbFreeFaces(), (double)sc.NbFreeWires(),
    (double)sc.NbFreeEdges(),
    (double)sc.NbSharedSolids(), (double)sc.NbSharedShells(), (double)sc.NbSharedFaces(),
    (double)sc.NbSharedWires(), (double)sc.NbSharedFreeWires(), (double)sc.NbSharedFreeEdges(),
    (double)sc.NbSharedEdges(), (double)sc.NbSharedVertices()
  };

  // Shell
  ShapeAnalysis_Shell sash;
  bool bad_ret = sash.CheckOrientedShells(shape, true, false);
  int n_bad = 0, n_free = 0;
  for (TopExp_Explorer e(sash.BadEdges(), TopAbs_EDGE); e.More(); e.Next()) ++n_bad;
  for (TopExp_Explorer e(sash.FreeEdges(), TopAbs_EDGE); e.More(); e.Next()) ++n_free;

  // FreeBounds (shared)
  ShapeAnalysis_FreeBounds fb(shape, false, false, false);
  int fb_c = 0, fb_o = 0;
  for (TopExp_Explorer e(fb.GetClosedWires(), TopAbs_WIRE); e.More(); e.Next()) ++fb_c;
  for (TopExp_Explorer e(fb.GetOpenWires(), TopAbs_WIRE); e.More(); e.Next()) ++fb_o;

  out.case_("{\"op\":\"shape_suite\",\"name\":" + str(name) +
            ",\"brep\":" + brep_str(shape) +
            ",\"tols\":" + arr({tmin, tavg, tmax, fmax, emax, vmax}) +
            ",\"n_over\":" + std::to_string(n_over) +
            ",\"n_in_v\":" + std::to_string(n_in_v) +
            ",\"counts\":" + arr(counts) +
            ",\"shell\":" + arr({bad_ret ? 1.0 : 0.0, (double)n_bad, (double)n_free, sash.HasConnectedEdges() ? 1.0 : 0.0}) +
            ",\"fb\":" + arr({(double)fb_c, (double)fb_o}) + "}");
}

static void emit_faces_wires_edges(Out& out, const char* name, const TopoDS_Shape& shape) {
  int fi = 0;
  for (TopExp_Explorer ef(shape, TopAbs_FACE); ef.More(); ef.Next(), ++fi) {
    TopoDS_Face f_orig = TopoDS::Face(ef.Current());
    std::string f_brep = brep_str(f_orig);
    TopoDS_Face f = TopoDS::Face(brep_roundtrip(f_orig));
    double umin, umax, vmin, vmax;
    ShapeAnalysis::GetFaceUVBounds(f, umin, umax, vmin, vmax);
    bool is_out = ShapeAnalysis::IsOuterBound(f);
    TopoDS_Wire ow = ShapeAnalysis::OuterWire(f);
    double ca = ShapeAnalysis::ContourArea(ow);
    occ::handle<ShapeExtend_WireData> sewd = new ShapeExtend_WireData(ow);
    double tc = ShapeAnalysis::TotCross2D(sewd, f);

    // Wire checks
    ShapeAnalysis_Wire saw(ow, f, 1e-6);
    bool ch_ord = saw.CheckOrder(true, true);
    int st_ord = saw.StatusOrder(ShapeExtend_DONE) ? 1 : 0;
    bool ch_conn = saw.CheckConnected(1e-6);
    bool ch_gaps3 = saw.CheckGaps3d();
    double max3 = saw.MaxDistance3d();
    bool ch_gaps2 = saw.CheckGaps2d();
    double max2 = saw.MaxDistance2d();
    bool ch_cg = saw.CheckCurveGaps();
    double maxcg = saw.MaxDistance3d();
    bool ch_small = saw.CheckSmall(1e-6);
    bool ch_deg = saw.CheckDegenerated();
    bool ch_lack = saw.CheckLacking();
    bool ch_ob = saw.CheckOuterBound(false);

    // Edge checks on first edge of wire
    TopoDS_Edge e0 = sewd->Edge(1);
    ShapeAnalysis_Edge sae;
    bool has3 = sae.HasCurve3d(e0);
    bool hasp = sae.HasPCurve(e0, f);
    bool seam = sae.IsSeam(e0, f);
    bool cl3 = sae.IsClosed3d(e0);
    double t1 = 0, t2 = 0;
    bool cvt = sae.CheckVertexTolerance(e0, f, t1, t2);
    double maxdev = 0;
    bool csp = sae.CheckSameParameter(e0, f, maxdev, 23);
    gp_Pnt2d puv; gp_Vec2d vuv;
    bool got_t = sae.GetEndTangent2d(e0, f, false, puv, vuv, 0.0);

    // TransferParametersProj
    ShapeAnalysis_TransferParametersProj tpp(e0, f);
    double tp_mid = tpp.Perform(0.5, true);
    bool tp_sr = tpp.IsSameRange();

    out.case_("{\"op\":\"face_wire_edge\",\"name\":" + str(name) +
              ",\"fi\":" + std::to_string(fi) +
              ",\"brep\":" + f_brep +
              ",\"uvb\":" + arr({umin, umax, vmin, vmax}) +
              ",\"is_out\":" + (is_out ? "1" : "0") +
              ",\"ca\":" + num(ca) + ",\"tc\":" + num(tc) +
              ",\"w_flags\":" + arr({(double)ch_ord, (double)st_ord, (double)ch_conn, (double)ch_gaps3, (double)ch_gaps2, (double)ch_cg, (double)ch_small, (double)ch_deg, (double)ch_lack, (double)ch_ob}) +
              ",\"w_dists\":" + arr({max3, max2, maxcg}) +
              ",\"e_flags\":" + arr({(double)has3, (double)hasp, (double)seam, (double)cl3, (double)cvt, (double)csp, (double)got_t, (double)tp_sr}) +
              ",\"e_vals\":" + arr({t1, t2, maxdev, puv.X(), puv.Y(), vuv.X(), vuv.Y(), tp_mid}) + "}");
  }
}

int main() {
  Out out;
  out.begin("shapeanalysis_topo");

  TopoDS_Shape box = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(1.5, 4.0).Shape();
  TopoDS_Shape sph = BRepPrimAPI_MakeSphere(2.0).Shape();
  TopoDS_Shape tor = BRepPrimAPI_MakeTorus(3.0, 0.8).Shape();

  // Open shell (box missing one face) -> has free edges & open free bounds
  TopoDS_Shell open_sh;
  BRep_Builder bb;
  bb.MakeShell(open_sh);
  int cnt = 0;
  for (TopExp_Explorer ef(box, TopAbs_FACE); ef.More(); ef.Next(), ++cnt) {
    if (cnt > 0) bb.Add(open_sh, ef.Current());
  }

  emit_shape_suite(out, "box", box);
  emit_shape_suite(out, "cyl", cyl);
  emit_shape_suite(out, "sph", sph);
  emit_shape_suite(out, "tor", tor);
  emit_shape_suite(out, "open_box", open_sh);

  emit_faces_wires_edges(out, "box", box);
  emit_faces_wires_edges(out, "cyl", cyl);
  emit_faces_wires_edges(out, "sph", sph);
  emit_faces_wires_edges(out, "tor", tor);

  // Disconnected/free wire check for FreeBounds::ConnectEdgesToWires & SplitWires
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 0)).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, 0), gp_Pnt(0, 0, 0)).Edge();
  TopoDS_Compound comp;
  bb.MakeCompound(comp);
  bb.Add(comp, e1); bb.Add(comp, e2); bb.Add(comp, e3);
  occ::handle<NCollection_HSequence<TopoDS_Shape>> edges = new NCollection_HSequence<TopoDS_Shape>;
  edges->Append(e1); edges->Append(e2); edges->Append(e3);
  occ::handle<NCollection_HSequence<TopoDS_Shape>> wires = ShapeAnalysis_FreeBounds::ConnectEdgesToWires(edges, 1e-4, false);
  TopoDS_Compound c_cl, c_op;
  ShapeAnalysis_FreeBounds::DispatchWires(wires, c_cl, c_op);
  int ncl = 0, nop = 0;
  for (TopExp_Explorer e(c_cl, TopAbs_WIRE); e.More(); e.Next()) ++ncl;
  for (TopExp_Explorer e(c_op, TopAbs_WIRE); e.More(); e.Next()) ++nop;
  out.case_("{\"op\":\"connect_edges\",\"brep\":" + brep_str(comp) +
            ",\"nw\":" + std::to_string(wires->Length()) +
            ",\"ncl\":" + std::to_string(ncl) + ",\"nop\":" + std::to_string(nop) + "}");

  // Error / null-shape / missing-geometry cases
  {
    TopoDS_Edge e_no_pc = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
    TopoDS_Face f_pl = BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -1, 1, -1, 1, 1e-6).Face();
    ShapeAnalysis_Edge sae;
    bool has3 = sae.HasCurve3d(e_no_pc);
    bool hasp = sae.HasPCurve(e_no_pc, f_pl);
    bool seam = sae.IsSeam(e_no_pc, f_pl);
    TopoDS_Edge e_null;
    ShapeAnalysis_TransferParametersProj tpp_null;
    bool unloaded_fail = false;
    ShapeAnalysis_Wire saw_empty;
    bool co_empty = saw_empty.CheckOrder(true, false);
    if (saw_empty.LastCheckStatus(ShapeExtend_FAIL)) unloaded_fail = true;
    (void)co_empty; (void)e_null; (void)tpp_null;
    // Empty edge (no 3d curve, no vertices)
    TopoDS_Edge e_empty;
    BRep_Builder bb2;
    bb2.MakeEdge(e_empty);
    bool empty_has3 = sae.HasCurve3d(e_empty);
    bool empty_closed3 = sae.IsClosed3d(e_empty);
    out.case_("{\"op\":\"edge_wire_err\",\"e\":1,\"has3\":" + std::to_string(has3 ? 1 : 0) +
              ",\"hasp\":" + std::to_string(hasp ? 1 : 0) +
              ",\"seam\":" + std::to_string(seam ? 1 : 0) +
              ",\"unloaded_fail\":" + std::to_string(unloaded_fail ? 1 : 0) +
              ",\"empty_has3\":" + std::to_string(empty_has3 ? 1 : 0) +
              ",\"empty_closed3\":" + std::to_string(empty_closed3 ? 1 : 0) + "}");
  }

  out.end();
  return 0;
}
