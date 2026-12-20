// Deterministic oracle for OCCT 8.0.2 IntTools core types, statics, Tools, TopolTool, FClass2d.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <IntTools.hxx>
#include <IntTools_CommonPrt.hxx>
#include <IntTools_Curve.hxx>
#include <IntTools_CurveRangeLocalizeData.hxx>
#include <IntTools_CurveRangeSample.hxx>
#include <IntTools_FClass2d.hxx>
#include <IntTools_MarkedRangeSet.hxx>
#include <IntTools_PntOn2Faces.hxx>
#include <IntTools_PntOnFace.hxx>
#include <IntTools_Range.hxx>
#include <IntTools_Root.hxx>
#include <IntTools_SequenceOfRoots.hxx>
#include <IntTools_SequenceOfCurves.hxx>
#include <IntTools_SequenceOfRanges.hxx>
#include <IntTools_ShrunkRange.hxx>
#include <IntTools_SurfaceRangeLocalizeData.hxx>
#include <IntTools_SurfaceRangeSample.hxx>
#include <IntTools_Tools.hxx>
#include <IntTools_TopolTool.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Elips.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

#include <cmath>
#include <cstdio>
#include <string>

static std::string pnt_arr(const gp_Pnt &p) { return oracle::arr({p.X(), p.Y(), p.Z()}); }
static std::string p2_arr(const gp_Pnt2d &p) { return oracle::arr({p.X(), p.Y()}); }

static occ::handle<Geom_BSplineCurve> make_bspl_curve(bool bump) {
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles.SetValue(1, gp_Pnt(0.0, 0.0, 0.0));
  poles.SetValue(2, gp_Pnt(1.0, bump ? 1.5 : 0.5, 0.25));
  poles.SetValue(3, gp_Pnt(2.0, bump ? -1.0 : 0.8, 0.5));
  poles.SetValue(4, gp_Pnt(3.0, 0.0, 1.0));
  NCollection_Array1<double> knots(1, 2);
  knots.SetValue(1, 0.0);
  knots.SetValue(2, 1.0);
  NCollection_Array1<int> mults(1, 2);
  mults.SetValue(1, 4);
  mults.SetValue(2, 4);
  return new Geom_BSplineCurve(poles, knots, mults, 3);
}

static occ::handle<Geom_BSplineSurface> make_bspl_surface() {
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i) {
    for (int j = 1; j <= 4; ++j) {
      double x = double(i - 1);
      double y = double(j - 1);
      double z = 0.4 * std::sin(x * 0.9) * std::cos(y * 0.7);
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  }
  NCollection_Array1<double> uk(1, 2), vk(1, 2);
  uk.SetValue(1, 0.0); uk.SetValue(2, 1.0);
  vk.SetValue(1, 0.0); vk.SetValue(2, 1.0);
  NCollection_Array1<int> um(1, 2), vm(1, 2);
  um.SetValue(1, 4); um.SetValue(2, 4);
  vm.SetValue(1, 4); vm.SetValue(2, 4);
  return new Geom_BSplineSurface(poles, uk, vk, um, vm, 3, 3);
}

static TopoDS_Face make_rect_face(double x0, double y0, double x1, double y1, double z = 0.0) {
  gp_Pln pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1));
  return BRepBuilderAPI_MakeFace(pln, x0, x1, y0, y1).Face();
}

static TopoDS_Face make_face_with_hole() {
  gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  gp_Pnt p0(0, 0, 0), p1(10, 0, 0), p2(10, 10, 0), p3(0, 10, 0);
  BRepBuilderAPI_MakeWire wo;
  wo.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  wo.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  wo.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  wo.Add(BRepBuilderAPI_MakeEdge(p3, p0).Edge());
  BRepBuilderAPI_MakeFace mf(pln, wo.Wire());
  gp_Pnt h0(3, 3, 0), h1(3, 7, 0), h2(7, 7, 0), h3(7, 3, 0);
  BRepBuilderAPI_MakeWire wi;
  wi.Add(BRepBuilderAPI_MakeEdge(h0, h1).Edge());
  wi.Add(BRepBuilderAPI_MakeEdge(h1, h2).Edge());
  wi.Add(BRepBuilderAPI_MakeEdge(h2, h3).Edge());
  wi.Add(BRepBuilderAPI_MakeEdge(h3, h0).Edge());
  mf.Add(wi.Wire());
  return mf.Face();
}

int main() {
  oracle::Out out;
  out.begin("inttools_core");
  oracle::Rng rng(0x1770015C07E0001ull);

  // 1. MarkedRangeSet
  {
    IntTools_MarkedRangeSet mrs(0.0, 10.0, 0);
    mrs.InsertRange(2.0, 4.0, 2);
    mrs.InsertRange(6.0, 8.0, 1);
    mrs.InsertRange(3.0, 5.0, 2);
    int n = mrs.Length();
    std::string rs = "[";
    for (int i = 1; i <= n; ++i) {
      if (i > 1) rs += ",";
      auto r = mrs.Range(i);
      rs += "{\"f\":" + oracle::num(r.First()) + ",\"l\":" + oracle::num(r.Last()) +
            ",\"fl\":" + std::to_string(mrs.Flag(i)) + "}";
    }
    rs += "]";
    out.case_("{\"k\":\"mrs\",\"n\":" + std::to_string(n) +
              ",\"idx\":" + std::to_string(mrs.GetIndex(3.5)) +
              ",\"rs\":" + rs + "}");
  }

  // 2. CurveRangeSample & SurfaceRangeSample
  {
    IntTools_CurveRangeSample crs(2);
    crs.SetRangeIndex(3);
    auto r = crs.GetRange(0.0, 10.0, 4);
    IntTools_SurfaceRangeSample srs(1, 2, 1, 2);
    auto ru = srs.GetRangeU(0.0, 8.0, 3);
    auto rv = srs.GetRangeV(-2.0, 6.0, 5);
    out.case_("{\"k\":\"sample\",\"r\":" + oracle::arr({r.First(), r.Last()}) +
              ",\"ru\":" + oracle::arr({ru.First(), ru.Last()}) +
              ",\"rv\":" + oracle::arr({rv.First(), rv.Last()}) + "}");
  }

  // 3. IntTools statics: RemoveIdenticalRoots (with quirk), SortRoots, FindRootStates
  {
    IntTools_SequenceOfRoots seq;
    double vals[] = {3.0, 1.0, 1.0001, 1.0002, 2.0, 2.0001};
    int types[] = {0, 0, 0, 0, 1, 2};
    double f1s[] = {1.0, -1.0, 1.0, 1.0, 0.0, 0.5};
    double f2s[] = {-1.0, 1.0, -1.0, -1.0, 0.0, 0.0};
    for (int i = 0; i < 6; ++i) {
      IntTools_Root rt(vals[i], types[i]);
      rt.SetInterval(vals[i] - 0.1, vals[i] + 0.1, f1s[i], f2s[i]);
      seq.Append(rt);
    }
    IntTools::RemoveIdenticalRoots(seq, 1e-2);
    IntTools::SortRoots(seq, 1e-2);
    IntTools::FindRootStates(seq, 1e-6);
    std::string items = "[";
    for (int i = 1; i <= seq.Length(); ++i) {
      if (i > 1) items += ",";
      const auto &rt = seq.Value(i);
      items += "{\"r\":" + oracle::num(rt.Root()) + ",\"t\":" + std::to_string(rt.Type()) +
               ",\"sb\":" + std::to_string((int)rt.StateBefore()) +
               ",\"sa\":" + std::to_string((int)rt.StateAfter()) + "}";
    }
    items += "]";
    out.case_("{\"k\":\"roots\",\"items\":" + items + "}");
  }

  // 4. IntTools::Length, IntTools::Parameter, IntTools::GetRadius
  {
    TopoDS_Edge e_lin = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(3, 4, 0)).Edge();
    gp_Circ circ(gp_Ax2(gp_Pnt(1, 2, 0), gp_Dir(0, 0, 1)), 2.5);
    TopoDS_Edge e_circ = BRepBuilderAPI_MakeEdge(circ, 0.0, M_PI).Edge();
    occ::handle<Geom_BSplineCurve> bs = make_bspl_curve(true);
    TopoDS_Edge e_bs = BRepBuilderAPI_MakeEdge(bs).Edge();

    double len_lin = IntTools::Length(e_lin);
    double len_circ = IntTools::Length(e_circ);
    double len_bs = IntTools::Length(e_bs);

    double par_l = 0, par_c = 0, par_e = 0, par_b = 0;
    occ::handle<Geom_Curve> gl = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
    occ::handle<Geom_Curve> gc = new Geom_Circle(circ);
    occ::handle<Geom_Curve> ge = new Geom_Ellipse(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 4.0, 2.0);
    int st_l = IntTools::Parameter(gp_Pnt(2.5, 1.0, 0.0), gl, par_l);
    int st_c = IntTools::Parameter(gp_Pnt(1.0, 4.5, 0.0), gc, par_c);
    int st_e = IntTools::Parameter(gp_Pnt(0.0, 2.0, 0.0), ge, par_e);
    int st_b = IntTools::Parameter(bs->Value(0.35), bs, par_b);

    BRepAdaptor_Curve bac_l(e_lin), bac_c(e_circ), bac_b(e_bs);
    double rad_l = 0, rad_c = 0, rad_b = 0;
    int rs_l = IntTools::GetRadius(bac_l, 0.0, 5.0, rad_l);
    int rs_c = IntTools::GetRadius(bac_c, 0.0, M_PI, rad_c);
    int rs_b = IntTools::GetRadius(bac_b, 0.1, 0.6, rad_b);

    out.case_("{\"k\":\"statics\",\"len\":" + oracle::arr({len_lin, len_circ, len_bs}) +
              ",\"pst\":[" + std::to_string(st_l) + "," + std::to_string(st_c) + "," +
              std::to_string(st_e) + "," + std::to_string(st_b) + "]" +
              ",\"par\":" + oracle::arr({par_l, par_c, par_e, par_b}) +
              ",\"rst\":[" + std::to_string(rs_l) + "," + std::to_string(rs_c) + "," +
              std::to_string(rs_b) + "]" +
              ",\"rad\":" + oracle::arr({rad_l, rad_c, rad_b}) + "}");
  }

  // 5. IntTools_ShrunkRange
  {
    auto test_sr = [&](const char *name, const TopoDS_Edge &e, double t1, double t2) {
      TopoDS_Vertex v1 = BRepBuilderAPI_MakeVertex(BRepAdaptor_Curve(e).Value(t1)).Vertex();
      TopoDS_Vertex v2 = BRepBuilderAPI_MakeVertex(BRepAdaptor_Curve(e).Value(t2)).Vertex();
      BRep_Builder bb;
      bb.UpdateVertex(v1, 0.05);
      bb.UpdateVertex(v2, 0.05);
      IntTools_ShrunkRange sr;
      sr.SetData(e, t1, t2, v1, v2);
      sr.Perform();
      double s1 = 0, s2 = 0;
      sr.ShrunkRange(s1, s2);
      out.case_("{\"k\":\"sr\",\"name\":" + oracle::str(name) +
                ",\"done\":" + (sr.IsDone() ? "true" : "false") +
                ",\"s\":" + oracle::arr({s1, s2}) +
                ",\"len\":" + oracle::num(sr.Length()) + "}");
    };
    test_sr("line", BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(2, 0, 0)).Edge(), 0.0, 2.0);
    test_sr("circ", BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5), 0.0, M_PI).Edge(), 0.0, M_PI);
    test_sr("bspl", BRepBuilderAPI_MakeEdge(make_bspl_curve(true)).Edge(), 0.0, 1.0);
    test_sr("short", BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(0.05, 0, 0)).Edge(), 0.0, 0.05);
  }

  // 6. IntTools_Tools
  {
    for (int i = 0; i < 6; ++i) {
      double x1 = rng.uniform(-2, 2);
      double y1 = rng.uniform(-2, 2);
      double z1 = rng.uniform(-2, 2);
      double dx = rng.uniform(-0.2, 0.2);
      double dy = rng.uniform(-0.2, 0.2);
      double dz = rng.uniform(-0.2, 0.2);
      double r1 = rng.uniform(0.01, 0.2);
      double r2 = rng.uniform(0.01, 0.2);
      double m1 = rng.uniform(-5, 0);
      double m2 = rng.uniform(1, 10);
      double ang = rng.uniform(0.1, M_PI_2);
      gp_Pnt p1(x1, y1, z1);
      gp_Pnt p2(p1.X() + dx, p1.Y() + dy, p1.Z() + dz);
      int cvv = IntTools_Tools::ComputeVV(BRepBuilderAPI_MakeVertex(p1).Vertex(),
                                          BRepBuilderAPI_MakeVertex(p2).Vertex());
      int cvvp = IntTools_Tools::ComputeVV(BRepBuilderAPI_MakeVertex(p1).Vertex(),
                                           BRepBuilderAPI_MakeVertex(p2).Vertex());
      double mid = IntTools_Tools::IntermediatePoint(m1, m2);
      double ir = IntTools_Tools::ComputeIntRange(r1, r2, ang);
      out.case_("{\"k\":\"tools_num\",\"i\":" + std::to_string(i) +
                ",\"cvv\":" + std::to_string(cvv) + ",\"cvvp\":" + std::to_string(cvvp) +
                ",\"mid\":" + oracle::num(mid) + ",\"ir\":" + oracle::num(ir) + "}");
    }

    // SegPln
    gp_Pln pln(gp_Pnt(0, 0, 1), gp_Dir(0, 0, 1));
    gp_Lin lin(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 1));
    double tp = 0, tol_out = 0, tpmin = 0, tpmax = 0;
    gp_Pnt pr;
    int sp = IntTools_Tools::SegPln(lin, 0.0, 5.0, 1e-4, pln, 1e-4, pr, tp, tol_out, tpmin, tpmax);
    out.case_("{\"k\":\"segpln\",\"st\":" + std::to_string(sp) +
              ",\"p\":" + pnt_arr(pr) +
              ",\"v\":" + oracle::arr({tp, tol_out, tpmin, tpmax}) + "}");

    // SplitCurve & RejectLines
    occ::handle<Geom_Curve> gc = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0);
    IntTools_Curve ic_c(gc, occ::handle<Geom2d_Curve>(), occ::handle<Geom2d_Curve>(), 1e-4, 1e-4);
    IntTools_SequenceOfCurves sc_out;
    int split_n = IntTools_Tools::SplitCurve(ic_c, sc_out);

    IntTools_SequenceOfCurves lines_in, lines_out;
    occ::handle<Geom_Curve> tl1 = new Geom_TrimmedCurve(new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 0, 2);
    occ::handle<Geom_Curve> tl2 = new Geom_TrimmedCurve(new Geom_Line(gp_Pnt(0, 1, 0), gp_Dir(1, 0, 0)), 0, 2);
    occ::handle<Geom_Curve> tl3 = new Geom_TrimmedCurve(new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), 0, 2);
    occ::handle<Geom2d_Curve> null2d;
    lines_in.Append(IntTools_Curve(tl1, null2d, null2d, 0.0, 0.0));
    lines_in.Append(IntTools_Curve(tl2, null2d, null2d, 0.0, 0.0));
    lines_in.Append(IntTools_Curve(tl3, null2d, null2d, 0.0, 0.0));
    IntTools_Tools::RejectLines(lines_in, lines_out);

    // ComputeTolerance on plane line
    occ::handle<Geom_Surface> gpln = new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<Geom_Curve> g3d = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
    occ::handle<Geom2d_Curve> g2d = new Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(1, 0));
    double max_d = 0, max_p = 0;
    bool ct_ok = IntTools_Tools::ComputeTolerance(g3d, g2d, gpln, 0.0, 5.0, max_d, max_p);

    // ClassifyPointByFace
    TopoDS_Face frect = make_rect_face(0, 0, 5, 5);
    int clf_in = (int)IntTools_Tools::ClassifyPointByFace(frect, gp_Pnt2d(2.5, 2.5));
    int clf_out = (int)IntTools_Tools::ClassifyPointByFace(frect, gp_Pnt2d(6.0, 2.5));

    out.case_("{\"k\":\"tools_misc\",\"split_n\":" + std::to_string(split_n) +
              ",\"split_ok\":" + std::to_string(sc_out.Length()) +
              ",\"rej_n\":" + std::to_string(lines_out.Length()) +
              ",\"ct_ok\":" + (ct_ok ? "true" : "false") +
              ",\"ct\":" + oracle::arr({max_d, max_p}) +
              ",\"clf\":[" + std::to_string(clf_in) + "," + std::to_string(clf_out) + "]}");
  }

  // 7. IntTools_TopolTool
  {
    auto emit_tt = [&](const char *name, const TopoDS_Face &f) {
      occ::handle<BRepAdaptor_Surface> hbas = new BRepAdaptor_Surface(f, false);
      IntTools_TopolTool tt(hbas);
      tt.ComputeSamplePoints();
      int nu = tt.NbSamplesU(), nv = tt.NbSamplesV();
      gp_Pnt2d sp1, spm;
      gp_Pnt sp1_3, spm_3;
      tt.SamplePoint(1, sp1, sp1_3);
      tt.SamplePoint((nu * nv + 1) / 2, spm, spm_3);
      out.case_("{\"k\":\"topol\",\"name\":" + oracle::str(name) +
                ",\"nu\":" + std::to_string(nu) + ",\"nv\":" + std::to_string(nv) +
                ",\"sp1\":" + p2_arr(sp1) + ",\"spm\":" + p2_arr(spm) + "}");
    };
    emit_tt("plane", make_rect_face(0, 0, 4, 4));
    emit_tt("cyl", BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, M_PI, 0, 10, 1e-6).Face());
    emit_tt("cone", BRepBuilderAPI_MakeFace(new Geom_ConicalSurface(gp_Ax3(), M_PI / 6.0, 1.0), 0, M_PI, 0, 5, 1e-6).Face());
    emit_tt("sphere", BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(), 3.0), 0, M_PI, -M_PI / 4, M_PI / 4, 1e-6).Face());
    emit_tt("torus", BRepBuilderAPI_MakeFace(new Geom_ToroidalSurface(gp_Ax3(), 5.0, 1.0), 0, M_PI, 0, M_PI, 1e-6).Face());
    emit_tt("bspl", BRepBuilderAPI_MakeFace(make_bspl_surface(), 1e-6).Face());
  }

  // 8. IntTools_FClass2d
  {
    TopoDS_Face frect = make_rect_face(0, 0, 5, 5);
    IntTools_FClass2d fc1(frect, 1e-7);
    TopoDS_Face fhole = make_face_with_hole();
    IntTools_FClass2d fc2(fhole, 1e-7);
    TopoDS_Face fcyl = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, M_PI, 0, 4, 1e-7).Face();
    IntTools_FClass2d fc3(fcyl, 1e-7);

    out.case_("{\"k\":\"fclass\",\"rect\":[" +
              std::to_string((int)fc1.Perform(gp_Pnt2d(2, 2))) + "," +
              std::to_string((int)fc1.Perform(gp_Pnt2d(-1, 2))) + "," +
              std::to_string((int)fc1.Perform(gp_Pnt2d(0, 2.5))) + "," +
              std::to_string((int)fc1.TestOnRestriction(gp_Pnt2d(0, 2.5), 1e-4)) + "," +
              std::to_string((int)fc1.PerformInfinitePoint()) + "," +
              std::to_string(fc1.IsHole() ? 1 : 0) + "]" +
              ",\"hole\":[" +
              std::to_string((int)fc2.Perform(gp_Pnt2d(1, 1))) + "," +
              std::to_string((int)fc2.Perform(gp_Pnt2d(5, 5))) + "," +
              std::to_string((int)fc2.Perform(gp_Pnt2d(9, 9))) + "," +
              std::to_string((int)fc2.PerformInfinitePoint()) + "," +
              std::to_string(fc2.IsHole() ? 1 : 0) + "]" +
              ",\"cyl\":[" +
              std::to_string((int)fc3.Perform(gp_Pnt2d(1.0, 2.0))) + "," +
              std::to_string((int)fc3.Perform(gp_Pnt2d(1.0 + 2.0 * M_PI, 2.0))) + "," +
              std::to_string((int)fc3.Perform(gp_Pnt2d(1.0, 5.0))) + "]}");
  }

  out.end();
  return 0;
}
