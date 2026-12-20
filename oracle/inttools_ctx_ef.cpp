// Deterministic oracle for OCCT 8.0.2 IntTools_Context, IntTools_EdgeEdge,
// IntTools_BeanFaceIntersector, and IntTools_EdgeFace.
#include "oracle.hxx"

#include <Bnd_Box.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRep_Builder.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <IntTools_BeanFaceIntersector.hxx>
#include <IntTools_CommonPrt.hxx>
#include <IntTools_Context.hxx>
#include <IntTools_Curve.hxx>
#include <IntTools_EdgeEdge.hxx>
#include <IntTools_EdgeFace.hxx>
#include <IntTools_Range.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

#include <cmath>
#include <string>

static occ::handle<Geom_BSplineCurve> make_bspl_curve(double y_off, double z_scale) {
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles.SetValue(1, gp_Pnt(0.0, y_off, -1.0 * z_scale));
  poles.SetValue(2, gp_Pnt(1.0, y_off + 0.8, 0.5 * z_scale));
  poles.SetValue(3, gp_Pnt(2.0, y_off - 0.6, 1.2 * z_scale));
  poles.SetValue(4, gp_Pnt(3.0, y_off, 1.0 * z_scale));
  NCollection_Array1<double> knots(1, 2);
  knots.SetValue(1, 0.0); knots.SetValue(2, 1.0);
  NCollection_Array1<int> mults(1, 2);
  mults.SetValue(1, 4); mults.SetValue(2, 4);
  return new Geom_BSplineCurve(poles, knots, mults, 3);
}

static occ::handle<Geom_BSplineSurface> make_bspl_surface() {
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 4; ++j) {
      double x = double(i - 1), y = double(j - 1);
      poles.SetValue(i, j, gp_Pnt(x, y, 0.5 * std::sin(x) * std::cos(y)));
    }
  NCollection_Array1<double> uk(1, 2), vk(1, 2);
  uk.SetValue(1, 0.0); uk.SetValue(2, 1.0);
  vk.SetValue(1, 0.0); vk.SetValue(2, 1.0);
  NCollection_Array1<int> um(1, 2), vm(1, 2);
  um.SetValue(1, 4); um.SetValue(2, 4);
  vm.SetValue(1, 4); vm.SetValue(2, 4);
  return new Geom_BSplineSurface(poles, uk, vk, um, vm, 3, 3);
}

static occ::handle<Geom_BezierSurface> make_bez_surface() {
  NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j) {
      double x = double(i - 1), y = double(j - 1);
      double z = (i == 2 && j == 2) ? 1.0 : 0.0;
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  return new Geom_BezierSurface(poles);
}

static std::string dump_cp_list(const NCollection_Sequence<IntTools_CommonPrt> &seq) {
  std::string s = "[";
  for (int i = 1; i <= seq.Length(); ++i) {
    if (i > 1) s += ",";
    const auto &cp = seq.Value(i);
    double r1a = 0, r1b = 0;
    cp.Range1(r1a, r1b);
    std::string r2s = "[";
    const auto &rs2 = cp.Ranges2();
    for (int j = 1; j <= rs2.Length(); ++j) {
      if (j > 1) r2s += ",";
      r2s += oracle::arr({rs2.Value(j).First(), rs2.Value(j).Last()});
    }
    r2s += "]";
    s += "{\"ty\":" + std::to_string((int)cp.Type()) +
         ",\"r1\":" + oracle::arr({r1a, r1b}) +
         ",\"r2\":" + r2s +
         ",\"vp1\":" + oracle::num(cp.VertexParameter1()) +
         ",\"vp2\":" + oracle::num(cp.VertexParameter2()) +
         ",\"null\":" + (cp.AllNullFlag() ? "true" : "false") + "}";
  }
  return s + "]";
}

int main() {
  oracle::Out out;
  out.begin("inttools_ctx_ef");
  occ::handle<IntTools_Context> ctx = new IntTools_Context();

  // 1. IntTools_Context
  {
    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0)).Edge();
    TopoDS_Vertex v_on = BRepBuilderAPI_MakeVertex(gp_Pnt(2, 0, 1e-8)).Vertex();
    TopoDS_Vertex v_off = BRepBuilderAPI_MakeVertex(gp_Pnt(2, 0, 0.5)).Vertex();
    TopoDS_Vertex v_end = BRepBuilderAPI_MakeVertex(gp_Pnt(4, 0, 0)).Vertex();
    double t1 = 0, d1 = 0, t2 = 0, d2 = 0, t3 = 0, d3 = 0;
    int r_on = ctx->ComputeVE(v_on, e, t1, d1);
    int r_off = ctx->ComputeVE(v_off, e, t2, d2);
    int r_end = ctx->ComputeVE(v_end, e, t3, d3);

    gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    TopoDS_Face f = BRepBuilderAPI_MakeFace(pln, 0, 4, 0, 4).Face();
    double u1 = 0, v1_p = 0, df1 = 0, u2 = 0, v2_p = 0, df2 = 0;
    int vf_in = ctx->ComputeVF(BRepBuilderAPI_MakeVertex(gp_Pnt(2, 2, 1e-8)).Vertex(), f, u1, v1_p, df1);
    int vf_out = ctx->ComputeVF(BRepBuilderAPI_MakeVertex(gp_Pnt(5, 2, 0)).Vertex(), f, u2, v2_p, df2);

    TopoDS_Solid box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(2, 2, 2)).Solid();
    int st_in = (int)ctx->StatePointFace(f, gp_Pnt2d(2, 2));
    int st_out = (int)ctx->StatePointFace(f, gp_Pnt2d(5, 2));
    bool ip_in = ctx->IsPointInFace(f, gp_Pnt2d(2, 2));
    bool ip_on = ctx->IsPointInOnFace(f, gp_Pnt2d(0, 2));
    bool vp_ok = ctx->IsValidPointForFace(gp_Pnt(2, 2, 0), f, 1e-4);
    bool vp_no = ctx->IsValidPointForFace(gp_Pnt(2, 2, 1), f, 1e-4);
    bool inf_f = ctx->IsInfiniteFace(f);
    double umin, umax, vmin, vmax;
    ctx->UVBounds(f, umin, umax, vmin, vmax);
    const Bnd_Box &bb = ctx->BndBox(box);
    double x0, y0, z0, x1, y1, z1;
    bb.Get(x0, y0, z0, x1, y1, z1);

    out.case_("{\"k\":\"ctx\",\"ve\":[" + std::to_string(r_on) + "," + std::to_string(r_off) + "," + std::to_string(r_end) + "]" +
              ",\"vet\":" + oracle::arr({t1, d1, t2, d2, t3, d3}) +
              ",\"vf\":[" + std::to_string(vf_in) + "," + std::to_string(vf_out) + "]" +
              ",\"vfp\":" + oracle::arr({u1, v1_p, df1, u2, v2_p, df2}) +
              ",\"st\":[" + std::to_string(st_in) + "," + std::to_string(st_out) + "]" +
              ",\"fl\":[" + std::to_string(ip_in) + "," + std::to_string(ip_on) + "," +
              std::to_string(vp_ok) + "," + std::to_string(vp_no) + "," + std::to_string(inf_f) + "]" +
              ",\"uv\":" + oracle::arr({umin, umax, vmin, vmax}) +
              ",\"bb\":" + oracle::arr({x0, y0, z0, x1, y1, z1}) + "}");
  }

  // 2. IntTools_EdgeEdge
  auto run_ee = [&](const char *name, const TopoDS_Edge &e1, const TopoDS_Edge &e2, double fuzzy = 0.0, bool qcc = false) {
    IntTools_EdgeEdge ee(e1, e2);
    ee.SetFuzzyValue(fuzzy);
    ee.UseQuickCoincidenceCheck(qcc);
    ee.Perform();
    out.case_("{\"k\":\"ee\",\"name\":" + oracle::str(name) +
              ",\"done\":" + (ee.IsDone() ? "true" : "false") +
              ",\"cps\":" + dump_cp_list(ee.CommonParts()) + "}");
  };

  {
    // Error case: unset edges
    IntTools_EdgeEdge ee_err;
    ee_err.Perform();
    out.case_(std::string("{\"k\":\"ee_err\",\"e\":1,\"done\":") +
              (ee_err.IsDone() ? "true" : "false") + "}");

    TopoDS_Edge l1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0)).Edge();
    TopoDS_Edge l2 = BRepBuilderAPI_MakeEdge(gp_Pnt(2, -2, 0), gp_Pnt(2, 2, 0)).Edge();
    TopoDS_Edge l_ov = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 0, 0), gp_Pnt(3, 0, 0)).Edge();
    TopoDS_Edge l_part = BRepBuilderAPI_MakeEdge(gp_Pnt(2, 0, 0), gp_Pnt(6, 0, 0)).Edge();
    TopoDS_Edge l_skew = BRepBuilderAPI_MakeEdge(gp_Pnt(2, -2, 0.5), gp_Pnt(2, 2, 0.5)).Edge();
    TopoDS_Edge l_par = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 1, 0), gp_Pnt(4, 1, 0)).Edge();
    TopoDS_Edge l_coinc = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0)).Edge();
    TopoDS_Edge l_fuzz = BRepBuilderAPI_MakeEdge(gp_Pnt(2, -2, 0.05), gp_Pnt(2, 2, 0.05)).Edge();

    TopoDS_Edge c1 = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0), 0.0, M_PI).Edge();
    TopoDS_Edge c2 = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(2, 0, 0), gp_Dir(0, 0, 1)), 2.0), 0.0, M_PI).Edge();
    TopoDS_Edge lc_hit = BRepBuilderAPI_MakeEdge(gp_Pnt(-3, 1, 0), gp_Pnt(3, 1, 0)).Edge();
    TopoDS_Edge bs1 = BRepBuilderAPI_MakeEdge(make_bspl_curve(0.0, 1.0)).Edge();
    TopoDS_Edge bs2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1.5, -1.0, 0.5), gp_Pnt(1.5, 1.0, 0.5)).Edge();
    TopoDS_Edge bs3 = BRepBuilderAPI_MakeEdge(make_bspl_curve(0.0, 1.0)).Edge();

    run_ee("ll_cross", l1, l2);
    run_ee("ll_overlap", l1, l_ov);
    run_ee("ll_partial", l1, l_part);
    run_ee("ll_skew", l1, l_skew);
    run_ee("ll_parallel", l1, l_par);
    run_ee("ll_coinc_qcc", l1, l_coinc, 0.0, true);
    run_ee("ll_fuzzy", l1, l_fuzz, 0.1);
    run_ee("lc_cross", lc_hit, c1);
    run_ee("cc_cross", c1, c2);
    run_ee("l_bspl", bs2, bs1);
    run_ee("bspl_coinc", bs1, bs3, 0.0, true);
  }

  // 3. IntTools_BeanFaceIntersector
  auto run_bfi = [&](const char *name, const TopoDS_Edge &e, const TopoDS_Face &f, double fuzzy = 0.0) {
    IntTools_BeanFaceIntersector bfi(e, f);
    bfi.SetContext(ctx);
    if (fuzzy > 0.0) bfi.SetBeanParameters(bfi.Result().Length() == 0 ? 0.0 : 0.0, 1.0); // unused
    BRepAdaptor_Curve bac(e);
    bfi.Init(e, f, 1e-7 + fuzzy * 0.5, 1e-7 + fuzzy * 0.5);
    bfi.SetBeanParameters(bac.FirstParameter(), bac.LastParameter());
    bfi.Perform();
    std::string rs = "[";
    for (int i = 1; i <= bfi.Result().Length(); ++i) {
      if (i > 1) rs += ",";
      auto r = bfi.Result().Value(i);
      rs += oracle::arr({r.First(), r.Last()});
    }
    rs += "]";
    out.case_("{\"k\":\"bfi\",\"name\":" + oracle::str(name) +
              ",\"done\":" + (bfi.IsDone() ? "true" : "false") +
              ",\"rs\":" + rs + "}");
  };

  {
    TopoDS_Face fpln = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
    TopoDS_Face fcyl = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
    TopoDS_Face fsph = BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -M_PI / 2, M_PI / 2, 1e-7).Face();
    TopoDS_Face fbs = BRepBuilderAPI_MakeFace(make_bspl_surface(), 1e-7).Face();
    TopoDS_Face fbz = BRepBuilderAPI_MakeFace(make_bez_surface(), 1e-7).Face();

    TopoDS_Edge e_hit = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, -2), gp_Pnt(0, 0, 2)).Edge();
    TopoDS_Edge e_in = BRepBuilderAPI_MakeEdge(gp_Pnt(-1, 1, 0), gp_Pnt(2, 1, 0)).Edge();
    TopoDS_Edge e_par = BRepBuilderAPI_MakeEdge(gp_Pnt(-1, 1, 1), gp_Pnt(2, 1, 1)).Edge();
    TopoDS_Edge e_cyl_hit = BRepBuilderAPI_MakeEdge(gp_Pnt(-4, 0, 0), gp_Pnt(4, 0, 0)).Edge();
    TopoDS_Edge e_cyl_tan = BRepBuilderAPI_MakeEdge(gp_Pnt(2, -3, 0), gp_Pnt(2, 3, 0)).Edge();
    TopoDS_Edge e_circ = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 2.0), 0, M_PI).Edge();
    TopoDS_Edge e_bs = BRepBuilderAPI_MakeEdge(make_bspl_curve(1.5, 1.0)).Edge();
    TopoDS_Edge e_bz = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, -1), gp_Pnt(1, 1, 2)).Edge();

    run_bfi("l_pln_hit", e_hit, fpln);
    run_bfi("l_pln_in", e_in, fpln);
    run_bfi("l_pln_par", e_par, fpln);
    run_bfi("l_pln_fuzz", e_par, fpln, 2.2);
    run_bfi("l_cyl_hit", e_cyl_hit, fcyl);
    run_bfi("l_cyl_tan", e_cyl_tan, fcyl);
    run_bfi("l_sph_hit", e_hit, fsph);
    run_bfi("c_pln_hit", e_circ, fpln);
    run_bfi("bs_bs_hit", e_bs, fbs);
    run_bfi("l_bz_hit", e_bz, fbz);
  }

  // 4. IntTools_EdgeFace
  auto run_ef = [&](const char *name, const TopoDS_Edge &e, const TopoDS_Face &f, double fuzzy = 0.0) {
    IntTools_EdgeFace ef;
    BRepAdaptor_Curve bac(e);
    ef.SetEdge(e);
    ef.SetFace(f);
    ef.SetRange(bac.FirstParameter(), bac.LastParameter());
    ef.SetContext(ctx);
    ef.SetFuzzyValue(fuzzy);
    ef.Perform();
    out.case_("{\"k\":\"ef\",\"name\":" + oracle::str(name) +
              ",\"done\":" + (ef.IsDone() ? "true" : "false") +
              ",\"err\":" + std::to_string(ef.ErrorStatus()) +
              ",\"cps\":" + dump_cp_list(ef.CommonParts()) + "}");
  };

  {
    // Error case: degenerated edge (calling Perform on unset edge segfaults OCCT 8.0.2 in BRep_TEdge::Degenerated)
    TopoDS_Edge e_deg;
    BRep_Builder bb;
    bb.MakeEdge(e_deg);
    bb.Degenerated(e_deg, true);
    TopoDS_Face f_err_p = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
    IntTools_EdgeFace ef_err;
    ef_err.SetEdge(e_deg);
    ef_err.SetFace(f_err_p);
    ef_err.SetContext(ctx);
    ef_err.Perform();
    out.case_(std::string("{\"k\":\"ef_err\",\"e\":1,\"done\":") +
              (ef_err.IsDone() ? "true" : "false") +
              ",\"err\":" + std::to_string(ef_err.ErrorStatus()) + "}");

    TopoDS_Face fpln = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
    TopoDS_Face fcyl = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
    TopoDS_Face fcone = BRepBuilderAPI_MakeFace(new Geom_ConicalSurface(gp_Ax3(), M_PI / 6.0, 1.0), 0, 2 * M_PI, -2, 5, 1e-7).Face();
    TopoDS_Face fsph = BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -M_PI / 2, M_PI / 2, 1e-7).Face();
    TopoDS_Face fbs = BRepBuilderAPI_MakeFace(make_bspl_surface(), 1e-7).Face();

    run_ef("l_pln_hit", BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, -2), gp_Pnt(1, 1, 2)).Edge(), fpln);
    run_ef("l_pln_in", BRepBuilderAPI_MakeEdge(gp_Pnt(-1, 1, 0), gp_Pnt(2, 1, 0)).Edge(), fpln);
    run_ef("l_pln_par_miss", BRepBuilderAPI_MakeEdge(gp_Pnt(-1, 1, 1), gp_Pnt(2, 1, 1)).Edge(), fpln);
    run_ef("l_cyl_hit", BRepBuilderAPI_MakeEdge(gp_Pnt(-4, 0, 0), gp_Pnt(4, 0, 0)).Edge(), fcyl);
    run_ef("l_cyl_tan", BRepBuilderAPI_MakeEdge(gp_Pnt(2, -3, 0), gp_Pnt(2, 3, 0)).Edge(), fcyl);
    run_ef("l_cone_hit", BRepBuilderAPI_MakeEdge(gp_Pnt(-4, 0, 1), gp_Pnt(4, 0, 1)).Edge(), fcone);
    run_ef("l_sph_hit", BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, -4), gp_Pnt(0, 0, 4)).Edge(), fsph);
    run_ef("c_pln_hit", BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 2.0), 0, M_PI).Edge(), fpln);
    run_ef("bs_pln_hit", BRepBuilderAPI_MakeEdge(make_bspl_curve(0.0, 1.0)).Edge(), fpln);
    run_ef("bs_bs_hit", BRepBuilderAPI_MakeEdge(make_bspl_curve(1.5, 1.0)).Edge(), fbs);
    run_ef("l_pln_fuzz", BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, 0.05), gp_Pnt(3, 1, 0.05)).Edge(), fpln, 0.2);
  }

  out.end();
  return 0;
}
