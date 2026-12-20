// Deterministic oracle for OCCT 8.0.2 IntTools_FaceFace and IntTools_WLineTool.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <IntTools_Context.hxx>
#include <IntTools_Curve.hxx>
#include <IntTools_FaceFace.hxx>
#include <IntTools_PntOn2Faces.hxx>
#include <IntTools_WLineTool.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <cmath>
#include <string>

static occ::handle<Geom_BSplineSurface> make_bspl_surf(double z_shift, double amp) {
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 4; ++j) {
      double x = double(i - 1), y = double(j - 1);
      double z = z_shift + amp * std::sin(x * 0.9) * std::cos(y * 0.8);
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  NCollection_Array1<double> uk(1, 2), vk(1, 2);
  uk.SetValue(1, 0.0); uk.SetValue(2, 1.0);
  vk.SetValue(1, 0.0); vk.SetValue(2, 1.0);
  NCollection_Array1<int> um(1, 2), vm(1, 2);
  um.SetValue(1, 4); um.SetValue(2, 4);
  vm.SetValue(1, 4); vm.SetValue(2, 4);
  return new Geom_BSplineSurface(poles, uk, vk, um, vm, 3, 3);
}

static occ::handle<Geom_BezierSurface> make_bez_surf(double z_shift, double bulge) {
  NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j) {
      double x = double(i - 1), y = double(j - 1);
      double z = z_shift + ((i == 2 && j == 2) ? bulge : 0.0);
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  return new Geom_BezierSurface(poles);
}

static std::string sample_curve(const IntTools_Curve &ic) {
  auto c = ic.Curve();
  if (c.IsNull()) return "{\"null\":true}";
  double f = c->FirstParameter(), l = c->LastParameter();
  gp_Pnt pf = c->Value(f), pm = c->Value(0.5 * (f + l)), pl = c->Value(l);
  return "{\"ty\":" + std::to_string((int)ic.Type()) +
         ",\"f\":" + oracle::num(f) + ",\"l\":" + oracle::num(l) +
         ",\"tol\":" + oracle::num(ic.Tolerance()) +
         ",\"ttol\":" + oracle::num(ic.TangentialTolerance()) +
         ",\"has1\":" + (!ic.FirstCurve2d().IsNull() ? "true" : "false") +
         ",\"has2\":" + (!ic.SecondCurve2d().IsNull() ? "true" : "false") +
         ",\"pf\":" + oracle::arr({pf.X(), pf.Y(), pf.Z()}) +
         ",\"pm\":" + oracle::arr({pm.X(), pm.Y(), pm.Z()}) +
         ",\"pl\":" + oracle::arr({pl.X(), pl.Y(), pl.Z()}) + "}";
}

int main() {
  oracle::Out out;
  out.begin("inttools_ff");
  occ::handle<IntTools_Context> ctx = new IntTools_Context();

  auto run_ff = [&](const char *name, const TopoDS_Face &f1, const TopoDS_Face &f2,
                    bool approx = true, bool approx1 = true, bool approx2 = true,
                    double fuzzy = 0.0, bool prep = false, bool keep_tang = false) {
    IntTools_FaceFace ff;
    ff.SetContext(ctx);
    ff.SetParameters(approx, approx1, approx2, 1e-7);
    if (fuzzy > 0.0) ff.SetFuzzyValue(fuzzy);
    ff.Perform(f1, f2);
    if (prep) ff.PrepareLines3D(keep_tang);
    std::string cs = "[";
    if (ff.IsDone()) {
      const auto &lines = ff.Lines();
      for (int i = 1; i <= lines.Length(); ++i) {
        if (i > 1) cs += ",";
        cs += sample_curve(lines.Value(i));
      }
    }
    cs += "]";
    std::string ps = "[";
    if (ff.IsDone()) {
      const auto &pts = ff.Points();
      for (int i = 1; i <= pts.Length(); ++i) {
        if (i > 1) ps += ",";
        gp_Pnt p = pts.Value(i).P1().Pnt();
        ps += oracle::arr({p.X(), p.Y(), p.Z()});
      }
    }
    ps += "]";
    out.case_("{\"k\":\"ff\",\"name\":" + oracle::str(name) +
              ",\"done\":" + (ff.IsDone() ? "true" : "false") +
              ",\"tang\":" + (ff.TangentFaces() ? "true" : "false") +
              ",\"nc\":" + std::to_string(ff.IsDone() ? ff.Lines().Length() : 0) +
              ",\"np\":" + std::to_string(ff.IsDone() ? ff.Points().Length() : 0) +
              ",\"cs\":" + cs + ",\"ps\":" + ps + "}");
  };

  // Error case: not performed yet
  {
    IntTools_FaceFace ff;
    out.case_("{\"k\":\"ff_uninit\",\"done\":" + std::string(ff.IsDone() ? "true" : "false") +
              ",\"tang\":" + (ff.TangentFaces() ? "true" : "false") + "}");
  }

  // Planes
  TopoDS_Face pxy = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
  TopoDS_Face pxz = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), -5, 5, -5, 5).Face();
  TopoDS_Face pxy_same = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -3, 3, -3, 3).Face();
  TopoDS_Face pxy_off = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0.5), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
  TopoDS_Face pxy_fuzz = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0.05), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
  TopoDS_Face p_tilt = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 1), gp_Dir(0, 0.6, 0.8)), -5, 5, -5, 5).Face();
  TopoDS_Face p_z1 = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 1), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
  TopoDS_Face p_x2 = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(2, 0, 0), gp_Dir(1, 0, 0)), -5, 5, -5, 5).Face();

  run_ff("pln_pln_cross", pxy, pxz);
  run_ff("pln_pln_cross_no2", pxy, pxz, true, true, false); // preserves OCCT quirk!
  run_ff("pln_pln_coplanar", pxy, pxy_same);
  run_ff("pln_pln_disjoint", pxy, pxy_off);
  run_ff("pln_pln_fuzzy_tang", pxy, pxy_fuzz, true, true, true, 0.2);

  // Quadrics
  TopoDS_Face cyl_z = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
  TopoDS_Face cyl_x = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 1.5), 0, 2 * M_PI, -5, 5, 1e-7).Face();
  TopoDS_Face cyl_z2 = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
  TopoDS_Face cyl_off = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(3, 0, 0), gp_Dir(0, 0, 1)), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
  TopoDS_Face cone_z = BRepBuilderAPI_MakeFace(new Geom_ConicalSurface(gp_Ax3(), M_PI / 6.0, 1.0), 0, 2 * M_PI, -1, 5, 1e-7).Face();
  TopoDS_Face sph_0 = BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -M_PI / 2, M_PI / 2, 1e-7).Face();
  TopoDS_Face sph_1 = BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(2, 0, 0), gp_Dir(0, 0, 1)), 2.0), 0, 2 * M_PI, -M_PI / 2, M_PI / 2, 1e-7).Face();
  TopoDS_Face tor_0 = BRepBuilderAPI_MakeFace(new Geom_ToroidalSurface(gp_Ax3(), 3.0, 1.0), 0, 2 * M_PI, 0, 2 * M_PI, 1e-7).Face();

  run_ff("pln_cyl_circ", pxy, cyl_z);
  run_ff("pln_cyl_ellips", p_tilt, cyl_z);
  run_ff("pln_cyl_lines", pxz, cyl_z);
  run_ff("pln_cyl_tan", p_x2, cyl_z);
  run_ff("pln_cone_circ", p_z1, cone_z);
  run_ff("pln_cone_lines", pxz, cone_z, true, true, true, 0.0, true, false);
  run_ff("pln_sph_circ", p_z1, sph_0);
  run_ff("pln_sph_tan", p_x2, sph_0);
  run_ff("cyl_cyl_cross", cyl_z, cyl_x);
  run_ff("cyl_cyl_coax", cyl_z, cyl_z2);
  run_ff("cyl_cyl_par", cyl_z, cyl_off);
  run_ff("cyl_sph_cross", cyl_z, sph_1);
  run_ff("sph_sph_cross", sph_0, sph_1);
  run_ff("pln_tor_cross", pxy, tor_0);
  run_ff("pln_tor_vert", pxz, tor_0);

  // Freeform
  TopoDS_Face bs1 = BRepBuilderAPI_MakeFace(make_bspl_surf(0.0, 0.8), 1e-7).Face();
  TopoDS_Face bs2 = BRepBuilderAPI_MakeFace(make_bspl_surf(0.1, -0.7), 1e-7).Face();
  TopoDS_Face bz1 = BRepBuilderAPI_MakeFace(make_bez_surf(0.0, 1.2), 1e-7).Face();
  TopoDS_Face bz2 = BRepBuilderAPI_MakeFace(make_bez_surf(0.3, -0.8), 1e-7).Face();
  TopoDS_Face p_mid = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0.1), gp_Dir(0, 0, 1)), -1, 5, -1, 5).Face();

  run_ff("pln_bspl", p_mid, bs1);
  run_ff("bspl_bspl", bs1, bs2);
  run_ff("bez_bez", bz1, bz2);

  // WLineTool::NotUseSurfacesForApprox
  {
    occ::handle<IntSurf_LineOn2S> l2s = new IntSurf_LineOn2S();
    IntSurf_PntOn2S p1, p2;
    p1.SetValue(gp_Pnt(0, 0, 2), 0.0, M_PI / 2.0, 0.0, 0.0); // north pole of sph_0
    p2.SetValue(gp_Pnt(2, 0, 0), 0.0, 0.0, 2.0, 0.0);        // equator
    l2s->Add(p1);
    l2s->Add(p2);
    occ::handle<IntPatch_WLine> wl = new IntPatch_WLine(l2s, false);
    bool deg_yes = IntTools_WLineTool::NotUseSurfacesForApprox(sph_0, p_z1, wl, 1, 2);
    bool deg_no = IntTools_WLineTool::NotUseSurfacesForApprox(sph_0, p_z1, wl, 2, 2);
    out.case_("{\"k\":\"wline\",\"deg_yes\":" + std::string(deg_yes ? "true" : "false") +
              ",\"deg_no\":" + std::string(deg_no ? "true" : "false") + "}");
  }

  out.end();
  return 0;
}
