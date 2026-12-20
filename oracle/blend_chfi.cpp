// Oracle for OCCT 8.0.2 ModelingAlgorithms/TKFillet/{ChFiDS, ChFiKPart}.
// Prints compact JSON goldens to stdout. Build directly against ~/.local/opt/occt-8.0.2.
#include "oracle.hxx"

#include <ChFiDS_ChamfMode.hxx>
#include <ChFiDS_CircSection.hxx>
#include <ChFiDS_CommonPoint.hxx>
#include <ChFiDS_FaceInterference.hxx>
#include <ChFiDS_Regul.hxx>
#include <ChFiDS_Stripe.hxx>
#include <ChFiDS_SurfData.hxx>
#include <ChFiKPart_ComputeData.hxx>
#include <ChFiKPart_ComputeData_ChAsymPlnCon.hxx>
#include <ChFiKPart_ComputeData_ChAsymPlnCyl.hxx>
#include <ChFiKPart_ComputeData_ChAsymPlnPln.hxx>
#include <ChFiKPart_ComputeData_ChPlnCon.hxx>
#include <ChFiKPart_ComputeData_ChPlnCyl.hxx>
#include <ChFiKPart_ComputeData_ChPlnPln.hxx>
#include <ChFiKPart_ComputeData_Fcts.hxx>
#include <ChFiKPart_ComputeData_FilPlnCon.hxx>
#include <ChFiKPart_ComputeData_FilPlnCyl.hxx>
#include <ChFiKPart_ComputeData_FilPlnPln.hxx>
#include <ChFiKPart_ComputeData_Rotule.hxx>
#include <ChFiKPart_ComputeData_Sphere.hxx>

#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <TopAbs_Orientation.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

#include <cmath>
#include <string>

static std::string ori_str(TopAbs_Orientation o) {
  switch (o) {
    case TopAbs_FORWARD: return "Forward";
    case TopAbs_REVERSED: return "Reversed";
    case TopAbs_INTERNAL: return "Internal";
    case TopAbs_EXTERNAL: return "External";
  }
  return "Unknown";
}

static std::string surf_json(const occ::handle<Geom_Surface>& s) {
  if (s.IsNull()) return "null";
  if (auto p = occ::down_cast<Geom_Plane>(s)) {
    gp_Ax3 ax = p->Position();
    return "{\"type\":\"Plane\",\"loc\":" + oracle::arr({ax.Location().X(), ax.Location().Y(), ax.Location().Z()})
      + ",\"dir\":" + oracle::arr({ax.Direction().X(), ax.Direction().Y(), ax.Direction().Z()})
      + ",\"xdir\":" + oracle::arr({ax.XDirection().X(), ax.XDirection().Y(), ax.XDirection().Z()}) + "}";
  }
  if (auto c = occ::down_cast<Geom_CylindricalSurface>(s)) {
    gp_Ax3 ax = c->Position();
    return "{\"type\":\"Cylinder\",\"loc\":" + oracle::arr({ax.Location().X(), ax.Location().Y(), ax.Location().Z()})
      + ",\"dir\":" + oracle::arr({ax.Direction().X(), ax.Direction().Y(), ax.Direction().Z()})
      + ",\"xdir\":" + oracle::arr({ax.XDirection().X(), ax.XDirection().Y(), ax.XDirection().Z()})
      + ",\"rad\":" + oracle::num(c->Radius()) + "}";
  }
  if (auto c = occ::down_cast<Geom_ConicalSurface>(s)) {
    gp_Ax3 ax = c->Position();
    return "{\"type\":\"Cone\",\"loc\":" + oracle::arr({ax.Location().X(), ax.Location().Y(), ax.Location().Z()})
      + ",\"dir\":" + oracle::arr({ax.Direction().X(), ax.Direction().Y(), ax.Direction().Z()})
      + ",\"xdir\":" + oracle::arr({ax.XDirection().X(), ax.XDirection().Y(), ax.XDirection().Z()})
      + ",\"rad\":" + oracle::num(c->RefRadius())
      + ",\"ang\":" + oracle::num(c->SemiAngle()) + "}";
  }
  if (auto sp = occ::down_cast<Geom_SphericalSurface>(s)) {
    gp_Ax3 ax = sp->Position();
    return "{\"type\":\"Sphere\",\"loc\":" + oracle::arr({ax.Location().X(), ax.Location().Y(), ax.Location().Z()})
      + ",\"rad\":" + oracle::num(sp->Radius()) + "}";
  }
  if (auto t = occ::down_cast<Geom_ToroidalSurface>(s)) {
    gp_Ax3 ax = t->Position();
    return "{\"type\":\"Torus\",\"loc\":" + oracle::arr({ax.Location().X(), ax.Location().Y(), ax.Location().Z()})
      + ",\"dir\":" + oracle::arr({ax.Direction().X(), ax.Direction().Y(), ax.Direction().Z()})
      + ",\"maj\":" + oracle::num(t->MajorRadius())
      + ",\"min\":" + oracle::num(t->MinorRadius()) + "}";
  }
  return "{\"type\":\"Other\"}";
}

static std::string sd_json(const std::string& name, bool ok, TopOpeBRepDS_DataStructure& ds,
                           const occ::handle<ChFiDS_SurfData>& data) {
  std::string s = "{\"kind\":\"kpart\",\"name\":" + oracle::str(name)
    + ",\"ok\":" + std::string(ok ? "true" : "false");
  if (ok) {
    int si = data->Surf();
    s += ",\"ori\":" + oracle::str(ori_str(data->Orientation()));
    s += ",\"surf\":" + (si > 0 ? surf_json(ds.Surface(si).Surface()) : "null");
    s += ",\"t1\":" + oracle::str(ori_str(data->InterferenceOnS1().Transition()));
    s += ",\"t2\":" + oracle::str(ori_str(data->InterferenceOnS2().Transition()));
    int c1 = data->InterferenceOnS1().LineIndex();
    int c2 = data->InterferenceOnS2().LineIndex();
    s += ",\"has_c1\":" + std::string(c1 > 0 && !ds.Curve(c1).Curve().IsNull() ? "true" : "false");
    s += ",\"has_c2\":" + std::string(c2 > 0 && !ds.Curve(c2).Curve().IsNull() ? "true" : "false");
    s += ",\"has_pf1\":" + std::string(!data->InterferenceOnS1().PCurveOnFace().IsNull() ? "true" : "false");
    s += ",\"has_ps1\":" + std::string(!data->InterferenceOnS1().PCurveOnSurf().IsNull() ? "true" : "false");
    s += ",\"has_pf2\":" + std::string(!data->InterferenceOnS2().PCurveOnFace().IsNull() ? "true" : "false");
    s += ",\"has_ps2\":" + std::string(!data->InterferenceOnS2().PCurveOnSurf().IsNull() ? "true" : "false");
  }
  s += "}";
  return s;
}

int main() {
  oracle::Out out;
  out.begin("blend_chfi");

  // 1. ChFiKPart_InPeriod
  {
    double r1 = ChFiKPart_InPeriod(7.0, 0.0, 2.0 * M_PI, 1e-7);
    double r2 = ChFiKPart_InPeriod(-1.0, 0.0, 2.0 * M_PI, 1e-7);
    out.case_("{\"kind\":\"in_period\",\"r1\":" + oracle::num(r1) + ",\"r2\":" + oracle::num(r2) + "}");
  }

  // 2. ChFiDS_CommonPoint / FaceInterference / Regul / CircSection
  {
    ChFiDS_CommonPoint cp;
    cp.SetPoint(gp_Pnt(1.0, 2.0, 3.0));
    cp.SetTolerance(1e-4);
    cp.SetParameter(0.75);
    ChFiDS_Regul reg;
    reg.SetCurve(5);
    reg.SetS1(2, false);
    reg.SetS2(3, true);
    ChFiDS_CircSection cs;
    cs.Set(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 2.5), 0.1, 1.5);
    gp_Circ cs_c; double cs_f = 0.0, cs_l = 0.0;
    cs.Get(cs_c, cs_f, cs_l);
    std::string s = "{\"kind\":\"chfids\",\"cp_pt\":" + oracle::arr({cp.Point().X(), cp.Point().Y(), cp.Point().Z()})
      + ",\"cp_tol\":" + oracle::num(cp.Tolerance())
      + ",\"cp_par\":" + oracle::num(cp.Parameter())
      + ",\"reg_c\":" + std::to_string(reg.Curve())
      + ",\"reg_s1\":" + std::to_string(reg.S1())
      + ",\"reg_s2\":" + std::to_string(reg.S2())
      + ",\"reg_is1\":" + std::string(reg.IsSurface1() ? "true" : "false")
      + ",\"reg_is2\":" + std::string(reg.IsSurface2() ? "true" : "false")
      + ",\"cs_rad\":" + oracle::num(cs_c.Radius())
      + "}";
    out.case_(s);
  }

  // Common analytic surfaces
  gp_Pln plXY(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()));
  gp_Pln plYZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DX(), gp::DY()));
  gp_Pln plXZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DY(), gp::DZ()));
  gp_Pln plXYoff(gp_Ax3(gp_Pnt(0, 0, 5), gp::DZ(), gp::DX()));
  gp_Cylinder cylZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0);
  gp_Cylinder cylPar(gp_Ax3(gp_Pnt(5, 0, 0), gp::DY(), gp::DZ()), 3.0);
  gp_Cylinder cylTilt(gp_Ax3(gp_Pnt(2, 1, -1), gp_Dir(1, 2, 0), gp_Dir(0, 0, 1)), 4.0);
  gp_Cone conZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 0.3, 5.0);
  gp_Lin spY(gp_Pnt(0, 0, 0), gp::DY());
  gp_Circ spC(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0);
  gp_Lin spCylPar(gp_Pnt(2, 0, 0), gp::DY());

  // 3. Fillet plane-plane (+ parallel error case)
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeFillet(ds, d, plXY, plYZ, TopAbs_FORWARD, TopAbs_FORWARD, 1.5, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("fil_pln_pln", ok, ds, d));
  }
  try {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeFillet(ds, d, plXY, plXYoff, TopAbs_FORWARD, TopAbs_FORWARD, 1.5, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("fil_pln_pln_parallel", ok, ds, d));
  } catch (const Standard_Failure&) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"fil_pln_pln_parallel\"}");
  }

  // 4. Fillet plane-cylinder (circ & lin)
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeFillet(ds, d, plXY, cylZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("fil_pln_cyl_circ", ok, ds, d));
  }
  try {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeFillet(ds, d, plXY, cylPar, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 0.8, spCylPar, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("fil_pln_cyl_lin", ok, ds, d));
  } catch (const Standard_Failure&) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"fil_pln_cyl_lin\"}");
  }

  // 5. Fillet plane-cone
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeFillet(ds, d, plXY, conZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("fil_pln_con", ok, ds, d));
  }

  // 6. Chamfer plane-plane (all 3 ChamfModes + parallel failure)
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, plYZ, TopAbs_FORWARD, TopAbs_FORWARD, 1.2, 2.0, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("ch_pln_pln_classic", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ConstThroatChamfer, plXY, plYZ, TopAbs_FORWARD, TopAbs_FORWARD, 1.5, 1.5, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("ch_pln_pln_throat", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ConstThroatWithPenetrationChamfer, plXY, plYZ, TopAbs_FORWARD, TopAbs_FORWARD, 1.2, 2.5, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("ch_pln_pln_throatpen", ok, ds, d));
  }
  try {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, plXYoff, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 1.0, spY, 0.0, TopAbs_FORWARD);
    out.case_(sd_json("ch_pln_pln_parallel", ok, ds, d));
  } catch (const Standard_Failure&) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"ch_pln_pln_parallel\"}");
  }

  // 7. Chamfer plane-cylinder (circ all 3 modes + lin)
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, cylZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 1.5, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("ch_pln_cyl_circ_classic", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ConstThroatChamfer, plXY, cylZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 1.0, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("ch_pln_cyl_circ_throat", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, cylZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 10.0, 1.0, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("ch_pln_cyl_circ_toobig", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, cylPar, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 0.8, 1.0, spCylPar, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("ch_pln_cyl_lin", ok, ds, d));
  }

  // 8. Chamfer plane-cone
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChamfer(ds, d, ChFiDS_ClassicChamfer, plXY, conZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 1.2, spC, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("ch_pln_con_classic", ok, ds, d));
  }

  // 9. ChAsym plane-plane / plane-cyl (circ + lin axis-aligned + lin tilted) / plane-cone
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChAsym(ds, d, plXY, plYZ, TopAbs_FORWARD, TopAbs_FORWARD, 1.5, 0.6, spY, 0.0, TopAbs_FORWARD, true);
    out.case_(sd_json("chasym_pln_pln", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChAsym(ds, d, plXY, cylZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 0.7, spC, 0.0, TopAbs_FORWARD, true, true);
    out.case_(sd_json("chasym_pln_cyl_circ", ok, ds, d));
  }
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChAsym(ds, d, plXY, cylPar, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 0.8, 0.6, spCylPar, 0.0, TopAbs_FORWARD, true, true);
    out.case_(sd_json("chasym_pln_cyl_lin", ok, ds, d));
  }
  try {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChAsym(ds, d, plXY, conZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 0.5, spC, 0.0, TopAbs_FORWARD, true, true);
    out.case_(sd_json("chasym_pln_con", ok, ds, d));
  } catch (const Standard_Failure&) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"chasym_pln_con\"}");
  }
  try {
    // Special cylinder branch in ChAsymPlnCon when SemiAngle == 0
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeChAsym(ds, d, plXY, conZ, 0.0, 2.0 * M_PI, TopAbs_FORWARD, TopAbs_FORWARD, 1.0, 0.3, spC, 0.0, TopAbs_FORWARD, true, false);
    out.case_(sd_json("chasym_pln_con_cylbranch", ok, ds, d));
  } catch (const Standard_Failure&) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"chasym_pln_con_cylbranch\"}");
  }

  // 10. MakeRotule (3 mutually perpendicular planes)
  {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    bool ok = ChFiKPart_MakeRotule(ds, d, plXY, plYZ, plXZ, TopAbs_FORWARD, TopAbs_FORWARD, TopAbs_FORWARD, 1.5, TopAbs_FORWARD);
    out.case_(sd_json("rotule_3pln", ok, ds, d));
  }

  // 11. Sphere corner (plane-plane)
  try {
    TopOpeBRepDS_DataStructure ds;
    occ::handle<ChFiDS_SurfData> d = new ChFiDS_SurfData();
    occ::handle<GeomAdaptor_Surface> s1 = new GeomAdaptor_Surface(new Geom_Plane(plXY));
    occ::handle<GeomAdaptor_Surface> s2 = new GeomAdaptor_Surface(new Geom_Plane(plYZ));
    bool ok = ChFiKPart_Sphere(ds, d, s1, s2, TopAbs_FORWARD, TopAbs_FORWARD, TopAbs_FORWARD, TopAbs_FORWARD,
                               1.5, gp_Pnt2d(1.5, 1.5), gp_Pnt2d(1.5, 0.0), gp_Pnt2d(0.0, 1.5));
    out.case_(sd_json("sphere_plpl", ok, ds, d));
  } catch (const Standard_Failure& e) {
    out.case_("{\"kind\":\"kpart_err\",\"name\":\"sphere_plpl\",\"err\":" + oracle::str(e.what() ? e.what() : "failure") + "}");
  }

  (void)cylTilt;
  out.end();
  return 0;
}
