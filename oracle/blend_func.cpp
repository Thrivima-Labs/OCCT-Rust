// Oracle for OCCT 8.0.2 ModelingAlgorithms/TKFillet/{Blend, BlendFunc}.
// Prints compact JSON goldens to stdout. Build directly against ~/.local/opt/occt-8.0.2.
#include "oracle.hxx"

#include <BlendFunc.hxx>
#include <BlendFunc_ChAsym.hxx>
#include <BlendFunc_ChAsymInv.hxx>
#include <BlendFunc_ChamfInv.hxx>
#include <BlendFunc_Chamfer.hxx>
#include <BlendFunc_CSCircular.hxx>
#include <BlendFunc_CSConstRad.hxx>
#include <BlendFunc_ConstRad.hxx>
#include <BlendFunc_ConstRadInv.hxx>
#include <BlendFunc_ConstThroat.hxx>
#include <BlendFunc_ConstThroatInv.hxx>
#include <BlendFunc_ConstThroatWithPenetration.hxx>
#include <BlendFunc_ConstThroatWithPenetrationInv.hxx>
#include <BlendFunc_Corde.hxx>
#include <BlendFunc_EvolRad.hxx>
#include <BlendFunc_EvolRadInv.hxx>
#include <BlendFunc_Ruled.hxx>
#include <BlendFunc_RuledInv.hxx>
#include <BlendFunc_SectionShape.hxx>
#include <BlendFunc_Tensor.hxx>
#include <Blend_Point.hxx>
#include <GeomFill.hxx>

#include <Adaptor3d_Curve.hxx>
#include <Adaptor3d_Surface.hxx>
#include <Convert_ParameterisationType.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Law_Constant.hxx>
#include <Law_Linear.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

#include <cmath>
#include <string>
#include <vector>

static std::string vec_to_json(const math_Vector& v) {
  std::vector<double> d;
  for (int i = v.Lower(); i <= v.Upper(); ++i) d.push_back(v(i));
  return oracle::arr(d);
}
static std::string mat_to_json(const math_Matrix& m) {
  std::vector<double> d;
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i)
    for (int j = m.LowerCol(); j <= m.UpperCol(); ++j)
      d.push_back(m(i, j));
  return oracle::arr(d);
}
static std::string pnt_to_json(const gp_Pnt& p) { return oracle::arr({p.X(), p.Y(), p.Z()}); }
static std::string vec3_to_json(const gp_Vec& v) { return oracle::arr({v.X(), v.Y(), v.Z()}); }
static std::string vec2_to_json(const gp_Vec2d& v) { return oracle::arr({v.X(), v.Y()}); }
static std::string pnt2_to_json(const gp_Pnt2d& p) { return oracle::arr({p.X(), p.Y()}); }

static void dump_func_eval(oracle::Out& out, const std::string& name, Blend_Function& fn,
                           double t, const math_Vector& x, double tol, bool do_sec = true, bool do_sec_d2 = false) {
  fn.Set(t);
  math_Vector f(1, 4);
  math_Matrix d(1, 4, 1, 4);
  bool vok = fn.Value(x, f);
  bool dok = fn.Derivatives(x, d);
  math_Vector f2(1, 4);
  math_Matrix d2(1, 4, 1, 4);
  bool valsok = fn.Values(x, f2, d2);
  bool issol = fn.IsSolution(x, tol);

  int np = 0, nk = 0, deg = 0, nc = 0;
  fn.GetShape(np, nk, deg, nc);
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  fn.Knots(knots);
  fn.Mults(mults);
  NCollection_Array1<double> mw(1, np);
  fn.GetMinimalWeight(mw);

  std::vector<double> kv, mv, mwv;
  for (int i = 1; i <= nk; ++i) { kv.push_back(knots(i)); mv.push_back((double)mults(i)); }
  for (int i = 1; i <= np; ++i) mwv.push_back(mw(i));

  std::string s = "{\"kind\":\"func\",\"name\":" + oracle::str(name);
  s += ",\"vok\":" + std::string(vok ? "true" : "false");
  s += ",\"dok\":" + std::string(dok ? "true" : "false");
  s += ",\"valsok\":" + std::string(valsok ? "true" : "false");
  s += ",\"issol\":" + std::string(issol ? "true" : "false");
  s += ",\"f\":" + vec_to_json(f);
  s += ",\"d\":" + mat_to_json(d);
  s += ",\"f2\":" + vec_to_json(f2);
  s += ",\"d2\":" + mat_to_json(d2);
  s += ",\"shape\":[" + std::to_string(np) + "," + std::to_string(nk) + "," + std::to_string(deg) + "," + std::to_string(nc) + "]";
  s += ",\"knots\":" + oracle::arr(kv);
  s += ",\"mults\":" + oracle::arr(mv);
  s += ",\"minw\":" + oracle::arr(mwv);

  if (issol) {
    s += ",\"p1\":" + pnt_to_json(fn.PointOnS1());
    s += ",\"p2\":" + pnt_to_json(fn.PointOnS2());
    bool istgt = fn.IsTangencyPoint();
    s += ",\"istgt\":" + std::string(istgt ? "true" : "false");
    if (!istgt) {
      s += ",\"tg1\":" + vec3_to_json(fn.TangentOnS1());
      s += ",\"tg2\":" + vec3_to_json(fn.TangentOnS2());
      s += ",\"tg2d1\":" + vec2_to_json(fn.Tangent2dOnS1());
      s += ",\"tg2d2\":" + vec2_to_json(fn.Tangent2dOnS2());
    }
    if (do_sec) {
      NCollection_Array1<gp_Pnt> poles(1, np);
      NCollection_Array1<gp_Pnt2d> p2d(1, 2);
      NCollection_Array1<double> w(1, np);
      NCollection_Array1<gp_Vec> dpoles(1, np);
      NCollection_Array1<gp_Vec2d> dp2d(1, 2);
      NCollection_Array1<double> dw(1, np);
      Blend_Point bp;
      if (istgt) {
        bp.SetValue(fn.PointOnS1(), fn.PointOnS2(), t, x(1), x(2), x(3), x(4));
      } else {
        bp.SetValue(fn.PointOnS1(), fn.PointOnS2(), t, x(1), x(2), x(3), x(4),
                    fn.TangentOnS1(), fn.TangentOnS2(), fn.Tangent2dOnS1(), fn.Tangent2dOnS2());
      }
      fn.Section(bp, poles, p2d, w);
      std::vector<double> pv, p2v, wv;
      for (int i = 1; i <= np; ++i) { pv.push_back(poles(i).X()); pv.push_back(poles(i).Y()); pv.push_back(poles(i).Z()); wv.push_back(w(i)); }
      for (int i = 1; i <= 2; ++i) { p2v.push_back(p2d(i).X()); p2v.push_back(p2d(i).Y()); }
      s += ",\"sec0_poles\":" + oracle::arr(pv) + ",\"sec0_p2d\":" + oracle::arr(p2v) + ",\"sec0_w\":" + oracle::arr(wv);

      bool sd1 = static_cast<Blend_AppFunction&>(fn).Section(bp, poles, dpoles, p2d, dp2d, w, dw);
      s += ",\"sec1_ok\":" + std::string(sd1 ? "true" : "false");
      if (sd1) {
        std::vector<double> dpv, dp2v, dwv;
        for (int i = 1; i <= np; ++i) { dpv.push_back(dpoles(i).X()); dpv.push_back(dpoles(i).Y()); dpv.push_back(dpoles(i).Z()); dwv.push_back(dw(i)); }
        for (int i = 1; i <= 2; ++i) { dp2v.push_back(dp2d(i).X()); dp2v.push_back(dp2d(i).Y()); }
        s += ",\"sec1_dpoles\":" + oracle::arr(dpv) + ",\"sec1_dp2d\":" + oracle::arr(dp2v) + ",\"sec1_dw\":" + oracle::arr(dwv);
      }
      if (do_sec_d2) {
        NCollection_Array1<gp_Vec> d2poles(1, np);
        NCollection_Array1<gp_Vec2d> d2p2d(1, 2);
        NCollection_Array1<double> d2w(1, np);
        bool sd2 = fn.Section(bp, poles, dpoles, d2poles, p2d, dp2d, d2p2d, w, dw, d2w);
        s += ",\"sec2_ok\":" + std::string(sd2 ? "true" : "false");
        if (sd2) {
          std::vector<double> d2pv, d2p2v, d2wv;
          for (int i = 1; i <= np; ++i) { d2pv.push_back(d2poles(i).X()); d2pv.push_back(d2poles(i).Y()); d2pv.push_back(d2poles(i).Z()); d2wv.push_back(d2w(i)); }
          for (int i = 1; i <= 2; ++i) { d2p2v.push_back(d2p2d(i).X()); d2p2v.push_back(d2p2d(i).Y()); }
          s += ",\"sec2_d2poles\":" + oracle::arr(d2pv) + ",\"sec2_d2p2d\":" + oracle::arr(d2p2v) + ",\"sec2_d2w\":" + oracle::arr(d2wv);
        }
      }
    }
  }
  s += "}";
  out.case_(s);
}

static void dump_inv_eval(oracle::Out& out, const std::string& name, Blend_FuncInv& inv,
                          const occ::handle<Adaptor2d_Curve2d>& c2d, const math_Vector& x) {
  inv.Set(true, c2d);
  math_Vector f(1, 4);
  math_Matrix d(1, 4, 1, 4);
  bool vok = inv.Value(x, f);
  bool dok = inv.Derivatives(x, d);
  math_Vector f2(1, 4);
  math_Matrix d2(1, 4, 1, 4);
  bool valsok = inv.Values(x, f2, d2);
  std::string s = "{\"kind\":\"inv\",\"name\":" + oracle::str(name);
  s += ",\"vok\":" + std::string(vok ? "true" : "false");
  s += ",\"dok\":" + std::string(dok ? "true" : "false");
  s += ",\"valsok\":" + std::string(valsok ? "true" : "false");
  s += ",\"f\":" + vec_to_json(f);
  s += ",\"d\":" + mat_to_json(d);
  s += ",\"f2\":" + vec_to_json(f2);
  s += ",\"d2\":" + mat_to_json(d2);
  s += "}";
  out.case_(s);
}

int main() {
  oracle::Out out;
  out.begin("blend_func");

  // 1. BlendFunc static helpers
  {
    BlendFunc_SectionShape shapes[] = {
      BlendFunc_Rational, BlendFunc_QuasiAngular, BlendFunc_Polynomial, BlendFunc_Linear
    };
    Convert_ParameterisationType convs[] = {
      Convert_TgtThetaOver2, Convert_QuasiAngular, Convert_Polynomial
    };
    for (int si = 0; si < 4; ++si) {
      for (int ci = 0; ci < 3; ++ci) {
        if ((shapes[si] == BlendFunc_Rational && ci != 0) ||
            (shapes[si] == BlendFunc_QuasiAngular && ci != 1) ||
            (shapes[si] == BlendFunc_Polynomial && ci != 2) ||
            (shapes[si] == BlendFunc_Linear && ci != 2))
          continue;
        int np = 0, nk = 0, deg = 0;
        BlendFunc::GetShape(shapes[si], M_PI / 2.0, np, nk, deg, convs[ci]);
        NCollection_Array1<double> k(1, nk), mw(1, np);
        NCollection_Array1<int> m(1, nk);
        GeomFill::Knots(convs[ci], k);
        GeomFill::Mults(convs[ci], m);
        BlendFunc::GetMinimalWeights(shapes[si], convs[ci], 0.0, M_PI / 2.0, mw);
        std::vector<double> kv, mv, mwv;
        for (int i = 1; i <= nk; ++i) { kv.push_back(k(i)); mv.push_back((double)m(i)); }
        for (int i = 1; i <= np; ++i) mwv.push_back(mw(i));
        std::string s = "{\"kind\":\"shape\",\"si\":" + std::to_string(si) + ",\"ci\":" + std::to_string(ci);
        s += ",\"shape\":[" + std::to_string(np) + "," + std::to_string(nk) + "," + std::to_string(deg) + "]";
        s += ",\"knots\":" + oracle::arr(kv) + ",\"mults\":" + oracle::arr(mv) + ",\"minw\":" + oracle::arr(mwv) + "}";
        out.case_(s);
      }
    }
    // ComputeNormal / ComputeDNormal on sphere
    occ::handle<GeomAdaptor_Surface> sph = new GeomAdaptor_Surface(new Geom_SphericalSurface(gp_Ax3(), 5.0));
    gp_Vec n;
    gp_Pnt2d p2d(0.4, 0.3);
    BlendFunc::ComputeNormal(sph, p2d, n);
    gp_Vec n2, dnu, dnv;
    BlendFunc::ComputeDNormal(sph, p2d, n2, dnu, dnv);
    std::string s = "{\"kind\":\"normal\",\"n\":" + vec3_to_json(n) + ",\"n2\":" + vec3_to_json(n2)
      + ",\"dnu\":" + vec3_to_json(dnu) + ",\"dnv\":" + vec3_to_json(dnv) + "}";
    out.case_(s);
  }

  // 2. BlendFunc_Tensor
  {
    BlendFunc_Tensor T(2, 3, 4);
    T.Init(0.0);
    for (int i = 1; i <= 2; ++i)
      for (int j = 1; j <= 3; ++j)
        for (int k = 1; k <= 4; ++k)
          T.ChangeValue(i, j, k) = i * 100.0 + j * 10.0 + k * 0.5;
    math_Vector r(1, 4);
    r(1) = 1.5; r(2) = -0.25; r(3) = 2.0; r(4) = 0.75;
    math_Matrix prod(1, 2, 1, 3);
    T.Multiply(r, prod);
    out.case_("{\"kind\":\"tensor\",\"prod\":" + mat_to_json(prod) + "}");
  }

  // Shared geometry: two perpendicular planes (Z=0 and X=0) with spine along Y axis,
  // plus a tilted cylinder for non-trivial curvature derivatives!
  occ::handle<GeomAdaptor_Surface> pl1 = new GeomAdaptor_Surface(new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX())));
  occ::handle<GeomAdaptor_Surface> pl2 = new GeomAdaptor_Surface(new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp::DX(), gp::DY())));
  occ::handle<GeomAdaptor_Surface> cyl = new GeomAdaptor_Surface(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0));
  occ::handle<GeomAdaptor_Curve> spineLin = new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(0, 0, 0), gp::DY()));
  occ::handle<GeomAdaptor_Curve> spineCirc = new GeomAdaptor_Curve(new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0));
  occ::handle<Geom2dAdaptor_Curve> c2d = new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(0.0, 0.0), gp_Dir2d(1.0, 0.5)));

  // 3. BlendFunc_Corde
  {
    BlendFunc_Corde corde(pl1, spineLin);
    corde.SetDist(2.0);
    corde.SetParam(1.5);
    math_Vector x(1, 2), f(1, 2);
    math_Matrix d(1, 2, 1, 2);
    x(1) = 2.0; x(2) = 1.5;
    bool vok = corde.Value(x, f);
    bool dok = corde.Derivatives(x, d);
    bool iss = corde.IsSolution(x, 1e-6);
    std::string s = "{\"kind\":\"corde\",\"vok\":" + std::string(vok ? "true" : "false")
      + ",\"dok\":" + std::string(dok ? "true" : "false")
      + ",\"issol\":" + std::string(iss ? "true" : "false")
      + ",\"f\":" + vec_to_json(f) + ",\"d\":" + mat_to_json(d);
    if (iss) {
      s += ",\"istgt\":" + std::string(corde.IsTangencyPoint() ? "true" : "false");
      if (!corde.IsTangencyPoint()) {
        s += ",\"tg\":" + vec3_to_json(corde.TangentOnS());
        s += ",\"tg2d\":" + vec2_to_json(corde.Tangent2dOnS());
      }
    }
    s += "}";
    out.case_(s);
  }

  // 4. ConstRad (plane-plane exact solution AND off-solution point + plane-cyl)
  {
    BlendFunc_ConstRad cr(pl1, pl2, spineLin);
    cr.Set(BlendFunc_Rational);
    cr.Set(1.5, 1);
    math_Vector xsol(1, 4);
    xsol(1) = 1.5; xsol(2) = 2.0; xsol(3) = 2.0; xsol(4) = 1.5;
    dump_func_eval(out, "constrad_plpl_sol", cr, 2.0, xsol, 1e-6, true, true);

    math_Vector xoff(1, 4);
    xoff(1) = 1.7; xoff(2) = 2.2; xoff(3) = 1.8; xoff(4) = 1.2;
    dump_func_eval(out, "constrad_plpl_off", cr, 2.0, xoff, 1e-6, false, false);

    BlendFunc_ConstRad cr2(pl1, cyl, spineCirc);
    cr2.Set(BlendFunc_QuasiAngular);
    cr2.Set(1.0, 2);
    math_Vector xcyl(1, 4);
    xcyl(1) = 6.0; xcyl(2) = 0.0; xcyl(3) = 0.0; xcyl(4) = 1.0;
    dump_func_eval(out, "constrad_plcyl", cr2, 0.0, xcyl, 1e-6, true, true);

    BlendFunc_ConstRadInv crinv(pl1, pl2, spineLin);
    crinv.Set(1.5, 1);
    dump_inv_eval(out, "constrad_inv", crinv, c2d, xoff);
  }

  // 5. EvolRad (linear law on plane-plane)
  {
    occ::handle<Law_Linear> law = new Law_Linear();
    law->Set(0.0, 1.0, 10.0, 3.0);
    BlendFunc_EvolRad er(pl1, pl2, spineLin, law);
    er.Set(BlendFunc_Rational);
    er.Set(1);
    math_Vector x(1, 4);
    x(1) = 1.4; x(2) = 2.0; x(3) = 2.0; x(4) = 1.4; // at t=2, r=1.4
    dump_func_eval(out, "evolrad_plpl_sol", er, 2.0, x, 1e-6, true, true);

    math_Vector xoff(1, 4);
    xoff(1) = 1.8; xoff(2) = 2.3; xoff(3) = 1.9; xoff(4) = 1.3;
    dump_func_eval(out, "evolrad_plpl_off", er, 2.0, xoff, 1e-6, false, false);

    BlendFunc_EvolRadInv erinv(pl1, pl2, spineLin, law);
    erinv.Set(1);
    dump_inv_eval(out, "evolrad_inv", erinv, c2d, xoff);
  }

  // 6. Chamfer & ChamfInv
  {
    BlendFunc_Chamfer ch(pl1, pl2, spineLin);
    ch.Set(1.2, 2.4, 1);
    math_Vector xsol(1, 4);
    xsol(1) = 1.2; xsol(2) = 2.0; xsol(3) = 2.0; xsol(4) = 2.4;
    dump_func_eval(out, "chamfer_plpl_sol", ch, 2.0, xsol, 1e-6, true, false);

    BlendFunc_ChamfInv chinv(pl1, pl2, spineLin);
    chinv.Set(1.2, 2.4, 1);
    math_Vector xoff(1, 4);
    xoff(1) = 1.5; xoff(2) = 2.1; xoff(3) = 1.9; xoff(4) = 2.2;
    dump_inv_eval(out, "chamfer_inv", chinv, c2d, xoff);
  }

  // 7. ChAsym & ChAsymInv
  {
    BlendFunc_ChAsym ca(pl1, pl2, spineLin);
    ca.Set(1.5, 0.7, 1);
    math_Vector xoff(1, 4);
    xoff(1) = 1.5; xoff(2) = 2.0; xoff(3) = 2.0; xoff(4) = 1.2;
    dump_func_eval(out, "chasym_plpl", ca, 2.0, xoff, 1e-6, false, false);

    BlendFunc_ChAsymInv cainv(pl1, pl2, spineLin);
    cainv.Set(1.5, 0.7, 1);
    dump_inv_eval(out, "chasym_inv", cainv, c2d, xoff);
  }

  // 8. ConstThroat & ConstThroatInv
  {
    BlendFunc_ConstThroat ct(pl1, pl2, spineLin);
    ct.Set(1.5, 1.5, 1);
    double d_eq = 1.5 * std::sqrt(2.0);
    math_Vector xsol(1, 4);
    xsol(1) = d_eq; xsol(2) = 2.0; xsol(3) = 2.0; xsol(4) = d_eq;
    dump_func_eval(out, "constthroat_sol", ct, 2.0, xsol, 1e-6, true, false);

    BlendFunc_ConstThroatInv ctinv(pl1, pl2, spineLin);
    ctinv.Set(1.5, 1.5, 1);
    math_Vector xoff(1, 4);
    xoff(1) = 1.5; xoff(2) = 2.1; xoff(3) = 1.9; xoff(4) = 1.8;
    dump_inv_eval(out, "constthroat_inv", ctinv, c2d, xoff);
  }

  // 9. ConstThroatWithPenetration & Inv
  {
    BlendFunc_ConstThroatWithPenetration ctp(pl1, pl2, spineLin);
    ctp.Set(1.2, 2.0, 1);
    math_Vector xoff(1, 4);
    xoff(1) = 1.6; xoff(2) = 2.0; xoff(3) = 2.0; xoff(4) = 2.2;
    dump_func_eval(out, "constthroatpen_off", ctp, 2.0, xoff, 1e-6, false, false);

    BlendFunc_ConstThroatWithPenetrationInv ctpinv(pl1, pl2, spineLin);
    ctpinv.Set(1.2, 2.0, 1);
    dump_inv_eval(out, "constthroatpen_inv", ctpinv, c2d, xoff);
  }

  // 10. Ruled & RuledInv
  {
    BlendFunc_Ruled rl(pl1, pl2, spineLin);
    rl.Set(1);
    math_Vector x(1, 4);
    x(1) = 1.5; x(2) = 2.0; x(3) = 2.0; x(4) = 1.5;
    dump_func_eval(out, "ruled_plpl", rl, 2.0, x, 1e-6, false, false);

    BlendFunc_RuledInv rlinv(pl1, pl2, spineLin);
    math_Vector xoff(1, 4);
    xoff(1) = 1.5; xoff(2) = 2.1; xoff(3) = 1.9; xoff(4) = 1.3;
    dump_inv_eval(out, "ruled_inv", rlinv, c2d, xoff);
  }

  // 11. CSConstRad & CSCircular
  {
    BlendFunc_CSConstRad cscr(pl1, spineLin, spineCirc);
    cscr.Set(BlendFunc_Rational);
    cscr.Set(1.5, 1);
    cscr.Set(2.0);
    math_Vector x(1, 3), f(1, 3);
    math_Matrix d(1, 3, 1, 3);
    x(1) = 1.5; x(2) = 2.0; x(3) = 0.2;
    bool vok = cscr.Value(x, f);
    bool dok = cscr.Derivatives(x, d);
    bool iss = cscr.IsSolution(x, 1e-6);
    std::string s = "{\"kind\":\"csconstrad\",\"vok\":" + std::string(vok ? "true" : "false")
      + ",\"dok\":" + std::string(dok ? "true" : "false")
      + ",\"issol\":" + std::string(iss ? "true" : "false")
      + ",\"f\":" + vec_to_json(f) + ",\"d\":" + mat_to_json(d) + "}";
    out.case_(s);

    BlendFunc_CSCircular csc(pl1, spineLin, spineCirc, new Law_Constant());
    csc.Set(BlendFunc_Rational);
    csc.Set(1.5, 1);
    csc.Set(2.0);
    vok = csc.Value(x, f);
    dok = csc.Derivatives(x, d);
    iss = csc.IsSolution(x, 1e-6);
    s = "{\"kind\":\"cscircular\",\"vok\":" + std::string(vok ? "true" : "false")
      + ",\"dok\":" + std::string(dok ? "true" : "false")
      + ",\"issol\":" + std::string(iss ? "true" : "false")
      + ",\"f\":" + vec_to_json(f) + ",\"d\":" + mat_to_json(d) + "}";
    out.case_(s);
  }

  out.end();
  return 0;
}
