// Oracle for occt-geomfill TrihedronLaw family.
#include "geomfill_common.hxx"

#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_SphericalSurface.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomFill_ConstantBiNormal.hxx>
#include <GeomFill_CorrectedFrenet.hxx>
#include <GeomFill_Darboux.hxx>
#include <GeomFill_DiscreteTrihedron.hxx>
#include <GeomFill_DraftTrihedron.hxx>
#include <GeomFill_Fixed.hxx>
#include <GeomFill_Frenet.hxx>
#include <GeomFill_GuideTrihedronAC.hxx>
#include <GeomFill_GuideTrihedronPlan.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>

#include <vector>

using namespace gf;

static void evalTri(JObj& o, GeomFill_TrihedronLaw& law, const std::vector<double>& ts, bool doD2 = true) {
  std::vector<double> d0s, d1s, d2s;
  std::vector<int> ok0, ok1, ok2;
  for (double t : ts) {
    gp_Vec T, N, B, DT, DN, DB, D2T, D2N, D2B;
    bool b0 = law.D0(t, T, N, B);
    ok0.push_back(b0 ? 1 : 0);
    if (b0) {
      for (const gp_Vec* v : {&T, &N, &B}) { d0s.push_back(v->X()); d0s.push_back(v->Y()); d0s.push_back(v->Z()); }
    }
    bool b1 = law.D1(t, T, DT, N, DN, B, DB);
    ok1.push_back(b1 ? 1 : 0);
    if (b1) {
      for (const gp_Vec* v : {&T, &DT, &N, &DN, &B, &DB}) { d1s.push_back(v->X()); d1s.push_back(v->Y()); d1s.push_back(v->Z()); }
    }
    if (doD2) {
      bool b2 = law.D2(t, T, DT, D2T, N, DN, D2N, B, DB, D2B);
      ok2.push_back(b2 ? 1 : 0);
      if (b2) {
        for (const gp_Vec* v : {&T, &DT, &D2T, &N, &DN, &D2N, &B, &DB, &D2B}) { d2s.push_back(v->X()); d2s.push_back(v->Y()); d2s.push_back(v->Z()); }
      }
    }
  }
  o.ia("ok0", ok0); o.da("d0", d0s);
  o.ia("ok1", ok1); o.da("d1", d1s);
  if (doD2) { o.ia("ok2", ok2); o.da("d2", d2s); }
}

static occ::handle<Geom_BSplineCurve> makeHelixBS(Rng& r, int npts = 10, bool inflection = false) {
  int deg = 3;
  int np = npts;
  int nk = np - deg + 1;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) knots(i) = (double)(i - 1) / (nk - 1) * 4.0;
  mults(1) = deg + 1; mults(nk) = deg + 1;
  for (int i = 2; i < nk; ++i) mults(i) = 1;
  NCollection_Array1<gp_Pnt> poles(1, np);
  for (int i = 1; i <= np; ++i) {
    double t = (double)(i - 1) / (np - 1) * 4.0;
    double x = inflection ? (t - 2.0) : (2.5 * std::cos(t));
    double y = inflection ? std::sin(t * 1.5) : (2.5 * std::sin(t));
    double z = inflection ? (0.4 * (t - 2.0) * (t - 2.0) * (t - 2.0)) : (0.8 * t + r.uniform(-0.1, 0.1));
    poles(i) = gp_Pnt(x, y, z);
  }
  return new Geom_BSplineCurve(poles, knots, mults, deg, false);
}

int main() {
  Rng r(0x1c00001ULL);
  oracle::Out out;
  out.begin("geomfill_trihedron");

  // 1. Fixed
  for (int i = 0; i < 10; ++i) {
    gp_Vec T(randDir(r));
    gp_Vec N(randDir(r));
    JObj o; o.str("op", "fixed");
    o.v3("T", T); o.v3("N", N);
    try {
      GeomFill_Fixed law(T, N);
      std::vector<double> ts = {0.0, 0.5, 1.0};
      o.da("ts", ts);
      evalTri(o, law, ts);
      gp_Vec at, an, ab; law.GetAverageLaw(at, an, ab);
      o.v3("at", at); o.v3("an", an); o.v3("ab", ab);
    } catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }
  {
    JObj o; o.str("op", "fixed_err");
    try { GeomFill_Fixed law(gp_Vec(1, 0, 0), gp_Vec(1, 0.001, 0)); o.i("ok", 1); }
    catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 2. Frenet (line, circle, ellipse, 3D helix BSpline, inflection BSpline)
  {
    occ::handle<Geom_Line> lin = new Geom_Line(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 0.5));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(lin, 0.0, 5.0);
    GeomFill_Frenet law; law.SetCurve(ac);
    std::vector<double> ts = {0.0, 1.3, 2.7, 5.0};
    JObj o; o.str("op", "frenet_line"); o.da("ts", ts);
    evalTri(o, law, ts);
    gp_Vec at, an, ab; law.GetAverageLaw(at, an, ab);
    o.v3("at", at); o.v3("an", an); o.v3("ab", ab);
    out.case_(o.done());
  }
  for (int i = 0; i < 6; ++i) {
    double rad = r.uniform(0.8, 4.0);
    gp_Ax2 ax(gp_Pnt(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)), randDir(r));
    occ::handle<Geom_Circle> circ = new Geom_Circle(ax, rad);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(circ, 0.0, 2.0 * M_PI);
    GeomFill_Frenet law; law.SetCurve(ac);
    std::vector<double> ts = {0.0, 0.7, 1.9, 3.14, 5.2};
    JObj o; o.str("op", "frenet_circ");
    o.p3("loc", ax.Location()); o.dir3("dir", ax.Direction()); o.dir3("xdir", ax.XDirection());
    o.d("rad", rad); o.da("ts", ts);
    evalTri(o, law, ts);
    out.case_(o.done());
  }
  for (int i = 0; i < 10; ++i) {
    auto bs = makeHelixBS(r, 8 + (i % 4), (i % 2 == 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    GeomFill_Frenet law; law.SetCurve(ac);
    std::vector<double> ts = {0.1, 0.7, 1.3, 2.0, 2.7, 3.4, 3.9};
    JObj o; o.str("op", "frenet_bs");
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalTri(o, law, ts);
    o.i("nbi0", law.NbIntervals(GeomAbs_C0));
    o.i("nbi1", law.NbIntervals(GeomAbs_C1));
    gp_Vec at, an, ab; law.GetAverageLaw(at, an, ab);
    o.v3("at", at); o.v3("an", an); o.v3("ab", ab);
    out.case_(o.done());
  }

  // 3. ConstantBiNormal
  for (int i = 0; i < 8; ++i) {
    auto bs = makeHelixBS(r, 8, (i % 2 == 1));
    gp_Dir bn = randDir(r);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    GeomFill_ConstantBiNormal law(bn); law.SetCurve(ac);
    std::vector<double> ts = {0.2, 1.0, 1.8, 2.6, 3.5};
    JObj o; o.str("op", "const_bn");
    o.raw("bs", geomBSToJson(bs)); o.dir3("bn", bn); o.da("ts", ts);
    evalTri(o, law, ts);
    out.case_(o.done());
  }

  // 4. DraftTrihedron
  for (int i = 0; i < 8; ++i) {
    auto bs = makeHelixBS(r, 8, false);
    gp_Vec bn(0, 0, 1);
    double ang = r.uniform(-0.4, 0.4);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    GeomFill_DraftTrihedron law(bn, ang); law.SetCurve(ac);
    std::vector<double> ts = {0.2, 1.0, 1.8, 2.6, 3.5};
    JObj o; o.str("op", "draft");
    o.raw("bs", geomBSToJson(bs)); o.v3("bn", bn); o.d("ang", ang); o.da("ts", ts);
    evalTri(o, law, ts);
    gp_Vec at, an, ab; law.GetAverageLaw(at, an, ab);
    o.v3("at", at); o.v3("an", an); o.v3("ab", ab);
    out.case_(o.done());
  }

  // 5. DiscreteTrihedron
  for (int i = 0; i < 8; ++i) {
    auto bs = makeHelixBS(r, 9, (i % 2 == 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    GeomFill_DiscreteTrihedron law; law.SetCurve(ac);
    std::vector<double> ts = {0.0, 0.4, 1.1, 2.0, 2.9, 3.7, 4.0};
    JObj o; o.str("op", "discrete");
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalTri(o, law, ts);
    out.case_(o.done());
  }

  // 6. CorrectedFrenet
  for (int i = 0; i < 8; ++i) {
    auto bs = makeHelixBS(r, 9, (i % 2 == 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    GeomFill_CorrectedFrenet law(i % 2 == 1);
    bool isF = law.SetCurve(ac);
    std::vector<double> ts = {0.2, 0.9, 1.6, 2.3, 3.0, 3.7};
    JObj o; o.str("op", "corr_frenet");
    o.b("feval", i % 2 == 1); o.b("isf", isF);
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalTri(o, law, ts);
    o.i("best", (int)law.EvaluateBestMode());
    out.case_(o.done());
  }

  // 7. Darboux (on cylinder and sphere)
  for (int i = 0; i < 6; ++i) {
    bool is_sph = (i % 2 == 1);
    double rad = r.uniform(1.0, 4.0);
    occ::handle<Geom_Surface> surf;
    if (is_sph) surf = new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), rad);
    else surf = new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), rad);
    occ::handle<Geom2d_Line> c2d = new Geom2d_Line(gp_Pnt2d(0.2, 0.3), gp_Dir2d(1.0, is_sph ? 0.2 : 0.7));
    occ::handle<GeomAdaptor_Surface> gas = new GeomAdaptor_Surface(surf);
    occ::handle<Geom2dAdaptor_Curve> gac2 = new Geom2dAdaptor_Curve(c2d, 0.0, 2.0);
    occ::handle<Adaptor3d_CurveOnSurface> cos_c = new Adaptor3d_CurveOnSurface(gac2, gas);
    GeomFill_Darboux law; law.SetCurve(cos_c);
    std::vector<double> ts = {0.1, 0.6, 1.2, 1.8};
    JObj o; o.str("op", "darboux");
    o.b("sph", is_sph); o.d("rad", rad); o.da("ts", ts);
    evalTri(o, law, ts);
    out.case_(o.done());
  }

  // 8. GuideTrihedronAC and GuideTrihedronPlan
  for (int i = 0; i < 4; ++i) {
    auto path = makeHelixBS(r, 8, false);
    NCollection_Array1<gp_Pnt> gp(1, path->NbPoles());
    for (int k = 1; k <= path->NbPoles(); ++k) {
      gp_Pnt p = path->Pole(k);
      gp(k) = gp_Pnt(p.X() * 1.4 + 0.5, p.Y() * 1.4 - 0.3, p.Z() + 0.2);
    }
    NCollection_Array1<double> gk(1, path->NbKnots());
    NCollection_Array1<int> gm(1, path->NbKnots());
    path->Knots(gk); path->Multiplicities(gm);
    occ::handle<Geom_BSplineCurve> guide = new Geom_BSplineCurve(gp, gk, gm, path->Degree(), false);
    occ::handle<GeomAdaptor_Curve> ap = new GeomAdaptor_Curve(path);
    occ::handle<GeomAdaptor_Curve> ag = new GeomAdaptor_Curve(guide);
    std::vector<double> ts = {0.4, 1.2, 2.0, 2.8, 3.5};

    {
      GeomFill_GuideTrihedronAC law(ag);
      law.SetCurve(ap);
      JObj o; o.str("op", "guide_ac");
      o.raw("path", geomBSToJson(path)); o.raw("guide", geomBSToJson(guide)); o.da("ts", ts);
      evalTri(o, law, ts);
      out.case_(o.done());
    }
    {
      GeomFill_GuideTrihedronPlan law(ag);
      law.SetCurve(ap);
      JObj o; o.str("op", "guide_plan");
      o.raw("path", geomBSToJson(path)); o.raw("guide", geomBSToJson(guide)); o.da("ts", ts);
      evalTri(o, law, ts, true);
      out.case_(o.done());
    }
  }

  out.end();
  return 0;
}
