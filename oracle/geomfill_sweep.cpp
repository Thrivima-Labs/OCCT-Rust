// Oracle for occt-geomfill LocationLaw, SectionLaw, NSections, LocationDraft, and Sweep.
#include "geomfill_common.hxx"

#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomFill_ConstantBiNormal.hxx>
#include <GeomFill_CorrectedFrenet.hxx>
#include <GeomFill_CurveAndTrihedron.hxx>
#include <GeomFill_EvolvedSection.hxx>
#include <GeomFill_Fixed.hxx>
#include <GeomFill_Frenet.hxx>
#include <GeomFill_LocationDraft.hxx>
#include <GeomFill_NSections.hxx>
#include <GeomFill_Sweep.hxx>
#include <GeomFill_UniformSection.hxx>
#include <Law_Linear.hxx>
#include <Law_S.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Mat.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#include <vector>

using namespace gf;

static void pushMat(std::vector<double>& out, const gp_Mat& m) {
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j)
      out.push_back(m.Value(i, j));
}

static void pushVec(std::vector<double>& out, const gp_Vec& v) {
  out.push_back(v.X()); out.push_back(v.Y()); out.push_back(v.Z());
}

static void pushPnt(std::vector<double>& out, const gp_Pnt& p) {
  out.push_back(p.X()); out.push_back(p.Y()); out.push_back(p.Z());
}

static occ::handle<Geom_BSplineCurve> makeSpineBS(Rng& r, int npts, bool inflection) {
  int deg = 3;
  int nk = npts - deg + 1;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) knots(i) = (double)(i - 1) / (nk - 1) * 4.0;
  mults(1) = deg + 1; mults(nk) = deg + 1;
  for (int i = 2; i < nk; ++i) mults(i) = 1;
  NCollection_Array1<gp_Pnt> poles(1, npts);
  for (int i = 1; i <= npts; ++i) {
    double t = (double)(i - 1) / (npts - 1) * 4.0;
    double x = inflection ? (t - 2.0) : (2.5 * std::cos(t));
    double y = inflection ? std::sin(t * 1.5) : (2.5 * std::sin(t));
    double z = inflection ? (0.3 * (t - 2.0) * (t - 2.0) * (t - 2.0)) : (0.8 * t + r.uniform(-0.1, 0.1));
    poles(i) = gp_Pnt(x, y, z);
  }
  return new Geom_BSplineCurve(poles, knots, mults, deg, false);
}

static occ::handle<Geom_BSplineCurve> makeSectionBS(Rng& r, int npts, double zoff, double scale) {
  int deg = 3;
  int nk = npts - deg + 1;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) knots(i) = (double)(i - 1) / (nk - 1);
  mults(1) = deg + 1; mults(nk) = deg + 1;
  for (int i = 2; i < nk; ++i) mults(i) = 1;
  NCollection_Array1<gp_Pnt> poles(1, npts);
  for (int i = 1; i <= npts; ++i) {
    double a = (double)(i - 1) / (npts - 1) * M_PI;
    poles(i) = gp_Pnt(scale * std::cos(a) + r.uniform(-0.05, 0.05),
                      scale * std::sin(a) + r.uniform(-0.05, 0.05),
                      zoff);
  }
  return new Geom_BSplineCurve(poles, knots, mults, deg, false);
}

static void evalSurfGrid(JObj& o, const occ::handle<Geom_Surface>& s, int nu = 5, int nv = 5) {
  double u1, u2, v1, v2;
  s->Bounds(u1, u2, v1, v2);
  o.da("bnds", {u1, u2, v1, v2});
  std::vector<double> pts;
  for (int i = 0; i < nu; ++i) {
    double u = u1 + (u2 - u1) * i / (nu - 1);
    for (int j = 0; j < nv; ++j) {
      double v = v1 + (v2 - v1) * j / (nv - 1);
      pushPnt(pts, s->Value(u, v));
    }
  }
  o.da("pts", pts);
}

static void evalLoc(JObj& o, GeomFill_LocationLaw& loc, const std::vector<double>& ts, int n2d = 0) {
  std::vector<double> d0, d1, d2, p2d_0, p2d_1, dp2d_1;
  std::vector<int> ok0, ok1, ok2;
  NCollection_Array1<gp_Pnt2d> a2d(1, std::max(1, n2d));
  NCollection_Array1<gp_Vec2d> da2d(1, std::max(1, n2d));
  NCollection_Array1<gp_Vec2d> d2a2d(1, std::max(1, n2d));
  for (double t : ts) {
    gp_Mat m, dm, d2m;
    gp_Vec v, dv, d2v;
    bool b0 = (n2d > 0) ? loc.D0(t, m, v, a2d) : loc.D0(t, m, v);
    ok0.push_back(b0 ? 1 : 0);
    if (b0) {
      pushMat(d0, m); pushVec(d0, v);
      for (int k = 1; k <= n2d; ++k) { p2d_0.push_back(a2d(k).X()); p2d_0.push_back(a2d(k).Y()); }
    }
    bool b1 = loc.D1(t, m, v, dm, dv, a2d, da2d);
    ok1.push_back(b1 ? 1 : 0);
    if (b1) {
      pushMat(d1, m); pushVec(d1, v); pushMat(d1, dm); pushVec(d1, dv);
      for (int k = 1; k <= n2d; ++k) {
        p2d_1.push_back(a2d(k).X()); p2d_1.push_back(a2d(k).Y());
        dp2d_1.push_back(da2d(k).X()); dp2d_1.push_back(da2d(k).Y());
      }
    }
    bool b2 = loc.D2(t, m, v, dm, dv, d2m, d2v, a2d, da2d, d2a2d);
    ok2.push_back(b2 ? 1 : 0);
    if (b2) { pushMat(d2, m); pushVec(d2, v); pushMat(d2, dm); pushVec(d2, dv); pushMat(d2, d2m); pushVec(d2, d2v); }
  }
  o.ia("ok0", ok0); o.da("d0", d0);
  o.ia("ok1", ok1); o.da("d1", d1);
  o.ia("ok2", ok2); o.da("d2", d2);
  if (n2d > 0) { o.da("p2d0", p2d_0); o.da("p2d1", p2d_1); o.da("dp2d1", dp2d_1); }
}

static void evalSec(JObj& o, GeomFill_SectionLaw& sec, const std::vector<double>& ts) {
  int np, nk, deg;
  sec.SectionShape(np, nk, deg);
  o.ia("shape", {np, nk, deg});
  NCollection_Array1<gp_Pnt> p(1, np);
  NCollection_Array1<gp_Vec> dp(1, np), d2p(1, np);
  NCollection_Array1<double> w(1, np), dw(1, np), d2w(1, np);
  std::vector<double> d0, d1, d2;
  std::vector<int> ok0, ok1, ok2;
  for (double t : ts) {
    bool b0 = sec.D0(t, p, w);
    ok0.push_back(b0 ? 1 : 0);
    if (b0) { for (int i = 1; i <= np; ++i) { pushPnt(d0, p(i)); d0.push_back(w(i)); } }
    bool b1 = sec.D1(t, p, dp, w, dw);
    ok1.push_back(b1 ? 1 : 0);
    if (b1) { for (int i = 1; i <= np; ++i) { pushPnt(d1, p(i)); pushVec(d1, dp(i)); d1.push_back(w(i)); d1.push_back(dw(i)); } }
    bool b2 = sec.D2(t, p, dp, d2p, w, dw, d2w);
    ok2.push_back(b2 ? 1 : 0);
    if (b2) { for (int i = 1; i <= np; ++i) { pushPnt(d2, p(i)); pushVec(d2, dp(i)); pushVec(d2, d2p(i)); d2.push_back(w(i)); d2.push_back(dw(i)); d2.push_back(d2w(i)); } }
  }
  o.ia("ok0", ok0); o.da("d0", d0);
  o.ia("ok1", ok1); o.da("d1", d1);
  o.ia("ok2", ok2); o.da("d2", d2);
  o.p3("bary", sec.BarycentreOfSurf());
  o.d("maxs", sec.MaximalSection());
}

int main() {
  Rng r(0x5ee0001ULL);
  oracle::Out out;
  out.begin("geomfill_sweep");

  // 1. CurveAndTrihedron (Frenet, CorrectedFrenet, Fixed, ConstantBiNormal)
  for (int i = 0; i < 4; ++i) {
    auto bs = makeSpineBS(r, 8, (i % 2 == 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    occ::handle<GeomFill_TrihedronLaw> tri;
    if (i == 0) tri = new GeomFill_Frenet();
    else if (i == 1) tri = new GeomFill_CorrectedFrenet(false);
    else if (i == 2) tri = new GeomFill_Fixed(gp_Vec(0, 0, 1), gp_Vec(1, 0, 0));
    else tri = new GeomFill_ConstantBiNormal(gp_Dir(0, 0, 1));
    GeomFill_CurveAndTrihedron loc(tri);
    loc.SetCurve(ac);
    std::vector<double> ts = {0.2, 1.1, 2.0, 2.9, 3.8};
    JObj o; o.str("op", "loc_cat"); o.i("kind", i);
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalLoc(o, loc, ts);
    gp_Mat am; gp_Vec av; loc.GetAverageLaw(am, av);
    std::vector<double> avg; pushMat(avg, am); pushVec(avg, av);
    o.da("avg", avg);
    out.case_(o.done());
  }

  // 2. LocationDraft with plane stop surface
  for (int i = 0; i < 3; ++i) {
    auto bs = makeSpineBS(r, 7, false);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(bs);
    double ang = 0.08 + 0.05 * i;
    occ::handle<Geom_Plane> pln = new Geom_Plane(gp_Pnt(0, 0, 6.0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Surface> gas = new GeomAdaptor_Surface(pln);
    GeomFill_LocationDraft loc(gp_Dir(0, 0, 1), ang);
    loc.SetCurve(ac);
    loc.SetStopSurf(gas);
    std::vector<double> ts = {0.3, 1.2, 2.1, 3.0, 3.7};
    JObj o; o.str("op", "loc_draft"); o.d("ang", ang);
    o.b("intersec", loc.IsIntersec());
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalLoc(o, loc, ts, loc.IsIntersec() ? 2 : 0);
    out.case_(o.done());
  }

  // 3. UniformSection (circle & BSpline)
  {
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5);
    GeomFill_UniformSection sec(circ, 0.0, 4.0);
    std::vector<double> ts = {0.0, 1.0, 2.5, 4.0};
    JObj o; o.str("op", "sec_unif_circ"); o.da("ts", ts);
    evalSec(o, sec, ts);
    out.case_(o.done());
  }
  {
    auto bs = makeSectionBS(r, 6, 0.0, 1.2);
    GeomFill_UniformSection sec(bs, 0.0, 4.0);
    std::vector<double> ts = {0.0, 1.0, 2.5, 4.0};
    JObj o; o.str("op", "sec_unif_bs"); o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalSec(o, sec, ts);
    out.case_(o.done());
  }

  // 4. EvolvedSection (Law_Linear & Law_S)
  for (int kind = 0; kind < 2; ++kind) {
    auto bs = makeSectionBS(r, 6, 0.0, 1.0);
    occ::handle<Law_Function> law;
    if (kind == 0) {
      occ::handle<Law_Linear> lin = new Law_Linear();
      lin->Set(0.0, 0.6, 4.0, 1.8);
      law = lin;
    } else {
      occ::handle<Law_S> ls = new Law_S();
      ls->Set(0.0, 0.7, 0.0, 4.0, 1.5, 0.0);
      law = ls;
    }
    GeomFill_EvolvedSection sec(bs, law);
    std::vector<double> ts = {0.0, 0.8, 2.0, 3.2, 4.0};
    JObj o; o.str("op", "sec_evolved"); o.i("kind", kind);
    o.raw("bs", geomBSToJson(bs)); o.da("ts", ts);
    evalSec(o, sec, ts);
    out.case_(o.done());
  }

  // 5. NSections (3 and 4 BSpline sections)
  for (int nsec = 3; nsec <= 4; ++nsec) {
    NCollection_Sequence<occ::handle<Geom_Curve>> seq;
    NCollection_Sequence<double> params;
    JObj o; o.str("op", "sec_nsections"); o.i("n", nsec);
    std::string arr = "[";
    for (int k = 0; k < nsec; ++k) {
      auto c = makeSectionBS(r, 6, (double)k * 1.5, 1.0 + 0.3 * k);
      seq.Append(c);
      params.Append((double)k / (nsec - 1));
      if (k > 0) arr += ",";
      arr += geomBSToJson(c);
    }
    arr += "]";
    o.raw("secs", arr);
    GeomFill_NSections sec(seq, params, 0.0, 1.0, 0.0, 1.0);
    std::vector<double> ts = {0.0, 0.25, 0.5, 0.75, 1.0};
    o.da("ts", ts);
    evalSec(o, sec, ts);
    double err_c = 0.0, err_k = 0.0;
    o.b("is_const", sec.IsConstant(err_c));
    o.b("is_conic", sec.IsConicalLaw(err_k));
    out.case_(o.done());
  }

  // 6. Sweep KPart: Line+Circle -> Cylinder, Line+Line -> Plane, Circle+Circle -> Torus
  {
    occ::handle<Geom_Line> spine = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(spine, 0.0, 5.0);
    occ::handle<GeomFill_Fixed> tri = new GeomFill_Fixed(gp_Vec(0, 0, 1), gp_Vec(1, 0, 0));
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(circ, 0.0, 5.0);
    GeomFill_Sweep sw(loc, true);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    JObj o; o.str("op", "sweep_kpart_cyl");
    o.b("done", sw.IsDone()); o.b("exch", sw.ExchangeUV());
    o.b("urev", sw.UReversed()); o.b("vrev", sw.VReversed());
    o.d("err", sw.ErrorOnSurface());
    evalSurfGrid(o, sw.Surface());
    out.case_(o.done());
  }
  {
    occ::handle<Geom_Line> spine = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(spine, 0.0, 5.0);
    occ::handle<GeomFill_Fixed> tri = new GeomFill_Fixed(gp_Vec(0, 0, 1), gp_Vec(1, 0, 0));
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    occ::handle<Geom_Line> lsec = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
    occ::handle<Geom_TrimmedCurve> tsec = new Geom_TrimmedCurve(lsec, -1.0, 2.0);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(tsec, 0.0, 5.0);
    GeomFill_Sweep sw(loc, true);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    JObj o; o.str("op", "sweep_kpart_plane");
    o.b("done", sw.IsDone()); o.b("exch", sw.ExchangeUV());
    o.b("urev", sw.UReversed()); o.b("vrev", sw.VReversed());
    o.d("err", sw.ErrorOnSurface());
    evalSurfGrid(o, sw.Surface());
    out.case_(o.done());
  }
  {
    occ::handle<Geom_Circle> spine = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(spine, 0.0, 2.0 * M_PI);
    occ::handle<GeomFill_Frenet> tri = new GeomFill_Frenet();
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), 1.0);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(circ, 0.0, 2.0 * M_PI);
    GeomFill_Sweep sw(loc, true);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    JObj o; o.str("op", "sweep_kpart_torus");
    o.b("done", sw.IsDone()); o.b("exch", sw.ExchangeUV());
    o.b("urev", sw.UReversed()); o.b("vrev", sw.VReversed());
    o.d("err", sw.ErrorOnSurface());
    evalSurfGrid(o, sw.Surface());
    out.case_(o.done());
  }

  // 7. Sweep BuildAll: 3D helix BSpline + uniform circle / BSpline / evolved / NSections
  for (int mode = 0; mode < 3; ++mode) {
    auto spine = makeSpineBS(r, 7, (mode == 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(spine);
    occ::handle<GeomFill_TrihedronLaw> tri;
    if (mode == 0) tri = new GeomFill_Frenet();
    else if (mode == 1) tri = new GeomFill_CorrectedFrenet(false);
    else tri = new GeomFill_Fixed(gp_Vec(0, 0, 1), gp_Vec(1, 0, 0));
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);

    occ::handle<GeomFill_SectionLaw> sec;
    JObj o; o.str("op", "sweep_all"); o.i("mode", mode);
    o.raw("spine", geomBSToJson(spine));
    if (mode == 0) {
      occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.5);
      sec = new GeomFill_UniformSection(circ, 0.0, 4.0);
    } else if (mode == 1) {
      auto sbs = makeSectionBS(r, 5, 0.0, 0.6);
      o.raw("sec", geomBSToJson(sbs));
      sec = new GeomFill_UniformSection(sbs, 0.0, 4.0);
    } else {
      auto sbs = makeSectionBS(r, 5, 0.0, 0.6);
      o.raw("sec", geomBSToJson(sbs));
      occ::handle<Law_Linear> lin = new Law_Linear();
      lin->Set(0.0, 0.5, 4.0, 1.4);
      sec = new GeomFill_EvolvedSection(sbs, lin);
    }
    GeomFill_Sweep sw(loc, false);
    sw.SetTolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    o.b("done", sw.IsDone());
    o.d("err", sw.ErrorOnSurface());
    if (sw.IsDone()) {
      auto bss = occ::down_cast<Geom_BSplineSurface>(sw.Surface());
      o.ia("shape", {bss->UDegree(), bss->VDegree(), bss->NbUPoles(), bss->NbVPoles(), bss->NbUKnots(), bss->NbVKnots()});
      evalSurfGrid(o, sw.Surface(), 5, 7);
    }
    out.case_(o.done());
  }

  // 8. Closed periodic BSpline spine sweep
  {
    int np = 6, deg = 3;
    NCollection_Array1<gp_Pnt> poles(1, np);
    NCollection_Array1<double> knots(1, np + 1);
    NCollection_Array1<int> mults(1, np + 1);
    for (int i = 1; i <= np; ++i) {
      double a = (double)(i - 1) / np * 2.0 * M_PI;
      poles(i) = gp_Pnt(3.0 * std::cos(a), 3.0 * std::sin(a), 0.4 * std::sin(2.0 * a));
    }
    for (int i = 1; i <= np + 1; ++i) { knots(i) = (double)(i - 1) / np * 2.0 * M_PI; mults(i) = 1; }
    occ::handle<Geom_BSplineCurve> psp = new Geom_BSplineCurve(poles, knots, mults, deg, true);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(psp);
    occ::handle<GeomFill_Frenet> tri = new GeomFill_Frenet();
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.4);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(circ, 0.0, 2.0 * M_PI);
    GeomFill_Sweep sw(loc, false);
    sw.SetTolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    JObj o; o.str("op", "sweep_periodic");
    o.raw("spine", geomBSToJson(psp));
    o.b("done", sw.IsDone());
    o.d("err", sw.ErrorOnSurface());
    if (sw.IsDone()) {
      auto bss = occ::down_cast<Geom_BSplineSurface>(sw.Surface());
      o.ia("shape", {bss->UDegree(), bss->VDegree(), bss->NbUPoles(), bss->NbVPoles(), bss->NbUKnots(), bss->NbVKnots()});
      evalSurfGrid(o, sw.Surface(), 5, 7);
    }
    out.case_(o.done());
  }

  // 9. Error cases
  {
    JObj o; o.str("op", "err_evolved_const");
    try {
      occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.0);
      occ::handle<Law_Linear> lin = new Law_Linear();
      lin->Set(0.0, 0.5, 1.0, 1.5);
      GeomFill_EvolvedSection sec(circ, lin);
      (void)sec.ConstantSection();
      o.i("ok", 1);
    } catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }
  {
    JObj o; o.str("op", "err_nsec_circl");
    try {
      NCollection_Sequence<occ::handle<Geom_Curve>> seq;
      seq.Append(makeSectionBS(r, 5, 0.0, 1.0));
      seq.Append(makeSectionBS(r, 5, 1.0, 1.5));
      GeomFill_NSections sec(seq);
      (void)sec.CirclSection(0.5);
      o.i("ok", 1);
    } catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }
  {
    JObj o; o.str("op", "err_unif_circl");
    try {
      occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.0);
      GeomFill_UniformSection sec(circ, 0.0, 1.0);
      (void)sec.CirclSection(0.5);
      o.i("ok", 1);
    } catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 10. KPart Circle+Line -> Cylinder / Cone
  for (int kind = 0; kind < 2; ++kind) {
    occ::handle<Geom_Circle> spine = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 3.0);
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(spine, 0.0, 2.0 * M_PI);
    occ::handle<GeomFill_Frenet> tri = new GeomFill_Frenet();
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    gp_Dir ldir = (kind == 0) ? gp_Dir(0, 1, 0) : gp_Dir(0.5, 1.0, 0.0);
    occ::handle<Geom_Line> lsec = new Geom_Line(gp_Pnt(0, 0, 0), ldir);
    occ::handle<Geom_TrimmedCurve> tsec = new Geom_TrimmedCurve(lsec, 0.0, 2.0);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(tsec, 0.0, 2.0 * M_PI);
    GeomFill_Sweep sw(loc, true);
    sw.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    JObj o; o.str("op", "sweep_kpart_rev_line"); o.i("kind", kind);
    o.b("done", sw.IsDone()); o.b("exch", sw.ExchangeUV());
    o.d("err", sw.ErrorOnSurface());
    if (sw.IsDone()) evalSurfGrid(o, sw.Surface());
    out.case_(o.done());
  }

  out.end();
  return 0;
}
