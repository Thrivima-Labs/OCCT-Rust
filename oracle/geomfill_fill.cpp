// Oracle for occt-geomfill Filling, BezierCurves, BSplineCurves, Profiler, Generator, AppSurf.
#include "geomfill_common.hxx"

#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <GeomFill_AppSurf.hxx>
#include <GeomFill_BSplineCurves.hxx>
#include <GeomFill_BezierCurves.hxx>
#include <GeomFill_Coons.hxx>
#include <GeomFill_Curved.hxx>
#include <GeomFill_Generator.hxx>
#include <GeomFill_Line.hxx>
#include <GeomFill_Profiler.hxx>
#include <GeomFill_SectionGenerator.hxx>
#include <GeomFill_Stretch.hxx>
#include <Standard_Failure.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_HArray1.hxx>

#include <vector>

using namespace gf;

static std::string bezSurfToJson(const occ::handle<Geom_BezierSurface>& s) {
  int nu = s->NbUPoles(), nv = s->NbVPoles();
  std::vector<double> poles(nu * nv * 3), weights(nu * nv);
  for (int i = 1; i <= nu; ++i) {
    for (int j = 1; j <= nv; ++j) {
      gp_Pnt p = s->Pole(i, j);
      int idx = (i - 1) * nv + (j - 1);
      poles[idx * 3] = p.X();
      poles[idx * 3 + 1] = p.Y();
      poles[idx * 3 + 2] = p.Z();
      weights[idx] = s->Weight(i, j);
    }
  }
  JObj j;
  j.i("nu", nu); j.i("nv", nv);
  j.i("udeg", s->UDegree()); j.i("vdeg", s->VDegree());
  j.b("urat", s->IsURational()); j.b("vrat", s->IsVRational());
  j.da("p", poles); j.da("w", weights);
  return j.done();
}

static std::string bsSurfToJson(const occ::handle<Geom_BSplineSurface>& s) {
  int nu = s->NbUPoles(), nv = s->NbVPoles();
  int nuk = s->NbUKnots(), nvk = s->NbVKnots();
  std::vector<double> poles(nu * nv * 3), weights(nu * nv), uk(nuk), vk(nvk);
  std::vector<int> um(nuk), vm(nvk);
  for (int i = 1; i <= nu; ++i) {
    for (int j = 1; j <= nv; ++j) {
      gp_Pnt p = s->Pole(i, j);
      int idx = (i - 1) * nv + (j - 1);
      poles[idx * 3] = p.X();
      poles[idx * 3 + 1] = p.Y();
      poles[idx * 3 + 2] = p.Z();
      weights[idx] = s->Weight(i, j);
    }
  }
  for (int i = 1; i <= nuk; ++i) { uk[i - 1] = s->UKnot(i); um[i - 1] = s->UMultiplicity(i); }
  for (int i = 1; i <= nvk; ++i) { vk[i - 1] = s->VKnot(i); vm[i - 1] = s->VMultiplicity(i); }
  JObj j;
  j.i("nu", nu); j.i("nv", nv);
  j.i("udeg", s->UDegree()); j.i("vdeg", s->VDegree());
  j.b("uper", s->IsUPeriodic()); j.b("vper", s->IsVPeriodic());
  j.da("p", poles); j.da("w", weights);
  j.da("uk", uk); j.ia("um", um);
  j.da("vk", vk); j.ia("vm", vm);
  return j.done();
}

static std::string fillingToJson(const GeomFill_Filling& f) {
  int nu = f.NbUPoles(), nv = f.NbVPoles();
  NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
  f.Poles(P);
  std::vector<double> poles(nu * nv * 3);
  for (int i = 1; i <= nu; ++i) {
    for (int j = 1; j <= nv; ++j) {
      gp_Pnt p = P(i, j);
      int idx = (i - 1) * nv + (j - 1);
      poles[idx * 3] = p.X();
      poles[idx * 3 + 1] = p.Y();
      poles[idx * 3 + 2] = p.Z();
    }
  }
  JObj j;
  j.i("nu", nu); j.i("nv", nv);
  j.b("rat", f.isRational());
  j.da("p", poles);
  if (f.isRational()) {
    NCollection_Array2<double> W(1, nu, 1, nv);
    f.Weights(W);
    std::vector<double> weights(nu * nv);
    for (int i = 1; i <= nu; ++i)
      for (int j = 1; j <= nv; ++j)
        weights[(i - 1) * nv + (j - 1)] = W(i, j);
    j.da("w", weights);
  }
  return j.done();
}

static std::vector<double> flatPnts(const NCollection_Array1<gp_Pnt>& a) {
  std::vector<double> v;
  for (int i = a.Lower(); i <= a.Upper(); ++i) {
    v.push_back(a(i).X()); v.push_back(a(i).Y()); v.push_back(a(i).Z());
  }
  return v;
}

static std::vector<double> flatDoubles(const NCollection_Array1<double>& a) {
  std::vector<double> v;
  for (int i = a.Lower(); i <= a.Upper(); ++i) v.push_back(a(i));
  return v;
}

static occ::handle<Geom_BezierCurve> makeBez(Rng& r, gp_Pnt p0, gp_Pnt p1, int deg, bool rat) {
  NCollection_Array1<gp_Pnt> poles(1, deg + 1);
  poles(1) = p0;
  poles(deg + 1) = p1;
  for (int i = 2; i <= deg; ++i) {
    double t = (double)(i - 1) / deg;
    poles(i) = gp_Pnt(
      p0.X() * (1 - t) + p1.X() * t + r.uniform(-1.5, 1.5),
      p0.Y() * (1 - t) + p1.Y() * t + r.uniform(-1.5, 1.5),
      p0.Z() * (1 - t) + p1.Z() * t + r.uniform(-1.5, 1.5));
  }
  if (rat) {
    NCollection_Array1<double> w(1, deg + 1);
    for (int i = 1; i <= deg + 1; ++i) w(i) = r.uniform(0.5, 2.5);
    return new Geom_BezierCurve(poles, w);
  }
  return new Geom_BezierCurve(poles);
}

static occ::handle<Geom_BSplineCurve> makeBSBetween(Rng& r, gp_Pnt p0, gp_Pnt p1, int deg, int nint, bool rat, double k0 = 0.0, double k1 = 1.0) {
  int nk = nint + 2;
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) knots(i) = k0 + (k1 - k0) * ((double)(i - 1) / (nk - 1));
  mults(1) = deg + 1; mults(nk) = deg + 1;
  for (int i = 2; i < nk; ++i) mults(i) = 1;
  int np = deg + 1 + nint;
  NCollection_Array1<gp_Pnt> poles(1, np);
  poles(1) = p0; poles(np) = p1;
  for (int i = 2; i < np; ++i) {
    double t = (double)(i - 1) / (np - 1);
    poles(i) = gp_Pnt(
      p0.X() * (1 - t) + p1.X() * t + r.uniform(-1.2, 1.2),
      p0.Y() * (1 - t) + p1.Y() * t + r.uniform(-1.2, 1.2),
      p0.Z() * (1 - t) + p1.Z() * t + r.uniform(-1.2, 1.2));
  }
  if (rat) {
    NCollection_Array1<double> w(1, np);
    for (int i = 1; i <= np; ++i) w(i) = r.uniform(0.4, 2.5);
    return new Geom_BSplineCurve(poles, w, knots, mults, deg, false);
  }
  return new Geom_BSplineCurve(poles, knots, mults, deg, false);
}

int main() {
  Rng r(0x1b00001ULL);
  oracle::Out out;
  out.begin("geomfill_fill");

  // 1. GeomFill_Stretch, Coons, Curved (4-curve & 2-curve, rational & non-rational)
  for (int i = 0; i < 36; ++i) {
    int nu = 2 + (i % 5); // 2..6 (covers >4 for Coons degree elevation)
    int nv = 2 + ((i / 5) % 5);
    bool rat = (i % 2 == 1);
    int style = i % 3; // 0: Stretch, 1: Coons, 2: Curved
    NCollection_Array1<gp_Pnt> p1(1, nu), p3(1, nu), p2(1, nv), p4(1, nv);
    NCollection_Array1<double> w1(1, nu), w3(1, nu), w2(1, nv), w4(1, nv);
    gp_Pnt c00(0, 0, r.uniform(-1, 1)), c10(3, 0, r.uniform(-1, 1)),
           c11(3, 3, r.uniform(-1, 1)), c01(0, 3, r.uniform(-1, 1));
    for (int k = 1; k <= nu; ++k) {
      double t = (double)(k - 1) / (nu - 1);
      p1(k) = gp_Pnt(3 * t, r.uniform(-0.4, 0.4), c00.Z() * (1 - t) + c10.Z() * t + r.uniform(-0.5, 0.5));
      p3(k) = gp_Pnt(3 * t, 3 + r.uniform(-0.4, 0.4), c01.Z() * (1 - t) + c11.Z() * t + r.uniform(-0.5, 0.5));
      w1(k) = r.uniform(0.5, 2.0); w3(k) = r.uniform(0.5, 2.0);
    }
    for (int k = 1; k <= nv; ++k) {
      double t = (double)(k - 1) / (nv - 1);
      p2(k) = gp_Pnt(3 + r.uniform(-0.4, 0.4), 3 * t, c10.Z() * (1 - t) + c11.Z() * t + r.uniform(-0.5, 0.5));
      p4(k) = gp_Pnt(r.uniform(-0.4, 0.4), 3 * t, c00.Z() * (1 - t) + c01.Z() * t + r.uniform(-0.5, 0.5));
      w2(k) = r.uniform(0.5, 2.0); w4(k) = r.uniform(0.5, 2.0);
    }
    GeomFill_Filling f;
    if (style == 0) {
      f = rat ? GeomFill_Stretch(p1, p2, p3, p4, w1, w2, w3, w4) : GeomFill_Stretch(p1, p2, p3, p4);
    } else if (style == 1) {
      f = rat ? GeomFill_Coons(p1, p2, p3, p4, w1, w2, w3, w4) : GeomFill_Coons(p1, p2, p3, p4);
    } else {
      f = rat ? GeomFill_Curved(p1, p2, p3, p4, w1, w2, w3, w4) : GeomFill_Curved(p1, p2, p3, p4);
    }
    JObj o; o.str("op", "filling4");
    o.i("style", style); o.b("rat", rat);
    o.da("p1", flatPnts(p1)); o.da("p2", flatPnts(p2));
    o.da("p3", flatPnts(p3)); o.da("p4", flatPnts(p4));
    if (rat) {
      o.da("w1", flatDoubles(w1)); o.da("w2", flatDoubles(w2));
      o.da("w3", flatDoubles(w3)); o.da("w4", flatDoubles(w4));
    }
    o.raw("out", fillingToJson(f));
    out.case_(o.done());
  }
  for (int i = 0; i < 12; ++i) {
    int nu = 2 + (i % 4), nv = 2 + ((i / 4) % 4);
    bool rat = (i % 2 == 1);
    NCollection_Array1<gp_Pnt> p1(1, nu), p2(1, nv);
    NCollection_Array1<double> w1(1, nu), w2(1, nv);
    for (int k = 1; k <= nu; ++k) { p1(k) = gp_Pnt(k - 1, r.uniform(-1, 1), r.uniform(-1, 1)); w1(k) = r.uniform(0.5, 2.0); }
    p2(1) = p1(1);
    for (int k = 2; k <= nv; ++k) { p2(k) = gp_Pnt(r.uniform(-1, 1), k - 1, r.uniform(-1, 1)); }
    for (int k = 1; k <= nv; ++k) w2(k) = r.uniform(0.5, 2.0);
    GeomFill_Filling f = rat ? GeomFill_Curved(p1, p2, w1, w2) : GeomFill_Curved(p1, p2);
    JObj o; o.str("op", "filling2");
    o.b("rat", rat);
    o.da("p1", flatPnts(p1)); o.da("p2", flatPnts(p2));
    if (rat) { o.da("w1", flatDoubles(w1)); o.da("w2", flatDoubles(w2)); }
    o.raw("out", fillingToJson(f));
    out.case_(o.done());
  }

  // 2. GeomFill_BezierCurves (4, 3, 2 curves, all styles)
  for (int i = 0; i < 24; ++i) {
    int style = i % 3;
    bool rat = (i / 3) % 2 == 1;
    gp_Pnt a(0, 0, 0), b(4, 0, 0.5), c(4, 4, -0.5), d(0, 4, 1.0);
    auto c1 = makeBez(r, a, b, 2 + (i % 3), rat);
    auto c2 = makeBez(r, c, b, 2 + ((i + 1) % 3), rat); // reversed intentionally
    auto c3 = makeBez(r, c, d, 1 + (i % 4), false);
    auto c4 = makeBez(r, a, d, 2 + ((i + 2) % 3), rat);
    JObj o; o.str("op", "bez4");
    o.i("style", style);
    o.raw("c1", geomBezToJson(c1)); o.raw("c2", geomBezToJson(c2));
    o.raw("c3", geomBezToJson(c3)); o.raw("c4", geomBezToJson(c4));
    GeomFill_BezierCurves gf(c1, c2, c3, c4, (GeomFill_FillingStyle)style);
    o.raw("out", bezSurfToJson(gf.Surface()));
    out.case_(o.done());
  }
  for (int i = 0; i < 12; ++i) {
    int style = i % 3;
    bool rat = (i % 2 == 1);
    gp_Pnt a(0, 0, 0), b(3, 0, 0.3), c(3, 3, 0.7), d(0, 3, 0.0);
    auto c1 = makeBez(r, a, b, 2, rat);
    auto c2 = makeBez(r, b, c, 3, false);
    auto c3 = makeBez(r, c, d, 2, rat);
    JObj o; o.str("op", "bez3");
    o.i("style", style);
    o.raw("c1", geomBezToJson(c1)); o.raw("c2", geomBezToJson(c2)); o.raw("c3", geomBezToJson(c3));
    GeomFill_BezierCurves gf(c1, c2, c3, (GeomFill_FillingStyle)style);
    o.raw("out", bezSurfToJson(gf.Surface()));
    out.case_(o.done());
  }
  for (int i = 0; i < 12; ++i) {
    int style = i % 3;
    bool rat = (i % 2 == 1);
    gp_Pnt a(0, 0, 0), b(3, 0, 0.2), c(0, 3, 0.8);
    auto c1 = makeBez(r, a, b, 2, rat);
    auto c2 = (style == 2) ? makeBez(r, a, c, 3, rat) : makeBez(r, gp_Pnt(0, 3, 0), gp_Pnt(3, 3, 0.5), 3, false);
    JObj o; o.str("op", "bez2");
    o.i("style", style);
    o.raw("c1", geomBezToJson(c1)); o.raw("c2", geomBezToJson(c2));
    GeomFill_BezierCurves gf(c1, c2, (GeomFill_FillingStyle)style);
    o.raw("out", bezSurfToJson(gf.Surface()));
    out.case_(o.done());
  }

  // 3. GeomFill_BSplineCurves (4, 3, 2 curves, all styles)
  for (int i = 0; i < 24; ++i) {
    int style = i % 3;
    bool rat = (i / 3) % 2 == 1;
    gp_Pnt a(0, 0, 0), b(4, 0, 0.5), c(4, 4, -0.5), d(0, 4, 1.0);
    auto c1 = makeBSBetween(r, a, b, 3, 1 + (i % 2), rat, 0.0, 2.0);
    auto c2 = makeBSBetween(r, b, c, 2 + (i % 2), 1, false, 0.0, 1.5);
    auto c3 = makeBSBetween(r, d, c, 2 + (i % 2), 2, rat, 1.0, 4.0);
    auto c4 = makeBSBetween(r, a, d, 3, 1, rat, -1.0, 1.0);
    JObj o; o.str("op", "bs4");
    o.i("style", style);
    o.raw("c1", geomBSToJson(c1)); o.raw("c2", geomBSToJson(c2));
    o.raw("c3", geomBSToJson(c3)); o.raw("c4", geomBSToJson(c4));
    try {
      GeomFill_BSplineCurves gf(c1, c2, c3, c4, (GeomFill_FillingStyle)style);
      o.raw("out", bsSurfToJson(gf.Surface()));
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }
  for (int i = 0; i < 12; ++i) {
    int style = i % 3;
    bool rat = (i % 2 == 1);
    gp_Pnt a(0, 0, 0), b(3, 0, 0.3), c(3, 3, 0.7), d(0, 3, 0.0);
    auto c1 = makeBSBetween(r, a, b, 3, 1, rat, 0.0, 1.0);
    auto c2 = makeBSBetween(r, b, c, 3, 1, false, 0.0, 2.0);
    auto c3 = makeBSBetween(r, c, d, 2, 1, rat, 0.0, 1.0);
    JObj o; o.str("op", "bs3");
    o.i("style", style);
    o.raw("c1", geomBSToJson(c1)); o.raw("c2", geomBSToJson(c2)); o.raw("c3", geomBSToJson(c3));
    try {
      GeomFill_BSplineCurves gf(c1, c2, c3, (GeomFill_FillingStyle)style);
      o.raw("out", bsSurfToJson(gf.Surface()));
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }
  for (int i = 0; i < 12; ++i) {
    int style = i % 3;
    bool rat = (i % 2 == 1);
    gp_Pnt a(0, 0, 0), b(3, 0, 0.2), c(0, 3, 0.8);
    auto c1 = makeBSBetween(r, a, b, 3, 1, rat, 0.0, 1.0);
    auto c2 = (style == 2) ? makeBSBetween(r, a, c, 2, 1, rat, 0.0, 2.0)
                           : makeBSBetween(r, gp_Pnt(0, 3, 0), gp_Pnt(3, 3, 0.5), 2, 2, false, 0.0, 3.0);
    JObj o; o.str("op", "bs2");
    o.i("style", style);
    o.raw("c1", geomBSToJson(c1)); o.raw("c2", geomBSToJson(c2));
    try {
      GeomFill_BSplineCurves gf(c1, c2, (GeomFill_FillingStyle)style);
      o.raw("out", bsSurfToJson(gf.Surface()));
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }

  // Error case: non-joining curves in CurvedStyle
  {
    auto c1 = makeBez(r, gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0), 1, false);
    auto c2 = makeBez(r, gp_Pnt(5, 5, 5), gp_Pnt(6, 5, 5), 1, false);
    JObj o; o.str("op", "bez2_err");
    o.raw("c1", geomBezToJson(c1)); o.raw("c2", geomBezToJson(c2));
    try { GeomFill_BezierCurves gf(c1, c2, GeomFill_CurvedStyle); o.i("ok", 1); }
    catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 4. GeomFill_Generator (BSpline curves)
  for (int i = 0; i < 8; ++i) {
    bool rat = (i % 2 == 1);
    auto c1 = makeBSBetween(r, gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), 2 + (i % 2), 1, rat, 0.0, 1.0);
    auto c2 = makeBSBetween(r, gp_Pnt(0, 0, 2), gp_Pnt(4, 0.5, 2), 3, 2, false, 0.0, 2.0);
    auto c3 = makeBSBetween(r, gp_Pnt(0, 0, 4), gp_Pnt(4, 0, 4), 2, 1, rat, 0.0, 1.5);
    GeomFill_Generator gen;
    gen.AddCurve(c1); gen.AddCurve(c2); gen.AddCurve(c3);
    gen.Perform(1e-6);
    auto surf = occ::down_cast<Geom_BSplineSurface>(gen.Surface());
    JObj o; o.str("op", "generator");
    o.raw("c1", geomBSToJson(c1)); o.raw("c2", geomBSToJson(c2)); o.raw("c3", geomBSToJson(c3));
    o.raw("out", bsSurfToJson(surf));
    out.case_(o.done());
  }

  // 5. GeomFill_Generator with circles (exercises GeomConvert_ApproxCurve!)
  for (int i = 0; i < 3; ++i) {
    double r1 = 1.0 + 0.5 * i, r2 = 2.0 + 0.3 * i;
    occ::handle<Geom_Circle> c1 = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), r1);
    occ::handle<Geom_Circle> c2 = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 3), gp_Dir(0, 0, 1)), r2);
    GeomFill_Generator gen;
    gen.AddCurve(c1); gen.AddCurve(c2);
    gen.Perform(1e-6);
    auto surf = occ::down_cast<Geom_BSplineSurface>(gen.Surface());
    JObj o; o.str("op", "generator_circ");
    o.d("r1", r1); o.d("r2", r2);
    o.raw("out", bsSurfToJson(surf));
    out.case_(o.done());
  }

  // 6. GeomFill_AppSurf (via SectionGenerator)
  for (int i = 0; i < 8; ++i) {
    bool sp_approx = (i % 2 == 1);
    bool known_p = ((i / 2) % 2 == 1);
    int nsec = 4 + (i % 2);
    GeomFill_SectionGenerator sg;
    JObj o; o.str("op", "appsurf");
    o.b("sp", sp_approx); o.b("kp", known_p); o.i("nsec", nsec);
    std::vector<double> params;
    for (int k = 0; k < nsec; ++k) {
      double z = k * 1.5;
      auto c = makeBSBetween(r, gp_Pnt(0, 0, z), gp_Pnt(3 + 0.4 * k, 0.2 * k, z), 3, 1, (i % 4 == 3), 0.0, 1.0);
      sg.AddCurve(c);
      o.raw(("c" + std::to_string(k)).c_str(), geomBSToJson(c));
      params.push_back(k * 0.7);
    }
    sg.Perform(1e-6);
    occ::handle<NCollection_HArray1<double>> hpar = new NCollection_HArray1<double>(1, nsec);
    for (int k = 0; k < nsec; ++k) hpar->SetValue(k + 1, params[k]);
    sg.SetParam(hpar);
    o.da("params", params);
    occ::handle<GeomFill_Line> lin = new GeomFill_Line(nsec);
    GeomFill_AppSurf app(3, 8, 1e-4, 1e-4, 15, known_p);
    app.Perform(lin, sg, sp_approx);
    o.b("done", app.IsDone());
    if (app.IsDone()) {
      int ud, vd, nu, nv, nuk, nvk;
      app.SurfShape(ud, vd, nu, nv, nuk, nvk);
      NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
      NCollection_Array2<double> W(1, nu, 1, nv);
      NCollection_Array1<double> UK(1, nuk), VK(1, nvk);
      NCollection_Array1<int> UM(1, nuk), VM(1, nvk);
      app.Surface(P, W, UK, VK, UM, VM);
      std::vector<double> poles(nu * nv * 3), weights(nu * nv), uk(nuk), vk(nvk);
      std::vector<int> um(nuk), vm(nvk);
      for (int a = 1; a <= nu; ++a)
        for (int b = 1; b <= nv; ++b) {
          int idx = (a - 1) * nv + (b - 1);
          poles[idx * 3] = P(a, b).X(); poles[idx * 3 + 1] = P(a, b).Y(); poles[idx * 3 + 2] = P(a, b).Z();
          weights[idx] = W(a, b);
        }
      for (int a = 1; a <= nuk; ++a) { uk[a - 1] = UK(a); um[a - 1] = UM(a); }
      for (int a = 1; a <= nvk; ++a) { vk[a - 1] = VK(a); vm[a - 1] = VM(a); }
      JObj sj;
      sj.i("nu", nu); sj.i("nv", nv); sj.i("udeg", ud); sj.i("vdeg", vd);
      sj.da("p", poles); sj.da("w", weights);
      sj.da("uk", uk); sj.ia("um", um); sj.da("vk", vk); sj.ia("vm", vm);
      double t3, t2; app.TolReached(t3, t2);
      sj.d("t3", t3); sj.d("t2", t2);
      o.raw("out", sj.done());
    }
    out.case_(o.done());
  }

  out.end();
  return 0;
}
