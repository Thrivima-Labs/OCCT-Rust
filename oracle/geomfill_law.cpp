// Oracle for occt-geomfill Law package.
#include "geomfill_common.hxx"

#include <Geom_Circle.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Law.hxx>
#include <Law_BSpFunc.hxx>
#include <Law_BSpline.hxx>
#include <Law_BSplineKnotSplitting.hxx>
#include <Law_Composite.hxx>
#include <Law_Constant.hxx>
#include <Law_Interpol.hxx>
#include <Law_Interpolate.hxx>
#include <Law_Linear.hxx>
#include <Law_S.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_HArray1.hxx>

#include <vector>

using namespace gf;

static occ::handle<Law_BSpline> makeRandBS(Rng& r, bool allowRat = true, bool allowPer = false) {
  int deg = 1 + (int)(r.next() % 4);
  bool per = allowPer && (r.next() % 3 == 0);
  int nk = per ? (deg + 2 + (int)(r.next() % 4)) : (2 + (int)(r.next() % 5));
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  double t = r.uniform(-5.0, 2.0);
  for (int i = 1; i <= nk; ++i) {
    knots(i) = t;
    t += r.uniform(0.2, 2.0);
  }
  if (per) {
    int m0 = 1 + (int)(r.next() % std::min(deg, 2));
    mults(1) = m0;
    mults(nk) = m0;
    for (int i = 2; i < nk; ++i) mults(i) = 1 + (int)(r.next() % std::min(deg, 2));
  } else {
    mults(1) = deg + 1;
    mults(nk) = deg + 1;
    for (int i = 2; i < nk; ++i) mults(i) = 1 + (int)(r.next() % deg);
  }
  int np = 0;
  if (per) {
    for (int i = 1; i < nk; ++i) np += mults(i);
  } else {
    for (int i = 1; i <= nk; ++i) np += mults(i);
    np -= deg + 1;
  }
  NCollection_Array1<double> poles(1, np);
  for (int i = 1; i <= np; ++i) poles(i) = r.uniform(-10.0, 10.0);
  bool rat = allowRat && (r.next() % 2 == 0);
  if (rat) {
    NCollection_Array1<double> weights(1, np);
    for (int i = 1; i <= np; ++i) weights(i) = r.uniform(0.2, 4.0);
    return new Law_BSpline(poles, weights, knots, mults, deg, per);
  }
  return new Law_BSpline(poles, knots, mults, deg, per);
}

static void evalLawFn(JObj& o, const occ::handle<Law_Function>& fn, const std::vector<double>& xs) {
  double f0, f1;
  fn->Bounds(f0, f1);
  o.d("f0", f0);
  o.d("f1", f1);
  std::vector<double> vals, d1s, d2s;
  for (double x : xs) {
    vals.push_back(fn->Value(x));
    double f, d, dd;
    fn->D1(x, f, d);
    d1s.push_back(f);
    d1s.push_back(d);
    fn->D2(x, f, d, dd);
    d2s.push_back(f);
    d2s.push_back(d);
    d2s.push_back(dd);
  }
  o.da("v", vals);
  o.da("d1", d1s);
  o.da("d2", d2s);
}

int main() {
  Rng r(0x1a00001ULL);
  oracle::Out out;
  out.begin("geomfill_law");

  // 1. Law_Constant
  for (int i = 0; i < 60; ++i) {
    double rad = r.uniform(-20.0, 20.0);
    double p0 = r.uniform(-5.0, 5.0);
    double p1 = p0 + r.uniform(0.1, 10.0);
    occ::handle<Law_Constant> lc = new Law_Constant();
    lc->Set(rad, p0, p1);
    std::vector<double> xs;
    for (int k = 0; k < 5; ++k) xs.push_back(p0 + (p1 - p0) * (k / 4.0));
    double t0 = p0 + (p1 - p0) * 0.25, t1 = p0 + (p1 - p0) * 0.75;
    JObj o;
    o.str("op", "const");
    o.d("rad", rad); o.d("p0", p0); o.d("p1", p1);
    o.da("xs", xs);
    evalLawFn(o, lc, xs);
    o.i("cont", (int)lc->Continuity());
    o.i("nbi", lc->NbIntervals(GeomAbs_CN));
    NCollection_Array1<double> iv(1, 2);
    lc->Intervals(iv, GeomAbs_CN);
    double iva[2] = {iv(1), iv(2)};
    o.da("iv", iva, 2);
    auto tr = lc->Trim(t0, t1, 1e-6);
    double tf, tl; tr->Bounds(tf, tl);
    o.d("t0", t0); o.d("t1", t1); o.d("tf", tf); o.d("tl", tl); o.d("tv", tr->Value(0.5*(t0+t1)));
    out.case_(o.done());
  }

  // 2. Law_Linear
  for (int i = 0; i < 60; ++i) {
    double p0 = r.uniform(-5.0, 5.0);
    double p1 = p0 + r.uniform(0.1, 10.0);
    double v0 = r.uniform(-10.0, 10.0);
    double v1 = r.uniform(-10.0, 10.0);
    occ::handle<Law_Linear> ll = new Law_Linear();
    ll->Set(p0, v0, p1, v1);
    std::vector<double> xs;
    for (int k = 0; k < 5; ++k) xs.push_back(p0 + (p1 - p0) * (k / 4.0));
    xs.push_back(p0 - 0.5);
    double t0 = p0 + (p1 - p0) * 0.2, t1 = p0 + (p1 - p0) * 0.8;
    JObj o;
    o.str("op", "linear");
    o.d("p0", p0); o.d("v0", v0); o.d("p1", p1); o.d("v1", v1);
    o.da("xs", xs);
    evalLawFn(o, ll, xs);
    auto tr = ll->Trim(t0, t1, 1e-6);
    double tf, tl; tr->Bounds(tf, tl);
    o.d("t0", t0); o.d("t1", t1); o.d("tf", tf); o.d("tl", tl); o.d("tv", tr->Value(0.5*(t0+t1)));
    out.case_(o.done());
  }

  // 3. Law_S
  for (int i = 0; i < 60; ++i) {
    double p0 = r.uniform(-5.0, 5.0);
    double p1 = p0 + r.uniform(0.2, 10.0);
    double v0 = r.uniform(-10.0, 10.0);
    double v1 = r.uniform(-10.0, 10.0);
    bool slopes = (i % 2 == 1);
    double d0 = slopes ? r.uniform(-5.0, 5.0) : 0.0;
    double d1 = slopes ? r.uniform(-5.0, 5.0) : 0.0;
    occ::handle<Law_S> ls = new Law_S();
    if (slopes) ls->Set(p0, v0, d0, p1, v1, d1);
    else ls->Set(p0, v0, p1, v1);
    std::vector<double> xs;
    for (int k = 0; k < 7; ++k) xs.push_back(p0 + (p1 - p0) * (k / 6.0));
    JObj o;
    o.str("op", "law_s");
    o.b("slopes", slopes);
    o.d("p0", p0); o.d("v0", v0); o.d("dv0", d0); o.d("p1", p1); o.d("v1", v1); o.d("dv1", d1);
    o.da("xs", xs);
    evalLawFn(o, ls, xs);
    o.raw("bs", lawBSToJson(ls->Curve()));
    out.case_(o.done());
  }

  // 4. Law_BSpline eval + local + ops + knot splitting
  for (int i = 0; i < 120; ++i) {
    auto b = makeRandBS(r, true, true);
    double f = b->FirstParameter(), l = b->LastParameter();
    std::vector<double> xs;
    for (int k = 0; k < 7; ++k) xs.push_back(f + (l - f) * (k / 6.0));
    if (b->IsPeriodic()) {
      xs.push_back(f - 0.37 * (l - f));
      xs.push_back(l + 0.53 * (l - f));
    }
    JObj o;
    o.str("op", "bs_eval");
    o.raw("in", lawBSToJson(b));
    o.da("xs", xs);
    std::vector<double> v0, v1, v2, v3, dn2;
    for (double x : xs) {
      double p, d1, d2, d3;
      b->D0(x, p); v0.push_back(p);
      b->D1(x, p, d1); v1.push_back(p); v1.push_back(d1);
      b->D2(x, p, d1, d2); v2.push_back(p); v2.push_back(d1); v2.push_back(d2);
      b->D3(x, p, d1, d2, d3); v3.push_back(p); v3.push_back(d1); v3.push_back(d2); v3.push_back(d3);
      dn2.push_back(b->DN(x, 2));
    }
    o.da("v0", v0);
    o.da("v1", v1);
    o.da("v2", v2);
    o.da("v3", v3);
    o.da("dn2", dn2);
    o.d("sp", b->StartPoint());
    o.d("ep", b->EndPoint());
    o.b("closed", b->IsClosed());
    o.i("kdist", (int)b->KnotDistribution());
    o.i("fk", b->FirstUKnotIndex());
    o.i("lk", b->LastUKnotIndex());
    double u_tol = 0.0;
    b->Resolution(1e-3, u_tol);
    o.d("res", u_tol);
    int i1, i2;
    b->LocateU(0.5 * (f + l), 1e-7, i1, i2, false);
    o.i("li1", i1); o.i("li2", i2);
    Law_BSplineKnotSplitting sp1(b, 1), sp2(b, 2);
    NCollection_Array1<int> sa1(1, sp1.NbSplits()), sa2(1, sp2.NbSplits());
    sp1.Splitting(sa1); sp2.Splitting(sa2);
    std::vector<int> vsp1, vsp2;
    for (int j = 1; j <= sp1.NbSplits(); ++j) vsp1.push_back(sa1(j));
    for (int j = 1; j <= sp2.NbSplits(); ++j) vsp2.push_back(sa2(j));
    o.ia("sp1", vsp1);
    o.ia("sp2", vsp2);
    out.case_(o.done());
  }

  // 5. Law_BSpline mutations
  for (int i = 0; i < 60; ++i) {
    auto b = makeRandBS(r, true, true);
    double f = b->FirstParameter(), l = b->LastParameter();
    int kind = i % 5;
    JObj o;
    o.str("op", "bs_mut");
    o.i("kind", kind);
    o.raw("in", lawBSToJson(b));
    try {
      if (kind == 0) {
        int nd = b->Degree() + 1;
        o.i("arg", nd);
        b->IncreaseDegree(nd);
      } else if (kind == 1) {
        double u = f + (l - f) * r.uniform(0.15, 0.85);
        o.d("u", u);
        b->InsertKnot(u, 1, 1e-9, true);
      } else if (kind == 2) {
        b->Reverse();
      } else if (kind == 3) {
        double u1 = f + (l - f) * r.uniform(0.05, 0.4);
        double u2 = f + (l - f) * r.uniform(0.6, 0.95);
        o.d("u1", u1); o.d("u2", u2);
        b->Segment(u1, u2);
      } else {
        b->SetNotPeriodic();
      }
      o.raw("out", lawBSToJson(b));
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }

  // 6. Law_BSpline error cases
  for (int c = 0; c < 4; ++c) {
    JObj o; o.str("op", "bs_err"); o.i("case", c);
    try {
      if (c == 0) {
        NCollection_Array1<double> p(1, 2), k(1, 2); NCollection_Array1<int> m(1, 2);
        p(1) = 0; p(2) = 1; k(1) = 0; k(2) = 1; m(1) = 2; m(2) = 2;
        occ::handle<Law_BSpline> b = new Law_BSpline(p, k, m, 0, false);
      } else if (c == 1) {
        NCollection_Array1<double> p(1, 2), k(1, 2), w(1, 2); NCollection_Array1<int> m(1, 2);
        p(1) = 0; p(2) = 1; w(1) = 0.0; w(2) = 1.0; k(1) = 0; k(2) = 1; m(1) = 2; m(2) = 2;
        occ::handle<Law_BSpline> b = new Law_BSpline(p, w, k, m, 1, false);
      } else if (c == 2) {
        NCollection_Array1<double> p(1, 3), k(1, 2); NCollection_Array1<int> m(1, 2);
        p(1) = 0; p(2) = 1; p(3) = 2; k(1) = 1; k(2) = 1; m(1) = 3; m(2) = 3;
        occ::handle<Law_BSpline> b = new Law_BSpline(p, k, m, 2, false);
      } else {
        NCollection_Array1<double> p(1, 2), k(1, 2); NCollection_Array1<int> m(1, 2);
        p(1) = 0; p(2) = 1; k(1) = 0; k(2) = 1; m(1) = 2; m(2) = 2;
        occ::handle<Law_BSpline> b = new Law_BSpline(p, k, m, 1, false);
        Law_BSplineKnotSplitting sp(b, -1);
      }
      o.i("ok", 1);
    } catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 7. Law_BSpFunc
  for (int i = 0; i < 60; ++i) {
    auto b = makeRandBS(r, true, false);
    double f = b->FirstParameter(), l = b->LastParameter();
    double t0 = (i % 3 == 0) ? f + 0.1 * (l - f) : f;
    double t1 = (i % 3 == 0) ? l - 0.15 * (l - f) : l;
    occ::handle<Law_BSpFunc> bf = new Law_BSpFunc(b, t0, t1);
    std::vector<double> xs;
    xs.push_back(t0);
    for (int k = 1; k < 5; ++k) xs.push_back(t0 + (t1 - t0) * (k / 5.0));
    xs.push_back(t1);
    JObj o;
    o.str("op", "bspfunc");
    o.raw("bs", lawBSToJson(b));
    o.d("t0", t0); o.d("t1", t1);
    o.da("xs", xs);
    evalLawFn(o, bf, xs);
    int nbi1 = bf->NbIntervals(GeomAbs_C1);
    int nbi2 = bf->NbIntervals(GeomAbs_C2);
    int nbin = bf->NbIntervals(GeomAbs_CN);
    NCollection_Array1<double> iv1(1, nbi1 + 1), iv2(1, nbi2 + 1), ivn(1, nbin + 1);
    bf->Intervals(iv1, GeomAbs_C1);
    bf->Intervals(iv2, GeomAbs_C2);
    bf->Intervals(ivn, GeomAbs_CN);
    std::vector<double> a1, a2, an;
    for (int j = 1; j <= nbi1 + 1; ++j) a1.push_back(iv1(j));
    for (int j = 1; j <= nbi2 + 1; ++j) a2.push_back(iv2(j));
    for (int j = 1; j <= nbin + 1; ++j) an.push_back(ivn(j));
    o.da("iv1", a1); o.da("iv2", a2); o.da("ivn", an);
    out.case_(o.done());
  }
  {
    NCollection_Array1<double> p(1, 5), k(1, 3); NCollection_Array1<int> m(1, 3);
    p(1) = 0; p(2) = 1; p(3) = 2; p(4) = 1; p(5) = 0;
    k(1) = 0; k(2) = 0.5; k(3) = 1; m(1) = 3; m(2) = 2; m(3) = 3;
    occ::handle<Law_BSpline> c0 = new Law_BSpline(p, k, m, 2, false);
    occ::handle<Law_BSpFunc> bf = new Law_BSpFunc(c0, 0.0, 1.0);
    JObj o; o.str("op", "bspfunc_err");
    try { (void)bf->NbIntervals(GeomAbs_G1); o.i("ok", 1); }
    catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 8. Law_Interpolate
  for (int i = 0; i < 80; ++i) {
    bool per = (i % 4 == 3);
    bool with_params = (i % 2 == 1);
    int mode = i % 3;
    int n = per ? (3 + (int)(r.next() % 5)) : (2 + (int)(r.next() % 6));
    if (mode == 2 && n < 3) n = 3;
    std::vector<double> pts(n);
    double prev = r.uniform(-5.0, 5.0);
    for (int j = 0; j < n; ++j) {
      double val = prev + (r.next() % 2 ? 1.0 : -1.0) * r.uniform(0.3, 2.5);
      pts[j] = val;
      prev = val;
    }
    int np = per ? n + 1 : n;
    std::vector<double> pars(np);
    double t = r.uniform(-2.0, 2.0);
    for (int j = 0; j < np; ++j) { pars[j] = t; t += r.uniform(0.3, 1.8); }
    std::vector<double> tans(n, 0.0);
    std::vector<int> flags(n, 0);
    double t0 = r.uniform(-3.0, 3.0), t1 = r.uniform(-3.0, 3.0);
    if (mode == 2) {
      for (int j = 0; j < n; ++j) {
        if (r.next() % 2 == 0) { flags[j] = 1; tans[j] = r.uniform(-3.0, 3.0); }
      }
    }
    JObj o;
    o.str("op", "interp");
    o.b("per", per);
    o.b("wp", with_params);
    o.i("mode", mode);
    o.da("pts", pts);
    if (with_params) o.da("pars", pars);
    o.d("t0", t0); o.d("t1", t1);
    if (mode == 2) { o.da("tans", tans); o.ia("fl", flags); }
    try {
      occ::handle<NCollection_HArray1<double>> hpts = new NCollection_HArray1<double>(1, n);
      for (int j = 0; j < n; ++j) hpts->SetValue(j + 1, pts[j]);
      Law_Interpolate* interp = nullptr;
      if (with_params) {
        occ::handle<NCollection_HArray1<double>> hpars = new NCollection_HArray1<double>(1, np);
        for (int j = 0; j < np; ++j) hpars->SetValue(j + 1, pars[j]);
        interp = new Law_Interpolate(hpts, hpars, per, 1e-6);
      } else {
        interp = new Law_Interpolate(hpts, per, 1e-6);
      }
      if (mode == 1) interp->Load(t0, t1);
      else if (mode == 2) {
        NCollection_Array1<double> ta(1, n);
        occ::handle<NCollection_HArray1<bool>> fl = new NCollection_HArray1<bool>(1, n);
        for (int j = 0; j < n; ++j) { ta(j + 1) = tans[j]; fl->SetValue(j + 1, flags[j] != 0); }
        interp->Load(ta, fl);
      }
      interp->Perform();
      o.b("done", interp->IsDone());
      if (interp->IsDone()) o.raw("bs", lawBSToJson(interp->Curve()));
      delete interp;
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }

  // 9. Law_Interpol
  for (int i = 0; i < 40; ++i) {
    int mode = i % 4;
    bool per = (i / 4) % 2 == 1;
    int n = per ? (4 + (int)(r.next() % 4)) : (3 + (int)(r.next() % 4));
    std::vector<double> xs(n), ys(n);
    double x = r.uniform(-2.0, 2.0);
    for (int j = 0; j < n; ++j) { xs[j] = x; x += r.uniform(0.3, 1.5); ys[j] = r.uniform(0.2, 5.0); }
    if (per) ys[n - 1] = ys[0];
    double ud = r.uniform(0.0, 2.0), uf = ud + r.uniform(1.0, 6.0);
    double dd = r.uniform(-2.0, 2.0), df = r.uniform(-2.0, 2.0);
    JObj o;
    o.str("op", "law_interpol");
    o.i("mode", mode); o.b("per", per);
    o.da("x", xs); o.da("y", ys);
    o.d("ud", ud); o.d("uf", uf); o.d("dd", dd); o.d("df", df);
    try {
      NCollection_Array1<gp_Pnt2d> pr(1, n);
      for (int j = 0; j < n; ++j) pr(j + 1) = gp_Pnt2d(xs[j], ys[j]);
      occ::handle<Law_Interpol> li = new Law_Interpol();
      if (mode == 0) li->Set(pr, per);
      else if (mode == 1) li->SetInRelative(pr, ud, uf, per);
      else if (mode == 2) li->Set(pr, dd, df, per);
      else li->SetInRelative(pr, ud, uf, dd, df, per);
      o.raw("bs", lawBSToJson(li->Curve()));
    } catch (Standard_Failure&) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }

  // 10. Law_Composite
  for (int i = 0; i < 30; ++i) {
    bool per = (i % 3 == 0);
    double a = 0.0, b = 1.2, c = 2.7, d = 4.0;
    double v0 = r.uniform(0.5, 4.0), v1 = r.uniform(0.5, 4.0), v2 = r.uniform(0.5, 4.0);
    occ::handle<Law_Composite> comp = new Law_Composite(a, d, 1e-6);
    if (per) comp->SetPeriodic();
    occ::handle<Law_Linear> l1 = new Law_Linear(); l1->Set(a, v0, b, v1);
    occ::handle<Law_Constant> l2 = new Law_Constant(); l2->Set(v1, b, c);
    occ::handle<Law_S> l3 = new Law_S(); l3->Set(c, v1, d, v2);
    comp->ChangeLaws().Append(l1);
    comp->ChangeLaws().Append(l2);
    comp->ChangeLaws().Append(l3);
    std::vector<double> xs = {a, 0.5, b, 1.9, c, 3.3, d};
    if (per) { xs.push_back(-0.5); xs.push_back(4.7); }
    JObj o;
    o.str("op", "composite");
    o.b("per", per);
    o.d("v0", v0); o.d("v1", v1); o.d("v2", v2);
    o.da("xs", xs);
    o.i("nbi", comp->NbIntervals(GeomAbs_C1));
    NCollection_Array1<double> iv(1, comp->NbIntervals(GeomAbs_C1) + 1);
    comp->Intervals(iv, GeomAbs_C1);
    std::vector<double> iva;
    for (int j = 1; j <= iv.Length(); ++j) iva.push_back(iv(j));
    o.da("iv", iva);
    evalLawFn(o, comp, xs);
    out.case_(o.done());
  }
  {
    occ::handle<Law_Composite> comp = new Law_Composite();
    JObj o; o.str("op", "composite_err");
    try { (void)comp->Continuity(); o.i("ok", 1); }
    catch (Standard_Failure&) { o.i("e", 1); }
    out.case_(o.done());
  }

  // 11. Law static helpers
  for (int i = 0; i < 30; ++i) {
    double p0 = r.uniform(-2.0, 2.0), p1 = p0 + r.uniform(0.5, 5.0);
    double v0 = r.uniform(-5.0, 5.0), v1 = r.uniform(-5.0, 5.0);
    occ::handle<Law_Linear> ll = new Law_Linear();
    ll->Set(p0, v0, p1, v1);
    auto mb = Law::MixBnd(ll);
    JObj o; o.str("op", "mix_bnd");
    o.d("p0", p0); o.d("v0", v0); o.d("p1", p1); o.d("v1", v1);
    o.raw("bs", lawBSToJson(mb->Curve()));
    out.case_(o.done());
  }
  for (int i = 0; i < 30; ++i) {
    bool nulr = (i % 2 == 0);
    int idx = 2 + (i % 2);
    NCollection_Array1<double> knots(1, 4);
    NCollection_Array1<int> mults(1, 4);
    double t = r.uniform(-1.0, 1.0);
    for (int j = 1; j <= 4; ++j) { knots(j) = t; t += r.uniform(0.4, 1.5); }
    mults(1) = 4; mults(2) = 1; mults(3) = 1; mults(4) = 4;
    auto pol = Law::MixTgt(3, knots, mults, nulr, idx);
    double ka[4] = {knots(1), knots(2), knots(3), knots(4)};
    std::vector<int> ma = {4, 1, 1, 4};
    std::vector<double> pa;
    for (int j = pol->Lower(); j <= pol->Upper(); ++j) pa.push_back(pol->Value(j));
    JObj o; o.str("op", "mix_tgt");
    o.b("nulr", nulr); o.i("idx", idx);
    o.da("k", ka, 4); o.ia("m", ma); o.da("pol", pa);
    out.case_(o.done());
  }
  for (int i = 0; i < 30; ++i) {
    double f = r.uniform(-2.0, 2.0), l = f + r.uniform(0.5, 5.0);
    bool hf = (i % 3 != 0), hl = (i % 3 != 1);
    double vf = r.uniform(0.2, 4.0), vl = r.uniform(0.2, 4.0);
    auto bs1 = Law::Scale(f, l, hf, hl, vf, vl);
    auto bs2 = Law::ScaleCub(f, l, hf, hl, vf, vl);
    JObj o; o.str("op", "scale");
    o.d("f", f); o.d("l", l); o.b("hf", hf); o.b("hl", hl);
    o.d("vf", vf); o.d("vl", vl);
    o.raw("scale", lawBSToJson(bs1));
    o.raw("scale_cub", lawBSToJson(bs2));
    out.case_(o.done());
  }
  for (int i = 0; i < 20; ++i) {
    double rad = r.uniform(0.5, 5.0);
    bool rev = (i % 2 == 1);
    bool hdf = (i % 3 == 0), hdl = (i % 4 == 0);
    double df = r.uniform(0.2, 2.0), dl = r.uniform(0.2, 2.0);
    double f = 0.0, l = r.uniform(1.0, 4.0);
    int nbp = 6 + (i % 5);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), rad);
    GeomAdaptor_Curve ac(circ, 0.0, 2.5);
    auto bs = Law::Reparametrize(ac, f, l, hdf, hdl, df, dl, rev, nbp);
    JObj o; o.str("op", "reparam_circ");
    o.d("rad", rad); o.d("f", f); o.d("l", l);
    o.b("rev", rev); o.b("hdf", hdf); o.b("hdl", hdl);
    o.d("df", df); o.d("dl", dl); o.i("nbp", nbp);
    o.raw("bs", lawBSToJson(bs));
    out.case_(o.done());
  }

  out.end();
  return 0;
}
