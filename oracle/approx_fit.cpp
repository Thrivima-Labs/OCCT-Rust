// The approximation layer above the least squares (occt-approx, crates/occt-approx/tests/fit.rs):
//  k 0: AppDef_BSplineCompute (Approx_BSplComputeLine) on MultiLines of several 3D/2D curves,
//  k 1: AppDef_MyGradientbisOf… (Bezier) and AppDef_MyBSplGradientOf… (B-spline) gradients,
//  k 2: their BFGS runs on a counting subclass of the parameter function (NbIterations, calls of Value /
//       Gradient / Values),
//  k 3: GeomAPI_PointsToBSpline / Geom2dAPI_PointsToBSpline (ParType, Params and YValues forms).
// "ub" marks cases where OCCT reads never-written memory (a curvature constraint reaching the plain least-squares
// Perform, see docs/occt-approx.md); they are not run.
#include "approx_common.hxx"
#include <AppDef_BSplineCompute.hxx>
#include <AppDef_MyGradientbisOfBSplineCompute.hxx>
#include <AppDef_MyBSplGradientOfBSplineCompute.hxx>
#include <AppDef_ParFunctionOfMyGradientbisOfBSplineCompute.hxx>
#include <AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute.hxx>
#include <AppDef_Gradient_BFGSOfMyGradientbisOfBSplineCompute.hxx>
#include <AppDef_ParLeastSquareOfMyGradientbisOfBSplineCompute.hxx>
#include <AppDef_BSpParLeastSquareOfMyBSplGradientOfBSplineCompute.hxx>
#include <AppDef_BSpGradient_BFGSOfMyBSplGradientOfBSplineCompute.hxx>
#include <AppParCurves_MultiBSpCurve.hxx>
#include <AppParCurves_ConstraintCouple.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <Geom2dAPI_PointsToBSpline.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <math_Vector.hxx>
#include <gp.hxx>
#include <algorithm>
#include <cstdlib>

using namespace apx;
using CC = NCollection_HArray1<AppParCurves_ConstraintCouple>;

static V curve_poles(const AppParCurves_MultiCurve &C, int n3, int n2) {
  V pv;
  for (int i = 1; i <= C.NbPoles(); ++i) {
    for (int k = 1; k <= n3; ++k) { gp_Pnt p = C.Pole(k, i); pv.push_back(p.X()); pv.push_back(p.Y()); pv.push_back(p.Z()); }
    for (int k = 1; k <= n2; ++k) { gp_Pnt2d p = C.Pole2d(n3 + k, i); pv.push_back(p.X()); pv.push_back(p.Y()); }
  }
  return pv;
}
static void bsp_json(Obj &o, const AppParCurves_MultiBSpCurve &C, int n3, int n2) {
  o.a("poles", curve_poles(C, n3, n2)).i("deg", C.Degree());
  V k; I m;
  if (C.NbPoles() > 0) {
    for (int i = C.Knots().Lower(); i <= C.Knots().Upper(); ++i) { k.push_back(C.Knots()(i)); m.push_back(C.Multiplicities()(i)); }
  }
  o.a("knots", k).ia("mults", m);
}
static V vec(const math_Vector &v) { V r; for (int i = v.Lower(); i <= v.Upper(); ++i) r.push_back(v(i)); return r; }

// Counting subclasses: IsSolutionReached casts F to the base class, which these are.
struct BezF : AppDef_ParFunctionOfMyGradientbisOfBSplineCompute {
  int nv = 0, ng = 0, nvs = 0;
  using AppDef_ParFunctionOfMyGradientbisOfBSplineCompute::AppDef_ParFunctionOfMyGradientbisOfBSplineCompute;
  bool Value(const math_Vector &X, double &F) override { ++nv; return AppDef_ParFunctionOfMyGradientbisOfBSplineCompute::Value(X, F); }
  bool Gradient(const math_Vector &X, math_Vector &G) override { ++ng; return AppDef_ParFunctionOfMyGradientbisOfBSplineCompute::Gradient(X, G); }
  bool Values(const math_Vector &X, double &F, math_Vector &G) override { ++nvs; return AppDef_ParFunctionOfMyGradientbisOfBSplineCompute::Values(X, F, G); }
};
struct BspF : AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute {
  int nv = 0, ng = 0, nvs = 0;
  using AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute::AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute;
  bool Value(const math_Vector &X, double &F) override { ++nv; return AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute::Value(X, F); }
  bool Gradient(const math_Vector &X, math_Vector &G) override { ++ng; return AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute::Gradient(X, G); }
  bool Values(const math_Vector &X, double &F, math_Vector &G) override { ++nvs; return AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute::Values(X, F, G); }
};

static V chord(const ML &m, int fp, int lp, int kind) {
  V p{0.0};
  const int nc = m.ncol();
  for (int j = fp + 1; j <= lp; ++j) {
    double d = 0;
    for (int k = 0; k < nc; ++k) { double x = m.pts[(j - 1) * nc + k] - m.pts[(j - 2) * nc + k]; d += x * x; }
    d = std::sqrt(d);
    p.push_back(p.back() + (kind == 1 ? std::sqrt(d) : (kind == 2 ? 1.0 : d)));
  }
  double t = p.back();
  if (t > 0) for (double &x : p) x /= t;
  return p;
}

static void rand_knots(oracle::Rng &r, int deg, V &knots, I &mults, bool cont) {
  int nk = 2 + (int)r.uniform(0, 4);
  knots = {0.0};
  for (int k = 1; k < nk - 1; ++k) knots.push_back(r.uniform(0.05, 0.95));
  std::sort(knots.begin(), knots.end());
  knots.push_back(1.0);
  mults.clear();
  for (int k = 0; k < nk; ++k) mults.push_back(k == 0 || k == nk - 1 ? deg + 1 : (cont ? 1 : 1 + (int)r.uniform(0, deg)));
}

static double rtol(oracle::Rng &r) {
  double u = r.uniform(0, 1);
  return u < 0.15 ? 1e-7 : (u < 0.4 ? 1e-3 : (u < 0.6 ? 1e-1 : std::pow(10.0, r.uniform(-6, 0))));
}

int main(int argc, char **argv) {
  int ncases = argc > 1 ? std::atoi(argv[1]) : 2400;
  const char *only = std::getenv("APX_ONLY");
  oracle::Rng r(0xA9910C03);
  oracle::Out out;
  out.begin("approx_fit");
  for (int cs = 0; cs < ncases; ++cs) {
    int k = cs % 4;
    Obj o;
    o.i("k", k);
    int n3 = (int)r.uniform(0, 3), n2 = (int)r.uniform(0, 3);
    if (n3 + n2 == 0) n3 = 1;
    if (k == 3) { n3 = 1; n2 = 0; }
    double q = r.uniform(0, 1);
    int np = q < 0.15 ? 2 + (int)r.uniform(0, 4) : (q < 0.85 ? 6 + (int)r.uniform(0, 25) : 31 + (int)r.uniform(0, 50));
    int kind = (int)r.uniform(0, 7);
    ML m = multiline(r, np, n3, n2, kind, 1e-6, k == 3 ? 0.0 : 0.6, k == 3 ? 0.0 : 0.15);
    bool skip = only && std::atoi(only) != cs;
    if (std::getenv("APX_TRACE") && !skip) std::fprintf(stderr, "case %d\n", cs);
    auto ccons = [&]() { double u = r.uniform(0, 1); return u < 0.2 ? 0 : (u < 0.45 ? 1 : (u < 0.92 ? 2 : 3)); };
    if (k == 0) {
      int dmin = 1 + (int)r.uniform(0, 6), dmax = dmin + (int)r.uniform(0, 5);
      double t3 = rtol(r), t2 = rtol(r);
      int nit = (int)r.uniform(0, 1) < 0.2 ? 0 : 1 + (int)r.uniform(0, 8);
      bool cut = r.uniform(0, 1) < 0.85, sq = r.uniform(0, 1) < 0.35;
      int par = (int)r.uniform(0, 3);
      int fc = ccons(), lc = ccons();
      int cont = (int)r.uniform(-1, 4);
      bool per = r.uniform(0, 1) < 0.1;
      int kn = r.uniform(0, 1) < 0.15 ? ((int)r.uniform(0, 1) < 0.5 ? 1 : 2) : 0;  // 1 SetKnots, 2 +Mults
      if (r.uniform(0, 1) < 0.1) kn = 2;
      if (r.uniform(0, 1) < 0.1) kn = 1;
      V knots; I mults;
      if (kn) rand_knots(r, dmin, knots, mults, false);
      // Given multiplicities fix the degree (end multiplicities dmin + 1): Compute keeps them for every degree it
      // tries, and a degree whose poles are fewer than degree + 1 makes AppParCurves::SplineFunction write column 0
      // of its matrix. So the degree range is a single degree then.
      if (kn == 2) dmax = dmin;
      bool gp = r.uniform(0, 1) < 0.2;
      V gpar = gp ? chord(m, 1, np, (int)r.uniform(0, 3)) : V();
      m.json(o);
      o.i("dmin", dmin).i("dmax", dmax).f("t3", t3).f("t2", t2).i("nit", nit).i("cut", cut).i("sq", sq).i("par", par)
        .i("fc", fc).i("lc", lc).i("cont", cont).i("per", per).i("kn", kn).a("ik", knots).ia("im", mults);
      if (gp) o.a("gpar", gpar);
      // A curvature end with curvature vectors on the line reaches the plain Perform: OCCT reads never-written
      // matrix entries there.
      int ub = (fc == 3 && m.has_tan(1) && m.has_curv(1)) || (lc == 3 && m.has_tan(np) && m.has_curv(np));
      if (kn == 2 && !ub) {
        // Given multiplicities larger than the degree tried leave fewer poles than BSplCLib needs.
        int s = 0;
        for (int x : mults) s += x;
        for (int x : mults) if (x > dmin + 1) ub = 1;
        (void)s;
      }
      if (!ub && kn == 2 && cut) {
        // SetKnotsAndMultiplicities with cutting: when the given knots fail, the cutting loop calls Compute with a
        // fresh multiplicity array it never fills (myhasmults stays true), so nbpoles comes from uninitialised
        // memory (heap corruption in the release oracle). Run the given-knots attempt alone first to see.
        try {
          AppDef_MultiLine ml = m.build();
          AppDef_BSplineCompute C(dmin, dmax, t3, t2, nit, false, (Approx_ParametrizationType)par, sq);
          C.SetConstraints((AppParCurves_Constraint)fc, (AppParCurves_Constraint)lc);
          C.SetContinuity(cont);
          C.SetPeriodic(per);
          NCollection_Array1<double> K(1, (int)knots.size());
          NCollection_Array1<int> M(1, (int)knots.size());
          for (size_t i = 0; i < knots.size(); ++i) { K((int)i + 1) = knots[i]; M((int)i + 1) = mults[i]; }
          C.SetKnotsAndMultiplicities(K, M);
          if (gp) { math_Vector P(1, np); for (int i = 1; i <= np; ++i) P(i) = gpar[i - 1]; C.SetParameters(P); }
          C.Perform(ml);
          if (!C.IsAllApproximated()) ub = 7;
        } catch (Standard_Failure &) { ub = 7; }
      }
      if (ub) { o.i("ub", ub); out.case_(o.done()); continue; }
      if (skip) continue;
      if (std::getenv("APX_TRACE")) std::fprintf(stderr, "%s\n", o.done().c_str());
      try {
        AppDef_MultiLine ml = m.build();
        AppDef_BSplineCompute C(dmin, dmax, t3, t2, nit, cut, (Approx_ParametrizationType)par, sq);
        C.SetConstraints((AppParCurves_Constraint)fc, (AppParCurves_Constraint)lc);
        C.SetContinuity(cont);
        C.SetPeriodic(per);
        if (kn) {
          NCollection_Array1<double> K(1, (int)knots.size());
          NCollection_Array1<int> M(1, (int)knots.size());
          for (size_t i = 0; i < knots.size(); ++i) { K((int)i + 1) = knots[i]; M((int)i + 1) = mults[i]; }
          if (kn == 1) C.SetKnots(K); else C.SetKnotsAndMultiplicities(K, M);
        }
        if (gp) { math_Vector P(1, np); for (int i = 1; i <= np; ++i) P(i) = gpar[i - 1]; C.SetParameters(P); }
        C.Perform(ml);
        bsp_json(o, C.Value(), n3, n2);
        double e3, e2;
        C.Error(e3, e2);
        V pp;
        const NCollection_Array1<double> &PA = C.Parameters();
        for (int i = PA.Lower(); i <= PA.Upper(); ++i) pp.push_back(PA(i));
        o.i("all", C.IsAllApproximated()).i("tr", C.IsToleranceReached()).a("err", {e3, e2}).a("par_out", pp);
      } catch (Standard_Failure &) { o.i("e", 1); }
    } else if (k == 1 || k == 2) {
      bool bs = r.uniform(0, 1) < 0.5;
      int deg = 1 + (int)r.uniform(0, 7);
      V knots; I mults;
      if (bs) rand_knots(r, deg, knots, mults, r.uniform(0, 1) < 0.5);
      int fc = ccons(), lc = ccons();
      if (fc == 3) fc = 2;
      if (lc == 3) lc = 2;
      double t3 = rtol(r), t2 = rtol(r);
      int nit = k == 2 ? 1 + (int)r.uniform(0, 60) : (int)r.uniform(0, 8);
      int pk = (int)r.uniform(0, 3);
      V par = chord(m, 1, np, pk);
      bool lam = bs && r.uniform(0, 1) < 0.4;
      double l1 = r.uniform(-0.5, 2), l2 = r.uniform(-0.5, 2);
      m.json(o);
      int npol = deg + 1;
      if (bs) { npol = -deg - 1; for (int x : mults) npol += x; }
      // The plain least squares with (No, No) and more poles than points: math_Householder's out-of-bounds read
      // (see approx_lsq.cpp).
      bool ub5 = fc == 0 && lc == 0 && npol > np;
      o.i("bs", bs).i("ideg", deg).a("ik", knots).ia("im", mults).i("fc", fc).i("lc", lc).f("t3", t3).f("t2", t2)
        .i("nit", nit).a("par", par).i("lam", lam).f("l1", l1).f("l2", l2);
      if (ub5) { o.i("ub", 5); out.case_(o.done()); continue; }
      if (k == 2) {
        // The parameter function keeps FVal and its gradient uninitialised until a least-squares fit succeeds:
        // when the fit at the starting point fails, BFGS starts from indeterminate values.
        AppDef_MultiLine ml = m.build();
        math_Vector P(1, np);
        for (int i = 1; i <= np; ++i) P(i) = par[i - 1];
        bool ok;
        try {
          if (bs) {
            NCollection_Array1<double> K(1, (int)knots.size());
            NCollection_Array1<int> M(1, (int)knots.size());
            for (size_t i = 0; i < knots.size(); ++i) { K((int)i + 1) = knots[i]; M((int)i + 1) = mults[i]; }
            AppDef_BSpParLeastSquareOfMyBSplGradientOfBSplineCompute L(ml, K, M, 1, np, (AppParCurves_Constraint)fc, (AppParCurves_Constraint)lc, npol);
            L.Perform(P, l1, l2);
            ok = L.IsDone();
          } else {
            AppDef_ParLeastSquareOfMyGradientbisOfBSplineCompute L(ml, 1, np, (AppParCurves_Constraint)fc, (AppParCurves_Constraint)lc, npol);
            L.Perform(P);
            ok = L.IsDone();
          }
        } catch (Standard_Failure &) { ok = false; }
        if (!ok) { o.i("ub", 6); out.case_(o.done()); continue; }
      }
      if (skip) continue;
      try {
        AppDef_MultiLine ml = m.build();
        occ::handle<CC> cc = new CC(1, 2);
        cc->SetValue(1, AppParCurves_ConstraintCouple(1, (AppParCurves_Constraint)fc));
        cc->SetValue(2, AppParCurves_ConstraintCouple(np, (AppParCurves_Constraint)lc));
        math_Vector P(1, np);
        for (int i = 1; i <= np; ++i) P(i) = par[i - 1];
        NCollection_Array1<double> K(1, std::max<int>(1, (int)knots.size()));
        NCollection_Array1<int> M(1, std::max<int>(1, (int)knots.size()));
        for (size_t i = 0; i < knots.size(); ++i) { K((int)i + 1) = knots[i]; M((int)i + 1) = mults[i]; }
        int nbpol = deg + 1;
        if (bs) { nbpol = -deg - 1; for (int x : mults) nbpol += x; }
        if (k == 1) {
          if (bs) {
            if (lam) {
              AppDef_MyBSplGradientOfBSplineCompute G(ml, 1, np, cc, P, K, M, deg, t3, t2, nit, l1, l2);
              o.i("done", G.IsDone()).f("e3", G.MaxError3d()).f("e2", G.MaxError2d()).f("av", G.AverageError());
              V pe; for (int i = 1; i <= np; ++i) pe.push_back(G.Error(i));
              o.a("pe", pe);
              bsp_json(o, G.Value(), n3, n2);
            } else {
              AppDef_MyBSplGradientOfBSplineCompute G(ml, 1, np, cc, P, K, M, deg, t3, t2, nit);
              o.i("done", G.IsDone()).f("e3", G.MaxError3d()).f("e2", G.MaxError2d()).f("av", G.AverageError());
              V pe; for (int i = 1; i <= np; ++i) pe.push_back(G.Error(i));
              o.a("pe", pe);
              bsp_json(o, G.Value(), n3, n2);
            }
          } else {
            AppDef_MyGradientbisOfBSplineCompute G(ml, 1, np, cc, P, deg, t3, t2, nit);
            o.i("done", G.IsDone()).f("e3", G.MaxError3d()).f("e2", G.MaxError2d()).f("av", G.AverageError());
            V pe; for (int i = 1; i <= np; ++i) pe.push_back(G.Error(i));
            o.a("pe", pe).a("poles", curve_poles(G.Value(), n3, n2));
          }
          o.a("par_out", vec(P));
        } else {
          if (bs) {
            BspF F(ml, 1, np, cc, P, K, M, nbpol);
            F.SetFirstLambda(l1);
            F.SetLastLambda(l2);
            AppDef_BSpGradient_BFGSOfMyBSplGradientOfBSplineCompute B(F, P, t3, t2, 1.e-7, nit);
            o.i("done", B.IsDone());
            if (B.IsDone()) o.i("it", B.NbIterations()).a("loc", vec(B.Location())).f("min", B.Minimum());
            o.ia("calls", {F.nv, F.ng, F.nvs}).a("np_out", vec(F.NewParameters())).f("e3", F.MaxError3d()).f("e2", F.MaxError2d());
          } else {
            BezF F(ml, 1, np, cc, P, deg);
            AppDef_Gradient_BFGSOfMyGradientbisOfBSplineCompute B(F, P, t3, t2, 1.e-7, nit);
            o.i("done", B.IsDone());
            if (B.IsDone()) o.i("it", B.NbIterations()).a("loc", vec(B.Location())).f("min", B.Minimum());
            o.ia("calls", {F.nv, F.ng, F.nvs}).a("np_out", vec(F.NewParameters())).f("e3", F.MaxError3d()).f("e2", F.MaxError2d());
          }
        }
      } catch (Standard_Failure &) { o.i("e", 1); }
    } else {
      int d = r.uniform(0, 1) < 0.5 ? 3 : 2;
      int form = (int)r.uniform(0, 3);  // 0 ParType, 1 Params, 2 YValues (2D only)
      if (form == 2 && d == 3) form = 0;
      int dmin = 1 + (int)r.uniform(0, 4), dmax = dmin + (int)r.uniform(0, 6);
      int cont = (int)r.uniform(0, 7);
      double tol = rtol(r);
      int pt = (int)r.uniform(0, 3);
      V pts = points(r, np, d, kind, 1e-6);
      V par;
      if (form == 1) {
        double a = r.uniform(-10, 10), sc = r.uniform(0, 1) < 0.1 ? 0.0 : r.uniform(0.1, 100);
        par = chord(m, 1, np, (int)r.uniform(0, 3));
        for (double &x : par) x = a + sc * x;
        if (r.uniform(0, 1) < 0.05) par.pop_back();
      }
      double x0 = r.uniform(-5, 5), dx = r.uniform(0, 1) < 0.1 ? 0.0 : r.uniform(0.01, 2);
      V yv;
      for (int i = 0; i < np; ++i) yv.push_back(pts[d * i + 1]);
      o.i("d", d).i("form", form).a("pts", pts).i("dmin", dmin).i("dmax", dmax).i("cont", cont).f("tol", tol).i("pt", pt)
        .a("par", par).f("x0", x0).f("dx", dx).a("yv", yv);
      if (std::getenv("APX_TRACE") && !skip) std::fprintf(stderr, "%s\n", o.done().c_str());
      if (form == 2 && dx == 0.0) {
        // DX = 0: every parameter is 1, the knots BSplineCompute places between them coincide, and
        // BSplCLib::LocateParameter walks past the last knot, so SplineFunction writes outside its matrix.
        o.i("ub", 5);
        out.case_(o.done());
        continue;
      }
      if (form == 2) {
        // Geom2dAPI_PointsToBSpline(YValues, X0, DX): the parameters are (X0 + i DX) / (X0 + length), so with
        // X0 != 0 they do not span [0, 1]; when BSplineCompute ends in its interpolation the knots are those
        // parameters, and BSplCLib::InsertKnots onto the [0, 1] Bezier then writes outside its arrays (heap
        // corruption, found with AddressSanitizer). The same computation is run first to detect it.
        const int lo = 1, up = np;
        double length = dx * (up - lo), den = x0 + length;
        math_Vector Pm(lo, up);
        NCollection_Array1<gp_Pnt2d> Q(lo, up);
        for (int i = lo; i <= up; ++i) {
          Pm(i) = den * den > gp::Resolution() * gp::Resolution() ? (x0 + (i - lo) * dx) / den : (up > lo ? double(i - lo) / double(up - lo) : 0.0);
          Q(i).SetCoord(0.0, yv[i - 1]);
        }
        bool bad = false;
        try {
          AppDef_BSplineCompute TC(Pm, dmin, dmax, 0.0, tol, 0, true, true);
          int c = cont == 0 ? 0 : (cont <= 2 ? 1 : (cont <= 4 ? 2 : 3));
          TC.SetContinuity(c);
          TC.Perform(Q);
          const NCollection_Array1<double> &KK = TC.Value().Knots();
          bad = KK(KK.Lower()) != 0.0 || KK(KK.Upper()) != 1.0;
          for (int i = KK.Lower(); i <= KK.Upper(); ++i) if (KK(i) < 0.0 || KK(i) > 1.0) bad = true;
        } catch (Standard_Failure &) { bad = true; }
        if (bad) { o.i("ub", 4); out.case_(o.done()); continue; }
      }
      if (skip) continue;
      try {
        auto put3 = [&](const occ::handle<Geom_BSplineCurve> &c) {
          V p, kk; I mm;
          for (int i = 1; i <= c->NbPoles(); ++i) { gp_Pnt q = c->Pole(i); p.push_back(q.X()); p.push_back(q.Y()); p.push_back(q.Z()); }
          for (int i = 1; i <= c->NbKnots(); ++i) { kk.push_back(c->Knot(i)); mm.push_back(c->Multiplicity(i)); }
          o.a("poles", p).a("knots", kk).ia("mults", mm).i("deg", c->Degree());
        };
        auto put2 = [&](const occ::handle<Geom2d_BSplineCurve> &c) {
          V p, kk; I mm;
          for (int i = 1; i <= c->NbPoles(); ++i) { gp_Pnt2d q = c->Pole(i); p.push_back(q.X()); p.push_back(q.Y()); }
          for (int i = 1; i <= c->NbKnots(); ++i) { kk.push_back(c->Knot(i)); mm.push_back(c->Multiplicity(i)); }
          o.a("poles", p).a("knots", kk).ia("mults", mm).i("deg", c->Degree());
        };
        NCollection_Array1<double> PA(1, std::max<int>(1, (int)par.size()));
        for (size_t i = 0; i < par.size(); ++i) PA((int)i + 1) = par[i];
        if (d == 3) {
          NCollection_Array1<gp_Pnt> P(1, np);
          for (int i = 0; i < np; ++i) P(i + 1) = gp_Pnt(pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]);
          GeomAPI_PointsToBSpline A;
          if (form == 0) A.Init(P, (Approx_ParametrizationType)pt, dmin, dmax, (GeomAbs_Shape)cont, tol);
          else A.Init(P, PA, dmin, dmax, (GeomAbs_Shape)cont, tol);
          o.i("done", A.IsDone());
          if (A.IsDone()) put3(A.Curve());
        } else {
          NCollection_Array1<gp_Pnt2d> P(1, np);
          for (int i = 0; i < np; ++i) P(i + 1) = gp_Pnt2d(pts[2 * i], pts[2 * i + 1]);
          NCollection_Array1<double> Y(1, np);
          for (int i = 0; i < np; ++i) Y(i + 1) = yv[i];
          Geom2dAPI_PointsToBSpline A;
          if (form == 0) A.Init(P, (Approx_ParametrizationType)pt, dmin, dmax, (GeomAbs_Shape)cont, tol);
          else if (form == 1) A.Init(P, PA, dmin, dmax, (GeomAbs_Shape)cont, tol);
          else A.Init(Y, x0, dx, dmin, dmax, (GeomAbs_Shape)cont, tol);
          o.i("done", A.IsDone());
          if (A.IsDone()) put2(A.Curve());
        }
      } catch (Standard_Failure &) { o.i("e", 1); }
    }
    out.case_(o.done());
  }
  out.end();
}
