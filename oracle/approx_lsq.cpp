// AppParCurves_LeastSquare (as AppDef_TheLeastSquares), Bezier and B-spline, every Perform form
// (occt-approx, crates/occt-approx/tests/lsq.rs).
// Case: the MultiLine (apx::ML::json), "fp"/"lp" point range, "fc"/"lc" constraints, "nbpol", "bs" B-spline with
// "knots"/"mults", "par" parameters (lower bound fp), "mode" 0 Perform(par) / 1 Perform(par,l1,l2) /
// 2 Perform(par,V1t,V2t,l1,l2) / 3 Perform(par,V1t,V2t,V1c,V2c,l1,l2), "l1","l2","v1t","v2t","v1c","v2c".
// Output: "done"; when done "grad","eg" (ErrorGradient F,MaxE3d,MaxE2d), "err" (Error), "dist" (Distance),
// "lam" (FirstLambda, LastLambda), "poles" (BSplineValue, flat per pole). "ub" marks OCCT reading memory it never
// wrote (see docs/occt-approx.md): such cases are not run.
#include "approx_common.hxx"
#include <AppDef_TheLeastSquares.hxx>
#include <AppParCurves_MultiBSpCurve.hxx>
#include <math_Vector.hxx>
#include <math_Matrix.hxx>
#include <algorithm>
#include <cstdlib>

using namespace apx;

static V params(oracle::Rng &r, const ML &m, int fp, int lp, int kind) {
  V p;
  int n = lp - fp + 1;
  if (kind == 0) {
    for (int i = 0; i < n; ++i) p.push_back(n == 1 ? 0.0 : (double)i / (n - 1));
  } else if (kind == 1) {
    p.push_back(0.0);
    const int nc = m.ncol();
    for (int j = fp + 1; j <= lp; ++j) {
      double d = 0;
      for (int k = 0; k < nc; ++k) { double x = m.pts[(j - 1) * nc + k] - m.pts[(j - 2) * nc + k]; d += x * x; }
      p.push_back(p.back() + std::sqrt(d));
    }
    double t = p.back();
    if (t > 0) for (double &x : p) x /= t;
  } else {
    for (int i = 0; i < n; ++i) p.push_back(r.uniform(0, 1));
    std::sort(p.begin(), p.end());
    if (n > 0) { p.front() = 0.0; p.back() = 1.0; }
    if (kind == 3 && n > 3) p[n / 2] = p[n / 2 - 1];
  }
  return p;
}

int main(int argc, char **argv) {
  int ncases = argc > 1 ? std::atoi(argv[1]) : 3000;
  oracle::Rng r(0xA9910C02);
  oracle::Out out;
  out.begin("approx_lsq");
  for (int cs = 0; cs < ncases; ++cs) {
    int n3 = (int)r.uniform(0, 3), n2 = (int)r.uniform(0, 3);
    if (n3 + n2 == 0) n3 = 1;
    int np = 2 + (int)r.uniform(0, 1) * 0;
    double q = r.uniform(0, 1);
    np = q < 0.15 ? 2 + (int)r.uniform(0, 3) : (q < 0.8 ? 5 + (int)r.uniform(0, 20) : 25 + (int)r.uniform(0, 60));
    int kind = (int)r.uniform(0, 7);
    ML m = multiline(r, np, n3, n2, kind, 1e-6, 0.7, 0.4);
    int fp = 1, lp = np;
    if (np > 6 && r.uniform(0, 1) < 0.2) { fp = 1 + (int)r.uniform(0, 3); lp = np - (int)r.uniform(0, 3); }
    auto cons = [&]() { double u = r.uniform(0, 1); return u < 0.2 ? 0 : (u < 0.5 ? 1 : (u < 0.8 ? 2 : 3)); };
    int fc = cons(), lc = cons();
    bool bs = r.uniform(0, 1) < 0.5;
    int nbpol, deg = 0;
    V knots;
    I mults;
    if (bs) {
      deg = 1 + (int)r.uniform(0, 5);
      int nk = 2 + (int)r.uniform(0, 4);
      knots.push_back(0.0);
      for (int k = 1; k < nk - 1; ++k) knots.push_back(r.uniform(0.05, 0.95));
      std::sort(knots.begin(), knots.end());
      knots.push_back(1.0);
      for (int k = 0; k < nk; ++k) mults.push_back(k == 0 || k == nk - 1 ? deg + 1 : 1 + (int)r.uniform(0, deg));
      int s = 0;
      for (int x : mults) s += x;
      nbpol = s - deg - 1;
    } else {
      nbpol = 2 + (int)r.uniform(0, std::min(11, np + 2));
    }
    int pk = (int)r.uniform(0, 4);
    V par = params(r, m, fp, lp, pk);
    int mode = (int)r.uniform(0, 4);
    double l1 = r.uniform(0, 1) < 0.1 ? 0.0 : r.uniform(-0.5, 2.0), l2 = r.uniform(-0.5, 2.0);
    const int nc = m.ncol();
    V v1t, v2t, v1c, v2c;
    for (int k = 0; k < nc; ++k) { v1t.push_back(r.uniform(-1, 1)); v2t.push_back(r.uniform(-1, 1)); v1c.push_back(r.uniform(-1, 1)); v2c.push_back(r.uniform(-1, 1)); }

    Obj o;
    m.json(o);
    o.i("fp", fp).i("lp", lp).i("fc", fc).i("lc", lc).i("nbpol", nbpol).i("bs", bs);
    if (bs) o.a("knots", knots).ia("mults", mults);
    o.a("par", par).i("mode", mode).f("l1", l1).f("l2", l2).a("v1t", v1t).a("v2t", v2t).a("v1c", v1c).a("v2c", v2c);

    // Constraints after Affect: curvature needs curvature vectors there, tangency needs tangents.
    auto eff = [&](int c, int j) {
      if (c == 3 && !m.has_curv(j)) c = 2;
      if (c >= 2 && !m.has_tan(j)) c = 1;
      return c;
    };
    int efc = eff(fc, fp), elc = eff(lc, lp);
    // Reads of never-written memory in OCCT (math_Matrix without an initial value):
    //  - the plain Perform with a curvature end: pole 3 (or nbpoles-2) is never computed but BSplineValue reads it,
    //    and B2 is not filled for (Pass, Curv) / (Curv, *);
    //  - Perform(l1, l2) with (Tangency, Curvature): no B2 branch;
    //  - the V1t/V2t forms when an end was not a constrained point at Init: pole 1 / nbpoles never written.
    int ub = 0;
    int pf = efc, pl = elc;
    bool plain = mode == 0 || (mode == 1 && efc < 2 && elc < 2);
    if (plain && (pf == 3 || pl == 3)) ub = 3;
    if (mode == 1 && pf == 2 && pl == 3) ub = 3;
    if (mode >= 2 && (efc < 1 || elc < 1)) ub = 3;
    // math_Householder with more poles than points: the DimensionError check is compiled out (No_Exception) and
    // Perform reads Q(l+1, l+1) past the matrix before giving up (the value read cannot change the outcome,
    // IsDone false, but it is an out-of-bounds read).
    if (plain && efc == 0 && elc == 0 && nbpol > lp - fp + 1) ub = 5;
    // Bezier with nbpol=2 and a tangency end, B-spline poles fewer than the constrained ones: Init leaves
    // isready false, no UB. Degenerate parameter sets are fine (deterministic floating point).
    static const bool runub = std::getenv("APX_RUNUB") != nullptr;  // debugging: run them anyway
    if (ub) { o.i("ub", ub); if (!runub) { out.case_(o.done()); continue; } }

    AppDef_MultiLine ml = m.build();
    math_Vector P(fp, lp);
    for (int i = fp; i <= lp; ++i) P(i) = par[i - fp];
    auto mk = [&]() {
      NCollection_Array1<double> K(1, (int)std::max<size_t>(knots.size(), 1));
      NCollection_Array1<int> M(1, (int)std::max<size_t>(mults.size(), 1));
      for (size_t k = 0; k < knots.size(); ++k) { K((int)k + 1) = knots[k]; M((int)k + 1) = mults[k]; }
      AppParCurves_Constraint F = (AppParCurves_Constraint)fc, L = (AppParCurves_Constraint)lc;
      if (bs) return AppDef_TheLeastSquares(ml, K, M, fp, lp, F, L, nbpol);
      return AppDef_TheLeastSquares(ml, fp, lp, F, L, nbpol);
    };
    auto mv = [&](const V &v) { math_Vector x(1, nc); for (int k = 0; k < nc; ++k) x(k + 1) = v[k]; return x; };
    try {
      AppDef_TheLeastSquares lsq = mk();
      if (mode == 0) lsq.Perform(P);
      else if (mode == 1) lsq.Perform(P, l1, l2);
      else if (mode == 2) lsq.Perform(P, mv(v1t), mv(v2t), l1, l2);
      else lsq.Perform(P, mv(v1t), mv(v2t), mv(v1c), mv(v2c), l1, l2);
      o.i("done", lsq.IsDone());
      if (lsq.IsDone()) {
        math_Vector g(fp, lp);
        double F, e3, e2;
        lsq.ErrorGradient(g, F, e3, e2);
        V gv;
        for (int i = fp; i <= lp; ++i) gv.push_back(g(i));
        o.a("grad", gv).a("eg", {F, e3, e2});
        lsq.Error(F, e3, e2);
        o.a("err", {F, e3, e2});
        const math_Matrix &D = lsq.Distance();
        V dv;
        for (int i = D.LowerRow(); i <= D.UpperRow(); ++i) for (int j = D.LowerCol(); j <= D.UpperCol(); ++j) dv.push_back(D(i, j));
        o.a("dist", dv);
        // lambda1/lambda2 are only written by the tangency resolutions and Perform(l1, l2); otherwise they are
        // uninitialised members, so only the written ones are reported ("lm" says which).
        bool all = mode >= 1 && !(efc < 2 && elc < 2);
        bool w1 = all || efc >= 2, w2 = all || elc >= 2;
        if (mode >= 2) w1 = w2 = true;
        V lv;
        if (w1) lv.push_back(lsq.FirstLambda());
        if (w2) lv.push_back(lsq.LastLambda());
        o.a("lam", lv).ia("lm", {w1, w2});
        const AppParCurves_MultiBSpCurve &C = lsq.BSplineValue();
        V pv;
        for (int i = 1; i <= C.NbPoles(); ++i) {
          for (int k = 1; k <= n3; ++k) { gp_Pnt p = C.Pole(k, i); pv.push_back(p.X()); pv.push_back(p.Y()); pv.push_back(p.Z()); }
          for (int k = 1; k <= n2; ++k) { gp_Pnt2d p = C.Pole2d(n3 + k, i); pv.push_back(p.X()); pv.push_back(p.Y()); }
        }
        o.a("poles", pv);
      }
    } catch (Standard_Failure &) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }
  out.end();
}
