// Approx_ComputeLine (as AppDef_Compute) and Approx_MCurvesToBSpCurve (SplineValue): random multi-lines, degree
// ranges, tolerances, iterations, cutting or not, least squares or gradient, every parametrisation, end
// constraints (default TangencyPoint or set), given parameters.
//   make -C oracle bin/approx_cl && oracle/bin/approx_cl > goldens/approx_cl.json
// APX_ONLY=<case> runs one case. The computer is built in zeroed memory: OCCT leaves `tolreached` uninitialised
// until a part reaches the tolerance or fails, and the port reports that state as None (not compared).
#include "approx_common.hxx"
#include <AppDef_Compute.hxx>
#include <AppParCurves_MultiBSpCurve.hxx>
#include <math_Vector.hxx>
#include <cstdlib>
#include <cstring>
#include <new>

using namespace apx;

static V curve_poles(const AppParCurves_MultiCurve &C, int n3, int n2) {
  V pv;
  for (int i = 1; i <= C.NbPoles(); ++i) {
    for (int k = 1; k <= n3; ++k) { gp_Pnt p = C.Pole(k, i); pv.push_back(p.X()); pv.push_back(p.Y()); pv.push_back(p.Z()); }
    for (int k = 1; k <= n2; ++k) { gp_Pnt2d p = C.Pole2d(n3 + k, i); pv.push_back(p.X()); pv.push_back(p.Y()); }
  }
  return pv;
}

static double rtol(oracle::Rng &r) {
  double u = r.uniform(0, 1);
  return u < 0.15 ? 1e-7 : (u < 0.4 ? 1e-3 : (u < 0.6 ? 1e-1 : std::pow(10.0, r.uniform(-6, 0))));
}

static V chord(const ML &m, int np, int kind) {
  V p{0.0};
  const int nc = m.ncol();
  for (int j = 2; j <= np; ++j) {
    double d = 0;
    for (int k = 0; k < nc; ++k) { double x = m.pts[(j - 1) * nc + k] - m.pts[(j - 2) * nc + k]; d += x * x; }
    d = std::sqrt(d);
    p.push_back(p.back() + (kind == 1 ? std::sqrt(d) : (kind == 2 ? 1.0 : d)));
  }
  double t = p.back();
  if (t > 0) for (double &x : p) x /= t;
  return p;
}

int main(int argc, char **argv) {
  int ncases = argc > 1 ? std::atoi(argv[1]) : 2000;
  const char *only = std::getenv("APX_ONLY");
  oracle::Rng r(0xA9910C04);
  oracle::Out out;
  out.begin("approx_cl");
  for (int cs = 0; cs < ncases; ++cs) {
    Obj o;
    int n3 = (int)r.uniform(0, 3), n2 = (int)r.uniform(0, 3);
    if (n3 + n2 == 0) n3 = 1;
    double q = r.uniform(0, 1);
    int np = q < 0.15 ? 2 + (int)r.uniform(0, 5) : (q < 0.85 ? 7 + (int)r.uniform(0, 25) : 32 + (int)r.uniform(0, 50));
    int kind = (int)r.uniform(0, 7);
    ML m = multiline(r, np, n3, n2, kind, 1e-6, 0.5, 0.1);
    int dmin = 1 + (int)r.uniform(0, 7), dmax = dmin + (int)r.uniform(0, 8);
    double t3 = rtol(r), t2 = rtol(r);
    int nit = r.uniform(0, 1) < 0.25 ? 0 : 1 + (int)r.uniform(0, 5);
    bool cut = r.uniform(0, 1) < 0.85, sq = r.uniform(0, 1) < 0.35;
    int par = (int)r.uniform(0, 3);
    auto ccons = [&]() { double u = r.uniform(0, 1); return u < 0.2 ? 0 : (u < 0.45 ? 1 : (u < 0.92 ? 2 : 3)); };
    bool setc = r.uniform(0, 1) < 0.75;
    int fc = ccons(), lc = ccons();
    if (!setc) fc = lc = 2;
    bool gp = r.uniform(0, 1) < 0.15;
    V gpar = gp ? chord(m, np, (int)r.uniform(0, 3)) : V();
    m.json(o);
    o.i("dmin", dmin).i("dmax", dmax).f("t3", t3).f("t2", t2).i("nit", nit).i("cut", cut).i("sq", sq).i("par", par)
      .i("setc", setc).i("fc", fc).i("lc", lc);
    if (gp) o.a("gpar", gpar);
    // Least squares with a CurvaturePoint end on a line with curvatures: the plain Perform reads never-written
    // matrix entries (approx_lsq ub 3); with cutting the end constraints apply at every cut point too.
    if (sq && (fc == 3 || lc == 3) && !m.cg.empty()) { o.i("ub", 3); out.case_(o.done()); continue; }
    if (only && std::atoi(only) != cs) continue;
    if (std::getenv("APX_TRACE")) std::fprintf(stderr, "case %d\n", cs);
    alignas(AppDef_Compute) static unsigned char buf[sizeof(AppDef_Compute)];
    std::memset(buf, 0, sizeof buf);
    AppDef_Compute *C = nullptr;
    try {
      AppDef_MultiLine ml = m.build();
      if (gp) {
        math_Vector P(1, np);
        for (int i = 1; i <= np; ++i) P(i) = gpar[i - 1];
        C = new (buf) AppDef_Compute(P, dmin, dmax, t3, t2, nit, cut, sq);
      } else {
        C = new (buf) AppDef_Compute(dmin, dmax, t3, t2, nit, cut, (Approx_ParametrizationType)par, sq);
      }
      if (setc) C->SetConstraints((AppParCurves_Constraint)fc, (AppParCurves_Constraint)lc);
      C->Perform(ml);
      o.i("all", C->IsAllApproximated()).i("tr", C->IsToleranceReached());
      int nmc = C->NbMultiCurves();
      o.i("nmc", nmc);
      V poles, errs, pars;
      I npol, plo, plen;
      for (int i = 1; i <= nmc; ++i) {
        V pv = curve_poles(C->Value(i), n3, n2);
        poles.insert(poles.end(), pv.begin(), pv.end());
        npol.push_back(C->Value(i).NbPoles());
        double e3, e2;
        C->Error(i, e3, e2);
        errs.push_back(e3);
        errs.push_back(e2);
        const NCollection_Array1<double> &pa = C->Parameters(i);
        plo.push_back(pa.Lower());
        plen.push_back(pa.Length());
        for (int j = pa.Lower(); j <= pa.Upper(); ++j) pars.push_back(pa(j));
      }
      o.a("poles", poles).ia("npol", npol).a("err", errs).ia("plo", plo).ia("plen", plen).a("pars", pars);
      if (nmc >= 1) {
        const AppParCurves_MultiBSpCurve &S = C->SplineValue();
        V k; I mu;
        for (int i = S.Knots().Lower(); i <= S.Knots().Upper(); ++i) { k.push_back(S.Knots()(i)); mu.push_back(S.Multiplicities()(i)); }
        o.a("spoles", curve_poles(S, n3, n2)).i("sdeg", S.Degree()).a("sknots", k).ia("smults", mu);
      }
    } catch (Standard_Failure &) {
      o.i("e", 1);
    }
    if (C) C->~AppDef_Compute();
    out.case_(o.done());
  }
  out.end();
}
