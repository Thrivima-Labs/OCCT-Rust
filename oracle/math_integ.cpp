// Goldens for occt-math integration: the Gauss and Kronrod tables (math::GaussPoints, GaussWeights,
// OrderedGaussPointsAndWeights, KronrodPointsAndWeights), math_ComputeGaussPointsAndWeights,
// math_ComputeKronrodPointsAndWeights, math_GaussSingleIntegration, math_GaussMultipleIntegration,
// math_GaussSetIntegration, math_KronrodSingleIntegration (fixed and adaptive). Test functions are written
// identically in crates/occt-math/tests/integ.rs; "r" holds results and call counts.
#include "oracle.hxx"
#include <math.hxx>
#include <math_ComputeGaussPointsAndWeights.hxx>
#include <math_ComputeKronrodPointsAndWeights.hxx>
#include <math_Function.hxx>
#include <math_FunctionSet.hxx>
#include <math_GaussMultipleIntegration.hxx>
#include <math_GaussSetIntegration.hxx>
#include <math_GaussSingleIntegration.hxx>
#include <math_IntegerVector.hxx>
#include <math_KronrodSingleIntegration.hxx>
#include <math_MultipleVarFunction.hxx>
#include <math_Vector.hxx>

using namespace oracle;
typedef std::vector<double> R;

static void pv(R &r, const math_Vector &v) { for (int i = v.Lower(); i <= v.Upper(); ++i) r.push_back(v(i)); }

static double f1(int k, double p, double x) {
  switch (k) {
    case 0: return std::exp(p * x);
    case 1: return 1.0 / (1.0 + 25.0 * x * x);
    case 2: return std::sqrt(std::fabs(x));
    case 3: return std::sin(p * x) * x * x;
    case 4: return std::log(x + 3.0);
    default: return x * x * x * x * x - p * x * x + 1.0;
  }
}
struct F1 : math_Function {
  int k; double p; int n = 0;
  F1(int k_, double p_) : k(k_), p(p_) {}
  bool Value(const double x, double &f) override { f = f1(k, p, x); ++n; return true; }
};
struct FM : math_MultipleVarFunction {
  int nv; double p; int n = 0;
  FM(int nv_, double p_) : nv(nv_), p(p_) {}
  int NbVariables() const override { return nv; }
  bool Value(const math_Vector &X, double &f) override {
    double c = 1.0, s = 0.0;
    for (int i = 0; i < nv; ++i) { double x = X(X.Lower() + i); c *= std::cos(x * (i + 1.0)); s += x * x; }
    f = c + p * s; ++n; return true;
  }
};
struct FSet : math_FunctionSet {
  double p; int n = 0;
  explicit FSet(double p_) : p(p_) {}
  int NbVariables() const override { return 1; }
  int NbEquations() const override { return 3; }
  bool Value(const math_Vector &X, math_Vector &F) override {
    double x = X(X.Lower());
    F(F.Lower()) = std::sin(x); F(F.Lower() + 1) = x * x; F(F.Lower() + 2) = std::exp(p * x); ++n; return true;
  }
};

int main() {
  Out o;
  o.begin("math_integ");
  // Tables.
  for (int idx = 1; idx <= 61; ++idx) {
    math_Vector p(1, idx), w(1, idx), op(1, idx), ow(1, idx);
    math::GaussPoints(idx, p); math::GaussWeights(idx, w);
    R r; pv(r, p); pv(r, w);
    r.push_back(math::OrderedGaussPointsAndWeights(idx, op, ow)); pv(r, op); pv(r, ow);
    o.case_("{\"kind\":\"gauss\",\"n\":" + std::to_string(idx) + ",\"r\":" + arr(r) + "}");
  }
  const int ord_big[] = {62, 64, 75, 100, 128};
  for (int idx : ord_big) {
    math_Vector op(1, idx), ow(1, idx);
    R r; r.push_back(math::OrderedGaussPointsAndWeights(idx, op, ow)); pv(r, op); pv(r, ow);
    o.case_("{\"kind\":\"ogauss\",\"n\":" + std::to_string(idx) + ",\"r\":" + arr(r) + "}");
  }
  for (int idx = 1; idx <= 260; ++idx) {
    if (idx > 130 && idx != 151 && idx != 201 && idx != 255) continue;
    math_Vector kp(1, idx), kw(1, idx);
    R r; r.push_back(math::KronrodPointsAndWeights(idx, kp, kw));
    if (r[0]) { pv(r, kp); pv(r, kw); }
    o.case_("{\"kind\":\"kronrod\",\"n\":" + std::to_string(idx) + ",\"r\":" + arr(r) + "}");
  }
  for (int n = 1; n <= 70; n += (n < 20 ? 1 : 7)) {
    R r;
    math_ComputeGaussPointsAndWeights cg(n);
    r.push_back(cg.IsDone()); if (cg.IsDone()) { pv(r, cg.Points()); pv(r, cg.Weights()); }
    math_ComputeKronrodPointsAndWeights ck(n);
    r.push_back(ck.IsDone()); if (ck.IsDone()) { pv(r, ck.Points()); pv(r, ck.Weights()); }
    o.case_("{\"kind\":\"compute\",\"n\":" + std::to_string(n) + ",\"r\":" + arr(r) + "}");
  }
  // Integrators.
  Rng g(0x696e746567ull);
  for (int t = 0; t < 240; ++t) {
    int k = t % 6;
    double p = g.uniform(-2, 2);
    double a = g.uniform(-1.5, 0), b = a + g.uniform(0.05, 2.5);
    int order = 1 + t % 64;
    double tol = std::pow(10.0, -(double)(5 + t % 8));
    int nbp = 3 + (int)(g.next() % 30);
    if (t % 40 == 7) nbp = 131;  // computed rules
    int maxit = 2 + (int)(g.next() % 60);
    F1 F(k, p);
    R r;
    { math_GaussSingleIntegration gi(F, a, b, order); r.push_back(gi.IsDone()); if (gi.IsDone()) r.push_back(gi.Value()); r.push_back(F.n); F.n = 0; }
    { math_GaussSingleIntegration gi(F, a, b, 1 + order % 12, tol); r.push_back(gi.IsDone()); if (gi.IsDone()) r.push_back(gi.Value()); r.push_back(F.n); F.n = 0; }
    {
      math_KronrodSingleIntegration ki(F, a, b, nbp);
      r.push_back(ki.IsDone());
      if (ki.IsDone()) { r.push_back(ki.Value()); r.push_back(ki.ErrorReached()); r.push_back(ki.AbsolutError()); r.push_back(ki.OrderReached()); r.push_back(ki.NbIterReached()); }
      r.push_back(F.n); F.n = 0;
    }
    {
      math_KronrodSingleIntegration ki(F, a, b, nbp, tol, maxit);
      r.push_back(ki.IsDone());
      if (ki.IsDone()) { r.push_back(ki.Value()); r.push_back(ki.ErrorReached()); r.push_back(ki.AbsolutError()); r.push_back(ki.OrderReached()); r.push_back(ki.NbIterReached()); }
      r.push_back(F.n); F.n = 0;
    }
    {
      int nv = 1 + t % 3;
      FM M(nv, p);
      math_Vector lo(1, nv), up(1, nv);
      math_IntegerVector ord(1, nv);
      for (int i = 1; i <= nv; ++i) { lo(i) = a - 0.1 * i; up(i) = b + 0.2 * i; ord(i) = 1 + (order + 7 * i) % (nv == 3 ? 12 : 30); }
      math_GaussMultipleIntegration mi(M, lo, up, ord);
      r.push_back(mi.IsDone()); if (mi.IsDone()) r.push_back(mi.Value()); r.push_back(M.n);
    }
    {
      FSet S(p);
      math_Vector lo(1, 1, a), up(1, 1, b);
      math_IntegerVector ord(1, 1, order > 61 ? 61 : order);
      math_GaussSetIntegration si(S, lo, up, ord);
      r.push_back(si.IsDone()); if (si.IsDone()) pv(r, si.Value()); r.push_back(S.n);
    }
    o.case_("{\"kind\":\"integ\",\"k\":" + std::to_string(k) + ",\"p\":" + num(p) + ",\"a\":" + num(a) + ",\"b\":" + num(b) +
            ",\"order\":" + std::to_string(order) + ",\"tol\":" + num(tol) + ",\"nbp\":" + std::to_string(nbp) +
            ",\"maxit\":" + std::to_string(maxit) + ",\"r\":" + arr(r) + "}");
  }
  o.end();
}
