// Goldens for occt-math systems and multi-variable minimisation: math_FunctionSetRoot,
// math_NewtonFunctionSetRoot, math_Powell, math_BFGS (free and bounded), math_FRPR, math_NewtonMinimum (free,
// bounded, without singularity treatment). Test functions are written identically in
// crates/occt-math/tests/min.rs; "r" holds results and the number of calls to each entry point.
#include "oracle.hxx"
#include <math_BFGS.hxx>
#include <math_FRPR.hxx>
#include <math_FunctionSetRoot.hxx>
#include <math_FunctionSetWithDerivatives.hxx>
#include <math_Matrix.hxx>
#include <math_MultipleVarFunctionWithHessian.hxx>
#include <math_NewtonFunctionSetRoot.hxx>
#include <math_NewtonMinimum.hxx>
#include <math_Powell.hxx>
#include <math_Vector.hxx>

using namespace oracle;
typedef std::vector<double> R;

static void pv(R &r, const math_Vector &v) { for (int i = v.Lower(); i <= v.Upper(); ++i) r.push_back(v(i)); }
static void pm(R &r, const math_Matrix &m) {
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i)
    for (int j = m.LowerCol(); j <= m.UpperCol(); ++j) r.push_back(m(i, j));
}

// ---- systems: k -> (variables, equations)
static int set_nv(int k) { const int v[] = {2, 3, 2, 2, 2, 2}; return v[k]; }
static int set_ne(int k) { const int v[] = {2, 3, 3, 1, 2, 2}; return v[k]; }
static void set_eval(int k, double p, const math_Vector &X, math_Vector &F, math_Matrix &D) {
  int l = X.Lower(), fl = F.Lower(), dr = D.LowerRow(), dc = D.LowerCol();
  double x = X(l), y = X(l + 1);
  switch (k) {
    case 0:
      F(fl) = x * x + y * y - p; F(fl + 1) = std::exp(x) + y - 1.0;
      D(dr, dc) = 2.0 * x; D(dr, dc + 1) = 2.0 * y; D(dr + 1, dc) = std::exp(x); D(dr + 1, dc + 1) = 1.0;
      break;
    case 1: {
      double z = X(l + 2);
      F(fl) = x + y + z - p; F(fl + 1) = x * y - 1.0; F(fl + 2) = x * x - z;
      D(dr, dc) = 1.0; D(dr, dc + 1) = 1.0; D(dr, dc + 2) = 1.0;
      D(dr + 1, dc) = y; D(dr + 1, dc + 1) = x; D(dr + 1, dc + 2) = 0.0;
      D(dr + 2, dc) = 2.0 * x; D(dr + 2, dc + 1) = 0.0; D(dr + 2, dc + 2) = -1.0;
      break;
    }
    case 2:
      F(fl) = x * x + y * y - 1.0; F(fl + 1) = x - y; F(fl + 2) = x + y - p;
      D(dr, dc) = 2.0 * x; D(dr, dc + 1) = 2.0 * y; D(dr + 1, dc) = 1.0; D(dr + 1, dc + 1) = -1.0;
      D(dr + 2, dc) = 1.0; D(dr + 2, dc + 1) = 1.0;
      break;
    case 3:
      F(fl) = x * x + y * y - p; D(dr, dc) = 2.0 * x; D(dr, dc + 1) = 2.0 * y;
      break;
    case 4:
      F(fl) = 10.0 * (y - x * x); F(fl + 1) = 1.0 - x;
      D(dr, dc) = -20.0 * x; D(dr, dc + 1) = 10.0; D(dr + 1, dc) = -1.0; D(dr + 1, dc + 1) = 0.0;
      break;
    default:
      F(fl) = (x - p) * (x - p); F(fl + 1) = y - x;
      D(dr, dc) = 2.0 * (x - p); D(dr, dc + 1) = 0.0; D(dr + 1, dc) = -1.0; D(dr + 1, dc + 1) = 1.0;
      break;
  }
}

struct FS : math_FunctionSetWithDerivatives {
  int k; double p; int nv = 0, nd = 0, nvs = 0, ns = 0;
  FS(int k_, double p_) : k(k_), p(p_) {}
  int NbVariables() const override { return set_nv(k); }
  int NbEquations() const override { return set_ne(k); }
  bool Value(const math_Vector &X, math_Vector &F) override {
    math_Matrix D(1, set_ne(k), 1, set_nv(k)); set_eval(k, p, X, F, D); ++nv; return true;
  }
  bool Derivatives(const math_Vector &X, math_Matrix &D) override {
    math_Vector F(1, set_ne(k)); set_eval(k, p, X, F, D); ++nd; return true;
  }
  bool Values(const math_Vector &X, math_Vector &F, math_Matrix &D) override { set_eval(k, p, X, F, D); ++nvs; return true; }
  int GetStateNumber() override { return ++ns; }
  void counts(R &r) { r.push_back(nv); r.push_back(nd); r.push_back(nvs); r.push_back(ns); nv = nd = nvs = ns = 0; }
};

// ---- scalar functions: f, gradient, Hessian of function k in n variables.
static void min_eval(int k, int n, double p, const math_Vector &X, double &f, math_Vector &G, math_Matrix &H) {
  int l = X.Lower(), gl = G.Lower(), hr = H.LowerRow(), hc = H.LowerCol();
  H.Init(0.0);
  G.Init(0.0);
  switch (k) {
    case 0:  // Rosenbrock in n variables
      f = 0.0;
      for (int i = 0; i < n - 1; ++i) {
        double xi = X(l + i), xj = X(l + i + 1);
        double a = xj - xi * xi, b = 1.0 - xi;
        f += 100.0 * a * a + b * b;
        G(gl + i) += -400.0 * a * xi - 2.0 * b;
        G(gl + i + 1) += 200.0 * a;
        H(hr + i, hc + i) += 1200.0 * xi * xi - 400.0 * xj + 2.0;
        H(hr + i, hc + i + 1) += -400.0 * xi;
        H(hr + i + 1, hc + i) += -400.0 * xi;
        H(hr + i + 1, hc + i + 1) += 200.0;
      }
      break;
    case 1:  // shifted quadratic with a cross term
      f = 0.5 * X(l) * X(l + 1);
      G(gl) = 0.5 * X(l + 1); G(gl + 1) = 0.5 * X(l);
      H(hr, hc + 1) = 0.5; H(hr + 1, hc) = 0.5;
      for (int i = 0; i < n; ++i) {
        double d = X(l + i) - p;
        f += (i + 1.0) * d * d;
        G(gl + i) += 2.0 * (i + 1.0) * d;
        H(hr + i, hc + i) += 2.0 * (i + 1.0);
      }
      break;
    case 2: {  // Himmelblau
      double x = X(l), y = X(l + 1);
      double a = x * x + y - 11.0, b = x + y * y - 7.0;
      f = a * a + b * b;
      G(gl) = 4.0 * a * x + 2.0 * b; G(gl + 1) = 2.0 * a + 4.0 * b * y;
      H(hr, hc) = 12.0 * x * x + 4.0 * y - 42.0; H(hr, hc + 1) = 4.0 * x + 4.0 * y;
      H(hr + 1, hc) = 4.0 * x + 4.0 * y; H(hr + 1, hc + 1) = 4.0 * x + 12.0 * y * y - 26.0;
      break;
    }
    default: {  // double well, not convex near the origin
      double x = X(l), y = X(l + 1);
      f = x * x * x * x - 2.0 * x * x + y * y + p * x;
      G(gl) = 4.0 * x * x * x - 4.0 * x + p; G(gl + 1) = 2.0 * y;
      H(hr, hc) = 12.0 * x * x - 4.0; H(hr + 1, hc + 1) = 2.0;
      break;
    }
  }
}

struct MF : math_MultipleVarFunctionWithHessian {
  int k, n; double p; int nv = 0, ng = 0, nvs = 0, nh = 0, ns = 0;
  MF(int k_, int n_, double p_) : k(k_), n(n_), p(p_) {}
  int NbVariables() const override { return n; }
  bool Value(const math_Vector &X, double &F) override {
    math_Vector G(1, n); math_Matrix H(1, n, 1, n); min_eval(k, n, p, X, F, G, H); ++nv; return true;
  }
  bool Gradient(const math_Vector &X, math_Vector &G) override {
    double F; math_Matrix H(1, n, 1, n); min_eval(k, n, p, X, F, G, H); ++ng; return true;
  }
  bool Values(const math_Vector &X, double &F, math_Vector &G) override {
    math_Matrix H(1, n, 1, n); min_eval(k, n, p, X, F, G, H); ++nvs; return true;
  }
  bool Values(const math_Vector &X, double &F, math_Vector &G, math_Matrix &H) override {
    min_eval(k, n, p, X, F, G, H); ++nh; return true;
  }
  int GetStateNumber() override { return ++ns; }
  void counts(R &r) { R v = {(double)nv, (double)ng, (double)nvs, (double)nh, (double)ns}; r.insert(r.end(), v.begin(), v.end()); nv = ng = nvs = nh = ns = 0; }
};

int main() {
  Out o;
  o.begin("math_min");
  Rng g(0x6d696e696dull);
  for (int t = 0; t < 336; ++t) {
    int k = t % 6;
    int nv = set_nv(k), ne = set_ne(k);
    bool hard = t >= 240;  // no root or far starts: divergence and failure paths
    double p = hard ? g.uniform(-1.0, 0.3) : g.uniform(0.5, 3.0);
    if (k == 5 && !hard) p = g.uniform(-1, 1);
    math_Vector start(1, nv), inf(1, nv), sup(1, nv), tol(1, nv);
    for (int i = 1; i <= nv; ++i) {
      start(i) = hard ? g.uniform(-30, 30) : g.uniform(-2, 2);
      inf(i) = g.uniform(-3, -0.2);
      sup(i) = g.uniform(0.2, 3);
      tol(i) = 1e-10;
    }
    if (t % 7 == 3) start(1) = inf(1);  // start on a bound
    FS F(k, p);
    R r;
    for (int mode = 0; mode < 3; ++mode) {
      math_FunctionSetRoot sr(F, tol, 100);
      if (mode == 0) sr.Perform(F, start, false);
      else if (mode == 1) sr.Perform(F, start, inf, sup, false);
      else sr.Perform(F, start, inf, sup, true);
      r.push_back(sr.IsDone());
      r.push_back(sr.IsDivergent());
      if (sr.IsDone()) {
        pv(r, sr.Root()); r.push_back(sr.NbIterations()); r.push_back(sr.StateNumber());
        pv(r, sr.FunctionSetErrors()); pm(r, sr.Derivative());
      }
      F.counts(r);
    }
    if (nv == ne) {
      for (int mode = 0; mode < 2; ++mode) {
        math_NewtonFunctionSetRoot nr(F, tol, 1e-10, 100);
        if (mode == 0) nr.Perform(F, start);
        else nr.Perform(F, start, inf, sup);
        r.push_back(nr.IsDone());
        if (nr.IsDone()) {
          pv(r, nr.Root()); r.push_back(nr.NbIterations());  // StateNumber() is declared but not defined in OCCT 8.0.2
          pv(r, nr.FunctionSetErrors()); pm(r, nr.Derivative());
        }
        F.counts(r);
      }
    }
    o.case_("{\"kind\":\"set\",\"k\":" + std::to_string(k) + ",\"p\":" + num(p) + ",\"start\":" + arr(R(&start(1), &start(1) + nv)) +
            ",\"inf\":" + arr(R(&inf(1), &inf(1) + nv)) + ",\"sup\":" + arr(R(&sup(1), &sup(1) + nv)) + ",\"r\":" + arr(r) + "}");
  }
  for (int t = 0; t < 160; ++t) {
    int k = t % 4;
    int n = (k <= 1) ? 2 + (int)(g.next() % 4) : 2;
    double p = g.uniform(-1, 1);
    math_Vector start(1, n), left(1, n), right(1, n);
    for (int i = 1; i <= n; ++i) {
      start(i) = g.uniform(-1.5, 1.5);
      left(i) = start(i) - g.uniform(0.1, 2);
      right(i) = start(i) + g.uniform(0.1, 2);
    }
    MF F(k, n, p);
    R r;
    {
      math_Matrix dirs(1, n, 1, n, 0.0);
      for (int i = 1; i <= n; ++i) dirs(i, i) = 1.0;
      math_Powell pw(F, 1e-10, 200, 1e-12);
      pw.Perform(F, start, dirs);
      r.push_back(pw.IsDone());
      if (pw.IsDone()) { pv(r, pw.Location()); r.push_back(pw.Minimum()); r.push_back(pw.NbIterations()); }
      F.counts(r);
    }
    for (int bounded = 0; bounded < 2; ++bounded) {
      math_BFGS bf(n, 1e-8, 200, 1e-12);
      if (bounded) bf.SetBoundary(left, right);
      bf.Perform(F, start);
      r.push_back(bf.IsDone());
      if (bf.IsDone()) { pv(r, bf.Location()); r.push_back(bf.Minimum()); pv(r, bf.Gradient()); r.push_back(bf.NbIterations()); }
      F.counts(r);
    }
    {
      math_FRPR fr(F, 1e-10, 200, 1e-12);
      fr.Perform(F, start);
      r.push_back(fr.IsDone());
      if (fr.IsDone()) { pv(r, fr.Location()); r.push_back(fr.Minimum()); pv(r, fr.Gradient()); r.push_back(fr.NbIterations()); }
      F.counts(r);
    }
    for (int mode = 0; mode < 3; ++mode) {
      math_NewtonMinimum nm(F, 1e-7, 40, 1e-6, mode != 2);
      if (mode == 1) nm.SetBoundary(left, right);
      nm.Perform(F, start);
      r.push_back(nm.IsDone());
      r.push_back((double)nm.GetStatus());
      if (nm.IsDone()) {
        pv(r, nm.Location());  // IsConvex() is declared but not defined in OCCT 8.0.2
        r.push_back(nm.Minimum()); pv(r, nm.Gradient()); r.push_back(nm.NbIterations());
      }
      F.counts(r);
    }
    o.case_("{\"kind\":\"min\",\"k\":" + std::to_string(k) + ",\"n\":" + std::to_string(n) + ",\"p\":" + num(p) +
            ",\"start\":" + arr(R(&start(1), &start(1) + n)) + ",\"left\":" + arr(R(&left(1), &left(1) + n)) +
            ",\"right\":" + arr(R(&right(1), &right(1) + n)) + ",\"r\":" + arr(r) + "}");
  }
  o.end();
}
