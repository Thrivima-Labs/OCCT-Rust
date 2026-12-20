// Goldens for occt-math polynomial roots and one-variable solvers: math_DirectPolynomialRoots, math_FunctionRoot,
// math_BissecNewton, math_BracketedRoot, math_NewtonFunctionRoot, math_FunctionRoots, math_BracketMinimum,
// math_BrentMinimum. The test functions are written identically in crates/occt-math/tests/roots.rs; besides the
// results, "r" records how many times each solver called Value, Derivative and Values, so the iteration path
// itself is compared, not only where it ends.
#include "oracle.hxx"
#include <math_BissecNewton.hxx>
#include <math_BracketMinimum.hxx>
#include <math_BracketedRoot.hxx>
#include <math_BrentMinimum.hxx>
#include <math_DirectPolynomialRoots.hxx>
#include <math_FunctionRoot.hxx>
#include <math_FunctionRoots.hxx>
#include <math_FunctionWithDerivative.hxx>
#include <math_NewtonFunctionRoot.hxx>
#include <Standard_Failure.hxx>

using namespace oracle;
typedef std::vector<double> R;

// f and f' of test function k with parameter p.
static void eval(int k, double p, double x, double &f, double &d) {
  switch (k) {
    case 0: f = ((x - p) * (x - 1.0)) * (x + 2.0); d = (x - 1.0) * (x + 2.0) + (x - p) * (x + 2.0) + (x - p) * (x - 1.0); break;
    case 1: f = std::sin(x) - p * x; d = std::cos(x) - p; break;
    case 2: f = std::exp(x) - 3.0 - p; d = std::exp(x); break;
    case 3: f = (x - p) * (x - p) * (x + 1.0); d = 2.0 * (x - p) * (x + 1.0) + (x - p) * (x - p); break;
    case 4: f = x * x * x - p; d = 3.0 * x * x; break;
    case 5: f = std::cos(3.0 * x) + 0.2 * x - p; d = -3.0 * std::sin(3.0 * x) + 0.2; break;
    case 6: f = (x - p) * (x - p) - 1.0e-10; d = 2.0 * (x - p); break;
    default: f = std::sin(5.0 * x) * std::exp(-x * x) - p; d = (5.0 * std::cos(5.0 * x) - 2.0 * x * std::sin(5.0 * x)) * std::exp(-x * x); break;
  }
}
static const int NF = 8;

struct F1 : math_FunctionWithDerivative {
  int k; double p; int nv = 0, nd = 0, nvs = 0, ns = 0;
  F1(int k_, double p_) : k(k_), p(p_) {}
  bool Value(const double x, double &f) override { double d; eval(k, p, x, f, d); ++nv; return true; }
  bool Derivative(const double x, double &d) override { double f; eval(k, p, x, f, d); ++nd; return true; }
  bool Values(const double x, double &f, double &d) override { eval(k, p, x, f, d); ++nvs; return true; }
  int GetStateNumber() override { return ++ns; }
  void counts(R &r) { r.push_back(nv); r.push_back(nd); r.push_back(nvs); r.push_back(ns); nv = nd = nvs = ns = 0; }
};

static void poly(Out &o, int deg, const double c[5]) {
  R r;
  math_DirectPolynomialRoots *pr;
  if (deg == 4) pr = new math_DirectPolynomialRoots(c[0], c[1], c[2], c[3], c[4]);
  else if (deg == 3) pr = new math_DirectPolynomialRoots(c[0], c[1], c[2], c[3]);
  else if (deg == 2) pr = new math_DirectPolynomialRoots(c[0], c[1], c[2]);
  else pr = new math_DirectPolynomialRoots(c[0], c[1]);
  r.push_back(pr->IsDone());
  if (pr->IsDone()) {
    r.push_back(pr->InfiniteRoots());
    if (!pr->InfiniteRoots()) {
      r.push_back(pr->NbSolutions());
      for (int i = 1; i <= pr->NbSolutions(); ++i) r.push_back(pr->Value(i));
    }
  }
  delete pr;
  R cc(c, c + deg + 1);
  o.case_("{\"kind\":\"poly\",\"c\":" + arr(cc) + ",\"r\":" + arr(r) + "}");
}

static void quartic_from_roots(Out &o, double s, double r1, double r2, double r3, double r4) {
  // s (x - r1)(x - r2)(x - r3)(x - r4)
  double c[5] = {s, -s * (r1 + r2 + r3 + r4), s * (r1 * r2 + r1 * r3 + r1 * r4 + r2 * r3 + r2 * r4 + r3 * r4),
                 -s * (r1 * r2 * r3 + r1 * r2 * r4 + r1 * r3 * r4 + r2 * r3 * r4), s * (r1 * r2 * r3 * r4)};
  poly(o, 4, c);
}

int main() {
  Out o;
  o.begin("math_roots");
  Rng g(0x726f6f7473ull);
  // Polynomials: random, structured, degenerate.
  for (int t = 0; t < 400; ++t) {
    int deg = 1 + t % 4;
    double c[5];
    double scale = std::pow(10.0, (double)((int)(g.next() % 13) - 6));
    for (int i = 0; i < 5; ++i) c[i] = scale * g.uniform(-10, 10);
    if (t % 17 == 5) c[0] = 0.0;              // lower degree in disguise
    if (t % 23 == 7) c[deg] = 0.0;            // zero root
    if (t % 29 == 11) c[1] = 0.0;
    poly(o, deg, c);
  }
  for (int t = 0; t < 200; ++t) {
    double a = g.uniform(-3, 3), b = g.uniform(-3, 3), s = g.uniform(0.1, 10) * (t % 2 ? 1 : -1);
    switch (t % 8) {
      case 0: quartic_from_roots(o, s, a, a, a, a); break;                       // quadruple
      case 1: quartic_from_roots(o, s, a, a, a, b); break;                       // triple
      case 2: quartic_from_roots(o, s, a, a, b, b); break;                       // two doubles
      case 3: quartic_from_roots(o, s, a, a + 1e-8, b, b + 1e-6); break;         // close pairs
      case 4: { double c[5] = {s, 0, s * (1 + a * a), 0, s * a * a}; poly(o, 4, c); break; }  // (x^2+1)(x^2+a^2)
      case 5: { double c[4] = {s, -s * 3 * a, s * 3 * a * a, -s * a * a * a}; poly(o, 3, c); break; }  // (x-a)^3
      case 6: { double c[4] = {s, -s * (2 * a + b), s * (a * a + 2 * a * b), -s * a * a * b}; poly(o, 3, c); break; }
      default: { double c[3] = {s, -2 * s * a, s * a * a}; poly(o, 2, c); break; }  // double root
    }
  }
  { double z[5] = {0, 0, 0, 0, 0}; for (int d = 1; d <= 4; ++d) poly(o, d, z); }
  { double z[5] = {0, 0, 0, 0, 1}; for (int d = 1; d <= 4; ++d) poly(o, d, z + 4 - d); }
  { double c[5] = {1, 0, 0, 0, 0}; poly(o, 4, c); poly(o, 3, c); poly(o, 2, c); }
  { double c[5] = {1e-300, 1, 1, 1, 1}; poly(o, 4, c); }
  { double c[5] = {1, 1e300, -1e300, 1, 1}; poly(o, 4, c); }

  // One-variable solvers.
  for (int t = 0; t < 320; ++t) {
    int k = t % NF;
    double p;
    switch (k) {
      case 0: p = g.uniform(-1.5, 2.5); break;
      case 1: p = g.uniform(0.05, 0.9); break;
      case 2: p = g.uniform(-2.5, 5); break;
      case 3: p = g.uniform(-0.5, 2); break;
      case 4: p = g.uniform(-8, 8); break;
      case 5: p = g.uniform(-0.8, 0.8); break;
      case 6: p = g.uniform(-1, 1); break;
      default: p = g.uniform(-0.4, 0.4); break;
    }
    double guess = g.uniform(-2, 2), a = g.uniform(-3, -0.5), b = g.uniform(0.5, 3);
    double tol = std::pow(10.0, -(double)(4 + g.next() % 9));
    int ns = 5 + (int)(g.next() % 40);
    double epsx = (t % 3 == 0) ? 0.0 : tol, epsf = (t % 4 == 0) ? 0.0 : 1e-8, epsnull = (t % 5 == 0) ? 0.0 : 1e-12;
    double kk = (t % 6 == 0) ? 0.1 : 0.0;
    F1 F(k, p);
    R r;
    {
      math_FunctionRoot fr(F, guess, tol, 100);
      r.push_back(fr.IsDone());
      if (fr.IsDone()) { r.push_back(fr.Root()); r.push_back(fr.Derivative()); r.push_back(fr.Value()); r.push_back(fr.NbIterations()); }
      F.counts(r);
    }
    {
      math_FunctionRoot fr(F, guess, tol, a, b, 100);
      r.push_back(fr.IsDone());
      if (fr.IsDone()) { r.push_back(fr.Root()); r.push_back(fr.Derivative()); r.push_back(fr.Value()); r.push_back(fr.NbIterations()); }
      F.counts(r);
    }
    {
      math_BissecNewton bn(tol);
      bn.Perform(F, a, b, 100);
      r.push_back(bn.IsDone());
      if (bn.IsDone()) { r.push_back(bn.Root()); r.push_back(bn.Derivative()); r.push_back(bn.Value()); }
      F.counts(r);
    }
    {
      math_BracketedRoot br(F, a, b, tol, 100, 1e-12);
      r.push_back(br.IsDone());
      if (br.IsDone()) { r.push_back(br.Root()); r.push_back(br.Value()); r.push_back(br.NbIterations()); }
      F.counts(r);
    }
    {
      math_NewtonFunctionRoot nr(F, guess, tol, tol, 100);
      r.push_back(nr.IsDone());
      if (nr.IsDone()) { r.push_back(nr.Root()); r.push_back(nr.Derivative()); r.push_back(nr.Value()); r.push_back(nr.NbIterations()); }
      F.counts(r);
      math_NewtonFunctionRoot nb(F, guess, tol, tol, a, b, 100);
      r.push_back(nb.IsDone());
      if (nb.IsDone()) { r.push_back(nb.Root()); r.push_back(nb.Derivative()); r.push_back(nb.Value()); r.push_back(nb.NbIterations()); }
      F.counts(r);
    }
    {
      math_FunctionRoots fr(F, a, b, ns, epsx, epsf, epsnull, kk);
      r.push_back(fr.IsDone());
      if (fr.IsDone()) {
        r.push_back(fr.IsAllNull());
        if (!fr.IsAllNull()) {
          r.push_back(fr.NbSolutions());
          for (int i = 1; i <= fr.NbSolutions(); ++i) { r.push_back(fr.Value(i)); r.push_back(fr.StateNumber(i)); }
        }
      }
      F.counts(r);
    }
    {
      math_BracketMinimum bm(F, guess, guess + 0.25);
      r.push_back(bm.IsDone());
      if (bm.IsDone()) {
        double ax, bx, cx, fa, fb, fc;
        bm.Values(ax, bx, cx); bm.FunctionValues(fa, fb, fc);
        R v = {ax, bx, cx, fa, fb, fc};
        r.insert(r.end(), v.begin(), v.end());
        F.counts(r);
        math_BrentMinimum bmin(tol, 100, 1e-12);
        bmin.Perform(F, ax, bx, cx);
        r.push_back(bmin.IsDone());
        if (bmin.IsDone()) { r.push_back(bmin.Location()); r.push_back(bmin.Minimum()); r.push_back(bmin.NbIterations()); }
        math_BrentMinimum bfb(tol, fb, 100, 1e-12);
        bfb.Perform(F, ax, bx, cx);
        r.push_back(bfb.IsDone());
        if (bfb.IsDone()) { r.push_back(bfb.Location()); r.push_back(bfb.Minimum()); r.push_back(bfb.NbIterations()); }
      }
      F.counts(r);
      math_BracketMinimum lim(guess, guess + 0.25);
      lim.SetLimits(a, b);
      lim.Perform(F);
      r.push_back(lim.IsDone());
      if (lim.IsDone()) {
        double ax, bx, cx, fa, fb, fc;
        lim.Values(ax, bx, cx); lim.FunctionValues(fa, fb, fc);
        R v = {ax, bx, cx, fa, fb, fc};
        r.insert(r.end(), v.begin(), v.end());
      }
      F.counts(r);
    }
    o.case_("{\"kind\":\"f1\",\"k\":" + std::to_string(k) + ",\"p\":" + num(p) + ",\"guess\":" + num(guess) + ",\"a\":" + num(a) +
            ",\"b\":" + num(b) + ",\"tol\":" + num(tol) + ",\"ns\":" + std::to_string(ns) + ",\"epsx\":" + num(epsx) +
            ",\"epsf\":" + num(epsf) + ",\"epsnull\":" + num(epsnull) + ",\"kk\":" + num(kk) + ",\"r\":" + arr(r) + "}");
  }
  o.end();
}
