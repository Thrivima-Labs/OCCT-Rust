// PLib_JacobiPolynomial, PLib_HermitJacobi and PLib::HermiteCoefficients oracle. For every constraint order
// (C0, C1, C2) and work degrees over the whole valid range (plus a few invalid ones, which throw): Gauss points
// and weights for every table size (sizes <= Degree throw), MaxValue, MaxError / AverageError / ReduceDegree /
// ToCoefficients on random coefficient sets of dimension 1..4, and D0..D3 at random parameters in [-1, 1]
// (including the ends). HermiteCoefficients on random intervals and orders, valid and refused.
// Records: {"q": query, "i": [ints], "a": [inputs], "v": [values]} or "x":1 when it threw.
#include "approx2_common.hxx"
#include <PLib.hxx>
#include <PLib_HermitJacobi.hxx>
#include <PLib_JacobiPolynomial.hxx>
#include <math_Matrix.hxx>

static int nrec = 0;
static void rec(const char *q, const apx::I &i, const apx::V &a, const apx::V &v, bool x = false) {
  ax2::Obj o;
  o.str("q", q).ia("i", i).a("a", a);
  if (x) o.i("x", 1); else o.a("v", v);
  std::printf("%s%s", nrec++ ? ",\n" : "", o.done().c_str());
}

int main() {
  oracle::Rng r(0x9a1bu);
  std::printf("{\"cases\":[\n");
  static const GeomAbs_Shape ords[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2};
  static const int gauss[] = {8, 10, 15, 20, 25, 30, 40, 50, 61};
  for (int niv = 0; niv <= 2; ++niv) {
    for (int w = 2 * niv; w <= 2 * niv + 2 + 31; ++w) {
      // Jacobi
      std::unique_ptr<PLib_JacobiPolynomial> J;
      try { J.reset(new PLib_JacobiPolynomial(w, ords[niv])); } catch (const Standard_Failure &) { rec("jnew", {niv, w}, {}, {}, true); continue; }
      int deg = w - 2 * (niv + 1);
      rec("jnew", {niv, w}, {}, {(double)J->WorkDegree(), (double)J->NivConstr()});
      for (int g : gauss) {
        NCollection_Array1<double> p(0, g / 2);
        try { J->Points(g, p); } catch (const Standard_Failure &) { rec("jpts", {niv, w, g}, {}, {}, true); continue; }
        apx::V v(p.begin(), p.end());
        rec("jpts", {niv, w, g}, {}, v);
        NCollection_Array2<double> wt(0, g / 2, 0, deg);
        J->Weights(g, wt);
        apx::V vw;
        for (int i = 0; i <= g / 2; ++i) for (int j = 0; j <= deg; ++j) vw.push_back(wt(i, j));
        rec("jwts", {niv, w, g}, {}, vw);
      }
      NCollection_Array1<double> mv(0, deg);
      J->MaxValue(mv);
      rec("jmax", {niv, w}, {}, apx::V(mv.begin(), mv.end()));
      // Hermit-Jacobi on the same degree
      PLib_HermitJacobi H(w, ords[niv]);
      int degH = 2 * niv + 1;
      for (int t = 0; t < 6; ++t) {
        int dim = 1 + (int)(r.next() % 4);
        apx::V c((w + 1) * dim);
        double sc = std::pow(10.0, r.uniform(-8, 1));
        for (auto &x : c) x = r.uniform(-1, 1) * sc * (r.next() % 3 == 0 ? 1e-3 : 1.0);
        NCollection_Array1<double> ca(1, (int)c.size());
        for (size_t i = 0; i < c.size(); ++i) ca((int)i + 1) = c[i];
        int nd = 2 * niv + 1 + (int)(r.next() % (w - 2 * niv));
        double me = J->MaxError(dim, ca(1), nd);
        double ae = J->AverageError(dim, ca(1), nd);
        int md = 2 * niv + 1 + (int)(r.next() % (w - 2 * niv));
        double tol = std::pow(10.0, r.uniform(-10, 0));
        int newd = 0; double merr = 0;
        J->ReduceDegree(dim, md, tol, ca(1), newd, merr);
        rec("jerr", {niv, w, dim, nd, md}, c, {me, ae, (double)newd, merr, tol});
        int td = 2 * niv + 1 + (int)(r.next() % (w - 2 * niv));
        NCollection_Array1<double> out(1, (td + 1) * dim);
        out.Init(0);
        J->ToCoefficients(dim, td, ca, out);
        rec("jcoef", {niv, w, dim, td}, c, apx::V(out.begin(), out.end()));
        // Hermit
        double hme = H.MaxError(dim, ca(1), nd), hae = H.AverageError(dim, ca(1), nd);
        int hnewd = 0; double hmerr = 0;
        H.ReduceDegree(dim, md, tol, ca(1), hnewd, hmerr);
        rec("herr", {niv, w, dim, nd, md}, c, {hme, hae, (double)hnewd, hmerr, tol});
        int hd = degH + (int)(r.next() % (w - degH + 1));
        NCollection_Array1<double> hout(1, (hd + 1) * dim);
        hout.Init(0);
        H.ToCoefficients(dim, hd, ca, hout);
        rec("hcoef", {niv, w, dim, hd}, c, apx::V(hout.begin(), hout.end()));
      }
      for (int t = 0; t < 5; ++t) {
        double u = t == 0 ? -1.0 : t == 1 ? 1.0 : r.uniform(-1, 1);
        int nder = (int)(r.next() % 4);
        if (deg >= 0) {
          NCollection_Array1<double> b0(0, deg), b1(0, deg), b2(0, deg), b3(0, deg);
          b0.Init(0); b1.Init(0); b2.Init(0); b3.Init(0);
          switch (nder) { case 0: J->D0(u, b0); break; case 1: J->D1(u, b0, b1); break; case 2: J->D2(u, b0, b1, b2); break; default: J->D3(u, b0, b1, b2, b3); }
          apx::V v;
          for (auto *b : {&b0, &b1, &b2, &b3}) for (double x : *b) v.push_back(x);
          rec("jd", {niv, w, nder}, {u}, v);
        }
        NCollection_Array1<double> h0(0, w), h1(0, w), h2(0, w), h3(0, w);
        h0.Init(0); h1.Init(0); h2.Init(0); h3.Init(0);
        switch (nder) { case 0: H.D0(u, h0); break; case 1: H.D1(u, h0, h1); break; case 2: H.D2(u, h0, h1, h2); break; default: H.D3(u, h0, h1, h2, h3); }
        apx::V v;
        for (auto *b : {&h0, &h1, &h2, &h3}) for (double x : *b) v.push_back(x);
        rec("hd", {niv, w, nder}, {u}, v);
      }
    }
  }
  for (int t = 0; t < 400; ++t) {
    int fo = (int)(r.next() % 5) - (t % 50 == 0 ? 1 : 0), lo = (int)(r.next() % 5);
    double a = r.next() % 10 == 0 ? r.uniform(-200, 200) : r.uniform(-10, 10);
    double b = r.next() % 10 == 0 ? a + r.uniform(-0.01, 0.01) : r.uniform(-10, 10);
    if (r.next() % 20 == 0) { a = r.uniform(-0.004, 0.004); b = r.uniform(-0.004, 0.004); }
    int n = fo + lo + 2;
    if (n < 1) { rec("hcf", {fo, lo}, {a, b}, {0.0}); continue; }
    math_Matrix m(1, n, 1, n, 0.0);
    bool ok = PLib::HermiteCoefficients(a, b, fo, lo, m);
    apx::V v{(double)ok};
    if (ok) for (int i = 1; i <= n; ++i) for (int j = 1; j <= n; ++j) v.push_back(m(i, j));
    rec("hcf", {fo, lo}, {a, b}, v);
  }
  std::printf("\n]}\n");
  return 0;
}
