// occt-bspl oracle: PLib (EvalPolynomial, NoDerivativeEvalPolynomial, EvalPoly2Var, RationalDerivative(s), Bin,
// CoefficientsPoles, Trimming).
#include "bspl_gen.hxx"
#include <PLib.hxx>
using namespace bspl;
using oracle::arr;
using oracle::num;

int main() {
  oracle::Out out;
  out.begin("bspl_plib");
  Rng r(0x9118);
  std::vector<double> bins;
  for (int n = 0; n <= 25; ++n) for (int p = 0; p <= n; ++p) bins.push_back(PLib::Bin(n, p));
  out.case_("{\"kind\":\"bin\",\"v\":" + arr(bins) + "}");
  for (int n = 0; n < 400; ++n) {
    int deg = irand(r, 0, 12), dim = irand(r, 1, 9), dr = irand(r, 0, 5);
    if (n % 7 == 0) dim = irand(r, 10, 18);
    std::vector<double> c((deg + 1) * dim), res((dr + 1) * dim), res0(dim);
    for (auto &x : c) x = r.uniform(-5, 5);
    double par = chance(r, 0.2) ? (chance(r, 0.5) ? 0.0 : 1.0) : r.uniform(-2, 2);
    PLib::EvalPolynomial(par, dr, deg, dim, c[0], res[0]);
    PLib::NoDerivativeEvalPolynomial(par, deg, dim, deg * dim, c[0], res0[0]);
    out.case_("{\"kind\":\"eval\",\"deg\":" + std::to_string(deg) + ",\"dim\":" + std::to_string(dim) + ",\"dr\":" + std::to_string(dr) +
              ",\"par\":" + num(par) + ",\"c\":" + arr(c) + ",\"res\":" + arr(res) + ",\"res0\":" + arr(res0) + "}");
  }
  for (int n = 0; n < 100; ++n) {
    int ud = irand(r, 0, 6), vd = irand(r, 0, 6), dim = irand(r, 1, 4), udr = irand(r, 0, 3), vdr = irand(r, 0, 3);
    std::vector<double> c((ud + 1) * (vd + 1) * dim), res(dim);
    for (auto &x : c) x = r.uniform(-5, 5);
    double u = r.uniform(-1, 2), v = r.uniform(-1, 2);
    PLib::EvalPoly2Var(u, v, udr, vdr, ud, vd, dim, c[0], res[0]);
    out.case_("{\"kind\":\"poly2\",\"ud\":" + std::to_string(ud) + ",\"vd\":" + std::to_string(vd) + ",\"dim\":" + std::to_string(dim) +
              ",\"udr\":" + std::to_string(udr) + ",\"vdr\":" + std::to_string(vdr) + ",\"u\":" + num(u) + ",\"v\":" + num(v) +
              ",\"c\":" + arr(c) + ",\"res\":" + arr(res) + "}");
  }
  for (int n = 0; n < 300; ++n) {
    int deg = irand(r, 0, 10), dim = irand(r, 1, 5), dr = irand(r, 0, 6);
    std::vector<double> d((deg + 1) * (dim + 1)), all((dr + 1) * dim), last(dim);
    for (auto &x : d) x = r.uniform(-5, 5);
    d[dim] = r.uniform(0.3, 3); // weight
    PLib::RationalDerivative(deg, dr, dim, d[0], all[0], true);
    PLib::RationalDerivative(deg, dr, dim, d[0], last[0], false);
    std::vector<double> p((dr + 1) * dim), w(dr + 1), rd((dr + 1) * dim);
    for (auto &x : p) x = r.uniform(-5, 5);
    for (auto &x : w) x = r.uniform(-2, 2);
    w[0] = r.uniform(0.3, 3);
    PLib::RationalDerivatives(dr, dim, p[0], w[0], rd[0]);
    out.case_("{\"kind\":\"rat\",\"deg\":" + std::to_string(deg) + ",\"dim\":" + std::to_string(dim) + ",\"dr\":" + std::to_string(dr) +
              ",\"d\":" + arr(d) + ",\"all\":" + arr(all) + ",\"last\":" + arr(last) + ",\"p\":" + arr(p) + ",\"w\":" + arr(w) +
              ",\"rd\":" + arr(rd) + "}");
  }
  for (int n = 0; n < 200; ++n) {
    int len = irand(r, 2, 14), dim = irand(r, 1, 4);
    bool rat = chance(r, 0.5);
    std::vector<double> c(len * dim), wc(len);
    for (auto &x : c) x = r.uniform(-5, 5);
    for (auto &x : wc) x = r.uniform(0.5, 2);
    NCollection_Array1<double> C = A(c), WC = A(wc), P(1, len * dim), WP(1, len);
    PLib::CoefficientsPoles(dim, C, rat ? &WC : nullptr, P, rat ? &WP : nullptr);
    double u1 = r.uniform(-1, 1), u2 = u1 + r.uniform(0.1, 2);
    NCollection_Array1<double> T = A(c), TW = A(wc);
    PLib::Trimming(u1, u2, dim, T, rat ? &TW : nullptr);
    std::string s = "{\"kind\":\"cp\",\"dim\":" + std::to_string(dim) + ",\"rat\":" + boolean(rat) + ",\"c\":" + arr(c) + ",\"wc\":" + arr(wc) +
                    ",\"poles\":" + arr(V(P)) + ",\"u1\":" + num(u1) + ",\"u2\":" + num(u2) + ",\"trim\":" + arr(V(T));
    if (rat) s += ",\"weights\":" + arr(V(WP)) + ",\"trimw\":" + arr(V(TW));
    out.case_(s + "}");
  }
  out.end();
}
