// occt-bspl oracle: BSplCLib::BuildSchoenbergPoints, BuildBSpMatrix, FactorBandedMatrix, SolveBandedSystem
// (plain, rational homogeneous or not) and Interpolate (raw 1..4-D, rational, gp_Pnt).
//
// Cases whose collocation row would put a basis function outside the band (OCCT then writes outside the
// matrix) are skipped; the Rust port reports them as BuildBSpMatrix error 3.
#include "bspl_gen.hxx"
#include <math_Matrix.hxx>
#include <Standard_Failure.hxx>
using namespace bspl;
using oracle::arr;
using oracle::num;

static std::vector<double> mat(const math_Matrix &m) {
  std::vector<double> v;
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i)
    for (int j = m.LowerCol(); j <= m.UpperCol(); ++j) v.push_back(m(i, j));
  return v;
}

int main() {
  oracle::Out out;
  out.begin("bspl_interp");
  Rng r(0x1A7E);
  int made = 0;
  for (int n = 0; made < 300 && n < 3000; ++n) {
    int deg = (n % 8) + 1;
    if (n % 29 == 3) deg = irand(r, 9, 14);
    Curve c = randomCurve(r, deg, false, true);
    std::vector<double> fk = flatKnots(c);
    NCollection_Array1<double> F = A(fk);
    int np = c.nbPoles();
    NCollection_Array1<double> S(1, np);
    BSplCLib::BuildSchoenbergPoints(deg, F, S);
    std::vector<double> prm = V(S);
    std::vector<int> co(np, 0);
    // Some derivative conditions: the row takes the previous row's parameter.
    if (deg >= 2 && chance(r, 0.4)) {
      int k = irand(r, 1, 2);
      for (int t = 0; t < k; ++t) {
        int i = irand(r, 1, np - 1);
        prm[i] = prm[i - 1];
        co[i] = irand(r, 1, std::min(2, deg - 1));
      }
    }
    if (chance(r, 0.2)) for (auto &p : prm) p += r.uniform(-1e-3, 1e-3) * (fk.back() - fk.front());
    // Skip rows OCCT would write outside its band for.
    bool bad = false;
    for (int i = 1; i <= np && !bad; ++i) {
      math_Matrix B(1, deg + 1, 1, deg + 1, 0.0);
      int first = 0;
      int code = BSplCLib::EvalBsplineBasis(co[i - 1], deg + 1, F, prm[i - 1], first, B);
      int idx = deg + 1 + first - i;
      bad = code != 0 || idx < 1 || idx + deg > 2 * deg + 1;
    }
    if (bad) continue;
    ++made;
    NCollection_Array1<double> P = A(prm);
    NCollection_Array1<int> CO = AI(co);
    math_Matrix M(1, np, 1, 2 * deg + 1);
    int ub = -1, lb = -1;
    int bcode = BSplCLib::BuildBSpMatrix(P, CO, F, deg, M, ub, lb);
    std::vector<double> built = mat(M);
    int pivot = -1;
    int fcode = BSplCLib::FactorBandedMatrix(M, ub, lb, pivot);
    std::vector<double> factored = mat(M);
    std::vector<int> ints = {bcode, ub, lb, fcode, pivot};
    std::vector<double> rhs, sol;
    for (int dim = 1; dim <= 4; ++dim) {
      std::vector<double> a(np * dim);
      for (auto &x : a) x = r.uniform(-10, 10);
      rhs.insert(rhs.end(), a.begin(), a.end());
      ints.push_back(fcode == 0 ? BSplCLib::SolveBandedSystem(M, ub, lb, dim, a[0]) : -1);
      sol.insert(sol.end(), a.begin(), a.end());
    }
    std::vector<double> rp, rw, rsol;
    for (int hom = 0; hom < 2; ++hom) {
      std::vector<double> p(np * 3), w(np);
      for (auto &x : p) x = r.uniform(-10, 10);
      for (auto &x : w) x = r.uniform(0.3, 3);
      rp.insert(rp.end(), p.begin(), p.end());
      rw.insert(rw.end(), w.begin(), w.end());
      ints.push_back(fcode == 0 ? BSplCLib::SolveBandedSystem(M, ub, lb, hom == 1, 3, p[0], w[0]) : -1);
      rsol.insert(rsol.end(), p.begin(), p.end());
      rsol.insert(rsol.end(), w.begin(), w.end());
    }
    // Interpolate: raw 2-D, rational 3-D, gp_Pnt
    std::vector<double> ip;
    {
      std::vector<double> a(np * 2);
      for (auto &x : a) x = r.uniform(-10, 10);
      rhs.insert(rhs.end(), a.begin(), a.end());
      int inv = -9;
      bool ok = true;
      try { BSplCLib::Interpolate(deg, F, P, CO, 2, a[0], inv); } catch (Standard_Failure &) { ok = false; }
      ints.push_back(ok); ints.push_back(inv);
      ip.insert(ip.end(), a.begin(), a.end());
      std::vector<double> p(np * 3), w(np);
      for (auto &x : p) x = r.uniform(-10, 10);
      for (auto &x : w) x = r.uniform(0.3, 3);
      rhs.insert(rhs.end(), p.begin(), p.end());
      rhs.insert(rhs.end(), w.begin(), w.end());
      ok = true;
      try { BSplCLib::Interpolate(deg, F, P, CO, 3, p[0], w[0], inv); } catch (Standard_Failure &) { ok = false; }
      ints.push_back(ok); ints.push_back(inv);
      ip.insert(ip.end(), p.begin(), p.end());
      ip.insert(ip.end(), w.begin(), w.end());
      NCollection_Array1<gp_Pnt> G(1, np);
      for (int i = 1; i <= np; ++i) {
        G(i) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
        rhs.push_back(G(i).X()); rhs.push_back(G(i).Y()); rhs.push_back(G(i).Z());
      }
      ok = true;
      try { BSplCLib::Interpolate(deg, F, P, CO, G, inv); } catch (Standard_Failure &) { ok = false; }
      ints.push_back(ok); ints.push_back(inv);
      for (int i = 1; i <= np; ++i) { ip.push_back(G(i).X()); ip.push_back(G(i).Y()); ip.push_back(G(i).Z()); }
    }
    out.case_("{\"deg\":" + std::to_string(deg) + ",\"flat\":" + arr(fk) + ",\"schoenberg\":" + arr(V(S)) +
              ",\"params\":" + arr(prm) + ",\"contact\":" + arri(co) + ",\"ints\":" + arri(ints) + ",\"built\":" +
              arr(built) + ",\"factored\":" + arr(factored) + ",\"rhs\":" + arr(rhs) + ",\"sol\":" + arr(sol) +
              ",\"rp\":" + arr(rp) + ",\"rw\":" + arr(rw) + ",\"rsol\":" + arr(rsol) + ",\"ip\":" + arr(ip) + "}");
  }
  out.end();
}
