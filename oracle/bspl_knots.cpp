// occt-bspl oracle: BSplCLib knot utilities (Hunt, First/LastUKnotIndex, FlatIndex, LocateParameter overloads,
// NbPoles, KnotSequence, Knots, KnotForm, MultForm, KnotAnalysis, Reparametrize, Reverse, IsRational, PoleIndex,
// BuildKnots, PrepareInsertKnots, IncreaseDegreeCountKnots, PrepareUnperiodize, PrepareTrimming).
#include "bspl_gen.hxx"
using namespace bspl;
using oracle::arr;
using oracle::num;

int main() {
  oracle::Out out;
  out.begin("bspl_knots");
  Rng r(0x4A075);
  for (int n = 0; n < 300; ++n) {
    int deg = (n % 9) + 1;
    bool periodic = (n / 9) % 3 == 1;
    Curve c = randomCurve(r, deg, periodic, true);
    NCollection_Array1<double> K = A(c.knots), W = A(c.weights);
    NCollection_Array1<int> M = AI(c.mults);
    std::vector<double> fk = flatKnots(c);
    NCollection_Array1<double> F = A(fk);
    int nk = (int)c.knots.size();
    std::vector<int> ints; // misc integer results, in a fixed order
    ints.push_back(BSplCLib::FirstUKnotIndex(deg, M));
    ints.push_back(BSplCLib::LastUKnotIndex(deg, M));
    ints.push_back(BSplCLib::NbPoles(deg, periodic, M));
    ints.push_back(BSplCLib::KnotSequenceLength(M, deg, periodic));
    ints.push_back(BSplCLib::KnotSequenceLength(M, 0, periodic));
    for (int i = 1; i <= nk; ++i) ints.push_back(BSplCLib::FlatIndex(deg, i, M, periodic));
    for (int i = 1; i <= nk; ++i) ints.push_back(BSplCLib::PoleIndex(deg, i, periodic, M));
    ints.push_back((int)BSplCLib::KnotForm(K, 1, nk));
    ints.push_back((int)BSplCLib::MultForm(M, 1, nk));
    GeomAbs_BSplKnotDistribution kf;
    int maxm;
    BSplCLib::KnotAnalysis(deg, periodic, K, M, kf, maxm);
    ints.push_back((int)kf);
    ints.push_back(maxm);
    ints.push_back(BSplCLib::MaxKnotMult(M, 1, nk));
    ints.push_back(BSplCLib::MinKnotMult(M, 1, nk));
    int np = c.nbPoles();
    for (int i = 1; i <= np; ++i) for (int j = i; j <= np + 2; ++j) ints.push_back(BSplCLib::IsRational(W, i, j) ? 1 : 0);
    ints.push_back(BSplCLib::KnotsLength(F));
    if (!periodic) {
      for (int nd = deg; nd <= deg + 3; ++nd) ints.push_back(BSplCLib::IncreaseDegreeCountKnots(deg, nd, periodic, M));
    } else {
      int a, b;
      BSplCLib::PrepareUnperiodize(deg, M, a, b);
      ints.push_back(a); ints.push_back(b);
    }
    // The degree-0 KnotSequence writes before its array for periodic knots (M1 <= 0): non-periodic only.
    NCollection_Array1<double> S0(1, BSplCLib::KnotSequenceLength(M, 0, false));
    BSplCLib::KnotSequence(K, M, S0, false);
    NCollection_Array1<double> KK(1, BSplCLib::KnotsLength(F));
    NCollection_Array1<int> MM(1, BSplCLib::KnotsLength(F));
    BSplCLib::Knots(F, KK, MM);
    double u1 = r.uniform(-3, 3), u2 = r.uniform(-3, 3);
    NCollection_Array1<double> RK = A(c.knots);
    BSplCLib::Reparametrize(u1, u2, RK);
    NCollection_Array1<double> RV = A(c.knots);
    BSplCLib::Reverse(RV);
    NCollection_Array1<int> RM = AI(c.mults);
    BSplCLib::Reverse(RM);
    int L = irand(r, 1, np);
    NCollection_Array1<gp_Pnt> RP = P3(c);
    BSplCLib::Reverse(RP, L);
    std::vector<double> rp;
    for (int i = 1; i <= np; ++i) { rp.push_back(RP(i).X()); rp.push_back(RP(i).Y()); rp.push_back(RP(i).Z()); }
    // Locate at each parameter: knots+mults overload, flat overload, eval overload (mults / flat), Hunt.
    std::vector<double> us = params(r, c, 6);
    std::vector<int> loc;
    std::vector<double> locu;
    int f = periodic ? 1 : BSplCLib::FirstUKnotIndex(deg, M), l = periodic ? nk : BSplCLib::LastUKnotIndex(deg, M);
    for (double u : us) {
      int ki; double nu;
      BSplCLib::LocateParameter(deg, K, M, u, periodic, 1, nk, ki, nu); loc.push_back(ki); locu.push_back(nu);
      BSplCLib::LocateParameter(deg, K, M, u, periodic, f, l, ki, nu); loc.push_back(ki); locu.push_back(nu);
      BSplCLib::LocateParameter(deg, F, u, periodic, deg + 1, (int)fk.size() - deg, ki, nu); loc.push_back(ki); locu.push_back(nu);
      ki = 0; BSplCLib::LocateParameter(deg, K, &M, u, periodic, ki, nu); loc.push_back(ki); locu.push_back(nu);
      ki = 0; BSplCLib::LocateParameter(deg, F, nullptr, u, periodic, ki, nu); loc.push_back(ki); locu.push_back(nu);
      BSplCLib::Hunt(F, u, ki); loc.push_back(ki);
    }
    // BuildKnots at each valid knot index (mults) and flat span.
    std::vector<double> bk;
    int lo = periodic ? 1 : f, hi = periodic ? nk - 1 : l - 1;
    for (int i = lo; i <= hi; ++i) {
      double lk[64];
      BSplCLib::BuildKnots(deg, i, periodic, K, &M, lk[0]);
      for (int j = 0; j < 2 * deg; ++j) bk.push_back(lk[j]);
    }
    // PrepareInsertKnots with random sorted knots (and some existing ones)
    std::vector<double> ak;
    std::vector<int> am;
    int nadd = irand(r, 1, 5);
    for (int i = 0; i < nadd; ++i) {
      ak.push_back(chance(r, 0.3) ? c.knots[irand(r, f - 1, l - 1)] : r.uniform(c.knots[f - 1], c.knots[l - 1]));
      am.push_back(irand(r, 0, deg + 1));
    }
    std::sort(ak.begin(), ak.end());
    std::vector<int> pik;
    for (int add = 0; add < 2; ++add) {
      for (int flat = 0; flat < 2; ++flat) {
        NCollection_Array1<double> AK = A(ak);
        NCollection_Array1<int> AM = AI(am);
        int a = -1, b = -1;
        bool ok = BSplCLib::PrepareInsertKnots(deg, periodic, K, M, AK, flat ? nullptr : &AM, a, b, 1e-9, add == 1);
        pik.push_back(ok); pik.push_back(a); pik.push_back(b);
      }
    }
    std::vector<int> ptr;
    {
      double t1 = r.uniform(c.knots[f - 1], c.knots[l - 1]), t2 = r.uniform(c.knots[f - 1], c.knots[l - 1]);
      if (t1 > t2) std::swap(t1, t2);
      int a, b;
      BSplCLib::PrepareTrimming(deg, periodic, K, M, t1, t2, a, b);
      ptr.push_back(a); ptr.push_back(b);
      pik.insert(pik.end(), ptr.begin(), ptr.end());
      ak.push_back(t1); ak.push_back(t2);
    }
    out.case_("{" + curveJson(c) + ",\"flat\":" + arr(fk) + ",\"ints\":" + arri(ints) + ",\"seq0\":" + arr(V(S0)) +
              ",\"kk\":" + arr(V(KK)) + ",\"mm\":" + arri(VI(MM)) + ",\"u1\":" + num(u1) + ",\"u2\":" + num(u2) +
              ",\"rk\":" + arr(V(RK)) + ",\"rv\":" + arr(V(RV)) + ",\"rm\":" + arri(VI(RM)) + ",\"L\":" + std::to_string(L) +
              ",\"rp\":" + arr(rp) + ",\"u\":" + arr(us) + ",\"loc\":" + arri(loc) + ",\"locu\":" + arr(locu) + ",\"bk\":" + arr(bk) +
              ",\"ak\":" + arr(ak) + ",\"am\":" + arri(am) + ",\"pik\":" + arri(pik) + "}");
  }
  out.end();
}
