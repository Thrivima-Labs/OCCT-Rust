// occt-bspl oracle: BSplCLib curve modification (InsertKnots, InsertKnot, RaiseMultiplicity, RemoveKnot,
// IncreaseDegree for B-splines and Bezier, Unperiodize, Trimming), 3D, rational and not, periodic and not.
#include "bspl_gen.hxx"
using namespace bspl;
using oracle::arr;
using oracle::num;

static std::vector<double> pts(const NCollection_Array1<gp_Pnt> &p) {
  std::vector<double> v;
  for (int i = p.Lower(); i <= p.Upper(); ++i) { v.push_back(p(i).X()); v.push_back(p(i).Y()); v.push_back(p(i).Z()); }
  return v;
}

int main() {
  oracle::Out out;
  out.begin("bspl_modify");
  Rng r(0x30D1F7);
  for (int n = 0; n < 360; ++n) {
    int deg = (n % 9) + 1;
    bool periodic = (n / 9) % 3 == 1;
    bool rational = (n / 27) % 2 == 1;
    Curve c = randomCurve(r, deg, periodic, rational);
    NCollection_Array1<double> K = A(c.knots), W = rational ? A(c.weights) : NCollection_Array1<double>(1, 1);
    NCollection_Array1<int> M = AI(c.mults);
    const NCollection_Array1<double> *w = rational ? &W : nullptr;
    NCollection_Array1<gp_Pnt> P = P3(c);
    int nk = (int)c.knots.size(), np = c.nbPoles();
    int f = periodic ? 1 : BSplCLib::FirstUKnotIndex(deg, M), l = periodic ? nk : BSplCLib::LastUKnotIndex(deg, M);
    std::string s = "{" + curveJson(c);

    // InsertKnots: random sorted knots, some existing; add true/false; with mults and flat.
    {
      std::vector<double> ak;
      std::vector<int> am;
      int nadd = irand(r, 1, 5);
      for (int i = 0; i < nadd; ++i) {
        ak.push_back(chance(r, 0.3) ? c.knots[irand(r, f - 1, l - 1)] : r.uniform(c.knots[f - 1], c.knots[l - 1]));
        am.push_back(irand(r, 1, deg));
      }
      std::sort(ak.begin(), ak.end());
      // Repeated values in AddKnots with Add=false make PrepareInsertKnots count fewer poles than InsertKnots
      // writes (OCCT writes past NewPoles), so the added knots are kept distinct.
      ak.erase(std::unique(ak.begin(), ak.end()), ak.end());
      am.resize(ak.size());
      NCollection_Array1<double> AK = A(ak);
      NCollection_Array1<int> AM = AI(am);
      bool add = chance(r, 0.5), flat = chance(r, 0.3);
      int nbp = 0, nbk = 0;
      bool ok = BSplCLib::PrepareInsertKnots(deg, periodic, K, M, AK, flat ? nullptr : &AM, nbp, nbk, 0.0, add);
      s += ",\"ak\":" + arr(ak) + ",\"am\":" + arri(am) + ",\"add\":" + boolean(add) + ",\"flatadd\":" + boolean(flat) + ",\"ins_ok\":" + boolean(ok);
      if (ok) {
        NCollection_Array1<gp_Pnt> NP(1, nbp);
        NCollection_Array1<double> NW(1, nbp), NK(1, nbk);
        NCollection_Array1<int> NM(1, nbk);
        BSplCLib::InsertKnots(deg, periodic, P, w, K, M, AK, flat ? nullptr : &AM, NP, rational ? &NW : nullptr, NK, NM, 0.0, add);
        s += ",\"ins_p\":" + arr(pts(NP)) + ",\"ins_k\":" + arr(V(NK)) + ",\"ins_m\":" + arri(VI(NM));
        if (rational) s += ",\"ins_w\":" + arr(V(NW));
      }
    }
    // InsertKnot (one new knot inside a span) and RaiseMultiplicity of an interior knot.
    {
      int span = irand(r, f, l - 1);
      double u = c.knots[span - 1] + (c.knots[span] - c.knots[span - 1]) * r.uniform(0.1, 0.9);
      int um = irand(r, 1, deg);
      NCollection_Array1<gp_Pnt> NP(1, np + um);
      NCollection_Array1<double> NW(1, np + um);
      BSplCLib::InsertKnot(0, u, um, deg, periodic, P, w, K, M, NP, rational ? &NW : nullptr);
      s += ",\"ik_u\":" + num(u) + ",\"ik_m\":" + std::to_string(um) + ",\"ik_p\":" + arr(pts(NP));
      if (rational) s += ",\"ik_w\":" + arr(V(NW));
      int ki = -1, target = 0;
      for (int t = 0; t < 10; ++t) {
        // interior knots of the domain only (outside it OCCT's InsertKnots writes out of bounds)
        int lo = periodic ? 2 : f + 1, hi = periodic ? nk - 1 : l - 1;
        if (lo > hi) break;
        int i = irand(r, lo, hi);
        if (c.mults[i - 1] < deg) { ki = i; target = irand(r, c.mults[i - 1] + 1, deg); break; }
      }
      if (ki > 0 && nk > 2) {
        int add = target - c.mults[ki - 1];
        NCollection_Array1<gp_Pnt> RP(1, np + add);
        NCollection_Array1<double> RW(1, np + add);
        BSplCLib::RaiseMultiplicity(ki, target, deg, periodic, P, w, K, M, RP, rational ? &RW : nullptr);
        s += ",\"rm_i\":" + std::to_string(ki) + ",\"rm_m\":" + std::to_string(target) + ",\"rm_p\":" + arr(pts(RP));
        if (rational) s += ",\"rm_w\":" + arr(V(RW));
      }
    }
    // RemoveKnot: an interior knot to a lower multiplicity, huge and small tolerances.
    {
      int first = periodic ? 1 : BSplCLib::FirstUKnotIndex(deg, M) + 1;
      int last = periodic ? nk : BSplCLib::LastUKnotIndex(deg, M) - 1;
      if (first <= last) {
        int idx = irand(r, first, last);
        int the = (periodic && idx == first) ? last : idx;
        int mult = irand(r, 0, c.mults[the - 1] - 1);
        double tol = chance(r, 0.7) ? 1e300 : 1e-3;
        int nnp = np - (c.mults[the - 1] - mult);
        int nnk = mult > 0 ? nk : nk - 1;
        NCollection_Array1<gp_Pnt> NP(1, nnp);
        NCollection_Array1<double> NW(1, nnp), NK(1, nnk);
        NCollection_Array1<int> NM(1, nnk);
        bool ok = BSplCLib::RemoveKnot(idx, mult, deg, periodic, P, w, K, M, NP, rational ? &NW : nullptr, NK, NM, tol);
        s += ",\"rk_i\":" + std::to_string(idx) + ",\"rk_m\":" + std::to_string(mult) + ",\"rk_tol\":" + num(tol) + ",\"rk_ok\":" + boolean(ok);
        if (ok) {
          s += ",\"rk_p\":" + arr(pts(NP)) + ",\"rk_k\":" + arr(V(NK)) + ",\"rk_mu\":" + arri(VI(NM));
          if (rational) s += ",\"rk_w\":" + arr(V(NW));
        }
      }
    }
    // IncreaseDegree. On a non-periodic curve whose end multiplicities are below Degree+1 OCCT reads past its
    // working arrays (garbage multiplicities in the output), so only clamped or periodic curves are compared.
    if (periodic || (c.mults.front() == deg + 1 && c.mults.back() == deg + 1)) {
      int nd = deg + irand(r, 1, 3);
      int nnp = np + (nd - deg) * (l - f);
      int nnk = BSplCLib::IncreaseDegreeCountKnots(deg, nd, periodic, M);
      NCollection_Array1<gp_Pnt> NP(1, nnp);
      NCollection_Array1<double> NW(1, nnp), NK(1, nnk);
      NCollection_Array1<int> NM(1, nnk);
      BSplCLib::IncreaseDegree(deg, nd, periodic, P, w, K, M, NP, rational ? &NW : nullptr, NK, NM);
      s += ",\"id_d\":" + std::to_string(nd) + ",\"id_p\":" + arr(pts(NP)) + ",\"id_k\":" + arr(V(NK)) + ",\"id_m\":" + arri(VI(NM));
      if (rational) s += ",\"id_w\":" + arr(V(NW));
    }
    // Unperiodize (periodic) or Trimming (both)
    if (periodic) {
      int a, b;
      BSplCLib::PrepareUnperiodize(deg, M, a, b);
      NCollection_Array1<gp_Pnt> NP(1, b);
      NCollection_Array1<double> NW(1, b), NK(1, a);
      NCollection_Array1<int> NM(1, a);
      BSplCLib::Unperiodize(deg, M, K, P, w, NM, NK, NP, rational ? &NW : nullptr);
      s += ",\"up_p\":" + arr(pts(NP)) + ",\"up_k\":" + arr(V(NK)) + ",\"up_m\":" + arri(VI(NM));
      if (rational) s += ",\"up_w\":" + arr(V(NW));
    }
    {
      double a0 = c.knots[f - 1], b0 = c.knots[l - 1];
      double t1 = a0 + (b0 - a0) * r.uniform(0.0, 0.45), t2 = a0 + (b0 - a0) * r.uniform(0.55, 1.0);
      if (chance(r, 0.2)) t1 = c.knots[irand(r, f - 1, (f + l) / 2 - 1)];
      int a, b;
      BSplCLib::PrepareTrimming(deg, periodic, K, M, t1, t2, a, b);
      NCollection_Array1<gp_Pnt> NP(1, b);
      NCollection_Array1<double> NW(1, b), NK(1, a);
      NCollection_Array1<int> NM(1, a);
      bool ok = true;
      try {
        BSplCLib::Trimming(deg, periodic, K, M, P, w, t1, t2, NK, NM, NP, rational ? &NW : nullptr);
      } catch (...) { ok = false; }
      s += ",\"tr_u\":" + arr({t1, t2}) + ",\"tr_ok\":" + boolean(ok);
      if (ok) {
        s += ",\"tr_p\":" + arr(pts(NP)) + ",\"tr_k\":" + arr(V(NK)) + ",\"tr_m\":" + arri(VI(NM));
        if (rational) s += ",\"tr_w\":" + arr(V(NW));
      }
    }
    out.case_(s + "}");
  }
  // Bezier degree elevation.
  for (int n = 0; n < 40; ++n) {
    int deg = (n % 10) + 1, nd = deg + 1 + n % 4;
    bool rational = n % 2 == 1;
    NCollection_Array1<gp_Pnt> P(1, deg + 1);
    std::vector<double> poles, weights;
    NCollection_Array1<double> W(1, deg + 1);
    for (int i = 1; i <= deg + 1; ++i) {
      P(i) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
      poles.push_back(P(i).X()); poles.push_back(P(i).Y()); poles.push_back(P(i).Z());
      W(i) = r.uniform(0.3, 3); weights.push_back(W(i));
    }
    NCollection_Array1<gp_Pnt> NP(1, nd + 1);
    NCollection_Array1<double> NW(1, nd + 1);
    BSplCLib::IncreaseDegree(nd, P, rational ? &W : nullptr, NP, rational ? &NW : nullptr);
    std::string s = "{\"kind\":\"bezier\",\"poles\":" + arr(poles) + ",\"nd\":" + std::to_string(nd) + ",\"np\":" + arr(pts(NP));
    if (rational) s += ",\"weights\":" + arr(weights) + ",\"nw\":" + arr(V(NW));
    out.case_(s + "}");
  }
  out.end();
}
