// occt-bspl oracle: BSplSLib surfaces. D0..D3, DN, HomogeneousD0/D1 (knots+mults and flat knots), IsRational,
// the old BuildCache + CacheD0..D2, BSplSLib_Cache D0/D1/D2, and InsertKnots/RemoveKnot/IncreaseDegree/Unperiodize
// in U and V.
#include "bspl_gen.hxx"
#include <BSplSLib.hxx>
#include <BSplSLib_Cache.hxx>
using namespace bspl;
using oracle::arr;
using oracle::num;

static void push(std::vector<double> &o, const gp_XYZ &p) { o.push_back(p.X()); o.push_back(p.Y()); o.push_back(p.Z()); }

struct Surf {
  Curve u, v; // knots/mults/degree/periodic per direction
  int nu = 0, nv = 0;
  bool rational = false;
  std::vector<double> poles, weights; // row-major nu x nv
  NCollection_Array2<gp_Pnt> P() const {
    NCollection_Array2<gp_Pnt> a(1, nu, 1, nv);
    for (int i = 0; i < nu; ++i)
      for (int j = 0; j < nv; ++j) {
        int k = 3 * (i * nv + j);
        a(i + 1, j + 1) = gp_Pnt(poles[k], poles[k + 1], poles[k + 2]);
      }
    return a;
  }
  NCollection_Array2<double> W() const {
    NCollection_Array2<double> a(1, nu, 1, nv);
    for (int i = 0; i < nu; ++i)
      for (int j = 0; j < nv; ++j) a(i + 1, j + 1) = rational ? weights[i * nv + j] : 1.0;
    return a;
  }
};

static std::vector<double> pts(const NCollection_Array2<gp_Pnt> &p) {
  std::vector<double> v;
  for (int i = p.LowerRow(); i <= p.UpperRow(); ++i)
    for (int j = p.LowerCol(); j <= p.UpperCol(); ++j) push(v, p(i, j).XYZ());
  return v;
}
static std::vector<double> ws(const NCollection_Array2<double> &p) {
  std::vector<double> v;
  for (int i = p.LowerRow(); i <= p.UpperRow(); ++i)
    for (int j = p.LowerCol(); j <= p.UpperCol(); ++j) v.push_back(p(i, j));
  return v;
}

int main() {
  oracle::Out out;
  out.begin("bspl_surf");
  Rng r(0x5BF5);
  for (int n = 0; n < 150; ++n) {
    Surf s;
    int ud = (n % 6) + 1, vd = ((n / 6) % 6) + 1;
    if (n % 37 == 5) ud = irand(r, 7, 12);
    if (n % 41 == 7) vd = irand(r, 7, 12);
    bool up = (n / 36) % 3 == 1, vp = (n / 108) % 2 == 1 || n % 7 == 3;
    s.rational = (n / 2) % 2 == 1;
    s.u = randomCurve(r, ud, up, false);
    s.v = randomCurve(r, vd, vp, false);
    s.nu = s.u.nbPoles();
    s.nv = s.v.nbPoles();
    s.poles.resize(3 * s.nu * s.nv);
    for (auto &x : s.poles) x = r.uniform(-10, 10);
    if (s.rational) {
      s.weights.resize(s.nu * s.nv);
      double w0 = r.uniform(0.3, 3);
      bool allSame = chance(r, 0.15);
      for (auto &w : s.weights) w = (allSame || chance(r, 0.2)) ? w0 : r.uniform(0.3, 3);
    }
    NCollection_Array2<gp_Pnt> P = s.P();
    NCollection_Array2<double> W = s.W();
    const NCollection_Array2<double> *w = s.rational ? &W : nullptr;
    NCollection_Array1<double> UK = A(s.u.knots), VK = A(s.v.knots);
    NCollection_Array1<int> UM = AI(s.u.mults), VM = AI(s.v.mults);
    std::vector<double> ufk = flatKnots(s.u), vfk = flatKnots(s.v);
    NCollection_Array1<double> UF = A(ufk), VF = A(vfk);
    bool R = s.rational;

    std::vector<double> us = params(r, s.u, 3), vs = params(r, s.v, 3);
    std::vector<double> uv;
    int npar = 12;
    for (int i = 0; i < npar; ++i) {
      uv.push_back(chance(r, 0.6) ? us[irand(r, 0, (int)us.size() - 1)] : r.uniform(us.front(), us.front() + 1));
      uv.push_back(chance(r, 0.6) ? vs[irand(r, 0, (int)vs.size() - 1)] : r.uniform(vs.front(), vs.front() + 1));
    }
    std::vector<double> ev, fl, hom, dn;
    std::vector<int> dnn;
    for (int i = 0; i < npar; ++i) {
      double u = uv[2 * i], v = uv[2 * i + 1];
      gp_Pnt p;
      gp_Vec a[9];
      BSplSLib::D0(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, p);
      push(ev, p.XYZ());
      BSplSLib::D1(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, p, a[0], a[1]);
      push(ev, p.XYZ()); push(ev, a[0].XYZ()); push(ev, a[1].XYZ());
      BSplSLib::D2(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, p, a[0], a[1], a[2], a[3], a[4]);
      push(ev, p.XYZ());
      for (int k = 0; k < 5; ++k) push(ev, a[k].XYZ());
      BSplSLib::D3(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, p, a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8]);
      push(ev, p.XYZ());
      for (int k = 0; k < 9; ++k) push(ev, a[k].XYZ());
      // flat knots, no mults
      BSplSLib::D0(u, v, 0, 0, P, w, UF, VF, nullptr, nullptr, ud, vd, R, R, up, vp, p);
      push(fl, p.XYZ());
      BSplSLib::D2(u, v, 0, 0, P, w, UF, VF, nullptr, nullptr, ud, vd, R, R, up, vp, p, a[0], a[1], a[2], a[3], a[4]);
      push(fl, p.XYZ());
      for (int k = 0; k < 5; ++k) push(fl, a[k].XYZ());
      double W0, D, Du, Dv;
      BSplSLib::HomogeneousD0(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, W0, p);
      push(hom, p.XYZ()); hom.push_back(W0);
      BSplSLib::HomogeneousD1(u, v, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, p, a[0], a[1], D, Du, Dv);
      push(hom, p.XYZ()); push(hom, a[0].XYZ()); push(hom, a[1].XYZ());
      hom.push_back(D); hom.push_back(Du); hom.push_back(Dv);
      if (i < 4) {
        for (int k = 0; k < 3; ++k) {
          int nu = irand(r, 0, std::min(ud + 1, 4)), nv = irand(r, 0, std::min(vd + 1, 4));
          if (nu + nv == 0) nu = 1;
          gp_Vec V;
          BSplSLib::DN(u, v, nu, nv, 0, 0, P, w, UK, VK, &UM, &VM, ud, vd, R, R, up, vp, V);
          push(dn, V.XYZ());
          dnn.push_back(nu); dnn.push_back(nv);
        }
      }
    }
    std::string js = "{\"udeg\":" + std::to_string(ud) + ",\"vdeg\":" + std::to_string(vd) + ",\"uper\":" + boolean(up) +
                     ",\"vper\":" + boolean(vp) + ",\"uknots\":" + arr(s.u.knots) + ",\"umults\":" + arri(s.u.mults) +
                     ",\"vknots\":" + arr(s.v.knots) + ",\"vmults\":" + arri(s.v.mults) + ",\"nv\":" + std::to_string(s.nv) +
                     ",\"poles\":" + arr(s.poles) + ",\"uflat\":" + arr(ufk) + ",\"vflat\":" + arr(vfk);
    if (R) {
      js += ",\"weights\":" + arr(s.weights);
      std::vector<int> isr;
      for (int t = 0; t < 4; ++t) {
        int i1 = irand(r, 1, s.nu), i2 = irand(r, i1, s.nu + 1), j1 = irand(r, 1, s.nv), j2 = irand(r, j1, s.nv + 1);
        // Epsilon(Weights(I1, I2)): I2 is read as a column, so keep it a valid column index.
        if (i2 > s.nv) i2 = s.nv;
        if (i2 < i1) { isr.insert(isr.end(), {0, 0, 0, 0, 0}); continue; }
        isr.insert(isr.end(), {i1, i2, j1, j2, BSplSLib::IsRational(W, i1, i2, j1, j2) ? 1 : 0});
      }
      js += ",\"isr\":" + arri(isr);
    }
    js += ",\"uv\":" + arr(uv) + ",\"ev\":" + arr(ev) + ",\"fl\":" + arr(fl) + ",\"hom\":" + arr(hom) + ",\"dn\":" + arr(dn) + ",\"dnn\":" + arri(dnn);

    // Old cache API on one non-empty patch.
    {
      int su = ud + 1, sv = vd + 1;
      while (ufk[su] == ufk[su - 1]) ++su;
      while (vfk[sv] == vfk[sv - 1]) ++sv;
      double u0 = ufk[su - 1], ul = ufk[su] - u0, v0 = vfk[sv - 1], vl = vfk[sv] - v0;
      int mn = std::min(ud, vd), mx = std::max(ud, vd);
      NCollection_Array2<gp_Pnt> CP(1, mx + 1, 1, mn + 1);
      NCollection_Array2<double> CW(1, mx + 1, 1, mn + 1);
      BSplSLib::BuildCache(u0, v0, ul, vl, up, vp, ud, vd, su, sv, UF, VF, P, w, CP, R ? &CW : nullptr);
      std::vector<double> oc = pts(CP);
      if (R) { auto x = ws(CW); oc.insert(oc.end(), x.begin(), x.end()); }
      std::vector<double> ouv;
      for (int k = 0; k < 3; ++k) {
        double u = u0 + ul * r.uniform(0, 1), v = v0 + vl * r.uniform(0, 1);
        ouv.push_back(u); ouv.push_back(v);
        gp_Pnt p;
        gp_Vec a[5];
        BSplSLib::CacheD0(u, v, ud, vd, u0, v0, ul, vl, CP, R ? &CW : nullptr, p);
        push(oc, p.XYZ());
        BSplSLib::CacheD1(u, v, ud, vd, u0, v0, ul, vl, CP, R ? &CW : nullptr, p, a[0], a[1]);
        push(oc, p.XYZ()); push(oc, a[0].XYZ()); push(oc, a[1].XYZ());
        BSplSLib::CacheD2(u, v, ud, vd, u0, v0, ul, vl, CP, R ? &CW : nullptr, p, a[0], a[1], a[2], a[3], a[4]);
        push(oc, p.XYZ());
        for (int q = 0; q < 5; ++q) push(oc, a[q].XYZ());
      }
      js += ",\"ospan\":" + arri({su, sv}) + ",\"ouv\":" + arr(ouv) + ",\"old\":" + arr(oc);
    }
    // BSplSLib_Cache
    {
      occ::handle<BSplSLib_Cache> C = new BSplSLib_Cache(ud, up, UF, vd, vp, VF, w);
      std::vector<double> sc;
      for (int i = 0; i < npar; ++i) {
        double u = uv[2 * i], v = uv[2 * i + 1];
        if (!C->IsCacheValid(u, v)) C->BuildCache(u, v, UF, VF, P, w);
        gp_Pnt p;
        gp_Vec a[5];
        C->D0(u, v, p);
        push(sc, p.XYZ());
        C->D1(u, v, p, a[0], a[1]);
        push(sc, p.XYZ()); push(sc, a[0].XYZ()); push(sc, a[1].XYZ());
        C->D2(u, v, p, a[0], a[1], a[2], a[3], a[4]);
        push(sc, p.XYZ());
        for (int q = 0; q < 5; ++q) push(sc, a[q].XYZ());
      }
      js += ",\"sc\":" + arr(sc);
    }
    // Modification in U or V
    {
      bool udir = n % 2 == 0;
      const Curve &c = udir ? s.u : s.v;
      int deg = c.deg;
      bool per = c.periodic;
      NCollection_Array1<double> K = A(c.knots);
      NCollection_Array1<int> M = AI(c.mults);
      int nk = (int)c.knots.size();
      int f = per ? 1 : BSplCLib::FirstUKnotIndex(deg, M), l = per ? nk : BSplCLib::LastUKnotIndex(deg, M);
      int other = udir ? s.nv : s.nu;
      js += ",\"udir\":" + boolean(udir);
      // insert one distinct knot inside a span plus an existing interior knot when there is one
      std::vector<double> ak = {c.knots[f - 1] + (c.knots[f] - c.knots[f - 1]) * r.uniform(0.2, 0.8)};
      std::vector<int> am = {irand(r, 1, deg)};
      NCollection_Array1<double> AK = A(ak);
      NCollection_Array1<int> AM = AI(am);
      int nbp, nbk;
      BSplCLib::PrepareInsertKnots(deg, per, K, M, AK, &AM, nbp, nbk, 0.0, true);
      {
        int rows = udir ? nbp : s.nu, cols = udir ? s.nv : nbp;
        NCollection_Array2<gp_Pnt> NP(1, rows, 1, cols);
        NCollection_Array2<double> NW(1, rows, 1, cols);
        NCollection_Array1<double> NK(1, nbk);
        NCollection_Array1<int> NM(1, nbk);
        BSplSLib::InsertKnots(udir, deg, per, P, w, K, M, AK, &AM, NP, R ? &NW : nullptr, NK, NM, 0.0, true);
        js += ",\"ak\":" + arr(ak) + ",\"am\":" + arri(am) + ",\"ins_p\":" + arr(pts(NP)) + ",\"ins_k\":" + arr(V(NK)) + ",\"ins_m\":" + arri(VI(NM));
        if (R) js += ",\"ins_w\":" + arr(ws(NW));
      }
      {
        int nd = deg + irand(r, 1, 2);
        bool clamped = per || (c.mults.front() == deg + 1 && c.mults.back() == deg + 1);
        if (clamped) {
          int np = (udir ? s.nu : s.nv) + (nd - deg) * (l - f);
          int nnk = BSplCLib::IncreaseDegreeCountKnots(deg, nd, per, M);
          int rows = udir ? np : s.nu, cols = udir ? s.nv : np;
          NCollection_Array2<gp_Pnt> NP(1, rows, 1, cols);
          NCollection_Array2<double> NW(1, rows, 1, cols);
          NCollection_Array1<double> NK(1, nnk);
          NCollection_Array1<int> NM(1, nnk);
          BSplSLib::IncreaseDegree(udir, deg, nd, per, P, w, K, M, NP, R ? &NW : nullptr, NK, NM);
          js += ",\"id_d\":" + std::to_string(nd) + ",\"id_p\":" + arr(pts(NP)) + ",\"id_k\":" + arr(V(NK)) + ",\"id_m\":" + arri(VI(NM));
          if (R) js += ",\"id_w\":" + arr(ws(NW));
        }
      }
      {
        int first = per ? 1 : BSplCLib::FirstUKnotIndex(deg, M) + 1;
        int last = per ? nk : BSplCLib::LastUKnotIndex(deg, M) - 1;
        if (first <= last) {
          int idx = irand(r, first, last);
          int the = (per && idx == first) ? last : idx;
          int mult = irand(r, 0, c.mults[the - 1] - 1);
          int np = (udir ? s.nu : s.nv) - (c.mults[the - 1] - mult);
          int nnk = mult > 0 ? nk : nk - 1;
          int rows = udir ? np : s.nu, cols = udir ? s.nv : np;
          NCollection_Array2<gp_Pnt> NP(1, rows, 1, cols);
          NCollection_Array2<double> NW(1, rows, 1, cols);
          NCollection_Array1<double> NK(1, nnk);
          NCollection_Array1<int> NM(1, nnk);
          bool ok = BSplSLib::RemoveKnot(udir, idx, mult, deg, per, P, w, K, M, NP, R ? &NW : nullptr, NK, NM, 1e300);
          js += ",\"rk_i\":" + std::to_string(idx) + ",\"rk_m\":" + std::to_string(mult) + ",\"rk_ok\":" + boolean(ok);
          if (ok) {
            js += ",\"rk_p\":" + arr(pts(NP)) + ",\"rk_k\":" + arr(V(NK)) + ",\"rk_mu\":" + arri(VI(NM));
            if (R) js += ",\"rk_w\":" + arr(ws(NW));
          }
        }
      }
      if (per) {
        int a, b;
        BSplCLib::PrepareUnperiodize(deg, M, a, b);
        int rows = udir ? b : s.nu, cols = udir ? s.nv : b;
        NCollection_Array2<gp_Pnt> NP(1, rows, 1, cols);
        NCollection_Array2<double> NW(1, rows, 1, cols);
        NCollection_Array1<double> NK(1, a);
        NCollection_Array1<int> NM(1, a);
        BSplSLib::Unperiodize(udir, deg, M, K, P, w, NM, NK, NP, R ? &NW : nullptr);
        js += ",\"up_p\":" + arr(pts(NP)) + ",\"up_k\":" + arr(V(NK)) + ",\"up_m\":" + arri(VI(NM));
        if (R) js += ",\"up_w\":" + arr(ws(NW));
      }
      (void)other;
    }
    out.case_(js + "}");
  }
  out.end();
}
