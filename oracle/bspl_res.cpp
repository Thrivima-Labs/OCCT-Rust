// occt-bspl oracle: BSplCLib::Resolution (raw 1..5-D, gp_Pnt2d, gp_Pnt), BSplCLib::EvalBsplineBasis, the flat-knot
// BSplCLib::Eval (plain and rational, poles/weights results, and the gp_Pnt/gp_Pnt2d point overloads) without
// extrapolation, and BSplSLib::Resolution.
//
// Not covered: Eval's extrapolating branch. It evaluates a degree-Degree polynomial from only LocalRequest+1
// computed coefficients; the rest of its NCollection_LocalArray is uninitialised stack, so OCCT's result is not
// defined (see docs/occt-bspl.md).
#include "bspl_gen.hxx"
#include <BSplSLib.hxx>
#include <math_Matrix.hxx>
using namespace bspl;
using oracle::arr;
using oracle::num;

// Poles as the flat-knot Eval wants them: periodic curves get their first Degree poles repeated at the end.
static std::vector<double> evalPoles(const Curve &c, int dim) {
  int np = c.nbPoles();
  int n = c.periodic ? np + c.deg : np;
  std::vector<double> p;
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < dim; ++k) p.push_back(c.poles[3 * (i % np) + (k % 3)] + (k >= 3 ? 1.5 * k : 0.0));
  return p;
}
static std::vector<double> evalWeights(const Curve &c) {
  int np = c.nbPoles();
  int n = c.periodic ? np + c.deg : np;
  std::vector<double> w;
  for (int i = 0; i < n; ++i) w.push_back(c.weights[i % np]);
  return w;
}

int main() {
  oracle::Out out;
  out.begin("bspl_res");
  Rng r(0x2E5);
  for (int n = 0; n < 216; ++n) {
    int deg = (n % 9) + 1;
    if (n % 31 == 4) deg = irand(r, 10, 16);
    bool periodic = (n / 9) % 3 == 1;
    bool rational = (n / 27) % 2 == 1;
    Curve c = randomCurve(r, deg, periodic, true);
    std::vector<double> fk = flatKnots(c);
    NCollection_Array1<double> F = A(fk), W = A(c.weights);
    const NCollection_Array1<double> *w = rational ? &W : nullptr;
    int np = c.nbPoles();
    double tol = std::pow(10.0, r.uniform(-9, -1));

    // Resolution
    std::vector<double> res;
    for (int dim = 1; dim <= 5; ++dim) {
      std::vector<double> p;
      for (int i = 0; i < np; ++i)
        for (int k = 0; k < dim; ++k) p.push_back(c.poles[3 * i + (k % 3)] * (k >= 3 ? 0.7 : 1.0));
      double ut = -1;
      BSplCLib::Resolution(p[0], dim, np, w, F, deg, tol, ut);
      res.push_back(ut);
    }
    {
      double ut2 = -1, ut3 = -1;
      NCollection_Array1<gp_Pnt2d> P2a = P2(c);
      NCollection_Array1<gp_Pnt> P3a = P3(c);
      BSplCLib::Resolution(P2a, w, np, F, deg, tol, ut2);
      BSplCLib::Resolution(P3a, w, np, F, deg, tol, ut3);
      res.push_back(ut2);
      res.push_back(ut3);
    }

    // EvalBsplineBasis and Eval
    std::vector<double> all = params(r, c, 3), us;
    for (size_t i = 0; i < all.size(); ++i) // a sample: the random ones, the two outside, and every third other
      if (i < 3 || i + 2 >= all.size() || i % 3 == 0) us.push_back(all[i]);
    std::vector<double> basis, ev, evr, evw, pts;
    std::vector<int> firsts;
    int order = deg + 1;
    double k2 = fk[1], kup1 = fk[fk.size() - 2];
    for (double u : us) {
      for (int req : {0, 1, 2, deg + 1}) {
        if (req > deg + 1 || (req == 1 && n % 2) || (req == 2 && n % 2 == 0)) continue;
        int lr = req >= order ? order - 1 : req;
        math_Matrix B(1, lr + 1, 1, order, 0.0);
        int first = -7;
        int code = BSplCLib::EvalBsplineBasis(req, order, F, u, first, B, periodic && (req % 2 == 1));
        firsts.push_back(code);
        firsts.push_back(first);
        for (int i = 1; i <= lr + 1; ++i)
          for (int j = 1; j <= order; ++j) basis.push_back(B(i, j));
      }
      bool inside = u >= k2 && u <= kup1;
      for (int dim = 1; dim <= 4; ++dim) {
        std::vector<double> p = evalPoles(c, dim), pw = evalWeights(c);
        for (int req : {0, 1, deg + 1}) {
          if (req == 1 && deg <= 1) continue;
          if (dim != 3 && req > 1) continue;
          int em[2] = {deg, deg};
          if (inside) { em[0] = irand(r, 0, deg); em[1] = irand(r, 0, deg); }
          int lr = req >= order ? deg : req;
          std::vector<double> out1((lr + 1) * dim, 0.0);
          BSplCLib::Eval(u, periodic, req, em[0], deg, F, dim, p[0], out1[0]);
          firsts.push_back(em[0]); firsts.push_back(em[1]);
          ev.insert(ev.end(), out1.begin(), out1.end());
          std::vector<double> pr((lr + 1) * dim, 0.0), wr((lr + 1) * dim, 0.0);
          BSplCLib::Eval(u, periodic, req, em[0], deg, F, dim, p[0], pw[0], pr[0], wr[0]);
          evr.insert(evr.end(), pr.begin(), pr.end());
          evw.insert(evw.end(), wr.begin(), wr.begin() + (lr + 1));
        }
      }
      {
        int em[2] = {deg, deg};
        NCollection_Array1<double> PW = A(evalWeights(c));
        std::vector<double> p3 = evalPoles(c, 3), p2 = evalPoles(c, 2);
        NCollection_Array1<gp_Pnt> PP(1, (int)p3.size() / 3);
        for (int i = 0; i < PP.Length(); ++i) PP(i + 1) = gp_Pnt(p3[3 * i], p3[3 * i + 1], p3[3 * i + 2]);
        NCollection_Array1<gp_Pnt2d> PQ(1, (int)p2.size() / 2);
        for (int i = 0; i < PQ.Length(); ++i) PQ(i + 1) = gp_Pnt2d(p2[2 * i], p2[2 * i + 1]);
        for (int hom = 0; hom < 2; ++hom) {
          gp_Pnt a;
          gp_Pnt2d b;
          double wa = 0, wb = 0;
          BSplCLib::Eval(u, periodic, hom == 1, em[0], deg, F, PP, PW, a, wa);
          BSplCLib::Eval(u, periodic, hom == 1, em[0], deg, F, PQ, PW, b, wb);
          pts.insert(pts.end(), {a.X(), a.Y(), a.Z(), wa, b.X(), b.Y(), wb});
        }
      }
    }
    std::string cj = curveJson(c);
    out.case_("{\"kind\":\"curve\"," + cj + ",\"rational\":" + boolean(rational) + ",\"flat\":" + arr(fk) +
              ",\"tol\":" + num(tol) + ",\"res\":" + arr(res) + ",\"u\":" + arr(us) + ",\"ints\":" + arri(firsts) +
              ",\"basis\":" + arr(basis) + ",\"ev\":" + arr(ev) + ",\"evr\":" + arr(evr) + ",\"evw\":" + arr(evw) +
              ",\"pts\":" + arr(pts) + "}");
  }

  // BSplSLib::Resolution
  for (int n = 0; n < 200; ++n) {
    int ud = (n % 6) + 1, vd = ((n / 6) % 6) + 1;
    if (n % 37 == 5) ud = irand(r, 7, 12);
    bool up = (n / 36) % 3 == 1, vp = n % 7 == 3;
    int ratmode = n % 4; // 0 none, 1 both, 2 U only, 3 V only
    Curve cu = randomCurve(r, ud, up, false), cv = randomCurve(r, vd, vp, false);
    int nu = cu.nbPoles(), nv = cv.nbPoles();
    std::vector<double> poles(3 * nu * nv), weights(nu * nv, 1.0);
    for (auto &x : poles) x = r.uniform(-10, 10);
    if (ratmode) for (auto &x : weights) x = r.uniform(0.3, 3);
    if (n % 23 == 0) for (auto &x : poles) x = 1.0; // degenerate: zero derivative bound
    NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
    NCollection_Array2<double> Wt(1, nu, 1, nv);
    for (int i = 0; i < nu; ++i)
      for (int j = 0; j < nv; ++j) {
        int k = 3 * (i * nv + j);
        P(i + 1, j + 1) = gp_Pnt(poles[k], poles[k + 1], poles[k + 2]);
        Wt(i + 1, j + 1) = weights[i * nv + j];
      }
    bool ur = ratmode == 1 || ratmode == 2, vr = ratmode == 1 || ratmode == 3;
    double tol = std::pow(10.0, r.uniform(-9, -1));
    double ut = -1, vt = -1;
    NCollection_Array1<double> UK = A(cu.knots), VK = A(cv.knots);
    NCollection_Array1<int> UM = AI(cu.mults), VM = AI(cv.mults);
    BSplSLib::Resolution(P, ratmode ? &Wt : nullptr, UK, VK, UM, VM, ud, vd, ur, vr, up, vp, tol, ut, vt);
    out.case_("{\"kind\":\"surface\",\"udeg\":" + std::to_string(ud) + ",\"vdeg\":" + std::to_string(vd) +
              ",\"uper\":" + boolean(up) + ",\"vper\":" + boolean(vp) + ",\"urat\":" + boolean(ur) + ",\"vrat\":" +
              boolean(vr) + ",\"uknots\":" + arr(cu.knots) + ",\"vknots\":" + arr(cv.knots) + ",\"umults\":" +
              arri(cu.mults) + ",\"vmults\":" + arri(cv.mults) + ",\"nv\":" + std::to_string(nv) + ",\"poles\":" +
              arr(poles) + ",\"weights\":" + arr(weights) + ",\"tol\":" + num(tol) + ",\"res\":" + arr({ut, vt}) + "}");
  }
  out.end();
}
