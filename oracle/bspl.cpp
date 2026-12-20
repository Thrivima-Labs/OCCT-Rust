// occt-bspl oracle: B-spline and Bezier curve evaluation (BSplCLib::D0..D3, DN) in 1D, 2D and 3D, rational and
// not, periodic and not, with distinct knots + multiplicities and with flat knots.
#include "bspl_gen.hxx"
using namespace bspl;
using oracle::arr;

static void push3(std::vector<double> &o, const gp_XYZ &p) { o.push_back(p.X()); o.push_back(p.Y()); o.push_back(p.Z()); }
static void push2(std::vector<double> &o, const gp_XY &p) { o.push_back(p.X()); o.push_back(p.Y()); }

int main() {
  oracle::Out out;
  out.begin("bspl");
  Rng r(0xB5B1);
  for (int n = 0; n < 240; ++n) {
    int deg = (n % 9) + 1;
    bool periodic = (n / 9) % 3 == 1;
    bool rational = (n / 27) % 2 == 1;
    Curve c = randomCurve(r, deg, periodic, rational);
    NCollection_Array1<double> K = A(c.knots), W = rational ? A(c.weights) : NCollection_Array1<double>(1, 1);
    NCollection_Array1<int> M = AI(c.mults);
    NCollection_Array1<gp_Pnt> p3 = P3(c);
    NCollection_Array1<gp_Pnt2d> p2 = P2(c);
    NCollection_Array1<double> p1 = P1(c);
    const NCollection_Array1<double> *w = rational ? &W : nullptr;
    std::vector<double> fk = flatKnots(c);
    NCollection_Array1<double> F = A(fk);
    std::vector<double> us = params(r, c, 6);
    std::vector<double> r3, r2, r1, fl, dn;
    for (double u : us) {
      gp_Pnt P; gp_Vec V1, V2, V3;
      BSplCLib::D0(u, 0, deg, periodic, p3, w, K, &M, P); push3(r3, P.XYZ());
      BSplCLib::D1(u, 0, deg, periodic, p3, w, K, &M, P, V1); push3(r3, P.XYZ()); push3(r3, V1.XYZ());
      BSplCLib::D2(u, 0, deg, periodic, p3, w, K, &M, P, V1, V2); push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ());
      BSplCLib::D3(u, 0, deg, periodic, p3, w, K, &M, P, V1, V2, V3);
      push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ()); push3(r3, V3.XYZ());
      gp_Pnt2d Q; gp_Vec2d W1, W2, W3;
      BSplCLib::D0(u, 0, deg, periodic, p2, w, K, &M, Q); push2(r2, Q.XY());
      BSplCLib::D1(u, 0, deg, periodic, p2, w, K, &M, Q, W1); push2(r2, Q.XY()); push2(r2, W1.XY());
      BSplCLib::D2(u, 0, deg, periodic, p2, w, K, &M, Q, W1, W2); push2(r2, Q.XY()); push2(r2, W1.XY()); push2(r2, W2.XY());
      BSplCLib::D3(u, 0, deg, periodic, p2, w, K, &M, Q, W1, W2, W3);
      push2(r2, Q.XY()); push2(r2, W1.XY()); push2(r2, W2.XY()); push2(r2, W3.XY());
      double a, b, cc, d;
      BSplCLib::D0(u, 0, deg, periodic, p1, w, K, &M, a); r1.push_back(a);
      BSplCLib::D1(u, 0, deg, periodic, p1, w, K, &M, a, b); r1.push_back(a); r1.push_back(b);
      BSplCLib::D2(u, 0, deg, periodic, p1, w, K, &M, a, b, cc); r1.push_back(a); r1.push_back(b); r1.push_back(cc);
      BSplCLib::D3(u, 0, deg, periodic, p1, w, K, &M, a, b, cc, d);
      r1.push_back(a); r1.push_back(b); r1.push_back(cc); r1.push_back(d);
      // flat knots (no mults), as the caches use them
      BSplCLib::D0(u, 0, deg, periodic, p3, w, F, nullptr, P); push3(fl, P.XYZ());
      BSplCLib::D2(u, 0, deg, periodic, p3, w, F, nullptr, P, V1, V2); push3(fl, P.XYZ()); push3(fl, V1.XYZ()); push3(fl, V2.XYZ());
    }
    for (size_t i = 0; i < 3 && i < us.size(); ++i) {
      for (int N = 1; N <= deg + 2; ++N) {
        gp_Vec VN;
        BSplCLib::DN(us[i], N, 0, deg, periodic, p3, w, K, &M, VN); push3(dn, VN.XYZ());
        double vn;
        BSplCLib::DN(us[i], N, 0, deg, periodic, p1, w, K, &M, vn); dn.push_back(vn);
      }
    }
    out.case_("{\"kind\":\"curve\"," + curveJson(c) + ",\"flat\":" + arr(fk) + ",\"u\":" + arr(us) + ",\"r3\":" + arr(r3) +
              ",\"r2\":" + arr(r2) + ",\"r1\":" + arr(r1) + ",\"fl\":" + arr(fl) + ",\"dn\":" + arr(dn) + "}");
  }
  // Bezier curves (BSplCLib_BzSyntaxes): D0..D3 and PolesCoefficients.
  for (int n = 0; n < 60; ++n) {
    int deg = (n % 12) + 1;
    bool rational = n % 2 == 1;
    std::vector<double> poles(3 * (deg + 1)), weights;
    for (auto &p : poles) p = r.uniform(-10, 10);
    NCollection_Array1<gp_Pnt> p3(1, deg + 1);
    for (int i = 0; i <= deg; ++i) p3(i + 1) = gp_Pnt(poles[3 * i], poles[3 * i + 1], poles[3 * i + 2]);
    NCollection_Array1<double> W(1, deg + 1);
    if (rational) { for (int i = 0; i <= deg; ++i) { W(i + 1) = r.uniform(0.3, 3); weights.push_back(W(i + 1)); } }
    const NCollection_Array1<double> *w = rational ? &W : nullptr;
    std::vector<double> us = {0.0, 1.0, 0.5, -0.25, 1.5};
    for (int i = 0; i < 6; ++i) us.push_back(r.uniform(0, 1));
    std::vector<double> r3;
    for (double u : us) {
      gp_Pnt P; gp_Vec V1, V2, V3;
      BSplCLib::D0(u, p3, w, P); push3(r3, P.XYZ());
      BSplCLib::D1(u, p3, w, P, V1); push3(r3, P.XYZ()); push3(r3, V1.XYZ());
      BSplCLib::D2(u, p3, w, P, V1, V2); push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ());
      BSplCLib::D3(u, p3, w, P, V1, V2, V3); push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ()); push3(r3, V3.XYZ());
    }
    NCollection_Array1<gp_Pnt> cp(1, deg + 1);
    NCollection_Array1<double> cw(1, deg + 1);
    BSplCLib::PolesCoefficients(p3, w, cp, rational ? &cw : nullptr);
    std::vector<double> coefs;
    for (int i = 1; i <= deg + 1; ++i) push3(coefs, cp(i).XYZ());
    std::string s = "{\"kind\":\"bezier\",\"poles\":" + arr(poles) + ",\"u\":" + arr(us) + ",\"r3\":" + arr(r3) + ",\"coefs\":" + arr(coefs);
    if (rational) s += ",\"weights\":" + arr(weights) + ",\"cweights\":" + arr(V(cw));
    out.case_(s + "}");
  }
  out.end();
}
