// occt-bspl oracle: BSplCLib_Cache (span Taylor caches used by the adaptors) and the older
// BSplCLib::BuildCache / CacheD0..CacheD3 API, 2D and 3D, rational and not, periodic and not.
#include "bspl_gen.hxx"
#include <BSplCLib_Cache.hxx>
using namespace bspl;
using oracle::arr;

static void push3(std::vector<double> &o, const gp_XYZ &p) { o.push_back(p.X()); o.push_back(p.Y()); o.push_back(p.Z()); }
static void push2(std::vector<double> &o, const gp_XY &p) { o.push_back(p.X()); o.push_back(p.Y()); }

int main() {
  oracle::Out out;
  out.begin("bspl_cache");
  Rng r(0xCAC4E);
  for (int n = 0; n < 180; ++n) {
    int deg = (n % 9) + 1;
    bool periodic = (n / 9) % 3 == 1;
    bool rational = (n / 27) % 2 == 1;
    Curve c = randomCurve(r, deg, periodic, rational);
    NCollection_Array1<double> W = rational ? A(c.weights) : NCollection_Array1<double>(1, 1);
    const NCollection_Array1<double> *w = rational ? &W : nullptr;
    NCollection_Array1<gp_Pnt> p3 = P3(c);
    NCollection_Array1<gp_Pnt2d> p2 = P2(c);
    std::vector<double> fk = flatKnots(c);
    NCollection_Array1<double> F = A(fk);
    std::vector<double> us = params(r, c, 8);
    BSplCLib_Cache *c3 = new BSplCLib_Cache(deg, periodic, F, p3, w);
    BSplCLib_Cache *c2 = new BSplCLib_Cache(deg, periodic, F, p2, w);
    std::vector<double> r3, r2, spans;
    for (double u : us) {
      if (!c3->IsCacheValid(u)) c3->BuildCache(u, F, p3, w);
      if (!c2->IsCacheValid(u)) c2->BuildCache(u, F, p2, w);
      gp_Pnt P; gp_Vec V1, V2, V3;
      c3->D0(u, P); push3(r3, P.XYZ());
      c3->D1(u, P, V1); push3(r3, P.XYZ()); push3(r3, V1.XYZ());
      c3->D2(u, P, V1, V2); push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ());
      c3->D3(u, P, V1, V2, V3); push3(r3, P.XYZ()); push3(r3, V1.XYZ()); push3(r3, V2.XYZ()); push3(r3, V3.XYZ());
      gp_Pnt2d Q; gp_Vec2d W1, W2, W3;
      c2->D0(u, Q); push2(r2, Q.XY());
      c2->D1(u, Q, W1); push2(r2, Q.XY()); push2(r2, W1.XY());
      c2->D2(u, Q, W1, W2); push2(r2, Q.XY()); push2(r2, W1.XY()); push2(r2, W2.XY());
      c2->D3(u, Q, W1, W2, W3); push2(r2, Q.XY()); push2(r2, W1.XY()); push2(r2, W2.XY()); push2(r2, W3.XY());
    }
    delete c3;
    delete c2;
    // Old API: cache of the span starting at flat knot index s (non-empty span), evaluated at a few params.
    std::vector<double> old;
    int s = deg + 1;
    while (fk[s] == fk[s - 1]) ++s;
    double start = fk[s - 1], len = fk[s] - fk[s - 1];
    NCollection_Array1<gp_Pnt> cp(1, deg + 1);
    NCollection_Array1<double> cw(1, deg + 1);
    BSplCLib::BuildCache(start, len, periodic, deg, F, p3, w, cp, rational ? &cw : nullptr);
    for (int i = 1; i <= deg + 1; ++i) push3(old, cp(i).XYZ());
    if (rational) for (int i = 1; i <= deg + 1; ++i) old.push_back(cw(i));
    std::vector<double> ou;
    for (int i = 0; i < 4; ++i) ou.push_back(start + len * r.uniform(0, 1));
    for (double u : ou) {
      gp_Pnt P; gp_Vec V1, V2, V3;
      const NCollection_Array1<double> *pw = rational ? &cw : nullptr;
      BSplCLib::CacheD0(u, deg, start, len, cp, pw, P); push3(old, P.XYZ());
      BSplCLib::CacheD1(u, deg, start, len, cp, pw, P, V1); push3(old, P.XYZ()); push3(old, V1.XYZ());
      BSplCLib::CacheD2(u, deg, start, len, cp, pw, P, V1, V2); push3(old, P.XYZ()); push3(old, V1.XYZ()); push3(old, V2.XYZ());
      BSplCLib::CacheD3(u, deg, start, len, cp, pw, P, V1, V2, V3);
      push3(old, P.XYZ()); push3(old, V1.XYZ()); push3(old, V2.XYZ()); push3(old, V3.XYZ());
    }
    out.case_("{" + curveJson(c) + ",\"flat\":" + arr(fk) + ",\"u\":" + arr(us) + ",\"r3\":" + arr(r3) + ",\"r2\":" + arr(r2) +
              ",\"span\":" + std::to_string(s) + ",\"ou\":" + arr(ou) + ",\"old\":" + arr(old) + "}");
  }
  out.end();
}
