// BndLib_Add3dCurve::Add / AddOptimal (OCCT 8: GeomBndLib_Curve) on GeomAdaptor_Curve over every Geom curve kind
// (curve encoding and generators of extrema_common.hxx: lines, conics, Bezier, B-splines, trimmed, offset), full
// range and sub-ranges (inside, outside, reversed, tiny), onto void or filled boxes, with tolerances.
// AddOptimal is recorded for the analytic curves only (the free-form path, MathOpt PSO + Brent, is not ported).
#include "bnd_common.hxx"
#include "extrema_common.hxx"
#include <BndLib_Add3dCurve.hxx>

using namespace bndo;

int main() {
  gpo::Writer w("bnd_curve");
  Rng r(0xb0c3);
  auto res3 = [](const Bnd_Box &b) { V v; raw(v, b); return v; };
  for (int i = 0; i < 3000; ++i) {
    int fam = i % 10;
    V e;
    occ::handle<Geom_Curve> c;
    GeomAdaptor_Curve ga;
    try { ext::genCurve(r, e, fam); c = ext::decode(e); ga.Load(c); } catch (const Standard_Failure &) { continue; }
    double f = ga.FirstParameter(), l = ga.LastParameter();
    double ff = Precision::IsInfinite(f) ? -30 : f, ll = Precision::IsInfinite(l) ? 30 : l;
    int mode = (int)(r.next() % 3);  // 0 full range, 1 sub-range, 2 any range
    double u1 = f, u2 = l;
    if (mode == 1) {
      u1 = r.uniform(ff, ll); u2 = r.uniform(ff, ll);
      if (u2 < u1) std::swap(u1, u2);
      if (r.next() % 8 == 0) u2 = u1 + (ll - ff) * 1e-9;
    } else if (mode == 2) {
      double d = ll - ff;
      u1 = r.uniform(ff - d, ll + d); u2 = u1 + r.uniform(-0.1, 1.5) * d;
      if (r.next() % 6 == 0) { u1 = -2e100; }
      if (r.next() % 6 == 0) { u2 = 2e100; }
    }
    V a;
    Box3 B = r.next() % 3 ? Box3() : box3(r);
    V rec = B.recipe();
    a.insert(a.end(), rec.begin(), rec.end());
    double t = tol(r);
    a.push_back(mode); a.push_back(u1); a.push_back(u2); a.push_back(t);
    a.insert(a.end(), e.begin(), e.end());
    Box3 B2 = B;
    w("add", a, [&] {
      if (mode == 0) BndLib_Add3dCurve::Add(ga, t, B.b); else BndLib_Add3dCurve::Add(ga, u1, u2, t, B.b);
      return res3(B.b);
    });
    GeomAbs_CurveType ty = ga.GetType();
    if (ty <= GeomAbs_Parabola)
      w("addopt", a, [&] {
        if (mode == 0) BndLib_Add3dCurve::AddOptimal(ga, t, B2.b); else BndLib_Add3dCurve::AddOptimal(ga, u1, u2, t, B2.b);
        return res3(B2.b);
      });
  }
}
