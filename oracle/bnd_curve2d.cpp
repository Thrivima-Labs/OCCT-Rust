// BndLib_Add2dCurve::Add / AddOptimal (OCCT 8: GeomBndLib_Curve2d) on Geom2dAdaptor_Curve over every Geom2d curve
// kind (curve description of geom2d_common.hxx: elementary, Bezier, B-spline, trimmed, offset), full range and
// sub-ranges (inside, outside, reversed, infinite), onto void or filled boxes, with tolerances.
// AddOptimal (handle form, on the adaptor bounds in mode 0) is recorded for the analytic curves only (the free-form path, math_PSO + Brent, is not ported).
#include "geom2d_common.hxx"
#include "bnd_common.hxx"
#include <BndLib_Add2dCurve.hxx>
#include <Geom2dAdaptor_Curve.hxx>

using namespace bndo;

int main() {
  gpo::Writer w("bnd_curve2d");
  Rng r(0xb2c2);
  auto res2 = [](const Bnd_Box2d &b) { V v; raw(v, b); return v; };
  for (int i = 0; i < 4000; ++i) {
    V e;
    occ::handle<Geom2d_Curve> c = gpo::curve2d(r, e, gpo::ELEM | gpo::BEZ | gpo::BSPL | gpo::TRIM | gpo::OFFS);
    if (c.IsNull()) continue;
    Geom2dAdaptor_Curve ga;
    try { ga.Load(c); } catch (const Standard_Failure &) { continue; }
    double f = ga.FirstParameter(), l = ga.LastParameter();
    double ff = Precision::IsInfinite(f) ? -30 : f, ll = Precision::IsInfinite(l) ? 30 : l;
    int mode = (int)(r.next() % 3);
    double u1 = f, u2 = l;
    if (mode == 1) {
      u1 = r.uniform(ff, ll); u2 = r.uniform(ff, ll);
      if (u2 < u1) std::swap(u1, u2);
      if (r.next() % 8 == 0) u2 = u1 + (ll - ff) * 1e-9;
    } else if (mode == 2) {
      double d = ll - ff;
      u1 = r.uniform(ff - d, ll + d); u2 = u1 + r.uniform(-0.1, 1.5) * d;
      if (r.next() % 6 == 0) u1 = -2e100;
      if (r.next() % 6 == 0) u2 = 2e100;
    }
    V a;
    Box2 B = r.next() % 3 ? Box2() : box2(r);
    V rec = B.recipe();
    a.insert(a.end(), rec.begin(), rec.end());
    double t = tol(r);
    a.push_back(mode); a.push_back(u1); a.push_back(u2); a.push_back(t);
    a.insert(a.end(), e.begin(), e.end());
    Box2 B2 = B;
    w("add", a, [&] {
      if (mode == 0) BndLib_Add2dCurve::Add(ga, t, B.b); else BndLib_Add2dCurve::Add(ga, u1, u2, t, B.b);
      return res2(B.b);
    });
    if (ga.GetType() <= GeomAbs_Parabola)
      w("addopt", a, [&] {
        BndLib_Add2dCurve::AddOptimal(c, u1, u2, t, B2.b);
        return res2(B2.b);
      });
  }
}
