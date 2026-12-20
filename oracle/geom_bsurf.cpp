// Oracle for occt-geom Geom_BSplineSurface and Geom_BezierSurface: construction checks, evaluation D0..DN,
// properties, iso curves, Resolution, LocateU/V, and every modification. Surfaces are written as a definition the Rust
// test rebuilds exactly (putBS / putBz), followed by the op's own inputs; modifications output the new definition.
#include "gp_common.hxx"
#include <BSplCLib.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Precision.hxx>
#include <cmath>
#include <vector>

using namespace gpo;
typedef Handle(Geom_BSplineSurface) HBS;
typedef Handle(Geom_BezierSurface) HBz;

// ---------------------------------------------------------------------------------------------- encoding
// bspline: udeg vdeg uper vper nuk nvk uknots vknots umults vmults nu nv poles(row-major) urat vrat [weights]
static void putBS(V &v, const HBS &s) {
  put(v, (double)s->UDegree(), (double)s->VDegree(), s->IsUPeriodic() ? 1.0 : 0.0, s->IsVPeriodic() ? 1.0 : 0.0);
  put(v, (double)s->NbUKnots(), (double)s->NbVKnots());
  for (int i = 1; i <= s->NbUKnots(); ++i) put(v, s->UKnot(i));
  for (int i = 1; i <= s->NbVKnots(); ++i) put(v, s->VKnot(i));
  for (int i = 1; i <= s->NbUKnots(); ++i) put(v, (double)s->UMultiplicity(i));
  for (int i = 1; i <= s->NbVKnots(); ++i) put(v, (double)s->VMultiplicity(i));
  put(v, (double)s->NbUPoles(), (double)s->NbVPoles());
  for (int i = 1; i <= s->NbUPoles(); ++i)
    for (int j = 1; j <= s->NbVPoles(); ++j) put(v, s->Pole(i, j));
  put(v, s->IsURational() ? 1.0 : 0.0, s->IsVRational() ? 1.0 : 0.0);
  if (s->IsURational() || s->IsVRational())
    for (int i = 1; i <= s->NbUPoles(); ++i)
      for (int j = 1; j <= s->NbVPoles(); ++j) put(v, s->Weight(i, j));
}
// bezier: nu nv poles urat vrat [weights]
static void putBz(V &v, const HBz &s) {
  put(v, (double)s->NbUPoles(), (double)s->NbVPoles());
  for (int i = 1; i <= s->NbUPoles(); ++i)
    for (int j = 1; j <= s->NbVPoles(); ++j) put(v, s->Pole(i, j));
  put(v, s->IsURational() ? 1.0 : 0.0, s->IsVRational() ? 1.0 : 0.0);
  if (s->IsURational() || s->IsVRational())
    for (int i = 1; i <= s->NbUPoles(); ++i)
      for (int j = 1; j <= s->NbVPoles(); ++j) put(v, s->Weight(i, j));
}
// curves (as oracle/geom_curve.cpp): 5 bezier, 6 bspline
static void putCurve(V &v, const Handle(Geom_Curve) & c) {
  if (auto bs = Handle(Geom_BSplineCurve)::DownCast(c)) {
    put(v, 6.0, (double)bs->Degree(), bs->IsPeriodic() ? 1.0 : 0.0, (double)bs->NbKnots());
    for (int i = 1; i <= bs->NbKnots(); ++i) put(v, bs->Knot(i));
    for (int i = 1; i <= bs->NbKnots(); ++i) put(v, (double)bs->Multiplicity(i));
    put(v, (double)bs->NbPoles());
    for (int i = 1; i <= bs->NbPoles(); ++i) put(v, bs->Pole(i));
    put(v, bs->IsRational() ? 1.0 : 0.0);
    if (bs->IsRational())
      for (int i = 1; i <= bs->NbPoles(); ++i) put(v, bs->Weight(i));
  } else if (auto bz = Handle(Geom_BezierCurve)::DownCast(c)) {
    put(v, 5.0, (double)bz->NbPoles());
    for (int i = 1; i <= bz->NbPoles(); ++i) put(v, bz->Pole(i));
    put(v, bz->IsRational() ? 1.0 : 0.0);
    if (bz->IsRational())
      for (int i = 1; i <= bz->NbPoles(); ++i) put(v, bz->Weight(i));
  } else
    throw Standard_Failure("unknown curve");
}

// ---------------------------------------------------------------------------------------------- generators
struct Dir1 {
  int deg;
  bool per;
  std::vector<double> knots;
  std::vector<int> mults;
  int np;
};
static Dir1 genDir(Rng &r, bool small) {
  for (;;) {
    Dir1 d;
    switch (r.next() % 10) {
      case 0: d.deg = 1; break;
      case 1: d.deg = 5 + (int)(r.next() % 4); break;
      case 2: d.deg = small ? 3 : ((r.next() % 3 == 0) ? 25 : 9 + (int)(r.next() % 8)); break;
      default: d.deg = 2 + (int)(r.next() % 2); break;
    }
    d.per = r.next() % 4 == 0;
    int nk = 2 + (int)(r.next() % 5);
    double k = (r.next() % 3 == 0) ? 0.0 : r.uniform(-10, 10);
    double scale = (r.next() % 6 == 0) ? 1e3 : ((r.next() % 6 == 0) ? 1e-3 : 1.0);
    for (int i = 0; i < nk; ++i) {
      d.knots.push_back(k);
      k += scale * ((r.next() % 5 == 0) ? 1.0 : r.uniform(0.05, 3));
    }
    for (int i = 0; i < nk; ++i) d.mults.push_back(1 + (int)(r.next() % d.deg));
    if (d.per) {
      d.mults[nk - 1] = d.mults[0];
    } else if (r.next() % 5 != 0) {
      d.mults[0] = d.mults[nk - 1] = d.deg + 1;
    } else {
      d.mults[0] = 1 + (int)(r.next() % (d.deg + 1));
      d.mults[nk - 1] = 1 + (int)(r.next() % (d.deg + 1));
    }
    NCollection_Array1<int> m(1, nk);
    for (int i = 0; i < nk; ++i) m(i + 1) = d.mults[i];
    d.np = BSplCLib::NbPoles(d.deg, d.per, m);
    if (d.np < 2 || d.np > (small ? 8 : 40)) continue;
    // Fewer than Degree+1 poles (possible with unclamped ends) gives an empty domain that OCCT evaluates out of
    // bounds: not generated.
    if (d.np < d.deg + 1) continue;
    // Unclamped ends whose first and last knot indices meet leave no span to locate in (OCCT reads outside it).
    if (!d.per && BSplCLib::FirstUKnotIndex(d.deg, m) >= BSplCLib::LastUKnotIndex(d.deg, m)) continue;
    return d;
  }
}
static HBS genBS(Rng &r, bool small = false) {
  for (;;) {
    Dir1 u = genDir(r, small), v = genDir(r, small);
    if (u.np * v.np > (small ? 30 : 100)) continue;
    NCollection_Array1<double> uk(1, (int)u.knots.size()), vk(1, (int)v.knots.size());
    NCollection_Array1<int> um(1, (int)u.knots.size()), vm(1, (int)v.knots.size());
    for (size_t i = 0; i < u.knots.size(); ++i) { uk(i + 1) = u.knots[i]; um(i + 1) = u.mults[i]; }
    for (size_t i = 0; i < v.knots.size(); ++i) { vk(i + 1) = v.knots[i]; vm(i + 1) = v.mults[i]; }
    NCollection_Array2<gp_Pnt> poles(1, u.np, 1, v.np);
    double ps = (r.next() % 8 == 0) ? 1e5 : 10.0;
    for (int i = 1; i <= u.np; ++i)
      for (int j = 1; j <= v.np; ++j) poles(i, j) = gp_Pnt(r.uniform(-ps, ps), r.uniform(-ps, ps), r.uniform(-ps, ps));
    // closed in U / V for IsUClosed
    if (!u.per && r.next() % 6 == 0)
      for (int j = 1; j <= v.np; ++j) poles(u.np, j) = poles(1, j);
    if (!v.per && r.next() % 6 == 0)
      for (int i = 1; i <= u.np; ++i) poles(i, v.np) = poles(i, 1);
    try {
      switch (r.next() % 6) {
        case 0: case 1: {
          NCollection_Array2<double> w(1, u.np, 1, v.np);
          for (int i = 1; i <= u.np; ++i)
            for (int j = 1; j <= v.np; ++j) w(i, j) = r.uniform(0.3, 3);
          return new Geom_BSplineSurface(poles, w, uk, vk, um, vm, u.deg, v.deg, u.per, v.per);
        }
        case 2: {  // rational in one direction only
          NCollection_Array2<double> w(1, u.np, 1, v.np);
          bool inU = r.next() % 2;
          std::vector<double> ws;
          for (int k = 0; k < std::max(u.np, v.np); ++k) ws.push_back(r.uniform(0.3, 3));
          for (int i = 1; i <= u.np; ++i)
            for (int j = 1; j <= v.np; ++j) w(i, j) = inU ? ws[i - 1] : ws[j - 1];
          return new Geom_BSplineSurface(poles, w, uk, vk, um, vm, u.deg, v.deg, u.per, v.per);
        }
        default:
          return new Geom_BSplineSurface(poles, uk, vk, um, vm, u.deg, v.deg, u.per, v.per);
      }
    } catch (const Standard_Failure &) {
      continue;
    }
  }
}
static HBz genBz(Rng &r, bool small) {
  int nu = 2 + (int)(r.next() % 6), nv = 2 + (int)(r.next() % 6);
  if (!small && r.next() % 10 == 0) nu = 15 + (int)(r.next() % 12);
  if (!small && r.next() % 10 == 0) nv = 15 + (int)(r.next() % 12);
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) poles(i, j) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
  if (r.next() % 6 == 0)
    for (int j = 1; j <= nv; ++j) poles(nu, j) = poles(1, j);
  if (r.next() % 6 == 0)
    for (int i = 1; i <= nu; ++i) poles(i, nv) = poles(i, 1);
  switch (r.next() % 5) {
    case 0: case 1: {
      NCollection_Array2<double> w(1, nu, 1, nv);
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j) w(i, j) = r.uniform(0.3, 3);
      return new Geom_BezierSurface(poles, w);
    }
    case 2: {
      NCollection_Array2<double> w(1, nu, 1, nv);
      bool inU = r.next() % 2;
      std::vector<double> ws;
      for (int k = 0; k < std::max(nu, nv); ++k) ws.push_back(r.uniform(0.3, 3));
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j) w(i, j) = inU ? ws[i - 1] : ws[j - 1];
      return new Geom_BezierSurface(poles, w);
    }
    default: return new Geom_BezierSurface(poles);
  }
}

// A parameter in [a, b], at a knot, a bound, or outside (periodic wrap).
static double param(Rng &r, double a, double b, const NCollection_Array1<double> &knots, bool periodic) {
  switch (r.next() % 10) {
    case 0: return knots(1 + (int)(r.next() % knots.Length()));
    case 1: return r.next() % 2 ? a : b;
    case 2: {
      double p = b - a;
      return r.uniform(a, b) + (periodic ? (double)((int)(r.next() % 7) - 3) * p : (r.next() % 2 ? 0.3 : -0.3) * p);
    }
    case 3: { double k = knots(1 + (int)(r.next() % knots.Length())); return k + (r.next() % 2 ? 1 : -1) * 1e-12 * std::max(1.0, std::abs(k)); }
    default: return r.uniform(a, b);
  }
}
static bool clampedU(const HBS &s) { return s->IsUPeriodic() || (s->UMultiplicity(1) == s->UDegree() + 1 && s->UMultiplicity(s->NbUKnots()) == s->UDegree() + 1); }
static bool clampedV(const HBS &s) { return s->IsVPeriodic() || (s->VMultiplicity(1) == s->VDegree() + 1 && s->VMultiplicity(s->NbVKnots()) == s->VDegree() + 1); }
static double uparam(Rng &r, const HBS &s) {
  double u1, u2, v1, v2;
  s->Bounds(u1, u2, v1, v2);
  NCollection_Array1<double> k(1, s->NbUKnots());
  s->UKnots(k);
  double p = param(r, u1, u2, k, s->IsUPeriodic());
  // At or past the end of an unclamped direction the flat-knot locate lands on a zero-length span (OCCT returns
  // NaN there; occt-bspl keeps the span inside the array): not a defined case.
  if (!clampedU(s) && p >= u2) p = r.uniform(u1, u2);
  return p;
}
static double vparam(Rng &r, const HBS &s) {
  double u1, u2, v1, v2;
  s->Bounds(u1, u2, v1, v2);
  NCollection_Array1<double> k(1, s->NbVKnots());
  s->VKnots(k);
  double p = param(r, v1, v2, k, s->IsVPeriodic());
  if (!clampedV(s) && p >= v2) p = r.uniform(v1, v2);
  return p;
}
static double bzparam(Rng &r) {
  switch (r.next() % 8) {
    case 0: return 0.0;
    case 1: return 1.0;
    case 2: return r.uniform(-0.5, 1.5);
    default: return r.uniform(0, 1);
  }
}

static V vD1(const HBS &s, double u, double v) { gp_Pnt p; gp_Vec a, b; s->D1(u, v, p, a, b); return vals(p, a, b); }

int main() {
  Writer w("geom_bsurf");
  Rng r(0xB5A7Fu);

  // ---------------------------------------------------------------- B-spline construction (valid and invalid)
  for (int n = 0; n < 80; ++n) {
    Dir1 u = genDir(r, true), v = genDir(r, true);
    if (u.np * v.np > 400) { --n; continue; }
    int nu = u.np, nv = v.np;
    int bad = (int)(r.next() % 8);
    int udeg = u.deg, vdeg = v.deg;
    if (bad == 1) nu += (r.next() % 2) ? 1 : -1;
    if (bad == 2) udeg = (r.next() % 2) ? 0 : 26;
    if (bad == 3 && u.knots.size() > 1) u.knots[1] = u.knots[0];
    if (bad == 4) nv = 1;
    bool rat = r.next() % 2;
    V a;
    put(a, (double)udeg, (double)vdeg, u.per ? 1.0 : 0.0, v.per ? 1.0 : 0.0, (double)u.knots.size(), (double)v.knots.size());
    for (double k : u.knots) put(a, k);
    for (double k : v.knots) put(a, k);
    for (int m : u.mults) put(a, (double)m);
    for (int m : v.mults) put(a, (double)m);
    put(a, (double)nu, (double)nv);
    if (nu < 1) nu = 1;
    NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
    NCollection_Array2<double> wts(1, nu, 1, nv);
    for (int i = 1; i <= nu; ++i)
      for (int j = 1; j <= nv; ++j) { poles(i, j) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)); put(a, poles(i, j)); }
    put(a, rat ? 1.0 : 0.0);
    if (rat) {
      double c = r.uniform(0.5, 2);
      bool cst = r.next() % 4 == 0;
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j) { wts(i, j) = cst ? c : r.uniform(0.3, 3); if (bad == 5 && i == nu) wts(i, j) = 0.0; put(a, wts(i, j)); }
    }
    w("bs_new", a, [&]() {
      NCollection_Array1<double> uk(1, (int)u.knots.size()), vk(1, (int)v.knots.size());
      NCollection_Array1<int> um(1, (int)u.knots.size()), vm(1, (int)v.knots.size());
      for (size_t i = 0; i < u.knots.size(); ++i) { uk(i + 1) = u.knots[i]; um(i + 1) = u.mults[i]; }
      for (size_t i = 0; i < v.knots.size(); ++i) { vk(i + 1) = v.knots[i]; vm(i + 1) = v.mults[i]; }
      HBS s = rat ? new Geom_BSplineSurface(poles, wts, uk, vk, um, vm, udeg, vdeg, u.per, v.per)
                  : new Geom_BSplineSurface(poles, uk, vk, um, vm, udeg, vdeg, u.per, v.per);
      V o;
      putBS(o, s);
      o.push_back((double)s->Continuity());
      double u1, u2, v1, v2;
      s->Bounds(u1, u2, v1, v2);
      put(o, u1, u2, v1, v2);
      put(o, (double)s->FirstUKnotIndex(), (double)s->LastUKnotIndex(), (double)s->FirstVKnotIndex(), (double)s->LastVKnotIndex());
      for (int i = 1; i <= s->UKnotSequence().Length(); ++i) put(o, s->UKnotSequence()(i));
      for (int i = 1; i <= s->VKnotSequence().Length(); ++i) put(o, s->VKnotSequence()(i));
      return o;
    });
  }

  // ---------------------------------------------------------------- B-spline evaluation
  for (int n = 0; n < 72; ++n) {
    HBS s = genBS(r);
    V def;
    putBS(def, s);
    {
      const int K = 8;
      V a = def, b = def;
      double us[K], vs[K];
      int nus[K], nvs[K];
      for (int k = 0; k < K; ++k) {
        us[k] = uparam(r, s); vs[k] = vparam(r, s);
        nus[k] = (int)(r.next() % 5); nvs[k] = (int)(r.next() % 5);
        if (k == 0 && r.next() % 12 == 0) nus[k] = -1;
        if (nus[k] + nvs[k] == 0 && r.next() % 2) nvs[k] = 1;
        put(a, us[k], vs[k]);
        put(b, us[k], vs[k], (double)nus[k], (double)nvs[k]);
      }
      // bs_eval: [normalized (u, v) x K,] D0 x K, D1 x K, D2 x K, D3 x K
      w("bs_eval", a, [&]() {
        V o;
        for (int k = 0; k < K; ++k) { double uu = us[k], vv = vs[k]; s->PeriodicNormalization(uu, vv); put(o, uu, vv); }
        for (int k = 0; k < K; ++k) put(o, s->Value(us[k], vs[k]));
        for (int k = 0; k < K; ++k) { gp_Pnt p; gp_Vec a1, b1; s->D1(us[k], vs[k], p, a1, b1); put(o, p, a1, b1); }
        for (int k = 0; k < K; ++k) { gp_Pnt p; gp_Vec a1, b1, c, d, e; s->D2(us[k], vs[k], p, a1, b1, c, d, e); put(o, p, a1, b1, c, d, e); }
        for (int k = 0; k < K; ++k) {
          gp_Pnt p; gp_Vec d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv;
          s->D3(us[k], vs[k], p, d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv);
          put(o, p, d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv);
        }
        return o;
      });
      w("bs_dn", b, [&]() { V o; for (int k = 0; k < K; ++k) put(o, s->DN(us[k], vs[k], nus[k], nvs[k])); return o; });
    }
    w("bs_props", def, [&]() {
      V o;
      double u1, u2, v1, v2;
      s->Bounds(u1, u2, v1, v2);
      put(o, u1, u2, v1, v2);
      put(o, s->IsUClosed() ? 1.0 : 0.0, s->IsVClosed() ? 1.0 : 0.0, s->IsUPeriodic() ? 1.0 : 0.0, s->IsVPeriodic() ? 1.0 : 0.0);
      o.push_back((double)s->Continuity());
      for (int k = 0; k <= 8; ++k) put(o, s->IsCNu(k) ? 1.0 : 0.0, s->IsCNv(k) ? 1.0 : 0.0);
      put(o, s->UReversedParameter(0.3), s->VReversedParameter(-1.7));
      return o;
    });
    {
      double u = uparam(r, s), v = vparam(r, s);
      bool cr = r.next() % 2;
      V a = def;
      put(a, u, v, cr ? 1.0 : 0.0);
      w("bs_iso", a, [&]() { V o; putCurve(o, s->UIso(u)); putCurve(o, s->VIso(v)); putCurve(o, s->UIso(u, cr)); putCurve(o, s->VIso(v, cr)); return o; });
    }
    {
      // bs_locate: resolution(t1), then LocateU/V for 4 parameters
      double t1 = r.next() % 3 == 0 ? 1e-7 : r.uniform(1e-6, 2);
      V a = def;
      put(a, t1);
      double us[4], vs[4], tols[4];
      bool reps[4];
      for (int k = 0; k < 4; ++k) {
        us[k] = uparam(r, s); vs[k] = vparam(r, s);
        tols[k] = r.next() % 2 ? 0.0 : r.uniform(1e-9, 0.5);
        reps[k] = r.next() % 2;
        put(a, us[k], vs[k], tols[k], reps[k] ? 1.0 : 0.0);
      }
      w("bs_locate", a, [&]() {
        V o;
        double ut, vt;
        s->Resolution(t1, ut, vt);
        put(o, ut, vt);
        for (int k = 0; k < 4; ++k) {
          int i1, i2, j1, j2;
          s->LocateU(us[k], tols[k], i1, i2, reps[k]);
          s->LocateV(vs[k], tols[k], j1, j2, reps[k]);
          put(o, (double)i1, (double)i2, (double)j1, (double)j2);
        }
        return o;
      });
    }
  }

  // ---------------------------------------------------------------- B-spline modifications
  auto mod = [&](const char *op, const HBS &s0, const V &extra, std::function<void(HBS &)> f) {
    V a;
    putBS(a, s0);
    a.insert(a.end(), extra.begin(), extra.end());
    w(op, a, [&]() {
      HBS s = HBS::DownCast(s0->Copy());
      f(s);
      V o;
      putBS(o, s);
      double u1, u2, v1, v2;
      s->Bounds(u1, u2, v1, v2);
      // a few evaluations of the result
      for (int k = 0; k <= 2; ++k)
        for (int l = 0; l <= 2; ++l) put(o, s->Value(u1 + (u2 - u1) * 0.37 * k, v1 + (v2 - v1) * 0.41 * l));
      return o;
    });
  };
  for (int n = 0; n < 45; ++n) {
    HBS s = genBS(r, true);
    mod("bs_ureverse", s, {}, [](HBS &x) { x->UReverse(); });
    mod("bs_vreverse", s, {}, [](HBS &x) { x->VReverse(); });
    mod("bs_exchange", s, {}, [](HBS &x) { x->ExchangeUV(); });
    {
      gp_Trsf t = trsf(r);
      mod("bs_transform", s, vals(t), [&](HBS &x) { x->Transform(t); });
    }
    {
      int du = s->UDegree() + (int)(r.next() % 3) - (r.next() % 8 == 0 ? 1 : 0);
      int dv = s->VDegree() + (int)(r.next() % 3);
      // OCCT sizes the new poles for clamped ends only: an unclamped non-periodic direction overruns the arrays.
      if (!clampedU(s)) du = s->UDegree();
      if (!clampedV(s)) dv = s->VDegree();
      mod("bs_increase_degree", s, vals((double)du, (double)dv), [&](HBS &x) { x->IncreaseDegree(du, dv); });
    }
    for (int k = 0; k < 2; ++k) {
      bool inU = r.next() % 2;
      double p = inU ? uparam(r, s) : vparam(r, s);
      int m = 1 + (int)(r.next() % (inU ? s->UDegree() : s->VDegree()));
      double tol = r.next() % 2 ? 0.0 : 1e-6;
      bool add = r.next() % 3 != 0;
      mod("bs_insert_knot", s, vals(inU ? 1.0 : 0.0, p, (double)m, tol, add ? 1.0 : 0.0), [&](HBS &x) {
        if (inU) x->InsertUKnot(p, m, tol, add); else x->InsertVKnot(p, m, tol, add);
      });
    }
    {
      bool inU = r.next() % 2;
      int nk = inU ? s->NbUKnots() : s->NbVKnots();
      int idx = 1 + (int)(r.next() % nk);
      int m = (int)(r.next() % 3) - (r.next() % 10 == 0 ? 1 : 0);
      double tol = r.next() % 2 ? 1e-7 : 1e3;
      // A periodic direction left with fewer than Degree+1 poles has no valid flat knots (OCCT reads outside them).
      if (inU ? s->IsUPeriodic() : s->IsVPeriodic()) {
        int mult = inU ? s->UMultiplicity(idx) : s->VMultiplicity(idx);
        int np = inU ? s->NbUPoles() : s->NbVPoles(), deg = inU ? s->UDegree() : s->VDegree();
        if (np - (mult - std::max(m, 0)) < deg + 1) m = mult;
      }
      V e = vals(inU ? 1.0 : 0.0, (double)idx, (double)m, tol);
      V a;
      putBS(a, s);
      a.insert(a.end(), e.begin(), e.end());
      w("bs_remove_knot", a, [&]() {
        HBS x = HBS::DownCast(s->Copy());
        bool ok = inU ? x->RemoveUKnot(idx, m, tol) : x->RemoveVKnot(idx, m, tol);
        V o;
        put(o, ok ? 1.0 : 0.0);
        putBS(o, x);
        return o;
      });
    }
    // SetU/VPeriodic on an unclamped direction can grow the pole grid with uninitialised weights: clamped only.
    if (clampedU(s)) mod("bs_set_uperiodic", s, {}, [](HBS &x) { if (!x->IsUPeriodic()) x->SetUPeriodic(); });
    if (clampedV(s)) mod("bs_set_vperiodic", s, {}, [](HBS &x) { if (!x->IsVPeriodic()) x->SetVPeriodic(); });
    mod("bs_set_unotperiodic", s, {}, [](HBS &x) { x->SetUNotPeriodic(); });
    mod("bs_set_vnotperiodic", s, {}, [](HBS &x) { x->SetVNotPeriodic(); });
    {
      int iu = (int)(r.next() % (s->NbUKnots() + 2)), iv = (int)(r.next() % (s->NbVKnots() + 2));
      mod("bs_set_uorigin", s, vals((double)iu), [&](HBS &x) { x->SetUOrigin(iu); });
      mod("bs_set_vorigin", s, vals((double)iv), [&](HBS &x) { x->SetVOrigin(iv); });
    }
    for (int k = 0; k < 2 && clampedU(s) && clampedV(s); ++k) {
      double ua = uparam(r, s), ub = uparam(r, s), va = vparam(r, s), vb = vparam(r, s);
      double u1, u2, v1, v2;
      s->Bounds(u1, u2, v1, v2);
      if (!s->IsUPeriodic()) { ua = std::max(ua, u1); ub = std::min(ub, u2); }
      if (!s->IsVPeriodic()) { va = std::max(va, v1); vb = std::min(vb, v2); }
      if (r.next() % 3) { ua = std::max(ua, u1); ub = std::min(ub, u2); va = std::max(va, v1); vb = std::min(vb, v2); }
      if (r.next() % 6 && ua > ub) std::swap(ua, ub);
      if (r.next() % 6 && va > vb) std::swap(va, vb);
      if (r.next() % 5 == 0) { ua = u1; ub = u2; }
      bool check = r.next() % 2;
      // A zero-length (or near) segment makes OCCT read out of bounds: not a defined case.
      if ((ub >= ua && ub - ua < 1e-3 * (u2 - u1)) || (vb >= va && vb - va < 1e-3 * (v2 - v1))) continue;
      mod(check ? "bs_check_and_segment" : "bs_segment", s, vals(ua, ub, va, vb), [&](HBS &x) {
        if (check) x->CheckAndSegment(ua, ub, va, vb); else x->Segment(ua, ub, va, vb);
      });
    }
    {
      int i = 1 + (int)(r.next() % (s->NbUPoles() + 1)), j = 1 + (int)(r.next() % s->NbVPoles());
      double wt = r.next() % 6 == 0 ? 0.0 : (r.next() % 4 == 0 ? s->Weight(1, 1) : r.uniform(0.3, 3));
      mod("bs_set_weight", s, vals((double)i, (double)j, wt), [&](HBS &x) { x->SetWeight(i, j, wt); });
      int ii = 1 + (int)(r.next() % s->NbUPoles());
      gp_Pnt p = pnt(r);
      mod("bs_set_pole", s, vals((double)ii, (double)j, p), [&](HBS &x) { x->SetPole(ii, j, p); });
      mod("bs_set_pole_w", s, vals((double)i, (double)j, p, wt), [&](HBS &x) { x->SetPole(i, j, p, wt); });
      // a column / row of weights
      int lower = 1 + (int)(r.next() % 2);
      int len = s->NbUPoles() - lower + 1 - (int)(r.next() % 2);
      V e = vals((double)j, (double)lower, (double)len);
      std::vector<double> ws;
      bool cst = r.next() % 3 == 0;
      for (int k = 0; k < len; ++k) { ws.push_back(cst ? 1.0 : r.uniform(0.3, 3)); e.push_back(ws.back()); }
      mod("bs_set_weight_col", s, e, [&](HBS &x) {
        NCollection_Array1<double> a(lower, lower + len - 1);
        for (int k = 0; k < len; ++k) a(lower + k) = ws[k];
        x->SetWeightCol(j, a);
      });
    }
    {
      bool inU = r.next() % 2;
      int nk = inU ? s->NbUKnots() : s->NbVKnots();
      int idx = 1 + (int)(r.next() % nk);
      NCollection_Array1<double> kn(1, nk);
      if (inU) s->UKnots(kn); else s->VKnots(kn);
      double kv = kn(idx);
      if (r.next() % 3) {
        double lo = idx > 1 ? kn(idx - 1) : kv - 1, hi = idx < nk ? kn(idx + 1) : kv + 1;
        kv = r.uniform(lo, hi);
      } else
        kv += r.uniform(-5, 5);
      mod("bs_set_knot", s, vals(inU ? 1.0 : 0.0, (double)idx, kv), [&](HBS &x) { if (inU) x->SetUKnot(idx, kv); else x->SetVKnot(idx, kv); });
      int m = 1 + (int)(r.next() % (inU ? s->UDegree() : s->VDegree()));
      mod("bs_increase_mult", s, vals(inU ? 1.0 : 0.0, (double)idx, (double)m), [&](HBS &x) {
        if (inU) x->IncreaseUMultiplicity(idx, m); else x->IncreaseVMultiplicity(idx, m);
      });
    }
  }

  // ---------------------------------------------------------------- Bezier
  for (int n = 0; n < 100; ++n) {
    int nu = 1 + (int)(r.next() % 7), nv = 1 + (int)(r.next() % 7);
    if (r.next() % 10 == 0) nu = 26 + (int)(r.next() % 2);
    bool rat = r.next() % 2;
    V a = vals((double)nu, (double)nv);
    NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
    NCollection_Array2<double> wts(1, nu, 1, nv);
    for (int i = 1; i <= nu; ++i)
      for (int j = 1; j <= nv; ++j) { poles(i, j) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)); put(a, poles(i, j)); }
    put(a, rat ? 1.0 : 0.0);
    if (rat) {
      bool cst = r.next() % 4 == 0;
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j) { wts(i, j) = cst ? 2.0 : r.uniform(0.3, 3); if (r.next() % 50 == 0) wts(i, j) = -1; put(a, wts(i, j)); }
    }
    w("bz_new", a, [&]() {
      HBz s = rat ? new Geom_BezierSurface(poles, wts) : new Geom_BezierSurface(poles);
      V o;
      putBz(o, s);
      return o;
    });
  }
  for (int n = 0; n < 130; ++n) {
    HBz s = genBz(r, n >= 85);
    V def;
    putBz(def, s);
    {
      const int K = 6;
      V a = def, b = def;
      double us[K], vs[K];
      int nus[K], nvs[K];
      for (int k = 0; k < K; ++k) {
        us[k] = bzparam(r); vs[k] = bzparam(r);
        nus[k] = (int)(r.next() % 5); nvs[k] = (int)(r.next() % 5);
        if (k == 0 && r.next() % 12 == 0) nus[k] = -1;
        if (nus[k] + nvs[k] == 0 && r.next() % 2) nvs[k] = 1;
        put(a, us[k], vs[k]);
        put(b, us[k], vs[k], (double)nus[k], (double)nvs[k]);
      }
      // bz_eval: [normalized (u, v) x K,] D0 x K, D1 x K, D2 x K, D3 x K
      w("bz_eval", a, [&]() {
        V o;
        for (int k = 0; k < K; ++k) put(o, s->Value(us[k], vs[k]));
        for (int k = 0; k < K; ++k) { gp_Pnt p; gp_Vec a1, b1; s->D1(us[k], vs[k], p, a1, b1); put(o, p, a1, b1); }
        for (int k = 0; k < K; ++k) { gp_Pnt p; gp_Vec a1, b1, c, d, e; s->D2(us[k], vs[k], p, a1, b1, c, d, e); put(o, p, a1, b1, c, d, e); }
        for (int k = 0; k < K; ++k) {
          gp_Pnt p; gp_Vec d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv;
          s->D3(us[k], vs[k], p, d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv);
          put(o, p, d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv);
        }
        return o;
      });
      w("bz_dn", b, [&]() { V o; for (int k = 0; k < K; ++k) put(o, s->DN(us[k], vs[k], nus[k], nvs[k])); return o; });
      V c = def;
      put(c, us[0], vs[0]);
      w("bz_uiso", c, [&]() { V o; putCurve(o, s->UIso(us[0])); putCurve(o, s->VIso(vs[0])); return o; });
    }
    w("bz_props", def, [&]() {
      V o;
      put(o, s->IsUClosed() ? 1.0 : 0.0, s->IsVClosed() ? 1.0 : 0.0, (double)s->Continuity());
      double ut, vt;
      s->Resolution(1e-3, ut, vt);
      put(o, ut, vt);
      return o;
    });
    if (n < 85) continue;  // the first 85 surfaces are for evaluation only
    auto bmod = [&](const char *op, const V &extra, std::function<void(HBz &)> f) {
      V a = def;
      a.insert(a.end(), extra.begin(), extra.end());
      w(op, a, [&]() {
        HBz x = HBz::DownCast(s->Copy());
        f(x);
        V o;
        putBz(o, x);
        for (int k = 0; k <= 2; ++k)
          for (int l = 0; l <= 2; ++l) put(o, x->Value(0.37 * k, 0.41 * l));
        return o;
      });
    };
    bmod("bz_ureverse", {}, [](HBz &x) { x->UReverse(); });
    bmod("bz_vreverse", {}, [](HBz &x) { x->VReverse(); });
    bmod("bz_exchange", {}, [](HBz &x) { x->ExchangeUV(); });
    {
      gp_Trsf t = trsf(r);
      bmod("bz_transform", vals(t), [&](HBz &x) { x->Transform(t); });
    }
    {
      int du = s->UDegree() + (int)(r.next() % 3) - (r.next() % 8 == 0 ? 1 : 0), dv = s->VDegree() + (int)(r.next() % 3);
      bmod("bz_increase", vals((double)du, (double)dv), [&](HBz &x) { x->Increase(du, dv); });
    }
    {
      double u1 = r.uniform(-0.3, 1), u2 = r.uniform(0, 1.3), v1 = r.uniform(-0.3, 1), v2 = r.uniform(0, 1.3);
      bmod("bz_segment", vals(u1, u2, v1, v2), [&](HBz &x) { x->Segment(u1, u2, v1, v2); });
    }
    {
      bool col = r.next() % 2, withw = r.next() % 2, before = r.next() % 2;
      int n2 = col ? s->NbUPoles() : s->NbVPoles();
      int idx = (int)(r.next() % ((col ? s->NbVPoles() : s->NbUPoles()) + 2));
      V e = vals(col ? 1.0 : 0.0, withw ? 1.0 : 0.0, before ? 1.0 : 0.0, (double)idx);
      NCollection_Array1<gp_Pnt> cp(1, n2);
      NCollection_Array1<double> cw(1, n2);
      for (int k = 1; k <= n2; ++k) { cp(k) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)); put(e, cp(k)); }
      for (int k = 1; k <= n2; ++k) { cw(k) = r.next() % 3 == 0 ? 1.0 : r.uniform(0.3, 3); put(e, cw(k)); }
      bmod("bz_insert_pole", e, [&](HBz &x) {
        if (col) {
          if (withw) { if (before) x->InsertPoleColBefore(idx, cp, cw); else x->InsertPoleColAfter(idx, cp, cw); }
          else { if (before) x->InsertPoleColBefore(idx, cp); else x->InsertPoleColAfter(idx, cp); }
        } else {
          if (withw) { if (before) x->InsertPoleRowBefore(idx, cp, cw); else x->InsertPoleRowAfter(idx, cp, cw); }
          else { if (before) x->InsertPoleRowBefore(idx, cp); else x->InsertPoleRowAfter(idx, cp); }
        }
      });
    }
    {
      bool col = r.next() % 2;
      int idx = (int)(r.next() % ((col ? s->NbVPoles() : s->NbUPoles()) + 2));
      bmod("bz_remove_pole", vals(col ? 1.0 : 0.0, (double)idx), [&](HBz &x) { if (col) x->RemovePoleCol(idx); else x->RemovePoleRow(idx); });
    }
    {
      int i = 1 + (int)(r.next() % (s->NbUPoles() + 1)), j = 1 + (int)(r.next() % s->NbVPoles());
      double wt = r.next() % 6 == 0 ? 0.0 : (r.next() % 3 == 0 ? 1.0 : r.uniform(0.3, 3));
      gp_Pnt p = pnt(r);
      bmod("bz_set_weight", vals((double)i, (double)j, wt), [&](HBz &x) { x->SetWeight(i, j, wt); });
      bmod("bz_set_pole_w", vals((double)i, (double)j, p, wt), [&](HBz &x) { x->SetPole(i, j, p, wt); });
      bmod("bz_set_pole", vals((double)i, (double)j, p), [&](HBz &x) { x->SetPole(i, j, p); });
      // weight row
      int len = s->NbVPoles() - (int)(r.next() % 2);
      V e = vals((double)i, (double)len);
      std::vector<double> ws;
      bool cst = r.next() % 3 == 0;
      for (int k = 0; k < len; ++k) { ws.push_back(cst ? 1.0 : r.uniform(0.3, 3)); e.push_back(ws.back()); }
      bmod("bz_set_weight_row", e, [&](HBz &x) {
        NCollection_Array1<double> a(1, len);
        for (int k = 0; k < len; ++k) a(k + 1) = ws[k];
        x->SetWeightRow(i, a);
      });
    }
  }
  return 0;
}
