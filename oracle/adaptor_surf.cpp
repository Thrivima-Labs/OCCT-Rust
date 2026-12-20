// Oracle for occt-geom: GeomAdaptor_Surface (load with and without bounds and tolerances, UTrim/VTrim, type,
// bounds, closure/periodicity, continuity, intervals for C0..CN, resolutions, gp and B-spline/Bezier/swept/offset
// accessors, and sequences of evaluations on one adaptor so that the B-spline patch cache is rebuilt and reused,
// the bounds take the local evaluation path, reloads keep or rebuild the evaluation data, and ShallowCopy starts
// with empty caches).
//
// Case inputs: mode (0 Load(S), 1 Load(S, u1, u2, v1, v2, tolU, tolV), 2 Load(S) then UTrim(u1, u2, tolU),
// 3 Load(S) then VTrim(v1, v2, tolV)), u1, u2, v1, v2, tolU, tolV, reload bounds ru1 ru2 rv1 rv2, nEvals,
// nEvals x (kind, u, v, nu, nv), then the surface encoding of geom_swept_common.hxx.
// Evaluation kinds: 0 Value, 1 D1, 2 D2, 3 D3, 4 DN(nu, nv), 5 Load(Surface(), reload bounds, tolU, tolV) (the same
// handle: the evaluation data is kept), 6 Load(S) (S itself: a trimmed S rebuilds everything), 7 the properties
// block again, 8 replace the adaptor by its ShallowCopy.
// Outputs: the properties block, then per evaluation a flag (1 = OCCT returned, 0 = it threw) and the values.
#include "geom_swept_common.hxx"
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <BSplCLib.hxx>
#include <Precision.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <cmath>
#include <vector>

using namespace gso;

namespace {
occ::handle<Geom_Surface> decode(const V &e) { Rd d{e}; return buildSurface(d); }

// ---- generators (append an encoding to e)
double offsetValue(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return -r.uniform(0.01, 5);
    default: return r.uniform(-5, 5);
  }
}

void genElem(Rng &r, V &e, int k) {
  switch (k) {
    case 0: put(e, 10.0, ax3(r)); break;
    case 1: put(e, 11.0, ax3(r), rad(r)); break;
    case 2: { double g = r.uniform(0.05, 1.4) * (r.next() % 2 ? 1 : -1); put(e, 12.0, ax3(r), g, r.next() % 8 == 0 ? 0.0 : rad(r)); break; }
    case 3: put(e, 13.0, ax3(r), rad(r)); break;
    default: { double a = rad(r), b = rad(r); put(e, 14.0, ax3(r), std::max(a, b), std::min(a, b)); break; }
  }
}

/// Knots of one direction: periodic or clamped, interior multiplicities 1..deg (so C0..CN occur). Returns the
/// number of poles in that direction (BSplCLib::NbPoles).
int genDirKnots(Rng &r, V &e, int deg, bool periodic, std::vector<double> &kn) {
  for (;;) {
    int nk = 2 + (int)(r.next() % 5);
    if (periodic && nk < 3) nk = 3;
    NCollection_Array1<int> m(1, nk);
    kn.assign(nk, 0.0);
    double t = (r.next() % 3 == 0) ? 0.0 : r.uniform(-3, 3);
    double scale = (r.next() % 8 == 0) ? 100.0 : 1.0;
    for (int i = 0; i < nk; ++i) {
      kn[i] = t;
      t += scale * ((r.next() % 5 == 0) ? 1.0 : r.uniform(0.2, 2));
      m(i + 1) = 1 + (int)(r.next() % deg);
    }
    if (periodic) m(nk) = m(1);
    else m(1) = m(nk) = deg + 1;
    int np = BSplCLib::NbPoles(deg, periodic, m);
    if (np < 2 || np > 14 || (periodic && np < deg + 1)) continue;
    put(e, (double)nk);
    for (double x : kn) put(e, x);
    for (int i = 1; i <= nk; ++i) put(e, (double)m(i));
    return np;
  }
}

/// A B-spline surface: degrees 1..5, periodic or clamped per direction, multiple knots, rational or not, poles on
/// a bumpy grid (so no degenerate boundary). Rewritten (not appended) on failure.
void genBSplineSurf(Rng &r, V &e) {
  int ud = 1 + (int)(r.next() % 4), vd = 1 + (int)(r.next() % 4);
  if (r.next() % 10 == 0) ud = 5;
  bool up = r.next() % 4 == 0, vp = r.next() % 4 == 0;
  bool rat = r.next() % 3 == 0;
  put(e, 50.0, (double)ud, (double)vd, (double)up, (double)vp, (double)rat);
  std::vector<double> ku, kv;
  int nu = genDirKnots(r, e, ud, up, ku);
  int nv = genDirKnots(r, e, vd, vp, kv);
  put(e, (double)nu, (double)nv);
  gp_Pnt o = pnt(r);
  if (std::abs(o.X()) > 1e4) o = gp_Pnt(r.uniform(-50, 50), r.uniform(-50, 50), r.uniform(-50, 50));
  for (int i = 0; i < nu; ++i)
    for (int j = 0; j < nv; ++j)
      put(e, gp_Pnt(o.X() + 10 * i + r.uniform(-4, 4), o.Y() + 10 * j + r.uniform(-4, 4), o.Z() + r.uniform(-8, 8)));
  if (rat) for (int i = 0; i < nu * nv; ++i) put(e, r.uniform(0.5, 2));
}

/// A B-spline curve (code 7), clamped or periodic, multiple knots.
void genBSplineCurve(Rng &r, V &e) {
  int deg = 1 + (int)(r.next() % 4);
  bool per = r.next() % 4 == 0;
  bool rat = r.next() % 3 == 0;
  put(e, 7.0, (double)deg, (double)per, (double)rat);
  std::vector<double> k;
  int np = genDirKnots(r, e, deg, per, k);
  // genDirKnots caps the pole count at 14, enough for a profile
  put(e, (double)np);
  for (int i = 0; i < np; ++i) put(e, gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)));
  if (rat) for (int i = 0; i < np; ++i) put(e, r.uniform(0.5, 2));
}

/// A profile curve for a swept surface.
void genProfile(Rng &r, V &e, int depth = 0) {
  switch (r.next() % (depth ? 7 : 10)) {
    case 0: put(e, 0.0, ax1(r)); break;
    case 1: put(e, 1.0, ax2(r), rad(r)); break;
    case 2: { double a = rad(r), b = rad(r); put(e, 2.0, ax2(r), std::max(a, b), std::min(a, b)); break; }
    case 3: put(e, 3.0, ax2(r), rad(r), rad(r)); break;
    case 4: put(e, 4.0, ax2(r), rad(r)); break;
    case 5: genBezier(r, e); break;
    case 6: genBSplineCurve(r, e); break;
    case 7: case 8: {
      V b;
      genProfile(r, b, depth + 1);
      occ::handle<Geom_Curve> c;
      { Rd d{b}; c = buildCurve(d); }
      double f = c->FirstParameter(), l = c->LastParameter();
      if (Precision::IsInfinite(f)) f = -10;
      if (Precision::IsInfinite(l)) l = 10;
      double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
      if (u1 == u2) u2 = l;
      put(e, 5.0, u1, u2, (double)(r.next() % 4 != 0), 1.0);
      e.insert(e.end(), b.begin(), b.end());
      break;
    }
    default: {
      put(e, 6.0, r.uniform(-3, 3), dir(r), 0.0);
      if (r.next() % 2) put(e, 1.0, ax2(r), rad(r) + 5);
      else genBSplineCurve(r, e);
      break;
    }
  }
}

/// A revolution whose profile touches or crosses the axis (poles of the surface).
void genAxisRevolution(Rng &r, V &e) {
  if (r.next() % 2) { genPoleRevolution(r, e); return; }
  gp_Ax1 a = ax1(r);
  put(e, 21.0, a);
  // a line through a point of the axis
  gp_Pnt p = a.Location().Translated(gp_Vec(a.Direction()) * r.uniform(-5, 5));
  gp_Dir d;
  for (;;) { d = dir(r); if (!d.IsParallel(a.Direction(), 1e-2)) break; }
  put(e, 0.0, p, d);
}

// family: 0..4 elementary, 5 bezier, 6 bspline, 7 trimmed, 8 offset of elementary, 9 offset of bspline/bezier,
// 10 extrusion, 11 revolution, 12 offset of a swept surface
void genSurface(Rng &r, V &e, int family, int depth = 0) {
  if (family <= 4) { genElem(r, e, family); return; }
  if (family == 5) { genBezierSurface(r, e); return; }
  if (family == 6) { genBSplineSurf(r, e); return; }
  if (family == 7) {
    V b;
    int k = (int)(r.next() % 13);
    if (k == 7) k = 6;
    genSurface(r, b, k, depth + 1);
    occ::handle<Geom_Surface> s = decode(b);
    double u1, u2, v1, v2;
    s->Bounds(u1, u2, v1, v2);
    if (Precision::IsInfinite(u1)) u1 = -10;
    if (Precision::IsInfinite(u2)) u2 = 10;
    if (Precision::IsInfinite(v1)) v1 = -10;
    if (Precision::IsInfinite(v2)) v2 = 10;
    double a1 = r.uniform(u1, u2), a2 = r.uniform(u1, u2), b1 = r.uniform(v1, v2), b2 = r.uniform(v1, v2);
    if (s->IsUPeriodic() && r.next() % 3 == 0) { a1 = r.uniform(-7, 7); a2 = a1 + r.uniform(0.5, 6); }
    if (a1 == a2) a2 = u2;
    if (b1 == b2) b2 = v2;
    put(e, 30.0, (double)(r.next() % 3), a1, a2, b1, b2, (double)(r.next() % 4 != 0), (double)(r.next() % 4 != 0));
    e.insert(e.end(), b.begin(), b.end());
    return;
  }
  if (family == 8) {
    put(e, 40.0, offsetValue(r), 0.0);
    int k = (int)(r.next() % 5);
    if (r.next() % 6 == 0) {
      // offsets that collapse the radius (no equivalent surface: the generic path on the elementary basis)
      double rr = rad(r);
      double off = r.next() % 2 ? -rr : -rr * (1 + 1e-9);
      e[e.size() - 2] = off;
      if (k == 1) put(e, 11.0, ax3(r), rr);
      else if (k == 3) put(e, 13.0, ax3(r), rr);
      else { double b = rad(r) + rr; put(e, 14.0, ax3(r), b, rr); }
      return;
    }
    genElem(r, e, k);
    return;
  }
  if (family == 9) {
    put(e, 40.0, offsetValue(r), 0.0);
    if (r.next() % 3 == 0) genBezierSurface(r, e);
    else genBSplineSurf(r, e);
    return;
  }
  if (family == 10) { put(e, 20.0, dir(r)); genProfile(r, e); return; }
  if (family == 11) {
    if (r.next() % 4 == 0) { genAxisRevolution(r, e); return; }
    put(e, 21.0, ax1(r));
    genProfile(r, e);
    return;
  }
  // offset of a swept surface (generic path through the basis adaptor and its curve adaptor)
  put(e, 40.0, r.uniform(-2, 2), 0.0);
  if (r.next() % 2) { put(e, 20.0, dir(r)); genProfile(r, e, 1); }
  else { put(e, 21.0, ax1(r)); genProfile(r, e, 1); }
}

// ---- outputs
template <class F> void item(V &o, F &&f) {
  V tmp;
  try {
    f(tmp);
  } catch (const Standard_Failure &) {
    o.push_back(0.0);
    return;
  } catch (const std::exception &) {
    o.push_back(0.0);
    return;
  }
  o.push_back(1.0);
  o.insert(o.end(), tmp.begin(), tmp.end());
}

void props(V &o, const GeomAdaptor_Surface &a) {
  put(o, (double)a.GetType(), a.FirstUParameter(), a.LastUParameter(), a.FirstVParameter(), a.LastVParameter());
  put(o, a.ToleranceU(), a.ToleranceV());
  put(o, (double)a.IsUPeriodic(), (double)a.IsVPeriodic(), (double)a.IsUClosed(), (double)a.IsVClosed());
  put(o, a.IsUPeriodic() ? a.UPeriod() : 0.0, a.IsVPeriodic() ? a.VPeriod() : 0.0);
  item(o, [&](V &t) { put(t, (double)a.UContinuity()); });
  item(o, [&](V &t) { put(t, (double)a.VContinuity()); });
  for (int s = 0; s <= 6; ++s) {
    GeomAbs_Shape S = (GeomAbs_Shape)s;
    item(o, [&](V &t) { put(t, (double)a.NbUIntervals(S)); });
    item(o, [&](V &t) {
      int n = a.NbUIntervals(S);
      NCollection_Array1<double> T(1, n + 1);
      a.UIntervals(T, S);
      put(t, (double)T.Length());
      for (int i = T.Lower(); i <= T.Upper(); ++i) put(t, T(i));
    });
    item(o, [&](V &t) { put(t, (double)a.NbVIntervals(S)); });
    item(o, [&](V &t) {
      int n = a.NbVIntervals(S);
      NCollection_Array1<double> T(1, n + 1);
      a.VIntervals(T, S);
      put(t, (double)T.Length());
      for (int i = T.Lower(); i <= T.Upper(); ++i) put(t, T(i));
    });
  }
  for (double r3 : {1e-7, 0.37, 80.0}) put(o, a.UResolution(r3), a.VResolution(r3));
  item(o, [&](V &t) { put(t, (double)a.UDegree()); });
  item(o, [&](V &t) { put(t, (double)a.VDegree()); });
  item(o, [&](V &t) { put(t, (double)a.NbUPoles()); });
  item(o, [&](V &t) { put(t, (double)a.NbVPoles()); });
  item(o, [&](V &t) { put(t, (double)a.NbUKnots()); });
  item(o, [&](V &t) { put(t, (double)a.NbVKnots()); });
  put(o, (double)a.IsURational(), (double)a.IsVRational());
  item(o, [&](V &t) { put(t, a.Plane().Position()); });
  item(o, [&](V &t) { gp_Cylinder c = a.Cylinder(); put(t, c.Position(), c.Radius()); });
  item(o, [&](V &t) { gp_Cone c = a.Cone(); put(t, c.Position(), c.RefRadius(), c.SemiAngle()); });
  item(o, [&](V &t) { gp_Sphere c = a.Sphere(); put(t, c.Position(), c.Radius()); });
  item(o, [&](V &t) { gp_Torus c = a.Torus(); put(t, c.Position(), c.MajorRadius(), c.MinorRadius()); });
  item(o, [&](V &t) { put(t, (double)a.Bezier()->NbUPoles()); });
  item(o, [&](V &t) { put(t, (double)a.BSpline()->NbUKnots()); });
  item(o, [&](V &t) { put(t, a.AxeOfRevolution()); });
  item(o, [&](V &t) { put(t, a.Direction()); });
  item(o, [&](V &t) {
    occ::handle<Adaptor3d_Curve> c = a.BasisCurve();
    put(t, (double)c->GetType(), c->FirstParameter(), c->LastParameter());
  });
  item(o, [&](V &t) {
    occ::handle<Adaptor3d_Surface> s = a.BasisSurface();
    put(t, (double)s->GetType(), s->FirstUParameter(), s->LastUParameter(), s->FirstVParameter(), s->LastVParameter());
  });
  item(o, [&](V &t) { put(t, a.OffsetValue()); });
}

// ---- parameters
struct Params {
  double u1, u2, v1, v2, tu, tv;
  bool up, vp;
  double uper, vper;
  std::vector<double> uk, vk;
};
double pick(Rng &r, double f, double l, double tol, bool per, double period, const std::vector<double> &kn) {
  bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
  double ff = Precision::IsInfinite(f) ? -20 : f, ll = Precision::IsInfinite(l) ? 20 : l;
  if (inf && ff > ll) std::swap(ff, ll);
  double w = ll - ff;
  switch (r.next() % 16) {
    case 0: case 1: return f == -Precision::Infinite() ? ff : f;
    case 2: case 3: return l == Precision::Infinite() ? ll : l;
    case 4: if (tol > 0) return (r.next() % 2 ? f : l) + (r.next() % 2 ? 0.5 : -0.5) * tol; return r.uniform(ff, ll);
    case 5: case 6: if (!kn.empty()) return kn[r.next() % kn.size()]; return r.uniform(ff, ll);
    case 7: {
      if (kn.empty()) return r.uniform(ff, ll);
      double k = kn[r.next() % kn.size()];
      return r.next() % 2 ? std::nextafter(k, 1e300) : std::nextafter(k, -1e300);
    }
    case 8: return r.uniform(ff - 0.05 * w, ll + 0.05 * w);
    case 9: if (per) return r.uniform(ff, ll) + (double)((int)(r.next() % 5) - 2) * period; return r.uniform(ff, ll);
    case 10: return (r.next() % 2) ? std::nextafter(ff, 1e300) : std::nextafter(ll, -1e300);
    default: return r.uniform(ff, ll);
  }
}

/// The B-spline the adaptor evaluates through (itself or the basis of a trimmed surface), if any.
occ::handle<Geom_BSplineSurface> innerBS(const occ::handle<Geom_Surface> &s) {
  if (auto t = occ::down_cast<Geom_RectangularTrimmedSurface>(s)) return innerBS(t->BasisSurface());
  if (auto o = occ::down_cast<Geom_OffsetSurface>(s)) return innerBS(o->BasisSurface());
  return occ::down_cast<Geom_BSplineSurface>(s);
}

double tolPick(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 1e-9;
    case 1: return 1e-6;
    case 2: return 1e-3;
    default: return 0.0;
  }
}

void seqCase(Writer &w, Rng &r, const std::string &name, const V &enc, int mode) {
  occ::handle<Geom_Surface> s0;
  try { s0 = decode(enc); } catch (const Standard_Failure &) { return; }
  double su1, su2, sv1, sv2;
  s0->Bounds(su1, su2, sv1, sv2);
  auto fin = [](double x, double d) { return Precision::IsInfinite(x) ? d : x; };
  Params p{su1, su2, sv1, sv2, 0, 0, false, false, 0, 0, {}, {}};
  try {
    GeomAdaptor_Surface probe(s0);
    p.up = probe.IsUPeriodic();
    p.vp = probe.IsVPeriodic();
    if (p.up) p.uper = probe.UPeriod();
    if (p.vp) p.vper = probe.VPeriod();
  } catch (const Standard_Failure &) {
  }
  if (occ::handle<Geom_BSplineSurface> bs = innerBS(s0)) {
    for (int i = 1; i <= bs->NbUKnots(); ++i) p.uk.push_back(bs->UKnot(i));
    for (int i = 1; i <= bs->NbVKnots(); ++i) p.vk.push_back(bs->VKnot(i));
  }
  // a non-periodic B-spline evaluated through its cache far outside its knots reads past its poles in OCCT: keep
  // the parameters within 5% of the knot range of a B-spline basis
  occ::handle<Geom_BSplineSurface> ib = innerBS(s0);
  // GeomAdaptor_Surface's LocalContinuity reads TM(Index1 + 1) past the multiplicities when the first bound is at
  // the last knot of a non-periodic direction (undefined behaviour): such first bounds are moved inside.
  auto fixFirst = [&](bool alongU, double &a) {
    if (ib.IsNull()) return;
    bool per = alongU ? ib->IsUPeriodic() : ib->IsVPeriodic();
    if (per) return;
    double k1 = alongU ? ib->UKnot(1) : ib->VKnot(1);
    double kn = alongU ? ib->UKnot(ib->NbUKnots()) : ib->VKnot(ib->NbVKnots());
    if (a >= kn - 1e-6) a = 0.5 * (k1 + kn);
  };
  // bounds for modes 1..3 and the reload bounds: inside the surface's range, at knots, or (rarely) reversed
  auto range = [&](double f, double l, const std::vector<double> &kn, bool per, double period, double &a, double &b) {
    double ff = fin(f, -20), ll = fin(l, 20);
    a = r.uniform(ff, ll);
    b = r.uniform(ff, ll);
    if (!kn.empty() && r.next() % 3 == 0) a = kn[r.next() % kn.size()];
    if (!kn.empty() && r.next() % 3 == 0) b = kn[r.next() % kn.size()];
    if (a > b) std::swap(a, b);
    if (per && r.next() % 4 == 0) { a = r.uniform(-8, 8); b = a + r.uniform(0.1, 1.2) * period; }
    if (r.next() % 25 == 0) std::swap(a, b);
  };
  double u1 = su1, u2 = su2, v1 = sv1, v2 = sv2, tu = 0, tv = 0;
  if (mode == 1 || mode == 2) { range(su1, su2, p.uk, p.up, p.uper, u1, u2); fixFirst(true, u1); }
  if (mode == 1 || mode == 3) { range(sv1, sv2, p.vk, p.vp, p.vper, v1, v2); fixFirst(false, v1); }
  if (mode != 0) { tu = tolPick(r); tv = tolPick(r); }
  double ru1, ru2, rv1, rv2;
  range(su1, su2, p.uk, p.up, p.uper, ru1, ru2);
  range(sv1, sv2, p.vk, p.vp, p.vper, rv1, rv2);
  if (ru1 > ru2) std::swap(ru1, ru2);
  if (rv1 > rv2) std::swap(rv1, rv2);
  fixFirst(true, ru1);
  fixFirst(false, rv1);
  auto clampU = [&](double u) {
    if (ib.IsNull() || ib->IsUPeriodic()) return u;
    double a = ib->UKnot(1), b = ib->UKnot(ib->NbUKnots()), m = 0.05 * (b - a);
    return std::min(std::max(u, a - m), b + m);
  };
  auto clampV = [&](double v) {
    if (ib.IsNull() || ib->IsVPeriodic()) return v;
    double a = ib->VKnot(1), b = ib->VKnot(ib->NbVKnots()), m = 0.05 * (b - a);
    return std::min(std::max(v, a - m), b + m);
  };
  int nev = 8 + (int)(r.next() % 12);
  V a;
  put(a, (double)mode, u1, u2, v1, v2, tu, tv);
  put(a, ru1, ru2, rv1, rv2, (double)nev);
  std::vector<int> kinds(nev), nus(nev), nvs(nev);
  std::vector<double> us(nev), vs(nev);
  // the evaluation bounds: the adaptor's (the reload bounds are near enough to be covered by random picks)
  double eu1 = (mode == 0 || mode == 3) ? su1 : u1, eu2 = (mode == 0 || mode == 3) ? su2 : u2;
  double ev1 = (mode == 0 || mode == 2) ? sv1 : v1, ev2 = (mode == 0 || mode == 2) ? sv2 : v2;
  for (int i = 0; i < nev; ++i) {
    int k = (int)(r.next() % 40);
    kinds[i] = k < 6 ? 0 : k < 14 ? 1 : k < 22 ? 2 : k < 28 ? 3 : k < 34 ? 4 : k < 35 ? 5 : k < 36 ? 6 : k < 38 ? 7 : 8;
    do {
      nus[i] = (int)(r.next() % 4);
      nvs[i] = (int)(r.next() % 4);
    } while (nus[i] + nvs[i] < 1);
    us[i] = clampU(pick(r, eu1, eu2, tu, p.up, p.uper, p.uk));
    vs[i] = clampV(pick(r, ev1, ev2, tv, p.vp, p.vper, p.vk));
    put(a, (double)kinds[i], us[i], vs[i], (double)nus[i], (double)nvs[i]);
  }
  a.insert(a.end(), enc.begin(), enc.end());
  w(name, a, [&] {
    occ::handle<Geom_Surface> s = decode(enc);
    occ::handle<GeomAdaptor_Surface> ad;
    if (mode == 0) ad = new GeomAdaptor_Surface(s);
    else if (mode == 1) ad = new GeomAdaptor_Surface(s, u1, u2, v1, v2, tu, tv);
    else if (mode == 2) ad = occ::down_cast<GeomAdaptor_Surface>(GeomAdaptor_Surface(s).UTrim(u1, u2, tu));
    else ad = occ::down_cast<GeomAdaptor_Surface>(GeomAdaptor_Surface(s).VTrim(v1, v2, tv));
    V o;
    props(o, *ad);
    for (int i = 0; i < nev; ++i) {
      double u = us[i], v = vs[i];
      switch (kinds[i]) {
        case 0: item(o, [&](V &t) { put(t, ad->Value(u, v)); }); break;
        case 1: item(o, [&](V &t) { gp_Pnt P; gp_Vec a1, a2; ad->D1(u, v, P, a1, a2); put(t, P, a1, a2); }); break;
        case 2: item(o, [&](V &t) {
          gp_Pnt P; gp_Vec a1, a2, b1, b2, b3;
          ad->D2(u, v, P, a1, a2, b1, b2, b3);
          put(t, P, a1, a2, b1, b2, b3);
        }); break;
        case 3: item(o, [&](V &t) {
          gp_Pnt P; gp_Vec a1, a2, b1, b2, b3, c1, c2, c3, c4;
          ad->D3(u, v, P, a1, a2, b1, b2, b3, c1, c2, c3, c4);
          put(t, P, a1, a2, b1, b2, b3, c1, c2, c3, c4);
        }); break;
        case 4: item(o, [&](V &t) { put(t, ad->DN(u, v, nus[i], nvs[i])); }); break;
        case 5: item(o, [&](V &t) { ad->Load(ad->Surface(), ru1, ru2, rv1, rv2, tu, tv); }); break;
        case 6: item(o, [&](V &t) { ad->Load(s); }); break;
        case 7: props(o, *ad); break;
        default: ad = occ::down_cast<GeomAdaptor_Surface>(ad->ShallowCopy()); break;
      }
    }
    return o;
  });
}
} // namespace

int main() {
  Writer w("adaptor_surf");
  Rng r(0xADA95C0Fu);
  static const char *fam[] = {"plane", "cylinder", "cone", "sphere", "torus", "bezier", "bspline", "trimmed",
                              "offset_elem", "offset_bspl", "extrusion", "revolution", "offset_swept"};
  static const char *modes[] = {"load", "bounded", "utrim", "vtrim"};
  static const int reps[] = {10, 12, 12, 12, 12, 30, 90, 60, 30, 25, 50, 50, 18};
  for (int fi = 0; fi < 13; ++fi) {
    for (int k = 0; k < reps[fi]; ++k) {
      for (int mode = 0; mode < 4; ++mode) {
        V enc;
        for (;;) {
          try { enc.clear(); genSurface(r, enc, fi); decode(enc); break; } catch (const Standard_Failure &) {}
        }
        seqCase(w, r, std::string(fam[fi]) + "_" + modes[mode], enc, mode);
      }
    }
  }
  return 0;
}
