// Oracle for occt-geom 3D curves: Geom_Line, conics, Geom_TrimmedCurve, Geom_BezierCurve, Geom_BSplineCurve
// (evaluation, properties, reverse, transform, modification). Curves are written as a definition the Rust test
// rebuilds exactly (see putCurve), followed by the op's own inputs.
#include "gp_common.hxx"
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <BSplCLib.hxx>
#include <Precision.hxx>
#include <cmath>
#include <vector>

using namespace gpo;

// Angles where glibc's sincos differs from sin/cos: the conics' evaluators call sincos.
static std::vector<double> sincosSensitive() {
  std::vector<double> out;
  Rng g(0x51C05u);
  volatile double vx;
  while (out.size() < 64) {
    vx = g.uniform(-10, 10);
    double x = vx, s, c;
    sincos(x, &s, &c);
    vx = x;
    double s1 = std::sin(vx);
    vx = x;
    double c1 = std::cos(vx);
    if (s != s1 || c != c1) out.push_back(x);
  }
  return out;
}

// ---------------------------------------------------------------------------------------------- curve encoding
// kind: 0 line (ax1), 1 circle (ax2 r), 2 ellipse (ax2 R r), 3 hyperbola (ax2 R r), 4 parabola (ax2 f),
// 5 bezier (np poles rational [weights]), 6 bspline (deg periodic nk knots mults np poles rational [weights]),
// 7 trimmed (u1 u2 basis)
static void putBS(V &v, const Handle(Geom_BSplineCurve) & c) {
  put(v, (double)c->Degree(), c->IsPeriodic() ? 1.0 : 0.0, (double)c->NbKnots());
  for (int i = 1; i <= c->NbKnots(); ++i) put(v, c->Knot(i));
  for (int i = 1; i <= c->NbKnots(); ++i) put(v, (double)c->Multiplicity(i));
  put(v, (double)c->NbPoles());
  for (int i = 1; i <= c->NbPoles(); ++i) put(v, c->Pole(i));
  put(v, c->IsRational() ? 1.0 : 0.0);
  if (c->IsRational())
    for (int i = 1; i <= c->NbPoles(); ++i) put(v, c->Weight(i));
}
static void putBz(V &v, const Handle(Geom_BezierCurve) & c) {
  put(v, (double)c->NbPoles());
  for (int i = 1; i <= c->NbPoles(); ++i) put(v, c->Pole(i));
  put(v, c->IsRational() ? 1.0 : 0.0);
  if (c->IsRational())
    for (int i = 1; i <= c->NbPoles(); ++i) put(v, c->Weight(i));
}
static void putCurve(V &v, const Handle(Geom_Curve) & c) {
  if (auto l = Handle(Geom_Line)::DownCast(c)) { put(v, 0.0, l->Position()); }
  else if (auto ci = Handle(Geom_Circle)::DownCast(c)) { put(v, 1.0, ci->Position(), ci->Radius()); }
  else if (auto e = Handle(Geom_Ellipse)::DownCast(c)) { put(v, 2.0, e->Position(), e->MajorRadius(), e->MinorRadius()); }
  else if (auto h = Handle(Geom_Hyperbola)::DownCast(c)) { put(v, 3.0, h->Position(), h->MajorRadius(), h->MinorRadius()); }
  else if (auto p = Handle(Geom_Parabola)::DownCast(c)) { put(v, 4.0, p->Position(), p->Focal()); }
  else if (auto bz = Handle(Geom_BezierCurve)::DownCast(c)) { put(v, 5.0); putBz(v, bz); }
  else if (auto bs = Handle(Geom_BSplineCurve)::DownCast(c)) { put(v, 6.0); putBS(v, bs); }
  else if (auto t = Handle(Geom_TrimmedCurve)::DownCast(c)) { put(v, 7.0, t->FirstParameter(), t->LastParameter()); putCurve(v, t->BasisCurve()); }
  else throw Standard_Failure("unknown curve");
}

// ---------------------------------------------------------------------------------------------- generators
static double radius(Rng &r) {
  switch (r.next() % 6) {
    case 0: return r.uniform(1e-6, 1e-3);
    case 1: return r.uniform(1e3, 1e6);
    case 2: return 0.0 + (r.next() % 4 == 0 ? 0.0 : r.uniform(0.1, 1));
    default: return r.uniform(0.1, 100);
  }
}
static Handle(Geom_BSplineCurve) genBS(Rng &r) {
  for (;;) {
    int deg;
    switch (r.next() % 10) {
      case 0: deg = 1; break;
      case 1: deg = 6 + (int)(r.next() % 4); break;
      case 2: deg = (r.next() % 3 == 0) ? 25 : 10 + (int)(r.next() % 10); break;
      default: deg = 2 + (int)(r.next() % 3); break;
    }
    bool periodic = r.next() % 4 == 0;
    int nk = 2 + (int)(r.next() % 6);
    NCollection_Array1<double> knots(1, nk);
    NCollection_Array1<int> mults(1, nk);
    double k = (r.next() % 3 == 0) ? 0.0 : r.uniform(-10, 10);
    double scale = (r.next() % 6 == 0) ? 1e4 : ((r.next() % 6 == 0) ? 1e-3 : 1.0);
    for (int i = 1; i <= nk; ++i) {
      knots(i) = k;
      k += scale * ((r.next() % 5 == 0) ? 1.0 : r.uniform(0.05, 3));
    }
    for (int i = 1; i <= nk; ++i) mults(i) = 1 + (int)(r.next() % deg);
    if (periodic) {
      mults(nk) = mults(1);
    } else if (r.next() % 5 != 0) {
      mults(1) = mults(nk) = deg + 1;
    } else {
      mults(1) = 1 + (int)(r.next() % (deg + 1));
      mults(nk) = 1 + (int)(r.next() % (deg + 1));
    }
    int np = BSplCLib::NbPoles(deg, periodic, mults);
    if (np < 2 || np > 200) continue;
    if (periodic && np < deg + 1) continue;
    NCollection_Array1<gp_Pnt> poles(1, np);
    double ps = (r.next() % 8 == 0) ? 1e5 : 10.0;
    for (int i = 1; i <= np; ++i) poles(i) = gp_Pnt(r.uniform(-ps, ps), r.uniform(-ps, ps), r.uniform(-ps, ps));
    try {
      if (r.next() % 3 == 0) {
        NCollection_Array1<double> w(1, np);
        for (int i = 1; i <= np; ++i) w(i) = r.uniform(0.3, 3);
        Handle(Geom_BSplineCurve) c = new Geom_BSplineCurve(poles, w, knots, mults, deg, periodic);
        if (c->FirstParameter() < c->LastParameter()) return c;
        continue;
      }
      Handle(Geom_BSplineCurve) c = new Geom_BSplineCurve(poles, knots, mults, deg, periodic);
      // Unclamped ends can give First >= Last (OCCT accepts it); such curves are left out.
      if (c->FirstParameter() < c->LastParameter()) return c;
    } catch (const Standard_Failure &) {
      continue;
    }
  }
}
/// A periodic or clamped B-spline: OCCT's modification algorithms index out of their arrays (UB) on some
/// unclamped non-periodic curves, so the modification goldens use only these.
static Handle(Geom_BSplineCurve) genBSmod(Rng &r) {
  for (;;) {
    Handle(Geom_BSplineCurve) c = genBS(r);
    if (c->IsPeriodic() || (c->Multiplicity(1) == c->Degree() + 1 && c->Multiplicity(c->NbKnots()) == c->Degree() + 1)) return c;
  }
}
static Handle(Geom_BezierCurve) genBz(Rng &r) {
  int np = 2 + (int)(r.next() % 8);
  if (r.next() % 10 == 0) np = 20 + (int)(r.next() % 7);
  NCollection_Array1<gp_Pnt> poles(1, np);
  for (int i = 1; i <= np; ++i) poles(i) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
  if (r.next() % 6 == 0) poles(np) = poles(1);
  if (r.next() % 3 == 0) {
    NCollection_Array1<double> w(1, np);
    for (int i = 1; i <= np; ++i) w(i) = r.uniform(0.3, 3);
    return new Geom_BezierCurve(poles, w);
  }
  return new Geom_BezierCurve(poles);
}
static Handle(Geom_Curve) genElem(Rng &r, int kind) {
  switch (kind) {
    case 0: return new Geom_Line(ax1(r));
    case 1: return new Geom_Circle(ax2(r), radius(r));
    case 2: { double a = radius(r), b = radius(r); if (a < b) std::swap(a, b); return new Geom_Ellipse(ax2(r), a, b); }
    case 3: return new Geom_Hyperbola(ax2(r), radius(r), radius(r));
    default: return new Geom_Parabola(ax2(r), radius(r));
  }
}
static Handle(Geom_Curve) genAny(Rng &r) {
  int k = (int)(r.next() % 9);
  if (k <= 4) return genElem(r, k);
  if (k == 5) return genBz(r);
  if (k <= 7) return genBS(r);
  // trimmed of anything above
  Handle(Geom_Curve) b = genAny(r);
  double f = b->FirstParameter(), l = b->LastParameter();
  if (Precision::IsInfinite(f)) f = -20;
  if (Precision::IsInfinite(l)) l = 20;
  for (;;) {
    double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
    if (b->IsPeriodic() && r.next() % 3 == 0) { u1 = r.uniform(-20, 20); u2 = u1 + r.uniform(-8, 8); }
    if (u1 == u2) continue;
    try {
      return new Geom_TrimmedCurve(b, u1, u2, r.next() % 4 != 0, r.next() % 3 != 0);
    } catch (const Standard_Failure &) {
      continue;
    }
  }
}
/// A parameter for curve c: bounds, knots, inside, near knots, outside (periodic wrap), sincos-sensitive.
static double paramFor(Rng &r, const Handle(Geom_Curve) & c) {
  static const std::vector<double> sens = sincosSensitive();
  double f = c->FirstParameter(), l = c->LastParameter();
  bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
  Handle(Geom_BSplineCurve) bs = Handle(Geom_BSplineCurve)::DownCast(c);
  switch (r.next() % 10) {
    case 0: return inf ? r.uniform(-1e3, 1e3) : f;
    case 1: return inf ? 0.0 : l;
    case 2: if (bs) return bs->Knot(1 + (int)(r.next() % bs->NbKnots())); return sens[r.next() % sens.size()];
    case 3: if (bs) return bs->Knot(1 + (int)(r.next() % bs->NbKnots())) + (r.next() % 2 ? 1e-12 : -1e-12); return sens[r.next() % sens.size()];
    case 4: if (inf) return r.uniform(-10, 10); return r.uniform(f - 2 * (l - f), l + 2 * (l - f));
    case 5: if (inf) return sens[r.next() % sens.size()]; return r.uniform(f - 0.01 * (l - f), l + 0.01 * (l - f));
    default: if (inf) return r.uniform(-10, 10); return r.uniform(f, l);
  }
}

static V evalAll(const Handle(Geom_Curve) & c, double u) {
  V o;
  gp_Pnt P; gp_Vec V1, V2, V3;
  put(o, c->Value(u));
  c->D1(u, P, V1); put(o, P, V1);
  c->D2(u, P, V1, V2); put(o, P, V1, V2);
  c->D3(u, P, V1, V2, V3); put(o, P, V1, V2, V3);
  for (int n = 1; n <= 4; ++n) put(o, c->DN(u, n));
  return o;
}

int main() {
  Writer w("geom_curve");
  Rng r(0x6E0C);
  // Evaluation of every kind: 4 parameters per curve.
  for (int i = 0; i < 900; ++i) {
    Handle(Geom_Curve) c = (i < 300) ? genElem(r, i % 5) : genAny(r);
    V a; putCurve(a, c);
    double us[4];
    for (double &u : us) { u = paramFor(r, c); put(a, u); }
    w("eval", a, [&] { V o; for (double u : us) { V e = evalAll(c, u); o.insert(o.end(), e.begin(), e.end()); } return o; });
  }
  // DN with N < 1 raises Geom_UndefinedDerivative.
  for (int i = 0; i < 40; ++i) {
    Handle(Geom_Curve) c = genAny(r);
    V a; putCurve(a, c); double u = paramFor(r, c); int n = -(int)(r.next() % 2); put(a, u, (double)n);
    w("dn_bad", a, [&] { return vals(c->DN(u, n)); });
  }
  // Properties.
  for (int i = 0; i < 500; ++i) {
    Handle(Geom_Curve) c = genAny(r);
    V a; putCurve(a, c); double u = paramFor(r, c); put(a, u);
    w("props", a, [&] {
      V o;
      put(o, c->FirstParameter(), c->LastParameter(), c->IsClosed() ? 1.0 : 0.0, c->IsPeriodic() ? 1.0 : 0.0);
      put(o, c->IsPeriodic() ? c->Period() : 0.0);
      put(o, (double)c->Continuity());
      for (int n = 0; n <= 5; ++n) put(o, c->IsCN(n) ? 1.0 : 0.0);
      put(o, c->ReversedParameter(u));
      return o;
    });
  }
  // Reverse: the reversed curve's bounds and evaluation at the reversed parameter.
  for (int i = 0; i < 600; ++i) {
    Handle(Geom_Curve) c = genAny(r);
    V a; putCurve(a, c); double u = paramFor(r, c); put(a, u);
    w("reverse", a, [&] {
      Handle(Geom_Curve) rc = c->Reversed();
      double ru = c->ReversedParameter(u);
      V o; put(o, rc->FirstParameter(), rc->LastParameter(), ru);
      V e = evalAll(rc, ru); o.insert(o.end(), e.begin(), e.end());
      return o;
    });
  }
  // Transform: the transformed curve's bounds, evaluation at the transformed parameter, parametric scale.
  for (int i = 0; i < 600; ++i) {
    Handle(Geom_Curve) c = genAny(r);
    gp_Trsf t = trsf(r);
    V a; putCurve(a, c); double u = paramFor(r, c); put(a, u); put(a, t);
    w("transform", a, [&] {
      double tu = c->TransformedParameter(u, t), pt = c->ParametricTransformation(t);
      Handle(Geom_Curve) tc = Handle(Geom_Curve)::DownCast(c->Transformed(t));
      V o; put(o, tu, pt, tc->FirstParameter(), tc->LastParameter());
      V e = evalAll(tc, tu); o.insert(o.end(), e.begin(), e.end());
      putCurve(o, tc);
      return o;
    });
  }
  // Trimmed curve construction (U1 == U2 and out-of-range raise).
  for (int i = 0; i < 400; ++i) {
    Handle(Geom_Curve) b = genAny(r);
    double f = b->FirstParameter(), l = b->LastParameter();
    if (Precision::IsInfinite(f)) f = -50;
    if (Precision::IsInfinite(l)) l = 50;
    double u1 = r.uniform(f - 1, l + 1), u2 = r.uniform(f - 1, l + 1);
    if (r.next() % 10 == 0) u2 = u1;
    if (r.next() % 5 == 0) { u1 = f; u2 = l; }
    if (b->IsPeriodic() && r.next() % 3 == 0) { u1 = r.uniform(-30, 30); u2 = u1 + r.uniform(-20, 20); }
    bool sense = r.next() % 3 != 0, adj = r.next() % 3 != 0;
    V a; putCurve(a, b); put(a, u1, u2, sense ? 1.0 : 0.0, adj ? 1.0 : 0.0);
    w("trim_new", a, [&] {
      Handle(Geom_TrimmedCurve) t = new Geom_TrimmedCurve(b, u1, u2, sense, adj);
      V o; put(o, t->FirstParameter(), t->LastParameter(), t->IsClosed() ? 1.0 : 0.0, t->IsPeriodic() ? 1.0 : 0.0);
      put(o, t->StartPoint(), t->EndPoint());
      putCurve(o, t->BasisCurve());
      return o;
    });
  }
  // BSpline construction checks.
  for (int i = 0; i < 300; ++i) {
    Handle(Geom_BSplineCurve) c = genBS(r);
    int nk = c->NbKnots(), np = c->NbPoles(), deg = c->Degree();
    NCollection_Array1<double> knots(1, nk); c->Knots(knots);
    NCollection_Array1<int> mults(1, nk); c->Multiplicities(mults);
    NCollection_Array1<gp_Pnt> poles(1, np); c->Poles(poles);
    NCollection_Array1<double> wts(1, np); c->Weights(wts);
    bool periodic = c->IsPeriodic(), rat = c->IsRational() || r.next() % 2;
    bool check = r.next() % 4 != 0;
    switch (r.next() % 8) {
      case 0: deg = (r.next() % 2) ? 0 : 26; break;
      case 1: if (nk > 2) knots(2) = knots(1); break;
      case 2: if (nk > 2) knots(2) = knots(1) + 1e-17; break;
      case 3: mults(nk) = mults(nk) + 1; break;
      case 4: periodic = !periodic; break;
      case 5: wts(1) = (r.next() % 2) ? 0.0 : -1.0; rat = true; break;
      case 6: for (int k = 1; k <= np; ++k) wts(k) = 2.0; rat = true; break;
      default: break;
    }
    V a; put(a, (double)deg, periodic ? 1.0 : 0.0, (double)nk);
    for (int k = 1; k <= nk; ++k) put(a, knots(k));
    for (int k = 1; k <= nk; ++k) put(a, (double)mults(k));
    put(a, (double)np);
    for (int k = 1; k <= np; ++k) put(a, poles(k));
    put(a, rat ? 1.0 : 0.0, check ? 1.0 : 0.0);
    for (int k = 1; k <= np; ++k) put(a, wts(k));
    w("bs_new", a, [&] {
      Handle(Geom_BSplineCurve) n = rat ? new Geom_BSplineCurve(poles, wts, knots, mults, deg, periodic, check)
                                        : new Geom_BSplineCurve(poles, knots, mults, deg, periodic);
      V o; putBS(o, n);
      put(o, n->FirstParameter(), n->LastParameter(), (double)n->Continuity(), (double)n->KnotDistribution());
      for (int k = 1; k <= n->KnotSequence().Length(); ++k) put(o, n->KnotSequence()(k));
      put(o, n->StartPoint(), n->EndPoint(), n->IsClosed() ? 1.0 : 0.0);
      put(o, (double)n->FirstUKnotIndex(), (double)n->LastUKnotIndex());
      return o;
    });
  }
  // BSpline modifications: the curve after the op (definition, then a few values).
  const char *mods[] = {"bs_insert_knot", "bs_remove_knot", "bs_increase_degree", "bs_segment", "bs_set_periodic",
                        "bs_set_not_periodic", "bs_set_origin", "bs_set_origin_u", "bs_set_knot", "bs_set_weight",
                        "bs_increase_mult", "bs_resolution", "bs_locate_u", "bs_local_d", "bs_is_g1", "bs_set_pole"};
  for (int i = 0; i < 16 * 60; ++i) {
    std::string op = mods[i % 16];
    Handle(Geom_BSplineCurve) c = genBSmod(r);
    double f = c->FirstParameter(), l = c->LastParameter();
    V a; putBS(a, c);
    double x1 = r.uniform(f, l), x2 = r.uniform(f, l), tol = (r.next() % 2) ? 1e-3 : 1e-9;
    int i1 = 1 + (int)(r.next() % c->NbKnots()), m = (int)(r.next() % (c->Degree() + 2));
    int ip = 1 + (int)(r.next() % c->NbPoles());
    if (r.next() % 4 == 0) x1 = c->Knot(i1);
    put(a, x1, x2, tol, (double)i1, (double)m, (double)ip);
    double us[3] = {r.uniform(f, l), f, l};
    put(a, us[0]);
    auto tail = [&](const Handle(Geom_BSplineCurve) & n) {
      V o; putBS(o, n);
      put(o, n->FirstParameter(), n->LastParameter(), (double)n->Continuity());
      for (double u : us) { double uu = std::max(n->FirstParameter(), std::min(n->LastParameter(), u)); put(o, uu, n->Value(uu)); gp_Pnt P; gp_Vec V1; n->D1(uu, P, V1); put(o, V1); }
      return o;
    };
    w(op, a, [&]() -> V {
      Handle(Geom_BSplineCurve) n = Handle(Geom_BSplineCurve)::DownCast(c->Copy());
      if (op == "bs_insert_knot") { n->InsertKnot(x1, 1 + (int)(m % n->Degree()), tol, ip % 2 == 0); return tail(n); }
      if (op == "bs_remove_knot") { V o; bool ok = n->RemoveKnot(i1, m % (n->Degree() + 1), tol * 1e3); put(o, ok ? 1.0 : 0.0); V t = tail(n); o.insert(o.end(), t.begin(), t.end()); return o; }
      if (op == "bs_increase_degree") { n->IncreaseDegree(std::min(25, n->Degree() + m)); return tail(n); }
      if (op == "bs_segment") {
        // A tolerance wider than the knot spans makes OCCT index out of its arrays (UB): keep it small.
        double a1 = std::min(x1, x2), a2 = std::max(x1, x2), stol = std::min(tol, (l - f) * 1e-6);
        if (a2 - a1 < (l - f) * 1e-3) { a1 = f + (l - f) * 0.25; a2 = f + (l - f) * 0.75; }
        if (n->IsPeriodic() && ip % 2) { a1 = x1 - (l - f) * 0.7; a2 = a1 + (l - f) * 0.5; }
        n->Segment(a1, a2, stol);
        return tail(n);
      }
      if (op == "bs_set_periodic") { n->SetPeriodic(); return tail(n); }
      if (op == "bs_set_not_periodic") { n->SetNotPeriodic(); return tail(n); }
      if (op == "bs_set_origin") { n->SetOrigin(i1); return tail(n); }
      if (op == "bs_set_origin_u") { n->SetOrigin(x1 + (ip % 3) * (l - f), tol); return tail(n); }
      if (op == "bs_set_knot") { double k = n->Knot(i1) + (x2 - x1) * 0.01; n->SetKnot(i1, k); return tail(n); }
      if (op == "bs_set_weight") { n->SetWeight(ip, (m % 3 == 0) ? 1.0 : 0.5 + x2 - std::floor(x2)); return tail(n); }
      if (op == "bs_increase_mult") { n->IncreaseMultiplicity(i1, std::min(n->Degree(), n->Multiplicity(i1) + m % 3)); return tail(n); }
      if (op == "bs_resolution") { double res; n->Resolution(tol, res); return vals(res); }
      if (op == "bs_locate_u") { V o; for (int rep = 0; rep < 2; ++rep) { int a1, a2; n->LocateU(x1, tol, a1, a2, rep == 1); put(o, (double)a1, (double)a2); int b1, b2; n->LocateU(n->Knot(i1), tol, b1, b2, rep == 1); put(o, (double)b1, (double)b2); } return o; }
      if (op == "bs_local_d") {
        int k1 = std::max(1, i1 - 1), k2 = std::min(n->NbKnots(), k1 + 1 + m % 3);
        V o; gp_Pnt P; gp_Vec V1, V2, V3;
        put(o, n->LocalValue(x1, k1, k2));
        n->LocalD1(x1, k1, k2, P, V1); put(o, P, V1);
        n->LocalD2(x1, k1, k2, P, V1, V2); put(o, P, V1, V2);
        n->LocalD3(x1, k1, k2, P, V1, V2, V3); put(o, P, V1, V2, V3);
        put(o, n->LocalDN(x1, k1, k2, 1 + m % 3), (double)k1, (double)k2);
        return o;
      }
      if (op == "bs_is_g1") { return vals(n->IsG1(x1, x2, tol * 1e3) ? 1.0 : 0.0, n->IsG1(f, l, 1e-3) ? 1.0 : 0.0); }
      if (op == "bs_set_pole") { n->SetPole(ip, gp_Pnt(x1, x2, tol)); return tail(n); }
      return V();
    });
  }
  // Bezier modifications.
  const char *bmods[] = {"bz_increase", "bz_insert_after", "bz_insert_before", "bz_remove", "bz_segment", "bz_set_weight",
                         "bz_set_pole", "bz_resolution"};
  for (int i = 0; i < 8 * 60; ++i) {
    std::string op = bmods[i % 8];
    Handle(Geom_BezierCurve) c = genBz(r);
    V a; putBz(a, c);
    double x1 = r.uniform(-0.2, 1.2), x2 = r.uniform(0, 1);
    int ip = (int)(r.next() % (c->NbPoles() + 2)), m = (int)(r.next() % 6);
    double wt = (r.next() % 3 == 0) ? 1.0 : r.uniform(0.2, 3);
    gp_Pnt P = pnt(r);
    put(a, x1, x2, (double)ip, (double)m, wt, P);
    auto tail = [&](const Handle(Geom_BezierCurve) & n) {
      V o; putBz(o, n); put(o, n->IsClosed() ? 1.0 : 0.0);
      for (double u : {0.0, 0.3, 1.0}) put(o, n->Value(u));
      return o;
    };
    w(op, a, [&]() -> V {
      Handle(Geom_BezierCurve) n = Handle(Geom_BezierCurve)::DownCast(c->Copy());
      if (op == "bz_increase") { n->Increase(std::min(26, n->Degree() + m)); return tail(n); }
      if (op == "bz_insert_after") { n->InsertPoleAfter(ip, P, wt); return tail(n); }
      if (op == "bz_insert_before") { n->InsertPoleBefore(ip, P, wt); return tail(n); }
      if (op == "bz_remove") { n->RemovePole(ip); return tail(n); }
      if (op == "bz_segment") { n->Segment(x1, x2); return tail(n); }
      if (op == "bz_set_weight") { n->SetWeight(ip, m == 0 ? 0.0 : wt); return tail(n); }
      if (op == "bz_set_pole") { n->SetPole(ip, P, wt); return tail(n); }
      if (op == "bz_resolution") { double res; n->Resolution(x2, res); return vals(res); }
      return V();
    });
  }
  return 0;
}
