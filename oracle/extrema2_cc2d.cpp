// Oracle for occt-extrema2 curve/curve in 2D: Extrema_ExtCC2d (Extrema_ExtElC2d for every elementary pair OCCT
// has a closed form for, Extrema_ECC2d = Extrema_GGenExtCC with math_GlobOptMin for the rest), its evaluation
// count, Geom2dAPI_ExtremaCurveCurve, and the 2D point/curve extrema it builds on: Extrema_ExtPC2d and
// Extrema_LocateExtPC2d.
//
// A case is {"kind":k,"c1":[curve],"c2":[curve],"b":[f1,l1,f2,l2],"recs":[...]} with curves in geom2d_common.hxx's
// description and "b" the bounds the adaptors are loaded with (Geom2dAdaptor_Curve(C, f, l)).
// Records ({"k", "i", "a", "v", "x"}; "x" lists the queries OCCT threw in):
//   "cc"   a = [u1,u2,v1,v2,tol1,tol2]  Extrema_ExtCC2d(A1, A2, u1, u2, v1, v2, tol1, tol2): done, parallel, n,
//          (sq)*, then (u1, P1, u2, P2)* and TrimmedSquareDistances when done
//   "ccn"  same on adaptors counting EvalD0/D1/D2/DN: total, done, D0, D1, D2, DN, [n]
//   "api"  a = [u1,u2,v1,v2]  Geom2dAPI_ExtremaCurveCurve(C1, C2, u1, u2, v1, v2): n, then (distance, u1, u2, P1,
//          P2)*, lower distance, its parameters and nearest points
//   "pc"   i = [curve], a = [px,py,uinf,usup]  Extrema_ExtPC2d(P, A, uinf, usup): done, n, (sq, ismin, u, P)*,
//          TrimmedSquareDistances
//   "loc"  i = [curve], a = [px,py,u0,umin,usup,tolf]  Extrema_LocateExtPC2d(P, A, U0, Umin, Usup, TolF): done,
//          sq, ismin, u, P
#include "oracle.hxx"
#include "geom2d_common.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Extrema_ExtCC2d.hxx>
#include <Extrema_ExtPC2d.hxx>
#include <Extrema_LocateExtPC2d.hxx>
#include <Extrema_POnCurv2d.hxx>
#include <Geom2dAPI_ExtremaCurveCurve.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dConvert.hxx>
#include <Standard_Failure.hxx>

using gpo::put;
using gpo::V;
using oracle::Rng;

namespace {
std::string iarr(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}
struct Rec {
  V v;
  std::vector<int> x;
  int id = 0;
  template <class F> void q(F &&f) {
    V tmp;
    int me = id++;
    try {
      f(tmp);
    } catch (const Standard_Failure &) {
      x.push_back(me);
      return;
    }
    v.insert(v.end(), tmp.begin(), tmp.end());
  }
  std::string json(const char *kind, const std::vector<int> &ints, const V &a) const {
    return std::string("{\"k\":\"") + kind + "\",\"i\":" + iarr(ints) + ",\"a\":" + oracle::arr(a) +
           ",\"v\":" + oracle::arr(v) + ",\"x\":" + iarr(x) + "}";
  }
};

/// A Geom2dAdaptor_Curve that counts its evaluations.
class Count2d : public Adaptor2d_Curve2d {
public:
  explicit Count2d(const Geom2dAdaptor_Curve &c) : myC(c) {}
  mutable long n = 0, k0 = 0, k1 = 0, k2 = 0, kn = 0;
  double FirstParameter() const override { return myC.FirstParameter(); }
  double LastParameter() const override { return myC.LastParameter(); }
  GeomAbs_Shape Continuity() const override { return myC.Continuity(); }
  int NbIntervals(const GeomAbs_Shape S) const override { return myC.NbIntervals(S); }
  void Intervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { myC.Intervals(T, S); }
  bool IsClosed() const override { return myC.IsClosed(); }
  bool IsPeriodic() const override { return myC.IsPeriodic(); }
  double Period() const override { return myC.Period(); }
  double Resolution(const double R) const override { return myC.Resolution(R); }
  GeomAbs_CurveType GetType() const override { return myC.GetType(); }
  gp_Lin2d Line() const override { return myC.Line(); }
  gp_Circ2d Circle() const override { return myC.Circle(); }
  gp_Elips2d Ellipse() const override { return myC.Ellipse(); }
  gp_Hypr2d Hyperbola() const override { return myC.Hyperbola(); }
  gp_Parab2d Parabola() const override { return myC.Parabola(); }
  int Degree() const override { return myC.Degree(); }
  bool IsRational() const override { return myC.IsRational(); }
  int NbPoles() const override { return myC.NbPoles(); }
  int NbKnots() const override { return myC.NbKnots(); }
  int NbSamples() const override { return myC.NbSamples(); }
  occ::handle<Geom2d_BezierCurve> Bezier() const override { return myC.Bezier(); }
  occ::handle<Geom2d_BSplineCurve> BSpline() const override { return myC.BSpline(); }
  // Adaptor2d_Curve2d's EvalD* call these (its Value/D0.. throw NotImplemented in the base class).
  gp_Pnt2d Value(const double u) const override { ++n; ++k0; return myC.Value(u); }
  void D0(const double u, gp_Pnt2d &p) const override { ++n; ++k0; myC.D0(u, p); }
  void D1(const double u, gp_Pnt2d &p, gp_Vec2d &v) const override { ++n; ++k1; myC.D1(u, p, v); }
  void D2(const double u, gp_Pnt2d &p, gp_Vec2d &v, gp_Vec2d &w) const override { ++n; ++k2; myC.D2(u, p, v, w); }
  void D3(const double u, gp_Pnt2d &p, gp_Vec2d &v, gp_Vec2d &w, gp_Vec2d &x) const override { ++n; myC.D3(u, p, v, w, x); }
  gp_Vec2d DN(const double u, const int k) const override { ++n; ++kn; return myC.DN(u, k); }

private:
  Geom2dAdaptor_Curve myC;
};

// ------------------------------------------------------------------------------------------------- curve makers
// Each maker appends the geom2d_common.hxx description of the curve it returns.
occ::handle<Geom2d_Curve> line(V &e, const gp_Pnt2d &p, const gp_Dir2d &d) {
  gp_Ax2d a(p, d);
  put(e, 0.0, a);
  return new Geom2d_Line(a);
}
occ::handle<Geom2d_Curve> circle(V &e, const gp_Ax22d &a, double r) {
  put(e, 1.0, a, r);
  return new Geom2d_Circle(a, r);
}
occ::handle<Geom2d_Curve> ellipse(V &e, const gp_Ax22d &a, double M, double m) {
  put(e, 2.0, a, M, m);
  return new Geom2d_Ellipse(a, M, m);
}
occ::handle<Geom2d_Curve> hyperbola(V &e, const gp_Ax22d &a, double M, double m) {
  put(e, 3.0, a, M, m);
  return new Geom2d_Hyperbola(a, M, m);
}
occ::handle<Geom2d_Curve> parabola(V &e, const gp_Ax22d &a, double f) {
  put(e, 4.0, a, f);
  return new Geom2d_Parabola(a, f);
}
occ::handle<Geom2d_Curve> bspl(V &e, const gpo::BSplDesc &d) {
  gpo::put_bspl(e, d);
  return gpo::make_bspl(d);
}
/// Encodes an existing B-spline (from a conversion) as a description.
occ::handle<Geom2d_Curve> encBS(V &e, const occ::handle<Geom2d_BSplineCurve> &b) {
  gpo::BSplDesc d;
  for (int i = 1; i <= b->NbPoles(); ++i) d.poles.push_back(b->Pole(i));
  d.rational = b->IsRational();
  for (int i = 1; i <= b->NbPoles(); ++i) d.weights.push_back(b->Weight(i));
  for (int i = 1; i <= b->NbKnots(); ++i) { d.knots.push_back(b->Knot(i)); d.mults.push_back(b->Multiplicity(i)); }
  d.degree = b->Degree();
  d.periodic = b->IsPeriodic();
  return bspl(e, d);
}

double sz(Rng &r) { return r.next() % 5 == 0 ? r.uniform(0.01, 0.5) : r.uniform(0.5, 30); }
gp_Pnt2d p2(Rng &r, double s = 20) { return gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)); }
gp_Dir2d d2(Rng &r) {
  if (r.next() % 6 == 0) {
    static const gp_Dir2d s[4] = {gp_Dir2d(1, 0), gp_Dir2d(0, 1), gp_Dir2d(-1, 0), gp_Dir2d(0, -1)};
    return s[r.next() % 4];
  }
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1);
    if (x * x + y * y > 1e-3) return gp_Dir2d(x, y);
  }
}
gp_Ax22d a22(Rng &r, double s = 20) { return gp_Ax22d(p2(r, s), d2(r), r.next() % 3 != 0); }

/// A non-periodic or periodic B-spline of moderate size (degree 1..5) around the origin.
gpo::BSplDesc bdesc(Rng &r, bool allowPeriodic = true, double s = 15) {
  for (;;) {
    gpo::BSplDesc d = gpo::bspl_desc(r, 5);
    if (!allowPeriodic && d.periodic) continue;
    for (auto &p : d.poles) p = p2(r, s);
    // Distinct knots far enough apart for a sane parameterisation.
    for (size_t i = 1; i < d.knots.size(); ++i)
      if (d.knots[i] - d.knots[i - 1] < 0.05) d.knots[i] = d.knots[i - 1] + 0.05;
    return d;
  }
}
occ::handle<Geom2d_Curve> bezier(Rng &r, V &e, double s = 15) {
  int n = 2 + (int)(r.next() % 7);
  bool rat = r.next() % 2 == 0;
  NCollection_Array1<gp_Pnt2d> p(1, n);
  NCollection_Array1<double> w(1, n);
  for (int i = 1; i <= n; ++i) p(i) = p2(r, s);
  for (int i = 1; i <= n; ++i) w(i) = r.uniform(0.3, 3);
  put(e, 5.0, (double)n);
  for (int i = 1; i <= n; ++i) put(e, p(i));
  put(e, rat ? 1.0 : 0.0);
  if (rat) { for (int i = 1; i <= n; ++i) put(e, w(i)); return new Geom2d_BezierCurve(p, w); }
  return new Geom2d_BezierCurve(p);
}

/// Bounds for the adaptor of a curve: hyperbolas and parabolas always finite (OCCT's Extrema_ECC2d never returns
/// on an untrimmed hyperbola), lines finite unless `inf`.
void bounds(Rng &r, const occ::handle<Geom2d_Curve> &c, double &f, double &l, bool inf) {
  f = c->FirstParameter();
  l = c->LastParameter();
  bool hyp = !occ::down_cast<Geom2d_Hyperbola>(c).IsNull();
  bool per = c->IsPeriodic();
  if (Precision::IsInfinite(f) || Precision::IsInfinite(l)) {
    if (inf && !hyp && occ::down_cast<Geom2d_Parabola>(c).IsNull()) return;
    double a = hyp ? r.uniform(-2.5, 0.5) : r.uniform(-25, 5), b = a + (hyp ? r.uniform(0.2, 3) : r.uniform(0.5, 30));
    f = a; l = b;
    return;
  }
  if (per && r.next() % 3 == 0) {
    double a = r.uniform(-4, 4);
    f = a; l = a + r.uniform(0.3, l - c->FirstParameter());
    return;
  }
  if (r.next() % 3 == 0) {
    double a = r.uniform(f, l), b = r.uniform(f, l);
    if (b < a) std::swap(a, b);
    if (b - a > 1e-2) { f = a; l = b; }
  }
}

struct Pair {
  occ::handle<Geom2d_Curve> c1, c2;
  V e1, e2;
  bool inf = false;   // lines may stay infinite (only closed-form pairs)
};

void swapPair(Pair &P) { std::swap(P.c1, P.c2); std::swap(P.e1, P.e2); }

Pair make(Rng &r, int kind) {
  Pair P;
  switch (kind) {
    case 0: { // line / line
      gp_Pnt2d o = p2(r);
      gp_Dir2d d = d2(r);
      P.c1 = line(P.e1, o, d);
      gp_Dir2d n(-d.Y(), d.X());
      double off = r.next() % 4 == 0 ? 0.0 : r.uniform(1e-4, 20);
      switch (r.next() % 6) {
        case 0: P.c2 = line(P.e2, o.Translated(gp_Vec2d(n) * off + gp_Vec2d(d) * r.uniform(-10, 10)), d); break;
        case 1: P.c2 = line(P.e2, o.Translated(gp_Vec2d(n) * off), d.Reversed()); break;
        case 2: { // nearly parallel, around Precision::Angular (1e-12)
          static const double t[] = {1e-14, 5e-13, 9.9e-13, 1.01e-12, 2e-12, 1e-10, 1e-7};
          double a = t[r.next() % 7];
          gp_Dir2d dd(gp_Vec2d(d) + gp_Vec2d(n) * a);
          P.c2 = line(P.e2, o.Translated(gp_Vec2d(n) * off), r.next() % 2 ? dd : dd.Reversed());
          break;
        }
        case 3: P.c2 = line(P.e2, o.Translated(gp_Vec2d(d) * r.uniform(-10, 10)), d2(r)); break;
        default: P.c2 = line(P.e2, p2(r), d2(r)); break;
      }
      P.inf = true;
      break;
    }
    case 1: { // line / circle, either order
      gp_Ax22d a = a22(r);
      double R = sz(r);
      P.c2 = circle(P.e2, a, R);
      gp_Pnt2d c = a.Location();
      gp_Dir2d d = d2(r), n(-d.Y(), d.X());
      switch (r.next() % 5) {
        case 0: P.c1 = line(P.e1, c.Translated(gp_Vec2d(d) * r.uniform(-5, 5)), d); break;              // through the centre
        case 1: P.c1 = line(P.e1, c.Translated(gp_Vec2d(n) * R), d); break;                              // tangent
        case 2: P.c1 = line(P.e1, c.Translated(gp_Vec2d(n) * R * r.uniform(0, 0.99)), d); break;         // secant
        case 3: P.c1 = line(P.e1, c.Translated(gp_Vec2d(n) * R * r.uniform(1.01, 5)), d); break;         // apart
        default: P.c1 = line(P.e1, p2(r), d2(r)); break;
      }
      if (r.next() % 2) swapPair(P);
      P.inf = true;
      break;
    }
    case 2: { // line / ellipse, hyperbola, parabola, either order
      gp_Ax22d a = a22(r);
      double M = sz(r), m = M * r.uniform(0.1, 1);
      int t = (int)(r.next() % 3);
      if (t == 0) P.c2 = ellipse(P.e2, a, M, m);
      else if (t == 1) P.c2 = hyperbola(P.e2, a, M, m);
      else P.c2 = parabola(P.e2, a, sz(r));
      gp_Dir2d x = a.XDirection(), y = a.YDirection();
      gp_Dir2d d;
      switch (r.next() % 6) {
        case 0: d = x; break;                                       // along the major / mirror axis (Dy = 0)
        case 1: d = y; break;
        case 2: d = gp_Dir2d(gp_Vec2d(x) * M + gp_Vec2d(y) * m); break; // along a hyperbola asymptote
        case 3: d = gp_Dir2d(gp_Vec2d(x) * M - gp_Vec2d(y) * m); break;
        default: d = d2(r);
      }
      gp_Pnt2d o = r.next() % 3 == 0 ? a.Location() : p2(r);
      P.c1 = line(P.e1, o, d);
      if (r.next() % 2) swapPair(P);
      P.inf = true;
      break;
    }
    case 3: { // circle / circle
      gp_Ax22d a = a22(r);
      double r1 = sz(r), r2 = sz(r);
      gp_Ax22d b = a;
      int v = (int)(r.next() % 6);
      if (v <= 1) { // concentric (a tiny offset in v == 1, under SquareConfusion)
        if (r.next() % 3 == 0) r2 = r1;
        b = gp_Ax22d(a.Location().Translated(gp_Vec2d(v == 1 ? 3e-8 : 0, 0)), d2(r), r.next() % 2);
      } else {
        gp_Dir2d x = d2(r);
        double d;
        switch (v) {
          case 2: d = r.uniform(std::abs(r1 - r2) * 1.01 + 1e-9, (r1 + r2) * 0.99); break;
          case 3: d = r.next() % 2 ? r1 + r2 : std::abs(r1 - r2); break;
          case 4: d = std::abs(r1 - r2) * r.uniform(0.01, 0.9); break;
          default: d = (r1 + r2) * r.uniform(1.1, 5); break;
        }
        b = gp_Ax22d(a.Location().Translated(gp_Vec2d(x) * d), d2(r), r.next() % 2);
      }
      P.c1 = circle(P.e1, a, r1);
      P.c2 = circle(P.e2, b, r2);
      break;
    }
    case 4: { // circle / ellipse, hyperbola, parabola, either order
      gp_Ax22d a = a22(r);
      double M = sz(r), m = M * r.uniform(0.1, 1);
      int t = (int)(r.next() % 3);
      if (t == 0) P.c2 = ellipse(P.e2, a, M, m);
      else if (t == 1) P.c2 = hyperbola(P.e2, a, M, m);
      else P.c2 = parabola(P.e2, a, sz(r));
      gp_Pnt2d c;
      switch (r.next() % 4) {
        case 0: c = a.Location(); break;                                                 // concentric (many equal minima)
        case 1: c = a.Location().Translated(gp_Vec2d(a.XDirection()) * r.uniform(-M, M)); break; // on the major axis
        case 2: c = a.Location().Translated(gp_Vec2d(a.YDirection()) * r.uniform(-M, M)); break;
        default: c = p2(r);
      }
      P.c1 = circle(P.e1, gp_Ax22d(c, d2(r), r.next() % 2), sz(r));
      if (r.next() % 2) swapPair(P);
      break;
    }
    case 5: { // Extrema_ECC2d: conic/conic without a closed form, conics against free-form, free-form pairs
      auto pick = [&](V &e) -> occ::handle<Geom2d_Curve> {
        switch (r.next() % 6) {
          case 0: return ellipse(e, a22(r), sz(r) + 1, sz(r) * 0.5 + 0.2);
          case 1: return hyperbola(e, a22(r), sz(r), sz(r));
          case 2: return parabola(e, a22(r), sz(r));
          case 3: return bezier(r, e);
          default: return bspl(e, bdesc(r));
        }
      };
      P.c1 = pick(P.e1);
      if (r.next() % 3 == 0) {
        switch (r.next() % 3) {
          case 0: P.c2 = line(P.e2, p2(r), d2(r)); break;
          case 1: P.c2 = circle(P.e2, a22(r), sz(r)); break;
          default: P.c2 = pick(P.e2);
        }
      } else P.c2 = pick(P.e2);
      if (r.next() % 2) swapPair(P);
      break;
    }
    case 6: { // parallel and coincident curves
      int v = (int)(r.next() % 5);
      gpo::BSplDesc d = bdesc(r, false);
      P.c1 = bspl(P.e1, d);
      if (v == 0) { P.c2 = bspl(P.e2, d); }                                          // the same curve
      else if (v == 1) { V b = P.e1; double off = r.uniform(-3, 3); put(P.e2, 8.0, off); P.e2 = gpo::cat(P.e2, b); P.c2 = new Geom2d_OffsetCurve(P.c1, off); }
      else if (v == 2) { P.c2 = encBS(P.e2, occ::down_cast<Geom2d_BSplineCurve>(P.c1->Reversed())); }
      else { // a circle and a B-spline copy of a concentric circle (radius equal or not), or of an arc of it
        P.e1.clear();
        gp_Ax22d a = a22(r);
        double R = sz(r) + 0.5;
        P.c1 = circle(P.e1, a, R);
        double R2 = v == 3 ? R : R + r.uniform(0.1, 3);
        occ::handle<Geom2d_Circle> c2 = new Geom2d_Circle(gp_Ax22d(a.Location(), a.XDirection(), a.YDirection()), R2);
        occ::handle<Geom2d_Curve> t = new Geom2d_TrimmedCurve(c2, 0, r.next() % 2 ? r.uniform(1, 6) : 2 * M_PI);
        P.c2 = encBS(P.e2, Geom2dConvert::CurveToBSplineCurve(t));
      }
      if (r.next() % 2) swapPair(P);
      break;
    }
    default: { // length rebalancing and closed curves
      int v = (int)(r.next() % 3);
      if (v == 0) { // a tiny Bezier against a long B-spline
        P.c1 = bspl(P.e1, bdesc(r, true, 40));
        P.c2 = bezier(r, P.e2, r.uniform(1e-3, 0.05));
      } else if (v == 1) { // a periodic B-spline (one closed interval) against a conic or a B-spline
        gpo::BSplDesc d;
        do { d = bdesc(r); } while (!d.periodic);
        P.c1 = bspl(P.e1, d);
        P.c2 = r.next() % 2 ? ellipse(P.e2, a22(r, 3), sz(r) + 1, 1) : bspl(P.e2, bdesc(r));
      } else { // a zigzag B-spline against a line through its middle: many near-equal minima
        int n = 6 + (int)(r.next() % 6);
        gpo::BSplDesc d;
        d.degree = 2 + (int)(r.next() % 2);
        d.periodic = false;
        d.rational = false;
        int nk = n - d.degree + 1;
        for (int i = 0; i < nk; ++i) { d.knots.push_back(i); d.mults.push_back(1); }
        d.mults[0] = d.mults[nk - 1] = d.degree + 1;
        double h = r.uniform(0.5, 4), s = r.uniform(1, 4);
        for (int i = 0; i < n; ++i) d.poles.push_back(gp_Pnt2d(i * s, (i % 2 ? h : -h)));
        d.weights.assign(n, 1.0);
        P.c1 = bspl(P.e1, d);
        P.c2 = line(P.e2, gp_Pnt2d(0, r.next() % 2 ? 0.0 : r.uniform(-0.1, 0.1)), gp_Dir2d(1, r.next() % 2 ? 0.0 : 1e-3));
      }
      if (r.next() % 2) swapPair(P);
      break;
    }
  }
  return P;
}

double tolPick(Rng &r) {
  switch (r.next() % 4) {
    case 0: return 1e-9;
    case 1: return 1e-7;
    default: return 1e-10;
  }
}

/// A query point near a curve: on it, off it along the normal, at a centre, or random.
gp_Pnt2d qpoint(Rng &r, const Geom2dAdaptor_Curve &A) {
  double f = A.FirstParameter(), l = A.LastParameter();
  double u = r.uniform(f, l);
  gp_Pnt2d p;
  gp_Vec2d d;
  A.D1(u, p, d);
  switch (r.next() % 5) {
    case 0: return p;
    case 1:
    case 2:
      if (d.Magnitude() > 1e-9) return p.Translated(gp_Vec2d(-d.Y(), d.X()).Normalized() * r.uniform(-5, 5));
      return p;
    case 3:
      if (A.GetType() == GeomAbs_Circle) return A.Circle().Location();
      if (A.GetType() == GeomAbs_Ellipse) return A.Ellipse().Location();
      return p2(r);
    default: return p2(r);
  }
}
}  // namespace

int main(int argc, char **argv) {
  int perKind = argc > 1 ? atoi(argv[1]) : 40;
  Rng r(0xE2CC2D);
  oracle::Out out;
  out.begin("extrema2_cc2d");
  static const int kinds[] = {0, 0, 1, 1, 2, 2, 2, 3, 3, 4, 4, 5, 5, 5, 5, 6, 6, 7, 7};
  const int nk = sizeof(kinds) / sizeof(kinds[0]);
  for (int ki = 0; ki < nk; ++ki) {
    for (int c = 0; c < perKind; ++c) {
      int kind = kinds[ki];
      if (getenv("E2_PROGRESS")) fprintf(stderr, "case %d kind %d\n", ki * perKind + c, kind);
      Pair P;
      try {
        P = make(r, kind);
      } catch (const Standard_Failure &) {
        P = Pair();
        P.c1 = line(P.e1, p2(r), d2(r));
        P.c2 = line(P.e2, p2(r), d2(r));
      }
      double f1, l1, f2, l2;
      bool infl = P.inf && r.next() % 4 == 0;
      bounds(r, P.c1, f1, l1, infl);
      bounds(r, P.c2, f2, l2, infl);
      Geom2dAdaptor_Curve A1(P.c1, f1, l1), A2(P.c2, f2, l2);
      double u1 = f1, u2 = l1, v1 = f2, v2 = l2;
      if (r.next() % 3 == 0) {
        double fa = Precision::IsInfinite(f1) ? -15 : f1, la = Precision::IsInfinite(l1) ? 15 : l1;
        double fb = Precision::IsInfinite(f2) ? -15 : f2, lb = Precision::IsInfinite(l2) ? 15 : l2;
        u1 = r.uniform(fa, la); u2 = r.uniform(fa, la); if (u2 < u1) std::swap(u1, u2);
        v1 = r.uniform(fb, lb); v2 = r.uniform(fb, lb); if (v2 < v1) std::swap(v1, v2);
      }
      double t1 = tolPick(r), t2 = tolPick(r);
      std::string recs;
      auto add = [&](const std::string &j) { if (!recs.empty()) recs += ","; recs += j; };
      V a{u1, u2, v1, v2, t1, t2};
      {
        Rec R;
        R.q([&](V &o) {
          Extrema_ExtCC2d E(A1, A2, u1, u2, v1, v2, t1, t2);
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, E.IsParallel() ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i));
          for (int i = 1; i <= E.NbExt(); ++i) {
            Extrema_POnCurv2d q1, q2;
            E.Points(i, q1, q2);
            put(o, q1.Parameter(), q1.Value(), q2.Parameter(), q2.Value());
          }
          double d[4]; gp_Pnt2d p[4];
          E.TrimmedSquareDistances(d[0], d[1], d[2], d[3], p[0], p[1], p[2], p[3]);
          for (int i = 0; i < 4; ++i) put(o, d[i]);
          for (int i = 0; i < 4; ++i) put(o, p[i]);
        });
        add(R.json("cc", {}, a));
      }
      if (A1.GetType() > GeomAbs_Parabola || A2.GetType() > GeomAbs_Parabola || kind == 5) {
        Rec R;
        Count2d K1(A1), K2(A2);
        R.q([&](V &o) {
          Extrema_ExtCC2d E(K1, K2, u1, u2, v1, v2, t1, t2);
          put(o, (double)(K1.n + K2.n), E.IsDone() ? 1.0 : 0.0);
          put(o, (double)(K1.k0 + K2.k0), (double)(K1.k1 + K2.k1), (double)(K1.k2 + K2.k2), (double)(K1.kn + K2.kn));
          if (E.IsDone()) put(o, (double)E.NbExt());
        });
        add(R.json("ccn", {}, a));
      }
      {
        Rec R;
        R.q([&](V &o) {
          Geom2dAPI_ExtremaCurveCurve G(P.c1, P.c2, u1, u2, v1, v2);
          int n = G.NbExtrema();
          put(o, (double)n);
          for (int i = 1; i <= n; ++i) {
            double a1, a2; gp_Pnt2d q1, q2;
            G.Parameters(i, a1, a2); G.Points(i, q1, q2);
            put(o, G.Distance(i), a1, a2, q1, q2);
          }
          if (n > 0) {
            double a1, a2; gp_Pnt2d q1, q2;
            G.LowerDistanceParameters(a1, a2);
            G.NearestPoints(q1, q2);
            put(o, G.LowerDistance(), a1, a2, q1, q2);
          }
        });
        add(R.json("api", {}, V{u1, u2, v1, v2}));
      }
      // Point/curve extrema on both curves (finite ranges only).
      for (int w = 0; w < 2; ++w) {
        const Geom2dAdaptor_Curve &A = w == 0 ? A1 : A2;
        double f = A.FirstParameter(), l = A.LastParameter();
        if (Precision::IsInfinite(f) || Precision::IsInfinite(l)) continue;
        for (int k = 0; k < 2; ++k) {
          gp_Pnt2d q = qpoint(r, A);
          double uinf = f, usup = l;
          if (r.next() % 3 == 0) { uinf = r.uniform(f, l); usup = r.uniform(uinf, l); }
          Rec R;
          R.q([&](V &o) {
            Extrema_ExtPC2d E(q, A, uinf, usup);
            put(o, E.IsDone() ? 1.0 : 0.0);
            if (!E.IsDone()) return;
            put(o, (double)E.NbExt());
            for (int i = 1; i <= E.NbExt(); ++i)
              put(o, E.SquareDistance(i), E.IsMin(i) ? 1.0 : 0.0, E.Point(i).Parameter(), E.Point(i).Value());
            double d1, d2; gp_Pnt2d q1, q2;
            E.TrimmedSquareDistances(d1, d2, q1, q2);
            put(o, d1, d2, q1, q2);
          });
          add(R.json("pc", {w}, V{q.X(), q.Y(), uinf, usup}));
        }
        for (int k = 0; k < 2; ++k) {
          gp_Pnt2d q = qpoint(r, A);
          double umin = f, usup = l;
          if (r.next() % 3 == 0) { umin = r.uniform(f, l); usup = r.uniform(umin, l); }
          double u0 = r.next() % 4 == 0 ? r.uniform(f - 1, l + 1) : r.uniform(umin, usup);
          double tolf = r.next() % 2 ? 1e-10 : 1e-7;
          Rec R;
          R.q([&](V &o) {
            Extrema_LocateExtPC2d E(q, A, u0, umin, usup, tolf);
            put(o, E.IsDone() ? 1.0 : 0.0);
            if (!E.IsDone()) return;
            put(o, E.SquareDistance(), E.IsMin() ? 1.0 : 0.0, E.Point().Parameter(), E.Point().Value());
          });
          add(R.json("loc", {w}, V{q.X(), q.Y(), u0, umin, usup, tolf}));
        }
      }
      out.case_("{\"kind\":" + std::to_string(kind) + ",\"c1\":" + oracle::arr(P.e1) + ",\"c2\":" + oracle::arr(P.e2) +
                ",\"b\":" + oracle::arr(V{f1, l1, f2, l2}) + ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
}
