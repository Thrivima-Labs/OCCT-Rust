// Geom2dAPI_InterCurveCurve on two freeform curves (Bezier, B-spline, trimmed and offset copies): the
// IntCurve_IntPolyPolyGen path (polygons, Intf_InterferencePolygon2d, ExactIntersectionPoint Newton, tangent zones
// and their recursive refinement, head/end points). Cases: random crossings, C0 knots (composite intervals),
// coincident / overlapping / reversed copies, nearly coincident shifted copies, tangencies from a mirrored copy,
// curves sharing an end point, and offsets of a Bezier against it.
// Case: {"c1": curve description (oracle/geom2d_common.hxx), "c2": ..., "t": Tol, then the Intersector() result
//        (oracle/int2d_common.hxx) or "e":1 when OCCT threw}.
#include "geom2d_common.hxx"
#include "int2d_common.hxx"
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>

using oracle::Rng;
using V = std::vector<double>;
using H = occ::handle<Geom2d_Curve>;

static oracle::Out out;

static void run(const H &c1, const V &a1, const H &c2, const V &a2, double tol) {
  std::string s = "{\"c1\":" + oracle::arr(a1) + ",\"c2\":" + oracle::arr(a2) + ",\"t\":" + oracle::num(tol) + ",";
  try {
    Geom2dAPI_InterCurveCurve I(c1, c2, tol);
    s += i2d::result(I.Intersector());
  } catch (Standard_Failure &) {
    s += "\"e\":1";
  }
  out.case_(s + "}");
}

static double tolpick(Rng &r) { return i2d::pick(r, {1e-7, 1e-7, 1e-7, 1e-6, 1e-9, 1e-5, 1e-3}); }

// A freeform curve kept as data so that modified copies can be made.
struct FF {
  bool bez;
  gpo::BSplDesc d;  // for a Bezier: poles, weights, rational
};

static FF ff_random(Rng &r, double s, bool allow_c0 = true) {
  FF f;
  if (r.next() % 4 == 0) {
    f.bez = true;
    int n = 2 + (int)(r.next() % 6);
    f.d.rational = r.next() % 3 == 0;
    for (int i = 0; i < n; ++i) {
      f.d.poles.push_back(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)));
      f.d.weights.push_back(r.uniform(0.5, 2));
    }
    f.d.degree = n - 1;
    f.d.periodic = false;
    return f;
  }
  f.bez = false;
  f.d = gpo::bspl_desc(r, 4);
  for (auto &p : f.d.poles) p = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s));
  if (allow_c0 && r.next() % 5 == 0 && f.d.knots.size() > 2) {  // a C0 knot in the middle
    gpo::BSplDesc &d = f.d;
    d.periodic = false;
    d.mults[1] = d.degree;
    d.mults[0] = d.mults.back() = d.degree + 1;
    int np = 0;
    for (int m : d.mults) np += m;
    np -= d.degree + 1;
    d.poles.resize(np);
    d.weights.resize(np);
    for (int i = 0; i < np; ++i) { d.poles[i] = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)); d.weights[i] = r.uniform(0.3, 3); }
  }
  return f;
}

static H ff_make(const FF &f, V &v) {
  if (f.bez) {
    gpo::put(v, 5.0, (double)f.d.poles.size());
    for (auto &q : f.d.poles) gpo::put(v, q);
    gpo::put(v, f.d.rational ? 1.0 : 0.0);
    if (f.d.rational) {
      for (double x : f.d.weights) gpo::put(v, x);
      return new Geom2d_BezierCurve(gpo::arr1(f.d.poles), gpo::arr1(f.d.weights));
    }
    return new Geom2d_BezierCurve(gpo::arr1(f.d.poles));
  }
  gpo::put_bspl(v, f.d);
  return gpo::make_bspl(f.d);
}

// The same curve run backwards (Bezier: poles reversed; B-spline: knots negated and reversed).
static FF ff_reversed(const FF &f) {
  FF g = f;
  std::reverse(g.d.poles.begin(), g.d.poles.end());
  std::reverse(g.d.weights.begin(), g.d.weights.end());
  if (!f.bez) {
    std::reverse(g.d.mults.begin(), g.d.mults.end());
    std::reverse(g.d.knots.begin(), g.d.knots.end());
    for (double &k : g.d.knots) k = -k;
    if (g.d.periodic) {
      // keep the description valid: periodic reversal also shifts the poles; just make it non-periodic-free
      g = f;
    }
  }
  return g;
}

static FF ff_translated(const FF &f, const gp_Vec2d &t) {
  FF g = f;
  for (auto &p : g.d.poles) p.Translate(t);
  return g;
}

// Mirror image across the line through P along D.
static FF ff_mirrored(const FF &f, const gp_Pnt2d &P, const gp_Dir2d &D) {
  FF g = f;
  for (auto &p : g.d.poles) {
    gp_Vec2d v(P, p);
    gp_Vec2d along = gp_Vec2d(D) * v.Dot(gp_Vec2d(D));
    gp_Vec2d perp = v - along;
    p = P.Translated(along - perp);
  }
  return g;
}

static H trim(const H &basis, const V &b, double u1, double u2, V &v) {
  gpo::put(v, 7.0, u1, u2, 1.0, 1.0);
  v = gpo::cat(v, b);
  return new Geom2d_TrimmedCurve(basis, u1, u2, true, true);
}

static void random_pair(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0, 0.1});
  FF a = ff_random(r, s), b = ff_random(r, s);
  V va, vb;
  H c1 = ff_make(a, va), c2 = ff_make(b, vb);
  run(c1, va, c2, vb, tolpick(r));
}

// The curve against itself, a piece of itself, its reverse, or a slightly shifted copy.
static void overlap(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  FF a = ff_random(r, s, r.next() % 3 == 0);
  V va, vb;
  H c1 = ff_make(a, va);
  H c2;
  switch (r.next() % 5) {
    case 0: c2 = ff_make(a, vb); break;
    case 1: c2 = ff_make(ff_reversed(a), vb); break;
    case 2: {
      V b0;
      H base = ff_make(a, b0);
      double f = base->FirstParameter(), l = base->LastParameter();
      double u1 = f + (l - f) * r.uniform(-0.1, 0.6), u2 = f + (l - f) * r.uniform(0.4, 1.1);
      u1 = std::max(u1, f);
      u2 = std::min(u2, l);
      if (u2 - u1 < 1e-3 * (l - f)) u2 = l;
      c2 = trim(base, b0, u1, u2, vb);
      break;
    }
    default: {
      double off = i2d::pick(r, {1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-3});
      gp_Vec2d t(r.uniform(-1, 1), r.uniform(-1, 1));
      if (t.Magnitude() < 1e-3) t = gp_Vec2d(1, 0);
      t.Normalize();
      c2 = ff_make(ff_translated(a, t * off), vb);
    }
  }
  if (r.next() % 2) run(c1, va, c2, vb, tolpick(r)); else run(c2, vb, c1, va, tolpick(r));
}

// A mirrored copy across the tangent at a point: the two touch there (optionally pushed apart or into each other).
static void tangent(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  FF a = ff_random(r, s, false);
  V va;
  H c1 = ff_make(a, va);
  double u0 = c1->FirstParameter(), u1 = c1->LastParameter();
  double u;
  switch (r.next() % 5) {
    case 0: u = u0; break;
    case 1: u = u1; break;
    default: u = r.uniform(u0, u1);
  }
  gp_Pnt2d P; gp_Vec2d T;
  c1->D1(u, P, T);
  if (T.Magnitude() < 1e-9) return;
  gp_Dir2d D(T);
  gp_Dir2d N(-D.Y(), D.X());
  double off = i2d::pick(r, {0.0, 0.0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-5, -1e-4});
  FF b = ff_mirrored(a, P.Translated(gp_Vec2d(N) * off), D);
  if (r.next() % 3 == 0) b = ff_reversed(b);
  V vb;
  H c2 = ff_make(b, vb);
  if (r.next() % 2) run(c1, va, c2, vb, tolpick(r)); else run(c2, vb, c1, va, tolpick(r));
}

// A second curve that starts or ends where the first one starts or ends.
static void shared_end(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  FF a = ff_random(r, s), b = ff_random(r, s);
  V va;
  H c1 = ff_make(a, va);
  gp_Pnt2d E = r.next() % 2 ? c1->Value(c1->FirstParameter()) : c1->Value(c1->LastParameter());
  double eps = i2d::pick(r, {0.0, 0.0, 1e-9, 1e-7, 1e-5});
  E.Translate(gp_Vec2d(eps, -eps));
  if (r.next() % 2) b.d.poles.front() = E; else b.d.poles.back() = E;
  V vb;
  H c2 = ff_make(b, vb);
  if (r.next() % 2) run(c1, va, c2, vb, tolpick(r)); else run(c2, vb, c1, va, tolpick(r));
}

// A Bezier against an offset of itself (no intersection, or a crossing when the offset loops) or of another one.
static void offsets(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  FF a = ff_random(r, s);
  a.bez = true;
  a.d.poles.resize(2 + (int)(r.next() % 5));
  a.d.weights.resize(a.d.poles.size(), 1.0);
  for (auto &p : a.d.poles) p = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s));
  a.d.rational = false;
  V va;
  H c1 = ff_make(a, va);
  double off = s * i2d::pick(r, {0.01, 0.1, -0.1, 0.5, -0.3});
  V b0, vb;
  H base = (r.next() % 3 == 0) ? ff_make(ff_random(r, s, false), b0) : ff_make(a, b0);
  gpo::put(vb, 8.0, off);
  vb = gpo::cat(vb, b0);
  H c2;
  try {
    c2 = new Geom2d_OffsetCurve(base, off);
  } catch (Standard_Failure &) {
    return;
  }
  if (r.next() % 2) run(c1, va, c2, vb, tolpick(r)); else run(c2, vb, c1, va, tolpick(r));
}

int main() {
  out.begin("int2d_polypoly");
  Rng r(0x5011a);
  for (int i = 0; i < 1500; ++i) random_pair(r);
  for (int i = 0; i < 600; ++i) overlap(r);
  for (int i = 0; i < 600; ++i) tangent(r);
  for (int i = 0; i < 500; ++i) shared_end(r);
  for (int i = 0; i < 300; ++i) offsets(r);
  out.end();
}
