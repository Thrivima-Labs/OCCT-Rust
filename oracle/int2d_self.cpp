// Geom2dInt_GInter::Perform(C, D, TolConf, Tol) on one freeform curve: its self-intersections (the
// IntCurve_IntPolyPolyGen "Auto Intersection" path: one polygon, Intf_InterferencePolygon2d's auto interference,
// ExactIntersectionPoint Newton on the curve against itself, tangent zones as segments), and the conics and lines
// that have none. BRepCheck_Wire calls it on every pcurve of a wire. Cases: random B-splines and Beziers (many
// cross themselves), curves built with a loop, curves that run back along themselves, offsets of a Bezier far
// enough out to fold over, domains on the whole curve or a part of it, and tolerances from 1e-10 to 1e-5.
// Case: {"c": curve description (oracle/geom2d_common.hxx), "dom": domain (oracle/int2d_common.hxx), "tc": TolConf,
//        "t": Tol, then the result (oracle/int2d_common.hxx) or "e":1 when OCCT threw}.
// A second pass (its own seed, after the first pass's cases) calls the domain-less overload
// Geom2dInt_GInter(C, TolConf, Tol) on the adaptor bounded to [u1, u2] (IntPatch_Intersection's self-intersection
// of an extrusion calls it); those cases carry "w":1 and their "dom" gives u1 and u2.
#include "geom2d_common.hxx"
#include "int2d_common.hxx"
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>

using oracle::Rng;
using V = std::vector<double>;
using H = occ::handle<Geom2d_Curve>;

static oracle::Out out;
static bool g_whole = false;

static V dom_desc(const H &c, double u1, double u2, double tol) {
  gp_Pnt2d p1 = c->Value(u1), p2 = c->Value(u2);
  return {3.0, p1.X(), p1.Y(), u1, tol, p2.X(), p2.Y(), u2, tol, 0.0, 0.0, 0.0};
}

// The curve on [u1, u2] (a part of its range, or all of it), with the domain's end tolerance `dtol`.
static void run(const H &c, const V &vc, double u1, double u2, double dtol, double tolconf, double tol) {
  V vd = dom_desc(c, u1, u2, dtol);
  std::string s = "{\"c\":" + oracle::arr(vc) + ",\"dom\":" + oracle::arr(vd) + ",\"tc\":" + oracle::num(tolconf) +
                  ",\"t\":" + oracle::num(tol) + ",";
  if (g_whole) {
    s += "\"w\":1,";
    try {
      Geom2dAdaptor_Curve AC(c, u1, u2);
      Geom2dInt_GInter I(AC, tolconf, tol);
      s += i2d::result(I);
    } catch (Standard_Failure &) {
      s += "\"e\":1";
    }
    out.case_(s + "}");
    return;
  }
  try {
    IntRes2d_Domain D;
    D.SetValues(c->Value(u1), u1, dtol, c->Value(u2), u2, dtol);
    Geom2dAdaptor_Curve AC(c);
    Geom2dInt_GInter I;
    I.Perform(AC, D, tolconf, tol);
    s += i2d::result(I);
  } catch (Standard_Failure &) {
    s += "\"e\":1";
  }
  out.case_(s + "}");
}

static void run_tols(Rng &r, const H &c, const V &vc) {
  double f = c->FirstParameter(), l = c->LastParameter();
  double u1 = f, u2 = l;
  if (r.next() % 4 == 0) {
    u1 = f + (l - f) * r.uniform(0.0, 0.4);
    u2 = f + (l - f) * r.uniform(0.6, 1.0);
  }
  // BRepCheck_Wire's own call: tolint = 1e-10 for TolConf, Tol and the domain's ends.
  double t = i2d::pick(r, {1e-10, 1e-10, 1e-10, 1e-7, 1e-5});
  double tc = i2d::pick(r, {t, t, 1e-7});
  run(c, vc, u1, u2, t, tc, t);
}

static H bspl(const gpo::BSplDesc &d, V &v) {
  gpo::put_bspl(v, d);
  return gpo::make_bspl(d);
}

static H bezier(const std::vector<gp_Pnt2d> &p, V &v) {
  gpo::put(v, 5.0, (double)p.size());
  for (auto &q : p) gpo::put(v, q);
  gpo::put(v, 0.0);
  NCollection_Array1<gp_Pnt2d> a(1, (int)p.size());
  for (int i = 0; i < (int)p.size(); ++i) a(i + 1) = p[i];
  return new Geom2d_BezierCurve(a);
}

// A random B-spline (non-periodic) or Bezier whose poles wander in a box: many cross themselves.
static void random_curve(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0, 0.1});
  V v;
  H c;
  if (r.next() % 3 == 0) {
    int n = 3 + (int)(r.next() % 6);
    std::vector<gp_Pnt2d> p;
    for (int i = 0; i < n; ++i) p.push_back(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)));
    c = bezier(p, v);
  } else {
    gpo::BSplDesc d = gpo::bspl_desc(r, 4);
    d.periodic = false;
    int np = 0;
    for (int m : d.mults) np += m;
    np -= d.degree + 1;
    d.mults.front() = d.mults.back() = d.degree + 1;
    np = 0;
    for (int m : d.mults) np += m;
    np -= d.degree + 1;
    d.poles.resize(np);
    d.weights.resize(np);
    for (int i = 0; i < np; ++i) {
      d.poles[i] = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s));
      d.weights[i] = d.rational ? r.uniform(0.5, 2) : 1.0;
    }
    c = bspl(d, v);
  }
  run_tols(r, c, v);
}

// A cubic Bezier with a loop: its control polygon crosses itself, so the curve does once.
static void looped(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  double w = r.uniform(0.6, 1.6), h = r.uniform(0.5, 2.0);
  std::vector<gp_Pnt2d> p = {gp_Pnt2d(0, 0), gp_Pnt2d(w * s * 2, h * s), gp_Pnt2d(-w * s, h * s),
                             gp_Pnt2d(w * s * r.uniform(0.5, 1.5), r.uniform(-0.3, 0.3) * s)};
  if (r.next() % 2) {  // a quintic: two crossings possible
    p.push_back(gp_Pnt2d(-w * s, -h * s * r.uniform(0.5, 1.5)));
    p.push_back(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)));
  }
  double a = r.uniform(-M_PI, M_PI);
  gp_Trsf2d t;
  t.SetRotation(gp_Pnt2d(0, 0), a);
  for (auto &q : p) q.Transform(t);
  V v;
  run_tols(r, bezier(p, v), v);
}

// A curve that runs out and back along the same path: overlapping pieces (tangent zones).
static void retrace(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  int n = 2 + (int)(r.next() % 3);
  std::vector<gp_Pnt2d> half;
  for (int i = 0; i < n; ++i) half.push_back(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)));
  std::vector<gp_Pnt2d> p = half;
  for (int i = n - 2; i >= 0; --i) p.push_back(half[i]);
  if (r.next() % 3 == 0) p.back().Translate(gp_Vec2d(i2d::pick(r, {1e-9, 1e-6, 1e-3}) * s, 0));
  V v;
  run_tols(r, bezier(p, v), v);
}

// An offset of a Bezier, out past the curve's tightest bend on its inside: it folds over itself.
static void folded_offset(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  std::vector<gp_Pnt2d> p = {gp_Pnt2d(-s, 0), gp_Pnt2d(-s * 0.2, s * r.uniform(1.0, 3.0)),
                             gp_Pnt2d(s * 0.2, s * r.uniform(1.0, 3.0)), gp_Pnt2d(s, 0)};
  V b;
  H base = bezier(p, b);
  double off = s * i2d::pick(r, {-0.5, -1.0, -2.0, 0.5});
  V v;
  gpo::put(v, 8.0, off);
  v = gpo::cat(v, b);
  H c;
  try {
    c = new Geom2d_OffsetCurve(base, off);
  } catch (Standard_Failure &) {
    return;
  }
  run_tols(r, c, v);
}

// A circle, which never crosses itself (no polygon is built for it).
static void circle(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  V v;
  gp_Ax22d ax(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)), gp_Dir2d(1, 0), gp_Dir2d(0, 1));
  double rad = r.uniform(0.1, 1) * s;
  gpo::put(v, 1.0, ax.Location().X(), ax.Location().Y(), 1.0, 0.0, 0.0, 1.0, rad);
  H c = new Geom2d_Circle(ax, rad);
  double u1 = r.uniform(0, 3), u2 = u1 + r.uniform(1, 6);
  V t;
  gpo::put(t, 7.0, u1, u2, 1.0, 1.0);
  t = gpo::cat(t, v);
  H tc = new Geom2d_TrimmedCurve(c, u1, u2, true, true);
  run(tc, t, u1, u2, 1e-10, 1e-10, 1e-10);
}

int main() {
  out.begin("int2d_self");
  Rng r(0x5e1f1);
  for (int i = 0; i < 700; ++i) random_curve(r);
  for (int i = 0; i < 300; ++i) looped(r);
  for (int i = 0; i < 150; ++i) retrace(r);
  for (int i = 0; i < 150; ++i) folded_offset(r);
  for (int i = 0; i < 20; ++i) circle(r);
  g_whole = true;
  Rng w(0x3b0e7);
  for (int i = 0; i < 200; ++i) random_curve(w);
  for (int i = 0; i < 80; ++i) looped(w);
  for (int i = 0; i < 40; ++i) retrace(w);
  for (int i = 0; i < 40; ++i) folded_offset(w);
  for (int i = 0; i < 10; ++i) circle(w);
  out.end();
}
