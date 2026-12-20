// Geom2dAPI_InterCurveCurve (Geom2dInt_GInter) on Geom2d curves: trimmed lines, circles and ellipses (full or
// arcs) against each other in both orders, and conics against Bezier / B-spline curves (tangencies, end points,
// crossings at knots, coincident pieces, C0 knots that split the curve into composite intervals).
// Case: {"c1": curve description (oracle/geom2d_common.hxx), "c2": ..., "t": Tol, then the Intersector() result
//        (oracle/int2d_common.hxx) or "e":1 when OCCT threw}.
#include "geom2d_common.hxx"
#include "int2d_common.hxx"
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_Line.hxx>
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

static gp_Dir2d rdir(Rng &r) {
  double dx, dy;
  i2d::rdir(r, dx, dy);
  return gp_Dir2d(dx, dy);
}

// Trimmed line through P with direction D, parameters [a, b] around P.
static H tline(const gp_Pnt2d &P, const gp_Dir2d &D, double a, double b, V &v) {
  gp_Ax2d ax(P, D);
  gpo::put(v, 7.0, a, b, 1.0, 1.0);
  gpo::put(v, 0.0, ax);
  return new Geom2d_TrimmedCurve(new Geom2d_Line(ax), a, b, true, true);
}
static H circ_arc(Rng &r, const gp_Pnt2d &C, double R, V &v) {
  gp_Ax22d ax(C, rdir(r), r.next() % 4 != 0);
  H base = new Geom2d_Circle(ax, R);
  V b;
  gpo::put(b, 1.0, ax, R);
  switch (r.next() % 4) {
    case 0: v = b; return base;  // full circle
    default: {
      double u1 = r.uniform(-1, 7), u2 = u1 + r.uniform(0.2, 6.2);
      bool sense = r.next() % 4 != 0;
      gpo::put(v, 7.0, u1, u2, sense ? 1.0 : 0.0, 1.0);
      v = gpo::cat(v, b);
      return new Geom2d_TrimmedCurve(base, u1, u2, sense, true);
    }
  }
}
static H elips_arc(Rng &r, const gp_Pnt2d &C, double A, double B, V &v) {
  gp_Ax22d ax(C, rdir(r), r.next() % 4 != 0);
  H base = new Geom2d_Ellipse(ax, A, B);
  V b;
  gpo::put(b, 2.0, ax, A, B);
  if (r.next() % 3 == 0) { v = b; return base; }
  double u1 = r.uniform(-1, 7), u2 = u1 + r.uniform(0.2, 6.2);
  gpo::put(v, 7.0, u1, u2, 1.0, 1.0);
  v = gpo::cat(v, b);
  return new Geom2d_TrimmedCurve(base, u1, u2, true, true);
}

// A random conic (trimmed line, circle (arc), ellipse (arc)) around the origin within radius s.
static H conic(Rng &r, double s, V &v) {
  switch (r.next() % 3) {
    case 0: {
      gp_Pnt2d P(r.uniform(-s, s) * 0.5, r.uniform(-s, s) * 0.5);
      double a = -r.uniform(0.2, 2) * s, b = r.uniform(0.2, 2) * s;
      return tline(P, rdir(r), a, b, v);
    }
    case 1: return circ_arc(r, gp_Pnt2d(r.uniform(-s, s) * 0.5, r.uniform(-s, s) * 0.5), s * r.uniform(0.2, 1.2), v);
    default: {
      double A = s * r.uniform(0.3, 1.2);
      return elips_arc(r, gp_Pnt2d(r.uniform(-s, s) * 0.5, r.uniform(-s, s) * 0.5), A, A * r.uniform(0.1, 1.0), v);
    }
  }
}

// A B-spline / Bezier whose poles wander over the box [-s, s]^2, sometimes with C0 knots.
static H freeform(Rng &r, double s, V &v) {
  if (r.next() % 4 == 0) {
    int n = 2 + (int)(r.next() % 6);
    std::vector<gp_Pnt2d> p;
    for (int i = 0; i < n; ++i) p.push_back(gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)));
    gpo::put(v, 5.0, (double)n);
    for (auto &q : p) gpo::put(v, q);
    bool rat = r.next() % 3 == 0;
    gpo::put(v, rat ? 1.0 : 0.0);
    if (rat) {
      std::vector<double> w;
      for (int i = 0; i < n; ++i) w.push_back(r.uniform(0.5, 2));
      for (double x : w) gpo::put(v, x);
      return new Geom2d_BezierCurve(gpo::arr1(p), gpo::arr1(w));
    }
    return new Geom2d_BezierCurve(gpo::arr1(p));
  }
  gpo::BSplDesc d = gpo::bspl_desc(r, 4);
  for (auto &p : d.poles) p = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s));
  if (r.next() % 4 == 0 && d.knots.size() > 2) {  // a C0 knot in the middle
    d.periodic = false;
    d.mults[1] = d.degree;
    int np = 0;
    d.mults[0] = d.mults.back() = d.degree + 1;
    for (int m : d.mults) np += m;
    np -= d.degree + 1;
    d.poles.resize(np);
    d.weights.resize(np);
    for (int i = 0; i < np; ++i) { d.poles[i] = gp_Pnt2d(r.uniform(-s, s), r.uniform(-s, s)); d.weights[i] = r.uniform(0.3, 3); }
  }
  gpo::put_bspl(v, d);
  return gpo::make_bspl(d);
}

// A degree-1 B-spline along a line (coincident with a trimmed line) or a rational quadratic arc of a circle.
static void coincident(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0, 0.1});
  gp_Pnt2d P(r.uniform(-s, s), r.uniform(-s, s));
  gp_Dir2d D = rdir(r);
  if (r.next() % 2) {
    // polyline: a straight piece along the line, then a kink away
    double t0 = r.uniform(-s, 0), t1 = r.uniform(0, s), t2 = t1 + r.uniform(0.1, 1) * s;
    std::vector<gp_Pnt2d> p{P.Translated(gp_Vec2d(D) * t0), P.Translated(gp_Vec2d(D) * t1),
                            P.Translated(gp_Vec2d(D) * t1).Translated(gp_Vec2d(-D.Y(), D.X()) * (t2 - t1))};
    if (r.next() % 2) std::reverse(p.begin(), p.end());
    std::vector<double> k{0, 1, 2};
    std::vector<int> m{2, 1, 2};
    V a, b;
    gpo::put(b, 6.0, 3.0);
    for (auto &q : p) gpo::put(b, q);
    gpo::put(b, 0.0, 3.0, 0.0, 1.0, 2.0, 2.0, 1.0, 2.0, 1.0, 0.0);
    H bs = new Geom2d_BSplineCurve(gpo::arr1(p), gpo::arr1(k), gpo::arr1(m), 1, false);
    double la = r.uniform(-1.5, 0.5) * s, lb = r.uniform(-0.5, 1.5) * s;
    if (la > lb) std::swap(la, lb);
    H l = tline(P, r.next() % 2 ? D : D.Reversed(), la, lb, a);
    double tol = tolpick(r);
    if (r.next() % 2) run(l, a, bs, b, tol); else run(bs, b, l, a, tol);
  } else {
    // quarter circle as a rational quadratic B-spline against the circle itself (or an arc of it)
    double R = s * r.uniform(0.5, 2);
    gp_Ax22d ax(P, D, true);
    gp_Pnt2d p0 = P.Translated(gp_Vec2d(ax.XDirection()) * R);
    gp_Pnt2d p2 = P.Translated(gp_Vec2d(ax.YDirection()) * R);
    gp_Pnt2d p1 = P.Translated(gp_Vec2d(ax.XDirection()) * R + gp_Vec2d(ax.YDirection()) * R);
    std::vector<gp_Pnt2d> p{p0, p1, p2};
    std::vector<double> w{1, std::sqrt(0.5), 1};
    std::vector<double> k{0, 1};
    std::vector<int> m{3, 3};
    V a, b;
    gpo::put(b, 6.0, 3.0);
    for (auto &q : p) gpo::put(b, q);
    gpo::put(b, 1.0);
    for (double x : w) gpo::put(b, x);
    gpo::put(b, 2.0, 0.0, 1.0, 3.0, 3.0, 2.0, 0.0);
    H bs = new Geom2d_BSplineCurve(gpo::arr1(p), gpo::arr1(w), gpo::arr1(k), gpo::arr1(m), 2, false);
    H c = new Geom2d_Circle(ax, R);
    gpo::put(a, 1.0, ax, R);
    double tol = tolpick(r);
    if (r.next() % 2) run(c, a, bs, b, tol); else run(bs, b, c, a, tol);
  }
}

// A conic tangent to (or through an end of) a freeform curve.
static void tangent_to_freeform(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0});
  V b;
  H f = freeform(r, s, b);
  double u0 = f->FirstParameter(), u1 = f->LastParameter();
  double u;
  switch (r.next() % 4) {
    case 0: u = u0; break;
    case 1: u = u1; break;
    default: u = r.uniform(u0, u1);
  }
  gp_Pnt2d P; gp_Vec2d T;
  f->D1(u, P, T);
  if (T.Magnitude() < 1e-9) return;
  gp_Dir2d D(T);
  gp_Dir2d N(-D.Y(), D.X());
  double off = i2d::pick(r, {0.0, 0.0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-5});
  V a;
  H c;
  switch (r.next() % 3) {
    case 0: c = tline(P.Translated(gp_Vec2d(N) * off), r.next() % 2 ? D : rdir(r), -s, s, a); break;
    case 1: {
      double R = s * r.uniform(0.1, 1);
      double side = r.next() % 2 ? 1 : -1;
      gp_Pnt2d C = P.Translated(gp_Vec2d(N) * (side * (R + off)));
      gp_Ax22d ax(C, rdir(r), r.next() % 3 != 0);
      c = new Geom2d_Circle(ax, R);
      gpo::put(a, 1.0, ax, R);
      break;
    }
    default: {
      // a line through the end/inner point crossing it
      double la = i2d::pick(r, {0.0, -s}), lb = i2d::pick(r, {0.0, s, s});
      if (la == lb) lb = s;
      c = tline(P, rdir(r), la, lb, a);
    }
  }
  double tol = tolpick(r);
  if (r.next() % 2) run(c, a, f, b, tol); else run(f, b, c, a, tol);
}

// A parabola or hyperbola, trimmed or (sometimes) infinite.
static H open_conic(Rng &r, double s, V &v) {
  gp_Ax22d ax(gp_Pnt2d(r.uniform(-s, s) * 0.5, r.uniform(-s, s) * 0.5), rdir(r), r.next() % 4 != 0);
  H base;
  V b;
  double lim;
  if (r.next() % 2) {
    double F = s * r.uniform(0.05, 1);
    base = new Geom2d_Parabola(ax, F);
    gpo::put(b, 4.0, ax, F);
    lim = 3 * s;
  } else {
    double A = s * r.uniform(0.2, 1), B = A * r.uniform(0.2, 2);
    base = new Geom2d_Hyperbola(ax, A, B);
    gpo::put(b, 3.0, ax, A, B);
    lim = 2.5;
  }
  if (r.next() % 5 == 0) { v = b; return base; }
  double u1 = -r.uniform(0.1, 1) * lim, u2 = r.uniform(0.1, 1) * lim;
  gpo::put(v, 7.0, u1, u2, 1.0, 1.0);
  v = gpo::cat(v, b);
  return new Geom2d_TrimmedCurve(base, u1, u2, true, true);
}

int main() {
  out.begin("int2d_ginter");
  Rng r(0x9172e);
  // conic / conic through GInter, both orders
  for (int i = 0; i < 1500; ++i) {
    double s = i2d::pick(r, {1.0, 10.0, 0.1});
    V a, b;
    H c1 = conic(r, s, a), c2 = conic(r, s, b);
    run(c1, a, c2, b, tolpick(r));
  }
  // conic / freeform, both orders
  for (int i = 0; i < 1500; ++i) {
    double s = i2d::pick(r, {1.0, 10.0});
    V a, b;
    H c = conic(r, s, a), f = freeform(r, s, b);
    if (r.next() % 2) run(c, a, f, b, tolpick(r)); else run(f, b, c, a, tolpick(r));
  }
  for (int i = 0; i < 300; ++i) coincident(r);
  for (int i = 0; i < 600; ++i) tangent_to_freeform(r);
  // parabolas / hyperbolas against conics and freeform curves
  for (int i = 0; i < 1200; ++i) {
    double s = i2d::pick(r, {1.0, 10.0});
    V a, b;
    H c1 = open_conic(r, s, a);
    H c2 = (r.next() % 3 == 0) ? freeform(r, s, b) : (r.next() % 2 ? open_conic(r, s, b) : conic(r, s, b));
    if (r.next() % 2) run(c1, a, c2, b, tolpick(r)); else run(c2, b, c1, a, tolpick(r));
  }
  out.end();
}
