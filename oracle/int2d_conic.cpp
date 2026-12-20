// IntCurve_IntConicConic on line/line, line/circle, circle/circle, line/ellipse, circle/ellipse, ellipse/ellipse,
// weighted to the hard cases: tangencies, coincident lines and arcs, near-parallel lines, intersections at domain
// ends and at tolerance thresholds, arcs crossing the 0/2pi seam, half and infinite line domains.
// Case: {"k": [kind1, kind2], "c1": conic, "d1": domain, "c2": conic, "d2": domain, "tc": TolConf, "t": Tol,
//        "rev": reversed flag set before Perform, then the result ("e":1 if OCCT threw)}.
#include "int2d_common.hxx"
#include <IntCurve_IntConicConic.hxx>
#include <Precision.hxx>

using namespace i2d;

static oracle::Out out;

static void run(const Conic &a, const Dom &da, const Conic &b, const Dom &db, double tc, double t, bool rev) {
  std::string s = "{\"k\":" + oracle::arr({double(a.kind), double(b.kind)}) + ",\"c1\":" + oracle::arr(a.desc()) +
                  ",\"d1\":" + oracle::arr(da.desc()) + ",\"c2\":" + oracle::arr(b.desc()) + ",\"d2\":" +
                  oracle::arr(db.desc()) + ",\"tc\":" + oracle::num(tc) + ",\"t\":" + oracle::num(t) +
                  ",\"rev\":" + (rev ? "1" : "0") + ",";
  try {
    IntCurve_IntConicConic I;
    I.SetReversedParameters(rev);
    IntRes2d_Domain D1 = da.make(), D2 = db.make();
    int k = a.kind * 10 + b.kind;
    switch (k) {
      case 0: I.Perform(a.lin(), D1, b.lin(), D2, tc, t); break;
      case 1: I.Perform(a.lin(), D1, b.circ(), D2, tc, t); break;
      case 2: I.Perform(a.lin(), D1, b.elips(), D2, tc, t); break;
      case 11: I.Perform(a.circ(), D1, b.circ(), D2, tc, t); break;
      case 12: I.Perform(a.circ(), D1, b.elips(), D2, tc, t); break;
      case 22: I.Perform(a.elips(), D1, b.elips(), D2, tc, t); break;
      default: throw Standard_Failure("pair");
    }
    s += result(I);
  } catch (Standard_Failure &) {
    s += "\"e\":1";
  }
  out.case_(s + "}");
}

static double tolpick(Rng &r) { return pick(r, {1e-7, 1e-7, 1e-7, 0.0, 1e-10, 1e-9, 1e-5, 1e-3}); }
static double scalepick(Rng &r) { return pick(r, {1.0, 1.0, 1.0, 10.0, 0.01, 1000.0}); }

// A line domain [a, b] (or half / infinite).
static Dom lindom(Rng &r, const Conic &l, double a, double b, double tol) {
  Dom d = bounded(l, a, b, tol, tol);
  uint64_t m = r.next() % 12;
  if (m == 0) d.status = 1;
  else if (m == 1) d.status = 2;
  else if (m == 2) d.status = 0;
  return d;
}

// A circle/ellipse arc [a, a + span], a anywhere (crossing the seam), sometimes the full closed curve.
static Dom arcdom(Rng &r, const Conic &c, double tol) {
  double a, span;
  bool closed = false;
  switch (r.next() % 8) {
    case 0: a = 0; span = 2 * M_PI; closed = true; break;
    case 1: a = r.uniform(-7, 7); span = 2 * M_PI; closed = coin(r); break;
    case 2: a = pick(r, {0.0, M_PI / 2, M_PI, 1.5 * M_PI, 2 * M_PI, -M_PI}); span = r.uniform(0.1, 2 * M_PI); break;
    case 3: a = r.uniform(5.5, 6.2); span = r.uniform(0.3, 3); break;  // across the seam
    default: a = r.uniform(-1, 2 * M_PI); span = r.uniform(0.05, 2 * M_PI);
  }
  Dom d = bounded(c, a, a + span, tol, tol);
  if (closed) { d.closed = true; d.eq0 = a; d.eq1 = a + 2 * M_PI; }
  return d;
}

static Conic line(double px, double py, double dx, double dy) { Conic c; c.kind = 0; c.px = px; c.py = py; c.dx = dx; c.dy = dy; return c; }
static Conic circle(double px, double py, double dx, double dy, double r, bool s) { Conic c; c.kind = 1; c.px = px; c.py = py; c.dx = dx; c.dy = dy; c.r1 = r; c.sense = s; return c; }
static Conic ellipse(double px, double py, double dx, double dy, double a, double b, bool s) { Conic c; c.kind = 2; c.px = px; c.py = py; c.dx = dx; c.dy = dy; c.r1 = a; c.r2 = b; c.sense = s; return c; }

static void line_line(Rng &r) {
  for (int i = 0; i < 2500; ++i) {
    double s = scalepick(r);
    double tol = tolpick(r);
    double dx, dy; rdir(r, dx, dy);
    Conic a = line(r.uniform(-s, s), r.uniform(-s, s), dx, dy);
    Conic b;
    uint64_t m = r.next() % 6;
    double u1 = r.uniform(-s, s);  // the crossing parameter on a
    gp_Pnt2d X = a.value(u1);
    if (m == 0) {  // random crossing
      double ex, ey; rdir(r, ex, ey);
      b = line(X.X() + r.uniform(-s, s) * 0.1, X.Y() + r.uniform(-s, s) * 0.1, ex, ey);
    } else if (m == 1 || m == 2) {  // nearly parallel or parallel, small offsets
      double ang = pick(r, {0.0, 1e-16, 1e-15, 1e-14, 1e-12, 1e-10, 1e-9, 1e-8, 1e-6, 1e-4});
      double off = pick(r, {0.0, 0.0, 1e-12, 1e-9, 0.5e-7, 1e-7, 2e-7, 1e-6, 1e-3});
      double sgn = coin(r) ? 1.0 : -1.0;
      double c = std::cos(ang), sn = std::sin(ang);
      double ex = sgn * (dx * c - dy * sn), ey = sgn * (dx * sn + dy * c);
      b = line(X.X() - dy * off, X.Y() + dx * off, ex, ey);
    } else if (m == 3) {  // coincident, location shifted along
      double sgn = coin(r) ? 1.0 : -1.0;
      gp_Pnt2d Q = a.value(u1 + r.uniform(-s, s));
      b = line(Q.X(), Q.Y(), sgn * dx, sgn * dy);
    } else {  // crossing at a domain end
      double ex, ey; rdir(r, ex, ey);
      b = line(X.X(), X.Y(), ex, ey);
    }
    // domains
    double ta = pick(r, {tol, 1e-7, 0.0, 1e-3});
    Dom da, db;
    if (m >= 4) {
      double e = pick(r, {0.0, 0.0, 0.5 * ta, ta, 0.99 * ta, 1.01 * ta, 2 * ta, -0.5 * ta, -ta, -2 * ta, 1e-12});
      double len = r.uniform(0.1, 2) * s;
      if (coin(r)) da = lindom(r, a, u1 + e, u1 + e + len, ta);
      else da = lindom(r, a, u1 - len, u1 + e, ta);
      double u2 = ElCLib::Parameter(b.lin(), X);
      double e2 = pick(r, {0.0, 0.5 * ta, -ta, 2 * ta, 0.0});
      if (coin(r)) db = lindom(r, b, u2 + e2, u2 + e2 + len, ta);
      else db = lindom(r, b, u2 - len, u2 + e2, ta);
    } else {
      double l1 = r.uniform(-2, 1) * s, l2 = r.uniform(-1, 2) * s;
      if (l1 > l2) std::swap(l1, l2);
      da = lindom(r, a, u1 + l1, u1 + l2, ta);
      double u2 = ElCLib::Parameter(b.lin(), X);
      double k1 = r.uniform(-2, 1) * s, k2 = r.uniform(-1, 2) * s;
      if (k1 > k2) std::swap(k1, k2);
      if (m == 3 && coin(r)) {  // touching ends of coincident segments
        gp_Pnt2d E = a.value(da.par2);
        double ue = ElCLib::Parameter(b.lin(), E) + pick(r, {0.0, 1e-9, -1e-9, 1e-7, -1e-7});
        db = (b.dx * a.dx + b.dy * a.dy > 0) ? lindom(r, b, ue, ue + s, ta) : lindom(r, b, ue - s, ue, ta);
      } else {
        db = lindom(r, b, u2 + k1, u2 + k2, ta);
      }
    }
    run(a, da, b, db, tolpick(r), tol, false);
  }
}

static void line_circle(Rng &r) {
  for (int i = 0; i < 2500; ++i) {
    double s = scalepick(r);
    double R = s * r.uniform(0.1, 2);
    double cx, cy; rdir(r, cx, cy);
    Conic c = circle(r.uniform(-s, s), r.uniform(-s, s), cx, cy, R, r.next() % 4 != 0);
    double tol = tolpick(r);
    // line at distance d from the centre
    double dx, dy; rdir(r, dx, dy);
    double d;
    switch (r.next() % 6) {
      case 0: d = r.uniform(0, 1.5) * R; break;
      case 1: d = 0; break;
      case 2: d = R + pick(r, {0.0, 1e-12, -1e-12, 1e-9, -1e-9, 0.5e-7, -0.5e-7, 1e-7, -1e-7, 2e-7, -2e-7, 1e-5, -1e-5}) * s; break;
      default: d = R * pick(r, {1.0, 0.999999, 1.000001, 0.9, 0.5});
    }
    double side = coin(r) ? 1.0 : -1.0;
    Conic l = line(c.px - dy * d * side + dx * r.uniform(-s, s), c.py + dx * d * side + dy * r.uniform(-s, s), dx, dy);
    Dom dc = arcdom(r, c, pick(r, {tol, 1e-7, 0.0, 1e-4}));
    double up = ElCLib::Parameter(l.lin(), gp_Pnt2d(c.px, c.py));
    double l1 = r.uniform(-2.5, 0.5) * R, l2 = r.uniform(-0.5, 2.5) * R;
    if (r.next() % 5 == 0) {  // a line domain ending on the circle
      double h = std::sqrt(std::max(R * R - d * d, 0.0));
      l2 = h * (coin(r) ? 1 : -1) + pick(r, {0.0, 1e-9, -1e-9, 1e-7, -1e-7});
      l1 = l2 - r.uniform(0.1, 3) * R;
    }
    Dom dl = lindom(r, l, up + l1, up + l2, pick(r, {tol, 1e-7, 0.0}));
    run(l, dl, c, dc, tolpick(r), tol, r.next() % 4 == 0);
  }
}

static void circle_circle(Rng &r) {
  for (int i = 0; i < 2500; ++i) {
    double s = scalepick(r);
    double R1 = s * r.uniform(0.1, 2);
    double ax, ay; rdir(r, ax, ay);
    Conic c1 = circle(r.uniform(-s, s), r.uniform(-s, s), ax, ay, R1, r.next() % 4 != 0);
    double tol = tolpick(r);
    double bx, by; rdir(r, bx, by);
    double R2, dist;
    switch (r.next() % 8) {
      case 0: R2 = s * r.uniform(0.1, 2); dist = r.uniform(0, 2) * (R1 + R2); break;
      case 1: R2 = s * r.uniform(0.1, 2); dist = R1 + R2 + pick(r, {0.0, 1e-12, -1e-12, 1e-9, -1e-9, 1e-7, -1e-7, 2e-7, 1e-5, -1e-5}) * s; break;  // external tangency
      case 2: R2 = s * r.uniform(0.1, 2); dist = std::abs(R1 - R2) + pick(r, {0.0, 1e-12, 1e-9, -1e-9, 1e-7, -1e-7, 1e-5}) * s; break;  // internal
      case 3: case 4: R2 = R1 * pick(r, {1.0, 1.0, 1.0 + 1e-12, 1.0 + 1e-9}); dist = pick(r, {0.0, 0.0, 1e-12, 1e-9, 0.5e-7, 1e-6}); break;  // identical
      case 5: R2 = s * r.uniform(0.1, 2); dist = 0; break;  // concentric
      default: R2 = R1 * pick(r, {1.0, 0.5, 2.0}); dist = r.uniform(0.1, 1.9) * R1; break;
    }
    double th = r.uniform(-M_PI, M_PI);
    Conic c2 = circle(c1.px + dist * std::cos(th), c1.py + dist * std::sin(th), bx, by, R2, r.next() % 3 != 0);
    double t1 = pick(r, {tol, 1e-7, 0.0, 1e-4});
    run(c1, arcdom(r, c1, t1), c2, arcdom(r, c2, t1), tolpick(r), tol, false);
  }
}

static void line_ellipse(Rng &r) {
  for (int i = 0; i < 2000; ++i) {
    double s = scalepick(r);
    double A = s * r.uniform(0.2, 2), B = A * pick(r, {1.0, 0.5, r.uniform(0.01, 1.0), 1e-6, 0.999});
    double ex, ey; rdir(r, ex, ey);
    Conic e = ellipse(r.uniform(-s, s), r.uniform(-s, s), ex, ey, A, B, r.next() % 4 != 0);
    double tol = tolpick(r);
    Conic l;
    switch (r.next() % 4) {
      case 0: case 1: {  // tangent (+ offset)
        double t = r.uniform(0, 2 * M_PI);
        gp_Pnt2d P; gp_Vec2d V;
        ElCLib::D1(t, e.elips(), P, V);
        gp_Dir2d D(V);
        double off = pick(r, {0.0, 1e-12, -1e-12, 1e-9, -1e-9, 1e-7, -1e-7, 1e-5, -1e-5}) * s;
        l = line(P.X() - D.Y() * off, P.Y() + D.X() * off, D.X(), D.Y());
        break;
      }
      case 2: {  // parallel to an axis of the ellipse
        bool ax = coin(r);
        double dx = ax ? ex : -ey, dy = ax ? ey : ex;
        double off = r.uniform(-1.2, 1.2) * A;
        l = line(e.px - dy * off, e.py + dx * off, dx, dy);
        break;
      }
      default: {
        double dx, dy; rdir(r, dx, dy);
        l = line(e.px + r.uniform(-A, A), e.py + r.uniform(-A, A), dx, dy);
      }
    }
    double up = ElCLib::Parameter(l.lin(), gp_Pnt2d(e.px, e.py));
    Dom dl = lindom(r, l, up + r.uniform(-3, 0.5) * A, up + r.uniform(-0.5, 3) * A, pick(r, {tol, 1e-7, 0.0}));
    run(l, dl, e, arcdom(r, e, pick(r, {tol, 1e-7, 0.0})), tolpick(r), tol, r.next() % 4 == 0);
  }
}

static void circle_ellipse(Rng &r) {
  for (int i = 0; i < 1200; ++i) {
    double s = scalepick(r);
    double A = s * r.uniform(0.2, 2), B = A * pick(r, {1.0, 0.5, r.uniform(0.05, 1.0)});
    double ex, ey; rdir(r, ex, ey);
    Conic e = ellipse(r.uniform(-s, s), r.uniform(-s, s), ex, ey, A, B, r.next() % 4 != 0);
    double cx, cy; rdir(r, cx, cy);
    double R; double px, py;
    switch (r.next() % 4) {
      case 0: R = A; px = e.px; py = e.py; break;                 // touches at the major vertices
      case 1: R = B; px = e.px; py = e.py; break;                 // touches at the minor vertices
      case 2: R = r.uniform(0.2, 1.5) * A; px = e.px + r.uniform(-A, A); py = e.py + r.uniform(-A, A); break;
      default: {  // tangent outside at a point
        double t = r.uniform(0, 2 * M_PI);
        gp_Pnt2d P; gp_Vec2d V1, V2;
        ElCLib::D2(t, e.elips(), P, V1, V2);
        gp_Dir2d N(-V1.Y(), V1.X());
        R = r.uniform(0.1, 1) * B;
        double side = coin(r) ? 1 : -1;
        px = P.X() + side * N.X() * R; py = P.Y() + side * N.Y() * R;
      }
    }
    Conic c = circle(px, py, cx, cy, R, r.next() % 4 != 0);
    double tol = tolpick(r);
    double t1 = pick(r, {tol, 1e-7, 0.0});
    run(c, arcdom(r, c, t1), e, arcdom(r, e, t1), tolpick(r), tol, r.next() % 4 == 0);
  }
}

static void ellipse_ellipse(Rng &r) {
  for (int i = 0; i < 1200; ++i) {
    double s = scalepick(r);
    double A = s * r.uniform(0.2, 2), B = A * pick(r, {1.0, 0.5, r.uniform(0.05, 1.0)});
    double ex, ey; rdir(r, ex, ey);
    Conic e1 = ellipse(r.uniform(-s, s), r.uniform(-s, s), ex, ey, A, B, r.next() % 4 != 0);
    Conic e2;
    switch (r.next() % 4) {
      case 0: e2 = e1; e2.sense = coin(r); break;  // identical (or reversed)
      case 1: { double fx, fy; rdir(r, fx, fy); e2 = ellipse(e1.px, e1.py, fx, fy, A, B, coin(r)); break; }  // rotated, same centre
      default: {
        double fx, fy; rdir(r, fx, fy);
        double A2 = s * r.uniform(0.2, 2), B2 = A2 * r.uniform(0.1, 1.0);
        e2 = ellipse(e1.px + r.uniform(-A, A), e1.py + r.uniform(-A, A), fx, fy, A2, B2, coin(r));
      }
    }
    double tol = tolpick(r);
    double t1 = pick(r, {tol, 1e-7, 0.0});
    run(e1, arcdom(r, e1, t1), e2, arcdom(r, e2, t1), tolpick(r), tol, r.next() % 4 == 0);
  }
}

int main() {
  out.begin("int2d_conic");
  Rng r(0x1d2c0);
  line_line(r);
  line_circle(r);
  circle_circle(r);
  line_ellipse(r);
  circle_ellipse(r);
  ellipse_ellipse(r);
  out.end();
}
