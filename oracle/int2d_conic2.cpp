// IntCurve_IntConicConic on the pairs with a parabola or a hyperbola (IntAna2d bounds + implicit/parametric
// intersector): line, circle, ellipse, parabola, hyperbola against parabolas and hyperbolas, with tangencies,
// lines parallel to the axis or an asymptote, identical curves, bounded / half / infinite domains.
// Case format: as oracle/int2d_conic.cpp.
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
    switch (a.kind * 10 + b.kind) {
      case 4: I.Perform(a.lin(), D1, b.parab(), D2, tc, t); break;
      case 3: I.Perform(a.lin(), D1, b.hypr(), D2, tc, t); break;
      case 14: I.Perform(a.circ(), D1, b.parab(), D2, tc, t); break;
      case 13: I.Perform(a.circ(), D1, b.hypr(), D2, tc, t); break;
      case 24: I.Perform(a.elips(), D1, b.parab(), D2, tc, t); break;
      case 23: I.Perform(a.elips(), D1, b.hypr(), D2, tc, t); break;
      case 44: I.Perform(a.parab(), D1, b.parab(), D2, tc, t); break;
      case 43: I.Perform(a.parab(), D1, b.hypr(), D2, tc, t); break;
      case 33: I.Perform(a.hypr(), D1, b.hypr(), D2, tc, t); break;
      default: throw Standard_Failure("pair");
    }
    s += result(I);
  } catch (Standard_Failure &) {
    s += "\"e\":1";
  }
  out.case_(s + "}");
}

static double tolpick(Rng &r) { return pick(r, {1e-7, 1e-7, 1e-7, 0.0, 1e-9, 1e-5, 1e-3}); }

static Conic mk(int kind, double px, double py, double dx, double dy, bool s, double r1, double r2) {
  Conic c; c.kind = kind; c.px = px; c.py = py; c.dx = dx; c.dy = dy; c.sense = s; c.r1 = r1; c.r2 = r2; return c;
}

// A domain on an open curve: bounded [a, b], half or infinite.
static Dom opendom(Rng &r, const Conic &c, double a, double b, double tol) {
  if (a > b) std::swap(a, b);
  Dom d = bounded(c, a, b, tol, tol);
  switch (r.next() % 8) {
    case 0: d.status = 0; break;
    case 1: d.status = 1; break;
    case 2: d.status = 2; break;
    default: break;
  }
  return d;
}
static Dom arcdom(Rng &r, const Conic &c, double tol) {
  double a = r.uniform(-1, 7), span = r.next() % 4 == 0 ? 2 * M_PI : r.uniform(0.2, 2 * M_PI);
  Dom d = bounded(c, a, a + span, tol, tol);
  if (r.next() % 4 == 0) { d.closed = true; d.eq0 = a; d.eq1 = a + 2 * M_PI; }
  return d;
}
// Parameter range for a parabola (scale s) or hyperbola.
static void prange(Rng &r, const Conic &c, double s, double &a, double &b) {
  if (c.kind == 4) { a = -r.uniform(0.1, 4) * s; b = r.uniform(0.1, 4) * s; }
  else { a = -r.uniform(0.1, 3); b = r.uniform(0.1, 3); }
  if (r.next() % 4 == 0) a = -a * 0.5;  // a range on one side
}

static Conic open_conic(Rng &r, double s, int kind) {
  double dx, dy; rdir(r, dx, dy);
  if (kind == 4) return mk(4, r.uniform(-s, s), r.uniform(-s, s), dx, dy, r.next() % 4 != 0, s * r.uniform(0.05, 2), 0);
  double A = s * r.uniform(0.1, 2);
  return mk(3, r.uniform(-s, s), r.uniform(-s, s), dx, dy, r.next() % 4 != 0, A, A * pick(r, {1.0, 0.5, r.uniform(0.1, 3)}));
}

// A line tangent to / near the open curve c at parameter u, or random.
static Conic line_near(Rng &r, const Conic &c, double s) {
  double u = c.kind == 4 ? r.uniform(-2, 2) * s : r.uniform(-2, 2);
  gp_Pnt2d P; gp_Vec2d V;
  if (c.kind == 4) ElCLib::D1(u, c.parab(), P, V); else ElCLib::D1(u, c.hypr(), P, V);
  gp_Dir2d D(V), N(-V.Y(), V.X());
  double off = pick(r, {0.0, 0.0, 1e-12, -1e-9, 1e-7, -1e-7, 2e-7, 1e-5, -1e-3}) * s;
  switch (r.next() % 5) {
    case 0: case 1: return mk(0, P.X() + N.X() * off, P.Y() + N.Y() * off, D.X(), D.Y(), true, 0, 0);
    case 2: {  // parallel to the axis (parabola) or an asymptote (hyperbola)
      double ax = c.dx, ay = c.dy;
      if (c.kind == 3) {
        double ang = std::atan2(c.r2, c.r1) * (coin(r) ? 1 : -1);
        double ca = std::cos(ang), sa = std::sin(ang);
        ax = c.dx * ca - c.dy * sa; ay = c.dx * sa + c.dy * ca;
      }
      return mk(0, P.X() + r.uniform(-s, s) * 0.1, P.Y(), ax, ay, true, 0, 0);
    }
    default: { double dx, dy; rdir(r, dx, dy); return mk(0, P.X() + r.uniform(-s, s), P.Y() + r.uniform(-s, s), dx, dy, true, 0, 0); }
  }
}

int main() {
  out.begin("int2d_conic2");
  Rng r(0x1d2c2);
  for (int i = 0; i < 4000; ++i) {
    double s = pick(r, {1.0, 1.0, 10.0, 0.1});
    double tol = tolpick(r);
    double tc = tolpick(r);
    bool rev = r.next() % 4 == 0;
    int b = coin(r) ? 4 : 3;
    Conic c2 = open_conic(r, s, b);
    double pa, pb;
    prange(r, c2, s, pa, pb);
    Dom d2 = opendom(r, c2, pa, pb, pick(r, {tol, 1e-7, 0.0}));
    int a = (int)(r.next() % 5);
    if (a == 3 && b == 4) a = 4;  // Hypr/Parab is not a Perform: use Parab/Hypr below
    Conic c1;
    Dom d1;
    switch (a) {
      case 0: {
        c1 = line_near(r, c2, s);
        double u0 = ElCLib::Parameter(c1.lin(), c2.value(0.5 * (pa + pb)));
        d1 = opendom(r, c1, u0 - r.uniform(0.1, 5) * s, u0 + r.uniform(0.1, 5) * s, pick(r, {tol, 1e-7, 0.0}));
        break;
      }
      case 1: {
        double R = s * r.uniform(0.1, 2);
        gp_Pnt2d P = c2.value(r.uniform(pa, pb));
        double dx, dy; rdir(r, dx, dy);
        double off = pick(r, {0.0, R, R, 0.5 * R, R + 1e-7});
        c1 = mk(1, P.X() + off * dx, P.Y() + off * dy, dx, dy, coin(r), R, 0);
        d1 = arcdom(r, c1, pick(r, {tol, 1e-7, 0.0}));
        break;
      }
      case 2: {
        double A = s * r.uniform(0.2, 2), B = A * r.uniform(0.1, 1);
        gp_Pnt2d P = c2.value(r.uniform(pa, pb));
        double dx, dy; rdir(r, dx, dy);
        c1 = mk(2, P.X() + r.uniform(-A, A), P.Y() + r.uniform(-A, A), dx, dy, coin(r), A, B);
        d1 = arcdom(r, c1, pick(r, {tol, 1e-7, 0.0}));
        break;
      }
      case 3: {  // hyperbola / hyperbola
        c1 = r.next() % 3 == 0 ? c2 : open_conic(r, s, 3);
        double qa, qb; prange(r, c1, s, qa, qb);
        d1 = opendom(r, c1, qa, qb, pick(r, {tol, 1e-7, 0.0}));
        break;
      }
      default: {  // parabola against parabola / hyperbola
        if (b == 4 && r.next() % 3 == 0) { c1 = c2; c1.px += pick(r, {0.0, 0.0, 1e-9, 1e-3}) * s; }
        else c1 = open_conic(r, s, 4);
        double qa, qb; prange(r, c1, s, qa, qb);
        d1 = opendom(r, c1, qa, qb, pick(r, {tol, 1e-7, 0.0}));
      }
    }
    run(c1, d1, c2, d2, tc, tol, rev);
  }
  out.end();
}
