// Oracle for Geom2dConvert_ApproxCurve: random 2D curves (lines, circles, ellipses, hyperbolas, parabolas,
// Beziers, B-splines including C0/periodic/rational, trimmed curves), orders C0/C1/C2, various tolerances,
// max segments and max degrees.
#include "projapprox_common.hxx"
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2dConvert_ApproxCurve.hxx>

using namespace pa;

namespace {
void put2d(V &e, const gp_Pnt2d &p) { put(e, p.X(), p.Y()); }

occ::handle<Geom2d_Curve> genCurve2d(Rng &r, V &enc, int kind) {
  gp_Pnt2d o(r.uniform(-10, 10), r.uniform(-10, 10));
  double ang = r.uniform(-M_PI, M_PI);
  gp_Dir2d d(std::cos(ang), std::sin(ang));
  gp_Ax2d ax(o, d);
  gp_Ax22d ax2(o, d, (r.next() % 2) ? gp_Dir2d(-d.Y(), d.X()) : gp_Dir2d(d.Y(), -d.X()));
  put(enc, (double)kind);
  switch (kind) {
    case 0: {
      double t1 = r.uniform(-5, 0), t2 = t1 + r.uniform(0.5, 10);
      put(enc, o.X(), o.Y(), d.X(), d.Y(), t1, t2);
      return new Geom2d_TrimmedCurve(new Geom2d_Line(ax), t1, t2);
    }
    case 1: {
      double rad = r.uniform(0.5, 15);
      double t1 = r.uniform(-3, 3), t2 = t1 + r.uniform(0.3, 6.0);
      put(enc, o.X(), o.Y(), d.X(), d.Y(), ax2.YDirection().X(), ax2.YDirection().Y(), rad, t1, t2);
      return new Geom2d_TrimmedCurve(new Geom2d_Circle(ax2, rad), t1, t2);
    }
    case 2: {
      double a = r.uniform(2, 12), b = r.uniform(0.5, a - 0.1);
      double t1 = r.uniform(-3, 3), t2 = t1 + r.uniform(0.3, 5.5);
      put(enc, o.X(), o.Y(), d.X(), d.Y(), ax2.YDirection().X(), ax2.YDirection().Y(), a, b, t1, t2);
      return new Geom2d_TrimmedCurve(new Geom2d_Ellipse(ax2, a, b), t1, t2);
    }
    case 3: {
      double a = r.uniform(0.5, 6), b = r.uniform(0.5, 6);
      double t1 = r.uniform(-2, 0), t2 = t1 + r.uniform(0.3, 3.0);
      put(enc, o.X(), o.Y(), d.X(), d.Y(), ax2.YDirection().X(), ax2.YDirection().Y(), a, b, t1, t2);
      return new Geom2d_TrimmedCurve(new Geom2d_Hyperbola(ax2, a, b), t1, t2);
    }
    case 4: {
      double f = r.uniform(0.5, 6);
      double t1 = r.uniform(-4, 0), t2 = t1 + r.uniform(0.5, 6.0);
      put(enc, o.X(), o.Y(), d.X(), d.Y(), ax2.YDirection().X(), ax2.YDirection().Y(), f, t1, t2);
      return new Geom2d_TrimmedCurve(new Geom2d_Parabola(ax2, f), t1, t2);
    }
    case 5: {
      int deg = 1 + (int)(r.next() % 6);
      int np = deg + 1;
      bool rat = (r.next() % 2 == 0);
      NCollection_Array1<gp_Pnt2d> poles(1, np);
      NCollection_Array1<double> weights(1, np);
      put(enc, (double)np, rat ? 1.0 : 0.0);
      for (int i = 1; i <= np; ++i) {
        poles(i) = gp_Pnt2d(r.uniform(-10, 10), r.uniform(-10, 10));
        put2d(enc, poles(i));
        weights(i) = rat ? r.uniform(0.3, 3.0) : 1.0;
      }
      if (rat) for (int i = 1; i <= np; ++i) put(enc, weights(i));
      return rat ? new Geom2d_BezierCurve(poles, weights) : new Geom2d_BezierCurve(poles);
    }
    default: {
      int deg = 1 + (int)(r.next() % 4);
      int nk = 3 + (int)(r.next() % 5);
      bool rat = (r.next() % 2 == 0);
      NCollection_Array1<double> knots(1, nk);
      NCollection_Array1<int> mults(1, nk);
      double cur = r.uniform(-2, 2);
      for (int i = 1; i <= nk; ++i) {
        if (i > 1) cur += r.uniform(0.3, 2.0);
        knots(i) = cur;
        if (i == 1 || i == nk) mults(i) = deg + 1;
        else if (r.next() % 3 == 0) mults(i) = deg; // C0 interior knot
        else mults(i) = 1 + (int)(r.next() % deg);
      }
      int np = -deg - 1;
      for (int i = 1; i <= nk; ++i) np += mults(i);
      NCollection_Array1<gp_Pnt2d> poles(1, np);
      NCollection_Array1<double> weights(1, np);
      for (int i = 1; i <= np; ++i) {
        poles(i) = gp_Pnt2d(r.uniform(-10, 10), r.uniform(-10, 10));
        weights(i) = rat ? r.uniform(0.3, 3.0) : 1.0;
      }
      put(enc, (double)deg, rat ? 1.0 : 0.0, (double)nk, (double)np);
      for (int i = 1; i <= nk; ++i) put(enc, knots(i), (double)mults(i));
      for (int i = 1; i <= np; ++i) put2d(enc, poles(i));
      if (rat) for (int i = 1; i <= np; ++i) put(enc, weights(i));
      return rat ? new Geom2d_BSplineCurve(poles, weights, knots, mults, deg, false)
                 : new Geom2d_BSplineCurve(poles, knots, mults, deg, false);
    }
  }
}
} // namespace

int main() {
  Writer w("projapprox_g2d_approx");
  Runner run{w};
  Rng r(0x62D4990Cu);
  static const GeomAbs_Shape orders[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2};
  for (int kind = 0; kind < 7; ++kind) {
    for (int n = 0; n < 60; ++n) {
      V enc;
      occ::handle<Geom2d_Curve> c = genCurve2d(r, enc, kind);
      double tol = std::pow(10.0, r.uniform(-6, -2));
      int oi = (int)(r.next() % 3);
      int max_seg = 1 + (int)(r.next() % 20);
      int max_deg = 2 + (int)(r.next() % 10);
      if (orders[oi] == GeomAbs_C1 && max_deg < 3) max_deg = 3;
      if (orders[oi] == GeomAbs_C2 && max_deg < 5) max_deg = 5;
      V in = enc;
      put(in, tol, (double)oi, (double)max_seg, (double)max_deg);
      run("g2d_approx", in, [&] {
        Geom2dConvert_ApproxCurve ap(c, tol, orders[oi], max_seg, max_deg);
        V o;
        put(o, ap.IsDone() ? 1.0 : 0.0, ap.HasResult() ? 1.0 : 0.0, ap.MaxError());
        if (ap.HasResult() && !ap.Curve().IsNull()) put2dBS(o, ap.Curve());
        return o;
      });
    }
  }
  return 0;
}
