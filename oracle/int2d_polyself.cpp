// Geom2dInt_GInter::Perform(C, D, TolConf, Tol) on one freeform curve: the self-intersection path of
// IntCurve_IntPolyPolyGen (AutoIntersectionIsPossible, the one-polygon Intf_InterferencePolygon2d, sorted and
// deduplicated section points refined by ExactIntersectionPoint, tangent zones), as BRepCheck_Wire::SelfIntersect
// calls it. Cases: random Bezier and B-spline curves (open, periodic, rational), cubic Bezier loops, closed
// figure-eights and circles interpolated as periodic B-splines, and curves doubling back over themselves.
// Case: {"c": curve description (oracle/geom2d_common.hxx), "t": TolConf = Tol, "dt": the domain tolerance,
//        then the intersection result (oracle/int2d_common.hxx) or "e":1 when OCCT threw}.
#include "geom2d_common.hxx"
#include "int2d_common.hxx"
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <IntRes2d_Domain.hxx>

using oracle::Rng;
using V = std::vector<double>;
using H = occ::handle<Geom2d_Curve>;

static oracle::Out out;

static void run(const H &c, const V &a, double tol, double tol_dom) {
  std::string s = "{\"c\":" + oracle::arr(a) + ",\"t\":" + oracle::num(tol) + ",\"dt\":" + oracle::num(tol_dom) + ",";
  try {
    Geom2dAdaptor_Curve ac(c);
    Geom2dInt_GInter I;
    IntRes2d_Domain d = I.ComputeDomain(ac, tol_dom);
    I.Perform(ac, d, tol, tol);
    s += i2d::result(I);
  } catch (Standard_Failure &) {
    s += "\"e\":1";
  }
  out.case_(s + "}");
}

static double tolpick(Rng &r) { return i2d::pick(r, {1e-10, 1e-10, 1e-7, 1e-6, 1e-9, 1e-5, 1e-3}); }

static void random_curve(Rng &r) {
  V a;
  H c = r.next() % 3 == 0 ? gpo::bezier(r, a) : gpo::bspline(r, a);
  run(c, a, tolpick(r), tolpick(r));
}

// A cubic Bezier whose inner poles cross over: a loop, a cusp or an inflection depending on how far.
static void cubic_loop(Rng &r) {
  double s = i2d::pick(r, {1.0, 10.0, 0.1});
  std::vector<gp_Pnt2d> p{gp_Pnt2d(0, 0), gp_Pnt2d(r.uniform(0.5, 3) * s, r.uniform(0.2, 2) * s),
                          gp_Pnt2d(r.uniform(-2, 0.5) * s, r.uniform(0.2, 2) * s), gp_Pnt2d(s, r.uniform(-0.3, 0.3) * s)};
  V a;
  gpo::put(a, 5.0, 4.0);
  for (auto &q : p) gpo::put(a, q);
  bool rat = r.next() % 3 == 0;
  gpo::put(a, rat ? 1.0 : 0.0);
  H c;
  if (rat) {
    std::vector<double> w{1.0, r.uniform(0.5, 2), r.uniform(0.5, 2), 1.0};
    for (double x : w) gpo::put(a, x);
    c = new Geom2d_BezierCurve(gpo::arr1(p), gpo::arr1(w));
  } else {
    c = new Geom2d_BezierCurve(gpo::arr1(p));
  }
  run(c, a, tolpick(r), tolpick(r));
}

// A periodic B-spline whose poles follow a closed curve: a circle (no crossing), a figure-eight (one crossing),
// a three-leaved rose (crossings at its centre), perturbed.
static void closed_curve(Rng &r) {
  gpo::BSplDesc d;
  d.degree = 2 + (int)(r.next() % 3);
  d.periodic = true;
  d.rational = r.next() % 3 == 0;
  int n = 8 + (int)(r.next() % 16);
  double s = i2d::pick(r, {1.0, 10.0});
  int kind = (int)(r.next() % 3);
  double eps = i2d::pick(r, {0.0, 0.0, 1e-3, 0.05});
  for (int i = 0; i < n; ++i) {
    double t = 2 * M_PI * i / n;
    double x, y;
    if (kind == 0) { x = std::cos(t); y = std::sin(t); }
    else if (kind == 1) { x = std::sin(t); y = std::sin(t) * std::cos(t); }
    else { double rr = std::cos(3 * t); x = rr * std::cos(t); y = rr * std::sin(t); }
    d.poles.push_back(gp_Pnt2d(s * (x + eps * r.uniform(-1, 1)), s * (y + eps * r.uniform(-1, 1))));
    d.weights.push_back(d.rational ? r.uniform(0.5, 2) : 1.0);
  }
  for (int i = 0; i <= n; ++i) { d.knots.push_back(i); d.mults.push_back(1); }
  V a;
  gpo::put_bspl(a, d);
  H c;
  try {
    c = gpo::make_bspl(d);
  } catch (Standard_Failure &) {
    return;
  }
  run(c, a, tolpick(r), tolpick(r));
}

// An open B-spline that runs out and comes back near itself, crossing or running alongside (tangent zones).
static void doubling_back(Rng &r) {
  gpo::BSplDesc d;
  d.degree = 1 + (int)(r.next() % 4);
  d.periodic = false;
  d.rational = false;
  int half = 3 + (int)(r.next() % 5);
  double gap = i2d::pick(r, {0.0, 0.0, 1e-9, 1e-6, 1e-3, 0.1, -0.1});
  std::vector<gp_Pnt2d> out_pts;
  for (int i = 0; i < half; ++i) out_pts.push_back(gp_Pnt2d(i, r.uniform(-0.5, 0.5)));
  for (auto &p : out_pts) d.poles.push_back(p);
  d.poles.push_back(gp_Pnt2d(half - 0.5, out_pts.back().Y() + 1.0));
  for (int i = half - 1; i >= 0; --i) {
    double y = (r.next() % 2 == 0) ? out_pts[i].Y() + gap : r.uniform(-0.5, 0.5);
    d.poles.push_back(gp_Pnt2d(out_pts[i].X(), y));
  }
  int np = (int)d.poles.size();
  if (d.degree >= np) d.degree = np - 1;
  for (int i = 0; i < np; ++i) d.weights.push_back(1.0);
  int nk = np - d.degree + 1;
  for (int i = 0; i < nk; ++i) { d.knots.push_back(i); d.mults.push_back(1); }
  d.mults[0] = d.mults[nk - 1] = d.degree + 1;
  V a;
  gpo::put_bspl(a, d);
  H c;
  try {
    c = gpo::make_bspl(d);
  } catch (Standard_Failure &) {
    return;
  }
  run(c, a, tolpick(r), tolpick(r));
}

int main() {
  out.begin("int2d_polyself");
  Rng r(0x5e1f);
  for (int i = 0; i < 800; ++i) random_curve(r);
  for (int i = 0; i < 400; ++i) cubic_loop(r);
  for (int i = 0; i < 400; ++i) closed_curve(r);
  for (int i = 0; i < 400; ++i) doubling_back(r);
  out.end();
}
