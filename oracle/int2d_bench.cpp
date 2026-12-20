// Benchmark for occt-int2d against OCCT 8.0.2 (pair: crates/occt-int2d/examples/bench.rs). Same inputs
// (splitmix64, seed 0x1d2b), same loops:
//  - cc_<pair>: IntCurve_IntConicConic::Perform on bounded domains for each analytic pair kind;
//  - api_bspl_<conic>: Geom2dAPI_InterCurveCurve of a cubic B-spline (7 poles) with a trimmed line / a circle
//    (the conic / parametric path: IntImpParGen_Intersector and the point projection).
// Prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it directly,
//   make -C oracle bin/int2d_bench && oracle/bin/int2d_bench
#include "oracle.hxx"
#include <ElCLib.hxx>
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <IntCurve_IntConicConic.hxx>
#include <IntRes2d_Domain.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <NCollection_Array1.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab2d.hxx>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

static const int N = 1024;
static volatile double sink;

template <class F> static void bench(const std::string &name, int reps, const F &f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int r = 0; r < reps; ++r)
      for (int i = 0; i < N; ++i) s += f(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double(reps) * N);
    if (ns < best) best = ns;
    sum = s;
  }
  sink = sum;
  std::printf("%-28s %10.2f  %.17g\n", name.c_str(), best, sum);
}

static gp_Ax2d ax(oracle::Rng &r) {
  double x = r.uniform(-1, 1), y = r.uniform(-1, 1), a = r.uniform(-M_PI, M_PI);
  return gp_Ax2d(gp_Pnt2d(x, y), gp_Dir2d(std::cos(a), std::sin(a)));
}
static double sum(const IntRes2d_Intersection &I) {
  double s = I.NbPoints() + 10.0 * I.NbSegments();
  for (int k = 1; k <= I.NbPoints(); ++k) s += I.Point(k).ParamOnFirst();
  return s;
}

int main() {
  oracle::Rng r(0x1d2b);
  std::vector<gp_Lin2d> L1, L2;
  std::vector<gp_Circ2d> C1, C2;
  std::vector<gp_Elips2d> E1, E2;
  std::vector<gp_Parab2d> P;
  std::vector<gp_Hypr2d> H;
  for (int i = 0; i < N; ++i) {
    L1.push_back(gp_Lin2d(ax(r)));
    L2.push_back(gp_Lin2d(ax(r)));
    { gp_Ax2d a = ax(r); double R = r.uniform(0.5, 2); C1.push_back(gp_Circ2d(a, R)); }
    { gp_Ax2d a = ax(r); double R = r.uniform(0.5, 2); C2.push_back(gp_Circ2d(a, R)); }
    { gp_Ax2d a = ax(r); double A = r.uniform(1, 2), B = r.uniform(0.3, 1); E1.push_back(gp_Elips2d(a, A, B)); }
    { gp_Ax2d a = ax(r); double A = r.uniform(1, 2), B = r.uniform(0.3, 1); E2.push_back(gp_Elips2d(a, A, B)); }
    { gp_Ax2d a = ax(r); double F = r.uniform(0.2, 1); P.push_back(gp_Parab2d(a, F)); }
    { gp_Ax2d a = ax(r); double A = r.uniform(0.5, 1.5), B = r.uniform(0.5, 1.5); H.push_back(gp_Hypr2d(a, A, B)); }
  }
  const double t = 1e-7;
  auto dlin = [&](const gp_Lin2d &l) { return IntRes2d_Domain(ElCLib::Value(-5, l), -5, t, ElCLib::Value(5, l), 5, t); };
  auto dcirc = [&](const gp_Circ2d &c) {
    IntRes2d_Domain d(ElCLib::Value(0, c), 0, t, ElCLib::Value(2 * M_PI, c), 2 * M_PI, t);
    d.SetEquivalentParameters(0, 2 * M_PI);
    return d;
  };
  auto delips = [&](const gp_Elips2d &c) {
    IntRes2d_Domain d(ElCLib::Value(0, c), 0, t, ElCLib::Value(2 * M_PI, c), 2 * M_PI, t);
    d.SetEquivalentParameters(0, 2 * M_PI);
    return d;
  };
  auto dparab = [&](const gp_Parab2d &c) { return IntRes2d_Domain(ElCLib::Value(-3, c), -3, t, ElCLib::Value(3, c), 3, t); };
  auto dhypr = [&](const gp_Hypr2d &c) { return IntRes2d_Domain(ElCLib::Value(-2, c), -2, t, ElCLib::Value(2, c), 2, t); };
  IntCurve_IntConicConic I;
  bench("cc_lin_lin", 200, [&](int i) { I.Perform(L1[i], dlin(L1[i]), L2[i], dlin(L2[i]), t, t); return sum(I); });
  bench("cc_lin_circ", 100, [&](int i) { I.Perform(L1[i], dlin(L1[i]), C1[i], dcirc(C1[i]), t, t); return sum(I); });
  bench("cc_circ_circ", 100, [&](int i) { I.Perform(C1[i], dcirc(C1[i]), C2[i], dcirc(C2[i]), t, t); return sum(I); });
  bench("cc_lin_elips", 50, [&](int i) { I.Perform(L1[i], dlin(L1[i]), E1[i], delips(E1[i]), t, t); return sum(I); });
  bench("cc_circ_elips", 5, [&](int i) { I.Perform(C1[i], dcirc(C1[i]), E1[i], delips(E1[i]), t, t); return sum(I); });
  bench("cc_elips_elips", 5, [&](int i) { I.Perform(E1[i], delips(E1[i]), E2[i], delips(E2[i]), t, t); return sum(I); });
  bench("cc_lin_parab", 5, [&](int i) { I.Perform(L1[i], dlin(L1[i]), P[i], dparab(P[i]), t, t); return sum(I); });
  bench("cc_lin_hypr", 5, [&](int i) { I.Perform(L1[i], dlin(L1[i]), H[i], dhypr(H[i]), t, t); return sum(I); });
  bench("cc_circ_parab", 5, [&](int i) { I.Perform(C1[i], dcirc(C1[i]), P[i], dparab(P[i]), t, t); return sum(I); });
  bench("cc_elips_hypr", 5, [&](int i) { I.Perform(E1[i], delips(E1[i]), H[i], dhypr(H[i]), t, t); return sum(I); });
  bench("cc_parab_hypr", 5, [&](int i) { I.Perform(P[i], dparab(P[i]), H[i], dhypr(H[i]), t, t); return sum(I); });

  NCollection_Array1<gp_Pnt2d> poles(1, 7);
  double px[7] = {-3, -2, -1, 0, 1, 2, 3}, py[7] = {0, 2, -2, 2, -2, 2, 0};
  for (int k = 0; k < 7; ++k) poles(k + 1) = gp_Pnt2d(px[k] * 0.5, py[k] * 0.5);
  NCollection_Array1<double> knots(1, 5);
  NCollection_Array1<int> mults(1, 5);
  for (int k = 0; k < 5; ++k) { knots(k + 1) = k; mults(k + 1) = (k == 0 || k == 4) ? 4 : 1; }
  occ::handle<Geom2d_Curve> bs = new Geom2d_BSplineCurve(poles, knots, mults, 3);
  std::vector<occ::handle<Geom2d_Curve>> GL, GC;
  for (int i = 0; i < N; ++i) {
    GL.push_back(new Geom2d_TrimmedCurve(new Geom2d_Line(L1[i].Position()), -5, 5));
    GC.push_back(new Geom2d_Circle(C1[i].Axis(), C1[i].Radius()));
  }
  auto api = [&](const Geom2dAPI_InterCurveCurve &A) {
    double s = A.NbPoints() + 10.0 * A.NbSegments();
    for (int k = 1; k <= A.Intersector().NbPoints(); ++k) s += A.Intersector().Point(k).ParamOnFirst();
    return s;
  };
  bench("api_bspl_line", 2, [&](int i) { Geom2dAPI_InterCurveCurve A(bs, GL[i], t); return api(A); });
  bench("api_bspl_circle", 1, [&](int i) { Geom2dAPI_InterCurveCurve A(bs, GC[i], t); return api(A); });
  bench("api_line_circle", 20, [&](int i) { Geom2dAPI_InterCurveCurve A(GL[i], GC[i], t); return api(A); });
  // freeform / freeform (IntCurve_IntPolyPolyGen): the B-spline against a cubic Bezier along each line
  std::vector<occ::handle<Geom2d_Curve>> GB;
  for (int i = 0; i < N; ++i) {
    const gp_Pnt2d &o = L1[i].Location();
    const gp_Dir2d &d = L1[i].Direction();
    NCollection_Array1<gp_Pnt2d> bp(1, 4);
    double a[4] = {-3, -1, 1, 3}, b[4] = {0, 1, -1, 0};
    for (int k = 0; k < 4; ++k)
      bp(k + 1) = gp_Pnt2d(o.X() + a[k] * d.X() - b[k] * d.Y(), o.Y() + a[k] * d.Y() + b[k] * d.X());
    GB.push_back(new Geom2d_BezierCurve(bp));
  }
  bench("api_bspl_bezier", 1, [&](int i) { Geom2dAPI_InterCurveCurve A(bs, GB[i], t); return api(A); });
}
