// Benchmark for occt-approx against OCCT 8.0.2 (pair: crates/occt-approx/examples/bench.rs). Same inputs
// (splitmix64, seed 0xa9910b), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden:
//   make -C oracle bin/approx_bench && oracle/bin/approx_bench
#include "oracle.hxx"
#include <AppDef_Compute.hxx>
#include <AppDef_MultiLine.hxx>
#include <AppParCurves_MultiBSpCurve.hxx>
#include <AppDef_TheLeastSquares.hxx>
#include <Geom2dAPI_PointsToBSpline.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <Geom_BSplineCurve.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>
#include <vector>

static const int N = 64;
static volatile double sink;
typedef std::vector<std::array<double, 3>> S3;

template <class F> static void bench(const char *name, int reps, const F &f) {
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
  std::printf("%-26s %11.0f  %.17e\n", name, best, sum);
}

static S3 sample(oracle::Rng &r, int np) {
  double a = r.uniform(1, 3), b = r.uniform(0.5, 2), c = r.uniform(-1, 1);
  double noise = r.uniform(0, 1e-3);
  S3 out;
  for (int j = 0; j < np; ++j) {
    double t = double(j) / double(np - 1) * 6.0;
    double x = 10. * t + r.uniform(-noise, noise);
    double y = a * std::sin(b * t) + r.uniform(-noise, noise);
    double z = c * t * t + r.uniform(-noise, noise);
    out.push_back({x, y, z});
  }
  return out;
}

int main() {
  oracle::Rng r(0xa9910b);
  std::vector<S3> s40, s30, s2;
  for (int i = 0; i < N; ++i) s40.push_back(sample(r, 40));
  for (int i = 0; i < N; ++i) s30.push_back(sample(r, 30));
  for (int i = 0; i < N; ++i) s2.push_back(sample(r, 30));

  bench("GeomAPI_Interpolate 40", 20, [&](int i) {
    occ::handle<TColgp_HArray1OfPnt> P = new TColgp_HArray1OfPnt(1, 40);
    for (int j = 0; j < 40; ++j) P->SetValue(j + 1, gp_Pnt(s40[i][j][0], s40[i][j][1], s40[i][j][2]));
    GeomAPI_Interpolate it(P, false, 1e-7);
    it.Perform();
    occ::handle<Geom_BSplineCurve> c = it.Curve();
    double s = 0;
    for (int j = 1; j <= c->NbPoles(); ++j) { gp_Pnt q = c->Pole(j); s += q.X() + q.Y() + q.Z(); }
    return s;
  });
  bench("LeastSquare Bezier 30/d6", 50, [&](int i) {
    NCollection_Array1<gp_Pnt> P(1, 30);
    for (int j = 0; j < 30; ++j) P(j + 1) = gp_Pnt(s30[i][j][0], s30[i][j][1], s30[i][j][2]);
    AppDef_MultiLine ml(P);
    math_Vector par(1, 30);
    for (int j = 0; j < 30; ++j) par(j + 1) = double(j) / 29.0;
    AppDef_TheLeastSquares l(ml, 1, 30, AppParCurves_PassPoint, AppParCurves_PassPoint, par, 7);
    l.Perform(par);
    double F, e3, e2;
    l.Error(F, e3, e2);
    const math_Matrix &M = l.Poles();
    double s = 0;
    // Row by row: the sum is order-sensitive and occt-math's Matrix::as_slice is row-major.
    for (int a = M.LowerRow(); a <= M.UpperRow(); ++a)
      for (int b = M.LowerCol(); b <= M.UpperCol(); ++b) s += M(a, b);
    return s + F;
  });
  bench("PointsToBSpline 3D 40", 5, [&](int i) {
    NCollection_Array1<gp_Pnt> P(1, 40);
    for (int j = 0; j < 40; ++j) P(j + 1) = gp_Pnt(s40[i][j][0], s40[i][j][1], s40[i][j][2]);
    GeomAPI_PointsToBSpline a(P, Approx_ChordLength, 3, 8, GeomAbs_C2, 1e-3);
    occ::handle<Geom_BSplineCurve> c = a.Curve();
    double s = 0;
    for (int j = 1; j <= c->NbPoles(); ++j) { gp_Pnt q = c->Pole(j); s += q.X() + q.Y() + q.Z(); }
    for (int j = 1; j <= c->NbKnots(); ++j) s += c->Knot(j);
    return s;
  });
  bench("AppDef_Compute 40 (grad)", 2, [&](int i) {
    NCollection_Array1<gp_Pnt> P(1, 40);
    for (int j = 0; j < 40; ++j) P(j + 1) = gp_Pnt(s40[i][j][0], s40[i][j][1], s40[i][j][2]);
    AppDef_MultiLine ml(P);
    AppDef_Compute cl(4, 8, 1e-3, 1e-6, 5, true, Approx_ChordLength, false);
    cl.Perform(ml);
    const AppParCurves_MultiBSpCurve &sp = cl.SplineValue();
    double s = 0;
    for (int j = 1; j <= sp.NbPoles(); ++j) { gp_Pnt q = sp.Pole(1, j); s += q.X() + q.Y() + q.Z(); }
    for (int j = sp.Knots().Lower(); j <= sp.Knots().Upper(); ++j) s += sp.Knots()(j);
    return s;
  });
  bench("PointsToBSpline 2D grad", 2, [&](int i) {
    NCollection_Array1<gp_Pnt2d> P(1, 30);
    for (int j = 0; j < 30; ++j) P(j + 1) = gp_Pnt2d(s2[i][j][0], s2[i][j][1]);
    Geom2dAPI_PointsToBSpline a(P, Approx_ChordLength, 3, 8, GeomAbs_C2, 1e-2);
    occ::handle<Geom2d_BSplineCurve> c = a.Curve();
    double s = 0;
    for (int j = 1; j <= c->NbPoles(); ++j) { gp_Pnt2d q = c->Pole(j); s += q.X() + q.Y(); }
    for (int j = 1; j <= c->NbKnots(); ++j) s += c->Knot(j);
    return s;
  });
}
