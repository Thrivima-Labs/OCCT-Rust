// Benchmark for occt-approx2 against OCCT 8.0.2 (pair: crates/occt-approx2/examples/bench.rs). Same inputs
// (splitmix64, seed 0xa2b3), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden:
//   make -C oracle bin/approx2_bench && oracle/bin/approx2_bench
#include "oracle.hxx"
#include <AppDef_MultiLine.hxx>
#include <AppDef_MultiPointConstraint.hxx>
#include <AppDef_ResConstraintOfMyGradientOfCompute.hxx>
#include <AppParCurves.hxx>
#include <AppParCurves_ConstraintCouple.hxx>
#include <AppParCurves_MultiCurve.hxx>
#include <AppParCurves_MultiPoint.hxx>
#include <Approx_Curve3d.hxx>
#include <Approx_CurveOnSurface.hxx>
#include <Approx_SameParameter.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <PLib_JacobiPolynomial.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <math_Matrix.hxx>
#include <math_Uzawa.hxx>
#include <math_Vector.hxx>
#include <vector>

static const int N = 32;
static volatile double sink;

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

static double vsum(const math_Vector &v) { double s = 0; for (int i = v.Lower(); i <= v.Upper(); ++i) s += v(i); return s; }
static double sum2(const occ::handle<Geom2d_BSplineCurve> &c) { double s = 0; for (int i = 1; i <= c->NbPoles(); ++i) s += c->Pole(i).X() + c->Pole(i).Y(); return s; }
static double sum3(const occ::handle<Geom_BSplineCurve> &c) { double s = 0; for (int i = 1; i <= c->NbPoles(); ++i) s += c->Pole(i).X() + c->Pole(i).Y() + c->Pole(i).Z(); return s; }

struct Edge {
  occ::handle<Geom_BSplineSurface> s;
  occ::handle<Geom2d_BSplineCurve> c2d;
  occ::handle<Geom_BSplineCurve> c3d;
};

int main() {
  oracle::Rng r(0xa2b3);
  const int deg = 3, nks = 8, nps = nks + deg - 1;
  NCollection_Array1<double> ks(1, nks);
  NCollection_Array1<int> ms(1, nks);
  for (int i = 1; i <= nks; ++i) { ks(i) = i - 1; ms(i) = (i == 1 || i == nks) ? deg + 1 : 1; }
  std::vector<Edge> edges;
  for (int e = 0; e < N; ++e) {
    NCollection_Array2<gp_Pnt> sp(1, nps, 1, nps);
    for (int i = 1; i <= nps; ++i)
      for (int j = 1; j <= nps; ++j) sp(i, j) = gp_Pnt(i, j, r.uniform(-1, 1));
    occ::handle<Geom_BSplineSurface> s = new Geom_BSplineSurface(sp, ks, ks, ms, ms, deg, deg);
    NCollection_Array1<gp_Pnt2d> p2(1, 6);
    for (int k = 0; k < 6; ++k) {
      double x = 0.5 + 6.0 * k / 5.0 + r.uniform(-0.3, 0.3);
      double y = r.uniform(0.5, 6.5);
      p2(k + 1) = gp_Pnt2d(x, y);
    }
    NCollection_Array1<double> k2(1, 4);
    k2(1) = 0; k2(2) = 1.0 / 3.0; k2(3) = 2.0 / 3.0; k2(4) = 1;
    NCollection_Array1<int> m2(1, 4);
    m2(1) = 4; m2(2) = 1; m2(3) = 1; m2(4) = 4;
    occ::handle<Geom2d_BSplineCurve> c2d = new Geom2d_BSplineCurve(p2, k2, m2, 3);
    GeomAdaptor_Surface sa(s);
    double amp = r.uniform(0.02, 0.08);
    occ::handle<TColgp_HArray1OfPnt> pts = new TColgp_HArray1OfPnt(1, 25);
    for (int j = 0; j < 25; ++j) {
      double t = j / 24.0;
      double w = t + amp * std::sin(M_PI * t);
      gp_Pnt2d uv = c2d->Value(w);
      pts->SetValue(j + 1, sa.Value(uv.X(), uv.Y()));
    }
    GeomAPI_Interpolate it(pts, false, 1e-7);
    it.Perform();
    edges.push_back({s, c2d, it.Curve()});
  }

  bench("SameParameter", 2, [&](int i) {
    const Edge &e = edges[i];
    Approx_SameParameter sp(e.c3d, e.c2d, e.s, 1e-5);
    double s = sp.TolReached();
    if (!sp.Curve2d().IsNull()) {
      occ::handle<Geom2d_BSplineCurve> b = occ::down_cast<Geom2d_BSplineCurve>(sp.Curve2d());
      if (!b.IsNull()) s += sum2(b);
    }
    return s;
  });
  bench("Approx_CurveOnSurface", 2, [&](int i) {
    const Edge &e = edges[i];
    occ::handle<Geom2dAdaptor_Curve> c = new Geom2dAdaptor_Curve(e.c2d, 0.0, 1.0);
    occ::handle<GeomAdaptor_Surface> s = new GeomAdaptor_Surface(e.s);
    Approx_CurveOnSurface a(c, s, 0.0, 1.0, 1e-5);
    a.Perform(16, 14, GeomAbs_C1, false, false);
    double v = a.MaxError3d();
    if (!a.Curve3d().IsNull()) v += sum3(a.Curve3d());
    if (!a.Curve2d().IsNull()) v += sum2(a.Curve2d());
    return v;
  });
  bench("Approx_Curve3d C2", 2, [&](int i) {
    occ::handle<GeomAdaptor_Curve> c = new GeomAdaptor_Curve(edges[i].c3d);
    Approx_Curve3d a(c, 1e-7, GeomAbs_C2, 30, 9);
    double v = a.MaxError();
    if (!a.Curve().IsNull()) v += sum3(a.Curve());
    return v;
  });

  std::vector<std::vector<double>> jac(N);
  for (int i = 0; i < N; ++i)
    for (int k = 0; k < 3 * 31; ++k) jac[i].push_back(r.uniform(-1, 1) * 1e-3);
  PLib_JacobiPolynomial jp(30, GeomAbs_C1);
  bench("Jacobi ReduceDegree 30", 200, [&](int i) {
    int d;
    double e;
    jp.ReduceDegree(3, 20, 1e-6, jac[i][0], d, e);
    return d + e;
  });
  bench("Jacobi ToCoefficients 30", 200, [&](int i) {
    NCollection_Array1<double> j(jac[i][0], 1, 3 * 31), c(1, 3 * 31);
    c.Init(0.0);
    jp.ToCoefficients(3, 30, j, c);
    double s = 0;
    for (int k = 1; k <= 3 * 31; ++k) s += c(k);
    return s;
  });

  struct Sys { math_Matrix c; math_Vector s, x; };
  std::vector<Sys> sys;
  for (int n = 0; n < N; ++n) {
    math_Matrix c(1, 12, 1, 40);
    for (int i = 1; i <= 12; ++i) for (int j = 1; j <= 40; ++j) c(i, j) = r.uniform(-3, 3);
    math_Vector s(1, 12), x(1, 40);
    for (int i = 1; i <= 12; ++i) s(i) = r.uniform(-5, 5);
    for (int i = 1; i <= 40; ++i) x(i) = r.uniform(-5, 5);
    sys.push_back({c, s, x});
  }
  bench("Uzawa direct 12x40", 50, [&](int i) {
    math_Uzawa u(sys[i].c, sys[i].s, sys[i].x, 1e-9, 1e-9, 500);
    math_Vector d(1, 12);
    u.Duale(d);
    return vsum(u.Value()) + vsum(d);
  });
  bench("Uzawa iterative 6+6 x40", 5, [&](int i) {
    math_Uzawa u(sys[i].c, sys[i].s, sys[i].x, 6, 6, 1e-6, 1e-4, 300);
    math_Vector d(1, 12);
    u.Duale(d);
    return (u.IsDone() ? double(u.NbIterations()) : -1.0) + vsum(d);
  });

  const int np = 30, dg = 7;
  std::vector<AppDef_MultiLine> lines;
  std::vector<std::vector<gp_Pnt>> curves;  // the starting poles (a MultiCurve copy shares its poles)
  for (int n = 0; n < N; ++n) {
    AppDef_MultiLine ml(np);
    for (int i = 1; i <= np; ++i) {
      double t = (i - 1.0) / (np - 1);
      double x = 10. * t + r.uniform(-0.1, 0.1);
      double y = std::sin(3. * t) + r.uniform(-0.1, 0.1);
      double z = r.uniform(-0.5, 0.5);
      AppDef_MultiPointConstraint m(1, 0);
      m.SetPoint(1, gp_Pnt(x, y, z));
      if (i == 10) {
        double ty = r.uniform(-0.5, 0.5);
        double tz = r.uniform(-0.5, 0.5);
        m.SetTang(1, gp_Vec(1.0, ty, tz));
      }
      ml.SetValue(i, m);
    }
    std::vector<gp_Pnt> sc;
    for (int j = 1; j <= dg + 1; ++j) {
      double x = r.uniform(-1, 11);
      double y = r.uniform(-2, 2);
      double z = r.uniform(-2, 2);
      sc.push_back(gp_Pnt(x, y, z));
    }
    lines.push_back(ml);
    curves.push_back(sc);
  }
  occ::handle<NCollection_HArray1<AppParCurves_ConstraintCouple>> cons = new NCollection_HArray1<AppParCurves_ConstraintCouple>(1, 4);
  cons->SetValue(1, AppParCurves_ConstraintCouple(1, AppParCurves_PassPoint));
  cons->SetValue(2, AppParCurves_ConstraintCouple(10, AppParCurves_TangencyPoint));
  cons->SetValue(3, AppParCurves_ConstraintCouple(15, AppParCurves_PassPoint));
  cons->SetValue(4, AppParCurves_ConstraintCouple(np, AppParCurves_PassPoint));
  math_Vector U(1, np);
  for (int i = 1; i <= np; ++i) U(i) = (i - 1.0) / (np - 1);
  math_Matrix A(1, np, 1, dg + 1), DA(1, np, 1, dg + 1);
  AppParCurves::Bernstein(dg + 1, U, A, DA);
  bench("ResolConstraint 30/d7", 50, [&](int i) {
    AppParCurves_MultiCurve sc(dg + 1);
    for (int j = 1; j <= dg + 1; ++j) {
      AppParCurves_MultiPoint mp(1, 0);
      mp.SetPoint(1, curves[i][j - 1]);
      sc.SetValue(j, mp);
    }
    AppDef_ResConstraintOfMyGradientOfCompute rc(lines[i], sc, 1, np, cons, A, DA, 1e-9);
    gp_Pnt p = sc.Value(4).Point(1);
    return vsum(rc.Duale()) + p.X() + p.Y() + p.Z();
  });
  return 0;
}
