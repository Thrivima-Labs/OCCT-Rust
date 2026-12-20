// Benchmark pair for occt-blend: OCCT 8.0.2 BlendFunc + ChFiKPart vs Rust.
// Single-threaded, identical splitmix64 inputs, best of 5 runs, prints checksum for parity.
#include "oracle.hxx"

#include <BlendFunc_ChAsym.hxx>
#include <BlendFunc_Chamfer.hxx>
#include <BlendFunc_ConstRad.hxx>
#include <BlendFunc_EvolRad.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>
#include <ChFiDS_SurfData.hxx>
#include <ChFiKPart_ComputeData_FilPlnCyl.hxx>
#include <functional>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Law_Linear.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

#include <algorithm>
#include <chrono>
#include <cstdio>

static double best_of_5(std::function<double()> fn, double& checksum) {
  double best = 1e30;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    checksum = fn();
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    best = std::min(best, ms);
  }
  return best;
}

int main() {
  occ::handle<GeomAdaptor_Surface> pl1 = new GeomAdaptor_Surface(new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX())));
  occ::handle<GeomAdaptor_Surface> pl2 = new GeomAdaptor_Surface(new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp::DX(), gp::DY())));
  occ::handle<GeomAdaptor_Surface> cyl = new GeomAdaptor_Surface(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0));
  occ::handle<GeomAdaptor_Curve> sp_lin = new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(0, 0, 0), gp::DY()));
  occ::handle<GeomAdaptor_Curve> sp_circ = new GeomAdaptor_Curve(new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0));
  occ::handle<Law_Linear> law = new Law_Linear();
  law->Set(0.0, 1.0, 10.0, 3.0);

  const int N = 20000;
  double cs = 0.0;

  double ms_cr = best_of_5([&]() {
    oracle::Rng rng(0x123456789abcdef0ULL);
    BlendFunc_ConstRad cr(pl1, cyl, sp_circ);
    cr.Set(BlendFunc_QuasiAngular);
    cr.Set(1.0, 2);
    math_Vector x(1, 4), f(1, 4);
    math_Matrix d(1, 4, 1, 4);
    double acc = 0.0;
    for (int i = 0; i < N; ++i) {
      double t = rng.uniform(0.0, 6.0);
      x(1) = rng.uniform(5.2, 6.8);
      x(2) = rng.uniform(-0.5, 0.5);
      x(3) = rng.uniform(-0.5, 0.5);
      x(4) = rng.uniform(0.2, 2.0);
      cr.Set(t);
      cr.Values(x, f, d);
      acc += f(1) + f(2) + f(3) + f(4) + d(1, 1) + d(4, 4);
    }
    return acc;
  }, cs);
  std::printf("const_rad_values      N=%d  %7.3f ms  cs=%.12g\n", N, ms_cr, cs);

  double ms_er = best_of_5([&]() {
    oracle::Rng rng(0x0fedcba987654321ULL);
    BlendFunc_EvolRad er(pl1, pl2, sp_lin, law);
    er.Set(BlendFunc_Rational);
    er.Set(1);
    math_Vector x(1, 4), f(1, 4);
    math_Matrix d(1, 4, 1, 4);
    double acc = 0.0;
    for (int i = 0; i < N; ++i) {
      double t = rng.uniform(0.5, 9.5);
      x(1) = rng.uniform(0.5, 3.5);
      x(2) = rng.uniform(0.5, 9.5);
      x(3) = rng.uniform(0.5, 9.5);
      x(4) = rng.uniform(0.5, 3.5);
      er.Set(t);
      er.Values(x, f, d);
      acc += f(1) + f(2) + f(3) + f(4) + d(1, 1) + d(4, 4);
    }
    return acc;
  }, cs);
  std::printf("evol_rad_values       N=%d  %7.3f ms  cs=%.12g\n", N, ms_er, cs);

  double ms_ch = best_of_5([&]() {
    oracle::Rng rng(0x55555555aaaaaaaaULL);
    BlendFunc_ChAsym ca(pl1, pl2, sp_lin);
    ca.Set(1.5, 0.7, 1);
    math_Vector x(1, 4), f(1, 4);
    math_Matrix d(1, 4, 1, 4);
    double acc = 0.0;
    for (int i = 0; i < N; ++i) {
      double t = rng.uniform(0.5, 9.5);
      x(1) = rng.uniform(0.5, 3.5);
      x(2) = rng.uniform(0.5, 9.5);
      x(3) = rng.uniform(0.5, 9.5);
      x(4) = rng.uniform(0.5, 3.5);
      ca.Set(t);
      ca.Values(x, f, d);
      acc += f(1) + f(2) + f(3) + f(4) + d(1, 1) + d(4, 4);
    }
    return acc;
  }, cs);
  std::printf("ch_asym_values        N=%d  %7.3f ms  cs=%.12g\n", N, ms_ch, cs);

  gp_Pln plXY(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()));
  gp_Pln plYZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DX(), gp::DY()));
  gp_Cylinder cylZ(gp_Ax3(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0);
  gp_Circ spC(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), 5.0);
  const int M = 10000;
  double ms_kp = best_of_5([&]() {
    oracle::Rng rng(0x2468ace013579bdfULL);
    double acc = 0.0;
    for (int i = 0; i < M; ++i) {
      TopOpeBRepDS_DataStructure ds;
      occ::handle<ChFiDS_SurfData> sd = new ChFiDS_SurfData();
      double r = rng.uniform(0.2, 2.0);
      bool ok = ChFiKPart_MakeFillet(ds, sd, plXY, cylZ, 0.0, 2.0 * M_PI,
                                     TopAbs_FORWARD, TopAbs_FORWARD, r, spC, 0.0, TopAbs_FORWARD, true);
      if (ok) acc += r;
    }
    return acc;
  }, cs);
  std::printf("kpart_fil_pln_cyl     N=%d  %7.3f ms  cs=%.12g\n", M, ms_kp, cs);
  return 0;
}
