// Benchmark for occt-bspl against OCCT 8.0.2 (pair: crates/occt-bspl/examples/bench.rs). Same inputs (splitmix64,
// seed 0xb5b1), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it directly,
//   make -C oracle bin/bspl_bench && oracle/bin/bspl_bench
#include "oracle.hxx"
#include <BSplCLib.hxx>
#include <BSplCLib_Cache.hxx>
#include <BSplSLib.hxx>
#include <BSplSLib_Cache.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <vector>

static const int N = 1024;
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
  std::printf("%-26s %8.2f  %.17g\n", name, best, sum);
}

// A clamped cubic-or-other B-spline knot vector: nk distinct knots, end mults deg+1, interior 1.
static void knotsOf(oracle::Rng &r, int deg, int nk, NCollection_Array1<double> &K, NCollection_Array1<int> &M) {
  K.Resize(1, nk, false);
  M.Resize(1, nk, false);
  double k = 0;
  for (int i = 1; i <= nk; ++i) {
    K(i) = k;
    k += r.uniform(0.5, 1.5);
    M(i) = (i == 1 || i == nk) ? deg + 1 : 1;
  }
}

int main() {
  oracle::Rng r(0xb5b1u);
  const int deg = 3, nk = 20;
  NCollection_Array1<double> K(1, 1), W(1, 1);
  NCollection_Array1<int> M(1, 1);
  knotsOf(r, deg, nk, K, M);
  int np = BSplCLib::NbPoles(deg, false, M);
  NCollection_Array1<gp_Pnt> P(1, np);
  W.Resize(1, np, false);
  for (int i = 1; i <= np; ++i) {
    double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10);
    P(i) = gp_Pnt(x, y, z);
    W(i) = r.uniform(0.5, 2);
  }
  NCollection_Array1<double> F(1, BSplCLib::KnotSequenceLength(M, deg, false));
  BSplCLib::KnotSequence(K, M, deg, false, F);
  double a = K(1), b = K(nk);
  std::vector<double> U(N), US(N);
  for (int i = 0; i < N; ++i) U[i] = r.uniform(a, b);
  US = U;
  std::sort(US.begin(), US.end());

  // surface: bicubic 12 x 10 poles
  const int sdeg = 3, snu = 9, snv = 7;
  NCollection_Array1<double> SUK(1, 1), SVK(1, 1);
  NCollection_Array1<int> SUM(1, 1), SVM(1, 1);
  knotsOf(r, sdeg, snu, SUK, SUM);
  knotsOf(r, sdeg, snv, SVK, SVM);
  int npu = BSplCLib::NbPoles(sdeg, false, SUM), npv = BSplCLib::NbPoles(sdeg, false, SVM);
  NCollection_Array2<gp_Pnt> SP(1, npu, 1, npv);
  NCollection_Array2<double> SW(1, npu, 1, npv);
  for (int i = 1; i <= npu; ++i)
    for (int j = 1; j <= npv; ++j) {
      double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10);
      SP(i, j) = gp_Pnt(x, y, z);
      SW(i, j) = r.uniform(0.5, 2);
    }
  NCollection_Array1<double> SUF(1, BSplCLib::KnotSequenceLength(SUM, sdeg, false));
  NCollection_Array1<double> SVF(1, BSplCLib::KnotSequenceLength(SVM, sdeg, false));
  BSplCLib::KnotSequence(SUK, SUM, sdeg, false, SUF);
  BSplCLib::KnotSequence(SVK, SVM, sdeg, false, SVF);
  std::vector<double> SU(N), SV(N), GU(N), GV(N);
  for (int i = 0; i < N; ++i) {
    SU[i] = r.uniform(SUK(1), SUK(snu));
    SV[i] = r.uniform(SVK(1), SVK(snv));
  }
  // a 32 x 32 grid sweep (row by row) for the cached surface runs
  for (int i = 0; i < 32; ++i)
    for (int j = 0; j < 32; ++j) {
      GU[i * 32 + j] = SUK(1) + (SUK(snu) - SUK(1)) * (i + 0.5) / 32.0;
      GV[i * 32 + j] = SVK(1) + (SVK(snv) - SVK(1)) * (j + 0.5) / 32.0;
    }

  const int R = 200;
  const NCollection_Array1<double> *noW = nullptr;
  bench("curve_d0", R, [&](int i) { gp_Pnt p; BSplCLib::D0(U[i], 0, deg, false, P, noW, K, &M, p); return p.X(); });
  bench("curve_d1", R, [&](int i) { gp_Pnt p; gp_Vec v; BSplCLib::D1(U[i], 0, deg, false, P, noW, K, &M, p, v); return p.X() + v.Y(); });
  bench("curve_d2", R, [&](int i) { gp_Pnt p; gp_Vec v, w; BSplCLib::D2(U[i], 0, deg, false, P, noW, K, &M, p, v, w); return p.X() + v.Y() + w.Z(); });
  bench("curve_d0_rational", R, [&](int i) { gp_Pnt p; BSplCLib::D0(U[i], 0, deg, false, P, &W, K, &M, p); return p.X(); });
  bench("curve_d1_rational", R, [&](int i) { gp_Pnt p; gp_Vec v; BSplCLib::D1(U[i], 0, deg, false, P, &W, K, &M, p, v); return p.X() + v.Y(); });
  bench("curve_d2_rational", R, [&](int i) { gp_Pnt p; gp_Vec v, w; BSplCLib::D2(U[i], 0, deg, false, P, &W, K, &M, p, v, w); return p.X() + v.Y() + w.Z(); });
  {
    BSplCLib_Cache c(deg, false, F, P, noW);
    bench("cached_curve_d0_sweep", R, [&](int i) { double u = US[i]; if (!c.IsCacheValid(u)) c.BuildCache(u, F, P, noW); gp_Pnt p; c.D0(u, p); return p.X(); });
    bench("cached_curve_d1_sweep", R, [&](int i) { double u = US[i]; if (!c.IsCacheValid(u)) c.BuildCache(u, F, P, noW); gp_Pnt p; gp_Vec v; c.D1(u, p, v); return p.X() + v.Y(); });
    bench("cached_curve_d2_sweep", R, [&](int i) { double u = US[i]; if (!c.IsCacheValid(u)) c.BuildCache(u, F, P, noW); gp_Pnt p; gp_Vec v, w; c.D2(u, p, v, w); return p.X() + v.Y() + w.Z(); });
    bench("cached_curve_d0_random", R, [&](int i) { double u = U[i]; if (!c.IsCacheValid(u)) c.BuildCache(u, F, P, noW); gp_Pnt p; c.D0(u, p); return p.X(); });
  }
  {
    BSplCLib_Cache c(deg, false, F, P, &W);
    bench("cached_curve_d1_rat_sweep", R, [&](int i) { double u = US[i]; if (!c.IsCacheValid(u)) c.BuildCache(u, F, P, &W); gp_Pnt p; gp_Vec v; c.D1(u, p, v); return p.X() + v.Y(); });
  }
  const NCollection_Array2<double> *noSW = nullptr;
  bench("surface_d0", R, [&](int i) { gp_Pnt p; BSplSLib::D0(SU[i], SV[i], 0, 0, SP, noSW, SUK, SVK, &SUM, &SVM, sdeg, sdeg, false, false, false, false, p); return p.X(); });
  bench("surface_d1", R, [&](int i) {
    gp_Pnt p; gp_Vec du, dv;
    BSplSLib::D1(SU[i], SV[i], 0, 0, SP, noSW, SUK, SVK, &SUM, &SVM, sdeg, sdeg, false, false, false, false, p, du, dv);
    return p.X() + du.Y() + dv.Z(); });
  bench("surface_d0_rational", R, [&](int i) { gp_Pnt p; BSplSLib::D0(SU[i], SV[i], 0, 0, SP, &SW, SUK, SVK, &SUM, &SVM, sdeg, sdeg, true, true, false, false, p); return p.X(); });
  bench("surface_d1_rational", R, [&](int i) {
    gp_Pnt p; gp_Vec du, dv;
    BSplSLib::D1(SU[i], SV[i], 0, 0, SP, &SW, SUK, SVK, &SUM, &SVM, sdeg, sdeg, true, true, false, false, p, du, dv);
    return p.X() + du.Y() + dv.Z(); });
  {
    BSplSLib_Cache c(sdeg, false, SUF, sdeg, false, SVF, noSW);
    bench("cached_surface_d0_grid", R, [&](int i) {
      double u = GU[i], v = GV[i];
      if (!c.IsCacheValid(u, v)) c.BuildCache(u, v, SUF, SVF, SP, noSW);
      gp_Pnt p; c.D0(u, v, p); return p.X(); });
    bench("cached_surface_d1_grid", R, [&](int i) {
      double u = GU[i], v = GV[i];
      if (!c.IsCacheValid(u, v)) c.BuildCache(u, v, SUF, SVF, SP, noSW);
      gp_Pnt p; gp_Vec du, dv; c.D1(u, v, p, du, dv); return p.X() + du.Y() + dv.Z(); });
    bench("cached_surface_d0_random", R, [&](int i) {
      double u = SU[i], v = SV[i];
      if (!c.IsCacheValid(u, v)) c.BuildCache(u, v, SUF, SVF, SP, noSW);
      gp_Pnt p; c.D0(u, v, p); return p.X(); });
  }
  {
    BSplSLib_Cache c(sdeg, false, SUF, sdeg, false, SVF, &SW);
    bench("cached_surface_d1_rat_grid", R, [&](int i) {
      double u = GU[i], v = GV[i];
      if (!c.IsCacheValid(u, v)) c.BuildCache(u, v, SUF, SVF, SP, &SW);
      gp_Pnt p; gp_Vec du, dv; c.D1(u, v, p, du, dv); return p.X() + du.Y() + dv.Z(); });
  }
  // Knot insertion: one new knot of multiplicity 1 into the cubic (output arrays allocated per call, as callers do).
  bench("insert_knot", 20, [&](int i) {
    NCollection_Array1<gp_Pnt> NP(1, np + 1);
    BSplCLib::InsertKnot(0, U[i], 1, deg, false, P, noW, K, M, NP, nullptr);
    return NP(np / 2).X(); });
  bench("insert_knot_rational", 20, [&](int i) {
    NCollection_Array1<gp_Pnt> NP(1, np + 1);
    NCollection_Array1<double> NW(1, np + 1);
    BSplCLib::InsertKnot(0, U[i], 1, deg, false, P, &W, K, M, NP, &NW);
    return NP(np / 2).X() + NW(np / 2); });
  return 0;
}
