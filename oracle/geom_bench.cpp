// Benchmark for occt-geom against OCCT 8.0.2 (pair: crates/occt-geom/examples/bench.rs). Same objects, same inputs
// (splitmix64, seed 0x6e0b), same loops: D0/D1/D2 through the abstract Geom_Curve / Geom_Surface handle, for each
// kind. Prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden: run it directly,
//   make -C oracle bin/geom_bench && oracle/bin/geom_bench
#include "oracle.hxx"
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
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
  std::printf("%-28s %8.2f  %.17g\n", name.c_str(), best, sum);
}

int main() {
  oracle::Rng r(0x6e0bu);
  gp_Pnt O(1, -2, 0.5);
  gp_Ax2 A2(O, gp_Dir(1, 2, 3));
  gp_Ax3 A3(A2);
  // B-spline curve: cubic, 20 distinct knots (clamped), rational variant too.
  const int deg = 3, nk = 20;
  NCollection_Array1<double> K(1, nk);
  NCollection_Array1<int> M(1, nk);
  double k = 0;
  for (int i = 1; i <= nk; ++i) { K(i) = k; k += r.uniform(0.5, 1.5); M(i) = (i == 1 || i == nk) ? deg + 1 : 1; }
  int np = nk + deg - 1;
  NCollection_Array1<gp_Pnt> P(1, np);
  NCollection_Array1<double> W(1, np);
  for (int i = 1; i <= np; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); P(i) = gp_Pnt(x, y, z); W(i) = r.uniform(0.5, 2); }
  NCollection_Array1<gp_Pnt> BP(1, 6);
  for (int i = 1; i <= 6; ++i) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); BP(i) = gp_Pnt(x, y, z); }
  // Bicubic B-spline surface, 8 x 6 distinct knots.
  const int snu = 8, snv = 6;
  NCollection_Array1<double> UK(1, snu), VK(1, snv);
  NCollection_Array1<int> UM(1, snu), VM(1, snv);
  k = 0;
  for (int i = 1; i <= snu; ++i) { UK(i) = k; k += r.uniform(0.5, 1.5); UM(i) = (i == 1 || i == snu) ? 4 : 1; }
  k = 0;
  for (int i = 1; i <= snv; ++i) { VK(i) = k; k += r.uniform(0.5, 1.5); VM(i) = (i == 1 || i == snv) ? 4 : 1; }
  int npu = snu + 2, npv = snv + 2;
  NCollection_Array2<gp_Pnt> SP(1, npu, 1, npv);
  NCollection_Array2<double> SW(1, npu, 1, npv);
  for (int i = 1; i <= npu; ++i)
    for (int j = 1; j <= npv; ++j) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); SP(i, j) = gp_Pnt(x, y, z); SW(i, j) = r.uniform(0.5, 2); }

  occ::handle<Geom_Circle> circ = new Geom_Circle(A2, 3.0);
  occ::handle<Geom_BSplineCurve> bsc = new Geom_BSplineCurve(P, K, M, deg);
  struct C { const char *name; occ::handle<Geom_Curve> c; double a, b; };
  std::vector<C> curves = {
      {"line", new Geom_Line(gp_Ax1(O, gp_Dir(1, 2, 3))), -10, 10},
      {"circle", circ, 0, 6.283185307179586},
      {"ellipse", new Geom_Ellipse(A2, 5.0, 2.0), 0, 6.283185307179586},
      {"bezier6", new Geom_BezierCurve(BP), 0, 1},
      {"bspline3", bsc, K(1), K(nk)},
      {"bspline3_rat", new Geom_BSplineCurve(P, W, K, M, deg), K(1), K(nk)},
      {"trimmed_circle", new Geom_TrimmedCurve(circ, 0.3, 2.5), 0.3, 2.5},
      {"offset_circle", new Geom_OffsetCurve(circ, 0.7, A2.Direction()), 0, 6.283185307179586},
      {"offset_bspline3", new Geom_OffsetCurve(bsc, 0.7, A2.Direction()), K(1), K(nk)},
  };
  occ::handle<Geom_SphericalSurface> sph = new Geom_SphericalSurface(A3, 4.0);
  occ::handle<Geom_BSplineSurface> bss = new Geom_BSplineSurface(SP, UK, VK, UM, VM, 3, 3);
  struct S { const char *name; occ::handle<Geom_Surface> s; double u1, u2, v1, v2; };
  std::vector<S> surfs = {
      {"plane", new Geom_Plane(A3), -10, 10, -10, 10},
      {"cylinder", new Geom_CylindricalSurface(A3, 3.0), 0, 6.283185307179586, -5, 5},
      {"cone", new Geom_ConicalSurface(A3, 0.4, 2.0), 0, 6.283185307179586, -5, 5},
      {"sphere", sph, 0, 6.283185307179586, -1.5, 1.5},
      {"torus", new Geom_ToroidalSurface(A3, 5.0, 1.5), 0, 6.283185307179586, 0, 6.283185307179586},
      {"bspline_surf3", bss, UK(1), UK(snu), VK(1), VK(snv)},
      {"bspline_surf3_rat", new Geom_BSplineSurface(SP, SW, UK, VK, UM, VM, 3, 3), UK(1), UK(snu), VK(1), VK(snv)},
      {"extrusion_bspline", new Geom_SurfaceOfLinearExtrusion(bsc, gp_Dir(0, 1, 1)), K(1), K(nk), -3, 3},
      {"revolution_bspline", new Geom_SurfaceOfRevolution(bsc, gp_Ax1(O, gp_Dir(0, 0, 1))), 0, 6.283185307179586, K(1), K(nk)},
      {"rect_trimmed_sphere", new Geom_RectangularTrimmedSurface(sph, 0.5, 2.0, -1.0, 1.0), 0.5, 2.0, -1.0, 1.0},
      // OCCT replaces an offset sphere by the equivalent sphere (Geom_OffsetSurface keeps it as its equivalent surface).
      {"offset_sphere", new Geom_OffsetSurface(sph, 0.5), 0, 6.283185307179586, -1.5, 1.5},
      {"offset_bspline_surf3", new Geom_OffsetSurface(bss, 0.5), UK(1), UK(snu), VK(1), VK(snv)},
  };

  for (auto &c : curves) {
    std::vector<double> U(N);
    for (int i = 0; i < N; ++i) U[i] = r.uniform(c.a, c.b);
    const occ::handle<Geom_Curve> &h = c.c;
    std::string n = std::string("curve_") + c.name;
    bench(n + "_d0", 200, [&](int i) { gp_Pnt p = h->Value(U[i]); return p.X() + p.Y() + p.Z(); });
    bench(n + "_d1", 200, [&](int i) { gp_Pnt p; gp_Vec v; h->D1(U[i], p, v); return p.X() + v.Y() + v.Z(); });
    bench(n + "_d2", 200, [&](int i) { gp_Pnt p; gp_Vec v, w; h->D2(U[i], p, v, w); return p.X() + v.Y() + w.Z(); });
  }
  for (auto &s : surfs) {
    std::vector<double> U(N), V(N);
    for (int i = 0; i < N; ++i) { U[i] = r.uniform(s.u1, s.u2); V[i] = r.uniform(s.v1, s.v2); }
    const occ::handle<Geom_Surface> &h = s.s;
    std::string n = std::string("surf_") + s.name;
    bench(n + "_d0", 100, [&](int i) { gp_Pnt p = h->Value(U[i], V[i]); return p.X() + p.Y() + p.Z(); });
    bench(n + "_d1", 100, [&](int i) { gp_Pnt p; gp_Vec a, b; h->D1(U[i], V[i], p, a, b); return p.X() + a.Y() + b.Z(); });
    bench(n + "_d2", 100, [&](int i) { gp_Pnt p; gp_Vec a, b, c, d, e; h->D2(U[i], V[i], p, a, b, c, d, e); return p.X() + a.Y() + b.Z() + c.X() + d.Y() + e.Z(); });
  }
  return 0;
}
