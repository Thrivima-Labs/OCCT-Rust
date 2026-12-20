// Benchmark for occt-shapeanalysis against OCCT 8.0.2 (pair: crates/occt-shapeanalysis/examples/bench.rs).
// Same splitmix64 inputs (seed 0x5ABE4C0001), same loops; prints "<op> <ns/op> <checksum>" (best of 5).
//   make -C oracle bin/shapeanalysis_bench && oracle/bin/shapeanalysis_bench
#include "oracle.hxx"

#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_HArray2.hxx>
#include <ShapeAnalysis.hxx>
#include <ShapeAnalysis_Curve.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <ShapeAnalysis_WireOrder.hxx>
#include <ShapeBuild_Vertex.hxx>
#include <ShapeExtend_CompositeSurface.hxx>
#include <BRep_Tool.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_XYZ.hxx>

#include <chrono>
#include <cstdio>
#include <vector>

static const int N = 1024;
static volatile double sink;

template <class F> static void bench(const char* name, int reps, const F& f) {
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
  std::printf("%-26s %9.2f  %.17e\n", name, best, sum);
}

int main() {
  oracle::Rng r(0x5ABE4C0001ull);
  std::vector<double> v0(N), v1(N), v2(N), u(N), v(N);
  std::vector<gp_Pnt> p1(N), p2(N), q(N);
  for (int i = 0; i < N; ++i) {
    v0[i] = r.uniform(-50.0, 50.0);
    v1[i] = r.uniform(-10.0, 10.0);
    v2[i] = r.uniform(0.5, 10.0);
    u[i] = r.uniform(0.05, 1.95);
    v[i] = r.uniform(0.05, 1.95);
    double x1 = r.uniform(-10, 10), y1 = r.uniform(-10, 10), z1 = r.uniform(-10, 10);
    double x2 = r.uniform(-10, 10), y2 = r.uniform(-10, 10), z2 = r.uniform(-10, 10);
    double qx = r.uniform(-5, 5), qy = r.uniform(-5, 5), qz = r.uniform(-5, 5);
    p1[i] = gp_Pnt(x1, y1, z1);
    p2[i] = gp_Pnt(x2, y2, z2);
    q[i] = gp_Pnt(qx, qy, qz);
  }

  // 2x2 bilinear Bezier composite surface
  occ::handle<NCollection_HArray2<occ::handle<Geom_Surface>>> grid =
    new NCollection_HArray2<occ::handle<Geom_Surface>>(1, 2, 1, 2);
  for (int i = 1; i <= 2; ++i) {
    for (int j = 1; j <= 2; ++j) {
      NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
      double x0 = (i - 1) * 1.0, x1 = i * 1.0, y0 = (j - 1) * 1.0, y1 = j * 1.0;
      poles(1, 1) = gp_Pnt(x0, y0, 0.1 * (i - 1) + 0.2 * (j - 1));
      poles(2, 1) = gp_Pnt(x1, y0, 0.1 * i + 0.2 * (j - 1));
      poles(1, 2) = gp_Pnt(x0, y1, 0.1 * (i - 1) + 0.2 * j);
      poles(2, 2) = gp_Pnt(x1, y1, 0.1 * i + 0.2 * j);
      grid->SetValue(i, j, new Geom_BezierSurface(poles));
    }
  }
  ShapeExtend_CompositeSurface cs(grid, ShapeExtend_Natural);
  ShapeBuild_Vertex sbv;
  ShapeAnalysis_Curve sac;

  NCollection_Array1<gp_Pnt> cpoles(1, 4);
  cpoles(1) = gp_Pnt(0.0, 0.0, 0.0);
  cpoles(2) = gp_Pnt(1.0, 2.0, 0.5);
  cpoles(3) = gp_Pnt(3.0, 1.5, -0.5);
  cpoles(4) = gp_Pnt(4.0, 0.0, 0.0);
  occ::handle<Geom_Curve> bez = new Geom_BezierCurve(cpoles);

  gp_Ax3 ax3(gp_Pnt(0.5, -0.25, 0.75), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0));
  occ::handle<Geom_Surface> cyl = new Geom_CylindricalSurface(ax3, 2.5);
  occ::handle<Geom_Surface> tor = new Geom_ToroidalSurface(ax3, 4.0, 1.0);
  ShapeAnalysis_Surface sas_cyl(cyl);
  ShapeAnalysis_Surface sas_tor(tor);

  bench("adjust_by_period", 500, [&](int i) {
    return ShapeAnalysis::AdjustByPeriod(v0[i], v1[i], v2[i]);
  });
  bench("combine_vertex", 50, [&](int i) {
    TopoDS_Vertex vx = sbv.CombineVertex(p1[i], p2[i], 0.2, 0.3, 1.05);
    gp_Pnt pr = BRep_Tool::Pnt(vx);
    return pr.X() + pr.Y() + pr.Z() + BRep_Tool::Tolerance(vx);
  });
  bench("composite_surf_d0", 200, [&](int i) {
    gp_Pnt p = cs.EvalD0(u[i], v[i]);
    return p.X() + p.Y() + p.Z();
  });
  bench("composite_surf_d1", 100, [&](int i) {
    Geom_Surface::ResD1 d = cs.EvalD1(u[i], v[i]);
    return d.Point.X() + d.D1U.Y() + d.D1V.Z();
  });
  // Prebuild 12-edge shuffled loop template
  std::vector<gp_XYZ> pts(12);
  for (int k = 0; k < 12; ++k) {
    double ang = 2.0 * M_PI * k / 12.0;
    pts[k] = gp_XYZ(std::cos(ang), std::sin(ang), 0.1 * (k % 3));
  }
  const int perm[12] = {5, 11, 2, 8, 0, 9, 3, 7, 1, 10, 4, 6};
  bench("wire_order_perform", 20, [&](int) {
    ShapeAnalysis_WireOrder wo(true, 1e-6, false);
    for (int k = 0; k < 12; ++k) {
      int a = perm[k], b = (a + 1) % 12;
      wo.Add(pts[a], pts[b]);
    }
    wo.Perform(true);
    double s = wo.Status();
    for (int k = 1; k <= 12; ++k) s += wo.Ordered(k) * k;
    return s;
  });
  bench("curve_project_bezier", 5, [&](int i) {
    gp_Pnt proj;
    double par = 0.0;
    double d = sac.Project(bez, q[i], 1e-6, proj, par, 0.0, 1.0, true);
    return d + par + proj.X();
  });
  bench("surf_uv_cylinder", 20, [&](int i) {
    gp_Pnt2d uv = sas_cyl.ValueOfUV(q[i], 1e-6);
    return uv.X() + uv.Y();
  });
  bench("surf_uv_torus", 2, [&](int i) {
    gp_Pnt2d uv = sas_tor.ValueOfUV(q[i], 1e-6);
    return uv.X() + uv.Y();
  });
  return 0;
}
