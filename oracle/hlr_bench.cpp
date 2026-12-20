// Single-threaded benchmark for TKHLR (OCCT 8.0.2). Pairs with crates/occt-hlr/examples/bench.rs.
#include "oracle.hxx"

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Contap_ContAna.hxx>
#include <HLRAlgo_EdgeStatus.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRBRep_PolyAlgo.hxx>
#include <HLRBRep_PolyHLRToShape.hxx>
#include <TopExp_Explorer.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Sphere.hxx>

#include <chrono>
#include <cstdio>
#include <vector>

template <typename F>
static double best_ns(int iters, F fn, double& sum_out) {
  using clk = std::chrono::steady_clock;
  double best = 1e30;
  double s = 0.0;
  for (int r = 0; r < 5; ++r) {
    auto t0 = clk::now();
    s = fn(iters);
    auto t1 = clk::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best) best = ns;
  }
  sum_out = s;
  return best;
}

int main() {
  oracle::Rng rng(0x517cc1b727220a95ULL);
  std::vector<gp_Pnt> pts;
  for (int i = 0; i < 64; ++i) {
    double x = rng.uniform(-10.0, 10.0);
    double y = rng.uniform(-10.0, 10.0);
    double z = rng.uniform(-10.0, 10.0);
    pts.emplace_back(x, y, z);
  }
  HLRAlgo_Projector pr(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1.3, -2.1, 0.7)));
  double sum = 0.0;

  double ns_proj = best_ns(20000, [&](int it) {
    double acc = 0.0;
    for (int i = 0; i < it; ++i) {
      double x, y, z;
      pr.Project(pts[i & 63], x, y, z);
      acc += x + y + z;
    }
    return acc;
  }, sum);
  std::printf("project_xyz %.1f %.10f\n", ns_proj, sum);

  std::vector<gp_Dir> dirs;
  for (int i = 0; i < 64; ++i) {
    double dx = rng.uniform(-1.0, 1.0);
    double dy = rng.uniform(-1.0, 1.0);
    double dz = rng.uniform(-1.0, 1.0);
    dirs.emplace_back(dx, dy, dz);
  }
  gp_Sphere sph(gp_Ax3(), 8.0);
  double ns_cont = best_ns(5000, [&](int it) {
    Contap_ContAna ca;
    double acc = 0.0;
    for (int i = 0; i < it; ++i) {
      ca.Perform(sph, dirs[i & 63]);
      if (ca.IsDone() && ca.NbContours() > 0) {
        acc += ca.Circle().Radius() + ca.Circle().Axis().Direction().X();
      }
    }
    return acc;
  }, sum);
  std::printf("contana_sphere %.1f %.10f\n", ns_cont, sum);

  double ns_es = best_ns(10000, [&](int it) {
    double acc = 0.0;
    for (int i = 0; i < it; ++i) {
      HLRAlgo_EdgeStatus es;
      es.Initialize(0.0, 1e-7f, 1.0, 1e-7f);
      es.Hide(0.1, 1e-7f, 0.3, 1e-7f, false, false);
      es.Hide(0.25, 1e-7f, 0.5, 1e-7f, false, false);
      es.Hide(0.7, 1e-7f, 0.9, 1e-7f, false, false);
      acc += static_cast<double>(es.NbVisiblePart());
    }
    return acc;
  }, sum);
  std::printf("edge_status_hide %.1f %.10f\n", ns_es, sum);

  TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  BRepMesh_IncrementalMesh(box, 0.5);
  HLRAlgo_Projector pr_iso(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 1, 1)));
  double ns_poly = best_ns(500, [&](int it) {
    double acc = 0.0;
    for (int i = 0; i < it; ++i) {
      occ::handle<HLRBRep_PolyAlgo> hlr = new HLRBRep_PolyAlgo();
      hlr->Load(box);
      hlr->Projector(pr_iso);
      hlr->Update();
      HLRBRep_PolyHLRToShape h2s;
      h2s.Update(hlr);
      TopoDS_Shape v = h2s.VCompound();
      TopoDS_Shape h = h2s.HCompound();
      int nv = 0, nh = 0;
      for (TopExp_Explorer ex(v, TopAbs_EDGE); ex.More(); ex.Next()) ++nv;
      for (TopExp_Explorer ex(h, TopAbs_EDGE); ex.More(); ex.Next()) ++nh;
      acc += nv + nh * 100.0;
    }
    return acc;
  }, sum);
  std::printf("poly_hlr_box_iso %.1f %.10f\n", ns_poly, sum);
  return 0;
}
