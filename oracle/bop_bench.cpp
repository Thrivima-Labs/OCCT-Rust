// Benchmark pair for occt-bop (OCCT 8.0.2, SetRunParallel(false)).
// Matches crates/occt-bop/examples/bench.rs with identical inputs and checksums.
#include <BOPAlgo_BOP.hxx>
#include <BOPAlgo_Operation.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cstdio>

static double vol_of(const TopoDS_Shape& s) {
  GProp_GProps gp;
  BRepGProp::VolumeProperties(s, gp);
  return gp.Mass();
}

template <typename F>
static void bench(const char* name, int iters, F fn) {
  double best_ns = 1e30;
  double checksum = 0.0;
  // Warmup
  checksum = fn();
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double sum = 0.0;
    for (int i = 0; i < iters; ++i) {
      sum += fn();
    }
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best_ns) {
      best_ns = ns;
      checksum = sum;
    }
  }
  std::printf("%-24s %12.1f ns/op   checksum=%.6e\n", name, best_ns, checksum);
}

static double run_bop(const TopoDS_Shape& a, const TopoDS_Shape& b, BOPAlgo_Operation op) {
  BOPAlgo_BOP bop;
  bop.SetRunParallel(false);
  bop.SetOperation(op);
  bop.AddArgument(a);
  bop.AddTool(b);
  bop.Perform();
  return vol_of(bop.Shape());
}

int main() {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(5, 5, 5), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape box_h = BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, 0), 10.0, 10.0, 10.0).Shape();
  TopoDS_Shape cyl_h =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -2), gp_Dir(0, 0, 1)), 2.5, 14.0).Shape();

  const int iters = 20;
  bench("box_box_fuse", iters, [&]() { return run_bop(b1, b2, BOPAlgo_FUSE); });
  bench("box_box_cut", iters, [&]() { return run_bop(b1, b2, BOPAlgo_CUT); });
  bench("box_box_common", iters, [&]() { return run_bop(b1, b2, BOPAlgo_COMMON); });
  bench("cyl_box_cut", iters, [&]() { return run_bop(box_h, cyl_h, BOPAlgo_CUT); });
  bench("cyl_box_fuse", iters, [&]() { return run_bop(box_h, cyl_h, BOPAlgo_FUSE); });
  bench("cyl_box_common", iters, [&]() { return run_bop(box_h, cyl_h, BOPAlgo_COMMON); });
  return 0;
}
