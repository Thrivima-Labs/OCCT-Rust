// Benchmark pair for occt-mesh: meshes standard primitives sequentially (inParallel = false)
// and prints `name ns/op checksum` (best of 5).
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.
#include "oracle.hxx"

#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRep_Tool.hxx>
#include <IMeshTools_Parameters.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>

namespace {

uint64_t mesh_checksum(const TopoDS_Shape& shape) {
  uint64_t sum = 0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    const TopoDS_Face& f = TopoDS::Face(ex.Current());
    TopLoc_Location loc;
    occ::handle<Poly_Triangulation> tri = BRep_Tool::Triangulation(f, loc);
    if (tri.IsNull()) continue;
    sum = sum * 1315423911u + static_cast<uint64_t>(tri->NbNodes());
    sum = sum * 1315423911u + static_cast<uint64_t>(tri->NbTriangles());
  }
  return sum;
}

void bench(const char* name, int iters, const std::function<TopoDS_Shape()>& make, double lin_defl, double ang_defl) {
  IMeshTools_Parameters p;
  p.Deflection = lin_defl;
  p.Angle = ang_defl;
  p.InParallel = false;

  uint64_t cksum = 0;
  double best_ns = 1e30;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iters; ++i) {
      TopoDS_Shape s = make();
      BRepMesh_IncrementalMesh m(s, p);
      if (run == 0 && i == 0) cksum = mesh_checksum(s);
    }
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best_ns) best_ns = ns;
  }
  std::printf("%-20s %10.1f ns/op  cksum=%llu\n", name, best_ns, (unsigned long long)cksum);
}

}  // namespace

int main() {
  bench("box_0.1_0.5", 200, [] { return BRepPrimAPI_MakeBox(10, 20, 30).Shape(); }, 0.1, 0.5);
  bench("cyl_0.05_0.2", 50, [] { return BRepPrimAPI_MakeCylinder(5, 10).Shape(); }, 0.05, 0.2);
  bench("cone_0.1_0.4", 50, [] { return BRepPrimAPI_MakeCone(5, 2, 10).Shape(); }, 0.1, 0.4);
  bench("sphere_0.1_0.4", 20, [] { return BRepPrimAPI_MakeSphere(5).Shape(); }, 0.1, 0.4);
  bench("torus_0.2_0.5", 10, [] { return BRepPrimAPI_MakeTorus(10, 3).Shape(); }, 0.2, 0.5);
  return 0;
}
