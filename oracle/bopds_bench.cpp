// Benchmark for OCCT 8.0.2 BOPDS / BOPTools / BOPAlgo_PaveFiller.
// Same splitmix64 seed & inputs as crates/occt-bopds/examples/bench.rs.
// Prints `name ns/op checksum` (best of 5, single thread).
#include "oracle.hxx"

#include <BOPAlgo_PaveFiller.hxx>
#include <BOPAlgo_Tools.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_Iterator.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <IntTools_Context.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cstdio>
#include <vector>

template <typename F>
static void bench(const char* name, int iters, F&& fn) {
  double best_ns = 1e30;
  double sum = 0.0;
  for (int r = 0; r < 5; ++r) {
    sum = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iters; ++i) sum += fn(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best_ns) best_ns = ns;
  }
  std::printf("%-28s %10.1f %20.12e\n", name, best_ns, sum);
}

int main() {
  oracle::Rng rng(0xB09D5B37C400001ull);
  const int M = 16;
  std::vector<double> off(M);
  for (int i = 0; i < M; ++i) off[i] = 0.25 + 0.5 * rng.uniform(0.0, 1.0);

  TopoDS_Shape box_a = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape();
  std::vector<TopoDS_Shape> box_bs;
  for (int i = 0; i < M; ++i) {
    box_bs.push_back(BRepPrimAPI_MakeBox(
        gp_Pnt(off[i], off[i], off[i]),
        gp_Pnt(off[i] + 1.0, off[i] + 1.0, off[i] + 1.0)).Shape());
  }
  TopoDS_Shape box_far = BRepPrimAPI_MakeBox(gp_Pnt(5, 5, 5), gp_Pnt(6, 6, 6)).Shape();
  TopoDS_Shape box_c = BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, 0), gp_Pnt(1, 1, 1)).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -0.5), gp_Dir(0, 0, 1)), 0.3, 2.0).Shape();

  // 1. DS::Init + Iterator::Prepare
  bench("DS::Init+Iter::Prepare", 200, [&](int i) {
    NCollection_List<TopoDS_Shape> args;
    args.Append(box_a);
    args.Append(box_bs[i % M]);
    BOPDS_DS ds;
    ds.SetArguments(args);
    ds.Init(Precision::Confusion());
    BOPDS_Iterator it;
    it.SetDS(&ds);
    it.Prepare(new IntTools_Context(), false, 0.0);
    it.Initialize(TopAbs_FACE, TopAbs_FACE);
    int cnt = 0;
    for (; it.More(); it.Next()) ++cnt;
    return double(ds.NbSourceShapes() + cnt);
  });

  // 2. PaveFiller box-box overlap
  bench("PaveFiller::box_box", 50, [&](int i) {
    NCollection_List<TopoDS_Shape> args;
    args.Append(box_a);
    args.Append(box_bs[i % M]);
    BOPAlgo_PaveFiller pf;
    pf.SetRunParallel(false);
    pf.SetArguments(args);
    pf.Perform();
    BOPDS_DS& ds = *pf.PDS();
    return double(ds.NbShapes() + ds.InterfFF().Length() + ds.InterfEF().Length());
  });

  // 3. PaveFiller cylinder through box
  bench("PaveFiller::cyl_box", 50, [&](int) {
    NCollection_List<TopoDS_Shape> args;
    args.Append(box_c);
    args.Append(cyl);
    BOPAlgo_PaveFiller pf;
    pf.SetRunParallel(false);
    pf.SetArguments(args);
    pf.Perform();
    BOPDS_DS& ds = *pf.PDS();
    return double(ds.NbShapes() + ds.InterfFF().Length() + ds.InterfEF().Length());
  });

  // 4. PaveFiller disjoint boxes
  bench("PaveFiller::disjoint", 200, [&](int) {
    NCollection_List<TopoDS_Shape> args;
    args.Append(box_a);
    args.Append(box_far);
    BOPAlgo_PaveFiller pf;
    pf.SetRunParallel(false);
    pf.SetArguments(args);
    pf.Perform();
    BOPDS_DS& ds = *pf.PDS();
    return double(ds.NbShapes());
  });

  // 5. BOPAlgo_Tools::IntersectVertices
  NCollection_IndexedDataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> mv;
  for (int i = 0; i < 40; ++i) {
    double x = rng.uniform(0.0, 1.0);
    double y = rng.uniform(0.0, 1.0);
    double z = rng.uniform(0.0, 1.0);
    mv.Add(BRepBuilderAPI_MakeVertex(gp_Pnt(x, y, z)).Vertex(), 0.25);
  }
  bench("Tools::IntersectVertices", 200, [&](int) {
    NCollection_List<NCollection_List<TopoDS_Shape>> chains;
    BOPAlgo_Tools::IntersectVertices(mv, 0.0, chains);
    return double(chains.Extent());
  });

  return 0;
}
