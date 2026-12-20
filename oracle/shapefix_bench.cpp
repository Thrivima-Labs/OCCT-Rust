// Benchmark pair for occt-shapefix vs OCCT 8.0.2 TKShHealing/ShapeFix.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <Precision.hxx>
#include <ShapeExtend_WireData.hxx>
#include <ShapeFix.hxx>
#include <ShapeFix_Root.hxx>
#include <ShapeFix_ShapeTolerance.hxx>
#include <ShapeFix_WireSegment.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cstdio>
#include <sstream>

using oracle::Rng;

static TopoDS_Shape brep_roundtrip(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  std::istringstream is(os.str());
  TopoDS_Shape out;
  BRep_Builder b;
  BRepTools::Read(out, is, b);
  return out;
}

template <class F>
static void bench(const char* name, int n, F&& fn) {
  double best_ns = 1e30;
  double checksum = 0.0;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    checksum = fn();
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double)n;
    if (ns < best_ns) best_ns = ns;
  }
  std::printf("%-24s %10.2f ns/op  %.17e\n", name, best_ns, checksum);
}

int main() {
  constexpr int N = 1024;
  Rng rng(0x5F1B0001ULL);
  std::vector<double> vals(N);
  for (int i = 0; i < N; ++i) vals[i] = rng.uniform(1e-7, 1e-1);

  bench("root_limit_tol", N, [&]() {
    occ::handle<ShapeFix_Root> r = new ShapeFix_Root();
    r->SetMinTolerance(1e-6);
    r->SetMaxTolerance(1e-2);
    r->SetPrecision(1e-4);
    double sum = 0.0;
    for (int i = 0; i < N; ++i) sum += r->LimitTolerance(vals[i]);
    return sum;
  });

  TopoDS_Shape box = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape());
  bench("least_edge_size", N, [&]() {
    double sum = 0.0;
    for (int i = 0; i < N; ++i) sum += ShapeFix::LeastEdgeSize(box);
    return sum;
  });

  bench("shape_tol_limit", N, [&]() {
    ShapeFix_ShapeTolerance st;
    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
      sum += st.LimitTolerance(box, 1e-7, 1e-3, TopAbs_SHAPE) ? 1.0 : 0.0;
    }
    return sum;
  });

  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 0)).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, 0), gp_Pnt(0, 0, 0)).Edge();
  occ::handle<ShapeExtend_WireData> wd = new ShapeExtend_WireData;
  wd->Add(e1); wd->Add(e2); wd->Add(e3);
  bench("wire_segment_patch", N, [&]() {
    ShapeFix_WireSegment seg(wd, TopAbs_FORWARD);
    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
      int idx = (i % 3) + 1;
      seg.SetPatchIndex(idx, 1, 3, 2, 4);
      seg.DefineIUMin(idx, 2);
      seg.DefineIUMax(idx, 2);
      int a, b, c, d;
      seg.GetPatchIndex(idx, a, b, c, d);
      sum += (double)(a + b + c + d);
    }
    return sum;
  });

  return 0;
}
