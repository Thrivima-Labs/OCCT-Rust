// Single-threaded OCCT 8.0.2 benchmark for occt-offset.
// Matches crates/occt-offset/examples/bench.rs (best of 5, prints: name ns/op checksum).

#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_Plane.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_List.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <BRep_Tool.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <chrono>
#include <cstdio>

static TopoDS_Face find_top_face(const TopoDS_Shape &s) {
  double best = -2.0;
  TopoDS_Face res;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopoDS_Face f = TopoDS::Face(ex.Current());
    Handle(Geom_Plane) pl = Handle(Geom_Plane)::DownCast(BRep_Tool::Surface(f));
    if (pl.IsNull()) continue;
    gp_Dir n = pl->Position().Direction();
    if (f.Orientation() == TopAbs_REVERSED) n.Reverse();
    double d = n.Dot(gp_Dir(0, 0, 1));
    if (d > best) { best = d; res = f; }
  }
  return res;
}

static TopoDS_Wire make_rect_wire() {
  BRepBuilderAPI_MakeWire mw;
  gp_Pnt p0(0, 0, 0), p1(20, 0, 0), p2(20, 10, 0), p3(0, 10, 0);
  mw.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p0).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_slot_wire() {
  gp_Pnt p0(-10, -5, 0), p1(10, -5, 0), p2(10, 5, 0), p3(-10, 5, 0);
  gp_Pnt pr(15, 0, 0), pl(-15, 0, 0);
  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p1, pr, p2).Value()).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p3, pl, p0).Value()).Edge());
  return mw.Wire();
}

template <typename F>
static void run_bench(const char *name, int iters, F &&fn) {
  // Warmup
  double cs = fn();
  double best_ns = 1e30;
  for (int rep = 0; rep < 5; ++rep) {
    auto t0 = std::chrono::steady_clock::now();
    double sum = 0.0;
    for (int i = 0; i < iters; ++i) sum += fn();
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best_ns) best_ns = ns;
    cs = sum / iters;
  }
  std::printf("%-26s %12.1f ns/op  %.12g\n", name, best_ns, cs);
}

int main() {
  TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(10.0, 25.0).Shape();
  NCollection_List<TopoDS_Shape> box_top;
  box_top.Append(find_top_face(box));
  NCollection_List<TopoDS_Shape> cyl_top;
  cyl_top.Append(find_top_face(cyl));
  TopoDS_Wire rect = make_rect_wire();
  TopoDS_Wire slot = make_slot_wire();

  run_bench("box_offset_intersect", 20, [&]() {
    BRepOffsetAPI_MakeOffsetShape mk;
    mk.PerformByJoin(box, 2.0, 1e-4, BRepOffset_Skin, false, false, GeomAbs_Intersection);
    GProp_GProps gp;
    BRepGProp::VolumeProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  run_bench("box_offset_arc", 10, [&]() {
    BRepOffsetAPI_MakeOffsetShape mk;
    mk.PerformByJoin(box, 2.0, 1e-4, BRepOffset_Skin, false, false, GeomAbs_Arc);
    GProp_GProps gp;
    BRepGProp::VolumeProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  run_bench("box_thick_solid", 20, [&]() {
    BRepOffsetAPI_MakeThickSolid mk;
    mk.MakeThickSolidByJoin(box, box_top, -1.5, 1e-4, BRepOffset_Skin, false, false, GeomAbs_Intersection);
    GProp_GProps gp;
    BRepGProp::VolumeProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  run_bench("cylinder_thick_cup", 20, [&]() {
    BRepOffsetAPI_MakeThickSolid mk;
    mk.MakeThickSolidByJoin(cyl, cyl_top, -2.0, 1e-4, BRepOffset_Skin, false, false, GeomAbs_Intersection);
    GProp_GProps gp;
    BRepGProp::VolumeProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  run_bench("wire_offset_rect_arc", 50, [&]() {
    BRepOffsetAPI_MakeOffset mk(rect, GeomAbs_Arc);
    mk.Perform(1.5);
    GProp_GProps gp;
    BRepGProp::LinearProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  run_bench("wire_offset_slot_arc", 50, [&]() {
    BRepOffsetAPI_MakeOffset mk(slot, GeomAbs_Arc);
    mk.Perform(1.5);
    GProp_GProps gp;
    BRepGProp::LinearProperties(mk.Shape(), gp);
    return gp.Mass();
  });

  return 0;
}
