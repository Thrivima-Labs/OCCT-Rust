// Timing of occt-brepbuilder2's workloads in OCCT 8.0.2, the C++ side of
// crates/occt-brepbuilder2/examples/bench.rs (same workloads on the same shapes). Prints `name ns/op checksum`,
// best of 5 runs.
//
// Input: goldens/brepb_bench.brep (occt-brepbuilder's bench compound: 8 solids, 8 faces with pcurve edges,
// 48 edges on lines, conics, Bezier and B-spline curves; written by oracle/bin/brepb_bench).
//   td      GCPnts_TangentialDeflection(BRepAdaptor_Curve(E), 0.2 rad, 1e-2) on every edge with a 3D curve
//   qud     GCPnts_QuasiUniformDeflection(BRepAdaptor_Curve(E), 1e-2) (default continuity C1)
//   ud      GCPnts_UniformDeflection(BRepAdaptor_Curve(E), 1e-2)
//   ua      GCPnts_UniformAbscissa(BRepAdaptor_Curve(E), 20 points, 1e-6)
//   len     GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(E))
//   trsf    BRepBuilderAPI_Transform(solid, scale 1.5 * rotation) on every solid (BRepTools_Modifier)
//   copy    BRepBuilderAPI_Copy(compound, copyGeom = true)
//   cof     BRepLib::ContinuityOfFaces(E, F1, F2, 1e-10) on every edge shared by two faces (or a seam) of the solids
//   fs      BRepLib_FindSurface(W, -1, OnlyPlane = false, OnlyClosed = true) on every wire of the compound
//   rs      BRepTools_ReShape: CopyVertex(V, 1e-6) for every vertex, then Apply(compound) (new ReShape per run)
//   sps     BRepLib::SameParameter(compound, 1e-5, forced = true) (in place, last: it changes the tolerances)
//
//   make -C oracle bin/brepb2_bench && oracle/bin/brepb2_bench
#include "brepb_common.hxx"
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepTools_ReShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GCPnts_QuasiUniformDeflection.hxx>
#include <GCPnts_TangentialDeflection.hxx>
#include <GCPnts_UniformAbscissa.hxx>
#include <GCPnts_UniformDeflection.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <chrono>
#include <fstream>
#include <functional>
#include <array>

using namespace bb;

static double best(const std::function<void()> &f) {
  double b = 1e300;
  for (int k = 0; k < 5; ++k) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    b = std::min(b, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count());
  }
  return b;
}
static void report(const char *name, long n, const std::function<double()> &f) {
  double cs = 0;
  double t = best([&] { cs = f(); });
  printf("%-8s %12.1f ns/op  checksum %.17e\n", name, t / n, cs);
}
static double vsum(const TopoDS_Shape &s) {
  double c = 0;
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_VERTEX, m);
  for (int i = 1; i <= m.Extent(); ++i) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(m(i)));
    c += p.X() + 0.5 * p.Y() + 0.25 * p.Z() + BRep_Tool::Tolerance(TopoDS::Vertex(m(i)));
  }
  return c + m.Extent();
}

int main() {
  std::ifstream in("goldens/brepb_bench.brep");
  if (!in) { std::fprintf(stderr, "goldens/brepb_bench.brep missing: run oracle/bin/brepb_bench first\n"); return 1; }
  TopoDS_Shape S;
  BRep_Builder B;
  BRepTools::Read(S, in, B);
  std::vector<TopoDS_Edge> edges;
  std::vector<TopoDS_Shape> solids;
  TopTools_IndexedMapOfShape em;
  TopExp::MapShapes(S, TopAbs_EDGE, em);
  for (int i = 1; i <= em.Extent(); ++i) {
    double f, l;
    if (!BRep_Tool::Curve(TopoDS::Edge(em(i)), f, l).IsNull()) edges.push_back(TopoDS::Edge(em(i)));
  }
  for (TopoDS_Iterator it(S); it.More(); it.Next())
    if (it.Value().ShapeType() == TopAbs_SOLID) solids.push_back(it.Value());
  long ne = (long)edges.size();
  report("td", ne, [&] {
    double c = 0;
    for (auto &e : edges) {
      BRepAdaptor_Curve a(e);
      GCPnts_TangentialDeflection g(a, 0.2, 1e-2);
      c += g.NbPoints();
      for (int i = 1; i <= g.NbPoints(); ++i) c += g.Parameter(i);
    }
    return c;
  });
  report("qud", ne, [&] {
    double c = 0;
    for (auto &e : edges) {
      BRepAdaptor_Curve a(e);
      GCPnts_QuasiUniformDeflection g(a, 1e-2);
      if (!g.IsDone()) continue;
      c += g.NbPoints();
      for (int i = 1; i <= g.NbPoints(); ++i) c += g.Parameter(i);
    }
    return c;
  });
  report("ud", ne, [&] {
    double c = 0;
    for (auto &e : edges) {
      BRepAdaptor_Curve a(e);
      GCPnts_UniformDeflection g(a, 1e-2);
      if (!g.IsDone()) continue;
      c += g.NbPoints();
      for (int i = 1; i <= g.NbPoints(); ++i) c += g.Parameter(i);
    }
    return c;
  });
  report("ua", ne, [&] {
    double c = 0;
    for (auto &e : edges) {
      BRepAdaptor_Curve a(e);
      GCPnts_UniformAbscissa g(a, 20, 1e-6);
      if (!g.IsDone()) continue;
      c += g.NbPoints();
      for (int i = 1; i <= g.NbPoints(); ++i) c += g.Parameter(i);
    }
    return c;
  });
  report("len", ne, [&] {
    double c = 0;
    for (auto &e : edges) {
      BRepAdaptor_Curve a(e);
      c += GCPnts_AbscissaPoint::Length(a);
    }
    return c;
  });
  gp_Trsf T;
  T.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(0, 0, 1)), 0.7);
  gp_Trsf T2;
  T2.SetScale(gp_Pnt(0, 0, 0), 1.5);
  T = T2 * T;
  report("trsf", (long)solids.size(), [&] {
    double c = 0;
    for (auto &s : solids) c += vsum(BRepBuilderAPI_Transform(s, T, true).Shape());
    return c;
  });
  report("copy", 1, [&] { return vsum(BRepBuilderAPI_Copy(S, true).Shape()); });
  std::vector<std::array<TopoDS_Shape, 3>> efs;
  for (auto &so : solids) {
    TopTools_IndexedDataMapOfShapeListOfShape m;
    TopExp::MapShapesAndAncestors(so, TopAbs_EDGE, TopAbs_FACE, m);
    for (int i = 1; i <= m.Extent(); ++i)
      if (m(i).Extent() == 2) efs.push_back({m.FindKey(i), m(i).First(), m(i).Last()});
  }
  report("cof", (long)efs.size(), [&] {
    double c = 0;
    for (auto &t : efs) c += (int)BRepLib::ContinuityOfFaces(TopoDS::Edge(t[0]), TopoDS::Face(t[1]), TopoDS::Face(t[2]), 1e-10);
    return c;
  });
  std::vector<TopoDS_Shape> wires;
  TopTools_IndexedMapOfShape wm;
  TopExp::MapShapes(S, TopAbs_WIRE, wm);
  for (int i = 1; i <= wm.Extent(); ++i) wires.push_back(wm(i));
  report("fs", (long)wires.size(), [&] {
    double c = 0;
    for (auto &w : wires) {
      BRepLib_FindSurface f(w, -1, false, true);
      c += f.Found() + f.ToleranceReached();
    }
    return c;
  });
  TopTools_IndexedMapOfShape vm;
  TopExp::MapShapes(S, TopAbs_VERTEX, vm);
  report("rs", 1, [&] {
    occ::handle<BRepTools_ReShape> rs = new BRepTools_ReShape;
    for (int i = 1; i <= vm.Extent(); ++i) rs->CopyVertex(TopoDS::Vertex(vm(i)), 1e-6);
    return vsum(rs->Apply(S));
  });
  report("sps", 1, [&] {
    BRepLib::SameParameter(S, 1e-5, true);
    return vsum(S);
  });
}
