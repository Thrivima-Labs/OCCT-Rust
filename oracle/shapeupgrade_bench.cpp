// Single-threaded benchmark for OCCT 8.0.2 ShapeUpgrade operations.
// Prints `name ns/op checksum` (best of 5).
#include "oracle.hxx"

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <Geom_BSplineCurve.hxx>
#include <ShapeUpgrade.hxx>
#include <ShapeUpgrade_RemoveInternalWires.hxx>
#include <ShapeUpgrade_ShapeDivideAngle.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

static int countF(const TopoDS_Shape& s) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_FACE, m);
  return m.Extent();
}

static int countE(const TopoDS_Shape& s) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_EDGE, m);
  return m.Extent();
}

static int countW(const TopoDS_Shape& s) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_WIRE, m);
  return m.Extent();
}

template <typename Fn>
static void bench(const char* name, int iters, Fn&& fn) {
  double best = 1e30;
  uint64_t chk = 0;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    uint64_t s = 0;
    for (int i = 0; i < iters; ++i) {
      s += fn();
    }
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best) best = ns;
    chk = s;
  }
  std::printf("%-24s %10.1f %llu\n", name, best, static_cast<unsigned long long>(chk));
}

int main() {
  TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 10).Shape();
  TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10, 10, 10).Shape();
  TopoDS_Shape fusedBoxes = BRepAlgoAPI_Fuse(b1, b2).Shape();

  TopoDS_Shape lb1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 20, 5, 10).Shape();
  TopoDS_Shape lb2 = BRepPrimAPI_MakeBox(gp_Pnt(0, 5, 0), 5, 15, 10).Shape();
  TopoDS_Shape lBracket = BRepAlgoAPI_Fuse(lb1, lb2).Shape();

  gp_Ax2 ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  gp_Ax2 ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(-1, 0, 0));
  TopoDS_Shape cylHalves = BRepAlgoAPI_Fuse(
    BRepPrimAPI_MakeCylinder(ax1, 5.0, 10.0, M_PI).Shape(),
    BRepPrimAPI_MakeCylinder(ax2, 5.0, 10.0, M_PI).Shape()).Shape();

  gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  TopoDS_Wire outer = BRepBuilderAPI_MakeWire(
    BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(100, 0, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 0), gp_Pnt(100, 100, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(100, 100, 0), gp_Pnt(0, 100, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(0, 100, 0), gp_Pnt(0, 0, 0))).Wire();
  BRepBuilderAPI_MakeFace mf(pln, outer);
  double radii[3] = {1.0, 3.0, 8.0};
  double cx[3] = {20.0, 50.0, 75.0};
  for (int i = 0; i < 3; ++i) {
    gp_Circ c(gp_Ax2(gp_Pnt(cx[i], 50.0, 0.0), gp_Dir(0, 0, 1)), radii[i]);
    TopoDS_Wire w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c).Edge()).Wire();
    w.Reverse();
    mf.Add(w);
  }
  TopoDS_Shape plate = mf.Shape();

  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(5.0, 10.0).Shape();

  NCollection_Array1<gp_Pnt> poles(1, 7);
  poles(1) = gp_Pnt(0, 0, 0); poles(2) = gp_Pnt(1, 2, 0); poles(3) = gp_Pnt(2, 0, 0);
  poles(4) = gp_Pnt(3, 0, 1); poles(5) = gp_Pnt(4, 2, 1); poles(6) = gp_Pnt(5, 0, 1);
  poles(7) = gp_Pnt(6, 1, 0);
  NCollection_Array1<double> knots(1, 3);
  knots(1) = 0.0; knots(2) = 1.0; knots(3) = 2.0;
  NCollection_Array1<int> mults(1, 3);
  mults(1) = 4; mults(2) = 3; mults(3) = 4;
  occ::handle<Geom_BSplineCurve> c0 = new Geom_BSplineCurve(poles, knots, mults, 3);

  bench("unify_fused_boxes", 50, [&]() -> uint64_t {
    ShapeUpgrade_UnifySameDomain u(fusedBoxes, true, true, false);
    u.Build();
    return countF(u.Shape()) * 100 + countE(u.Shape());
  });
  bench("unify_l_bracket", 50, [&]() -> uint64_t {
    ShapeUpgrade_UnifySameDomain u(lBracket, true, true, false);
    u.Build();
    return countF(u.Shape()) * 100 + countE(u.Shape());
  });
  bench("unify_cyl_halves", 50, [&]() -> uint64_t {
    ShapeUpgrade_UnifySameDomain u(cylHalves, true, true, false);
    u.Build();
    return countF(u.Shape()) * 100 + countE(u.Shape());
  });
  bench("remove_internal_wires", 200, [&]() -> uint64_t {
    ShapeUpgrade_RemoveInternalWires r(plate);
    r.MinArea() = 50.0;
    r.Perform();
    return countW(r.GetResult());
  });
  bench("divide_angle_cyl", 200, [&]() -> uint64_t {
    ShapeUpgrade_ShapeDivideAngle d(M_PI / 2.0, cyl);
    d.Perform();
    return countF(d.Result());
  });
  bench("c0_to_c1_3d", 2000, [&]() -> uint64_t {
    occ::handle<NCollection_HSequence<occ::handle<Geom_BoundedCurve>>> seq;
    return ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve(c0, seq) ? seq->Length() : 0;
  });
  return 0;
}
