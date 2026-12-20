// Timing of occt-prim's workloads in OCCT 8.0.2, the C++ side of crates/occt-prim/examples/bench.rs (same
// workloads, same sizes). Prints ns per operation, best of 5 runs of N operations.
//
//   box, wedge, cylinder, cylinder_ang, cone, sphere, sphere_zone, torus   BRepPrimAPI_Make*(...).Solid() in a
//            tilted frame
//   revolution  BRepPrimAPI_MakeRevolution of a cubic B-spline meridian (includes GeomProjLib::Curve2d)
//   prism_poly  BRepPrimAPI_MakePrism of an 8-sided planar face (goldens/prim_bench_polygon.brep)
//   prism_disk  BRepPrimAPI_MakePrism of a disk with a square hole, Copy = true (goldens/prim_bench_disk.brep)
//   prism_wire  BRepPrimAPI_MakePrism of the slot wire (lines and tangent arcs: SetContinuity runs BRepLProp)
//
//   make -C oracle bin/prim_bench && oracle/bin/prim_bench   (writes the two .brep inputs when they are missing)
#include "prim_fp.hxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevolution.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BSplineCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <gp_Circ.hxx>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>

static double best(const std::function<void()> &f) {
  double b = 1e300;
  for (int k = 0; k < 5; ++k) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    b = std::min(b, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count());
  }
  return b;
}
static void report(const char *name, int n, const std::function<void()> &f) { printf("%-14s %10.1f ns/op\n", name, best(f) / n); }

static std::string load_or_write(const std::string &path, const std::function<TopoDS_Shape()> &make) {
  std::ifstream in(path);
  if (in) {
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }
  std::string t = prim::brep_text(make());
  std::ofstream(path) << t;
  return t;
}

int main(int argc, char **argv) {
  std::string dir = argc > 1 ? argv[1] : "goldens";
  gp_Ax2 ax(gp_Pnt(1, 2, 3), gp_Dir(0.2, 0.3, 0.9), gp_Dir(1, 0, 0));
  gp_Ax2 a(ax.Location(), ax.Direction(), ax.XDirection());
  TopoDS_Shape poly = prim::brep_read(load_or_write(dir + "/prim_bench_polygon.brep", [&] {
    BRepBuilderAPI_MakePolygon p;
    for (int i = 0; i < 8; ++i) p.Add(gp_Pnt(10 * cos(i * M_PI / 4), 10 * sin(i * M_PI / 4), 0));
    p.Close();
    return TopoDS_Shape(BRepBuilderAPI_MakeFace(p.Wire()).Face());
  }));
  TopoDS_Shape disk = prim::brep_read(load_or_write(dir + "/prim_bench_disk.brep", [&] {
    BRepBuilderAPI_MakeFace mf(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp::XOY(), 10))).Wire());
    BRepBuilderAPI_MakePolygon p(gp_Pnt(-3, -3, 0), gp_Pnt(3, -3, 0), gp_Pnt(3, 3, 0), gp_Pnt(-3, 3, 0), true);
    TopoDS_Wire h = p.Wire();
    h.Reverse();
    mf.Add(h);
    return TopoDS_Shape(mf.Face());
  }));
  TopoDS_Shape slot = prim::brep_read(load_or_write(dir + "/prim_bench_slot.brep", [&] {
    gp_Pnt p1(0, -2, 0), p2(10, -2, 0), p3(10, 2, 0), p4(0, 2, 0);
    BRepBuilderAPI_MakeWire w;
    w.Add(BRepBuilderAPI_MakeEdge(p1, p2));
    w.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p2, gp_Pnt(12, 0, 0), p3).Value()));
    w.Add(BRepBuilderAPI_MakeEdge(p3, p4));
    w.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p4, gp_Pnt(-2, 0, 0), p1).Value()));
    return TopoDS_Shape(w.Wire());
  }));
  TColgp_Array1OfPnt poles(1, 5);
  double px[5] = {2, 3, 2.5, 4, 3}, pz[5] = {0, 1, 2, 3, 4};
  for (int i = 1; i <= 5; ++i) poles(i) = gp_Pnt(px[i - 1], 0, pz[i - 1]);
  TColStd_Array1OfReal knots(1, 3);
  TColStd_Array1OfInteger mults(1, 3);
  knots(1) = 0; knots(2) = 0.4; knots(3) = 1;
  mults(1) = 4; mults(2) = 1; mults(3) = 4;
  occ::handle<Geom_BSplineCurve> mer = new Geom_BSplineCurve(poles, knots, mults, 3);

  const int N = 2000;
  size_t sink = 0;
  report("box", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeBox(a, 1 + i * 1e-4, 2, 3).Solid().IsNull(); });
  report("wedge", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeWedge(a, 4 + i * 1e-4, 2, 3, 1, 0.5, 3, 2.5).Solid().IsNull(); });
  report("cylinder", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeCylinder(a, 1 + i * 1e-4, 2).Solid().IsNull(); });
  report("cylinder_ang", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeCylinder(a, 1 + i * 1e-4, 2, 3).Solid().IsNull(); });
  report("cone", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeCone(a, 1 + i * 1e-4, 0.5, 2).Solid().IsNull(); });
  report("sphere", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeSphere(a, 1 + i * 1e-4).Solid().IsNull(); });
  report("sphere_zone", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeSphere(a, 1 + i * 1e-4, -0.5, 1, 4).Solid().IsNull(); });
  report("torus", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeTorus(a, 3 + i * 1e-4, 1).Solid().IsNull(); });
  report("revolution", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakeRevolution(a, mer, 0.1, 0.9 - i * 1e-5).Solid().IsNull(); });
  report("prism_poly", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakePrism(poly, gp_Vec(1, 2, 5 + i * 1e-4)).Shape().IsNull(); });
  report("prism_disk", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakePrism(disk, gp_Vec(1, 2, 5 + i * 1e-4), true).Shape().IsNull(); });
  report("prism_wire", N, [&] { for (int i = 0; i < N; ++i) sink += BRepPrimAPI_MakePrism(slot, gp_Vec(0, 1, 5 + i * 1e-4)).Shape().IsNull(); });
  return (int)(sink > 1000000);
}
