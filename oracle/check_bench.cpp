// Timing of occt-check's workloads in OCCT 8.0.2, the C++ side of crates/occt-check/examples/bench.rs (same
// workloads on the same shapes). Prints `name ns/op checksum`, best of 5 runs.
//
// Input: goldens/check_bench.brep (written when missing): a compound of primitives and of results of booleans,
// fillets, chamfers, a prism, a revolution and a hollowing, all of which the port analyses (no free-form pcurve
// whose polygon turns back). Each child of the compound is one shape.
//   analyzer        BRepCheck_Analyzer(S) (geometric controls, sequential) on each shape; checksum sums
//                   (index + 1) * IsValid() and the analyzer's own statuses of the shape (none for a compound)
//   analyzer_topo   the same without geometric controls
//   edge_tolerance  BRepCheck_Edge(E).Tolerance() on every edge of every shape; checksum sums the tolerances
//
//   make -C oracle bin/check_bench && oracle/bin/check_bench
#include "check_common.hxx"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <chrono>
#include <fstream>
#include <functional>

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
  printf("%-15s %10.1f ns/op  checksum %.17g\n", name, t / n, cs);
}

static TopoDS_Shape moved(const TopoDS_Shape &s, double x, double y, double z) {
  gp_Trsf t;
  t.SetTranslation(gp_Vec(x, y, z));
  return BRepBuilderAPI_Transform(s, t, true).Shape();
}
static TopoDS_Shape box(double x, double y, double z) { return BRepPrimAPI_MakeBox(x, y, z).Shape(); }
static TopoDS_Shape cyl(double r, double h) { return BRepPrimAPI_MakeCylinder(r, h).Shape(); }

static std::vector<TopoDS_Shape> make_shapes() {
  std::vector<TopoDS_Shape> v;
  v.push_back(box(10, 20, 30));
  v.push_back(cyl(5, 10));
  v.push_back(BRepPrimAPI_MakeCone(6, 2, 9).Shape());
  v.push_back(BRepPrimAPI_MakeSphere(7).Shape());
  v.push_back(BRepPrimAPI_MakeTorus(10, 3).Shape());
  for (int i = 0; i < 4; ++i) {
    double r = 2 + i * 0.7, off = 1 + i * 0.9;
    v.push_back(BRepAlgoAPI_Cut(box(10, 10, 10), moved(cyl(r, 20), off + 3, 5, -5)).Shape());
    v.push_back(BRepAlgoAPI_Fuse(box(10, 10, 10), moved(cyl(r, 20), off + 3, 5, -5)).Shape());
    v.push_back(BRepAlgoAPI_Cut(box(10, 10, 10), moved(box(4, 4 + i, 20), 2 + i * 0.5, 3, -5)).Shape());
    v.push_back(BRepAlgoAPI_Cut(cyl(6, 10), moved(BRepPrimAPI_MakeCone(1 + i * 0.4, 3, 6).Shape(), 0, 0, 6)).Shape());
    double fr = 0.5 + i * 0.6;
    TopoDS_Shape b = box(10, 12, 8);
    BRepFilletAPI_MakeFillet f2(b);
    BRepFilletAPI_MakeChamfer c2(b);
    for (TopExp_Explorer ex(b, TopAbs_EDGE); ex.More(); ex.Next()) {
      f2.Add(fr, TopoDS::Edge(ex.Current()));
      c2.Add(fr, TopoDS::Edge(ex.Current()));
    }
    v.push_back(f2.Shape());
    v.push_back(c2.Shape());
    TopoDS_Shape cy = cyl(5, 10);
    BRepFilletAPI_MakeFillet f3(cy);
    for (TopExp_Explorer ex(cy, TopAbs_EDGE); ex.More(); ex.Next()) f3.Add(fr, TopoDS::Edge(ex.Current()));
    v.push_back(f3.Shape());
  }
  TopoDS_Shape plate = box(40, 30, 4);
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 3; ++j) plate = BRepAlgoAPI_Cut(plate, moved(cyl(2, 10), 6 + i * 9, 6 + j * 9, -3)).Shape();
  v.push_back(plate);
  {
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(10, 0, 0), gp_Pnt(13, 4, 0), gp_Pnt(10, 8, 0)).Value()).Edge();
    TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(10, 8, 0), gp_Pnt(0, 8, 0)).Edge();
    TopoDS_Edge e4 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 8, 0), gp_Pnt(0, 0, 0)).Edge();
    TopoDS_Face f = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e1, e2, e3, e4).Wire()).Face();
    v.push_back(BRepPrimAPI_MakePrism(f, gp_Vec(0, 0, 5)).Shape());
  }
  {
    BRepBuilderAPI_MakePolygon p;
    p.Add(gp_Pnt(2, 0, 0));
    p.Add(gp_Pnt(6, 0, 0));
    p.Add(gp_Pnt(6, 0, 2));
    p.Add(gp_Pnt(4, 0, 5));
    p.Add(gp_Pnt(2, 0, 5));
    p.Close();
    TopoDS_Face f = BRepBuilderAPI_MakeFace(p.Wire()).Face();
    v.push_back(BRepPrimAPI_MakeRevol(f, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 4.0).Shape());
  }
  {
    TopoDS_Shape b = box(10, 10, 10);
    TopTools_ListOfShape rm;
    rm.Append(TopExp_Explorer(b, TopAbs_FACE).Current());
    BRepOffsetAPI_MakeThickSolid t;
    t.MakeThickSolidByJoin(b, rm, -1, 1e-3);
    v.push_back(t.Shape());
  }
  return v;
}

int main() {
  const std::string path = "goldens/check_bench.brep";
  std::string text;
  {
    std::ifstream in(path);
    if (in) {
      std::stringstream ss;
      ss << in.rdbuf();
      text = ss.str();
    }
  }
  if (text.empty()) {
    BRep_Builder B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    for (const TopoDS_Shape &s : make_shapes()) B.Add(C, s);
    text = check::brep_text(C);
    std::ofstream(path) << text;
  }
  TopoDS_Shape S = check::brep_read(text);
  std::vector<TopoDS_Shape> shapes;
  for (TopoDS_Iterator it(S); it.More(); it.Next()) shapes.push_back(it.Value());
  std::vector<TopoDS_Edge> edges;
  for (const TopoDS_Shape &s : shapes) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(s, TopAbs_EDGE, m);
    for (int i = 1; i <= m.Extent(); ++i) edges.push_back(TopoDS::Edge(m(i)));
  }
  auto analyze = [&](bool geom) {
    double cs = 0;
    for (size_t i = 0; i < shapes.size(); ++i) {
      BRepCheck_Analyzer an(shapes[i], geom);
      cs += (i + 1) * (an.IsValid() ? 1.0 : 0.0);
      const occ::handle<BRepCheck_Result> &r = an.Result(shapes[i]);  // null for a compound
      if (!r.IsNull())
        for (BRepCheck_ListOfStatus::Iterator it(r->Status()); it.More(); it.Next()) cs += (int)it.Value();
    }
    return cs;
  };
  report("analyzer", (long)shapes.size(), [&] { return analyze(true); });
  report("analyzer_topo", (long)shapes.size(), [&] { return analyze(false); });
  report("edge_tolerance", (long)edges.size(), [&] {
    double cs = 0;
    for (const TopoDS_Edge &e : edges) {
      occ::handle<BRepCheck_Edge> c = new BRepCheck_Edge(e);
      cs += c->Tolerance();
    }
    return cs;
  });
}
