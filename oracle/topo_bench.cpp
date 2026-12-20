// Timing of the topology layer in OCCT 8.0.2, the C++ side of crates/occt-topo/examples/bench.rs (same workloads,
// same sizes). Prints ns per operation, best of 5 runs.
//
//   build    a 60x60 grid shell with BRep_Builder: 3721 vertices, 7320 edges (2 vertex children each), 3600 wires,
//            3600 faces; ns per sub-shape created
//   explore  TopExp_Explorer over the shell for FACE, EDGE and VERTEX; ns per shape visited
//   map      TopExp::MapShapes(shell, EDGE); ns per edge occurrence
//   anc      TopExp::MapShapesAndAncestors(shell, EDGE, FACE); ns per edge occurrence
//   lookup   IndexedMapOfShape::FindIndex (IsSame hashing) for every edge occurrence; ns per lookup
//   located  explorer over a compound of 400 located copies of a 10x10 grid (3 nested locations); ns per face
#include "topo_common.hxx"
#include <BRep_Builder.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <chrono>
#include <vector>

static TopoDS_Shell grid(int n) {
  BRep_Builder B;
  std::vector<TopoDS_Vertex> v((n + 1) * (n + 1));
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i) B.MakeVertex(v[j * (n + 1) + i], gp_Pnt(i, j, 0), 1e-7);
  auto edge = [&](const TopoDS_Vertex &a, const TopoDS_Vertex &b) {
    TopoDS_Edge e;
    B.MakeEdge(e);
    B.Add(e, a.Oriented(TopAbs_FORWARD));
    B.Add(e, b.Oriented(TopAbs_REVERSED));
    return e;
  };
  std::vector<TopoDS_Edge> h(n * (n + 1)), w(n * (n + 1));  // h: along x, w: along y
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i < n; ++i) h[j * n + i] = edge(v[j * (n + 1) + i], v[j * (n + 1) + i + 1]);
  for (int i = 0; i <= n; ++i)
    for (int j = 0; j < n; ++j) w[i * n + j] = edge(v[j * (n + 1) + i], v[(j + 1) * (n + 1) + i]);
  TopoDS_Shell sh;
  B.MakeShell(sh);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i) {
      TopoDS_Wire wi;
      B.MakeWire(wi);
      B.Add(wi, h[j * n + i]);
      B.Add(wi, w[(i + 1) * n + j]);
      B.Add(wi, h[(j + 1) * n + i].Reversed());
      B.Add(wi, w[i * n + j].Reversed());
      TopoDS_Face f;
      B.MakeFace(f);
      B.Add(f, wi);
      B.Add(sh, f);
    }
  return sh;
}

template <class F>
static double best(F f) {
  double b = 1e300;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
    if (ns < b) b = ns;
  }
  return b;
}

static volatile size_t sink;

int main() {
  const int N = 60;
  const double nsub = (N + 1) * (N + 1) + 2.0 * N * (N + 1) + 2.0 * N * N + 1;
  double t = best([&] { sink = grid(N).NbChildren(); });
  std::printf("build    %8.1f ns/shape\n", t / nsub);

  TopoDS_Shell sh = grid(N);
  for (TopAbs_ShapeEnum ty : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX}) {
    size_t cnt = 0;
    for (TopExp_Explorer ex(sh, ty); ex.More(); ex.Next()) ++cnt;
    double te = best([&] {
      size_t c = 0;
      for (TopExp_Explorer ex(sh, ty); ex.More(); ex.Next()) c += ex.Current().Orientation();
      sink = c;
    });
    std::printf("explore %s %8.1f ns/shape (%zu)\n", ty == TopAbs_FACE ? "F" : ty == TopAbs_EDGE ? "E" : "V",
                te / cnt, cnt);
  }
  const double nocc = 4.0 * N * N;
  double tm = best([&] {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(sh, TopAbs_EDGE, m);
    sink = m.Extent();
  });
  std::printf("map      %8.1f ns/occurrence\n", tm / nocc);
  double ta = best([&] {
    TopTools_IndexedDataMapOfShapeListOfShape m;
    TopExp::MapShapesAndAncestors(sh, TopAbs_EDGE, TopAbs_FACE, m);
    sink = m.Extent();
  });
  std::printf("anc      %8.1f ns/occurrence\n", ta / nocc);
  TopTools_IndexedMapOfShape em;
  TopExp::MapShapes(sh, TopAbs_EDGE, em);
  std::vector<TopoDS_Shape> occ;
  for (TopExp_Explorer ex(sh, TopAbs_EDGE); ex.More(); ex.Next()) occ.push_back(ex.Current());
  double tl = best([&] {
    size_t s = 0;
    for (int k = 0; k < 10; ++k)
      for (const TopoDS_Shape &e : occ) s += em.FindIndex(e);
    sink = s;
  });
  std::printf("lookup   %8.1f ns/lookup\n", tl / (10.0 * occ.size()));

  // Located copies: compound of 20 compounds (location a) of 20 grids (location b, then c).
  TopoDS_Shell g = grid(10);
  gp_Trsf a, b, c;
  a.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.3);
  b.SetTranslation(gp_Vec(5, 0, 1));
  c.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 1)), 0.7);
  BRep_Builder B;
  TopoDS_Compound top;
  B.MakeCompound(top);
  for (int i = 0; i < 20; ++i) {
    TopoDS_Compound mid;
    B.MakeCompound(mid);
    for (int j = 0; j < 20; ++j)
      B.Add(mid, g.Moved(TopLoc_Location(c)).Moved(TopLoc_Location(b)));
    B.Add(top, mid.Moved(TopLoc_Location(a)));
  }
  double tc = best([&] {
    size_t s = 0;
    for (TopExp_Explorer ex(top, TopAbs_FACE); ex.More(); ex.Next()) s += ex.Current().Location().IsIdentity();
    sink = s;
  });
  std::printf("located  %8.1f ns/face\n", tc / (400.0 * 100));
}
