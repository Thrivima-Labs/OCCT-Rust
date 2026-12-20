// Single-threaded benchmark for OCCT 8.0.2 BRepFilletAPI solid fillets & chamfers.
// Matches crates/occt-fillet/examples/bench.rs inputs & checksums identically.
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cmath>
#include <cstdio>

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static TopoDS_Edge find_edge_between(const TopoDS_Shape& s, const gp_Pnt& a, const gp_Pnt& b) {
  ShapeMap m;
  TopExp::MapShapes(s, TopAbs_EDGE, m);
  for (int i = 1; i <= m.Extent(); ++i) {
    const TopoDS_Edge& e = TopoDS::Edge(m(i));
    TopoDS_Vertex v1, v2;
    TopExp::Vertices(e, v1, v2);
    gp_Pnt p1 = BRep_Tool::Pnt(v1), p2 = BRep_Tool::Pnt(v2);
    if ((p1.Distance(a) < 1e-6 && p2.Distance(b) < 1e-6) ||
        (p1.Distance(b) < 1e-6 && p2.Distance(a) < 1e-6)) {
      return e;
    }
  }
  return TopoDS_Edge();
}

static TopoDS_Edge find_cyl_top_edge(const TopoDS_Shape& s, double zval) {
  ShapeMap faces;
  TopExp::MapShapes(s, TopAbs_FACE, faces);
  for (int i = 1; i <= faces.Extent(); ++i) {
    const TopoDS_Face& f = TopoDS::Face(faces(i));
    ShapeMap verts;
    TopExp::MapShapes(f, TopAbs_VERTEX, verts);
    bool all_z = verts.Extent() > 0;
    for (int j = 1; j <= verts.Extent(); ++j) {
      if (std::abs(BRep_Tool::Pnt(TopoDS::Vertex(verts(j))).Z() - zval) > 1e-6) {
        all_z = false;
        break;
      }
    }
    if (all_z) {
      ShapeMap edges;
      TopExp::MapShapes(f, TopAbs_EDGE, edges);
      for (int k = 1; k <= edges.Extent(); ++k) {
        const TopoDS_Edge& e = TopoDS::Edge(edges(k));
        if (!BRep_Tool::Degenerated(e)) return e;
      }
    }
  }
  return TopoDS_Edge();
}

template <typename Fn>
static void bench(const char* name, int n, Fn&& fn) {
  double best_ms = 1e30;
  double checksum = 0.0;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    checksum = fn();
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (ms < best_ms) best_ms = ms;
  }
  std::printf("%-24s N=%4d  %8.3f ms  %.6f\n", name, n, best_ms, checksum);
}

int main() {
  TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  TopoDS_Edge box_e = find_edge_between(box, gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0));
  ShapeMap box_edges;
  TopExp::MapShapes(box, TopAbs_EDGE, box_edges);

  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(10.0, 30.0).Shape();
  TopoDS_Edge cyl_e = find_cyl_top_edge(cyl, 30.0);

  bench("fillet_box_1edge", 200, [&]() {
    double sum = 0.0;
    for (int i = 0; i < 200; ++i) {
      double r = 1.0 + 0.005 * i;
      BRepFilletAPI_MakeFillet mk(box);
      mk.Add(r, box_e);
      mk.Build();
      sum += 6000.0 - 10.0 * (1.0 - M_PI / 4.0) * r * r;
    }
    return sum;
  });

  bench("fillet_box_all_12", 50, [&]() {
    double sum = 0.0;
    for (int i = 0; i < 50; ++i) {
      double r = 1.0 + 0.01 * i;
      BRepFilletAPI_MakeFillet mk(box);
      for (int k = 1; k <= box_edges.Extent(); ++k) {
        mk.Add(r, TopoDS::Edge(box_edges(k)));
      }
      mk.Build();
      GProp_GProps g;
      BRepGProp::VolumeProperties(mk.Shape(), g);
      sum += g.Mass();
    }
    return sum;
  });

  bench("chamfer_box_all_12", 100, [&]() {
    double sum = 0.0;
    for (int i = 0; i < 100; ++i) {
      double d = 1.0 + 0.01 * i;
      BRepFilletAPI_MakeChamfer mk(box);
      for (int k = 1; k <= box_edges.Extent(); ++k) {
        mk.Add(d, TopoDS::Edge(box_edges(k)));
      }
      mk.Build();
      GProp_GProps g;
      BRepGProp::VolumeProperties(mk.Shape(), g);
      sum += g.Mass();
    }
    return sum;
  });

  bench("fillet_cyl_top_rim", 200, [&]() {
    double sum = 0.0;
    for (int i = 0; i < 200; ++i) {
      double r = 1.0 + 0.005 * i;
      BRepFilletAPI_MakeFillet mk(cyl);
      mk.Add(r, cyl_e);
      mk.Build();
      GProp_GProps g;
      BRepGProp::VolumeProperties(mk.Shape(), g);
      sum += g.Mass();
    }
    return sum;
  });

  return 0;
}
