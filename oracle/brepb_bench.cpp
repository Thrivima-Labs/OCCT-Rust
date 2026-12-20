// Timing of occt-brepbuilder's workloads in OCCT 8.0.2, the C++ side of crates/occt-brepbuilder/examples/bench.rs
// (same workloads on the same shapes). Prints `name ns/op checksum`, best of 5 runs.
//
// Input: goldens/brepb_bench.brep (written when missing): a compound with a fixed seed of solids (primitives),
// faces on elementary and B-spline surfaces carrying pcurve-only edges, and edges on lines, conics, Bezier and
// B-spline curves (badapt_common.hxx generators).
//   edge_par    BRepLib_MakeEdge(C, p1, p2) on every curve (10%..90% of its range)
//   edge_pnt    BRepLib_MakeEdge(C, P1, P2): the points at 25% and 75% projected back (Extrema_ExtPC)
//   edge_2d     BRepLib_MakeEdge(C2d, S, p1, p2) on every stored pcurve of the faces
//   polygon     BRepLib_MakePolygon through 12 points, closed
//   wire        BRepLib_MakeWire of the 12 polygon edges added back to front
//   face_uv     BRepLib_MakeFace(S, u1, u2, v1, v2, 1e-7) on every face's surface (natural boundary edges)
//   face_wire   BRepLib_MakeFace(plane, polygon wire, Inside = true) (CheckInside: BRepTopAdaptor_FClass2d)
//   utol        BRepLib::UpdateTolerances(solid, true) on the solids
//   uitol       BRepLib::UpdateInnerTolerances(solid) on the solids
//
//   make -C oracle bin/brepb_bench && oracle/bin/brepb_bench
#include "brepb_common.hxx"
#include <BRepLib_MakeFace.hxx>
#include <Geom_Plane.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <chrono>
#include <fstream>
#include <functional>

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
  printf("%-12s %10.1f ns/op  checksum %.17g\n", name, t / n, cs);
}
static double vsum(const TopoDS_Shape &s) {
  double c = 0;
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_VERTEX, m);
  for (int i = 1; i <= m.Extent(); ++i) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(m(i)));
    c += p.X() + 0.5 * p.Y() + 0.25 * p.Z() + BRep_Tool::Tolerance(TopoDS::Vertex(m(i)));
  }
  TopTools_IndexedMapOfShape e;
  TopExp::MapShapes(s, TopAbs_EDGE, e);
  for (int i = 1; i <= e.Extent(); ++i) c += BRep_Tool::Tolerance(TopoDS::Edge(e(i)));
  return c + m.Extent() + 3 * e.Extent();
}

int main() {
  const std::string path = "goldens/brepb_bench.brep";
  std::string txt;
  {
    std::ifstream in(path);
    if (in) { std::stringstream ss; ss << in.rdbuf(); txt = ss.str(); }
  }
  if (txt.empty()) {
    Rng r(0xb5eb6c);
    BRep_Builder B; TopoDS_Compound C; B.MakeCompound(C);
    for (int i = 0; i < 8; ++i) B.Add(C, solid(r));
    for (int i = 0; i < 8; ++i) {
      TopoDS_Shape fp = faceWithPcurves(r);
      B.Add(C, fp);
    }
    static const int fams[] = {0, 1, 2, 5, 6, 7};
    for (int i = 0; i < 48; ++i) B.Add(C, curveEdge(r, fams[i % 6]));
    std::ofstream(path) << text(C);
    txt = text(C);
  }
  TopoDS_Shape S;
  { std::istringstream is(txt); BRep_Builder B; BRepTools::Read(S, is, B); }
  std::vector<TopoDS_Shape> solids, faces;
  std::vector<occ::handle<Geom_Curve>> curves;
  std::vector<std::pair<double, double>> ranges;
  for (TopoDS_Iterator it(S); it.More(); it.Next()) {
    const TopoDS_Shape &x = it.Value();
    if (x.ShapeType() == TopAbs_SOLID) solids.push_back(x);
    else if (x.ShapeType() == TopAbs_EDGE) {
      double f, l;
      occ::handle<Geom_Curve> c = BRep_Tool::Curve(TopoDS::Edge(x), f, l);
      if (!c.IsNull()) { curves.push_back(c); ranges.push_back({f, l}); }
    }
  }
  for (TopExp_Explorer ex(S, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(ex.Current());
  std::vector<std::tuple<occ::handle<Geom2d_Curve>, occ::handle<Geom_Surface>, double, double>> pcs;
  for (TopExp_Explorer ex(S, TopAbs_FACE); ex.More(); ex.Next()) {
    if (ex.Current().Location().IsIdentity() == false) continue;
    const TopoDS_Face &f = TopoDS::Face(ex.Current());
    for (TopoDS_Iterator it(S); it.More(); it.Next()) {
      if (it.Value().ShapeType() != TopAbs_COMPOUND) continue;
      for (TopExp_Explorer ee(it.Value(), TopAbs_EDGE); ee.More(); ee.Next()) {
        double a, b; bool stored;
        occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(TopoDS::Edge(ee.Current()), f, a, b, &stored);
        if (!pc.IsNull() && stored && ee.Current().Location().IsIdentity()) pcs.push_back({pc, BRep_Tool::Surface(f), a, b});
      }
    }
  }
  std::vector<gp_Pnt> poly;
  for (int j = 0; j < 12; ++j) poly.push_back(gp_Pnt(3 * std::cos(0.5 * j + 0.1), 2 * std::sin(0.5 * j + 0.1), 0.01 * j));
  poly.back() = gp_Pnt(poly.back().X(), poly.back().Y(), 0);
  for (auto &p : poly) p.SetZ(0);
  const int R = 50;
  report("edge_par", (long)curves.size() * R, [&] {
    double c = 0;
    for (int k = 0; k < R; ++k)
      for (size_t i = 0; i < curves.size(); ++i) {
        double f = ranges[i].first, l = ranges[i].second;
        BRepLib_MakeEdge me(curves[i], f + 0.1 * (l - f), f + 0.9 * (l - f));
        c += me.IsDone() ? BRep_Tool::Pnt(me.Vertex1()).X() + BRep_Tool::Pnt(me.Vertex2()).Y() : 1;
      }
    return c;
  });
  report("edge_pnt", (long)curves.size() * R, [&] {
    double c = 0;
    for (int k = 0; k < R; ++k)
      for (size_t i = 0; i < curves.size(); ++i) {
        double f = ranges[i].first, l = ranges[i].second;
        gp_Pnt p1 = curves[i]->Value(f + 0.25 * (l - f)), p2 = curves[i]->Value(f + 0.75 * (l - f));
        BRepLib_MakeEdge me(curves[i], p1, p2);
        double a = 0, b = 0;
        if (me.IsDone()) BRep_Tool::Range(me.Edge(), a, b);
        c += a + 2 * b + (int)me.Error();
      }
    return c;
  });
  report("edge_2d", (long)pcs.size() * R, [&] {
    double c = 0;
    for (int k = 0; k < R; ++k)
      for (auto &[pc, s, a, b] : pcs) {
        BRepLib_MakeEdge me(pc, s, a + 0.1 * (b - a), b - 0.1 * (b - a));
        c += me.IsDone() ? BRep_Tool::Pnt(me.Vertex1()).X() + BRep_Tool::Pnt(me.Vertex2()).Z() : 1;
      }
    return c;
  });
  const int RP = 2000;
  report("polygon", (long)RP, [&] {
    double c = 0;
    for (int k = 0; k < RP; ++k) {
      BRepLib_MakePolygon mp;
      for (auto &p : poly) mp.Add(p);
      mp.Close();
      c += BRep_Tool::Pnt(mp.LastVertex()).X() + (mp.Wire().Closed() ? 1 : 0);
    }
    return c;
  });
  BRepLib_MakePolygon mp0;
  for (auto &p : poly) mp0.Add(p);
  mp0.Close();
  TopoDS_Wire W0 = mp0.Wire();
  std::vector<TopoDS_Edge> wedges;
  for (TopoDS_Iterator it(W0); it.More(); it.Next()) wedges.push_back(TopoDS::Edge(it.Value()));
  report("wire", (long)RP, [&] {
    double c = 0;
    for (int k = 0; k < RP; ++k) {
      BRepLib_MakeWire mw;
      for (int j = (int)wedges.size() - 1; j >= 0; --j) mw.Add(wedges[j]);
      c += (mw.Wire().Closed() ? 1 : 0) + (int)mw.Error() + BRep_Tool::Pnt(mw.Vertex()).Y();
    }
    return c;
  });
  report("face_uv", (long)faces.size() * R, [&] {
    double c = 0;
    for (int k = 0; k < R; ++k)
      for (auto &f : faces) {
        TopLoc_Location L;
        occ::handle<Geom_Surface> s = BRep_Tool::Surface(TopoDS::Face(f), L); // untransformed, as the Rust side
        double u1, u2, v1, v2;
        s->Bounds(u1, u2, v1, v2);
        u1 = std::max(u1, -5.0); u2 = std::min(u2, 5.0); v1 = std::max(v1, -5.0); v2 = std::min(v2, 5.0);
        BRepLib_MakeFace mf(s, u1, u2, v1, v2, 1e-7);
        c += mf.IsDone() ? vsum(mf.Face()) : 1;
      }
    return c;
  });
  occ::handle<Geom_Plane> pl = new Geom_Plane(gp_Pln());
  report("face_wire", (long)RP, [&] {
    double c = 0;
    for (int k = 0; k < RP; ++k) {
      BRepLib_MakeFace mf(pl, k % 2 ? TopoDS::Wire(W0.Reversed()) : W0, true);
      TopExp_Explorer ex(mf.Face(), TopAbs_WIRE);
      c += ex.Current().Orientation() == TopAbs_FORWARD ? 1 : 2;
    }
    return c;
  });
  const int RS = 20;
  report("utol", (long)solids.size() * RS, [&] {
    double c = 0;
    for (int k = 0; k < RS; ++k)
      for (auto &s : solids) { BRepLib::UpdateTolerances(s, true); c += vsum(s); }
    return c;
  });
  report("uitol", (long)solids.size() * RS, [&] {
    double c = 0;
    for (int k = 0; k < RS; ++k)
      for (auto &s : solids) { BRepLib::UpdateInnerTolerances(s); c += vsum(s); }
    return c;
  });
}
