// Timing of occt-brepadaptor's workloads in OCCT 8.0.2, the C++ side of crates/occt-brepadaptor/examples/bench.rs
// (same workloads on the same shapes). Prints `name ns/op checksum`, best of 5 runs.
//
// Input: goldens/badapt_bench.brep (written when missing): a compound of random shapes from badapt_common.hxx with a
// fixed seed: solids, faces on B-spline / extrusion / revolution surfaces with free pcurve-only edges, wires.
//   curve_init  BRepAdaptor_Curve(E) on every edge with a 3D curve
//   curve_d1    D1 at 64 parameters of each
//   cos_init    BRepAdaptor_Curve(E, F) on every (face, edge with a pcurve) pair
//   cos_d2      D2 at 64 parameters of each (Adaptor3d_CurveOnSurface evaluation)
//   cos_nbint   BRepAdaptor_Curve(E, F) + NbIntervals(C2) (knot splitting with function roots)
//   surf_init   BRepAdaptor_Surface(F) (UV bounds of the face)
//   surf_d1     D1 on an 8x8 grid of each
//   wexp        BRepTools_WireExplorer(W, F) walk of every wire
//   comp_d0     BRepAdaptor_CompCurve(W) + D0 at 64 parameters
//
//   make -C oracle bin/badapt_bench && oracle/bin/badapt_bench
#include "badapt_common.hxx"
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <chrono>
#include <fstream>
#include <functional>

using namespace ba;

static double best(const std::function<void()> &f) {
  double b = 1e300;
  for (int k = 0; k < 5; ++k) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    b = std::min(b, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count());
  }
  return b;
}
static double sink = 0;
static void report(const char *name, long n, const std::function<double()> &f) {
  double cs = 0;
  double t = best([&] { cs = f(); });
  printf("%-12s %10.1f ns/op  checksum %.17g\n", name, t / n, cs);
}

int main() {
  const std::string path = "goldens/badapt_bench.brep";
  std::string text;
  {
    std::ifstream in(path);
    if (in) { std::stringstream ss; ss << in.rdbuf(); text = ss.str(); }
  }
  if (text.empty()) {
    Rng r(0xbe7c);
    BRep_Builder B; TopoDS_Compound C; B.MakeCompound(C);
    for (int i = 0; i < 24; ++i) {
      try {
        switch (i % 4) {
          case 0: B.Add(C, place(r, solid(r))); break;
          case 1: case 2: B.Add(C, place(r, faceWithPcurves(r))); break;
          default: B.Add(C, place(r, wireShape(r)));
        }
      } catch (const Standard_Failure &) {}
    }
    std::ostringstream os;
    BRepTools::Write(C, os, false, false, TopTools_FormatVersion_CURRENT);
    text = os.str();
    std::ofstream(path) << text;
  }
  TopoDS_Shape S;
  { std::istringstream is(text); BRep_Builder B; BRepTools::Read(S, is, B); }
  TopTools_IndexedMapOfShape M;
  TopExp::MapShapes(S, TopAbs_EDGE, M);
  std::vector<TopoDS_Edge> e3;
  for (int i = 1; i <= M.Extent(); ++i) {
    TopLoc_Location L; double f, l;
    if (!BRep_Tool::Curve(TopoDS::Edge(M(i)), L, f, l).IsNull()) e3.push_back(TopoDS::Edge(M(i)));
  }
  std::vector<TopoDS_Face> faces;
  for (TopExp_Explorer ex(S, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(TopoDS::Face(ex.Current()));
  std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> pairs;
  for (auto &F : faces)
    for (int i = 1; i <= M.Extent(); ++i) {
      double a, b; bool stored = false;
      TopoDS_Edge E = TopoDS::Edge(M(i));
      if (!BRep_Tool::CurveOnSurface(E, F, a, b, &stored).IsNull() && stored) pairs.push_back({E, F});
    }
  std::vector<std::pair<TopoDS_Wire, TopoDS_Face>> wires;
  for (auto &F : faces)
    for (TopExp_Explorer ex(F, TopAbs_WIRE); ex.More(); ex.Next()) wires.push_back({TopoDS::Wire(ex.Current()), F});
  std::fprintf(stderr, "%zu edges with curves, %zu faces, %zu pcurve pairs, %zu wires\n", e3.size(), faces.size(), pairs.size(), wires.size());

  const int R = 20;
  report("curve_init", (long)R * e3.size(), [&] {
    double s = 0;
    for (int k = 0; k < R; ++k)
      for (auto &E : e3) { BRepAdaptor_Curve c(E); s += c.LastParameter(); }
    return s;
  });
  std::vector<BRepAdaptor_Curve> cs;
  for (auto &E : e3) cs.emplace_back(E);
  report("curve_d1", 64L * cs.size(), [&] {
    double s = 0;
    for (auto &c : cs) {
      double f = c.FirstParameter(), l = c.LastParameter();
      for (int i = 0; i < 64; ++i) { gp_Pnt p; gp_Vec v; c.D1(f + (l - f) * i / 63, p, v); s += p.X() + v.Y(); }
    }
    return s;
  });
  report("cos_init", (long)R * pairs.size(), [&] {
    double s = 0;
    for (int k = 0; k < R; ++k)
      for (auto &pr : pairs) { BRepAdaptor_Curve c(pr.first, pr.second); s += c.LastParameter(); }
    return s;
  });
  std::vector<BRepAdaptor_Curve> ps;
  for (auto &pr : pairs) ps.emplace_back(pr.first, pr.second);
  report("cos_d2", 64L * ps.size(), [&] {
    double s = 0;
    for (auto &c : ps) {
      double f = c.FirstParameter(), l = c.LastParameter();
      for (int i = 0; i < 64; ++i) { gp_Pnt p; gp_Vec v, w; c.D2(f + (l - f) * i / 63, p, v, w); s += p.X() + v.Y() + w.Z(); }
    }
    return s;
  });
  report("cos_nbint", (long)pairs.size(), [&] {
    double s = 0;
    for (auto &pr : pairs) { BRepAdaptor_Curve c(pr.first, pr.second); s += c.NbIntervals(GeomAbs_C2); }
    return s;
  });
  report("surf_init", (long)R * faces.size(), [&] {
    double s = 0;
    for (int k = 0; k < R; ++k)
      for (auto &F : faces) { BRepAdaptor_Surface a(F); s += a.LastUParameter(); }
    return s;
  });
  std::vector<BRepAdaptor_Surface> ss;
  for (auto &F : faces) ss.emplace_back(F);
  report("surf_d1", 64L * ss.size(), [&] {
    double s = 0;
    for (auto &a : ss) {
      double u1 = a.FirstUParameter(), u2 = a.LastUParameter(), v1 = a.FirstVParameter(), v2 = a.LastVParameter();
      for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
          gp_Pnt p; gp_Vec du, dv;
          a.D1(u1 + (u2 - u1) * i / 7, v1 + (v2 - v1) * j / 7, p, du, dv);
          s += p.X() + du.Y() + dv.Z();
        }
    }
    return s;
  });
  report("wexp", (long)R * wires.size(), [&] {
    double s = 0;
    for (int k = 0; k < R; ++k)
      for (auto &w : wires)
        for (BRepTools_WireExplorer ex(w.first, w.second); ex.More(); ex.Next()) s += 1;
    return s;
  });
  report("comp_d0", 64L * wires.size(), [&] {
    double s = 0;
    for (auto &w : wires) {
      BRepAdaptor_CompCurve c(w.first);
      double f = c.FirstParameter(), l = c.LastParameter();
      for (int i = 0; i < 64; ++i) s += c.Value(f + (l - f) * i / 63).Y();
    }
    return s;
  });
}
