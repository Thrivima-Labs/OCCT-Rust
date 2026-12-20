// Benchmark for OCCT 8.0.2 IntTools operations. Same splitmix64 seed & inputs as
// crates/occt-inttools/examples/bench.rs; prints `name ns/op checksum` (best of 5).
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <IntTools_Context.hxx>
#include <IntTools_EdgeEdge.hxx>
#include <IntTools_EdgeFace.hxx>
#include <IntTools_FaceFace.hxx>
#include <IntTools_Tools.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <chrono>
#include <cstdio>
#include <vector>

template <typename F>
static void bench(const char *name, int iters, F &&fn) {
  double best_ns = 1e30;
  double sum = 0.0;
  for (int r = 0; r < 5; ++r) {
    sum = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iters; ++i) sum += fn(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / iters;
    if (ns < best_ns) best_ns = ns;
  }
  std::printf("%-24s %10.1f %20.12e\n", name, best_ns, sum);
}

int main() {
  oracle::Rng rng(0xB001EA471100001ull);
  const int N = 200;
  std::vector<double> xs(N), ys(N), zs(N);
  for (int i = 0; i < N; ++i) {
    xs[i] = rng.uniform(-1.0, 1.0);
    ys[i] = rng.uniform(-1.0, 1.0);
    zs[i] = rng.uniform(-1.0, 1.0);
  }

  // 1. IntTools_Tools::SegPln
  {
    gp_Pln pln(gp_Pnt(0, 0, 1), gp_Dir(0, 0, 1));
    bench("Tools::SegPln", 100000, [&](int i) {
      int k = i % N;
      gp_Lin lin(gp_Pnt(xs[k], ys[k], 0.0), gp_Dir(0.1 * xs[k], 0.1 * ys[k], 1.0));
      gp_Pnt pr;
      double tp = 0, tol = 0, tmin = 0, tmax = 0;
      IntTools_Tools::SegPln(lin, 0.0, 5.0, 1e-4, pln, 1e-4, pr, tp, tol, tmin, tmax);
      return tp + pr.X();
    });
  }

  // 2. IntTools_EdgeEdge line/line
  {
    std::vector<TopoDS_Edge> e1s(N), e2s(N);
    for (int i = 0; i < N; ++i) {
      e1s[i] = BRepBuilderAPI_MakeEdge(gp_Pnt(-3, ys[i], 0), gp_Pnt(3, ys[i], 0)).Edge();
      e2s[i] = BRepBuilderAPI_MakeEdge(gp_Pnt(xs[i], -3, 0), gp_Pnt(xs[i], 3, 0)).Edge();
    }
    bench("EdgeEdge::LineLine", 5000, [&](int i) {
      int k = i % N;
      IntTools_EdgeEdge ee(e1s[k], e2s[k]);
      ee.Perform();
      return ee.CommonParts().Length() > 0 ? ee.CommonParts().Value(1).VertexParameter1() : 0.0;
    });
  }

  // 3. IntTools_EdgeFace line/plane
  {
    occ::handle<IntTools_Context> ctx = new IntTools_Context();
    TopoDS_Face fpln = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
    std::vector<TopoDS_Edge> es(N);
    std::vector<double> t0s(N), t1s(N);
    for (int i = 0; i < N; ++i) {
      es[i] = BRepBuilderAPI_MakeEdge(gp_Pnt(xs[i], ys[i], -2.0), gp_Pnt(xs[i], ys[i], 2.0)).Edge();
      t0s[i] = 0.0; t1s[i] = 4.0;
    }
    bench("EdgeFace::LinePlane", 2000, [&](int i) {
      int k = i % N;
      IntTools_EdgeFace ef;
      ef.SetEdge(es[k]);
      ef.SetFace(fpln);
      ef.SetRange(t0s[k], t1s[k]);
      ef.SetContext(ctx);
      ef.Perform();
      return ef.CommonParts().Length() > 0 ? ef.CommonParts().Value(1).VertexParameter1() : 0.0;
    });
  }

  // 4. IntTools_FaceFace plane/plane
  {
    occ::handle<IntTools_Context> ctx = new IntTools_Context();
    TopoDS_Face f1 = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -5, 5, -5, 5).Face();
    std::vector<TopoDS_Face> f2s(N);
    for (int i = 0; i < N; ++i) {
      f2s[i] = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, ys[i], 0), gp_Dir(0.1 * xs[i], 1.0, 0.2 * zs[i])), -5, 5, -5, 5).Face();
    }
    bench("FaceFace::PlanePlane", 1000, [&](int i) {
      int k = i % N;
      IntTools_FaceFace ff;
      ff.SetContext(ctx);
      ff.SetParameters(true, true, true, 1e-7);
      ff.Perform(f1, f2s[k]);
      if (ff.IsDone() && ff.Lines().Length() > 0) {
        auto c = ff.Lines().Value(1).Curve();
        return c->LastParameter() - c->FirstParameter();
      }
      return 0.0;
    });
  }

  // 5. IntTools_FaceFace plane/cylinder
  {
    occ::handle<IntTools_Context> ctx = new IntTools_Context();
    TopoDS_Face cyl = BRepBuilderAPI_MakeFace(new Geom_CylindricalSurface(gp_Ax3(), 2.0), 0, 2 * M_PI, -5, 5, 1e-7).Face();
    std::vector<TopoDS_Face> ps(N);
    for (int i = 0; i < N; ++i) {
      ps[i] = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, zs[i]), gp_Dir(0.0, 0.1 * ys[i], 1.0)), -5, 5, -5, 5).Face();
    }
    bench("FaceFace::PlaneCyl", 400, [&](int i) {
      int k = i % N;
      IntTools_FaceFace ff;
      ff.SetContext(ctx);
      ff.SetParameters(true, true, true, 1e-7);
      ff.Perform(ps[k], cyl);
      if (ff.IsDone() && ff.Lines().Length() > 0) {
        auto c = ff.Lines().Value(1).Curve();
        return c->LastParameter() - c->FirstParameter();
      }
      return 0.0;
    });
  }

  return 0;
}
