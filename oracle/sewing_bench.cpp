// Timing of occt-sewing's workloads in OCCT 8.0.2, the C++ side of crates/occt-sewing/examples/bench.rs.
// Same inputs, single thread, best of 5 runs; prints `name ns/op checksum`.
//
// Workloads:
//   sew_box        BRepBuilderAPI_Sewing on exploded box faces (with small gaps)
//   sew_cyl        BRepBuilderAPI_Sewing on exploded cylinder faces (full + partial)
//   sew_sphere     BRepBuilderAPI_Sewing on exploded sphere faces (poles / degenerated edges)
//   sew_torus      BRepBuilderAPI_Sewing on exploded torus faces
//   sew_box_nm     BRepBuilderAPI_Sewing (non-manifold) on exploded box faces
//   quilt_box      BRepTools_Quilt gluing original box faces into a closed shell
//   cell_filter    NCollection_CellFilter<BRepBuilderAPI_VertexInspector> (500 pts + 500 box queries, pure splitmix64)
//
// Input compound for the shape workloads is written to goldens/sewing_bench.brep when run (or read if present).
//   make -C oracle bin/sewing_bench && oracle/bin/sewing_bench
#include "sewing_common.hxx"
#include <BRepBuilderAPI_VertexInspector.hxx>
#include <BRepTools_Quilt.hxx>
#include <NCollection_CellFilter.hxx>
#include <chrono>
#include <fstream>
#include <functional>

using namespace sw;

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
  printf("%-14s %11.1f ns/op  checksum %.17g\n", name, t / n, cs);
}

static TopoDS_Shape makeExploded(Rng &r, int kind, double tol) {
  double s = r.uniform(2, 15);
  gp_Ax2 ax = axes(r);
  TopoDS_Shape S;
  switch (kind) {
    case 0: S = BRepPrimAPI_MakeBox(ax, s, s * r.uniform(0.4, 1.8), s * r.uniform(0.4, 1.8)).Shape(); break;
    case 1:
      S = (r.next() % 2)
              ? BRepPrimAPI_MakeCylinder(ax, s * r.uniform(0.3, 1.0), s).Shape()
              : BRepPrimAPI_MakeCylinder(ax, s * r.uniform(0.3, 1.0), s, r.uniform(1.0, 5.0)).Shape();
      break;
    case 2: S = BRepPrimAPI_MakeSphere(ax, s).Shape(); break;
    default: S = BRepPrimAPI_MakeTorus(ax, s, s * r.uniform(0.15, 0.5), r.next() % 2 ? 2 * M_PI : r.uniform(1.0, 5.0)).Shape(); break;
  }
  auto faces = explode(S);
  for (auto &f : faces) {
    double k = (r.next() % 3 == 0) ? 0.0 : r.uniform(0.1, 0.8);
    if (k > 0) f = shift(f, gp_Vec(bdir(r)) * (k * tol), false);
  }
  shuffle(r, faces);
  BRep_Builder B;
  TopoDS_Compound c;
  B.MakeCompound(c);
  for (auto &f : faces) B.Add(c, f);
  return c;
}

static TopoDS_Shape makeSharedBox(Rng &r) {
  double s = r.uniform(2, 15);
  TopoDS_Shape S = BRepPrimAPI_MakeBox(axes(r), s, s * r.uniform(0.4, 1.8), s * r.uniform(0.4, 1.8)).Shape();
  std::vector<TopoDS_Shape> faces;
  for (TopExp_Explorer ex(S, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(ex.Current());
  shuffle(r, faces);
  BRep_Builder B;
  TopoDS_Compound c;
  B.MakeCompound(c);
  for (auto &f : faces) B.Add(c, f);
  return c;
}

static double sewChecksum(const BRepBuilderAPI_Sewing &sew, const TopoDS_Shape &res) {
  double cs = sew.NbFreeEdges() * 1.0 + sew.NbMultipleEdges() * 100.0 + sew.NbContigousEdges() * 1000.0 +
              sew.NbDegeneratedShapes() * 10.0 + sew.NbDeletedFaces() * 0.1;
  TopTools_IndexedMapOfShape m;
  if (!res.IsNull()) {
    TopExp::MapShapes(res, TopAbs_FACE, m);
    cs += m.Extent() * 0.01;
    m.Clear();
    TopExp::MapShapes(res, TopAbs_EDGE, m);
    cs += m.Extent() * 0.001;
    m.Clear();
    TopExp::MapShapes(res, TopAbs_VERTEX, m);
    for (int i = 1; i <= m.Extent(); ++i) cs += BRep_Tool::Tolerance(TopoDS::Vertex(m(i)));
  }
  return cs;
}

static std::vector<TopoDS_Shape> childrenOf(const TopoDS_Shape &c) {
  std::vector<TopoDS_Shape> v;
  for (TopoDS_Iterator it(c); it.More(); it.Next()) v.push_back(it.Value());
  return v;
}

static std::vector<TopoDS_Shape> loadOrCreate() {
  const char *path = "goldens/sewing_bench.brep";
  std::ifstream ifs(path);
  TopoDS_Shape root;
  if (ifs.good()) {
    BRep_Builder B;
    BRepTools::Read(root, ifs, B);
    return childrenOf(root);
  }
  Rng r(0x5e31b0);
  BRep_Builder B;
  TopoDS_Compound all;
  B.MakeCompound(all);
  const int N = 16;
  const double tol = 1e-4;
  // 5 groups of N shapes: box, cyl, sphere, torus, shared-box
  for (int i = 0; i < N; ++i) B.Add(all, makeExploded(r, 0, tol));
  for (int i = 0; i < N; ++i) B.Add(all, makeExploded(r, 1, tol));
  for (int i = 0; i < N; ++i) B.Add(all, makeExploded(r, 2, tol));
  for (int i = 0; i < N; ++i) B.Add(all, makeExploded(r, 3, tol));
  for (int i = 0; i < N; ++i) B.Add(all, makeSharedBox(r));
  std::string txt = text(all);
  std::ofstream ofs(path);
  ofs << txt;
  // Read back so OCCT starts from the exact same bits as Rust.
  return childrenOf(readText(txt));
}

int main() {
  auto all = loadOrCreate();
  const int N = 16;
  const double tol = 1e-4;
  std::vector<std::string> texts;
  texts.reserve(all.size());
  for (auto &s : all) texts.push_back(text(s));

  auto runSew = [&](int group, bool nonmanifold, int reps) {
    double cs = 0;
    for (int rep = 0; rep < reps; ++rep) {
      for (int i = 0; i < N; ++i) {
        // Re-read each time so in-place tolerance changes from previous reps don't leak.
        TopoDS_Shape c = readText(texts[group * N + i]);
        BRepBuilderAPI_Sewing sew(tol, true, true, true, nonmanifold);
        for (TopoDS_Iterator it(c); it.More(); it.Next()) sew.Add(it.Value());
        sew.Perform();
        cs += sewChecksum(sew, sew.SewedShape());
      }
    }
    return cs;
  };

  auto runSewCached = [&](int group, bool nonmanifold, int reps) {
    // Clone inputs once per rep without BRepTools::Read overhead: run from pre-read texts only once.
    // Wait: to keep checksums identical to Rust and avoid mutation across reps, pre-build N*reps copies.
    std::vector<TopoDS_Shape> copies;
    copies.reserve((size_t)N * reps);
    for (int rep = 0; rep < reps; ++rep) {
      for (int i = 0; i < N; ++i) copies.push_back(readText(texts[group * N + i]));
    }
    double cs = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (size_t k = 0; k < copies.size(); ++k) {
      BRepBuilderAPI_Sewing sew(tol, true, true, true, nonmanifold);
      for (TopoDS_Iterator it(copies[k]); it.More(); it.Next()) sew.Add(it.Value());
      sew.Perform();
      cs += sewChecksum(sew, sew.SewedShape());
    }
    double dt = (double)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
    return std::pair<double, double>(dt, cs);
  };

  auto benchSew = [&](const char *name, int group, bool nonmanifold, int reps) {
    double best_t = 1e300, cs = 0;
    for (int k = 0; k < 5; ++k) {
      auto [t, c] = runSewCached(group, nonmanifold, reps);
      best_t = std::min(best_t, t);
      cs = c;
    }
    printf("%-14s %11.1f ns/op  checksum %.17g\n", name, best_t / (N * reps), cs);
  };

  (void)runSew;
  benchSew("sew_box", 0, false, 8);
  benchSew("sew_cyl", 1, false, 8);
  benchSew("sew_sphere", 2, false, 8);
  benchSew("sew_torus", 3, false, 8);
  benchSew("sew_box_nm", 0, true, 8);

  // quilt_box (shared faces from group 4; Quilt does not mutate input tolerances)
  {
    const int reps = 64;
    report("quilt_box", (long)N * reps, [&] {
      double cs = 0;
      for (int rep = 0; rep < reps; ++rep) {
        for (int i = 0; i < N; ++i) {
          BRepTools_Quilt q;
          for (TopoDS_Iterator it(all[4 * N + i]); it.More(); it.Next()) q.Add(it.Value());
          TopoDS_Shape res = q.Shells();
          TopTools_IndexedMapOfShape m;
          TopExp::MapShapes(res, TopAbs_SHELL, m);
          cs += m.Extent();
          m.Clear();
          TopExp::MapShapes(res, TopAbs_FACE, m);
          cs += m.Extent() * 0.01;
        }
      }
      return cs;
    });
  }

  // cell_filter: pure splitmix64 points (500 points + 500 box queries per batch)
  {
    Rng r(0x5e31cf);
    const int npts = 500, nq = 500, reps = 20;
    const double ctol = 0.05;
    std::vector<gp_XYZ> pts(npts), qs(nq);
    for (int i = 0; i < npts; ++i) pts[i] = gp_XYZ(r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0));
    for (int i = 0; i < nq; ++i) qs[i] = gp_XYZ(r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0));
    report("cell_filter", (long)reps * nq, [&] {
      double cs = 0;
      for (int rep = 0; rep < reps; ++rep) {
        BRepBuilderAPI_VertexInspector ins(ctol);
        NCollection_CellFilter<BRepBuilderAPI_VertexInspector> cf(ctol);
        for (int i = 0; i < npts; ++i) {
          ins.Add(pts[i]);
          cf.Add(i + 1, pts[i]);
        }
        for (int i = 0; i < nq; ++i) {
          gp_XYZ pmin = ins.Shift(qs[i], -ctol);
          gp_XYZ pmax = ins.Shift(qs[i], ctol);
          ins.ClearResList();
          ins.SetCurrent(qs[i]);
          cf.Inspect(pmin, pmax, ins);
          for (NCollection_List<int>::Iterator it(ins.ResInd()); it.More(); it.Next()) cs += it.Value();
        }
      }
      return cs;
    });
  }
  return 0;
}
