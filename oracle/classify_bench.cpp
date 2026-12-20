// Timing of occt-classify's workloads in OCCT 8.0.2, the C++ side of crates/occt-classify/examples/bench.rs (same
// workloads on the same shapes). Prints `name ns/op checksum`, best of 5 runs.
//
// Input: goldens/classify_bench.brep (written when missing): a compound of the classify_common.hxx primitive solids
// (box, wedge, cylinders, cones, spheres, tori, full and partial) from a fixed seed.
//   fclass2d_init   BRepTopAdaptor_FClass2d(F, 1e-7) on every face
//   fclass2d        Perform on a 8x8 grid of each face's UV box (extended by 10%)
//   face_classify   BRepClass_FaceClassifier(F, P2d, 1e-7) on a 4x4 grid of each face
//   solid_init      BRepClass3d_SolidClassifier(S) on every solid (explorer, intersectors, edge/vertex tree)
//   solid_classify  one classifier per solid, Perform(P, 1e-7) on a 4x4x4 grid of its box (extended by 10%)
// The checksums sum the states (TopAbs_State codes) weighted by the point index.
//
//   make -C oracle bin/classify_bench && oracle/bin/classify_bench
#include "classify_common.hxx"
#include <BRepBndLib.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <Bnd_Box.hxx>
#include <TopoDS_Compound.hxx>
#include <chrono>
#include <functional>

using namespace cls;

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

int main() {
  const std::string path = "goldens/classify_bench.brep";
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
    Rng r(0xC1A5BE7C);
    BRep_Builder B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    for (const Named &n : solids(r, 3))
      if (n.name.rfind("prism", 0) != 0 && n.name.rfind("revol", 0) != 0) B.Add(C, n.shape);
    text = write_brep(C);
    std::ofstream(path) << text;
  }
  TopoDS_Shape S = read_brep(text);
  std::vector<TopoDS_Shape> sols;
  for (TopExp_Explorer ex(S, TopAbs_SOLID); ex.More(); ex.Next()) sols.push_back(ex.Current());
  TopTools_IndexedMapOfShape fm;
  TopExp::MapShapes(S, TopAbs_FACE, fm);
  std::vector<TopoDS_Face> faces;
  std::vector<std::array<double, 4>> uvb;
  for (int i = 1; i <= fm.Extent(); ++i) {
    TopoDS_Face f = TopoDS::Face(fm(i));
    double u1, u2, v1, v2;
    BRepTools::UVBounds(f, u1, u2, v1, v2);
    double du = 0.1 * (u2 - u1), dv = 0.1 * (v2 - v1);
    faces.push_back(f);
    uvb.push_back({u1 - du, u2 + du, v1 - dv, v2 + dv});
  }
  std::vector<std::array<double, 6>> boxes;
  for (auto &s : sols) {
    Bnd_Box b;
    BRepBndLib::Add(s, b);
    double x0, y0, z0, x1, y1, z1;
    b.Get(x0, y0, z0, x1, y1, z1);
    double dx = 0.1 * (x1 - x0), dy = 0.1 * (y1 - y0), dz = 0.1 * (z1 - z0);
    boxes.push_back({x0 - dx, x1 + dx, y0 - dy, y1 + dy, z0 - dz, z1 + dz});
  }
  fprintf(stderr, "%zu solids, %zu faces\n", sols.size(), faces.size());
  auto grid = [](double a, double b, int i, int n) { return a + (b - a) * (i + 0.5) / n; };

  report("fclass2d_init", (long)faces.size(), [&] {
    double s = 0;
    for (auto &f : faces) {
      BRepTopAdaptor_FClass2d c(f, 1e-7);
      s += c.PerformInfinitePoint();
    }
    return s;
  });
  std::vector<std::unique_ptr<BRepTopAdaptor_FClass2d>> fcs;
  for (auto &f : faces) fcs.emplace_back(new BRepTopAdaptor_FClass2d(f, 1e-7));
  report("fclass2d", 64L * (long)faces.size(), [&] {
    double s = 0;
    for (size_t k = 0; k < faces.size(); ++k) {
      auto &b = uvb[k];
      for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
          s += (i * 8 + j + 1) * (double)fcs[k]->Perform(gp_Pnt2d(grid(b[0], b[1], i, 8), grid(b[2], b[3], j, 8)));
    }
    return s;
  });
  report("face_classify", 16L * (long)faces.size(), [&] {
    double s = 0;
    for (size_t k = 0; k < faces.size(); ++k) {
      auto &b = uvb[k];
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
          BRepClass_FaceClassifier fc(faces[k], gp_Pnt2d(grid(b[0], b[1], i, 4), grid(b[2], b[3], j, 4)), 1e-7);
          s += (i * 4 + j + 1) * (double)fc.State();
        }
    }
    return s;
  });
  report("solid_init", (long)sols.size(), [&] {
    double s = 0;
    for (auto &so : sols) {
      BRepClass3d_SolidClassifier sc(so);
      s += 1;
    }
    return s;
  });
  report("solid_classify", 64L * (long)sols.size(), [&] {
    double s = 0;
    for (size_t k = 0; k < sols.size(); ++k) {
      BRepClass3d_SolidClassifier sc(sols[k]);
      auto &b = boxes[k];
      int n = 0;
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
          for (int l = 0; l < 4; ++l) {
            sc.Perform(gp_Pnt(grid(b[0], b[1], i, 4), grid(b[2], b[3], j, 4), grid(b[4], b[5], l, 4)), 1e-7);
            s += (++n) * (double)sc.State();
          }
    }
    return s;
  });
  return 0;
}
