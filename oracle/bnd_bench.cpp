// Benchmark for occt-bnd against OCCT 8.0.2 (pair: crates/occt-bnd/examples/bench.rs). Same inputs (splitmix64,
// seed 0xb0bd; the shapes are the first 16 "add" cases of goldens/bnd_brep.json, read back from their .brep text),
// same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden:
//   make -C oracle bin/bnd_bench && oracle/bin/bnd_bench
#include "oracle.hxx"
#include <BRepBndLib.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BndLib.hxx>
#include <BndLib_Add3dCurve.hxx>
#include <BndLib_AddSurface.hxx>
#include <Bnd_Box.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <TopoDS_Shape.hxx>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <vector>
#include <gp_Circ.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

static const int N = 1024;
static volatile double sink;

template <class F> static void bench(const char *name, int reps, const F &f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int r = 0; r < reps; ++r)
      for (int i = 0; i < N; ++i) s += f(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double(reps) * N);
    if (ns < best) best = ns;
    sum = s;
  }
  sink = sum;
  std::printf("%-26s %9.2f  %.17e\n", name, best, sum);
}
static double sum(const Bnd_Box &b) {
  double x, y, z, X, Y, Z;
  b.Get(x, y, z, X, Y, Z);
  return x + 2 * y + 3 * z + 5 * X + 7 * Y + 11 * Z;
}
static std::vector<std::string> shapes(int n) {
  std::ifstream f("goldens/bnd_brep.json");
  std::stringstream ss;
  ss << f.rdbuf();
  std::string s = ss.str();
  std::vector<std::string> out;
  const std::string key = "{\"op\":\"add\",\"brep\":\"";
  size_t p = 0;
  while ((int)out.size() < n && (p = s.find(key, p)) != std::string::npos) {
    p += key.size();
    std::string t;
    for (; s[p] != '"'; ++p) {
      if (s[p] == '\\') {
        ++p;
        t += s[p] == 'n' ? '\n' : s[p];
      } else t += s[p];
    }
    out.push_back(t);
  }
  return out;
}

int main() {
  oracle::Rng r(0xb0bd);
  std::vector<gp_Pnt> P(N);
  for (auto &p : P) { double x = r.uniform(-100, 100), y = r.uniform(-100, 100), z = r.uniform(-100, 100); p = gp_Pnt(x, y, z); }
  std::vector<double> a(N), b(N), c(N);
  for (int i = 0; i < N; ++i) { a[i] = r.uniform(-6, 6); b[i] = r.uniform(0.1, 6); c[i] = r.uniform(0.5, 20); }
  gp_Ax3 A3(gp_Pnt(1, 2, 3), gp_Dir(0, 0.6, 0.8), gp_Dir(1, 0, 0));
  gp_Ax2 A2 = A3.Ax2();

  bench("box_add_points", 50, [&](int i) {
    Bnd_Box B;
    for (int k = 0; k < 8; ++k) B.Add(P[(i + k) % N]);
    B.Enlarge(1e-3);
    return sum(B);
  });
  bench("bndlib_circ_arc", 200, [&](int i) {
    Bnd_Box B;
    BndLib::Add(gp_Circ(A2, c[i]), a[i], a[i] + b[i], 1e-7, B);
    return sum(B);
  });
  bench("bndlib_sphere_patch", 100, [&](int i) {
    Bnd_Box B;
    double v1 = a[i] / 4, v2 = std::min(v1 + b[i] / 4, 1.5);
    BndLib::Add(gp_Sphere(A3, c[i]), a[i], a[i] + b[i], v1, v2, 1e-7, B);
    return sum(B);
  });
  bench("bndlib_torus_patch", 100, [&](int i) {
    Bnd_Box B;
    BndLib::Add(gp_Torus(A3, c[i] + 2, 1.5), a[i], a[i] + b[i], -a[i], -a[i] + b[i], 1e-7, B);
    return sum(B);
  });
  std::vector<GeomAdaptor_Curve> curves;
  for (int k = 0; k < 16; ++k) {
    const int deg = 3, nk = 12;
    NCollection_Array1<double> K(1, nk);
    NCollection_Array1<int> M(1, nk);
    double kk = 0;
    for (int j = 1; j <= nk; ++j) { K(j) = kk; kk += r.uniform(0.5, 1.5); M(j) = (j == 1 || j == nk) ? deg + 1 : 1; }
    int np = nk + deg - 1;
    NCollection_Array1<gp_Pnt> Q(1, np);
    for (int j = 1; j <= np; ++j) { double x = r.uniform(-10, 10), y = r.uniform(-10, 10), z = r.uniform(-10, 10); Q(j) = gp_Pnt(x, y, z); }
    curves.emplace_back(occ::handle<Geom_Curve>(new Geom_BSplineCurve(Q, K, M, deg)));
  }
  bench("add3dcurve_bspline", 10, [&](int i) {
    Bnd_Box B;
    BndLib_Add3dCurve::Add(curves[i % 16], 1e-7, B);
    return sum(B);
  });
  occ::handle<Geom_Surface> cyl = new Geom_CylindricalSurface(A3, 3.);
  bench("addsurface_cyl_patch", 100, [&](int i) {
    Bnd_Box B;
    GeomAdaptor_Surface S(cyl, a[i], a[i] + b[i], -c[i], c[i]);
    BndLib_AddSurface::Add(S, 1e-7, B);
    return sum(B);
  });
  std::vector<TopoDS_Shape> sh;
  for (auto &t : shapes(16)) {
    TopoDS_Shape S;
    std::istringstream is(t);
    BRep_Builder BB;
    BRepTools::Read(S, is, BB);
    sh.push_back(S);
  }
  bench("brep_add", 5, [&](int i) {
    Bnd_Box B;
    BRepBndLib::Add(sh[i % sh.size()], B, false);
    return sum(B);
  });
  bench("brep_add_close", 5, [&](int i) {
    Bnd_Box B;
    BRepBndLib::AddClose(sh[i % sh.size()], B);
    return sum(B);
  });
}
