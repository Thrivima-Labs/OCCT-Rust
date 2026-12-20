// Benchmark of the surface/surface intersection against OCCT 8.0.2 (pair: crates/occt-intss/examples/bench.rs).
// Same inputs (splitmix64, seed 0x1b7e), same loops, single thread; prints "<op> <ns/op> <checksum>" with the best
// of 5 runs. Not a golden:
//   make -C oracle bin/intss_bench && oracle/bin/intss_bench
// The checksum of an intersection is the sum of every line point and vertex coordinate (x + y + z) plus the number
// of lines; the Rust side computes the same and must print the same digits.
#include "oracle.hxx"
#include <Adaptor3d_TopolTool.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <IntPatch_ALine.hxx>
#include <IntPatch_GLine.hxx>
#include <IntPatch_ImpImpIntersection.hxx>
#include <IntPatch_ImpPrmIntersection.hxx>
#include <IntPatch_Intersection.hxx>
#include <IntPatch_PrmPrmIntersection.hxx>
#include <IntPatch_RLine.hxx>
#include <IntPatch_WLine.hxx>
#include <IntPolyh_Intersection.hxx>
#include <IntWalk_PWalking.hxx>
#include <NCollection_Array2.hxx>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <unistd.h>
#include <vector>

static const int N = 16;
static volatile double sink;
static FILE *jout;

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
  std::fprintf(jout, "%-26s %11.0f  %.17e\n", name, best, sum);
}

using HS = occ::handle<GeomAdaptor_Surface>;
using HT = occ::handle<Adaptor3d_TopolTool>;

static double xyz(const gp_Pnt &p) { return p.X() + p.Y() + p.Z(); }
template <class L> static double verts(const L &l) {
  double s = 0;
  for (int k = 1; k <= l.NbVertex(); ++k) s += xyz(l.Vertex(k).Value());
  return s;
}
static double lineSum(const occ::handle<IntPatch_Line> &L) {
  double s = 0;
  if (auto w = occ::down_cast<IntPatch_WLine>(L)) {
    for (int k = 1; k <= w->NbPnts(); ++k) s += xyz(w->Point(k).Value());
    s += verts(*w);
  } else if (auto g = occ::down_cast<IntPatch_GLine>(L)) s += verts(*g);
  else if (auto a = occ::down_cast<IntPatch_ALine>(L)) s += verts(*a);
  else if (auto r = occ::down_cast<IntPatch_RLine>(L)) s += verts(*r);
  return s;
}
template <class I> static double sumOf(const I &it) {
  if (!it.IsDone()) return -1;
  double s = it.NbLines();
  for (int k = 1; k <= it.NbLines(); ++k) s += lineSum(it.Line(k));
  return s;
}

struct Pair {
  occ::handle<Geom_Surface> g1, g2;
  double b1[4], b2[4];
  HS a1, a2;
};
static HS adapt(const occ::handle<Geom_Surface> &g, const double *b) { return b[1] > b[0] ? new GeomAdaptor_Surface(g, b[0], b[1], b[2], b[3]) : new GeomAdaptor_Surface(g); }
static void fin(Pair &p) { p.a1 = adapt(p.g1, p.b1); p.a2 = adapt(p.g2, p.b2); }

static gp_Dir rdir(oracle::Rng &r) {
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
    if (x * x + y * y + z * z > 0.04) return gp_Dir(x, y, z);
  }
}
static occ::handle<Geom_BezierSurface> bez(oracle::Rng &r, double z0) {
  NCollection_Array2<gp_Pnt> p(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 4; ++j) p(i, j) = gp_Pnt(i - 2.5, j - 2.5, z0 + r.uniform(-1, 1));
  return new Geom_BezierSurface(p);
}

int main() {
  jout = fdopen(dup(1), "w");
  if (!freopen("/dev/null", "w", stdout)) return 1;
  oracle::Rng r(0x1b7e);
  const double NB[4] = {0, 0, 0, 0};
  // 0: sphere / plane, 1: cylinder / cylinder (crossing axes, WLines), 2: cone / sphere (coaxial)
  std::vector<Pair> sp(N), cc(N), cs(N);
  for (int i = 0; i < N; ++i) {
    Pair &a = sp[i];
    // every draw in its own statement: C++ leaves the order of argument evaluation open
    double cx = r.uniform(-1, 1), cy = r.uniform(-1, 1), cz = r.uniform(-1, 1), rad = r.uniform(1, 3);
    a.g1 = new Geom_SphericalSurface(gp_Ax3(gp_Pnt(cx, cy, cz), gp::DZ()), rad);
    double px = r.uniform(-0.5, 0.5), py = r.uniform(-0.5, 0.5), pz = r.uniform(-0.5, 0.5);
    gp_Dir pn = rdir(r);
    a.g2 = new Geom_Plane(gp_Ax3(gp_Pnt(px, py, pz), pn));
    memcpy(a.b1, NB, sizeof NB);
    double b2[4] = {-10, 10, -10, 10}; memcpy(a.b2, b2, sizeof b2);
    fin(a);
    Pair &c = cc[i];
    double r1 = r.uniform(1, 2), r2 = r.uniform(0.5, 1.5), off = r.uniform(-0.3, 0.3);
    c.g1 = new Geom_CylindricalSurface(gp_Ax3(gp::Origin(), gp::DZ()), r1);
    c.g2 = new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, off, 0), gp::DX(), gp::DY()), r2);
    double cb[4] = {0, 2 * M_PI, -5, 5}; memcpy(c.b1, cb, sizeof cb); memcpy(c.b2, cb, sizeof cb);
    fin(c);
    Pair &k = cs[i];
    double ang = r.uniform(0.2, 1.0);
    double kr = r.uniform(0.5, 2);
    k.g1 = new Geom_ConicalSurface(gp_Ax3(gp::Origin(), gp::DZ()), ang, kr);
    double kz = r.uniform(-1, 1), ks = r.uniform(1, 3);
    k.g2 = new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, kz), gp::DZ()), ks);
    double kb[4] = {0, 2 * M_PI, -4, 4}; memcpy(k.b1, kb, sizeof kb);
    memcpy(k.b2, NB, sizeof NB);
    fin(k);
  }
  // 3: walks on sphere / plane z = h from an exact start point; 4, 5: Bezier / Bezier (IntPolyh, PrmPrm);
  // 6: plane / Bezier (ImpPrm)
  std::vector<Pair> wk(N), bb(N), pb(N);
  std::vector<double> wst(4 * N);
  for (int i = 0; i < N; ++i) {
    Pair &w = wk[i];
    double h = r.uniform(-0.8, 0.8), u0 = r.uniform(0.2, 6);
    w.g1 = new Geom_SphericalSurface(gp_Ax3(gp::Origin(), gp::DZ()), 1.0);
    w.g2 = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, h), gp::DZ()));
    double wb1[4] = {0, 2 * M_PI, -M_PI / 2, M_PI / 2}, wb2[4] = {-2, 2, -2, 2};
    memcpy(w.b1, wb1, sizeof wb1); memcpy(w.b2, wb2, sizeof wb2);
    fin(w);
    double v0 = asin(h), rr = cos(v0);
    wst[4 * i] = u0; wst[4 * i + 1] = v0; wst[4 * i + 2] = rr * cos(u0); wst[4 * i + 3] = rr * sin(u0);
    Pair &b = bb[i];
    b.g1 = bez(r, 0);
    b.g2 = bez(r, 0.2);
    double bbx[4] = {0, 1, 0, 1}; memcpy(b.b1, bbx, sizeof bbx); memcpy(b.b2, bbx, sizeof bbx);
    fin(b);
    Pair &q = pb[i];
    double qz = r.uniform(-0.5, 0.5);
    gp_Dir qn = rdir(r);
    q.g1 = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, qz), qn));
    q.g2 = bez(r, 0);
    double qb[4] = {-5, 5, -5, 5}; memcpy(q.b1, qb, sizeof qb); memcpy(q.b2, bbx, sizeof bbx);
    fin(q);
  }
  auto impimp = [](const Pair &p) {
    HT d1 = new Adaptor3d_TopolTool(p.a1), d2 = new Adaptor3d_TopolTool(p.a2);
    IntPatch_ImpImpIntersection I(p.a1, d1, p.a2, d2, 1e-7, 1e-7, false);
    return sumOf(I);
  };
  bench("impimp sphere/plane", 200, [&](int i) { return impimp(sp[i]); });
  bench("impimp cyl/cyl (wline)", 5, [&](int i) { return impimp(cc[i]); });
  bench("impimp cone/sphere", 200, [&](int i) { return impimp(cs[i]); });
  bench("pwalking sphere/plane", 20, [&](int i) {
    IntWalk_PWalking w(wk[i].a1, wk[i].a2, 1e-7, 1e-7, 0.01, 0.01);
    NCollection_Array1<double> par(1, 4);
    for (int k = 0; k < 4; ++k) par(k + 1) = wst[4 * i + k];
    w.Perform(par);
    if (!w.IsDone()) return -1.0;
    double s = w.NbPoints();
    for (int k = 1; k <= w.NbPoints(); ++k) s += xyz(w.Value(k).Value());
    return s;
  });
  bench("intpolyh bezier/bezier", 5, [&](int i) {
    IntPolyh_Intersection I(bb[i].a1, 10, 10, bb[i].a2, 10, 10);
    if (!I.IsDone()) return -1.0;
    double s = I.NbSectionLines();
    for (int l = 1; l <= I.NbSectionLines(); ++l)
      for (int p = 1; p <= I.NbPointsInLine(l); ++p) {
        double x, y, z, u1, v1, u2, v2, inc;
        I.GetLinePoint(l, p, x, y, z, u1, v1, u2, v2, inc);
        s += x + y + z;
      }
    return s;
  });
  bench("prmprm bezier/bezier", 2, [&](int i) {
    HT d1 = new Adaptor3d_TopolTool(bb[i].a1), d2 = new Adaptor3d_TopolTool(bb[i].a2);
    IntPatch_PrmPrmIntersection I;
    I.Perform(bb[i].a1, d1, bb[i].a2, d2, 1e-7, 1e-7, 0.01, 0.01);
    return sumOf(I);
  });
  bench("impprm plane/bezier", 5, [&](int i) {
    HT d1 = new Adaptor3d_TopolTool(pb[i].a1), d2 = new Adaptor3d_TopolTool(pb[i].a2);
    IntPatch_ImpPrmIntersection I(pb[i].a1, d1, pb[i].a2, d2, 1e-7, 1e-7, 0.01, 0.01);
    return sumOf(I);
  });
  auto full = [](const Pair &p) {
    HT d1 = new Adaptor3d_TopolTool(p.a1), d2 = new Adaptor3d_TopolTool(p.a2);
    IntPatch_Intersection I;
    I.Perform(p.a1, d1, p.a2, d2, 1e-7, 1e-7);
    if (!I.IsDone()) return -1.0;
    double s = I.NbLines();
    for (int k = 1; k <= I.NbLines(); ++k) s += lineSum(I.Line(k));
    return s;
  };
  bench("inter sphere/plane", 50, [&](int i) { return full(sp[i]); });
  bench("inter cyl/cyl", 5, [&](int i) { return full(cc[i]); });
  bench("inter cone/sphere", 20, [&](int i) { return full(cs[i]); });
  bench("inter plane/bezier", 5, [&](int i) { return full(pb[i]); });
  bench("inter bezier/bezier", 2, [&](int i) { return full(bb[i]); });
  std::fflush(jout);
}
