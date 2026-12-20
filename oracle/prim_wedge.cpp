// Golden data for occt-prim: BRepPrimAPI_MakeBox (all constructors) and BRepPrimAPI_MakeWedge (both forms), random
// sizes and placements plus edge cases (negative sizes, tiny and huge sizes, degenerate boxes that throw, wedges
// whose top face is an edge or a point). Each case records the inputs, then the structural fingerprint
// (prim_fp.hxx) of the solid, or "err": 1 when OCCT throws. Some cases also carry the .brep text and the
// fingerprint of OCCT reading it back, to cross-check the occt-topo reader.
#include "prim_fp.hxx"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <gp_Ax2.hxx>
#include <array>
#include <cmath>
#include <functional>

using oracle::num;
using prim::W;

struct Case {
  W in;
  std::string kind;
};

static void ax2_in(W &w, double v[9]) {
  for (int i = 0; i < 9; ++i) w.n(v[i]);
}
static gp_Ax2 ax2_of(double v[9]) {
  return gp_Ax2(gp_Pnt(v[0], v[1], v[2]), gp_Dir(v[3], v[4], v[5]), gp_Dir(v[6], v[7], v[8]));
}
static void rand_ax2(oracle::Rng &r, double v[9], double scale) {
  for (int i = 0; i < 3; ++i) v[i] = r.uniform(-scale, scale);
  for (;;) {
    for (int i = 3; i < 9; ++i) v[i] = r.uniform(-1, 1);
    gp_Vec n(v[3], v[4], v[5]), x(v[6], v[7], v[8]);
    if (n.Magnitude() > 0.1 && x.Magnitude() > 0.1 && n.CrossMagnitude(x) > 0.1 * n.Magnitude() * x.Magnitude()) break;
  }
}

static oracle::Out out;
static int counter = 0;

static void emit(const std::string &kind, const W &in, const std::function<TopoDS_Shape()> &make) {
  std::string j = "{\"kind\":\"" + kind + "\",\"in\":" + in.arr();
  try {
    TopoDS_Shape s = make();
    j += ",\"fp\":" + prim::fp(s);
    if (counter % 7 == 0) {
      std::string text = prim::brep_text(s);
      TopoDS_Shape r = prim::brep_read(text);
      j += ",\"brep\":" + prim::jstr(text) + ",\"fpr\":" + prim::fp(r);
    }
  } catch (Standard_Failure &e) {
    j += ",\"err\":1";
  }
  ++counter;
  out.case_(j + "}");
}

int main() {
  out.begin("prim_wedge");
  oracle::Rng r(0x9e1d6e);
  // Sizes: random magnitudes over several decades, both signs.
  auto size = [&](double lo, double hi) {
    double m = std::pow(10.0, r.uniform(std::log10(lo), std::log10(hi)));
    return r.uniform(0, 1) < 0.3 ? -m : m;
  };
  std::vector<std::array<double, 3>> special = {
      {1, 1, 1}, {1e-3, 1e-3, 1e-3}, {2e-7, 5, 5}, {1e-7, 5, 5}, {0, 1, 1}, {1e6, 1e6, 1e6},
      {-3, 4, -5}, {1e-7 * 1.0000001, 1, 1}, {1e-300, 1, 1}, {1e300, 1, 1}};
  // MakeBox(dx, dy, dz)
  for (auto &s : special) {
    W in; in.n(s[0]); in.n(s[1]); in.n(s[2]);
    emit("box", in, [&] { BRepPrimAPI_MakeBox m(s[0], s[1], s[2]); return TopoDS_Shape(m.Solid()); });
  }
  for (int k = 0; k < 40; ++k) {
    double dx = size(1e-3, 1e3), dy = size(1e-3, 1e3), dz = size(1e-3, 1e3);
    W in; in.n(dx); in.n(dy); in.n(dz);
    emit("box", in, [&] { BRepPrimAPI_MakeBox m(dx, dy, dz); return TopoDS_Shape(m.Solid()); });
  }
  // MakeBox(P, dx, dy, dz)
  for (int k = 0; k < 40; ++k) {
    double p[3] = {r.uniform(-100, 100), r.uniform(-100, 100), r.uniform(-100, 100)};
    double dx = size(1e-2, 1e2), dy = size(1e-2, 1e2), dz = size(1e-2, 1e2);
    W in; in.n(p[0]); in.n(p[1]); in.n(p[2]); in.n(dx); in.n(dy); in.n(dz);
    emit("box_p", in, [&] { BRepPrimAPI_MakeBox m(gp_Pnt(p[0], p[1], p[2]), dx, dy, dz); return TopoDS_Shape(m.Solid()); });
  }
  // MakeBox(P1, P2)
  for (int k = 0; k < 40; ++k) {
    double p[6];
    for (double &x : p) x = r.uniform(-50, 50);
    if (k == 0) p[3] = p[0];
    W in; for (double x : p) in.n(x);
    emit("box_2p", in, [&] {
      BRepPrimAPI_MakeBox m(gp_Pnt(p[0], p[1], p[2]), gp_Pnt(p[3], p[4], p[5]));
      return TopoDS_Shape(m.Solid());
    });
  }
  // MakeBox(Ax2, dx, dy, dz), and the shell alone.
  for (int k = 0; k < 60; ++k) {
    double a[9];
    rand_ax2(r, a, k < 30 ? 100 : 1e4);
    double dx = r.uniform(1e-3, 50), dy = r.uniform(1e-3, 50), dz = r.uniform(1e-3, 50);
    if (k == 5) dx = -dx;  // a negative size in a frame: degenerated, throws
    W in; ax2_in(in, a); in.n(dx); in.n(dy); in.n(dz);
    bool shell = k % 4 == 3;
    emit(shell ? "box_ax2_shell" : "box_ax2", in, [&] {
      BRepPrimAPI_MakeBox m(ax2_of(a), dx, dy, dz);
      return shell ? TopoDS_Shape(m.Shell()) : TopoDS_Shape(m.Solid());
    });
  }
  // MakeWedge(dx, dy, dz, ltx) and MakeWedge(Ax2, dx, dy, dz, ltx)
  for (int k = 0; k < 50; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    double dx = r.uniform(0.1, 20), dy = r.uniform(0.1, 20), dz = r.uniform(0.1, 20);
    double ltx = k % 5 == 0 ? 0.0 : (k % 5 == 1 ? dx : r.uniform(-0.2 * dx, 1.5 * dx));
    bool axes = k % 2 == 1;
    W in; ax2_in(in, a); in.n(dx); in.n(dy); in.n(dz); in.n(ltx);
    emit(axes ? "wedge_ax2" : "wedge", in, [&] {
      if (axes) { BRepPrimAPI_MakeWedge m(ax2_of(a), dx, dy, dz, ltx); return TopoDS_Shape(m.Solid()); }
      BRepPrimAPI_MakeWedge m(dx, dy, dz, ltx);
      return TopoDS_Shape(m.Solid());
    });
  }
  // MakeWedge(dx, dy, dz, xmin, zmin, xmax, zmax) and the Ax2 form: top face a rectangle, an edge (xmin == xmax or
  // zmin == zmax), a point (both), or inverted (throws).
  for (int k = 0; k < 80; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    double dx = r.uniform(0.1, 20), dy = r.uniform(0.1, 20), dz = r.uniform(0.1, 20);
    double xmin = r.uniform(-0.5 * dx, dx), xmax = r.uniform(xmin, 1.5 * dx);
    double zmin = r.uniform(-0.5 * dz, dz), zmax = r.uniform(zmin, 1.5 * dz);
    int t = k % 8;
    if (t == 1) xmax = xmin;
    if (t == 2) zmax = zmin;
    if (t == 3) { xmax = xmin; zmax = zmin; }
    if (t == 4) { xmin = 0; xmax = dx; zmin = 0; zmax = dz; }
    if (t == 5) std::swap(xmin, xmax), xmin += 0.1;
    if (t == 6) { xmin = 0; zmin = 0; }
    bool axes = k % 2 == 1;
    W in; ax2_in(in, a); in.n(dx); in.n(dy); in.n(dz); in.n(xmin); in.n(zmin); in.n(xmax); in.n(zmax);
    emit(axes ? "wedge7_ax2" : "wedge7", in, [&] {
      if (axes) {
        BRepPrimAPI_MakeWedge m(ax2_of(a), dx, dy, dz, xmin, zmin, xmax, zmax);
        return TopoDS_Shape(m.Solid());
      }
      BRepPrimAPI_MakeWedge m(dx, dy, dz, xmin, zmin, xmax, zmax);
      return TopoDS_Shape(m.Solid());
    });
  }
  out.end();
  return 0;
}
