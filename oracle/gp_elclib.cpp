// Oracle for occt-gp ElCLib (3D part; 2D and the curve-type overloads in later sections).
// Layout per case: see gp_common.hxx (Ax1 = loc, dir; Ax2 = loc, dir, xdir, ydir).
// 2D layouts as in gp2d.cpp: Ax2d = loc, dir; Ax22d = loc, xdir, ydir; Circ2d = Ax22d, radius; Elips2d/Hypr2d =
// Ax22d, major, minor; Parab2d = Ax22d, focal. The 2D put overloads come before gp_common.hxx (see gp2d.cpp).
#include <gp_Ax22d.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <vector>
namespace gpo {
using V = std::vector<double>;
inline void put(V &v, const gp_XY &p) { v.push_back(p.X()); v.push_back(p.Y()); }
inline void put(V &v, const gp_Pnt2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Vec2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Dir2d &p) { put(v, p.XY()); }
inline void put(V &v, const gp_Ax2d &a) { put(v, a.Location()); put(v, a.Direction()); }
inline void put(V &v, const gp_Ax22d &a) { put(v, a.Location()); put(v, a.XDirection()); put(v, a.YDirection()); }
}  // namespace gpo
#include "gp_common.hxx"
#include <cmath>
#include <vector>
#include <ElCLib.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>

using namespace gpo;

// Angles where glibc's sincos differs from its sin or cos (about 0.13% of arguments): GCC turns sin(x) and cos(x)
// of one argument into sincos in most ElCLib/ElSLib functions, so the port must call sincos exactly there.
static std::vector<double> sincosSensitive() {
  std::vector<double> out;
  Rng g(0x51C05u);
  volatile double vx;
  while (out.size() < 64) {
    vx = g.uniform(-10, 10);
    double x = vx, s, c;
    sincos(x, &s, &c);
    vx = x;
    double s1 = std::sin(vx);
    vx = x;
    double c1 = std::cos(vx);
    if (s != s1 || c != c1) out.push_back(x);
  }
  return out;
}
static double param(Rng &r) {
  static const double s[] = {0.0, M_PI, -M_PI, 2 * M_PI, M_PI / 2, -M_PI / 2, 1e-13, 3 * M_PI / 2, 1e6, -1e5, 4 * M_PI, 1e-300};
  static const std::vector<double> sens = sincosSensitive();
  switch (r.next() % 8) {
    case 0: case 1: return s[r.next() % 12];
    case 2: case 3: case 4: return sens[r.next() % sens.size()];
    default: return r.uniform(-10, 10);
  }
}
static double radius(Rng &r) {
  switch (r.next() % 6) {
    case 0: return r.uniform(1e-6, 1e-3);
    case 1: return r.uniform(1e3, 1e6);
    default: return r.uniform(0.1, 100);
  }
}

static gp_Pnt2d pnt2d(Rng &r) { return gp_Pnt2d(coord(r), coord(r)); }
static gp_Dir2d dir2d(Rng &r) {
  switch (r.next() % 10) {
    case 0: { static const gp_Dir2d s[4] = {gp_Dir2d(1, 0), gp_Dir2d(0, 1), gp_Dir2d(-1, 0), gp_Dir2d(0, -1)}; return s[r.next() % 4]; }
    case 1: return gp_Dir2d(r.uniform(-1, 1), r.uniform(-1e-9, 1e-9));
    default:
      for (;;) {
        double x = r.uniform(-1, 1), y = r.uniform(-1, 1);
        if (x * x + y * y > 1e-3) return gp_Dir2d(x, y);
      }
  }
}
static gp_Ax2d ax2d(Rng &r) { return gp_Ax2d(pnt2d(r), dir2d(r)); }
static gp_Ax22d ax22d(Rng &r) {
  gp_Dir2d x = dir2d(r);
  return gp_Ax22d(pnt2d(r), x, r.next() % 3 == 0);
}

int main() {
  Writer w("gp_elclib");
  Rng r(0xE1C1u);
  const int N = 80;

  // InPeriod / AdjustPeriodic
  for (int i = 0; i < 4 * N; ++i) {
    double f = r.uniform(-20, 20), p = (i % 9 == 0) ? 1e-17 : (i % 9 == 1 ? 2 * M_PI : r.uniform(0.01, 30));
    double l = f + p;
    double u = (i % 7 == 0) ? f : (i % 7 == 1 ? l : (i % 7 == 2 ? 3e100 : r.uniform(-200, 200)));
    if (i % 13 == 0) l = 1e101;
    w("in_period", vals(u, f, l), [&] { return vals(ElCLib::InPeriod(u, f, l)); });
    double u1 = r.uniform(-200, 200), u2 = (i % 5 == 0) ? u1 : r.uniform(-200, 200), pr = (i % 3 == 0) ? 1e-9 : r.uniform(0, 1);
    w("adjust_periodic", vals(f, l, pr, u1, u2), [&] { double a = u1, b = u2; ElCLib::AdjustPeriodic(f, l, pr, a, b); return vals(a, b); });
  }

  for (int i = 0; i < N; ++i) {
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    double u = param(r), ra = radius(r), rb = radius(r);
    double hu = (i % 10 == 0) ? 720.0 : r.uniform(-20, 20);  // hyperbola parameters (720 overflows cosh)
    double fo = (i % 8 == 0) ? 0.0 : radius(r);
    w("line_value", vals(u, a1), [&] { return vals(ElCLib::LineValue(u, a1)); });
    w("line_d1", vals(u, a1), [&] { gp_Pnt P; gp_Vec V; ElCLib::LineD1(u, a1, P, V); return vals(P, V); });
    w("circle_value", vals(u, a2, ra), [&] { return vals(ElCLib::CircleValue(u, a2, ra)); });
    w("circle_d1", vals(u, a2, ra), [&] { gp_Pnt P; gp_Vec V; ElCLib::CircleD1(u, a2, ra, P, V); return vals(P, V); });
    w("circle_d2", vals(u, a2, ra), [&] { gp_Pnt P; gp_Vec V, V2; ElCLib::CircleD2(u, a2, ra, P, V, V2); return vals(P, V, V2); });
    w("circle_d3", vals(u, a2, ra), [&] { gp_Pnt P; gp_Vec V, V2, V3; ElCLib::CircleD3(u, a2, ra, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("ellipse_value", vals(u, a2, ra, rb), [&] { return vals(ElCLib::EllipseValue(u, a2, ra, rb)); });
    w("ellipse_d1", vals(u, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V; ElCLib::EllipseD1(u, a2, ra, rb, P, V); return vals(P, V); });
    w("ellipse_d2", vals(u, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V, V2; ElCLib::EllipseD2(u, a2, ra, rb, P, V, V2); return vals(P, V, V2); });
    w("ellipse_d3", vals(u, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V, V2, V3; ElCLib::EllipseD3(u, a2, ra, rb, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("hyperbola_value", vals(hu, a2, ra, rb), [&] { return vals(ElCLib::HyperbolaValue(hu, a2, ra, rb)); });
    w("hyperbola_d1", vals(hu, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V; ElCLib::HyperbolaD1(hu, a2, ra, rb, P, V); return vals(P, V); });
    w("hyperbola_d2", vals(hu, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V, V2; ElCLib::HyperbolaD2(hu, a2, ra, rb, P, V, V2); return vals(P, V, V2); });
    w("hyperbola_d3", vals(hu, a2, ra, rb), [&] { gp_Pnt P; gp_Vec V, V2, V3; ElCLib::HyperbolaD3(hu, a2, ra, rb, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("parabola_value", vals(u, a2, fo), [&] { return vals(ElCLib::ParabolaValue(u, a2, fo)); });
    w("parabola_d1", vals(u, a2, fo), [&] { gp_Pnt P; gp_Vec V; ElCLib::ParabolaD1(u, a2, fo, P, V); return vals(P, V); });
    w("parabola_d2", vals(u, a2, fo), [&] { gp_Pnt P; gp_Vec V, V2; ElCLib::ParabolaD2(u, a2, fo, P, V, V2); return vals(P, V, V2); });
    for (int n = -1; n <= 9; ++n) {
      double nn = n;
      w("line_dn", vals(u, a1, nn), [&] { return vals(ElCLib::LineDN(u, a1, n)); });
      w("circle_dn", vals(u, a2, ra, nn), [&] { return vals(ElCLib::CircleDN(u, a2, ra, n)); });
      w("ellipse_dn", vals(u, a2, ra, rb, nn), [&] { return vals(ElCLib::EllipseDN(u, a2, ra, rb, n)); });
      w("hyperbola_dn", vals(hu, a2, ra, rb, nn), [&] { return vals(ElCLib::HyperbolaDN(hu, a2, ra, rb, n)); });
      w("parabola_dn", vals(u, a2, fo, nn), [&] { return vals(ElCLib::ParabolaDN(u, a2, fo, n)); });
    }
    // Parameters: points on the curve, off it, at the centre, on the axis.
    gp_Pnt off = pnt(r);
    gp_Pnt pts[5] = {ElCLib::CircleValue(u, a2, ra), off, a2.Location(), a2.Location().Translated(gp_Vec(a2.Direction()) * 3.0),
                     ElCLib::CircleValue(u, a2, ra).Translated(gp_Vec(a2.Direction()) * rb)};
    for (const gp_Pnt &p : pts) {
      w("line_parameter", vals(a1, p), [&] { return vals(ElCLib::LineParameter(a1, p)); });
      w("circle_parameter", vals(a2, p), [&] { return vals(ElCLib::CircleParameter(a2, p)); });
      w("ellipse_parameter", vals(a2, ra, rb, p), [&] { return vals(ElCLib::EllipseParameter(a2, ra, rb, p)); });
      w("parabola_parameter", vals(a2, p), [&] { return vals(ElCLib::ParabolaParameter(a2, p)); });
    }
    gp_Pnt pe = ElCLib::EllipseValue(u, a2, ra, rb), ph = ElCLib::HyperbolaValue(r.uniform(-30, 30), a2, ra, rb), pp = ElCLib::ParabolaValue(u, a2, fo);
    w("ellipse_parameter", vals(a2, ra, rb, pe), [&] { return vals(ElCLib::EllipseParameter(a2, ra, rb, pe)); });
    w("hyperbola_parameter", vals(a2, ra, rb, ph), [&] { return vals(ElCLib::HyperbolaParameter(a2, ra, rb, ph)); });
    w("hyperbola_parameter", vals(a2, ra, rb, off), [&] { return vals(ElCLib::HyperbolaParameter(a2, ra, rb, off)); });
    w("parabola_parameter", vals(a2, pp), [&] { return vals(ElCLib::ParabolaParameter(a2, pp)); });
    gp_Pnt pl = ElCLib::LineValue(u, a1);
    w("line_parameter", vals(a1, pl), [&] { return vals(ElCLib::LineParameter(a1, pl)); });
  }
  // asinh over its branches (through HyperbolaParameter with a unit frame and minor radius 1)
  {
    gp_Ax2 a2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
    for (double s : {0.0, -0.0, 1e-300, 1e-10, -3e-9, 0.5, -1.0, 1.9999, 2.0, 2.5, -1e3, 1e8, 2.7e8, 3e8, -1e20, 1e300}) {
      gp_Pnt p(0, s, 0);
      w("hyperbola_parameter", vals(a2, 2.0, 1.0, p), [&] { return vals(ElCLib::HyperbolaParameter(a2, 2.0, 1.0, p)); });
    }
    for (int i = 0; i < 200; ++i) {
      double s = std::ldexp(r.uniform(-1, 1), (int)(r.next() % 80) - 40);
      gp_Pnt p(0, s, 0);
      w("hyperbola_parameter", vals(a2, 2.0, 1.0, p), [&] { return vals(ElCLib::HyperbolaParameter(a2, 2.0, 1.0, p)); });
    }
  }
  // Curve-type overloads (ElCLib.lxx): every wrapper of one curve in one case; construction errors agree.
  for (int i = 0; i < N; ++i) {
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    double u = param(r), ra = radius(r), rb = radius(r), fo = radius(r);
    if (i % 7 == 0) ra = -ra;
    if (i % 9 == 0) fo = -fo;
    gp_Pnt p = (i % 3 == 0) ? pnt(r) : ElCLib::CircleValue(r.uniform(-7, 7), a2, rb);
    w("lin_all", vals(u, a1, p), [&] {
      gp_Lin L(a1); gp_Pnt P; gp_Vec V1;
      ElCLib::D1(u, L, P, V1);
      return vals(ElCLib::Value(u, L), P, V1, ElCLib::DN(u, L, 1), ElCLib::DN(u, L, 2), ElCLib::Parameter(L, p));
    });
    w("circ_all", vals(u, a2, ra, p), [&] {
      gp_Circ C(a2, ra); gp_Pnt P1, P2, P3; gp_Vec A, B1, B2, C1, C2, C3;
      ElCLib::D1(u, C, P1, A); ElCLib::D2(u, C, P2, B1, B2); ElCLib::D3(u, C, P3, C1, C2, C3);
      return vals(ElCLib::Value(u, C), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(u, C, 1), ElCLib::DN(u, C, 4), ElCLib::Parameter(C, p));
    });
    w("elips_all", vals(u, a2, ra, rb, p), [&] {
      gp_Elips E(a2, ra, rb); gp_Pnt P1, P2, P3; gp_Vec A, B1, B2, C1, C2, C3;
      ElCLib::D1(u, E, P1, A); ElCLib::D2(u, E, P2, B1, B2); ElCLib::D3(u, E, P3, C1, C2, C3);
      return vals(ElCLib::Value(u, E), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(u, E, 2), ElCLib::DN(u, E, 7), ElCLib::Parameter(E, p));
    });
    double hu = r.uniform(-5, 5);
    w("hypr_all", vals(hu, a2, ra, rb, p), [&] {
      gp_Hypr H(a2, ra, rb); gp_Pnt P1, P2, P3; gp_Vec A, B1, B2, C1, C2, C3;
      ElCLib::D1(hu, H, P1, A); ElCLib::D2(hu, H, P2, B1, B2); ElCLib::D3(hu, H, P3, C1, C2, C3);
      return vals(ElCLib::Value(hu, H), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(hu, H, 3), ElCLib::DN(hu, H, 4), ElCLib::Parameter(H, p));
    });
    w("parab_all", vals(u, a2, fo, p), [&] {
      gp_Parab Q(a2, fo); gp_Pnt P1, P2; gp_Vec A, B1, B2;
      ElCLib::D1(u, Q, P1, A); ElCLib::D2(u, Q, P2, B1, B2);
      return vals(ElCLib::Value(u, Q), P1, A, P2, B1, B2, ElCLib::DN(u, Q, 1), ElCLib::DN(u, Q, 2), ElCLib::Parameter(Q, p));
    });
  }
  // 2D: gp_Ax2d / gp_Ax22d functions.
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a1 = ax2d(r);
    gp_Ax22d a2 = ax22d(r);
    double u = param(r), ra = radius(r), rb = radius(r);
    double hu = (i % 10 == 0) ? 720.0 : r.uniform(-20, 20);
    double fo = (i % 8 == 0) ? 0.0 : radius(r);
    w("line_value_2d", vals(u, a1), [&] { return vals(ElCLib::LineValue(u, a1)); });
    w("line_d1_2d", vals(u, a1), [&] { gp_Pnt2d P; gp_Vec2d V; ElCLib::LineD1(u, a1, P, V); return vals(P, V); });
    w("circle_value_2d", vals(u, a2, ra), [&] { return vals(ElCLib::CircleValue(u, a2, ra)); });
    w("circle_d1_2d", vals(u, a2, ra), [&] { gp_Pnt2d P; gp_Vec2d V; ElCLib::CircleD1(u, a2, ra, P, V); return vals(P, V); });
    w("circle_d2_2d", vals(u, a2, ra), [&] { gp_Pnt2d P; gp_Vec2d V, V2; ElCLib::CircleD2(u, a2, ra, P, V, V2); return vals(P, V, V2); });
    w("circle_d3_2d", vals(u, a2, ra), [&] { gp_Pnt2d P; gp_Vec2d V, V2, V3; ElCLib::CircleD3(u, a2, ra, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("ellipse_value_2d", vals(u, a2, ra, rb), [&] { return vals(ElCLib::EllipseValue(u, a2, ra, rb)); });
    w("ellipse_d1_2d", vals(u, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V; ElCLib::EllipseD1(u, a2, ra, rb, P, V); return vals(P, V); });
    w("ellipse_d2_2d", vals(u, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V, V2; ElCLib::EllipseD2(u, a2, ra, rb, P, V, V2); return vals(P, V, V2); });
    w("ellipse_d3_2d", vals(u, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V, V2, V3; ElCLib::EllipseD3(u, a2, ra, rb, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("hyperbola_value_2d", vals(hu, a2, ra, rb), [&] { return vals(ElCLib::HyperbolaValue(hu, a2, ra, rb)); });
    w("hyperbola_d1_2d", vals(hu, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V; ElCLib::HyperbolaD1(hu, a2, ra, rb, P, V); return vals(P, V); });
    w("hyperbola_d2_2d", vals(hu, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V, V2; ElCLib::HyperbolaD2(hu, a2, ra, rb, P, V, V2); return vals(P, V, V2); });
    w("hyperbola_d3_2d", vals(hu, a2, ra, rb), [&] { gp_Pnt2d P; gp_Vec2d V, V2, V3; ElCLib::HyperbolaD3(hu, a2, ra, rb, P, V, V2, V3); return vals(P, V, V2, V3); });
    w("parabola_value_2d", vals(u, a2, fo), [&] { return vals(ElCLib::ParabolaValue(u, a2, fo)); });
    w("parabola_d1_2d", vals(u, a2, fo), [&] { gp_Pnt2d P; gp_Vec2d V; ElCLib::ParabolaD1(u, a2, fo, P, V); return vals(P, V); });
    w("parabola_d2_2d", vals(u, a2, fo), [&] { gp_Pnt2d P; gp_Vec2d V, V2; ElCLib::ParabolaD2(u, a2, fo, P, V, V2); return vals(P, V, V2); });
    for (int n = -1; n <= 9; n += (i % 2 == 0 ? 1 : 3)) {
      double nn = n;
      w("line_dn_2d", vals(u, a1, nn), [&] { return vals(ElCLib::LineDN(u, a1, n)); });
      w("circle_dn_2d", vals(u, a2, ra, nn), [&] { return vals(ElCLib::CircleDN(u, a2, ra, n)); });
      w("ellipse_dn_2d", vals(u, a2, ra, rb, nn), [&] { return vals(ElCLib::EllipseDN(u, a2, ra, rb, n)); });
      w("hyperbola_dn_2d", vals(hu, a2, ra, rb, nn), [&] { return vals(ElCLib::HyperbolaDN(hu, a2, ra, rb, n)); });
      w("parabola_dn_2d", vals(u, a2, fo, nn), [&] { return vals(ElCLib::ParabolaDN(u, a2, fo, n)); });
    }
    gp_Pnt2d pts[] = {pnt2d(r), a2.Location(), ElCLib::CircleValue(u, a2, ra), ElCLib::EllipseValue(u, a2, ra, rb),
                      ElCLib::HyperbolaValue(r.uniform(-30, 30), a2, ra, rb), ElCLib::ParabolaValue(u, a2, fo), ElCLib::LineValue(u, a1)};
    for (const gp_Pnt2d &p : pts) {
      w("line_parameter_2d", vals(a1, p), [&] { return vals(ElCLib::LineParameter(a1, p)); });
      w("circle_parameter_2d", vals(a2, p), [&] { return vals(ElCLib::CircleParameter(a2, p)); });
      w("ellipse_parameter_2d", vals(a2, ra, rb, p), [&] { return vals(ElCLib::EllipseParameter(a2, ra, rb, p)); });
      w("hyperbola_parameter_2d", vals(a2, ra, rb, p), [&] { return vals(ElCLib::HyperbolaParameter(a2, ra, rb, p)); });
      w("parabola_parameter_2d", vals(a2, p), [&] { return vals(ElCLib::ParabolaParameter(a2, p)); });
    }
    // To3d
    gp_Ax2 pos = ax2(r);
    gp_Vec2d v2(coord(r), coord(r));
    gp_Dir2d d2 = dir2d(r);
    w("to3d_pnt", vals(pos, pts[0]), [&] { return vals(ElCLib::To3d(pos, pts[0])); });
    w("to3d_vec", vals(pos, v2), [&] { return vals(ElCLib::To3d(pos, v2)); });
    w("to3d_dir", vals(pos, d2), [&] { return vals(ElCLib::To3d(pos, d2)); });
    w("to3d_ax1", vals(pos, a1), [&] { return vals(ElCLib::To3d(pos, a1)); });
    w("to3d_ax2", vals(pos, a2), [&] { return vals(ElCLib::To3d(pos, a2)); });
    // the conic To3d overloads, and every 2D curve-type wrapper, in one case per curve
    gp_Pnt2d p = pts[i % 7];
    w("lin2d_all", vals(pos, u, a1, p), [&] {
      gp_Lin2d L(a1); gp_Pnt2d P; gp_Vec2d A;
      ElCLib::D1(u, L, P, A);
      return vals(ElCLib::To3d(pos, L).Position(), ElCLib::Value(u, L), P, A, ElCLib::DN(u, L, 1), ElCLib::Parameter(L, p));
    });
    w("circ2d_all", vals(pos, u, a2, ra, p), [&] {
      gp_Circ2d C(a2, ra); gp_Pnt2d P1, P2, P3; gp_Vec2d A, B1, B2, C1, C2, C3;
      ElCLib::D1(u, C, P1, A); ElCLib::D2(u, C, P2, B1, B2); ElCLib::D3(u, C, P3, C1, C2, C3);
      gp_Circ c3 = ElCLib::To3d(pos, C);
      return vals(c3.Position(), c3.Radius(), ElCLib::Value(u, C), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(u, C, 5), ElCLib::Parameter(C, p));
    });
    w("elips2d_all", vals(pos, u, a2, ra, rb, p), [&] {
      gp_Elips2d E(a2, ra, rb); gp_Pnt2d P1, P2, P3; gp_Vec2d A, B1, B2, C1, C2, C3;
      ElCLib::D1(u, E, P1, A); ElCLib::D2(u, E, P2, B1, B2); ElCLib::D3(u, E, P3, C1, C2, C3);
      gp_Elips e3 = ElCLib::To3d(pos, E);
      return vals(e3.Position(), e3.MajorRadius(), e3.MinorRadius(), ElCLib::Value(u, E), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(u, E, 3), ElCLib::Parameter(E, p));
    });
    w("hypr2d_all", vals(pos, hu, a2, ra, rb, p), [&] {
      gp_Hypr2d H(a2, ra, rb); gp_Pnt2d P1, P2, P3; gp_Vec2d A, B1, B2, C1, C2, C3;
      ElCLib::D1(hu, H, P1, A); ElCLib::D2(hu, H, P2, B1, B2); ElCLib::D3(hu, H, P3, C1, C2, C3);
      gp_Hypr h3 = ElCLib::To3d(pos, H);
      return vals(h3.Position(), h3.MajorRadius(), h3.MinorRadius(), ElCLib::Value(hu, H), P1, A, P2, B1, B2, P3, C1, C2, C3, ElCLib::DN(hu, H, 2), ElCLib::Parameter(H, p));
    });
    w("parab2d_all", vals(pos, u, a2, fo, p), [&] {
      gp_Parab2d Q(a2, fo); gp_Pnt2d P1, P2; gp_Vec2d A, B1, B2;
      ElCLib::D1(u, Q, P1, A); ElCLib::D2(u, Q, P2, B1, B2);
      gp_Parab q3 = ElCLib::To3d(pos, Q);
      return vals(q3.Position(), q3.Focal(), ElCLib::Value(u, Q), P1, A, P2, B1, B2, ElCLib::DN(u, Q, 1), ElCLib::DN(u, Q, 2), ElCLib::Parameter(Q, p));
    });
  }
  return 0;
}
