// Oracle for occt-gp: gp_Lin, gp_Pln, gp_Circ, gp_Elips, gp_Hypr, gp_Parab, gp_Cylinder, gp_Cone, gp_Sphere,
// gp_Torus. Layouts as in gp_common.hxx; a curve/surface is written as its position then its lengths.
#include "gp_common.hxx"
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <NCollection_Array1.hxx>

// Global namespace so argument-dependent lookup finds them from gpo::vals (gp_* types are global).
using gpo::V;
inline void put(V &v, const gp_Lin &c) { gpo::put(v, c.Position()); }
inline void put(V &v, const gp_Pln &c) { gpo::put(v, c.Position()); }
inline void put(V &v, const gp_Circ &c) { gpo::put(v, c.Position()); gpo::put(v, c.Radius()); }
inline void put(V &v, const gp_Elips &c) { gpo::put(v, c.Position()); gpo::put(v, c.MajorRadius()); gpo::put(v, c.MinorRadius()); }
inline void put(V &v, const gp_Hypr &c) { gpo::put(v, c.Position()); gpo::put(v, c.MajorRadius()); gpo::put(v, c.MinorRadius()); }
inline void put(V &v, const gp_Parab &c) { gpo::put(v, c.Position()); gpo::put(v, c.Focal()); }
inline void put(V &v, const gp_Cylinder &c) { gpo::put(v, c.Position()); gpo::put(v, c.Radius()); }
inline void put(V &v, const gp_Cone &c) { gpo::put(v, c.Position()); gpo::put(v, c.RefRadius()); gpo::put(v, c.SemiAngle()); }
inline void put(V &v, const gp_Sphere &c) { gpo::put(v, c.Position()); gpo::put(v, c.Radius()); }
inline void put(V &v, const gp_Torus &c) { gpo::put(v, c.Position()); gpo::put(v, c.MajorRadius()); gpo::put(v, c.MinorRadius()); }
using namespace gpo;

static double len(Rng &r) { return r.next() % 6 == 0 ? r.uniform(1e-6, 1e-3) : r.uniform(0.1, 200); }

// The moves every curve/surface has, with one op per class.
template <class C> void moves(Writer &w, const std::string &name, Rng &r, const C &c) {
  gp_Pnt p = pnt(r);
  gp_Ax1 a1 = ax1(r);
  gp_Ax2 a2 = ax2(r);
  gp_Trsf t = trsf(r);
  gp_Vec v = vec(r);
  gp_Pnt q = pnt(r);
  double ang = angle(r), s = coord(r);
  w(name + "_moves", vals(c, p, a1, a2, t, v, q, ang, s), [&] {
    C x = c, y = c;
    x.Translate(p, q);
    return vals(c.Mirrored(p), c.Mirrored(a1), c.Mirrored(a2), c.Rotated(a1, ang), c.Scaled(p, s), c.Transformed(t),
                c.Translated(v), c.Translated(p, q), x);
  });
}

int main() {
  Writer w("gp_shapes");
  Rng r(0x5ba9e5u);
  const int N = 60;
  auto b = [](bool x) { return x ? 1.0 : 0.0; };

  for (int i = 0; i < N; ++i) {
    gp_Lin l(ax1(r)), m(ax1(r));
    if (i % 5 == 0) m = gp_Lin(pnt(r), l.Direction());
    if (i % 5 == 1) m = gp_Lin(pnt(r), l.Direction().Reversed());
    gp_Pnt p = pnt(r);
    if (i % 7 == 0) p = l.Location();
    if (i % 7 == 1) p = l.Location().Translated(gp_Vec(l.Direction()).Multiplied(coord(r)));
    w("lin_distance", vals(l, m, p), [&] { return vals(l.Distance(p), l.SquareDistance(p), l.Distance(m), l.SquareDistance(m), l.Angle(m), b(l.Contains(p, 1e-6))); });
    w("lin_normal", vals(l, p), [&] { return vals(l.Normal(p)); });
    moves(w, "lin", r, l);
  }
  for (int i = 0; i < N; ++i) {
    gp_Pnt p = pnt(r);
    gp_Dir n = dir(r);
    w("pln_new_pv", vals(p, n), [&] { return vals(gp_Pln(p, n)); });
    double A = coord(r), B = coord(r), C = coord(r), D = coord(r);
    if (i % 9 == 0) B = 0;
    if (i % 9 == 1) { A = 0; C = 0; }
    w("pln_new_abcd", vals(A, B, C, D), [&] { return vals(gp_Pln(A, B, C, D)); });
    gp_Pln pl(ax3(r));
    gp_Lin l(ax1(r));
    if (i % 4 == 0) l = gp_Lin(pnt(r), pl.Position().XDirection());
    gp_Pln o(ax3(r));
    if (i % 4 == 1) o = gp_Pln(gp_Ax3(pnt(r), pl.Axis().Direction().Reversed()));
    gp_Pnt q = pnt(r);
    w("pln_distance", vals(pl, q, l, o), [&] {
      double a, bb, c, d;
      pl.Coefficients(a, bb, c, d);
      return vals(a, bb, c, d, pl.SignedDistance(q), pl.Distance(q), pl.SquareDistance(q), pl.Distance(l), pl.SquareDistance(l), pl.Distance(o),
                  pl.SquareDistance(o), b(pl.Contains(q, 1e-6)), b(pl.Contains(l, 1e-6, 1e-6)), pl.XAxis(), pl.YAxis());
    });
    moves(w, "pln", r, pl);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax2 a = ax2(r);
    double rr = (i % 10 == 0) ? -1.0 : len(r);
    w("circ_new", vals(a, rr), [&] { return vals(gp_Circ(a, rr)); });
    gp_Circ c(ax2(r), len(r));
    gp_Pnt p = pnt(r);
    if (i % 6 == 0) p = c.Location();
    w("circ_props", vals(c, p), [&] { return vals(c.Area(), c.Length(), c.Distance(p), c.SquareDistance(p), b(c.Contains(p, 1e-6)), c.XAxis(), c.YAxis()); });
    moves(w, "circ", r, c);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax2 a = ax2(r);
    double ma = len(r), mi = len(r);
    if (i % 10 == 0) std::swap(ma, mi);
    if (i % 10 == 1) mi = ma;
    if (i % 10 == 2) mi = 0;
    w("elips_new", vals(a, ma, mi), [&] { return vals(gp_Elips(a, ma, mi)); });
    if (ma < mi) std::swap(ma, mi);
    gp_Elips e(a, ma, mi);
    w("elips_props", vals(e), [&] { return vals(e.Area(), e.Eccentricity(), e.Focal(), e.Focus1(), e.Focus2(), e.Parameter(), e.XAxis(), e.YAxis()); });
    w("elips_directrix", vals(e), [&] { return vals(e.Directrix1(), e.Directrix2()); });
    moves(w, "elips", r, e);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax2 a = ax2(r);
    double ma = len(r), mi = len(r);
    if (i % 10 == 0) ma = -1;
    if (i % 10 == 1) ma = 0;
    w("hypr_new", vals(a, ma, mi), [&] { return vals(gp_Hypr(a, ma, mi)); });
    if (ma < 0) ma = 1;
    gp_Hypr h(a, ma, mi);
    w("hypr_props", vals(h), [&] { return vals(h.Focal(), h.Focus1(), h.Focus2(), h.XAxis(), h.YAxis()); });
    w("hypr_eccentricity", vals(h), [&] { return vals(h.Eccentricity(), h.Parameter(), h.Directrix1(), h.Directrix2()); });
    w("hypr_asymptotes", vals(h), [&] { return vals(h.Asymptote1(), h.Asymptote2()); });
    w("hypr_branches", vals(h), [&] { return vals(h.ConjugateBranch1(), h.ConjugateBranch2(), h.OtherBranch()); });
    gp_Pnt p = pnt(r);
    w("hypr_set_location", vals(h, p), [&] { gp_Hypr x = h; x.SetLocation(p); return vals(x); });
    moves(w, "hypr", r, h);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax2 a = ax2(r);
    double f = (i % 10 == 0) ? -0.5 : len(r);
    w("parab_new", vals(a, f), [&] { return vals(gp_Parab(a, f)); });
    gp_Ax1 d = ax1(r);
    gp_Pnt fp = pnt(r);
    if (i % 10 == 1) fp = d.Location();
    w("parab_new_df", vals(d, fp), [&] { return vals(gp_Parab(d, fp)); });
    gp_Parab pb(a, len(r));
    w("parab_props", vals(pb), [&] { return vals(pb.Directrix(), pb.Focus(), pb.Parameter(), pb.XAxis(), pb.YAxis()); });
    moves(w, "parab", r, pb);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double rr = (i % 10 == 0) ? -1.0 : len(r);
    w("cylinder_new", vals(a, rr), [&] { return vals(gp_Cylinder(a, rr)); });
    gp_Cylinder c(a, len(r));
    w("cylinder_coefficients", vals(c), [&] { double k[10]; c.Coefficients(k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]); return V(k, k + 10); });
    moves(w, "cylinder", r, c);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double ang = r.uniform(-1.5, 1.5), rr = len(r);
    if (i % 10 == 0) ang = 0;
    if (i % 10 == 1) ang = M_PI / 2;
    if (i % 10 == 2) rr = -1;
    if (i % 10 == 3) rr = 0;
    w("cone_new", vals(a, ang, rr), [&] { return vals(gp_Cone(a, ang, rr)); });
    if (std::abs(ang) < 1e-3 || std::abs(ang) > 1.5) ang = 0.7;
    gp_Cone c(a, ang, len(r));
    w("cone_props", vals(c), [&] { double k[10]; c.Coefficients(k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]); V o(k, k + 10); put(o, c.Apex()); return o; });
    w("cone_reverse", vals(c), [&] { gp_Cone x = c, y = c; x.UReverse(); y.VReverse(); return vals(x, y); });
    moves(w, "cone", r, c);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double rr = (i % 10 == 0) ? -1.0 : len(r);
    w("sphere_new", vals(a, rr), [&] { return vals(gp_Sphere(a, rr)); });
    gp_Sphere s(a, len(r));
    w("sphere_coefficients", vals(s), [&] { double k[10]; s.Coefficients(k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]); V o(k, k + 10); o.push_back(s.Area()); o.push_back(s.Volume()); return o; });
    moves(w, "sphere", r, s);
  }
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double ma = len(r), mi = len(r);
    if (i % 10 == 0) mi = -1;
    w("torus_new", vals(a, ma, mi), [&] { return vals(gp_Torus(a, ma, mi)); });
    gp_Torus t(a, std::max(ma, 1.0), std::abs(mi));
    w("torus_coefficients", vals(t), [&] { NCollection_Array1<double> k(1, 35); t.Coefficients(k); V o; for (int j = 1; j <= 35; ++j) o.push_back(k(j)); o.push_back(t.Area()); o.push_back(t.Volume()); return o; });
    moves(w, "torus", r, t);
  }
  return 0;
}
