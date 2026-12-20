// Oracle for occt-gp, 2D part: gp_XY, gp_Mat2d, gp_Pnt2d, gp_Vec2d, gp_Dir2d, gp_Ax2d, gp_Ax22d, gp_Trsf2d,
// gp_GTrsf2d, gp_Lin2d, gp_Circ2d, gp_Elips2d, gp_Hypr2d, gp_Parab2d, and the gp 2D constants.
// Every case: {"op": name, "a": flattened inputs, "r": flattened OCCT outputs} or "e":1 when OCCT threw.
// 2D layouts: Ax2d = loc, dir; Ax22d = loc, xdir, ydir; Mat2d row by row; Trsf2d = scale, form, matrix, loc;
// GTrsf2d input = kind (0: a Trsf2d follows, 1: Other matrix then loc); GTrsf2d output = form, raw matrix, loc,
// Value(1..2, 1..2); Lin2d = Ax2d; Circ2d = Ax22d, radius; Elips2d/Hypr2d = Ax22d, major, minor; Parab2d = Ax22d, focal.
#include <gp.hxx>
#include <gp_Ax22d.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_GTrsf2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Mat2d.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf2d.hxx>
#include <gp_Vec2d.hxx>
#include <gp_XY.hxx>
#include <vector>
// The 2D put overloads are declared before gp_common.hxx so its variadic put/vals templates see them (the OCCT
// types live in the global namespace, so argument-dependent lookup would not find them in gpo).
namespace gpo {
using V = std::vector<double>;
void put(V &v, const gp_XY &p);
void put(V &v, const gp_Pnt2d &p);
void put(V &v, const gp_Vec2d &p);
void put(V &v, const gp_Dir2d &p);
void put(V &v, const gp_Mat2d &m);
void put(V &v, const gp_Ax2d &a);
void put(V &v, const gp_Ax22d &a);
void put(V &v, const gp_Trsf2d &t);
void put(V &v, const gp_GTrsf2d &t);
void put(V &v, const gp_Lin2d &l);
void put(V &v, const gp_Circ2d &c);
void put(V &v, const gp_Elips2d &c);
void put(V &v, const gp_Hypr2d &c);
void put(V &v, const gp_Parab2d &c);
}  // namespace gpo
#include "gp_common.hxx"

namespace gpo {
void put(V &v, const gp_XY &p) { v.push_back(p.X()); v.push_back(p.Y()); }
void put(V &v, const gp_Pnt2d &p) { put(v, p.XY()); }
void put(V &v, const gp_Vec2d &p) { put(v, p.XY()); }
void put(V &v, const gp_Dir2d &p) { put(v, p.XY()); }
void put(V &v, const gp_Mat2d &m) { for (int i = 1; i <= 2; ++i) for (int j = 1; j <= 2; ++j) v.push_back(m(i, j)); }
void put(V &v, const gp_Ax2d &a) { put(v, a.Location()); put(v, a.Direction()); }
void put(V &v, const gp_Ax22d &a) { put(v, a.Location()); put(v, a.XDirection()); put(v, a.YDirection()); }
void put(V &v, const gp_Trsf2d &t) { v.push_back(t.ScaleFactor()); v.push_back((double)t.Form()); put(v, t.HVectorialPart()); put(v, t.TranslationPart()); }
void put(V &v, const gp_GTrsf2d &t) {
  v.push_back((double)t.Form()); put(v, t.VectorialPart()); put(v, t.TranslationPart());
  for (int i = 1; i <= 2; ++i) for (int j = 1; j <= 2; ++j) v.push_back(t.Value(i, j));
}
void put(V &v, const gp_Lin2d &l) { put(v, l.Position()); }
void put(V &v, const gp_Circ2d &c) { put(v, c.Position()); v.push_back(c.Radius()); }
void put(V &v, const gp_Elips2d &c) { put(v, c.Axis()); v.push_back(c.MajorRadius()); v.push_back(c.MinorRadius()); }
void put(V &v, const gp_Hypr2d &c) { put(v, c.Axis()); v.push_back(c.MajorRadius()); v.push_back(c.MinorRadius()); }
void put(V &v, const gp_Parab2d &c) { put(v, c.Axis()); v.push_back(c.Focal()); }
}  // namespace gpo

using namespace gpo;

static gp_XY xy(Rng &r) { return gp_XY(coord(r), coord(r)); }
static gp_Pnt2d pnt2d(Rng &r) { return gp_Pnt2d(xy(r)); }
static gp_Vec2d vec2d(Rng &r) { return gp_Vec2d(xy(r)); }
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
static gp_Mat2d mat2d(Rng &r) { return gp_Mat2d(xy(r), xy(r)); }
static gp_Ax2d ax2d(Rng &r) { return gp_Ax2d(pnt2d(r), dir2d(r)); }
static gp_Ax22d ax22d(Rng &r) {
  gp_Dir2d x = dir2d(r);
  return gp_Ax22d(pnt2d(r), x, r.next() % 3 == 0);
}
static double scale_factor(Rng &r) { return r.next() % 3 == 0 ? -r.uniform(0.1, 10) : r.uniform(0.1, 10); }
static gp_Trsf2d trsf2d(Rng &r) {
  gp_Trsf2d t;
  switch (r.next() % 10) {
    case 0: break;
    case 1: t.SetRotation(pnt2d(r), angle(r)); break;
    case 2: t.SetTranslation(vec2d(r)); break;
    case 3: t.SetMirror(pnt2d(r)); break;
    case 4: t.SetMirror(ax2d(r)); break;
    case 5: t.SetScale(pnt2d(r), scale_factor(r)); break;
    case 6: t.SetTransformation(ax2d(r), ax2d(r)); break;
    case 7: { t.SetRotation(pnt2d(r), angle(r)); gp_Trsf2d s; s.SetScale(pnt2d(r), r.uniform(0.2, 5)); t.Multiply(s); break; }
    case 8: t.SetRotation(gp_Pnt2d(0, 0), angle(r)); break;
    default: t.SetTransformation(ax2d(r)); break;
  }
  return t;
}
// A GTrsf2d plus its flattened input form (kind 0: from a Trsf2d, kind 1: Other with matrix and loc).
struct GIn { gp_GTrsf2d g; V a; };
static GIn gtrsf2d(Rng &r) {
  if (r.next() % 2 == 0) { gp_Trsf2d t = trsf2d(r); return {gp_GTrsf2d(t), vals(0.0, t)}; }
  gp_Mat2d m = mat2d(r);
  gp_XY l = xy(r);
  return {gp_GTrsf2d(m, l), vals(1.0, m, l)};
}
static double radius(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return r.uniform(1e-6, 1e-3);
    default: return r.uniform(0.1, 200);
  }
}
static V cat(V a, const V &b) { a.insert(a.end(), b.begin(), b.end()); return a; }

int main() {
  Writer w("gp2d");
  Rng r(0x67703264u);
  const int N = 60;
  auto b = [](bool x) { return x ? 1.0 : 0.0; };

  // constants
  w("constants", V{}, [&] { return vals(gp::Origin2d(), gp::DX2d(), gp::DY2d(), gp::OX2d(), gp::OY2d()); });

  // gp_XY
  for (int i = 0; i < N; ++i) {
    gp_XY a = xy(r), c = xy(r), d = xy(r);
    gp_Mat2d m = mat2d(r);
    double k1 = coord(r), k2 = coord(r);
    w("xy_ops", vals(a, c, m, k1), [&] {
      return vals(a.Crossed(c), a.CrossMagnitude(c), a.CrossSquareMagnitude(c), a.Dot(c), a.Modulus(), a.SquareModulus(),
                  a.Multiplied(m), a.Multiplied(k1), a.Multiplied(c), a.Divided(k1), a.Added(c), a.Subtracted(c), a.Reversed(),
                  b(a.IsEqual(c, 1e-3)), b(a.IsEqual(a, 0.0)), b(a.IsEqual(a, 1e-3)));
    });
    w("xy_linear_form", vals(k1, a, k2, c, d), [&] {
      gp_XY x1, x2, x3, x4;
      x1.SetLinearForm(k1, a, k2, c, d);
      x2.SetLinearForm(k1, a, k2, c);
      x3.SetLinearForm(k1, a, c);
      x4.SetLinearForm(a, c);
      return vals(x1, x2, x3, x4);
    });
    double idx = (double)(i % 4);
    w("xy_coord_index", vals(a, idx, k1), [&] { gp_XY q = a; q.SetCoord((int)idx, k1); return vals(a.Coord((int)idx), q); });
  }
  for (double s : {1.0, 1e-300, 1e-308, 2.3e-308, 0.0, 1e300}) {
    gp_XY a(s, 0), c(s, s);
    w("xy_normalized", vals(a), [&] { return vals(a.Normalized()); });
    w("xy_normalized", vals(c), [&] { return vals(c.Normalized()); });
  }
  for (int i = 0; i < N; ++i) { gp_XY a = xy(r); w("xy_normalized", vals(a), [&] { return vals(a.Normalized()); }); }

  // gp_Mat2d
  for (int i = 0; i < N; ++i) {
    gp_Mat2d m = mat2d(r), n = mat2d(r);
    if (i % 15 == 0) m = gp_Mat2d(gp_XY(1, 2), gp_XY(2, 4));
    if (i % 15 == 1) m = gp_Mat2d(gp_XY(0, 0), gp_XY(0, 0));
    double s = (i % 6 == 0) ? 0.0 : coord(r);
    w("mat2d_ops", vals(m, n, s), [&] {
      gp_Mat2d p = m; p.PreMultiply(n);
      return vals(m.Determinant(), b(m.IsSingular()), m.Inverted(), m.Multiplied(n), p, m.Added(n), m.Subtracted(n),
                  m.Transposed(), m.Multiplied(s), m.Divided(s), m.Diagonal());
    });
    double ang = angle(r);
    w("mat2d_set_rotation", vals(ang), [&] { gp_Mat2d q; q.SetRotation(ang); gp_Mat2d sc; sc.SetScale(ang); return vals(q, sc); });
    gp_Mat2d rot; rot.SetRotation(angle(r));
    for (int k : {-3, -2, -1, 0, 1, 2, 3, 5, 8, 13}) {
      const gp_Mat2d &src = (i % 2) ? rot : m;
      w("mat2d_powered", vals(src, (double)k), [&] { return vals(src.Powered(k)); });
    }
    double ri = (double)(i % 4), ci = (double)((i / 4) % 4);
    gp_XY v = xy(r);
    w("mat2d_index", vals(m, ri, ci, v), [&] {
      gp_Mat2d q = m; q.SetValue((int)ri, (int)ci, 7.5);
      gp_Mat2d c1 = m; c1.SetCol((int)ri, v);
      gp_Mat2d r1 = m; r1.SetRow((int)ci, v);
      return vals(m.Value((int)ri, (int)ci), m.Column((int)ri), m.Row((int)ci), q, c1, r1);
    });
  }

  // gp_Pnt2d
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d p = pnt2d(r), q = pnt2d(r), q2 = pnt2d(r);
    gp_Ax2d a = ax2d(r);
    gp_Vec2d v = vec2d(r);
    gp_Trsf2d t = trsf2d(r);
    double ang = angle(r), s = coord(r);
    w("pnt2d_distance", vals(p, q), [&] { return vals(p.Distance(q), p.SquareDistance(q), b(p.IsEqual(q, 1.0)), b(p.IsEqual(p, 0.0))); });
    w("pnt2d_mirrored", vals(p, q), [&] { return vals(p.Mirrored(q)); });
    w("pnt2d_mirrored_ax2d", vals(p, a), [&] { return vals(p.Mirrored(a)); });
    w("pnt2d_rotated", vals(p, q, ang), [&] { return vals(p.Rotated(q, ang)); });
    w("pnt2d_scaled", vals(p, q, s), [&] { return vals(p.Scaled(q, s)); });
    w("pnt2d_transformed", vals(p, t), [&] { return vals(p.Transformed(t)); });
    w("pnt2d_translated", vals(p, v, q, q2), [&] { return vals(p.Translated(v), p.Translated(q, q2)); });
  }

  // gp_Vec2d
  for (int i = 0; i < N; ++i) {
    gp_Vec2d u = vec2d(r), v = vec2d(r);
    if (i % 10 == 0) u = gp_Vec2d(0, 0);
    if (i % 10 == 1) v = gp_Vec2d(1e-310, 0);
    if (i % 10 == 2) v = u.Multiplied(-3.0);
    if (i % 10 == 3) v = u.Multiplied(7.0);
    if (i % 10 == 4) v = gp_Vec2d(-u.Y(), u.X());
    if (i % 10 == 5) v = gp_Vec2d(u.X() * (1 + 1e-12), u.Y());
    gp_Ax2d a = ax2d(r);
    gp_Trsf2d t = trsf2d(r);
    double ang = angle(r), k1 = coord(r), k2 = coord(r);
    gp_Vec2d v3 = vec2d(r);
    w("vec2d_angle", vals(u, v), [&] { return vals(u.Angle(v)); });
    w("vec2d_predicates", vals(u, v), [&] { return vals(b(u.IsParallel(v, 1e-6)), b(u.IsOpposite(v, 1e-6)), b(u.IsNormal(v, 1e-6))); });
    w("vec2d_is_equal", vals(u, v), [&] { return vals(b(u.IsEqual(v, 1e-3, 1e-6)), b(u.IsEqual(u, 1e-3, 1e-6))); });
    w("vec2d_mirrored", vals(u, v), [&] { return vals(u.Mirrored(v)); });
    w("vec2d_mirrored_ax2d", vals(u, a), [&] { return vals(u.Mirrored(a)); });
    w("vec2d_rotated", vals(u, ang), [&] { return vals(u.Rotated(ang)); });
    w("vec2d_transformed", vals(u, t), [&] { return vals(u.Transformed(t)); });
    w("vec2d_normalized", vals(u), [&] { return vals(u.Normalized()); });
    w("vec2d_ops", vals(u, v, k1), [&] {
      return vals(u.Crossed(v), u.CrossMagnitude(v), u.CrossSquareMagnitude(v), u.Dot(v), u.Magnitude(), u.SquareMagnitude(),
                  u.GetNormal(), u.Added(v), u.Subtracted(v), u.Multiplied(k1), u.Divided(k1), u.Reversed(), u.Scaled(k1));
    });
    w("vec2d_linear_form", vals(k1, u, k2, v, v3), [&] {
      gp_Vec2d x1, x2, x3, x4;
      x1.SetLinearForm(k1, u, k2, v, v3);
      x2.SetLinearForm(k1, u, k2, v);
      x3.SetLinearForm(k1, u, v);
      x4.SetLinearForm(u, v);
      return vals(x1, x2, x3, x4);
    });
  }

  // gp_Dir2d
  for (int i = 0; i < N; ++i) {
    gp_XY c = xy(r);
    if (i % 12 == 0) c = gp_XY(0, 0);
    if (i % 12 == 1) c = gp_XY(1e-160, 0);
    if (i % 12 == 2) c = gp_XY(1e-150, 1e-150);
    if (i % 12 == 3) c = gp_XY(1 + 1e-17, 0);
    if (i % 12 == 4) c = gp_XY(1e-300, -1e-300);
    w("dir2d_new", vals(c), [&] { return vals(gp_Dir2d(c)); });
    gp_Dir2d d = dir2d(r), e = dir2d(r);
    if (i % 8 == 0) e = d;
    if (i % 8 == 1) e = d.Reversed();
    if (i % 8 == 2) e = gp_Dir2d(d.XY() + gp_XY(1e-9, -1e-9));
    if (i % 8 == 3) e = gp_Dir2d(-d.X() + 1e-12, -d.Y());
    if (i % 8 == 4) e = gp_Dir2d(-d.Y(), d.X());
    gp_Ax2d a = ax2d(r);
    gp_Trsf2d t = trsf2d(r);
    double ang = angle(r);
    w("dir2d_angle", vals(d, e), [&] { return vals(d.Angle(e), d.Crossed(e), d.Dot(e)); });
    w("dir2d_predicates", vals(d, e), [&] { return vals(b(d.IsParallel(e, 1e-6)), b(d.IsOpposite(e, 1e-6)), b(d.IsNormal(e, 1e-6)), b(d.IsEqual(e, 1e-6))); });
    w("dir2d_mirrored", vals(d, e), [&] { return vals(d.Mirrored(e)); });
    w("dir2d_mirrored_ax2d", vals(d, a), [&] { return vals(d.Mirrored(a)); });
    w("dir2d_rotated", vals(d, ang), [&] { return vals(d.Rotated(ang)); });
    w("dir2d_transformed", vals(d, t), [&] { return vals(d.Transformed(t)); });
    double idx = (double)(i % 4), x = (i % 5 == 0) ? 0.0 : coord(r);
    gp_Dir2d z(1, 0);
    if (i % 7 == 0) d = gp_Dir2d(0, 1);
    w("dir2d_set_coord", vals(d, idx, x), [&] { gp_Dir2d q = d; q.SetCoord((int)idx, x); return vals(q); });
    w("dir2d_set_xy", vals(d, x), [&] { gp_Dir2d q = d, s = d; q.SetX(x); s.SetY(x); return vals(q, s); });
  }
  w("dir2d_d", V{}, [&] { return vals(gp_Dir2d(gp_Dir2d::D::X), gp_Dir2d(gp_Dir2d::D::Y), gp_Dir2d(gp_Dir2d::D::NX), gp_Dir2d(gp_Dir2d::D::NY)); });

  // gp_Ax2d
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a = ax2d(r), c = ax2d(r);
    if (i % 6 == 0) c = gp_Ax2d(a.Location().Translated(gp_Vec2d(a.Direction()).Multiplied(coord(r))), a.Direction().Reversed());
    if (i % 6 == 1) c = gp_Ax2d(a.Location().Translated(gp_Vec2d(-a.Direction().Y(), a.Direction().X()).Multiplied(1e-9)), a.Direction());
    gp_Pnt2d p = pnt2d(r), q = pnt2d(r);
    gp_Trsf2d t = trsf2d(r);
    gp_Vec2d v = vec2d(r);
    double ang = angle(r), s = coord(r);
    w("ax2d_predicates", vals(a, c), [&] {
      return vals(b(a.IsCoaxial(c, 1e-6, 1e-6)), b(a.IsParallel(c, 1e-6)), b(a.IsOpposite(c, 1e-6)), b(a.IsNormal(c, 1e-6)), a.Angle(c));
    });
    w("ax2d_mirrored", vals(a, p), [&] { return vals(a.Mirrored(p)); });
    w("ax2d_mirrored_ax2d", vals(a, c), [&] { return vals(a.Mirrored(c)); });
    w("ax2d_rotated", vals(a, p, ang), [&] { return vals(a.Rotated(p, ang)); });
    w("ax2d_scaled", vals(a, p, s), [&] { return vals(a.Scaled(p, s)); });
    w("ax2d_transformed", vals(a, t), [&] { return vals(a.Transformed(t)); });
    w("ax2d_translated", vals(a, v, p, q), [&] { return vals(a.Translated(v), a.Translated(p, q), a.Reversed()); });
  }

  // gp_Ax22d
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d p = pnt2d(r), q = pnt2d(r);
    gp_Dir2d vx = dir2d(r), vy = dir2d(r);
    if (i % 7 == 0) vy = vx;
    if (i % 7 == 1) vy = vx.Reversed();
    double sense = b(i % 2 == 0);
    w("ax22d_new", vals(p, vx, vy, sense), [&] {
      return vals(gp_Ax22d(p, vx, vy), gp_Ax22d(p, vx, sense != 0.0), gp_Ax22d(gp_Ax2d(p, vx), sense != 0.0));
    });
    gp_Ax22d a = ax22d(r);
    gp_Ax2d c = ax2d(r);
    gp_Trsf2d t = trsf2d(r);
    gp_Vec2d v = vec2d(r);
    double ang = angle(r), s = coord(r);
    w("ax22d_set", vals(a, c), [&] {
      gp_Ax22d a1 = a, a2 = a, a3 = a, a4 = a;
      a1.SetXAxis(c); a2.SetYAxis(c); a3.SetXDirection(c.Direction()); a4.SetYDirection(c.Direction());
      return vals(a1, a2, a3, a4, a.XAxis(), a.YAxis());
    });
    w("ax22d_mirrored", vals(a, p), [&] { return vals(a.Mirrored(p)); });
    w("ax22d_mirrored_ax2d", vals(a, c), [&] { return vals(a.Mirrored(c)); });
    w("ax22d_rotated", vals(a, p, ang), [&] { return vals(a.Rotated(p, ang)); });
    w("ax22d_scaled", vals(a, p, s), [&] { return vals(a.Scaled(p, s)); });
    w("ax22d_transformed", vals(a, t), [&] { return vals(a.Transformed(t)); });
    w("ax22d_translated", vals(a, v, p, q), [&] { return vals(a.Translated(v), a.Translated(p, q)); });
  }

  // gp_Trsf2d
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d p = pnt2d(r), q = pnt2d(r);
    gp_Ax2d a = ax2d(r), c = ax2d(r);
    gp_Vec2d v = vec2d(r);
    double ang = angle(r), s = scale_factor(r);
    w("trsf2d_set", vals(p, q, a, c, v, ang, s), [&] {
      gp_Trsf2d t1, t2, t3, t4, t5, t6, t7, t8;
      t1.SetMirror(p); t2.SetMirror(a); t3.SetRotation(p, ang); t4.SetScale(p, s);
      t5.SetTransformation(a, c); t6.SetTransformation(a); t7.SetTranslation(v); t8.SetTranslation(p, q);
      return vals(t1, t2, t3, t4, t5, t6, t7, t8);
    });
    gp_Trsf2d t = trsf2d(r), u = trsf2d(r);
    w("trsf2d_parts", vals(t), [&] {
      return vals(t.VectorialPart(), t.RotationPart(), b(t.IsNegative()), t.Value(1, 1), t.Value(1, 2), t.Value(1, 3), t.Value(2, 1), t.Value(2, 2), t.Value(2, 3));
    });
    double ri = (double)(i % 4), ci = (double)((i / 4) % 5);
    w("trsf2d_value", vals(t, ri, ci), [&] { return vals(t.Value((int)ri, (int)ci)); });
    w("trsf2d_inverted", vals(t), [&] { return vals(t.Inverted()); });
    w("trsf2d_multiplied", vals(t, u), [&] { gp_Trsf2d pm = t; pm.PreMultiply(u); return vals(t.Multiplied(u), pm); });
    for (int k : {-3, -2, -1, 0, 1, 2, 3, 5, 8}) w("trsf2d_powered", vals(t, (double)k), [&] { return vals(t.Powered(k)); });
    gp_XY x = xy(r);
    w("trsf2d_transforms", vals(t, x), [&] { gp_XY y = x; t.Transforms(y); double a1 = x.X(), a2 = x.Y(); t.Transforms(a1, a2); return vals(y, a1, a2); });
    gp_Vec2d tv = (i % 4 == 0) ? gp_Vec2d(0, 0) : (i % 4 == 1 ? gp_Vec2d(1e-320, 0) : vec2d(r));
    w("trsf2d_set_translation_part", vals(t, tv), [&] { gp_Trsf2d y = t; y.SetTranslationPart(tv); return vals(y); });
    static const double sfs[] = {1.0, -1.0, 2.5, -0.5, 0.0};
    double sf = sfs[i % 5];
    w("trsf2d_set_scale_factor", vals(t, sf), [&] { gp_Trsf2d y = t; y.SetScaleFactor(sf); return vals(y); });
    gp_Trsf t3 = trsf(r);
    w("trsf2d_from_trsf", vals(t3), [&] { return vals(gp_Trsf2d(t3)); });
    w("trsf_from_trsf2d", vals(t), [&] { return vals(gp_Trsf(t)); });
    double a11 = coord(r), a12 = coord(r), a13 = coord(r), a21 = coord(r), a22 = coord(r), a23 = coord(r);
    if (i % 5 == 0) { double c0 = r.uniform(-1, 1); a11 = c0 * 3; a12 = -std::sqrt(1 - c0 * c0) * 3; a21 = -a12; a22 = a11; }
    w("trsf2d_set_values", vals(a11, a12, a13, a21, a22, a23), [&] { gp_Trsf2d y; y.SetValues(a11, a12, a13, a21, a22, a23); return vals(y); });
  }

  // gp_GTrsf2d
  for (int i = 0; i < N; ++i) {
    GIn g = gtrsf2d(r), h = gtrsf2d(r);
    gp_Ax2d a = ax2d(r);
    double ratio = (i % 6 == 0) ? 0.0 : r.uniform(-3, 3);
    w("gtrsf2d_set_affinity", vals(a, ratio), [&] { gp_GTrsf2d y; y.SetAffinity(a, ratio); return vals(y); });
    w("gtrsf2d_parts", g.a, [&] { return vals(b(g.g.IsNegative()), b(g.g.IsSingular()), g.g.Value(1, 3), g.g.Value(2, 3)); });
    w("gtrsf2d_trsf2d", g.a, [&] { return vals(g.g.Trsf2d()); });
    w("gtrsf2d_inverted", g.a, [&] { return vals(g.g.Inverted()); });
    w("gtrsf2d_multiplied", cat(g.a, h.a), [&] { return vals(g.g.Multiplied(h.g)); });
    w("gtrsf2d_pre_multiply", cat(g.a, h.a), [&] { gp_GTrsf2d y = g.g; y.PreMultiply(h.g); return vals(y); });
    for (int k : {-3, -2, -1, 0, 1, 2, 3, 5}) w("gtrsf2d_powered", cat(g.a, vals((double)k)), [&] { return vals(g.g.Powered(k)); });
    gp_XY x = xy(r);
    w("gtrsf2d_transforms", cat(g.a, vals(x)), [&] { double a1 = x.X(), a2 = x.Y(); g.g.Transforms(a1, a2); return vals(g.g.Transformed(x), a1, a2); });
    w("gtrsf2d_set_translation_part", cat(g.a, vals(x)), [&] { gp_GTrsf2d y = g.g; y.SetTranslationPart(x); return vals(y); });
    double ri = (double)(i % 4), ci = (double)((i / 4) % 5), val = coord(r);
    w("gtrsf2d_set_value", cat(g.a, vals(ri, ci, val)), [&] { gp_GTrsf2d y = g.g; y.SetValue((int)ri, (int)ci, val); return vals(y, g.g.Value((int)ri, (int)ci)); });
    gp_Mat2d m = mat2d(r);
    gp_Trsf2d t = trsf2d(r);
    w("gtrsf2d_set_parts", cat(g.a, vals(m, t)), [&] { gp_GTrsf2d y = g.g, z = g.g; y.SetVectorialPart(m); z.SetTrsf2d(t); return vals(y, z); });
  }

  // gp_Lin2d
  for (int i = 0; i < N; ++i) {
    double A = coord(r), B = coord(r), C = coord(r);
    if (i % 9 == 0) A = 0.0;
    w("lin2d_from_coefficients", vals(A, B, C), [&] { return vals(gp_Lin2d(A, B, C)); });
    gp_Lin2d l(ax2d(r)), m(ax2d(r));
    if (i % 5 == 0) m = gp_Lin2d(pnt2d(r), l.Direction());
    if (i % 5 == 1) m = gp_Lin2d(pnt2d(r), l.Direction().Reversed());
    gp_Pnt2d p = pnt2d(r), q = pnt2d(r);
    gp_Ax2d a = ax2d(r);
    gp_Trsf2d t = trsf2d(r);
    gp_Vec2d v = vec2d(r);
    double ang = angle(r), s = coord(r);
    w("lin2d_ops", vals(l, m, p), [&] {
      double ca, cb, cc;
      l.Coefficients(ca, cb, cc);
      return vals(ca, cb, cc, l.Distance(p), l.SquareDistance(p), l.Distance(m), l.SquareDistance(m), b(l.Contains(p, 1.0)),
                  l.Angle(m), l.Normal(p), l.Reversed());
    });
    w("lin2d_moved", vals(l, p, q, a, ang, s, v), [&] {
      gp_Lin2d l2 = l; l2.Translate(p, q);
      return vals(l.Mirrored(p), l.Mirrored(a), l.Rotated(p, ang), l.Scaled(p, s), l.Translated(v), l.Translated(p, q), l2);
    });
    w("lin2d_transformed", vals(l, t), [&] { return vals(l.Transformed(t)); });
  }

  // Conics: shared motion ops on any conic C (Mirror, Rotate, Scale, Transform, Translate, Reverse).
  auto moves = [&](const char *name, auto c, const V &ca, Rng &rr) {
    gp_Pnt2d p = pnt2d(rr), q = pnt2d(rr);
    gp_Ax2d a = ax2d(rr);
    gp_Trsf2d t = trsf2d(rr);
    gp_Vec2d v = vec2d(rr);
    double ang = angle(rr), s = coord(rr);
    w(std::string(name) + "_moved", cat(ca, vals(p, q, a, ang, s, v)), [&] {
      return vals(c.Mirrored(p), c.Mirrored(a), c.Rotated(p, ang), c.Scaled(p, s), c.Translated(v), c.Translated(p, q), c.Reversed());
    });
    w(std::string(name) + "_transformed", cat(ca, vals(t)), [&] { auto d = c; d.Transform(t); return vals(c.Transformed(t), d); });
  };

  // gp_Circ2d
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a = ax2d(r);
    gp_Ax22d a2 = ax22d(r);
    double rad = (i % 10 == 0) ? -1.0 : radius(r), sense = b(i % 2 == 0);
    w("circ2d_new", vals(a, rad, sense), [&] { return vals(gp_Circ2d(a, rad, sense != 0.0)); });
    w("circ2d_new_ax22d", vals(a2, rad), [&] { return vals(gp_Circ2d(a2, rad)); });
    if (rad < 0) continue;
    gp_Circ2d c(a2, rad);
    V ca = vals(c);
    gp_Pnt2d p = pnt2d(r);
    gp_Ax2d x = ax2d(r);
    w("circ2d_ops", cat(ca, vals(p)), [&] {
      double A, B, C, D, E, F;
      c.Coefficients(A, B, C, D, E, F);
      return vals(A, B, C, D, E, F, c.Distance(p), c.SquareDistance(p), b(c.Contains(p, 1.0)), c.Area(), c.Length(), b(c.IsDirect()), c.XAxis(), c.YAxis());
    });
    w("circ2d_set", cat(ca, vals(x)), [&] { gp_Circ2d c1 = c, c2 = c; c1.SetXAxis(x); c2.SetYAxis(x); return vals(c1, c2); });
    double nr = (i % 4 == 0) ? -2.0 : radius(r);
    w("circ2d_set_radius", cat(ca, vals(nr)), [&] { gp_Circ2d c1 = c; c1.SetRadius(nr); return vals(c1); });
    moves("circ2d", c, ca, r);
  }

  // gp_Elips2d
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a = ax2d(r);
    gp_Ax22d a2 = ax22d(r);
    double ma = radius(r), mi = radius(r), sense = b(i % 2 == 0);
    if (i % 8 == 0) mi = ma;
    if (i % 8 == 1) mi = 0.0;
    if (i % 8 == 2) { ma = 0.0; mi = 0.0; }
    if (i % 8 == 3) std::swap(ma, mi);
    w("elips2d_new", vals(a, ma, mi, sense), [&] { return vals(gp_Elips2d(a, ma, mi, sense != 0.0)); });
    w("elips2d_new_ax22d", vals(a2, ma, mi), [&] { return vals(gp_Elips2d(a2, ma, mi)); });
    if (mi < 0 || ma < mi) continue;
    gp_Elips2d e(a2, ma, mi);
    V ea = vals(e);
    w("elips2d_ops", ea, [&] {
      double A, B, C, D, E, F;
      e.Coefficients(A, B, C, D, E, F);
      return vals(A, B, C, D, E, F, e.Eccentricity(), e.Focal(), e.Focus1(), e.Focus2(), e.Parameter(), e.Area(), b(e.IsDirect()), e.XAxis(), e.YAxis());
    });
    w("elips2d_directrix", ea, [&] { return vals(e.Directrix1(), e.Directrix2()); });
    double nr = (i % 3 == 0) ? -1.0 : radius(r);
    w("elips2d_set_radius", cat(ea, vals(nr)), [&] { gp_Elips2d e1 = e; e1.SetMajorRadius(nr); return vals(e1); });
    w("elips2d_set_minor", cat(ea, vals(nr)), [&] { gp_Elips2d e1 = e; e1.SetMinorRadius(nr); return vals(e1); });
    gp_Ax2d x = ax2d(r);
    w("elips2d_set", cat(ea, vals(x)), [&] { gp_Elips2d c1 = e, c2 = e; c1.SetXAxis(x); c2.SetYAxis(x); return vals(c1, c2); });
    moves("elips2d", e, ea, r);
  }

  // gp_Hypr2d
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a = ax2d(r);
    gp_Ax22d a2 = ax22d(r);
    double ma = radius(r), mi = radius(r), sense = b(i % 2 == 0);
    if (i % 8 == 0) mi = ma;
    if (i % 8 == 1) mi = 0.0;
    if (i % 8 == 2) ma = 0.0;
    if (i % 8 == 3) mi = -1.0;
    if (i % 8 == 4) ma = 1e-310;
    w("hypr2d_new", vals(a, ma, mi, sense), [&] { return vals(gp_Hypr2d(a, ma, mi, sense != 0.0)); });
    w("hypr2d_new_ax22d", vals(a2, ma, mi), [&] { return vals(gp_Hypr2d(a2, ma, mi)); });
    if (mi < 0 || ma < 0) continue;
    gp_Hypr2d h(a2, ma, mi);
    V ha = vals(h);
    w("hypr2d_ops", ha, [&] {
      double A, B, C, D, E, F;
      h.Coefficients(A, B, C, D, E, F);
      return vals(A, B, C, D, E, F, h.Focal(), h.Focus1(), h.Focus2(), b(h.IsDirect()), h.XAxis(), h.YAxis(),
                  h.ConjugateBranch1(), h.ConjugateBranch2(), h.OtherBranch());
    });
    w("hypr2d_eccentricity", ha, [&] { return vals(h.Eccentricity(), h.Parameter()); });
    w("hypr2d_asymptote1", ha, [&] { return vals(h.Asymptote1()); });
    w("hypr2d_asymptote2", ha, [&] { return vals(h.Asymptote2()); });
    w("hypr2d_directrix", ha, [&] { return vals(h.Directrix1(), h.Directrix2()); });
    double nr = (i % 3 == 0) ? -1.0 : radius(r);
    w("hypr2d_set_radius", cat(ha, vals(nr)), [&] { gp_Hypr2d e1 = h; e1.SetMajorRadius(nr); return vals(e1); });
    w("hypr2d_set_minor", cat(ha, vals(nr)), [&] { gp_Hypr2d e1 = h; e1.SetMinorRadius(nr); return vals(e1); });
    gp_Ax2d x = ax2d(r);
    w("hypr2d_set", cat(ha, vals(x)), [&] { gp_Hypr2d c1 = h, c2 = h; c1.SetXAxis(x); c2.SetYAxis(x); return vals(c1, c2); });
    moves("hypr2d", h, ha, r);
  }

  // gp_Parab2d
  for (int i = 0; i < N; ++i) {
    gp_Ax2d a = ax2d(r);
    gp_Ax22d a2 = ax22d(r);
    double f = (i % 10 == 0) ? -1.0 : radius(r), sense = b(i % 2 == 0);
    w("parab2d_new", vals(a, f, sense), [&] { return vals(gp_Parab2d(a, f, sense != 0.0)); });
    w("parab2d_new_ax22d", vals(a2, f), [&] { return vals(gp_Parab2d(a2, f)); });
    gp_Ax2d d = ax2d(r);
    gp_Pnt2d fo = pnt2d(r);
    if (i % 6 == 0) fo = d.Location().Translated(gp_Vec2d(d.Direction()).Multiplied(coord(r)));
    w("parab2d_from_directrix", vals(d, fo, sense), [&] { return vals(gp_Parab2d(d, fo, sense != 0.0)); });
    if (f < 0) continue;
    gp_Parab2d pa(a2, f);
    V pv = vals(pa);
    w("parab2d_ops", pv, [&] {
      double A, B, C, D, E, F;
      pa.Coefficients(A, B, C, D, E, F);
      return vals(A, B, C, D, E, F, pa.Directrix(), pa.Focus(), pa.Parameter(), pa.MirrorAxis(), b(pa.IsDirect()));
    });
    double nf = (i % 3 == 0) ? -1.0 : radius(r);
    w("parab2d_set_focal", cat(pv, vals(nf)), [&] { gp_Parab2d e1 = pa; e1.SetFocal(nf); return vals(e1); });
    gp_Ax2d x = ax2d(r);
    w("parab2d_set", cat(pv, vals(x)), [&] { gp_Parab2d c1 = pa; c1.SetMirrorAxis(x); return vals(c1); });
    moves("parab2d", pa, pv, r);
  }
  return 0;
}
