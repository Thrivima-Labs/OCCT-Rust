// Oracle for occt-gp: gp_GTrsf, gp_Quaternion, gp_EulerSequence, gp_QuaternionSLerp/NLerp, gp_TrsfNLerp and the
// quaternion forms of gp_Trsf.
// A gp_GTrsf input is written as kind (0: from a gp_Trsf, 14 values follow; 1: gp_GTrsf(M, V), 9 + 3 values and two
// zeros); an output as Form, VectorialPart, TranslationPart, then Value(i, j) for the 3x3 part.
// A quaternion is X, Y, Z, W.
#include "gp_common.hxx"
#include <gp_GTrsf.hxx>
#include <gp_Quaternion.hxx>
#include <gp_QuaternionNLerp.hxx>
#include <gp_QuaternionSLerp.hxx>
#include <gp_TrsfNLerp.hxx>

using gpo::V;
inline void put(V &v, const gp_Quaternion &q) { v.push_back(q.X()); v.push_back(q.Y()); v.push_back(q.Z()); v.push_back(q.W()); }
inline void put(V &v, const gp_GTrsf &g) {
  v.push_back((double)g.Form());
  gpo::put(v, g.VectorialPart());
  gpo::put(v, g.TranslationPart());
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j) v.push_back(g.Value(i, j));
}
using namespace gpo;

struct GIn {
  gp_GTrsf g;
  V a;
};
static GIn gtrsf(Rng &r) {
  GIn o;
  if (r.next() % 2 == 0) {
    gp_Trsf t = trsf(r);
    o.g = gp_GTrsf(t);
    o.a = vals(0.0, t);
  } else {
    gp_Mat m;
    for (int i = 1; i <= 3; ++i)
      for (int j = 1; j <= 3; ++j) m(i, j) = r.uniform(-2, 2);
    if (r.next() % 4 == 0) m = gp_Trsf(trsf(r)).HVectorialPart() * r.uniform(0.5, 2);  // near-orthogonal
    gp_XYZ v = xyz(r);
    o.g = gp_GTrsf(m, v);
    o.a = vals(1.0, m, v, 0.0, 0.0);
  }
  return o;
}
static V cat(V a, const V &b) { a.insert(a.end(), b.begin(), b.end()); return a; }

static gp_Quaternion quat(Rng &r) {
  switch (r.next() % 8) {
    case 0: return gp_Quaternion();
    case 1: return gp_Quaternion(0, 0, 0, 0);
    case 2: return gp_Quaternion(r.uniform(-1e-200, 1e-200), 0, r.uniform(-1e-200, 1e-200), 0);
    case 3: { gp_Quaternion q(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)); return q.Normalized(); }
    default: return gp_Quaternion(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3));
  }
}
static gp_Mat rotmat(Rng &r) {
  switch (r.next() % 4) {
    case 0: { gp_Trsf t; t.SetRotation(ax1(r), angle(r)); return t.VectorialPart(); }
    case 1: { gp_Ax3 a = ax3(r); return gp_Mat(a.XDirection().XYZ(), a.YDirection().XYZ(), a.Direction().XYZ()); }
    case 2: { gp_Trsf t; t.SetRotation(gp_Ax1(gp::Origin(), dir(r)), M_PI + r.uniform(-1e-3, 1e-3)); return t.VectorialPart(); }
    default: { gp_Quaternion q(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)); return q.GetMatrix(); }
  }
}

int main() {
  Writer w("gp_quat");
  Rng r(0x9a7e5u);
  const int N = 80;
  auto b = [](bool x) { return x ? 1.0 : 0.0; };

  for (int i = 0; i < N; ++i) {
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    double ratio = (i % 7 == 0) ? 0.0 : r.uniform(-3, 3);
    w("gtrsf_affinity", vals(a1, a2, ratio), [&] {
      gp_GTrsf g1, g2;
      g1.SetAffinity(a1, ratio);
      g2.SetAffinity(a2, ratio);
      return vals(g1, g2);
    });
    GIn g = gtrsf(r), h = gtrsf(r);
    int row = 1 + (int)(r.next() % 3), col = 1 + (int)(r.next() % 4);
    if (i % 13 == 0) col = 5;
    if (i % 17 == 0) row = 0;
    double v = coord(r);
    w("gtrsf_set_value", cat(g.a, vals((double)row, (double)col, v)), [&] { gp_GTrsf x = g.g; x.SetValue(row, col, v); return vals(x); });
    gp_XYZ c = xyz(r);
    w("gtrsf_set_translation_part", cat(g.a, vals(c)), [&] { gp_GTrsf x = g.g; x.SetTranslationPart(c); return vals(x); });
    w("gtrsf_set_vectorial_part", cat(g.a, vals(h.g.VectorialPart())), [&] { gp_GTrsf x = g.g; x.SetVectorialPart(h.g.VectorialPart()); return vals(x); });
    w("gtrsf_set_form", g.a, [&] { gp_GTrsf x = g.g; x.SetForm(); return vals(x); });
    w("gtrsf_props", g.a, [&] { return vals(g.g, b(g.g.IsNegative()), b(g.g.IsSingular())); });
    w("gtrsf_trsf", g.a, [&] { return vals(g.g.Trsf()); });
    w("gtrsf_invert", g.a, [&] { return vals(g.g.Inverted()); });
    w("gtrsf_multiply", cat(g.a, h.a), [&] {
      gp_GTrsf x = g.g;
      x.PreMultiply(h.g);
      return vals(g.g.Multiplied(h.g), x);
    });
    int n = (int)(r.next() % 11) - 5;
    w("gtrsf_power", cat(g.a, vals((double)n)), [&] { return vals(g.g.Powered(n)); });
    w("gtrsf_transforms", cat(g.a, vals(c)), [&] {
      gp_XYZ p = c;
      g.g.Transforms(p);
      double x = c.X(), y = c.Y(), z = c.Z();
      g.g.Transforms(x, y, z);
      return vals(p, x, y, z);
    });
  }

  for (int i = 0; i < N; ++i) {
    gp_Vec v1 = vec(r), v2 = vec(r), v3 = vec(r);
    if (i % 5 == 0) v2 = v1.Reversed() * r.uniform(0.1, 3);
    if (i % 5 == 1) v2 = v1 * r.uniform(0.1, 3);
    if (i % 11 == 0) v1 = gp_Vec(0, 0, 0);
    if (i % 13 == 0) v3 = gp_Vec(0, 0, 0);
    w("quat_from_vectors", vals(v1, v2, v3), [&] { return vals(gp_Quaternion(v1, v2), gp_Quaternion(v1, v2, v3)); });
    double ang = angle(r);
    w("quat_axis_angle", vals(v3, ang), [&] { return vals(gp_Quaternion(v3, ang)); });
    gp_Quaternion q = quat(r), p = quat(r);
    w("quat_get_vector_and_angle", vals(q), [&] { gp_Vec a; double t; q.GetVectorAndAngle(a, t); return vals(a, t, q.GetRotationAngle()); });
    gp_Mat m = rotmat(r);
    w("quat_set_matrix", vals(m), [&] { return vals(gp_Quaternion(m)); });
    w("quat_get_matrix", vals(q), [&] { return vals(q.GetMatrix()); });
    double t = (i % 9 == 0) ? 0.0 : (i % 9 == 1) ? 1.0 : r.uniform(-0.5, 1.5);
    gp_Vec u = vec(r);
    w("quat_misc", vals(q, p, u), [&] {
      gp_Quaternion s = q;
      s.StabilizeLength();
      return vals(q.Normalized(), q.Inverted(), q.Reversed(), q.Negated(), q.Multiplied(p), q.Added(p), q.Subtracted(p), q.Scaled(2.5),
                  q.Dot(p), q.Norm(), q.SquareNorm(), b(q.IsEqual(p)), b(q.IsEqual(q)), q.Multiply(u), s);
    });
    w("quat_slerp", vals(q, p, t), [&] { return vals(gp_QuaternionSLerp::Interpolate(q, p, t), gp_QuaternionNLerp::Interpolate(q, p, t)); });
    for (int o = 0; o < 26; ++o) {
      double a = angle(r), bb = angle(r), c = angle(r);
      if (o % 4 == 0) bb = (o % 8 == 0) ? 0.0 : M_PI / 2;
      w("quat_euler_set", vals((double)o, a, bb, c), [&] { gp_Quaternion x; x.SetEulerAngles((gp_EulerSequence)o, a, bb, c); return vals(x); });
      gp_Quaternion e = (o % 3 == 0) ? quat(r) : gp_Quaternion(m);
      w("quat_euler_get", vals(e, (double)o), [&] { double x, y, z; e.GetEulerAngles((gp_EulerSequence)o, x, y, z); return vals(x, y, z); });
    }
    gp_Trsf tr = trsf(r), tr2 = trsf(r);
    w("trsf_quat", vals(tr, q, u), [&] {
      gp_Trsf a, c, d = tr;
      a.SetRotation(q);
      c.SetTransformation(q, u);
      d.SetRotationPart(q);
      gp_XYZ ax;
      double an;
      tr.GetRotation(ax, an);
      return vals(a, c, d, tr.GetRotation(), ax, an);
    });
    w("trsf_nlerp", vals(tr, tr2, t), [&] { NCollection_Lerp<gp_Trsf> l(tr, tr2); gp_Trsf x; l.Interpolate(t, x); return vals(x); });
  }
  return 0;
}
