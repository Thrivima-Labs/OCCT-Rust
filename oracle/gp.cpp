// Oracle for occt-gp, 3D core: gp_XYZ, gp_Mat, gp_Pnt, gp_Vec, gp_Dir, gp_Ax1, gp_Ax2, gp_Ax3, gp_Trsf.
// Every case: {"op": name, "a": flattened inputs, "r": flattened OCCT outputs} or "e":1 when OCCT threw.
// Layouts are in gp_common.hxx (Ax2/Ax3 = loc, dir, xdir, ydir; Trsf = scale, form, matrix, loc).
#include "gp_common.hxx"

using namespace gpo;

int main() {
  Writer w("gp");
  Rng r(0x6770u);
  const int N = 60;
  auto b = [](bool x) { return x ? 1.0 : 0.0; };

  // gp_XYZ
  for (int i = 0; i < N; ++i) {
    gp_XYZ a = xyz(r), c = xyz(r), d = xyz(r);
    gp_Mat m(xyz(r), xyz(r), xyz(r));
    w("xyz_crossed", vals(a, c), [&] { return vals(a.Crossed(c)); });
    w("xyz_cross_magnitude", vals(a, c), [&] { return vals(a.CrossMagnitude(c), a.CrossSquareMagnitude(c)); });
    w("xyz_cross_crossed", vals(a, c, d), [&] { return vals(a.CrossCrossed(c, d)); });
    w("xyz_dot_cross", vals(a, c, d), [&] { return vals(a.DotCross(c, d), a.Dot(c)); });
    w("xyz_modulus", vals(a), [&] { return vals(a.Modulus(), a.SquareModulus()); });
    w("xyz_multiplied_mat", vals(a, m), [&] { return vals(a.Multiplied(m)); });
    double k1 = coord(r), k2 = coord(r), k3 = coord(r);
    w("xyz_linear_form", vals(k1, a, k2, c, k3, d), [&] {
      gp_XYZ x1, x2, x3, x4, x5, x6;
      x1.SetLinearForm(k1, a, k2, c, k3, d, a);
      x2.SetLinearForm(k1, a, k2, c, k3, d);
      x3.SetLinearForm(k1, a, k2, c, d);
      x4.SetLinearForm(k1, a, k2, c);
      x5.SetLinearForm(k1, a, c);
      x6.SetLinearForm(a, c);
      return vals(x1, x2, x3, x4, x5, x6);
    });
  }
  for (double s : {1.0, 1e-300, 1e-308, 2.3e-308, 0.0, 1e300}) {
    gp_XYZ a(s, 0, 0), c(s, s, s);
    w("xyz_normalized", vals(a), [&] { return vals(a.Normalized()); });
    w("xyz_normalized", vals(c), [&] { return vals(c.Normalized()); });
  }
  for (int i = 0; i < N; ++i) { gp_XYZ a = xyz(r); w("xyz_normalized", vals(a), [&] { return vals(a.Normalized()); }); }

  // gp_Mat
  for (int i = 0; i < N; ++i) {
    gp_Mat m(xyz(r), xyz(r), xyz(r)), n(xyz(r), xyz(r), xyz(r));
    w("mat_determinant", vals(m), [&] { return vals(m.Determinant(), b(m.IsSingular())); });
    w("mat_inverted", vals(m), [&] { return vals(m.Inverted()); });
    w("mat_multiplied", vals(m, n), [&] { gp_Mat p = m; p.PreMultiply(n); return vals(m.Multiplied(n), p, m.Added(n), m.Subtracted(n)); });
    w("mat_transposed", vals(m), [&] { return vals(m.Transposed(), m.Multiplied(2.5)); });
    double ang = angle(r);
    gp_XYZ ax = xyz(r);
    w("mat_set_rotation", vals(ax, ang), [&] { gp_Mat q; q.SetRotation(ax, ang); return vals(q); });
    w("mat_set_cross_dot", vals(ax), [&] { gp_Mat q, p; q.SetCross(ax); p.SetDot(ax); return vals(q, p); });
    double s = (i % 6 == 0) ? 0.0 : coord(r);
    w("mat_divided", vals(m, s), [&] { return vals(m.Divided(s)); });
    gp_Mat rot; rot.SetRotation(dir(r).XYZ(), angle(r));
    for (int k : {-3, -2, -1, 0, 1, 2, 3, 5, 8}) {
      const gp_Mat &src = (i % 2) ? rot : m;
      w("mat_powered", vals(src, (double)k), [&] { return vals(src.Powered(k)); });
    }
  }
  {
    gp_Mat z(0, 0, 0, 0, 0, 0, 0, 0, 0);
    w("mat_determinant", vals(z), [&] { return vals(z.Determinant(), b(z.IsSingular())); });
  }

  // gp_Pnt
  for (int i = 0; i < N; ++i) {
    gp_Pnt p = pnt(r), q = pnt(r);
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    gp_Vec v = vec(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r), s = coord(r);
    w("pnt_distance", vals(p, q), [&] { return vals(p.Distance(q), p.SquareDistance(q)); });
    w("pnt_mirrored", vals(p, q), [&] { return vals(p.Mirrored(q)); });
    w("pnt_mirrored_ax1", vals(p, a1), [&] { return vals(p.Mirrored(a1)); });
    w("pnt_mirrored_ax2", vals(p, a2), [&] { return vals(p.Mirrored(a2)); });
    w("pnt_rotated", vals(p, a1, ang), [&] { return vals(p.Rotated(a1, ang)); });
    w("pnt_scaled", vals(p, q, s), [&] { return vals(p.Scaled(q, s)); });
    w("pnt_transformed", vals(p, t), [&] { return vals(p.Transformed(t)); });
    w("pnt_translated", vals(p, v, q), [&] { return vals(p.Translated(v), p.Translated(q, gp_Pnt(v.XYZ()))); });
    double al = coord(r), be = coord(r);
    w("pnt_bary_center", vals(p, al, q, be), [&] { gp_Pnt c = p; c.BaryCenter(al, q, be); return vals(c); });
  }

  // gp_Vec
  for (int i = 0; i < N; ++i) {
    gp_Vec u = vec(r), v = vec(r), vr = vec(r);
    if (i % 10 == 0) u = gp_Vec(0, 0, 0);
    if (i % 10 == 1) v = gp_Vec(1e-310, 0, 0);
    if (i % 10 == 2) v = u.Multiplied(-3.0);
    if (i % 10 == 3) v = u.Multiplied(7.0);
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r);
    w("vec_angle", vals(u, v), [&] { return vals(u.Angle(v)); });
    w("vec_angle_with_ref", vals(u, v, vr), [&] { return vals(u.AngleWithRef(v, vr)); });
    w("vec_predicates", vals(u, v), [&] { return vals(b(u.IsParallel(v, 1e-6)), b(u.IsOpposite(v, 1e-6)), b(u.IsNormal(v, 1e-6))); });
    w("vec_is_equal", vals(u, v), [&] { return vals(b(u.IsEqual(v, 1e-3, 1e-6)), b(u.IsEqual(u, 1e-3, 1e-6))); });
    w("vec_mirrored", vals(u, v), [&] { return vals(u.Mirrored(v)); });
    w("vec_mirrored_ax1", vals(u, a1), [&] { return vals(u.Mirrored(a1)); });
    w("vec_mirrored_ax2", vals(u, a2), [&] { return vals(u.Mirrored(a2)); });
    w("vec_rotated", vals(u, a1, ang), [&] { return vals(u.Rotated(a1, ang)); });
    w("vec_transformed", vals(u, t), [&] { return vals(u.Transformed(t)); });
    w("vec_normalized", vals(u), [&] { return vals(u.Normalized()); });
    w("vec_cross", vals(u, v, vr), [&] { return vals(u.Crossed(v), u.CrossCrossed(v, vr), u.CrossMagnitude(v), u.DotCross(v, vr)); });
  }

  // gp_Dir
  for (int i = 0; i < N; ++i) {
    gp_XYZ c = xyz(r);
    if (i % 12 == 0) c = gp_XYZ(0, 0, 0);
    if (i % 12 == 1) c = gp_XYZ(1e-160, 0, 0);
    if (i % 12 == 2) c = gp_XYZ(1e-150, 1e-150, 0);
    if (i % 12 == 3) c = gp_XYZ(1 + 1e-17, 0, 0);
    w("dir_new", vals(c), [&] { return vals(gp_Dir(c)); });
    gp_Dir d = dir(r), e = dir(r), f = dir(r);
    if (i % 8 == 0) e = d;
    if (i % 8 == 1) e = d.Reversed();
    if (i % 8 == 2) e = gp_Dir(d.XYZ() + gp_XYZ(1e-9, -1e-9, 1e-9));
    if (i % 8 == 3) e = gp_Dir(-d.X() + 1e-12, -d.Y(), -d.Z());
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r);
    w("dir_angle", vals(d, e, f), [&] { return vals(d.Angle(e), d.AngleWithRef(e, f)); });
    w("dir_predicates", vals(d, e), [&] { return vals(b(d.IsParallel(e, 1e-6)), b(d.IsOpposite(e, 1e-6)), b(d.IsNormal(e, 1e-6)), b(d.IsEqual(e, 1e-6))); });
    w("dir_crossed", vals(d, e), [&] { return vals(d.Crossed(e)); });
    w("dir_cross_crossed", vals(d, e, f), [&] { return vals(d.CrossCrossed(e, f), d.DotCross(e, f)); });
    w("dir_mirrored", vals(d, e), [&] { return vals(d.Mirrored(e)); });
    w("dir_mirrored_ax1", vals(d, a1), [&] { return vals(d.Mirrored(a1)); });
    w("dir_mirrored_ax2", vals(d, a2), [&] { return vals(d.Mirrored(a2)); });
    w("dir_rotated", vals(d, a1, ang), [&] { return vals(d.Rotated(a1, ang)); });
    w("dir_transformed", vals(d, t), [&] { return vals(d.Transformed(t)); });
  }

  // gp_Ax1
  for (int i = 0; i < N; ++i) {
    gp_Ax1 a = ax1(r), c = ax1(r);
    if (i % 4 == 0) c = gp_Ax1(a.Location().Translated(gp_Vec(a.Direction()).Multiplied(coord(r))), a.Direction());
    gp_Pnt p = pnt(r);
    gp_Ax2 a2 = ax2(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r), s = coord(r);
    w("ax1_is_coaxial", vals(a, c), [&] { return vals(b(a.IsCoaxial(c, 1e-6, 1e-6)), a.Angle(c)); });
    w("ax1_mirrored", vals(a, p, c, a2), [&] { return vals(a.Mirrored(p), a.Mirrored(c), a.Mirrored(a2)); });
    w("ax1_rotated", vals(a, c, ang), [&] { return vals(a.Rotated(c, ang)); });
    w("ax1_scaled", vals(a, p, s), [&] { return vals(a.Scaled(p, s)); });
    w("ax1_transformed", vals(a, t), [&] { return vals(a.Transformed(t)); });
  }

  // gp_Ax2
  for (int i = 0; i < N; ++i) {
    gp_Pnt p = pnt(r);
    gp_Dir n = dir(r), vx = dir(r);
    if (i % 10 == 0) vx = n;
    if (i % 10 == 1) vx = n.Reversed();
    w("ax2_new", vals(p, n, vx), [&] { return vals(gp_Ax2(p, n, vx)); });
    w("ax2_new_pv", vals(p, n), [&] { return vals(gp_Ax2(p, n)); });
    gp_Ax2 a = ax2(r), c = ax2(r);
    gp_Dir d = dir(r);
    if (i % 6 == 0) d = a.XDirection();
    if (i % 6 == 1) d = a.XDirection().Reversed();
    if (i % 6 == 2) d = a.Direction();
    w("ax2_set_direction", vals(a, d), [&] { gp_Ax2 x = a; x.SetDirection(d); return vals(x); });
    w("ax2_set_x_direction", vals(a, d), [&] { gp_Ax2 x = a; x.SetXDirection(d); return vals(x); });
    w("ax2_set_y_direction", vals(a, d), [&] { gp_Ax2 x = a; x.SetYDirection(d); return vals(x); });
    gp_Ax1 a1(pnt(r), d);
    w("ax2_set_axis", vals(a, a1), [&] { gp_Ax2 x = a; x.SetAxis(a1); return vals(x); });
    gp_Pnt q = pnt(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r), s = coord(r);
    w("ax2_mirrored", vals(a, q, a1, c), [&] { return vals(a.Mirrored(q), a.Mirrored(a1), a.Mirrored(c)); });
    w("ax2_rotated", vals(a, a1, ang), [&] { return vals(a.Rotated(a1, ang)); });
    w("ax2_scaled", vals(a, q, s), [&] { return vals(a.Scaled(q, s)); });
    w("ax2_transformed", vals(a, t), [&] { return vals(a.Transformed(t)); });
    if (i % 3 == 0) c.SetLocation(a.Location().Translated(gp_Vec(a.XDirection()).Multiplied(coord(r))));
    w("ax2_is_coplanar", vals(a, c, a1), [&] { return vals(b(a.IsCoplanar(c, 1e-6, 1e-6)), b(a.IsCoplanar(a1, 1e-6, 1e-6))); });
  }

  // gp_Ax3
  for (int i = 0; i < N; ++i) {
    gp_Pnt p = pnt(r);
    gp_Dir n = dir(r), vx = dir(r);
    if (i % 10 == 0) vx = n;
    w("ax3_new", vals(p, n, vx), [&] { return vals(gp_Ax3(p, n, vx)); });
    w("ax3_new_pv", vals(p, n), [&] { return vals(gp_Ax3(p, n)); });
    gp_Ax3 a = ax3(r), c = ax3(r);
    gp_Dir d = dir(r);
    if (i % 6 == 0) d = a.XDirection();
    if (i % 6 == 1) d = a.XDirection().Reversed();
    if (i % 6 == 2) d = a.Direction();
    if (i % 6 == 3) d = a.YDirection().Reversed();
    w("ax3_set_direction", vals(a, d), [&] { gp_Ax3 x = a; x.SetDirection(d); return vals(x); });
    w("ax3_set_x_direction", vals(a, d), [&] { gp_Ax3 x = a; x.SetXDirection(d); return vals(x); });
    w("ax3_set_y_direction", vals(a, d), [&] { gp_Ax3 x = a; x.SetYDirection(d); return vals(x); });
    gp_Ax1 a1(pnt(r), d);
    w("ax3_set_axis", vals(a, a1), [&] { gp_Ax3 x = a; x.SetAxis(a1); return vals(x); });
    w("ax3_direct_ax2", vals(a), [&] { return vals(b(a.Direct()), a.Ax2()); });
    gp_Ax2 a2 = ax2(r);
    gp_Pnt q = pnt(r);
    gp_Trsf t = trsf(r);
    double ang = angle(r), s = coord(r);
    w("ax3_mirrored", vals(a, q, a1, a2), [&] { return vals(a.Mirrored(q), a.Mirrored(a1), a.Mirrored(a2)); });
    w("ax3_rotated", vals(a, a1, ang), [&] { return vals(a.Rotated(a1, ang)); });
    w("ax3_scaled", vals(a, q, s), [&] { return vals(a.Scaled(q, s)); });
    w("ax3_transformed", vals(a, t), [&] { return vals(a.Transformed(t)); });
    gp_Vec tv = vec(r);
    w("ax3_translated", vals(a, tv, q, p), [&] { return vals(a.Translated(tv), a.Translated(q, p)); });
    if (i % 3 == 0) c = gp_Ax3(a.Location().Translated(gp_Vec(a.XDirection()).Multiplied(coord(r))), a.Direction().Reversed());
    w("ax3_is_coplanar", vals(a, c, a1), [&] { return vals(b(a.IsCoplanar(c, 1e-6, 1e-6)), b(a.IsCoplanar(a1, 1e-6, 1e-6))); });
  }

  // gp_Trsf
  for (int i = 0; i < 2 * N; ++i) {
    gp_Pnt p = pnt(r);
    gp_Ax1 a1 = ax1(r);
    gp_Ax2 a2 = ax2(r);
    gp_Ax3 f = ax3(r), g = ax3(r);
    double ang = angle(r), s = (i % 10 == 0) ? -1.0 : (i % 10 == 1 ? 1.0 : coord(r));
    w("trsf_set_mirror", vals(p, a1, a2), [&] { gp_Trsf t1, t2, t3; t1.SetMirror(p); t2.SetMirror(a1); t3.SetMirror(a2); return vals(t1, t2, t3); });
    w("trsf_set_rotation", vals(a1, ang), [&] { gp_Trsf t; t.SetRotation(a1, ang); return vals(t); });
    w("trsf_set_scale", vals(p, s), [&] { gp_Trsf t; t.SetScale(p, s); return vals(t); });
    w("trsf_set_transformation", vals(f, g), [&] { gp_Trsf t1, t2, t3; t1.SetTransformation(f, g); t2.SetTransformation(g); t3.SetDisplacement(f, g); return vals(t1, t2, t3); });
    gp_Trsf t = trsf(r), u = trsf(r);
    gp_Vec v = vec(r);
    if (i % 7 == 0) v = gp_Vec(0, 0, 0);
    w("trsf_set_translation_part", vals(t, v), [&] { gp_Trsf x = t; x.SetTranslationPart(v); return vals(x); });
    w("trsf_set_scale_factor", vals(t, s), [&] { gp_Trsf x = t; x.SetScaleFactor(s); return vals(x); });
    w("trsf_multiply", vals(t, u), [&] { gp_Trsf x = t, y = t; x.Multiply(u); y.PreMultiply(u); return vals(x, y); });
    w("trsf_invert", vals(t), [&] { return vals(t.Inverted()); });
    for (int k : {-3, -2, -1, 0, 1, 2, 3, 4, 7}) w("trsf_power", vals(t, (double)k), [&] { return vals(t.Powered(k)); });
    gp_XYZ c = xyz(r);
    w("trsf_transforms", vals(t, c), [&] { gp_XYZ x = c; t.Transforms(x); double X = c.X(), Y = c.Y(), Z = c.Z(); t.Transforms(X, Y, Z); return vals(x, X, Y, Z, t.VectorialPart()); });
    w("trsf_value", vals(t), [&] { V o; for (int ii = 1; ii <= 3; ++ii) for (int j = 1; j <= 4; ++j) o.push_back(t.Value(ii, j)); o.push_back(b(t.IsNegative())); return o; });
    gp_Mat m(xyz(r), xyz(r), xyz(r));
    gp_XYZ l = xyz(r);
    w("trsf_set_values", vals(m, l), [&] { gp_Trsf x; x.SetValues(m(1, 1), m(1, 2), m(1, 3), l.X(), m(2, 1), m(2, 2), m(2, 3), l.Y(), m(3, 1), m(3, 2), m(3, 3), l.Z()); return vals(x); });
  }
  // SetValues of near-orthogonal matrices (the real use: re-reading a stored transformation)
  for (int i = 0; i < N; ++i) {
    gp_Trsf t = trsf(r);
    gp_Mat m = t.VectorialPart();
    gp_XYZ l = t.TranslationPart();
    w("trsf_set_values", vals(m, l), [&] { gp_Trsf x; x.SetValues(m(1, 1), m(1, 2), m(1, 3), l.X(), m(2, 1), m(2, 2), m(2, 3), l.Y(), m(3, 1), m(3, 2), m(3, 3), l.Z()); return vals(x); });
  }
  return 0;
}
