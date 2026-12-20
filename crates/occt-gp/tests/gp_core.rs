//! goldens/gp.json (oracle/gp.cpp): gp_XYZ, gp_Mat, gp_Pnt, gp_Vec, gp_Dir, gp_Ax1, gp_Ax2, gp_Ax3, gp_Trsf.
mod common;
use common::{run, In, R, UNKNOWN};
use occt_gp::*;

fn eval(op: &str, i: &mut In) -> R {
    match op {
        "xyz_crossed" => {
            let (a, c) = (i.xyz(), i.xyz());
            out!(a.crossed(c))
        }
        "xyz_cross_magnitude" => {
            let (a, c) = (i.xyz(), i.xyz());
            out!(a.cross_magnitude(c), a.cross_square_magnitude(c))
        }
        "xyz_cross_crossed" => {
            let (a, c, d) = (i.xyz(), i.xyz(), i.xyz());
            out!(a.cross_crossed(c, d))
        }
        "xyz_dot_cross" => {
            let (a, c, d) = (i.xyz(), i.xyz(), i.xyz());
            out!(a.dot_cross(c, d), a.dot(c))
        }
        "xyz_modulus" => {
            let a = i.xyz();
            out!(a.modulus(), a.square_modulus())
        }
        "xyz_multiplied_mat" => {
            let (a, m) = (i.xyz(), i.mat());
            out!(a.multiplied_mat(&m))
        }
        "xyz_linear_form" => {
            let (k1, a, k2, c, k3, d) = (i.f(), i.xyz(), i.f(), i.xyz(), i.f(), i.xyz());
            let mut x = [XYZ::default(); 6];
            x[0].set_linear_form_a3_xyz4(k1, a, k2, c, k3, d, a);
            x[1].set_linear_form_a3(k1, a, k2, c, k3, d);
            x[2].set_linear_form_a2_xyz3(k1, a, k2, c, d);
            x[3].set_linear_form_a2(k1, a, k2, c);
            x[4].set_linear_form_a1_xyz2(k1, a, c);
            x[5].set_linear_form(a, c);
            out!(x[0], x[1], x[2], x[3], x[4], x[5])
        }
        "xyz_normalized" => {
            let a = i.xyz();
            out!(a.normalized()?)
        }
        "mat_determinant" => {
            let m = i.mat();
            out!(m.determinant(), m.is_singular())
        }
        "mat_inverted" => out!(i.mat().inverted()),
        "mat_multiplied" => {
            let (m, n) = (i.mat(), i.mat());
            let mut p = m;
            p.pre_multiply(&n);
            out!(m.multiplied(&n), p, m.added(&n), m.subtracted(&n))
        }
        "mat_transposed" => {
            let m = i.mat();
            out!(m.transposed(), m.multiplied_scalar(2.5))
        }
        "mat_set_rotation" => {
            let (ax, ang) = (i.xyz(), i.f());
            let mut q = Mat::default();
            q.set_rotation(ax, ang)?;
            out!(q)
        }
        "mat_set_cross_dot" => {
            let ax = i.xyz();
            let (mut q, mut p) = (Mat::default(), Mat::default());
            q.set_cross(ax);
            p.set_dot(ax);
            out!(q, p)
        }
        "mat_divided" => {
            let (m, s) = (i.mat(), i.f());
            out!(m.divided(s)?)
        }
        "mat_powered" => {
            let (m, k) = (i.mat(), i.int());
            out!(m.powered(k))
        }
        "pnt_distance" => {
            let (p, q) = (i.pnt(), i.pnt());
            out!(p.distance(&q), p.square_distance(&q))
        }
        "pnt_mirrored" => {
            let (p, q) = (i.pnt(), i.pnt());
            out!(p.mirrored(&q))
        }
        "pnt_mirrored_ax1" => {
            let (p, a) = (i.pnt(), i.ax1());
            out!(p.mirrored_ax1(&a))
        }
        "pnt_mirrored_ax2" => {
            let (p, a) = (i.pnt(), i.ax2());
            out!(p.mirrored_ax2(&a))
        }
        "pnt_rotated" => {
            let (p, a, ang) = (i.pnt(), i.ax1(), i.f());
            out!(p.rotated(&a, ang))
        }
        "pnt_scaled" => {
            let (p, q, s) = (i.pnt(), i.pnt(), i.f());
            out!(p.scaled(&q, s))
        }
        "pnt_transformed" => {
            let (p, t) = (i.pnt(), i.trsf());
            out!(p.transformed(&t))
        }
        "pnt_translated" => {
            let (p, v, q) = (i.pnt(), i.vec(), i.pnt());
            out!(p.translated(&v), p.translated_2p(&q, &Pnt(v.0)))
        }
        "pnt_bary_center" => {
            let (mut p, al, q, be) = (i.pnt(), i.f(), i.pnt(), i.f());
            p.bary_center(al, &q, be);
            out!(p)
        }
        "vec_angle" => {
            let (u, v) = (i.vec(), i.vec());
            out!(u.angle(&v)?)
        }
        "vec_angle_with_ref" => {
            let (u, v, r) = (i.vec(), i.vec(), i.vec());
            out!(u.angle_with_ref(&v, &r)?)
        }
        "vec_predicates" => {
            let (u, v) = (i.vec(), i.vec());
            out!(u.is_parallel(&v, 1e-6)?, u.is_opposite(&v, 1e-6)?, u.is_normal(&v, 1e-6)?)
        }
        "vec_is_equal" => {
            let (u, v) = (i.vec(), i.vec());
            out!(u.is_equal(&v, 1e-3, 1e-6)?, u.is_equal(&u, 1e-3, 1e-6)?)
        }
        "vec_mirrored" => {
            let (u, v) = (i.vec(), i.vec());
            out!(u.mirrored(&v))
        }
        "vec_mirrored_ax1" => {
            let (u, a) = (i.vec(), i.ax1());
            out!(u.mirrored_ax1(&a))
        }
        "vec_mirrored_ax2" => {
            let (u, a) = (i.vec(), i.ax2());
            out!(u.mirrored_ax2(&a))
        }
        "vec_rotated" => {
            let (u, a, ang) = (i.vec(), i.ax1(), i.f());
            out!(u.rotated(&a, ang))
        }
        "vec_transformed" => {
            let (u, t) = (i.vec(), i.trsf());
            out!(u.transformed(&t))
        }
        "vec_normalized" => out!(i.vec().normalized()?),
        "vec_cross" => {
            let (u, v, r) = (i.vec(), i.vec(), i.vec());
            out!(u.crossed(&v), u.cross_crossed(&v, &r), u.cross_magnitude(&v), u.dot_cross(&v, &r))
        }
        "dir_new" => out!(Dir::from_xyz(i.xyz())?),
        "dir_angle" => {
            let (d, e, f) = (i.dir(), i.dir(), i.dir());
            out!(d.angle(&e), d.angle_with_ref(&e, &f))
        }
        "dir_predicates" => {
            let (d, e) = (i.dir(), i.dir());
            out!(d.is_parallel(&e, 1e-6), d.is_opposite(&e, 1e-6), d.is_normal(&e, 1e-6), d.is_equal(&e, 1e-6))
        }
        "dir_crossed" => {
            let (d, e) = (i.dir(), i.dir());
            out!(d.crossed(&e)?)
        }
        "dir_cross_crossed" => {
            let (d, e, f) = (i.dir(), i.dir(), i.dir());
            out!(d.cross_crossed(&e, &f)?, d.dot_cross(&e, &f))
        }
        "dir_mirrored" => {
            let (d, e) = (i.dir(), i.dir());
            out!(d.mirrored(&e))
        }
        "dir_mirrored_ax1" => {
            let (d, a) = (i.dir(), i.ax1());
            out!(d.mirrored_ax1(&a))
        }
        "dir_mirrored_ax2" => {
            let (d, a) = (i.dir(), i.ax2());
            out!(d.mirrored_ax2(&a))
        }
        "dir_rotated" => {
            let (d, a, ang) = (i.dir(), i.ax1(), i.f());
            out!(d.rotated(&a, ang))
        }
        "dir_transformed" => {
            let (d, t) = (i.dir(), i.trsf());
            out!(d.transformed(&t))
        }
        "ax1_is_coaxial" => {
            let (a, c) = (i.ax1(), i.ax1());
            out!(a.is_coaxial(&c, 1e-6, 1e-6), a.angle(&c))
        }
        "ax1_mirrored" => {
            let (a, p, c, a2) = (i.ax1(), i.pnt(), i.ax1(), i.ax2());
            out!(a.mirrored(&p), a.mirrored_ax1(&c), a.mirrored_ax2(&a2))
        }
        "ax1_rotated" => {
            let (a, c, ang) = (i.ax1(), i.ax1(), i.f());
            out!(a.rotated(&c, ang))
        }
        "ax1_scaled" => {
            let (a, p, s) = (i.ax1(), i.pnt(), i.f());
            out!(a.scaled(&p, s))
        }
        "ax1_transformed" => {
            let (a, t) = (i.ax1(), i.trsf());
            out!(a.transformed(&t))
        }
        "ax2_new" => {
            let (p, n, vx) = (i.pnt(), i.dir(), i.dir());
            out!(Ax2::new(p, n, vx)?)
        }
        "ax2_new_pv" => {
            let (p, n) = (i.pnt(), i.dir());
            out!(Ax2::from_pnt_dir(p, n))
        }
        "ax2_set_direction" => {
            let (mut a, d) = (i.ax2(), i.dir());
            a.set_direction(&d)?;
            out!(a)
        }
        "ax2_set_x_direction" => {
            let (mut a, d) = (i.ax2(), i.dir());
            a.set_x_direction(&d)?;
            out!(a)
        }
        "ax2_set_y_direction" => {
            let (mut a, d) = (i.ax2(), i.dir());
            a.set_y_direction(&d)?;
            out!(a)
        }
        "ax2_set_axis" => {
            let (mut a, a1) = (i.ax2(), i.ax1());
            a.set_axis(&a1)?;
            out!(a)
        }
        "ax2_mirrored" => {
            let (a, q, a1, c) = (i.ax2(), i.pnt(), i.ax1(), i.ax2());
            out!(a.mirrored(&q), a.mirrored_ax1(&a1), a.mirrored_ax2(&c))
        }
        "ax2_rotated" => {
            let (a, a1, ang) = (i.ax2(), i.ax1(), i.f());
            out!(a.rotated(&a1, ang))
        }
        "ax2_scaled" => {
            let (a, q, s) = (i.ax2(), i.pnt(), i.f());
            out!(a.scaled(&q, s))
        }
        "ax2_transformed" => {
            let (a, t) = (i.ax2(), i.trsf());
            out!(a.transformed(&t))
        }
        "ax2_is_coplanar" => {
            let (a, c, a1) = (i.ax2(), i.ax2(), i.ax1());
            out!(a.is_coplanar(&c, 1e-6, 1e-6), a.is_coplanar_ax1(&a1, 1e-6, 1e-6))
        }
        "ax3_new" => {
            let (p, n, vx) = (i.pnt(), i.dir(), i.dir());
            out!(Ax3::new(p, n, vx)?)
        }
        "ax3_new_pv" => {
            let (p, n) = (i.pnt(), i.dir());
            out!(Ax3::from_pnt_dir(p, n))
        }
        "ax3_set_direction" => {
            let (mut a, d) = (i.ax3(), i.dir());
            a.set_direction(&d)?;
            out!(a)
        }
        "ax3_set_x_direction" => {
            let (mut a, d) = (i.ax3(), i.dir());
            a.set_x_direction(&d)?;
            out!(a)
        }
        "ax3_set_y_direction" => {
            let (mut a, d) = (i.ax3(), i.dir());
            a.set_y_direction(&d)?;
            out!(a)
        }
        "ax3_set_axis" => {
            let (mut a, a1) = (i.ax3(), i.ax1());
            a.set_axis(&a1)?;
            out!(a)
        }
        "ax3_direct_ax2" => {
            let a = i.ax3();
            out!(a.direct(), a.ax2()?)
        }
        "ax3_mirrored" => {
            let (a, q, a1, a2) = (i.ax3(), i.pnt(), i.ax1(), i.ax2());
            out!(a.mirrored(&q), a.mirrored_ax1(&a1), a.mirrored_ax2(&a2))
        }
        "ax3_rotated" => {
            let (a, a1, ang) = (i.ax3(), i.ax1(), i.f());
            out!(a.rotated(&a1, ang))
        }
        "ax3_scaled" => {
            let (a, q, s) = (i.ax3(), i.pnt(), i.f());
            out!(a.scaled(&q, s))
        }
        "ax3_transformed" => {
            let (a, t) = (i.ax3(), i.trsf());
            out!(a.transformed(&t))
        }
        "ax3_translated" => {
            let (a, v, q, p) = (i.ax3(), i.vec(), i.pnt(), i.pnt());
            out!(a.translated(&v), a.translated_2p(&q, &p))
        }
        "ax3_is_coplanar" => {
            let (a, c, a1) = (i.ax3(), i.ax3(), i.ax1());
            out!(a.is_coplanar(&c, 1e-6, 1e-6), a.is_coplanar_ax1(&a1, 1e-6, 1e-6))
        }
        "trsf_set_mirror" => {
            let (p, a1, a2) = (i.pnt(), i.ax1(), i.ax2());
            out!(Trsf::mirror_pnt(&p), Trsf::mirror_ax1(&a1), Trsf::mirror_ax2(&a2))
        }
        "trsf_set_rotation" => {
            let (a1, ang) = (i.ax1(), i.f());
            out!(Trsf::rotation(&a1, ang))
        }
        "trsf_set_scale" => {
            let (p, s) = (i.pnt(), i.f());
            let mut t = Trsf::new();
            t.set_scale(&p, s)?;
            out!(t)
        }
        "trsf_set_transformation" => {
            let (f, g) = (i.ax3(), i.ax3());
            let (mut t1, mut t2, mut t3) = (Trsf::new(), Trsf::new(), Trsf::new());
            t1.set_transformation(&f, &g);
            t2.set_transformation_to(&g);
            t3.set_displacement(&f, &g);
            out!(t1, t2, t3)
        }
        "trsf_set_translation_part" => {
            let (mut t, v) = (i.trsf(), i.vec());
            t.set_translation_part(&v);
            out!(t)
        }
        "trsf_set_scale_factor" => {
            let (mut t, s) = (i.trsf(), i.f());
            t.set_scale_factor(s)?;
            out!(t)
        }
        "trsf_multiply" => {
            let (t, u) = (i.trsf(), i.trsf());
            let mut y = t;
            y.pre_multiply(&u);
            out!(t.multiplied(&u), y)
        }
        "trsf_invert" => out!(i.trsf().inverted()?),
        "trsf_power" => {
            let (t, k) = (i.trsf(), i.int());
            out!(t.powered(k)?)
        }
        "trsf_transforms" => {
            let (t, c) = (i.trsf(), i.xyz());
            let mut x = c;
            t.transforms(&mut x);
            let (mut a, mut b, mut d) = (c.x, c.y, c.z);
            t.transforms_coords(&mut a, &mut b, &mut d);
            out!(x, a, b, d, t.vectorial_part())
        }
        "trsf_value" => {
            let t = i.trsf();
            let mut o = Vec::new();
            for r in 1..=3 {
                for c in 1..=4 {
                    o.push(t.value(r, c)?);
                }
            }
            o.push(if t.is_negative() { 1.0 } else { 0.0 });
            Ok(o)
        }
        "trsf_set_values" => {
            let (m, l) = (i.mat(), i.xyz());
            let mut t = Trsf::new();
            let a = &m.m;
            t.set_values(a[0][0], a[0][1], a[0][2], l.x, a[1][0], a[1][1], a[1][2], l.y, a[2][0], a[2][1], a[2][2], l.z)?;
            out!(t)
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn gp_core_matches_occt() {
    run("gp", eval, |_| 0);
}
