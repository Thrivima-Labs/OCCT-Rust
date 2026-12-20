//! Golden tests for the 2D part of gp against OCCT 8.0.2 (oracle/gp2d.cpp, goldens/gp2d.json). Target: 0 ulps.

mod common;

use common::{run, In, Out, Put, R, UNKNOWN};
use occt_gp::*;

/// 2D readers for the oracle layouts (oracle/gp2d.cpp header).
trait In2 {
    fn xy(&mut self) -> XY;
    fn pnt2d(&mut self) -> Pnt2d;
    fn vec2d(&mut self) -> Vec2d;
    fn dir2d(&mut self) -> Dir2d;
    fn mat2d(&mut self) -> Mat2d;
    fn ax2d(&mut self) -> Ax2d;
    fn ax22d(&mut self) -> Ax22d;
    fn trsf2d(&mut self) -> Trsf2d;
    fn gtrsf2d(&mut self) -> GTrsf2d;
    fn lin2d(&mut self) -> Lin2d;
    fn circ2d(&mut self) -> Circ2d;
    fn elips2d(&mut self) -> Elips2d;
    fn hypr2d(&mut self) -> Hypr2d;
    fn parab2d(&mut self) -> Parab2d;
    fn b(&mut self) -> bool;
}

impl In2 for In<'_> {
    fn xy(&mut self) -> XY {
        XY::new(self.f(), self.f())
    }
    fn pnt2d(&mut self) -> Pnt2d {
        Pnt2d(self.xy())
    }
    fn vec2d(&mut self) -> Vec2d {
        Vec2d(self.xy())
    }
    fn dir2d(&mut self) -> Dir2d {
        Dir2d::from_xy_unchecked(self.xy())
    }
    fn mat2d(&mut self) -> Mat2d {
        Mat2d::new(self.f(), self.f(), self.f(), self.f())
    }
    fn ax2d(&mut self) -> Ax2d {
        Ax2d::new(self.pnt2d(), self.dir2d())
    }
    fn ax22d(&mut self) -> Ax22d {
        let (p, x, y) = (self.pnt2d(), self.dir2d(), self.dir2d());
        Ax22d::from_parts_unchecked(p, x, y)
    }
    fn trsf2d(&mut self) -> Trsf2d {
        let s = self.f();
        let form = TrsfForm::from_i32(self.int()).expect("form");
        let m = self.mat2d();
        let l = self.xy();
        Trsf2d::from_parts_unchecked(s, form, m, l)
    }
    fn gtrsf2d(&mut self) -> GTrsf2d {
        if self.f() == 0.0 {
            GTrsf2d::from_trsf2d(&self.trsf2d())
        } else {
            let m = self.mat2d();
            GTrsf2d::from_mat_xy(m, self.xy())
        }
    }
    fn lin2d(&mut self) -> Lin2d {
        Lin2d::from_ax2d(self.ax2d())
    }
    fn circ2d(&mut self) -> Circ2d {
        Circ2d::from_ax22d(&self.ax22d(), self.f()).unwrap()
    }
    fn elips2d(&mut self) -> Elips2d {
        let a = self.ax22d();
        Elips2d::from_ax22d(&a, self.f(), self.f()).unwrap()
    }
    fn hypr2d(&mut self) -> Hypr2d {
        let a = self.ax22d();
        Hypr2d::from_ax22d(&a, self.f(), self.f()).unwrap()
    }
    fn parab2d(&mut self) -> Parab2d {
        Parab2d::from_ax22d(&self.ax22d(), self.f()).unwrap()
    }
    fn b(&mut self) -> bool {
        self.f() != 0.0
    }
}

impl Put for XY {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x, self.y]);
    }
}
impl Put for Pnt2d {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Vec2d {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Dir2d {
    fn put(&self, o: &mut Out) {
        self.xy().put(o)
    }
}
impl Put for Mat2d {
    fn put(&self, o: &mut Out) {
        o.0.extend(self.to_array());
    }
}
impl Put for Ax2d {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
    }
}
impl Put for Ax22d {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}
impl Put for Trsf2d {
    fn put(&self, o: &mut Out) {
        o.0.push(self.scale_factor());
        o.0.push(self.form() as i32 as f64);
        self.h_vectorial_part().put(o);
        self.translation_part().put(o);
    }
}
impl Put for GTrsf2d {
    fn put(&self, o: &mut Out) {
        o.0.push(self.form() as i32 as f64);
        self.vectorial_part().put(o);
        self.translation_part().put(o);
        for i in 1..=2 {
            for j in 1..=2 {
                o.0.push(self.value(i, j).unwrap());
            }
        }
    }
}
impl Put for Lin2d {
    fn put(&self, o: &mut Out) {
        self.position().put(o)
    }
}
impl Put for Circ2d {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.push(self.radius());
    }
}
impl Put for Elips2d {
    fn put(&self, o: &mut Out) {
        self.axis().put(o);
        o.0.extend([self.major_radius(), self.minor_radius()]);
    }
}
impl Put for Hypr2d {
    fn put(&self, o: &mut Out) {
        self.axis().put(o);
        o.0.extend([self.major_radius(), self.minor_radius()]);
    }
}
impl Put for Parab2d {
    fn put(&self, o: &mut Out) {
        self.axis().put(o);
        o.0.push(self.focal());
    }
}

/// The ops every 2D conic shares (oracle `moves`): `<name>_moved` and `<name>_transformed`.
macro_rules! conic_moves {
    ($op:expr, $name:literal, $a:expr, $read:ident) => {
        if $op == concat!($name, "_moved") {
            let c = $a.$read();
            let (p, q, ax) = ($a.pnt2d(), $a.pnt2d(), $a.ax2d());
            let (ang, s, v) = ($a.f(), $a.f(), $a.vec2d());
            return out!(
                c.mirrored(&p),
                c.mirrored_ax2d(&ax),
                c.rotated(&p, ang),
                c.scaled(&p, s),
                c.translated(&v),
                c.translated_2p(&p, &q),
                c.reversed()
            );
        }
        if $op == concat!($name, "_transformed") {
            let c = $a.$read();
            let t = $a.trsf2d();
            let mut d = c;
            d.transform(&t);
            return out!(c.transformed(&t), d);
        }
    };
}

fn eval(op: &str, a: &mut In) -> R {
    conic_moves!(op, "circ2d", a, circ2d);
    conic_moves!(op, "elips2d", a, elips2d);
    conic_moves!(op, "hypr2d", a, hypr2d);
    conic_moves!(op, "parab2d", a, parab2d);
    match op {
        "constants" => out!(ORIGIN2D, DX2D, DY2D, OX2D, OY2D),

        // gp_XY
        "xy_ops" => {
            let (x, c, m, k) = (a.xy(), a.xy(), a.mat2d(), a.f());
            out!(
                x.crossed(c),
                x.cross_magnitude(c),
                x.cross_square_magnitude(c),
                x.dot(c),
                x.modulus(),
                x.square_modulus(),
                x.multiplied_mat(&m),
                x.multiplied(k),
                x.multiplied_xy(c),
                x.divided(k),
                x.added(c),
                x.subtracted(c),
                x.reversed(),
                x.is_equal(&c, 1e-3),
                x.is_equal(&x, 0.0),
                x.is_equal(&x, 1e-3)
            )
        }
        "xy_linear_form" => {
            let (k1, x, k2, c, d) = (a.f(), a.xy(), a.f(), a.xy(), a.xy());
            let (mut x1, mut x2, mut x3, mut x4) =
                (XY::default(), XY::default(), XY::default(), XY::default());
            x1.set_linear_form_a2_xy3(k1, x, k2, c, d);
            x2.set_linear_form_a2(k1, x, k2, c);
            x3.set_linear_form_a1_xy2(k1, x, c);
            x4.set_linear_form(x, c);
            out!(x1, x2, x3, x4)
        }
        "xy_coord_index" => {
            let (x, idx, k) = (a.xy(), a.int(), a.f());
            let mut q = x;
            q.set_coord_index(idx, k)?;
            out!(x.coord_index(idx)?, q)
        }
        "xy_normalized" => out!(a.xy().normalized()?),

        // gp_Mat2d
        "mat2d_ops" => {
            let (m, n, s) = (a.mat2d(), a.mat2d(), a.f());
            let mut p = m;
            p.pre_multiply(&n);
            out!(
                m.determinant(),
                m.is_singular(),
                m.inverted(),
                m.multiplied(&n),
                p,
                m.added(&n),
                m.subtracted(&n),
                m.transposed(),
                m.multiplied_scalar(s),
                m.divided(s),
                m.diagonal()
            )
        }
        "mat2d_set_rotation" => {
            let ang = a.f();
            let (mut q, mut sc) = (Mat2d::default(), Mat2d::default());
            q.set_rotation(ang);
            sc.set_scale(ang);
            out!(q, sc)
        }
        "mat2d_powered" => {
            let m = a.mat2d();
            out!(m.powered(a.int()))
        }
        "mat2d_index" => {
            let (m, ri, ci, v) = (a.mat2d(), a.int(), a.int(), a.xy());
            let mut q = m;
            q.set_value(ri, ci, 7.5)?;
            let mut c1 = m;
            c1.set_col(ri, v)?;
            let mut r1 = m;
            r1.set_row(ci, v)?;
            out!(m.value(ri, ci)?, m.column(ri)?, m.row(ci)?, q, c1, r1)
        }

        // gp_Pnt2d
        "pnt2d_distance" => {
            let (p, q) = (a.pnt2d(), a.pnt2d());
            out!(
                p.distance(&q),
                p.square_distance(&q),
                p.is_equal(&q, 1.0),
                p.is_equal(&p, 0.0)
            )
        }
        "pnt2d_mirrored" => {
            let (p, q) = (a.pnt2d(), a.pnt2d());
            out!(p.mirrored(&q))
        }
        "pnt2d_mirrored_ax2d" => {
            let (p, x) = (a.pnt2d(), a.ax2d());
            out!(p.mirrored_ax2d(&x))
        }
        "pnt2d_rotated" => {
            let (p, q, ang) = (a.pnt2d(), a.pnt2d(), a.f());
            out!(p.rotated(&q, ang))
        }
        "pnt2d_scaled" => {
            let (p, q, s) = (a.pnt2d(), a.pnt2d(), a.f());
            out!(p.scaled(&q, s))
        }
        "pnt2d_transformed" => {
            let (p, t) = (a.pnt2d(), a.trsf2d());
            out!(p.transformed(&t))
        }
        "pnt2d_translated" => {
            let (p, v, q, q2) = (a.pnt2d(), a.vec2d(), a.pnt2d(), a.pnt2d());
            out!(p.translated(&v), p.translated_2p(&q, &q2))
        }

        // gp_Vec2d
        "vec2d_angle" => {
            let (u, v) = (a.vec2d(), a.vec2d());
            out!(u.angle(&v)?)
        }
        "vec2d_predicates" => {
            let (u, v) = (a.vec2d(), a.vec2d());
            out!(
                u.is_parallel(&v, 1e-6)?,
                u.is_opposite(&v, 1e-6)?,
                u.is_normal(&v, 1e-6)?
            )
        }
        "vec2d_is_equal" => {
            let (u, v) = (a.vec2d(), a.vec2d());
            out!(u.is_equal(&v, 1e-3, 1e-6)?, u.is_equal(&u, 1e-3, 1e-6)?)
        }
        "vec2d_mirrored" => {
            let (u, v) = (a.vec2d(), a.vec2d());
            out!(u.mirrored(&v))
        }
        "vec2d_mirrored_ax2d" => {
            let (u, x) = (a.vec2d(), a.ax2d());
            out!(u.mirrored_ax2d(&x))
        }
        "vec2d_rotated" => {
            let (u, ang) = (a.vec2d(), a.f());
            out!(u.rotated(ang))
        }
        "vec2d_transformed" => {
            let (u, t) = (a.vec2d(), a.trsf2d());
            out!(u.transformed(&t))
        }
        "vec2d_normalized" => out!(a.vec2d().normalized()?),
        "vec2d_ops" => {
            let (u, v, k) = (a.vec2d(), a.vec2d(), a.f());
            out!(
                u.crossed(&v),
                u.cross_magnitude(&v),
                u.cross_square_magnitude(&v),
                u.dot(&v),
                u.magnitude(),
                u.square_magnitude(),
                u.get_normal(),
                u.added(&v),
                u.subtracted(&v),
                u.multiplied(k),
                u.divided(k),
                u.reversed(),
                u.scaled(k)
            )
        }
        "vec2d_linear_form" => {
            let (k1, u, k2, v, v3) = (a.f(), a.vec2d(), a.f(), a.vec2d(), a.vec2d());
            let (mut x1, mut x2, mut x3, mut x4) = (
                Vec2d::default(),
                Vec2d::default(),
                Vec2d::default(),
                Vec2d::default(),
            );
            x1.set_linear_form_a2_v3(k1, &u, k2, &v, &v3);
            x2.set_linear_form_a2(k1, &u, k2, &v);
            x3.set_linear_form_a1_v2(k1, &u, &v);
            x4.set_linear_form(&u, &v);
            out!(x1, x2, x3, x4)
        }

        // gp_Dir2d
        "dir2d_new" => out!(Dir2d::from_xy(a.xy())?),
        "dir2d_angle" => {
            let (d, e) = (a.dir2d(), a.dir2d());
            out!(d.angle(&e), d.crossed(&e), d.dot(&e))
        }
        "dir2d_predicates" => {
            let (d, e) = (a.dir2d(), a.dir2d());
            out!(
                d.is_parallel(&e, 1e-6),
                d.is_opposite(&e, 1e-6),
                d.is_normal(&e, 1e-6),
                d.is_equal(&e, 1e-6)
            )
        }
        "dir2d_mirrored" => {
            let (d, e) = (a.dir2d(), a.dir2d());
            out!(d.mirrored(&e))
        }
        "dir2d_mirrored_ax2d" => {
            let (d, x) = (a.dir2d(), a.ax2d());
            out!(d.mirrored_ax2d(&x))
        }
        "dir2d_rotated" => {
            let (d, ang) = (a.dir2d(), a.f());
            out!(d.rotated(ang))
        }
        "dir2d_transformed" => {
            let (d, t) = (a.dir2d(), a.trsf2d());
            out!(d.transformed(&t))
        }
        "dir2d_set_coord" => {
            let (mut d, idx, x) = (a.dir2d(), a.int(), a.f());
            d.set_coord_index(idx, x)?;
            out!(d)
        }
        "dir2d_set_xy" => {
            let (d, x) = (a.dir2d(), a.f());
            let (mut q, mut s) = (d, d);
            q.set_x(x)?;
            s.set_y(x)?;
            out!(q, s)
        }
        "dir2d_d" => out!(
            Dir2d::from_d(D2d::X),
            Dir2d::from_d(D2d::Y),
            Dir2d::from_d(D2d::NX),
            Dir2d::from_d(D2d::NY)
        ),

        // gp_Ax2d
        "ax2d_predicates" => {
            let (x, c) = (a.ax2d(), a.ax2d());
            out!(
                x.is_coaxial(&c, 1e-6, 1e-6),
                x.is_parallel(&c, 1e-6),
                x.is_opposite(&c, 1e-6),
                x.is_normal(&c, 1e-6),
                x.angle(&c)
            )
        }
        "ax2d_mirrored" => {
            let (x, p) = (a.ax2d(), a.pnt2d());
            out!(x.mirrored(&p))
        }
        "ax2d_mirrored_ax2d" => {
            let (x, c) = (a.ax2d(), a.ax2d());
            out!(x.mirrored_ax2d(&c))
        }
        "ax2d_rotated" => {
            let (x, p, ang) = (a.ax2d(), a.pnt2d(), a.f());
            out!(x.rotated(&p, ang))
        }
        "ax2d_scaled" => {
            let (x, p, s) = (a.ax2d(), a.pnt2d(), a.f());
            out!(x.scaled(&p, s))
        }
        "ax2d_transformed" => {
            let (x, t) = (a.ax2d(), a.trsf2d());
            out!(x.transformed(&t))
        }
        "ax2d_translated" => {
            let (x, v, p, q) = (a.ax2d(), a.vec2d(), a.pnt2d(), a.pnt2d());
            out!(x.translated(&v), x.translated_2p(&p, &q), x.reversed())
        }

        // gp_Ax22d
        "ax22d_new" => {
            let (p, vx, vy, sense) = (a.pnt2d(), a.dir2d(), a.dir2d(), a.b());
            out!(
                Ax22d::new(p, vx, vy),
                Ax22d::from_pnt_dir(p, vx, sense),
                Ax22d::from_ax2d(&Ax2d::new(p, vx), sense)
            )
        }
        "ax22d_set" => {
            let (x, c) = (a.ax22d(), a.ax2d());
            let (mut a1, mut a2, mut a3, mut a4) = (x, x, x, x);
            a1.set_x_axis(&c);
            a2.set_y_axis(&c);
            a3.set_x_direction(c.direction());
            a4.set_y_direction(c.direction());
            out!(a1, a2, a3, a4, x.x_axis(), x.y_axis())
        }
        "ax22d_mirrored" => {
            let (x, p) = (a.ax22d(), a.pnt2d());
            out!(x.mirrored(&p))
        }
        "ax22d_mirrored_ax2d" => {
            let (x, c) = (a.ax22d(), a.ax2d());
            out!(x.mirrored_ax2d(&c))
        }
        "ax22d_rotated" => {
            let (x, p, ang) = (a.ax22d(), a.pnt2d(), a.f());
            out!(x.rotated(&p, ang))
        }
        "ax22d_scaled" => {
            let (x, p, s) = (a.ax22d(), a.pnt2d(), a.f());
            out!(x.scaled(&p, s))
        }
        "ax22d_transformed" => {
            let (x, t) = (a.ax22d(), a.trsf2d());
            out!(x.transformed(&t))
        }
        "ax22d_translated" => {
            let (x, v, p, q) = (a.ax22d(), a.vec2d(), a.pnt2d(), a.pnt2d());
            out!(x.translated(&v), x.translated_2p(&p, &q))
        }

        // gp_Trsf2d
        "trsf2d_set" => {
            let (p, q, x, c, v, ang, s) = (
                a.pnt2d(),
                a.pnt2d(),
                a.ax2d(),
                a.ax2d(),
                a.vec2d(),
                a.f(),
                a.f(),
            );
            let mut t: [Trsf2d; 8] = [Trsf2d::new(); 8];
            t[0].set_mirror(&p);
            t[1].set_mirror_ax2d(&x);
            t[2].set_rotation(&p, ang);
            t[3].set_scale(&p, s);
            t[4].set_transformation(&x, &c);
            t[5].set_transformation_to(&x);
            t[6].set_translation(&v);
            t[7].set_translation_2p(&p, &q);
            out!(t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7])
        }
        "trsf2d_parts" => {
            let t = a.trsf2d();
            out!(
                t.vectorial_part(),
                t.rotation_part(),
                t.is_negative(),
                t.value(1, 1)?,
                t.value(1, 2)?,
                t.value(1, 3)?,
                t.value(2, 1)?,
                t.value(2, 2)?,
                t.value(2, 3)?
            )
        }
        "trsf2d_value" => {
            let (t, ri, ci) = (a.trsf2d(), a.int(), a.int());
            out!(t.value(ri, ci)?)
        }
        "trsf2d_inverted" => out!(a.trsf2d().inverted()?),
        "trsf2d_multiplied" => {
            let (t, u) = (a.trsf2d(), a.trsf2d());
            let mut pm = t;
            pm.pre_multiply(&u);
            out!(t.multiplied(&u), pm)
        }
        "trsf2d_powered" => {
            let t = a.trsf2d();
            out!(t.powered(a.int())?)
        }
        "trsf2d_transforms" => {
            let (t, x) = (a.trsf2d(), a.xy());
            let mut y = x;
            t.transforms(&mut y);
            let (mut a1, mut a2) = (x.x, x.y);
            t.transforms_coords(&mut a1, &mut a2);
            out!(y, a1, a2)
        }
        "trsf2d_set_translation_part" => {
            let (mut t, v) = (a.trsf2d(), a.vec2d());
            t.set_translation_part(&v);
            out!(t)
        }
        "trsf2d_set_scale_factor" => {
            let (mut t, s) = (a.trsf2d(), a.f());
            t.set_scale_factor(s);
            out!(t)
        }
        "trsf2d_from_trsf" => out!(Trsf2d::from_trsf(&a.trsf())),
        "trsf_from_trsf2d" => out!(Trsf::from_trsf2d(&a.trsf2d())),
        "trsf2d_set_values" => {
            let v: Vec<f64> = (0..6).map(|_| a.f()).collect();
            let mut t = Trsf2d::new();
            t.set_values(v[0], v[1], v[2], v[3], v[4], v[5])?;
            out!(t)
        }

        // gp_GTrsf2d
        "gtrsf2d_set_affinity" => {
            let (x, ratio) = (a.ax2d(), a.f());
            let mut g = GTrsf2d::new();
            g.set_affinity(&x, ratio);
            out!(g)
        }
        "gtrsf2d_parts" => {
            let g = a.gtrsf2d();
            out!(
                g.is_negative(),
                g.is_singular(),
                g.value(1, 3)?,
                g.value(2, 3)?
            )
        }
        "gtrsf2d_trsf2d" => out!(a.gtrsf2d().trsf2d()?),
        "gtrsf2d_inverted" => out!(a.gtrsf2d().inverted()?),
        "gtrsf2d_multiplied" => {
            let (g, h) = (a.gtrsf2d(), a.gtrsf2d());
            out!(g.multiplied(&h)?)
        }
        "gtrsf2d_pre_multiply" => {
            let (mut g, h) = (a.gtrsf2d(), a.gtrsf2d());
            g.pre_multiply(&h)?;
            out!(g)
        }
        "gtrsf2d_powered" => {
            let g = a.gtrsf2d();
            out!(g.powered(a.int())?)
        }
        "gtrsf2d_transforms" => {
            let (g, x) = (a.gtrsf2d(), a.xy());
            let (mut a1, mut a2) = (x.x, x.y);
            g.transforms_coords(&mut a1, &mut a2);
            out!(g.transformed(x), a1, a2)
        }
        "gtrsf2d_set_translation_part" => {
            let (mut g, x) = (a.gtrsf2d(), a.xy());
            g.set_translation_part(x);
            out!(g)
        }
        "gtrsf2d_set_value" => {
            let (g, ri, ci, v) = (a.gtrsf2d(), a.int(), a.int(), a.f());
            let mut y = g;
            y.set_value(ri, ci, v)?;
            out!(y, g.value(ri, ci)?)
        }
        "gtrsf2d_set_parts" => {
            let (g, m, t) = (a.gtrsf2d(), a.mat2d(), a.trsf2d());
            let (mut y, mut z) = (g, g);
            y.set_vectorial_part(&m);
            z.set_trsf2d(&t);
            out!(y, z)
        }

        // gp_Lin2d
        "lin2d_from_coefficients" => {
            let (aa, bb, cc) = (a.f(), a.f(), a.f());
            out!(Lin2d::from_coefficients(aa, bb, cc)?)
        }
        "lin2d_ops" => {
            let (l, m, p) = (a.lin2d(), a.lin2d(), a.pnt2d());
            let (ca, cb, cc) = l.coefficients();
            out!(
                ca,
                cb,
                cc,
                l.distance(&p),
                l.square_distance(&p),
                l.distance_lin(&m),
                l.square_distance_lin(&m),
                l.contains(&p, 1.0),
                l.angle(&m),
                l.normal(&p),
                l.reversed()
            )
        }
        "lin2d_moved" => {
            let (l, p, q, x, ang, s, v) = (
                a.lin2d(),
                a.pnt2d(),
                a.pnt2d(),
                a.ax2d(),
                a.f(),
                a.f(),
                a.vec2d(),
            );
            let mut l2 = l;
            l2.translate_2p(&p, &q);
            out!(
                l.mirrored(&p),
                l.mirrored_ax2d(&x),
                l.rotated(&p, ang),
                l.scaled(&p, s),
                l.translated(&v),
                l.translated_2p(&p, &q),
                l2
            )
        }
        "lin2d_transformed" => {
            let (l, t) = (a.lin2d(), a.trsf2d());
            out!(l.transformed(&t))
        }

        // gp_Circ2d
        "circ2d_new" => {
            let (x, r, sense) = (a.ax2d(), a.f(), a.b());
            out!(Circ2d::new(&x, r, sense)?)
        }
        "circ2d_new_ax22d" => {
            let (x, r) = (a.ax22d(), a.f());
            out!(Circ2d::from_ax22d(&x, r)?)
        }
        "circ2d_ops" => {
            let (c, p) = (a.circ2d(), a.pnt2d());
            out!(
                c.coefficients(),
                c.distance(&p),
                c.square_distance(&p),
                c.contains(&p, 1.0),
                c.area(),
                c.length(),
                c.is_direct(),
                c.x_axis(),
                c.y_axis()
            )
        }
        "circ2d_set" => {
            let (c, x) = (a.circ2d(), a.ax2d());
            let (mut c1, mut c2) = (c, c);
            c1.set_x_axis(&x);
            c2.set_y_axis(&x);
            out!(c1, c2)
        }
        "circ2d_set_radius" => {
            let (mut c, r) = (a.circ2d(), a.f());
            c.set_radius(r)?;
            out!(c)
        }

        // gp_Elips2d
        "elips2d_new" => {
            let (x, ma, mi, sense) = (a.ax2d(), a.f(), a.f(), a.b());
            out!(Elips2d::new(&x, ma, mi, sense)?)
        }
        "elips2d_new_ax22d" => {
            let (x, ma, mi) = (a.ax22d(), a.f(), a.f());
            out!(Elips2d::from_ax22d(&x, ma, mi)?)
        }
        "elips2d_ops" => {
            let e = a.elips2d();
            out!(
                e.coefficients(),
                e.eccentricity(),
                e.focal(),
                e.focus1(),
                e.focus2(),
                e.parameter(),
                e.area(),
                e.is_direct(),
                e.x_axis(),
                e.y_axis()
            )
        }
        "elips2d_directrix" => {
            let e = a.elips2d();
            out!(e.directrix1()?, e.directrix2()?)
        }
        "elips2d_set_radius" => {
            let (mut e, r) = (a.elips2d(), a.f());
            e.set_major_radius(r)?;
            out!(e)
        }
        "elips2d_set_minor" => {
            let (mut e, r) = (a.elips2d(), a.f());
            e.set_minor_radius(r)?;
            out!(e)
        }
        "elips2d_set" => {
            let (c, x) = (a.elips2d(), a.ax2d());
            let (mut c1, mut c2) = (c, c);
            c1.set_x_axis(&x);
            c2.set_y_axis(&x);
            out!(c1, c2)
        }

        // gp_Hypr2d
        "hypr2d_new" => {
            let (x, ma, mi, sense) = (a.ax2d(), a.f(), a.f(), a.b());
            out!(Hypr2d::new(&x, ma, mi, sense)?)
        }
        "hypr2d_new_ax22d" => {
            let (x, ma, mi) = (a.ax22d(), a.f(), a.f());
            out!(Hypr2d::from_ax22d(&x, ma, mi)?)
        }
        "hypr2d_ops" => {
            let h = a.hypr2d();
            out!(
                h.coefficients(),
                h.focal(),
                h.focus1(),
                h.focus2(),
                h.is_direct(),
                h.x_axis(),
                h.y_axis(),
                h.conjugate_branch1(),
                h.conjugate_branch2(),
                h.other_branch()
            )
        }
        "hypr2d_eccentricity" => {
            let h = a.hypr2d();
            out!(h.eccentricity()?, h.parameter()?)
        }
        "hypr2d_asymptote1" => out!(a.hypr2d().asymptote1()?),
        "hypr2d_asymptote2" => out!(a.hypr2d().asymptote2()?),
        "hypr2d_directrix" => {
            let h = a.hypr2d();
            out!(h.directrix1()?, h.directrix2()?)
        }
        "hypr2d_set_radius" => {
            let (mut h, r) = (a.hypr2d(), a.f());
            h.set_major_radius(r)?;
            out!(h)
        }
        "hypr2d_set_minor" => {
            let (mut h, r) = (a.hypr2d(), a.f());
            h.set_minor_radius(r)?;
            out!(h)
        }
        "hypr2d_set" => {
            let (c, x) = (a.hypr2d(), a.ax2d());
            let (mut c1, mut c2) = (c, c);
            c1.set_x_axis(&x);
            c2.set_y_axis(&x);
            out!(c1, c2)
        }

        // gp_Parab2d
        "parab2d_new" => {
            let (x, f, sense) = (a.ax2d(), a.f(), a.b());
            out!(Parab2d::new(&x, f, sense)?)
        }
        "parab2d_new_ax22d" => {
            let (x, f) = (a.ax22d(), a.f());
            out!(Parab2d::from_ax22d(&x, f)?)
        }
        "parab2d_from_directrix" => {
            let (d, fo, sense) = (a.ax2d(), a.pnt2d(), a.b());
            out!(Parab2d::from_directrix_focus(&d, &fo, sense))
        }
        "parab2d_ops" => {
            let p = a.parab2d();
            out!(
                p.coefficients(),
                p.directrix(),
                p.focus(),
                p.parameter(),
                p.mirror_axis(),
                p.is_direct()
            )
        }
        "parab2d_set_focal" => {
            let (mut p, f) = (a.parab2d(), a.f());
            p.set_focal(f)?;
            out!(p)
        }
        "parab2d_set" => {
            let (c, x) = (a.parab2d(), a.ax2d());
            let mut c1 = c;
            c1.set_mirror_axis(&x);
            out!(c1)
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn gp2d_matches_occt() {
    run("gp2d", eval, |_| 0);
}
