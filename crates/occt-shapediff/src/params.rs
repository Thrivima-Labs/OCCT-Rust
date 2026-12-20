//! The defining numbers of a curve or surface, named, in the order GeomTools writes them (so a difference can be
//! reported as "Cylinder radius" or "BSplineSurface pole[12].y"), and comparison of two such lists.

use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
use occt_gp::{Dir, Pnt};

/// A parameter name: a static label and an optional 1-based index (`-1` for none).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Name(pub &'static str, pub i32);

impl std::fmt::Display for Name {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (base, comp) = match self.0.rsplit_once('.') {
            Some((b, c)) if c.len() == 1 && "xyzw".contains(c) => (b, Some(c)),
            _ => (self.0, None),
        };
        if self.1 >= 0 {
            write!(f, "{base}[{}]", self.1)?;
        } else {
            write!(f, "{base}")?;
        }
        if let Some(c) = comp {
            write!(f, ".{c}")?;
        }
        Ok(())
    }
}

/// The kind of a curve or surface (nested for wrappers, e.g. `Trimmed(BSplineCurve)`), its integers (degrees,
/// counts, multiplicities, flags) and its reals.
#[derive(Clone, Debug, Default)]
pub struct Params {
    pub kind: String,
    pub ints: Vec<(Name, i64)>,
    pub reals: Vec<(Name, f64)>,
}

impl Params {
    fn r(&mut self, n: &'static str, i: i32, v: f64) {
        self.reals.push((Name(n, i), v));
    }
    fn i(&mut self, n: &'static str, i: i32, v: i64) {
        self.ints.push((Name(n, i), v));
    }
    fn pnt(&mut self, n: [&'static str; 3], i: i32, p: &Pnt) {
        self.r(n[0], i, p.x());
        self.r(n[1], i, p.y());
        self.r(n[2], i, p.z());
    }
    fn dir(&mut self, n: [&'static str; 3], d: &Dir) {
        self.r(n[0], -1, d.x());
        self.r(n[1], -1, d.y());
        self.r(n[2], -1, d.z());
    }
}

const LOC: [&str; 3] = ["location.x", "location.y", "location.z"];
const AXIS: [&str; 3] = ["axis.x", "axis.y", "axis.z"];
const XDIR: [&str; 3] = ["xdir.x", "xdir.y", "xdir.z"];
const YDIR: [&str; 3] = ["ydir.x", "ydir.y", "ydir.z"];
const POLE: [&str; 3] = ["pole.x", "pole.y", "pole.z"];

/// The parameters of a 3D curve.
pub fn curve(c: &Curve) -> Params {
    let mut p = Params::default();
    curve_into(c, &mut p);
    p
}

fn curve_into(c: &Curve, p: &mut Params) {
    let kind = c.type_name().trim_start_matches("Geom_").to_string();
    match c {
        Curve::Line(l) => {
            p.kind = kind;
            let a = l.position();
            p.pnt(LOC, -1, a.location());
            p.dir(AXIS, a.direction());
        }
        Curve::Circle(x) => {
            p.kind = kind;
            ax2(p, x.position());
            p.r("radius", -1, x.radius());
        }
        Curve::Ellipse(x) => {
            p.kind = kind;
            ax2(p, x.position());
            p.r("major_radius", -1, x.major_radius());
            p.r("minor_radius", -1, x.minor_radius());
        }
        Curve::Parabola(x) => {
            p.kind = kind;
            ax2(p, x.position());
            p.r("focal", -1, x.focal());
        }
        Curve::Hyperbola(x) => {
            p.kind = kind;
            ax2(p, x.position());
            p.r("major_radius", -1, x.major_radius());
            p.r("minor_radius", -1, x.minor_radius());
        }
        Curve::Bezier(b) => {
            p.kind = kind;
            p.i("rational", -1, b.is_rational() as i64);
            p.i("degree", -1, b.degree() as i64);
            for i in 1..=b.nb_poles() {
                p.pnt(POLE, i, &b.pole(i).unwrap());
                if b.is_rational() {
                    p.r("weight", i, b.weight(i).unwrap());
                }
            }
        }
        Curve::BSpline(b) => {
            p.kind = kind;
            p.i("rational", -1, b.is_rational() as i64);
            p.i("periodic", -1, b.is_periodic() as i64);
            p.i("degree", -1, b.degree() as i64);
            p.i("nb_poles", -1, b.nb_poles() as i64);
            p.i("nb_knots", -1, b.nb_knots() as i64);
            for i in 1..=b.nb_poles() {
                p.pnt(POLE, i, &b.pole(i).unwrap());
                if b.is_rational() {
                    p.r("weight", i, b.weight(i).unwrap());
                }
            }
            for i in 1..=b.nb_knots() {
                p.r("knot", i, b.knot(i).unwrap());
                p.i("mult", i, b.multiplicity(i).unwrap() as i64);
            }
        }
        Curve::Trimmed(t) => {
            p.r("first", -1, t.first_parameter());
            p.r("last", -1, t.last_parameter());
            let mut b = Params::default();
            curve_into(t.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
        Curve::Offset(o) => {
            p.r("offset", -1, o.offset());
            p.dir(["direction.x", "direction.y", "direction.z"], o.direction());
            let mut b = Params::default();
            curve_into(o.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
    }
}

fn ax2(p: &mut Params, a: &occt_gp::Ax2) {
    p.pnt(LOC, -1, a.location());
    p.dir(AXIS, a.direction());
    p.dir(XDIR, a.x_direction());
    p.dir(YDIR, a.y_direction());
}

fn ax3(p: &mut Params, a: &occt_gp::Ax3) {
    p.pnt(LOC, -1, a.location());
    p.dir(AXIS, a.direction());
    p.dir(XDIR, a.x_direction());
    p.dir(YDIR, a.y_direction());
}

/// The parameters of a 2D curve.
pub fn curve2d(c: &Curve2d) -> Params {
    let mut p = Params::default();
    curve2d_into(c, &mut p);
    p
}

fn ax22d(p: &mut Params, a: &occt_gp::Ax22d) {
    p.r("location.x", -1, a.location().x());
    p.r("location.y", -1, a.location().y());
    p.r("xdir.x", -1, a.x_direction().x());
    p.r("xdir.y", -1, a.x_direction().y());
    p.r("ydir.x", -1, a.y_direction().x());
    p.r("ydir.y", -1, a.y_direction().y());
}

fn curve2d_into(c: &Curve2d, p: &mut Params) {
    let kind = c.type_name().trim_start_matches("Geom2d_").to_string();
    match c {
        Curve2d::Line(l) => {
            p.kind = kind;
            p.r("location.x", -1, l.location().x());
            p.r("location.y", -1, l.location().y());
            p.r("direction.x", -1, l.direction().x());
            p.r("direction.y", -1, l.direction().y());
        }
        Curve2d::Circle(x) => {
            p.kind = kind;
            ax22d(p, x.position());
            p.r("radius", -1, x.radius());
        }
        Curve2d::Ellipse(x) => {
            p.kind = kind;
            ax22d(p, x.position());
            p.r("major_radius", -1, x.major_radius());
            p.r("minor_radius", -1, x.minor_radius());
        }
        Curve2d::Parabola(x) => {
            p.kind = kind;
            ax22d(p, x.position());
            p.r("focal", -1, x.focal());
        }
        Curve2d::Hyperbola(x) => {
            p.kind = kind;
            ax22d(p, x.position());
            p.r("major_radius", -1, x.major_radius());
            p.r("minor_radius", -1, x.minor_radius());
        }
        Curve2d::Bezier(b) => {
            p.kind = kind;
            p.i("rational", -1, b.is_rational() as i64);
            p.i("degree", -1, b.degree() as i64);
            for i in 1..=b.nb_poles() {
                let q = b.pole(i).unwrap();
                p.r("pole.x", i, q.x());
                p.r("pole.y", i, q.y());
                if b.is_rational() {
                    p.r("weight", i, b.weight(i).unwrap());
                }
            }
        }
        Curve2d::BSpline(b) => {
            p.kind = kind;
            p.i("rational", -1, b.is_rational() as i64);
            p.i("periodic", -1, b.is_periodic() as i64);
            p.i("degree", -1, b.degree() as i64);
            p.i("nb_poles", -1, b.nb_poles() as i64);
            p.i("nb_knots", -1, b.nb_knots() as i64);
            for i in 1..=b.nb_poles() {
                let q = b.pole(i).unwrap();
                p.r("pole.x", i, q.x());
                p.r("pole.y", i, q.y());
                if b.is_rational() {
                    p.r("weight", i, b.weight(i).unwrap());
                }
            }
            for i in 1..=b.nb_knots() {
                p.r("knot", i, b.knot(i).unwrap());
                p.i("mult", i, b.multiplicity(i).unwrap() as i64);
            }
        }
        Curve2d::Trimmed(t) => {
            p.r("first", -1, t.first_parameter());
            p.r("last", -1, t.last_parameter());
            let mut b = Params::default();
            curve2d_into(t.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
        Curve2d::Offset(o) => {
            p.r("offset", -1, o.offset());
            let mut b = Params::default();
            curve2d_into(o.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
    }
}

/// The parameters of a surface.
pub fn surface(s: &Surface) -> Params {
    let mut p = Params::default();
    surface_into(s, &mut p);
    p
}

fn surface_into(s: &Surface, p: &mut Params) {
    let kind = s.type_name().trim_start_matches("Geom_").to_string();
    match s {
        Surface::Plane(x) => {
            p.kind = kind;
            ax3(p, x.position());
        }
        Surface::Cylinder(x) => {
            p.kind = kind;
            ax3(p, x.position());
            p.r("radius", -1, x.radius());
        }
        Surface::Cone(x) => {
            p.kind = kind;
            ax3(p, x.position());
            p.r("ref_radius", -1, x.ref_radius());
            p.r("semi_angle", -1, x.semi_angle());
        }
        Surface::Sphere(x) => {
            p.kind = kind;
            ax3(p, x.position());
            p.r("radius", -1, x.radius());
        }
        Surface::Torus(x) => {
            p.kind = kind;
            ax3(p, x.position());
            p.r("major_radius", -1, x.major_radius());
            p.r("minor_radius", -1, x.minor_radius());
        }
        Surface::LinearExtrusion(x) => {
            p.dir(["direction.x", "direction.y", "direction.z"], x.direction());
            let mut b = Params::default();
            curve_into(x.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
        Surface::Revolution(x) => {
            p.pnt(LOC, -1, x.location());
            p.dir(["direction.x", "direction.y", "direction.z"], x.direction());
            let mut b = Params::default();
            curve_into(x.basis_curve(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
        Surface::Bezier(b) => {
            p.kind = kind;
            p.i("u_rational", -1, b.is_u_rational() as i64);
            p.i("v_rational", -1, b.is_v_rational() as i64);
            p.i("u_degree", -1, b.u_degree() as i64);
            p.i("v_degree", -1, b.v_degree() as i64);
            let rat = b.is_u_rational() || b.is_v_rational();
            let nv = b.nb_v_poles();
            for i in 1..=b.nb_u_poles() {
                for j in 1..=nv {
                    let k = (i - 1) * nv + j;
                    p.pnt(POLE, k, &b.pole(i, j).unwrap());
                    if rat {
                        p.r("weight", k, b.weight(i, j).unwrap());
                    }
                }
            }
        }
        Surface::BSpline(b) => {
            p.kind = kind;
            p.i("u_rational", -1, b.is_u_rational() as i64);
            p.i("v_rational", -1, b.is_v_rational() as i64);
            p.i("u_periodic", -1, b.is_u_periodic() as i64);
            p.i("v_periodic", -1, b.is_v_periodic() as i64);
            p.i("u_degree", -1, b.u_degree() as i64);
            p.i("v_degree", -1, b.v_degree() as i64);
            p.i("nb_u_poles", -1, b.nb_u_poles() as i64);
            p.i("nb_v_poles", -1, b.nb_v_poles() as i64);
            p.i("nb_u_knots", -1, b.nb_u_knots() as i64);
            p.i("nb_v_knots", -1, b.nb_v_knots() as i64);
            let rat = b.is_u_rational() || b.is_v_rational();
            let nv = b.nb_v_poles();
            for i in 1..=b.nb_u_poles() {
                for j in 1..=nv {
                    let k = (i - 1) * nv + j;
                    p.pnt(POLE, k, &b.pole(i, j).unwrap());
                    if rat {
                        p.r("weight", k, b.weight(i, j).unwrap());
                    }
                }
            }
            for i in 1..=b.nb_u_knots() {
                p.r("u_knot", i, b.u_knot(i).unwrap());
                p.i("u_mult", i, b.u_multiplicity(i).unwrap() as i64);
            }
            for i in 1..=b.nb_v_knots() {
                p.r("v_knot", i, b.v_knot(i).unwrap());
                p.i("v_mult", i, b.v_multiplicity(i).unwrap() as i64);
            }
        }
        Surface::RectangularTrimmed(t) => {
            let (u1, u2, v1, v2) = t.bounds();
            p.r("u1", -1, u1);
            p.r("u2", -1, u2);
            p.r("v1", -1, v1);
            p.r("v2", -1, v2);
            let mut b = Params::default();
            surface_into(t.basis_surface(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
        Surface::Offset(o) => {
            p.r("offset", -1, o.offset());
            let mut b = Params::default();
            surface_into(o.basis_surface(), &mut b);
            p.kind = format!("{kind}({})", b.kind);
            p.ints.extend(b.ints);
            p.reals.extend(b.reals);
        }
    }
}

/// Distance in units in the last place: 0 means bit-identical (+0 and -0 count as equal; NaN equals NaN).
pub fn ulps(a: f64, b: f64) -> u64 {
    if a == b || (a.is_nan() && b.is_nan()) {
        return 0;
    }
    if a.is_nan() || b.is_nan() || a.is_infinite() || b.is_infinite() {
        return u64::MAX;
    }
    let key = |x: f64| {
        let i = x.to_bits() as i64;
        if i < 0 {
            i64::MIN - i
        } else {
            i
        }
    };
    key(a).abs_diff(key(b))
}

/// |a - b|, with equal infinities and NaNs at 0 and a mismatch at +inf.
pub fn abs_diff(a: f64, b: f64) -> f64 {
    if a == b || (a.is_nan() && b.is_nan()) {
        0.0
    } else {
        let d = (a - b).abs();
        if d.is_nan() {
            f64::INFINITY
        } else {
            d
        }
    }
}
