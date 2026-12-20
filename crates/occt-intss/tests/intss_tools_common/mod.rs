//! Shared by the intss_tools* tests: rebuilding the oracle's frames and surfaces, and the query recorder that
//! mirrors oracle/intss_tools_quad.cpp's `Rec` (queries numbered in call order; a failing one, Err or NaN on
//! the Rust side, throw or NaN on OCCT's, adds its id to the failure list instead of values).
#![allow(dead_code)]

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::GeomAdaptorSurface;
use occt_gp::{Ax3, Dir, Pnt, Pnt2d, Vec3};
pub use occt_testkit::{fs, golden, Agreement};
use occt_topo::{Explorer, Face, ShapeEnum};
use serde_json::Value;

pub type R<T> = occt_intss::Result<T>;

pub fn ints(v: &Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect()
}

/// tools::Frame::ax3(): gp_Ax3(P, N, Vx), YReverse when indirect.
pub fn frame(a: &[f64]) -> Ax3 {
    let mut ax = Ax3::new(
        Pnt::new(a[0], a[1], a[2]),
        Dir::new(a[3], a[4], a[5]).unwrap(),
        Dir::new(a[6], a[7], a[8]).unwrap(),
    )
    .unwrap();
    if a[9] != 0.0 {
        ax.y_reverse();
    }
    ax
}

/// The surface of the single face of a .brep text, in a GeomAdaptor_Surface with the given bounds.
pub fn surface(brep: &str, b: &[f64]) -> SurfaceAdaptor {
    let shape = occt_topo::brep_tools::read(brep).unwrap().shape;
    let ex = Explorer::new(&shape, ShapeEnum::Face, ShapeEnum::Shape);
    let face = Face::from_shape_unchecked(ex.current().clone());
    let (s, _) = occt_topo::brep::tool::surface(&face);
    SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(&s.unwrap(), b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap())
}

#[derive(Default)]
pub struct Rec {
    pub v: Vec<f64>,
    pub x: Vec<i64>,
    id: i64,
}

impl Rec {
    pub fn q(&mut self, f: impl FnOnce(&mut Vec<f64>) -> R<()>) {
        let mut t = Vec::new();
        let ok = f(&mut t).is_ok() && !t.iter().any(|x| x.is_nan());
        if ok {
            self.v.extend(t);
        } else {
            self.x.push(self.id);
        }
        self.id += 1;
    }
    /// Compares with the case's "v" and "x"; returns the number of agreed failures.
    pub fn check(&self, c: &Value, agr: &mut Agreement, what: &str) -> usize {
        let x = ints(&c["x"]);
        assert_eq!(self.x, x, "{what}: failing queries differ: {c}");
        agr.check_all(what, &self.v, &fs(&c["v"]));
        x.len()
    }
}

pub trait Put {
    fn put(&self, o: &mut Vec<f64>);
}
impl Put for f64 {
    fn put(&self, o: &mut Vec<f64>) {
        o.push(*self);
    }
}
impl Put for Pnt {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y(), self.z()]);
    }
}
impl Put for Vec3 {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y(), self.z()]);
    }
}
impl Put for Pnt2d {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y()]);
    }
}
impl Put for occt_gp::Dir2d {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y()]);
    }
}
#[macro_export]
macro_rules! put {
    ($o:expr, $($x:expr),+) => {{ $( $crate::intss_tools_common::Put::put(&$x, $o); )+ }};
}

/// A quadric from the oracle's {"k", "a", "r"} (kind 0..4: plane, cylinder, cone, sphere, torus).
pub fn quadric(k: i64, a: &[f64], r: &[f64]) -> occt_intss::intsurf::quadric::Quadric {
    use occt_gp::{Cone, Cylinder, Pln, Sphere, Torus};
    use occt_intss::intsurf::quadric::Quadric;
    let a = frame(a);
    let (p1, p2) = (r[0], r[1]);
    match k {
        0 => Quadric::from_plane(&Pln::new(a)),
        1 => Quadric::from_cylinder(&Cylinder::new(a, p1).unwrap()),
        2 => Quadric::from_cone(&Cone::new(a, p2, p1).unwrap()),
        3 => Quadric::from_sphere(&Sphere::new(a, p1).unwrap()),
        _ => Quadric::from_torus(&Torus::new(a, p1, p2).unwrap()),
    }
}

impl Put for occt_gp::Vec2d {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y()]);
    }
}
