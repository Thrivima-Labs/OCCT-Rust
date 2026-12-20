//! Benchmark for occt-convert against OCCT 8.0.2 (pair: oracle/convert_bench.cpp). Same inputs (splitmix64, seed
//! 0xc0b5), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the
//! C++ ones.
//!   cargo run --release -p occt-convert --example bench
use occt_convert::comp_bezier::CompBezierCurvesToBSplineCurve3d;
use occt_convert::geom_convert as gc;
use occt_convert::{ConicToBSplineCurve, ElementarySurfaceToBSplineSurface, ParameterisationType as PT};
use occt_geom::{BSplineCurve, Circle, Curve, CylindricalSurface, RectangularTrimmedSurface, Surface, TrimmedCurve};
use occt_gp::{Ax2, Ax2d, Ax3, Circ2d, Dir, Dir2d, Elips2d, Hypr2d, Pnt, Pnt2d, Sphere, Torus};
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 1024;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9007199254740992.0))
    }
}

fn bench(name: &str, reps: usize, mut f: impl FnMut(usize) -> f64) {
    let mut best = f64::INFINITY;
    let mut sum = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut s = 0.0;
        for _ in 0..reps {
            for i in 0..N {
                s += f(black_box(i));
            }
        }
        let ns = t0.elapsed().as_nanos() as f64 / (reps * N) as f64;
        best = best.min(ns);
        sum = s;
    }
    black_box(sum);
    println!("{name:<26} {best:9.2}  {sum:.17e}");
}

fn random_curve(r: &mut Rng, x0: f64) -> BSplineCurve {
    let (deg, nk) = (3, 20);
    let mut k = 0.0;
    let mut kv = Vec::new();
    let mut mv = Vec::new();
    for i in 1..=nk {
        kv.push(k);
        k += r.uniform(0.5, 1.5);
        mv.push(if i == 1 || i == nk { deg + 1 } else { 1 });
    }
    let np = nk as usize + deg as usize - 1;
    let mut p: Vec<Pnt> = (0..np)
        .map(|_| {
            let (x, y, z) = (r.uniform(-10., 10.), r.uniform(-10., 10.), r.uniform(-10., 10.));
            Pnt::new(x, y, z)
        })
        .collect();
    p[0] = Pnt::new(x0, 0., 0.);
    p[np - 1] = Pnt::new(x0 + 1., 0., 0.);
    BSplineCurve::new(p, kv, mv, deg, false).unwrap()
}

fn main() {
    let mut r = Rng(0xc0b5);
    let (mut a, mut b, mut c, mut d) = (vec![0.0; N], vec![0.0; N], vec![0.0; N], vec![0.0; N]);
    for i in 0..N {
        a[i] = r.uniform(-3., 3.);
        b[i] = r.uniform(0.5, 6.);
        c[i] = r.uniform(1., 10.);
        d[i] = r.uniform(0.1, 0.9);
    }
    let ax = Ax2d::new(Pnt2d::new(1., 2.), Dir2d::new(0.6, 0.8).unwrap());
    bench("circle_arc_tgt", 20, |i| {
        let cv = ConicToBSplineCurve::circle_arc(&Circ2d::new(&ax, c[i], true).unwrap(), a[i], a[i] + b[i], PT::TgtThetaOver2).unwrap();
        cv.pole(2).unwrap().x()
    });
    bench("circle_arc_polynomial", 20, |i| {
        let cv = ConicToBSplineCurve::circle_arc(&Circ2d::new(&ax, c[i], true).unwrap(), a[i], a[i] + b[i], PT::Polynomial).unwrap();
        cv.pole(2).unwrap().x()
    });
    bench("ellipse_arc_quasiangular", 20, |i| {
        let cv = ConicToBSplineCurve::ellipse_arc(&Elips2d::new(&ax, c[i], c[i] * d[i], true).unwrap(), a[i], a[i] + b[i], PT::QuasiAngular).unwrap();
        cv.pole(2).unwrap().x()
    });
    bench("hyperbola_arc", 20, |i| {
        let cv = ConicToBSplineCurve::hyperbola(&Hypr2d::new(&ax, c[i], c[i] * d[i], true).unwrap(), a[i] * 0.5, a[i] * 0.5 + 1.).unwrap();
        cv.pole(2).unwrap().x()
    });
    let a3 = Ax3::new(Pnt::new(1., 2., 3.), Dir::new(0., 0.6, 0.8).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    bench("sphere_patch", 20, |i| {
        let cv = ElementarySurfaceToBSplineSurface::sphere(&Sphere::new(a3, c[i]).unwrap(), a[i], a[i] + b[i], -d[i], d[i]).unwrap();
        cv.pole(2, 2).unwrap().x()
    });
    bench("torus_full", 20, |i| {
        let cv = ElementarySurfaceToBSplineSurface::torus_full(&Torus::new(a3, c[i], c[i] * d[i]).unwrap());
        cv.pole(2, 2).unwrap().x()
    });
    let mut bez: Vec<Vec<Pnt>> = Vec::new();
    for k in 0..4 {
        let mut p: Vec<Pnt> = (1..=4)
            .map(|j| {
                let (y, z) = (r.uniform(-1., 1.), r.uniform(-1., 1.));
                Pnt::new((k * 3 + j - 1) as f64, y, z)
            })
            .collect();
        if k > 0 {
            p[0] = bez.last().unwrap()[3];
        }
        bez.push(p);
    }
    bench("comp_bezier_curves", 20, |i| {
        let mut cv = CompBezierCurvesToBSplineCurve3d::new(1e-6 * (1 + i % 2) as f64);
        for p in &bez {
            cv.add_curve(p);
        }
        cv.perform().unwrap();
        cv.nb_poles() as f64
    });
    let circ: Arc<Curve> = Arc::new(Curve::Circle(Circle::new(Ax2::new(Pnt::new(1., 2., 3.), Dir::new(0., 0.6, 0.8).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap(), 4.).unwrap()));
    bench("curve_to_bspline_circle", 10, |i| {
        let t = Curve::Trimmed(TrimmedCurve::new(circ.clone(), a[i], a[i] + b[i], true, true).unwrap());
        gc::curve_to_bspline_curve(&t, PT::TgtThetaOver2).unwrap().pole(2).unwrap().x()
    });
    let cyl: Arc<Surface> = Arc::new(Surface::Cylinder(CylindricalSurface::new(a3, 3.).unwrap()));
    bench("surface_to_bspline_cyl", 10, |i| {
        let t = Surface::RectangularTrimmed(RectangularTrimmedSurface::new(cyl.clone(), a[i], a[i] + b[i], -c[i], c[i], true, true).unwrap());
        gc::surface_to_bspline_surface(&t).unwrap().pole(2, 2).unwrap().x()
    });
    let bs = random_curve(&mut r, 0.);
    bench("split_bspline_curve", 10, |i| {
        let (u1, u2) = (1. + d[i], 1. + d[i] + b[i] * 2.);
        gc::split_bspline_curve_params(&bs, u1, u2, 1e-9, true).unwrap().pole(2).unwrap().x()
    });
    bench("bspline_to_bezier", 5, |i| {
        let cv = gc::BSplineCurveToBezierCurve::new(&bs).unwrap();
        cv.arc(1 + (i as i32) % cv.nb_arcs()).unwrap().pole(2).unwrap().x()
    });
    let bs2 = Curve::BSpline(random_curve(&mut r, 1.));
    let bs3 = Curve::BSpline(random_curve(&mut r, 2.));
    let c1 = Curve::BSpline(bs.clone());
    bench("comp_curve_3", 5, |i| {
        let mut cc = gc::CompCurveToBSplineCurve::with_curve(&c1, PT::TgtThetaOver2).unwrap();
        cc.add(&bs2, 1e-7, true, i % 2 == 0, 0).unwrap();
        cc.add(&bs3, 1e-7, false, true, 0).unwrap();
        cc.bspline_curve().unwrap().pole(2).unwrap().x()
    });
}
