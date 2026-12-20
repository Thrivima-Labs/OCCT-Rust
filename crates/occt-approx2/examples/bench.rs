//! Benchmark for occt-approx2 against OCCT 8.0.2 (pair: oracle/approx2_bench.cpp). Same inputs (splitmix64, seed
//! 0xa2b3), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the
//! C++ ones.
//!   cargo run --release -p occt-approx2 --example bench
use occt_approx::app_par_curves::{bernstein, Constraint, ConstraintCouple, MultiCurve, MultiPoint};
use occt_approx::line_tool::{MultiLine, MultiPointConstraint};
use occt_approx::GeomApiInterpolate;
use occt_approx2::approx_curve::ApproxCurve3d;
use occt_approx2::approx_curve_on_surface::ApproxCurveOnSurface;
use occt_approx2::approx_same_parameter::SameParameter;
use occt_approx2::math_uzawa::Uzawa;
use occt_approx2::plib_jacobi::JacobiPolynomial;
use occt_approx2::resol_constraint::ResolConstraint;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineCurve, BSplineSurface, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, HCurve, HSurface, Shape};
use occt_gp::{Pnt, Pnt2d};
use occt_math::{Matrix, Vector};
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 32;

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
    println!("{name:<26} {best:11.0}  {sum:.17e}");
}

fn vsum(v: &Vector) -> f64 {
    let mut s = 0.0;
    for i in v.lower()..=v.upper() {
        s += v[i];
    }
    s
}
fn sum2(c: &BSplineCurve2d) -> f64 {
    c.poles().iter().map(|p| p.x() + p.y()).sum()
}
fn sum3(c: &BSplineCurve) -> f64 {
    c.poles().iter().map(|p| p.x() + p.y() + p.z()).sum()
}

struct Edge {
    s: HSurface,
    c2d: HCurve2d,
    c3d: HCurve,
}

fn main() {
    let mut r = Rng(0xa2b3);
    // N edges: a bicubic B-spline patch on [0, 7]^2, a cubic pcurve across it on [0, 1], and a 3D curve
    // interpolated through the surface points at a reparametrised pcurve (so SameParameter has work to do).
    let deg = 3;
    let nks = 8usize;
    let nps = nks + deg as usize - 1;
    let ks: Vec<f64> = (0..nks).map(|i| i as f64).collect();
    let ms: Vec<i32> = (0..nks).map(|i| if i == 0 || i == nks - 1 { deg + 1 } else { 1 }).collect();
    let mut edges = Vec::new();
    for _ in 0..N {
        let mut sp = Vec::with_capacity(nps * nps);
        for i in 1..=nps {
            for j in 1..=nps {
                sp.push(Pnt::new(i as f64, j as f64, r.uniform(-1., 1.)));
            }
        }
        let s: HSurface = Arc::new(BSplineSurface::new(&sp, nps, &ks, &ks, &ms, &ms, deg, deg, false, false).unwrap().into());
        let p2: Vec<Pnt2d> = (0..6)
            .map(|k| Pnt2d::new(0.5 + 6.0 * k as f64 / 5.0 + r.uniform(-0.3, 0.3), r.uniform(0.5, 6.5)))
            .collect();
        let c2 = BSplineCurve2d::new(p2, vec![0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], vec![4, 1, 1, 4], 3, false).unwrap();
        let c2d: HCurve2d = Arc::new(Curve2d::BSpline(c2));
        let sa = GeomAdaptorSurface::new(&s).unwrap();
        let amp = r.uniform(0.02, 0.08);
        let pts: Vec<Pnt> = (0..25)
            .map(|j| {
                let t = j as f64 / 24.0;
                let w = t + amp * (std::f64::consts::PI * t).sin();
                let uv = c2d.value(w).unwrap();
                sa.value(uv.x(), uv.y()).unwrap()
            })
            .collect();
        let mut it = GeomApiInterpolate::new(&pts, false, 1e-7).unwrap();
        it.perform().unwrap();
        let c3d: HCurve = Arc::new(it.curve().unwrap().into());
        edges.push(Edge { s, c2d, c3d });
    }

    bench("SameParameter", 2, |i| {
        let e = &edges[i];
        let sp = SameParameter::new(&e.c3d, &e.c2d, &e.s, 1e-5).unwrap();
        let mut s = sp.tol_reached();
        if let Some(c) = sp.curve2d() {
            if let Curve2d::BSpline(b) = &**c {
                s += sum2(b);
            }
        }
        s
    });
    bench("Approx_CurveOnSurface", 2, |i| {
        let e = &edges[i];
        let a = ApproxCurveOnSurface::new(
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, 0.0, 1.0).unwrap()),
            SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap()),
            0.0,
            1.0,
            1e-5,
            Shape::C1,
            14,
            16,
            false,
            false,
        )
        .unwrap();
        a.max_error_3d() + a.curve3d().map(sum3).unwrap_or(0.0) + a.curve2d().map(sum2).unwrap_or(0.0)
    });
    bench("Approx_Curve3d C2", 2, |i| {
        let e = &edges[i];
        let ad = CurveAdaptor::Geom(GeomAdaptorCurve::new(&e.c3d).unwrap());
        let a = ApproxCurve3d::new(&ad, 1e-7, Shape::C2, 30, 9).unwrap();
        a.max_error() + a.curve().map(sum3).unwrap_or(0.0)
    });

    let jac: Vec<Vec<f64>> = (0..N).map(|_| (0..3 * 31).map(|_| r.uniform(-1., 1.) * 1e-3).collect()).collect();
    let jp = JacobiPolynomial::new(30, Shape::C1).unwrap();
    bench("Jacobi ReduceDegree 30", 200, |i| {
        let (d, e) = jp.reduce_degree(3, 20, 1e-6, &jac[i]);
        d as f64 + e
    });
    bench("Jacobi ToCoefficients 30", 200, |i| {
        let mut c = vec![0.0; 3 * 31];
        jp.to_coefficients(3, 30, &jac[i], &mut c);
        c.iter().sum()
    });

    // Uzawa: 12 equality rows x 40 columns (direct), and 6 + 6 rows with inequalities (dual iteration)
    let mk = |r: &mut Rng, nl: i32, nc: i32| {
        let mut c = Matrix::new(1, nl, 1, nc);
        for i in 1..=nl {
            for j in 1..=nc {
                c[(i, j)] = r.uniform(-3., 3.);
            }
        }
        let s = Vector::from_slice(1, &(0..nl).map(|_| r.uniform(-5., 5.)).collect::<Vec<_>>());
        let x = Vector::from_slice(1, &(0..nc).map(|_| r.uniform(-5., 5.)).collect::<Vec<_>>());
        (c, s, x)
    };
    let sys: Vec<_> = (0..N).map(|_| mk(&mut r, 12, 40)).collect();
    bench("Uzawa direct 12x40", 50, |i| {
        let (c, s, x) = &sys[i];
        let u = Uzawa::new(c, s, x, 1e-9, 1e-9, 500).unwrap();
        vsum(u.value().unwrap()) + vsum(u.duale())
    });
    bench("Uzawa iterative 6+6 x40", 5, |i| {
        let (c, s, x) = &sys[i];
        let u = Uzawa::with_inequalities(c, s, x, 6, 6, 1e-6, 1e-4, 300).unwrap();
        u.nb_iterations().map(|n| n as f64).unwrap_or(-1.0) + vsum(u.duale())
    });

    // ResolConstraint: one 3D line of 30 points, Bezier degree 7, PassPoints at the ends and the middle, a tangent
    // at point 10.
    let np = 30;
    let dg = 7;
    let lines: Vec<(MultiLine, Vec<[f64; 3]>)> = (0..N)
        .map(|_| {
            let mut ml = MultiLine::new(np).unwrap();
            for i in 1..=np {
                let t = (i - 1) as f64 / (np - 1) as f64;
                let mut m = MultiPointConstraint::from_points(
                    vec![[10. * t + r.uniform(-0.1, 0.1), (3. * t).sin() + r.uniform(-0.1, 0.1), r.uniform(-0.5, 0.5)]],
                    vec![],
                );
                if i == 10 {
                    m.set_tang(1, [1.0, r.uniform(-0.5, 0.5), r.uniform(-0.5, 0.5)]).unwrap();
                }
                ml.set_value(i, m).unwrap();
            }
            let sc: Vec<[f64; 3]> = (0..=dg).map(|_| [r.uniform(-1., 11.), r.uniform(-2., 2.), r.uniform(-2., 2.)]).collect();
            (ml, sc)
        })
        .collect();
    let cons = vec![
        ConstraintCouple::new(1, Constraint::from_i32(1)),
        ConstraintCouple::new(10, Constraint::from_i32(2)),
        ConstraintCouple::new(15, Constraint::from_i32(1)),
        ConstraintCouple::new(np, Constraint::from_i32(1)),
    ];
    let u = Vector::from_slice(1, &(0..np).map(|i| i as f64 / (np - 1) as f64).collect::<Vec<_>>());
    let mut a = Matrix::new(1, np, 1, dg + 1);
    let mut da = Matrix::new(1, np, 1, dg + 1);
    bernstein(dg + 1, &u, &mut a, &mut da);
    bench("ResolConstraint 30/d7", 50, |i| {
        let (ml, sc0) = &lines[i];
        let mut sc = MultiCurve::new(dg + 1);
        for (j, p) in sc0.iter().enumerate() {
            let mut mp = MultiPoint::new(1, 0);
            mp.set_point(1, *p);
            sc.set_value(j as i32 + 1, mp).unwrap();
        }
        let rc = ResolConstraint::new(ml, &mut sc, 1, np, &cons, &a, &da, 1e-9).unwrap();
        let p = sc.value(4).point(1);
        vsum(rc.duale()) + p[0] + p[1] + p[2]
    });
}
