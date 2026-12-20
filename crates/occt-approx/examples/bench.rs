//! Benchmark for occt-approx against OCCT 8.0.2 (pair: oracle/approx_bench.cpp). Same inputs (splitmix64, seed
//! 0xa9910b), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the
//! C++ ones.
//!   cargo run --release -p occt-approx --example bench
use occt_approx::app_par_curves::Constraint;
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::compute_line::ComputeLine;
use occt_approx::least_square::LeastSquare;
use occt_approx::line_tool::MultiLine;
use occt_approx::points_to_bspline::{approximate, Shape};
use occt_approx::GeomApiInterpolate;
use occt_gp::Pnt;
use occt_math::Vector;
use std::hint::black_box;
use std::time::Instant;

const N: usize = 64;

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

/// A noisy sample of a space curve: np points.
fn sample(r: &mut Rng, np: usize) -> Vec<[f64; 3]> {
    let (a, b, c) = (r.uniform(1., 3.), r.uniform(0.5, 2.), r.uniform(-1., 1.));
    let noise = r.uniform(0., 1e-3);
    let mut out = Vec::with_capacity(np);
    for j in 0..np {
        let t = j as f64 / (np - 1) as f64 * 6.0;
        let x = 10. * t + r.uniform(-noise, noise);
        let y = a * (b * t).sin() + r.uniform(-noise, noise);
        let z = c * t * t + r.uniform(-noise, noise);
        out.push([x, y, z]);
    }
    out
}

fn main() {
    let mut r = Rng(0xa9910b);
    let s40: Vec<Vec<[f64; 3]>> = (0..N).map(|_| sample(&mut r, 40)).collect();
    let s30: Vec<Vec<[f64; 3]>> = (0..N).map(|_| sample(&mut r, 30)).collect();
    let s2: Vec<Vec<[f64; 2]>> = (0..N).map(|_| sample(&mut r, 30).iter().map(|p| [p[0], p[1]]).collect()).collect();

    bench("GeomAPI_Interpolate 40", 20, |i| {
        let p: Vec<Pnt> = s40[i].iter().map(|q| Pnt::new(q[0], q[1], q[2])).collect();
        let mut it = GeomApiInterpolate::new(&p, false, 1e-7).unwrap();
        it.perform().unwrap();
        let c = it.curve().unwrap();
        c.poles().iter().map(|q| q.x() + q.y() + q.z()).sum::<f64>()
    });
    bench("LeastSquare Bezier 30/d6", 50, |i| {
        let ml = MultiLine::from_points3d(&s30[i]);
        let par: Vec<f64> = (0..30).map(|j| j as f64 / 29.0).collect();
        let par = Vector::from_slice(1, &par);
        let mut l = LeastSquare::with_parameters(&ml, 1, 30, Constraint::PassPoint, Constraint::PassPoint, &par, 7);
        l.perform(&par);
        let e = l.error().unwrap();
        l.poles().as_slice().iter().sum::<f64>() + e.0
    });
    bench("PointsToBSpline 3D 40", 5, |i| {
        let f = approximate(&s40[i], ParametrizationType::ChordLength, 3, 8, Shape::C2, 1e-3).unwrap();
        f.poles.iter().map(|q| q[0] + q[1] + q[2]).sum::<f64>() + f.knots.iter().sum::<f64>()
    });
    bench("AppDef_Compute 40 (grad)", 2, |i| {
        let ml = MultiLine::from_points3d(&s40[i]);
        let mut cl = ComputeLine::new(4, 8, 1e-3, 1e-6, 5, true, ParametrizationType::ChordLength, false);
        cl.perform(&ml).unwrap();
        let sp = cl.spline_value().unwrap();
        sp.curve.poles.iter().map(|q| q.p3[0][0] + q.p3[0][1] + q.p3[0][2]).sum::<f64>() + sp.knots().iter().sum::<f64>()
    });
    bench("PointsToBSpline 2D grad", 2, |i| {
        let f = approximate(&s2[i], ParametrizationType::ChordLength, 3, 8, Shape::C2, 1e-2).unwrap();
        f.poles.iter().map(|q| q[0] + q[1]).sum::<f64>() + f.knots.iter().sum::<f64>()
    });
}
