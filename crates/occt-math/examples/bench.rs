//! Benchmark for occt-math against OCCT 8.0.2 (pair: oracle/math_bench.cpp). Same inputs (splitmix64, seed
//! 0x6d617468), same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the
//! C++ ones.
//!   cargo run --release -p occt-math --example bench
use occt_math::*;
use std::hint::black_box;
use std::time::Instant;

const N: usize = 256;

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
    println!("{name:<22} {best:10.1}  {sum:.17e}");
}

struct Brent {
    p: f64,
}
impl Function for Brent {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let d = x - self.p;
        *f = d * d + 0.1 * d * d * d * d + 0.05 * (3.0 * x).sin();
        true
    }
}
struct Expo {
    p: f64,
}
impl Function for Expo {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        *f = (self.p * x).exp() * x.cos();
        true
    }
}
struct Sys {
    p: f64,
}
impl FunctionSet for Sys {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let mut d = Matrix::new(1, 2, 1, 2);
        self.values(x, f, &mut d)
    }
}
impl FunctionSetWithDerivatives for Sys {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 2);
        self.values(x, &mut f, d)
    }
    fn values(&mut self, xv: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let (x, y) = (xv[1], xv[2]);
        f[1] = x * x + y * y - self.p;
        f[2] = x.exp() + y - 1.0;
        d[(1, 1)] = 2.0 * x;
        d[(1, 2)] = 2.0 * y;
        d[(2, 1)] = x.exp();
        d[(2, 2)] = 1.0;
        true
    }
}

fn mats(g: &mut Rng, n: usize) -> Vec<f64> {
    let mut v = vec![0.0; N * n * n];
    for k in 0..N {
        for i in 0..n {
            for j in 0..n {
                v[(k * n + i) * n + j] = g.uniform(-1., 1.) + if i == j { n as f64 } else { 0.0 };
            }
        }
    }
    v
}

fn main() {
    let mut g = Rng(0x6d617468);
    let (m3, m6, m20) = (mats(&mut g, 3), mats(&mut g, 6), mats(&mut g, 20));
    let rhs: Vec<f64> = (0..N * 20).map(|_| g.uniform(-5., 5.)).collect();
    let (mut q, mut pp, mut st) = (vec![0.0; N * 5], vec![0.0; N], vec![0.0; N * 2]);
    for i in 0..N {
        let (a, b, c, d) = (g.uniform(-3., 3.), g.uniform(-3., 3.), g.uniform(-3., 3.), g.uniform(-3., 3.));
        q[5 * i] = 1.;
        q[5 * i + 1] = -(a + b + c + d);
        q[5 * i + 2] = a * b + a * c + a * d + b * c + b * d + c * d;
        q[5 * i + 3] = -(a * b * c + a * b * d + a * c * d + b * c * d);
        q[5 * i + 4] = a * b * c * d;
        pp[i] = g.uniform(0.5, 3.);
        st[2 * i] = g.uniform(-1.5, 1.5);
        st[2 * i + 1] = g.uniform(-1.5, 1.5);
    }
    let gauss = |m: &[f64], n: usize, i: usize| {
        let a = Matrix::from_rows(1, 1, n, n, &m[i * n * n..(i + 1) * n * n]);
        let b = Vector::from_slice(1, &rhs[i * 20..i * 20 + n]);
        let mut x = Vector::new(1, n as i32);
        let lu = Gauss::new(&a, 1.0e-20).unwrap();
        lu.solve(&b, &mut x).unwrap();
        x[1] + x[n as i32]
    };
    bench("gauss_solve_3x3", 400, |i| gauss(&m3, 3, i));
    bench("gauss_solve_6x6", 200, |i| gauss(&m6, 6, i));
    bench("gauss_solve_20x20", 10, |i| gauss(&m20, 20, i));
    bench("svd_solve_6x6", 40, |i| {
        let a = Matrix::from_rows(1, 1, 6, 6, &m6[i * 36..(i + 1) * 36]);
        let b = Vector::from_slice(1, &rhs[i * 20..i * 20 + 6]);
        let mut x = Vector::new(1, 6);
        let mut s = Svd::new(&a);
        s.solve(&b, &mut x, 1.0e-6).unwrap();
        x[1] + x[6]
    });
    bench("quartic_roots", 400, |i| {
        let r = DirectPolynomialRoots::quartic(q[5 * i], q[5 * i + 1], q[5 * i + 2], q[5 * i + 3], q[5 * i + 4]);
        let mut s = r.nb_solutions() as f64;
        for k in 1..=r.nb_solutions() {
            s += r.value(k).unwrap();
        }
        s
    });
    bench("brent_minimum", 100, |i| {
        let mut f = Brent { p: pp[i] };
        let mut b = BrentMinimum::new(1e-10, 100, 1e-12);
        b.perform(&mut f, pp[i] - 1.0, pp[i], pp[i] + 1.0);
        b.location().unwrap()
    });
    bench("function_set_root_2x2", 40, |i| {
        let mut f = Sys { p: pp[i] };
        let tol = Vector::with_value(1, 2, 1e-10);
        let s0 = Vector::from_slice(1, &st[2 * i..2 * i + 2]);
        let mut r = FunctionSetRoot::with_tolerance(&f, &tol, 100);
        r.perform(&mut f, &s0, false);
        if r.is_done() {
            r.root().unwrap()[1]
        } else {
            0.0
        }
    });
    bench("newton_set_root_2x2", 40, |i| {
        let mut f = Sys { p: pp[i] };
        let tol = Vector::with_value(1, 2, 1e-10);
        let s0 = Vector::from_slice(1, &st[2 * i..2 * i + 2]);
        let mut r = NewtonFunctionSetRoot::with_tolerance(&f, &tol, 1e-10, 100);
        r.perform(&mut f, &s0);
        if r.is_done() {
            r.root().unwrap()[1]
        } else {
            0.0
        }
    });
    bench("gauss_integration_10", 200, |i| {
        let mut f = Expo { p: pp[i] };
        GaussSingleIntegration::new(&mut f, 0.0, 2.0, 10).value().unwrap()
    });
    bench("kronrod_adaptive_15", 20, |i| {
        let mut f = Expo { p: pp[i] };
        KronrodSingleIntegration::with_tolerance(&mut f, 0.0, 6.0, 15, 1e-12, 50).value().unwrap()
    });
}
