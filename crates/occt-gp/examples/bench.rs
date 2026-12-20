//! Benchmark for occt-gp against OCCT 8.0.2 (pair: oracle/gp_bench.cpp). Same inputs (splitmix64, seed 0xbe7c), same
//! loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the C++ ones.
//!   cargo run --release -p occt-gp --example bench
use occt_gp::*;
use std::hint::black_box;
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

fn bench(name: &str, reps: usize, f: impl Fn(usize) -> f64) {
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
    println!("{name:<22} {best:8.2}  {sum:.17e}");
}

fn main() {
    let mut r = Rng(0xbe7c);
    let mut t = Vec::with_capacity(N);
    let mut p = Vec::with_capacity(N);
    let mut a = Vec::with_capacity(N);
    let mut b = Vec::with_capacity(N);
    let mut uu = Vec::with_capacity(N);
    let mut ww = Vec::with_capacity(N);
    for _ in 0..N {
        // Argument evaluation order matches the C++ lambdas (left to right in each call here).
        let pnt = |r: &mut Rng| Pnt::new(r.uniform(-100., 100.), r.uniform(-100., 100.), r.uniform(-100., 100.));
        let dir = |r: &mut Rng| Dir::new(r.uniform(0.1, 1.), r.uniform(-1., 1.), r.uniform(-1., 1.)).unwrap();
        let (mut rot, mut sc) = (Trsf::new(), Trsf::new());
        let c = pnt(&mut r);
        let d = dir(&mut r);
        rot.set_rotation(&Ax1::new(c, d), r.uniform(-3., 3.));
        let c2 = pnt(&mut r);
        sc.set_scale(&c2, r.uniform(0.5, 2.)).unwrap();
        rot.multiply(&sc);
        t.push(rot);
        p.push(pnt(&mut r));
        let o = pnt(&mut r);
        let n = dir(&mut r);
        let x = Dir::new(r.uniform(-1., 1.), r.uniform(0.1, 1.), r.uniform(-1., 1.)).unwrap();
        let a3 = Ax3::new(o, n, x).unwrap();
        a.push(a3);
        b.push(a3.ax2().unwrap());
        uu.push(r.uniform(-3., 3.));
        ww.push(r.uniform(-1., 1.));
    }
    // Semi-angles from memory: a literal would let LLVM fold cos/tan at compile time, which OCCT cannot.
    let sa = black_box(vec![0.5; N]);
    let (t, p, a, b, u, w, sa) = (&t, &p, &a, &b, &uu, &ww, &sa);
    const R: usize = 2000;
    bench("trsf_multiply", R, |i| {
        let mut x = t[i];
        x.multiply(&t[(i + 1) & (N - 1)]);
        x.translation_part().x()
    });
    bench("trsf_apply_pnt", R, |i| p[i].transformed(&t[i]).x());
    bench("ax3_transform", R, |i| a[i].transformed(&t[i]).x_direction().x());
    bench("elslib_plane_value", R, |i| elslib::plane_value(u[i], w[i], &a[i]).x());
    bench("elslib_cylinder_value", R, |i| elslib::cylinder_value(u[i], w[i], &a[i], 3.0).x());
    bench("elslib_cone_value", R, |i| elslib::cone_value(u[i], w[i], &a[i], 3.0, sa[i]).x());
    bench("elslib_sphere_value", R, |i| elslib::sphere_value(u[i], w[i], &a[i], 3.0).x());
    bench("elslib_torus_value", R, |i| elslib::torus_value(u[i], w[i], &a[i], 5.0, 2.0).x());
    let d1 = |(p, a, b): (Pnt, Vec3, Vec3)| p.x() + a.y() + b.z();
    bench("elslib_plane_d1", R, |i| d1(elslib::plane_d1(u[i], w[i], &a[i])));
    bench("elslib_cylinder_d1", R, |i| d1(elslib::cylinder_d1(u[i], w[i], &a[i], 3.0)));
    bench("elslib_cone_d1", R, |i| d1(elslib::cone_d1(u[i], w[i], &a[i], 3.0, sa[i])));
    bench("elslib_sphere_d1", R, |i| d1(elslib::sphere_d1(u[i], w[i], &a[i], 3.0)));
    bench("elslib_torus_d1", R, |i| d1(elslib::torus_d1(u[i], w[i], &a[i], 5.0, 2.0)));
    bench("elclib_line_param", R, |i| elclib::line_parameter(a[i].axis(), &p[i]));
    bench("elclib_circle_param", R, |i| elclib::circle_parameter(&b[i], &p[i]));
    bench("elclib_ellipse_param", R, |i| elclib::ellipse_parameter(&b[i], 5.0, 2.0, &p[i]));
    bench("elclib_hyperbola_param", R, |i| elclib::hyperbola_parameter(&b[i], 5.0, 2.0, &p[i]));
    bench("elclib_parabola_param", R, |i| elclib::parabola_parameter(&b[i], &p[i]));
}
