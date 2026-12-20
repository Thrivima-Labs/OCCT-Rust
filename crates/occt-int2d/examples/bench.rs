//! Benchmark for occt-int2d against OCCT 8.0.2 (pair: oracle/int2d_bench.cpp). Same inputs (splitmix64, seed
//! 0x1d2b), same loops. Prints "<op> <ns/op> <checksum>" with the best of 5 runs; the checksums must equal the
//! C++ ones.
//!   cargo run --release -p occt-int2d --example bench
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_gp::{elclib, Ax2d, Circ2d, Dir2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d};
use occt_int2d::{Domain, IntConicConic, InterCurveCurve, Intersection};
use std::f64::consts::PI;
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
    fn ax(&mut self) -> Ax2d {
        let (x, y, a) = (self.uniform(-1.0, 1.0), self.uniform(-1.0, 1.0), self.uniform(-PI, PI));
        Ax2d::new(Pnt2d::new(x, y), Dir2d::new(a.cos(), a.sin()).unwrap())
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
    println!("{name:<28} {best:10.2}  {sum:.17e}");
}

fn sum(i: &Intersection) -> f64 {
    let mut s = i.points().len() as f64 + 10.0 * i.segments().len() as f64;
    for p in i.points() {
        s += p.param_on_first();
    }
    s
}

fn main() {
    let mut r = Rng(0x1d2b);
    let (mut l1, mut l2, mut c1, mut c2, mut e1, mut e2, mut p, mut h) =
        (vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    for _ in 0..N {
        let a = r.ax();
        l1.push(Lin2d::new(*a.location(), *a.direction()));
        let a = r.ax();
        l2.push(Lin2d::new(*a.location(), *a.direction()));
        let a = r.ax();
        c1.push(Circ2d::new(&a, r.uniform(0.5, 2.0), true).unwrap());
        let a = r.ax();
        c2.push(Circ2d::new(&a, r.uniform(0.5, 2.0), true).unwrap());
        let a = r.ax();
        let (ma, mb) = (r.uniform(1.0, 2.0), r.uniform(0.3, 1.0));
        e1.push(Elips2d::new(&a, ma, mb, true).unwrap());
        let a = r.ax();
        let (ma, mb) = (r.uniform(1.0, 2.0), r.uniform(0.3, 1.0));
        e2.push(Elips2d::new(&a, ma, mb, true).unwrap());
        let a = r.ax();
        p.push(Parab2d::new(&a, r.uniform(0.2, 1.0), true).unwrap());
        let a = r.ax();
        let (ma, mb) = (r.uniform(0.5, 1.5), r.uniform(0.5, 1.5));
        h.push(Hypr2d::new(&a, ma, mb, true).unwrap());
    }
    let t = 1e-7;
    let dom = |pa: Pnt2d, a: f64, pb: Pnt2d, b: f64| Domain::new(&pa, a, t, &pb, b, t);
    let dlin = |l: &Lin2d| dom(elclib::value_lin2d(-5.0, l), -5.0, elclib::value_lin2d(5.0, l), 5.0);
    let dcirc = |c: &Circ2d| {
        let mut d = dom(elclib::value_circ2d(0.0, c), 0.0, elclib::value_circ2d(2.0 * PI, c), 2.0 * PI);
        d.set_equivalent_parameters(0.0, 2.0 * PI).unwrap();
        d
    };
    let delips = |c: &Elips2d| {
        let mut d = dom(elclib::value_elips2d(0.0, c), 0.0, elclib::value_elips2d(2.0 * PI, c), 2.0 * PI);
        d.set_equivalent_parameters(0.0, 2.0 * PI).unwrap();
        d
    };
    let dparab = |c: &Parab2d| dom(elclib::value_parab2d(-3.0, c), -3.0, elclib::value_parab2d(3.0, c), 3.0);
    let dhypr = |c: &Hypr2d| dom(elclib::value_hypr2d(-2.0, c), -2.0, elclib::value_hypr2d(2.0, c), 2.0);
    let mut ii = IntConicConic::new();
    macro_rules! cc {
        ($name:expr, $reps:expr, $m:ident, $a:ident, $da:ident, $b:ident, $db:ident) => {
            bench($name, $reps, |i| {
                ii.$m(&$a[i], &$da(&$a[i]), &$b[i], &$db(&$b[i]), t, t).unwrap();
                sum(&ii)
            })
        };
    }
    cc!("cc_lin_lin", 200, perform_lin_lin, l1, dlin, l2, dlin);
    cc!("cc_lin_circ", 100, perform_lin_circ, l1, dlin, c1, dcirc);
    cc!("cc_circ_circ", 100, perform_circ_circ, c1, dcirc, c2, dcirc);
    cc!("cc_lin_elips", 50, perform_lin_elips, l1, dlin, e1, delips);
    cc!("cc_circ_elips", 5, perform_circ_elips, c1, dcirc, e1, delips);
    cc!("cc_elips_elips", 5, perform_elips_elips, e1, delips, e2, delips);
    cc!("cc_lin_parab", 5, perform_lin_parab, l1, dlin, p, dparab);
    cc!("cc_lin_hypr", 5, perform_lin_hypr, l1, dlin, h, dhypr);
    cc!("cc_circ_parab", 5, perform_circ_parab, c1, dcirc, p, dparab);
    cc!("cc_elips_hypr", 5, perform_elips_hypr, e1, delips, h, dhypr);
    cc!("cc_parab_hypr", 5, perform_parab_hypr, p, dparab, h, dhypr);

    let px = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0];
    let py = [0.0, 2.0, -2.0, 2.0, -2.0, 2.0, 0.0];
    let poles: Vec<Pnt2d> = (0..7).map(|k| Pnt2d::new(px[k] * 0.5, py[k] * 0.5)).collect();
    let knots: Vec<f64> = (0..5).map(|k| k as f64).collect();
    let mults = vec![4, 1, 1, 1, 4];
    let bs: HCurve2d = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, knots, mults, 3, false).unwrap()));
    let mut gl: Vec<HCurve2d> = vec![];
    let mut gc: Vec<HCurve2d> = vec![];
    for i in 0..N {
        let line: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(*l1[i].position())));
        gl.push(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(line, -5.0, 5.0, true, true).unwrap())));
        gc.push(Arc::new(Curve2d::Circle(Circle2d::from_ax22d(*c1[i].axis(), c1[i].radius()).unwrap())));
    }
    let api = |a: &InterCurveCurve| {
        let mut s = a.nb_points() as f64 + 10.0 * a.nb_segments() as f64;
        for q in a.intersector().points() {
            s += q.param_on_first();
        }
        s
    };
    bench("api_bspl_line", 2, |i| api(&InterCurveCurve::new(&bs, &gl[i], t).unwrap()));
    bench("api_bspl_circle", 1, |i| api(&InterCurveCurve::new(&bs, &gc[i], t).unwrap()));
    bench("api_line_circle", 20, |i| api(&InterCurveCurve::new(&gl[i], &gc[i], t).unwrap()));
    // freeform / freeform (IntCurve_IntPolyPolyGen): the B-spline against a cubic Bezier along each line
    let gb: Vec<HCurve2d> = (0..N)
        .map(|i| {
            let o = l1[i].location();
            let d = l1[i].direction();
            let a = [-3.0, -1.0, 1.0, 3.0];
            let b = [0.0, 1.0, -1.0, 0.0];
            let bp: Vec<Pnt2d> = (0..4)
                .map(|k| Pnt2d::new(o.x() + a[k] * d.x() - b[k] * d.y(), o.y() + a[k] * d.y() + b[k] * d.x()))
                .collect();
            Arc::new(Curve2d::Bezier(BezierCurve2d::new(bp).unwrap())) as HCurve2d
        })
        .collect();
    bench("api_bspl_bezier", 1, |i| api(&InterCurveCurve::new(&bs, &gb[i], t).unwrap()));
}
