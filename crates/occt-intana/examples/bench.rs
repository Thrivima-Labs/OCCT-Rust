//! Timing of occt-intana, the Rust side of oracle/intana_bench.cpp: the same inputs (splitmix64, seed 0x1a7abe;
//! at even i surfaces in general position, at odd i coaxial on one shared axis), the same loops. Prints
//! "<op> <ns/op> <checksum>", best of 5 runs; the checksums must equal the C++ ones.
//!
//!   cargo run -p occt-intana --release --example bench
//!   make -C oracle bin/intana_bench && oracle/bin/intana_bench
use occt_gp::*;
use occt_intana::{IntConicQuad, IntQuadQuad, QuadQuadGeo, Quadric, ResultType};
use std::hint::black_box;
use std::time::Instant;

const N: usize = 256;

struct G {
    s: u64,
    coax: bool,
    axis: Ax1,
}
impl G {
    fn next(&mut self) -> u64 {
        self.s = self.s.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.s;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn u(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9007199254740992.0))
    }
    fn pnt(&mut self) -> Pnt {
        let (x, y, z) = (self.u(-1.0, 1.0), self.u(-1.0, 1.0), self.u(-1.0, 1.0));
        Pnt::new(x, y, z)
    }
    fn dir(&mut self) -> Dir {
        let (x, y, z) = (self.u(-1.0, 1.0), self.u(-1.0, 1.0), self.u(-1.0, 1.0));
        Dir::new(x, y, z).unwrap()
    }
    fn ax3(&mut self) -> Ax3 {
        let (p, n) = if self.coax {
            let t = self.u(-1.0, 1.0);
            let a = self.axis;
            (Pnt::from_xyz(a.location().xyz() + t * a.direction().xyz()), *a.direction())
        } else {
            let p = self.pnt();
            (p, self.dir())
        };
        let v = self.dir();
        Ax3::new(p, n, v).unwrap()
    }
    fn ax2(&mut self) -> Ax2 {
        let (p, n, v) = (self.pnt(), self.dir(), self.dir());
        Ax2::new(p, n, v).unwrap()
    }
    fn pln(&mut self) -> Pln {
        Pln::new(self.ax3())
    }
    fn cyl(&mut self) -> Cylinder {
        let a = self.ax3();
        Cylinder::new(a, self.u(0.5, 2.0)).unwrap()
    }
    fn sph(&mut self) -> Sphere {
        let a = self.ax3();
        Sphere::new(a, self.u(0.5, 2.0)).unwrap()
    }
    fn cone(&mut self) -> Cone {
        let a = self.ax3();
        let ang = self.u(0.2, 1.2);
        Cone::new(a, ang, self.u(0.0, 1.0)).unwrap()
    }
    fn tor(&mut self) -> Torus {
        let a = self.ax3();
        let r = self.u(2.0, 3.0);
        Torus::new(a, r, self.u(0.3, 1.0)).unwrap()
    }
    fn lin(&mut self) -> Lin {
        let p = self.pnt();
        Lin::from_pnt_dir(p, self.dir())
    }
    fn circ(&mut self) -> Circ {
        let a = self.ax2();
        Circ::new(a, self.u(0.5, 2.0)).unwrap()
    }
    fn elips(&mut self) -> Elips {
        let a = self.ax2();
        let m = self.u(0.3, 1.0);
        Elips::new(a, m * self.u(1.0, 3.0), m).unwrap()
    }
}

fn qqg(q: &QuadQuadGeo) -> f64 {
    if !q.is_done() {
        return -1.0;
    }
    let ty = q.type_inter().unwrap();
    let nb = q.nb_solutions().unwrap();
    let mut s = (nb + 10 * ty as i32) as f64;
    if ty == ResultType::Point && nb > 0 {
        s += q.point(1).unwrap().x();
    }
    s
}
fn icq(q: &IntConicQuad) -> f64 {
    if !q.is_done() || q.is_parallel().unwrap() || q.is_in_quadric().unwrap() {
        return -1.0;
    }
    let nb = q.nb_points().unwrap();
    let mut s = nb as f64;
    if nb > 0 {
        s += q.point(1).unwrap().x() + q.param_on_conic(1).unwrap();
    }
    s
}
fn iqq(q: &IntQuadQuad) -> f64 {
    if !q.is_done() || q.identical_elements().unwrap() {
        return -1.0;
    }
    let nb = q.nb_curve().unwrap();
    let mut s = (nb + 10 * q.nb_pnt().unwrap()) as f64;
    for i in 1..=nb {
        let (a, b) = q.curve(i).unwrap().domain().unwrap();
        s += b - a;
    }
    s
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
        sum = s / reps as f64;
    }
    // %.16e on the C++ side; Rust prints the exponent without sign padding, so normalise it.
    let t = format!("{sum:.16e}");
    let (m, ex) = t.split_once('e').unwrap();
    let ex: i32 = ex.parse().unwrap();
    println!("{name:<14} {best:>10.1} {m}e{}{:02}", if ex < 0 { '-' } else { '+' }, ex.abs());
}

fn main() {
    let mut g = G { s: 0x1a7abe, coax: false, axis: Ax1::default() };
    let (mut p1, mut p2, mut c1, mut c2, mut s1, mut s2) = (vec![], vec![], vec![], vec![], vec![], vec![]);
    let (mut k1, mut k2, mut t1, mut t2, mut l, mut o, mut e) = (vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    for i in 0..N {
        g.coax = i % 2 == 1;
        let org = g.pnt();
        let d = g.dir();
        g.axis = Ax1::new(org, d);
        p1.push(g.pln());
        p2.push(g.pln());
        c1.push(g.cyl());
        c2.push(g.cyl());
        s1.push(g.sph());
        s2.push(g.sph());
        k1.push(g.cone());
        k2.push(g.cone());
        t1.push(g.tor());
        t2.push(g.tor());
        l.push(g.lin());
        o.push(g.circ());
        e.push(g.elips());
    }
    let (ta, t) = (1e-12, 1e-7);
    const R: usize = 200;
    bench("pln_pln", R, |i| qqg(&QuadQuadGeo::pln_pln(&p1[i], &p2[i], ta, t)));
    bench("pln_cyl", R, |i| qqg(&QuadQuadGeo::pln_cylinder(&p1[i], &c1[i], ta, t, 0.0)));
    bench("pln_sph", R, |i| qqg(&QuadQuadGeo::pln_sphere(&p1[i], &s1[i])));
    bench("pln_cone", R, |i| qqg(&QuadQuadGeo::pln_cone(&p1[i], &k1[i], ta, t)));
    bench("cyl_cyl", R, |i| qqg(&QuadQuadGeo::cylinder_cylinder(&c1[i], &c2[i], t)));
    bench("cyl_sph", R, |i| qqg(&QuadQuadGeo::cylinder_sphere(&c1[i], &s1[i], t)));
    bench("cyl_cone", R, |i| qqg(&QuadQuadGeo::cylinder_cone(&c1[i], &k1[i], t)));
    bench("sph_sph", R, |i| qqg(&QuadQuadGeo::sphere_sphere(&s1[i], &s2[i], t)));
    bench("sph_cone", R, |i| qqg(&QuadQuadGeo::sphere_cone(&s1[i], &k1[i], t)));
    bench("cone_cone", R, |i| qqg(&QuadQuadGeo::cone_cone(&k1[i], &k2[i], t)));
    bench("pln_tor", R, |i| qqg(&QuadQuadGeo::pln_torus(&p1[i], &t1[i], t)));
    bench("cyl_tor", R, |i| qqg(&QuadQuadGeo::cylinder_torus(&c1[i], &t1[i], t)));
    bench("cone_tor", R, |i| qqg(&QuadQuadGeo::cone_torus(&k1[i], &t1[i], t)));
    bench("sph_tor", R, |i| qqg(&QuadQuadGeo::sphere_torus(&s1[i], &t1[i], t)));
    bench("tor_tor", R, |i| qqg(&QuadQuadGeo::torus_torus(&t1[i], &t2[i], t)));
    bench("icq_lin_cyl", R, |i| icq(&IntConicQuad::lin_quadric(&l[i], &Quadric::from_cylinder(&c1[i]))));
    bench("icq_lin_pln", R, |i| icq(&IntConicQuad::lin_pln(&l[i], &p1[i], ta, t, 0.0)));
    bench("icq_circ_sph", R, |i| icq(&IntConicQuad::circ_quadric(&o[i], &Quadric::from_sphere(&s1[i]))));
    bench("icq_circ_pln", R, |i| icq(&IntConicQuad::circ_pln(&o[i], &p1[i], ta, t)));
    bench("icq_elips_cone", R, |i| icq(&IntConicQuad::elips_quadric(&e[i], &Quadric::from_cone(&k1[i]))));
    bench("iqq_cyl_cyl", 20, |i| iqq(&IntQuadQuad::cylinder(&c1[i], &Quadric::from_cylinder(&c2[i]), t)));
    bench("iqq_cyl_sph", 20, |i| iqq(&IntQuadQuad::cylinder(&c1[i], &Quadric::from_sphere(&s1[i]), t)));
    bench("iqq_cone_cone", 20, |i| iqq(&IntQuadQuad::cone(&k1[i], &Quadric::from_cone(&k2[i]), t)));
    bench("iqq_cone_sph", 20, |i| iqq(&IntQuadQuad::cone(&k1[i], &Quadric::from_sphere(&s1[i]), t)));
}
