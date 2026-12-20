//! Benchmark of occt-intss against OCCT 8.0.2 (pair: oracle/intss_bench.cpp). Same inputs (splitmix64, seed
//! 0x1b7e), same loops, single thread; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksum of an
//! intersection is the sum of every line point and vertex coordinate (x + y + z) plus the number of lines; it must
//! equal the C++ one.
//!   cargo run --release -p occt-intss --example bench
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{BezierSurface, ConicalSurface, CylindricalSurface, GeomAdaptorSurface, Plane, SphericalSurface, Surface};
use occt_gp::{Ax3, Dir, Pnt};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::impimp::ImpImpIntersection;
use occt_intss::intpatch::impprm::ImpPrmIntersection;
use occt_intss::intpatch::intersection::Intersection;
use occt_intss::intpatch::line::Line;
use occt_intss::intpatch::prmprm::PrmPrmIntersection;
use occt_intss::intpolyh::PolyhIntersection;
use occt_intss::intwalk::PWalking;
use std::f64::consts::PI;
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 16;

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

fn xyz(p: &Pnt) -> f64 {
    p.x() + p.y() + p.z()
}
fn line_sum(l: &Line) -> f64 {
    let mut s = 0.0;
    if let Some(w) = l.as_wline() {
        for k in 1..=w.nb_pnts() {
            s += xyz(w.point(k).value());
        }
    }
    let mut sv = 0.0;
    for v in l.vertices() {
        sv += xyz(v.value());
    }
    s + sv
}
fn sum_lines(done: bool, lines: &[Line]) -> f64 {
    if !done {
        return -1.0;
    }
    // accumulated in the C++ order
    let mut s = lines.len() as f64;
    for l in lines {
        s += line_sum(l);
    }
    s
}

struct Pair {
    a1: SurfaceAdaptor,
    a2: SurfaceAdaptor,
}
fn adapt(g: Surface, b: [f64; 4]) -> SurfaceAdaptor {
    let h = Arc::new(g);
    SurfaceAdaptor::Geom(if b[1] > b[0] {
        GeomAdaptorSurface::with_bounds(&h, b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap()
    } else {
        GeomAdaptorSurface::new(&h).unwrap()
    })
}
fn rdir(r: &mut Rng) -> Dir {
    loop {
        let (x, y, z) = (r.uniform(-1., 1.), r.uniform(-1., 1.), r.uniform(-1., 1.));
        if x * x + y * y + z * z > 0.04 {
            return Dir::new(x, y, z).unwrap();
        }
    }
}
fn bez(r: &mut Rng, z0: f64) -> Surface {
    let mut p = Vec::with_capacity(16);
    for i in 1..=4 {
        for j in 1..=4 {
            p.push(Pnt::new(i as f64 - 2.5, j as f64 - 2.5, z0 + r.uniform(-1., 1.)));
        }
    }
    Surface::Bezier(BezierSurface::new(&p, 4).unwrap())
}
fn ax(p: Pnt, d: Dir) -> Ax3 {
    Ax3::from_pnt_dir(p, d)
}

fn main() {
    let mut r = Rng(0x1b7e);
    let nb = [0.0; 4];
    let o = Pnt::new(0., 0., 0.);
    let (mut sp, mut cc, mut cs) = (Vec::new(), Vec::new(), Vec::new());
    for _ in 0..N {
        let c = Pnt::new(r.uniform(-1., 1.), r.uniform(-1., 1.), r.uniform(-1., 1.));
        let rad = r.uniform(1., 3.);
        let g1 = Surface::Sphere(SphericalSurface::new(ax(c, Dir::DZ), rad).unwrap());
        let p = Pnt::new(r.uniform(-0.5, 0.5), r.uniform(-0.5, 0.5), r.uniform(-0.5, 0.5));
        let g2 = Surface::Plane(Plane::new(ax(p, rdir(&mut r))));
        sp.push(Pair { a1: adapt(g1, nb), a2: adapt(g2, [-10., 10., -10., 10.]) });
        let (r1, r2, off) = (r.uniform(1., 2.), r.uniform(0.5, 1.5), r.uniform(-0.3, 0.3));
        let g1 = Surface::Cylinder(CylindricalSurface::new(ax(o, Dir::DZ), r1).unwrap());
        let a2 = Ax3::new(Pnt::new(0., off, 0.), Dir::DX, Dir::DY).unwrap();
        let g2 = Surface::Cylinder(CylindricalSurface::new(a2, r2).unwrap());
        let cb = [0., 2. * PI, -5., 5.];
        cc.push(Pair { a1: adapt(g1, cb), a2: adapt(g2, cb) });
        let ang = r.uniform(0.2, 1.0);
        let g1 = Surface::Cone(ConicalSurface::new(ax(o, Dir::DZ), ang, r.uniform(0.5, 2.)).unwrap());
        let g2 = Surface::Sphere(SphericalSurface::new(ax(Pnt::new(0., 0., r.uniform(-1., 1.)), Dir::DZ), r.uniform(1., 3.)).unwrap());
        cs.push(Pair { a1: adapt(g1, [0., 2. * PI, -4., 4.]), a2: adapt(g2, nb) });
    }
    let (mut wk, mut bb, mut pb) = (Vec::new(), Vec::new(), Vec::new());
    let mut wst = Vec::new();
    for _ in 0..N {
        let (h, u0) = (r.uniform(-0.8, 0.8), r.uniform(0.2, 6.));
        let g1 = Surface::Sphere(SphericalSurface::new(ax(o, Dir::DZ), 1.0).unwrap());
        let g2 = Surface::Plane(Plane::new(ax(Pnt::new(0., 0., h), Dir::DZ)));
        wk.push(Pair { a1: adapt(g1, [0., 2. * PI, -PI / 2., PI / 2.]), a2: adapt(g2, [-2., 2., -2., 2.]) });
        let v0 = h.asin();
        let rr = v0.cos();
        wst.push([u0, v0, rr * u0.cos(), rr * u0.sin()]);
        let (b1, b2) = (bez(&mut r, 0.), bez(&mut r, 0.2));
        let bbx = [0., 1., 0., 1.];
        bb.push(Pair { a1: adapt(b1, bbx), a2: adapt(b2, bbx) });
        let g1 = Surface::Plane(Plane::new(ax(Pnt::new(0., 0., r.uniform(-0.5, 0.5)), rdir(&mut r))));
        let g2 = bez(&mut r, 0.);
        pb.push(Pair { a1: adapt(g1, [-5., 5., -5., 5.]), a2: adapt(g2, bbx) });
    }
    let impimp = |p: &Pair| -> f64 {
        let mut d1 = TopolTool::new(&p.a1).unwrap();
        let mut d2 = TopolTool::new(&p.a2).unwrap();
        let i = ImpImpIntersection::with(&p.a1, &mut d1, &p.a2, &mut d2, 1e-7, 1e-7, false).unwrap();
        sum_lines(i.is_done(), i.lines())
    };
    bench("impimp sphere/plane", 200, |i| impimp(&sp[i]));
    bench("impimp cyl/cyl (wline)", 5, |i| impimp(&cc[i]));
    bench("impimp cone/sphere", 200, |i| impimp(&cs[i]));
    bench("pwalking sphere/plane", 20, |i| {
        let mut w = PWalking::new(&wk[i].a1, &wk[i].a2, 1e-7, 1e-7, 0.01, 0.01).unwrap();
        w.perform(&wst[i]).unwrap();
        if !w.is_done() {
            return -1.0;
        }
        let n = w.nb_points().unwrap();
        let mut s = n as f64;
        for k in 1..=n {
            s += xyz(w.value(k).unwrap().value());
        }
        s
    });
    bench("intpolyh bezier/bezier", 5, |i| {
        let p = PolyhIntersection::new(&bb[i].a1, 10, 10, &bb[i].a2, 10, 10).unwrap();
        if !p.is_done() {
            return -1.0;
        }
        let mut s = p.nb_section_lines() as f64;
        for l in 1..=p.nb_section_lines() {
            for k in 1..=p.nb_points_in_line(l) {
                let q = p.get_line_point(l, k);
                s += q.x + q.y + q.z;
            }
        }
        s
    });
    bench("prmprm bezier/bezier", 2, |i| {
        let mut d1 = TopolTool::new(&bb[i].a1).unwrap();
        let mut d2 = TopolTool::new(&bb[i].a2).unwrap();
        let mut pp = PrmPrmIntersection::new();
        pp.perform(&bb[i].a1, &mut d1, &bb[i].a2, &mut d2, 1e-7, 1e-7, 0.01, 0.01, true).unwrap();
        sum_lines(pp.is_done(), pp.lines())
    });
    bench("impprm plane/bezier", 5, |i| {
        let mut d1 = TopolTool::new(&pb[i].a1).unwrap();
        let mut d2 = TopolTool::new(&pb[i].a2).unwrap();
        let mut ip = ImpPrmIntersection::new();
        ip.perform(&pb[i].a1, &mut d1, &pb[i].a2, &mut d2, 1e-7, 1e-7, 0.01, 0.01).unwrap();
        sum_lines(ip.is_done(), ip.lines())
    });
    let full = |p: &Pair| -> f64 {
        let mut d1 = TopolTool::new(&p.a1).unwrap();
        let mut d2 = TopolTool::new(&p.a2).unwrap();
        let mut ii = Intersection::new();
        ii.perform(&p.a1, &mut d1, &p.a2, &mut d2, 1e-7, 1e-7, true, false, true).unwrap();
        sum_lines(ii.is_done(), ii.sequence_of_line())
    };
    bench("inter sphere/plane", 50, |i| full(&sp[i]));
    bench("inter cyl/cyl", 5, |i| full(&cc[i]));
    bench("inter cone/sphere", 20, |i| full(&cs[i]));
    bench("inter plane/bezier", 5, |i| full(&pb[i]));
    bench("inter bezier/bezier", 2, |i| full(&bb[i]));
}
