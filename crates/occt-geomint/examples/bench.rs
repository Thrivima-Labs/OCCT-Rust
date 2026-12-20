//! Benchmark pair for oracle/geomint_bench.cpp (same splitmix64 inputs, best of 5, equal checksums).

use occt_approx::bspl_compute_line::ParametrizationType;
use occt_geom::{
    BezierSurface, Curve, CylindricalSurface, GeomAdaptorSurface, GeomCurve, HCurve, HSurface, Plane, SphericalSurface,
    Surface,
};
use occt_geomint::{IntSS, WLApprox};
use occt_gp::{Ax3, Dir, Pnt};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::Surface as AdaptorSurface;
use occt_intss::intpatch::intersection::Intersection;
use occt_intss::intpatch::line::LineTrans;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::{LineOn2S, PntOn2S};
use std::sync::Arc;
use std::time::Instant;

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

fn curve_sum(c: &HCurve) -> f64 {
    if let Curve::BSpline(b) = c.as_ref() {
        let mut s = (b.degree() + b.nb_poles()) as f64;
        for i in 1..=b.nb_poles() {
            let p = b.pole(i).unwrap();
            s += p.x() + p.y() + p.z();
        }
        return s;
    }
    let mut f = c.first_parameter();
    let mut l = c.last_parameter();
    if !f.is_finite() {
        f = -1.0;
    }
    if !l.is_finite() {
        l = 1.0;
    }
    let p = c.value(0.5 * (f + l)).unwrap();
    p.x() + p.y() + p.z()
}

fn make_bez(rng: &mut Rng, tilt: bool) -> HSurface {
    let mut poles = Vec::with_capacity(16);
    for i in 1..=4 {
        for j in 1..=4 {
            let u = (i as f64 - 1.0) / 3.0 - 0.5;
            let v = (j as f64 - 1.0) / 3.0 - 0.5;
            let mut x = 4.0 * u;
            let y = 4.0 * v;
            let mut z = 1.5 * rng.uniform(-1.0, 1.0);
            if tilt {
                let (tx, tz) = (x, z);
                x = tx * 0.6 - tz * 0.8;
                z = tx * 0.8 + tz * 0.6;
            }
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::Bezier(BezierSurface::new(&poles, 4).unwrap()))
}

fn bench(name: &str, iters: usize, mut f: impl FnMut(usize) -> f64) {
    let mut best = f64::MAX;
    let mut sum = 0.0;
    for _ in 0..5 {
        sum = 0.0;
        let t0 = Instant::now();
        for i in 0..iters {
            sum += f(i);
        }
        let ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        if ns < best {
            best = ns;
        }
    }
    println!("{name:<24} {best:>10.1} ns/op   checksum {sum:.12e}");
}

fn main() {
    let mut rng = Rng(0x6E01BEEF);
    let z0 = Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let pln: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.7), Dir::new(0.0, 0.0, 1.0).unwrap()))));
    let sph: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(z0, 2.5).unwrap()));
    let c1: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(z0, 2.0).unwrap()));
    let c2: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(Ax3::from_pnt_dir(Pnt::new(0.8, 0.0, 0.0), Dir::new(0.0, 1.0, 0.0).unwrap()), 1.2).unwrap(),
    ));
    let pln_t: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.1), Dir::new(0.1, -0.2, 1.0).unwrap()))));
    let b1 = make_bez(&mut rng, false);
    let b2 = make_bez(&mut rng, true);

    let mut lon = LineOn2S::new();
    for k in 0..50 {
        let t = k as f64 / 49.0;
        let mut p = PntOn2S::new();
        p.set_value(
            &Pnt::new(3.0 * t + (2.0 * t).sin(), 2.0 * t * t + 0.5 * (2.0 * t).cos(), 0.3 * (4.0 * t).sin()),
            2.0 * t,
            1.5 * t + 0.1 * (2.5 * t).cos(),
            -t,
            0.8 * t,
        );
        lon.add(&p);
    }
    let wl_syn = WLine::new(lon, false, LineTrans::Undecided);

    let hc1 = AdaptorSurface::Geom(GeomAdaptorSurface::new(&c1).unwrap());
    let hc2 = AdaptorSurface::Geom(GeomAdaptorSurface::new(&c2).unwrap());
    let mut d1 = TopolTool::new(&hc1).unwrap();
    let mut d2 = TopolTool::new(&hc2).unwrap();
    let mut ip = Intersection::new();
    ip.set_tolerances(1e-7, 1e-7, 0.001, 0.1);
    ip.perform(&hc1, &mut d1, &hc2, &mut d2, 1e-7, 1e-7, true, false, true).unwrap();
    let wl_cc = ip.line(1).unwrap().as_wline().unwrap().clone();

    let tol = 1e-7;
    bench("intss_plane_sphere", 200, |_| {
        let mut iss = IntSS::new();
        iss.perform(&pln, &sph, tol, true, false, false).unwrap();
        let mut s = 0.0;
        for i in 1..=iss.nb_lines() {
            s += curve_sum(iss.line(i).unwrap());
        }
        s
    });
    bench("intss_cyl_cyl", 20, |_| {
        let mut iss = IntSS::new();
        iss.perform(&c1, &c2, tol, true, true, true).unwrap();
        let mut s = 0.0;
        for i in 1..=iss.nb_lines() {
            s += curve_sum(iss.line(i).unwrap());
        }
        s
    });
    bench("intss_plane_bezier", 20, |_| {
        let mut iss = IntSS::new();
        iss.perform(&pln_t, &b1, tol, true, true, true).unwrap();
        let mut s = 0.0;
        for i in 1..=iss.nb_lines() {
            s += curve_sum(iss.line(i).unwrap());
        }
        s
    });
    bench("intss_bezier_bezier", 10, |_| {
        let mut iss = IntSS::new();
        iss.perform(&b1, &b2, tol, true, true, true).unwrap();
        let mut s = 0.0;
        for i in 1..=iss.nb_lines() {
            s += curve_sum(iss.line(i).unwrap());
        }
        s
    });
    bench("wl_approx_line", 50, |_| {
        let mut app = WLApprox::new();
        app.set_parameters(1e-5, 1e-5, 4, 8, 0, 30, true, ParametrizationType::ChordLength);
        app.perform_line(&wl_syn, true, true, false, 1, 50).unwrap();
        let m = app.value(1);
        (m.degree() + m.nb_poles()) as f64 + app.tol_reached3d() + app.tol_reached2d()
    });
    bench("wl_approx_cyl_cyl", 20, |_| {
        let mut app = WLApprox::new();
        app.set_parameters(1e-7, 1e-7, 4, 8, 0, 30, true, ParametrizationType::ChordLength);
        app.perform(&hc1, &hc2, &wl_cc, true, true, true, 1, wl_cc.nb_pnts()).unwrap();
        let m = app.value(1);
        (m.degree() + m.nb_poles()) as f64 + app.tol_reached3d() + app.tol_reached2d()
    });
}
