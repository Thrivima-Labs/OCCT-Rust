//! Benchmark for occt-projapprox against OCCT 8.0.2 (pair: oracle/projapprox_bench.cpp).
//! Same splitmix64 inputs (seed 0xd1a7b001), same loops; prints "<op> <ns/op> <checksum>" with best of 5 runs.
//!   cargo run --release -p occt-projapprox --example bench
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, CylindricalSurface, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface,
    GeomSurface, HCurve, HSurface, Line, Plane, Shape,
};
use occt_gp::{Ax1, Ax2d, Ax3, Dir, Dir2d, Lin, Pnt, Pnt2d, Vec3};
use occt_projapprox::check_curve_on_surface::CheckCurveOnSurface;
use occt_projapprox::compute_approx::ComputeApprox;
use occt_projapprox::curvlin::CurvilinearParameter;
use occt_projapprox::geom2d_convert_approx::ApproxCurve2dConvert;
use occt_projapprox::hcomp::CompProjectedCurve;
use occt_projapprox::polar::ComputeApproxOnPolarSurface;
use occt_projapprox::prj_resolve::PrjResolve;
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 24;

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

fn sum2(c: &BSplineCurve2d) -> f64 {
    c.poles().iter().map(|p| p.x() + p.y()).sum()
}
fn sum3(c: &BSplineCurve) -> f64 {
    c.poles().iter().map(|p| p.x() + p.y() + p.z()).sum()
}

struct Case {
    bsurf: HSurface,
    c_on_bsurf: HCurve,
    c2d_on_bsurf: HCurve2d,
    c_on_cyl: HCurve,
    cyl: HSurface,
    plane: HSurface,
    line_t1: f64,
    line_t2: f64,
    line_p3: Pnt,
    line_d3: Dir,
    line_p2: Pnt2d,
    line_d2: Dir2d,
    prj_p: Pnt,
    prj_d: Dir,
    prj_u0: f64,
    prj_v0: f64,
    seg_a: Pnt,
    seg_d: Dir,
    seg_len: f64,
}

fn main() {
    let mut r = Rng(0xd1a7b001);
    let mut cs = Vec::with_capacity(N);

    let deg = 3;
    let np = 5usize;
    let ku = vec![0.0, 0.5, 1.0];
    let mu = vec![4, 1, 4];

    for _ in 0..N {
        let mut sp = Vec::with_capacity(np * np);
        for i in 1..=np {
            for j in 1..=np {
                sp.push(Pnt::new((i - 1) as f64 * 2.0, (j - 1) as f64 * 2.0, r.uniform(-1.0, 1.0)));
            }
        }
        let bsurf_raw = BSplineSurface::new(&sp, np, &ku, &ku, &mu, &mu, deg, deg, false, false).unwrap();
        let bsurf: HSurface = Arc::new(bsurf_raw.clone().into());

        let mut p2 = Vec::with_capacity(np);
        let mut p3 = Vec::with_capacity(np);
        for i in 1..=np {
            let t = (i - 1) as f64 / (np - 1) as f64;
            let u = 0.15 + 0.7 * t;
            let v = 0.2 + 0.6 * t + r.uniform(-0.08, 0.08);
            p2.push(Pnt2d::new(u, v));
            let spnt = bsurf_raw.value(u, v).unwrap();
            p3.push(Pnt::new(
                spnt.x() + r.uniform(-0.05, 0.05),
                spnt.y() + r.uniform(-0.05, 0.05),
                spnt.z() + r.uniform(-0.05, 0.05),
            ));
        }
        let c2d_on_bsurf: HCurve2d = Arc::new(BSplineCurve2d::new(p2, ku.clone(), mu.clone(), deg, false).unwrap().into());
        let c_on_bsurf: HCurve = Arc::new(BSplineCurve::new(p3, ku.clone(), mu.clone(), deg, false).unwrap().into());

        let rad = r.uniform(2.0, 6.0);
        let ax0 = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
        let cyl_raw = CylindricalSurface::new(ax0, rad).unwrap();
        let cyl: HSurface = Arc::new(cyl_raw.into());
        let plane: HSurface = Arc::new(Plane::new(ax0).into());

        let mut pc = Vec::with_capacity(np);
        for i in 1..=np {
            let t = (i - 1) as f64 / (np - 1) as f64;
            let u = 0.2 + 2.0 * t;
            let v = r.uniform(-2.0, 2.0);
            pc.push(cyl_raw.value(u, v).unwrap());
        }
        let c_on_cyl: HCurve = Arc::new(BSplineCurve::new(pc, ku.clone(), mu.clone(), deg, false).unwrap().into());

        let line_t1 = 0.0;
        let line_t2 = r.uniform(2.0, 6.0);
        let (lx, ly, lz) = (r.uniform(-3.0, 3.0), r.uniform(-3.0, 3.0), r.uniform(-0.5, 0.5));
        let ang = r.uniform(-3.0, 3.0);
        let line_p3 = Pnt::new(lx, ly, lz);
        let line_d3 = Dir::new(ang.cos(), ang.sin(), 0.1 * (2.0 * ang).sin()).unwrap();
        let line_p2 = Pnt2d::new(r.uniform(-3.0, 3.0), r.uniform(-3.0, 3.0));
        let line_d2 = Dir2d::new(ang.cos(), ang.sin()).unwrap();

        let (pu, pv) = (r.uniform(0.25, 0.75), r.uniform(0.25, 0.75));
        let pp = bsurf_raw.value(pu, pv).unwrap();
        let prj_p = Pnt::new(pp.x() + r.uniform(-0.05, 0.05), pp.y() + r.uniform(-0.05, 0.05), pp.z() + r.uniform(-0.1, 0.1));
        let prj_d = Dir::new(r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0)).unwrap();
        let prj_u0 = pu + r.uniform(-0.05, 0.05);
        let prj_v0 = pv + r.uniform(-0.05, 0.05);

        let (u0, v0) = (r.uniform(0.15, 0.3), r.uniform(0.15, 0.3));
        let (u1, v1) = (r.uniform(0.7, 0.85), r.uniform(0.7, 0.85));
        let seg_a = bsurf_raw.value(u0, v0).unwrap();
        let b = bsurf_raw.value(u1, v1).unwrap();
        let ab = Vec3::from_points(&seg_a, &b);
        let seg_len = ab.magnitude();
        let seg_d = Dir::from_vec(ab).unwrap();
        cs.push(Case {
            bsurf,
            c_on_bsurf,
            c2d_on_bsurf,
            c_on_cyl,
            cyl,
            plane,
            line_t1,
            line_t2,
            line_p3,
            line_d3,
            line_p2,
            line_d2,
            prj_p,
            prj_d,
            prj_u0,
            prj_v0,
            seg_a,
            seg_d,
            seg_len,
        });
    }

    bench("ComputeApprox_Cyl", 2, |i| {
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&cs[i].c_on_cyl).unwrap());
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&cs[i].cyl).unwrap());
        let ca = ComputeApprox::new(&hc, &hs, 1e-4).unwrap();
        let mut s = ca.tolerance();
        if let Some(bs) = ca.bspline() {
            s += sum2(bs);
        }
        s
    });

    bench("PolarSurface_BSpline", 2, |i| {
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&cs[i].c_on_bsurf).unwrap());
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&cs[i].bsurf).unwrap());
        let mut p = ComputeApproxOnPolarSurface::default();
        p.set_tolerance(1e-3);
        p.set_max_segments(50);
        p.perform(&hc, &hs).unwrap();
        let mut s = p.tolerance();
        if let Some(bs) = p.bspline() {
            s += sum2(bs);
        }
        s
    });

    bench("CheckCOS_LinePlane", 200, |i| {
        let c = &cs[i];
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&c.plane).unwrap());
        let c2: HCurve2d = Arc::new(Line2d::new(Ax2d::new(c.line_p2, c.line_d2)).into());
        let c3: HCurve = Arc::new(Line::from_lin(&Lin::new(Ax1::new(c.line_p3, c.line_d3))).into());
        let h2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2, c.line_t1, c.line_t2).unwrap());
        let h3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3, c.line_t1, c.line_t2).unwrap());
        let hcos = CurveOnSurface::new(h2, hs).unwrap();
        let mut chk = CheckCurveOnSurface::new(&h3, 1e-7);
        chk.perform(&hcos);
        chk.max_distance() + chk.max_parameter()
    });

    bench("CheckCOS_BSpline", 10, |i| {
        let c = &cs[i];
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&c.bsurf).unwrap());
        let h2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c.c2d_on_bsurf, 0.0, 1.0).unwrap());
        let h3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c.c_on_bsurf, 0.0, 1.0).unwrap());
        let hcos = CurveOnSurface::new(h2, hs).unwrap();
        let mut chk = CheckCurveOnSurface::new(&h3, 1e-7);
        chk.perform(&hcos);
        chk.max_distance() + chk.max_parameter()
    });

    bench("Geom2dConvert_Approx", 20, |i| {
        let ap = ApproxCurve2dConvert::from_geom(&cs[i].c2d_on_bsurf, 1e-4, Shape::C1, 20, 8).unwrap();
        let mut s = ap.max_error();
        if ap.has_result() {
            if let Some(bs) = ap.curve() {
                s += sum2(bs);
            }
        }
        s
    });

    bench("CurvilinearParameter_3D", 5, |i| {
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&cs[i].c_on_bsurf).unwrap());
        let cp = CurvilinearParameter::from_curve3d(&hc, 1e-3, Shape::C1, 8, 12).unwrap();
        let mut s = if cp.has_result() { cp.max_error3d() } else { 0.0 };
        if cp.has_result() {
            if let Some(bs) = cp.curve3d() {
                s += sum3(bs);
            }
        }
        s
    });

    bench("PrjResolve", 200, |i| {
        let c = &cs[i];
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&c.bsurf).unwrap());
        let l: HCurve = Arc::new(Line::from_lin(&Lin::new(Ax1::new(c.prj_p, c.prj_d))).into());
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&l, -2.0, 2.0).unwrap());
        let mut pr = PrjResolve::new(&hc, &hs, 1).unwrap();
        pr.perform(0.0, c.prj_u0, c.prj_v0, Pnt2d::new(1e-7, 1e-7), Pnt2d::new(0.0, 0.0), Pnt2d::new(1.0, 1.0), 1e-10, true).unwrap();
        if !pr.is_done() {
            return 0.0;
        }
        let sol = pr.solution().unwrap();
        sol.x() + sol.y()
    });

    bench("CompProjectedCurve", 5, |i| {
        let c = &cs[i];
        let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&c.bsurf).unwrap());
        let l: HCurve = Arc::new(Line::from_lin(&Lin::new(Ax1::new(c.seg_a, c.seg_d))).into());
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&l, 0.0, c.seg_len).unwrap());
        let cp = CompProjectedCurve::new(&hs, &hc, 1e-5, 1e-5, -1.0).unwrap();
        let mut s = cp.nb_curves() as f64;
        for k in 1..=cp.nb_curves() {
            let (ud, uf) = cp.bounds(k).unwrap();
            s += ud + uf + cp.max_distance(k).unwrap();
        }
        s
    });
}
