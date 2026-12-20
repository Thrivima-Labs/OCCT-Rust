//! Benchmark for occt-extrema (and occt-geom's GeomAdaptorSurface) against OCCT 8.0.2 (pair:
//! oracle/extrema_bench.cpp). Same objects, same inputs (splitmix64, seed 0xe7b3), same loops. Prints
//! "<op> <ns/op> <checksum>" with the best of 5 runs; the checksums must equal the C++ ones.
//!   cargo run --release -p occt-extrema --example bench
use occt_extrema::{geom_proj_lib, ExtPC, ExtPS};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::*;
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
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
    fn pnt(&mut self) -> Pnt {
        let (x, y, z) = (self.uniform(-10., 10.), self.uniform(-10., 10.), self.uniform(-10., 10.));
        Pnt::new(x, y, z)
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

fn main() -> occt_extrema::Result<()> {
    let mut r = Rng(0xe7b3);
    let o = Pnt::new(1., -2., 0.5);
    let a2 = Ax2::from_pnt_dir(o, Dir::new(1., 2., 3.)?);
    let a3 = Ax3::from_ax2(&a2);
    let (deg, nk) = (3, 20usize);
    let knots: Vec<f64> = (0..nk).map(|i| i as f64).collect();
    let mults: Vec<i32> = (0..nk).map(|i| if i == 0 || i == nk - 1 { deg + 1 } else { 1 }).collect();
    let np = nk + deg as usize - 1;
    let poles: Vec<Pnt> = (0..np).map(|_| r.pnt()).collect();
    let bs: HCurve = Arc::new(BSplineCurve::new(poles.clone(), knots.clone(), mults.clone(), deg, false)?.into());
    let bp: Vec<Pnt> = (0..6).map(|_| r.pnt()).collect();
    let bz: HCurve = Arc::new(BezierCurve::new(bp)?.into());
    let nks = 8usize;
    let nps = nks + deg as usize - 1;
    let ks: Vec<f64> = (0..nks).map(|i| i as f64).collect();
    let ms: Vec<i32> = (0..nks).map(|i| if i == 0 || i == nks - 1 { deg + 1 } else { 1 }).collect();
    let mut sp = Vec::with_capacity(nps * nps);
    for i in 1..=nps {
        for j in 1..=nps {
            sp.push(Pnt::new(i as f64, j as f64, r.uniform(-1., 1.)));
        }
    }
    let bss: HSurface = Arc::new(BSplineSurface::new(&sp, nps, &ks, &ks, &ms, &ms, deg, deg, false, false)?.into());

    let mut us = vec![0.0; N];
    let mut vs = vec![0.0; N];
    for i in 0..N {
        us[i] = r.uniform(0., std::f64::consts::TAU);
        vs[i] = r.uniform(-1., 1.);
    }
    let pts: Vec<Pnt> = (0..N).map(|_| r.pnt()).collect();

    let sk = ["plane", "cylinder", "cone", "sphere", "torus", "bspline"];
    let surfs: Vec<HSurface> = vec![
        Arc::new(Plane::new(a3).into()),
        Arc::new(CylindricalSurface::new(a3, 3.)?.into()),
        Arc::new(ConicalSurface::new(a3, 0.4, 3.)?.into()),
        Arc::new(SphericalSurface::new(a3, 3.)?.into()),
        Arc::new(ToroidalSurface::new(a3, 5., 2.)?.into()),
        bss,
    ];
    for (k, s) in surfs.iter().enumerate() {
        let ad = GeomAdaptorSurface::new(s)?;
        let b = k == 5;
        bench(&format!("adaptor_d0_{}", sk[k]), 200, |i| {
            let v = if b { vs[i] + 1.0 } else { vs[i] };
            let p = ad.value(us[i], v).unwrap();
            p.x() + p.y() + p.z()
        });
        bench(&format!("adaptor_d1_{}", sk[k]), 200, |i| {
            let v = if b { vs[i] + 1.0 } else { vs[i] };
            let d = ad.d1(us[i], v).unwrap();
            d.p.x() + d.d1u.y() + d.d1v.z()
        });
    }

    let ck = ["line", "circle", "ellipse", "bezier", "bspline"];
    let curves: Vec<HCurve> = vec![
        Arc::new(Line::new(Ax1::new(o, *a2.direction())).into()),
        Arc::new(Circle::new(a2, 3.)?.into()),
        Arc::new(Ellipse::new(a2, 5., 2.)?.into()),
        bz,
        bs.clone(),
    ];
    let creps = [200, 50, 20, 2, 1];
    for (k, c) in curves.iter().enumerate() {
        let ad = GeomAdaptorCurve::new(c)?;
        bench(&format!("extpc_{}", ck[k]), creps[k], |i| {
            let e = ExtPC::new(&pts[i], &ad, 1e-10).unwrap();
            let mut s = 0.0;
            if e.is_done() {
                let n = e.nb_ext().unwrap();
                s += n as f64;
                for j in 1..=n {
                    s += e.square_distance(j).unwrap();
                }
            }
            s
        });
    }
    for (k, s) in surfs.iter().take(5).enumerate() {
        let ad = GeomAdaptorSurface::new(s)?;
        bench(&format!("extps_{}", sk[k]), 50, |i| {
            let e = ExtPS::new(&pts[i], &ad, 1e-9, 1e-9).unwrap();
            let mut s = 0.0;
            if e.is_done() {
                let n = e.nb_ext().unwrap();
                s += n as f64;
                for j in 1..=n {
                    s += e.square_distance(j).unwrap();
                }
            }
            s
        });
    }

    let pl: HSurface = surfs[0].clone();
    let plane = Plane::new(a3);
    let cin: HCurve = Arc::new(Circle::new(a2, 3.)?.into());
    let pp: Vec<Pnt> = poles.iter().map(|p| plane.d0(p.x(), p.y()).unwrap()).collect();
    let bin: HCurve = Arc::new(BSplineCurve::new(pp, knots, mults, deg, false)?.into());
    bench("projlib_curve2d_circle", 20, |i| {
        let c = geom_proj_lib::curve2d(&cin, &pl).unwrap().unwrap();
        c.d0(us[i]).unwrap().x()
    });
    bench("projlib_curve2d_bspline", 5, |i| {
        let c = geom_proj_lib::curve2d(&bin, &pl).unwrap().unwrap();
        c.d0(us[i]).unwrap().y()
    });
    bench("projlib_onplane_bspline", 5, |i| {
        let c = geom_proj_lib::project_on_plane(&bs, &a3, a3.direction(), true).unwrap().unwrap();
        c.d0(us[i]).unwrap().z()
    });
    Ok(())
}
