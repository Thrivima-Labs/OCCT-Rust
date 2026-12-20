//! Benchmark for occt-geom against OCCT 8.0.2 (pair: oracle/geom_bench.cpp). Same objects, same inputs (splitmix64,
//! seed 0x6e0b), same loops: D0/D1/D2 through the `Curve` / `Surface` enums (OCCT: the Geom_Curve / Geom_Surface
//! handle). Prints "<op> <ns/op> <checksum>" with the best of 5 runs; the checksums must equal the C++ ones.
//!   cargo run --release -p occt-geom --example bench
use occt_geom::*;
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 1024;
const TWO_PI: f64 = std::f64::consts::TAU;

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
    println!("{name:<28} {best:8.2}  {sum:.17e}");
}

fn main() -> Result<()> {
    let mut r = Rng(0x6e0b);
    let o = Pnt::new(1., -2., 0.5);
    let a2 = Ax2::from_pnt_dir(o, Dir::new(1., 2., 3.)?);
    let a3 = Ax3::from_ax2(&a2);
    let (deg, nk) = (3, 20usize);
    let (mut kv, mut mv) = (Vec::new(), Vec::new());
    let mut k = 0.0;
    for i in 1..=nk {
        kv.push(k);
        k += r.uniform(0.5, 1.5);
        mv.push(if i == 1 || i == nk { deg + 1 } else { 1 });
    }
    let np = nk + deg as usize - 1;
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for _ in 0..np {
        p.push(r.pnt());
        w.push(r.uniform(0.5, 2.));
    }
    let bp: Vec<Pnt> = (0..6).map(|_| r.pnt()).collect();
    let (snu, snv) = (8usize, 6usize);
    let (mut uk, mut um, mut vk, mut vm) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    k = 0.0;
    for i in 1..=snu {
        uk.push(k);
        k += r.uniform(0.5, 1.5);
        um.push(if i == 1 || i == snu { 4 } else { 1 });
    }
    k = 0.0;
    for i in 1..=snv {
        vk.push(k);
        k += r.uniform(0.5, 1.5);
        vm.push(if i == 1 || i == snv { 4 } else { 1 });
    }
    let (npu, npv) = (snu + 2, snv + 2);
    let (mut sp, mut sw) = (Vec::new(), Vec::new());
    for _ in 0..npu * npv {
        sp.push(r.pnt());
        sw.push(r.uniform(0.5, 2.));
    }

    let circ: Arc<Curve> = Arc::new(Circle::new(a2, 3.0)?.into());
    let bsc: Arc<Curve> = Arc::new(BSplineCurve::new(p.clone(), kv.clone(), mv.clone(), deg, false)?.into());
    let (k1, kn) = (kv[0], kv[nk - 1]);
    let curves: Vec<(&str, Curve, f64, f64)> = vec![
        ("line", Line::new(Ax1::new(o, Dir::new(1., 2., 3.)?)).into(), -10., 10.),
        ("circle", (*circ).clone(), 0., TWO_PI),
        ("ellipse", Ellipse::new(a2, 5.0, 2.0)?.into(), 0., TWO_PI),
        ("bezier6", BezierCurve::new(bp)?.into(), 0., 1.),
        ("bspline3", (*bsc).clone(), k1, kn),
        ("bspline3_rat", BSplineCurve::new_rational(p, w, kv.clone(), mv, deg, false, true)?.into(), k1, kn),
        ("trimmed_circle", TrimmedCurve::with_defaults(circ.clone(), 0.3, 2.5)?.into(), 0.3, 2.5),
        ("offset_circle", OffsetCurve::new(circ.clone(), 0.7, *a2.direction(), false)?.into(), 0., TWO_PI),
        ("offset_bspline3", OffsetCurve::new(bsc.clone(), 0.7, *a2.direction(), false)?.into(), k1, kn),
    ];
    let sph: Arc<Surface> = Arc::new(SphericalSurface::new(a3, 4.0)?.into());
    let (u1, u2, v1, v2) = (uk[0], uk[snu - 1], vk[0], vk[snv - 1]);
    let bss: Arc<Surface> = Arc::new(BSplineSurface::new(&sp, npv, &uk, &vk, &um, &vm, 3, 3, false, false)?.into());
    let surfs: Vec<(&str, Surface, f64, f64, f64, f64)> = vec![
        ("plane", Plane::new(a3).into(), -10., 10., -10., 10.),
        ("cylinder", CylindricalSurface::new(a3, 3.0)?.into(), 0., TWO_PI, -5., 5.),
        ("cone", ConicalSurface::new(a3, 0.4, 2.0)?.into(), 0., TWO_PI, -5., 5.),
        ("sphere", (*sph).clone(), 0., TWO_PI, -1.5, 1.5),
        ("torus", ToroidalSurface::new(a3, 5.0, 1.5)?.into(), 0., TWO_PI, 0., TWO_PI),
        ("bspline_surf3", (*bss).clone(), u1, u2, v1, v2),
        (
            "bspline_surf3_rat",
            BSplineSurface::new_rational(&sp, &sw, npv, &uk, &vk, &um, &vm, 3, 3, false, false)?.into(),
            u1,
            u2,
            v1,
            v2,
        ),
        ("extrusion_bspline", SurfaceOfLinearExtrusion::new(bsc.clone(), Dir::new(0., 1., 1.)?).into(), k1, kn, -3., 3.),
        ("revolution_bspline", SurfaceOfRevolution::new(bsc.clone(), &Ax1::new(o, Dir::new(0., 0., 1.)?)).into(), 0., TWO_PI, k1, kn),
        ("rect_trimmed_sphere", RectangularTrimmedSurface::new(sph.clone(), 0.5, 2.0, -1.0, 1.0, true, true)?.into(), 0.5, 2.0, -1.0, 1.0),
        ("offset_sphere", OffsetSurface::new(sph.clone(), 0.5, false)?.into(), 0., TWO_PI, -1.5, 1.5),
        ("offset_bspline_surf3", OffsetSurface::new(bss.clone(), 0.5, false)?.into(), u1, u2, v1, v2),
    ];

    for (name, c, a, b) in &curves {
        let u: Vec<f64> = (0..N).map(|_| r.uniform(*a, *b)).collect();
        let n = format!("curve_{name}");
        bench(&format!("{n}_d0"), 200, |i| {
            let p = c.d0(u[i]).unwrap();
            p.x() + p.y() + p.z()
        });
        bench(&format!("{n}_d1"), 200, |i| {
            let d = c.d1(u[i]).unwrap();
            d.p.x() + d.d1.y() + d.d1.z()
        });
        bench(&format!("{n}_d2"), 200, |i| {
            let d = c.d2(u[i]).unwrap();
            d.p.x() + d.d1.y() + d.d2.z()
        });
    }
    for (name, s, a, b, c, d) in &surfs {
        let (mut u, mut v) = (Vec::new(), Vec::new());
        for _ in 0..N {
            u.push(r.uniform(*a, *b));
            v.push(r.uniform(*c, *d));
        }
        let n = format!("surf_{name}");
        bench(&format!("{n}_d0"), 100, |i| {
            let p = s.d0(u[i], v[i]).unwrap();
            p.x() + p.y() + p.z()
        });
        bench(&format!("{n}_d1"), 100, |i| {
            let e = s.d1(u[i], v[i]).unwrap();
            e.p.x() + e.d1u.y() + e.d1v.z()
        });
        bench(&format!("{n}_d2"), 100, |i| {
            let e = s.d2(u[i], v[i]).unwrap();
            e.p.x() + e.d1u.y() + e.d1v.z() + e.d2u.x() + e.d2v.y() + e.d2uv.z()
        });
    }
    Ok(())
}
