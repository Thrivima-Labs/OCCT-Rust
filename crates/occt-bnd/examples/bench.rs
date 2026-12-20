//! Benchmark for occt-bnd against OCCT 8.0.2 (pair: oracle/bnd_bench.cpp). Same inputs (splitmix64, seed 0xb0bd;
//! the shapes are the first 16 "add" cases of goldens/bnd_brep.json), same loops; prints "<op> <ns/op> <checksum>"
//! with the best of 5 runs. The checksums must equal the C++ ones. Run from the repository root:
//!   cargo run --release -p occt-bnd --example bench
use occt_bnd::{bndlib, brep_bnd_lib, geom_bnd_lib, geom_bnd_surface, BndBox};
use occt_geom::{BSplineCurve, Curve, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, Surface};
use occt_gp::{Ax3, Circ, Dir, Pnt, Sphere, Torus};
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
    println!("{name:<26} {best:9.2}  {sum:.17e}");
}

fn sum(b: &BndBox) -> f64 {
    let (x, y, z, xx, yy, zz) = b.get().unwrap();
    x + 2. * y + 3. * z + 5. * xx + 7. * yy + 11. * zz
}

fn main() {
    let mut r = Rng(0xb0bd);
    let pts: Vec<Pnt> = (0..N)
        .map(|_| {
            let x = r.uniform(-100., 100.);
            let y = r.uniform(-100., 100.);
            let z = r.uniform(-100., 100.);
            Pnt::new(x, y, z)
        })
        .collect();
    let (mut a, mut b, mut c) = (vec![0.; N], vec![0.; N], vec![0.; N]);
    for i in 0..N {
        a[i] = r.uniform(-6., 6.);
        b[i] = r.uniform(0.1, 6.);
        c[i] = r.uniform(0.5, 20.);
    }
    let a3 = Ax3::new(Pnt::new(1., 2., 3.), Dir::new(0., 0.6, 0.8).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    let a2 = a3.ax2().unwrap();

    bench("box_add_points", 50, |i| {
        let mut bx = BndBox::new();
        for k in 0..8 {
            bx.add_pnt(&pts[(i + k) % N]);
        }
        bx.enlarge(1e-3);
        sum(&bx)
    });
    bench("bndlib_circ_arc", 200, |i| {
        let mut bx = BndBox::new();
        bndlib::add_circ_range(&Circ::new(a2, c[i]).unwrap(), a[i], a[i] + b[i], 1e-7, &mut bx).unwrap();
        sum(&bx)
    });
    bench("bndlib_sphere_patch", 100, |i| {
        let mut bx = BndBox::new();
        let v1 = a[i] / 4.;
        let v2 = (v1 + b[i] / 4.).min(1.5);
        bndlib::add_sphere_range(&Sphere::new(a3, c[i]).unwrap(), a[i], a[i] + b[i], v1, v2, 1e-7, &mut bx).unwrap();
        sum(&bx)
    });
    bench("bndlib_torus_patch", 100, |i| {
        let mut bx = BndBox::new();
        bndlib::add_torus_range(&Torus::new(a3, c[i] + 2., 1.5).unwrap(), a[i], a[i] + b[i], -a[i], -a[i] + b[i], 1e-7, &mut bx).unwrap();
        sum(&bx)
    });
    let mut curves = Vec::new();
    for _ in 0..16 {
        let (deg, nk) = (3, 12);
        let mut kk = 0.0;
        let (mut kv, mut mv) = (Vec::new(), Vec::new());
        for j in 1..=nk {
            kv.push(kk);
            kk += r.uniform(0.5, 1.5);
            mv.push(if j == 1 || j == nk { deg + 1 } else { 1 });
        }
        let np = (nk + deg - 1) as usize;
        let q: Vec<Pnt> = (0..np)
            .map(|_| {
                let x = r.uniform(-10., 10.);
                let y = r.uniform(-10., 10.);
                let z = r.uniform(-10., 10.);
                Pnt::new(x, y, z)
            })
            .collect();
        let h = Arc::new(Curve::BSpline(BSplineCurve::new(q, kv, mv, deg, false).unwrap()));
        curves.push(GeomAdaptorCurve::new(&h).unwrap());
    }
    bench("add3dcurve_bspline", 10, |i| {
        let mut bx = BndBox::new();
        geom_bnd_lib::add_curve(&curves[i % 16], 1e-7, &mut bx).unwrap();
        sum(&bx)
    });
    let cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(a3, 3.).unwrap()));
    bench("addsurface_cyl_patch", 100, |i| {
        let mut bx = BndBox::new();
        let s = GeomAdaptorSurface::with_bounds(&cyl, a[i], a[i] + b[i], -c[i], c[i], 0., 0.).unwrap();
        geom_bnd_surface::add_surface(&s, 1e-7, &mut bx).unwrap();
        sum(&bx)
    });
    let text = std::fs::read_to_string("goldens/bnd_brep.json").expect("run from the repository root");
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    let shapes: Vec<_> = v["cases"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|c| c["op"] == "add")
        .take(16)
        .map(|c| occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape)
        .collect();
    bench("brep_add", 5, |i| {
        let mut bx = BndBox::new();
        brep_bnd_lib::add(&shapes[i % shapes.len()], &mut bx, false).unwrap();
        sum(&bx)
    });
    bench("brep_add_close", 5, |i| {
        let mut bx = BndBox::new();
        brep_bnd_lib::add_close(&shapes[i % shapes.len()], &mut bx).unwrap();
        sum(&bx)
    });
}
