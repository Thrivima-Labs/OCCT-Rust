//! Benchmark for occt-shapeanalysis against OCCT 8.0.2 (pair: oracle/shapeanalysis_bench.cpp).
//! Same splitmix64 inputs (seed 0x5ABE4C0001), same loops; prints "<op> <ns/op> <checksum>" (best of 5).
//!   cargo run --release -p occt-shapeanalysis --example bench
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

use occt_geom::{
    BezierCurve, BezierSurface, Curve, CylindricalSurface, HCurve, HSurface, Surface,
    ToroidalSurface,
};
use occt_gp::{Ax3, Dir, Pnt, XYZ};
use occt_shapeanalysis::shape_analysis::{
    adjust_by_period, ShapeAnalysisCurve, ShapeAnalysisSurface, WireOrder,
};
use occt_shapeanalysis::shape_build::ShapeBuildVertex;
use occt_shapeanalysis::shape_extend::{CompositeSurface, Parametrisation};
use occt_topo::brep::tool as bt;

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

fn main() {
    let mut r = Rng(0x5ABE4C0001);
    let (mut v0, mut v1, mut v2, mut u, mut v) =
        (vec![0.; N], vec![0.; N], vec![0.; N], vec![0.; N], vec![0.; N]);
    let (mut p1, mut p2, mut q) = (Vec::with_capacity(N), Vec::with_capacity(N), Vec::with_capacity(N));
    for i in 0..N {
        v0[i] = r.uniform(-50.0, 50.0);
        v1[i] = r.uniform(-10.0, 10.0);
        v2[i] = r.uniform(0.5, 10.0);
        u[i] = r.uniform(0.05, 1.95);
        v[i] = r.uniform(0.05, 1.95);
        let (x1, y1, z1) = (r.uniform(-10., 10.), r.uniform(-10., 10.), r.uniform(-10., 10.));
        let (x2, y2, z2) = (r.uniform(-10., 10.), r.uniform(-10., 10.), r.uniform(-10., 10.));
        let (qx, qy, qz) = (r.uniform(-5., 5.), r.uniform(-5., 5.), r.uniform(-5., 5.));
        p1.push(Pnt::new(x1, y1, z1));
        p2.push(Pnt::new(x2, y2, z2));
        q.push(Pnt::new(qx, qy, qz));
    }

    let mut grid = Vec::new();
    for i in 1..=2usize {
        let mut row = Vec::new();
        for j in 1..=2usize {
            let (x0, x1) = ((i - 1) as f64, i as f64);
            let (y0, y1) = ((j - 1) as f64, j as f64);
            let poles = [
                Pnt::new(x0, y0, 0.1 * (i - 1) as f64 + 0.2 * (j - 1) as f64),
                Pnt::new(x0, y1, 0.1 * (i - 1) as f64 + 0.2 * j as f64),
                Pnt::new(x1, y0, 0.1 * i as f64 + 0.2 * (j - 1) as f64),
                Pnt::new(x1, y1, 0.1 * i as f64 + 0.2 * j as f64),
            ];
            row.push(Arc::new(Surface::Bezier(BezierSurface::new(&poles, 2).unwrap())) as HSurface);
        }
        grid.push(row);
    }
    let (cs, _) = CompositeSurface::from_grid(grid, Parametrisation::Natural);
    let sbv = ShapeBuildVertex::new();
    let sac = ShapeAnalysisCurve::new();

    let bez: HCurve = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(1.0, 2.0, 0.5),
            Pnt::new(3.0, 1.5, -0.5),
            Pnt::new(4.0, 0.0, 0.0),
        ])
        .unwrap(),
    ));

    let ax3 = Ax3::new(
        Pnt::new(0.5, -0.25, 0.75),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let cyl: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, 2.5).unwrap()));
    let tor: HSurface = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, 4.0, 1.0).unwrap()));
    let mut sas_cyl = ShapeAnalysisSurface::new(cyl);
    let mut sas_tor = ShapeAnalysisSurface::new(tor);

    bench("adjust_by_period", 500, |i| adjust_by_period(v0[i], v1[i], v2[i]));
    bench("combine_vertex", 50, |i| {
        let vx = sbv.combine_vertex_pnt(p1[i], p2[i], 0.2, 0.3, 1.05);
        let pr = bt::pnt(&vx);
        pr.x() + pr.y() + pr.z() + bt::tolerance_vertex(&vx)
    });
    bench("composite_surf_d0", 200, |i| {
        let p = cs.d0(u[i], v[i]).unwrap();
        p.x() + p.y() + p.z()
    });
    bench("composite_surf_d1", 100, |i| {
        let d = cs.d1(u[i], v[i]).unwrap();
        d.p.x() + d.d1u.y() + d.d1v.z()
    });
    let pts: Vec<XYZ> = (0..12)
        .map(|k| {
            let ang = 2.0 * std::f64::consts::PI * k as f64 / 12.0;
            XYZ::new(ang.cos(), ang.sin(), 0.1 * (k % 3) as f64)
        })
        .collect();
    let perm = [5, 11, 2, 8, 0, 9, 3, 7, 1, 10, 4, 6];
    bench("wire_order_perform", 20, |_| {
        let mut wo = WireOrder::with_mode(true, 1e-6, false);
        for &a in &perm {
            let b = (a + 1) % 12;
            wo.add_3d(pts[a], pts[b]);
        }
        wo.perform(true);
        let mut s = wo.status() as f64;
        for k in 1..=12 {
            s += (wo.ordered(k) * k) as f64;
        }
        s
    });
    bench("curve_project_bezier", 5, |i| {
        let (d, proj, par) = sac.project_range(&bez, &q[i], 1e-6, 0.0, 1.0, true);
        d + par + proj.x()
    });
    bench("surf_uv_cylinder", 20, |i| {
        let uv = sas_cyl.value_of_uv(q[i], 1e-6);
        uv.x() + uv.y()
    });
    bench("surf_uv_torus", 2, |i| {
        let uv = sas_tor.value_of_uv(q[i], 1e-6);
        uv.x() + uv.y()
    });
}
