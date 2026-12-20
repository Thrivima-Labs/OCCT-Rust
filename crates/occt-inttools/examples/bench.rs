use std::sync::Arc;
use std::time::Instant;

use occt_brepbuilder::{make_face, MakeEdge, MakeFace};
use occt_geom::{CylindricalSurface, GeomCurve, Surface};
use occt_gp::{Ax1, Ax3, Dir, Lin, Pln, Pnt};
use occt_inttools::{Context, EdgeEdge, EdgeFace, FaceFace, Tools};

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

fn bench(name: &str, iters: usize, mut f: impl FnMut(usize) -> f64) {
    let mut best_ns = f64::MAX;
    let mut sum = 0.0;
    for _ in 0..5 {
        sum = 0.0;
        let t0 = Instant::now();
        for i in 0..iters {
            sum += f(i);
        }
        let ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        if ns < best_ns {
            best_ns = ns;
        }
    }
    println!("{name:<24} {best_ns:10.1} {sum:20.12e}");
}

fn main() {
    let mut rng = Rng(0xB001EA471100001);
    const N: usize = 200;
    let mut xs = vec![0.0; N];
    let mut ys = vec![0.0; N];
    let mut zs = vec![0.0; N];
    for i in 0..N {
        xs[i] = rng.uniform(-1.0, 1.0);
        ys[i] = rng.uniform(-1.0, 1.0);
        zs[i] = rng.uniform(-1.0, 1.0);
    }

    // 1. IntTools_Tools::SegPln
    {
        let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 1.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
        bench("Tools::SegPln", 100_000, |i| {
            let k = i % N;
            let lin = Lin::new(Ax1::new(Pnt::new(xs[k], ys[k], 0.0), Dir::new(0.1 * xs[k], 0.1 * ys[k], 1.0).unwrap()));
            let (_, pr, tp, _, _, _) = Tools::seg_pln(&lin, 0.0, 5.0, 1e-4, &pln, 1e-4);
            tp + pr.x()
        });
    }

    // 2. IntTools_EdgeEdge line/line
    {
        let e1s: Vec<_> = (0..N).map(|i| MakeEdge::from_points(&Pnt::new(-3.0, ys[i], 0.0), &Pnt::new(3.0, ys[i], 0.0)).unwrap().edge().unwrap().clone()).collect();
        let e2s: Vec<_> = (0..N).map(|i| MakeEdge::from_points(&Pnt::new(xs[i], -3.0, 0.0), &Pnt::new(xs[i], 3.0, 0.0)).unwrap().edge().unwrap().clone()).collect();
        bench("EdgeEdge::LineLine", 5_000, |i| {
            let k = i % N;
            let mut ee = EdgeEdge::from_edges(e1s[k].clone(), e2s[k].clone());
            ee.perform().unwrap();
            ee.common_parts().first().map(|cp| cp.vertex_parameter1()).unwrap_or(0.0)
        });
    }

    // 3. IntTools_EdgeFace line/plane
    {
        let mut ctx = Context::new();
        let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
        let fpln = MakeFace::surface_bounds(&make_face::plane(&pln), -5.0, 5.0, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
        let es: Vec<_> = (0..N).map(|i| MakeEdge::from_points(&Pnt::new(xs[i], ys[i], -2.0), &Pnt::new(xs[i], ys[i], 2.0)).unwrap().edge().unwrap().clone()).collect();
        bench("EdgeFace::LinePlane", 2_000, |i| {
            let k = i % N;
            let mut ef = EdgeFace::new();
            ef.set_edge(es[k].clone());
            ef.set_face(fpln.clone());
            ef.set_range_bounds(0.0, 4.0);
            ef.perform(&mut ctx).unwrap();
            ef.common_parts().first().map(|cp| cp.vertex_parameter1()).unwrap_or(0.0)
        });
    }

    // 4. IntTools_FaceFace plane/plane
    {
        let mut ctx = Context::new();
        let f1 = MakeFace::surface_bounds(&make_face::plane(&Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()))), -5.0, 5.0, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
        let f2s: Vec<_> = (0..N).map(|i| {
            let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, ys[i], 0.0), Dir::new(0.1 * xs[i], 1.0, 0.2 * zs[i]).unwrap()));
            MakeFace::surface_bounds(&make_face::plane(&pln), -5.0, 5.0, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone()
        }).collect();
        bench("FaceFace::PlanePlane", 1_000, |i| {
            let k = i % N;
            let mut ff = FaceFace::new();
            ff.set_parameters(true, true, true, 1e-7);
            ff.perform(&f1, &f2s[k], &mut ctx).unwrap();
            if ff.is_done() {
                if let Ok(lines) = ff.lines() {
                    if let Some(c) = lines.first().and_then(|ic| ic.curve()) {
                        return c.last_parameter() - c.first_parameter();
                    }
                }
            }
            0.0
        });
    }

    // 5. IntTools_FaceFace plane/cylinder
    {
        let mut ctx = Context::new();
        let cyl = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
        let ps: Vec<_> = (0..N).map(|i| {
            let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, zs[i]), Dir::new(0.0, 0.1 * ys[i], 1.0).unwrap()));
            MakeFace::surface_bounds(&make_face::plane(&pln), -5.0, 5.0, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone()
        }).collect();
        bench("FaceFace::PlaneCyl", 400, |i| {
            let k = i % N;
            let mut ff = FaceFace::new();
            ff.set_parameters(true, true, true, 1e-7);
            ff.perform(&ps[k], &cyl, &mut ctx).unwrap();
            if ff.is_done() {
                if let Ok(lines) = ff.lines() {
                    if let Some(c) = lines.first().and_then(|ic| ic.curve()) {
                        return c.last_parameter() - c.first_parameter();
                    }
                }
            }
            0.0
        });
    }
}
