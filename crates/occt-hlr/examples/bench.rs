//! Single-threaded benchmark for `occt-hlr`. Pairs with `oracle/hlr_bench.cpp`.

use occt_gp::{Ax2, Ax3, Dir, Pnt, Sphere};
use occt_hlr::contap::ContAna;
use occt_hlr::hlralgo::{EdgeStatus, Projector};
use occt_hlr::hlrbrep::{HlrPolyAlgo, PolyHlrToShape};
use occt_mesh::IncrementalMesh;
use occt_prim::api::MakeBox;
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

fn best_ns<F: FnMut(usize) -> f64>(iters: usize, mut f: F) -> (f64, f64) {
    let mut best = f64::MAX;
    let mut s = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        s = std::hint::black_box(f(iters));
        let ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        if ns < best {
            best = ns;
        }
    }
    (best, s)
}

fn main() {
    let mut rng = Rng(0x517cc1b727220a95);
    let mut pts = Vec::with_capacity(64);
    for _ in 0..64 {
        let x = rng.uniform(-10.0, 10.0);
        let y = rng.uniform(-10.0, 10.0);
        let z = rng.uniform(-10.0, 10.0);
        pts.push(Pnt::new(x, y, z));
    }
    let pr = Projector::from_ax2(&Ax2::from_pnt_dir(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(1.3, -2.1, 0.7).unwrap(),
    ));
    let (ns_proj, sum) = best_ns(20_000, |it| {
        let mut acc = 0.0;
        for i in 0..it {
            let (x, y, z) = pr.project_xyz(&pts[i & 63]);
            acc += x + y + z;
        }
        acc
    });
    println!("project_xyz {ns_proj:.1} {sum:.10}");

    let mut dirs = Vec::with_capacity(64);
    for _ in 0..64 {
        let dx = rng.uniform(-1.0, 1.0);
        let dy = rng.uniform(-1.0, 1.0);
        let dz = rng.uniform(-1.0, 1.0);
        dirs.push(Dir::new(dx, dy, dz).unwrap());
    }
    let sph = Sphere::new(Ax3::default(), 8.0).unwrap();
    let (ns_cont, sum) = best_ns(5_000, |it| {
        let mut ca = ContAna::new();
        let mut acc = 0.0;
        for i in 0..it {
            ca.perform_sphere_dir(&sph, &dirs[i & 63]);
            if ca.is_done() && ca.nb_contours().unwrap_or(0) > 0 {
                if let Ok(c) = ca.circle() {
                    acc += c.radius() + c.axis().direction().x();
                }
            }
        }
        acc
    });
    println!("contana_sphere {ns_cont:.1} {sum:.10}");

    let (ns_es, sum) = best_ns(10_000, |it| {
        let mut acc = 0.0;
        for _ in 0..it {
            let mut es = EdgeStatus::new(0.0, 1e-7, 1.0, 1e-7);
            es.hide(0.1, 1e-7, 0.3, 1e-7, false, false);
            es.hide(0.25, 1e-7, 0.5, 1e-7, false, false);
            es.hide(0.7, 1e-7, 0.9, 1e-7, false, false);
            acc += es.nb_visible_part() as f64;
        }
        acc
    });
    println!("edge_status_hide {ns_es:.1} {sum:.10}");

    let box_shape = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let mesh = IncrementalMesh::new(&box_shape, 0.5, false, 0.5).result().clone();
    let pr_iso = Projector::from_ax2(&Ax2::from_pnt_dir(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(1.0, 1.0, 1.0).unwrap(),
    ));
    let (ns_poly, sum) = best_ns(500, |it| {
        let mut acc = 0.0;
        for _ in 0..it {
            let mut hlr = HlrPolyAlgo::new();
            hlr.set_projector(pr_iso.clone());
            hlr.load_with_mesh(box_shape.clone(), mesh.clone());
            hlr.update();
            let mut h2s = PolyHlrToShape::new();
            h2s.update(&mut hlr);
            let nv = h2s.v_compound().len();
            let nh = h2s.h_compound().len();
            acc += nv as f64 + nh as f64 * 100.0;
        }
        acc
    });
    println!("poly_hlr_box_iso {ns_poly:.1} {sum:.10}");
}
