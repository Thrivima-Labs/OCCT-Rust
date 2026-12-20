//! Benchmark for occt-geomfill against OCCT 8.0.2 (pair: oracle/geomfill_bench.cpp).
//! Same splitmix64 inputs (seed 0x9f11), best of 5 runs; prints "<op> <ns/op> <checksum>".
use occt_geom::{BSplineCurve, Circle, Curve, GeomAdaptorCurve, GeomSurface, HCurve, Line};
use occt_geomfill::filling::coons;
use occt_geomfill::law::LawBSpline;
use occt_geomfill::location::{CurveAndTrihedron, LocationLaw};
use occt_geomfill::section::{NSections, SectionLaw, UniformSection};
use occt_geomfill::sweep::{ApproxStyle, Sweep};
use occt_geomfill::trihedron::{CorrectedFrenet, Fixed, Frenet, TrihedronLaw};
use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};
use std::f64::consts::PI;
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

const N: usize = 32;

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
    println!("{name:<24} {best:11.0}  {sum:.17e}");
}

fn make_helix(r: &mut Rng, npts: usize) -> BSplineCurve {
    let deg = 3i32;
    let nk = npts - deg as usize + 1;
    let k: Vec<f64> = (0..nk).map(|i| i as f64 / (nk - 1) as f64 * 4.0).collect();
    let mut m = vec![1i32; nk];
    m[0] = deg + 1;
    m[nk - 1] = deg + 1;
    let p: Vec<Pnt> = (0..npts)
        .map(|i| {
            let t = i as f64 / (npts - 1) as f64 * 4.0;
            Pnt::new(2.5 * t.cos(), 2.5 * t.sin(), 0.8 * t + r.uniform(-0.1, 0.1))
        })
        .collect();
    BSplineCurve::new(p, k, m, deg, false).unwrap()
}

fn main() {
    let mut r = Rng(0x9f11);

    let lp: Vec<f64> = (0..8).map(|_| r.uniform(-2.0, 2.0)).collect();
    let lk: Vec<f64> = (0..6).map(|i| i as f64 / 5.0).collect();
    let lm = vec![4, 1, 1, 1, 1, 4];
    let law = LawBSpline::new(&lp, &lk, &lm, 3, false).unwrap();
    let us: Vec<f64> = (0..N).map(|_| r.uniform(0.05, 0.95)).collect();

    let mut spines = Vec::with_capacity(N);
    let mut frenets = Vec::with_capacity(N);
    let mut cfrenets = Vec::with_capacity(N);
    for _ in 0..N {
        let bs = make_helix(&mut r, 8);
        let hc: HCurve = Arc::new(Curve::BSpline(bs));
        let ac = GeomAdaptorCurve::new(&hc).unwrap();
        let mut f = Frenet::new();
        f.set_curve(&ac).unwrap();
        let mut cf = CorrectedFrenet::new(false);
        cf.set_curve(&ac).unwrap();
        spines.push(ac);
        frenets.push(f);
        cfrenets.push(cf);
    }
    let ts: Vec<f64> = (0..N).map(|_| r.uniform(0.2, 3.8)).collect();

    let mut b1 = Vec::with_capacity(N);
    let mut b2 = Vec::with_capacity(N);
    let mut b3 = Vec::with_capacity(N);
    let mut b4 = Vec::with_capacity(N);
    for _ in 0..N {
        let (mut v1, mut v2, mut v3, mut v4) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for k in 0..4 {
            let s = k as f64 / 3.0;
            let z = r.uniform(-0.3, 0.3);
            v1.push(Pnt::new(s, 0.0, z * s * (1.0 - s)));
            v2.push(Pnt::new(1.0, s, z * s * (1.0 - s)));
            v3.push(Pnt::new(s, 1.0, -z * s * (1.0 - s)));
            v4.push(Pnt::new(0.0, s, -z * s * (1.0 - s)));
        }
        b1.push(v1);
        b2.push(v2);
        b3.push(v3);
        b4.push(v4);
    }

    let mut nseq = Vec::new();
    let mut npar = Vec::new();
    for k in 0..3 {
        let np = 5usize;
        let deg = 3i32;
        let nk = np - deg as usize + 1;
        let kn: Vec<f64> = (0..nk).map(|i| i as f64 / (nk - 1) as f64).collect();
        let mut mu = vec![1i32; nk];
        mu[0] = 4;
        mu[nk - 1] = 4;
        let po: Vec<Pnt> = (0..np)
            .map(|i| {
                let a = i as f64 / (np - 1) as f64 * PI;
                let sc = 1.0 + 0.3 * k as f64;
                Pnt::new(sc * a.cos(), sc * a.sin(), k as f64 * 1.5)
            })
            .collect();
        nseq.push(Curve::BSpline(BSplineCurve::new(po, kn, mu, deg, false).unwrap()));
        npar.push(k as f64 / 2.0);
    }
    let mut nsec = NSections::with_bounds(nseq, npar, 0.0, 1.0, 0.0, 1.0).unwrap();
    let mut sp = vec![Pnt::new(0.0, 0.0, 0.0); 5];
    let mut sdp = vec![Vec3::default(); 5];
    let mut sd2p = vec![Vec3::default(); 5];
    let mut sw = vec![0.0; 5];
    let mut sdw = vec![0.0; 5];
    let mut sd2w = vec![0.0; 5];

    bench("law_bspline_d2", 2000, |i| {
        let (v, d1, d2) = law.d2(us[i]);
        v + d1 + d2
    });

    bench("filling_coons", 200, |i| {
        let fill = coons(&b1[i], &b2[i], &b3[i], &b4[i]).unwrap();
        fill.pole(1, 1).z() + fill.pole(2, 2).z() + fill.pole(3, 3).z()
    });

    bench("frenet_d2", 500, |i| {
        let d = frenets[i].d2(ts[i]).unwrap().unwrap();
        d.tangent.x() + d.dtangent.y() + d.d2tangent.z() + d.normal.x() + d.d2normal.y() + d.d2binormal.z()
    });

    bench("corr_frenet_d2", 500, |i| {
        let d = cfrenets[i].d2(ts[i]).unwrap().unwrap();
        d.tangent.x() + d.dtangent.y() + d.d2tangent.z() + d.normal.x() + d.d2normal.y() + d.d2binormal.z()
    });

    bench("nsections_d2", 500, |i| {
        nsec.d2(us[i], &mut sp, &mut sdp, &mut sd2p, &mut sw, &mut sdw, &mut sd2w).unwrap();
        sp[2].x() + sdp[2].y() + sd2p[2].z()
    });

    bench("sweep_kpart_cyl", 200, |i| {
        let lin = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ));
        let ac = GeomAdaptorCurve::with_bounds(&Arc::new(Curve::Line(lin)), 0.0, 5.0).unwrap();
        let tri = Box::new(Fixed::new(&Vec3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let mut loc = CurveAndTrihedron::new(tri);
        loc.set_curve(&ac).unwrap();
        let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 1.0 + 0.05 * i as f64).unwrap();
        let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 5.0).unwrap();
        let mut swp = Sweep::new(&mut loc, true);
        swp.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
        let p = swp.surface().unwrap().d0(1.0, 2.5).unwrap();
        p.x() + p.y() + p.z()
    });

    bench("sweep_all_frenet", 2, |i| {
        let tri = Box::new(Frenet::new());
        let mut loc = CurveAndTrihedron::new(tri);
        loc.set_curve(&spines[i]).unwrap();
        let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 0.5).unwrap();
        let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 4.0).unwrap();
        let mut swp = Sweep::new(&mut loc, false);
        swp.set_tolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
        swp.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
        let p = swp.surface().unwrap().d0(1.0, 2.0).unwrap();
        p.x() + p.y() + p.z()
    });
}
