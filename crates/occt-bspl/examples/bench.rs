//! Benchmark for occt-bspl against OCCT 8.0.2 (pair: oracle/bspl_bench.cpp). Same inputs (splitmix64, seed 0xb5b1),
//! same loops; prints "<op> <ns/op> <checksum>" with the best of 5 runs. The checksums must equal the C++ ones.
//!   cargo run --release -p occt-bspl --example bench
use occt_bspl::bsplclib as cl;
use occt_bspl::bsplslib::{self as sl, Surface};
use occt_bspl::cache::CurveCache;
use occt_bspl::scache::SurfaceCache;
use std::hint::black_box;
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
    println!("{name:<26} {best:8.2}  {sum:.17e}");
}

/// Clamped knots: `nk` distinct knots, end multiplicities deg+1, interior 1.
fn knots_of(r: &mut Rng, deg: i32, nk: usize) -> (Vec<f64>, Vec<i32>) {
    let mut k = 0.0;
    let mut kv = Vec::with_capacity(nk);
    let mut mv = Vec::with_capacity(nk);
    for i in 1..=nk {
        kv.push(k);
        k += r.uniform(0.5, 1.5);
        mv.push(if i == 1 || i == nk { deg + 1 } else { 1 });
    }
    (kv, mv)
}

fn flat(k: &[f64], m: &[i32], deg: i32) -> Vec<f64> {
    let mut f = vec![0.0; cl::knot_sequence_length(m, deg, false) as usize];
    cl::knot_sequence(k, m, deg, false, &mut f);
    f
}

fn main() {
    let mut r = Rng(0xb5b1);
    let (deg, nk) = (3, 20);
    let (k, m) = knots_of(&mut r, deg, nk);
    let np = cl::nb_poles(deg, false, &m) as usize;
    let mut p = Vec::with_capacity(np);
    let mut w = Vec::with_capacity(np);
    for _ in 0..np {
        let (x, y, z) = (r.uniform(-10., 10.), r.uniform(-10., 10.), r.uniform(-10., 10.));
        p.push([x, y, z]);
        w.push(r.uniform(0.5, 2.));
    }
    let f = flat(&k, &m, deg);
    let (a, b) = (k[0], k[nk - 1]);
    let u: Vec<f64> = (0..N).map(|_| r.uniform(a, b)).collect();
    let mut us = u.clone();
    us.sort_by(|x, y| x.partial_cmp(y).unwrap());

    let (sdeg, snu, snv) = (3, 9, 7);
    let (suk, sum_) = knots_of(&mut r, sdeg, snu);
    let (svk, svm) = knots_of(&mut r, sdeg, snv);
    let npu = cl::nb_poles(sdeg, false, &sum_) as usize;
    let npv = cl::nb_poles(sdeg, false, &svm) as usize;
    let mut sp = Vec::with_capacity(npu * npv);
    let mut sw = Vec::with_capacity(npu * npv);
    for _ in 0..npu * npv {
        let (x, y, z) = (r.uniform(-10., 10.), r.uniform(-10., 10.), r.uniform(-10., 10.));
        sp.push([x, y, z]);
        sw.push(r.uniform(0.5, 2.));
    }
    let suf = flat(&suk, &sum_, sdeg);
    let svf = flat(&svk, &svm, sdeg);
    let mut su = vec![0.0; N];
    let mut sv = vec![0.0; N];
    for i in 0..N {
        su[i] = r.uniform(suk[0], suk[snu - 1]);
        sv[i] = r.uniform(svk[0], svk[snv - 1]);
    }
    let mut gu = vec![0.0; N];
    let mut gv = vec![0.0; N];
    for i in 0..32 {
        for j in 0..32 {
            gu[i * 32 + j] = suk[0] + (suk[snu - 1] - suk[0]) * (i as f64 + 0.5) / 32.0;
            gv[i * 32 + j] = svk[0] + (svk[snv - 1] - svk[0]) * (j as f64 + 0.5) / 32.0;
        }
    }

    const R: usize = 200;
    let (pp, kk, mm) = (&p[..], &k[..], Some(&m[..]));
    let ww = Some(&w[..]);
    bench("curve_d0", R, |i| cl::d0(u[i], 0, deg, false, pp, None, kk, mm).unwrap()[0]);
    bench("curve_d1", R, |i| {
        let (p, v) = cl::d1(u[i], 0, deg, false, pp, None, kk, mm).unwrap();
        p[0] + v[1]
    });
    bench("curve_d2", R, |i| {
        let (p, v, w) = cl::d2(u[i], 0, deg, false, pp, None, kk, mm).unwrap();
        p[0] + v[1] + w[2]
    });
    bench("curve_d0_rational", R, |i| cl::d0(u[i], 0, deg, false, pp, ww, kk, mm).unwrap()[0]);
    bench("curve_d1_rational", R, |i| {
        let (p, v) = cl::d1(u[i], 0, deg, false, pp, ww, kk, mm).unwrap();
        p[0] + v[1]
    });
    bench("curve_d2_rational", R, |i| {
        let (p, v, w) = cl::d2(u[i], 0, deg, false, pp, ww, kk, mm).unwrap();
        p[0] + v[1] + w[2]
    });
    {
        let mut c = CurveCache::<3>::new(deg, false, &f, false);
        bench("cached_curve_d0_sweep", R, |i| {
            let u = us[i];
            if !c.is_cache_valid(u) {
                c.build_cache(u, &f, pp, None).unwrap();
            }
            c.d0(u)[0]
        });
        bench("cached_curve_d1_sweep", R, |i| {
            let u = us[i];
            if !c.is_cache_valid(u) {
                c.build_cache(u, &f, pp, None).unwrap();
            }
            let (p, v) = c.d1(u);
            p[0] + v[1]
        });
        bench("cached_curve_d2_sweep", R, |i| {
            let u = us[i];
            if !c.is_cache_valid(u) {
                c.build_cache(u, &f, pp, None).unwrap();
            }
            let (p, v, w) = c.d2(u);
            p[0] + v[1] + w[2]
        });
        bench("cached_curve_d0_random", R, |i| {
            let u = u[i];
            if !c.is_cache_valid(u) {
                c.build_cache(u, &f, pp, None).unwrap();
            }
            c.d0(u)[0]
        });
    }
    {
        let mut c = CurveCache::<3>::new(deg, false, &f, true);
        bench("cached_curve_d1_rat_sweep", R, |i| {
            let u = us[i];
            if !c.is_cache_valid(u) {
                c.build_cache(u, &f, pp, ww).unwrap();
            }
            let (p, v) = c.d1(u);
            p[0] + v[1]
        });
    }
    let s = Surface {
        poles: &sp,
        nb_v: npv,
        weights: None,
        uknots: &suk,
        vknots: &svk,
        umults: Some(&sum_),
        vmults: Some(&svm),
        udegree: sdeg,
        vdegree: sdeg,
        urational: false,
        vrational: false,
        uperiodic: false,
        vperiodic: false,
    };
    let sr = Surface { weights: Some(&sw), urational: true, vrational: true, ..s };
    bench("surface_d0", R, |i| sl::d0(su[i], sv[i], 0, 0, &s).unwrap()[0]);
    bench("surface_d1", R, |i| {
        let [p, du, dv] = sl::d1(su[i], sv[i], 0, 0, &s).unwrap();
        p[0] + du[1] + dv[2]
    });
    bench("surface_d0_rational", R, |i| sl::d0(su[i], sv[i], 0, 0, &sr).unwrap()[0]);
    bench("surface_d1_rational", R, |i| {
        let [p, du, dv] = sl::d1(su[i], sv[i], 0, 0, &sr).unwrap();
        p[0] + du[1] + dv[2]
    });
    {
        let mut c = SurfaceCache::new(sdeg, false, &suf, sdeg, false, &svf, false);
        bench("cached_surface_d0_grid", R, |i| {
            let (u, v) = (gu[i], gv[i]);
            if !c.is_cache_valid(u, v) {
                c.build_cache(u, v, &suf, &svf, &sp, npv, None).unwrap();
            }
            c.d0(u, v)[0]
        });
        bench("cached_surface_d1_grid", R, |i| {
            let (u, v) = (gu[i], gv[i]);
            if !c.is_cache_valid(u, v) {
                c.build_cache(u, v, &suf, &svf, &sp, npv, None).unwrap();
            }
            let [p, du, dv] = c.d1(u, v);
            p[0] + du[1] + dv[2]
        });
        bench("cached_surface_d0_random", R, |i| {
            let (u, v) = (su[i], sv[i]);
            if !c.is_cache_valid(u, v) {
                c.build_cache(u, v, &suf, &svf, &sp, npv, None).unwrap();
            }
            c.d0(u, v)[0]
        });
    }
    {
        let mut c = SurfaceCache::new(sdeg, false, &suf, sdeg, false, &svf, true);
        bench("cached_surface_d1_rat_grid", R, |i| {
            let (u, v) = (gu[i], gv[i]);
            if !c.is_cache_valid(u, v) {
                c.build_cache(u, v, &suf, &svf, &sp, npv, Some(&sw)).unwrap();
            }
            let [p, du, dv] = c.d1(u, v);
            p[0] + du[1] + dv[2]
        });
    }
    bench("insert_knot", 20, |i| {
        let mut np_ = vec![[0.0; 3]; np + 1];
        cl::insert_knot(u[i], 1, deg, false, pp, None, kk, &m, &mut np_, None);
        np_[np / 2 - 1][0]
    });
    bench("insert_knot_rational", 20, |i| {
        let mut np_ = vec![[0.0; 3]; np + 1];
        let mut nw = vec![0.0; np + 1];
        cl::insert_knot(u[i], 1, deg, false, pp, ww, kk, &m, &mut np_, Some(&mut nw));
        np_[np / 2 - 1][0] + nw[np / 2 - 1]
    });
}
