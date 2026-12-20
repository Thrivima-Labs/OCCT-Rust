//! Bnd_B3d/B3f, Bnd_B2d/B2f, Bnd_Sphere, Bnd_Range against goldens/bnd_misc.json (oracle/bnd_misc.cpp).
mod common;
use common::*;
use occt_bnd::bnd_range::{BndRange, IntersectStatus};
use occt_bnd::real::Real;
use occt_bnd::{BndB2, BndB3, BndSphere};
use occt_gp::{Ax1, Ax2d, Ax3, Pnt, Pnt2d, XY, XYZ};

fn b3<T: Real>(rd: &mut Rd) -> BndB3<T> {
    let n = rd.k();
    let mut b = BndB3::<T>::new();
    for _ in 0..n {
        match rd.k() {
            0 => b.add_xyz(&rd.xyz()),
            1 => b.enlarge(rd.n()),
            2 => {
                let c = rd.xyz();
                let h = rd.xyz();
                b.set_center(&c);
                b.set_hsize(&h);
            }
            _ => b.clear(),
        }
    }
    b
}
fn b2<T: Real>(rd: &mut Rd) -> BndB2<T> {
    let n = rd.k();
    let mut b = BndB2::<T>::new();
    for _ in 0..n {
        match rd.k() {
            0 => b.add_xy(&rd.xy()),
            1 => b.enlarge(rd.n()),
            2 => {
                let c = rd.xy();
                let h = rd.xy();
                b.set_center(&c);
                b.set_hsize(&h);
            }
            _ => b.clear(),
        }
    }
    b
}
fn raw3<T: Real>(v: &mut Vec<f64>, b: &BndB3<T>) {
    v.extend(b.center.iter().map(|x| x.to_f64()));
    v.extend(b.hsize.iter().map(|x| x.to_f64()));
}
fn raw2<T: Real>(v: &mut Vec<f64>, b: &BndB2<T>) {
    v.extend(b.center.iter().map(|x| x.to_f64()));
    v.extend(b.hsize.iter().map(|x| x.to_f64()));
}
fn x3(v: &mut Vec<f64>, p: XYZ) {
    v.extend_from_slice(&[p.x, p.y, p.z]);
}

fn op3<T: Real>(op: &str, rd: &mut Rd) -> Vec<f64> {
    let mut v = Vec::new();
    match op {
        "state" => {
            let a = b3::<T>(rd);
            raw3(&mut v, &a);
            v.push(bf(a.is_void()));
            x3(&mut v, a.corner_min());
            x3(&mut v, a.corner_max());
            v.push(a.square_extent());
        }
        "add_limit" => {
            let a = b3::<T>(rd);
            let b = b3::<T>(rd);
            let mut c = a;
            c.add(&b);
            raw3(&mut v, &c);
            let mut d = a;
            v.push(bf(d.limit(&b)));
            raw3(&mut v, &d);
            v.push(bf(a.is_out(&b)));
            v.push(bf(a.is_in(&b)));
        }
        "trsf" => {
            let a = b3::<T>(rd);
            let b = b3::<T>(rd);
            let t = rd.trsf();
            raw3(&mut v, &a.transformed(&t));
            v.push(bf(a.is_out_trsf(&b, &t)));
            v.push(bf(a.is_in_trsf(&b, &t)));
        }
        "is_out" => {
            let a = b3::<T>(rd);
            let p = rd.xyz();
            let d = rd.dir();
            let rad = rd.n();
            let over = rd.n();
            let l = Ax1::new(Pnt::from_xyz(p), d);
            let pl = Ax3::from_pnt_dir(Pnt::from_xyz(p), d);
            v.extend_from_slice(&[
                bf(a.is_out_xyz(&p)),
                bf(a.is_out_sphere(&p, rad, false)),
                bf(a.is_out_sphere(&p, rad, true)),
                bf(a.is_out_line(&l, false, over)),
                bf(a.is_out_line(&l, true, over)),
                bf(a.is_out_plane(&pl)),
            ]);
        }
        o => panic!("{o}"),
    }
    v
}

fn op2<T: Real>(op: &str, rd: &mut Rd) -> Vec<f64> {
    let mut v = Vec::new();
    let xy = |v: &mut Vec<f64>, p: XY| v.extend_from_slice(&[p.x(), p.y()]);
    match op {
        "state" => {
            let a = b2::<T>(rd);
            raw2(&mut v, &a);
            v.push(bf(a.is_void()));
            xy(&mut v, a.corner_min());
            xy(&mut v, a.corner_max());
            v.push(a.square_extent());
        }
        "add_limit" => {
            let a = b2::<T>(rd);
            let b = b2::<T>(rd);
            let mut c = a;
            c.add(&b);
            raw2(&mut v, &c);
            let mut d = a;
            v.push(bf(d.limit(&b)));
            raw2(&mut v, &d);
            v.push(bf(a.is_out(&b)));
            v.push(bf(a.is_in(&b)));
        }
        "trsf" => {
            let a = b2::<T>(rd);
            let b = b2::<T>(rd);
            let t = rd.trsf2();
            raw2(&mut v, &a.transformed(&t));
            v.push(bf(a.is_out_trsf(&b, &t)));
            v.push(bf(a.is_in_trsf(&b, &t)));
        }
        "is_out" => {
            let a = b2::<T>(rd);
            let p = rd.xy();
            let p2 = rd.xy();
            let d = rd.dir2();
            let rad = rd.n();
            v.extend_from_slice(&[
                bf(a.is_out_xy(&p)),
                bf(a.is_out_circle(&p, rad, false)),
                bf(a.is_out_circle(&p, rad, true)),
                bf(a.is_out_line(&Ax2d::new(Pnt2d::from_xy(p), d))),
                bf(a.is_out_segment(&p, &p2)),
            ]);
        }
        o => panic!("{o}"),
    }
    v
}

fn putr(v: &mut Vec<f64>, r: &BndRange) {
    match r.get_bounds() {
        Some((f, l)) => v.extend_from_slice(&[f, l, 0.0]),
        None => v.extend_from_slice(&[f64::NAN, f64::NAN, 1.0]),
    }
}

#[test]
fn bnd_misc() {
    run("bnd_misc", 0, |op, rd| {
        if let Some(o) = op.strip_prefix("b3d_") {
            return Ok(op3::<f64>(o, rd));
        }
        if let Some(o) = op.strip_prefix("b3f_") {
            return Ok(op3::<f32>(o, rd));
        }
        if let Some(o) = op.strip_prefix("b2d_") {
            return Ok(op2::<f64>(o, rd));
        }
        if let Some(o) = op.strip_prefix("b2f_") {
            return Ok(op2::<f32>(o, rd));
        }
        let mut v = Vec::new();
        match op {
            "sphere" => {
                let c = rd.xyz();
                let mut s1 = BndSphere::new(c, rd.n(), rd.n() as i32, rd.n() as i32);
                s1.is_valid = rd.n() != 0.0;
                let c2 = rd.xyz();
                let s2 = BndSphere::new(c2, rd.n(), rd.n() as i32, rd.n() as i32);
                let p = rd.xyz();
                let maxd = rd.n();
                let (a, b) = s1.distances(&p);
                v.extend_from_slice(&[a, b]);
                let (a, b) = s1.square_distances(&p);
                v.extend_from_slice(&[a, b]);
                let (pr, dd, inside) = s1.project(&p);
                x3(&mut v, pr);
                v.extend_from_slice(&[dd, bf(inside), s1.distance(&p), s1.square_distance(&p), s1.square_extent(), bf(s1.is_out(&s2))]);
                let mut m = maxd;
                v.push(bf(s1.is_out_pnt(&p, &mut m)));
                v.push(m);
                let mut s3 = s1;
                s3.add(&s2);
                x3(&mut v, s3.center);
                v.extend_from_slice(&[s3.radius, bf(s3.is_valid), s3.u as f64, s3.v as f64]);
            }
            "range" => {
                let rr = |rd: &mut Rd| {
                    let nonvoid = rd.n() != 0.0;
                    let (f, l) = (rd.n(), rd.n());
                    if nonvoid { BndRange::new(f, l).unwrap() } else { BndRange::default() }
                };
                let a = rr(rd);
                let c = rr(rd);
                let (val, per, lam, d) = (rd.n(), rd.n(), rd.n(), rd.n());
                let mut x = a;
                x.common(&c);
                putr(&mut v, &x);
                let mut x = a;
                let ok = x.union(&c);
                v.push(bf(ok));
                putr(&mut v, &x);
                v.push(a.is_intersected(val, per) as i32 as f64);
                let mut l = Vec::new();
                a.split(val, &mut l, per);
                v.push(l.len() as f64);
                for r in &l {
                    putr(&mut v, r);
                }
                let mut x = a;
                x.add(val);
                putr(&mut v, &x);
                let mut x = a;
                x.add_range(&c);
                putr(&mut v, &x);
                v.push(a.get_intermediate_point(lam).unwrap_or(f64::NAN));
                v.push(a.center().unwrap_or(f64::NAN));
                v.push(a.delta());
                let mut x = a;
                x.enlarge(d);
                putr(&mut v, &x);
                putr(&mut v, &a.shifted(d));
                let mut x = a;
                x.trim_from(val);
                putr(&mut v, &x);
                let mut x = a;
                x.trim_to(val);
                putr(&mut v, &x);
                v.push(bf(a.is_out(val)));
                v.push(bf(a.is_out_range(&c)));
                let _ = IntersectStatus::Out;
            }
            "range_ctor" => {
                let (f, l) = (rd.n(), rd.n());
                v.push(BndRange::new(f, l).map_err(|_| ())?.delta());
            }
            o => panic!("{o}"),
        }
        Ok(v)
    });
}
