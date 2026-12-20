//! Goldens for Geom_BSplineSurface and Geom_BezierSurface (oracle/geom_bsurf.cpp).

mod common;

use common::{run, In, Out, Put, R, UNKNOWN};
use occt_geom::{BSplineSurface, BezierSurface, Curve, GeomCurve, GeomSurface};
use occt_gp::Pnt;

fn read_bs(i: &mut In) -> BSplineSurface {
    let (ud, vd, up, vp) = (i.int(), i.int(), i.bool(), i.bool());
    let (nuk, nvk) = (i.int() as usize, i.int() as usize);
    let uk = i.fs(nuk);
    let vk = i.fs(nvk);
    let um = i.ints(nuk);
    let vm = i.ints(nvk);
    let (nu, nv) = (i.int() as usize, i.int() as usize);
    let poles = i.pnts(nu * nv);
    let (ur, vr) = (i.bool(), i.bool());
    if ur || vr {
        let w = i.fs(nu * nv);
        BSplineSurface::new_rational(&poles, &w, nv, &uk, &vk, &um, &vm, ud, vd, up, vp).unwrap()
    } else {
        BSplineSurface::new(&poles, nv, &uk, &vk, &um, &vm, ud, vd, up, vp).unwrap()
    }
}

fn read_bz(i: &mut In) -> BezierSurface {
    let (nu, nv) = (i.int() as usize, i.int() as usize);
    let poles = i.pnts(nu * nv);
    let (ur, vr) = (i.bool(), i.bool());
    if ur || vr {
        let w = i.fs(nu * nv);
        BezierSurface::new_rational(&poles, &w, nv).unwrap()
    } else {
        BezierSurface::new(&poles, nv).unwrap()
    }
}

struct BS<'a>(&'a BSplineSurface);
impl Put for BS<'_> {
    fn put(&self, o: &mut Out) {
        let s = self.0;
        for x in [s.u_degree(), s.v_degree()] {
            x.put(o);
        }
        s.is_u_periodic().put(o);
        s.is_v_periodic().put(o);
        s.nb_u_knots().put(o);
        s.nb_v_knots().put(o);
        s.u_knots().to_vec().put(o);
        s.v_knots().to_vec().put(o);
        for m in s.u_multiplicities().iter().chain(s.v_multiplicities()) {
            m.put(o);
        }
        s.nb_u_poles().put(o);
        s.nb_v_poles().put(o);
        for p in s.poles() {
            p.put(o);
        }
        s.is_u_rational().put(o);
        s.is_v_rational().put(o);
        if s.is_u_rational() || s.is_v_rational() {
            s.weights().to_vec().put(o);
        }
    }
}

struct BZ<'a>(&'a BezierSurface);
impl Put for BZ<'_> {
    fn put(&self, o: &mut Out) {
        let s = self.0;
        s.nb_u_poles().put(o);
        s.nb_v_poles().put(o);
        for p in s.poles() {
            p.put(o);
        }
        s.is_u_rational().put(o);
        s.is_v_rational().put(o);
        if s.is_u_rational() || s.is_v_rational() {
            s.weights().to_vec().put(o);
        }
    }
}

struct C<'a>(&'a Curve);
impl Put for C<'_> {
    fn put(&self, o: &mut Out) {
        match self.0 {
            Curve::BSpline(c) => {
                6.0.put(o);
                c.degree().put(o);
                c.is_periodic().put(o);
                c.nb_knots().put(o);
                c.knots().to_vec().put(o);
                for m in c.multiplicities() {
                    m.put(o);
                }
                c.nb_poles().put(o);
                for p in c.poles() {
                    p.put(o);
                }
                c.is_rational().put(o);
                if c.is_rational() {
                    c.weights().put(o);
                }
            }
            Curve::Bezier(c) => {
                5.0.put(o);
                c.nb_poles().put(o);
                for p in c.poles() {
                    p.put(o);
                }
                c.is_rational().put(o);
                if c.is_rational() {
                    c.weights().put(o);
                }
            }
            _ => unreachable!(),
        }
    }
}

/// The evaluations every modification op appends: a 3 x 3 grid of D0 over the bounds.
fn grid<S: GeomSurface>(s: &S, o: &mut Out) -> occt_geom::Result<()> {
    let (u1, u2, v1, v2) = s.bounds();
    for k in 0..=2 {
        for l in 0..=2 {
            s.d0(u1 + (u2 - u1) * 0.37 * k as f64, v1 + (v2 - v1) * 0.41 * l as f64)?.put(o);
        }
    }
    Ok(())
}

fn bs_mod(i: &mut In, f: impl FnOnce(&mut BSplineSurface, &mut In) -> occt_geom::Result<()>) -> R {
    let mut s = read_bs(i);
    f(&mut s, i)?;
    let mut o = Out::default();
    BS(&s).put(&mut o);
    grid(&s, &mut o)?;
    Ok(o.0)
}
fn bz_mod(i: &mut In, f: impl FnOnce(&mut BezierSurface, &mut In) -> occt_geom::Result<()>) -> R {
    let mut s = read_bz(i);
    f(&mut s, i)?;
    let mut o = Out::default();
    BZ(&s).put(&mut o);
    grid(&s, &mut o)?;
    Ok(o.0)
}

fn shape(s: occt_geom::Shape) -> f64 {
    s as i32 as f64
}

fn eval_points<S: GeomSurface>(s: &S, uv: &[(f64, f64)], o: &mut Out) -> occt_geom::Result<()> {
    for &(u, v) in uv {
        s.d0(u, v)?.put(o);
    }
    for &(u, v) in uv {
        s.d1(u, v)?.put(o);
    }
    for &(u, v) in uv {
        s.d2(u, v)?.put(o);
    }
    for &(u, v) in uv {
        s.d3(u, v)?.put(o);
    }
    Ok(())
}

fn eval(op: &str, i: &mut In) -> R {
    match op {
        "bs_new" => {
            let (ud, vd, up, vp) = (i.int(), i.int(), i.bool(), i.bool());
            let (nuk, nvk) = (i.int() as usize, i.int() as usize);
            let uk = i.fs(nuk);
            let vk = i.fs(nvk);
            let um = i.ints(nuk);
            let vm = i.ints(nvk);
            let (nu, nv) = (i.int() as usize, i.int() as usize);
            let poles = i.pnts(nu * nv);
            let s = if i.bool() {
                let w = i.fs(nu * nv);
                BSplineSurface::new_rational(&poles, &w, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?
            } else {
                BSplineSurface::new(&poles, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?
            };
            let mut o = Out::default();
            BS(&s).put(&mut o);
            shape(s.continuity()).put(&mut o);
            let (u1, u2, v1, v2) = s.bounds();
            for x in [u1, u2, v1, v2] {
                x.put(&mut o);
            }
            for x in [s.first_u_knot_index(), s.last_u_knot_index(), s.first_v_knot_index(), s.last_v_knot_index()] {
                x.put(&mut o);
            }
            s.u_knot_sequence().to_vec().put(&mut o);
            s.v_knot_sequence().to_vec().put(&mut o);
            Ok(o.0)
        }
        "bs_eval" => {
            let s = read_bs(i);
            let uv: Vec<(f64, f64)> = (0..8).map(|_| (i.f(), i.f())).collect();
            let mut o = Out::default();
            for &(u, v) in &uv {
                let (mut uu, mut vv) = (u, v);
                s.periodic_normalization(&mut uu, &mut vv)?;
                uu.put(&mut o);
                vv.put(&mut o);
            }
            eval_points(&s, &uv, &mut o)?;
            Ok(o.0)
        }
        "bs_dn" | "bz_dn" => {
            let mut o = Out::default();
            if op == "bs_dn" {
                let s = read_bs(i);
                for _ in 0..8 {
                    let (u, v, nu, nv) = (i.f(), i.f(), i.int(), i.int());
                    s.dn(u, v, nu, nv)?.put(&mut o);
                }
            } else {
                let s = read_bz(i);
                for _ in 0..6 {
                    let (u, v, nu, nv) = (i.f(), i.f(), i.int(), i.int());
                    s.dn(u, v, nu, nv)?.put(&mut o);
                }
            }
            Ok(o.0)
        }
        "bs_props" => {
            let s = read_bs(i);
            let mut o = Out::default();
            let (u1, u2, v1, v2) = s.bounds();
            for x in [u1, u2, v1, v2] {
                x.put(&mut o);
            }
            for b in [s.is_u_closed(), s.is_v_closed(), s.is_u_periodic(), s.is_v_periodic()] {
                b.put(&mut o);
            }
            shape(s.continuity()).put(&mut o);
            for k in 0..=8 {
                s.is_cnu(k)?.put(&mut o);
                s.is_cnv(k)?.put(&mut o);
            }
            s.u_reversed_parameter(0.3).put(&mut o);
            s.v_reversed_parameter(-1.7).put(&mut o);
            Ok(o.0)
        }
        "bs_iso" => {
            let s = read_bs(i);
            let (u, v, cr) = (i.f(), i.f(), i.bool());
            let mut o = Out::default();
            C(&s.u_iso(u)?).put(&mut o);
            C(&s.v_iso(v)?).put(&mut o);
            C(&s.u_iso_check(u, cr)?).put(&mut o);
            C(&s.v_iso_check(v, cr)?).put(&mut o);
            Ok(o.0)
        }
        "bs_locate" => {
            let s = read_bs(i);
            let t1 = i.f();
            let mut o = Out::default();
            let (ut, vt) = s.resolution(t1);
            ut.put(&mut o);
            vt.put(&mut o);
            for _ in 0..4 {
                let (u, v, tol, rep) = (i.f(), i.f(), i.f(), i.bool());
                let (i1, i2) = s.locate_u(u, tol, rep)?;
                let (j1, j2) = s.locate_v(v, tol, rep)?;
                for x in [i1, i2, j1, j2] {
                    x.put(&mut o);
                }
            }
            Ok(o.0)
        }
        "bs_ureverse" => bs_mod(i, |s, _| {
            s.u_reverse();
            Ok(())
        }),
        "bs_vreverse" => bs_mod(i, |s, _| {
            s.v_reverse();
            Ok(())
        }),
        "bs_exchange" => bs_mod(i, |s, _| {
            s.exchange_uv();
            Ok(())
        }),
        "bs_transform" => bs_mod(i, |s, i| s.transform(&i.trsf())),
        "bs_increase_degree" => bs_mod(i, |s, i| {
            let (du, dv) = (i.int(), i.int());
            s.increase_degree(du, dv)
        }),
        "bs_insert_knot" => bs_mod(i, |s, i| {
            let (in_u, p, m, tol, add) = (i.bool(), i.f(), i.int(), i.f(), i.bool());
            if in_u {
                s.insert_u_knot(p, m, tol, add)
            } else {
                s.insert_v_knot(p, m, tol, add)
            }
        }),
        "bs_remove_knot" => {
            let mut s = read_bs(i);
            let (in_u, idx, m, tol) = (i.bool(), i.int(), i.int(), i.f());
            let ok = if in_u { s.remove_u_knot(idx, m, tol)? } else { s.remove_v_knot(idx, m, tol)? };
            let mut o = Out::default();
            ok.put(&mut o);
            BS(&s).put(&mut o);
            Ok(o.0)
        }
        "bs_set_uperiodic" => bs_mod(i, |s, _| {
            if !s.is_u_periodic() {
                s.set_u_periodic();
            }
            Ok(())
        }),
        "bs_set_vperiodic" => bs_mod(i, |s, _| {
            if !s.is_v_periodic() {
                s.set_v_periodic();
            }
            Ok(())
        }),
        "bs_set_unotperiodic" => bs_mod(i, |s, _| {
            s.set_u_not_periodic();
            Ok(())
        }),
        "bs_set_vnotperiodic" => bs_mod(i, |s, _| {
            s.set_v_not_periodic();
            Ok(())
        }),
        "bs_set_uorigin" => bs_mod(i, |s, i| s.set_u_origin(i.int())),
        "bs_set_vorigin" => bs_mod(i, |s, i| s.set_v_origin(i.int())),
        "bs_segment" | "bs_check_and_segment" => bs_mod(i, |s, i| {
            let (a, b, c, d) = (i.f(), i.f(), i.f(), i.f());
            let t = occt_gp::precision::p_confusion();
            if op == "bs_segment" {
                s.segment(a, b, c, d, t, t)
            } else {
                s.check_and_segment(a, b, c, d, t, t)
            }
        }),
        "bs_set_weight" => bs_mod(i, |s, i| {
            let (a, b, w) = (i.int(), i.int(), i.f());
            s.set_weight(a, b, w)
        }),
        "bs_set_pole" => bs_mod(i, |s, i| {
            let (a, b, p) = (i.int(), i.int(), i.pnt());
            s.set_pole(a, b, p);
            Ok(())
        }),
        "bs_set_pole_w" => bs_mod(i, |s, i| {
            let (a, b, p, w) = (i.int(), i.int(), i.pnt(), i.f());
            s.set_pole_weight(a, b, p, w)
        }),
        "bs_set_weight_col" => bs_mod(i, |s, i| {
            let (j, lower, len) = (i.int(), i.int(), i.int() as usize);
            let w = i.fs(len);
            s.set_weight_col(j, lower, &w)
        }),
        "bs_set_knot" => bs_mod(i, |s, i| {
            let (in_u, idx, k) = (i.bool(), i.int(), i.f());
            if in_u {
                s.set_u_knot(idx, k)
            } else {
                s.set_v_knot(idx, k)
            }
        }),
        "bs_increase_mult" => bs_mod(i, |s, i| {
            let (in_u, idx, m) = (i.bool(), i.int(), i.int());
            if in_u {
                s.increase_u_multiplicity(idx, m)
            } else {
                s.increase_v_multiplicity(idx, m)
            }
        }),

        // ------------------------------------------------------------------ Bezier
        "bz_new" => {
            let (nu, nv) = (i.int() as usize, i.int() as usize);
            let poles: Vec<Pnt> = i.pnts(nu * nv);
            let s = if i.bool() {
                let w = i.fs(nu * nv);
                BezierSurface::new_rational(&poles, &w, nv)?
            } else {
                BezierSurface::new(&poles, nv)?
            };
            let mut o = Out::default();
            BZ(&s).put(&mut o);
            Ok(o.0)
        }
        "bz_eval" => {
            let s = read_bz(i);
            let uv: Vec<(f64, f64)> = (0..6).map(|_| (i.f(), i.f())).collect();
            let mut o = Out::default();
            eval_points(&s, &uv, &mut o)?;
            Ok(o.0)
        }
        "bz_uiso" => {
            let s = read_bz(i);
            let (u, v) = (i.f(), i.f());
            let mut o = Out::default();
            C(&s.u_iso(u)?).put(&mut o);
            C(&s.v_iso(v)?).put(&mut o);
            Ok(o.0)
        }
        "bz_props" => {
            let s = read_bz(i);
            let mut o = Out::default();
            s.is_u_closed().put(&mut o);
            s.is_v_closed().put(&mut o);
            shape(s.continuity()).put(&mut o);
            let (ut, vt) = s.resolution(1e-3);
            ut.put(&mut o);
            vt.put(&mut o);
            Ok(o.0)
        }
        "bz_ureverse" => bz_mod(i, |s, _| {
            s.u_reverse();
            Ok(())
        }),
        "bz_vreverse" => bz_mod(i, |s, _| {
            s.v_reverse();
            Ok(())
        }),
        "bz_exchange" => bz_mod(i, |s, _| {
            s.exchange_uv();
            Ok(())
        }),
        "bz_transform" => bz_mod(i, |s, i| s.transform(&i.trsf())),
        "bz_increase" => bz_mod(i, |s, i| {
            let (a, b) = (i.int(), i.int());
            s.increase(a, b)
        }),
        "bz_segment" => bz_mod(i, |s, i| {
            let (a, b, c, d) = (i.f(), i.f(), i.f(), i.f());
            s.segment(a, b, c, d)
        }),
        "bz_insert_pole" => bz_mod(i, |s, i| {
            let (col, withw, before, idx) = (i.bool(), i.bool(), i.bool(), i.int());
            let n2 = if col { s.nb_u_poles() } else { s.nb_v_poles() } as usize;
            let cp = i.pnts(n2);
            let cw = i.fs(n2);
            let w = if withw { Some(&cw[..]) } else { None };
            match (col, before) {
                (true, true) => s.insert_pole_col_before(idx, &cp, w),
                (true, false) => s.insert_pole_col_after(idx, &cp, w),
                (false, true) => s.insert_pole_row_before(idx, &cp, w),
                (false, false) => s.insert_pole_row_after(idx, &cp, w),
            }
        }),
        "bz_remove_pole" => bz_mod(i, |s, i| {
            let (col, idx) = (i.bool(), i.int());
            if col {
                s.remove_pole_col(idx)
            } else {
                s.remove_pole_row(idx)
            }
        }),
        "bz_set_weight" => bz_mod(i, |s, i| {
            let (a, b, w) = (i.int(), i.int(), i.f());
            s.set_weight(a, b, w)
        }),
        "bz_set_pole_w" => bz_mod(i, |s, i| {
            let (a, b, p, w) = (i.int(), i.int(), i.pnt(), i.f());
            s.set_pole_weight(a, b, p, w)
        }),
        "bz_set_pole" => bz_mod(i, |s, i| {
            let (a, b, p) = (i.int(), i.int(), i.pnt());
            s.set_pole(a, b, p)
        }),
        "bz_set_weight_row" => bz_mod(i, |s, i| {
            let (ui, len) = (i.int(), i.int() as usize);
            let w = i.fs(len);
            s.set_weight_row(ui, 1, &w)
        }),
        _ => Err(UNKNOWN),
    }
}

#[test]
fn geom_bsurf() {
    run("geom_bsurf", eval, |_| 0);
}
