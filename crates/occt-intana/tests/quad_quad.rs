//! IntAna_IntQuadQuad and IntAna_Curve against goldens/intana_qq.json (oracle/intana_qq.cpp).
mod common;
use common::*;
use occt_intana::{Curve, IntQuadQuad, Quadric};

fn put_curve(o: &mut Out, c: &Curve) {
    o.p(c.is_open());
    let dom = c.domain();
    match dom {
        Ok((a, b)) => {
            o.p(1.0).p(a).p(b);
        }
        Err(_) => {
            o.p(-1.0);
        }
    }
    o.p(c.is_first_open()).p(c.is_last_open());
    let Ok((f, l)) = dom else { return };
    let ts = [f, f + 0.25 * (l - f), f + 0.5 * (l - f), f + 0.75 * (l - f), l, l + 1e-3 * (1.0 + l.abs())];
    for t in ts {
        o.g(c.value(t));
    }
    const SC: [f64; 5] = [0.4680065146481551, 0.5242146683256115, 1.8234198388525265, 1.7902839659624927, 1.0868350907699966];
    for t in SC.iter().chain(SC.map(|x| 2.0 * x).iter()) {
        if *t >= f && *t <= l {
            o.g(c.value(*t));
        }
    }
    for t in [ts[0], ts[2], ts[4]] {
        match c.d1u(t) {
            Ok((p, v)) => {
                o.p(1.0).p(v.is_some()).p(p);
                if let Some(v) = v {
                    o.p(v);
                }
            }
            Err(_) => {
                o.p(-1.0);
            }
        }
    }
    for t in [ts[1], ts[3]] {
        let r = c.value(t).and_then(|p| c.find_parameter(&p));
        match r {
            Ok(l) => {
                o.p(1.0).p(l.len() as f64);
                for x in l {
                    o.p(x);
                }
            }
            Err(_) => {
                o.p(-1.0);
            }
        }
    }
}

fn eval(op: &str, i: &mut In) -> R {
    let first = i.int();
    let (cyl, cone) = if first == 0 { (Some(i.cyl()), None) } else { (None, Some(i.cone())) };
    let q = match i.int() {
        0 => Quadric::from_pln(&i.pln()),
        1 => Quadric::from_cylinder(&i.cyl()),
        2 => Quadric::from_cone(&i.cone()),
        _ => Quadric::from_sphere(&i.sph()),
    };
    let _ = op;
    let tol = occt_gp::precision::confusion();
    let qq = match (cyl, cone) {
        (Some(c), _) => IntQuadQuad::cylinder(&c, &q, tol),
        (_, Some(c)) => IntQuadQuad::cone(&c, &q, tol),
        _ => unreachable!(),
    };
    let mut o = Out::default();
    o.p(qq.is_done());
    o.g(qq.identical_elements());
    let nb = qq.nb_curve().unwrap_or(0);
    o.g(qq.nb_curve());
    o.g(qq.nb_pnt());
    for k in 1..=nb {
        put_curve(&mut o, qq.curve(k).unwrap());
    }
    for k in 1..=nb + 1 {
        o.g(qq.has_previous_curve(k));
        o.g(qq.has_next_curve(k));
        match qq.previous_curve(k) {
            Ok((c, op)) => {
                o.p(1.0).p(c).p(op);
            }
            Err(_) => {
                o.p(-1.0);
            }
        }
        match qq.next_curve(k) {
            Ok((c, op)) => {
                o.p(1.0).p(c).p(op);
            }
            Err(_) => {
                o.p(-1.0);
            }
        }
    }
    Some(o.0)
}

#[test]
fn quad_quad_matches_occt() {
    run("intana_qq", eval, |_| 0);
}
