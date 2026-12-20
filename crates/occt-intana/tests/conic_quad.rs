//! IntAna_IntConicQuad, IntAna_Int3Pln, IntAna_IntLinTorus and IntAna_Quadric against goldens/intana_icq.json
//! (oracle/intana_icq.cpp).
mod common;
use common::*;
use occt_intana::{Int3Pln, IntConicQuad, IntLinTorus, Quadric};

fn quad(i: &mut In) -> Quadric {
    match i.int() {
        0 => Quadric::from_pln(&i.pln()),
        1 => Quadric::from_cylinder(&i.cyl()),
        2 => Quadric::from_cone(&i.cone()),
        _ => Quadric::from_sphere(&i.sph()),
    }
}

fn put_icq(o: &mut Out, q: &IntConicQuad) {
    o.p(q.is_done());
    o.g(q.is_in_quadric());
    o.g(q.is_parallel());
    let nb = q.nb_points().unwrap_or(0);
    o.g(q.nb_points());
    for n in 1..=nb + 1 {
        o.g(q.point(n).copied());
        o.g(q.param_on_conic(n));
    }
}

fn eval(op: &str, i: &mut In) -> R {
    let mut o = Out::default();
    let icq = match op {
        "lin_quad" => {
            let l = i.lin();
            Some(IntConicQuad::lin_quadric(&l, &quad(i)))
        }
        "circ_quad" => {
            let c = i.circ();
            Some(IntConicQuad::circ_quadric(&c, &quad(i)))
        }
        "elips_quad" => {
            let c = i.elips();
            Some(IntConicQuad::elips_quadric(&c, &quad(i)))
        }
        "parab_quad" => {
            let c = i.parab();
            Some(IntConicQuad::parab_quadric(&c, &quad(i)))
        }
        "hypr_quad" => {
            let c = i.hypr();
            Some(IntConicQuad::hypr_quadric(&c, &quad(i)))
        }
        "lin_pln" => {
            let (l, p) = (i.lin(), i.pln());
            Some(IntConicQuad::lin_pln(&l, &p, i.f(), i.f(), i.f()))
        }
        "circ_pln" => {
            let (c, p) = (i.circ(), i.pln());
            Some(IntConicQuad::circ_pln(&c, &p, i.f(), i.f()))
        }
        "elips_pln" => {
            let (c, p) = (i.elips(), i.pln());
            Some(IntConicQuad::elips_pln(&c, &p, i.f(), i.f()))
        }
        "parab_pln" => {
            let (c, p) = (i.parab(), i.pln());
            Some(IntConicQuad::parab_pln(&c, &p, i.f()))
        }
        "hypr_pln" => {
            let (c, p) = (i.hypr(), i.pln());
            Some(IntConicQuad::hypr_pln(&c, &p, i.f()))
        }
        _ => None,
    };
    if let Some(q) = icq {
        put_icq(&mut o, &q);
        return Some(o.0);
    }
    match op {
        "int3pln" => {
            let (a, b, c) = (i.pln(), i.pln(), i.pln());
            let t = Int3Pln::new(&a, &b, &c);
            o.p(t.is_done());
            o.g(t.is_empty());
            o.g(t.value().copied());
        }
        "lin_tor" => {
            let (l, tor) = (i.lin(), i.tor());
            let t = IntLinTorus::new(&l, &tor);
            o.p(t.is_done());
            let nb = t.nb_points().unwrap_or(0);
            o.g(t.nb_points());
            for n in 1..=nb + 1 {
                o.g(t.value(n).copied());
                o.g(t.param_on_line(n));
                match t.param_on_torus(n) {
                    Ok((u, v)) => {
                        o.p(1.0).p(u).p(v);
                    }
                    Err(_) => {
                        o.p(-1.0);
                    }
                }
            }
        }
        "quadric" => {
            let q = quad(i);
            let ax = i.pln();
            for c in q.coefficients() {
                o.p(c);
            }
            o.p(q.special_points().len() as f64);
            for p in q.special_points() {
                o.p(*p);
            }
            for c in q.new_coefficients(ax.position()) {
                o.p(c);
            }
        }
        _ => panic!("unknown op {op}"),
    }
    Some(o.0)
}

#[test]
fn conic_quad_matches_occt() {
    run("intana_icq", eval, |_| 0);
}
