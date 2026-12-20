//! IntAna2d (AnaIntersection, Conic, IntPoint, Outils) against goldens/intana2d.json (oracle/intana2d.cpp).
mod common;
use common::*;
use occt_gp::*;
use occt_intana::ana2d::{AnaIntersection, Conic};

fn ax22d(i: &mut In) -> Ax22d {
    let p = i.pnt2d();
    let (x, y) = (i.dir2d(), i.dir2d());
    Ax22d::from_parts_unchecked(p, x, y)
}

enum C2 {
    Lin(Lin2d),
    Circ(Circ2d),
    Elips(Elips2d),
    Parab(Parab2d),
    Hypr(Hypr2d),
}

fn curve(i: &mut In) -> C2 {
    match i.int() {
        0 => {
            let p = i.pnt2d();
            C2::Lin(Lin2d::new(p, i.dir2d()))
        }
        1 => {
            let a = ax22d(i);
            C2::Circ(Circ2d::from_parts_unchecked(a, i.f()))
        }
        2 => {
            let a = ax22d(i);
            let rr = i.f();
            C2::Elips(Elips2d::from_ax22d(&a, rr, i.f()).expect("elips2d"))
        }
        3 => {
            let a = ax22d(i);
            C2::Parab(Parab2d::from_parts_unchecked(a, i.f()))
        }
        _ => {
            let a = ax22d(i);
            let rr = i.f();
            C2::Hypr(Hypr2d::from_parts_unchecked(a, rr, i.f()))
        }
    }
}

fn conic(c: &C2) -> Conic {
    match c {
        C2::Lin(l) => Conic::from_lin(l),
        C2::Circ(l) => Conic::from_circ(l),
        C2::Elips(l) => Conic::from_elips(l),
        C2::Parab(l) => Conic::from_parab(l),
        C2::Hypr(l) => Conic::from_hypr(l),
    }
}

fn put_ana(o: &mut Out, x: &AnaIntersection) {
    o.p(x.is_done());
    o.g(x.is_empty());
    o.g(x.identical_elements());
    o.g(x.parallel_elements());
    let nb = x.nb_points().unwrap_or(0);
    o.g(x.nb_points());
    for n in 1..=nb + 1 {
        match x.point(n) {
            Ok(p) => {
                o.p(1.0).p(*p.value()).p(p.param_on_first()).p(p.second_is_implicit());
                o.g(p.param_on_second());
            }
            Err(_) => {
                o.p(-1.0);
            }
        }
    }
}

fn eval(op: &str, i: &mut In) -> R {
    let mut o = Out::default();
    match op {
        "lin_lin" => {
            let (p1, d1) = (i.pnt2d(), i.dir2d());
            let (p2, d2) = (i.pnt2d(), i.dir2d());
            put_ana(&mut o, &AnaIntersection::lin_lin(&Lin2d::new(p1, d1), &Lin2d::new(p2, d2)));
        }
        "circ_circ" => {
            let a1 = ax22d(i);
            let c1 = Circ2d::from_parts_unchecked(a1, i.f());
            let a2 = ax22d(i);
            let c2 = Circ2d::from_parts_unchecked(a2, i.f());
            put_ana(&mut o, &AnaIntersection::circ_circ(&c1, &c2));
        }
        "lin_circ" => {
            let (p, d) = (i.pnt2d(), i.dir2d());
            let a = ax22d(i);
            let c = Circ2d::from_parts_unchecked(a, i.f());
            put_ana(&mut o, &AnaIntersection::lin_circ(&Lin2d::new(p, d), &c));
        }
        "lin_conic" | "circ_conic" | "elips_conic" | "parab_conic" | "hypr_conic" => {
            let c1 = curve(i);
            let c2 = conic(&curve(i));
            let x = match c1 {
                C2::Lin(l) => AnaIntersection::lin_conic(&l, &c2),
                C2::Circ(l) => AnaIntersection::circ_conic(&l, &c2),
                C2::Elips(l) => AnaIntersection::elips_conic(&l, &c2),
                C2::Parab(l) => AnaIntersection::parab_conic(&l, &c2),
                C2::Hypr(l) => AnaIntersection::hypr_conic(&l, &c2),
            };
            put_ana(&mut o, &x);
        }
        "conic" => {
            let c = conic(&curve(i));
            let (x, y) = (i.f(), i.f());
            let (p, d) = (i.pnt2d(), i.dir2d());
            let a2 = Ax2d::new(p, d);
            let (a, b, cc, dd, e, f) = c.coefficients();
            o.p(a).p(b).p(cc).p(dd).p(e).p(f);
            o.p(c.value(x, y)).p(c.grad(x, y));
            let (v, g) = c.val_and_grad(x, y);
            o.p(v).p(g);
            let (a, b, cc, dd, e, f) = c.new_coefficients(&a2);
            o.p(a).p(b).p(cc).p(dd).p(e).p(f);
        }
        _ => panic!("unknown op {op}"),
    }
    Some(o.0)
}

#[test]
fn ana2d_matches_occt() {
    run("intana2d", eval, |_| 0);
}
