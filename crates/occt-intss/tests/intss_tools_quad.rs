//! IntSurf_Quadric (every query), IntSurf_QuadricTool and IntSurf::MakeTransition against
//! goldens/intss_tools_quad.json (oracle/intss_tools_quad.cpp).
mod intss_tools_common;
use intss_tools_common::*;
use occt_gp::{Cone, Cylinder, Dir, Pln, Pnt, Sphere, Torus, Vec3};
use occt_intss::intsurf::quadric::Quadric;
use occt_intss::intsurf::{quadric_tool, util, Transition, TypeTrans};

#[test]
fn quadric() {
    let mut agr = Agreement::default();
    let mut fails = 0;
    let mut n = 0;
    for c in golden("intss_tools_quad") {
        if c["op"] != "quad" {
            continue;
        }
        n += 1;
        let k = c["k"].as_i64().unwrap();
        let a = frame(&fs(&c["a"]));
        let r = fs(&c["r"]);
        let (p1, p2) = (r[0], r[1]);
        let q = match k {
            0 => Quadric::from_plane(&Pln::new(a)),
            1 => Quadric::from_cylinder(&Cylinder::new(a, p1).unwrap()),
            2 => Quadric::from_cone(&Cone::new(a, p2, p1).unwrap()),
            3 => Quadric::from_sphere(&Sphere::new(a, p1).unwrap()),
            _ => Quadric::from_torus(&Torus::new(a, p1, p2).unwrap()),
        };
        let pv = fs(&c["p"]);
        let uvs = fs(&c["uv"]);
        let mut rec = Rec::default();
        for p in pv.chunks(3) {
            let p = Pnt::new(p[0], p[1], p[2]);
            rec.q(|t| {
                put!(t, q.distance(&p));
                Ok(())
            });
            rec.q(|t| {
                put!(t, q.gradient(&p));
                Ok(())
            });
            rec.q(|t| {
                let (d, g) = q.val_and_grad(&p);
                put!(t, d, g);
                Ok(())
            });
            rec.q(|t| {
                put!(t, q.normale(&p)?);
                Ok(())
            });
            rec.q(|t| {
                let (u, v) = q.parameters(&p);
                put!(t, u, v);
                Ok(())
            });
            rec.q(|t| {
                put!(t, quadric_tool::value(&q, p.x(), p.y(), p.z()));
                Ok(())
            });
        }
        for uv in uvs.chunks(2) {
            let (u, v) = (uv[0], uv[1]);
            rec.q(|t| {
                put!(t, q.value(u, v));
                Ok(())
            });
            rec.q(|t| {
                let (p, d1, d2) = q.d1(u, v);
                put!(t, p, d1, d2);
                Ok(())
            });
            rec.q(|t| {
                put!(t, q.dn(u, v, 1, 0), q.dn(u, v, 0, 1), q.dn(u, v, 1, 1), q.dn(u, v, 2, 1));
                Ok(())
            });
            rec.q(|t| {
                put!(t, q.normale_uv(u, v)?);
                Ok(())
            });
        }
        rec.q(|t| {
            put!(t, quadric_tool::tolerance(&q)?);
            Ok(())
        });
        fails += rec.check(&c, &mut agr, &format!("quad k={k}"));
    }
    eprintln!("quadric: {n} quadrics, {fails} failing queries agreed (NaN in release OCCT)");
    agr.assert_within("quadric", 0);
}

fn trans_v(t: &Transition, o: &mut Vec<i64>) {
    o.push(t.transition_type() as i64);
    if t.transition_type() != TypeTrans::Undecided {
        o.push(t.is_tangent().unwrap() as i64);
    }
    if t.transition_type() == TypeTrans::Touch {
        o.push(t.situation().unwrap() as i64);
        o.push(t.is_opposite().unwrap() as i64);
    }
}

#[test]
fn make_transition() {
    let mut n = 0;
    let mut kinds = std::collections::BTreeMap::<Vec<i64>, u32>::new();
    for c in golden("intss_tools_quad") {
        if c["op"] != "trans" {
            continue;
        }
        let i = fs(&c["in"]);
        let t1 = Vec3::new(i[0], i[1], i[2]);
        let t2 = Vec3::new(i[3], i[4], i[5]);
        let nn = Dir::new(i[6], i[7], i[8]).unwrap();
        let (mut a, mut b) = (Transition::default(), Transition::default());
        util::make_transition(&t1, &t2, &nn, &mut a, &mut b);
        let mut o = Vec::new();
        trans_v(&a, &mut o);
        trans_v(&b, &mut o);
        assert_eq!(o, ints(&c["t"]), "{c}");
        *kinds.entry(o).or_default() += 1;
        n += 1;
    }
    eprintln!("make_transition: {n} cases agreed; outcomes {kinds:?}");
    assert!(n > 0);
}
