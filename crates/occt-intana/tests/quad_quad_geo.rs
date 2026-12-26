//! IntAna_QuadQuadGeo against goldens/intana_qqg.json (oracle/intana_qqg.cpp): raw state and every accessor.
mod common;
use common::*;
use occt_intana::QuadQuadGeo;

fn eval(op: &str, i: &mut In) -> R {
    let g = match op {
        "pln_pln" => {
            let (p1, p2) = (i.pln(), i.pln());
            QuadQuadGeo::pln_pln(&p1, &p2, i.f(), i.f())
        }
        "pln_cyl" => {
            let (p, c) = (i.pln(), i.cyl());
            QuadQuadGeo::pln_cylinder(&p, &c, i.f(), i.f(), i.f())
        }
        "pln_sph" => {
            let (p, s) = (i.pln(), i.sph());
            QuadQuadGeo::pln_sphere(&p, &s)
        }
        "pln_cone" => {
            let (p, c) = (i.pln(), i.cone());
            QuadQuadGeo::pln_cone(&p, &c, i.f(), i.f())
        }
        "cyl_cyl" => {
            let (a, b) = (i.cyl(), i.cyl());
            QuadQuadGeo::cylinder_cylinder(&a, &b, i.f())
        }
        "cyl_cone" => {
            let (a, b) = (i.cyl(), i.cone());
            QuadQuadGeo::cylinder_cone(&a, &b, i.f())
        }
        "cyl_sph" => {
            let (a, b) = (i.cyl(), i.sph());
            let tol = i.f();
            // Inside the departure's domain (the centre within `tol` of the axis; docs/STATUS.md)
            // occt-rs takes the centre as on the axis and radii within `tol` as equal, where OCCT
            // compares exactly. Those cases are checked here with tolerance 0, which is OCCT's own
            // rule, and the domain itself in tests/cylinder_sphere_tolerant.rs.
            let departs = occt_gp::Lin::new(*a.axis()).distance(b.location()) <= tol;
            QuadQuadGeo::cylinder_sphere(&a, &b, if departs { 0.0 } else { tol })
        }
        "sph_sph" => {
            let (a, b) = (i.sph(), i.sph());
            QuadQuadGeo::sphere_sphere(&a, &b, i.f())
        }
        "sph_cone" => {
            let (a, b) = (i.sph(), i.cone());
            QuadQuadGeo::sphere_cone(&a, &b, i.f())
        }
        "cone_cone" => {
            let (a, b) = (i.cone(), i.cone());
            QuadQuadGeo::cone_cone(&a, &b, i.f())
        }
        "pln_tor" => {
            let (a, b) = (i.pln(), i.tor());
            QuadQuadGeo::pln_torus(&a, &b, i.f())
        }
        "cyl_tor" => {
            let (a, b) = (i.cyl(), i.tor());
            QuadQuadGeo::cylinder_torus(&a, &b, i.f())
        }
        "cone_tor" => {
            let (a, b) = (i.cone(), i.tor());
            QuadQuadGeo::cone_torus(&a, &b, i.f())
        }
        "sph_tor" => {
            let (a, b) = (i.sph(), i.tor());
            QuadQuadGeo::sphere_torus(&a, &b, i.f())
        }
        "tor_tor" => {
            let (a, b) = (i.tor(), i.tor());
            QuadQuadGeo::torus_torus(&a, &b, i.f())
        }
        _ => panic!("unknown op {op}"),
    };
    let mut o = Out::default();
    put_qqg(&mut o, &g);
    Some(o.0)
}

#[test]
fn quad_quad_geo_matches_occt() {
    run("intana_qqg", eval, |_| 0);
}
