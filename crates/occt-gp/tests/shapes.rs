//! goldens/gp_shapes.json (oracle/gp_shapes.cpp): gp_Lin, gp_Pln, gp_Circ, gp_Elips, gp_Hypr, gp_Parab,
//! gp_Cylinder, gp_Cone, gp_Sphere, gp_Torus.
mod common;
use common::{run, In, R, UNKNOWN};
use occt_gp::*;

/// The `<class>_moves` op: Mirrored(P/A1/A2), Rotated, Scaled, Transformed, Translated(V), Translated(P, Q),
/// Translate(P, Q).
macro_rules! moves {
    ($i:expr, $get:ident) => {{
        let c = $i.$get();
        let (p, a1, a2, t, v, q, ang, s) = ($i.pnt(), $i.ax1(), $i.ax2(), $i.trsf(), $i.vec(), $i.pnt(), $i.f(), $i.f());
        let mut x = c;
        x.translate_2p(&p, &q);
        out!(
            c.mirrored(&p),
            c.mirrored_ax1(&a1),
            c.mirrored_ax2(&a2),
            c.rotated(&a1, ang),
            c.scaled(&p, s),
            c.transformed(&t),
            c.translated(&v),
            c.translated_2p(&p, &q),
            x
        )
    }};
}

fn eval(op: &str, i: &mut In) -> R {
    match op {
        "lin_moves" => moves!(i, lin),
        "pln_moves" => moves!(i, pln),
        "circ_moves" => moves!(i, circ),
        "elips_moves" => moves!(i, elips),
        "hypr_moves" => moves!(i, hypr),
        "parab_moves" => moves!(i, parab),
        "cylinder_moves" => moves!(i, cylinder),
        "cone_moves" => moves!(i, cone),
        "sphere_moves" => moves!(i, sphere),
        "torus_moves" => moves!(i, torus),
        "lin_distance" => {
            let (l, m, p) = (i.lin(), i.lin(), i.pnt());
            out!(l.distance(&p), l.square_distance(&p), l.distance_lin(&m), l.square_distance_lin(&m), l.angle(&m), l.contains(&p, 1e-6))
        }
        "lin_normal" => {
            let (l, p) = (i.lin(), i.pnt());
            out!(l.normal(&p)?)
        }
        "pln_new_pv" => {
            let (p, n) = (i.pnt(), i.dir());
            out!(Pln::from_pnt_dir(p, n))
        }
        "pln_new_abcd" => {
            let (a, b, c, d) = (i.f(), i.f(), i.f(), i.f());
            out!(Pln::from_coefficients(a, b, c, d)?)
        }
        "pln_distance" => {
            let (pl, q, l, o) = (i.pln(), i.pnt(), i.lin(), i.pln());
            let (a, b, c, d) = pl.coefficients();
            out!(
                a,
                b,
                c,
                d,
                pl.signed_distance(&q),
                pl.distance(&q),
                pl.square_distance(&q),
                pl.distance_lin(&l),
                pl.square_distance_lin(&l),
                pl.distance_pln(&o),
                pl.square_distance_pln(&o),
                pl.contains(&q, 1e-6),
                pl.contains_lin(&l, 1e-6, 1e-6),
                pl.x_axis(),
                pl.y_axis()
            )
        }
        "circ_new" => {
            let (a, r) = (i.ax2(), i.f());
            out!(Circ::new(a, r)?)
        }
        "circ_props" => {
            let (c, p) = (i.circ(), i.pnt());
            out!(c.area(), c.length(), c.distance(&p), c.square_distance(&p), c.contains(&p, 1e-6), c.x_axis(), c.y_axis())
        }
        "elips_new" => {
            let (a, ma, mi) = (i.ax2(), i.f(), i.f());
            out!(Elips::new(a, ma, mi)?)
        }
        "elips_props" => {
            let e = i.elips();
            out!(e.area(), e.eccentricity(), e.focal(), e.focus1(), e.focus2(), e.parameter(), e.x_axis(), e.y_axis())
        }
        "elips_directrix" => {
            let e = i.elips();
            out!(e.directrix1()?, e.directrix2()?)
        }
        "hypr_new" => {
            let (a, ma, mi) = (i.ax2(), i.f(), i.f());
            out!(Hypr::new(a, ma, mi)?)
        }
        "hypr_props" => {
            let h = i.hypr();
            out!(h.focal(), h.focus1(), h.focus2(), h.x_axis(), h.y_axis())
        }
        "hypr_eccentricity" => {
            let h = i.hypr();
            out!(h.eccentricity()?, h.parameter()?, h.directrix1()?, h.directrix2()?)
        }
        "hypr_asymptotes" => {
            let h = i.hypr();
            out!(h.asymptote1()?, h.asymptote2()?)
        }
        "hypr_branches" => {
            let h = i.hypr();
            out!(h.conjugate_branch1()?, h.conjugate_branch2()?, h.other_branch()?)
        }
        "hypr_set_location" => {
            let (mut h, p) = (i.hypr(), i.pnt());
            h.set_location(p)?;
            out!(h)
        }
        "parab_new" => {
            let (a, f) = (i.ax2(), i.f());
            out!(Parab::new(a, f)?)
        }
        "parab_new_df" => {
            let (d, f) = (i.ax1(), i.pnt());
            out!(Parab::from_directrix_focus(&d, &f)?)
        }
        "parab_props" => {
            let p = i.parab();
            out!(p.directrix(), p.focus(), p.parameter(), p.x_axis(), p.y_axis())
        }
        "cylinder_new" => {
            let (a, r) = (i.ax3(), i.f());
            out!(Cylinder::new(a, r)?)
        }
        "cylinder_coefficients" => out!(i.cylinder().coefficients()),
        "cone_new" => {
            let (a, ang, r) = (i.ax3(), i.f(), i.f());
            out!(Cone::new(a, ang, r)?)
        }
        "cone_props" => {
            let c = i.cone();
            out!(c.coefficients(), c.apex())
        }
        "cone_reverse" => {
            let c = i.cone();
            let (mut x, mut y) = (c, c);
            x.u_reverse();
            y.v_reverse();
            out!(x, y)
        }
        "sphere_new" => {
            let (a, r) = (i.ax3(), i.f());
            out!(Sphere::new(a, r)?)
        }
        "sphere_coefficients" => {
            let s = i.sphere();
            out!(s.coefficients(), s.area(), s.volume())
        }
        "torus_new" => {
            let (a, ma, mi) = (i.ax3(), i.f(), i.f());
            out!(Torus::new(a, ma, mi)?)
        }
        "torus_coefficients" => {
            let t = i.torus();
            out!(t.coefficients(), t.area(), t.volume())
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn shapes_match_occt() {
    run("gp_shapes", eval, |_| 0);
}
