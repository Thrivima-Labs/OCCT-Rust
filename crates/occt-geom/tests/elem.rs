//! Elementary surfaces (Plane, Cylindrical, Conical, Spherical, Toroidal) against OCCT 8.0.2
//! (goldens/geom_elem.json from oracle/geom_elem.cpp). The surface encoding is shared with the swept-surface tests.

mod common;
mod swept_common;

use common::{run, In, R};
use occt_geom::*;
use swept_common::*;

const DN: [(i32, i32); 12] = [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (3, 0), (0, 3), (4, 0), (0, 4), (5, 2)];

fn p3(o: &mut Vec<f64>, p: occt_gp::Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}

fn ops(op: &str, i: &mut In) -> R {
    let mut o = Vec::new();
    if op == "new" {
        let k = i.int();
        let x = i.ax3();
        let (r1, r2, ang) = (i.f(), i.f(), i.f());
        let s: Surface = match k {
            0 => CylindricalSurface::new(x, r1)?.into(),
            1 => ConicalSurface::new(x, ang, r1)?.into(),
            2 => SphericalSurface::new(x, r1)?.into(),
            _ => ToroidalSurface::new(x, r1, r2)?.into(),
        };
        p3(&mut o, s.d0(0.5, 0.25)?);
        return Ok(o);
    }
    let (u, v) = (i.f(), i.f());
    let t = i.trsf();
    let s = build_surface(i)?;
    match op {
        "eval" => {
            p3(&mut o, s.d0(u, v)?);
            put_d1(&mut o, &s.d1(u, v)?);
            let d = s.d2(u, v)?;
            p3(&mut o, d.p);
            for w in [d.d1u, d.d1v, d.d2u, d.d2v, d.d2uv] {
                put_vec(&mut o, w);
            }
            put_d3(&mut o, &s.d3(u, v)?);
            for (nu, nv) in DN {
                put_vec(&mut o, s.dn(u, v, nu, nv)?);
            }
        }
        "props" => {
            put_props(&mut o, &s)?;
            o.extend([s.u_reversed_parameter(u), s.v_reversed_parameter(v)]);
            let b = |x: bool| if x { 1.0 } else { 0.0 };
            for n in 0..4 {
                o.extend([b(s.is_cnu(n)?), b(s.is_cnv(n)?)]);
            }
        }
        "iso" => {
            put_curve(&mut o, &s.u_iso(u)?)?;
            put_curve(&mut o, &s.v_iso(v)?)?;
        }
        "rev" => {
            let (ru, rv) = (s.u_reversed_parameter(u), s.v_reversed_parameter(v));
            for x in [s.u_reversed(), s.v_reversed()] {
                let (u1, u2, v1, v2) = x.bounds();
                o.extend([u1, u2, v1, v2]);
                put_d3(&mut o, &x.d3(ru, v)?);
                put_d3(&mut o, &x.d3(u, rv)?);
            }
        }
        "trsf" => {
            let x = s.transformed(&t)?;
            let (u1, u2, v1, v2) = x.bounds();
            let (mut tu, mut tv) = (u, v);
            s.transform_parameters(&mut tu, &mut tv, &t);
            o.extend([u1, u2, v1, v2, tu, tv]);
            put_d3(&mut o, &x.d3(tu, tv)?);
            put_gtrsf2d(&mut o, &s.parametric_transformation(&t));
        }
        "dnbad" => {
            let nu = if ((u.abs() * 10.0) as i64) % 3 == 0 { 0 } else { -1 };
            put_vec(&mut o, s.dn(u, v, nu, 0)?);
        }
        _ => return Err(common::UNKNOWN),
    }
    Ok(o)
}

#[test]
fn elementary_surfaces() {
    run("geom_elem", ops, |_| 0);
}
