//! Geom_SurfaceOfLinearExtrusion, Geom_SurfaceOfRevolution, Geom_RectangularTrimmedSurface against OCCT 8.0.2
//! (goldens/geom_swept.json from oracle/geom_swept.cpp).

mod common;
mod swept_common;

use common::{run, In, R};
use occt_geom::*;
use swept_common::*;

const DN: [(i32, i32); 12] = [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (3, 0), (0, 3), (4, 0), (0, 4), (5, 2)];

pub fn surface_ops(op: &str, i: &mut In) -> R {
    let (u, v) = (i.f(), i.f());
    let t = i.trsf();
    let s = build_surface(i)?;
    let kind = op.rsplit('_').next().unwrap();
    let mut o = Vec::new();
    match kind {
        "eval" => {
            put_d3(&mut o, &s.d3(u, v)?);
            for (nu, nv) in DN {
                put_vec(&mut o, s.dn(u, v, nu, nv)?);
            }
        }
        "props" => {
            put_props(&mut o, &s)?;
            o.extend([s.u_reversed_parameter(u), s.v_reversed_parameter(v)]);
        }
        "iso" => {
            put_curve(&mut o, &s.u_iso(u)?)?;
            put_curve(&mut o, &s.v_iso(v)?)?;
        }
        "rev" => {
            for x in [s.u_reversed(), s.v_reversed()] {
                let (u1, u2, v1, v2) = x.bounds();
                o.extend([u1, u2, v1, v2]);
                put_d1(&mut o, &x.d1(u, v)?);
            }
        }
        "trsf" => {
            let x = s.transformed(&t)?;
            let (u1, u2, v1, v2) = x.bounds();
            o.extend([u1, u2, v1, v2]);
            put_d1(&mut o, &x.d1(u, v)?);
            let (mut tu, mut tv) = (u, v);
            s.transform_parameters(&mut tu, &mut tv, &t);
            o.extend([tu, tv]);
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
fn swept_and_trimmed_surfaces() {
    run("geom_swept", surface_ops, |_| 0);
}
