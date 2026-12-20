//! Geom_OffsetSurface against OCCT 8.0.2 (goldens/geom_offset_surface.json from oracle/geom_offset_surface.cpp).

mod common;
mod swept_common;

use common::{run, In, R};
use occt_geom::*;
use swept_common::*;

fn v3(o: &mut Vec<f64>, v: occt_gp::Vec3) {
    o.extend([v.x(), v.y(), v.z()]);
}
fn p3(o: &mut Vec<f64>, p: occt_gp::Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}

fn put_offset_state(o: &mut Vec<f64>, s: &Surface) {
    if let Surface::Offset(os) = s {
        let has = if os.eval_representation().is_some() { 1.0 } else { 0.0 };
        o.extend([os.offset(), has, os.basis_surface_continuity().as_i32() as f64]);
    } else {
        o.push(-1.0);
    }
}

fn ops(op: &str, i: &mut In) -> R {
    let (u, v) = (i.f(), i.f());
    let t = i.trsf();
    let xf = i.bool();
    let mut s = build_surface(i)?;
    if xf {
        s = s.transformed(&t)?;
    }
    let kind = op.rsplit('_').next().unwrap();
    let mut o = Vec::new();
    match kind {
        "d0" => p3(&mut o, s.d0(u, v)?),
        "d1" => {
            let d = s.d1(u, v)?;
            put_d1(&mut o, &d);
        }
        "d2" => {
            let d = s.d2(u, v)?;
            p3(&mut o, d.p);
            for x in [d.d1u, d.d1v, d.d2u, d.d2v, d.d2uv] {
                v3(&mut o, x);
            }
        }
        "d3" => put_d3(&mut o, &s.d3(u, v)?),
        k if k.starts_with("dn") => {
            let b = k.as_bytes();
            v3(&mut o, s.dn(u, v, (b[2] - b'0') as i32, (b[3] - b'0') as i32)?);
        }
        "props" => {
            put_props(&mut o, &s)?;
            o.extend([s.u_reversed_parameter(u), s.v_reversed_parameter(v)]);
            put_offset_state(&mut o, &s);
        }
        "iso" => {
            let Surface::Offset(os) = &s else { panic!("not an offset surface") };
            let is_ext = match &**os.basis_surface() {
                Surface::LinearExtrusion(_) => true,
                Surface::RectangularTrimmed(t) => matches!(&**t.basis_surface(), Surface::LinearExtrusion(_)),
                _ => false,
            };
            let has = os.eval_representation().is_some();
            // The oracle's own GeomAdaptor_Surface(basis) raises on an inverted swept-curve range.
            let (u1, u2, v1, v2) = os.basis_surface().bounds();
            let base = match &**os.basis_surface() {
                Surface::RectangularTrimmed(t) => &**t.basis_surface(),
                b => b,
            };
            if (matches!(base, Surface::LinearExtrusion(_)) && u1 > u2) || (matches!(base, Surface::Revolution(_)) && v1 > v2) {
                return Err(Error::Construction("GeomAdaptor_Curve"));
            }
            if has || is_ext {
                put_curve(&mut o, &s.u_iso(u)?)?;
            } else {
                o.push(-2.0);
            }
            if has {
                put_curve(&mut o, &s.v_iso(v)?)?;
            } else {
                o.push(-2.0);
            }
        }
        "rev" => {
            for x in [s.u_reversed(), s.v_reversed()] {
                let (u1, u2, v1, v2) = x.bounds();
                o.extend([u1, u2, v1, v2]);
                put_d1(&mut o, &x.d1(u, v)?);
                put_offset_state(&mut o, &x);
            }
        }
        "trsf" => {
            let (mut tu, mut tv) = (u, v);
            s.transform_parameters(&mut tu, &mut tv, &t);
            let x = s.transformed(&t)?;
            let (u1, u2, v1, v2) = x.bounds();
            o.extend([u1, u2, v1, v2]);
            put_d1(&mut o, &x.d1(tu, tv)?);
            o.extend([tu, tv]);
            put_gtrsf2d(&mut o, &s.parametric_transformation(&t));
            put_offset_state(&mut o, &x);
        }
        _ => return Err(common::UNKNOWN),
    }
    Ok(o)
}

#[test]
fn offset_surface() {
    run("geom_offset_surface", ops, |_| 0);
}
