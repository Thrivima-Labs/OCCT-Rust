//! Geom_OffsetCurve against OCCT 8.0.2 (goldens/geom_offset_curve.json from oracle/geom_offset_curve.cpp).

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

fn put_offset(o: &mut Vec<f64>, c: &Curve) {
    if let Curve::Offset(oc) = c {
        let d = oc.direction();
        o.extend([oc.offset(), d.x(), d.y(), d.z(), curve_code(oc.basis_curve()), oc.basis_curve_continuity().as_i32() as f64]);
    } else {
        o.push(-1.0);
    }
}

fn ops(op: &str, i: &mut In) -> R {
    let u = i.f();
    let t = i.trsf();
    let c = build_curve(i)?;
    let kind = op.rsplit('_').next().unwrap();
    let mut o = Vec::new();
    let b = |x: bool| if x { 1.0 } else { 0.0 };
    match kind {
        "d0" => p3(&mut o, c.d0(u)?),
        "d1" => {
            let d = c.d1(u)?;
            p3(&mut o, d.p);
            v3(&mut o, d.d1);
        }
        "d2" => {
            let d = c.d2(u)?;
            p3(&mut o, d.p);
            v3(&mut o, d.d1);
            v3(&mut o, d.d2);
        }
        "d3" => {
            let d = c.d3(u)?;
            p3(&mut o, d.p);
            v3(&mut o, d.d1);
            v3(&mut o, d.d2);
            v3(&mut o, d.d3);
        }
        k if k.starts_with("dn") => v3(&mut o, c.dn(u, k[2..].parse().unwrap())?),
        "props" => {
            if let Curve::Offset(oc) = &c {
                oc.try_is_closed()?;
            }
            o.extend([c.first_parameter(), c.last_parameter(), b(c.is_closed()), b(c.is_periodic())]);
            o.extend([if c.is_periodic() { c.period()? } else { 0.0 }, c.continuity().as_i32() as f64]);
            o.extend([b(c.is_cn(0)?), b(c.is_cn(2)?), c.reversed_parameter(u)]);
            put_offset(&mut o, &c);
        }
        "rev" => {
            let x = c.reversed();
            let d = x.d1(x.reversed_parameter(u))?;
            o.extend([x.first_parameter(), x.last_parameter()]);
            p3(&mut o, d.p);
            v3(&mut o, d.d1);
            put_offset(&mut o, &x);
        }
        "trsf" => {
            let x = c.transformed(&t)?;
            let tu = c.transformed_parameter(u, &t);
            let d = x.d1(tu)?;
            o.extend([x.first_parameter(), x.last_parameter()]);
            p3(&mut o, d.p);
            v3(&mut o, d.d1);
            o.extend([tu, c.parametric_transformation(&t)]);
            put_offset(&mut o, &x);
        }
        _ => return Err(common::UNKNOWN),
    }
    Ok(o)
}

#[test]
fn offset_curve() {
    run("geom_offset_curve", ops, |_| 0);
}
