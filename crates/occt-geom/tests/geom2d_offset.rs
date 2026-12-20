//! Geom2d offset curves against OCCT 8.0.2 goldens (oracle/geom2d_offset.cpp).

mod common;
mod geom2d_common;

use std::sync::Arc;

use common::{run, In, R, UNKNOWN};
use geom2d_common::{curve_op, eval, ov, shape, In2d};
use occt_geom::geom2d::*;

/// The offset curve of a case: `8, offset, basis..., isNotCheckC0`.
fn offset(i: &mut In) -> occt_geom::Result<OffsetCurve2d> {
    let k = i.int();
    assert_eq!(k, 8);
    let off = i.f();
    let b = i.curve2d();
    let nocheck = i.bool();
    OffsetCurve2d::new(Arc::new(b?), off, nocheck)
}

fn ops(op: &str, i: &mut In) -> R {
    match op {
        "new" => {
            let c = offset(i)?;
            out!(c.offset(), shape(c.basis_curve_continuity()), shape(c.continuity()), c.basis_curve().first_parameter(), c.basis_curve().last_parameter())
        }
        "eval" | "d0" | "d1" | "d2" | "dn" | "props" | "transform" | "reverse" => {
            let c = offset(i);
            // The transform op has the transformation before the parameter.
            let t = if op == "transform" { Some(i.trsf2d()) } else { None };
            let u = i.f();
            let c = Curve2d::Offset(c?);
            match op {
                "eval" => eval(&c, u),
                "d0" => out!(c.d0(u)?),
                "d1" => out!(c.d1(u)?),
                "d2" => out!(c.d2(u)?),
                "dn" => {
                    let n = i.int();
                    out!(c.dn(u, n)?)
                }
                "props" => {
                    let mut o = ov(out!(
                        c.first_parameter(),
                        c.last_parameter(),
                        c.is_closed(),
                        c.is_periodic(),
                        shape(c.continuity()),
                        c.reversed_parameter(u)
                    ))?;
                    for k in 0..=4 {
                        o.push(if c.is_cn(k)? { 1.0 } else { 0.0 });
                    }
                    if c.is_periodic() {
                        o.push(c.period()?);
                    }
                    Ok(o)
                }
                "transform" => {
                    let t = t.unwrap();
                    let (tp, pt) = (c.transformed_parameter(u, &t), c.parametric_transformation(&t));
                    let d = c.transformed(&t)?;
                    let Curve2d::Offset(od) = &d else { unreachable!() };
                    let mut o = ov(out!(tp, pt, od.offset(), d.first_parameter(), d.last_parameter()))?;
                    o.extend(eval(&d, u)?);
                    Ok(o)
                }
                _ => {
                    let d = c.reversed();
                    let Curve2d::Offset(od) = &d else { unreachable!() };
                    let mut o = ov(out!(od.offset(), d.first_parameter(), d.last_parameter(), d.reversed_parameter(u)))?;
                    o.extend(eval(&d, u)?);
                    Ok(o)
                }
            }
        }
        _ => curve_op(op, i).unwrap_or(Err(UNKNOWN)),
    }
}

#[test]
fn geom2d_offset_curves() {
    run("geom2d_offset", ops, |_| 0);
}
