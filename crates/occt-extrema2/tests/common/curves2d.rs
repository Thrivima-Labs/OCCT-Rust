//! The 2D curve description of oracle/geom2d_common.hxx (as read by occt-geom's tests), rebuilt with the same
//! constructor calls OCCT used.
#![allow(dead_code)]

use std::sync::Arc;

use occt_geom::geom2d::*;
use occt_gp::*;

use super::curves::In;

fn pnt2d(i: &mut In) -> Pnt2d {
    Pnt2d::new(i.f(), i.f())
}
fn dir2d(i: &mut In) -> Dir2d {
    Dir2d::from_xy_unchecked(XY::new(i.f(), i.f()))
}
fn ax2d(i: &mut In) -> Ax2d {
    Ax2d::new(pnt2d(i), dir2d(i))
}
fn ax22d(i: &mut In) -> Ax22d {
    let (p, x, y) = (pnt2d(i), dir2d(i), dir2d(i));
    Ax22d::from_parts_unchecked(p, x, y)
}

pub fn build_curve2d(i: &mut In) -> occt_geom::Result<Curve2d> {
    let kind = i.int();
    Ok(match kind {
        0 => Curve2d::Line(Line2d::new(ax2d(i))),
        1 => {
            let a = ax22d(i);
            Curve2d::Circle(Circle2d::from_ax22d(a, i.f())?)
        }
        2 => {
            let a = ax22d(i);
            let (m, n) = (i.f(), i.f());
            Curve2d::Ellipse(Ellipse2d::from_ax22d(a, m, n)?)
        }
        3 => {
            let a = ax22d(i);
            let (m, n) = (i.f(), i.f());
            Curve2d::Hyperbola(Hyperbola2d::from_ax22d(a, m, n)?)
        }
        4 => {
            let a = ax22d(i);
            Curve2d::Parabola(Parabola2d::from_ax22d(a, i.f())?)
        }
        5 => {
            let n = i.int() as usize;
            let p: Vec<Pnt2d> = (0..n).map(|_| pnt2d(i)).collect();
            let w = if i.bool() { Some(i.fs(n)) } else { None };
            Curve2d::Bezier(match w {
                Some(w) => BezierCurve2d::new_rational(p, &w)?,
                None => BezierCurve2d::new(p)?,
            })
        }
        6 => {
            let n = i.int() as usize;
            let p: Vec<Pnt2d> = (0..n).map(|_| pnt2d(i)).collect();
            let w = if i.bool() { Some(i.fs(n)) } else { None };
            let nk = i.int() as usize;
            let k = i.fs(nk);
            let m = i.ints(nk);
            let (deg, per) = (i.int(), i.bool());
            Curve2d::BSpline(match w {
                Some(w) => BSplineCurve2d::new_rational(p, w, k, m, deg, per)?,
                None => BSplineCurve2d::new(p, k, m, deg, per)?,
            })
        }
        7 => {
            let (u1, u2, sense, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let b = build_curve2d(i)?;
            Curve2d::Trimmed(TrimmedCurve2d::new(Arc::new(b), u1, u2, sense, adj)?)
        }
        8 => {
            let off = i.f();
            let b = build_curve2d(i)?;
            Curve2d::Offset(OffsetCurve2d::new(Arc::new(b), off, false)?)
        }
        _ => panic!("curve kind {kind}"),
    })
}

pub fn curve2d(v: &serde_json::Value) -> HCurve2d {
    let a = occt_testkit::fs(v);
    let mut i = In { a: &a, i: 0 };
    Arc::new(build_curve2d(&mut i).expect("decodable 2D curve"))
}
