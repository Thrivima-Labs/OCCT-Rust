//! Shared parts of the Geom2d golden tests: 2D Put impls, readers for Ax2d/Ax22d/Trsf2d and the curve description
//! of oracle/geom2d_common.hxx.
#![allow(dead_code)]

use std::sync::Arc;

use occt_geom::geom2d::*;
use occt_gp::*;

use crate::common::{In, Out, Put, R, UNKNOWN};
use crate::out;
use occt_geom::Shape;

impl Put for Ax2d {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
    }
}
impl Put for Ax22d {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}

pub trait In2d {
    fn xy(&mut self) -> XY;
    fn ax2d(&mut self) -> Ax2d;
    fn ax22d(&mut self) -> Ax22d;
    fn mat2d(&mut self) -> Mat2d;
    fn trsf2d(&mut self) -> Trsf2d;
    fn curve2d(&mut self) -> occt_geom::Result<Curve2d>;
}

impl In2d for In<'_> {
    fn xy(&mut self) -> XY {
        XY::new(self.f(), self.f())
    }
    fn ax2d(&mut self) -> Ax2d {
        Ax2d::new(self.pnt2d(), self.dir2d())
    }
    fn ax22d(&mut self) -> Ax22d {
        let (p, x, y) = (self.pnt2d(), self.dir2d(), self.dir2d());
        Ax22d::from_parts_unchecked(p, x, y)
    }
    fn mat2d(&mut self) -> Mat2d {
        Mat2d::new(self.f(), self.f(), self.f(), self.f())
    }
    fn trsf2d(&mut self) -> Trsf2d {
        let s = self.f();
        let form = TrsfForm::from_i32(self.int()).expect("form");
        let m = self.mat2d();
        let l = self.xy();
        Trsf2d::from_parts_unchecked(s, form, m, l)
    }
    /// Reads a curve description and builds it with the same constructor OCCT used. The whole description is
    /// consumed even when construction fails.
    fn curve2d(&mut self) -> occt_geom::Result<Curve2d> {
        let kind = self.int();
        Ok(match kind {
            0 => Curve2d::Line(Line2d::new(self.ax2d())),
            1 => {
                let a = self.ax22d();
                Curve2d::Circle(Circle2d::from_ax22d(a, self.f())?)
            }
            2 => {
                let a = self.ax22d();
                let (m, n) = (self.f(), self.f());
                Curve2d::Ellipse(Ellipse2d::from_ax22d(a, m, n)?)
            }
            3 => {
                let a = self.ax22d();
                let (m, n) = (self.f(), self.f());
                Curve2d::Hyperbola(Hyperbola2d::from_ax22d(a, m, n)?)
            }
            4 => {
                let a = self.ax22d();
                Curve2d::Parabola(Parabola2d::from_ax22d(a, self.f())?)
            }
            5 => {
                let n = self.int() as usize;
                let p = self.pnts2d(n);
                let w = if self.bool() { Some(self.fs(n)) } else { None };
                Curve2d::Bezier(match w {
                    Some(w) => BezierCurve2d::new_rational(p, &w)?,
                    None => BezierCurve2d::new(p)?,
                })
            }
            6 => {
                let n = self.int() as usize;
                let p = self.pnts2d(n);
                let w = if self.bool() { Some(self.fs(n)) } else { None };
                let nk = self.int() as usize;
                let k = self.fs(nk);
                let m = self.ints(nk);
                let (deg, per) = (self.int(), self.bool());
                Curve2d::BSpline(match w {
                    Some(w) => BSplineCurve2d::new_rational(p, w, k, m, deg, per)?,
                    None => BSplineCurve2d::new(p, k, m, deg, per)?,
                })
            }
            7 => {
                let (u1, u2, sense, adj) = (self.f(), self.f(), self.bool(), self.bool());
                let b = self.curve2d()?;
                Curve2d::Trimmed(TrimmedCurve2d::new(Arc::new(b), u1, u2, sense, adj)?)
            }
            8 => {
                let off = self.f();
                let b = self.curve2d()?;
                Curve2d::Offset(OffsetCurve2d::new(Arc::new(b), off, false)?)
            }
            _ => panic!("curve kind {kind}"),
        })
    }
}

/// The ops shared by every curve golden (eval, dn, props, transform, reverse).
pub fn curve_op(op: &str, i: &mut In) -> Option<R> {
    let r = (|| -> R {
        match op {
            "eval" => {
                let c = i.curve2d();
                let u = i.f();
                let c = c?;
                eval(&c, u)
            }
            "dn" => {
                let c = i.curve2d();
                let (u, n) = (i.f(), i.int());
                out!(c?.dn(u, n)?)
            }
            "props" => {
                let c = i.curve2d();
                let u = i.f();
                let c = c?;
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
                let c = i.curve2d();
                let (t, u) = (i.trsf2d(), i.f());
                let c = c?;
                let (tp, pt) = (c.transformed_parameter(u, &t), c.parametric_transformation(&t));
                let d = c.transformed(&t)?;
                let mut o = ov(out!(tp, pt, d.first_parameter(), d.last_parameter()))?;
                o.extend(eval(&d, u)?);
                Ok(o)
            }
            "reverse" => {
                let c = i.curve2d();
                let u = i.f();
                let d = c?.reversed();
                let mut o = ov(out!(d.first_parameter(), d.last_parameter(), d.reversed_parameter(u)))?;
                o.extend(eval(&d, u)?);
                Ok(o)
            }
            _ => Err(UNKNOWN),
        }
    })();
    if r == Err(UNKNOWN) {
        None
    } else {
        Some(r)
    }
}

pub fn shape(s: Shape) -> f64 {
    s.as_i32() as f64
}

pub fn eval(c: &Curve2d, u: f64) -> R {
    let p = c.d0(u)?;
    let d1 = c.d1(u)?;
    let d2 = c.d2(u)?;
    let d3 = c.d3(u)?;
    out!(p, d1, d2, d3)
}


#[inline(always)]
pub fn ov(r: R) -> R {
    r
}
