//! The flattened curve encoding of oracle/extrema_common.hxx (copied from occt-extrema's tests).
#![allow(dead_code)]

use std::sync::Arc;

use occt_geom::*;
use occt_gp::*;

pub struct In<'a> {
    pub a: &'a [f64],
    pub i: usize,
}

impl In<'_> {
    pub fn f(&mut self) -> f64 {
        let v = self.a[self.i];
        self.i += 1;
        v
    }
    pub fn int(&mut self) -> i32 {
        self.f() as i32
    }
    pub fn bool(&mut self) -> bool {
        self.f() != 0.0
    }
    pub fn fs(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.f()).collect()
    }
    pub fn ints(&mut self, n: usize) -> Vec<i32> {
        (0..n).map(|_| self.int()).collect()
    }
    pub fn xyz(&mut self) -> XYZ {
        XYZ::new(self.f(), self.f(), self.f())
    }
    pub fn pnt(&mut self) -> Pnt {
        Pnt(self.xyz())
    }
    pub fn pnts(&mut self, n: usize) -> Vec<Pnt> {
        (0..n).map(|_| self.pnt()).collect()
    }
    pub fn dir(&mut self) -> Dir {
        Dir::from_xyz_unchecked(self.xyz())
    }
    pub fn pnt2d(&mut self) -> Pnt2d {
        Pnt2d::new(self.f(), self.f())
    }
    pub fn ax1(&mut self) -> Ax1 {
        Ax1::new(self.pnt(), self.dir())
    }
    pub fn ax2(&mut self) -> Ax2 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax2::from_parts_unchecked(p, n, x, y)
    }
    pub fn ax3(&mut self) -> Ax3 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax3::from_parts_unchecked(p, n, x, y)
    }
    pub fn rest(&self) -> usize {
        self.a.len() - self.i
    }
}

/// The curve encoding of oracle/extrema_common.hxx (= oracle/geom_adaptor.cpp).
pub fn build_curve(i: &mut In) -> occt_geom::Result<Curve> {
    Ok(match i.int() {
        0 => Line::new(i.ax1()).into(),
        1 => {
            let a = i.ax2();
            Circle::new(a, i.f())?.into()
        }
        2 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Ellipse::new(a, r1, r2)?.into()
        }
        3 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Hyperbola::new(a, r1, r2)?.into()
        }
        4 => {
            let a = i.ax2();
            Parabola::new(a, i.f())?.into()
        }
        5 => {
            let (u1, u2, s, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let b = build_curve(i)?;
            TrimmedCurve::new(Arc::new(b), u1, u2, s, adj)?.into()
        }
        6 => {
            let (off, d, nc) = (i.f(), i.dir(), i.bool());
            let b = build_curve(i)?;
            OffsetCurve::new(Arc::new(b), off, d, nc)?.into()
        }
        7 => {
            let (deg, per, rat, nk) = (i.int(), i.bool(), i.bool(), i.int() as usize);
            let knots = i.fs(nk);
            let mults = i.ints(nk);
            let np = i.int() as usize;
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BSplineCurve::new_rational(poles, w, knots, mults, deg, per, true)?.into()
            } else {
                BSplineCurve::new(poles, knots, mults, deg, per)?.into()
            }
        }
        8 => {
            let (np, rat) = (i.int() as usize, i.bool());
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BezierCurve::new_rational(poles, w)?.into()
            } else {
                BezierCurve::new(poles)?.into()
            }
        }
        k => panic!("curve code {k}"),
    })
}

