//! Geom2d_OffsetCurve (Geom2d_OffsetCurve.cxx) with the evaluators of Geom2d_OffsetCurveUtils.pxx.
//!
//! The point is shifted along the basis normal (D1.Y, -D1.X) normalized, times the offset. Where the basis first
//! derivative vanishes, D2 and D3 use AdjustDerivative (the first non-null derivative, its direction checked against
//! a nearby chord). The optional evaluation representation (Geom2dEval_RepCurveDesc) is not ported.

use std::sync::Arc;

use occt_gp::{gp, precision, Pnt2d, Trsf2d, Vec2d, XY};

use crate::geom2d::{Curve2d, GeomCurve2d, TrimmedCurve2d};
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

/// Geom2d_OffsetCurve.
#[derive(Clone, Debug)]
pub struct OffsetCurve2d {
    basis: Arc<Curve2d>,
    offset: f64,
    basis_continuity: Shape,
}

impl PartialEq for OffsetCurve2d {
    fn eq(&self, o: &Self) -> bool {
        self.offset == o.offset && self.basis_continuity == o.basis_continuity && Arc::ptr_eq(&self.basis, &o.basis)
    }
}

impl OffsetCurve2d {
    /// Geom2d_OffsetCurve(C, Offset, isNotCheckC0): Standard_ConstructionError on a C0 basis (unless
    /// `is_not_check_c0`) that is not a G1 B-spline.
    pub fn new(c: Arc<Curve2d>, offset: f64, is_not_check_c0: bool) -> Result<OffsetCurve2d> {
        let mut o = OffsetCurve2d { basis: c.clone(), offset, basis_continuity: Shape::C0 };
        o.set_basis_curve(c, is_not_check_c0)?;
        Ok(o)
    }

    /// Geom2d_OffsetCurve::SetBasisCurve: nested trimmed and offset curves are unwrapped (offsets add up); a
    /// trimmed basis is re-trimmed to the original range on the innermost curve.
    pub fn set_basis_curve(&mut self, c: Arc<Curve2d>, is_not_check_c0: bool) -> Result<()> {
        let (uf, ul) = (c.first_parameter(), c.last_parameter());
        let mut checking = c;
        let mut is_trimmed = false;
        loop {
            match &*checking {
                Curve2d::Trimmed(t) => {
                    let b = t.basis_curve().clone();
                    checking = b;
                    is_trimmed = true;
                }
                Curve2d::Offset(_) => {}
                _ => break,
            }
            if let Curve2d::Offset(oc) = &*checking {
                let b = oc.basis.clone();
                self.offset += oc.offset;
                checking = b;
            }
        }
        self.basis_continuity = checking.continuity();
        let mut is_c0 = !is_not_check_c0 && self.basis_continuity == Shape::C0;
        if is_c0 {
            if let Curve2d::BSpline(bc) = &*checking {
                if bc.is_g1(uf, ul, precision::angular())? {
                    self.basis_continuity = Shape::G1;
                    is_c0 = false;
                }
                if is_c0 {
                    return Err(Error::Construction("Offset on C0 curve"));
                }
            }
        }
        self.basis = if is_trimmed { Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(checking, uf, ul, true, false)?)) } else { checking };
        Ok(())
    }

    pub fn set_offset_value(&mut self, d: f64) {
        self.offset = d;
    }
    pub fn offset(&self) -> f64 {
        self.offset
    }
    pub fn basis_curve(&self) -> &Arc<Curve2d> {
        &self.basis
    }
    pub fn basis_curve_continuity(&self) -> Shape {
        self.basis_continuity
    }
}

#[inline(always)]
fn mul(a: &XY, s: f64) -> XY {
    XY::new(a.x() * s, a.y() * s)
}
#[inline(always)]
fn add(a: &XY, b: &XY) -> XY {
    XY::new(a.x() + b.x(), a.y() + b.y())
}
#[inline(always)]
fn sub(a: &XY, b: &XY) -> XY {
    XY::new(a.x() - b.x(), a.y() - b.y())
}
#[inline(always)]
fn dot(a: &XY, b: &XY) -> f64 {
    a.x() * b.x() + a.y() * b.y()
}
#[inline(always)]
fn sqm(a: &XY) -> f64 {
    a.x() * a.x() + a.y() * a.y()
}
#[inline(always)]
fn pplus(p: &Pnt2d, a: &XY) -> Pnt2d {
    Pnt2d::new(p.x() + a.x(), p.y() + a.y())
}
#[inline(always)]
fn vplus(v: &Vec2d, a: &XY) -> Vec2d {
    Vec2d::new(v.x() + a.x(), v.y() + a.y())
}

/// CalculateD0.
pub(crate) fn calc_d0(p: &Pnt2d, d1: &Vec2d, off: f64) -> Option<Pnt2d> {
    if d1.square_magnitude() <= gp::resolution() {
        return None;
    }
    // gp_Dir2d(D1.Y, -D1.X): normalized by its modulus.
    let (x, y) = (d1.y(), -d1.x());
    let m = (x * x + y * y).sqrt();
    let n = XY::new(x / m, y / m);
    Some(pplus(p, &mul(&n, off)))
}

/// CalculateD1.
pub(crate) fn calc_d1(p: &Pnt2d, d1: &Vec2d, d2: &Vec2d, off: f64) -> Option<(Pnt2d, Vec2d)> {
    let mut ndir = XY::new(d1.y(), -d1.x());
    let mut dndir = XY::new(d2.y(), -d2.x());
    let r2 = sqm(&ndir);
    let r = r2.sqrt();
    let r3 = r * r2;
    let dr = dot(&ndir, &dndir);
    if r3 <= gp::resolution() {
        if r2 <= gp::resolution() {
            return None;
        }
        dndir = mul(&dndir, r);
        dndir = sub(&dndir, &mul(&ndir, dr / r));
        dndir = mul(&dndir, off / r2);
    } else {
        dndir = mul(&dndir, off / r);
        dndir = sub(&dndir, &mul(&ndir, off * dr / r3));
    }
    ndir = mul(&ndir, off / r);
    Some((pplus(p, &ndir), vplus(d1, &dndir)))
}

/// CalculateD2.
pub(crate) fn calc_d2(p: &Pnt2d, d1: &Vec2d, d2: &Vec2d, d3: &Vec2d, dir_change: bool, off: f64) -> Option<(Pnt2d, Vec2d, Vec2d)> {
    let mut ndir = XY::new(d1.y(), -d1.x());
    let mut dndir = XY::new(d2.y(), -d2.x());
    let mut d2ndir = XY::new(d3.y(), -d3.x());
    let r2 = sqm(&ndir);
    let r = r2.sqrt();
    let r3 = r2 * r;
    let r4 = r2 * r2;
    let r5 = r3 * r2;
    let dr = dot(&ndir, &dndir);
    let d2r = dot(&ndir, &d2ndir) + dot(&dndir, &dndir);
    if r5 <= gp::resolution() {
        if r4 <= gp::resolution() {
            return None;
        }
        d2ndir = sub(&d2ndir, &mul(&dndir, 2.0 * dr / r2));
        d2ndir = add(&d2ndir, &mul(&ndir, ((3.0 * dr * dr) / r4) - (d2r / r2)));
        d2ndir = mul(&d2ndir, off / r);
        dndir = mul(&dndir, r);
        dndir = sub(&dndir, &mul(&ndir, dr / r));
        dndir = mul(&dndir, off / r2);
    } else {
        d2ndir = mul(&d2ndir, off / r);
        d2ndir = sub(&d2ndir, &mul(&dndir, 2.0 * off * dr / r3));
        d2ndir = add(&d2ndir, &mul(&ndir, off * (((3.0 * dr * dr) / r5) - (d2r / r3))));
        dndir = mul(&dndir, off / r);
        dndir = sub(&dndir, &mul(&ndir, off * dr / r3));
    }
    ndir = mul(&ndir, off / r);
    let d2v = if dir_change { d2.reversed() } else { *d2 };
    Some((pplus(p, &ndir), vplus(d1, &dndir), vplus(&d2v, &d2ndir)))
}

/// `std::frexp`'s exponent of a finite non-zero `x`.
fn frexp_exp(x: f64) -> i32 {
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e == 0 {
        // Subnormal: scale into the normal range first.
        return frexp_exp(x * f64::from_bits(0x4350_0000_0000_0000)) - 54; // 2^54
    }
    e - 1022
}

/// `std::scalbn` (musl's algorithm: correctly rounded, like glibc's).
fn scalbn(x: f64, mut n: i32) -> f64 {
    let p1023 = f64::from_bits(0x7fe0_0000_0000_0000); // 2^1023
    let pm969 = f64::from_bits(0x0360_0000_0000_0000); // 2^-1022 * 2^53
    let mut y = x;
    if n > 1023 {
        y *= p1023;
        n -= 1023;
        if n > 1023 {
            y *= p1023;
            n -= 1023;
            n = n.min(1023);
        }
    } else if n < -1022 {
        y *= pm969;
        n += 1022 - 53;
        if n < -1022 {
            y *= pm969;
            n += 1022 - 53;
            n = n.max(-1022);
        }
    }
    y * f64::from_bits(((0x3ff + n) as u64) << 52)
}

/// CalculateD3: the normal and its derivatives are first scaled by a power of two so that the largest normal
/// component is in [0.5, 1).
pub(crate) fn calc_d3(
    p: &Pnt2d,
    d1: &Vec2d,
    d2: &Vec2d,
    d3: &Vec2d,
    d4: &Vec2d,
    dir_change: bool,
    off: f64,
) -> Option<(Pnt2d, Vec2d, Vec2d, Vec2d)> {
    let mut ndir = XY::new(d1.y(), -d1.x());
    let mut dndir = XY::new(d2.y(), -d2.x());
    let mut d2ndir = XY::new(d3.y(), -d3.x());
    let mut d3ndir = XY::new(d4.y(), -d4.x());
    if ndir.x().hypot(ndir.y()) <= gp::resolution() {
        return None;
    }
    let max_component = ndir.x().abs().max(ndir.y().abs());
    if !max_component.is_finite() {
        return None;
    }
    let e = frexp_exp(max_component);
    let sc = |a: &XY| XY::new(scalbn(a.x(), -e), scalbn(a.y(), -e));
    ndir = sc(&ndir);
    dndir = sc(&dndir);
    d2ndir = sc(&d2ndir);
    d3ndir = sc(&d3ndir);
    let r2 = sqm(&ndir);
    let r = r2.sqrt();
    let r3 = r2 * r;
    let r5 = r3 * r2;
    let r7 = r5 * r2;
    let dr = dot(&ndir, &dndir);
    let d2r = dot(&ndir, &d2ndir) + dot(&dndir, &dndir);
    let d3r = dot(&ndir, &d3ndir) + 3.0 * dot(&dndir, &d2ndir);
    d3ndir = mul(&d3ndir, off / r);
    d3ndir = sub(&d3ndir, &mul(&d2ndir, 3.0 * off * dr / r3));
    d3ndir = sub(&d3ndir, &mul(&dndir, off * (3.0 * d2r / r3 - 9.0 * dr * dr / r5)));
    d3ndir = add(&d3ndir, &mul(&ndir, off * (9.0 * dr * d2r / r5 - 15.0 * dr * dr * dr / r7 - d3r / r3)));
    d2ndir = mul(&d2ndir, off / r);
    d2ndir = sub(&d2ndir, &mul(&dndir, 2.0 * off * dr / r3));
    d2ndir = add(&d2ndir, &mul(&ndir, off * (((3.0 * dr * dr) / r5) - (d2r / r3))));
    dndir = mul(&dndir, off / r);
    dndir = sub(&dndir, &mul(&ndir, off * dr / r3));
    ndir = mul(&ndir, off / r);
    let d3v = if dir_change { d3.reversed() } else { *d3 };
    Some((pplus(p, &ndir), vplus(d1, &dndir), vplus(d2, &d2ndir), vplus(&d3v, &d3ndir)))
}

/// AdjustDerivative: at a point where the basis D1 vanishes, the first non-null derivative (up to the third)
/// replaces D1 and the next ones shift down; all are reversed when that derivative points against the chord to a
/// nearby point. Returns the direction-change flag.
fn adjust_derivative(c: &Curve2d, max_derivative: usize, u: f64, d: &mut [Vec2d; 4]) -> Result<bool> {
    let tol = gp::resolution();
    let min_step = 1e-7;
    let max_deriv_order = 3;
    let uinf = c.first_parameter();
    let usup = c.last_parameter();
    let division_factor = 1.0e-3;
    let du = if usup >= f64::MAX || uinf <= -f64::MAX { 0.0 } else { usup - uinf };
    let delta = (du * division_factor).max(min_step);
    let mut index = 1;
    let mut v;
    loop {
        index += 1;
        v = c.dn(u, index)?;
        if !(v.square_magnitude() <= tol && index < max_deriv_order) {
            break;
        }
    }
    let uu = if u - uinf < delta { u + delta } else { u - delta };
    let p1 = c.d0(u.min(uu))?;
    let p2 = c.d0(u.max(uu))?;
    let v1 = Vec2d::from_points(&p1, &p2);
    let dir_change = v.dot(&v1) < 0.0;
    let sign = if dir_change { -1.0 } else { 1.0 };
    d[0] = v.multiplied(sign);
    for (i, di) in d.iter_mut().enumerate().take(max_derivative).skip(1) {
        *di = c.dn(u, index + i as i32)?.multiplied(sign);
    }
    Ok(dir_change)
}

impl GeomCurve2d for OffsetCurve2d {
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        let b = self.basis.d1(u)?;
        calc_d0(&b.p, &b.d1, self.offset).ok_or(Error::UndefinedValue)
    }
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let b = self.basis.d2(u)?;
        let (p, d1) = calc_d1(&b.p, &b.d1, &b.d2, self.offset).ok_or(Error::UndefinedDerivative)?;
        Ok(Curve2dD1 { p, d1 })
    }
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let b = self.basis.d3(u)?;
        let mut d = [b.d1, b.d2, b.d3, Vec2d::new(0.0, 0.0)];
        let mut dir_change = false;
        if d[0].square_magnitude() <= gp::resolution() {
            dir_change = adjust_derivative(&self.basis, 3, u, &mut d)?;
        }
        let (p, d1, d2) = calc_d2(&b.p, &d[0], &d[1], &d[2], dir_change, self.offset).ok_or(Error::UndefinedDerivative)?;
        Ok(Curve2dD2 { p, d1, d2 })
    }
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let b = self.basis.d3(u)?;
        let d4 = self.basis.dn(u, 4)?;
        let mut d = [b.d1, b.d2, b.d3, d4];
        let mut dir_change = false;
        if d[0].square_magnitude() <= gp::resolution() {
            dir_change = adjust_derivative(&self.basis, 4, u, &mut d)?;
        }
        let (p, d1, d2, d3) =
            calc_d3(&b.p, &d[0], &d[1], &d[2], &d[3], dir_change, self.offset).ok_or(Error::UndefinedDerivative)?;
        Ok(Curve2dD3 { p, d1, d2, d3 })
    }
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        match n {
            ..=0 => Err(Error::UndefinedDerivative),
            1 => Ok(self.d1(u)?.d1),
            2 => Ok(self.d2(u)?.d2),
            3 => Ok(self.d3(u)?.d3),
            _ => self.basis.dn(u, n),
        }
    }
    fn first_parameter(&self) -> f64 {
        self.basis.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.basis.last_parameter()
    }
    /// The end points within Precision::Computational (squared). OCCT throws when an end point is undefined; this
    /// answers false there.
    fn is_closed(&self) -> bool {
        match (self.d0(self.first_parameter()), self.d0(self.last_parameter())) {
            (Ok(a), Ok(b)) => a.square_distance(&b) <= precision::computational(),
            _ => false,
        }
    }
    fn is_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
    fn period(&self) -> Result<f64> {
        self.basis.period()
    }
    fn continuity(&self) -> Shape {
        match self.basis_continuity {
            Shape::C0 | Shape::C1 => Shape::C0,
            Shape::C2 => Shape::C1,
            Shape::C3 => Shape::C2,
            Shape::CN => Shape::CN,
            Shape::G1 => Shape::G1,
            Shape::G2 => Shape::G2,
        }
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT, which then asks the basis for C(N+1)).
    fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom2d_OffsetCurve::IsCN"));
        }
        self.basis.is_cn(n + 1)
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf2d) -> f64 {
        self.basis.transformed_parameter(u, t)
    }
    fn parametric_transformation(&self, t: &Trsf2d) -> f64 {
        self.basis.parametric_transformation(t)
    }
    fn reverse(&mut self) {
        Arc::make_mut(&mut self.basis).reverse();
        self.offset = -self.offset;
    }
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        Arc::make_mut(&mut self.basis).transform(t)?;
        self.offset *= t.scale_factor().abs();
        Ok(())
    }
}
