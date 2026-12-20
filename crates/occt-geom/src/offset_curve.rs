//! Geom_OffsetCurve (Geom_OffsetCurve.cxx, Geom_OffsetCurveUtils.pxx).
//!
//! P(U) = C(U) + Offset * (C'(U) ^ Direction) / |C'(U) ^ Direction|. The optional EvalRepresentation of OCCT 8 is
//! not ported (null unless set explicitly).

use std::sync::Arc;

use occt_gp::{gp, precision, Dir, Pnt, Trsf, Vec3, XYZ};

use crate::{Curve, CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape, TrimmedCurve};

/// Geom_OffsetCurve.
#[derive(Clone, Debug)]
pub struct OffsetCurve {
    basis: Arc<Curve>,
    direction: Dir,
    offset_value: f64,
    basis_continuity: Shape,
}

impl OffsetCurve {
    /// Geom_OffsetCurve(C, Offset, V, isNotCheckC0 = false). Nested trimmed/offset bases are unwrapped (offsets
    /// combine into one vector); a C0 basis raises Standard_ConstructionError unless it is a G1 B-spline or
    /// `is_not_check_c0` is set.
    pub fn new(c: Arc<Curve>, offset: f64, v: Dir, is_not_check_c0: bool) -> Result<OffsetCurve> {
        let mut o = OffsetCurve { basis: c.clone(), direction: v, offset_value: offset, basis_continuity: Shape::C0 };
        o.set_basis_curve(c, is_not_check_c0)?;
        Ok(o)
    }

    /// Geom_OffsetCurve::SetBasisCurve.
    pub fn set_basis_curve(&mut self, c: Arc<Curve>, is_not_check_c0: bool) -> Result<()> {
        let uf = c.first_parameter();
        let ul = c.last_parameter();
        let mut checking = c;
        let mut is_trimmed = false;
        loop {
            match &*checking {
                Curve::Trimmed(t) => {
                    checking = t.basis_curve().clone();
                    is_trimmed = true;
                }
                Curve::Offset(oc) => {
                    let prev_off = oc.offset_value;
                    let v1 = Vec3::from_dir(&oc.direction);
                    let v2 = Vec3::from_dir(&self.direction);
                    let vdir = prev_off * v1 + self.offset_value * v2;
                    checking = oc.basis.clone();
                    if self.offset_value >= 0. {
                        self.offset_value = vdir.magnitude();
                        self.direction = dir_set_xyz_release(vdir.xyz());
                    } else {
                        self.offset_value = -vdir.magnitude();
                        self.direction = dir_set_xyz_release((-vdir).xyz());
                    }
                }
                _ => break,
            }
        }
        self.basis_continuity = checking.continuity();
        let mut is_c0 = !is_not_check_c0 && self.basis_continuity == Shape::C0;
        if is_c0 {
            if let Curve::BSpline(bc) = &*checking {
                if bc.is_g1(uf, ul, precision::angular())? {
                    self.basis_continuity = Shape::G1;
                    is_c0 = false;
                }
            }
            if is_c0 {
                return Err(Error::Construction("Offset on C0 curve"));
            }
        }
        self.basis = if is_trimmed {
            Arc::new(Curve::Trimmed(TrimmedCurve::new(checking, uf, ul, true, false)?))
        } else {
            checking
        };
        Ok(())
    }

    pub fn basis_curve(&self) -> &Arc<Curve> {
        &self.basis
    }
    pub fn direction(&self) -> &Dir {
        &self.direction
    }
    pub fn set_direction(&mut self, v: Dir) {
        self.direction = v;
    }
    pub fn offset(&self) -> f64 {
        self.offset_value
    }
    pub fn set_offset_value(&mut self, d: f64) {
        self.offset_value = d;
    }
    /// Geom_OffsetCurve::IsClosed with OCCT's exception: Geom_UndefinedValue when an end point cannot be offset.
    pub fn try_is_closed(&self) -> Result<bool> {
        let p1 = self.d0(self.first_parameter())?;
        let p2 = self.d0(self.last_parameter())?;
        Ok(p1.square_distance(&p2) <= precision::computational())
    }
    pub fn basis_curve_continuity(&self) -> Shape {
        self.basis_continuity
    }
}

// ---------------------------------------------------------------------------------------------------- utilities

/// gp_Dir::SetXYZ as compiled into release OCCT's Geom_OffsetCurve.cxx: the zero-norm Standard_ConstructionError
/// check is compiled out, so offsets that cancel exactly (a zero combined vector) give a NaN direction, and the
/// curve then evaluates to NaN instead of raising.
fn dir_set_xyz_release(v: XYZ) -> Dir {
    let sq = v.x * v.x + v.y * v.y + v.z * v.z;
    if sq >= 1.0 - gp::resolution() && sq <= 1.0 + gp::resolution() {
        return Dir::from_xyz_unchecked(v);
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(v.x / d, v.y / d, v.z / d))
}

/// libstdc++ `std::hypot(x, y, z)` (__hypot3: scale by the largest magnitude).
fn hypot3(x: f64, y: f64, z: f64) -> f64 {
    let (x, y, z) = (x.abs(), y.abs(), z.abs());
    let a = if x < y {
        if y < z { z } else { y }
    } else if x < z {
        z
    } else {
        x
    };
    if a != 0.0 {
        a * ((x / a) * (x / a) + (y / a) * (y / a) + (z / a) * (z / a)).sqrt()
    } else {
        0.0
    }
}

/// C `frexp` exponent (finite, non-zero x).
pub(crate) fn frexp_exp(x: f64) -> i32 {
    if x == 0.0 || !x.is_finite() {
        return 0;
    }
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e == 0 {
        // subnormal: normalise
        let (m, k) = (x * f64::from_bits(0x4350000000000000), 54); // 2^54
        return frexp_exp(m) - k;
    }
    e - 1022
}

/// C `scalbn(x, n)` (musl's algorithm; correctly rounded).
pub(crate) fn scalbn(x: f64, mut n: i32) -> f64 {
    let p1023 = f64::from_bits(0x7fe0000000000000);
    let pm1022 = f64::from_bits(0x0010000000000000);
    let p53 = f64::from_bits(0x4340000000000000);
    let mut y = x;
    if n > 1023 {
        y *= p1023;
        n -= 1023;
        if n > 1023 {
            y *= p1023;
            n -= 1023;
            if n > 1023 {
                n = 1023;
            }
        }
    } else if n < -1022 {
        y *= pm1022 * p53;
        n += 1022 - 53;
        if n < -1022 {
            y *= pm1022 * p53;
            n += 1022 - 53;
            if n < -1022 {
                n = -1022;
            }
        }
    }
    y * f64::from_bits(((0x3ff + n as i64) as u64) << 52)
}

const TOL: f64 = gp::resolution();

/// Geom_OffsetCurveUtils::CalculateD0.
#[inline]
fn calculate_d0(value: &mut Pnt, d1: &Vec3, dir: XYZ, offset: f64) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let r = ndir.modulus();
    if r <= TOL {
        return false;
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD1.
#[inline]
fn calculate_d1(value: &mut Pnt, d1: &mut Vec3, d2: &Vec3, dir: XYZ, offset: f64) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let mut dndir = d2.xyz().crossed(dir);
    let r2 = ndir.square_modulus();
    let r = r2.sqrt();
    let r3 = r * r2;
    let dr = ndir.dot(dndir);
    if r3 <= TOL {
        if r2 <= TOL {
            return false;
        }
        dndir.multiply(r);
        dndir.subtract(ndir.multiplied(dr / r));
        dndir.multiply(offset / r2);
    } else {
        dndir.multiply(offset / r);
        dndir.subtract(ndir.multiplied(offset * dr / r3));
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    d1.0 += dndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD2.
#[inline]
fn calculate_d2(value: &mut Pnt, d1: &mut Vec3, d2: &mut Vec3, d3: &Vec3, dir: XYZ, offset: f64, dir_change: bool) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let mut dndir = d2.xyz().crossed(dir);
    let mut d2ndir = d3.xyz().crossed(dir);
    let r2 = ndir.square_modulus();
    let r = r2.sqrt();
    let r3 = r2 * r;
    let mut r4 = r2 * r2;
    let r5 = r3 * r2;
    let dr = ndir.dot(dndir);
    let d2r = ndir.dot(d2ndir) + dndir.dot(dndir);
    if r5 <= TOL {
        if r4 <= TOL {
            return false;
        }
        r4 = r2 * r2;
        d2ndir.subtract(dndir.multiplied(2.0 * dr / r2));
        d2ndir += ndir.multiplied(((3.0 * dr * dr) / r4) - (d2r / r2));
        d2ndir.multiply(offset / r);
        dndir.multiply(r);
        dndir.subtract(ndir.multiplied(dr / r));
        dndir.multiply(offset / r2);
    } else {
        d2ndir.multiply(offset / r);
        d2ndir.subtract(dndir.multiplied(2.0 * offset * dr / r3));
        d2ndir += ndir.multiplied(offset * (((3.0 * dr * dr) / r5) - (d2r / r3)));
        dndir.multiply(offset / r);
        dndir.subtract(ndir.multiplied(offset * dr / r3));
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    d1.0 += dndir;
    if dir_change {
        d2.reverse();
    }
    d2.0 += d2ndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD3.
#[allow(clippy::too_many_arguments)]
#[inline]
fn calculate_d3(
    value: &mut Pnt,
    d1: &mut Vec3,
    d2: &mut Vec3,
    d3: &mut Vec3,
    d4: &Vec3,
    dir: XYZ,
    offset: f64,
    dir_change: bool,
) -> bool {
    let mut n = d1.xyz().crossed(dir);
    let mut n1 = d2.xyz().crossed(dir);
    let mut n2 = d3.xyz().crossed(dir);
    let mut n3 = d4.xyz().crossed(dir);
    if hypot3(n.x, n.y, n.z) <= TOL {
        return false;
    }
    let max_c = n.x.abs().max(n.y.abs()).max(n.z.abs());
    if !max_c.is_finite() {
        return false;
    }
    let e = frexp_exp(max_c);
    for v in [&mut n, &mut n1, &mut n2, &mut n3] {
        v.x = scalbn(v.x, -e);
        v.y = scalbn(v.y, -e);
        v.z = scalbn(v.z, -e);
    }
    let r2 = n.square_modulus();
    let r = r2.sqrt();
    let r3 = r2 * r;
    let r5 = r3 * r2;
    let r7 = r5 * r2;
    let dot1 = n.dot(n1);
    let dot2 = n.dot(n2) + n1.dot(n1);
    let dot3 = n.dot(n3) + 3.0 * n1.dot(n2);
    n3.divide(r);
    n3.subtract(n2.multiplied(3.0 * dot1 / r3));
    n3.subtract(n1.multiplied(3.0 * dot2 / r3 - 9.0 * dot1 * dot1 / r5));
    n3 += n.multiplied(9.0 * dot1 * dot2 / r5 - 15.0 * dot1 * dot1 * dot1 / r7 - dot3 / r3);
    n3.multiply(offset);
    n2.divide(r);
    n2.subtract(n1.multiplied(2.0 * dot1 / r3));
    n2 += n.multiplied((3.0 * dot1 * dot1 / r5) - (dot2 / r3));
    n2.multiply(offset);
    n1.multiply(offset / r);
    n1.subtract(n.multiplied(offset * dot1 / r3));
    n.multiply(offset / r);
    value.0 += n;
    d1.0 += n1;
    d2.0 += n2;
    if dir_change {
        d3.reverse();
    }
    d3.0 += n3;
    true
}

/// Geom_OffsetCurveUtils::AdjustDerivative: replaces a vanishing first derivative by the first non-null higher
/// one, oriented along the curve. Returns `dir_change`.
fn adjust_derivative(
    c: &Curve,
    max_derivative: i32,
    u: f64,
    d1: &mut Vec3,
    d2: &mut Vec3,
    d3: &mut Vec3,
    d4: &mut Vec3,
) -> Result<bool> {
    const MIN_STEP: f64 = 1e-7;
    const MAX_DERIV_ORDER: i32 = 3;
    let uinf = c.first_parameter();
    let usup = c.last_parameter();
    const DIVISION_FACTOR: f64 = 1.0e-3;
    let du = if usup >= f64::MAX || uinf <= -f64::MAX { 0.0 } else { usup - uinf };
    let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
    let mut index = 1;
    let mut v;
    loop {
        index += 1;
        v = c.dn(u, index)?;
        if !(v.square_magnitude() <= TOL && index < MAX_DERIV_ORDER) {
            break;
        }
    }
    let uu = if u - uinf < delta { u + delta } else { u - delta };
    let p1 = c.d0(if uu < u { uu } else { u })?;
    let p2 = c.d0(if u < uu { uu } else { u })?;
    let v1 = Vec3::from_points(&p1, &p2);
    let dir_change = v.dot(&v1) < 0.0;
    let sign = if dir_change { -1.0 } else { 1.0 };
    *d1 = v * sign;
    for i in 1..max_derivative {
        let dn = c.dn(u, index + i)? * sign;
        match i {
            1 => *d2 = dn,
            2 => *d3 = dn,
            _ => *d4 = dn,
        }
    }
    Ok(dir_change)
}

impl GeomCurve for OffsetCurve {
    fn d0(&self, u: f64) -> Result<Pnt> {
        let b = self.basis.d1(u)?;
        let mut p = b.p;
        if !calculate_d0(&mut p, &b.d1, self.direction.xyz(), self.offset_value) {
            return Err(Error::UndefinedValue);
        }
        Ok(p)
    }
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let b = self.basis.d2(u)?;
        let (mut p, mut d1) = (b.p, b.d1);
        if !calculate_d1(&mut p, &mut d1, &b.d2, self.direction.xyz(), self.offset_value) {
            return Err(Error::UndefinedDerivative);
        }
        Ok(CurveD1 { p, d1 })
    }
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let b = self.basis.d3(u)?;
        let (mut p, mut d1, mut d2, mut d3) = (b.p, b.d1, b.d2, b.d3);
        let mut dir_change = false;
        if d1.square_magnitude() <= gp::resolution() {
            let mut dummy = Vec3::default();
            dir_change = adjust_derivative(&self.basis, 3, u, &mut d1, &mut d2, &mut d3, &mut dummy)?;
        }
        if !calculate_d2(&mut p, &mut d1, &mut d2, &d3, self.direction.xyz(), self.offset_value, dir_change) {
            return Err(Error::UndefinedDerivative);
        }
        Ok(CurveD2 { p, d1, d2 })
    }
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let b = self.basis.d3(u)?;
        let mut d4 = self.basis.dn(u, 4)?;
        let (mut p, mut d1, mut d2, mut d3) = (b.p, b.d1, b.d2, b.d3);
        let mut dir_change = false;
        if d1.square_magnitude() <= gp::resolution() {
            dir_change = adjust_derivative(&self.basis, 4, u, &mut d1, &mut d2, &mut d3, &mut d4)?;
        }
        if !calculate_d3(&mut p, &mut d1, &mut d2, &mut d3, &d4, self.direction.xyz(), self.offset_value, dir_change) {
            return Err(Error::UndefinedDerivative);
        }
        Ok(CurveD3 { p, d1, d2, d3 })
    }
    /// N = 1..3 through D1..D3; N >= 4 returns the basis curve's DN (OCCT's behaviour).
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        match n {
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
    /// False when an end point is undefined, where OCCT raises (see [`OffsetCurve::try_is_closed`]).
    fn is_closed(&self) -> bool {
        self.try_is_closed().unwrap_or(false)
    }
    fn is_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
    /// Geom_OffsetCurve::Period: the basis curve's.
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
    fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_OffsetCurve::IsCN"));
        }
        self.basis.is_cn(n + 1)
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf) -> f64 {
        self.basis.transformed_parameter(u, t)
    }
    fn parametric_transformation(&self, t: &Trsf) -> f64 {
        self.basis.parametric_transformation(t)
    }
    fn reverse(&mut self) {
        Arc::make_mut(&mut self.basis).reverse();
        self.offset_value = -self.offset_value;
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        Arc::make_mut(&mut self.basis).transform(t)?;
        self.direction.transform(t);
        self.offset_value *= t.scale_factor();
        Ok(())
    }
}
