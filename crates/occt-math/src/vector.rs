//! math_Vector and math_IntegerVector (OCCT 8.0.2 `math_VectorBase.hxx/.lxx`, `math_Vector.hxx`,
//! `math_IntegerVector.hxx`).
//!
//! A vector keeps OCCT's arbitrary lower bound: `v[i]` indexes from `v.lower()`. Up to 32 items live inline, like
//! OCCT's stack buffer. Assignment (`assign`, OCCT's `operator=`) copies values and keeps this vector's bounds.
//! Dimension mismatches in arithmetic panic (OCCT raises Standard_DimensionError there; it is a caller bug either
//! way); value errors that OCCT reports (zero norm, zero divisor, bad indices) are `Result`s.

use crate::buf::Buf;
use crate::error::{Error, Result};
use crate::matrix::Matrix;
use std::ops;

const DBL_EPSILON: f64 = f64::EPSILON;

/// math_Vector: a vector of doubles with an arbitrary lower bound.
#[derive(Clone)]
pub struct Vector {
    lower: i32,
    buf: Buf<f64, 16>,
}

impl std::fmt::Debug for Vector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Vector[{}..{}]{:?}", self.lower, self.upper(), self.as_slice())
    }
}

impl Vector {
    /// math_Vector(theLower, theUpper). OCCT leaves the items uninitialised; they are 0 here.
    #[inline]
    pub fn new(lower: i32, upper: i32) -> Self {
        Self::with_value(lower, upper, 0.0)
    }
    /// math_Vector(theLower, theUpper, theInitialValue)
    #[inline]
    pub fn with_value(lower: i32, upper: i32, v: f64) -> Self {
        let len = (upper - lower + 1).max(0) as usize;
        Vector { lower, buf: Buf::filled(len, v) }
    }
    /// A vector with lower bound `lower` holding `values`.
    #[inline]
    pub fn from_slice(lower: i32, values: &[f64]) -> Self {
        Vector { lower, buf: Buf::from_slice(values) }
    }
    /// math_Vector(const gp_XY&): bounds 1..2.
    #[inline]
    pub fn from_xy(xy: [f64; 2]) -> Self {
        Self::from_slice(1, &xy)
    }
    /// math_Vector(const gp_XYZ&): bounds 1..3.
    #[inline]
    pub fn from_xyz(xyz: [f64; 3]) -> Self {
        Self::from_slice(1, &xyz)
    }

    #[inline(always)]
    pub fn as_slice(&self) -> &[f64] {
        self.buf.as_slice()
    }
    #[inline(always)]
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        self.buf.as_mut_slice()
    }
    #[inline]
    pub fn init(&mut self, v: f64) {
        self.as_mut_slice().fill(v);
    }
    #[inline(always)]
    pub fn length(&self) -> i32 {
        self.as_slice().len() as i32
    }
    #[inline(always)]
    pub fn lower(&self) -> i32 {
        self.lower
    }
    #[inline(always)]
    pub fn upper(&self) -> i32 {
        self.lower + self.length() - 1
    }
    /// SetLower (protected in OCCT; used by math_Matrix): moves the bounds, keeps the values.
    #[inline]
    pub fn set_lower(&mut self, lower: i32) {
        self.lower = lower;
    }
    #[inline(always)]
    pub fn value(&self, i: i32) -> f64 {
        self.as_slice()[(i - self.lower) as usize]
    }
    #[inline(always)]
    pub fn value_mut(&mut self, i: i32) -> &mut f64 {
        let l = self.lower;
        &mut self.as_mut_slice()[(i - l) as usize]
    }

    /// Norm(): four interleaved partial sums, as OCCT does.
    #[inline]
    pub fn norm(&self) -> f64 {
        norm2_slice(self.as_slice()).sqrt()
    }
    #[inline]
    pub fn norm2(&self) -> f64 {
        norm2_slice(self.as_slice())
    }
    /// Index of the (first) largest item; 0 when every item is NaN or -DBL_MAX.
    pub fn max(&self) -> i32 {
        let mut i = 0;
        let mut x = -f64::MAX;
        for (k, &v) in self.as_slice().iter().enumerate() {
            if v > x {
                x = v;
                i = self.lower + k as i32;
            }
        }
        i
    }
    /// Index of the (first) smallest item.
    pub fn min(&self) -> i32 {
        let mut i = 0;
        let mut x = f64::MAX;
        for (k, &v) in self.as_slice().iter().enumerate() {
            if v < x {
                x = v;
                i = self.lower + k as i32;
            }
        }
        i
    }
    /// Normalize(): Standard_NullValue when the norm is <= RealEpsilon.
    pub fn normalize(&mut self) -> Result<()> {
        let r = self.norm();
        if r <= DBL_EPSILON {
            return Err(Error::NullValue);
        }
        for x in self.as_mut_slice() {
            *x /= r;
        }
        Ok(())
    }
    pub fn normalized(&self) -> Result<Vector> {
        let mut r = self.clone();
        r.normalize()?;
        Ok(r)
    }
    /// Invert(): reverses the order of the items. Ported literally, including OCCT's loop bound
    /// `Index <= (Lower() + Length()) >> 1`, which is the midpoint only for Lower() == 1: other lower bounds swap
    /// too few or too many pairs, or step out of the vector, where OCCT throws Standard_OutOfRange after the swaps
    /// so far (`Error::Range` here).
    pub fn invert(&mut self) -> Result<()> {
        let lo = self.lower;
        let up = self.upper();
        let end = (lo + self.length()) >> 1;
        let mut index = lo;
        while index <= end {
            let j = up + lo - index;
            if index > up || j < lo || j > up {
                return Err(Error::Range);
            }
            self.as_mut_slice().swap((index - lo) as usize, (j - lo) as usize);
            index += 1;
        }
        Ok(())
    }
    /// Inverse(): a reversed copy (see `invert`).
    pub fn inverse(&self) -> Result<Vector> {
        let mut r = self.clone();
        r.invert()?;
        Ok(r)
    }
    /// Set(theI1, theI2, theV): copies `v` into items i1..=i2.
    pub fn set(&mut self, i1: i32, i2: i32, v: &Vector) -> Result<()> {
        if i1 < self.lower || i2 > self.upper() || i1 > i2 || i2 - i1 + 1 != v.length() {
            return Err(Error::Range);
        }
        let a = (i1 - self.lower) as usize;
        self.as_mut_slice()[a..a + v.as_slice().len()].copy_from_slice(v.as_slice());
        Ok(())
    }
    /// Slice(theI1, theI2): a vector with bounds min(i1,i2)..max(i1,i2) holding those items.
    pub fn slice(&self, i1: i32, i2: i32) -> Result<Vector> {
        let (lo, up) = (self.lower, self.upper());
        if i1 < lo || i1 > up || i2 < lo || i2 > up {
            return Err(Error::Range);
        }
        let (a, b) = if i2 >= i1 { (i1, i2) } else { (i2, i1) };
        Ok(Vector::from_slice(a, &self.as_slice()[(a - lo) as usize..=(b - lo) as usize]))
    }
    #[inline]
    pub fn multiply(&mut self, s: f64) {
        for x in self.as_mut_slice() {
            *x *= s;
        }
    }
    #[inline]
    pub fn multiplied(&self, s: f64) -> Vector {
        let mut r = self.clone();
        r.multiply(s);
        r
    }
    #[inline]
    pub fn t_multiplied(&self, s: f64) -> Vector {
        self.multiplied(s)
    }
    /// Divide(): Standard_DivideByZero when |s| <= RealEpsilon.
    pub fn divide(&mut self, s: f64) -> Result<()> {
        if s.abs() <= DBL_EPSILON {
            return Err(Error::DivideByZero);
        }
        for x in self.as_mut_slice() {
            *x /= s;
        }
        Ok(())
    }
    /// Divided(): multiplies by 1/s (not the same bits as Divide), as OCCT does.
    pub fn divided(&self, s: f64) -> Result<Vector> {
        if s.abs() <= DBL_EPSILON {
            return Err(Error::DivideByZero);
        }
        Ok(self.multiplied(1. / s))
    }
    #[inline]
    pub fn add(&mut self, r: &Vector) {
        dim(self.length() == r.length());
        for (x, y) in self.as_mut_slice().iter_mut().zip(r.as_slice()) {
            *x += *y;
        }
    }
    #[inline]
    pub fn added(&self, r: &Vector) -> Vector {
        let mut v = self.clone();
        v.add(r);
        v
    }
    #[inline]
    pub fn subtract(&mut self, r: &Vector) {
        dim(self.length() == r.length());
        for (x, y) in self.as_mut_slice().iter_mut().zip(r.as_slice()) {
            *x -= *y;
        }
    }
    #[inline]
    pub fn subtracted(&self, r: &Vector) -> Vector {
        let mut v = self.clone();
        v.subtract(r);
        v
    }
    /// Add(theLeft, theRight): this = left + right.
    pub fn set_added(&mut self, l: &Vector, r: &Vector) {
        dim(self.length() == r.length() && r.length() == l.length());
        for ((x, a), b) in self.as_mut_slice().iter_mut().zip(l.as_slice()).zip(r.as_slice()) {
            *x = a + b;
        }
    }
    /// Subtract(theLeft, theRight): this = left - right.
    pub fn set_subtracted(&mut self, l: &Vector, r: &Vector) {
        dim(self.length() == r.length() && r.length() == l.length());
        for ((x, a), b) in self.as_mut_slice().iter_mut().zip(l.as_slice()).zip(r.as_slice()) {
            *x = a - b;
        }
    }
    /// Multiply(theLeft: Matrix, theRight: Vector): this = M * v.
    pub fn set_mat_vec(&mut self, m: &Matrix, v: &Vector) {
        dim(self.length() == m.row_number() && m.col_number() == v.length());
        let nc = m.col_number() as usize;
        let md = m.as_slice();
        let rv = v.as_slice();
        for (r, out) in self.as_mut_slice().iter_mut().enumerate() {
            let row = &md[r * nc..(r + 1) * nc];
            let mut s = 0.0;
            for c in 0..nc {
                s += row[c] * rv[c];
            }
            *out = s;
        }
    }
    /// Multiply(theLeft: Vector, theRight: Matrix): this = v * M.
    pub fn set_vec_mat(&mut self, v: &Vector, m: &Matrix) {
        dim(self.length() == m.col_number() && v.length() == m.row_number());
        let nc = m.col_number() as usize;
        let nr = m.row_number() as usize;
        let md = m.as_slice();
        let lv = v.as_slice();
        for (c, out) in self.as_mut_slice().iter_mut().enumerate() {
            let mut s = 0.0;
            for r in 0..nr {
                s += lv[r] * md[r * nc + c];
            }
            *out = s;
        }
    }
    /// TMultiply(theTLeft: Matrix, theRight: Vector): this = M^T * v.
    pub fn set_tmat_vec(&mut self, m: &Matrix, v: &Vector) {
        dim(self.length() == m.col_number() && m.row_number() == v.length());
        let out = self.as_mut_slice();
        out.fill(0.0);
        // Row by row adds up every item in OCCT's order.
        for (row, x) in m.as_slice().chunks_exact(out.len().max(1)).zip(v.as_slice()) {
            for (sum, a) in out.iter_mut().zip(row) {
                *sum += a * x;
            }
        }
    }
    /// TMultiply(theLeft: Vector, theTRight: Matrix): this = v * M^T.
    pub fn set_vec_tmat(&mut self, v: &Vector, m: &Matrix) {
        dim(self.length() == m.row_number() && v.length() == m.col_number());
        let nc = m.col_number() as usize;
        let md = m.as_slice();
        let lv = v.as_slice();
        for (r, out) in self.as_mut_slice().iter_mut().enumerate() {
            let row = &md[r * nc..(r + 1) * nc];
            let mut s = 0.0;
            for c in 0..nc {
                s += lv[c] * row[c];
            }
            *out = s;
        }
    }
    /// Multiplied(const math_Vector&): the dot product.
    #[inline]
    pub fn dot(&self, r: &Vector) -> f64 {
        dim(self.length() == r.length());
        let mut s = 0.0;
        for (a, b) in self.as_slice().iter().zip(r.as_slice()) {
            s += a * b;
        }
        s
    }
    /// Multiplied(const math_Matrix&): v * M, with bounds of M's columns.
    pub fn multiplied_mat(&self, m: &Matrix) -> Vector {
        dim(self.length() == m.row_number());
        let mut r = Vector::new(m.lower_col(), m.upper_col());
        for j2 in m.lower_col()..=m.upper_col() {
            let mut s = 0.0;
            let mut i2 = m.lower_row();
            for i in self.lower..=self.upper() {
                s += self.value(i) * m.value(i2, j2);
                i2 += 1;
            }
            *r.value_mut(j2) = s;
        }
        r
    }
    pub fn opposite(&self) -> Vector {
        let mut r = self.clone();
        for x in r.as_mut_slice() {
            *x = -*x;
        }
        r
    }
    /// Multiply(theLeft: scalar, theRight: Vector): this = s * v.
    pub fn set_scaled(&mut self, s: f64, v: &Vector) {
        dim(self.length() == v.length());
        for (x, y) in self.as_mut_slice().iter_mut().zip(v.as_slice()) {
            *x = s * y;
        }
    }
    /// operator= / Initialized(): copies the values, keeps this vector's bounds.
    #[inline]
    pub fn assign(&mut self, o: &Vector) {
        dim(self.length() == o.length());
        // Most vectors are this short, where a call of memmove takes longer than the copy.
        match (self.as_mut_slice(), o.as_slice()) {
            ([a], [x]) => *a = *x,
            ([a, b], [x, y]) => (*a, *b) = (*x, *y),
            ([a, b, c], [x, y, z]) => (*a, *b, *c) = (*x, *y, *z),
            (to, from) => to.copy_from_slice(from),
        }
    }
    /// Resize(theSize): keeps the lower bound and the first values.
    pub fn resize(&mut self, size: i32) {
        self.buf.resize(size.max(0) as usize);
    }
}

#[inline(always)]
pub(crate) fn norm2_slice(p: &[f64]) -> f64 {
    let len = p.len();
    let (mut s1, mut s2, mut s3, mut s4) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut i = 0;
    while i + 3 < len {
        s1 += p[i] * p[i];
        s2 += p[i + 1] * p[i + 1];
        s3 += p[i + 2] * p[i + 2];
        s4 += p[i + 3] * p[i + 3];
        i += 4;
    }
    while i < len {
        s1 += p[i] * p[i];
        i += 1;
    }
    (s1 + s2) + (s3 + s4)
}

#[inline(always)]
#[track_caller]
pub(crate) fn dim(ok: bool) {
    assert!(ok, "Standard_DimensionError: incompatible dimensions");
}

impl ops::Index<i32> for Vector {
    type Output = f64;
    #[inline(always)]
    fn index(&self, i: i32) -> &f64 {
        &self.as_slice()[(i - self.lower) as usize]
    }
}
impl ops::IndexMut<i32> for Vector {
    #[inline(always)]
    fn index_mut(&mut self, i: i32) -> &mut f64 {
        self.value_mut(i)
    }
}
impl ops::Add<&Vector> for &Vector {
    type Output = Vector;
    fn add(self, r: &Vector) -> Vector {
        self.added(r)
    }
}
impl ops::Sub<&Vector> for &Vector {
    type Output = Vector;
    fn sub(self, r: &Vector) -> Vector {
        self.subtracted(r)
    }
}
impl ops::Mul<f64> for &Vector {
    type Output = Vector;
    fn mul(self, s: f64) -> Vector {
        self.multiplied(s)
    }
}
impl ops::Mul<&Vector> for f64 {
    type Output = Vector;
    fn mul(self, v: &Vector) -> Vector {
        v.multiplied(self)
    }
}
impl ops::Mul<&Vector> for &Vector {
    type Output = f64;
    fn mul(self, r: &Vector) -> f64 {
        self.dot(r)
    }
}
impl ops::Mul<&Matrix> for &Vector {
    type Output = Vector;
    fn mul(self, m: &Matrix) -> Vector {
        self.multiplied_mat(m)
    }
}
impl ops::Neg for &Vector {
    type Output = Vector;
    fn neg(self) -> Vector {
        self.opposite()
    }
}
impl ops::AddAssign<&Vector> for Vector {
    fn add_assign(&mut self, r: &Vector) {
        self.add(r)
    }
}
impl ops::SubAssign<&Vector> for Vector {
    fn sub_assign(&mut self, r: &Vector) {
        self.subtract(r)
    }
}
impl ops::MulAssign<f64> for Vector {
    fn mul_assign(&mut self, s: f64) {
        self.multiply(s)
    }
}
/// operator/=: panics where OCCT raises Standard_DivideByZero; use `divide` for a `Result`.
impl ops::DivAssign<f64> for Vector {
    fn div_assign(&mut self, s: f64) {
        self.divide(s).expect("Standard_DivideByZero")
    }
}

/// math_IntegerVector: a vector of ints with an arbitrary lower bound.
#[derive(Clone, Debug)]
pub struct IntegerVector {
    lower: i32,
    buf: Buf<i32, 16>,
}

impl IntegerVector {
    pub fn new(lower: i32, upper: i32) -> Self {
        Self::with_value(lower, upper, 0)
    }
    pub fn with_value(lower: i32, upper: i32, v: i32) -> Self {
        let len = (upper - lower + 1).max(0) as usize;
        IntegerVector { lower, buf: Buf::filled(len, v) }
    }
    pub fn from_slice(lower: i32, values: &[i32]) -> Self {
        IntegerVector { lower, buf: Buf::from_slice(values) }
    }
    #[inline(always)]
    pub fn as_slice(&self) -> &[i32] {
        self.buf.as_slice()
    }
    #[inline(always)]
    pub fn as_mut_slice(&mut self) -> &mut [i32] {
        self.buf.as_mut_slice()
    }
    pub fn init(&mut self, v: i32) {
        self.as_mut_slice().fill(v)
    }
    #[inline(always)]
    pub fn length(&self) -> i32 {
        self.as_slice().len() as i32
    }
    #[inline(always)]
    pub fn lower(&self) -> i32 {
        self.lower
    }
    #[inline(always)]
    pub fn upper(&self) -> i32 {
        self.lower + self.length() - 1
    }
    #[inline(always)]
    pub fn value(&self, i: i32) -> i32 {
        self.as_slice()[(i - self.lower) as usize]
    }
    pub fn assign(&mut self, o: &IntegerVector) {
        dim(self.length() == o.length());
        self.as_mut_slice().copy_from_slice(o.as_slice());
    }
}

impl ops::Index<i32> for IntegerVector {
    type Output = i32;
    #[inline(always)]
    fn index(&self, i: i32) -> &i32 {
        &self.as_slice()[(i - self.lower) as usize]
    }
}
impl ops::IndexMut<i32> for IntegerVector {
    #[inline(always)]
    fn index_mut(&mut self, i: i32) -> &mut i32 {
        let l = self.lower;
        &mut self.as_mut_slice()[(i - l) as usize]
    }
}
