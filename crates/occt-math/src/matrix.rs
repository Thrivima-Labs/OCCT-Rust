//! math_Matrix (OCCT 8.0.2 `math_Matrix.hxx/.lxx/.cxx`, `math_DoubleTab.hxx`).
//!
//! Row-major, arbitrary lower bounds for rows and columns, `m[(i, j)]` indexes from them. Up to 64 doubles live
//! inline, as in math_DoubleTab. Assignment (`assign`, OCCT's `operator=`) copies values and keeps this matrix's
//! bounds. Every loop keeps OCCT's order of accumulation.

use crate::buf::Buf;
use crate::error::{Error, Result};
use crate::vector::{dim, Vector};
use std::ops;

#[derive(Clone)]
pub struct Matrix {
    lower_row: i32,
    lower_col: i32,
    rows: usize,
    cols: usize,
    buf: Buf<f64, 36>,
}

impl std::fmt::Debug for Matrix {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Matrix[{}..{}, {}..{}]", self.lower_row, self.upper_row(), self.lower_col, self.upper_col())?;
        for r in 0..self.rows {
            writeln!(f, "  {:?}", &self.as_slice()[r * self.cols..(r + 1) * self.cols])?;
        }
        Ok(())
    }
}

impl Matrix {
    /// math_Matrix(LowerRow, UpperRow, LowerCol, UpperCol). OCCT leaves the items uninitialised; they are 0 here.
    #[inline]
    pub fn new(lower_row: i32, upper_row: i32, lower_col: i32, upper_col: i32) -> Self {
        Self::with_value(lower_row, upper_row, lower_col, upper_col, 0.0)
    }
    #[inline]
    pub fn with_value(lower_row: i32, upper_row: i32, lower_col: i32, upper_col: i32, v: f64) -> Self {
        let rows = (upper_row - lower_row + 1).max(0) as usize;
        let cols = (upper_col - lower_col + 1).max(0) as usize;
        Matrix { lower_row, lower_col, rows, cols, buf: Buf::filled(rows * cols, v) }
    }
    /// A matrix with the given lower bounds and `rows` rows taken row-major from `values`.
    pub fn from_rows(lower_row: i32, lower_col: i32, rows: usize, cols: usize, values: &[f64]) -> Self {
        assert_eq!(values.len(), rows * cols);
        Matrix { lower_row, lower_col, rows, cols, buf: Buf::from_slice(values) }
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
        self.as_mut_slice().fill(v)
    }
    #[inline(always)]
    pub fn row_number(&self) -> i32 {
        self.rows as i32
    }
    #[inline(always)]
    pub fn col_number(&self) -> i32 {
        self.cols as i32
    }
    #[inline(always)]
    pub fn lower_row(&self) -> i32 {
        self.lower_row
    }
    #[inline(always)]
    pub fn upper_row(&self) -> i32 {
        self.lower_row + self.rows as i32 - 1
    }
    #[inline(always)]
    pub fn lower_col(&self) -> i32 {
        self.lower_col
    }
    #[inline(always)]
    pub fn upper_col(&self) -> i32 {
        self.lower_col + self.cols as i32 - 1
    }
    #[inline]
    pub fn set_lower_row(&mut self, l: i32) {
        self.lower_row = l
    }
    #[inline]
    pub fn set_lower_col(&mut self, l: i32) {
        self.lower_col = l
    }
    #[inline]
    pub fn set_lower(&mut self, lr: i32, lc: i32) {
        self.lower_row = lr;
        self.lower_col = lc;
    }
    #[inline(always)]
    fn pos(&self, i: i32, j: i32) -> usize {
        debug_assert!(j >= self.lower_col && j <= self.upper_col(), "math_Matrix: column out of range");
        (i - self.lower_row) as usize * self.cols + (j - self.lower_col) as usize
    }
    #[inline(always)]
    pub fn value(&self, i: i32, j: i32) -> f64 {
        self.as_slice()[self.pos(i, j)]
    }
    #[inline(always)]
    pub fn value_mut(&mut self, i: i32, j: i32) -> &mut f64 {
        let p = self.pos(i, j);
        &mut self.as_mut_slice()[p]
    }

    pub fn multiply(&mut self, s: f64) {
        for x in self.as_mut_slice() {
            *x *= s;
        }
    }
    pub fn multiplied(&self, s: f64) -> Matrix {
        let mut r = self.clone();
        r.multiply(s);
        r
    }
    pub fn t_multiplied(&self, s: f64) -> Matrix {
        self.multiplied(s)
    }
    /// Divide(): Standard_DivideByZero when |s| <= RealEpsilon.
    pub fn divide(&mut self, s: f64) -> Result<()> {
        if s.abs() <= f64::EPSILON {
            return Err(Error::DivideByZero);
        }
        for x in self.as_mut_slice() {
            *x /= s;
        }
        Ok(())
    }
    /// Divided(): multiplies by 1/s, as OCCT does.
    pub fn divided(&self, s: f64) -> Result<Matrix> {
        if s.abs() <= f64::EPSILON {
            return Err(Error::DivideByZero);
        }
        Ok(self.multiplied(1. / s))
    }
    fn same_dims(&self, o: &Matrix) -> bool {
        self.rows == o.rows && self.cols == o.cols
    }
    pub fn add(&mut self, r: &Matrix) {
        dim(self.same_dims(r));
        for (x, y) in self.as_mut_slice().iter_mut().zip(r.as_slice()) {
            *x += *y;
        }
    }
    pub fn added(&self, r: &Matrix) -> Matrix {
        let mut m = self.clone();
        m.add(r);
        m
    }
    /// Add(Left, Right): this = left + right.
    pub fn set_added(&mut self, l: &Matrix, r: &Matrix) {
        dim(self.same_dims(r) && r.same_dims(l));
        for ((x, a), b) in self.as_mut_slice().iter_mut().zip(l.as_slice()).zip(r.as_slice()) {
            *x = a + b;
        }
    }
    pub fn subtract(&mut self, r: &Matrix) {
        dim(self.same_dims(r));
        for (x, y) in self.as_mut_slice().iter_mut().zip(r.as_slice()) {
            *x -= *y;
        }
    }
    pub fn subtracted(&self, r: &Matrix) -> Matrix {
        let mut m = self.clone();
        m.subtract(r);
        m
    }
    /// Subtract(Left, Right): this = left - right.
    pub fn set_subtracted(&mut self, l: &Matrix, r: &Matrix) {
        dim(self.same_dims(r) && r.same_dims(l));
        for ((x, a), b) in self.as_mut_slice().iter_mut().zip(l.as_slice()).zip(r.as_slice()) {
            *x = a - b;
        }
    }
    pub fn opposite(&self) -> Matrix {
        let mut m = self.clone();
        for x in m.as_mut_slice() {
            *x = -*x;
        }
        m
    }
    /// Set(I1, I2, J1, J2, M): copies M into rows I1..=I2, columns J1..=J2.
    pub fn set(&mut self, i1: i32, i2: i32, j1: i32, j2: i32, m: &Matrix) -> Result<()> {
        if i1 > i2 || j1 > j2 || i2 - i1 + 1 != m.row_number() || j2 - j1 + 1 != m.col_number() {
            return Err(Error::Dimension);
        }
        let w = m.cols;
        for (k, i) in (i1..=i2).enumerate() {
            let p = self.pos(i, j1);
            self.as_mut_slice()[p..p + w].copy_from_slice(&m.as_slice()[k * w..(k + 1) * w]);
        }
        Ok(())
    }
    /// SetDiag(Value): math_NotSquare when not square.
    ///
    /// OCCT writes `Array(I, I)` for I over the row range, so the column index is the row index. With
    /// LowerRow == LowerCol that is the diagonal. Otherwise NCollection_Array2 only checks the flat offset
    /// `(I - LowerRow) * ColNumber + (I - LowerCol)`, so the writes land on a shifted diagonal that wraps across rows,
    /// and the first offset outside the storage throws Standard_OutOfRange after the writes so far: reproduced here,
    /// with `Error::Range`.
    pub fn set_diag(&mut self, v: f64) -> Result<()> {
        if self.rows != self.cols {
            return Err(Error::NotSquare);
        }
        let (lr, lc, rows, cols) = (self.lower_row, self.lower_col, self.rows, self.cols);
        let total = (rows * cols) as i64;
        let a = self.as_mut_slice();
        for k in 0..rows {
            let i = lr as i64 + k as i64;
            let flat = k as i64 * cols as i64 + (i - lc as i64);
            if flat < 0 || flat >= total {
                return Err(Error::Range);
            }
            a[flat as usize] = v;
        }
        Ok(())
    }
    /// Transposed(): bounds swap too.
    pub fn transposed(&self) -> Matrix {
        let mut r = Matrix::new(self.lower_col, self.upper_col(), self.lower_row, self.upper_row());
        let (nr, nc) = (self.rows, self.cols);
        let s = self.as_slice();
        let d = r.as_mut_slice();
        for i in 0..nr {
            for j in 0..nc {
                d[j * nr + i] = s[i * nc + j];
            }
        }
        r
    }
    /// Transpose(): square only (math_NotSquare); bounds swap.
    ///
    /// OCCT first rebases the columns to the lower row, then swaps `Array(I, J)` and `Array(J, I)` for J from I to
    /// the *old* upper column. With LowerCol == LowerRow that is a transpose. Otherwise only the flat offset is
    /// checked, so the swaps run over a shifted band (wrapping across rows), and the first offset outside the
    /// storage throws Standard_OutOfRange with the swaps so far done and the column bound already rebased: all
    /// reproduced here, the exception as `Error::Range`.
    pub fn transpose(&mut self) -> Result<()> {
        if self.rows != self.cols {
            return Err(Error::NotSquare);
        }
        let n = self.rows as i64;
        let (lr, lc) = (self.lower_row, self.lower_col);
        let jmax = n - 1 + (lc as i64 - lr as i64);
        self.lower_col = lr;
        let d = self.as_mut_slice();
        for i in 0..n {
            let mut j = i;
            while j <= jmax {
                let (f1, f2) = (i * n + j, j * n + i);
                if f1 < 0 || f1 >= n * n || f2 < 0 || f2 >= n * n {
                    return Err(Error::Range);
                }
                d.swap(f1 as usize, f2 as usize);
                j += 1;
            }
        }
        self.lower_row = lc;
        self.lower_col = lr;
        Ok(())
    }
    /// Multiply(Left, Right): this = left * right, accumulated row by row as `Array(I,J) += left(I,K)*right(K,J)`.
    pub fn set_mul(&mut self, l: &Matrix, r: &Matrix) {
        dim(l.cols == r.rows && self.rows == l.rows && self.cols == r.cols);
        let (n, k_n, m) = (self.rows, l.cols, self.cols);
        let ls = l.as_slice();
        let rs = r.as_slice();
        let d = self.as_mut_slice();
        d.fill(0.0);
        for i in 0..n {
            for k in 0..k_n {
                let lv = ls[i * k_n + k];
                let rrow = &rs[k * m..(k + 1) * m];
                let drow = &mut d[i * m..(i + 1) * m];
                for j in 0..m {
                    drow[j] += lv * rrow[j];
                }
            }
        }
    }
    /// Multiply(Right): this = this * right (dot products, `Som += this(I,J)*right(J,J2)`).
    pub fn multiply_mat(&mut self, r: &Matrix) {
        dim(self.cols == r.rows);
        let tmp = self.clone();
        // OCCT writes into this, whose column count must equal right's for the result to make sense.
        let (n, kk, m) = (self.rows, self.cols, r.cols);
        dim(m == self.cols);
        let ts = tmp.as_slice();
        let rs = r.as_slice();
        let d = self.as_mut_slice();
        for i in 0..n {
            for j2 in 0..m {
                let mut som = 0.0;
                for j in 0..kk {
                    som += ts[i * kk + j] * rs[j * m + j2];
                }
                d[i * m + j2] = som;
            }
        }
    }
    /// Multiplied(Right): left * right with bounds (this rows, right cols).
    pub fn multiplied_mat(&self, r: &Matrix) -> Matrix {
        dim(self.cols == r.rows);
        let mut res = Matrix::with_value(self.lower_row, self.upper_row(), r.lower_col, r.upper_col(), 0.0);
        let (n, kk, m) = (self.rows, self.cols, r.cols);
        let ls = self.as_slice();
        let rs = r.as_slice();
        let d = res.as_mut_slice();
        for i in 0..n {
            for j in 0..kk {
                let lv = ls[i * kk + j];
                for jr in 0..m {
                    d[i * m + jr] += lv * rs[j * m + jr];
                }
            }
        }
        res
    }
    /// TMultiply(Right): this^T * right, bounds (this cols, right cols).
    pub fn t_multiply(&self, r: &Matrix) -> Matrix {
        dim(self.rows == r.rows);
        let mut res = Matrix::new(self.lower_col, self.upper_col(), r.lower_col, r.upper_col());
        let (nr, nc, m) = (self.rows, self.cols, r.cols);
        let ls = self.as_slice();
        let rs = r.as_slice();
        let d = res.as_mut_slice();
        for i in 0..nc {
            for j2 in 0..m {
                let mut som = 0.0;
                for j in 0..nr {
                    som += ls[j * nc + i] * rs[j * m + j2];
                }
                d[i * m + j2] = som;
            }
        }
        res
    }
    /// TMultiply(TLeft, Right): this = tleft^T * right.
    pub fn set_t_mul(&mut self, tl: &Matrix, r: &Matrix) {
        dim(tl.rows == r.rows && self.rows == tl.cols && self.cols == r.cols);
        let (n, m, kk) = (self.rows, self.cols, tl.rows);
        let tc = tl.cols;
        let ts = tl.as_slice();
        let rs = r.as_slice();
        let d = self.as_mut_slice();
        for i in 0..n {
            for j in 0..m {
                let mut som = 0.0;
                for k in 0..kk {
                    som += ts[k * tc + i] * rs[k * m + j];
                }
                d[i * m + j] = som;
            }
        }
    }
    /// SetRow(Row, V)
    pub fn set_row(&mut self, row: i32, v: &Vector) {
        dim(self.col_number() == v.length());
        let p = self.pos(row, self.lower_col);
        let c = self.cols;
        self.as_mut_slice()[p..p + c].copy_from_slice(v.as_slice());
    }
    /// SetCol(Col, V)
    pub fn set_col(&mut self, col: i32, v: &Vector) {
        dim(self.row_number() == v.length());
        let c = self.cols;
        let off = (col - self.lower_col) as usize;
        let d = self.as_mut_slice();
        for (k, &x) in v.as_slice().iter().enumerate() {
            d[k * c + off] = x;
        }
    }
    /// Row(Row): bounds of the columns.
    pub fn row(&self, row: i32) -> Vector {
        let p = self.pos(row, self.lower_col);
        Vector::from_slice(self.lower_col, &self.as_slice()[p..p + self.cols])
    }
    /// Col(Col): bounds of the rows.
    pub fn col(&self, col: i32) -> Vector {
        let mut v = Vector::new(self.lower_row, self.upper_row());
        let off = (col - self.lower_col) as usize;
        for (k, x) in v.as_mut_slice().iter_mut().enumerate() {
            *x = self.as_slice()[k * self.cols + off];
        }
        v
    }
    pub fn swap_row(&mut self, r1: i32, r2: i32) {
        let v1 = self.row(r1);
        let v2 = self.row(r2);
        self.set_row(r1, &v2);
        self.set_row(r2, &v1);
    }
    pub fn swap_col(&mut self, c1: i32, c2: i32) {
        let v1 = self.col(c1);
        let v2 = self.col(c2);
        self.set_col(c1, &v2);
        self.set_col(c2, &v1);
    }
    /// Multiply(Left: Vector, Right: Vector): the outer product, `this(I,J) = left(I) * right(J)` with the vectors
    /// indexed by this matrix's bounds (as OCCT does).
    pub fn set_outer(&mut self, l: &Vector, r: &Vector) {
        dim(self.row_number() == l.length() && self.col_number() == r.length());
        for i in self.lower_row..=self.upper_row() {
            for j in self.lower_col..=self.upper_col() {
                *self.value_mut(i, j) = l[i] * r[j];
            }
        }
    }
    /// Multiplied(Right: Vector): M * v with the bounds of the rows.
    pub fn multiplied_vec(&self, v: &Vector) -> Vector {
        dim(self.col_number() == v.length());
        let mut res = Vector::new(self.lower_row, self.upper_row());
        let c = self.cols;
        let rv = v.as_slice();
        for (i, out) in res.as_mut_slice().iter_mut().enumerate() {
            let row = &self.as_slice()[i * c..(i + 1) * c];
            let mut s = 0.0;
            for j in 0..c {
                s += row[j] * rv[j];
            }
            *out = s;
        }
        res
    }
    /// Determinant(): through math_Gauss; 0 when the decomposition fails.
    pub fn determinant(&self) -> f64 {
        match crate::linalg::Gauss::new(self, 1.0e-20) {
            Ok(g) if g.is_done() => g.determinant().unwrap_or(0.0),
            _ => 0.0,
        }
    }
    /// Invert(): math_NotSquare, or math_SingularMatrix when Gauss fails.
    pub fn invert(&mut self) -> Result<()> {
        if self.rows != self.cols {
            return Err(Error::NotSquare);
        }
        let g = crate::linalg::Gauss::new(self, 1.0e-20)?;
        if !g.is_done() {
            return Err(Error::SingularMatrix);
        }
        let mut inv = self.clone();
        g.invert(&mut inv)?;
        *self = inv;
        Ok(())
    }
    pub fn inverse(&self) -> Result<Matrix> {
        let mut r = self.clone();
        r.invert()?;
        Ok(r)
    }
    /// operator= / Initialized(): copies values, keeps this matrix's bounds.
    pub fn assign(&mut self, o: &Matrix) {
        dim(self.same_dims(o));
        self.as_mut_slice().copy_from_slice(o.as_slice());
    }
}

impl ops::Index<(i32, i32)> for Matrix {
    type Output = f64;
    #[inline(always)]
    fn index(&self, (i, j): (i32, i32)) -> &f64 {
        &self.as_slice()[self.pos(i, j)]
    }
}
impl ops::IndexMut<(i32, i32)> for Matrix {
    #[inline(always)]
    fn index_mut(&mut self, (i, j): (i32, i32)) -> &mut f64 {
        self.value_mut(i, j)
    }
}
impl ops::Mul<&Vector> for &Matrix {
    type Output = Vector;
    fn mul(self, v: &Vector) -> Vector {
        self.multiplied_vec(v)
    }
}
impl ops::Mul<&Matrix> for &Matrix {
    type Output = Matrix;
    fn mul(self, r: &Matrix) -> Matrix {
        self.multiplied_mat(r)
    }
}
impl ops::Mul<f64> for &Matrix {
    type Output = Matrix;
    fn mul(self, s: f64) -> Matrix {
        self.multiplied(s)
    }
}
impl ops::Add<&Matrix> for &Matrix {
    type Output = Matrix;
    fn add(self, r: &Matrix) -> Matrix {
        self.added(r)
    }
}
impl ops::Sub<&Matrix> for &Matrix {
    type Output = Matrix;
    fn sub(self, r: &Matrix) -> Matrix {
        self.subtracted(r)
    }
}
