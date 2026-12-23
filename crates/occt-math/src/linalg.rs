//! Dense linear algebra classes of OCCT 8.0.2 math: math_Gauss (`math_Gauss.cxx`), math_GaussLeastSquare
//! (`math_GaussLeastSquare.cxx`), math_SVD (`math_SVD.cxx`), math_Householder (`math_Householder.cxx`),
//! math_Jacobi (`math_Jacobi.cxx`), math_Crout (`math_Crout.cxx`).

use crate::error::{not_done_if, Error, Result};
use crate::matrix::Matrix;
use crate::recipes;
use crate::vector::{IntegerVector, Vector};

/// math_Gauss: LU decomposition with partial pivoting (math_Recipes LU_Decompose).
#[derive(Clone, Debug)]
pub struct Gauss {
    lu: Matrix,
    index: IntegerVector,
    d: f64,
    done: bool,
}

impl Gauss {
    /// math_Gauss(A, MinPivot): math_NotSquare when A is not square. Decomposition failure (a pivot <= MinPivot)
    /// leaves `is_done()` false.
    #[inline]
    pub fn new(a: &Matrix, min_pivot: f64) -> Result<Gauss> {
        let n = a.row_number();
        if a.row_number() != a.col_number() {
            return Err(Error::NotSquare);
        }
        // LU(1, n, 1, n) = A: a copy rebased to 1.
        let mut lu = a.clone();
        lu.set_lower(1, 1);
        let mut index = IntegerVector::new(1, n);
        let mut d = 0.0;
        let err = recipes::lu_decompose(&mut lu, &mut index, &mut d, min_pivot);
        Ok(Gauss { lu, index, d, done: err == 0 })
    }
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Solve(B, X): X = A^-1 B (X keeps its bounds; same length as B).
    #[inline]
    pub fn solve(&self, b: &Vector, x: &mut Vector) -> Result<()> {
        not_done_if(!self.done)?;
        x.assign(b);
        recipes::lu_solve(&self.lu, &self.index, x);
        Ok(())
    }
    /// Solve(X): in place.
    pub fn solve_in_place(&self, x: &mut Vector) -> Result<()> {
        not_done_if(!self.done)?;
        if x.length() != self.lu.row_number() {
            return Err(Error::Dimension);
        }
        recipes::lu_solve(&self.lu, &self.index, x);
        Ok(())
    }
    pub fn determinant(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        let mut r = self.d;
        let n = self.lu.row_number() as usize;
        let s = self.lu.as_slice();
        for j in 0..n {
            r *= s[j * n + j];
        }
        Ok(r)
    }
    /// Invert(Inv): Inv receives A^-1 at its own bounds.
    pub fn invert(&self, inv: &mut Matrix) -> Result<()> {
        not_done_if(!self.done)?;
        if inv.row_number() != self.lu.row_number() || inv.col_number() != self.lu.col_number() {
            return Err(Error::Dimension);
        }
        let n = self.lu.row_number() as usize;
        let mut column = Vector::new(1, n as i32);
        let (lr, lc) = (inv.lower_row(), inv.lower_col());
        for j in 1..=n as i32 {
            column.init(0.0);
            column[j] = 1.0;
            recipes::lu_solve(&self.lu, &self.index, &mut column);
            for i in 1..=n as i32 {
                inv[(i + lr - 1, j + lc - 1)] = column[i];
            }
        }
        Ok(())
    }
}

/// math_GaussLeastSquare: normal equations A^T A x = A^T b solved by LU.
#[derive(Clone, Debug)]
pub struct GaussLeastSquare {
    lu: Matrix,
    a2: Matrix,
    index: IntegerVector,
    d: f64,
    done: bool,
}

impl GaussLeastSquare {
    pub fn new(a: &Matrix, min_pivot: f64) -> GaussLeastSquare {
        let nc = a.col_number();
        let mut lu = Matrix::new(1, nc, 1, nc);
        let mut a2 = Matrix::new(1, nc, 1, a.row_number());
        a2.assign(&a.transposed());
        lu.set_mul(&a2, a);
        let mut index = IntegerVector::new(1, nc);
        let mut d = 0.0;
        let err = recipes::lu_decompose(&mut lu, &mut index, &mut d, min_pivot);
        GaussLeastSquare { lu, a2, index, d, done: err == 0 }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn solve(&self, b: &Vector, x: &mut Vector) -> Result<()> {
        not_done_if(!self.done)?;
        if b.length() != self.a2.col_number() || x.length() != self.a2.row_number() {
            return Err(Error::Dimension);
        }
        x.set_mat_vec(&self.a2, b);
        recipes::lu_solve(&self.lu, &self.index, x);
        Ok(())
    }
    #[doc(hidden)]
    pub fn d(&self) -> f64 {
        self.d
    }
}

/// [`Gauss::new`]`(a, min_pivot)` and [`Gauss::solve_in_place`]`(x)` in one go. False when a pivot is too small; `x` stays
/// as it was then. Small systems do without a copy of `a` on its way through a [`Matrix`].
pub(crate) fn gauss_solve(a: &Matrix, x: &mut Vector, min_pivot: f64) -> bool {
    fn sized<const N: usize, const NN: usize>(a: &Matrix, x: &mut Vector, min_pivot: f64) -> bool {
        let (mut lu, mut index, mut scales, mut d) = ([0.0; NN], [0; N], [0.0; N], 0.0);
        lu.copy_from_slice(a.as_slice());
        let done = recipes::lu_decompose_slice(&mut lu, N, &mut index, &mut d, &mut scales, min_pivot) == 0;
        if done {
            recipes::lu_solve_slice(&lu, N, &index, x.as_mut_slice());
        }
        done
    }
    match a.row_number() {
        2 => sized::<2, 4>(a, x, min_pivot),
        3 => sized::<3, 9>(a, x, min_pivot),
        _ => Gauss::new(a, min_pivot).and_then(|g| g.solve_in_place(x)).is_ok(),
    }
}

/// [`Svd::new`]`(a)` and [`Svd::solve`]`(b, x, eps)` in one go. False when the decomposition does not converge. One or two
/// equations for two unknowns do without matrices.
pub(crate) fn svd_solve(a: &Matrix, b: &Vector, x: &mut Vector, eps: f64) -> bool {
    let rows = a.row_number() as usize;
    if a.col_number() != 2 || rows > 2 {
        return Svd::new(a).solve(b, x, eps).is_ok();
    }
    let (mut u, mut bb, mut w, mut v, mut scratch) = ([0.0; 4], [0.0; 2], [0.0; 2], [0.0; 4], [0.0; 2]);
    for (i, n) in a.as_slice().iter().enumerate() {
        u[i] = *n;
    }
    for (i, n) in b.as_slice().iter().enumerate() {
        bb[i] = *n;
    }
    if recipes::svd_decompose_slice(&mut u, 2, 2, &mut w, &mut v, &mut scratch) != 0 {
        return false;
    }
    let least = eps * if w[1] > w[0] { w[1] } else { w[0] };
    for x in &mut w {
        if *x < least {
            *x = 0.0;
        }
    }
    recipes::svd_solve_slice(&u, 2, 2, &w, &v, &bb, x.as_mut_slice());
    true
}

/// math_SVD: singular value decomposition (math_Recipes SVD_Decompose) for solving and pseudo-inverses.
#[derive(Clone, Debug)]
pub struct Svd {
    u: Matrix,
    v: Matrix,
    diag: Vector,
    row_a: i32,
    done: bool,
}

impl Svd {
    pub fn new(a: &Matrix) -> Svd {
        let (m, n) = (a.row_number(), a.col_number());
        let mut u = Matrix::with_value(1, m.max(n), 1, n, 0.0);
        let mut v = Matrix::new(1, n, 1, n);
        let mut diag = Vector::new(1, n);
        u.set(1, m, 1, n, a).expect("math_SVD: bounds");
        let err = recipes::svd_decompose(&mut u, &mut diag, &mut v);
        Svd { u, v, diag, row_a: m, done: err == 0 }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// The singular values (not sorted); zeroed by `solve`/`pseudo_inverse` below Eps * max, as in OCCT.
    pub fn diag(&self) -> &Vector {
        &self.diag
    }
    /// Solve(B, X, Eps): sets singular values below Eps * max to 0 (persistently, like OCCT), then solves.
    pub fn solve(&mut self, b: &Vector, x: &mut Vector, eps: f64) -> Result<()> {
        not_done_if(!self.done)?;
        if self.row_a != b.length() || x.length() != self.diag.length() {
            return Err(Error::Dimension);
        }
        let mut bb = Vector::with_value(1, self.u.row_number(), 0.0);
        bb.set(1, b.length(), b)?;
        self.zero_small(eps);
        let (m, n) = (self.u.row_number() as usize, self.u.col_number() as usize);
        recipes::svd_solve_slice(
            self.u.as_slice(),
            m,
            n,
            self.diag.as_slice(),
            self.v.as_slice(),
            bb.as_slice(),
            x.as_mut_slice(),
        );
        Ok(())
    }
    fn zero_small(&mut self, eps: f64) {
        let wmin = eps * self.diag[self.diag.max()];
        for x in self.diag.as_mut_slice() {
            if *x < wmin {
                *x = 0.0;
            }
        }
    }
    /// PseudoInverse(Result, Eps): Result(i, j) with 1-based indices (OCCT writes `Result(i, j)` directly).
    pub fn pseudo_inverse(&mut self, result: &mut Matrix, eps: f64) -> Result<()> {
        not_done_if(!self.done)?;
        self.zero_small(eps);
        let col_a = self.diag.length();
        let (m, n) = (self.u.row_number() as usize, self.u.col_number() as usize);
        let mut vnorme = Vector::new(1, self.u.row_number());
        let mut column = Vector::new(1, col_a);
        for j in 1..=self.row_a {
            vnorme.init(0.0);
            vnorme[j] = 1.0;
            recipes::svd_solve_slice(
                self.u.as_slice(),
                m,
                n,
                self.diag.as_slice(),
                self.v.as_slice(),
                vnorme.as_slice(),
                column.as_mut_slice(),
            );
            for i in 1..=col_a {
                result[(i, j)] = column[i];
            }
        }
        Ok(())
    }
}

/// math_Householder: least squares A X = B by Householder reflections.
#[derive(Clone, Debug)]
pub struct Householder {
    sol: Matrix,
    q: Matrix,
    done: bool,
    lower_a_row: i32,
    lower_a_col: i32,
}

impl Householder {
    /// math_Householder(A, B: Vector, EPS)
    pub fn new_vec(a: &Matrix, b: &Vector, eps: f64) -> Result<Householder> {
        let mut b1 = Matrix::new(1, b.length(), 1, 1);
        b1.set_col(1, b);
        let mut h = Householder {
            sol: Matrix::new(1, a.col_number(), 1, 1),
            q: Matrix::new(1, a.row_number(), 1, a.col_number()),
            done: false,
            lower_a_row: a.lower_row(),
            lower_a_col: a.lower_col(),
        };
        h.perform(a, &b1, eps)?;
        Ok(h)
    }
    /// math_Householder(A, B: Matrix, EPS)
    pub fn new(a: &Matrix, b: &Matrix, eps: f64) -> Result<Householder> {
        let mut h = Householder {
            sol: Matrix::new(1, a.col_number(), 1, b.col_number()),
            q: Matrix::new(1, a.row_number(), a.lower_col(), a.upper_col()),
            done: false,
            lower_a_row: a.lower_row(),
            lower_a_col: a.lower_col(),
        };
        // OCCT gives Q the column bounds of A here but then indexes Q(i, j) from 1: same storage when
        // A.LowerCol() == 1, out of range otherwise. Rebase to 1 so the arithmetic is the same.
        h.q.set_lower_col(1);
        h.perform(a, b, eps)?;
        Ok(h)
    }
    /// math_Householder(A, B, lowerArow, upperArow, lowerAcol, upperAcol, EPS): a sub-block of A.
    #[allow(clippy::too_many_arguments)]
    pub fn new_block(
        a: &Matrix,
        b: &Matrix,
        lower_a_row: i32,
        upper_a_row: i32,
        lower_a_col: i32,
        upper_a_col: i32,
        eps: f64,
    ) -> Result<Householder> {
        let mut h = Householder {
            sol: Matrix::new(1, upper_a_col - lower_a_col + 1, 1, b.col_number()),
            q: Matrix::new(1, upper_a_row - lower_a_row + 1, 1, upper_a_col - lower_a_col + 1),
            done: false,
            lower_a_row,
            lower_a_col,
        };
        h.perform(a, b, eps)?;
        Ok(h)
    }
    fn perform(&mut self, a: &Matrix, b: &Matrix, eps: f64) -> Result<()> {
        let n = self.q.col_number();
        let l = self.q.row_number();
        let m = b.col_number();
        let mut b2 = Matrix::new(1, l, 1, m);
        let lbrow = b.lower_row();
        let (lar, lac) = (self.lower_a_row, self.lower_a_col);
        let q = &mut self.q;
        // OCCT fills Q and B2 before checking the dimensions; the check comes first here since a mismatch would
        // read out of range.
        if l != b.row_number() || n > l {
            return Err(Error::Dimension);
        }
        for i in 1..=l {
            for j in 1..=n {
                q[(i, j)] = a[(i + lar - 1, j + lac - 1)];
            }
            for j in 1..=m {
                b2[(i, j)] = b[(i + lbrow - 1, j)];
            }
        }
        for i in 1..=n {
            let mut h = 0.0;
            for k in i..=l {
                let qki = q[(k, i)];
                h += qki * qki;
            }
            let f = q[(i, i)];
            let g = if f < 1.0e-15 { h.sqrt() } else { -h.sqrt() };
            if g.abs() <= eps {
                self.done = false;
                return Ok(());
            }
            h -= f * g;
            let alfaii = g - f;
            for j in i + 1..=n {
                let mut scale = 0.0;
                for k in i..=l {
                    scale += q[(k, i)] * q[(k, j)];
                }
                let cj = (g * q[(i, j)] - scale) / h;
                q[(i, j)] -= alfaii * cj;
                for k in i + 1..=l {
                    q[(k, j)] += cj * q[(k, i)];
                }
            }
            for j in 1..=m {
                let mut scale = q[(i, i)] * b2[(i, j)];
                for k in i + 1..=l {
                    scale += q[(k, i)] * b2[(k, j)];
                }
                let cj = (g * b2[(i, j)] - scale) / h;
                b2[(i, j)] -= cj * alfaii;
                for k in i + 1..=l {
                    b2[(k, j)] += cj * q[(k, i)];
                }
            }
            q[(i, i)] = g;
        }
        let sol = &mut self.sol;
        for j in 1..=m {
            sol[(n, j)] = b2[(n, j)] / q[(n, n)];
            for i in (1..n).rev() {
                let mut scale = 0.0;
                for k in i + 1..=n {
                    scale += q[(i, k)] * sol[(k, j)];
                }
                sol[(i, j)] = (b2[(i, j)] - scale) / q[(i, i)];
            }
        }
        self.done = true;
        Ok(())
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Value(sol, Index): the Index-th solution column.
    pub fn value(&self, index: i32) -> Result<Vector> {
        not_done_if(!self.done)?;
        if index < 1 || index > self.sol.col_number() {
            return Err(Error::Range);
        }
        Ok(self.sol.col(index))
    }
    pub fn all_values(&self) -> Result<&Matrix> {
        not_done_if(!self.done)?;
        Ok(&self.sol)
    }
}

/// math_Jacobi: eigenvalues and eigenvectors of a symmetric matrix (cyclic Jacobi, math_Recipes Jacobi).
#[derive(Clone, Debug)]
pub struct Jacobi {
    done: bool,
    nb_rotations: i32,
    values: Vector,
    vectors: Matrix,
}

impl Jacobi {
    pub fn new(a: &Matrix) -> Result<Jacobi> {
        let n = a.row_number();
        if a.row_number() != a.col_number() {
            return Err(Error::NotSquare);
        }
        let mut aa = Matrix::new(1, n, 1, n);
        aa.assign(a);
        let mut values = Vector::new(1, n);
        let mut vectors = Matrix::new(1, n, 1, n);
        let mut nrot = 0;
        let err = recipes::jacobi(&mut aa, &mut values, &mut vectors, &mut nrot);
        Ok(Jacobi { done: err == 0, nb_rotations: nrot, values, vectors })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn values(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.values)
    }
    pub fn value(&self, num: i32) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.values[num])
    }
    pub fn vectors(&self) -> Result<&Matrix> {
        not_done_if(!self.done)?;
        Ok(&self.vectors)
    }
    /// Vector(Num, V): the Num-th eigenvector (a column).
    pub fn vector(&self, num: i32) -> Result<Vector> {
        not_done_if(!self.done)?;
        Ok(self.vectors.col(num))
    }
    pub fn nb_rotations(&self) -> i32 {
        self.nb_rotations
    }
}

/// math_Crout: LDL^T of a symmetric matrix and its inverse (lower triangle).
#[derive(Clone, Debug)]
pub struct Crout {
    inv_a: Matrix,
    done: bool,
    det: f64,
}

impl Crout {
    pub fn new(a: &Matrix, min_pivot: f64) -> Result<Crout> {
        let nctl = a.row_number();
        let mut inv_a = Matrix::new(1, nctl, 1, a.col_number());
        let (lowr, lowc) = (a.lower_row(), a.lower_col());
        let mut l = Matrix::new(1, nctl, 1, nctl);
        let mut diag = Vector::new(1, nctl);
        if nctl != a.col_number() {
            return Err(Error::NotSquare);
        }
        let mut det = 1.0;
        for i in 1..=nctl {
            for j in 1..i {
                let mut scale = 0.0;
                for k in 1..j {
                    scale += l[(i, k)] * l[(j, k)] * diag[k];
                }
                l[(i, j)] = (a[(i + lowr - 1, j + lowc - 1)] - scale) / diag[j];
            }
            let mut scale = 0.0;
            for k in 1..i {
                scale += l[(i, k)] * l[(i, k)] * diag[k];
            }
            diag[i] = a[(i + lowr - 1, i + lowc - 1)] - scale;
            det *= diag[i];
            if diag[i].abs() <= min_pivot {
                return Ok(Crout { inv_a, done: false, det });
            }
            l[(i, i)] = 1.0;
        }
        l[(1, 1)] = 1. / l[(1, 1)];
        for i in 2..=nctl {
            for k in 1..i {
                let mut scale = 0.0;
                for j in k..i {
                    scale += l[(i, j)] * l[(j, k)];
                }
                l[(i, k)] = -scale / l[(i, i)];
            }
            l[(i, i)] = 1. / l[(i, i)];
        }
        for j in 1..=nctl {
            let mut scale = l[(j, j)] * l[(j, j)] / diag[j];
            for k in j + 1..=nctl {
                scale += l[(k, j)] * l[(k, j)] / diag[k];
            }
            inv_a[(j, j)] = scale;
            for i in j + 1..=nctl {
                let mut scale = l[(i, j)] * l[(i, i)] / diag[i];
                for k in i + 1..=nctl {
                    scale += l[(k, j)] * l[(k, i)] / diag[k];
                }
                inv_a[(i, j)] = scale;
            }
        }
        Ok(Crout { inv_a, done: true, det })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn solve(&self, b: &Vector, x: &mut Vector) -> Result<()> {
        not_done_if(!self.done)?;
        if b.length() != self.inv_a.row_number() || x.length() != b.length() {
            return Err(Error::Dimension);
        }
        let n = self.inv_a.row_number();
        let (lowb, lowx) = (b.lower(), x.lower());
        let ia = &self.inv_a;
        for i in 1..=n {
            x[i + lowx - 1] = ia[(i, 1)] * b[lowb];
            for j in 2..=i {
                x[i + lowx - 1] += ia[(i, j)] * b[j + lowb - 1];
            }
            for j in i + 1..=n {
                x[i + lowx - 1] += ia[(j, i)] * b[j + lowb - 1];
            }
        }
        Ok(())
    }
    pub fn determinant(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.det)
    }
    /// Inverse(): only the lower triangle is filled, as in OCCT.
    pub fn inverse(&self) -> Result<&Matrix> {
        not_done_if(!self.done)?;
        Ok(&self.inv_a)
    }
}
