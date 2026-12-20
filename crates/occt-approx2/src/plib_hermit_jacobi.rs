//! PLib_HermitJacobi (TKMath/PLib): the Jacobi basis with the Hermite polynomials of the end constraints in front
//! (W(t) = (1 - t^2)^(NivConstr + 1) times the Jacobi polynomials), and PLib::HermiteCoefficients.

use crate::error::{Error, Result};
use crate::plib_jacobi::JacobiPolynomial;
use occt_bspl::plib;
use occt_geom::Shape;
use occt_math::{Gauss, Matrix, Vector};
use std::sync::OnceLock;

const WCOEFF_C0: [f64; 3] = [1.0, 0.0, -1.0];
const WCOEFF_C1: [f64; 5] = [1.0, 0.0, -2.0, 0.0, 1.0];
const WCOEFF_C2: [f64; 7] = [1.0, 0.0, -3.0, 0.0, 3.0, 0.0, -1.0];

/// PLib::HermiteCoefficients(First, Last, FirstOrder, LastOrder, MatrixCoefs): row i of the result holds the
/// coefficients of the Hermite polynomial with the i-th unit constraint. None when OCCT returns false.
pub fn hermite_coefficients(first: f64, last: f64, first_order: i32, last_order: i32) -> Result<Option<Matrix>> {
    let nb_coeff = first_order + last_order + 2;
    let mut t_borne = first;
    let mut iof = 0;
    let mut coeff = Vector::new(1, nb_coeff);
    let mut b = Vector::with_value(1, nb_coeff, 0.0);
    let mut mat = Matrix::with_value(1, nb_coeff, 1, nb_coeff, 0.0);
    if first_order < 0 || last_order < 0 {
        return Ok(None);
    }
    let d1 = first.abs();
    let mut d2 = last.abs();
    if d1 > 100. || d2 > 100. {
        return Ok(None);
    }
    d2 += d1;
    if d2 < 0.01 {
        return Ok(None);
    }
    if (last - first).abs() / d2 < 0.01 {
        return Ok(None);
    }
    let ordre = [first_order + 1, last_order + 1];
    for cote in 0..=1 {
        coeff.init(1.0);
        for pp in 1..=ordre[cote] {
            let ii = pp + iof;
            let mut prod = 1.0;
            for jj in pp..=nb_coeff {
                mat[(ii, jj)] = coeff[jj] * prod;
                coeff[jj] *= (jj - pp) as f64;
                prod *= t_borne;
            }
        }
        t_borne = last;
        iof = ordre[0];
    }
    let resol = Gauss::new(&mat, 1.0e-10)?;
    if !resol.is_done() {
        return Ok(None);
    }
    let mut out = Matrix::new(1, nb_coeff, 1, nb_coeff);
    for ii in 1..=nb_coeff {
        b[ii] = 1.0;
        resol.solve(&b, &mut coeff)?;
        for j in 1..=nb_coeff {
            out[(ii, j)] = coeff[j];
        }
        b[ii] = 0.0;
    }
    Ok(Some(out))
}

/// The Hermite matrix of each constraint level, built once as in OCCT; rows flattened (row i = coefficients of
/// Hermite polynomial i).
fn hermite_matrix(niv: i32) -> &'static [f64] {
    static M: [OnceLock<Vec<f64>>; 3] = [OnceLock::new(), OnceLock::new(), OnceLock::new()];
    let niv = if (0..=2).contains(&niv) { niv } else { 0 };
    M[niv as usize].get_or_init(|| {
        let m = hermite_coefficients(-1., 1., niv, niv).ok().flatten().expect("Hermite matrix on [-1, 1]");
        let n = 2 * niv + 2;
        let mut v = Vec::with_capacity((n * n) as usize);
        for i in 1..=n {
            for j in 1..=n {
                v.push(m[(i, j)]);
            }
        }
        v
    })
}

fn wcoeff(niv: i32) -> &'static [f64] {
    match niv {
        1 => &WCOEFF_C1,
        2 => &WCOEFF_C2,
        _ => &WCOEFF_C0,
    }
}

/// PLib_HermitJacobi
#[derive(Clone, Debug)]
pub struct HermitJacobi {
    jacobi: JacobiPolynomial,
}

impl HermitJacobi {
    /// PLib_HermitJacobi(WorkDegree, ConstraintOrder)
    pub fn new(work_degree: i32, constraint_order: Shape) -> Result<Self> {
        Ok(HermitJacobi { jacobi: JacobiPolynomial::new(work_degree, constraint_order)? })
    }
    pub fn work_degree(&self) -> i32 {
        self.jacobi.work_degree()
    }
    pub fn niv_constr(&self) -> i32 {
        self.jacobi.niv_constr()
    }
    pub fn max_error(&self, dimension: i32, herm_jac: &[f64], new_degree: i32) -> f64 {
        self.jacobi.max_error(dimension, herm_jac, new_degree)
    }
    /// ReduceDegree -> (NewDegree, MaxError)
    pub fn reduce_degree(&self, dimension: i32, max_degree: i32, tol: f64, herm_jac: &[f64]) -> (i32, f64) {
        self.jacobi.reduce_degree(dimension, max_degree, tol, herm_jac)
    }
    pub fn average_error(&self, dimension: i32, herm_jac: &[f64], new_degree: i32) -> f64 {
        self.jacobi.average_error(dimension, herm_jac, new_degree)
    }

    /// ToCoefficients(Dimension, Degree, HermJacCoeff, Coefficients)
    pub fn to_coefficients(&self, dimension: i32, degree: i32, herm_jac: &[f64], coefficients: &mut [f64]) {
        let niv = self.niv_constr();
        let degree_h = 2 * niv + 1;
        let hm = hermite_matrix(niv);
        let ncol = (degree_h + 1) as usize;
        let dim = dimension as usize;
        let mut aux = vec![0.0; ((degree + 1) * dimension) as usize];
        for k in 0..=degree_h as usize {
            let kdim = k * dim;
            for i in 0..=niv as usize {
                let h1 = hm[i * ncol + k];
                let h2 = hm[(i + niv as usize + 1) * ncol + k];
                let i1 = i * dim;
                let i2 = (i + niv as usize + 1) * dim;
                for idim in 0..dim {
                    aux[idim + kdim] += herm_jac[i1 + idim] * h1 + herm_jac[i2 + idim] * h2;
                }
            }
        }
        let kdim = ((degree + 1) * dimension) as usize;
        for k in (degree_h as usize + 1) * dim..kdim {
            aux[k] = herm_jac[k];
        }
        if degree > degree_h {
            self.jacobi.to_coefficients(dimension, degree, &aux, coefficients);
        } else {
            coefficients[..kdim].copy_from_slice(&aux[..kdim]);
        }
    }

    /// D0123(NDeriv, U, BasisValue, BasisD1, BasisD2, BasisD3): each slice holds WorkDegree + 1 values.
    pub fn d0123(&self, n_deriv: i32, u: f64, bv: &mut [f64], b1: &mut [f64], b2: &mut [f64], b3: &mut [f64]) -> Result<()> {
        if !(0..=3).contains(&n_deriv) {
            return Err(Error::OutOfRange("PLib_HermitJacobi::D0123"));
        }
        let niv = self.niv_constr();
        let work_degree = self.work_degree();
        let degree_h = 2 * niv + 1;
        let jac_degree = work_degree - degree_h - 1;
        let hm = hermite_matrix(niv);
        let ncol = (degree_h + 1) as usize;
        let nd = n_deriv as usize;
        let mut wvalues = [0.0f64; 4];
        let mut hv = vec![0.0; (degree_h as usize + 1) * (nd + 1)];
        for i in 0..=degree_h as usize {
            let row = &hm[i * ncol..(i + 1) * ncol];
            if n_deriv == 0 {
                plib::no_derivative_eval_polynomial(u, degree_h, 1, degree_h, row, &mut hv[i * (nd + 1)..]);
            } else {
                plib::eval_polynomial(u, n_deriv, degree_h, 1, row, &mut hv[i * (nd + 1)..(i + 1) * (nd + 1)]);
            }
        }
        let nj = (jac_degree.max(0) + 1) as usize;
        let mut j0 = vec![0.0; nj];
        let mut j1 = vec![0.0; nj];
        let mut j2 = vec![0.0; nj];
        let mut j3 = vec![0.0; nj];
        if jac_degree >= 0 {
            match n_deriv {
                0 => self.jacobi.d0(u, &mut j0),
                1 => self.jacobi.d1(u, &mut j0, &mut j1),
                2 => self.jacobi.d2(u, &mut j0, &mut j1, &mut j2),
                _ => self.jacobi.d3(u, &mut j0, &mut j1, &mut j2, &mut j3),
            }
            let w = wcoeff(niv);
            if n_deriv == 0 {
                plib::no_derivative_eval_polynomial(u, degree_h + 1, 1, degree_h + 1, w, &mut wvalues);
            } else {
                plib::eval_polynomial(u, n_deriv, degree_h + 1, 1, w, &mut wvalues[..nd + 1]);
            }
        }
        let dh = degree_h as usize;
        for i in 0..=dh {
            bv[i] = hv[i * (nd + 1)];
        }
        let w0 = wvalues[0];
        for (j, i) in (dh + 1..=work_degree as usize).enumerate() {
            bv[i] = w0 * j0[j];
        }
        if n_deriv >= 1 {
            let w1 = wvalues[1];
            for i in 0..=dh {
                b1[i] = hv[i * (nd + 1) + 1];
            }
            for (j, i) in (dh + 1..=work_degree as usize).enumerate() {
                b1[i] = w0 * j1[j] + w1 * j0[j];
            }
            if n_deriv >= 2 {
                let w2 = wvalues[2];
                for i in 0..=dh {
                    b2[i] = hv[i * (nd + 1) + 2];
                }
                for (j, i) in (dh + 1..=work_degree as usize).enumerate() {
                    b2[i] = w0 * j2[j] + 2. * w1 * j1[j] + w2 * j0[j];
                }
                if n_deriv == 3 {
                    let w3 = wvalues[3];
                    for i in 0..=dh {
                        b3[i] = hv[i * (nd + 1) + 3];
                    }
                    for (j, i) in (dh + 1..=work_degree as usize).enumerate() {
                        b3[i] = w0 * j3[j] + w3 * j0[j] + 3. * (w1 * j2[j] + w2 * j1[j]);
                    }
                }
            }
        }
        Ok(())
    }
}
