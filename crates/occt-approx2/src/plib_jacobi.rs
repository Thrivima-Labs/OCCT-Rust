//! PLib_JacobiPolynomial (PLib_JacobiPolynomial.cxx, .hxx; tables from PLib_JacobiPolynomial_Data.pxx and
//! PLib_JacobiPolynomial_Coeffs.pxx) and the PLib helpers AdvApprox needs: PLib::JacobiParameters,
//! PLib::NivConstr, PLib::HermiteInterpolate (PLib.cxx).
//!
//! Arrays keep OCCT's flat layouts: Jacobi coefficients are `(degree + 1) * dimension` doubles, coefficient-major
//! (`c[k * dim + d]`); the Gauss weight table is `(nb_gauss / 2 + 1) x (degree + 1)` row-major.

use crate::error::{Error, Result};
use crate::plib_jacobi_data as data;
use occt_geom::Shape;
use occt_math::{Gauss, Matrix, Vector};

const THE_INVALID_VALUE: f64 = -999.0;
const THE_MAX_DEGREE: i32 = 30;

/// PLib::NivConstr: C0 -> 0, C1 -> 1, C2 -> 2, anything else Standard_ConstructionError.
pub fn niv_constr(order: Shape) -> Result<i32> {
    match order {
        Shape::C0 => Ok(0),
        Shape::C1 => Ok(1),
        Shape::C2 => Ok(2),
        _ => Err(Error::Construction("Invalid ConstraintOrder")),
    }
}

/// PLib::ConstraintOrder: 0 -> C0, 1 -> C1, 2 -> C2.
pub fn constraint_order(niv: i32) -> Result<Shape> {
    match niv {
        0 => Ok(Shape::C0),
        1 => Ok(Shape::C1),
        2 => Ok(Shape::C2),
        _ => Err(Error::Construction("Invalid NivConstr")),
    }
}

/// PLib::JacobiParameters(ConstraintOrder, MaxDegree, Code) -> (NbGaussPoints, WorkDegree).
pub fn jacobi_parameters(order: Shape, max_degree: i32, code: i32) -> Result<(i32, i32)> {
    const NDEG8: i32 = 8;
    const NDEG10: i32 = 10;
    const NDEG15: i32 = 15;
    const NDEG20: i32 = 20;
    const NDEG25: i32 = 25;
    const NDEG30: i32 = 30;
    const NDEG40: i32 = 40;
    const NDEG50: i32 = 50;
    const NDEG61: i32 = 61;
    let niv = niv_constr(order)?;
    if max_degree < 2 * niv + 1 {
        return Err(Error::Construction("Invalid MaxDegree"));
    }
    let work_degree = if code >= 1 { max_degree + 9 } else { max_degree + 6 };
    let ipmin = if work_degree < NDEG8 {
        NDEG8
    } else if work_degree < NDEG10 {
        NDEG10
    } else if work_degree < NDEG15 {
        NDEG15
    } else if work_degree < NDEG20 {
        NDEG20
    } else if work_degree < NDEG25 {
        NDEG25
    } else if work_degree < NDEG30 {
        NDEG30
    } else if work_degree < NDEG40 {
        NDEG40
    } else if work_degree < NDEG50 {
        NDEG50
    } else if work_degree < NDEG61 {
        NDEG61
    } else {
        return Err(Error::Construction("Invalid MaxDegree"));
    };
    let iwant = match code {
        -5 => NDEG8,
        -4 => NDEG10,
        -3 => NDEG15,
        -2 => NDEG20,
        -1 => NDEG25,
        1 => NDEG30,
        2 => NDEG40,
        3 => NDEG50,
        4 => NDEG61,
        _ => return Err(Error::Construction("Invalid Code")),
    };
    Ok((ipmin.max(iwant), work_degree))
}

/// PLib::HermiteInterpolate: the polynomial of degree FirstOrder + LastOrder + 1 matching the given derivatives
/// (orders 0..=FirstOrder at `first`, 0..=LastOrder at `last`). `first_constr[(idim - 1) * (first_order + 1) +
/// k]` is derivative k of coordinate idim (OCCT's Array2(1..Dimension, 0..Order)). Coefficients are written
/// coefficient-major (`coefficients[dimension * icol + idim - 1]`). False when the Gauss solve fails.
pub fn hermite_interpolate(
    dimension: i32,
    first_parameter: f64,
    last_parameter: f64,
    first_order: i32,
    last_order: i32,
    first_constr: &[f64],
    last_constr: &[f64],
    coefficients: &mut [f64],
) -> bool {
    const PATTERN: [[f64; 6]; 3] =
        [[1., 1., 1., 1., 1., 1.], [0., 1., 2., 3., 4., 5.], [0., 0., 2., 6., 12., 20.]];
    let n = first_order + last_order + 1;
    let mut a = Matrix::new(0, n, 0, n);
    for irow in 0..=first_order {
        let mut first_val = 1.0;
        for icol in 0..=n {
            a[(irow, icol)] = PATTERN[irow as usize][icol as usize] * first_val;
            if irow <= icol {
                first_val *= first_parameter;
            }
        }
    }
    for irow in 0..=last_order {
        let mut last_val = 1.0;
        for icol in 0..=n {
            a[(irow + first_order + 1, icol)] = PATTERN[irow as usize][icol as usize] * last_val;
            if irow <= icol {
                last_val *= last_parameter;
            }
        }
    }
    let equations = match Gauss::new(&a, 1.0e-20) {
        Ok(g) => g,
        Err(_) => return false,
    };
    let fo = (first_order + 1) as usize;
    let lo = (last_order + 1) as usize;
    for idim in 1..=dimension {
        let mut b = Vector::new(0, n);
        for icol in 0..=first_order {
            b[icol] = first_constr[(idim - 1) as usize * fo + icol as usize];
        }
        for icol in 0..=last_order {
            b[first_order + 1 + icol] = last_constr[(idim - 1) as usize * lo + icol as usize];
        }
        if equations.solve_in_place(&mut b).is_err() {
            return false;
        }
        for icol in 0..=n {
            coefficients[(dimension * icol + idim - 1) as usize] = b[icol];
        }
    }
    true
}

/// PLib_JacobiPolynomial: the orthogonal Jacobi basis AdvApprox approximates in.
#[derive(Clone, Copy, Debug)]
pub struct JacobiPolynomial {
    work_degree: i32,
    niv_constr: i32,
    degree: i32,
}

const GAUSS_COUNTS: [i32; 9] = [8, 10, 15, 20, 25, 30, 40, 50, 61];

impl JacobiPolynomial {
    /// PLib_JacobiPolynomial(WorkDegree, ConstraintOrder)
    pub fn new(work_degree: i32, constraint_order: Shape) -> Result<Self> {
        let niv_constr = niv_constr(constraint_order)?;
        let degree = work_degree - 2 * (niv_constr + 1);
        if degree < 0 {
            return Err(Error::Construction("WorkDegree too small for given ConstraintOrder"));
        }
        if degree > THE_MAX_DEGREE {
            return Err(Error::Construction("Invalid Degree"));
        }
        Ok(JacobiPolynomial { work_degree, niv_constr, degree })
    }
    #[inline]
    pub fn work_degree(&self) -> i32 {
        self.work_degree
    }
    #[inline]
    pub fn niv_constr(&self) -> i32 {
        self.niv_constr
    }
    /// The degree q of the Jacobi part (WorkDegree - 2 * (NivConstr + 1)).
    #[inline]
    pub fn degree(&self) -> i32 {
        self.degree
    }

    /// Points(NbGaussPoints, TabPoints): the positive Gauss points, increasing, `tab[1..=n/2]`; `tab[0]` is 0 for
    /// odd counts, -999 otherwise. The returned vector has n/2 + 1 entries.
    pub fn points(&self, nb_gauss_points: i32) -> Result<Vec<f64>> {
        if !GAUSS_COUNTS.contains(&nb_gauss_points) || nb_gauss_points <= self.degree {
            return Err(Error::Construction("Invalid NbGaussPoints"));
        }
        let mut dec = Vector::new(1, nb_gauss_points);
        occt_math::gauss_points(nb_gauss_points, &mut dec);
        let half = nb_gauss_points / 2;
        let mut tab = vec![0.0; half as usize + 1];
        for i in 1..=half {
            tab[i as usize] = dec[half - i + 1];
        }
        tab[0] = if nb_gauss_points % 2 == 1 { 0. } else { THE_INVALID_VALUE };
        Ok(tab)
    }

    /// Weights(NbGaussPoints, TabWeights): `(n/2 + 1) x (degree + 1)` row-major.
    pub fn weights(&self, nb_gauss_points: i32) -> Vec<f64> {
        let ncol = (self.degree + 1) as usize;
        let half = (nb_gauss_points / 2) as usize;
        let mut w = vec![0.0; (half + 1) * ncol];
        let (db, db0): (&[f64], &[f64]) = match self.niv_constr {
            0 => (&data::WEIGHTS_D_B_C0, &data::WEIGHTS_D_B0_C0),
            1 => (&data::WEIGHTS_D_B_C1, &data::WEIGHTS_D_B0_C1),
            _ => (&data::WEIGHTS_D_B_C2, &data::WEIGHTS_D_B0_C2),
        };
        let min_degree = 2 * (self.niv_constr + 1);
        let mut p: i32 = 0;
        if nb_gauss_points > 8 {
            p += 8 * (8 - min_degree) / 2;
        }
        if nb_gauss_points > 10 {
            p += 10 * (10 - min_degree) / 2;
        }
        if nb_gauss_points > 15 {
            p += ((15 - 1) / 2) * (15 - min_degree);
        }
        if nb_gauss_points > 20 {
            p += 20 * (20 - min_degree) / 2;
        }
        if nb_gauss_points > 25 {
            p += ((25 - 1) / 2) * (25 - min_degree);
        }
        if nb_gauss_points > 30 {
            p += 30 * (30 - min_degree) / 2;
        }
        if nb_gauss_points > 40 {
            p += 40 * (40 - min_degree) / 2;
        }
        if nb_gauss_points > 50 {
            p += 50 * (50 - min_degree) / 2;
        }
        let mut p = p as usize;
        for j in 0..ncol {
            for i in 1..=half {
                w[i * ncol + j] = db[p];
                p += 1;
            }
        }
        if nb_gauss_points % 2 == 1 {
            let mut p0: i32 = 0;
            if nb_gauss_points > 15 {
                p0 += (15 - 1 - min_degree) / 2 + 1;
            }
            if nb_gauss_points > 25 {
                p0 += (25 - 1 - min_degree) / 2 + 1;
            }
            let mut p0 = p0 as usize;
            let mut j = 0;
            while j < ncol {
                w[j] = db0[p0];
                p0 += 1;
                j += 2;
            }
        } else {
            for j in 0..ncol {
                w[j] = THE_INVALID_VALUE;
            }
        }
        w
    }

    /// MaxValue(TabMax): the first `n` maxima of (1 - t^2)^(NivConstr+1) * Ji(t).
    fn max_values(&self) -> &'static [f64] {
        match self.niv_constr {
            0 => &data::MAX_VALUES_D_B_C0,
            1 => &data::MAX_VALUES_D_B_C1,
            _ => &data::MAX_VALUES_D_B_C2,
        }
    }

    /// MaxValue(TabMax) into a slice (TabMax.Lower()..Upper() filled from the table start).
    pub fn max_value(&self, tab: &mut [f64]) {
        let mv = self.max_values();
        tab.copy_from_slice(&mv[..tab.len()]);
    }

    /// MaxError(Dimension, JacCoeff, NewDegree)
    pub fn max_error(&self, dimension: i32, jac: &[f64], new_degree: i32) -> f64 {
        let tab_max = &self.max_values()[..(self.degree + 2) as usize];
        let beg = 2 * (self.niv_constr + 1);
        let cut = beg.max(new_degree + 1);
        let mut err = Vector::with_value(1, dimension, 0.);
        for d in 1..=dimension {
            for k in cut..=self.work_degree {
                let c = jac[(k * dimension + d - 1) as usize];
                let bm = tab_max[(k - beg) as usize];
                err[d] += c.abs() * bm;
            }
        }
        err.norm()
    }

    /// ReduceDegree(Dimension, MaxDegree, Tol, JacCoeff) -> (NewDegree, MaxError)
    pub fn reduce_degree(&self, dimension: i32, max_degree: i32, tol: f64, jac: &[f64]) -> (i32, f64) {
        let idx = 2 * (self.niv_constr + 1) - 1;
        let cut = idx + 1;
        let mut err = Vector::with_value(1, dimension, 0.);
        let tab_max = &self.max_values()[..(self.degree + 2) as usize];
        let mut new_degree = idx;
        let mut max_error = 0.;
        let mut i = self.work_degree;
        while i >= cut {
            let off = i * dimension;
            for d in 1..=dimension {
                err[d] += jac[(off + d - 1) as usize].abs() * tab_max[(i - cut) as usize];
            }
            let e = err.norm();
            if e > tol && i <= max_degree {
                new_degree = i;
                break;
            }
            max_error = e;
            i -= 1;
        }
        if new_degree == idx {
            const EPS: f64 = 1.0e-9;
            new_degree = 0;
            let mut i = idx;
            while i >= 1 {
                let mut bid = 0.;
                let off = i * dimension;
                for d in 1..=dimension {
                    bid += jac[(off + d - 1) as usize].abs();
                }
                if bid > EPS {
                    new_degree = i;
                    break;
                }
                i -= 1;
            }
        }
        (new_degree, max_error)
    }

    /// AverageError(Dimension, JacCoeff, NewDegree)
    pub fn average_error(&self, dimension: i32, jac: &[f64], new_degree: i32) -> f64 {
        let cut = (2 * (self.niv_constr + 1) + 1).max(new_degree + 1);
        let mut avg = 0.;
        for d in 1..=dimension {
            for i in cut..=self.degree {
                let c = jac[(i * dimension + d - 1) as usize];
                avg += c * c;
            }
        }
        (avg / 2.).sqrt()
    }

    /// ToCoefficients(Dimension, Degree, JacCoeff, Coefficients): canonical coefficients from Jacobi ones (both
    /// coefficient-major, starting at index 0 of the slices).
    pub fn to_coefficients(&self, dimension: i32, degree: i32, jac: &[f64], coefficients: &mut [f64]) {
        const MAXM: i32 = THE_MAX_DEGREE + 1;
        let half = degree / 2;
        let ddim = 2 * dimension;
        let tr: &[f64] = match self.niv_constr {
            0 => &data::TRANS_MATRIX_C0,
            1 => &data::TRANS_MATRIX_C1,
            _ => &data::TRANS_MATRIX_C2,
        };
        for i in 0..=half {
            let ip = i * MAXM - (i + 1) * i / 2;
            let co = ddim * i;
            for d in 1..=dimension {
                let mut v = 0.;
                for j in i..=half {
                    v += tr[(ip + j) as usize] * jac[(ddim * j + d - 1) as usize];
                }
                coefficients[(co + d - 1) as usize] = v;
            }
        }
        if degree == 0 {
            return;
        }
        let tr = &tr[(MAXM * (MAXM + 1) / 2) as usize..];
        let half1 = (degree - 1) / 2;
        for i in 0..=half1 {
            let ip = i * MAXM - (i + 1) * i / 2;
            let ib = (2 * i + 1) * dimension;
            let jb = (2 * i + 1) * dimension;
            for d in 1..=dimension {
                let mut v = 0.;
                let mut jj = jb + d - 1;
                for j in i..=half1 {
                    v += tr[(ip + j) as usize] * jac[jj as usize];
                    jj += ddim;
                }
                coefficients[(ib + d - 1) as usize] = v;
            }
        }
    }

    /// D0123(NDeriv, U, ...): the basis values (and derivatives up to `n_deriv`), each `degree + 1` long.
    pub fn d0123(&self, n_deriv: i32, u: f64, bv: &mut [f64], b1: &mut [f64], b2: &mut [f64], b3: &mut [f64]) {
        let hermit_niv = 2 * (self.niv_constr + 1);
        let (tnorm, cofa, cofb, denom) = data::COEFFS[self.niv_constr as usize][self.degree as usize];
        if self.degree == 0 {
            bv[0] = 1.;
            if n_deriv >= 1 {
                b1[0] = 0.;
                if n_deriv >= 2 {
                    b2[0] = 0.;
                    if n_deriv == 3 {
                        b3[0] = 0.;
                    }
                }
            }
        } else {
            bv[0] = 1.;
            let aux = (hermit_niv + 1) as f64;
            bv[1] = aux * u;
            if n_deriv >= 1 {
                b1[0] = 0.;
                b1[1] = aux;
                if n_deriv >= 2 {
                    b2[0] = 0.;
                    b2[1] = 0.;
                    if n_deriv == 3 {
                        b3[0] = 0.;
                        b3[1] = 0.;
                    }
                }
            }
        }
        if self.degree > 1 {
            let deg = self.degree as usize;
            if n_deriv == 0 {
                for i in 2..=deg {
                    bv[i] = (cofa[i] * u * bv[i - 1] + cofb[i] * bv[i - 2]) * denom[i];
                }
            } else {
                for i in 2..=deg {
                    let (a, b, dn) = (cofa[i], cofb[i], denom[i]);
                    bv[i] = (a * u * bv[i - 1] + b * bv[i - 2]) * dn;
                    b1[i] = (a * (u * b1[i - 1] + bv[i - 1]) + b * b1[i - 2]) * dn;
                    if n_deriv >= 2 {
                        b2[i] = (a * (u * b2[i - 1] + 2. * b1[i - 1]) + b * b2[i - 2]) * dn;
                        if n_deriv == 3 {
                            b3[i] = (a * (u * b3[i - 1] + 3. * b2[i - 1]) + b * b3[i - 2]) * dn;
                        }
                    }
                }
            }
        }
        let deg = self.degree as usize;
        if n_deriv == 0 {
            for i in 0..=deg {
                bv[i] *= tnorm[i];
            }
        } else {
            for i in 0..=deg {
                let nv = tnorm[i];
                bv[i] *= nv;
                b1[i] *= nv;
                if n_deriv >= 2 {
                    b2[i] *= nv;
                    if n_deriv >= 3 {
                        b3[i] *= nv;
                    }
                }
            }
        }
    }

    /// D0(U, BasisValue)
    pub fn d0(&self, u: f64, bv: &mut [f64]) {
        let (mut d1, mut d2, mut d3) = ([0.0; 0], [0.0; 0], [0.0; 0]);
        self.d0123(0, u, bv, &mut d1, &mut d2, &mut d3);
    }
    /// D1(U, BasisValue, BasisD1)
    pub fn d1(&self, u: f64, bv: &mut [f64], b1: &mut [f64]) {
        let (mut d2, mut d3) = ([0.0; 0], [0.0; 0]);
        self.d0123(1, u, bv, b1, &mut d2, &mut d3);
    }
    /// D2(U, BasisValue, BasisD1, BasisD2)
    pub fn d2(&self, u: f64, bv: &mut [f64], b1: &mut [f64], b2: &mut [f64]) {
        let mut d3 = [0.0; 0];
        self.d0123(2, u, bv, b1, b2, &mut d3);
    }
    /// D3(U, BasisValue, BasisD1, BasisD2, BasisD3)
    pub fn d3(&self, u: f64, bv: &mut [f64], b1: &mut [f64], b2: &mut [f64], b3: &mut [f64]) {
        self.d0123(3, u, bv, b1, b2, b3);
    }
}
