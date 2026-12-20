//! math_Uzawa (TKMath/math/math_Uzawa.cxx): the closest point to a starting point under linear constraints
//! C.X = S (Nce equalities) and C.X >= S (Nci inequalities). With equalities only it solves directly through
//! (C.C^T)^-1 (math_Crout); otherwise it runs Uzawa's dual iteration.
//!
//! The matrix and vectors are indexed from 1, as OCCT's callers build them (math_Uzawa reads Cont(i, 1) etc.).
//! OCCT's direct branch keeps going when math_Crout fails (Inverse() is then undefined: its Raise_if is compiled
//! out); the port returns `Error::NotDone` there. With more rows than columns OCCT writes past its Errinit array
//! (sized by the columns); the port returns `Error::OutOfRange`.

use crate::error::{Error, Result};
use occt_math::{Crout, Matrix, Vector};

/// math_Uzawa
#[derive(Clone, Debug)]
pub struct Uzawa {
    resul: Vector,
    erruza: Vector,
    errinit: Vector,
    vardua: Vector,
    ctcinv: Matrix,
    nb_iter: i32,
    done: bool,
}

#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

impl Uzawa {
    /// math_Uzawa(Cont, Secont, StartingPoint, EpsLix, EpsLic, NbIterations): equalities only.
    pub fn new(cont: &Matrix, secont: &Vector, start: &Vector, eps_lix: f64, eps_lic: f64, nb_iterations: i32) -> Result<Self> {
        Self::with_inequalities(cont, secont, start, cont.row_number(), 0, eps_lix, eps_lic, nb_iterations)
    }

    /// math_Uzawa(Cont, Secont, StartingPoint, Nce, Nci, EpsLix, EpsLic, NbIterations)
    #[allow(clippy::too_many_arguments)]
    pub fn with_inequalities(cont: &Matrix, secont: &Vector, start: &Vector, nce: i32, nci: i32, eps_lix: f64, eps_lic: f64, nb_iterations: i32) -> Result<Self> {
        let nlig = cont.row_number();
        let ncol = cont.col_number();
        let mut u = Uzawa {
            resul: Vector::new(1, ncol),
            erruza: Vector::new(1, ncol),
            errinit: Vector::new(1, ncol),
            vardua: Vector::new(1, nlig),
            ctcinv: Matrix::new(1, nlig, 1, nlig),
            nb_iter: 0,
            done: false,
        };
        u.perform(cont, secont, start, nce, nci, eps_lix, eps_lic, nb_iterations)?;
        Ok(u)
    }

    #[allow(clippy::too_many_arguments)]
    fn perform(&mut self, cont: &Matrix, secont: &Vector, start: &Vector, nce: i32, nci: i32, eps_lix: f64, eps_lic: f64, nb_iterations: i32) -> Result<()> {
        let coef = 1. / 2.0f64.sqrt();
        let nlig = cont.row_number();
        let ncol = cont.col_number();
        // Standard_DimensionError_Raise_if: compiled out in OCCT's release build, kept here.
        if secont.length() != nlig || nce + nci != nlig {
            return Err(Error::Dimension("math_Uzawa"));
        }
        // OCCT sizes Errinit by the columns but fills it by the rows: more constraints than unknowns write past it.
        if nlig > ncol {
            return Err(Error::OutOfRange("math_Uzawa: more constraint rows than columns (OCCT writes past Errinit)"));
        }
        let (mut xmax, mut err_max) = (0.0, 0.0);
        // Dense 0-based copies (row-major C and its transpose) so the loops below keep their sums in registers;
        // the arithmetic and its order are OCCT's.
        let (nl, nc) = (nlig as usize, ncol as usize);
        let mut c = Vec::with_capacity(nl * nc);
        for i in 1..=nlig {
            for j in 1..=ncol {
                c.push(cont[(i, j)]);
            }
        }
        let mut ct = vec![0.0; nl * nc];
        for i in 0..nl {
            for j in 0..nc {
                ct[j * nl + i] = c[i * nc + j];
            }
        }
        let st: Vec<f64> = (1..=ncol).map(|j| start[j]).collect();
        let mut ei = vec![0.0; nc];
        let mut eu: Vec<f64> = (1..=ncol).map(|j| self.erruza[j]).collect();
        let mut vd = vec![0.0; nl];
        for i in 0..nl {
            let row = &c[i * nc..(i + 1) * nc];
            let mut e = row[0] * st[0] - secont[i as i32 + 1];
            for j in 1..nc {
                e += row[j] * st[j];
            }
            ei[i] = e;
        }
        let store = |me: &mut Self, ei: &[f64], eu: &[f64], vd: &[f64]| {
            for (k, v) in ei.iter().enumerate() {
                me.errinit[k as i32 + 1] = *v;
            }
            for (k, v) in eu.iter().enumerate() {
                me.erruza[k as i32 + 1] = *v;
            }
            for (k, v) in vd.iter().enumerate() {
                me.vardua[k as i32 + 1] = *v;
            }
        };
        // Erruza(i) = -sum_j Cont(j, i) Vardua(j)
        let dual_step = |eu_i: &mut f64, col: &[f64], vd: &[f64]| {
            let mut e = -col[0] * vd[0];
            for j in 1..nl {
                e -= col[j] * vd[j];
            }
            *eu_i = e;
        };
        if nci == 0 {
            self.nb_iter = 1;
            for i in 0..nl {
                let ri = &c[i * nc..(i + 1) * nc];
                for j in 0..=i {
                    let rj = &c[j * nc..(j + 1) * nc];
                    let mut v = ri[0] * rj[0];
                    for k in 1..nc {
                        v += ri[k] * rj[k];
                    }
                    self.ctcinv[(i as i32 + 1, j as i32 + 1)] = v;
                }
            }
            let inv = Crout::new(&self.ctcinv, 1.0e-20)?;
            if !inv.is_done() {
                store(self, &ei, &eu, &vd);
                return Err(Error::NotDone("math_Uzawa: math_Crout failed (Inverse undefined in OCCT)"));
            }
            self.ctcinv = inv.inverse()?.clone();
            for i in 1..=nlig {
                let mut scale = self.ctcinv[(i, 1)] * ei[0];
                for j in 2..=i {
                    scale += self.ctcinv[(i, j)] * ei[j as usize - 1];
                }
                for j in i + 1..=nlig {
                    scale += self.ctcinv[(j, i)] * ei[j as usize - 1];
                }
                vd[i as usize - 1] = scale;
            }
            for i in 0..nc {
                dual_step(&mut eu[i], &ct[i * nl..(i + 1) * nl], &vd);
            }
            store(self, &ei, &eu, &vd);
            self.resul = start.added(&self.erruza);
            self.done = true;
            return Ok(());
        }
        for (i, v) in vd.iter_mut().enumerate() {
            *v = if i < nce as usize { 0.0 } else { 1. };
        }
        let mut normat = 0.0;
        for i in 0..nl {
            let row = &c[i * nc..(i + 1) * nc];
            let mut normli = row[0] * row[0];
            for j in 1..nc {
                normli += row[j] * row[j];
            }
            normat += normli;
        }
        let rho = coef / normat;
        self.nb_iter = 1;
        while self.nb_iter <= nb_iterations {
            for i in 0..nc {
                let xian = eu[i];
                dual_step(&mut eu[i], &ct[i * nl..(i + 1) * nl], &vd);
                if self.nb_iter > 1 {
                    if i == 0 {
                        xmax = (eu[i] - xian).abs();
                    }
                    xmax = cmax(xmax, (eu[i] - xian).abs());
                }
            }
            for i in 0..nl {
                let row = &c[i * nc..(i + 1) * nc];
                let mut err = row[0] * eu[0] + ei[i];
                for j in 1..nc {
                    err += row[j] * eu[j];
                }
                let err1;
                if i < nce as usize {
                    vd[i] += rho * err;
                    err1 = (rho * err).abs();
                } else {
                    let xmuian = vd[i];
                    vd[i] = cmax(0.0, vd[i] + rho * err);
                    err1 = (vd[i] - xmuian).abs();
                }
                if i == 0 {
                    err_max = err1;
                }
                err_max = cmax(err_max, err1);
            }
            if self.nb_iter > 1 && xmax <= eps_lix {
                store(self, &ei, &eu, &vd);
                if err_max > eps_lic {
                    self.done = false;
                    return Ok(());
                }
                self.resul = start.added(&self.erruza);
                self.done = true;
                return Ok(());
            }
            self.nb_iter += 1;
        }
        store(self, &ei, &eu, &vd);
        self.done = false;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    fn check(&self) -> Result<()> {
        if self.done {
            Ok(())
        } else {
            Err(Error::NotDone("math_Uzawa"))
        }
    }
    pub fn value(&self) -> Result<&Vector> {
        self.check()?;
        Ok(&self.resul)
    }
    pub fn initial_error(&self) -> Result<&Vector> {
        self.check()?;
        Ok(&self.errinit)
    }
    /// Duale(V): no Raise_if in OCCT (the dual variables of the last iteration).
    pub fn duale(&self) -> &Vector {
        &self.vardua
    }
    pub fn error(&self) -> Result<&Vector> {
        self.check()?;
        Ok(&self.erruza)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        self.check()?;
        Ok(self.nb_iter)
    }
    /// InverseCont(): (C.C^T)^-1, lower triangle (direct case only).
    pub fn inverse_cont(&self) -> Result<&Matrix> {
        self.check()?;
        Ok(&self.ctcinv)
    }
}
