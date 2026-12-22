//! AppCont (ModelingData/TKGeomBase/AppCont): AppCont_Function, AppCont_ContMatrices (the tables of
//! AppCont_ContMatrices_*.pxx, as the C++ compiler rounds them: tools/gen_tables.cpp writes them) and
//! AppCont_LeastSquare (AppCont_LeastSquare.cxx).
//!
//! Matrices are dense row-major copies (1-based indices mapped to 0-based); every sum is accumulated in OCCT's
//! order.

use occt_approx::app_par_curves::{Constraint, MultiCurve, MultiPoint};
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{integration, Matrix, Vector};

use crate::{Error, Result};

/// AppCont_Function: a parametric multi-line of `nb_pnt()` 3D and `nb_pnt2d()` 2D points.
///
/// `value` and `d1` get slices of length `max(n, 1)` (OCCT's arrays), and may raise (curve evaluation errors).
pub trait AppContFunction {
    /// myNbPnt
    fn nb_pnt(&self) -> i32;
    /// myNbPnt2d
    fn nb_pnt2d(&self) -> i32;
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn value(&self, t: f64, p2d: &mut [Pnt2d], p: &mut [Pnt]) -> Result<bool>;
    fn d1(&self, t: f64, v2d: &mut [Vec2d], v: &mut [Vec3]) -> Result<bool>;
    /// PeriodInformation(theDimIdx): (IsPeriodic, Period); the default is not periodic.
    fn period_information(&self, _dim_idx: i32) -> (bool, f64) {
        (false, 0.0)
    }
}

// ------------------------------------------------------------------------------------------ the tables

static BB: &[u8] = include_bytes!("tables/bb.bin");
static INVM: &[u8] = include_bytes!("tables/invm.bin");
static IBP: &[u8] = include_bytes!("tables/ibp.bin");
static IBT: &[u8] = include_bytes!("tables/ibt.bin");
static VB: &[u8] = include_bytes!("tables/vb.bin");

#[inline]
fn tab(t: &[u8], i: usize) -> f64 {
    let b = &t[i * 8..i * 8 + 8];
    f64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

pub const THE_MAX_CLASSE: i32 = 26;
pub const THE_MAX_MMATRIX_CLASSE: i32 = 24;
pub const THE_MAX_NBPOINTS: i32 = 24;

fn mmatrix_offset(classe: i32) -> usize {
    (2..classe).map(|i| (i * i) as usize).sum()
}
fn ibp_offset(classe: i32) -> usize {
    (1..classe - 2).map(|i| (i * i) as usize).sum()
}
fn ibt_offset(classe: i32) -> usize {
    (1..classe - 4).map(|i| (i * i) as usize).sum()
}

/// AppCont_ContMatrices::MMatrix: the Bernstein mass matrix, classe x classe, row-major.
pub fn m_matrix(classe: i32) -> Result<Vec<f64>> {
    if classe > THE_MAX_MMATRIX_CLASSE {
        return Err(Error::Dimension("MMatrix: classe > 24"));
    }
    let o = mmatrix_offset(classe);
    Ok((0..(classe * classe) as usize).map(|k| tab(BB, o + k)).collect())
}

/// AppCont_ContMatrices::InvMMatrix
pub fn inv_m_matrix(classe: i32) -> Result<Vec<f64>> {
    if classe > THE_MAX_MMATRIX_CLASSE {
        return Err(Error::Dimension("InvMMatrix: classe > 24"));
    }
    let o = mmatrix_offset(classe);
    Ok((0..(classe * classe) as usize).map(|k| tab(INVM, o + k)).collect())
}

/// AppCont_ContMatrices::IBPMatrix: (classe-2) x (classe-2).
pub fn ibp_matrix(classe: i32) -> Result<Vec<f64>> {
    if classe > THE_MAX_CLASSE {
        return Err(Error::Dimension("IBPMatrix: classe > 26"));
    }
    let d = (classe - 2) as usize;
    let o = ibp_offset(classe);
    Ok((0..d * d).map(|k| tab(IBP, o + k)).collect())
}

/// AppCont_ContMatrices::IBTMatrix: (classe-4) x (classe-4).
pub fn ibt_matrix(classe: i32) -> Result<Vec<f64>> {
    if classe > THE_MAX_CLASSE {
        return Err(Error::Dimension("IBTMatrix: classe > 26"));
    }
    let d = (classe - 4) as usize;
    let o = ibt_offset(classe);
    Ok((0..d * d).map(|k| tab(IBT, o + k)).collect())
}

/// AppCont_ContMatrices::VBernstein: classe x nbpoints, row-major.
pub fn v_bernstein(classe: i32, nbpoints: i32) -> Result<Vec<f64>> {
    if classe > THE_MAX_CLASSE {
        return Err(Error::Dimension("VBernstein: classe > 26"));
    }
    if nbpoints > THE_MAX_NBPOINTS {
        return Err(Error::Dimension("VBernstein: nbpoints > 24"));
    }
    let som = (300.0 * (((classe - 1) * classe) as f64 / 2.0 - 1.0)
        + (classe * (nbpoints - 1)) as f64 * nbpoints as f64 / 2.0) as usize;
    Ok((0..(classe * nbpoints) as usize).map(|k| tab(VB, som + k)).collect())
}

// ------------------------------------------------------------------------------------------ least squares

/// AppCont_LeastSquare.
#[derive(Clone, Debug)]
pub struct LeastSquare {
    scu: MultiCurve,
    /// myPoints(1..nbpoints, 1..nbcol), row-major
    points: Vec<f64>,
    /// myPoles(1..deg+1, 1..nbcol), row-major
    poles: Vec<f64>,
    /// myVB(1..deg+1, 1..nbpoints), row-major
    vb: Vec<f64>,
    nbcol: usize,
    degre: i32,
    nbdiscret: i32,
    nb_p: i32,
    nb_p2d: i32,
    done: bool,
}

/// FixSingleBorderPoint: writes fixed border points into `out_p2d` and `out_p`.
#[allow(clippy::too_many_arguments)]
fn fix_single_border_point<F: AppContFunction + ?Sized>(
    ssp: &F,
    nb_p: i32,
    nb_p2d: i32,
    the_u: f64,
    the_u0: f64,
    the_u1: f64,
    out_p2d: &mut [Pnt2d],
    out_p: &mut [Pnt],
) -> Result<()> {
    let max_iter = 15;
    let n3 = nb_p.max(1) as usize;
    let n2 = nb_p2d.max(1) as usize;
    let mut stack_p = [Pnt::default(); 4];
    let mut stack_p2d = [Pnt2d::default(); 4];
    let mut heap_p: Vec<Pnt>;
    let mut heap_p2d: Vec<Pnt2d>;
    let tab_p: &mut [Pnt] = if n3 <= 4 {
        &mut stack_p[..n3]
    } else {
        heap_p = vec![Pnt::default(); n3];
        &mut heap_p
    };
    let tab_p2d: &mut [Pnt2d] = if n2 <= 4 {
        &mut stack_p2d[..n2]
    } else {
        heap_p2d = vec![Pnt2d::default(); n2];
        &mut heap_p2d
    };
    let mult = if (the_u - the_u0) > (the_u1 - the_u) { 1.0 } else { -1.0 };
    let start_param = the_u;
    let mut prev_dist = 1.0;
    let mut curr_dist = 1.0;
    let du = -(the_u1 - the_u0) / 2.0 * mult;
    let eps = occt_bspl::epsilon(1.0);
    let mut dd = du;
    let dec = 0.1;
    for an_iter in 1..max_iter {
        dd *= dec;
        let curr_param = start_param + dd;
        ssp.value(curr_param, tab_p2d, tab_p)?;
        if an_iter > 1 {
            curr_dist = 0.0;
            for j in 0..nb_p as usize {
                curr_dist += tab_p[j].distance(&out_p[j]);
            }
            for j in 0..nb_p2d as usize {
                curr_dist += tab_p2d[j].distance(&out_p2d[j]);
            }
            if an_iter > 2 && curr_dist / prev_dist > 10.0 {
                break;
            }
        }
        out_p[..n3].copy_from_slice(tab_p);
        out_p2d[..n2].copy_from_slice(tab_p2d);
        prev_dist = curr_dist;
        if prev_dist <= eps {
            break;
        }
    }
    Ok(())
}

impl LeastSquare {
    /// AppCont_LeastSquare(SSP, U0, U1, FirstCons, LastCons, Deg, NbPoints)
    pub fn new<F: AppContFunction + ?Sized>(
        ssp: &F,
        u0: f64,
        u1: f64,
        first_cons: Constraint,
        last_cons: Constraint,
        deg: i32,
        my_nb_points: i32,
    ) -> Result<Self> {
        let nb_p = ssp.nb_pnt();
        let nb_p2d = ssp.nb_pnt2d();
        let nbcol = (3 * nb_p + 2 * nb_p2d) as usize;
        let classe = deg + 1;
        let cl1 = deg;
        let cls = classe as usize;
        let np = my_nb_points as usize;
        let mut ls = LeastSquare {
            scu: MultiCurve::new(deg + 1),
            points: vec![0.0; np * nbcol],
            poles: vec![0.0; cls * nbcol],
            vb: Vec::new(),
            nbcol,
            degre: deg,
            nbdiscret: my_nb_points,
            nb_p,
            nb_p2d,
            done: false,
        };
        // B(1..classe, 1..nbcol)
        let mut b = vec![0.0; cls * nbcol];
        let mut bdeb = 1;
        let mut bfin = classe;
        let mut my_first_c = first_cons;
        let mut my_last_c = last_cons;

        let n3 = nb_p.max(1) as usize;
        let n2 = nb_p2d.max(1) as usize;
        let mut tab_p = vec![Pnt::default(); n3];
        let mut tab_p2d = vec![Pnt2d::default(); n2];
        let mut fix_p = vec![Pnt::default(); n3];
        let mut fix_p2d = vec![Pnt2d::default(); n2];
        let mut tab_v = vec![Vec3::default(); n3];
        let mut tab_v2d = vec![Vec2d::default(); n2];

        let mut per_info = vec![(false, 0.0); nbcol];
        for (k, pi) in per_info.iter_mut().enumerate().take((nb_p * 3 + nb_p2d * 2) as usize) {
            *pi = ssp.period_information(k as i32 + 1);
        }

        if my_first_c == Constraint::TangencyPoint {
            let ok = ssp.d1(u0, &mut tab_v2d, &mut tab_v)?;
            if !ok {
                my_first_c = Constraint::PassPoint;
            }
        }
        if my_last_c == Constraint::TangencyPoint {
            let ok = ssp.d1(u1, &mut tab_v2d, &mut tab_v)?;
            if !ok {
                my_last_c = Constraint::PassPoint;
            }
        }

        // Control point parameters (Gauss points).
        let mut gauss_p = Vector::new(1, my_nb_points);
        let mut gauss_w = Vector::new(1, my_nb_points);
        integration::gauss_points(my_nb_points, &mut gauss_p);
        integration::gauss_weights(my_nb_points, &mut gauss_w);
        let mut the_weights = vec![0.0; np + 1];
        let mut my_param = vec![0.0; np + 1];
        let du = 0.5 * (u1 - u0);
        let last_p = my_nb_points;
        for i in 1..=my_nb_points {
            let u = 0.5 * (u1 + u0) + du * gauss_p[i];
            if i <= (my_nb_points + 1) / 2 {
                let k = (last_p - i + 1) as usize;
                my_param[k] = u;
                the_weights[k] = 0.5 * gauss_w[i];
            } else {
                let k = (i - (my_nb_points + 1) / 2) as usize;
                my_param[k] = u;
                the_weights[k] = 0.5 * gauss_w[i];
            }
        }

        // Control points.
        for i in 1..=np {
            let u = my_param[i];
            ssp.value(u, &mut tab_p2d, &mut tab_p)?;
            let row = &mut ls.points[(i - 1) * nbcol..i * nbcol];
            let mut i2 = 0;
            for j in 0..nb_p as usize {
                row[i2] = tab_p[j].x();
                row[i2 + 1] = tab_p[j].y();
                row[i2 + 2] = tab_p[j].z();
                i2 += 3;
            }
            for j in 0..nb_p2d as usize {
                row[i2] = tab_p2d[j].x();
                row[i2 + 1] = tab_p2d[j].y();
                i2 += 2;
            }
        }

        // Fix possible "period jump".
        let max_dim = (3 * nb_p + 2 * nb_p2d) as usize;
        let pt = |pts: &Vec<f64>, i: usize, d: usize| pts[(i - 1) * nbcol + d];
        for d in 0..max_dim {
            let (isp, per) = per_info[d];
            if isp
                && (pt(&ls.points, 1, d) - pt(&ls.points, 2, d)).abs() > per / 2.01
                && (pt(&ls.points, 2, d) - pt(&ls.points, 3, d)).abs() < per / 2.01
            {
                let mult = if pt(&ls.points, 1, d) < pt(&ls.points, 2, d) { 1.0 } else { -1.0 };
                let new_param = pt(&ls.points, 1, d) + mult * per;
                ls.points[d] = new_param;
            }
        }
        for pnt_idx in 1..np {
            for d in 0..max_dim {
                let (isp, per) = per_info[d];
                if isp && (pt(&ls.points, pnt_idx, d) - pt(&ls.points, pnt_idx + 1, d)).abs() > per / 2.01 {
                    let mult = if pt(&ls.points, pnt_idx, d) > pt(&ls.points, pnt_idx + 1, d) { 1.0 } else { -1.0 };
                    let new_param = pt(&ls.points, pnt_idx + 1, d) + mult * per;
                    ls.points[pnt_idx * nbcol + d] = new_param;
                }
            }
        }

        ls.vb = v_bernstein(classe, my_nb_points)?;

        // Centre the right-hand side.
        let mut tmppoints = vec![0.0; nbcol];
        for c in 0..cls {
            tmppoints.iter_mut().for_each(|x| *x = 0.0);
            for i in 0..np {
                let coeff = the_weights[i + 1] * ls.vb[c * np + i];
                for j in 0..nbcol {
                    tmppoints[j] += (ls.points[i * nbcol + j] - ls.points[j]) * coeff;
                }
            }
            for k in 0..nbcol {
                b[c * nbcol + k] += tmppoints[k];
            }
        }

        if my_first_c == Constraint::NoConstraint && my_last_c == Constraint::NoConstraint {
            let inv_m = inv_m_matrix(classe)?;
            for i in 0..cls {
                for j in 0..cls {
                    let ibij = inv_m[i * cls + j];
                    for k in 0..nbcol {
                        ls.poles[i * nbcol + k] += ibij * b[j * nbcol + k];
                    }
                }
            }
        } else {
            let m = m_matrix(classe)?;
            let mm = |i: i32, j: i32| m[((i - 1) as usize) * cls + (j - 1) as usize];

            if my_first_c == Constraint::PassPoint || my_first_c == Constraint::TangencyPoint {
                ssp.value(u0, &mut tab_p2d, &mut tab_p)?;
                fix_single_border_point(ssp, nb_p, nb_p2d, u0, u0, u1, &mut fix_p2d, &mut fix_p)?;
                let mut i2 = 0;
                for k in 0..nb_p as usize {
                    let q = if fix_p[k].distance(&tab_p[k]) > 0.1 { fix_p[k] } else { tab_p[k] };
                    ls.poles[i2] = q.x();
                    ls.poles[i2 + 1] = q.y();
                    ls.poles[i2 + 2] = q.z();
                    i2 += 3;
                }
                for k in 0..nb_p2d as usize {
                    let q = if fix_p2d[k].distance(&tab_p2d[k]) > 0.1 { fix_p2d[k] } else { tab_p2d[k] };
                    ls.poles[i2] = q.x();
                    ls.poles[i2 + 1] = q.y();
                    i2 += 2;
                }
                for d in 0..max_dim {
                    let (isp, per) = per_info[d];
                    if isp && (ls.poles[d] - ls.points[d]).abs() > per / 2.01 {
                        let mult = if ls.poles[d] < ls.points[d] { 1.0 } else { -1.0 };
                        ls.poles[d] += mult * per;
                    }
                }
            }

            let lastrow = (cls - 1) * nbcol;
            if my_last_c == Constraint::PassPoint || my_last_c == Constraint::TangencyPoint {
                ssp.value(u1, &mut tab_p2d, &mut tab_p)?;
                fix_single_border_point(ssp, nb_p, nb_p2d, u1, u0, u1, &mut fix_p2d, &mut fix_p)?;
                let mut i2 = lastrow;
                for k in 0..nb_p as usize {
                    let q = if fix_p[k].distance(&tab_p[k]) > 0.1 { fix_p[k] } else { tab_p[k] };
                    ls.poles[i2] = q.x();
                    ls.poles[i2 + 1] = q.y();
                    ls.poles[i2 + 2] = q.z();
                    i2 += 3;
                }
                for k in 0..nb_p2d as usize {
                    let q = if fix_p2d[k].distance(&tab_p2d[k]) > 0.1 { fix_p2d[k] } else { tab_p2d[k] };
                    ls.poles[i2] = q.x();
                    ls.poles[i2 + 1] = q.y();
                    i2 += 2;
                }
                // OCCT checks only the first two dimensions here (aDimIdx <= 2), whatever the dimension count.
                for d in 0..2usize {
                    let (isp, per) = per_info.get(d).copied().unwrap_or((false, 0.0));
                    if isp && (ls.poles[lastrow + d] - ls.points[(np - 1) * nbcol + d]).abs() > per / 2.01 {
                        let mult = if ls.poles[lastrow + d] < ls.points[(np - 1) * nbcol + d] { 1.0 } else { -1.0 };
                        ls.poles[lastrow + d] += mult * per;
                    }
                }
            }

            for col in 0..nbcol {
                if my_first_c != Constraint::NoConstraint {
                    ls.poles[col] -= ls.points[col];
                }
                if my_last_c != Constraint::NoConstraint {
                    ls.poles[lastrow + col] -= ls.points[col];
                }
            }

            if my_first_c == Constraint::PassPoint {
                bdeb = 2;
                for i in 1..=classe {
                    let coeff = mm(i, 1);
                    let r = (i - 1) as usize * nbcol;
                    for k in 0..nbcol {
                        b[r + k] -= ls.poles[k] * coeff;
                    }
                }
            }
            if my_last_c == Constraint::PassPoint {
                bfin = cl1;
                for i in 1..=classe {
                    let coeff = mm(i, classe);
                    let r = (i - 1) as usize * nbcol;
                    for k in 0..nbcol {
                        b[r + k] -= ls.poles[lastrow + k] * coeff;
                    }
                }
            }
            if my_first_c == Constraint::TangencyPoint {
                bdeb = 3;
                ssp.d1(u0, &mut tab_v2d, &mut tab_v)?;
                let coeff = (u1 - u0) / ls.degre as f64;
                let r2 = nbcol; // row 2
                let mut i2 = 0;
                for k in 0..nb_p as usize {
                    ls.poles[r2 + i2] = ls.poles[i2] + tab_v[k].x() * coeff;
                    ls.poles[r2 + i2 + 1] = ls.poles[i2 + 1] + tab_v[k].y() * coeff;
                    ls.poles[r2 + i2 + 2] = ls.poles[i2 + 2] + tab_v[k].z() * coeff;
                    i2 += 3;
                }
                for k in 0..nb_p2d as usize {
                    ls.poles[r2 + i2] = ls.poles[i2] + tab_v2d[k].x() * coeff;
                    ls.poles[r2 + i2 + 1] = ls.poles[i2 + 1] + tab_v2d[k].y() * coeff;
                    i2 += 2;
                }
                for i in 1..=classe {
                    let coeff = mm(i, 1);
                    let coeff2 = mm(i, 2);
                    let r = (i - 1) as usize * nbcol;
                    for k in 0..nbcol {
                        b[r + k] -= ls.poles[k] * coeff + ls.poles[r2 + k] * coeff2;
                    }
                }
            }
            if my_last_c == Constraint::TangencyPoint {
                bfin = classe - 2;
                ssp.d1(u1, &mut tab_v2d, &mut tab_v)?;
                let coeff = (u1 - u0) / ls.degre as f64;
                let rc1 = (cl1 - 1) as usize * nbcol;
                let mut i2 = 0;
                for k in 0..nb_p as usize {
                    ls.poles[rc1 + i2] = ls.poles[lastrow + i2] - tab_v[k].x() * coeff;
                    ls.poles[rc1 + i2 + 1] = ls.poles[lastrow + i2 + 1] - tab_v[k].y() * coeff;
                    ls.poles[rc1 + i2 + 2] = ls.poles[lastrow + i2 + 2] - tab_v[k].z() * coeff;
                    i2 += 3;
                }
                for k in 0..nb_p2d as usize {
                    ls.poles[rc1 + i2] = ls.poles[lastrow + i2] - tab_v2d[k].x() * coeff;
                    ls.poles[rc1 + i2 + 1] = ls.poles[lastrow + i2 + 1] - tab_v2d[k].y() * coeff;
                    i2 += 2;
                }
                for i in 1..=classe {
                    let coeff = mm(i, classe);
                    let coeff2 = mm(i, cl1);
                    let r = (i - 1) as usize * nbcol;
                    for k in 0..nbcol {
                        b[r + k] -= ls.poles[lastrow + k] * coeff + ls.poles[rc1 + k] * coeff2;
                    }
                }
            }

            if bdeb <= bfin {
                let nr = (bfin - bdeb + 1) as usize;
                // B2(bdeb..bfin, 1..nbcol)
                let mut b2 = vec![0.0; nr * nbcol];
                for i in bdeb..=bfin {
                    let r = (i - bdeb) as usize * nbcol;
                    for j in 1..=classe {
                        let coeff = mm(i, j);
                        let rb = (j - 1) as usize * nbcol;
                        for k in 0..nbcol {
                            b2[r + k] += b[rb + k] * coeff;
                        }
                    }
                }
                // IBP(bdeb..bfin, bdeb..bfin)
                let ibp: Vec<f64> = if bdeb == 2 && bfin == classe - 1 && classe <= 26 {
                    ibp_matrix(classe)?
                } else if bdeb == 3 && bfin == classe - 2 && classe <= 26 {
                    ibt_matrix(classe)?
                } else {
                    let mut mp = Matrix::new(1, classe, bdeb, bfin);
                    for i in 1..=classe {
                        for j in bdeb..=bfin {
                            mp[(i, j)] = mm(i, j);
                        }
                    }
                    let ibp1 = mp.transposed().multiplied_mat(&mp);
                    let inv = ibp1.inverse()?;
                    let mut v = vec![0.0; nr * nr];
                    for i in 0..nr {
                        for j in 0..nr {
                            v[i * nr + j] = inv.value(inv.lower_row() + i as i32, inv.lower_col() + j as i32);
                        }
                    }
                    v
                };
                ls.done = true;
                for i in 0..nr {
                    let rp = (bdeb as usize - 1 + i) * nbcol;
                    for j in 0..nr {
                        let ibpij = ibp[i * nr + j];
                        for k in 0..nbcol {
                            ls.poles[rp + k] += ibpij * b2[j * nbcol + k];
                        }
                    }
                }
            }
        }
        for row in 0..cls {
            for col in 0..nbcol {
                ls.poles[row * nbcol + col] += ls.points[col];
            }
        }
        Ok(ls)
    }

    /// Value(): the Bezier MultiCurve of the poles.
    pub fn value(&mut self) -> &MultiCurve {
        let nbcol = self.nbcol;
        for i in 0..=(self.degre as usize) {
            let mut mpole = MultiPoint::new(self.nb_p, self.nb_p2d);
            let mut j2 = i * nbcol;
            for j in 1..=self.nb_p {
                mpole.set_point(j, [self.poles[j2], self.poles[j2 + 1], self.poles[j2 + 2]]);
                j2 += 3;
            }
            for j in self.nb_p + 1..=self.nb_p + self.nb_p2d {
                mpole.set_point2d(j, [self.poles[j2], self.poles[j2 + 1]]);
                j2 += 2;
            }
            self.scu.poles[i] = mpole;
        }
        &self.scu
    }

    /// Error(F, MaxE3d, MaxE2d)
    pub fn error(&self) -> (f64, f64, f64) {
        let classe = (self.degre + 1) as usize;
        let ncol = self.nbcol;
        let nd = self.nbdiscret as usize;
        let mut my_points = self.points.clone();
        let mut max_e3d = 0.0f64;
        let mut max_e2d = 0.0f64;
        let mut f = 0.0;
        let mut tmppoles = vec![0.0; ncol];
        for c in 0..classe {
            tmppoles.copy_from_slice(&self.poles[c * ncol..(c + 1) * ncol]);
            for i in 0..nd {
                let coeff = self.vb[c * nd + i];
                for j in 0..ncol {
                    my_points[i * ncol + j] -= tmppoles[j] * coeff;
                }
            }
        }
        for i in 0..nd {
            let row = &my_points[i * ncol..(i + 1) * ncol];
            let mut i2 = 0;
            for _ in 0..self.nb_p {
                let (e1, e2, e3) = (row[i2], row[i2 + 1], row[i2 + 2]);
                let err3d = e1 * e1 + e2 * e2 + e3 * e3;
                max_e3d = cmax(max_e3d, err3d);
                f += err3d;
                i2 += 3;
            }
            for _ in 0..self.nb_p2d {
                let (e1, e2) = (row[i2], row[i2 + 1]);
                let err2d = e1 * e1 + e2 * e2;
                max_e2d = cmax(max_e2d, err2d);
                f += err2d;
                i2 += 2;
            }
        }
        (f, max_e3d.sqrt(), max_e2d.sqrt())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
}

/// std::max(a, b): `a < b ? b : a`.
#[inline]
pub fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// std::min(a, b): `b < a ? b : a`.
#[inline]
pub fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
