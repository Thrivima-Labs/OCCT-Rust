//! AdvApprox: approximation of a function by a B-spline through Jacobi polynomials with adaptive cutting.
//!
//! Port of TKG3d/AdvApprox: AdvApprox_EvaluatorFunction.hxx, AdvApprox_Cutting, AdvApprox_DichoCutting.cxx,
//! AdvApprox_PrefCutting.cxx, AdvApprox_PrefAndRec.cxx, AdvApprox_SimpleApprox.cxx, AdvApprox_ApproxAFunction.cxx
//! (+ .lxx).
//!
//! Flat arrays keep OCCT's layouts; comments give the OCCT index each 0-based index stands for.

use crate::error::{Error, Result};
use crate::plib_jacobi::{hermite_interpolate, jacobi_parameters, JacobiPolynomial};
use occt_bspl::{bsplclib, plib};
use occt_convert::comp_polynomial::CompPolynomialToPoles;
use occt_geom::Shape;
use occt_gp::{precision, Pnt, Pnt2d};

/// AdvApprox_EvaluatorFunction: the function to approximate. `result` has `dimension` entries; the return value
/// is OCCT's ErrorCode (0 = fine). An `Err` is an OCCT exception escaping the evaluation.
pub trait EvaluatorFunction {
    fn evaluate(&mut self, dimension: i32, start_end: [f64; 2], parameter: f64, derivative_request: i32, result: &mut [f64]) -> Result<i32>;
}

/// AdvApprox_Cutting: where to cut an interval that is not approximated well enough.
pub trait Cutting {
    /// Value(a, b, cuttingvalue): (whether the cut is allowed, the cut parameter).
    fn value(&self, a: f64, b: f64) -> (bool, f64);
}

/// AdvApprox_DichoCutting: cut in the middle.
#[derive(Clone, Copy, Debug, Default)]
pub struct DichoCutting;

impl Cutting for DichoCutting {
    fn value(&self, a: f64, b: f64) -> (bool, f64) {
        let lgmin = 10. * precision::p_confusion();
        let cuttingvalue = (a + b) / 2.;
        ((b - a).abs() >= 2. * lgmin, cuttingvalue)
    }
}

/// AdvApprox_PrefCutting: cut at the preferred point nearest the middle.
#[derive(Clone, Debug)]
pub struct PrefCutting {
    pnt_of_cutting: Vec<f64>,
}

impl PrefCutting {
    pub fn new(cut_pnts: &[f64]) -> Self {
        PrefCutting { pnt_of_cutting: cut_pnts.to_vec() }
    }
}

impl Cutting for PrefCutting {
    fn value(&self, a: f64, b: f64) -> (bool, f64) {
        let lgmin = 10. * precision::p_confusion();
        let mil = (a + b) / 2.;
        let mut dist = ((a - b) / 2.).abs();
        let mut cut = mil;
        for &p in &self.pnt_of_cutting {
            if (dist - lgmin) > (mil - p).abs() {
                cut = p;
                dist = (mil - p).abs();
            }
        }
        ((cut - a).abs() >= lgmin && (b - cut).abs() >= lgmin, cut)
    }
}

/// AdvApprox_PrefAndRec: a preferred cut near the middle (within the Weight band), else a recommended one.
#[derive(Clone, Debug)]
pub struct PrefAndRec {
    rec_cutting: Vec<f64>,
    pref_cutting: Vec<f64>,
    weight: f64,
}

impl PrefAndRec {
    /// AdvApprox_PrefAndRec(RecomendedCut, PrefferedCut, Weight = 5): Standard_DomainError when Weight <= 1.
    pub fn new(rec_cut: &[f64], pref_cut: &[f64], weight: f64) -> Result<Self> {
        if weight <= 1. {
            return Err(Error::Domain("PrefAndRec : Weight is too small"));
        }
        Ok(PrefAndRec { rec_cutting: rec_cut.to_vec(), pref_cutting: pref_cut.to_vec(), weight })
    }
}

impl Cutting for PrefAndRec {
    fn value(&self, a: f64, b: f64) -> (bool, f64) {
        let lgmin = 10. * precision::p_confusion();
        let mil = (a + b) / 2.;
        let mut isfound = false;
        let mut cut = mil;
        let mut dist = ((a * self.weight + b) / (1. + self.weight) - mil).abs();
        for &p in &self.pref_cutting {
            if dist > (mil - p).abs() {
                cut = p;
                dist = (mil - cut).abs();
                isfound = true;
            }
        }
        if !isfound {
            dist = ((a - b) / 2.).abs();
            for &p in &self.rec_cutting {
                if (dist - lgmin) > (mil - p).abs() {
                    cut = p;
                    dist = (mil - cut).abs();
                }
            }
        }
        ((cut - a).abs() >= lgmin && (b - cut).abs() >= lgmin, cut)
    }
}

/// AdvApprox_SimpleApprox: one polynomial approximation of the function on [First, Last] in the Jacobi basis.
#[derive(Clone, Debug)]
pub struct SimpleApprox {
    total_num_ss: i32,
    total_dimension: i32,
    nb_gauss_points: i32,
    work_degree: i32,
    niv_constr: i32,
    jac_pol: JacobiPolynomial,
    tab_points: Vec<f64>,
    /// (nb_gauss/2 + 1) x (DegreeQ + 1)
    tab_weights: Vec<f64>,
    degree: i32,
    /// Coefficients (0..(WorkDegree+1)*TotalDimension-1): Hermite part then Jacobi part, coefficient-major.
    coeff: Vec<f64>,
    /// FirstConstr(1..TotalDimension, 0..NivConstr), row-major.
    first_constr: Vec<f64>,
    last_constr: Vec<f64>,
    som_tab: Vec<f64>,
    dif_tab: Vec<f64>,
    max_error: Vec<f64>,
    average_error: Vec<f64>,
    done: bool,
}

impl SimpleApprox {
    /// AdvApprox_SimpleApprox(TotalDimension, TotalNumSS, Continuity, WorkDegree, NbGaussPoints, JacobiBase, Func)
    pub fn new(
        total_dimension: i32,
        total_num_ss: i32,
        continuity: Shape,
        work_degree: i32,
        nb_gauss_points: i32,
        jacobi_base: &JacobiPolynomial,
    ) -> Result<Self> {
        let niv_constr = match continuity {
            Shape::C0 => 0,
            Shape::C1 => 1,
            Shape::C2 => 2,
            _ => return Err(Error::Construction("Invalid Continuity")),
        };
        let tab_points = jacobi_base.points(nb_gauss_points)?;
        let tab_weights = jacobi_base.weights(nb_gauss_points);
        let td = total_dimension as usize;
        let nc = (niv_constr + 1) as usize;
        Ok(SimpleApprox {
            total_num_ss,
            total_dimension,
            nb_gauss_points,
            work_degree,
            niv_constr,
            jac_pol: *jacobi_base,
            tab_points,
            tab_weights,
            degree: 0,
            coeff: vec![0.0; (work_degree as usize + 1) * td],
            first_constr: vec![0.0; td * nc],
            last_constr: vec![0.0; td * nc],
            som_tab: vec![0.0; (nb_gauss_points as usize / 2 + 1) * td],
            dif_tab: vec![0.0; (nb_gauss_points as usize / 2 + 1) * td],
            max_error: Vec::new(),
            average_error: Vec::new(),
            done: false,
        })
    }

    /// Perform(LocalDimension, LocalTolerancesArray, First, Last, MaxDegree)
    pub fn perform(
        &mut self,
        local_dimension: &[i32],
        local_tolerances: &[f64],
        first: f64,
        last: f64,
        max_degree: i32,
        evaluator: &mut dyn EvaluatorFunction,
    ) -> Result<()> {
        self.done = false;
        let dimension = self.total_dimension;
        let td = self.total_dimension as usize;
        let niv = self.niv_constr;
        let nc = (niv + 1) as usize;
        let degree_r = 2 * niv + 1;
        let degree_q = self.work_degree - 2 * (niv + 1);
        let first_last = [first, last];
        let mut result = vec![0.0; td];
        let fact = (last - first) / 2.;

        for (param, constr) in [(first, 0), (last, 1)] {
            let mut derive = niv;
            while derive >= 0 {
                let ec = evaluator.evaluate(dimension, first_last, param, derive, &mut result)?;
                if ec != 0 {
                    return Ok(());
                }
                if derive >= 1 {
                    for r in result.iter_mut() {
                        *r *= fact;
                    }
                }
                if derive == 2 {
                    for r in result.iter_mut() {
                        *r *= fact;
                    }
                }
                let tab = if constr == 0 { &mut self.first_constr } else { &mut self.last_constr };
                for idim in 0..td {
                    tab[idim * nc + derive as usize] = result[idim];
                }
                derive -= 1;
            }
        }
        hermite_interpolate(dimension, -1., 1., niv, niv, &self.first_constr, &self.last_constr, &mut self.coeff);

        let mut fti = vec![0.0; td];
        let mut rpti = vec![0.0; td];
        let mut rmti = vec![0.0; td];
        let derive = 0;
        let alin = (last - first) / 2.;
        let blin = (last + first) / 2.;
        let half = self.nb_gauss_points / 2;
        let mut i_idim = td;
        for i in 1..=half as usize {
            let ti = self.tab_points[i];
            let tip = alin * ti + blin;
            let ec = evaluator.evaluate(dimension, first_last, tip, derive, &mut fti)?;
            if ec != 0 {
                return Ok(());
            }
            for idim in 0..td {
                self.som_tab[i_idim] = fti[idim];
                self.dif_tab[i_idim] = fti[idim];
                i_idim += 1;
            }
        }
        i_idim = td;
        for i in 1..=half as usize {
            let mut ti = self.tab_points[i];
            let tin = -alin * ti + blin;
            let ec = evaluator.evaluate(dimension, first_last, tin, derive, &mut fti)?;
            if ec != 0 {
                return Ok(());
            }
            plib::eval_polynomial(ti, derive, degree_r, dimension, &self.coeff, &mut rpti);
            ti = -ti;
            plib::eval_polynomial(ti, derive, degree_r, dimension, &self.coeff, &mut rmti);
            for idim in 0..td {
                self.som_tab[i_idim] = self.som_tab[i_idim] + fti[idim] - rpti[idim] - rmti[idim];
                self.dif_tab[i_idim] = self.dif_tab[i_idim] - fti[idim] - rpti[idim] + rmti[idim];
                i_idim += 1;
            }
        }
        if self.nb_gauss_points % 2 == 1 {
            let ti = self.tab_points[0];
            let tip = blin;
            let ec = evaluator.evaluate(dimension, first_last, tip, derive, &mut fti)?;
            if ec != 0 {
                return Ok(());
            }
            plib::eval_polynomial(ti, derive, degree_r, dimension, &self.coeff, &mut rpti);
            for idim in 0..td {
                self.som_tab[idim] = fti[idim] - rpti[idim];
                self.dif_tab[idim] = fti[idim] - rpti[idim];
            }
        }

        let ncol = (degree_q + 1) as usize;
        let w = |i: usize, k: i32| self.tab_weights[i * ncol + k as usize];
        let mut sum = 0.;
        let mut k = 0;
        while k <= degree_q {
            for idim in 1..=td {
                sum = 0.;
                for i in 1..=half as usize {
                    sum += w(i, k) * self.som_tab[i * td + idim - 1];
                }
                self.coeff[(k + degree_r + 1) as usize * td + idim - 1] = sum;
            }
            k += 2;
        }
        k = 1;
        while k <= degree_q {
            for idim in 1..=td {
                sum = 0.;
                for i in 1..=half as usize {
                    sum += w(i, k) * self.dif_tab[i * td + idim - 1];
                }
                self.coeff[(k + degree_r + 1) as usize * td + idim - 1] = sum;
            }
            k += 2;
        }
        if self.nb_gauss_points % 2 == 1 {
            // OCCT does not reset Sum here: it carries on from the loop above, across dimensions too.
            for idim in 1..=td {
                let mut k = 0;
                while k <= degree_q {
                    sum += w(0, k) * self.som_tab[idim - 1];
                    self.coeff[(k + degree_r + 1) as usize * td + idim - 1] = sum;
                    k += 2;
                }
            }
        }

        let wd1 = (self.work_degree + 1) as usize;
        let mut jac_coeff = vec![0.0; td * wd1];
        let mut new_degree_max = 0;
        let nss = self.total_num_ss as usize;
        self.max_error = vec![0.0; nss];
        self.average_error = vec![0.0; nss];
        let mut rang_ss = 0usize;
        let mut rang_jac = 0usize;
        for numss in 0..nss {
            let dim = local_dimension[numss] as usize;
            let mut rang_coeff = 0usize;
            let mut rang_dim = 0usize;
            for _k in 0..=self.work_degree {
                for idim in 0..dim {
                    jac_coeff[rang_jac + rang_dim + idim] = self.coeff[rang_coeff + rang_ss + idim];
                }
                rang_dim += dim;
                rang_coeff += td;
            }
            let (new_degree, _max_err) =
                self.jac_pol.reduce_degree(dim as i32, max_degree, local_tolerances[numss], &jac_coeff[rang_jac..]);
            if new_degree > new_degree_max {
                new_degree_max = new_degree;
            }
            rang_ss += dim;
            rang_jac += wd1 * dim;
        }
        rang_jac = 0;
        for numss in 0..nss {
            let dim = local_dimension[numss];
            let jac = &jac_coeff[rang_jac..];
            self.max_error[numss] = self.jac_pol.max_error(dim, jac, new_degree_max);
            self.average_error[numss] = self.jac_pol.average_error(dim, jac, new_degree_max);
            rang_jac += wd1 * dim as usize;
        }
        self.degree = new_degree_max;
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn degree(&self) -> i32 {
        self.degree
    }
    /// Coefficients(): (WorkDegree + 1) * TotalDimension values (Hermite then Jacobi coefficients).
    pub fn coefficients(&self) -> &[f64] {
        &self.coeff
    }
    /// FirstConstr(): TotalDimension x (NivConstr + 1), row-major.
    pub fn first_constr(&self) -> &[f64] {
        &self.first_constr
    }
    pub fn last_constr(&self) -> &[f64] {
        &self.last_constr
    }
    pub fn som_tab(&self) -> &[f64] {
        &self.som_tab
    }
    pub fn dif_tab(&self) -> &[f64] {
        &self.dif_tab
    }
    /// MaxError(Index), 1-based.
    pub fn max_error(&self, index: i32) -> f64 {
        self.max_error[(index - 1) as usize]
    }
    /// AverageError(Index), 1-based.
    pub fn average_error(&self, index: i32) -> f64 {
        self.average_error[(index - 1) as usize]
    }
}

/// The raw result of AdvApprox_ApproxAFunction::Approximation.
#[derive(Clone, Debug, Default)]
pub struct ApproximationResult {
    pub num_curves: i32,
    /// NumCoeffPerCurveArray(1..MaxSegments)
    pub num_coeff_per_curve: Vec<i32>,
    /// CoefficientArray(1..MaxSegments * NumMaxCoeffs * TotalDimension)
    pub coefficients: Vec<f64>,
    /// IntervalsArray(1..MaxSegments + 1)
    pub intervals: Vec<f64>,
    /// ErrorMaxArray(1..MaxSegments * TotalNumSS)
    pub error_max: Vec<f64>,
    pub average_error: Vec<f64>,
    pub error_code: i32,
    /// Not in OCCT: how many SimpleApprox::Perform calls the cutting loop made.
    pub nb_perform: i32,
}

/// Determine local continuities (PrepareConvert in AdvApprox_ApproxAFunction.cxx).
fn prepare_convert(
    num_curves: i32,
    max_degree: i32,
    continuity_order: i32,
    num1dss: i32,
    num2dss: i32,
    num3dss: i32,
    num_coeff_per_curve: &[i32],
    coefficients: &[f64],
    polynomial_intervals: &[[f64; 2]],
    true_intervals: &[f64],
    local_tolerance: &[f64],
    error_max: &mut [f64],
    continuity: &mut [i32],
) {
    let dimension = num1dss + 2 * num2dss + 3 * num3dss;
    let nb_space = (num1dss + num2dss + num3dss) as usize;
    let real_degree = (max_degree + 1).max(2 * continuity_order + 2);
    let d = dimension as usize;
    let mut result = vec![0.0; 2 * (continuity_order as usize + 1) * d];
    let mut prec = vec![0.0; nb_space];
    let mut suivant = vec![0.0; nb_space];
    for c in continuity.iter_mut() {
        *c = 0;
    }
    if continuity_order == 0 {
        return;
    }
    let half = (continuity_order as usize + 1) * d;
    for icurve in 1..num_curves {
        let mut is_ci = true;
        let c1 = ((icurve - 1) * dimension * real_degree) as usize;
        let c2 = c1 + (dimension * real_degree) as usize;
        let deg1 = num_coeff_per_curve[(icurve - 1) as usize] - 1;
        {
            let (res1, res2) = result.split_at_mut(half);
            plib::eval_polynomial(
                polynomial_intervals[(icurve - 1) as usize][1],
                continuity_order,
                deg1,
                dimension,
                &coefficients[c1..],
                res1,
            );
            let deg2 = num_coeff_per_curve[icurve as usize] - 1;
            plib::eval_polynomial(polynomial_intervals[icurve as usize][0], continuity_order, deg2, dimension, &coefficients[c2..], res2);
        }
        let mut iordre = 1;
        while iordre <= continuity_order && is_ci {
            let toler = 1.0e-5;
            let pi1 = polynomial_intervals[(icurve - 1) as usize];
            let pi2 = polynomial_intervals[icurve as usize];
            let f1_dividend = pi1[1] - pi1[0];
            let f2_dividend = pi2[1] - pi2[0];
            let f1_divizor = true_intervals[icurve as usize] - true_intervals[(icurve - 1) as usize];
            let f2_divizor = true_intervals[(icurve + 1) as usize] - true_intervals[icurve as usize];
            let facteur1 = if f1_divizor.abs() < toler { 0.0 } else { (f1_dividend / f1_divizor).powf(iordre as f64) };
            let facteur2 = if f2_divizor.abs() < toler { 0.0 } else { (f2_dividend / f2_divizor).powf(iordre as f64) };
            let normal1 = f1_divizor.powf(iordre as f64);
            let normal2 = f2_divizor.powf(iordre as f64);
            let mut idim = 0usize; // 0-based idim - 1
            // Val1[ii] = Res1[iordre * Dimension + ii - 1]
            let mut v1 = (iordre as usize) * d;
            let mut v2 = half + (iordre as usize) * d;
            let mut ii = 1;
            while ii <= num1dss && is_ci {
                let eps = local_tolerance[idim] * 0.01;
                let a = result[v1 + ii as usize - 1] * facteur1;
                let b = result[v2 + ii as usize - 1] * facteur2;
                let diff = (a - b).abs();
                let moy = (a + b).abs();
                if diff > moy * 1.0e-9 {
                    prec[idim] = diff * normal1;
                    suivant[idim] = diff * normal2;
                    if prec[idim] > eps || suivant[idim] > eps {
                        is_ci = false;
                    }
                } else {
                    prec[idim] = 0.;
                    suivant[idim] = 0.;
                }
                ii += 1;
                idim += 1;
            }
            v1 += num1dss as usize;
            v2 += num1dss as usize;
            ii = 1;
            while ii <= num2dss && is_ci {
                let eps = local_tolerance[idim] * 0.01;
                let (x1, y1) = (result[v1] * facteur1, result[v1 + 1] * facteur1);
                let (x2, y2) = (result[v2] * facteur2, result[v2 + 1] * facteur2);
                let diff = (x1 - x2).abs() + (y1 - y2).abs();
                let moy = (x1 + x2).abs() + (y1 + y2).abs();
                if diff > moy * 1.0e-9 {
                    prec[idim] = diff * normal1;
                    suivant[idim] = diff * normal2;
                    if prec[idim] > eps || suivant[idim] > eps {
                        is_ci = false;
                    }
                } else {
                    prec[idim] = 0.;
                    suivant[idim] = 0.;
                }
                ii += 1;
                idim += 1;
                v1 += 2;
                v2 += 2;
            }
            ii = 1;
            while ii <= num3dss && is_ci {
                let eps = local_tolerance[idim] * 0.01;
                let (x1, y1, z1) = (result[v1] * facteur1, result[v1 + 1] * facteur1, result[v1 + 2] * facteur1);
                let (x2, y2, z2) = (result[v2] * facteur2, result[v2 + 1] * facteur2, result[v2 + 2] * facteur2);
                let diff = (x1 - x2).abs() + (y1 - y2).abs() + (z1 - z2).abs();
                let moy = (x1 + x2).abs() + (y1 + y2).abs() + (z1 + z2).abs();
                if diff > moy * 1.0e-9 {
                    prec[idim] = diff * normal1;
                    suivant[idim] = diff * normal2;
                    if prec[idim] > eps || suivant[idim] > eps {
                        is_ci = false;
                    }
                } else {
                    prec[idim] = 0.;
                    suivant[idim] = 0.;
                }
                ii += 1;
                idim += 1;
                v1 += 3;
                v2 += 3;
            }
            if is_ci {
                continuity[icurve as usize] = iordre;
                let index = ((icurve - 1) as usize) * nb_space;
                for k in 0..nb_space {
                    error_max[index + k] += prec[k];
                    error_max[index + k + nb_space] += suivant[k];
                }
            }
            iordre += 1;
        }
    }
}

/// AdvApprox_ApproxAFunction::Approximation (the static cutting loop).
pub fn approximation(
    total_dimension: i32,
    total_num_ss: i32,
    local_dimension: &[i32],
    first: f64,
    last: f64,
    evaluator: &mut dyn EvaluatorFunction,
    cut_tool: &dyn Cutting,
    continuity_order: i32,
    num_max_coeffs: i32,
    max_segments: i32,
    local_tolerances: &[f64],
    code_precis: i32,
) -> Result<ApproximationResult> {
    let ms = max_segments.max(0) as usize;
    let td = total_dimension as usize;
    let nss = total_num_ss as usize;
    let mut r = ApproximationResult {
        num_curves: 0,
        num_coeff_per_curve: vec![0; ms],
        coefficients: vec![0.0; ms * num_max_coeffs as usize * td],
        intervals: vec![0.0; ms + 1],
        error_max: vec![0.0; ms * nss],
        average_error: vec![0.0; ms * nss],
        error_code: 0,
        nb_perform: 0,
    };
    if max_segments < 1 || (last - first).abs() < 1.0e-9 {
        r.error_code = 1;
        return Ok(r);
    }
    let idim: i32 = local_dimension[..nss].iter().sum();
    if idim != total_dimension {
        r.error_code = 1;
        return Ok(r);
    }
    let continuity = match continuity_order {
        0 => Shape::C0,
        1 => Shape::C1,
        2 => Shape::C2,
        _ => return Err(Error::Construction("AdvApprox_ApproxAFunction::Approximation")),
    };
    let (nb_gauss_points, work_degree) = jacobi_parameters(continuity, num_max_coeffs - 1, code_precis)?;
    // TABINT[k] = IntervalsArray(k + 1)
    let tabint = &mut r.intervals;
    tabint[0] = first;
    tabint[1] = last;
    let mut nupil: i32 = 1;
    let mut num_curves: i32 = 0;
    let mut is_cut = false;
    let jacobi_base = JacobiPolynomial::new(work_degree, continuity)?;
    let max_degree = num_max_coeffs - 1;
    let mut approx = SimpleApprox::new(total_dimension, total_num_ss, continuity, work_degree, nb_gauss_points, &jacobi_base)?;
    while nupil - num_curves != 0 {
        approx.perform(
            local_dimension,
            local_tolerances,
            tabint[num_curves as usize],
            tabint[num_curves as usize + 1],
            max_degree,
            evaluator,
        )?;
        r.nb_perform += 1;
        if !approx.is_done() {
            r.error_code = 1;
            r.num_curves = num_curves;
            return Ok(r);
        }
        r.num_coeff_per_curve[num_curves as usize] = 0;
        let mut max_max_err = true;
        for is in 1..=total_num_ss {
            if approx.max_error(is) > local_tolerances[(is - 1) as usize] {
                max_max_err = false;
                break;
            }
        }
        if max_max_err {
            num_curves += 1;
        } else {
            let (large, tmil) = cut_tool.value(tabint[num_curves as usize], tabint[num_curves as usize + 1]);
            if nupil < max_segments && large {
                is_cut = true;
                let ideb = (num_curves + 1) as usize;
                let ilong = nupil - num_curves - 1;
                let mut ii = ilong;
                while ii >= 0 {
                    tabint[ideb + 1 + ii as usize] = tabint[ideb + ii as usize];
                    ii -= 1;
                }
                tabint[ideb] = tmil;
                nupil += 1;
                continue;
            } else {
                num_curves += 1;
            }
        }
        for is in 1..=nss {
            r.error_max[is - 1 + (num_curves as usize - 1) * nss] = approx.max_error(is as i32);
            r.average_error[is - 1 + (num_curves as usize - 1) * nss] = approx.average_error(is as i32);
        }
        let mut the_deg = approx.degree();
        if is_cut && the_deg < 2 * continuity_order + 1 {
            the_deg = 2 * continuity_order + 1;
        }
        r.num_coeff_per_curve[num_curves as usize - 1] = the_deg + 1;
        let mut coefficients = vec![0.0; (the_deg as usize + 1) * td];
        jacobi_base.to_coefficients(total_dimension, the_deg, approx.coefficients(), &mut coefficients);
        let j0 = (num_curves as usize - 1) * td * num_max_coeffs as usize;
        r.coefficients[j0..j0 + coefficients.len()].copy_from_slice(&coefficients);
    }
    r.num_curves = num_curves;
    Ok(r)
}

/// AdvApprox_ApproxAFunction: the B-spline approximation of 1D, 2D and 3D subspaces of a function.
#[derive(Clone, Debug, Default)]
pub struct ApproxAFunction {
    num_sub_spaces: [i32; 3],
    done: bool,
    has_result: bool,
    degree: i32,
    knots: Vec<f64>,
    mults: Vec<i32>,
    /// my1DPoles(1..NbPoles, 1..Num1DSS), row-major.
    poles1d: Vec<f64>,
    poles2d: Vec<Pnt2d>,
    poles3d: Vec<Pnt>,
    max_error: [Vec<f64>; 3],
    average_error: [Vec<f64>; 3],
    /// Not in OCCT: the raw cutting-loop result (cuts, per-piece degrees and errors, Perform count).
    pub trace: ApproximationResult,
}

impl ApproxAFunction {
    /// AdvApprox_ApproxAFunction(Num1DSS, Num2DSS, Num3DSS, OneDTol, TwoDTol, ThreeDTol, First, Last, Continuity,
    /// MaxDeg, MaxSeg, Func): dichotomic cutting.
    pub fn new(
        num1dss: i32,
        num2dss: i32,
        num3dss: i32,
        one_d_tol: &[f64],
        two_d_tol: &[f64],
        three_d_tol: &[f64],
        first: f64,
        last: f64,
        continuity: Shape,
        max_deg: i32,
        max_seg: i32,
        func: &mut dyn EvaluatorFunction,
    ) -> Result<Self> {
        Self::with_cutting(num1dss, num2dss, num3dss, one_d_tol, two_d_tol, three_d_tol, first, last, continuity, max_deg, max_seg, func, &DichoCutting)
    }

    /// The constructor with a CutTool.
    pub fn with_cutting(
        num1dss: i32,
        num2dss: i32,
        num3dss: i32,
        one_d_tol: &[f64],
        two_d_tol: &[f64],
        three_d_tol: &[f64],
        first: f64,
        last: f64,
        continuity: Shape,
        max_deg: i32,
        max_seg: i32,
        func: &mut dyn EvaluatorFunction,
        cut_tool: &dyn Cutting,
    ) -> Result<Self> {
        let mut a = ApproxAFunction::default();
        a.perform(num1dss, num2dss, num3dss, one_d_tol, two_d_tol, three_d_tol, first, last, continuity, max_deg, max_seg, func, cut_tool)?;
        Ok(a)
    }

    fn perform(
        &mut self,
        num1dss: i32,
        num2dss: i32,
        num3dss: i32,
        one_d_tol: &[f64],
        two_d_tol: &[f64],
        three_d_tol: &[f64],
        first: f64,
        last: f64,
        continuity: Shape,
        mut max_degree: i32,
        max_segments: i32,
        func: &mut dyn EvaluatorFunction,
        cut_tool: &dyn Cutting,
    ) -> Result<()> {
        if num1dss < 0 || num2dss < 0 || num3dss < 0 || num1dss + num2dss + num3dss <= 0 || last < first || max_degree < 1 || max_segments < 0 {
            return Err(Error::Construction("AdvApprox_ApproxAFunction"));
        }
        if max_degree > 14 {
            max_degree = 14;
        }
        self.num_sub_spaces = [num1dss, num2dss, num3dss];
        let total_num_ss = num1dss + num2dss + num3dss;
        let total_dimension = num1dss + 2 * num2dss + 3 * num3dss;
        let continuity_order = match continuity {
            Shape::C0 => 0,
            Shape::C1 => 1,
            Shape::C2 => 2,
            _ => return Err(Error::Construction("AdvApprox_ApproxAFunction")),
        };
        let num_max_coeffs = (max_degree + 1).max(2 * continuity_order + 2);
        max_degree = num_max_coeffs - 1;
        let code_precis = 1;
        let approx_start_end = [-1.0e0, 1.0e0];
        let mut local_dimension = Vec::with_capacity(total_num_ss as usize);
        let mut local_tolerances = Vec::with_capacity(total_num_ss as usize);
        for jj in 0..num1dss as usize {
            local_tolerances.push(one_d_tol[jj]);
            local_dimension.push(1);
        }
        for jj in 0..num2dss as usize {
            local_tolerances.push(two_d_tol[jj]);
            local_dimension.push(2);
        }
        for jj in 0..num3dss as usize {
            local_tolerances.push(three_d_tol[jj]);
            local_dimension.push(3);
        }
        let mut r = approximation(
            total_dimension,
            total_num_ss,
            &local_dimension,
            first,
            last,
            func,
            cut_tool,
            continuity_order,
            num_max_coeffs,
            max_segments,
            &local_tolerances,
            code_precis,
        )?;
        let error_code = r.error_code;
        if error_code == 0 || error_code == -1 {
            let nc = r.num_curves as usize;
            let mut tab_continuity = vec![0i32; nc];
            let mut polynomial_intervals = vec![[0.0; 2]; nc];
            for ii in 0..nc {
                r.num_coeff_per_curve[ii] = r.num_coeff_per_curve[ii].max(2);
                polynomial_intervals[ii] = approx_start_end;
            }
            let nss = total_num_ss as usize;
            prepare_convert(
                r.num_curves,
                max_degree,
                continuity_order,
                num1dss,
                num2dss,
                num3dss,
                &r.num_coeff_per_curve,
                &r.coefficients,
                &polynomial_intervals,
                &r.intervals,
                &local_tolerances,
                &mut r.error_max,
                &mut tab_continuity,
            );
            let conv = CompPolynomialToPoles::with_continuities(
                r.num_curves,
                total_dimension,
                max_degree,
                &tab_continuity,
                &r.num_coeff_per_curve,
                &r.coefficients,
                &polynomial_intervals,
                &r.intervals,
            );
            let conv = match conv {
                Ok(c) => Some(c),
                Err(occt_geom::Error::Construction(m)) => return Err(Error::Construction(m)),
                Err(_) => None,
            };
            if let Some(conv) = conv {
                let td = total_dimension as usize;
                let np = conv.nb_poles() as usize;
                let pole = |ii: usize, k: usize| conv.poles[ii * td + k];
                self.knots = conv.knots.clone();
                self.mults = conv.mults.clone();
                self.degree = conv.degree;
                let mut index = 0usize;
                let err_max = |jj: usize, base: usize| {
                    let mut ev = 0.0f64;
                    for ii in 0..nc {
                        let a = r.error_max[ii * nss + base + jj];
                        ev = if a < ev { ev } else { a };
                    }
                    ev
                };
                let err_avg = |jj: usize, base: usize| {
                    let mut ev = 0.0;
                    for ii in 0..nc {
                        ev += r.average_error[ii * nss + base + jj];
                    }
                    ev / nc as f64
                };
                if num1dss > 0 {
                    let n1 = num1dss as usize;
                    self.poles1d = vec![0.0; np * n1];
                    for ii in 0..np {
                        for jj in 0..n1 {
                            self.poles1d[ii * n1 + jj] = pole(ii, jj);
                        }
                    }
                    self.max_error[0] = (0..n1).map(|jj| err_max(jj, 0)).collect();
                    self.average_error[0] = (0..n1).map(|jj| err_avg(jj, 0)).collect();
                    index += n1;
                }
                let mut dim_index = index;
                if num2dss > 0 {
                    let n2 = num2dss as usize;
                    self.poles2d = Vec::with_capacity(np * n2);
                    for ii in 0..np {
                        for jj in 0..n2 {
                            let li = index + jj * 2;
                            self.poles2d.push(Pnt2d::new(pole(ii, li), pole(ii, li + 1)));
                        }
                    }
                    self.max_error[1] = (0..n2).map(|jj| err_max(jj, index)).collect();
                    self.average_error[1] = (0..n2).map(|jj| err_avg(jj, index)).collect();
                    index += n2;
                    dim_index = index + n2;
                }
                if num3dss > 0 {
                    let n3 = num3dss as usize;
                    self.poles3d = Vec::with_capacity(np * n3);
                    for ii in 0..np {
                        for jj in 0..n3 {
                            let li = dim_index + jj * 3;
                            self.poles3d.push(Pnt::new(pole(ii, li), pole(ii, li + 1), pole(ii, li + 2)));
                        }
                    }
                    self.max_error[2] = (0..n3).map(|jj| err_max(jj, index)).collect();
                    self.average_error[2] = (0..n3).map(|jj| err_avg(jj, index)).collect();
                }
                if error_code == 0 {
                    self.done = true;
                    self.has_result = true;
                } else {
                    self.has_result = true;
                }
            }
        }
        self.trace = r;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn has_result(&self) -> bool {
        self.has_result
    }
    pub fn degree(&self) -> i32 {
        self.degree
    }
    pub fn nb_knots(&self) -> i32 {
        self.knots.len() as i32
    }
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }
    pub fn multiplicities(&self) -> &[i32] {
        &self.mults
    }
    /// NumSubSpaces(Dimension): Standard_ConstructionError outside 1..=3.
    pub fn num_sub_spaces(&self, dimension: i32) -> Result<i32> {
        if !(1..=3).contains(&dimension) {
            return Err(Error::Construction("AdvApprox_ApproxAFunction::NumSubSpaces"));
        }
        Ok(self.num_sub_spaces[(dimension - 1) as usize])
    }
    /// NbPoles(): 0 without a result.
    pub fn nb_poles(&self) -> i32 {
        if self.done || self.has_result {
            bsplclib::nb_poles(self.degree, false, &self.mults)
        } else {
            0
        }
    }
    /// Poles1d(Index): the poles of 1D subspace `index` (1-based).
    pub fn poles1d(&self, index: i32) -> Vec<f64> {
        let n1 = self.num_sub_spaces[0] as usize;
        let np = self.poles1d.len().checked_div(n1).unwrap_or(0);
        (0..np).map(|ii| self.poles1d[ii * n1 + (index - 1) as usize]).collect()
    }
    /// Poles2d(Index)
    pub fn poles2d(&self, index: i32) -> Vec<Pnt2d> {
        let n2 = self.num_sub_spaces[1] as usize;
        let np = self.poles2d.len().checked_div(n2).unwrap_or(0);
        (0..np).map(|ii| self.poles2d[ii * n2 + (index - 1) as usize]).collect()
    }
    /// Poles(Index): 3D poles.
    pub fn poles(&self, index: i32) -> Vec<Pnt> {
        let n3 = self.num_sub_spaces[2] as usize;
        let np = self.poles3d.len().checked_div(n3).unwrap_or(0);
        (0..np).map(|ii| self.poles3d[ii * n3 + (index - 1) as usize]).collect()
    }
    /// MaxError(D): Standard_OutOfRange outside 1..=3; empty when that dimension has no subspace.
    pub fn max_error_all(&self, d: i32) -> Result<&[f64]> {
        if d <= 0 || d > 3 {
            return Err(Error::OutOfRange("AdvApprox_ApproxAFunction::MaxError"));
        }
        Ok(&self.max_error[(d - 1) as usize])
    }
    /// MaxError(D, Index)
    pub fn max_error(&self, d: i32, index: i32) -> Result<f64> {
        let e = self.max_error_all(d)?;
        e.get((index - 1) as usize).copied().ok_or(Error::OutOfRange("AdvApprox_ApproxAFunction::MaxError"))
    }
    /// AverageError(D)
    pub fn average_error_all(&self, d: i32) -> Result<&[f64]> {
        if d <= 0 || d > 3 {
            return Err(Error::OutOfRange("AdvApprox_ApproxAFunction::AverageError"));
        }
        Ok(&self.average_error[(d - 1) as usize])
    }
    /// AverageError(D, Index)
    pub fn average_error(&self, d: i32, index: i32) -> Result<f64> {
        let e = self.average_error_all(d)?;
        e.get((index - 1) as usize).copied().ok_or(Error::OutOfRange("AdvApprox_ApproxAFunction::AverageError"))
    }
}
