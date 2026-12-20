//! ApproxInt_KnotTools (TKGeomAlgo/ApproxInt/ApproxInt_KnotTools.cxx): the knot indices of a walking line
//! (discrete curvature, its extrema and monotone stretches, then filtering by point counts), and the choice of the
//! parametrization (DefineParType).
//!
//! Index conventions follow OCCT: NCollection_Sequence is 1-based (`seq_get`), the knot array (a
//! NCollection_DynamicArray) is 0-based, the curvature array runs over the parameters' bounds.

use crate::multi_line::MultiLine;
use crate::plib::eval_lagrange;
use crate::wl_approx::parameters;
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::line_tool::MultiLineTool;
use occt_gp::precision;
use occt_intss::intpatch::wline::WLine;
use occt_math::Vector;

/// aSinCoeff^2 = (3. - sqrt(5.)) / 8.
const SIN_COEFF2: f64 = 0.09549150281252627;
const MAX_PNT_COEFF: i32 = 15;

/// A real array with OCCT bounds (NCollection_Array1<double>).
#[derive(Clone, Debug)]
pub struct Bounded {
    pub lower: i32,
    pub v: Vec<f64>,
}

impl Bounded {
    pub fn new(lower: i32, upper: i32) -> Self {
        Bounded { lower, v: vec![0.0; (upper - lower + 1).max(0) as usize] }
    }
    #[inline]
    pub fn upper(&self) -> i32 {
        self.lower + self.v.len() as i32 - 1
    }
    #[inline]
    pub fn len(&self) -> i32 {
        self.v.len() as i32
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.v.is_empty()
    }
}

impl std::ops::Index<i32> for Bounded {
    type Output = f64;
    #[inline]
    fn index(&self, i: i32) -> &f64 {
        &self.v[(i - self.lower) as usize]
    }
}
impl std::ops::IndexMut<i32> for Bounded {
    #[inline]
    fn index_mut(&mut self, i: i32) -> &mut f64 {
        &mut self.v[(i - self.lower) as usize]
    }
}

#[inline]
fn seq(s: &[i32], i: i32) -> i32 {
    s[(i - 1) as usize]
}

/// EvalCurv: curvature |V1^V2| / |V1|^3 of a dim-dimensional curve from its first and second derivatives.
fn eval_curv(dim: usize, v1: &[f64], v2: &[f64]) -> f64 {
    let mut mp = 0.0;
    for i in 1..dim {
        for j in 0..i {
            let p = v1[i] * v2[j] - v1[j] * v2[i];
            mp += p * p;
        }
    }
    let mut q = 0.0;
    for &v in v1.iter().take(dim) {
        q += v * v;
    }
    if q < 1.0 / precision::infinite() {
        return precision::infinite();
    }
    q = q.min(precision::infinite());
    let q2 = q * q;
    (mp / (q * q2)).sqrt()
}

/// BuildCurvature(theCoords, theDim, thePars, theCurv, theMaxCurv). `res` is OCCT's `Res[21]` stack buffer: it
/// survives between the Lagrange evaluations of one call, so an evaluation that fails (two equal parameters)
/// leaves the previous values in it. OCCT's buffer starts uninitialised; here it starts at zero (only reached
/// when the very first evaluation fails, which the goldens exclude).
pub fn build_curvature(coords: &[f64], dim: usize, pars: &Bounded, curv: &mut Bounded) -> f64 {
    let mut val = [0.0f64; 21];
    let mut par = [0.0f64; 3];
    let mut res = [0.0f64; 21];
    let mut max_curv = 0.0;
    if curv.len() < 3 {
        curv.v.iter_mut().for_each(|x| *x = 0.0);
        return max_curv;
    }
    let lower = curv.lower;
    let fill = |i: i32, shift: i32, val: &mut [f64; 21], par: &mut [f64; 3]| {
        for j in 0..3 {
            let k = i + j - shift;
            let ic = ((k - lower) as usize) * dim;
            let l = dim * j as usize;
            val[l..l + dim].copy_from_slice(&coords[ic..ic + dim]);
            par[j as usize] = pars[k];
        }
    };
    let i = curv.lower;
    fill(i, 0, &mut val, &mut par);
    eval_lagrange(par[0], 2, 2, dim, &val, &par, &mut res);
    curv[i] = eval_curv(dim, &res[dim..], &res[2 * dim..]);
    if curv[i] > max_curv {
        max_curv = curv[i];
    }
    for i in curv.lower + 1..curv.upper() {
        fill(i, 1, &mut val, &mut par);
        eval_lagrange(par[1], 2, 2, dim, &val, &par, &mut res);
        curv[i] = eval_curv(dim, &res[dim..], &res[2 * dim..]);
        if curv[i] > max_curv {
            max_curv = curv[i];
        }
    }
    let i = curv.upper();
    fill(i, 2, &mut val, &mut par);
    eval_lagrange(par[2], 2, 2, dim, &val, &par, &mut res);
    curv[i] = eval_curv(dim, &res[dim..], &res[2 * dim..]);
    if curv[i] > max_curv {
        max_curv = curv[i];
    }
    max_curv
}

/// The squared sine test of the turn at `icm` between `ici` and `ici1` (coordinate offsets).
fn sharp_turn(coords: &[f64], dim: usize, ici: usize, ici1: usize, icm: usize) -> bool {
    let mut v1 = [0.0f64; 7];
    let mut v2 = [0.0f64; 7];
    let (mut mp, mut m1, mut m2) = (0.0, 0.0, 0.0);
    for k in 0..dim {
        v1[k] = coords[icm + k] - coords[ici + k];
        m1 += v1[k] * v1[k];
        v2[k] = coords[ici1 + k] - coords[icm + k];
        m2 += v2[k] * v2[k];
    }
    for k in 1..dim {
        for l in 0..k {
            let p = v1[k] * v2[l] - v1[l] * v2[k];
            mp += p * p;
        }
    }
    mp > SIN_COEFF2 * m1 * m2
}

/// InsKnotBefI(theI, theCurv, theCoords, theDim, theInds, ChkCurv)
pub fn ins_knot_bef_i(the_i: i32, curv: &Bounded, coords: &[f64], dim: usize, inds: &mut Vec<i32>, chk_curv: bool) -> bool {
    let an_ind1 = seq(inds, the_i);
    let an_ind = seq(inds, the_i - 1);
    if an_ind1 - an_ind == 1 {
        return false;
    }
    let c = 0.5 * (curv[an_ind] + curv[an_ind1]);
    let limit = 3.0;
    let mut mid;
    for j in an_ind + 1..an_ind1 {
        mid = 0;
        if curv[j] > precision::confusion()
            && curv[an_ind] > precision::confusion()
            && (curv[j] / curv[an_ind] > limit || curv[j] / curv[an_ind] < 1.0 / limit)
        {
            mid = j;
            inds.insert((the_i - 1) as usize, mid);
            return true;
        }
        let (ac, ac1) = (curv[j - 1], curv[j]);
        if (c >= ac && c <= ac1) || (c >= ac1 && c <= ac) {
            if (c - ac).abs() < (c - ac1).abs() {
                mid = j - 1;
            } else {
                mid = j;
            }
        }
        if mid == an_ind {
            mid += 1;
        }
        if mid == an_ind1 {
            mid -= 1;
        }
        if mid > 0 {
            if chk_curv {
                let ici = ((an_ind - curv.lower) as usize) * dim;
                let ici1 = ((an_ind1 - curv.lower) as usize) * dim;
                let icm = ((mid - curv.lower) as usize) * dim;
                if sharp_turn(coords, dim, ici, ici1, icm) {
                    inds.insert((the_i - 1) as usize, mid);
                    return true;
                }
            } else {
                inds.insert((the_i - 1) as usize, mid);
                return true;
            }
        }
    }
    false
}

/// ComputeKnotInds(theCoords, theDim, thePars, theInds): the draft knot indices (a 1-based sequence as a Vec).
pub fn compute_knot_inds(coords: &[f64], dim: usize, pars: &Bounded) -> Vec<i32> {
    let mut inds: Vec<i32> = Vec::new();
    let mut feature: Vec<i32> = Vec::new();
    let mut curv = Bounded::new(pars.lower, pars.upper());
    let max_curv = build_curvature(coords, dim, pars, &mut curv);

    inds.push(curv.lower);
    if max_curv <= precision::confusion() {
        inds.push(curv.upper());
        return inds;
    }

    let (eps, eps1) = (1.0e-9, 1.0e3 * 1.0e-9);
    for i in curv.lower + 1..curv.upper() {
        let d1 = curv[i] - curv[i - 1];
        let d2 = curv[i] - curv[i + 1];
        let (ad1, ad2) = (d1.abs(), d2.abs());
        if (d1 * d2 > 0. && ad1 > eps && ad2 > eps || (ad1 < eps && ad2 > eps1) || (ad1 > eps1 && ad2 < eps))
            && i != *inds.last().unwrap()
        {
            inds.push(i);
            feature.push(i);
        }
    }
    if curv.upper() != *inds.last().unwrap() {
        inds.push(curv.upper());
    }

    // III: knots in monotone intervals of curvature.
    let mut i = 1;
    let max_knots = (curv.upper() - curv.lower).max(0) as usize + 16;
    let mut steps = 0usize;
    loop {
        steps += 1;
        if steps > max_knots * 2 {
            break;
        }
        i += 1;
        let ok = ins_knot_bef_i(i, &curv, coords, dim, &mut inds, true);
        if ok {
            i -= 1;
        }
        if i >= inds.len() as i32 {
            break;
        }
    }

    // IV: feature points.
    let mut j = 2;
    for &an_ind in &feature {
        while j < inds.len() as i32 {
            if seq(&inds, j) == an_ind {
                let prev = seq(&inds, j - 1);
                let next = seq(&inds, j + 1);
                let ici = ((prev - curv.lower) as usize) * dim;
                let ici1 = ((next - curv.lower) as usize) * dim;
                let icm = ((an_ind - curv.lower) as usize) * dim;
                if sharp_turn(coords, dim, ici, ici1, icm) {
                    let d1 = (curv[an_ind] - curv[prev]).abs();
                    let d2 = (curv[an_ind] - curv[next]).abs();
                    if d1 > d2 {
                        let ok = ins_knot_bef_i(j, &curv, coords, dim, &mut inds, false);
                        if ok {
                            j += 1;
                        } else {
                            break;
                        }
                    } else {
                        let ok = ins_knot_bef_i(j + 1, &curv, coords, dim, &mut inds, false);
                        if !ok {
                            break;
                        }
                    }
                } else {
                    j += 1;
                    break;
                }
            } else {
                j += 1;
            }
        }
    }
    inds
}

/// FilterKnots(theInds, theMinNbPnts, theLKnots): the final knot indices (0-based array).
pub fn filter_knots(inds: &mut Vec<i32>, min_nb_pnts: i32) -> Vec<i32> {
    let mut lk: Vec<i32> = Vec::new();
    let max_nb_pnts = MAX_PNT_COEFF * min_nb_pnts;
    let min_nb_step = min_nb_pnts / 2;

    // I: too many points per knot interval.
    let mut i = 1;
    let mut split_guard = 0usize;
    while i < inds.len() as i32 {
        let nbint = seq(inds, i + 1) - seq(inds, i) + 1;
        if nbint <= max_nb_pnts || nbint <= 1 || split_guard > 100_000 {
            i += 1;
            continue;
        } else {
            split_guard += 1;
            let ind = seq(inds, i) + nbint / 2;
            inds.insert(i as usize, ind);
        }
    }

    // II: too few points per knot interval.
    let n = inds.len() as i32;
    let mut i = 1;
    lk.push(seq(inds, i));
    let mut prev = seq(inds, i);
    i = 2;
    let max_filter_steps = (n.max(0) as usize).saturating_mul(4).saturating_add(64);
    let mut filter_steps = 0usize;
    while i <= n {
        filter_steps += 1;
        if filter_steps > max_filter_steps {
            break;
        }
        if seq(inds, i) - prev <= min_nb_pnts {
            if i != n {
                let mut an_idx = i + 1;
                while an_idx <= n {
                    if seq(inds, an_idx) - prev >= min_nb_pnts {
                        break;
                    }
                    an_idx += 1;
                }
                an_idx -= 1;
                let mid_idx = (seq(inds, an_idx) + prev) / 2;
                if mid_idx - prev < min_nb_pnts && mid_idx - seq(inds, an_idx) < min_nb_pnts && seq(inds, an_idx) - prev >= min_nb_step {
                    if seq(inds, an_idx) - prev > 2 * min_nb_pnts {
                        lk.push(prev + min_nb_pnts);
                        prev += min_nb_pnts;
                        i = an_idx - 1;
                    } else if seq(inds, an_idx - 1) - prev >= min_nb_pnts / 2 {
                        lk.push(seq(inds, an_idx - 1));
                        prev = seq(inds, an_idx - 1);
                        i = an_idx - 1;
                        if seq(inds, an_idx) - seq(inds, an_idx - 1) <= min_nb_pnts / 2 {
                            *lk.last_mut().unwrap() = seq(inds, an_idx);
                            prev = seq(inds, an_idx);
                            i = an_idx;
                        }
                    } else {
                        lk.push(seq(inds, an_idx));
                        prev = seq(inds, an_idx);
                        i = an_idx;
                    }
                } else if an_idx == n && lk.len() >= 2 {
                    let last_good = lk[lk.len() - 2];
                    if seq(inds, n) - 2 * min_nb_pnts >= last_good {
                        *lk.last_mut().unwrap() = seq(inds, n) - min_nb_pnts;
                        lk.push(seq(inds, n));
                        prev = seq(inds, an_idx);
                        i = an_idx;
                    }
                }
            }
            i += 1;
            continue;
        } else {
            lk.push(seq(inds, i));
            prev = seq(inds, i);
        }
        i += 1;
    }

    // III: the last knot.
    if lk.len() < 2 {
        lk.push(seq(inds, n));
    } else if *lk.last().unwrap() < seq(inds, n) {
        *lk.last_mut().unwrap() = seq(inds, n);
    }
    lk
}

/// BuildKnots(thePntsXYZ, thePntsU1V1, thePntsU2V2, thePars, theApproxXYZ, theApproxU1V1, theApproxU2V2,
/// theMinNbPnts, theKnots). The point arrays run over the parameters' bounds (index `k - pars.lower`).
#[allow(clippy::too_many_arguments)]
pub fn build_knots(
    xyz: &[[f64; 3]],
    u1v1: &[[f64; 2]],
    u2v2: &[[f64; 2]],
    pars: &Bounded,
    approx_xyz: bool,
    approx_u1v1: bool,
    approx_u2v2: bool,
    min_nb_pnts: i32,
) -> Vec<i32> {
    let mut dim = 0usize;
    if approx_xyz {
        dim += 3;
    }
    if approx_u1v1 {
        dim += 2;
    }
    if approx_u2v2 {
        dim += 2;
    }
    if dim == 0 || pars.len() < 2 {
        return Vec::new();
    }
    let coords = flatten(xyz, u1v1, u2v2, pars.len() as usize, approx_xyz, approx_u1v1, approx_u2v2, dim);
    let mut knots = compute_knot_inds(&coords, dim, pars);
    filter_knots(&mut knots, min_nb_pnts)
}

#[allow(clippy::too_many_arguments)]
fn flatten(xyz: &[[f64; 3]], u1v1: &[[f64; 2]], u2v2: &[[f64; 2]], n: usize, axyz: bool, a1: bool, a2: bool, dim: usize) -> Vec<f64> {
    let mut coords = vec![0.0f64; n * dim];
    for i in 0..n {
        let mut j = i * dim;
        if axyz {
            coords[j..j + 3].copy_from_slice(&xyz[i]);
            j += 3;
        }
        if a1 {
            coords[j..j + 2].copy_from_slice(&u1v1[i]);
            j += 2;
        }
        if a2 {
            coords[j..j + 2].copy_from_slice(&u2v2[i]);
        }
    }
    coords
}

/// MaxParamRatio
fn max_param_ratio(pars: &Vector) -> f64 {
    let mut max_ratio: f64 = 0.;
    for i in pars.lower() + 1..pars.upper() {
        let denom = pars[i] - pars[i - 1];
        if denom.abs() < precision::computational() {
            continue;
        }
        let mut rat = (pars[i + 1] - pars[i]) / denom;
        if rat > 0. && rat < 1. {
            rat = 1. / rat;
        }
        // std::max(aMaxRatio, aRat): the first argument unless the second is greater.
        if max_ratio < rat {
            max_ratio = rat;
        }
    }
    max_ratio
}

pub(crate) type LinePointVecs = (Vec<[f64; 3]>, Vec<[f64; 2]>, Vec<[f64; 2]>);

/// Collects the points of a test MultiLine over [first, last] as BuildKnots/DefineParType do (Value per index,
/// first 3D point, 2D points split between U1V1 and U2V2).
pub(crate) fn line_points(
    ml: &MultiLine,
    first: i32,
    last: i32,
    approx_u1v1: bool,
) -> LinePointVecs {
    let (nbp3d, nbp2d) = (ml.nb_p3d(), ml.nb_p2d());
    let n = (last - first + 1).max(0) as usize;
    let mut xyz = vec![[0.0; 3]; n];
    let mut u1v1 = vec![[0.0; 2]; n];
    let mut u2v2 = vec![[0.0; 2]; n];
    let mut t3 = [[0.0f64; 3]; 1];
    let mut t2 = [[0.0f64; 2]; 2];
    for i in first..=last {
        let k = (i - first) as usize;
        let n3 = if nbp3d != 0 { 1 } else { 0 };
        let n2 = nbp2d.max(0) as usize;
        ml.value(i, &mut t3[..n3], &mut t2[..n2.min(2)]);
        if nbp3d > 0 {
            xyz[k] = t3[0];
        }
        if nbp2d > 1 {
            u1v1[k] = t2[0];
            u2v2[k] = t2[1];
        } else if nbp2d > 0 {
            if approx_u1v1 {
                u1v1[k] = t2[0];
            } else {
                u2v2[k] = t2[0];
            }
        }
    }
    (xyz, u1v1, u2v2)
}

/// DefineParType(theWL, theFpar, theLpar, theApproxXYZ, theApproxU1V1, theApproxU2V2)
pub fn define_par_type(wl: &WLine, fpar: i32, lpar: i32, approx_xyz: bool, approx_u1v1: bool, approx_u2v2: bool) -> ParametrizationType {
    if lpar - fpar == 1 {
        return ParametrizationType::IsoParametric;
    }
    let nbp3d = if approx_xyz { 1 } else { 0 };
    let nbp2d = (if approx_u1v1 { 1 } else { 0 }) + (if approx_u2v2 { 1 } else { 0 });
    let test_line = MultiLine::new(
        std::rc::Rc::new(wl.curve().points().to_vec()),
        None,
        nbp3d,
        nbp2d,
        approx_u1v1,
        approx_u2v2,
        [0.; 7],
        approx_u1v1,
        fpar,
        lpar,
    );
    let (xyz, u1v1, u2v2) = line_points(&test_line, fpar, lpar, approx_u1v1);
    let mut dim = 0usize;
    if approx_xyz {
        dim += 3;
    }
    if approx_u1v1 {
        dim += 2;
    }
    if approx_u2v2 {
        dim += 2;
    }
    let n = (lpar - fpar + 1) as usize;
    let coords = flatten(&xyz, &u1v1, &u2v2, n, approx_xyz, approx_u1v1, approx_u2v2, dim);

    let crit_rat = 500.;
    let crit_par_rat = 100.;
    let mut a_pars = Vector::new(fpar, lpar);
    let mut par_type = ParametrizationType::ChordLength;
    parameters(&test_line, fpar, lpar, par_type, &mut a_pars);
    let bp = Bounded { lower: fpar, v: a_pars.as_slice().to_vec() };
    let mut curv = Bounded::new(fpar, lpar);
    let max_curv = build_curvature(&coords, dim, &bp, &mut curv);
    if max_curv < precision::p_confusion() || precision::is_positive_infinite(max_curv) {
        return par_type;
    }
    let mut mid_curv = 0.;
    let eps = occt_bspl::epsilon(1.);
    let mut j = 0;
    for i in curv.lower..=curv.upper() {
        if max_curv - curv[i] < eps {
            continue;
        }
        j += 1;
        mid_curv += curv[i];
    }
    if j > 1 {
        mid_curv /= j as f64;
    }
    if mid_curv <= eps {
        return par_type;
    }
    let rat = max_curv / mid_curv;
    if rat > crit_rat {
        if rat > 5. * crit_rat {
            par_type = ParametrizationType::Centripetal;
        } else {
            let par_rat = max_param_ratio(&a_pars);
            if par_rat > crit_par_rat {
                par_type = ParametrizationType::Centripetal;
            }
        }
    }
    par_type
}
