//! Port of OCCT IntImp (generic Newton on two surfaces) as instantiated by IntWalk and IntPatch:
//! IntImp_ConstIsoparametric, IntImp_ComputeTangence (+ ChoixRef), IntImp_ZerParFunc as
//! IntWalk_TheFunctionOfTheInt2S ([`ZerParFunc`]) and IntImp_Int2S as IntWalk_TheInt2S ([`Int2S`]).
//!
//! IntImp_IntCS / IntImp_ZerCSParFunc (curve/surface) are not ported here: neither IntWalk_PWalking nor
//! IntPatch_PrmPrmIntersection uses them (IntPatch_CurvIntSurf does).

pub mod eval;
pub mod int2s;
pub mod zer_par_func;

pub use int2s::Int2S;
pub use zer_par_func::ZerParFunc;

use occt_gp::Vec3;

/// IntImp_ConstIsoparametric: which of the four parameters (u1, v1, u2, v2) is held constant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum ConstIsoparametric {
    #[default]
    UIsoparametricOnCaro1 = 0,
    VIsoparametricOnCaro1 = 1,
    UIsoparametricOnCaro2 = 2,
    VIsoparametricOnCaro2 = 3,
}

impl ConstIsoparametric {
    /// The enum's integer value (0..3), the index OCCT uses into pasuv[] and friends.
    #[inline]
    pub fn index(self) -> usize {
        self as usize
    }
    /// `IntImp_ConstIsoparametric(i % 4)`.
    #[inline]
    pub fn from_index(i: usize) -> ConstIsoparametric {
        STATIC_CHOIX_REF[i % 4]
    }
}

const STATIC_CHOIX_REF: [ConstIsoparametric; 4] = [
    ConstIsoparametric::UIsoparametricOnCaro1,
    ConstIsoparametric::VIsoparametricOnCaro1,
    ConstIsoparametric::UIsoparametricOnCaro2,
    ConstIsoparametric::VIsoparametricOnCaro2,
];

/// ChoixRef(theIndex). The release build compiles OCCT's range check out; the port panics out of 0..=3 (callers
/// only pass 0..=3).
#[inline]
pub fn choix_ref(index: usize) -> ConstIsoparametric {
    STATIC_CHOIX_REF[index]
}

/// IntImp_ComputeTangence(DPuv, EpsUV, Tgduv, TabIso): true when the surfaces are tangent at the point whose
/// first derivatives (dS1/du, dS1/dv, dS2/du, dS2/dv) are `dpuv`. Otherwise fills `tgduv` with the tangent of the
/// intersection in both parameter planes and sorts the four isoparametric choices in `tab_iso` from the best one.
/// `tgduv` is left untouched when a derivative or a normal vanishes, `tab_iso` whenever the result is tangent
/// (OCCT leaves them as they were).
pub fn compute_tangence(
    dpuv: &[Vec3; 4],
    eps_uv: &[f64; 4],
    tgduv: &mut [f64; 4],
    tab_iso: &mut [ConstIsoparametric; 4],
) -> bool {
    let mut norm_duv = [0.0f64; 4];
    let tol2 = 1.0e-32;
    for i in 0..4 {
        norm_duv[i] = dpuv[i].square_magnitude();
        if norm_duv[i] <= tol2 {
            return true;
        }
    }
    let mut n1 = dpuv[0];
    n1.cross(&dpuv[1]);
    if n1.square_magnitude() < tol2 {
        return true;
    }
    // Magnitude >= 1e-16 here, so gp_Vec::Normalize cannot fail.
    n1 = n1.normalized().unwrap_or(n1);
    let mut n2 = dpuv[2];
    n2.cross(&dpuv[3]);
    if n2.square_magnitude() < tol2 {
        return true;
    }
    n2 = n2.normalized().unwrap_or(n2);
    for v in norm_duv.iter_mut() {
        *v = v.sqrt();
    }
    tgduv[0] = -dpuv[1].dot(&n2);
    tgduv[1] = dpuv[0].dot(&n2);
    tgduv[2] = dpuv[3].dot(&n1);
    tgduv[3] = -dpuv[2].dot(&n1);

    let mut tangent = tgduv[0].abs() <= eps_uv[0] * norm_duv[1]
        && tgduv[1].abs() <= eps_uv[1] * norm_duv[0]
        && tgduv[2].abs() <= eps_uv[2] * norm_duv[3]
        && tgduv[3].abs() <= eps_uv[3] * norm_duv[2];
    if !tangent {
        let mut t = n1.dot(&n2);
        if t < 0.0 {
            t = -t;
        }
        if t > 0.999999999 {
            tangent = true;
        }
    }
    if !tangent {
        norm_duv[0] = tgduv[1].abs() / norm_duv[0];
        norm_duv[1] = tgduv[0].abs() / norm_duv[1];
        norm_duv[2] = tgduv[3].abs() / norm_duv[2];
        norm_duv[3] = tgduv[2].abs() / norm_duv[3];
        *tab_iso = STATIC_CHOIX_REF;
        // OCCT's bubble sort with `>` (stable: equal values keep ChoixRef order).
        loop {
            let mut tri_ok = true;
            for i in 1..=3 {
                if norm_duv[i - 1] > norm_duv[i] {
                    tri_ok = false;
                    norm_duv.swap(i - 1, i);
                    tab_iso.swap(i - 1, i);
                }
            }
            if tri_ok {
                break;
            }
        }
    }
    tangent
}
