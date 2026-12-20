//! The calls IntPatch_Intersection makes into IntPatch_PrmPrmIntersection and IntPatch_ImpPrmIntersection, in
//! one place so the dispatcher reads like OCCT. A call whose engine is not ported yet returns
//! `Err(NotImplemented)`.

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intpatch::impprm::ImpPrmIntersection;
use crate::intpatch::line::Line;
use crate::intpatch::point::Point;
use crate::intpatch::prmprm::PrmPrmIntersection;
use crate::intsurf::PntOn2S;
use crate::{Error, Result};

/// What IntPatch_Intersection reads back from an engine: IsDone, IsEmpty (when done), the lines, the points.
#[derive(Default)]
pub(super) struct EngineOut {
    pub done: bool,
    pub empty: bool,
    pub lines: Vec<Line>,
    pub points: Vec<Point>,
}

/// IntPatch_PrmPrmIntersection::Perform(S1, D1, TolTang, TolArc, Fleche, UVMaxStep): self-intersection.
#[allow(clippy::too_many_arguments)]
pub(super) fn prmprm_self(
    _s1: &Surface,
    _d1: &mut TopolTool,
    _tol_tang: f64,
    _tol_arc: f64,
    _fleche: f64,
    _uv_max_step: f64,
) -> Result<EngineOut> {
    Err(Error::NotImplemented("IntPatch_PrmPrmIntersection::Perform (self-intersection)"))
}

/// ParamParamPerfom's two calls on one IntPatch_PrmPrmIntersection: Perform(..., ListOfPnts) when the list is not
/// empty, then Perform(..., ClearFlag) with ClearFlag false after the first call. The infinite branches call the
/// ClearFlag overload alone (default true): `list` is None there.
#[allow(clippy::too_many_arguments)]
pub(super) fn prmprm(
    s1: &Surface,
    d1: &mut TopolTool,
    s2: &Surface,
    d2: &mut TopolTool,
    tol_tang: f64,
    tol_arc: f64,
    fleche: f64,
    uv_max_step: f64,
    list: Option<&mut Vec<PntOn2S>>,
) -> Result<EngineOut> {
    let mut pp = PrmPrmIntersection::new();
    let mut clear_flag = true;
    if let Some(list) = list {
        if !list.is_empty() {
            pp.perform_list(s1, d1, s2, d2, tol_tang, tol_arc, fleche, uv_max_step, list)?;
            clear_flag = false;
        }
    }
    pp.perform(s1, d1, s2, d2, tol_tang, tol_arc, fleche, uv_max_step, clear_flag)?;
    out(&pp)
}

/// IntPatch_PrmPrmIntersection::Perform(S1, D1, S2, D2, U1, V1, U2, V2, TolTang, TolArc, Fleche, UVMaxStep).
#[allow(clippy::too_many_arguments)]
pub(super) fn prmprm_start(
    s1: &Surface,
    d1: &mut TopolTool,
    s2: &Surface,
    d2: &mut TopolTool,
    start: [f64; 4],
    tol_tang: f64,
    tol_arc: f64,
    fleche: f64,
    uv_max_step: f64,
) -> Result<EngineOut> {
    let mut pp = PrmPrmIntersection::new();
    let [u1, v1, u2, v2] = start;
    pp.perform_start(s1, d1, s2, d2, u1, v1, u2, v2, tol_tang, tol_arc, fleche, uv_max_step)?;
    out(&pp)
}

fn out(pp: &PrmPrmIntersection) -> Result<EngineOut> {
    let mut r = EngineOut { done: pp.is_done(), ..Default::default() };
    if r.done {
        r.empty = pp.is_empty()?;
        r.lines = pp.lines().to_vec();
    }
    Ok(r)
}

/// IntPatch_ImpPrmIntersection: [SetStartPoint(U, V)], Perform(S1, D1, S2, D2, TolArc, TolTang, Fleche, Pas).
#[allow(clippy::too_many_arguments)]
pub(super) fn impprm<'a>(
    s1: &'a Surface,
    d1: &mut TopolTool<'a>,
    s2: &'a Surface,
    d2: &mut TopolTool<'a>,
    start: Option<(f64, f64)>,
    tol_arc: f64,
    tol_tang: f64,
    fleche: f64,
    uv_max_step: f64,
) -> Result<EngineOut> {
    let mut ip = ImpPrmIntersection::new();
    if let Some((u, v)) = start {
        ip.set_start_point(u, v);
    }
    ip.perform(s1, d1, s2, d2, tol_arc, tol_tang, fleche, uv_max_step)?;
    let mut r = EngineOut { done: ip.is_done(), ..Default::default() };
    if r.done {
        r.empty = ip.is_empty()?;
        r.lines = ip.lines().to_vec();
        for i in 1..=ip.nb_pnts()? {
            r.points.push(ip.point(i)?.clone());
        }
    }
    Ok(r)
}
