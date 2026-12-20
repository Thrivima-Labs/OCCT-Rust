//! The boundary search ImpImpIntersection runs on each domain (IntPatch_TheSOnBounds with an IntPatch_ArcFunction,
//! ported in crate::intstart::search_on_boundaries and crate::intpatch::arc_function) and IntPatch_HInterTool::Project,
//! in the shapes restrict.rs and Perform use.

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::{HCurve2d, Surface};
use crate::intpatch::arc_function::ArcFunction;
use crate::intpatch::hinter_tool;
use crate::intsurf::quadric::Quadric;
use crate::Result;
use occt_gp::Pnt2d;

pub(crate) use crate::intstart::search_on_boundaries::{PathPoint, SearchOnBoundaries, Segment};

/// The result of solrst.Perform(AFunc, Domain, TolArc, TolTang): what Perform copies out of it.
pub(crate) struct OnBounds {
    pub points: Vec<PathPoint>,
    pub segments: Vec<Segment>,
    pub all_arc_solution: bool,
}

/// AFunc.SetQuadric(quad); AFunc.Set(surf); solrst.Perform(AFunc, domain, tol_arc, tol_tang): None when
/// !solrst.IsDone(). The function and the search object are shared by both calls in OCCT: `afunc` and `solrst`
/// are the caller's.
pub(crate) fn search_on_bounds<'a>(
    afunc: &mut ArcFunction<'a>,
    solrst: &mut SearchOnBoundaries,
    quad: &Quadric,
    surf: &'a Surface,
    domain: &mut TopolTool,
    tol_arc: f64,
    tol_tang: f64,
) -> Result<Option<OnBounds>> {
    afunc.set_quadric(quad);
    afunc.set_surface(surf);
    solrst.perform(afunc, domain, tol_arc, tol_tang, false)?;
    if !solrst.is_done() {
        return Ok(None);
    }
    Ok(Some(OnBounds {
        points: solrst.points().to_vec(),
        segments: solrst.segments().to_vec(),
        all_arc_solution: solrst.all_arc_solution()?,
    }))
}

/// IntPatch_HInterTool::Project: true and the projection when found; the outputs are untouched otherwise.
pub(crate) fn project(c: &HCurve2d, p: &Pnt2d, paramproj: &mut f64, ptproj: &mut Pnt2d) -> Result<bool> {
    match hinter_tool::project(c, p)? {
        Some((u, q)) => {
            *paramproj = u;
            *ptproj = q;
            Ok(true)
        }
        None => Ok(false),
    }
}
