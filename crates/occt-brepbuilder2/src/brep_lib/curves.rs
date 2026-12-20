//! BRepLib::SameRange, BuildCurve3d (with evaluateMaxSegment), BuildCurves3d, UpdateEdgeTol and
//! UpdateEdgeTolerance (TKTopAlgo/BRepLib/BRepLib.cxx).

use crate::error::{Error, Result};
use crate::gcpnts::deflection::QuasiUniformDeflection;
use crate::gcpnts::tangential::cmax;
use occt_approx2::geomlib;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::HCurve2d;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, Shape as Cont, Surface, SurfaceType};
use occt_gp::precision as prec;
use occt_topo::brep::tool as bt;
use occt_topo::brep::CurveRepresentation;
use occt_topo::{Builder, Edge, Explorer, Location, MapOfShape, Shape, ShapeEnum};

use super::same_parameter::{transformed_curve, transformed_surface};

/// BRepLib::SameRange(E, Tolerance): every pcurve whose range differs from the 3D curve's (or, without a 3D curve,
/// the first pcurve's) by more than Precision::Confusion reparametrised onto it (GeomLib::SameRange), then the
/// edge's range set to it and the edge flagged SameRange.
pub fn same_range(e: &Edge, tolerance: f64) -> Result<()> {
    let ts = e.tshape().ok_or(Error::NullObject("BRepLib::SameRange"))?.clone();
    let (c, _, mut current_first, mut current_last) = bt::curve(e);
    let mut first_time_in = c.is_none();
    // NewCurve2dPtr / NewCurve2dPtr2 persist across representations: GeomLib::SameRange may leave them as they are.
    let mut new_pc: Option<HCurve2d> = None;
    let mut new_pc2: Option<HCurve2d> = None;
    let n = ts.edge_data().expect("BRep_TEdge").curves.len();
    for i in 0..n {
        let cr = ts.edge_data().expect("BRep_TEdge").curves[i].clone();
        if !cr.is_gcurve() {
            continue;
        }
        let (first, last) = cr.range();
        let has_curve = cr.is_curve_on_surface();
        let has_closed = cr.is_curve_on_closed_surface();
        if !(has_curve || has_closed) {
            continue;
        }
        if first_time_in {
            current_first = first;
            current_last = last;
            first_time_in = false;
        }
        if (first - current_first).abs() > prec::confusion() || (last - current_last).abs() > prec::confusion() {
            if has_curve {
                if let Some(c) = geomlib::same_range(tolerance, cr.pcurve().expect("pcurve"), first, last, current_first, current_last)? {
                    new_pc = Some(c);
                }
                let c = new_pc.clone().ok_or(Error::NullObject("BRepLib::SameRange: null pcurve"))?;
                set_pcurve(&mut ts.edge_data_mut().expect("BRep_TEdge").curves[i], 0, c);
            }
            if has_closed {
                if let Some(c) = geomlib::same_range(tolerance, cr.pcurve2().expect("pcurve2"), first, last, current_first, current_last)? {
                    new_pc2 = Some(c);
                }
                let c = new_pc2.clone().ok_or(Error::NullObject("BRepLib::SameRange: null pcurve"))?;
                set_pcurve(&mut ts.edge_data_mut().expect("BRep_TEdge").curves[i], 1, c);
            }
        }
    }
    let b = Builder;
    b.range(e, current_first, current_last, false)?;
    b.same_range(e, true)?;
    Ok(())
}

pub(crate) fn set_pcurve(cr: &mut CurveRepresentation, i: usize, c: HCurve2d) {
    match (cr, i) {
        (CurveRepresentation::CurveOnSurface { pcurve, .. }, 0)
        | (CurveRepresentation::CurveOnClosedSurface { pcurve, .. }, 0)
        | (CurveRepresentation::CurveOnClosedSurface { pcurve2: pcurve, .. }, 1) => *pcurve = c,
        _ => {}
    }
}

/// evaluateMaxSegment: MaxSegment, or when 0, 30 + the largest knot count of a B-spline surface and pcurve.
fn evaluate_max_segment(max_segment: i32, cos: &CurveOnSurface) -> Result<i32> {
    if max_segment != 0 {
        return Ok(max_segment);
    }
    let surf = cos.get_surface().ok_or(Error::NullObject("Adaptor3d_CurveOnSurface"))?;
    let c2d = cos.get_curve().ok_or(Error::NullObject("Adaptor3d_CurveOnSurface"))?;
    let mut nb_s_knots = 0.0f64;
    let mut nb_c2d_knots = 0.0f64;
    if surf.get_type()? == SurfaceType::BSplineSurface {
        let bs = surf.bspline()?;
        nb_s_knots = bs.nb_u_knots().max(bs.nb_v_knots()) as f64;
    }
    if c2d.get_type() == occt_geom::CurveType::BSplineCurve {
        nb_c2d_knots = c2d.nb_knots()? as f64;
    }
    Ok((30. + cmax(nb_s_knots, nb_c2d_knots)) as i32)
}

/// BRepLib::BuildCurve3d(E, Tolerance, Continuity, MaxDegree, MaxSegment): the 3D curve of an edge that has only
/// pcurves: GeomLib::To3d of a pcurve on a plane, else GeomLib::BuildCurve3d of the first pcurve on its surface.
/// True when the edge has (or now has) a 3D curve.
pub fn build_curve3d(e: &Edge, tolerance: f64, continuity: Cont, max_degree: i32, max_segment: i32) -> Result<bool> {
    let (c, _, _, _) = bt::curve(e);
    if c.is_some() {
        return Ok(true);
    }
    if !occt_brepbuilder::brep_lib::check_same_range(e, prec::confusion()) {
        same_range(e, tolerance)?;
    }
    // Search a pcurve on a plane.
    let mut i = 0;
    let mut found: Option<(HCurve2d, occt_geom::HSurface, Location, occt_geom::Plane)> = None;
    let mut last_fl = (0., 0.);
    loop {
        i += 1;
        let Some((pc, s, loc, f, l)) = bt::curve_on_surface_index(e, i) else { break };
        last_fl = (f, l);
        let Some(s) = s else { break };
        let p = match s.as_ref() {
            Surface::RectangularTrimmed(rt) => match rt.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            Surface::Plane(p) => Some(*p),
            _ => None,
        };
        if let Some(p) = p {
            found = Some((pc.ok_or(Error::NullObject("BRepLib::BuildCurve3d"))?, s, loc, p));
            break;
        }
    }
    let b = Builder;
    if let Some((pc, s, loc, p)) = found {
        let axes = p.position().ax2()?;
        let c3d = geomlib::to3d(&axes, &pc)?;
        b.update_edge_curve(e, Some(std::sync::Arc::new(c3d)), &loc, 0.0e0)?;
        // OCCT passes a location never set (identity) here.
        let (first, last) = bt::range_on_surface(e, Some(&s), &Location::default());
        b.range(e, first, last, false)?;
        return Ok(true);
    }
    let _ = last_fl;
    if bt::degenerated(e) {
        return Ok(false);
    }
    let mut arr: Vec<(HCurve2d, occt_geom::HSurface, Location, f64, f64)> = Vec::new();
    for ii in 1..3 {
        if let Some((Some(pc), s, loc, fc, lc)) = bt::curve_on_surface_index(e, ii) {
            if arr.len() < 2 {
                arr.push((pc, s.ok_or(Error::NullObject("BRepLib::BuildCurve3d"))?, loc, fc, lc));
            }
        }
    }
    let jj = arr.len();
    let Some((pc, s, l0, f, l)) = arr.first().cloned() else {
        // Geom2dAdaptor_Curve on a null pcurve.
        return Err(Error::NullObject("BRepLib::BuildCurve3d: no pcurve"));
    };
    let c2 = Geom2dAdaptorCurve::with_bounds(&pc, f, l)?;
    let gs = GeomAdaptorSurface::new(&s)?;
    let cos = CurveOnSurface::new(Curve2dAdaptor::Geom(c2), SurfaceAdaptor::Geom(gs))?;
    let ms = evaluate_max_segment(max_segment, &cos)?;
    let r = geomlib::build_curve3d(tolerance, &cos, f, l, continuity, max_degree, ms)?;
    let tol = bt::tolerance_edge(e);
    let max_deviation = cmax(tol, tolerance);
    let Some(nc) = r.curve else { return Ok(false) };
    b.update_edge_curve(e, Some(nc), &l0, max_deviation)?;
    if jj == 1 {
        b.same_parameter(e, true)?;
    }
    Ok(true)
}

/// BRepLib::BuildCurves3d(S, Tolerance, Continuity, MaxDegree, MaxSegment) over the distinct edges.
pub fn build_curves3d(s: &Shape, tolerance: f64, continuity: Cont, max_degree: i32, max_segment: i32) -> Result<bool> {
    let mut ok = true;
    let mut counter = MapOfShape::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        if counter.add(ex.current()) {
            let v = build_curve3d(&Edge::from_shape_unchecked(ex.current().clone()), tolerance, continuity, max_degree, max_segment)?;
            ok = ok && v;
        }
        ex.next();
    }
    Ok(ok)
}

/// BRepLib::UpdateEdgeTol(E, MinToleranceRequested, MaxToleranceToCheck): the edge tolerance set to 1.4 times the
/// largest deviation of its curves on surfaces from the reference (3D curve, or first curve on surface), sampled
/// by GCPnts_QuasiUniformDeflection; false for a degenerated edge or one already above MaxToleranceToCheck.
///
/// Faithful quirks: without a 3D curve, the reference search never advances its iterators (OCCT loops forever
/// unless the first representation is a curve on surface; the port returns an error there), and the curve
/// skipped in the comparison loop is the one after the reference; on a seam only the second pcurve is compared.
pub fn update_edge_tol(e: &Edge, min_tol: f64, max_tol_to_check: f64) -> Result<bool> {
    const FACTOR: f64 = 100.0e0;
    const SAFE_FACTOR: f64 = 1.4e0;
    const MAX_SAMPLING: i32 = 90;
    const MIN_SAMPLING: i32 = 30;
    if bt::degenerated(e) {
        return Ok(false);
    }
    let coded = bt::tolerance_edge(e);
    if coded > max_tol_to_check {
        return Ok(false);
    }
    let ts = e.tshape().expect("edge").clone();
    let reps: Vec<CurveRepresentation> = ts.edge_data().expect("BRep_TEdge").curves.clone();
    let (c, loc, current_first, current_last) = bt::curve(e);
    let mut cos_index: i64 = -1;
    let reference: CurveAdaptor;
    let sampler;
    let mut geom_ref_flag = false;
    if let Some(mut c) = c {
        if !loc.is_identity() {
            c = transformed_curve(&c, &loc)?;
        }
        let g = GeomAdaptorCurve::new(&c)?;
        geom_ref_flag = true;
        sampler = QuasiUniformDeflection::new(&g, min_tol * FACTOR, current_first, current_last, Cont::C1)?;
        reference = CurveAdaptor::Geom(g);
    } else {
        // The search reads the first representation over and over (OCCT's loop never advances).
        let first = reps.first().ok_or(Error::Failure("BRepLib::UpdateEdgeTol: no representation"))?;
        if !(first.is_gcurve() && first.is_curve_on_surface()) {
            return Err(Error::Failure("BRepLib::UpdateEdgeTol: endless loop in OCCT"));
        }
        let pc = first.pcurve().expect("pcurve").clone();
        let l = first.location().clone();
        let (cf, cl) = first.range();
        let mut s = first.surface().cloned().ok_or(Error::NullObject("BRep_CurveOnSurface surface"))?;
        if !l.is_identity() {
            s = transformed_surface(&s, &l)?;
        }
        cos_index = 1;
        let cos = CurveOnSurface::new(
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&pc)?),
            SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?),
        )?;
        let ca = CurveAdaptor::OnSurface(Box::new(cos));
        sampler = QuasiUniformDeflection::new(&ca, min_tol * FACTOR, cf, cl, Cont::C1)?;
        reference = ca;
    }
    let np = if sampler.is_done() { sampler.nb_points()? } else { 0 };
    let mut sampling = Vec::with_capacity(np as usize);
    for ii in 1..=np {
        sampling.push(sampler.parameter(ii)?);
    }
    let params = if np < MIN_SAMPLING {
        geomlib::densify_array1_of_real(MIN_SAMPLING, &sampling)
    } else if np > MAX_SAMPLING {
        geomlib::remove_points_from_array(MAX_SAMPLING, &sampling)
    } else {
        sampling
    };
    let same_param = bt::same_parameter(e);
    let mut edge_tolerance: f64 = 0.0e0;
    for (curve_index, cr) in reps.iter().enumerate() {
        if !cr.is_gcurve() || curve_index as i64 == cos_index {
            continue;
        }
        let l = cr.location().clone();
        let mut pc: Option<HCurve2d> = None;
        if cr.is_curve_on_surface() {
            pc = cr.pcurve().cloned();
        }
        if cr.is_curve_on_closed_surface() {
            pc = cr.pcurve2().cloned();
        }
        let Some(pc) = pc else { continue };
        let mut s = cr.surface().cloned().ok_or(Error::NullObject("BRep_CurveOnSurface surface"))?;
        if !l.is_identity() {
            s = transformed_surface(&s, &l)?;
        }
        let cos = CurveAdaptor::OnSurface(Box::new(CurveOnSurface::new(
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&pc)?),
            SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?),
        )?));
        if params.is_empty() {
            return Err(Error::OutOfRange("BRepLib::UpdateEdgeTol: no sampling parameter"));
        }
        let mut max_distance = if same_param {
            if !geom_ref_flag {
                // OCCT evaluates an unloaded GeomAdaptor_Curve here (null curve).
                return Err(Error::NullObject("BRepLib::UpdateEdgeTol: no reference 3D curve"));
            }
            geomlib::eval_max_parametric_distance(&cos, &reference, &params)?
        } else {
            geomlib::eval_max_distance_along_parameter(&cos, &reference, min_tol, &params)?
        };
        max_distance *= SAFE_FACTOR;
        edge_tolerance = cmax(max_distance, edge_tolerance);
    }
    ts.edge_data_mut().expect("BRep_TEdge").tolerance = edge_tolerance;
    Ok(true)
}

/// BRepLib::UpdateEdgeTolerance(S, MinToleranceRequested, MaxToleranceToCheck) over the distinct edges.
pub fn update_edge_tolerance(s: &Shape, min_tol: f64, max_tol_to_check: f64) -> Result<bool> {
    let mut status = false;
    let mut counter = MapOfShape::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        if counter.add(ex.current()) {
            let f = update_edge_tol(&Edge::from_shape_unchecked(ex.current().clone()), min_tol, max_tol_to_check)?;
            if f && !status {
                status = true;
            }
        }
        ex.next();
    }
    Ok(status)
}
