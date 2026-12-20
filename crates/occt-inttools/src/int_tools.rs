//! Port of `IntTools.{hxx,cxx}` (OCCT 8.0.2).

use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_brepbuilder2::gcpnts::deflection::QuasiUniformDeflection;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_geom::{CurveType, GeomAdaptorCurve, GeomCurve, HCurve, Shape as GeomShape};
use occt_gp::{elclib, Pnt};
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, State};

use crate::error::Result;
use crate::helpers::gce_make_circ_3p;
use crate::root::Root;

/// Returns the length of the edge (`IntTools::Length`).
pub fn length(edge: &Edge) -> Result<f64> {
    if !bt::degenerated(edge) && bt::is_geometric_edge(edge) {
        let props = brep_gprop::linear_properties(edge.as_shape(), false)?;
        Ok(props.mass())
    } else {
        Ok(0.0)
    }
}

/// Remove from `seq` the roots that have values `|ti - tj| < 0.5 * eps_t`
/// (`IntTools::RemoveIdenticalRoots`).
pub fn remove_identical_roots(seq: &mut Vec<Root>, eps_t: f64) {
    let eps_t2 = 0.5 * eps_t;
    let mut j = 0usize;
    while j < seq.len() {
        let rj = seq[j].root();
        let mut k = j + 1;
        while k < seq.len() {
            let rk = seq[k].root();
            if (rj - rk).abs() < eps_t2 {
                seq.remove(k);
            }
            // Faithful OCCT quirk: k increments even after Remove(k), skipping the shifted element.
            k += 1;
        }
        j += 1;
    }
}

/// Sort `seq` in increasing order of root parameter (`IntTools::SortRoots`).
pub fn sort_roots(seq: &mut [Root], _eps_t: f64) {
    seq.sort_by(|a, b| a.root().partial_cmp(&b.root()).unwrap_or(std::cmp::Ordering::Equal));
}

/// Find the states (before and after) for each root (`IntTools::FindRootStates`).
pub fn find_root_states(seq: &mut [Root], eps_null: f64) {
    for r in seq.iter_mut() {
        let (_t1, _t2, f1, f2) = r.interval();
        match r.root_type() {
            0 => {
                if f1 > 0.0 && f2 < 0.0 {
                    r.set_state_before(State::Out);
                    r.set_state_after(State::In);
                } else {
                    r.set_state_before(State::In);
                    r.set_state_after(State::Out);
                }
            }
            1 => {
                r.set_state_before(State::On);
                r.set_state_after(State::On);
            }
            2 => {
                let absf2 = f2.abs();
                if absf2 < eps_null {
                    r.set_state_after(State::On);
                    if f1 > 0.0 {
                        r.set_state_before(State::Out);
                    } else {
                        r.set_state_before(State::In);
                    }
                } else {
                    r.set_state_before(State::On);
                    if f2 > 0.0 {
                        r.set_state_after(State::Out);
                    } else {
                        r.set_state_after(State::In);
                    }
                }
            }
            _ => {}
        }
    }
}

/// Compute the parameter of point `p` on `curve` (`IntTools::Parameter`).
/// Returns `(status, parameter)` where status is 0 (ok), 1 (unsupported curve), 2 (projection empty).
pub fn parameter(p: &Pnt, curve: &HCurve) -> Result<(i32, f64)> {
    let first = curve.first_parameter();
    let last = curve.last_parameter();
    let gac = GeomAdaptorCurve::new(curve)?;
    match gac.get_type() {
        CurveType::Line => Ok((0, elclib::parameter_lin(&gac.line()?, p))),
        CurveType::Circle => Ok((0, elclib::parameter_circ(&gac.circle()?, p))),
        CurveType::Ellipse => Ok((0, elclib::parameter_elips(&gac.ellipse()?, p))),
        CurveType::Hyperbola => Ok((0, elclib::parameter_hypr(&gac.hyperbola()?, p))),
        CurveType::Parabola => Ok((0, elclib::parameter_parab(&gac.parabola()?, p))),
        CurveType::BezierCurve | CurveType::BSplineCurve => {
            let proj = ProjectPointOnCurve::with_range(p, curve, first, last)?;
            if proj.nb_points() > 0 {
                Ok((0, proj.lower_distance_parameter()?))
            } else {
                Ok((2, 0.0))
            }
        }
        _ => Ok((1, 0.0)),
    }
}

/// Compute local radius of curvature approximation on `[t1, t3]` (`IntTools::GetRadius`).
/// Returns `(status, radius)` where status is 0 (ok), 1 (line), 2 (collinear/confused), -1 (other error).
pub fn get_radius(c: &BRepAdaptorCurve, t1: f64, t3: f64) -> Result<(i32, f64)> {
    let ca = CurveAdaptor::BRep(Box::new(c.clone()));
    let a_type = ca.get_type();
    if a_type == CurveType::Line {
        return Ok((1, 0.0));
    }
    if a_type == CurveType::Circle {
        let circ = ca.circle()?;
        return Ok((0, circ.radius()));
    }
    let t2 = 0.5 * (t1 + t3);
    let p1 = ca.value(t1)?;
    let p2 = ca.value(t2)?;
    let p3 = ca.value(t3)?;
    match gce_make_circ_3p(&p1, &p2, &p3) {
        Ok(circ) => Ok((0, circ.radius())),
        Err(1..=3) => Ok((2, 0.0)),
        Err(_) => Ok((-1, 0.0)),
    }
}

/// Prepare sampling parameter array (`IntTools::PrepareArgs`).
/// Returns `(status, args)` where status is 0 (ok), 1 (`GetRadius` failed), 2 (`QuasiUniformDeflection` failed).
pub fn prepare_args(
    c: &BRepAdaptorCurve,
    t_max: f64,
    t_min: f64,
    discret: i32,
    deflection: f64,
) -> Result<(i32, Vec<f64>)> {
    let mut pars = Vec::new();
    let ca = CurveAdaptor::BRep(Box::new(c.clone()));
    let curve_type = ca.get_type();
    let dt = (t_max - t_min) / (discret as f64);
    let r_flag = dt > 1.0e-5;
    for i in 1..=discret {
        let mut t_current = t_min + ((i - 1) as f64) * dt;
        pars.push(t_current);
        let mut t_next = t_current + dt;
        if i == discret {
            t_next = t_max;
        }
        if !r_flag {
            continue;
        }
        if matches!(
            curve_type,
            CurveType::BSplineCurve
                | CurveType::BezierCurve
                | CurveType::OffsetCurve
                | CurveType::Ellipse
                | CurveType::OtherCurve
        ) {
            continue;
        }
        let (ip, a_r) = get_radius(c, t_current, t_next)?;
        if ip < 0 {
            return Ok((1, Vec::new()));
        }
        if ip == 0 {
            let abs_defl = deflection * a_r;
            let ud = QuasiUniformDeflection::new(&ca, abs_defl, t_current, t_next, GeomShape::C1)?;
            if !ud.is_done() {
                return Ok((2, Vec::new()));
            }
            let nb = ud.nb_points()?;
            if nb > 2 {
                for j in 2..=(nb - 1) {
                    t_current = ud.parameter(j)?;
                    pars.push(t_current);
                }
            }
        }
    }
    pars.push(t_max);
    Ok((0, pars))
}
