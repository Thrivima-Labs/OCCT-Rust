//! BRepTools_NurbsConvertModification (TKBRep/BRepTools/BRepTools_NurbsConvertModification.cxx) and
//! BRepBuilderAPI_NurbsConvert / BRepBuilderAPI_GTransform.
//!
//! Surfaces and 3D curves are converted with GeomConvert (occt-convert), restricted to the face's UV bounds or the
//! edge's range, the knots reparametrised to keep the old parameters. Pcurves of degenerated edges are converted
//! with Geom2dConvert. Not ported: every other pcurve branch of NewCurve2d. They project the 3D curve on the new
//! surface with ProjLib_ComputeApprox (planes) or ProjLib_ComputeApproxOnPolarSurface, and measure the new
//! tolerance with BRepTools::EvalAndUpdateTol (GeomLib_CheckCurveOnSurface); none of the three is ported in any
//! crate. Those branches return `Err(NotImplemented)`, so a shape with a non-degenerated edge on a face is a gap;
//! wires and edges convert fully. The `false` answers of those branches (a B-spline pcurve that needs no
//! conversion) are kept.

use std::cell::RefCell;
use std::sync::Arc;

use occt_approx2::extrema_pc::LocateExtPC;
use occt_brepadaptor::CurveAdaptor;
use occt_geom::geom2d::{Curve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    Curve, GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, RectangularTrimmedSurface, Surface, TrimmedCurve,
};
use occt_gp::{precision as prec, GTrsf, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::brep::{Continuity, CurveRepresentation};
use occt_topo::{Edge, Face, Location, Shape, Vertex};

use super::gtrsf::GTrsfModification;
use super::modification::{Modification, NewSurface};
use super::modifier::Modifier;
use crate::gcpnts::tangential::{cmax, cmin};
use crate::{Error, Result};

/// The old geometry → new geometry map (myMap), keyed by handle identity.
#[derive(Default)]
struct GeomMap {
    curves: Vec<(HCurve, HCurve)>,
    surfaces: Vec<(HSurface, HSurface)>,
}

#[derive(Default)]
pub struct NurbsConvertModification {
    map: RefCell<GeomMap>,
}

const GAP: Error = Error::NotImplemented(
    "BRepTools_NurbsConvertModification::NewCurve2d: ProjLib_ComputeApprox(OnPolarSurface) / BRepTools::EvalAndUpdateTol",
);

/// IsConvert: some pcurve lies on a surface that is not a B-spline or Bezier, or is not itself a B-spline or Bezier.
fn is_convert(e: &Edge) -> bool {
    e.tshape()
        .and_then(|ts| ts.edge_data())
        .map(|te| {
            let mut conv = false;
            for cr in &te.curves {
                if conv {
                    break;
                }
                let (s, pc) = match cr {
                    CurveRepresentation::CurveOnSurface { surface, pcurve, .. } => (surface, pcurve),
                    CurveRepresentation::CurveOnClosedSurface { surface, pcurve, .. } => (surface, pcurve),
                    _ => continue,
                };
                // A null surface is dereferenced by OCCT (IsKind on a null handle); it does not occur on a pcurve.
                conv = !matches!(s.as_deref(), Some(Surface::BSpline(_)) | Some(Surface::Bezier(_)))
                    || !matches!(pc.as_ref(), Curve2d::BSpline(_) | Curve2d::Bezier(_));
            }
            conv
        })
        .unwrap_or(false)
}

fn new_parameter_3d(p: &Pnt, c: &HCurve, first: f64, last: f64, tol: f64, param: f64) -> Result<Option<f64>> {
    let ca = CurveAdaptor::Geom(GeomAdaptorCurve::new(c)?);
    let mut proj = LocateExtPC::new(&ca, first, last, prec::p_confusion())?;
    proj.perform(p, param)?;
    if proj.is_done() {
        let d2 = proj.square_distance()?;
        if d2 < tol * tol {
            return Ok(Some(proj.point()?.parameter()));
        }
    }
    Ok(None)
}

impl NurbsConvertModification {
    pub fn new() -> Self {
        Self::default()
    }

    /// newCurve (static): the converted curve of the edge's 3D curve, transformed by the edge's location.
    fn new_curve_of(&self, e: &Edge) -> Result<Option<(HCurve, f64, f64)>> {
        let (c, l, f, la) = bt::curve(e);
        let Some(c) = c else { return Ok(None) };
        let map = self.map.borrow();
        match map.curves.iter().find(|(k, _)| Arc::ptr_eq(k, &c)) {
            Some((_, v)) => Ok(Some((Arc::new(v.transformed(l.transformation())?), f, la))),
            None => Ok(None),
        }
    }
}

fn change_bounds(knots: &[f64], a: f64, b: f64) -> Vec<f64> {
    let mut k = knots.to_vec();
    occt_bspl::bsplclib::reparametrize(a, b, &mut k);
    k
}

impl Modification for NurbsConvertModification {
    fn new_surface(&self, f: &Face) -> Result<Option<NewSurface>> {
        let (ss, l) = bt::surface(f);
        let Some(ss) = ss else { return Ok(None) };
        if matches!(ss.as_ref(), Surface::BSpline(_) | Surface::Bezier(_)) {
            return Ok(None);
        }
        let mut s: HSurface = ss.clone();
        let (curv_u1, curv_u2, curv_v1, curv_v2) = occt_bnd::brep_bnd_lib::uv_bounds(f)?;
        let tol = bt::tolerance_face(f);
        let tol_par = 0.1 * tol;
        let is_up = s.is_u_periodic();
        let is_vp = s.is_v_periodic();
        let (mut u1, mut u2, mut v1, mut v2) = (curv_u1, curv_u2, curv_v1, curv_v2);
        let (mut su1, mut su2, mut sv1, mut sv2) = s.bounds();
        if (u1 - su1).abs() <= tol_par {
            u1 = su1;
        }
        if (u2 - su2).abs() <= tol_par {
            u2 = su2;
        }
        if (v1 - sv1).abs() <= tol_par {
            v1 = sv1;
        }
        if (v2 - sv2).abs() <= tol_par {
            v2 = sv2;
        }
        if !is_up {
            u1 = cmax(su1, curv_u1);
            u2 = cmin(su2, curv_u2);
        }
        if !is_vp {
            v1 = cmax(sv1, curv_v1);
            v2 = cmin(sv2, curv_v2);
        }
        if is_up {
            let up = s.u_period()?;
            if u2 - u1 > up {
                u2 = u1 + up;
            }
        }
        if is_vp {
            let vp = s.v_period()?;
            if v2 - v1 > vp {
                v2 = v1 + vp;
            }
        }
        if (su1 - u1).abs() > tol || (su2 - u2).abs() > tol || (sv1 - v1).abs() > tol || (sv2 - v2).abs() > tol {
            s = Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::new(s, u1, u2, v1, v2, true, true)?));
        }
        (su1, su2, sv1, sv2) = s.bounds();
        let _ = (su2, sv2);
        let mut bs = occt_convert::geom_convert::surface_to_bspline_surface(&s)?;
        let (utol, vtol) = bs.resolution(tol);
        if (curv_u1 - su1).abs() > utol && !bs.is_u_periodic() {
            let k = change_bounds(bs.u_knots(), u1, u2);
            bs.set_u_knots(1, &k)?;
        }
        if (curv_v1 - sv1).abs() > vtol && !bs.is_v_periodic() {
            let k = change_bounds(bs.v_knots(), v1, v2);
            bs.set_v_knots(1, &k)?;
        }
        let ns: HSurface = Arc::new(Surface::BSpline(bs));
        let mut map = self.map.borrow_mut();
        if !map.surfaces.iter().any(|(k, _)| Arc::ptr_eq(k, &ss)) {
            map.surfaces.push((ss, ns.clone()));
        }
        Ok(Some(NewSurface { surface: Some(ns), loc: l, tol, rev_wires: false, rev_face: false }))
    }

    fn new_curve(&self, e: &Edge) -> Result<Option<(Option<HCurve>, Location, f64)>> {
        let tol = bt::tolerance_edge(e);
        if bt::degenerated(e) {
            return Ok(Some((None, Location::default(), tol)));
        }
        let (caux, l, f, la) = bt::curve(e);
        let Some(caux) = caux else { return Ok(None) };
        if matches!(caux.as_ref(), Curve::BSpline(_) | Curve::Bezier(_)) {
            if is_convert(e) {
                return Ok(Some((Some(Arc::new((*caux).clone())), l, tol)));
            }
            return Ok(None);
        }
        let mut c: HCurve = caux.clone();
        let tol_par = tol * 0.1;
        let keep_whole = if c.is_periodic() {
            let p = c.period()?;
            let d = (la - f).abs();
            (d - p).abs() <= tol_par && la <= p
        } else {
            false
        };
        if !keep_whole {
            c = Arc::new(Curve::Trimmed(TrimmedCurve::new(c, f, la, true, true)?));
        }
        let mut bc = occt_convert::geom_convert::curve_to_bspline_curve(&c, occt_convert::ParameterisationType::TgtThetaOver2)?;
        let (fnew, lnew) = (bc.first_parameter(), bc.last_parameter());
        if !bc.is_periodic() {
            let utol = bc.resolution(tol);
            if (f - fnew).abs() > utol || (la - lnew).abs() > utol {
                let k = change_bounds(bc.knots(), f, la);
                bc.set_knots(&k)?;
            }
        }
        let nc: HCurve = Arc::new(Curve::BSpline(bc));
        let mut map = self.map.borrow_mut();
        if !map.curves.iter().any(|(k, _)| Arc::ptr_eq(k, &caux)) {
            map.curves.push((caux, nc.clone()));
        }
        Ok(Some((Some(nc), l, tol)))
    }

    fn new_point(&self, _: &Vertex) -> Result<Option<(Pnt, f64)>> {
        Ok(None)
    }

    fn new_curve2d(&self, e: &Edge, f: &Face, new_e: &Edge, new_f: Option<&Face>) -> Result<Option<(Option<HCurve2d>, f64)>> {
        let tol = bt::tolerance_edge(e);
        let (base, f2d, l2d, _) = bt::curve_on_surface(e, f);
        let Some(base) = base else { return Err(Error::NullObject("NewCurve2d: no pcurve")) };
        let (c3d, _, _, _) = bt::curve(e);
        let is_convert2d = c3d.as_ref().is_some_and(|c| !matches!(c.as_ref(), Curve::BSpline(_) | Curve::Bezier(_))) || is_convert(e);
        if bt::degenerated(e) {
            let c2d: HCurve2d = if matches!(base.as_ref(), Curve2d::Trimmed(_)) {
                base.clone()
            } else {
                Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(base.clone(), f2d, l2d, true, true)?))
            };
            let bc = occt_convert::geom2d_convert::curve_to_bspline_curve(&c2d, occt_convert::ParameterisationType::TgtThetaOver2)?;
            return Ok(Some((Some(Arc::new(Curve2d::BSpline(bc))), tol)));
        }
        // Both remaining paths trim the pcurve first (Geom2d_TrimmedCurve), so their "B-spline or Bezier pcurve"
        // tests never pass: what is left is projection (a gap) or a `false` for a missing 3D curve.
        let _ = new_f;
        if !occt_brepbuilder::tools::is_really_closed(e, f) {
            let c3 = bt::curve(new_e).0.or(c3d);
            if c3.is_none() {
                return Ok(None);
            }
            return Err(GAP);
        }
        if c3d.is_none() && !is_convert2d {
            return Ok(None);
        }
        Err(GAP)
    }

    fn new_parameter(&self, v: &Vertex, e: &Edge) -> Result<Option<(f64, f64)>> {
        let tol = bt::tolerance_vertex(v);
        if bt::degenerated(e) {
            return Ok(None);
        }
        let pnt = bt::pnt(v);
        let p = bt::parameter(v, e)?;
        match self.new_curve_of(e)? {
            None => Ok(None),
            Some((nc, first, last)) => Ok(new_parameter_3d(&pnt, &nc, first, last, tol, p)?.map(|np| (np, tol))),
        }
    }

    fn continuity(&self, e: &Edge, f1: &Face, f2: &Face, _: &Edge, _: &Face, _: &Face) -> Result<Continuity> {
        Ok(bt::continuity_faces(e, f1, f2))
    }
}

/// BRepBuilderAPI_NurbsConvert(S): the Modifier with a NurbsConvertModification. CorrectVertexTol only acts on
/// edges whose tolerance EvalAndUpdateTol raised, which happens only in the unported pcurve branches.
pub fn nurbs_convert(s: &Shape) -> Result<(Modifier, Shape)> {
    if s.is_null() {
        return Err(Error::NullObject("BRepBuilderAPI_ModifyShape::DoModif"));
    }
    let mut m = Modifier::new(s);
    m.perform(&NurbsConvertModification::new())?;
    let r = if m.is_done() { m.modified_shape(s)?.clone() } else { Shape::default() };
    Ok((m, r))
}

/// BRepBuilderAPI_GTransform(S, T): NurbsConvert, then the Modifier with a GTrsfModification on its result.
pub fn gtransform(s: &Shape, t: &GTrsf) -> Result<Shape> {
    let (_, sl) = nurbs_convert(s)?;
    let mut m = Modifier::new(&sl);
    m.perform(&GTrsfModification::new(t))?;
    Ok(if m.is_done() { m.modified_shape(&sl)?.clone() } else { Shape::default() })
}
