//! BRepTools_NurbsConvertModification (TKBRep/BRepTools/BRepTools_NurbsConvertModification.cxx) and
//! BRepBuilderAPI_NurbsConvert / BRepBuilderAPI_GTransform.
//!
//! Surfaces and 3D curves are converted with GeomConvert (occt-convert), restricted to the face's UV bounds or the
//! edge's range, the knots reparametrised to keep the old parameters. Pcurves of degenerated edges are converted
//! with Geom2dConvert. The other pcurves are projected anew on the new surface: ProjLib_ComputeApprox on a plane,
//! ProjLib_ComputeApproxOnPolarSurface otherwise, and each new tolerance is measured with BRepTools::EvalAndUpdateTol
//! (GeomLib_CheckCurveOnSurface). Those three live in occt-projapprox, which depends on this crate, so they come in
//! through a [`PCurveProjector`]: occt-projapprox's `brep_convert` gives one and wraps [`nurbs_convert_with`] and
//! [`gtransform_with`]. Without a projector those branches return `Err(NotImplemented)` as before (so a shape with
//! a non-degenerated edge on a face needs one); wires and edges convert fully either way.

use std::cell::RefCell;
use std::sync::Arc;

use occt_approx2::extrema_pc::LocateExtPC;
use occt_brepadaptor::CurveAdaptor;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    Curve, GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, RectangularTrimmedSurface, Surface, TrimmedCurve,
};
use occt_gp::{precision as prec, GTrsf, Pnt, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::brep::{Continuity, CurveRepresentation};
use occt_topo::{Edge, Face, Location, Shape, ShapeEnum, Vertex};

use super::gtrsf::GTrsfModification;
use super::modification::{Modification, NewSurface};
use super::modifier::Modifier;
use crate::reshape::ReShape;
use crate::gcpnts::tangential::{cmax, cmin};
use crate::{Error, Result};

/// The old geometry → new geometry map (myMap), keyed by handle identity.
#[derive(Default)]
struct GeomMap {
    curves: Vec<(HCurve, HCurve)>,
    surfaces: Vec<(HSurface, HSurface)>,
}

/// GeomLib_CheckCurveOnSurface's answer: whether it is done, its error status, and the largest distance found.
#[derive(Clone, Copy, Debug)]
pub struct CurveOnSurfaceCheck {
    pub is_done: bool,
    pub error_status: i32,
    pub max_distance: f64,
}

/// The curve projections NewCurve2d makes, from the crates above this one (occt-projapprox). Each takes the curves
/// with the ranges OCCT gives their adaptors.
pub trait PCurveProjector {
    /// ProjLib_ComputeApprox(GeomAdaptor_Curve(c3d, f3d, l3d), GeomAdaptor_Surface(plane), tol): its BSpline, else its
    /// Bezier converted to a B-spline.
    fn on_plane(&self, c3d: &HCurve, f3d: f64, l3d: f64, plane: &HSurface, tol: f64) -> Result<HCurve2d>;
    /// ProjLib_ComputeApproxOnPolarSurface(Geom2dAdaptor_Curve(init, f2d, l2d), GeomAdaptor_Curve(c3d, f3d, l3d),
    /// GeomAdaptor_Surface(s, u1, u2, v1, v2), tol): its BSpline, or None when it is not done.
    fn on_polar(&self, init: (&HCurve2d, f64, f64), c3d: (&HCurve, f64, f64), s: &HSurface, uv: [f64; 4], tol: f64)
        -> Result<Option<HCurve2d>>;
    /// The same with the two pcurves of a seam: (BSpline, Curve2d), or None when it is not done.
    fn on_polar_seam(
        &self,
        init: (&HCurve2d, f64, f64),
        init_bis: (&HCurve2d, f64, f64),
        c3d: (&HCurve, f64, f64),
        s: &HSurface,
        uv: [f64; 4],
        tol: f64,
    ) -> Result<Option<(HCurve2d, HCurve2d)>>;
    /// GeomLib_CheckCurveOnSurface(GeomAdaptor_Curve(c3d, first, last)) performed on
    /// Adaptor3d_CurveOnSurface(Geom2dAdaptor_Curve(c2d, first, last), GeomAdaptor_Surface(s)).
    fn check_curve_on_surface(&self, c3d: &HCurve, c2d: &HCurve2d, s: &HSurface, first: f64, last: f64)
        -> Result<CurveOnSurfaceCheck>;
}

#[derive(Default)]
pub struct NurbsConvertModification {
    map: RefCell<GeomMap>,
    projector: Option<Arc<dyn PCurveProjector>>,
    /// myled / mylcu: the seam edges met once and the 2D curves kept for their second pass. As in OCCT the two
    /// lists are walked together; mylcu can grow without myled.
    led: RefCell<Vec<Edge>>,
    lcu: RefCell<Vec<HCurve2d>>,
    /// myUpdatedEdges: the new edges whose tolerance EvalAndUpdateTol raised.
    updated_edges: RefCell<Vec<Edge>>,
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

/// BRepTools::EvalAndUpdateTol: the largest distance between `c3d` and `c2d` on `s` over [f, l] (sampled where the
/// check cannot run), and the edge's tolerance raised to it if lower. Returns the tolerance.
fn eval_and_update_tol(
    pr: &dyn PCurveProjector,
    e: &Edge,
    c3d: &HCurve,
    c2d: &HCurve2d,
    s: &HSurface,
    f: f64,
    l: f64,
) -> Result<f64> {
    let mut newtol = 0.0;
    let (mut first, mut last) = (f, l);
    if !c3d.is_periodic() {
        first = cmax(first, c3d.first_parameter());
        last = cmin(last, c3d.last_parameter());
    }
    if !c2d.is_periodic() {
        first = cmax(first, c2d.first_parameter());
        last = cmin(last, c2d.last_parameter());
    }
    let ct = pr.check_curve_on_surface(c3d, c2d, s, first, last)?;
    if ct.is_done {
        newtol = ct.max_distance;
    } else if ct.error_status == 3 || (ct.error_status == 2 && (c3d.is_periodic() || c2d.is_periodic())) {
        // Try to estimate by sample points.
        let nbint = 22;
        let dt = cmax((last - first) / nbint as f64, prec::confusion());
        let mut dmax: f64 = 0.0;
        let mut cnt = 0;
        let mut t = first;
        let sq = |t: f64| -> Result<f64> {
            let p2 = c2d.value(t)?;
            let pc = c3d.value(t)?;
            Ok(s.value(p2.x(), p2.y())?.square_distance(&pc))
        };
        while t <= last {
            cnt += 1;
            let d = sq(t)?;
            if d > dmax {
                dmax = d;
            }
            t += dt;
        }
        if cnt < nbint + 1 {
            let d = sq(last)?;
            if d > dmax {
                dmax = d;
            }
        }
        newtol = 1.2 * dmax.sqrt();
    }
    let mut tol = bt::tolerance_edge(e);
    if newtol > tol {
        tol = newtol;
        occt_topo::Builder.update_edge_tol(e, tol)?;
    }
    Ok(tol)
}

/// The margins NewCurve2d widens a polar surface's bounds by: a tenth of each range, less on a periodic direction
/// whose period would be overrun.
fn polar_bounds(s: &HSurface) -> Result<[f64; 4]> {
    let (uinf, usup, vinf, vsup) = s.bounds();
    let mut u = (usup - uinf) * 0.1;
    let mut v = (vsup - vinf) * 0.1;
    if s.is_u_periodic() {
        let uperiod = s.u_period()?;
        if uperiod < usup + 2.0 * u - uinf {
            u = if uperiod <= usup - uinf { 0.0 } else { (uperiod - (usup - uinf)) * 0.5 };
        }
    }
    if s.is_v_periodic() {
        let vperiod = s.v_period()?;
        if vperiod < vsup + 2.0 * v - vinf {
            v = if vperiod <= vsup - vinf { 0.0 } else { (vperiod - (vsup - vinf)) * 0.5 };
        }
    }
    Ok([uinf - u, usup + u, vinf - v, vsup + v])
}

impl NurbsConvertModification {
    pub fn new() -> Self {
        Self::default()
    }

    /// The modification with the projections NewCurve2d needs for pcurves on faces.
    pub fn with_projector(projector: Arc<dyn PCurveProjector>) -> Self {
        Self { projector: Some(projector), ..Self::default() }
    }

    /// GetUpdatedEdges.
    pub fn updated_edges(&self) -> Vec<Edge> {
        self.updated_edges.borrow().clone()
    }

    fn projector(&self) -> Result<&dyn PCurveProjector> {
        self.projector.as_deref().ok_or(GAP)
    }

    /// EvalAndUpdateTol, the tolerance raised and the edge recorded when it grows past `tol`.
    #[allow(clippy::too_many_arguments)]
    fn updated_tol(&self, new_e: &Edge, c3d: &HCurve, c2d: &HCurve2d, s: &HSurface, f: f64, l: f64, tol: f64) -> Result<f64> {
        let new_tol = eval_and_update_tol(self.projector()?, new_e, c3d, c2d, s, f, l)?;
        if new_tol > tol {
            self.updated_edges.borrow_mut().push(new_e.clone());
            return Ok(new_tol);
        }
        Ok(tol)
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
        let (base, mut f2d, mut l2d, _) = bt::curve_on_surface(e, f);
        let Some(base) = base else { return Err(Error::NullObject("NewCurve2d: no pcurve")) };
        let (c3d0, _, f3d0, l3d0) = bt::curve(e);
        let is_convert2d =
            c3d0.as_ref().is_some_and(|c| !matches!(c.as_ref(), Curve::BSpline(_) | Curve::Bezier(_))) || is_convert(e);
        let is_bspline_or_bezier = |c: &HCurve2d| matches!(c.as_ref(), Curve2d::BSpline(_) | Curve2d::Bezier(_));
        let to_bspline = |c: &HCurve2d| -> Result<HCurve2d> {
            let bc = occt_convert::geom2d_convert::curve_to_bspline_curve(c, occt_convert::ParameterisationType::TgtThetaOver2)?;
            Ok(Arc::new(Curve2d::BSpline(bc)))
        };
        let trimmed = |c: &HCurve2d, a: f64, b: f64| -> Result<HCurve2d> {
            Ok(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c.clone(), a, b, true, true)?)))
        };
        if bt::degenerated(e) {
            let c2d = if matches!(base.as_ref(), Curve2d::Trimmed(_)) { base.clone() } else { trimmed(&base, f2d, l2d)? };
            return Ok(Some((Some(to_bspline(&c2d)?), tol)));
        }
        let new_f = new_f.filter(|nf| !nf.as_shape().is_null());
        // BRep_Tool::Surface(F): with the face's location applied.
        let surface_of = |face: &Face| -> Result<HSurface> {
            bt::surface_transformed(face)?.ok_or(Error::NullObject("NewCurve2d: face without surface"))
        };
        if !occt_brepbuilder::tools::is_really_closed(e, f) {
            let mut c2d = match base.as_ref() {
                Curve2d::Trimmed(tc) => tc.basis_curve().clone(),
                _ => base.clone(),
            };
            let (fc, lc) = (c2d.first_parameter(), c2d.last_parameter());
            if !c2d.is_periodic() {
                if fc - f2d > prec::p_confusion() {
                    f2d = fc;
                }
                if l2d - lc > prec::p_confusion() {
                    l2d = lc;
                }
            }
            c2d = trimmed(&c2d, f2d, l2d)?;

            let (mut c3d, mut f3d, mut l3d) = bt::curve_transformed(new_e)?;
            if c3d.is_none() {
                (c3d, f3d, l3d) = bt::curve_transformed(e)?;
            }
            let Some(c3d) = c3d else { return Ok(None) };

            let mut s = surface_of(f)?;
            if !matches!(s.as_ref(), Surface::Plane(_)) {
                match new_f {
                    None => {
                        if is_bspline_or_bezier(&c2d) {
                            if is_convert2d {
                                let curve2d: HCurve2d = Arc::new((*c2d).clone());
                                let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                                return Ok(Some((Some(curve2d), tol)));
                            }
                            return Ok(None);
                        }
                    }
                    Some(nf) => {
                        if let Ok(Some(ns)) = bt::surface_transformed(nf) {
                            s = ns;
                        }
                    }
                }
            } else {
                // A plane keeps its parametrisation.
                let curve2d = self.projector()?.on_plane(&c3d, f3d, l3d, &s, tol)?;
                let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                return Ok(Some((Some(curve2d), tol)));
            }

            let uv = polar_bounds(&s)?;
            match self.projector()?.on_polar((&c2d, f2d, l2d), (&c3d, f3d, l3d), &s, uv, tol)? {
                Some(mut curve2d) => {
                    if s.is_u_periodic() || s.is_v_periodic() {
                        // The surface is periodic: bring the new curve into the old one's period.
                        let mut min_dist = prec::infinite();
                        if s.is_u_periodic() {
                            min_dist = cmin(0.5 * s.u_period()?, min_dist);
                        }
                        if s.is_v_periodic() {
                            min_dist = cmin(0.5 * s.v_period()?, min_dist);
                        }
                        min_dist *= min_dist;
                        let pf = c2d.value(f2d)?;
                        let new_pf = curve2d.value(f2d)?;
                        let t = Vec2d::from_points(&new_pf, &pf);
                        if t.square_magnitude() > min_dist {
                            let mut moved = (*curve2d).clone();
                            moved.translate(&t)?;
                            curve2d = Arc::new(moved);
                        }
                    }
                    let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                    Ok(Some((Some(curve2d), tol)))
                }
                None => {
                    let curve2d = to_bspline(&c2d)?;
                    let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                    Ok(Some((Some(curve2d), tol)))
                }
            }
        } else {
            let found = self.led.borrow().iter().position(|x| x.is_same(e.as_shape()));
            if let Some(i) = found {
                // The second pass over a seam: the curve kept on the first.
                let kept = self.lcu.borrow().get(i).cloned();
                let Some(c2d) = kept else { return Ok(None) };
                if !is_bspline_or_bezier(&c2d) {
                    return Ok(None);
                }
                return Ok(Some((Some(to_bspline(&c2d)?), tol)));
            }
            let c2d = trimmed(&base, f2d, l2d)?;
            let mut e_rev = e.clone();
            e_rev.reverse();
            let (bis, f2d_bis, l2d_bis, _) = bt::curve_on_surface(&e_rev, f);
            let bis = bis.ok_or(Error::NullObject("NewCurve2d: seam without its second pcurve"))?;
            let c2d_bis = trimmed(&bis, f2d_bis, l2d_bis)?;

            let Some(c3d_e) = c3d0 else {
                if is_convert2d {
                    // OCCT dereferences the missing 3D curve in EvalAndUpdateTol.
                    return Err(Error::NullObject("NewCurve2d: seam without a 3D curve"));
                }
                return Ok(None);
            };
            let _ = (c3d_e, f3d0, l3d0);
            // OCCT takes the new edge's curve with no fallback (and dereferences a null one).
            let (c3d, f3d, l3d) = match bt::curve_transformed(new_e)? {
                (Some(nc), nf3, nl3) => (nc, nf3, nl3),
                _ => return Err(Error::NullObject("NewCurve2d: the new seam edge has no 3D curve")),
            };
            let mut s = surface_of(f)?;
            match new_f {
                None => {
                    self.lcu.borrow_mut().push(c2d_bis.clone());
                    if is_bspline_or_bezier(&c2d) {
                        if is_convert2d {
                            let curve2d: HCurve2d = Arc::new((*c2d).clone());
                            let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                            return Ok(Some((Some(curve2d), tol)));
                        }
                        return Ok(None);
                    }
                }
                Some(nf) => s = surface_of(nf)?,
            }
            let uv = polar_bounds(&s)?;
            self.led.borrow_mut().push(e.clone());
            let projected =
                self.projector()?.on_polar_seam((&c2d, f2d, l2d), (&c2d_bis, f2d_bis, l2d_bis), (&c3d, f3d, l3d), &s, uv, tol)?;
            match projected {
                Some((curve2d, second)) => {
                    self.lcu.borrow_mut().push(second);
                    let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                    Ok(Some((Some(curve2d), tol)))
                }
                None => {
                    let curve2d = to_bspline(&c2d)?;
                    let tol = self.updated_tol(new_e, &c3d, &curve2d, &s, f3d, l3d, tol)?;
                    self.lcu.borrow_mut().push(c2d_bis);
                    Ok(Some((Some(curve2d), tol)))
                }
            }
        }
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

/// BRepBuilderAPI_NurbsConvert(S): the Modifier with a NurbsConvertModification and no projector (pcurves on faces
/// are a gap; see [`nurbs_convert_with`]).
pub fn nurbs_convert(s: &Shape) -> Result<(Modifier, Shape)> {
    if s.is_null() {
        return Err(Error::NullObject("BRepBuilderAPI_ModifyShape::DoModif"));
    }
    let mut m = Modifier::new(s);
    m.perform(&NurbsConvertModification::new())?;
    let r = if m.is_done() { m.modified_shape(s)?.clone() } else { Shape::default() };
    Ok((m, r))
}

/// BRepBuilderAPI_NurbsConvert(S) with `projector` for the pcurves on faces, then CorrectVertexTol: each vertex of
/// an edge whose tolerance grew takes that tolerance (a vertex of the input is replaced by a new one, the others are
/// updated in place). Returns the converted shape.
pub fn nurbs_convert_with(s: &Shape, projector: Arc<dyn PCurveProjector>) -> Result<Shape> {
    if s.is_null() {
        return Err(Error::NullObject("BRepBuilderAPI_ModifyShape::DoModif"));
    }
    let modif = NurbsConvertModification::with_projector(projector);
    let mut m = Modifier::new(s);
    m.perform(&modif)?;
    if !m.is_done() {
        return Ok(Shape::default());
    }
    let mut shape = m.modified_shape(s)?.clone();

    let mut init_vertices = occt_topo::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Vertex, &mut init_vertices);
    let bb = occt_topo::Builder;
    let mut replaced: Vec<(Shape, Vertex)> = Vec::new();
    for e in modif.updated_edges() {
        let etol = bt::tolerance_edge(&e);
        let mut it = occt_topo::topods::Iterator::new(e.as_shape(), true, true);
        while it.more() {
            let v = Vertex::from_shape_unchecked(it.value().clone());
            it.next();
            if init_vertices.contains(v.as_shape()) {
                if let Some((_, nv)) = replaced.iter().find(|(k, _)| k.is_same(v.as_shape())) {
                    bb.update_vertex_tol(nv, etol + occt_math::poly::epsilon(etol))?;
                } else if bt::tolerance_vertex(&v) < etol {
                    let mut nv = bb.make_vertex(&bt::pnt(&v), etol + occt_math::poly::epsilon(etol));
                    nv.set_orientation(v.orientation());
                    replaced.push((v.as_shape().clone(), nv));
                }
            } else {
                bb.update_vertex_tol(&v, etol + occt_math::poly::epsilon(etol))?;
            }
        }
    }
    if !replaced.is_empty() {
        let mut subs = ReShape::new();
        for (old, new) in &replaced {
            subs.replace(old, new.as_shape());
        }
        shape = subs.apply(&shape, ShapeEnum::Shape)?;
    }
    Ok(shape)
}

/// BRepBuilderAPI_GTransform(S, T): NurbsConvert, then the Modifier with a GTrsfModification on its result.
pub fn gtransform(s: &Shape, t: &GTrsf) -> Result<Shape> {
    let (_, sl) = nurbs_convert(s)?;
    let mut m = Modifier::new(&sl);
    m.perform(&GTrsfModification::new(t))?;
    Ok(if m.is_done() { m.modified_shape(&sl)?.clone() } else { Shape::default() })
}

/// BRepBuilderAPI_GTransform(S, T) with `projector` for the NurbsConvert's pcurves on faces.
pub fn gtransform_with(s: &Shape, t: &GTrsf, projector: Arc<dyn PCurveProjector>) -> Result<Shape> {
    let sl = nurbs_convert_with(s, projector)?;
    if sl.is_null() {
        return Ok(sl);
    }
    let mut m = Modifier::new(&sl);
    m.perform(&GTrsfModification::new(t))?;
    Ok(if m.is_done() { m.modified_shape(&sl)?.clone() } else { Shape::default() })
}
