//! BRepCheck_Edge: an edge's curve representations, flags and ranges, and its pcurves on a face against the
//! reference curve (the SameParameter deviation check).
//!
//! Port of BRepCheck_Edge.cxx. `Minimum` picks the reference representation (the first non-null 3D curve, else the
//! first pcurve of a non-degenerated edge) and validates the range; `InContext(face)` compares every pcurve of the
//! edge on the face's surface with the reference through BRepLib_ValidateEdge (23 samples, early exit past the edge
//! tolerance), projecting the 3D curve on the fly on planes that carry no pcurve; `InContext(solid)` counts the faces
//! of the solid that hold the edge.
//!
//! The deviations computed on the way are kept in [`EdgeCheck::deviations`] (OCCT computes the same numbers and
//! drops them); the tests compare them with OCCT's at 0 ulps.

use std::sync::Arc;

use crate::error::{Error, Result};
use crate::result::ResultBase;
use crate::status::{add, Status};
use crate::validate_edge::ValidateEdge;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{
    Curve, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface,
    Surface,
};
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::brep::CurveRepresentation;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum};

/// NCONTROL in BRepCheck_Edge.cxx.
const NCONTROL: i32 = 23;

/// One BRepLib_ValidateEdge run of `InContext(face)`.
#[derive(Clone, Debug)]
pub struct Deviation {
    /// The face (context shape).
    pub face: Shape,
    /// The index of the edge's curve representation compared (in BRep_TEdge::Curves order); for the on-the-fly
    /// projection on a plane, `usize::MAX`.
    pub rep: usize,
    /// 0: the (first) pcurve; 1: the second pcurve of a seam; 2: the projection on a plane without pcurve.
    pub kind: u8,
    /// BRepLib_ValidateEdge::IsDone.
    pub done: bool,
    /// BRepLib_ValidateEdge's computed distance (with the early exit at the edge tolerance, as the check runs it).
    pub distance: f64,
}

/// BRepCheck_Edge
#[derive(Clone, Debug, Default)]
pub struct EdgeCheck {
    pub(crate) base: ResultBase,
    /// myCref: the index of the reference representation in BRep_TEdge::Curves.
    cref: Option<usize>,
    /// myHCurve: the reference curve (GeomAdaptor_Curve of the moved 3D curve, or Adaptor3d_CurveOnSurface).
    hcurve: Option<CurveAdaptor>,
    gctrl: bool,
    is_exact: bool,
    /// Every deviation computed by InContext(face), in order.
    pub deviations: Vec<Deviation>,
}

fn curves_of(e: &Shape) -> Vec<CurveRepresentation> {
    e.tshape().expect("edge").edge_data().expect("BRep_TEdge").curves.clone()
}

fn flags_of(e: &Shape) -> (bool, bool, bool) {
    let te = e.tshape().expect("edge").edge_data().expect("BRep_TEdge");
    (te.degenerated(), te.same_parameter(), te.same_range())
}

/// Geom_Curve: (IsPeriodic, Period, First, Last), read from the basis when the curve is a Geom_TrimmedCurve.
fn range_info(c: &Curve) -> Result<(bool, f64, f64, f64)> {
    let mut periodic = c.is_periodic();
    let mut period = precision::REAL_LAST;
    if periodic {
        period = c.period()?;
    }
    let (mut f, mut l) = (c.first_parameter(), c.last_parameter());
    if let Curve::Trimmed(t) = c {
        let ac = t.basis_curve();
        f = ac.first_parameter();
        l = ac.last_parameter();
        periodic = ac.is_periodic();
        if periodic {
            period = ac.period()?;
        }
    }
    Ok((periodic, period, f, l))
}

/// The same for a Geom2d_Curve.
fn range_info2d(c: &Curve2d) -> Result<(bool, f64, f64, f64)> {
    let mut periodic = c.is_periodic();
    let mut period = precision::REAL_LAST;
    if periodic {
        period = c.period()?;
    }
    let (mut f, mut l) = (c.first_parameter(), c.last_parameter());
    if let Curve2d::Trimmed(t) = c {
        let ac = t.basis_curve();
        f = ac.first_parameter();
        l = ac.last_parameter();
        periodic = ac.is_periodic();
        if periodic {
            period = ac.period()?;
        }
    }
    Ok((periodic, period, f, l))
}

fn transformed_surface(s: &HSurface, t: &occt_gp::Trsf) -> Result<HSurface> {
    let mut c: Surface = (**s).clone();
    c.transform(t)?;
    Ok(Arc::new(c))
}

fn transformed_curve(c: &HCurve, t: &occt_gp::Trsf) -> Result<HCurve> {
    Ok(Arc::new(c.transformed(t)?))
}

/// Adaptor3d_CurveOnSurface(Geom2dAdaptor_Curve(PC, f, l), GeomAdaptor_Surface(S)).
fn curve_on_surface(pc: &HCurve2d, f: f64, l: f64, s: &HSurface) -> Result<CurveOnSurface> {
    let c2 = Geom2dAdaptorCurve::with_bounds(pc, f, l)?;
    let gs = GeomAdaptorSurface::new(s)?;
    Ok(CurveOnSurface::new(Curve2dAdaptor::Geom(c2), SurfaceAdaptor::Geom(gs))?)
}

impl EdgeCheck {
    /// BRepCheck_Edge(E): Init (with Minimum), geometric controls on, approximate method.
    pub fn new(e: &Edge) -> Result<EdgeCheck> {
        let mut r = EdgeCheck::default();
        r.base.init(e);
        r.minimum()?;
        r.gctrl = true;
        r.is_exact = false;
        Ok(r)
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }
    pub fn geometric_controls(&self) -> bool {
        self.gctrl
    }
    pub fn set_geometric_controls(&mut self, b: bool) {
        self.gctrl = b;
    }
    pub fn set_exact_method(&mut self, b: bool) {
        self.is_exact = b;
    }
    pub fn is_exact_method(&self) -> bool {
        self.is_exact
    }
    /// The reference curve (myHCurve), when Minimum found a valid one.
    pub fn reference_curve(&self) -> Option<&CurveAdaptor> {
        self.hcurve.as_ref()
    }
    /// The index of the reference representation (myCref).
    pub fn reference_index(&self) -> Option<usize> {
        self.cref
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    /// SetStatus(S): add S to the edge's own list.
    pub fn set_status(&mut self, s: Status) {
        add(self.base.own_mut(), s);
    }

    /// Minimum
    pub fn minimum(&mut self) -> Result<()> {
        if self.base.min {
            return Ok(());
        }
        let me = self.base.shape.clone();
        self.base.own_mut();
        let mut lst: Vec<Status> = Vec::new();
        self.cref = None;
        let curves = curves_of(&me);
        let (degenerated, same_parameter, same_range) = flags_of(&me);
        if !same_range && same_parameter {
            add(&mut lst, Status::InvalidSameParameterFlag);
        }
        let mut exist = false;
        let mut unique = true;
        for (i, cr) in curves.iter().enumerate() {
            if cr.is_curve3d() {
                if !exist {
                    exist = true;
                } else {
                    unique = false;
                }
                if self.cref.is_none() && cr.curve3d().is_some() {
                    self.cref = Some(i);
                }
            }
        }
        if !exist {
            add(&mut lst, Status::No3DCurve);
        } else if !unique {
            add(&mut lst, Status::Multiple3DCurve);
        }
        if self.cref.is_none() && !degenerated {
            self.cref = curves.iter().position(|cr| cr.is_curve_on_surface());
        } else if self.cref.is_some() && degenerated {
            add(&mut lst, Status::InvalidDegeneratedFlag);
        }
        let r = self.minimum_reference(&me, &curves, &mut lst);
        if r.is_ok() && lst.is_empty() {
            lst.push(Status::NoError);
        }
        *self.base.own_mut() = lst;
        r?;
        self.base.min = true;
        Ok(())
    }

    fn minimum_reference(&mut self, me: &Shape, curves: &[CurveRepresentation], lst: &mut Vec<Status>) -> Result<()> {
        let Some(ci) = self.cref else { return Ok(()) };
        let cr = &curves[ci];
        let eps = precision::p_confusion();
        let g = cr.gcurve().expect("BRep_GCurve");
        let (first, last) = (g.first, g.last);
        if last <= first {
            self.cref = None;
            add(lst, Status::InvalidRange);
            return Ok(());
        }
        if let CurveRepresentation::Curve3D { curve: Some(c), .. } = cr {
            let l = me.location().multiplied(cr.location());
            let trsf = *l.transformation();
            let c3d = transformed_curve(c, &trsf)?;
            let (periodic, period, f, l2) = range_info(&c3d)?;
            if periodic && (last - first > period + eps) {
                self.cref = None;
                add(lst, Status::InvalidRange);
            } else if !periodic && (first < f - eps || last > l2 + eps) {
                self.cref = None;
                add(lst, Status::InvalidRange);
            } else {
                let gac = GeomAdaptorCurve::with_bounds(
                    &c3d,
                    c3d.transformed_parameter(first, &trsf),
                    c3d.transformed_parameter(last, &trsf),
                )?;
                self.hcurve = Some(CurveAdaptor::Geom(gac));
            }
        } else {
            let sref = cr.surface().expect("BRep_CurveOnSurface without surface");
            let sref = transformed_surface(sref, cr.location().transformation())?;
            let pcref = cr.pcurve().expect("pcurve");
            let (periodic, period, f, l2) = range_info2d(pcref)?;
            if periodic && (last - first > period + eps) {
                self.cref = None;
                add(lst, Status::InvalidRange);
            } else if !periodic && (first < f - eps || last > l2 + eps) {
                self.cref = None;
                add(lst, Status::InvalidRange);
            } else {
                let acs = curve_on_surface(pcref, first, last, &sref)?;
                self.hcurve = Some(CurveAdaptor::OnSurface(Box::new(acs)));
            }
        }
        Ok(())
    }

    /// InContext(S) for a wire (nothing), a face (pcurves) or a solid (connexity).
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        if self.base.map.is_bound(s) {
            return Ok(());
        }
        self.base.map.bound(s);
        let me = self.base.shape.clone();
        let tol = bt::tolerance_edge(&Edge::from_shape_unchecked(me.clone()));
        let mut exp = Explorer::find(s, ShapeEnum::Edge);
        while exp.more() {
            if exp.current().is_same(&me) {
                break;
            }
            exp.next();
        }
        if !exp.more() {
            add(self.base.map.bound(s), Status::SubshapeNotInShape);
            return Ok(());
        }
        let mut lst = std::mem::take(self.base.map.bound(s));
        let r = match s.shape_type() {
            ShapeEnum::Face => {
                if self.cref.is_some() {
                    self.in_face(&me, &Face::from_shape_unchecked(s.clone()), tol, &mut lst)
                } else {
                    Ok(true)
                }
            }
            ShapeEnum::Solid => {
                let mut nbconnection = 0;
                let mut ef = Explorer::find(s, ShapeEnum::Face);
                while ef.more() {
                    let mut e2 = Explorer::find(ef.current(), ShapeEnum::Edge);
                    while e2.more() {
                        if e2.current().is_same(&me) {
                            nbconnection += 1;
                        }
                        e2.next();
                    }
                    ef.next();
                }
                let (degenerated, _, _) = flags_of(&me);
                if nbconnection < 2 && !degenerated {
                    add(&mut lst, Status::FreeEdge);
                } else if nbconnection > 2 {
                    add(&mut lst, Status::InvalidMultiConnexity);
                } else {
                    add(&mut lst, Status::NoError);
                }
                Ok(true)
            }
            _ => Ok(true),
        };
        // `Ok(false)`: OCCT returned early, before the final NoError.
        if let Ok(true) = r {
            if lst.is_empty() {
                lst.push(Status::NoError);
            }
        }
        *self.base.map.bound(s) = lst;
        r.map(|_| ())
    }

    /// The FACE case of InContext; `Ok(false)` where OCCT returns early.
    fn in_face(&mut self, me: &Shape, face: &Face, tol: f64, lst: &mut Vec<Status>) -> Result<bool> {
        let ci = self.cref.expect("cref");
        let (_, same_parameter, same_range) = flags_of(me);
        if !same_parameter || !same_range {
            if !same_parameter {
                add(lst, Status::InvalidSameParameterFlag);
            }
            if !same_range {
                add(lst, Status::InvalidSameRangeFlag);
            }
            return Ok(false);
        }
        let hcurve = self.hcurve.as_ref().expect("myHCurve");
        let first = hcurve.first_parameter();
        let last = hcurve.last_parameter();

        let (su, tfloc) = {
            let fd = face.tshape().expect("face").face_data().expect("BRep_TFace");
            (fd.surface.clone(), fd.location.clone())
        };
        let floc = face.location().clone();
        let l = floc.multiplied(&tfloc).predivided(me.location());
        let curves = curves_of(me);
        let le = me.location().multiplied(curves[ci].location());
        let etrsf = *le.transformation();
        let mut pcurvefound = false;
        let eps = precision::p_confusion();
        for (i, cr) in curves.iter().enumerate() {
            if i == ci || !cr.is_curve_on_surface_sl(su.as_ref(), &l) {
                continue;
            }
            pcurvefound = true;
            let g = cr.gcurve().expect("BRep_GCurve");
            let (f, lp) = (g.first, g.last);
            let (mut ff, mut ll) = (f, lp);
            if let Some(c3) = curves[ci].curve3d() {
                ff = c3.transformed_parameter(f, &etrsf);
                ll = c3.transformed_parameter(lp, &etrsf);
            }
            if (ff - first).abs() > eps || (ll - last).abs() > eps {
                add(lst, Status::InvalidSameRangeFlag);
                add(lst, Status::InvalidSameParameterFlag);
            }
            let pc = cr.pcurve().expect("pcurve");
            let (periodic, period, fp, lpp) = range_info2d(pc)?;
            if periodic && (lp - f > period + eps) {
                add(lst, Status::InvalidRange);
                return Ok(false);
            } else if !periodic && (f < fp - eps || lp > lpp + eps) {
                add(lst, Status::InvalidRange);
                return Ok(false);
            }
            if self.gctrl {
                let su = su.as_ref().expect("face surface");
                let sb = transformed_surface(su, floc.multiplied(&tfloc).transformation())?;
                let mut acs = curve_on_surface(pc, f, lp, &sb)?;
                let closed = cr.is_curve_on_closed_surface();
                {
                    let mut ve = ValidateEdge::new(hcurve, &acs, same_parameter);
                    ve.set_exit_if_tolerance_exceeded(tol)?;
                    ve.set_exact_method(self.is_exact);
                    ve.process()?;
                    self.deviations.push(Deviation {
                        face: face.as_shape().clone(),
                        rep: i,
                        kind: 0,
                        done: ve.is_done(),
                        distance: ve.calculated_distance(),
                    });
                    if !ve.is_done() || !ve.check_tolerance(tol)? {
                        if closed {
                            add(lst, Status::InvalidCurveOnClosedSurface);
                        } else {
                            add(lst, Status::InvalidCurveOnSurface);
                        }
                        add(lst, Status::InvalidSameParameterFlag);
                    }
                }
                if closed {
                    let pc2 = cr.pcurve2().expect("pcurve2");
                    let c2 = Geom2dAdaptorCurve::with_bounds(pc2, f, lp)?;
                    let gs = GeomAdaptorSurface::new(&sb)?;
                    acs.load(Curve2dAdaptor::Geom(c2), SurfaceAdaptor::Geom(gs))?;
                    let mut ve = ValidateEdge::new(hcurve, &acs, same_parameter);
                    ve.set_exit_if_tolerance_exceeded(tol)?;
                    ve.set_exact_method(self.is_exact);
                    ve.process()?;
                    self.deviations.push(Deviation {
                        face: face.as_shape().clone(),
                        rep: i,
                        kind: 1,
                        done: ve.is_done(),
                        distance: ve.calculated_distance(),
                    });
                    if !ve.is_done() || !ve.check_tolerance(tol)? {
                        add(lst, Status::InvalidCurveOnClosedSurface);
                        if same_parameter {
                            add(lst, Status::InvalidSameParameterFlag);
                        }
                    }
                }
            }
        }

        if !pcurvefound {
            let plane = match su.as_deref() {
                Some(Surface::Plane(p)) => Some(*p),
                Some(Surface::RectangularTrimmed(t)) => match &**t.basis_surface() {
                    Surface::Plane(p) => Some(*p),
                    _ => None,
                },
                _ => None,
            };
            match plane {
                None => add(lst, Status::NoCurveOnSurface),
                Some(p) => {
                    if self.gctrl {
                        let ph: HSurface = Arc::new(Surface::Plane(p));
                        let ph = transformed_surface(&ph, floc.multiplied(&tfloc).transformation())?;
                        let Surface::Plane(pp) = &*ph else { unreachable!() };
                        let gahs = GeomAdaptorSurface::new(&ph)?;
                        let CurveAdaptor::Geom(gac) = hcurve else {
                            // OCCT down-casts myHCurve (an Adaptor3d_CurveOnSurface here) to GeomAdaptor_Curve and
                            // dereferences the null result.
                            return Err(Error::NotImplemented(
                                "undefined behaviour in OCCT: BRepCheck_Edge projects a curve-on-surface reference",
                            ));
                        };
                        let c3d = gac.curve().expect("GeomAdaptor_Curve::Curve").clone();
                        let trimmed: HCurve = Arc::new(occt_geom::TrimmedCurve::new(c3d, first, last, true, true)?.into());
                        let pos = *pp.pln().position();
                        let proj = occt_extrema::geom_proj_lib::project_on_plane(&trimmed, &pos, pos.direction(), true)?
                            .ok_or(Error::Failure("GeomAdaptor_Curve: null projected curve"))?;
                        let ahcurve = GeomAdaptorCurve::new(&proj)?;
                        let pr = occt_extrema::proj_lib::projected_curve::ProjectedCurve::with_default_tolerance(
                            &gahs, &ahcurve,
                        )?;
                        let pc = pr.make_curve()?;
                        let acs = curve_on_surface(&pc, hcurve.first_parameter(), hcurve.last_parameter(), &ph)?;
                        let mut ve = ValidateEdge::new(hcurve, &acs, same_parameter);
                        ve.set_exit_if_tolerance_exceeded(tol)?;
                        ve.set_exact_method(self.is_exact);
                        ve.process()?;
                        self.deviations.push(Deviation {
                            face: face.as_shape().clone(),
                            rep: usize::MAX,
                            kind: 2,
                            done: ve.is_done(),
                            distance: ve.calculated_distance(),
                        });
                        if !ve.is_done() || !ve.check_tolerance(tol)? {
                            add(lst, Status::InvalidCurveOnSurface);
                        }
                    }
                }
            }
        }
        Ok(true)
    }

    /// Tolerance(): sqrt of the largest squared distance between the first representation and the others at 23
    /// parameters, times 1.05 (Precision::Confusion with at most one representation; infinite on infinite points).
    pub fn tolerance(&self) -> Result<f64> {
        let me = &self.base.shape;
        let curves = curves_of(me);
        let (degenerated, _, _) = flags_of(me);
        let mut nb_rep = curves.len() as i32;
        if nb_rep <= 1 {
            return Ok(precision::confusion());
        }
        let mut the_rep: Vec<Option<CurveAdaptor>> = vec![None; (nb_rep * 2 + 1) as usize];
        let (first, last) = match &self.hcurve {
            Some(h) => (h.first_parameter(), h.last_parameter()),
            None => bt::range(&Edge::from_shape_unchecked(me.clone())),
        };
        let mut i_rep: i32 = 1;
        for cr in &curves {
            if cr.is_curve3d() && !degenerated {
                let loc = me.location().multiplied(cr.location());
                let c = cr.curve3d().ok_or(Error::Failure("Standard_NullObject: BRepCheck_Edge::Tolerance"))?;
                let c3d = transformed_curve(c, loc.transformation())?;
                let gac = GeomAdaptorCurve::with_bounds(&c3d, first, last)?;
                let mut it = i_rep;
                if i_rep > 1 {
                    the_rep[i_rep as usize] = the_rep[1].clone();
                    it = 1;
                }
                the_rep[it as usize] = Some(CurveAdaptor::Geom(gac));
                i_rep += 1;
            } else if cr.is_curve_on_surface() {
                {
                    let loc = me.location().multiplied(cr.location());
                    let sref = transformed_surface(cr.surface().expect("surface"), loc.transformation())?;
                    let acs = curve_on_surface(cr.pcurve().expect("pcurve"), first, last, &sref)?;
                    the_rep[i_rep as usize] = Some(CurveAdaptor::OnSurface(Box::new(acs)));
                    i_rep += 1;
                }
                if cr.is_curve_on_closed_surface() {
                    let sref = transformed_surface(cr.surface().expect("surface"), cr.location().transformation())?;
                    let acs = curve_on_surface(cr.pcurve2().expect("pcurve2"), first, last, &sref)?;
                    the_rep[i_rep as usize] = Some(CurveAdaptor::OnSurface(Box::new(acs)));
                    i_rep += 1;
                    nb_rep += 1;
                }
            } else {
                nb_rep -= 1;
            }
        }
        let rep = |i: i32| -> Result<&CurveAdaptor> {
            the_rep
                .get(i as usize)
                .and_then(|r| r.as_ref())
                .ok_or(Error::Failure("BRepCheck_Edge::Tolerance: null representation"))
        };
        let mut tol_cal = 0.;
        for i in 0..NCONTROL {
            let prm = ((NCONTROL - 1 - i) as f64 * first + i as f64 * last) / (NCONTROL - 1) as f64;
            let tol2 = 0.;
            let center = rep(1)?.value(prm)?;
            if precision::is_infinite(center.x()) || precision::is_infinite(center.y()) || precision::is_infinite(center.z())
            {
                return Ok(precision::infinite());
            }
            for ir in 2..=nb_rep {
                let oth = rep(ir)?.value(prm)?;
                if precision::is_infinite(oth.x()) || precision::is_infinite(oth.y()) || precision::is_infinite(oth.z()) {
                    return Ok(precision::infinite());
                }
                let dist2 = center.square_distance(&oth);
                if dist2 > tol_cal {
                    tol_cal = dist2;
                }
            }
            if tol2 > tol_cal {
                tol_cal = tol2;
            }
        }
        Ok(tol_cal.sqrt() * 1.05)
    }

    /// CheckPolygonOnTriangulation(E): occt-topo keeps no polygons on triangulations, so there is nothing to check
    /// (OCCT returns NoError as well when the edge has none).
    pub fn check_polygon_on_triangulation(&self, _e: &Edge) -> Status {
        Status::NoError
    }
}
