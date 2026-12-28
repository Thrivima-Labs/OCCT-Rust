//! Private helper ports used by `occt-brepfill`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! - `remove_locations_compound`: port of `ShapeUpgrade_RemoveLocations.cxx`
//! - `GeomConvertApproxCurve`: port of `GeomConvert_ApproxCurve.cxx` (follow-up: move to `occt-convert`/`occt-projapprox`)
//! - `edge_to_bspline`: shared helper from `BRepFill_NSections.cxx` / `BRepOffsetAPI_ThruSections.cxx`
//! - `brep_lprop_continuity`: port of `BRepLProp::Continuity` for two `BRepAdaptorCurve`s
//! - `GcBRepCurve`: `GcCurve` adapter wrapping `BRepAdaptorCurve` (follow-up: move to `occt-brepbuilder2`)

use std::collections::HashMap;
use std::sync::Arc;

use occt_approx2::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepbuilder2::gcpnts::curve::{GcCurve, PolyFacts};
use occt_bspl::bsplclib::reparametrize;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_geom::geom2d::{Curve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    BSplineCurve, Circle, Curve, CurveType, Ellipse, GeomAdaptorCurve, GeomCurve, HCurve,
    Shape as GeomShape, Surface, TrimmedCurve,
};
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::{Ax2, Ax3, Pnt, Trsf, Vec3, XYZ};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp;
use occt_topo::top_loc::Location;
use occt_topo::topods::{Builder, Edge, Face, Iterator as TIterator, Shape, Vertex, Wire};

use crate::{Error, Result};

// ---------------------------------------------------------------------------
// Shape identity key (for HashMaps / deduplication)
// ---------------------------------------------------------------------------

/// A sub-shape as it stands (TopTools_ShapeMapHasher): its body and its placement. One section
/// lofted three times, or the two ends of an extrusion, share a body.
pub(crate) type ShapeKey = (usize, u64);

#[inline]
pub(crate) fn shape_key(s: &Shape) -> ShapeKey {
    (s.tshape_addr(), s.location().hash_code())
}

// ---------------------------------------------------------------------------
// GcCurve wrapper for BRepAdaptorCurve (delegates to GeomAdaptorCurve)
// ---------------------------------------------------------------------------

/// Wraps a `BRepAdaptorCurve` so it implements `occt_brepbuilder2::gcpnts::curve::GcCurve`.
pub(crate) struct GcBRepCurve(pub(crate) BRepAdaptorCurve);

fn b2_err(e: impl std::fmt::Display) -> occt_brepbuilder2::Error {
    occt_brepbuilder2::Error::Failure(Box::leak(e.to_string().into_boxed_str()))
}

impl GcCurve for GcBRepCurve {
    const IS_3D: bool = true;
    #[inline]
    fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    #[inline]
    fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    #[inline]
    fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    fn nb_intervals(&self, s: GeomShape) -> occt_brepbuilder2::Result<i32> {
        self.0.nb_intervals(s).map_err(b2_err)
    }
    fn intervals(&self, s: GeomShape) -> occt_brepbuilder2::Result<Vec<f64>> {
        self.0.intervals(s).map_err(b2_err)
    }
    fn resolution(&self, r: f64) -> occt_brepbuilder2::Result<f64> {
        self.0.resolution(r).map_err(b2_err)
    }
    fn is_periodic(&self) -> occt_brepbuilder2::Result<bool> {
        self.0.is_periodic().map_err(b2_err)
    }
    fn is_rational(&self) -> occt_brepbuilder2::Result<bool> {
        if self.0.is_3d_curve() {
            GcCurve::is_rational(self.0.curve())
        } else {
            Ok(false)
        }
    }
    fn degree(&self) -> occt_brepbuilder2::Result<i32> {
        if self.0.is_3d_curve() {
            GcCurve::degree(self.0.curve())
        } else {
            self.0.degree().map_err(b2_err)
        }
    }
    fn nb_poles(&self) -> occt_brepbuilder2::Result<i32> {
        if self.0.is_3d_curve() {
            GcCurve::nb_poles(self.0.curve())
        } else {
            self.0.nb_poles().map_err(b2_err)
        }
    }
    fn circle_radius(&self) -> occt_brepbuilder2::Result<f64> {
        self.0.circle().map(|c| c.radius()).map_err(b2_err)
    }
    fn d0(&self, u: f64) -> occt_brepbuilder2::Result<Pnt> {
        self.0.d0(u).map_err(b2_err)
    }
    fn d1(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3)> {
        let d = self.0.d1(u).map_err(b2_err)?;
        Ok((d.p, d.d1))
    }
    fn d2(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3, Vec3)> {
        let d = self.0.d2(u).map_err(b2_err)?;
        Ok((d.p, d.d1, d.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        self.0.dn(u, n).map_err(b2_err)
    }
    fn bezier_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        if self.0.is_3d_curve() {
            GcCurve::bezier_facts(self.0.curve())
        } else {
            let bz = self.0.bezier().map_err(b2_err)?;
            Ok(PolyFacts {
                nb_poles: bz.nb_poles(),
                degree: bz.degree(),
                rational: bz.is_rational(),
                first_parameter: 0.0,
            })
        }
    }
    fn bspline_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        if self.0.is_3d_curve() {
            GcCurve::bspline_facts(self.0.curve())
        } else {
            let bs = self.0.bspline().map_err(b2_err)?;
            Ok(PolyFacts {
                nb_poles: bs.nb_poles(),
                degree: bs.degree(),
                rational: bs.is_rational(),
                first_parameter: bs.first_parameter(),
            })
        }
    }
    fn bezier_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        if self.0.is_3d_curve() {
            GcCurve::bezier_dn(self.0.curve(), u, n)
        } else {
            let bz = self.0.bezier().map_err(b2_err)?;
            bz.dn(u, n).map_err(b2_err)
        }
    }
    fn bspline_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        if self.0.is_3d_curve() {
            GcCurve::bspline_dn(self.0.curve(), u, n)
        } else {
            let bs = self.0.bspline().map_err(b2_err)?;
            bs.dn(u, n).map_err(b2_err)
        }
    }
}

// ---------------------------------------------------------------------------
// ShapeUpgrade_RemoveLocations (for TopAbs_COMPOUND level)
// ---------------------------------------------------------------------------

/// Port of `ShapeUpgrade_RemoveLocations` with `SetRemoveLevel(TopAbs_COMPOUND)`.
pub(crate) fn remove_locations_compound(shape: &Shape) -> Result<Shape> {
    if shape.is_null() {
        return Ok(shape.clone());
    }
    let mut map: HashMap<ShapeKey, Shape> = HashMap::new();
    let st = shape.shape_type();
    let is_remove_loc = ShapeEnum::Compound as i32 <= st as i32;
    let (_, res) = make_new_shape_no_loc(shape, None, is_remove_loc, &mut map)?;
    Ok(res)
}

fn make_new_shape_no_loc(
    shape: &Shape,
    anc_shape: Option<&Face>,
    the_remove_loc: bool,
    map: &mut HashMap<ShapeKey, Shape>,
) -> Result<(bool, Shape)> {
    if shape.is_null() {
        return Ok((false, shape.clone()));
    }
    let b = Builder;
    let shtype = shape.shape_type();
    let mut a_shape = shape.clone();
    if !the_remove_loc && !shape.location().is_identity() {
        a_shape = shape.located(Location::default());
    }
    let key = shape_key(&a_shape);
    let is_bound = map.contains_key(&key);
    let mut a_new_shape = if is_bound {
        let mut s = map[&key].clone();
        s = s.oriented(shape.orientation());
        if !the_remove_loc && !shape.location().is_identity() {
            s = s.located(shape.location().clone());
        }
        if shtype != ShapeEnum::Edge {
            return Ok((true, s));
        }
        s
    } else {
        Shape::default()
    };

    let mut is_remove_loc = the_remove_loc;
    if !the_remove_loc {
        is_remove_loc = ShapeEnum::Compound as i32 <= shtype as i32;
    }

    let mut a_rebuild = false;
    let face_holder: Option<Face>;
    let anc_for_children: Option<&Face> = if shtype == ShapeEnum::Face {
        face_holder = occt_topo::topods::face(&a_shape).ok();
        face_holder.as_ref()
    } else {
        anc_shape
    };

    if is_remove_loc
        && (!a_shape.location().is_identity()
            || shtype == ShapeEnum::Edge
            || shtype == ShapeEnum::Face)
    {
        if shtype == ShapeEnum::Face {
            let old_face = occt_topo::topods::face(&a_shape)?;
            let (surf_opt, loc) = tool::surface(&old_face);
            if !loc.is_identity() {
                if let Some(surf) = surf_opt {
                    let new_surf = surf.transformed(loc.transformation())?;
                    let nf = b.make_face(Some(Arc::new(new_surf)), tool::tolerance_face(&old_face));
                    a_new_shape = nf.into_shape();
                    map.insert(key, a_new_shape.clone());
                    a_rebuild = true;
                }
            }
        } else if shtype == ShapeEnum::Edge {
            let old_edge = occt_topo::topods::edge(&a_shape)?;
            let anew_edge = if is_bound {
                occt_topo::topods::edge(&a_new_shape)?
            } else {
                let (c3d_opt, loc, f3d, l3d) = tool::curve(&old_edge);
                let ne = b.make_edge_empty();
                if let Some(c3d) = c3d_opt {
                    let c_final = if !loc.is_identity() {
                        Arc::new(c3d.transformed(loc.transformation())?)
                    } else {
                        c3d
                    };
                    b.update_edge_curve(
                        &ne,
                        Some(c_final),
                        &Location::default(),
                        tool::tolerance_edge(&old_edge),
                    )?;
                    b.range(&ne, f3d, l3d, false)?;
                }
                let ne = ne.oriented(old_edge.orientation());
                if tool::degenerated(&old_edge) {
                    b.degenerated(&ne, true)?;
                }
                a_rebuild = true;
                ne
            };
            if let Some(f) = anc_for_children {
                let fk = shape_key(f.as_shape());
                let new_face = map
                    .get(&fk)
                    .and_then(|s| occt_topo::topods::face(s).ok())
                    .unwrap_or_else(|| f.clone());
                let (surf_opt, _) = tool::surface(f);
                let is_plane = matches!(surf_opt.as_deref(), Some(Surface::Plane(_)));
                if !is_plane {
                    let (c2d, f2d, l2d, has_pc) = tool::curve_on_surface(&old_edge, f);
                    let mut c2d1: Option<HCurve2d> = None;
                    let mut rf2d = f2d;
                    let mut rl2d = l2d;
                    if tool::is_closed_on_face(&old_edge, f) {
                        if !tool::is_closed_on_face(&anew_edge, &new_face) {
                            let tmp_e = old_edge.reversed();
                            let (rc, rf, rl, _) = tool::curve_on_surface(&tmp_e, f);
                            c2d1 = rc;
                            rf2d = rf;
                            rl2d = rl;
                            let mut or_e = anew_edge.orientation();
                            if f.orientation() == Orientation::Reversed {
                                or_e = if or_e == Orientation::Forward {
                                    Orientation::Reversed
                                } else {
                                    Orientation::Forward
                                };
                            }
                            if or_e == Orientation::Forward {
                                b.update_edge_pcurves_face(&anew_edge, c2d.clone(), c2d1.clone(), &new_face, 0.0)?;
                            } else {
                                b.update_edge_pcurves_face(&anew_edge, c2d1.clone(), c2d.clone(), &new_face, 0.0)?;
                            }
                        }
                    } else if has_pc {
                        b.update_edge_pcurve_face(&anew_edge, c2d.clone(), &new_face, 0.0)?;
                    }
                    if c2d.is_some() || c2d1.is_some() {
                        b.range_face(&anew_edge, &new_face, rf2d, rl2d)?;
                    }
                }
            }
            a_new_shape = anew_edge.into_shape();
        } else if shtype == ShapeEnum::Vertex {
            let old_v = occt_topo::topods::vertex(&a_shape)?;
            let p = tool::pnt(&old_v);
            let nv = b
                .make_vertex(&p, tool::tolerance_vertex(&old_v))
                .oriented(old_v.orientation());
            a_new_shape = nv.into_shape();
            a_rebuild = true;
        }
    }

    let mut is_done = a_rebuild;
    if !is_bound {
        if !a_rebuild {
            a_new_shape = shape.empty_copied();
            a_new_shape.set_closed(shape.closed());
        }
        let old_loc = shape.location().clone();
        if !old_loc.is_identity() {
            a_new_shape = a_new_shape.located(Location::default());
        }
        let orient = shape.orientation();
        a_new_shape = a_new_shape.oriented(Orientation::Forward);
        let mut it = TIterator::new(&a_shape, false, is_remove_loc);
        while it.more() {
            let sub = it.value();
            let (sub_done, new_sub) = make_new_shape_no_loc(sub, anc_for_children, is_remove_loc, map)?;
            is_done = is_done || sub_done;
            b.add(&a_new_shape, &new_sub)?;
            it.next();
        }
        if is_done {
            a_new_shape = a_new_shape.oriented(orient);
        } else {
            a_new_shape = a_shape.clone();
        }
        map.insert(key, a_new_shape.clone());
        if !the_remove_loc && !old_loc.is_identity() {
            a_new_shape = a_new_shape.located(old_loc);
        }
    }
    Ok((is_done || is_bound, a_new_shape))
}

// ---------------------------------------------------------------------------
// GeomConvert_ApproxCurve (private copy using occt-approx2::adv_approx)
// ---------------------------------------------------------------------------

struct GeomConvertApproxCurveEval {
    fonct: GeomAdaptorCurve,
    start_end_sav: [f64; 2],
}

impl EvaluatorFunction for GeomConvertApproxCurveEval {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        parameter: f64,
        derivative_request: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        let mut error_code = 0;
        if dimension != 3 {
            error_code = 1;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            if let Ok(t) = self.fonct.trim(start_end[0], start_end[1], p_confusion()) {
                self.fonct = t;
            }
            self.start_end_sav = start_end;
        }
        match derivative_request {
            0 => match self.fonct.d0(parameter) {
                Ok(pnt) => {
                    result[0] = pnt.x();
                    result[1] = pnt.y();
                    result[2] = pnt.z();
                }
                Err(_) => error_code = 1,
            },
            1 => match self.fonct.d1(parameter) {
                Ok(d) => {
                    result[0] = d.d1.x();
                    result[1] = d.d1.y();
                    result[2] = d.d1.z();
                }
                Err(_) => error_code = 1,
            },
            2 => match self.fonct.d2(parameter) {
                Ok(d) => {
                    result[0] = d.d2.x();
                    result[1] = d.d2.y();
                    result[2] = d.d2.z();
                }
                Err(_) => error_code = 1,
            },
            _ => {
                result[0] = 0.0;
                result[1] = 0.0;
                result[2] = 0.0;
                error_code = 3;
            }
        }
        Ok(error_code)
    }
}

pub(crate) struct GeomConvertApproxCurve {
    is_done: bool,
    has_result: bool,
    bspl_curve: Option<BSplineCurve>,
    max_error: f64,
}

impl GeomConvertApproxCurve {
    pub(crate) fn new(
        curve: &HCurve,
        tol3d: f64,
        order: GeomShape,
        max_segments: i32,
        max_degree: i32,
    ) -> Result<Self> {
        let adaptor = GeomAdaptorCurve::new(curve)?;
        let first = adaptor.first_parameter();
        let last = adaptor.last_parameter();
        let cut_c2 = adaptor.intervals(GeomShape::C2)?;
        let cut_c3 = adaptor.intervals(GeomShape::C3)?;
        let cut_tool = PrefAndRec::new(&cut_c2, &cut_c3, 5.0)?;
        let mut ev = GeomConvertApproxCurveEval {
            fonct: adaptor,
            start_end_sav: [first, last],
        };
        let approx = ApproxAFunction::with_cutting(
            0,
            0,
            1,
            &[],
            &[],
            &[tol3d],
            first,
            last,
            order,
            max_degree,
            max_segments,
            &mut ev,
            &cut_tool,
        )?;
        let is_done = approx.is_done();
        let has_result = approx.has_result();
        let mut bspl_curve = None;
        let mut max_error = 0.0;
        if has_result {
            let poles: Vec<Pnt> = approx.poles(1);
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let degree = approx.degree();
            bspl_curve = Some(BSplineCurve::new(poles, knots, mults, degree, false)?);
            max_error = approx.max_error(3, 1)?;
        }
        Ok(Self {
            is_done,
            has_result,
            bspl_curve,
            max_error,
        })
    }

    pub(crate) fn has_result(&self) -> bool {
        self.has_result
    }

    pub(crate) fn curve(&self) -> Option<&BSplineCurve> {
        self.bspl_curve.as_ref()
    }

    #[allow(dead_code)]
    pub(crate) fn is_done(&self) -> bool {
        self.is_done
    }

    #[allow(dead_code)]
    pub(crate) fn max_error(&self) -> f64 {
        self.max_error
    }
}

// ---------------------------------------------------------------------------
// EdgeToBSpline (from BRepFill_NSections.cxx & BRepOffsetAPI_ThruSections.cxx)
// ---------------------------------------------------------------------------

pub(crate) fn edge_to_bspline(edge: &Edge) -> Result<BSplineCurve> {
    let mut bs = if tool::degenerated(edge) {
        let knots = vec![0.0, 1.0];
        let mults = vec![2, 2];
        let (vl, vf) = top_exp::vertices(edge, true);
        let poles = vec![tool::pnt(&vf), tool::pnt(&vl)];
        BSplineCurve::new(poles, knots, mults, 1, false)?
    } else {
        let (c_opt, loc, first, last) = tool::curve(edge);
        let c = c_opt.ok_or(Error::NullObject("EdgeToBSpline: null 3D curve"))?;
        // Approximate conics in their canonical local frame (XY plane at the origin) and transform
        // the resulting B-spline back to world space. `PLib_JacobiPolynomial::reduce_degree`
        // accumulates per-axis error bounds before taking the Euclidean norm, which can otherwise
        // flip the chosen polynomial degree (e.g. 13 vs 14) under a rigid rotation and break
        // rigid-motion invariance of smooth lofts.
        let base_c = match c.as_ref() {
            Curve::Trimmed(tc) => tc.basis_curve(),
            _ => &c,
        };
        let (approx_basis, local_to_world): (HCurve, Option<Trsf>) = match base_c.as_ref() {
            Curve::Circle(circ) => {
                let mut tr = Trsf::default();
                tr.set_displacement(&Ax3::default(), &Ax3::from_ax2(circ.position()));
                let canon = Arc::new(Curve::Circle(Circle::new(Ax2::default(), circ.radius())?));
                (canon, Some(tr))
            }
            Curve::Ellipse(ell) => {
                let mut tr = Trsf::default();
                tr.set_displacement(&Ax3::default(), &Ax3::from_ax2(ell.position()));
                let canon = Arc::new(Curve::Ellipse(Ellipse::new(
                    Ax2::default(),
                    ell.major_radius(),
                    ell.minor_radius(),
                )?));
                (canon, Some(tr))
            }
            _ => (c, None),
        };
        let trim_c: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
            approx_basis,
            first,
            last,
            true,
            false,
        )?));
        let appr = GeomConvertApproxCurve::new(&trim_c, confusion(), GeomShape::C1, 16, 14);
        let mut res = match appr {
            Ok(a) if a.has_result() => a.curve().cloned(),
            _ => None,
        };
        if res.is_none() {
            res = Some(curve_to_bspline_curve(
                &trim_c,
                ParameterisationType::RationalC1,
            )?);
        }
        let mut b = res.unwrap();
        if let Some(tr) = local_to_world {
            b.transform(&tr)?;
        }
        if !loc.is_identity() {
            b.transform(loc.transformation())?;
        }
        let mut knots = b.knots().to_vec();
        reparametrize(0.0, 1.0, &mut knots);
        b.set_knots(&knots)?;
        b
    };

    if edge.orientation() == Orientation::Reversed {
        bs.reverse();
    }
    Ok(bs)
}

// ---------------------------------------------------------------------------
// Trsf from (Mat, Vec3) helper (used in LocationLaw::D0, Pipe, PipeShell)
// ---------------------------------------------------------------------------

#[inline]
pub(crate) fn trsf_from_mat_vec(m: &occt_gp::Mat, v: &Vec3) -> Result<Trsf> {
    let mut t = Trsf::default();
    t.set_values(
        m.value(1, 1)?,
        m.value(1, 2)?,
        m.value(1, 3)?,
        v.x(),
        m.value(2, 1)?,
        m.value(2, 2)?,
        m.value(2, 3)?,
        v.y(),
        m.value(3, 1)?,
        m.value(3, 2)?,
        m.value(3, 3)?,
        v.z(),
    )?;
    Ok(t)
}

// ---------------------------------------------------------------------------
// BRepLProp::Continuity (port of LProp3d_CLProps + BRepLProp.cxx)
// ---------------------------------------------------------------------------

pub(crate) fn brep_lprop_continuity(
    c1: &BRepAdaptorCurve,
    c2: &BRepAdaptorCurve,
    u1: f64,
    u2: f64,
    tl: f64,
    ta: f64,
) -> Result<GeomShape> {
    let eps = 1e-12;
    let d1_1 = c1.d1(u1)?;
    let d1_2 = c2.d1(u2)?;
    let mut cont = GeomShape::C0;

    if d1_1.p.distance(&d1_2.p) <= tl {
        let mut t1 = d1_1.d1;
        let mut t2 = d1_2.d1;
        if t1.magnitude() > eps && t2.magnitude() > eps {
            t1.normalize()?;
            t2.normalize()?;
            let a = t1.angle(&t2)?;
            if a <= ta || (std::f64::consts::PI - a).abs() <= ta {
                cont = GeomShape::G1;
                if (d1_1.d1.magnitude() - d1_2.d1.magnitude()).abs() <= tl && a <= ta {
                    cont = GeomShape::C1;
                }
                let d2_1 = c1.d2(u1)?;
                let d2_2 = c2.d2(u2)?;
                let k1 = curvature_and_norm(&d2_1.d1, &d2_1.d2, eps);
                let k2 = curvature_and_norm(&d2_2.d1, &d2_2.d2, eps);
                if let (Some((c_val1, n1)), Some((c_val2, n2))) = (k1, k2) {
                    if (c_val1 - c_val2).abs() <= tl && n1.dot(&n2) >= (1.0 - ta) {
                        if cont == GeomShape::C1 && d2_1.d2.subtracted(&d2_2.d2).magnitude() <= tl
                        {
                            cont = GeomShape::C2;
                        } else {
                            cont = GeomShape::G2;
                        }
                    }
                }
            }
        }
    }
    Ok(cont)
}

fn curvature_and_norm(d1: &Vec3, d2: &Vec3, eps: f64) -> Option<(f64, Vec3)> {
    let m1 = d1.magnitude();
    if m1 <= eps {
        return None;
    }
    let cross = d1.crossed(d2);
    let cm = cross.magnitude();
    let k = cm / (m1 * m1 * m1);
    if k <= eps {
        return Some((0.0, Vec3(XYZ::new(0.0, 0.0, 0.0))));
    }
    let t = d1.divided(m1);
    let d1_d2 = d1.dot(d2);
    let m1_sq = m1 * m1;
    let n_vec = d2.subtracted(&t.multiplied(d1_d2 / m1_sq));
    let nm = n_vec.magnitude();
    if nm <= eps {
        return None;
    }
    Some((k, n_vec.divided(nm)))
}

// ---------------------------------------------------------------------------
// Curve copy & trim helpers (used in BRepFill::Face/Shell, ShapeLaw, NSections)
// ---------------------------------------------------------------------------

pub(crate) fn curve_copy_trimmed(c: &HCurve, f: f64, l: f64) -> Result<HCurve> {
    if (f - c.first_parameter()).abs() > p_confusion()
        || (l - c.last_parameter()).abs() > p_confusion()
    {
        Ok(Arc::new(Curve::Trimmed(TrimmedCurve::new(
            Arc::clone(c),
            f,
            l,
            true,
            false,
        )?)))
    } else {
        Ok(Arc::new((**c).clone()))
    }
}

pub(crate) fn curve_transform_inplace(c: &mut HCurve, trsf: &Trsf) -> Result<()> {
    *c = Arc::new(c.transformed(trsf)?);
    Ok(())
}

pub(crate) fn curve_reverse_inplace(c: &mut HCurve) {
    *c = Arc::new(c.reversed());
}

#[allow(dead_code)]
pub(crate) fn curve2d_copy_trimmed(c: &HCurve2d, f: f64, l: f64) -> Result<HCurve2d> {
    use occt_geom::geom2d::GeomCurve2d;
    if (f - c.first_parameter()).abs() > p_confusion()
        || (l - c.last_parameter()).abs() > p_confusion()
    {
        Ok(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            Arc::clone(c),
            f,
            l,
            true,
            false,
        )?)))
    } else {
        Ok(Arc::new((**c).clone()))
    }
}

pub(crate) fn wire_edges(w: &Wire) -> Result<Vec<Edge>> {
    let mut exp = occt_brepadaptor::wire_explorer::WireExplorer::new(w)?;
    let mut res = Vec::new();
    while exp.more() {
        res.push(exp.current().clone());
        exp.next()?;
    }
    Ok(res)
}

pub(crate) fn wire_edges_and_vertices(w: &Wire) -> Result<Vec<(Edge, Vertex)>> {
    let mut exp = occt_brepadaptor::wire_explorer::WireExplorer::new(w)?;
    let mut res = Vec::new();
    while exp.more() {
        res.push((exp.current().clone(), exp.current_vertex().clone()));
        exp.next()?;
    }
    Ok(res)
}

/// Orient a closed solid so its outward normal points away from the interior.
///
/// Uses `occt_classify::SolidClassifier::perform_infinite_point()` to match OCCT 8.0.2.
/// When `occt-classify` returns `NotImplemented` (e.g. non-analytic BSpline faces awaiting
/// polyhedron ray-intersection), falls back to the signed-volume divergence test.
pub(crate) fn orient_closed_solid_shell(shell: &Shape) -> Result<Shape> {
    let bb = Builder;
    let mut solid = bb.make_solid();
    bb.add(solid.as_shape(), shell)?;
    let needs_reverse = match occt_classify::brep_class3d::SolidClassifier::new(solid.as_shape())
        .and_then(|mut sc| {
            sc.perform_infinite_point()?;
            Ok(sc.state())
        }) {
        Ok(state) => state == occt_topo::top_abs::State::In,
        Err(occt_classify::Error::NotImplemented(_)) => {
            match occt_gprop::brep_gprop::volume_properties(solid.as_shape(), false, false) {
                Ok(gp) => gp.mass() < 0.0,
                Err(_) => false,
            }
        }
        Err(e) => return Err(e.into()),
    };
    if needs_reverse {
        solid = bb.make_solid();
        bb.add(solid.as_shape(), &shell.reversed())?;
    }
    solid.as_shape().set_closed(true);
    Ok(solid.into_shape())
}
