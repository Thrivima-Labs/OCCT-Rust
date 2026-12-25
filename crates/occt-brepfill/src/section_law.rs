//! Port of OCCT 8.0.2:
//! - `BRepFill_SectionLaw.{hxx, cxx}`
//! - `BRepFill_ShapeLaw.{hxx, lxx, cxx}`
//! - `BRepFill_NSections.{hxx, cxx}`
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::collections::HashMap;
use std::sync::Arc;

use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder::make_wire::MakeWire;
use occt_brepbuilder2::modifier::api::Transform;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::CompCurveToBSplineCurve;
use occt_geom::{
    BSplineCurve, BSplineSurface, Curve, GeomCurve, GeomSurface, HCurve, Line, Shape as GeomShape,
    TrimmedCurve,
};
use occt_geomfill::app_blend::{AppBlendApprox, AppSurf};
use occt_geomfill::law::{LawFunc, LawFunction};
use occt_geomfill::profiler::{GeomFillLine, GeomFillSectionGenerator};
use occt_geomfill::section::nsections::NSections as GeomFillNSections;
use occt_geomfill::section::{EvolvedSection, SectionLaw as GeomSectionLaw, UniformSection};
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::{Dir, Pnt, Trsf};
use occt_topo::brep::tool;
use occt_topo::top_abs::Orientation;
use occt_topo::top_exp;
use occt_topo::topods::{Builder, Edge, Shape, Vertex, Wire};

use crate::helpers::{brep_lprop_continuity, edge_to_bspline, shape_key, ShapeKey, wire_edges};
use crate::{Error, Result};

/// Trait porting `BRepFill_SectionLaw`.
pub trait SectionLaw {
    fn nb_law(&self) -> usize;
    fn law(&self, index: usize) -> Result<&dyn GeomSectionLaw>;
    fn law_mut(&mut self, index: usize) -> Result<&mut dyn GeomSectionLaw>;
    fn index_of_edge(&self, edge: &Edge) -> Option<i32>;
    fn is_u_closed(&self) -> bool;
    fn is_v_closed(&self) -> bool;
    fn is_done(&self) -> bool;
    fn is_vertex(&self) -> bool;
    fn is_constant(&self) -> bool;
    fn vertex(&mut self, index: usize, param: f64) -> Result<Vertex>;
    fn vertex_tol(&mut self, index: usize, param: f64) -> Result<f64>;
    fn concatened_law(&self) -> Result<Option<Box<dyn GeomSectionLaw>>>;
    fn continuity(&self, index: usize, tol_angular: f64) -> Result<GeomShape>;
    fn d0(&mut self, param: f64) -> Result<Shape>;
    fn edge(&self, index: usize) -> Option<&Edge>;
    fn init_wire_iter(&mut self, w: &Wire) -> Result<()>;
    fn current_edge(&mut self) -> Result<Edge>;
}

/// Evaluate gap tolerance between two adjacent section laws at `param`.
fn compute_vertex_tol(
    laws: &mut [Box<dyn GeomSectionLaw>],
    uclosed: bool,
    index: usize,
    param: f64,
) -> Result<f64> {
    let mut tol = confusion();
    let n = laws.len();
    let (i1, i2) = if index == 0 || index == n {
        if !uclosed {
            return Ok(tol);
        }
        (n - 1, 0)
    } else {
        (index - 1, index)
    };

    let (nb_p1, nb_k1, deg1) = laws[i1].section_shape();
    let mut poles1 = vec![Pnt::new(0.0, 0.0, 0.0); nb_p1];
    let mut weights1 = vec![1.0_f64; nb_p1];
    laws[i1].d0(param, &mut poles1, &mut weights1)?;
    let mut knots1 = vec![0.0_f64; nb_k1];
    laws[i1].knots(&mut knots1);
    let mut mults1 = vec![0_i32; nb_k1];
    laws[i1].mults(&mut mults1);
    let bs1 = BSplineCurve::new_rational(
        poles1,
        weights1,
        knots1,
        mults1,
        deg1,
        laws[i1].is_u_periodic(),
        true,
    )?;
    let p_first = bs1.value(bs1.knots()[nb_k1 - 1])?;

    let (nb_p2, nb_k2, deg2) = laws[i2].section_shape();
    let mut poles2 = vec![Pnt::new(0.0, 0.0, 0.0); nb_p2];
    let mut weights2 = vec![1.0_f64; nb_p2];
    laws[i2].d0(param, &mut poles2, &mut weights2)?;
    let mut knots2 = vec![0.0_f64; nb_k2];
    laws[i2].knots(&mut knots2);
    let mut mults2 = vec![0_i32; nb_k2];
    laws[i2].mults(&mut mults2);
    let bs2 = BSplineCurve::new_rational(
        poles2,
        weights2,
        knots2,
        mults2,
        deg2,
        laws[i2].is_u_periodic(),
        true,
    )?;
    tol += p_first.distance(&bs2.value(bs2.knots()[0])?);
    Ok(tol)
}

fn check_wire_u_closed(w: &Wire, first_e: &Edge, last_e: &Edge) -> Result<bool> {
    if w.closed() {
        return Ok(true);
    }
    let v1 = if last_e.orientation() == Orientation::Reversed {
        top_exp::first_vertex(last_e, false)
    } else {
        top_exp::last_vertex(last_e, false)
    };
    let v2 = if first_e.orientation() == Orientation::Reversed {
        top_exp::last_vertex(first_e, false)
    } else {
        top_exp::first_vertex(first_e, false)
    };
    if v1.is_same(v2.as_shape()) {
        return Ok(true);
    }
    let c1 = BRepAdaptorCurve::new(last_e)?;
    let c2 = BRepAdaptorCurve::new(first_e)?;
    let u1 = tool::parameter(&v1, last_e)?;
    let u2 = tool::parameter(&v2, first_e)?;
    let eps = tool::tolerance_vertex(&v2) + tool::tolerance_vertex(&v1);
    Ok(c1.d0(u1)?.is_equal(&c2.d0(u2)?, eps))
}

// ---------------------------------------------------------------------------
// BRepFill_ShapeLaw
// ---------------------------------------------------------------------------

/// Port of `BRepFill_ShapeLaw`.
pub struct ShapeLaw {
    my_shape: Shape,
    my_laws: Vec<Box<dyn GeomSectionLaw>>,
    my_edges: Vec<Shape>,
    my_indices: HashMap<ShapeKey, i32>,
    the_law: Option<LawFunc>,
    uclosed: bool,
    vclosed: bool,
    my_done: bool,
    vertex: bool,
    my_iter: Option<WireExplorer>,
}

impl ShapeLaw {
    /// Port of `BRepFill_ShapeLaw(Vertex, Build)`.
    pub fn from_vertex(v: &Vertex, build: bool) -> Result<Self> {
        let mut my_laws: Vec<Box<dyn GeomSectionLaw>> = Vec::new();
        if build {
            let d = Dir::new(1.0, 0.0, 0.0)?;
            let l: HCurve = Arc::new(Curve::Line(Line::new(occt_gp::Ax1::new(tool::pnt(v), d))));
            let last = 2.0 * tool::tolerance_vertex(v) + p_confusion();
            let tc: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                l, 0.0, last, true, false,
            )?));
            my_laws.push(Box::new(UniformSection::new(&tc, 0.0, 1.0)?));
        }
        Ok(Self {
            my_shape: v.as_shape().clone(),
            my_laws,
            my_edges: vec![v.as_shape().clone()],
            my_indices: HashMap::new(),
            the_law: None,
            uclosed: false,
            vclosed: true,
            my_done: true,
            vertex: true,
            my_iter: None,
        })
    }

    /// Port of `BRepFill_ShapeLaw(Wire, Build)`.
    pub fn from_wire(w: &Wire, build: bool) -> Result<Self> {
        Self::from_wire_and_opt_law(w, None, build)
    }

    /// Port of `BRepFill_ShapeLaw(Wire, Law_Function, Build)`.
    pub fn from_wire_and_law(w: &Wire, law: LawFunc, build: bool) -> Result<Self> {
        Self::from_wire_and_opt_law(w, Some(law), build)
    }

    fn from_wire_and_opt_law(w: &Wire, the_law: Option<LawFunc>, build: bool) -> Result<Self> {
        let mut my_edges = Vec::new();
        let mut my_laws: Vec<Box<dyn GeomSectionLaw>> = Vec::new();
        let mut my_indices = HashMap::new();
        let mut ii = 0usize;
        for e in wire_edges(w)? {
            if e.is_null() || tool::degenerated(&e) {
                continue;
            }
            let (c_opt, mut first, mut last) = tool::curve_transformed(&e)?;
            let Some(mut c) = c_opt else {
                continue;
            };
            ii += 1;
            my_edges.push(e.as_shape().clone());
            my_indices.insert(shape_key(e.as_shape()), ii as i32);
            if build {
                if e.orientation() == Orientation::Reversed {
                    let mut cbis = (*c).clone();
                    let aux = cbis.reversed_parameter(first);
                    first = cbis.reversed_parameter(last);
                    last = aux;
                    cbis.reverse();
                    c = Arc::new(cbis);
                }
                let mut is_closed = tool::is_closed(e.as_shape());
                if is_closed && (c.first_parameter() - first).abs() > p_confusion() {
                    is_closed = false;
                }
                if ii > 1 || !is_closed {
                    c = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                        c, first, last, true, false,
                    )?));
                }
                if let Some(ref lf) = the_law {
                    my_laws.push(Box::new(EvolvedSection::new(&c, lf)?));
                } else {
                    my_laws.push(Box::new(UniformSection::new(&c, 0.0, 1.0)?));
                }
            }
        }

        let uclosed = if !my_edges.is_empty() {
            let first_e = occt_topo::topods::edge(&my_edges[0])?;
            let last_e = occt_topo::topods::edge(&my_edges[my_edges.len() - 1])?;
            check_wire_u_closed(w, &first_e, &last_e)?
        } else {
            w.closed()
        };

        Ok(Self {
            my_shape: w.as_shape().clone(),
            my_laws,
            my_edges,
            my_indices,
            the_law,
            uclosed,
            vclosed: true,
            my_done: true,
            vertex: false,
            my_iter: None,
        })
    }
}

impl SectionLaw for ShapeLaw {
    fn nb_law(&self) -> usize {
        if self.vertex {
            self.my_laws.len().max(1)
        } else if self.my_laws.is_empty() {
            self.my_edges.len()
        } else {
            self.my_laws.len()
        }
    }

    fn law(&self, index: usize) -> Result<&dyn GeomSectionLaw> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_ShapeLaw::Law"));
        }
        Ok(self.my_laws[index - 1].as_ref())
    }

    fn law_mut(&mut self, index: usize) -> Result<&mut dyn GeomSectionLaw> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_ShapeLaw::Law"));
        }
        Ok(self.my_laws[index - 1].as_mut())
    }

    fn index_of_edge(&self, edge: &Edge) -> Option<i32> {
        self.my_indices.get(&shape_key(edge.as_shape())).copied()
    }

    fn is_u_closed(&self) -> bool {
        self.uclosed
    }

    fn is_v_closed(&self) -> bool {
        self.vclosed
    }

    fn is_done(&self) -> bool {
        self.my_done
    }

    fn is_vertex(&self) -> bool {
        self.vertex
    }

    fn is_constant(&self) -> bool {
        self.the_law.is_none()
    }

    fn vertex(&mut self, index: usize, param: f64) -> Result<Vertex> {
        let n = self.my_edges.len();
        let mut v = if index >= 1 && index <= n {
            if let Ok(e) = occt_topo::topods::edge(&self.my_edges[index - 1]) {
                if e.orientation() == Orientation::Reversed {
                    top_exp::last_vertex(&e, false)
                } else {
                    top_exp::first_vertex(&e, false)
                }
            } else {
                occt_topo::topods::vertex(&self.my_edges[index - 1]).unwrap_or_default()
            }
        } else if index == n + 1 && n > 0 {
            if let Ok(e) = occt_topo::topods::edge(&self.my_edges[n - 1]) {
                if e.orientation() == Orientation::Reversed {
                    top_exp::first_vertex(&e, false)
                } else {
                    top_exp::last_vertex(&e, false)
                }
            } else {
                occt_topo::topods::vertex(&self.my_edges[n - 1]).unwrap_or_default()
            }
        } else {
            Vertex::default()
        };

        if let Some(ref mut lf) = self.the_law {
            let mut t = Trsf::default();
            t.set_scale(&Pnt::new(0.0, 0.0, 0.0), lf.value(param)?)?;
            let tr = Transform::new(v.as_shape(), &t, true)?;
            v = occt_topo::topods::vertex(tr.shape()?)?;
        }
        Ok(v)
    }

    fn vertex_tol(&mut self, index: usize, param: f64) -> Result<f64> {
        compute_vertex_tol(&mut self.my_laws, self.uclosed, index, param)
    }

    fn concatened_law(&self) -> Result<Option<Box<dyn GeomSectionLaw>>> {
        if self.my_laws.len() == 1 {
            return Err(Error::NotImplemented(
                "ShapeLaw::concatened_law single-law clone (use law(1) directly)",
            ));
        }
        if occt_topo::topods::wire(&self.my_shape).is_ok() && !self.my_edges.is_empty() {
            let e1 = occt_topo::topods::edge(&self.my_edges[0])?;
            let (c_opt, f, l) = tool::curve_transformed(&e1)?;
            let c = c_opt.ok_or(Error::NullObject("ShapeLaw::ConcatenedLaw"))?;
            let tc = Curve::Trimmed(TrimmedCurve::new(c, f, l, true, false)?);
            let mut concat = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
            let _ = concat.add(&tc, confusion(), true, false, 20)?;
            for ii in 1..self.my_edges.len() {
                let prev = occt_topo::topods::edge(&self.my_edges[ii - 1])?;
                let cur = occt_topo::topods::edge(&self.my_edges[ii])?;
                let (c_opt, f, l) = tool::curve_transformed(&cur)?;
                let c = c_opt.ok_or(Error::NullObject("ShapeLaw::ConcatenedLaw"))?;
                let tc = Curve::Trimmed(TrimmedCurve::new(c, f, l, true, false)?);
                let eps_v = match top_exp::common_vertex(&prev, &cur) {
                    Some(v) => tool::tolerance_vertex(&v),
                    None => 10.0 * p_confusion(),
                };
                if !concat.add(&tc, eps_v, true, false, 20)? {
                    let _ = concat.add(&tc, 200.0 * eps_v, true, false, 20)?;
                }
            }
            let bs_raw = concat
                .bspline_curve()
                .ok_or(Error::Failure("ShapeLaw::ConcatenedLaw empty"))?
                .clone();
            let bs: HCurve = Arc::new(Curve::BSpline(bs_raw));
            let law: Box<dyn GeomSectionLaw> = if let Some(ref lf) = self.the_law {
                Box::new(EvolvedSection::new(&bs, lf)?)
            } else {
                Box::new(UniformSection::new(&bs, 0.0, 1.0)?)
            };
            return Ok(Some(law));
        }
        Ok(None)
    }

    fn continuity(&self, index: usize, tol_angular: f64) -> Result<GeomShape> {
        let n = self.my_edges.len();
        let (e1, e2) = if index == 0 || index == n {
            if !self.uclosed {
                return Ok(GeomShape::C0);
            }
            (
                occt_topo::topods::edge(&self.my_edges[n - 1])?,
                occt_topo::topods::edge(&self.my_edges[0])?,
            )
        } else {
            (
                occt_topo::topods::edge(&self.my_edges[index - 1])?,
                occt_topo::topods::edge(&self.my_edges[index])?,
            )
        };
        let (vv1, vv2) = top_exp::vertices(&e1, false);
        let (vv3, vv4) = top_exp::vertices(&e2, false);
        let (v1, v2) = if vv1.is_same(vv3.as_shape()) {
            (vv1, vv3)
        } else if vv1.is_same(vv4.as_shape()) {
            (vv1, vv4)
        } else if vv2.is_same(vv3.as_shape()) {
            (vv2, vv3)
        } else {
            (vv2, vv4)
        };
        let u1 = tool::parameter(&v1, &e1)?;
        let u2 = tool::parameter(&v2, &e2)?;
        let c1 = BRepAdaptorCurve::new(&e1)?;
        let c2 = BRepAdaptorCurve::new(&e2)?;
        let eps = tool::tolerance_vertex(&v2) + tool::tolerance_vertex(&v1);
        brep_lprop_continuity(&c1, &c2, u1, u2, eps, tol_angular)
    }

    fn d0(&mut self, u: f64) -> Result<Shape> {
        if let Some(ref mut lf) = self.the_law {
            let mut t = Trsf::default();
            t.set_scale(&Pnt::new(0.0, 0.0, 0.0), lf.value(u)?)?;
            let tr = Transform::new(&self.my_shape, &t, true)?;
            Ok(tr.shape()?.clone())
        } else {
            Ok(self.my_shape.clone())
        }
    }

    /// BRepFill_ShapeLaw::Edge needs an owned edge here (the edges are kept as shapes, a vertex section's one being
    /// a vertex): use `edge_at`.
    fn edge(&self, index: usize) -> Option<&Edge> {
        let _ = index;
        None
    }

    fn init_wire_iter(&mut self, w: &Wire) -> Result<()> {
        self.my_iter = Some(WireExplorer::new(w)?);
        Ok(())
    }

    fn current_edge(&mut self) -> Result<Edge> {
        let Some(ref mut it) = self.my_iter else {
            return Ok(Edge::default());
        };
        let mut e = Edge::default();
        let mut suivant = false;
        if it.more() {
            e = it.current().clone();
            suivant = tool::degenerated(&e);
        }
        while suivant {
            it.next()?;
            if !it.more() {
                break;
            }
            e = it.current().clone();
            suivant = tool::degenerated(&e) && it.more();
        }
        if it.more() {
            it.next()?;
        }
        Ok(e)
    }
}

impl ShapeLaw {
    /// Returns a cloned edge at 1-based `index`.
    pub fn edge_at(&self, index: usize) -> Result<Edge> {
        if index == 0 || index > self.my_edges.len() {
            return Err(Error::OutOfRange("BRepFill_ShapeLaw::Edge"));
        }
        Ok(occt_topo::topods::edge(&self.my_edges[index - 1])?)
    }
}

// ---------------------------------------------------------------------------
// BRepFill_NSections
// ---------------------------------------------------------------------------

/// Port of `totalsurf` in `BRepFill_NSections.cxx`.
fn totalsurf(
    edges: &[Vec<Edge>], // [nb_edges][nb_sects]
    nb_sects: usize,
    nb_edges: usize,
    params: &[f64],
    w1_point: bool,
    w2_point: bool,
    u_closed: bool,
    v_closed: bool,
    my_pres3d: f64,
) -> Result<BSplineSurface> {
    let mut section = GeomFillSectionGenerator::new();
    let mut jdeb = 0usize;
    let mut jfin = nb_sects;

    let make_point_bs = |edge: &Edge| -> Result<BSplineCurve> {
        let (vl, vf) = top_exp::vertices(edge, true);
        let poles = vec![tool::pnt(&vf), tool::pnt(&vl)];
        let knots = vec![0.0, 1.0];
        let mults = vec![2, 2];
        Ok(BSplineCurve::new(poles, knots, mults, 1, false)?)
    };

    if w1_point {
        let bs = make_point_bs(&edges[0][0])?;
        let h: HCurve = Arc::new(Curve::BSpline(bs));
        section.add_curve(&h)?;
        jdeb += 1;
    }
    if w2_point {
        jfin -= 1;
    }

    let mut bs1: Option<HCurve> = None;
    for j in jdeb..jfin {
        if j + 1 == jfin && v_closed {
            if let Some(ref b) = bs1 {
                section.add_curve(b)?;
            }
        } else {
            let mut prev_edge = edges[0][j].clone();
            let first_bs = edge_to_bspline(&prev_edge)?;
            let mut comp = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
            let _ = comp.add(&Curve::BSpline(first_bs), confusion(), true, false, 1)?;
            for i in 1..nb_edges {
                let next_edge = edges[i][j].clone();
                let next_bs = edge_to_bspline(&next_edge)?;
                let c_next = Curve::BSpline(next_bs);
                let eps_v = match top_exp::common_vertex(&prev_edge, &next_edge) {
                    Some(v) => tool::tolerance_vertex(&v),
                    None => confusion(),
                };
                if !comp.add(&c_next, eps_v, true, false, 1)? {
                    let _ = comp.add(&c_next, 200.0 * eps_v, true, false, 1)?;
                }
                prev_edge = next_edge;
            }
            let bs_raw = comp
                .bspline_curve()
                .ok_or(Error::Failure("NSections totalsurf: empty curve"))?
                .clone();
            let bs: HCurve = Arc::new(Curve::BSpline(bs_raw));
            section.add_curve(&bs)?;
            if j == jdeb && v_closed {
                bs1 = Some(bs);
            }
        }
    }

    if w2_point {
        let bs = make_point_bs(&edges[nb_edges - 1][nb_sects - 1])?;
        let h: HCurve = Arc::new(Curve::BSpline(bs));
        section.add_curve(&h)?;
    }

    section.set_param(params);
    section.perform(p_confusion())?;

    let line = GeomFillLine::new(nb_sects as i32);
    let mut an_approx = AppSurf::with_params(2, 6, my_pres3d, my_pres3d, 0, true);
    an_approx.perform(&line, &section, true)?;

    let (_udeg, _vdeg, mut nup, mut nvp, _, _) = an_approx.surf_shape()?;
    let raw_nvp = nvp;
    let u_knots = an_approx.surf_u_knots().to_vec();
    let v_knots = an_approx.surf_v_knots().to_vec();
    let mut u_mults = an_approx.surf_u_mults().to_vec();
    let mut v_mults = an_approx.surf_v_mults().to_vec();

    if u_closed {
        let n = u_knots.len();
        u_mults[0] -= 1;
        u_mults[n - 1] -= 1;
        nup -= 1;
    }
    if v_closed {
        let n = v_knots.len();
        v_mults[0] -= 1;
        v_mults[n - 1] -= 1;
        nvp -= 1;
    }

    let raw_poles = an_approx.surf_poles();
    let raw_weights = an_approx.surf_weights();
    let mut poles = Vec::with_capacity(nup * nvp);
    let mut weights = Vec::with_capacity(nup * nvp);
    for i in 0..nup {
        for j in 0..nvp {
            poles.push(raw_poles[i * raw_nvp + j]);
            weights.push(raw_weights[i * raw_nvp + j]);
        }
    }

    // Make non-rational if weights are constant within 1e-13
    let tol_eps = 1.0e-13_f64;
    let mut v_rat = false;
    let mut u_rat = false;
    for j in 0..nvp {
        if !v_rat {
            for i in 0..nup.saturating_sub(1) {
                if (weights[i * nvp + j] - weights[(i + 1) * nvp + j]).abs() > tol_eps {
                    v_rat = true;
                    break;
                }
            }
        }
    }
    for i in 0..nup {
        if !u_rat {
            for j in 0..nvp.saturating_sub(1) {
                if (weights[i * nvp + j] - weights[i * nvp + (j + 1)]).abs() > tol_eps {
                    u_rat = true;
                    break;
                }
            }
        }
    }
    if !v_rat && !u_rat && !weights.is_empty() {
        let w0 = weights[0];
        weights.fill(w0);
    }

    Ok(BSplineSurface::new_rational(
        &poles,
        &weights,
        nvp,
        &u_knots,
        &v_knots,
        &u_mults,
        &v_mults,
        an_approx.u_degree(),
        an_approx.v_degree(),
        u_closed,
        v_closed,
    )?)
}

/// Port of `BRepFill_NSections`.
pub struct NSections {
    my_shapes: Vec<Shape>,
    my_params: Vec<f64>,
    my_trsfs: Vec<Trsf>,
    v_first: f64,
    v_last: f64,
    my_surface: Option<BSplineSurface>,
    my_edges: Vec<Vec<Edge>>, // [nb_edges][nb_sects]
    my_laws: Vec<Box<dyn GeomSectionLaw>>,
    my_indices: HashMap<ShapeKey, i32>,
    uclosed: bool,
    vclosed: bool,
    my_done: bool,
    my_iter: Option<WireExplorer>,
}

impl NSections {
    /// Port of `BRepFill_NSections(S, Build)`.
    pub fn new(shapes: &[Shape], build: bool) -> Result<Self> {
        let params: Vec<f64> = (0..shapes.len()).map(|i| i as f64).collect();
        let mut slf = Self {
            my_shapes: shapes.to_vec(),
            my_params: params.clone(),
            my_trsfs: Vec::new(),
            v_first: 0.0,
            v_last: 1.0,
            my_surface: None,
            my_edges: Vec::new(),
            my_laws: Vec::new(),
            my_indices: HashMap::new(),
            uclosed: false,
            vclosed: false,
            my_done: false,
            my_iter: None,
        };
        slf.init(&params, build)?;
        slf.my_done = true;
        Ok(slf)
    }

    /// Port of `BRepFill_NSections(S, Transformations, P, VF, VL, Build)`.
    pub fn with_params(
        shapes: &[Shape],
        trsfs: &[Trsf],
        params: &[f64],
        vf: f64,
        vl: f64,
        build: bool,
    ) -> Result<Self> {
        let ok = params.windows(2).all(|w| w[0] < w[1]);
        let mut slf = Self {
            my_shapes: shapes.to_vec(),
            my_params: params.to_vec(),
            my_trsfs: trsfs.to_vec(),
            v_first: vf,
            v_last: vl,
            my_surface: None,
            my_edges: Vec::new(),
            my_laws: Vec::new(),
            my_indices: HashMap::new(),
            uclosed: false,
            vclosed: false,
            my_done: false,
            my_iter: None,
        };
        if ok {
            slf.init(params, build)?;
            slf.my_done = true;
        }
        Ok(slf)
    }

    fn init(&mut self, params: &[f64], build: bool) -> Result<()> {
        let nb_sects = params.len();
        if nb_sects == 0 {
            return Err(Error::Construction("BRepFill_NSections: empty sections"));
        }
        let mut ideb = 0usize;
        let mut ifin = nb_sects;

        let w_first = occt_topo::topods::wire(&self.my_shapes[0])?;
        let w1_point = wire_edges(&w_first)?.iter().all(tool::degenerated);
        if w1_point {
            ideb += 1;
        }
        let w_last = occt_topo::topods::wire(&self.my_shapes[nb_sects - 1])?;
        let w2_point = wire_edges(&w_last)?.iter().all(tool::degenerated);
        if w2_point {
            ifin -= 1;
        }
        self.vclosed = self.my_shapes[0].is_same(&self.my_shapes[nb_sects - 1]);

        let w_ref = occt_topo::topods::wire(&self.my_shapes[ideb])?;
        let nb_edge = wire_edges(&w_ref)?
            .iter()
            .filter(|e| !tool::degenerated(e))
            .count();
        self.my_edges = vec![vec![Edge::default(); nb_sects]; nb_edge];

        self.uclosed = true;
        for jj in ideb..ifin {
            let w = occt_topo::topods::wire(&self.my_shapes[jj])?;
            let edges_j = wire_edges(&w)?;
            let mut ii = 0usize;
            for e in &edges_j {
                if ii >= nb_edge {
                    break;
                }
                if !tool::degenerated(e) {
                    self.my_edges[ii][jj] = e.clone();
                    let sign = if e.orientation() == Orientation::Forward {
                        (ii + 1) as i32
                    } else {
                        -((ii + 1) as i32)
                    };
                    self.my_indices.insert(shape_key(e.as_shape()), sign);
                }
                ii += 1;
            }
            let wc =
                check_wire_u_closed(&w, &self.my_edges[0][jj], &self.my_edges[nb_edge - 1][jj])?;
            if !wc {
                self.uclosed = false;
            }
        }

        if w1_point {
            let e = wire_edges(&w_first)?[0].clone();
            for row in &mut self.my_edges {
                row[0] = e.clone();
            }
        }
        if w2_point {
            let e = wire_edges(&w_last)?[0].clone();
            for row in &mut self.my_edges {
                row[nb_sects - 1] = e.clone();
            }
        }

        let tol = confusion();
        let mut surf = totalsurf(
            &self.my_edges,
            self.my_shapes.len(),
            nb_edge,
            &self.my_params,
            w1_point,
            w2_point,
            self.uclosed,
            self.vclosed,
            tol,
        )?;
        if surf.v_degree() < 2 {
            surf.increase_degree(surf.u_degree(), 2)?;
        }
        self.my_surface = Some(surf.clone());

        if build {
            self.my_laws.clear();
            for ii in 0..nb_edge {
                let mut nc: Vec<Curve> = Vec::with_capacity(nb_sects);
                for jj in 0..nb_sects {
                    let e = &self.my_edges[ii][jj];
                    let c: Curve = if tool::degenerated(e) {
                        let (vl, vf) = top_exp::vertices(e, true);
                        let poles = vec![tool::pnt(&vf), tool::pnt(&vl)];
                        let knots = vec![0.0, 1.0];
                        let mults = vec![2, 2];
                        Curve::BSpline(BSplineCurve::new(poles, knots, mults, 1, false)?)
                    } else {
                        let (c_opt, mut first, mut last) = tool::curve_transformed(e)?;
                        let mut cv = c_opt.ok_or(Error::NullObject("NSections: null curve"))?;
                        if e.orientation() == Orientation::Reversed {
                            let mut cbis = (*cv).clone();
                            let aux = cbis.reversed_parameter(first);
                            first = cbis.reversed_parameter(last);
                            last = aux;
                            cbis.reverse();
                            cv = Arc::new(cbis);
                        }
                        if ii > 0 || !tool::is_closed(e.as_shape()) {
                            Curve::Trimmed(TrimmedCurve::new(cv, first, last, true, false)?)
                        } else {
                            (*cv).clone()
                        }
                    };
                    nc.push(c);
                }
                let u_first = ii as f64;
                let u_last = (ii + 1) as f64;
                let ns = GeomFillNSections::with_ref_surf(
                    nc,
                    self.my_trsfs.clone(),
                    self.my_params.clone(),
                    u_first,
                    u_last,
                    self.v_first,
                    self.v_last,
                    Some(surf.clone()),
                )?;
                self.my_laws.push(Box::new(ns));
            }
        }
        Ok(())
    }

    pub fn surface(&self) -> Option<&BSplineSurface> {
        self.my_surface.as_ref()
    }
}

impl SectionLaw for NSections {
    fn nb_law(&self) -> usize {
        self.my_laws.len()
    }

    fn law(&self, index: usize) -> Result<&dyn GeomSectionLaw> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_NSections::Law"));
        }
        Ok(self.my_laws[index - 1].as_ref())
    }

    fn law_mut(&mut self, index: usize) -> Result<&mut dyn GeomSectionLaw> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_NSections::Law"));
        }
        Ok(self.my_laws[index - 1].as_mut())
    }

    fn index_of_edge(&self, edge: &Edge) -> Option<i32> {
        self.my_indices.get(&shape_key(edge.as_shape())).copied()
    }

    fn is_u_closed(&self) -> bool {
        self.uclosed
    }

    fn is_v_closed(&self) -> bool {
        self.vclosed
    }

    fn is_done(&self) -> bool {
        self.my_done
    }

    fn is_vertex(&self) -> bool {
        false
    }

    fn is_constant(&self) -> bool {
        false
    }

    fn vertex(&mut self, index: usize, param: f64) -> Result<Vertex> {
        let b = Builder;
        let v = b.make_vertex_empty();
        let nb_e = self.my_edges.len();
        if index >= 1 && index <= nb_e {
            let bs = self.my_laws[index - 1]
                .bspline_surface()
                .ok_or(Error::NullObject("NSections::Vertex: null surface"))?;
            let curve = bs.v_iso_check(param, true)?;
            let p = curve.value(curve.first_parameter())?;
            b.update_vertex(&v, &p, confusion())?;
        } else if index == nb_e + 1 && nb_e > 0 {
            let bs = self.my_laws[nb_e - 1]
                .bspline_surface()
                .ok_or(Error::NullObject("NSections::Vertex: null surface"))?;
            let curve = bs.v_iso_check(param, true)?;
            let p = curve.value(curve.last_parameter())?;
            b.update_vertex(&v, &p, confusion())?;
        }
        Ok(v)
    }

    fn vertex_tol(&mut self, index: usize, param: f64) -> Result<f64> {
        compute_vertex_tol(&mut self.my_laws, self.uclosed, index, param)
    }

    fn concatened_law(&self) -> Result<Option<Box<dyn GeomSectionLaw>>> {
        let surf = self
            .my_surface
            .as_ref()
            .ok_or(Error::NullObject("NSections::ConcatenedLaw"))?;
        let (uf, ul, vf, vl) = surf.bounds();
        let mut n_compo: Vec<Curve> = Vec::with_capacity(self.my_shapes.len());
        for &p in &self.my_params {
            n_compo.push(surf.v_iso_check(p, true)?);
        }
        let ns = GeomFillNSections::with_ref_surf(
            n_compo,
            self.my_trsfs.clone(),
            self.my_params.clone(),
            uf,
            ul,
            vf,
            vl,
            Some(surf.clone()),
        )?;
        Ok(Some(Box::new(ns)))
    }

    fn continuity(&self, index: usize, tol_angular: f64) -> Result<GeomShape> {
        let nb_e = self.my_edges.len();
        let mut cont = GeomShape::C0;
        for jj in 0..self.my_shapes.len() {
            let (e1, e2) = if index == 0 || index == nb_e {
                if !self.uclosed {
                    return Ok(GeomShape::C0);
                }
                (&self.my_edges[nb_e - 1][jj], &self.my_edges[0][jj])
            } else {
                (&self.my_edges[index - 1][jj], &self.my_edges[index][jj])
            };
            let v1 = if e1.orientation() == Orientation::Reversed {
                top_exp::first_vertex(e1, false)
            } else {
                top_exp::last_vertex(e1, false)
            };
            let v2 = if e2.orientation() == Orientation::Reversed {
                top_exp::last_vertex(e2, false)
            } else {
                top_exp::first_vertex(e2, false)
            };
            let cont_jj = if tool::degenerated(e1) || tool::degenerated(e2) {
                GeomShape::CN
            } else {
                let u1 = tool::parameter(&v1, e1)?;
                let u2 = tool::parameter(&v2, e2)?;
                let c1 = BRepAdaptorCurve::new(e1)?;
                let c2 = BRepAdaptorCurve::new(e2)?;
                let eps = tool::tolerance_vertex(&v2) + tool::tolerance_vertex(&v1);
                brep_lprop_continuity(&c1, &c2, u1, u2, eps, tol_angular)?
            };
            if jj == 0 || (cont as i32) > (cont_jj as i32) {
                cont = cont_jj;
            }
        }
        Ok(cont)
    }

    fn d0(&mut self, v: f64) -> Result<Shape> {
        let mut mw = MakeWire::new();
        for law in &self.my_laws {
            let bs = law
                .bspline_surface()
                .ok_or(Error::NullObject("NSections::D0: null surface"))?;
            let curve: HCurve = Arc::new(bs.v_iso_check(v, true)?);
            let first = curve.first_parameter();
            let last = curve.last_parameter();
            let e = MakeEdge::curve_params(&curve, first, last)?.edge()?.clone();
            mw.add_edge(&e)?;
        }
        Ok(mw.wire()?.oriented(Orientation::Forward).into_shape())
    }

    fn edge(&self, index: usize) -> Option<&Edge> {
        if index == 0 || index > self.my_edges.len() {
            return None;
        }
        Some(&self.my_edges[index - 1][0])
    }

    fn init_wire_iter(&mut self, w: &Wire) -> Result<()> {
        self.my_iter = Some(WireExplorer::new(w)?);
        Ok(())
    }

    fn current_edge(&mut self) -> Result<Edge> {
        let Some(ref mut it) = self.my_iter else {
            return Ok(Edge::default());
        };
        let mut e = Edge::default();
        let mut suivant = false;
        if it.more() {
            e = it.current().clone();
            suivant = tool::degenerated(&e);
        }
        while suivant {
            it.next()?;
            if !it.more() {
                break;
            }
            e = it.current().clone();
            suivant = tool::degenerated(&e) && it.more();
        }
        if it.more() {
            it.next()?;
        }
        Ok(e)
    }
}
