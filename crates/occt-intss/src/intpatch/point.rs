//! Port of IntPatch_Point.hxx/.lxx/.cxx: a vertex of an intersection line, with its position on both surfaces,
//! its parameter on the line and, for each surface, the restriction arc (and domain vertex) it lies on.
//!
//! OCCT's accessors guarded by an inline `throw Standard_DomainError` (VertexOnS1, ArcOnS1, TransitionOnS1, ...)
//! return `Err(Error::Domain)` under the same conditions. Handles may be null in OCCT (SetVertex without SetArc
//! leaves the arc null): they are `Option`s here, and OCCT's handle comparison `a == b` is [`same_arc`].

use crate::adaptor::{HCurve2d, HVertexHandle};
use crate::intsurf::{PntOn2S, Transition, TypeTrans};
use crate::{Error, Result};
use occt_gp::Pnt;
use std::sync::Arc;

/// OCCT's `handle1 == handle2` on two (possibly null) arcs: pointer identity, null equal to null.
#[inline]
pub fn same_arc(a: Option<&HCurve2d>, b: Option<&HCurve2d>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(a), Some(b)) => Arc::ptr_eq(a, b),
        _ => false,
    }
}

/// OCCT's `handle1 == handle2` on two (possibly null) domain vertices.
#[inline]
pub fn same_vertex(a: Option<&HVertexHandle>, b: Option<&HVertexHandle>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(a), Some(b)) => Arc::ptr_eq(a, b),
        _ => false,
    }
}

/// IntPatch_Point.
#[derive(Clone, Debug, Default)]
pub struct Point {
    pt: PntOn2S,
    para: f64,
    tol: f64,
    tgt: bool,
    mult: bool,
    on_s1: bool,
    vtxon_s1: bool,
    v_s1: Option<HVertexHandle>,
    arc_s1: Option<HCurve2d>,
    traline1: Transition,
    tra1: Transition,
    prm1: f64,
    on_s2: bool,
    vtxon_s2: bool,
    v_s2: Option<HVertexHandle>,
    arc_s2: Option<HCurve2d>,
    traline2: Transition,
    tra2: Transition,
    prm2: f64,
}

const DOM: Error = Error::Domain("IntPatch_Point");

impl Point {
    /// IntPatch_Point(): everything zero / false, transitions undecided, no arc, no vertex.
    pub fn new() -> Point {
        Point::default()
    }

    /// SetValue(Pt, Tol, Tangent): resets the domain flags (not the arcs nor the parameters on the surfaces).
    pub fn set_value_tol(&mut self, pt: &Pnt, tol: f64, tangent: bool) {
        self.on_s1 = false;
        self.on_s2 = false;
        self.vtxon_s1 = false;
        self.vtxon_s2 = false;
        self.mult = false;
        self.tgt = tangent;
        self.pt.set_value_pnt(pt);
        self.tol = tol;
    }
    /// SetValue(Pt): the 3D point only.
    #[inline]
    pub fn set_value(&mut self, pt: &Pnt) {
        self.pt.set_value_pnt(pt);
    }
    /// SetValue(thePOn2S)
    #[inline]
    pub fn set_pnt_on_2s(&mut self, p: &PntOn2S) {
        self.pt = *p;
    }
    #[inline]
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tol = tol;
    }
    #[inline]
    pub fn set_parameters(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) {
        self.pt.set_params(u1, v1, u2, v2);
    }
    /// SetParameter(Para): the parameter on the line.
    #[inline]
    pub fn set_parameter(&mut self, para: f64) {
        self.para = para;
    }
    /// SetVertex(OnFirst, V): also marks the point as on the domain of that surface.
    pub fn set_vertex(&mut self, on_first: bool, v: Option<HVertexHandle>) {
        if on_first {
            self.on_s1 = true;
            self.vtxon_s1 = true;
            self.v_s1 = v;
        } else {
            self.on_s2 = true;
            self.vtxon_s2 = true;
            self.v_s2 = v;
        }
    }
    /// SetArc(OnFirst, A, Param, TLine, TArc)
    pub fn set_arc(&mut self, on_first: bool, a: Option<HCurve2d>, param: f64, tline: Transition, tarc: Transition) {
        if on_first {
            self.on_s1 = true;
            self.arc_s1 = a;
            self.traline1 = tline;
            self.tra1 = tarc;
            self.prm1 = param;
        } else {
            self.on_s2 = true;
            self.arc_s2 = a;
            self.traline2 = tline;
            self.tra2 = tarc;
            self.prm2 = param;
        }
    }
    #[inline]
    pub fn set_multiple(&mut self, is_mult: bool) {
        self.mult = is_mult;
    }

    #[inline]
    pub fn value(&self) -> &Pnt {
        self.pt.value()
    }
    #[inline]
    pub fn parameter_on_line(&self) -> f64 {
        self.para
    }
    #[inline]
    pub fn tolerance(&self) -> f64 {
        self.tol
    }
    #[inline]
    pub fn is_tangency_point(&self) -> bool {
        self.tgt
    }
    #[inline]
    pub fn parameters_on_s1(&self) -> (f64, f64) {
        self.pt.parameters_on_s1()
    }
    #[inline]
    pub fn parameters_on_s2(&self) -> (f64, f64) {
        self.pt.parameters_on_s2()
    }
    #[inline]
    pub fn is_multiple(&self) -> bool {
        self.mult
    }
    #[inline]
    pub fn is_on_dom_s1(&self) -> bool {
        self.on_s1
    }
    #[inline]
    pub fn is_vertex_on_s1(&self) -> bool {
        self.vtxon_s1
    }
    /// VertexOnS1: DomainError unless IsVertexOnS1. The handle may still be null (`None`).
    pub fn vertex_on_s1(&self) -> Result<Option<&HVertexHandle>> {
        if !self.vtxon_s1 {
            return Err(DOM);
        }
        Ok(self.v_s1.as_ref())
    }
    /// ArcOnS1: DomainError unless IsOnDomS1. The handle may be null (`None`) after SetVertex alone.
    pub fn arc_on_s1(&self) -> Result<Option<&HCurve2d>> {
        if !self.on_s1 {
            return Err(DOM);
        }
        Ok(self.arc_s1.as_ref())
    }
    pub fn transition_line_arc1(&self) -> Result<&Transition> {
        if !self.on_s1 {
            return Err(DOM);
        }
        Ok(&self.traline1)
    }
    pub fn transition_on_s1(&self) -> Result<&Transition> {
        if !self.on_s1 {
            return Err(DOM);
        }
        Ok(&self.tra1)
    }
    pub fn parameter_on_arc1(&self) -> Result<f64> {
        if !self.on_s1 {
            return Err(DOM);
        }
        Ok(self.prm1)
    }
    #[inline]
    pub fn is_on_dom_s2(&self) -> bool {
        self.on_s2
    }
    #[inline]
    pub fn is_vertex_on_s2(&self) -> bool {
        self.vtxon_s2
    }
    pub fn vertex_on_s2(&self) -> Result<Option<&HVertexHandle>> {
        if !self.vtxon_s2 {
            return Err(DOM);
        }
        Ok(self.v_s2.as_ref())
    }
    pub fn arc_on_s2(&self) -> Result<Option<&HCurve2d>> {
        if !self.on_s2 {
            return Err(DOM);
        }
        Ok(self.arc_s2.as_ref())
    }
    pub fn transition_line_arc2(&self) -> Result<&Transition> {
        if !self.on_s2 {
            return Err(DOM);
        }
        Ok(&self.traline2)
    }
    pub fn transition_on_s2(&self) -> Result<&Transition> {
        if !self.on_s2 {
            return Err(DOM);
        }
        Ok(&self.tra2)
    }
    pub fn parameter_on_arc2(&self) -> Result<f64> {
        if !self.on_s2 {
            return Err(DOM);
        }
        Ok(self.prm2)
    }
    #[inline]
    pub fn pnt_on_2s(&self) -> &PntOn2S {
        &self.pt
    }
    /// Parameters(U1, V1, U2, V2)
    #[inline]
    pub fn parameters(&self) -> (f64, f64, f64, f64) {
        self.pt.parameters()
    }

    /// The stored fields of one side whatever the flags say, for code and tests that need them unchecked:
    /// (arc, vertex, transition on line, transition on arc, parameter on arc).
    pub fn raw_side(&self, on_first: bool) -> (Option<&HCurve2d>, Option<&HVertexHandle>, &Transition, &Transition, f64) {
        if on_first {
            (self.arc_s1.as_ref(), self.v_s1.as_ref(), &self.traline1, &self.tra1, self.prm1)
        } else {
            (self.arc_s2.as_ref(), self.v_s2.as_ref(), &self.traline2, &self.tra2, self.prm2)
        }
    }

    /// The stored arc of one side (ArcOnS1/ArcOnS2 without the check: for comparisons already guarded by
    /// IsOnDomS1/S2).
    #[inline]
    pub fn arc(&self, on_first: bool) -> Option<&HCurve2d> {
        if on_first {
            self.arc_s1.as_ref()
        } else {
            self.arc_s2.as_ref()
        }
    }

    /// Copies the arc data of side `on_first` from `o` (OCCT's `X.SetArc(f, o.ArcOnS(), o.ParameterOnArc(),
    /// o.TransitionLineArc(), o.TransitionOnS())`), failing like OCCT's accessors when `o` is not on that domain.
    pub fn set_arc_from(&mut self, on_first: bool, o: &Point) -> Result<()> {
        let (a, p, tl, ta) = if on_first {
            (o.arc_on_s1()?.cloned(), o.parameter_on_arc1()?, *o.transition_line_arc1()?, *o.transition_on_s1()?)
        } else {
            (o.arc_on_s2()?.cloned(), o.parameter_on_arc2()?, *o.transition_line_arc2()?, *o.transition_on_s2()?)
        };
        self.set_arc(on_first, a, p, tl, ta);
        Ok(())
    }

    /// ReverseTransition: In <-> Out on the line and arc transitions of each domain the point is on; any other
    /// type becomes a default (undecided) transition, as OCCT rebuilds them from IntSurf_Transition().
    pub fn reverse_transition(&mut self) {
        fn rev(t: &Transition) -> Transition {
            let mut r = Transition::default();
            match t.transition_type() {
                TypeTrans::In => r.set_value_type(false, TypeTrans::Out),
                TypeTrans::Out => r.set_value_type(false, TypeTrans::In),
                _ => {}
            }
            r
        }
        if self.on_s1 {
            self.traline1 = rev(&self.traline1);
            self.tra1 = rev(&self.tra1);
        }
        if self.on_s2 {
            self.traline2 = rev(&self.traline2);
            self.tra2 = rev(&self.tra2);
        }
    }
}
