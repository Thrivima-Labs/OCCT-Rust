// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BRepBlend/`:
//! - `BRepBlend_PointOnRst.{hxx,lxx,cxx}`
//! - `BRepBlend_Extremity.{hxx,lxx,cxx}`
//! - `BRepBlend_Line.{hxx,lxx,cxx}`
//! - `BRepBlend_HCurveTool.{hxx,lxx,cxx}`
//! - `BRepBlend_HCurve2dTool.{hxx,lxx,cxx}`
//! - `BRepBlend_BlendTool.{hxx,lxx,cxx}`
//! - `BRepBlend_CurvPointRadInv.{hxx,cxx}`
//! - `BRepBlend_SurfPointConstRadInv.{hxx,cxx}`
//! - `BRepBlend_SurfPointEvolRadInv.{hxx,cxx}`
//! - `BRepBlend_SurfCurvConstRadInv.{hxx,cxx}`
//! - `BRepBlend_SurfCurvEvolRadInv.{hxx,cxx}`
//! - `BRepBlend_RstRstConstRad`, `BRepBlend_RstRstEvolRad`
//! - `BRepBlend_SurfRstConstRad`, `BRepBlend_SurfRstEvolRad`
//! - `BRepBlend_Walking.{hxx,cxx}`
//! - `BRepBlend_CSWalking.{hxx,cxx}`
//! - `BRepBlend_AppSurface.{hxx,lxx,cxx}`

pub mod inv;
pub mod rst;
pub mod walking;

pub use inv::{
    CurvPointRadInv, SurfCurvConstRadInv, SurfCurvEvolRadInv, SurfPointConstRadInv,
    SurfPointEvolRadInv,
};
pub use rst::{RstRstConstRad, RstRstEvolRad, SurfRstConstRad, SurfRstEvolRad};
pub use walking::{AppSurface, CSWalking, Walking};

use std::sync::Arc;

use occt_blend::blend::BlendPoint;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::Curve2d;
use occt_geom::{CurveType, GeomCurve, Shape as GeomAbsShape};
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_topo::{Edge, Vertex};

use crate::error::{Error, Result};

/// Port of `IntSurf_TypeTrans`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TypeTrans {
    In,
    Out,
    Touch,
    Undecided,
}

/// Port of `IntSurf_Situation`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Situation {
    Inside,
    Outside,
    Unknown,
}

/// Port of `IntSurf_Transition`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transition {
    pub tangent: bool,
    pub posit: Situation,
    pub typ: TypeTrans,
    pub opposite: bool,
}

impl Default for Transition {
    fn default() -> Self {
        Self {
            tangent: false,
            posit: Situation::Unknown,
            typ: TypeTrans::Undecided,
            opposite: false,
        }
    }
}

impl Transition {
    pub fn new(tangent: bool, typ: TypeTrans) -> Self {
        Self {
            tangent,
            posit: Situation::Unknown,
            typ,
            opposite: false,
        }
    }

    pub fn with_situation(tangent: bool, posit: Situation, opposite: bool) -> Self {
        Self {
            tangent,
            posit,
            typ: TypeTrans::Touch,
            opposite,
        }
    }

    pub fn transition_type(&self) -> TypeTrans {
        self.typ
    }

    pub fn situation(&self) -> Situation {
        self.posit
    }

    pub fn is_opposite(&self) -> bool {
        self.opposite
    }
}

/// Port of `BRepBlend_PointOnRst`.
#[derive(Clone, Debug)]
pub struct PointOnRst {
    arc: Option<Arc<Curve2d>>,
    traline: Transition,
    traarc: Transition,
    prm: f64,
}

impl Default for PointOnRst {
    fn default() -> Self {
        Self {
            arc: None,
            traline: Transition::default(),
            traarc: Transition::default(),
            prm: 0.0,
        }
    }
}

impl PointOnRst {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_arc(
        arc: Arc<Curve2d>,
        param: f64,
        tline: Transition,
        tarc: Transition,
    ) -> Self {
        Self {
            arc: Some(arc),
            traline: tline,
            traarc: tarc,
            prm: param,
        }
    }

    pub fn set_arc(
        &mut self,
        arc: Arc<Curve2d>,
        param: f64,
        tline: Transition,
        tarc: Transition,
    ) {
        self.arc = Some(arc);
        self.prm = param;
        self.traline = tline;
        self.traarc = tarc;
    }

    pub fn arc(&self) -> Option<&Arc<Curve2d>> {
        self.arc.as_ref()
    }

    pub fn parameter_on_arc(&self) -> f64 {
        self.prm
    }

    pub fn transition_on_line(&self) -> Transition {
        self.traline
    }

    pub fn transition_on_arc(&self) -> Transition {
        self.traarc
    }
}

/// Port of `BRepBlend_Extremity`.
#[derive(Clone, Debug)]
pub struct Extremity {
    vtx: Option<Vertex>,
    seqpt: Vec<PointOnRst>,
    pt: Pnt,
    tang: Vec3,
    param: f64,
    u: f64,
    v: f64,
    tol: f64,
    isvtx: bool,
    hastang: bool,
}

impl Default for Extremity {
    fn default() -> Self {
        Self {
            vtx: None,
            seqpt: Vec::new(),
            pt: Pnt::default(),
            tang: Vec3::default(),
            param: 0.0,
            u: 0.0,
            v: 0.0,
            tol: 0.0,
            isvtx: false,
            hastang: false,
        }
    }
}

impl Extremity {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepBlend_Extremity(P, U, V, Param, Tol)`.
    pub fn from_pnt(p: Pnt, u: f64, v: f64, param: f64, tol: f64) -> Self {
        Self {
            pt: p,
            u,
            v,
            param,
            tol,
            ..Self::default()
        }
    }

    /// `BRepBlend_Extremity(P, U, V, Param, Tol, Vtx)`.
    pub fn from_vertex(p: Pnt, u: f64, v: f64, param: f64, tol: f64, vtx: Vertex) -> Self {
        Self {
            pt: p,
            u,
            v,
            param,
            tol,
            vtx: Some(vtx),
            isvtx: true,
            ..Self::default()
        }
    }

    /// `BRepBlend_Extremity(P, W, Tol, Vtx)`.
    pub fn from_curve_vertex(p: Pnt, w: f64, tol: f64, vtx: Vertex) -> Self {
        Self {
            pt: p,
            param: w,
            tol,
            vtx: Some(vtx),
            isvtx: true,
            ..Self::default()
        }
    }

    pub fn set_value(&mut self, p: Pnt, u: f64, v: f64, param: f64, tol: f64) {
        self.pt = p;
        self.u = u;
        self.v = v;
        self.param = param;
        self.tol = tol;
        self.isvtx = false;
        self.vtx = None;
    }

    pub fn set_vertex(&mut self, v: Vertex) {
        self.vtx = Some(v);
        self.isvtx = true;
    }

    pub fn set_tangent(&mut self, tangent: Vec3) {
        self.tang = tangent;
        self.hastang = true;
    }

    pub fn has_tangent(&self) -> bool {
        self.hastang
    }

    pub fn tangent(&self) -> Result<Vec3> {
        if !self.hastang {
            return Err(Error::NoSuchObject("Extremity has no tangent"));
        }
        Ok(self.tang)
    }

    pub fn value(&self) -> Pnt {
        self.pt
    }

    pub fn parameters(&self) -> (f64, f64) {
        (self.u, self.v)
    }

    pub fn parameter(&self) -> f64 {
        self.param
    }

    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    pub fn is_vertex(&self) -> bool {
        self.isvtx
    }

    pub fn vertex(&self) -> Option<&Vertex> {
        self.vtx.as_ref()
    }

    pub fn add_arc(&mut self, arc: Arc<Curve2d>, param: f64, tline: Transition, tarc: Transition) {
        self.seqpt
            .push(PointOnRst::from_arc(arc, param, tline, tarc));
    }

    pub fn nb_point_on_rst(&self) -> usize {
        self.seqpt.len()
    }

    pub fn point_on_rst(&self, idx: usize) -> Result<&PointOnRst> {
        if idx == 0 || idx > self.seqpt.len() {
            return Err(Error::OutOfRange("Extremity::point_on_rst"));
        }
        Ok(&self.seqpt[idx - 1])
    }
}

/// Port of `BRepBlend_Line`.
#[derive(Clone, Debug)]
pub struct Line {
    line: Vec<BlendPoint>,
    tras1: TypeTrans,
    tras2: TypeTrans,
    stp1: Extremity,
    stp2: Extremity,
    endp1: Extremity,
    endp2: Extremity,
    hass1: bool,
    hass2: bool,
    hass1_end: bool,
    hass2_end: bool,
}

impl Default for Line {
    fn default() -> Self {
        Self {
            line: Vec::new(),
            tras1: TypeTrans::Undecided,
            tras2: TypeTrans::Undecided,
            stp1: Extremity::new(),
            stp2: Extremity::new(),
            endp1: Extremity::new(),
            endp2: Extremity::new(),
            hass1: false,
            hass2: false,
            hass1_end: false,
            hass2_end: false,
        }
    }
}

impl Line {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.line.clear();
        self.hass1 = false;
        self.hass2 = false;
        self.hass1_end = false;
        self.hass2_end = false;
    }

    pub fn append(&mut self, p: BlendPoint) {
        self.line.push(p);
    }

    pub fn prepend(&mut self, p: BlendPoint) {
        self.line.insert(0, p);
    }

    pub fn insert_before(&mut self, index: usize, p: BlendPoint) {
        let idx = index.saturating_sub(1).min(self.line.len());
        self.line.insert(idx, p);
    }

    pub fn remove(&mut self, from_index: usize, to_index: usize) {
        if from_index >= 1 && to_index >= from_index && to_index <= self.line.len() {
            self.line.drain((from_index - 1)..to_index);
        }
    }

    pub fn set_transitions(&mut self, tran_s1: TypeTrans, tran_s2: TypeTrans) {
        self.tras1 = tran_s1;
        self.tras2 = tran_s2;
    }

    pub fn set_start_points(&mut self, start_pt1: Extremity, start_pt2: Extremity) {
        self.stp1 = start_pt1;
        self.stp2 = start_pt2;
        self.hass1 = true;
        self.hass2 = true;
    }

    pub fn set_end_points(&mut self, end_pt1: Extremity, end_pt2: Extremity) {
        self.endp1 = end_pt1;
        self.endp2 = end_pt2;
        self.hass1_end = true;
        self.hass2_end = true;
    }

    pub fn nb_points(&self) -> usize {
        self.line.len()
    }

    /// 1-based indexing matching OCCT `BRepBlend_Line::Point(Index)`.
    pub fn point(&self, index: usize) -> Result<&BlendPoint> {
        if index == 0 || index > self.line.len() {
            return Err(Error::OutOfRange("Line::point"));
        }
        Ok(&self.line[index - 1])
    }

    pub fn points(&self) -> &[BlendPoint] {
        &self.line
    }

    pub fn transition_on_s1(&self) -> TypeTrans {
        self.tras1
    }

    pub fn transition_on_s2(&self) -> TypeTrans {
        self.tras2
    }

    pub fn start_point_on_first(&self) -> &Extremity {
        &self.stp1
    }

    pub fn start_point_on_second(&self) -> &Extremity {
        &self.stp2
    }

    pub fn end_point_on_first(&self) -> &Extremity {
        &self.endp1
    }

    pub fn end_point_on_second(&self) -> &Extremity {
        &self.endp2
    }

    pub fn has_start_points(&self) -> bool {
        self.hass1 && self.hass2
    }

    pub fn has_end_points(&self) -> bool {
        self.hass1_end && self.hass2_end
    }
}

/// Port of `BRepBlend_HCurveTool` (inline helpers over `CurveAdaptor`).
pub struct HCurveTool;

impl HCurveTool {
    #[inline]
    pub fn first_parameter(c: &CurveAdaptor) -> f64 {
        c.first_parameter()
    }

    #[inline]
    pub fn last_parameter(c: &CurveAdaptor) -> f64 {
        c.last_parameter()
    }

    #[inline]
    pub fn get_type(c: &CurveAdaptor) -> Result<CurveType> {
        Ok(c.get_type())
    }

    #[inline]
    pub fn value(c: &CurveAdaptor, u: f64) -> Result<Pnt> {
        Ok(c.value(u)?)
    }

    #[inline]
    pub fn d1(c: &CurveAdaptor, u: f64) -> Result<(Pnt, Vec3)> {
        let r = c.d1(u)?;
        Ok((r.p, r.d1))
    }

    #[inline]
    pub fn d2(c: &CurveAdaptor, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = c.d2(u)?;
        Ok((r.p, r.d1, r.d2))
    }

    #[inline]
    pub fn resolution(c: &CurveAdaptor, r3d: f64) -> Result<f64> {
        Ok(c.resolution(r3d)?)
    }

    #[inline]
    pub fn nb_intervals(c: &CurveAdaptor, s: GeomAbsShape) -> Result<i32> {
        Ok(c.nb_intervals(s)?)
    }

    #[inline]
    pub fn intervals(c: &CurveAdaptor, s: GeomAbsShape) -> Result<Vec<f64>> {
        Ok(c.intervals(s)?)
    }

    pub fn nb_samples(c: &CurveAdaptor, u0: f64, u1: f64) -> i32 {
        let typ = c.get_type();
        match typ {
            CurveType::BezierCurve => 20,
            CurveType::BSplineCurve => 24,
            CurveType::Line => 2,
            _ => {
                let n = ((u1 - u0).abs() * 10.0).ceil() as i32;
                n.clamp(10, 40)
            }
        }
    }
}

/// Port of `BRepBlend_HCurve2dTool` (inline helpers over `Curve2dAdaptor`).
pub struct HCurve2dTool;

impl HCurve2dTool {
    #[inline]
    pub fn first_parameter(c: &Curve2dAdaptor) -> f64 {
        c.first_parameter()
    }

    #[inline]
    pub fn last_parameter(c: &Curve2dAdaptor) -> f64 {
        c.last_parameter()
    }

    #[inline]
    pub fn value(c: &Curve2dAdaptor, u: f64) -> Result<Pnt2d> {
        Ok(c.value(u)?)
    }

    #[inline]
    pub fn d1(c: &Curve2dAdaptor, u: f64) -> Result<(Pnt2d, Vec2d)> {
        let r = c.d1(u)?;
        Ok((r.p, r.d1))
    }

    #[inline]
    pub fn resolution(c: &Curve2dAdaptor, r3d: f64) -> Result<f64> {
        Ok(c.resolution(r3d))
    }

    pub fn nb_samples(c: &Curve2dAdaptor, u0: f64, u1: f64) -> i32 {
        let typ = c.get_type();
        match typ {
            CurveType::Line => 2,
            CurveType::BezierCurve => 20,
            _ => {
                let n = ((u1 - u0).abs() * 10.0).ceil() as i32;
                n.clamp(10, 40)
            }
        }
    }
}

/// Port of `BRepBlend_BlendTool`.
pub struct BlendTool;

impl BlendTool {
    /// `BRepBlend_BlendTool::SingularOnUMin`
    pub fn singular_on_u_min(_s: &SurfaceAdaptor) -> bool {
        false
    }

    /// `BRepBlend_BlendTool::SingularOnUMax`
    pub fn singular_on_u_max(_s: &SurfaceAdaptor) -> bool {
        false
    }

    /// `BRepBlend_BlendTool::SingularOnVMin`
    pub fn singular_on_v_min(_s: &SurfaceAdaptor) -> bool {
        false
    }

    /// `BRepBlend_BlendTool::SingularOnVMax`
    pub fn singular_on_v_max(_s: &SurfaceAdaptor) -> bool {
        false
    }

    /// `BRepBlend_BlendTool::Tolerance`
    pub fn tolerance(edge: &Edge, _s: &SurfaceAdaptor) -> f64 {
        occt_topo::brep::tool::tolerance_edge(edge)
    }

    /// `BRepBlend_BlendTool::Inters`
    pub fn inters(p1: Pnt2d, p2: Pnt2d, _s: &SurfaceAdaptor, c: &Curve2dAdaptor, tol: f64) -> Option<(f64, Pnt2d)> {
        let u0 = c.first_parameter();
        let u1 = c.last_parameter();
        let d = Vec2d::from_points(&p1, &p2);
        let dlen = d.magnitude();
        if dlen <= tol {
            return None;
        }
        // Sample-and-refine intersection of segment (p1, p2) with 2D curve c.
        let n = 32;
        let mut best_t = None;
        let mut prev_s: Option<(f64, f64)> = None;
        for i in 0..=n {
            let w = u0 + (u1 - u0) * (i as f64 / n as f64);
            let Ok(pc) = c.value(w) else { continue };
            let v = Vec2d::from_points(&p1, &pc);
            let side = d.x() * v.y() - d.y() * v.x();
            if let Some((pw, ps)) = prev_s {
                if (ps <= 0.0 && side >= 0.0) || (ps >= 0.0 && side <= 0.0) {
                    let denom = ps - side;
                    let frac = if denom.abs() > 1e-30 { ps / denom } else { 0.5 };
                    let wm = pw + frac * (w - pw);
                    if let Ok(pm) = c.value(wm) {
                        let t = Vec2d::from_points(&p1, &pm).dot(&d) / (dlen * dlen);
                        if (-1e-7..=1.0 + 1e-7).contains(&t) {
                            best_t = Some((wm, pm));
                            break;
                        }
                    }
                }
            }
            prev_s = Some((w, side));
        }
        best_t
    }

    /// `BRepBlend_BlendTool::Parameter`
    pub fn parameter(v: &Vertex, e: &Edge) -> Result<f64> {
        Ok(occt_topo::brep::tool::parameter(v, e)?)
    }
}

/// Port of `BRepBlend_BlendTool` curve adaptor helper for 3D guide curve evaluation.
pub fn curve_eval_d1(c: &dyn GeomCurve, u: f64) -> Result<(Pnt, Vec3)> {
    let r = c.d1(u)?;
    Ok((r.p, r.d1))
}
