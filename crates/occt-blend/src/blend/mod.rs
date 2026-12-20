// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/Blend/`:
//! `Blend_Status.hxx`, `Blend_DecrochStatus.hxx`, `Blend_Point.{hxx,lxx,cxx}`,
//! `Blend_Debug.cxx`, `Blend_AppFunction.{hxx,cxx}`, `Blend_Function.{hxx,cxx}`,
//! `Blend_CSFunction.{hxx,cxx}`, `Blend_FuncInv.{hxx,cxx}`,
//! `Blend_RstRstFunction.{hxx,cxx}`, `Blend_SurfRstFunction.{hxx,cxx}`,
//! `Blend_SurfCurvFuncInv.{hxx,cxx}`, `Blend_SurfPointFuncInv.{hxx,cxx}`,
//! `Blend_CurvPointFuncInv.{hxx,cxx}`.

use std::sync::atomic::{AtomicBool, Ordering};

use occt_brepadaptor::Curve2dAdaptor;
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSetWithDerivatives, Vector};

use crate::error::{Error, Result};

/// Port of `Blend_Status`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum BlendStatus {
    StepTooLarge = 0,
    StepTooSmall = 1,
    Backward = 2,
    SamePoints = 3,
    OnRst1 = 4,
    OnRst2 = 5,
    OnRst12 = 6,
    Ok = 7,
}

/// Port of `Blend_DecrochStatus`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum BlendDecrochStatus {
    NoDecroch = 0,
    DecrochRst1 = 1,
    DecrochRst2 = 2,
    DecrochBoth = 3,
}

// Blend_Debug.cxx global flags.
static BLEND_TRACE_DRAWSECT: AtomicBool = AtomicBool::new(false);
static BLEND_CONTEXT_NOTESTDEFL: AtomicBool = AtomicBool::new(false);

/// `Blend_SettraceDRAWSECT`.
pub fn set_trace_drawsect(b: bool) {
    BLEND_TRACE_DRAWSECT.store(b, Ordering::Relaxed);
}

/// `Blend_GettraceDRAWSECT`.
pub fn get_trace_drawsect() -> bool {
    BLEND_TRACE_DRAWSECT.load(Ordering::Relaxed)
}

/// `Blend_SetcontextNOTESTDEFL`.
pub fn set_context_notestdefl(b: bool) {
    BLEND_CONTEXT_NOTESTDEFL.store(b, Ordering::Relaxed);
}

/// `Blend_GetcontextNOTESTDEFL`.
pub fn get_context_notestdefl() -> bool {
    BLEND_CONTEXT_NOTESTDEFL.load(Ordering::Relaxed)
}

/// Port of `Blend_Point`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlendPoint {
    pt1: Pnt,
    pt2: Pnt,
    tg1: Vec3,
    tg2: Vec3,
    prm: f64,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    pc1: f64,
    pc2: f64,
    utg12d: f64,
    vtg12d: f64,
    utg22d: f64,
    vtg22d: f64,
    hass1: bool,
    hass2: bool,
    hasc1: bool,
    hasc2: bool,
    istgt: bool,
}

impl Default for BlendPoint {
    /// `Blend_Point::Blend_Point()`.
    fn default() -> Self {
        Self {
            pt1: Pnt::default(),
            pt2: Pnt::default(),
            tg1: Vec3::default(),
            tg2: Vec3::default(),
            prm: 0.0,
            u1: 0.0,
            v1: 0.0,
            u2: 0.0,
            v2: 0.0,
            pc1: 0.0,
            pc2: 0.0,
            utg12d: 0.0,
            vtg12d: 0.0,
            utg22d: 0.0,
            vtg22d: 0.0,
            hass1: false,
            hass2: false,
            hasc1: false,
            hasc2: false,
            istgt: true,
        }
    }
}

impl BlendPoint {
    /// Default constructor.
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a point on 2 surfaces, with tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_ss_with_tg(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) -> Self {
        Self {
            pt1,
            pt2,
            tg1,
            tg2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            pc1: 0.0,
            pc2: 0.0,
            utg12d: tg12d.x(),
            vtg12d: tg12d.y(),
            utg22d: tg22d.x(),
            vtg22d: tg22d.y(),
            hass1: true,
            hass2: true,
            hasc1: false,
            hasc2: false,
            istgt: false,
        }
    }

    /// Creates a point on 2 surfaces, without tangents.
    pub fn new_ss(pt1: Pnt, pt2: Pnt, param: f64, u1: f64, v1: f64, u2: f64, v2: f64) -> Self {
        Self {
            pt1,
            pt2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            hass1: true,
            hass2: true,
            hasc1: false,
            hasc2: false,
            istgt: true,
            ..Self::default()
        }
    }

    /// Creates a point on a surface and a curve, with tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_sc_with_tg(
        pts: Pnt,
        ptc: Pnt,
        param: f64,
        u: f64,
        v: f64,
        w: f64,
        tgs: Vec3,
        tgc: Vec3,
        tg2d: Vec2d,
    ) -> Self {
        Self {
            pt1: pts,
            pt2: ptc,
            tg1: tgs,
            tg2: tgc,
            prm: param,
            u1: u,
            v1: v,
            pc2: w,
            utg12d: tg2d.x(),
            vtg12d: tg2d.y(),
            hass1: true,
            hass2: false,
            hasc1: false,
            hasc2: true,
            istgt: false,
            ..Self::default()
        }
    }

    /// Creates a point on a surface and a curve, without tangents.
    pub fn new_sc(pts: Pnt, ptc: Pnt, param: f64, u: f64, v: f64, w: f64) -> Self {
        Self {
            pt1: pts,
            pt2: ptc,
            prm: param,
            u1: u,
            v1: v,
            pc2: w,
            hass1: true,
            hass2: false,
            hasc1: false,
            hasc2: true,
            istgt: true,
            ..Self::default()
        }
    }

    /// Creates a point on a surface and a curve on surface, with tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_scs_with_tg(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) -> Self {
        Self {
            pt1,
            pt2,
            tg1,
            tg2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            pc2: pc,
            utg12d: tg12d.x(),
            vtg12d: tg12d.y(),
            utg22d: tg22d.x(),
            vtg22d: tg22d.y(),
            hass1: true,
            hass2: true,
            hasc1: false,
            hasc2: true,
            istgt: false,
            ..Self::default()
        }
    }

    /// Creates a point on a surface and a curve on surface, without tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_scs(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc: f64,
    ) -> Self {
        Self {
            pt1,
            pt2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            pc2: pc,
            hass1: true,
            hass2: true,
            hasc1: false,
            hasc2: true,
            istgt: true,
            ..Self::default()
        }
    }

    /// Creates a point on two curves on surfaces, with tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_rst_rst_with_tg(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc1: f64,
        pc2: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) -> Self {
        Self {
            pt1,
            pt2,
            tg1,
            tg2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            pc1,
            pc2,
            utg12d: tg12d.x(),
            vtg12d: tg12d.y(),
            utg22d: tg22d.x(),
            vtg22d: tg22d.y(),
            hass1: true,
            hass2: true,
            hasc1: true,
            hasc2: true,
            istgt: false,
        }
    }

    /// Creates a point on two curves on surfaces, without tangents.
    #[allow(clippy::too_many_arguments)]
    pub fn new_rst_rst(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc1: f64,
        pc2: f64,
    ) -> Self {
        Self {
            pt1,
            pt2,
            prm: param,
            u1,
            v1,
            u2,
            v2,
            pc1,
            pc2,
            hass1: true,
            hass2: true,
            hasc1: true,
            hasc2: true,
            istgt: true,
            ..Self::default()
        }
    }

    /// Creates a point on two curves, with tangents.
    pub fn new_cc_with_tg(
        pt1: Pnt,
        pt2: Pnt,
        param: f64,
        pc1: f64,
        pc2: f64,
        tg1: Vec3,
        tg2: Vec3,
    ) -> Self {
        Self {
            pt1,
            pt2,
            tg1,
            tg2,
            prm: param,
            pc1,
            pc2,
            hass1: false,
            hass2: false,
            hasc1: true,
            hasc2: true,
            istgt: false,
            ..Self::default()
        }
    }

    /// Creates a point on two curves, without tangents.
    pub fn new_cc(pt1: Pnt, pt2: Pnt, param: f64, pc1: f64, pc2: f64) -> Self {
        Self {
            pt1,
            pt2,
            prm: param,
            pc1,
            pc2,
            hass1: false,
            hass2: false,
            hasc1: true,
            hasc2: true,
            istgt: true,
            ..Self::default()
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_ss_with_tg(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.hasc1 = false;
        self.hasc2 = false;
        self.istgt = false;
        self.tg1 = tg1;
        self.tg2 = tg2;
        self.utg12d = tg12d.x();
        self.vtg12d = tg12d.y();
        self.utg22d = tg22d.x();
        self.vtg22d = tg22d.y();
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_ss(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.hasc1 = false;
        self.hasc2 = false;
        self.istgt = true;
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_sc_with_tg(
        &mut self,
        ps: Pnt,
        pc: Pnt,
        param: f64,
        u: f64,
        v: f64,
        w: f64,
        tgs: Vec3,
        tgc: Vec3,
        tg2d: Vec2d,
    ) {
        self.pt1 = ps;
        self.pt2 = pc;
        self.prm = param;
        self.u1 = u;
        self.v1 = v;
        self.hass1 = true;
        self.hass2 = false;
        self.hasc1 = false;
        self.pc2 = w;
        self.hasc2 = true;
        self.istgt = false;
        self.tg1 = tgs;
        self.tg2 = tgc;
        self.utg12d = tg2d.x();
        self.vtg12d = tg2d.y();
    }

    pub fn set_value_sc(&mut self, ps: Pnt, pc: Pnt, param: f64, u: f64, v: f64, w: f64) {
        self.pt1 = ps;
        self.pt2 = pc;
        self.prm = param;
        self.u1 = u;
        self.v1 = v;
        self.hass1 = true;
        self.hass2 = false;
        self.hasc1 = false;
        self.pc2 = w;
        self.hasc2 = true;
        self.istgt = true;
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_scs_with_tg(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.hasc1 = false;
        self.pc2 = pc;
        self.hasc2 = true;
        self.istgt = false;
        self.tg1 = tg1;
        self.tg2 = tg2;
        self.utg12d = tg12d.x();
        self.vtg12d = tg12d.y();
        self.utg22d = tg22d.x();
        self.vtg22d = tg22d.y();
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_scs(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc: f64,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.hasc1 = false;
        self.pc2 = pc;
        self.hasc2 = true;
        self.istgt = true;
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_rst_rst_with_tg(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc1: f64,
        pc2: f64,
        tg1: Vec3,
        tg2: Vec3,
        tg12d: Vec2d,
        tg22d: Vec2d,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.pc1 = pc1;
        self.hasc1 = true;
        self.pc2 = pc2;
        self.hasc2 = true;
        self.istgt = false;
        self.tg1 = tg1;
        self.tg2 = tg2;
        self.utg12d = tg12d.x();
        self.vtg12d = tg12d.y();
        self.utg22d = tg22d.x();
        self.vtg22d = tg22d.y();
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_value_rst_rst(
        &mut self,
        p1: Pnt,
        p2: Pnt,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        pc1: f64,
        pc2: f64,
    ) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.u1 = u1;
        self.v1 = v1;
        self.hass1 = true;
        self.u2 = u2;
        self.v2 = v2;
        self.hass2 = true;
        self.pc1 = pc1;
        self.hasc1 = true;
        self.pc2 = pc2;
        self.hasc2 = true;
        self.istgt = true;
    }

    pub fn set_value_cc(&mut self, p1: Pnt, p2: Pnt, param: f64, pc1: f64, pc2: f64) {
        self.pt1 = p1;
        self.pt2 = p2;
        self.prm = param;
        self.hass1 = false;
        self.hass2 = false;
        self.pc1 = pc1;
        self.hasc1 = true;
        self.pc2 = pc2;
        self.hasc2 = true;
        self.istgt = true;
    }

    pub fn set_parameter(&mut self, param: f64) {
        self.prm = param;
    }

    pub fn parameter(&self) -> f64 {
        self.prm
    }

    pub fn is_tangency_point(&self) -> bool {
        self.istgt
    }

    pub fn point_on_s1(&self) -> &Pnt {
        &self.pt1
    }

    pub fn point_on_s2(&self) -> &Pnt {
        &self.pt2
    }

    pub fn parameters_on_s1(&self) -> Result<(f64, f64)> {
        if !self.hass1 {
            return Err(Error::DomainError("Blend_Point::ParametersOnS1"));
        }
        Ok((self.u1, self.v1))
    }

    pub fn parameters_on_s2(&self) -> Result<(f64, f64)> {
        if !self.hass2 {
            return Err(Error::DomainError("Blend_Point::ParametersOnS2"));
        }
        Ok((self.u2, self.v2))
    }

    pub fn tangent_on_s1(&self) -> Result<&Vec3> {
        if self.istgt {
            return Err(Error::DomainError("Blend_Point::TangentOnS1"));
        }
        Ok(&self.tg1)
    }

    pub fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.istgt {
            return Err(Error::DomainError("Blend_Point::TangentOnS2"));
        }
        Ok(&self.tg2)
    }

    pub fn tangent_2d_on_s1(&self) -> Result<Vec2d> {
        if self.istgt || !self.hass1 {
            return Err(Error::DomainError("Blend_Point::Tangent2dOnS1"));
        }
        Ok(Vec2d::new(self.utg12d, self.vtg12d))
    }

    pub fn tangent_2d_on_s2(&self) -> Result<Vec2d> {
        if self.istgt || !self.hass2 {
            return Err(Error::DomainError("Blend_Point::Tangent2dOnS2"));
        }
        Ok(Vec2d::new(self.utg22d, self.vtg22d))
    }

    pub fn point_on_s(&self) -> &Pnt {
        &self.pt1
    }

    pub fn point_on_c(&self) -> &Pnt {
        &self.pt2
    }

    pub fn parameters_on_s(&self) -> Result<(f64, f64)> {
        if !self.hass1 {
            return Err(Error::DomainError("Blend_Point::ParametersOnS"));
        }
        Ok((self.u1, self.v1))
    }

    pub fn parameter_on_c(&self) -> Result<f64> {
        if !self.hasc2 {
            return Err(Error::DomainError("Blend_Point::ParameterOnC"));
        }
        Ok(self.pc2)
    }

    pub fn tangent_on_s(&self) -> Result<&Vec3> {
        if self.istgt || !self.hass1 {
            return Err(Error::DomainError("Blend_Point::TangentOnS"));
        }
        Ok(&self.tg1)
    }

    pub fn tangent_on_c(&self) -> Result<&Vec3> {
        if self.istgt {
            return Err(Error::DomainError("Blend_Point::TangentOnC"));
        }
        Ok(&self.tg2)
    }

    pub fn tangent_2d(&self) -> Result<Vec2d> {
        if self.istgt || !self.hass1 {
            return Err(Error::DomainError("Blend_Point::Tangent2d"));
        }
        Ok(Vec2d::new(self.utg12d, self.vtg12d))
    }

    pub fn point_on_c1(&self) -> &Pnt {
        &self.pt1
    }

    pub fn point_on_c2(&self) -> &Pnt {
        &self.pt2
    }

    pub fn parameter_on_c1(&self) -> Result<f64> {
        if !self.hasc1 {
            return Err(Error::DomainError("Blend_Point::ParameterOnC1"));
        }
        Ok(self.pc1)
    }

    pub fn parameter_on_c2(&self) -> Result<f64> {
        if !self.hasc2 {
            return Err(Error::DomainError("Blend_Point::ParameterOnC2"));
        }
        Ok(self.pc2)
    }

    /// Note: faithful quirk from OCCT `Blend_Point.lxx`: checks `istgt || !hass1`.
    pub fn tangent_on_c1(&self) -> Result<&Vec3> {
        if self.istgt || !self.hass1 {
            return Err(Error::DomainError("Blend_Point::TangentOnC1"));
        }
        Ok(&self.tg1)
    }

    pub fn tangent_on_c2(&self) -> Result<&Vec3> {
        if self.istgt {
            return Err(Error::DomainError("Blend_Point::TangentOnC2"));
        }
        Ok(&self.tg2)
    }
}

/// Port of `Blend_SequenceOfPoint` (`NCollection_Sequence<Blend_Point>`).
pub type BlendSequenceOfPoint = Vec<BlendPoint>;

/// Port of `Blend_AppFunction`.
pub trait BlendAppFunction: FunctionSetWithDerivatives {
    fn set_param(&mut self, param: f64);
    fn set_bounds(&mut self, first: f64, last: f64);
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64);
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector);
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool;
    fn get_minimal_distance(&self) -> Result<f64>;
    fn pnt1(&self) -> &Pnt;
    fn pnt2(&self) -> &Pnt;
    fn is_rational(&self) -> bool;
    fn get_section_size(&self) -> f64;
    fn get_minimal_weight(&self, weights: &mut [f64]);
    fn nb_intervals(&self, s: GeomAbsShape) -> i32;
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape);
    fn get_shape(&self) -> (i32, i32, i32, i32);
    fn get_tolerance_uv(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol_3d: &mut Vector);
    fn knots(&self, t_knots: &mut [f64]);
    fn mults(&self, t_mults: &mut [i32]);
    #[allow(clippy::too_many_arguments)]
    fn section(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        dp_oles: &mut [Vec3],
        d2_poles: &mut [Vec3],
        poles_2d: &mut [Pnt2d],
        dp_oles_2d: &mut [Vec2d],
        d2_poles_2d: &mut [Vec2d],
        weights: &mut [f64],
        d_weights: &mut [f64],
        d2_weights: &mut [f64],
    ) -> bool {
        let _ = (
            p,
            poles,
            dp_oles,
            d2_poles,
            poles_2d,
            dp_oles_2d,
            d2_poles_2d,
            weights,
            d_weights,
            d2_weights,
        );
        false
    }
    #[allow(clippy::too_many_arguments)]
    fn section_d1(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        dp_oles: &mut [Vec3],
        poles_2d: &mut [Pnt2d],
        dp_oles_2d: &mut [Vec2d],
        weights: &mut [f64],
        d_weights: &mut [f64],
    ) -> bool;
    fn section_d0(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        poles_2d: &mut [Pnt2d],
        weights: &mut [f64],
    );
    fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64);
    /// Port of `Blend_AppFunction::Parameter`.
    fn parameter(&self, p: &BlendPoint) -> f64 {
        p.parameter()
    }
}

/// Port of `Blend_Function`.
pub trait BlendFunction: BlendAppFunction {
    fn point_on_s1(&self) -> &Pnt;
    fn point_on_s2(&self) -> &Pnt;
    fn is_tangency_point(&self) -> bool;
    fn tangent_on_s1(&self) -> Result<&Vec3>;
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d>;
    fn tangent_on_s2(&self) -> Result<&Vec3>;
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d>;
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3);
    fn twist_on_s1(&self) -> bool {
        false
    }
    fn twist_on_s2(&self) -> bool {
        false
    }
}

/// Port of `Blend_CSFunction`.
pub trait BlendCSFunction: BlendAppFunction {
    fn point_on_s(&self) -> &Pnt;
    fn point_on_c(&self) -> &Pnt;
    fn pnt2d(&self) -> &Pnt2d;
    fn parameter_on_c(&self) -> f64;
    fn is_tangency_point(&self) -> bool;
    fn tangent_on_s(&self) -> Result<&Vec3>;
    fn tangent_2d(&self) -> Result<&Vec2d>;
    fn tangent_on_c(&self) -> Result<&Vec3>;
    fn tangent(&self, u: f64, v: f64, w: f64) -> (Vec3, Vec3, Vec3);
}

/// Port of `Blend_FuncInv`.
pub trait BlendFuncInv: FunctionSetWithDerivatives {
    fn set_curve(&mut self, on_first: bool, c_on_surf: Curve2dAdaptor);
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64);
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector);
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool;
}

/// Port of `Blend_RstRstFunction`.
pub trait BlendRstRstFunction: BlendAppFunction {
    fn point_on_rst1(&self) -> &Pnt;
    fn point_on_rst2(&self) -> &Pnt;
    fn pnt2d_on_rst1(&self) -> &Pnt2d;
    fn pnt2d_on_rst2(&self) -> &Pnt2d;
    fn parameter_on_rst1(&self) -> f64;
    fn parameter_on_rst2(&self) -> f64;
    fn is_tangency_point(&self) -> bool;
    fn tangent_on_rst1(&self) -> Result<&Vec3>;
    fn tangent_2d_on_rst1(&self) -> Result<&Vec2d>;
    fn tangent_on_rst2(&self) -> Result<&Vec3>;
    fn tangent_2d_on_rst2(&self) -> Result<&Vec2d>;
    fn decroch(&self, sol: &Vector, ns: &mut Vec3, tg_s: &mut Vec3) -> BlendDecrochStatus;
}

/// Port of `Blend_SurfRstFunction`.
pub trait BlendSurfRstFunction: BlendAppFunction {
    fn point_on_s(&self) -> &Pnt;
    fn point_on_rst(&self) -> &Pnt;
    fn pnt2d_on_s(&self) -> &Pnt2d;
    fn pnt2d_on_rst(&self) -> &Pnt2d;
    fn parameter_on_rst(&self) -> f64;
    fn is_tangency_point(&self) -> bool;
    fn tangent_on_s(&self) -> Result<&Vec3>;
    fn tangent_2d_on_s(&self) -> Result<&Vec2d>;
    fn tangent_on_rst(&self) -> Result<&Vec3>;
    fn tangent_2d_on_rst(&self) -> Result<&Vec2d>;
    fn decroch(&self, sol: &Vector, ns: &mut Vec3, tg_s: &mut Vec3) -> bool;
}

/// Port of `Blend_SurfCurvFuncInv`.
pub trait BlendSurfCurvFuncInv: FunctionSetWithDerivatives {
    fn set_curve(&mut self, rst: Curve2dAdaptor);
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64);
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector);
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool;
}

/// Port of `Blend_SurfPointFuncInv`.
pub trait BlendSurfPointFuncInv: FunctionSetWithDerivatives {
    fn set_point(&mut self, p: Pnt);
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64);
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector);
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool;
}

/// Port of `Blend_CurvPointFuncInv`.
pub trait BlendCurvPointFuncInv: FunctionSetWithDerivatives {
    fn set_point(&mut self, p: Pnt);
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64);
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector);
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool;
}
