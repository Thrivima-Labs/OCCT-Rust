// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_Fcts.{hxx,cxx}`.

use occt_extrema::proj_lib::projected_curve::ProjectedCurve;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, Line2d};
use occt_geom::{Curve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface, Surface, SurfaceType};
use occt_gp::{Pnt2d, Vec2d};

use crate::error::{Error, Result};

/// Minimal stand-in for `TopOpeBRepDS_DataStructure` (curves and surfaces only)
/// with 1-based indexing matching OCCT's `DStr.AddCurve` / `AddSurface`.
#[derive(Clone, Debug, Default)]
pub struct ChFiKPartDS {
    pub surfaces: Vec<Surface>,
    pub curves: Vec<Option<Curve>>,
}

impl ChFiKPartDS {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ChFiKPart_IndexSurfaceInDS`: returns 1-based surface index.
    pub fn add_surface(&mut self, s: Surface) -> i32 {
        self.surfaces.push(s);
        self.surfaces.len() as i32
    }

    /// `ChFiKPart_IndexCurveInDS`: returns 1-based curve index.
    pub fn add_curve(&mut self, c: Option<Curve>) -> i32 {
        self.curves.push(c);
        self.curves.len() as i32
    }

    pub fn surface(&self, index: i32) -> Option<&Surface> {
        if index <= 0 {
            return None;
        }
        self.surfaces.get((index - 1) as usize)
    }

    pub fn curve(&self, index: i32) -> Option<&Curve> {
        if index <= 0 {
            return None;
        }
        self.curves.get((index - 1) as usize).and_then(|c| c.as_ref())
    }
}

/// `ChFiKPart_InPeriod`.
pub fn in_period(u: f64, u_first: f64, u_last: f64, eps: f64) -> f64 {
    let mut u_val = u;
    let period = u_last - u_first;
    while eps < (u_first - u_val) {
        u_val += period;
    }
    while eps > (u_last - u_val) {
        u_val -= period;
    }
    if u_val < u_first {
        u_val = u_first;
    }
    u_val
}

/// `ChFiKPart_PCurve`: straight line in BSpline form to guarantee parameters.
pub fn pcurve(uv1: Pnt2d, uv2: Pnt2d, pardeb: f64, parfin: f64) -> Result<Curve2d> {
    let poles = [uv1, uv2];
    let knots = [pardeb, parfin];
    let mults = [2, 2];
    Ok(Curve2d::BSpline(BSplineCurve2d::new(
        poles.to_vec(), knots.to_vec(), mults.to_vec(), 1, false,
    )?))
}

/// `ChFiKPart_ProjPC`: project a 3D curve onto an analytic surface for spherical corners.
pub fn proj_pc(cg: &GeomAdaptorCurve, sg: &Surface) -> Result<Curve2d> {
    let s_adap = GeomAdaptorSurface::new(&std::sync::Arc::new(sg.clone()))?;
    if (s_adap.get_type() as i32) < (SurfaceType::BezierSurface as i32) {
        let proj = ProjectedCurve::with_default_tolerance(&s_adap, cg)?;
        match proj.get_type() {
            CurveType::Line => Ok(Curve2d::Line(Line2d::from_lin2d(&proj.line()?))),
            CurveType::BezierCurve => Ok((*proj.bezier()?).clone()),
            CurveType::BSplineCurve => Ok((*proj.bspline()?).clone()),
            _ => Err(Error::NotImplemented("failed approximation of the pcurve")),
        }
    } else {
        Err(Error::NotImplemented(
            "approximate pcurve on the left surface",
        ))
    }
}

/// Translate a `Curve2d` by `v` (used by `ChFiKPart_Sphere`).
pub(crate) fn translate_curve2d(c: &mut Curve2d, v: Vec2d) {
    let _ = c.translate(&v);
}
