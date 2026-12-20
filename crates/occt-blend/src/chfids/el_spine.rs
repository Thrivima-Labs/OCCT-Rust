// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiDS/ChFiDS_ElSpine.{hxx,cxx}`
//! and `ChFiDS_HElSpine`.

use std::sync::Arc;

use occt_geom::{Curve, GeomAdaptorCurve, Shape as GeomAbsShape};
use occt_gp::{Ax1, Pnt, Vec3};

use crate::chfids::ChFiDSSurfData;
use crate::error::{Error, Result};

/// Port of `ChFiDS_ElSpine`.
#[derive(Clone)]
pub struct ChFiDSElSpine {
    curve: GeomAdaptorCurve,
    ptfirst: Pnt,
    ptlast: Pnt,
    tgfirst: Vec3,
    tglast: Vec3,
    vertices_with_tangents: Vec<Ax1>,
    previous: Option<Arc<ChFiDSSurfData>>,
    next: Option<Arc<ChFiDSSurfData>>,
    pfirst: f64,
    plast: f64,
    period: f64,
    periodic: bool,
    pfirstsav: f64,
    plastsav: f64,
}

/// Port of `ChFiDS_HElSpine`.
pub type ChFiDSHElSpine = Arc<ChFiDSElSpine>;

impl Default for ChFiDSElSpine {
    fn default() -> Self {
        Self {
            curve: GeomAdaptorCurve::new(&Arc::new(Curve::Line(occt_geom::Line::from_pnt_dir(
                Pnt::default(),
                occt_gp::gp::DX,
            ))))
            .unwrap(),
            ptfirst: Pnt::default(),
            ptlast: Pnt::default(),
            tgfirst: Vec3::default(),
            tglast: Vec3::default(),
            vertices_with_tangents: Vec::new(),
            previous: None,
            next: None,
            pfirst: 0.0,
            plast: 0.0,
            period: 0.0,
            periodic: false,
            pfirstsav: occt_gp::precision::infinite(),
            plastsav: occt_gp::precision::infinite(),
        }
    }
}

impl ChFiDSElSpine {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn first_parameter(&self) -> f64 {
        self.pfirst
    }

    pub fn last_parameter(&self) -> f64 {
        self.plast
    }

    pub fn set_first_parameter(&mut self, p: f64) {
        self.pfirst = p;
    }

    pub fn set_last_parameter(&mut self, p: f64) {
        self.plast = p;
    }

    pub fn get_saved_first_parameter(&self) -> f64 {
        self.pfirstsav
    }

    pub fn get_saved_last_parameter(&self) -> f64 {
        self.plastsav
    }

    pub fn save_first_parameter(&mut self) {
        self.pfirstsav = self.pfirst;
    }

    pub fn save_last_parameter(&mut self) {
        self.plastsav = self.plast;
    }

    pub fn is_periodic(&self) -> bool {
        self.periodic
    }

    pub fn set_periodic(&mut self, i: bool) {
        self.periodic = i;
        self.period = self.plast - self.pfirst;
    }

    pub fn period(&self) -> Result<f64> {
        if !self.periodic {
            return Err(Error::DomainError("ElSpine is not periodic"));
        }
        Ok(self.period)
    }

    pub fn set_origin(&mut self, o: f64) -> Result<()> {
        if !self.periodic {
            return Err(Error::DomainError("Elspine non periodique"));
        }
        if let Some(Curve::BSpline(mut bs)) = self.curve.curve().map(|c| (**c).clone()) {
            bs.set_origin_param(o, occt_gp::precision::p_confusion())?;
            self.curve = GeomAdaptorCurve::new(&Arc::new(Curve::BSpline(bs)))?;
        }
        Ok(())
    }

    pub fn set_first_point_and_tgt(&mut self, p: Pnt, t: Vec3) {
        self.ptfirst = p;
        self.tgfirst = t;
    }

    pub fn set_last_point_and_tgt(&mut self, p: Pnt, t: Vec3) {
        self.ptlast = p;
        self.tglast = t;
    }

    pub fn first_point_and_tgt(&self) -> (&Pnt, &Vec3) {
        (&self.ptfirst, &self.tgfirst)
    }

    pub fn last_point_and_tgt(&self) -> (&Pnt, &Vec3) {
        (&self.ptlast, &self.tglast)
    }

    pub fn add_vertex_with_tangent(&mut self, ax1: Ax1) {
        self.vertices_with_tangents.push(ax1);
    }

    pub fn nb_vertices(&self) -> usize {
        self.vertices_with_tangents.len()
    }

    pub fn vertex_with_tangent(&self, index: usize) -> &Ax1 {
        &self.vertices_with_tangents[index - 1]
    }

    pub fn set_curve(&mut self, c: Curve) -> Result<()> {
        self.curve = GeomAdaptorCurve::new(&Arc::new(c))?;
        Ok(())
    }

    pub fn curve(&self) -> &GeomAdaptorCurve {
        &self.curve
    }

    pub fn previous(&self) -> Option<&Arc<ChFiDSSurfData>> {
        self.previous.as_ref()
    }

    pub fn set_previous(&mut self, s: Option<Arc<ChFiDSSurfData>>) {
        self.previous = s;
    }

    pub fn next(&self) -> Option<&Arc<ChFiDSSurfData>> {
        self.next.as_ref()
    }

    pub fn set_next(&mut self, s: Option<Arc<ChFiDSSurfData>>) {
        self.next = s;
    }

    pub fn continuity(&self) -> GeomAbsShape {
        self.curve.continuity().unwrap_or(GeomAbsShape::C0)
    }

    pub fn nb_intervals(&self, s: GeomAbsShape) -> Result<i32> {
        Ok(self.curve.nb_intervals(s)?)
    }

    pub fn intervals(&self, t: &mut [f64], s: GeomAbsShape) -> Result<()> {
        let iv = self.curve.intervals(s)?;
        let n = t.len().min(iv.len());
        t[..n].copy_from_slice(&iv[..n]);
        Ok(())
    }

    pub fn resolution(&self, r3d: f64) -> f64 {
        self.curve.resolution(r3d)
    }

    pub fn value(&self, abs_c: f64) -> Result<Pnt> {
        Ok(self.curve.value(abs_c)?)
    }

    pub fn d0(&self, abs_c: f64) -> Result<Pnt> {
        Ok(self.curve.d0(abs_c)?)
    }

    pub fn d1(&self, abs_c: f64) -> Result<(Pnt, Vec3)> {
        let r = self.curve.d1(abs_c)?;
        Ok((r.p, r.d1))
    }

    pub fn d2(&self, abs_c: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = self.curve.d2(abs_c)?;
        Ok((r.p, r.d1, r.d2))
    }

    pub fn d3(&self, abs_c: f64) -> Result<(Pnt, Vec3, Vec3, Vec3)> {
        let r = self.curve.d3(abs_c)?;
        Ok((r.p, r.d1, r.d2, r.d3))
    }

    pub fn dn(&self, abs_c: f64, order: i32) -> Result<Vec3> {
        Ok(self.curve.dn(abs_c, order)?)
    }
}
