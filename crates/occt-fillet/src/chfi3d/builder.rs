// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ChFi3d_FilletShape.hxx`, `ChFi3d_SearchSing.{hxx,cxx}`,
//! and base `ChFi3d_Builder.{hxx,cxx}`.

use occt_blend::chfids::{ChFiDSSpine, ChFiDSStripe, ErrorStatus};
use occt_geom::{Curve, GeomCurve, Shape as GeomAbsShape};
use occt_gp::Vec3;
use occt_math::{Function, FunctionRoots, FunctionWithDerivative};
use occt_topo::{Edge, Shape};

use crate::chfi3d::solid_builder::FilletHistory;
use crate::error::{Error, Result};

/// Port of `ChFi3d_FilletShape`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum FilletShape {
    Rational = 0,
    QuasiAngular = 1,
    Polynomial = 2,
}

/// Port of `ChFi3d_SearchSing` (finds parameters where tangents of two curves are collinear
/// or perpendicular to the spine tangent).
pub struct SearchSing<'a> {
    c1: &'a Curve,
    c2: &'a Curve,
}

impl<'a> SearchSing<'a> {
    pub fn new(c1: &'a Curve, c2: &'a Curve) -> Self {
        Self { c1, c2 }
    }
}

impl Function for SearchSing<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let Ok(c1d) = self.c1.d1(x) else {
            return false;
        };
        let Ok(c2d) = self.c2.d1(x) else {
            return false;
        };
        let v = Vec3::from_points(&c1d.p, &c2d.p);
        *f = v.dot(&c1d.d1);
        true
    }
}

impl FunctionWithDerivative for SearchSing<'_> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let Ok(c1d) = self.c1.d2(x) else {
            return false;
        };
        let Ok(c2d) = self.c2.d1(x) else {
            return false;
        };
        let v = Vec3::from_points(&c1d.p, &c2d.p);
        *d = c2d.d1.subtracted(&c1d.d1).dot(&c1d.d1) + v.dot(&c1d.d2);
        true
    }

    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        self.value(x, f) && self.derivative(x, d)
    }
}

/// Find singularity parameters between two curves on `[p_first, p_last]`.
pub fn search_sing(c1: &Curve, c2: &Curve, p_first: f64, p_last: f64, nb_samples: usize) -> Vec<f64> {
    let mut fn_sing = SearchSing::new(c1, c2);
    let n = nb_samples.max(10);
    let roots = FunctionRoots::new(&mut fn_sing, p_first, p_last, n as i32, 1e-7, 1e-9, 0.0, 0.0);
    if !roots.is_done() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let nb = roots.nb_solutions().unwrap_or(0);
    for i in 1..=nb {
        if let Ok(t) = roots.value(i) {
            out.push(t);
        }
    }
    out
}

/// Base state for `ChFi3d_Builder` (shared by `ChFi3dFilBuilder` and `ChFi3dChBuilder`).
#[derive(Clone)]
pub struct ChFi3dBuilder {
    pub(crate) my_shape: Shape,
    pub(crate) my_r_shape: Option<Shape>,
    pub(crate) my_done: bool,
    pub(crate) my_continuity: GeomAbsShape,
    pub(crate) tolesp: f64,
    pub(crate) tol3d: f64,
    pub(crate) tol2d: f64,
    pub(crate) tol_app3d: f64,
    pub(crate) fleche: f64,
    pub(crate) angular: f64,
    pub(crate) my_list_stripe: Vec<ChFiDSStripe>,
    pub(crate) my_bad_shapes: Vec<Shape>,
    pub(crate) my_has_result: bool,
    pub(crate) my_history: FilletHistory,
    pub(crate) my_last_error: Option<ErrorStatus>,
}

impl ChFi3dBuilder {
    pub fn new(shape: Shape, ta: f64) -> Self {
        Self {
            my_shape: shape,
            my_r_shape: None,
            my_done: false,
            my_continuity: GeomAbsShape::C1,
            tolesp: 1e-4,
            tol3d: 1e-4,
            tol2d: 1e-5,
            tol_app3d: 1e-4,
            fleche: 1e-2,
            angular: ta,
            my_list_stripe: Vec::new(),
            my_bad_shapes: Vec::new(),
            my_has_result: false,
            my_history: FilletHistory::default(),
            my_last_error: None,
        }
    }

    pub fn set_params(
        &mut self,
        tang: f64,
        tolesp: f64,
        tol2d: f64,
        tol_app3d: f64,
        tol_app2d: f64,
        fleche: f64,
    ) {
        self.angular = tang;
        self.tolesp = tolesp;
        self.tol3d = tol_app3d;
        self.tol2d = tol2d.max(tol_app2d);
        self.tol_app3d = tol_app3d;
        self.fleche = fleche;
    }

    pub fn set_continuity(&mut self, internal_continuity: GeomAbsShape, angular_tolerance: f64) {
        self.my_continuity = internal_continuity;
        self.angular = angular_tolerance;
    }

    pub fn is_done(&self) -> bool {
        self.my_done
    }

    pub fn shape(&self) -> Result<&Shape> {
        self.my_r_shape
            .as_ref()
            .ok_or(Error::NotDone("ChFi3dBuilder has no result shape"))
    }

    pub fn nb_elements(&self) -> usize {
        self.my_list_stripe.len()
    }

    pub fn value(&self, ic: usize) -> Result<ChFiDSSpine> {
        if ic == 0 || ic > self.my_list_stripe.len() {
            return Err(Error::OutOfRange("ChFi3dBuilder::value"));
        }
        self.my_list_stripe[ic - 1]
            .spine()
            .cloned()
            .ok_or(Error::NoSuchObject("stripe has no spine"))
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.my_history.get_generated(s)
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.my_history.get_modified(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.my_history.is_deleted(s)
    }

    pub fn has_result(&self) -> bool {
        self.my_has_result
    }

    pub fn nb_faulty_contours(&self) -> usize {
        self.my_bad_shapes.len()
    }

    pub fn last_error(&self) -> Option<ErrorStatus> {
        self.my_last_error
    }

    pub fn reset(&mut self) {
        self.my_done = false;
        self.my_r_shape = None;
        self.my_list_stripe.clear();
        self.my_bad_shapes.clear();
        self.my_has_result = false;
        self.my_history = FilletHistory::default();
        self.my_last_error = None;
    }

    pub fn find_contour_by_edge(&self, e: &Edge) -> usize {
        for (i, st) in self.my_list_stripe.iter().enumerate() {
            if let Some(sp) = st.spine() {
                for j in 1..=sp.nb_edges() {
                    if sp.edges(j).as_shape().is_same(e.as_shape()) {
                        return i + 1;
                    }
                }
            }
        }
        0
    }
}
