// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ChFi3d_FilBuilder.{hxx,cxx}` and `ChFi3d_FilBuilder_{C2,C3}.cxx`.

use occt_blend::chfids::{ChFiDSStripe, ErrorStatus};
use occt_topo::{Edge, Shape};

use crate::chfi3d::builder::{ChFi3dBuilder, FilletShape};
use crate::chfi3d::solid_builder::{build_fillet, FilletEdgeSpec};
use crate::error::{Error, Result};

/// Port of `ChFi3d_FilBuilder`.
#[derive(Clone)]
pub struct ChFi3dFilBuilder {
    pub(crate) base: ChFi3dBuilder,
    pub(crate) my_f_shape: FilletShape,
    pub(crate) specs: Vec<FilletEdgeSpec>,
}

impl ChFi3dFilBuilder {
    pub fn new(shape: Shape, f_shape: FilletShape, ta: f64) -> Self {
        Self {
            base: ChFi3dBuilder::new(shape, ta),
            my_f_shape: f_shape,
            specs: Vec::new(),
        }
    }

    pub fn set_fillet_shape(&mut self, f_shape: FilletShape) {
        self.my_f_shape = f_shape;
    }

    pub fn fillet_shape(&self) -> FilletShape {
        self.my_f_shape
    }

    pub fn add_edge(&mut self, e: Edge) {
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1: 0.0,
            r2: 0.0,
            variable: false,
        });
        let st = ChFiDSStripe::new();
        self.base.my_list_stripe.push(st);
    }

    pub fn add_const(&mut self, radius: f64, e: Edge) {
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1: radius,
            r2: radius,
            variable: false,
        });
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_variable(&mut self, r1: f64, r2: f64, e: Edge) {
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1,
            r2,
            variable: (r1 - r2).abs() > 1e-12,
        });
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn set_radius(&mut self, r: f64, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius"));
        }
        self.specs[ic - 1].r1 = r;
        self.specs[ic - 1].r2 = r;
        self.specs[ic - 1].variable = false;
        Ok(())
    }

    pub fn set_radius_variable(&mut self, r1: f64, r2: f64, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius_variable"));
        }
        self.specs[ic - 1].r1 = r1;
        self.specs[ic - 1].r2 = r2;
        self.specs[ic - 1].variable = (r1 - r2).abs() > 1e-12;
        Ok(())
    }

    pub fn is_constant(&self, ic: usize) -> Result<bool> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::is_constant"));
        }
        Ok(!self.specs[ic - 1].variable)
    }

    pub fn radius(&self, ic: usize) -> Result<f64> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::radius"));
        }
        Ok(self.specs[ic - 1].r1)
    }

    pub fn compute(&mut self) -> Result<()> {
        self.base.my_done = false;
        self.base.my_r_shape = None;
        self.base.my_has_result = false;
        match build_fillet(&self.base.my_shape, &self.specs) {
            Ok((shape, hist)) => {
                self.base.my_r_shape = Some(shape);
                self.base.my_history = hist;
                self.base.my_done = true;
                self.base.my_has_result = true;
                self.base.my_last_error = Some(ErrorStatus::Ok);
                Ok(())
            }
            Err(e) => {
                self.base.my_last_error = Some(ErrorStatus::Error);
                Err(e)
            }
        }
    }

    pub fn reset(&mut self) {
        self.base.reset();
        self.specs.clear();
    }
}
