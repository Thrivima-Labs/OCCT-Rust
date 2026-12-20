// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ChFi3d_ChBuilder.{hxx,cxx}` and `ChFi3d_ChBuilder_{C2,C3}.cxx`.

use occt_blend::chfids::{ChFiDSStripe, ChamfMethod, ChamfMode, ErrorStatus};
use occt_topo::{Edge, Face, Shape};

use crate::chfi3d::builder::ChFi3dBuilder;
use crate::chfi3d::solid_builder::{build_chamfer, ChamferEdgeSpec};
use crate::error::{Error, Result};

/// Port of `ChFi3d_ChBuilder`.
#[derive(Clone)]
pub struct ChFi3dChBuilder {
    pub(crate) base: ChFi3dBuilder,
    pub(crate) mode: ChamfMode,
    pub(crate) specs: Vec<ChamferEdgeSpec>,
}

impl ChFi3dChBuilder {
    pub fn new(shape: Shape, ta: f64) -> Self {
        Self {
            base: ChFi3dBuilder::new(shape, ta),
            mode: ChamfMode::ClassicChamfer,
            specs: Vec::new(),
        }
    }

    pub fn set_mode(&mut self, mode: ChamfMode) {
        self.mode = mode;
    }

    pub fn mode(&self) -> ChamfMode {
        self.mode
    }

    pub fn add_sym(&mut self, dis: f64, e: Edge) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::Sym,
            d1: dis,
            d2: dis,
            angle: 0.0,
            ref_face: None,
        });
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_two_dist(&mut self, dis1: f64, dis2: f64, e: Edge, f: Face) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::TwoDist,
            d1: dis1,
            d2: dis2,
            angle: 0.0,
            ref_face: Some(f),
        });
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_da(&mut self, dis: f64, angle: f64, e: Edge, f: Face) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::DistAngle,
            d1: dis,
            d2: 0.0,
            angle,
            ref_face: Some(f),
        });
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn is_symetric(&self, ic: usize) -> Result<bool> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::is_symetric"));
        }
        Ok(self.specs[ic - 1].method == ChamfMethod::Sym)
    }

    pub fn is_two_distances(&self, ic: usize) -> Result<bool> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::is_two_distances"));
        }
        Ok(self.specs[ic - 1].method == ChamfMethod::TwoDist)
    }

    pub fn is_distance_angle(&self, ic: usize) -> Result<bool> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::is_distance_angle"));
        }
        Ok(self.specs[ic - 1].method == ChamfMethod::DistAngle)
    }

    pub fn compute(&mut self) -> Result<()> {
        self.base.my_done = false;
        self.base.my_r_shape = None;
        self.base.my_has_result = false;
        match build_chamfer(&self.base.my_shape, &self.specs) {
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
