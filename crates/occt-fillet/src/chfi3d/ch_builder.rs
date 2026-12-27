// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ChFi3d_ChBuilder.{hxx,cxx}` and `ChFi3d_ChBuilder_{C2,C3}.cxx`.

use occt_blend::chfids::{ChFiDSStripe, ChamfMethod, ChamfMode, ErrorStatus};
use occt_topo::{top_exp, Edge, Face, IndexedDataMapOfShapeListOfShape, Shape, ShapeEnum};

use crate::chfi3d::builder::ChFi3dBuilder;
use crate::chfi3d::solid_builder::{build_chamfer, ChamferEdgeSpec, ChamferLaw};
use crate::error::{Error, Result};

/// Port of `ChFi3d_ChBuilder`.
#[derive(Clone)]
pub struct ChFi3dChBuilder {
    pub(crate) base: ChFi3dBuilder,
    pub(crate) mode: ChamfMode,
    pub(crate) specs: Vec<ChamferEdgeSpec>,
    pub(crate) contour_set: Vec<bool>,
    /// Mitre the corners where chamfers meet (not in OCCT): see `mitre_chamfer`.
    pub(crate) mitre: bool,
}

impl ChFi3dChBuilder {
    pub fn new(shape: Shape, ta: f64) -> Self {
        Self {
            base: ChFi3dBuilder::new(shape, ta),
            mode: ChamfMode::ClassicChamfer,
            specs: Vec::new(),
            contour_set: Vec::new(),
            mitre: false,
        }
    }

    pub fn set_mode(&mut self, mode: ChamfMode) {
        self.mode = mode;
    }

    pub fn mode(&self) -> ChamfMode {
        self.mode
    }

    pub fn set_mitre(&mut self, mitre: bool) {
        self.mitre = mitre;
    }

    pub fn mitre(&self) -> bool {
        self.mitre
    }

    pub fn add_edge(&mut self, e: Edge) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::Sym,
            d1: 0.0,
            d2: 0.0,
            angle: 0.0,
            ref_face: None,
            law: None,
        });
        self.contour_set.push(false);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_sym(&mut self, dis: f64, e: Edge) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::Sym,
            d1: dis,
            d2: dis,
            angle: 0.0,
            ref_face: None,
            law: None,
        });
        self.contour_set.push(true);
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
            law: None,
        });
        self.contour_set.push(true);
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
            law: None,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    /// A chamfer whose distances vary linearly along `e`: `on_f` on face `f` and `on_other` on the
    /// edge's other face, each from its first value at the edge's start (its natural first vertex)
    /// to its second at its end.
    pub fn add_variable(&mut self, on_f: (f64, f64), on_other: (f64, f64), e: Edge, f: Face) {
        self.specs.push(ChamferEdgeSpec {
            edge: e,
            method: ChamfMethod::TwoDist,
            d1: on_f.0,
            d2: on_other.0,
            angle: 0.0,
            ref_face: Some(f),
            law: Some(ChamferLaw::Linear {
                on_ref: on_f,
                on_other,
            }),
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn find_contour_by_edge(&self, e: &Edge) -> usize {
        for (i, sp) in self.specs.iter().enumerate() {
            if sp.edge.as_shape().is_same(e.as_shape()) {
                return i + 1;
            }
        }
        0
    }

    fn face_adjacent_to_contour(&self, ic: usize, f: &Face) -> bool {
        let mut ef = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(&self.base.my_shape, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
        let idx = ef.find_index(self.specs[ic - 1].edge.as_shape());
        if idx == 0 {
            return false;
        }
        ef.find_from_index(idx)
            .iter()
            .any(|af| af.is_same(f.as_shape()))
    }

    pub fn reset_contour(&mut self, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::reset_contour"));
        }
        self.specs[ic - 1].d1 = 0.0;
        self.specs[ic - 1].d2 = 0.0;
        self.specs[ic - 1].angle = 0.0;
        self.specs[ic - 1].ref_face = None;
        self.specs[ic - 1].law = None;
        self.contour_set[ic - 1] = false;
        self.base.my_done = false;
        self.base.my_r_shape = None;
        self.base.my_has_result = false;
        Ok(())
    }

    pub fn set_dist(&mut self, dis: f64, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::set_dist"));
        }
        if !dis.is_finite() || dis <= 0.0 {
            return Err(Error::Domain("ChFi3dChBuilder::set_dist: distance must be positive"));
        }
        self.specs[ic - 1].method = ChamfMethod::Sym;
        self.specs[ic - 1].d1 = dis;
        self.specs[ic - 1].d2 = dis;
        self.specs[ic - 1].angle = 0.0;
        self.specs[ic - 1].ref_face = None;
        self.specs[ic - 1].law = None;
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
        Ok(())
    }

    pub fn set_dists(&mut self, dis1: f64, dis2: f64, ic: usize, f: Face) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::set_dists"));
        }
        if !dis1.is_finite() || !dis2.is_finite() || dis1 <= 0.0 || dis2 <= 0.0 {
            return Err(Error::Domain("ChFi3dChBuilder::set_dists: distances must be positive"));
        }
        if !self.face_adjacent_to_contour(ic, &f) {
            return Err(Error::NoSuchObject(
                "ChFi3dChBuilder::set_dists: face does not belong to contour",
            ));
        }
        self.specs[ic - 1].method = ChamfMethod::TwoDist;
        self.specs[ic - 1].d1 = dis1;
        self.specs[ic - 1].d2 = dis2;
        self.specs[ic - 1].angle = 0.0;
        self.specs[ic - 1].ref_face = Some(f);
        self.specs[ic - 1].law = None;
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
        Ok(())
    }

    pub fn set_dist_angle(&mut self, dis: f64, angle: f64, ic: usize, f: Face) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dChBuilder::set_dist_angle"));
        }
        if !dis.is_finite() || dis <= 0.0 || !angle.is_finite() || angle <= 0.0 {
            return Err(Error::Domain(
                "ChFi3dChBuilder::set_dist_angle: distance and angle must be positive",
            ));
        }
        if !self.face_adjacent_to_contour(ic, &f) {
            return Err(Error::NoSuchObject(
                "ChFi3dChBuilder::set_dist_angle: face does not belong to contour",
            ));
        }
        self.specs[ic - 1].method = ChamfMethod::DistAngle;
        self.specs[ic - 1].d1 = dis;
        self.specs[ic - 1].d2 = 0.0;
        self.specs[ic - 1].angle = angle;
        self.specs[ic - 1].ref_face = Some(f);
        self.specs[ic - 1].law = None;
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
        Ok(())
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
        self.base.my_history = crate::chfi3d::solid_builder::FilletHistory::default();
        self.base.my_bad_shapes.clear();

        let active_specs: Vec<ChamferEdgeSpec> = self
            .specs
            .iter()
            .zip(self.contour_set.iter())
            .filter_map(|(sp, &active)| if active { Some(sp.clone()) } else { None })
            .collect();

        if active_specs.is_empty() {
            self.base.my_last_error = Some(ErrorStatus::Error);
            return Err(Error::NotDone("no active contours with distance set"));
        }

        let active_specs = crate::chfi3d::chain::without_seams(&self.base.my_shape, active_specs, |s| &s.edge);
        let expanded =
            crate::chfi3d::chain::expand_chamfer_chains(&self.base.my_shape, &active_specs);

        let mitre = self.mitre;
        let build = |shape: &Shape, specs: &[ChamferEdgeSpec]| {
            if mitre {
                return crate::chfi3d::mitre_chamfer::build_mitred_chamfer(shape, specs);
            }
            if let Some(pre) = crate::chfi3d::spline_blends::try_pre_chamfer(shape, specs) {
                return pre.or_else(|_| build_chamfer(shape, specs));
            }
            build_chamfer(shape, specs).or_else(|e| {
                crate::chfi3d::spline_blends::try_fallback_chamfer(shape, specs).map_err(|_| e)
            })
        };
        let turned = crate::chfi3d::turned_edge::chamfer_turned(&self.base.my_shape, &expanded);
        let shape = &self.base.my_shape;
        let edge = |s: &ChamferEdgeSpec| s.edge.clone();
        let built = turned
            .or_else(|_| build(shape, &expanded))
            .or_else(|e| crate::chfi3d::merged_walls::with_merged_walls(shape, &expanded, edge, &build).map_err(|_| e))
            .or_else(|e| crate::chfi3d::sphere_grid::with_turned_grids(shape, &expanded, edge, &build).map_err(|_| e));
        match built {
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
    }
}
