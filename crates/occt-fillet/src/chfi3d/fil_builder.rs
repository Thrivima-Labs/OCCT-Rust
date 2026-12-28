// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ChFi3d_FilBuilder.{hxx,cxx}` and `ChFi3d_FilBuilder_{C2,C3}.cxx`.

use occt_blend::chfids::{ChFiDSStripe, ErrorStatus};
use occt_topo::{top_exp, Edge, Face, Shape, Vertex};

use crate::chfi3d::blend_section::{BlendSection, CornerStyle, SectionBlend, VariableSection};
use crate::chfi3d::builder::{ChFi3dBuilder, FilletShape};
use crate::chfi3d::solid_builder::{build_fillet, FilletEdgeSpec, RadiusLaw};
use crate::error::{Error, Result};

/// Port of `ChFi3d_FilBuilder`.
#[derive(Clone)]
pub struct ChFi3dFilBuilder {
    pub(crate) base: ChFi3dBuilder,
    pub(crate) my_f_shape: FilletShape,
    pub(crate) specs: Vec<FilletEdgeSpec>,
    pub(crate) contour_set: Vec<bool>,
    pub(crate) corner: CornerStyle,
}

impl ChFi3dFilBuilder {
    pub fn new(shape: Shape, f_shape: FilletShape, ta: f64) -> Self {
        Self {
            base: ChFi3dBuilder::new(shape, ta),
            my_f_shape: f_shape,
            specs: Vec::new(),
            contour_set: Vec::new(),
            corner: CornerStyle::default(),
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
            law: RadiusLaw::Constant,
            section: None,
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(false);
        let st = ChFiDSStripe::new();
        self.base.my_list_stripe.push(st);
    }

    pub fn add_const(&mut self, radius: f64, e: Edge) {
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1: radius,
            r2: radius,
            variable: false,
            law: RadiusLaw::Constant,
            section: None,
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_variable(&mut self, r1: f64, r2: f64, e: Edge) {
        let variable = (r1 - r2).abs() > 1e-12;
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1,
            r2,
            variable,
            law: if variable {
                RadiusLaw::CubicS
            } else {
                RadiusLaw::Constant
            },
            section: None,
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_variable_linear(&mut self, r1: f64, r2: f64, e: Edge) {
        let variable = (r1 - r2).abs() > 1e-12;
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1,
            r2,
            variable,
            law: if variable {
                RadiusLaw::Linear
            } else {
                RadiusLaw::Constant
            },
            section: None,
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    pub fn add_par_and_rad(&mut self, par_and_rad: &[(f64, f64)], e: Edge) {
        if par_and_rad.is_empty() {
            self.specs.push(FilletEdgeSpec {
                edge: e,
                r1: -1.0,
                r2: -1.0,
                variable: false,
                law: RadiusLaw::Constant,
                section: None,
                var_section: VariableSection::SpineNormal,
                corner: self.corner,
            });
            self.contour_set.push(true);
            self.base.my_list_stripe.push(ChFiDSStripe::new());
            return;
        }
        let mut pts = par_and_rad.to_vec();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let r1 = pts.first().unwrap().1;
        let r2 = pts.last().unwrap().1;
        let is_const = pts.iter().all(|&(_, r)| (r - r1).abs() <= 1e-12);
        let law = if is_const {
            RadiusLaw::Constant
        } else if pts.len() == 2 && pts[0].0.abs() <= 1e-9 && (pts[1].0 - 1.0).abs() <= 1e-9 {
            RadiusLaw::Linear
        } else {
            RadiusLaw::ParAndRad(pts)
        };
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1,
            r2,
            variable: !is_const,
            law,
            section: None,
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
    }

    /// Add an edge blended with a non-circular section (see [`BlendSection`]): `d1` is the setback
    /// on `ref_face` (or on the edge's first face), `d2` on the other face. Not in OCCT.
    pub fn add_section(
        &mut self,
        section: BlendSection,
        d1: f64,
        d2: f64,
        e: Edge,
        ref_face: Option<Face>,
    ) -> Result<()> {
        section.validate()?;
        if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 {
            return Err(Error::Domain("blend setbacks must be positive"));
        }
        self.specs.push(FilletEdgeSpec {
            edge: e,
            r1: d1,
            r2: d2,
            variable: false,
            law: RadiusLaw::Constant,
            section: Some(SectionBlend { section, d1, d2, ref_face }),
            var_section: VariableSection::SpineNormal,
            corner: self.corner,
        });
        self.contour_set.push(true);
        self.base.my_list_stripe.push(ChFiDSStripe::new());
        Ok(())
    }

    /// Choose the surface contour `ic`'s variable radius makes from its balls. Not in OCCT, which
    /// always makes `VariableSection::SpineNormal`.
    pub fn set_variable_section(&mut self, ic: usize, vs: VariableSection) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_variable_section"));
        }
        self.specs[ic - 1].var_section = vs;
        self.base.my_done = false;
        Ok(())
    }

    /// The corner where two rounds of one convexity meet across a sharp edge of the other.
    pub fn set_corner_style(&mut self, corner: CornerStyle) {
        for sp in &mut self.specs {
            sp.corner = corner;
        }
        self.corner = corner;
        self.base.my_done = false;
    }

    pub fn corner_style(&self) -> CornerStyle {
        self.corner
    }

    pub fn find_contour_by_edge(&self, e: &Edge) -> usize {
        for (i, sp) in self.specs.iter().enumerate() {
            if sp.edge.as_shape().is_same(e.as_shape()) {
                return i + 1;
            }
        }
        0
    }

    pub fn reset_contour(&mut self, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::reset_contour"));
        }
        self.specs[ic - 1].r1 = 0.0;
        self.specs[ic - 1].r2 = 0.0;
        self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = false;
        self.specs[ic - 1].law = RadiusLaw::Constant;
        self.contour_set[ic - 1] = false;
        self.base.my_done = false;
        self.base.my_r_shape = None;
        self.base.my_has_result = false;
        Ok(())
    }

    pub fn set_radius(&mut self, r: f64, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius"));
        }
        if !r.is_finite() || r <= 0.0 {
            return Err(Error::Domain("ChFi3dFilBuilder::set_radius: radius must be positive"));
        }
        self.specs[ic - 1].r1 = r;
        self.specs[ic - 1].r2 = r;
        self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = false;
        self.specs[ic - 1].law = RadiusLaw::Constant;
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
        Ok(())
    }

    pub fn set_radius_on_edge(&mut self, r: f64, ic: usize, e: &Edge) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius_on_edge"));
        }
        if !self.specs[ic - 1].edge.as_shape().is_same(e.as_shape()) {
            return Err(Error::NoSuchObject(
                "ChFi3dFilBuilder::set_radius_on_edge: edge does not belong to contour",
            ));
        }
        self.set_radius(r, ic)
    }

    pub fn set_radius_variable(&mut self, r1: f64, r2: f64, ic: usize) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius_variable"));
        }
        if !r1.is_finite() || !r2.is_finite() || r1 < 0.0 || r2 < 0.0 || (r1 <= 0.0 && r2 <= 0.0) {
            return Err(Error::Domain(
                "ChFi3dFilBuilder::set_radius_variable: radii must be non-negative and not both zero",
            ));
        }
        let variable = (r1 - r2).abs() > 1e-12;
        self.specs[ic - 1].r1 = r1;
        self.specs[ic - 1].r2 = r2;
        self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = variable;
        self.specs[ic - 1].law = if variable {
            RadiusLaw::CubicS
        } else {
            RadiusLaw::Constant
        };
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
        Ok(())
    }

    pub fn set_radius_variable_on_edge(
        &mut self,
        r1: f64,
        r2: f64,
        ic: usize,
        e: &Edge,
    ) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange(
                "ChFi3dFilBuilder::set_radius_variable_on_edge",
            ));
        }
        if !self.specs[ic - 1].edge.as_shape().is_same(e.as_shape()) {
            return Err(Error::NoSuchObject(
                "ChFi3dFilBuilder::set_radius_variable_on_edge: edge does not belong to contour",
            ));
        }
        self.set_radius_variable(r1, r2, ic)
    }

    pub fn set_radius_on_vertex(&mut self, r: f64, ic: usize, v: &Vertex) -> Result<()> {
        if ic == 0 || ic > self.specs.len() {
            return Err(Error::OutOfRange("ChFi3dFilBuilder::set_radius_on_vertex"));
        }
        if !r.is_finite() || r <= 0.0 {
            return Err(Error::Domain(
                "ChFi3dFilBuilder::set_radius_on_vertex: radius must be positive",
            ));
        }
        let (v1, v2) = top_exp::vertices(&self.specs[ic - 1].edge, false);
        let on_v1 = !v1.as_shape().is_null() && v1.as_shape().is_same(v.as_shape());
        let on_v2 = !v2.as_shape().is_null() && v2.as_shape().is_same(v.as_shape());
        if !on_v1 && !on_v2 {
            return Err(Error::NoSuchObject(
                "ChFi3dFilBuilder::set_radius_on_vertex: vertex does not belong to contour",
            ));
        }
        if !self.contour_set[ic - 1] || (on_v1 && on_v2) {
            self.specs[ic - 1].r1 = r;
            self.specs[ic - 1].r2 = r;
            self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = false;
        } else if on_v1 {
            self.specs[ic - 1].r1 = r;
            self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = (self.specs[ic - 1].r1 - self.specs[ic - 1].r2).abs() > 1e-12;
        } else {
            self.specs[ic - 1].r2 = r;
            self.specs[ic - 1].section = None;
        self.specs[ic - 1].variable = (self.specs[ic - 1].r1 - self.specs[ic - 1].r2).abs() > 1e-12;
        }
        self.contour_set[ic - 1] = true;
        self.base.my_done = false;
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
        self.base.my_history = crate::chfi3d::solid_builder::FilletHistory::default();
        self.base.my_bad_shapes.clear();

        let active_specs: Vec<FilletEdgeSpec> = self
            .specs
            .iter()
            .zip(self.contour_set.iter())
            .filter_map(|(sp, &active)| if active { Some(sp.clone()) } else { None })
            .collect();

        if active_specs.is_empty() {
            self.base.my_last_error = Some(ErrorStatus::Error);
            return Err(Error::NotDone("no active contours with radius set"));
        }

        let active_specs = crate::chfi3d::chain::without_seams(&self.base.my_shape, active_specs, |s| &s.edge);
        let expanded = match crate::chfi3d::chain::expand_fillet_chains(
            &self.base.my_shape,
            &active_specs,
        ) {
            Ok(v) => v,
            Err(e) => {
                self.base.my_last_error = Some(ErrorStatus::Error);
                return Err(e);
            }
        };

        let build = |shape: &Shape, specs: &[FilletEdgeSpec]| {
            let pre = crate::chfi3d::spline_blends::try_pre_fillet(shape, specs);
            pre.map_or_else(|| build_fillet(shape, specs), Ok).or_else(|e| {
                crate::chfi3d::spline_blends::try_fallback_fillet(shape, specs).map_err(|_| e)
            })
        };
        let turned = crate::chfi3d::turned_edge::fillet_turned(&self.base.my_shape, &expanded);
        let shape = &self.base.my_shape;
        let edge = |s: &FilletEdgeSpec| s.edge.clone();
        let built = turned
            .or_else(|_| build(shape, &expanded))
            .or_else(|e| crate::chfi3d::merged_walls::with_merged_walls(shape, &expanded, edge, &build).map_err(|_| e))
            .or_else(|e| crate::chfi3d::earlier_rounds::with_earlier_rounds_last(shape, &expanded, &build).map_err(|_| e))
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
