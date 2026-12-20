// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_IncrementalMesh.{hxx,cxx},
//  BRepMesh_Context.{hxx,cxx}, IMeshTools/IMeshTools_MeshBuilder.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_Context`, `IMeshTools_MeshBuilder`, and `BRepMesh_IncrementalMesh`.

use occt_topo::topods::Shape;

use crate::data::{MeshResult, ModelData, Parameters, STATUS_NO_ERROR};
use crate::edge_discret::discretize_edges;
use crate::face_discret::discretize_faces;
use crate::model_builder::build_model;
use crate::model_healer::heal_model;
use crate::model_post_processor::post_process_model;
use crate::model_pre_processor::pre_process_model;

/// `BRepMesh_Context` / `IMeshTools_Context`.
pub struct MeshContext {
    pub shape: Shape,
    pub parameters: Parameters,
    pub model: Option<ModelData>,
}

impl MeshContext {
    pub fn new(shape: Shape, parameters: Parameters) -> Self {
        MeshContext { shape, parameters, model: None }
    }

    pub fn build_model(&mut self) -> bool {
        self.model = build_model(&self.shape, &self.parameters);
        self.model.is_some()
    }

    pub fn discretize_edges(&mut self) -> bool {
        if let Some(ref mut m) = self.model {
            discretize_edges(m, &self.parameters)
        } else {
            false
        }
    }

    pub fn heal_model(&mut self) -> bool {
        if let Some(ref mut m) = self.model {
            heal_model(m, &self.parameters)
        } else {
            false
        }
    }

    pub fn pre_process_model(&mut self) -> bool {
        if let Some(ref mut m) = self.model {
            pre_process_model(m, &self.parameters)
        } else {
            false
        }
    }

    pub fn discretize_faces(&mut self) -> bool {
        if let Some(ref mut m) = self.model {
            discretize_faces(m, &self.parameters)
        } else {
            false
        }
    }

    pub fn post_process_model(&self) -> Option<MeshResult> {
        self.model.as_ref().map(post_process_model)
    }
}

/// `BRepMesh_IncrementalMesh`.
pub struct IncrementalMesh {
    parameters: Parameters,
    result: MeshResult,
    is_done: bool,
}

impl IncrementalMesh {
    pub fn new(shape: &Shape, lin_deflection: f64, is_relative: bool, ang_deflection: f64) -> Self {
        let params = Parameters {
            deflection: lin_deflection,
            angle: ang_deflection,
            relative: is_relative,
            in_parallel: false,
            ..Parameters::default()
        };
        Self::with_parameters(shape, params)
    }

    pub fn with_parameters(shape: &Shape, mut parameters: Parameters) -> Self {
        parameters.init();
        parameters.clean_model = false;
        parameters.in_parallel = false;

        let mut ctx = MeshContext::new(shape.clone(), parameters.clone());
        let mut result = MeshResult {
            status: STATUS_NO_ERROR,
            ..MeshResult::default()
        };
        if ctx.build_model()
            && ctx.discretize_edges()
            && ctx.heal_model()
            && ctx.pre_process_model()
            && ctx.discretize_faces()
        {
            if let Some(res) = ctx.post_process_model() {
                result = res;
            }
        }

        IncrementalMesh {
            parameters,
            result,
            is_done: true,
        }
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn status_flags(&self) -> i32 {
        self.result.status
    }

    pub fn parameters(&self) -> &Parameters {
        &self.parameters
    }

    pub fn result(&self) -> &MeshResult {
        &self.result
    }

    pub fn into_result(self) -> MeshResult {
        self.result
    }
}
