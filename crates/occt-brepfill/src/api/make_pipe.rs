//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/BRepOffsetAPI/BRepOffsetAPI_MakePipe.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Original copyright:
//! Copyright (c) 1994-1999 Matra Datavision
//! Copyright (c) 1999-2014 OPEN CASCADE SAS

use occt_geomfill::trihedron::TrihedronKind;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::{self, Shape, Wire};

use crate::pipe::Pipe;
use crate::Result;

/// Port of OCCT 8.0.2 `BRepOffsetAPI_MakePipe`.
pub struct MakePipe {
    my_pipe: Pipe,
    my_shape: Shape,
    my_done: bool,
}

impl MakePipe {
    pub fn new(spine: &Wire, profile: &Shape) -> Result<Self> {
        let pipe = Pipe::new(spine, profile)?;
        let mut mp = Self {
            my_pipe: pipe,
            my_shape: Shape::default(),
            my_done: false,
        };
        mp.build();
        Ok(mp)
    }

    pub fn with_mode(
        spine: &Wire,
        profile: &Shape,
        mode: TrihedronKind,
        force_approx_c1: bool,
    ) -> Result<Self> {
        let pipe = Pipe::with_mode(spine, profile, mode, force_approx_c1)?;
        let mut mp = Self {
            my_pipe: pipe,
            my_shape: Shape::default(),
            my_done: false,
        };
        mp.build();
        Ok(mp)
    }

    pub fn pipe(&self) -> &Pipe {
        &self.my_pipe
    }

    pub fn build(&mut self) {
        self.my_shape = self.my_pipe.shape().clone();
        let mut the_map = IndexedMapOfShape::new();
        top_exp::map_shapes_all(&self.my_shape, &mut the_map, true, true);
        self.my_done = the_map.extent() != 1;
    }

    pub fn is_done(&self) -> bool {
        self.my_done
    }

    pub fn shape(&self) -> &Shape {
        &self.my_shape
    }

    pub fn first_shape(&self) -> &Shape {
        self.my_pipe.first_shape()
    }

    pub fn last_shape(&self) -> &Shape {
        self.my_pipe.last_shape()
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.my_pipe.generated(s)
    }

    pub fn generated_pair(&self, s_spine: &Shape, s_profile: &Shape) -> Result<Shape> {
        if s_profile.shape_type() == ShapeEnum::Edge {
            let es = topods::edge(s_spine)?;
            let ep = topods::edge(s_profile)?;
            Ok(self.my_pipe.face(&es, &ep)?.into_shape())
        } else if s_profile.shape_type() == ShapeEnum::Vertex {
            let es = topods::edge(s_spine)?;
            let vp = topods::vertex(s_profile)?;
            Ok(self.my_pipe.edge(&es, &vp)?.into_shape())
        } else {
            Ok(Shape::default())
        }
    }

    pub fn error_on_surface(&self) -> f64 {
        self.my_pipe.error_on_surface()
    }
}
