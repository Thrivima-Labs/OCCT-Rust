//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/BRepOffsetAPI/BRepOffsetAPI_MakePipeShell.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Original copyright:
//! Copyright (c) 1998-1999 Matra Datavision
//! Copyright (c) 1999-2014 OPEN CASCADE SAS

use occt_geomfill::law::LawFunc;
use occt_geomfill::trihedron::PipeError;
use occt_gp::{Ax2, Dir};
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{self, Shape, Vertex, Wire};

use crate::enums::{BRepPipeError, TransitionMode, TypeOfContact};
use crate::pipe_shell::PipeShell;
use crate::{Error, Result};

/// Port of OCCT 8.0.2 `BRepOffsetAPI_MakePipeShell`.
pub struct MakePipeShell {
    my_pipe: PipeShell,
    my_hole_wires: Vec<(Wire, Option<Vertex>, bool, bool)>,
    my_hole_pipes: Vec<PipeShell>,
    my_shape: Shape,
    my_done: bool,
}

impl MakePipeShell {
    pub fn new(spine: &Wire) -> Self {
        let mut s = Self {
            my_pipe: PipeShell::new(spine),
            my_hole_wires: Vec::new(),
            my_hole_pipes: Vec::new(),
            my_shape: Shape::default(),
            my_done: false,
        };
        s.set_transition_mode(TransitionMode::Modified);
        s
    }

    pub fn set_mode_frenet(&mut self, is_frenet: bool) -> Result<()> {
        self.my_pipe.set_frenet(is_frenet)
    }

    pub fn set_discrete_mode(&mut self) -> Result<()> {
        self.my_pipe.set_discrete()
    }

    pub fn set_rotation_minimizing_twist(&mut self, twist: f64) -> Result<()> {
        self.my_pipe.set_rotation_minimizing_twist(twist)
    }

    pub fn set_mode_fixed(&mut self, axe: &Ax2) -> Result<()> {
        self.my_pipe.set_fixed(axe)
    }

    pub fn set_mode_binormal(&mut self, binormal: &Dir) -> Result<()> {
        self.my_pipe.set_constant_binormal(binormal)
    }

    pub fn set_mode_support(&mut self, spine_support: &Shape) -> Result<bool> {
        self.my_pipe.set_spine_support(spine_support)
    }

    pub fn set_mode_auxiliary_spine(
        &mut self,
        auxiliary_spine: &Wire,
        curvilinear_equivalence: bool,
        keep_contact: TypeOfContact,
    ) -> Result<()> {
        self.my_pipe
            .set_auxiliary_spine(auxiliary_spine, curvilinear_equivalence, keep_contact)
    }

    pub fn add(&mut self, profile: &Shape, with_contact: bool, with_correction: bool) -> Result<()> {
        self.add_profile(profile, None, with_contact, with_correction)
    }

    pub fn add_at(
        &mut self,
        profile: &Shape,
        location: &Vertex,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.add_profile(profile, Some(location), with_contact, with_correction)
    }

    /// Adds a section, at a vertex of the spine where one is given. A face is its outer wire, swept
    /// with a pipe of its own for each hole.
    fn add_profile(
        &mut self,
        profile: &Shape,
        location: Option<&Vertex>,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        let outer;
        let profile = if profile.shape_type() == ShapeEnum::Face {
            outer = occt_brepbuilder::tools::outer_wire(&topods::face(profile)?)?;
            let mut holes = Vec::new();
            let mut wex = Explorer::find(profile, ShapeEnum::Wire);
            while wex.more() {
                let w = Wire::from_shape_unchecked(wex.current().clone());
                if !w.as_shape().is_same(outer.as_shape()) {
                    holes.push((w, location.cloned(), with_contact, with_correction));
                }
                wex.next();
            }
            self.my_hole_wires = holes;
            outer.as_shape()
        } else {
            profile
        };
        match location {
            Some(v) => self.my_pipe.add_at(profile, v, with_contact, with_correction),
            None => self.my_pipe.add(profile, with_contact, with_correction),
        }
    }

    pub fn set_law(
        &mut self,
        profile: &Shape,
        law: LawFunc,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.my_pipe
            .set_law(profile, law, with_contact, with_correction)
    }

    pub fn set_law_at(
        &mut self,
        profile: &Shape,
        law: LawFunc,
        location: &Vertex,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.my_pipe
            .set_law_at(profile, law, location, with_contact, with_correction)
    }

    pub fn delete(&mut self, profile: &Shape) {
        self.my_pipe.delete_profile(profile);
    }

    pub fn is_ready(&self) -> bool {
        self.my_pipe.is_ready()
    }

    pub fn get_status(&self) -> BRepPipeError {
        match self.my_pipe.get_status() {
            PipeError::PipeOk => BRepPipeError::PipeDone,
            PipeError::PlaneNotIntersectGuide => BRepPipeError::PlaneNotIntersectGuide,
            PipeError::ImpossibleContact => BRepPipeError::ImpossibleContact,
            _ => BRepPipeError::PipeNotDone,
        }
    }

    pub fn set_tolerance(&mut self, tol3d: f64, bound_tol: f64, tol_angular: f64) {
        self.my_pipe.set_tolerance(tol3d, bound_tol, tol_angular);
    }

    pub fn set_max_degree(&mut self, deg: i32) {
        self.my_pipe.set_max_degree(deg);
    }

    pub fn set_max_segments(&mut self, seg: i32) {
        self.my_pipe.set_max_segments(seg);
    }

    pub fn set_force_approx_c1(&mut self, force: bool) {
        self.my_pipe.set_force_approx_c1(force);
    }

    pub fn set_transition_mode(&mut self, mode: TransitionMode) {
        self.my_pipe.set_transition(mode, 1.0e-2, 6.0);
    }

    pub fn simulate(&mut self, n: i32) -> Result<Vec<Shape>> {
        self.my_pipe.simulate(n)
    }

    pub fn build(&mut self) -> Result<()> {
        let ok = self.my_pipe.build()?;
        self.my_hole_pipes.clear();
        if ok && !self.my_hole_wires.is_empty() {
            for (hw, at, wc, wcorr) in &self.my_hole_wires {
                let mut hp = self.my_pipe.clone_config()?;
                match at {
                    Some(v) => hp.add_at(hw.as_shape(), v, *wc, *wcorr)?,
                    None => hp.add(hw.as_shape(), *wc, *wcorr)?,
                }
                if !hp.build()? {
                    self.my_done = false;
                    return Ok(());
                }
                self.my_hole_pipes.push(hp);
            }
        }
        if ok {
            self.my_shape = self.my_pipe.shape().clone();
            self.my_done = true;
        } else {
            self.my_done = false;
        }
        Ok(())
    }

    pub fn make_solid(&mut self) -> Result<bool> {
        if !self.my_done {
            return Err(Error::NotDone("BRepOffsetAPI_MakePipeShell::MakeSolid"));
        }
        let ok = if self.my_hole_pipes.is_empty() {
            self.my_pipe.make_solid()?
        } else {
            self.my_pipe.make_solid_with_holes(&mut self.my_hole_pipes)?
        };
        if ok {
            self.my_shape = self.my_pipe.shape().clone();
        }
        Ok(ok)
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

    pub fn error_on_surface(&self) -> f64 {
        self.my_pipe.error_on_surface()
    }
}
