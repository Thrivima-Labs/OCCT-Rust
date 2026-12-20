// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Shape.{hxx,lxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Shape.{hxx,lxx,cxx}`: top-level recursive healing pipeline for any shape.

use std::collections::HashSet;

use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Face, Location, Shape, ShapeEnum, Shell, Solid, Wire};

use crate::edge::ShapeFixEdge;
use crate::face::ShapeFixFace;
use crate::root::ShapeFixRoot;
use crate::shapefix;
use crate::shell::ShapeFixShell;
use crate::solid::ShapeFixSolid;
use crate::wire::ShapeFixWire;

/// `ShapeFix_Shape`.
pub struct ShapeFixShape {
    pub root: ShapeFixRoot,
    result: Shape,
    fix_solid: ShapeFixSolid,
    map_fixing_shape: HashSet<usize>,
    fix_solid_mode: i32,
    fix_shell_mode: i32,
    fix_face_mode: i32,
    fix_wire_mode: i32,
    fix_same_parameter_mode: i32,
    fix_vertex_position_mode: i32,
    fix_vertex_tol_mode: i32,
    status: i32,
}

impl Default for ShapeFixShape {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            result: Shape::default(),
            fix_solid: ShapeFixSolid::new(),
            map_fixing_shape: HashSet::new(),
            fix_solid_mode: -1,
            fix_shell_mode: -1,
            fix_face_mode: -1,
            fix_wire_mode: -1,
            fix_same_parameter_mode: -1,
            fix_vertex_position_mode: 0,
            fix_vertex_tol_mode: -1,
            status: encode_status(Status::Ok),
        }
    }
}

impl ShapeFixShape {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_shape(shape: &Shape) -> Self {
        let mut s = Self::default();
        s.init(shape);
        s
    }

    pub fn init(&mut self, shape: &Shape) {
        self.root.set_shape(shape.clone());
        if self.root.context().is_none() {
            let mut ctx = ShapeBuildReShape::new();
            ctx.set_mode_consider_location(true);
            self.root.set_context(Some(ctx));
        }
        self.result = shape.clone();
        self.map_fixing_shape.clear();
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
        self.fix_solid.set_precision(preci);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.root.set_min_tolerance(mintol);
        self.fix_solid.set_min_tolerance(mintol);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.root.set_max_tolerance(maxtol);
        self.fix_solid.set_max_tolerance(maxtol);
    }

    pub fn set_fix_solid_mode(&mut self, v: i32) {
        self.fix_solid_mode = v;
    }
    pub fn set_fix_shell_mode(&mut self, v: i32) {
        self.fix_shell_mode = v;
    }
    pub fn set_fix_face_mode(&mut self, v: i32) {
        self.fix_face_mode = v;
    }
    pub fn set_fix_wire_mode(&mut self, v: i32) {
        self.fix_wire_mode = v;
    }
    pub fn set_fix_same_parameter_mode(&mut self, v: i32) {
        self.fix_same_parameter_mode = v;
    }
    pub fn set_fix_vertex_position_mode(&mut self, v: i32) {
        self.fix_vertex_position_mode = v;
    }
    pub fn set_fix_vertex_tol_mode(&mut self, v: i32) {
        self.fix_vertex_tol_mode = v;
    }

    pub fn fix_solid_tool(&self) -> &ShapeFixSolid {
        &self.fix_solid
    }
    pub fn fix_solid_tool_mut(&mut self) -> &mut ShapeFixSolid {
        &mut self.fix_solid
    }
    pub fn fix_shell_tool(&self) -> &ShapeFixShell {
        self.fix_solid.fix_shell_tool()
    }
    pub fn fix_shell_tool_mut(&mut self) -> &mut ShapeFixShell {
        self.fix_solid.fix_shell_tool_mut()
    }
    pub fn fix_face_tool(&self) -> &ShapeFixFace {
        self.fix_solid.fix_shell_tool().fix_face_tool()
    }
    pub fn fix_face_tool_mut(&mut self) -> &mut ShapeFixFace {
        self.fix_solid.fix_shell_tool_mut().fix_face_tool_mut()
    }
    pub fn fix_wire_tool(&self) -> &ShapeFixWire {
        self.fix_solid
            .fix_shell_tool()
            .fix_face_tool()
            .fix_wire_tool()
    }
    pub fn fix_wire_tool_mut(&mut self) -> &mut ShapeFixWire {
        self.fix_solid
            .fix_shell_tool_mut()
            .fix_face_tool_mut()
            .fix_wire_tool_mut()
    }
    pub fn fix_edge_tool(&self) -> &ShapeFixEdge {
        self.fix_wire_tool().fix_edge_tool()
    }

    pub fn shape(&self) -> &Shape {
        &self.result
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    /// `ShapeFix_Shape::SameParameter`.
    pub fn same_parameter(&self, sh: &Shape, enforce: bool) {
        let _ = shapefix::same_parameter(sh, enforce, 0.0);
    }

    /// `ShapeFix_Shape::Perform`.
    pub fn perform(&mut self) -> bool {
        let my_shape = self.root.shape().clone();
        if my_shape.is_null() {
            return false;
        }
        if self.root.context().is_none() {
            let mut ctx = ShapeBuildReShape::new();
            ctx.set_mode_consider_location(true);
            self.root.set_context(Some(ctx));
        }

        let sav_small_area = if my_shape.shape_type() == ShapeEnum::Face {
            self.fix_face_tool_mut().set_fix_small_area_wire_mode(1);
            true
        } else {
            false
        };
        let sav_vertex_tol_mode = self.fix_vertex_tol_mode;

        self.status = encode_status(Status::Ok);
        let mut status = false;

        let mut null_loc_shape = my_shape.clone();
        null_loc_shape.set_location(Location::default());
        let addr = null_loc_shape.tshape_addr();
        let is_recorded = self.root.context().unwrap().is_recorded(&my_shape);
        if is_recorded || self.map_fixing_shape.contains(&addr) {
            self.result = self
                .root
                .context_mut()
                .unwrap()
                .apply(&my_shape, ShapeEnum::Shape);
            return true;
        }
        self.map_fixing_shape.insert(addr);

        let mut s = self
            .root
            .context_mut()
            .unwrap()
            .apply(&my_shape, ShapeEnum::Shape);
        if ShapeFixRoot::need_fix(self.fix_vertex_position_mode, false) {
            let mut ctx = self.root.take_context().unwrap();
            let _ = shapefix::fix_vertex_position(&mut s, self.root.precision(), &mut ctx);
            self.root.set_context(Some(ctx));
        }

        match s.shape_type() {
            ShapeEnum::Compound | ShapeEnum::CompSolid => {
                let sav_sp = self.fix_same_parameter_mode;
                self.fix_same_parameter_mode = 0;
                self.fix_vertex_tol_mode = 0;
                let mut iter = TIter::new(&s, true, true);
                while iter.more() {
                    let sub = iter.value().clone();
                    self.root.set_shape(sub);
                    if self.perform() {
                        status = true;
                    }
                    iter.next();
                }
                self.fix_same_parameter_mode = sav_sp;
                self.fix_vertex_tol_mode = sav_vertex_tol_mode;
                self.root.set_shape(my_shape);
            }
            ShapeEnum::Solid => {
                if ShapeFixRoot::need_fix(self.fix_solid_mode, true) {
                    if let Ok(solid) = Solid::try_from(s.clone()) {
                        self.fix_solid.init(&solid);
                        self.fix_solid.set_context(self.root.context().cloned());
                        if self.fix_solid.perform() {
                            status = true;
                        }
                        if let Some(ctx) = self.fix_solid.context().cloned() {
                            self.root.set_context(Some(ctx));
                        }
                    }
                    self.status |= encode_status(Status::Done4);
                }
            }
            ShapeEnum::Shell => {
                if ShapeFixRoot::need_fix(self.fix_shell_mode, true) {
                    if let Ok(shell) = Shell::try_from(s.clone()) {
                        let ctx = self.root.context().cloned();
                        let sfsh = self.fix_shell_tool_mut();
                        sfsh.init(&shell);
                        sfsh.set_context(ctx);
                        if sfsh.perform() {
                            status = true;
                        }
                        let new_ctx = sfsh.context().cloned();
                        if let Some(c) = new_ctx {
                            self.root.set_context(Some(c));
                        }
                    }
                    self.status |= encode_status(Status::Done4);
                }
            }
            ShapeEnum::Face => {
                if ShapeFixRoot::need_fix(self.fix_face_mode, true) {
                    if let Ok(face) = Face::try_from(s.clone()) {
                        let ctx = self.root.context().cloned();
                        let sff = self.fix_face_tool_mut();
                        let sav_topo = sff.fix_wire_tool().modify_topology_mode();
                        sff.fix_wire_tool_mut().set_modify_topology_mode(true);
                        sff.init(&face);
                        sff.set_context(ctx);
                        if sff.perform() {
                            status = true;
                        }
                        sff.fix_wire_tool_mut().set_modify_topology_mode(sav_topo);
                        let new_ctx = sff.context().cloned();
                        if let Some(c) = new_ctx {
                            self.root.set_context(Some(c));
                        }
                    }
                    self.status |= encode_status(Status::Done3);
                }
            }
            ShapeEnum::Wire => {
                if ShapeFixRoot::need_fix(self.fix_wire_mode, true) {
                    if let Ok(wire) = Wire::try_from(s.clone()) {
                        let ctx = self.root.context().cloned();
                        let sfw = self.fix_wire_tool_mut();
                        let sav_topo = sfw.modify_topology_mode();
                        let sav_closed = sfw.closed_wire_mode();
                        sfw.set_modify_topology_mode(true);
                        if !s.closed() {
                            sfw.set_closed_wire_mode(false);
                        }
                        sfw.set_face(&Face::default());
                        sfw.load(&wire);
                        sfw.set_context(ctx);
                        let fixed = sfw.perform();
                        let nw = sfw.wire();
                        let new_ctx = sfw.context().cloned();
                        sfw.set_modify_topology_mode(sav_topo);
                        sfw.set_closed_wire_mode(sav_closed);
                        if let Some(c) = new_ctx {
                            self.root.set_context(Some(c));
                        }
                        if fixed {
                            status = true;
                            self.root
                                .context_mut()
                                .unwrap()
                                .replace(&s, nw.as_shape());
                        }
                    }
                    self.status |= encode_status(Status::Done2);
                }
            }
            ShapeEnum::Edge => {
                if let Ok(edge) = Edge::try_from(s.clone()) {
                    let mut sfe = self.fix_edge_tool().clone();
                    sfe.set_context(self.root.context().cloned());
                    if sfe.fix_vertex_tolerance(&edge) {
                        self.status |= encode_status(Status::Done1);
                    }
                    if let Some(c) = sfe.context().cloned() {
                        self.root.set_context(Some(c));
                    }
                }
            }
            _ => {}
        }

        self.result = self
            .root
            .context_mut()
            .unwrap()
            .apply(&s, ShapeEnum::Shape);

        if ShapeFixRoot::need_fix(self.fix_same_parameter_mode, true) {
            self.same_parameter(&self.result, false);
        }

        if ShapeFixRoot::need_fix(self.fix_vertex_tol_mode, true) {
            let mut nbf = 0;
            let mut exp_f = Explorer::find(&self.result, ShapeEnum::Face);
            while exp_f.more() && nbf <= 1 {
                nbf += 1;
                exp_f.next();
            }
            if nbf > 1 {
                let mut sfe = self.fix_edge_tool().clone();
                let mut exp_f2 = Explorer::find(&self.result, ShapeEnum::Face);
                while exp_f2.more() {
                    if let Ok(af) = Face::try_from(exp_f2.current().clone()) {
                        let mut exp_e = Explorer::find(af.as_shape(), ShapeEnum::Edge);
                        while exp_e.more() {
                            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                                sfe.fix_vertex_tolerance_face(&e, &af);
                            }
                            exp_e.next();
                        }
                    }
                    exp_f2.next();
                }
            }
        }

        self.result = self
            .root
            .context_mut()
            .unwrap()
            .apply(&self.result.clone(), ShapeEnum::Shape);

        if sav_small_area {
            self.fix_face_tool_mut().set_fix_small_area_wire_mode(-1);
        }

        status
    }
}
