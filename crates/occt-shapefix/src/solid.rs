// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Solid.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Solid.{hxx,cxx}`: fix shells in a solid and orient closed shells so the
//! solid has finite volume.

use occt_classify::brep_class3d::SolidClassifier;
use occt_topo::top_abs::State;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Shape, ShapeEnum, Shell, Solid};

use crate::root::ShapeFixRoot;
use crate::shell::ShapeFixShell;

/// `ShapeFix_Solid`.
pub struct ShapeFixSolid {
    pub root: ShapeFixRoot,
    solid: Shape,
    fix_shell: ShapeFixShell,
    status: i32,
    fix_shell_mode: i32,
    fix_shell_orientation_mode: i32,
    create_open_solid_mode: bool,
}

impl Default for ShapeFixSolid {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            solid: Shape::default(),
            fix_shell: ShapeFixShell::new(),
            status: encode_status(Status::Ok),
            fix_shell_mode: -1,
            fix_shell_orientation_mode: -1,
            create_open_solid_mode: false,
        }
    }
}

impl ShapeFixSolid {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_solid(solid: &Solid) -> Self {
        let mut s = Self::default();
        s.init(solid);
        s
    }

    pub fn init(&mut self, solid: &Solid) {
        self.solid = solid.as_shape().clone();
        self.root.set_shape(solid.as_shape().clone());
        self.status = encode_status(Status::Ok);
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
        self.fix_shell.set_precision(preci);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.root.set_min_tolerance(mintol);
        self.fix_shell.set_min_tolerance(mintol);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.root.set_max_tolerance(maxtol);
        self.fix_shell.set_max_tolerance(maxtol);
    }

    pub fn set_fix_shell_mode(&mut self, v: i32) {
        self.fix_shell_mode = v;
    }

    pub fn set_fix_shell_orientation_mode(&mut self, v: i32) {
        self.fix_shell_orientation_mode = v;
    }

    pub fn set_create_open_solid_mode(&mut self, v: bool) {
        self.create_open_solid_mode = v;
    }

    pub fn create_open_solid_mode(&self) -> bool {
        self.create_open_solid_mode
    }

    pub fn fix_shell_tool(&self) -> &ShapeFixShell {
        &self.fix_shell
    }

    pub fn fix_shell_tool_mut(&mut self) -> &mut ShapeFixShell {
        &mut self.fix_shell
    }

    pub fn solid(&self) -> &Shape {
        &self.solid
    }

    pub fn shape(&self) -> Shape {
        if let Some(ctx) = self.root.context() {
            let mut c = ctx.clone();
            c.apply(&self.solid, ShapeEnum::Shape)
        } else {
            self.solid.clone()
        }
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    /// `ShapeFix_Solid::SolidFromShell`.
    pub fn solid_from_shell(&mut self, shell: &Shell) -> Solid {
        let b = Builder;
        let solid = b.make_solid();
        let _ = b.add(solid.as_shape(), shell.as_shape());
        if let Ok(mut bsc) = SolidClassifier::new(solid.as_shape()) {
            let _ = bsc.perform_infinite_point();
            if bsc.state() == State::In {
                let mut rev_shell = shell.clone();
                rev_shell.set_orientation(shell.as_shape().orientation().reverse());
                let new_solid = b.make_solid();
                let _ = b.add(new_solid.as_shape(), rev_shell.as_shape());
                return new_solid;
            }
        }
        solid
    }

    /// `ShapeFix_Solid::Perform`.
    pub fn perform(&mut self) -> bool {
        let mut status = false;
        self.status = encode_status(Status::Ok);
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        self.fix_shell.set_context(self.root.context().cloned());

        if ShapeFixRoot::need_fix(self.fix_shell_mode, true) {
            let s = self
                .root
                .context_mut()
                .unwrap()
                .apply(&self.solid.clone(), ShapeEnum::Shape);
            let mut iter = TIter::new(&s, true, true);
            while iter.more() {
                if let Ok(shell) = Shell::try_from(iter.value().clone()) {
                    self.fix_shell.init(&shell);
                    if self.fix_shell.perform() {
                        status = true;
                        self.status |= encode_status(Status::Done1);
                    }
                }
                iter.next();
            }
            if let Some(ctx) = self.fix_shell.context().cloned() {
                self.root.set_context(Some(ctx));
            }
        }

        if ShapeFixRoot::need_fix(self.fix_shell_orientation_mode, true) {
            let s = self
                .root
                .context_mut()
                .unwrap()
                .apply(&self.solid.clone(), ShapeEnum::Shape);
            let mut shells: Vec<Shell> = Vec::new();
            let mut exp_s = Explorer::find(&s, ShapeEnum::Shell);
            while exp_s.more() {
                if let Ok(sh) = Shell::try_from(exp_s.current().clone()) {
                    shells.push(sh);
                }
                exp_s.next();
            }

            let mut modified = false;
            let b = Builder;
            let new_solid = b.make_solid();
            for sh in &shells {
                if !bt::is_closed(sh.as_shape()) && !self.create_open_solid_mode {
                    let _ = b.add(new_solid.as_shape(), sh.as_shape());
                    continue;
                }
                let mut cur = sh.clone();
                if bt::is_closed(sh.as_shape()) {
                    let test_solid = b.make_solid();
                    let _ = b.add(test_solid.as_shape(), sh.as_shape());
                    if let Ok(mut bsc) = SolidClassifier::new(test_solid.as_shape()) {
                        let _ = bsc.perform_infinite_point();
                        if bsc.state() == State::In {
                            cur.set_orientation(sh.as_shape().orientation().reverse());
                            self.root
                                .context_mut()
                                .unwrap()
                                .replace(sh.as_shape(), cur.as_shape());
                            modified = true;
                        }
                    }
                }
                let _ = b.add(new_solid.as_shape(), cur.as_shape());
            }

            if modified {
                self.root
                    .context_mut()
                    .unwrap()
                    .replace(&self.solid, new_solid.as_shape());
                self.solid = new_solid.as_shape().clone();
                self.status |= encode_status(Status::Done2);
                status = true;
            }
        }

        status
    }
}
