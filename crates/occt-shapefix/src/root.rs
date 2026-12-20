// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Root.{hxx,lxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Root.{hxx,lxx,cxx}`: base configuration state shared by all `ShapeFix` tools.

use occt_gp::precision;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{BasicMsgRegistrator, MsgGravity, NoopMsgRegistrator};
use occt_topo::Shape;

/// `ShapeFix_Root`: common precision, tolerance bounds, reshape context, and message registrator.
#[derive(Clone)]
pub struct ShapeFixRoot {
    context: Option<ShapeBuildReShape>,
    precision: f64,
    min_tol: f64,
    max_tol: f64,
    shape: Shape,
}

impl Default for ShapeFixRoot {
    fn default() -> Self {
        let p = precision::confusion();
        Self {
            context: None,
            precision: p,
            min_tol: p,
            max_tol: p,
            shape: Shape::default(),
        }
    }
}

impl ShapeFixRoot {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_Root::Set(Root)`.
    pub fn set(&mut self, root: &ShapeFixRoot) {
        self.context = root.context.clone();
        self.precision = root.precision;
        self.min_tol = root.min_tol;
        self.max_tol = root.max_tol;
        self.shape = root.shape.clone();
    }

    /// `ShapeFix_Root::SetContext`.
    pub fn set_context(&mut self, context: Option<ShapeBuildReShape>) {
        self.context = context;
    }

    /// `ShapeFix_Root::Context`.
    #[inline]
    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.context.as_ref()
    }

    /// Mutable access to the reshape context.
    #[inline]
    pub fn context_mut(&mut self) -> Option<&mut ShapeBuildReShape> {
        self.context.as_mut()
    }

    /// Take the reshape context out (e.g., to share across sub-tools).
    pub fn take_context(&mut self) -> Option<ShapeBuildReShape> {
        self.context.take()
    }

    /// Ensure a `ShapeBuildReShape` context exists and return a mutable reference to it.
    pub fn ensure_context(&mut self) -> &mut ShapeBuildReShape {
        self.context.get_or_insert_with(ShapeBuildReShape::new)
    }

    /// `ShapeFix_Root::SetPrecision`.
    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
        if self.max_tol < self.precision {
            self.max_tol = self.precision;
        }
        if self.min_tol > self.precision {
            self.min_tol = self.precision;
        }
    }

    /// `ShapeFix_Root::Precision`.
    #[inline]
    pub fn precision(&self) -> f64 {
        self.precision
    }

    /// `ShapeFix_Root::SetMinTolerance`.
    #[inline]
    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.min_tol = mintol;
    }

    /// `ShapeFix_Root::MinTolerance`.
    #[inline]
    pub fn min_tolerance(&self) -> f64 {
        self.min_tol
    }

    /// `ShapeFix_Root::SetMaxTolerance`.
    #[inline]
    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.max_tol = maxtol;
    }

    /// `ShapeFix_Root::MaxTolerance`.
    #[inline]
    pub fn max_tolerance(&self) -> f64 {
        self.max_tol
    }

    /// `ShapeFix_Root::LimitTolerance`.
    #[inline]
    pub fn limit_tolerance(&self, toler: f64) -> f64 {
        self.max_tol.min(toler)
    }

    /// Set the reference shape used for messages.
    pub fn set_shape(&mut self, shape: Shape) {
        self.shape = shape;
    }

    /// Get the reference shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// `ShapeFix_Root::SendMsg`.
    pub fn send_msg(
        &self,
        reg: &mut dyn BasicMsgRegistrator,
        shape: &Shape,
        message: &str,
        gravity: MsgGravity,
    ) {
        reg.send_shape(shape, message, gravity);
    }

    /// `ShapeFix_Root::SendWarning`.
    pub fn send_warning(&self, message: &str) {
        let mut reg = NoopMsgRegistrator;
        reg.send_shape(&self.shape, message, MsgGravity::Warning);
    }

    /// `ShapeFix_Root::SendFail`.
    pub fn send_fail(&self, message: &str) {
        let mut reg = NoopMsgRegistrator;
        reg.send_shape(&self.shape, message, MsgGravity::Fail);
    }

    /// `ShapeFix_Root::NeedFix`.
    #[inline]
    pub fn need_fix(flag: i32, need: bool) -> bool {
        if flag < 0 {
            need
        } else {
            flag > 0
        }
    }
}
