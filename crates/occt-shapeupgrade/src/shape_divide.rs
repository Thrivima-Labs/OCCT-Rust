//! Port of:
//! - `ShapeUpgrade_ShapeDivide.{hxx,cxx}`
//! - `ShapeUpgrade_ShapeDivideAngle.{hxx,cxx}`
//! - `ShapeUpgrade_ShapeDivideArea.{hxx,lxx,cxx}`
//! - `ShapeUpgrade_ShapeDivideClosed.{hxx,cxx}`
//! - `ShapeUpgrade_ShapeDivideClosedEdges.{hxx,cxx}`
//! - `ShapeUpgrade_ShapeDivideContinuity.{hxx,cxx}`

use occt_geom::Shape as GeomAbsShape;
use occt_gp::precision;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::{top_exp, Builder, Location, Shape, ShapeEnum};

use crate::edge_divide::EdgeDivide;
use crate::face_divide::FaceDivide;
use crate::split_curve::{SplitCurve2d, SplitCurve3d};
use crate::split_surface::SplitSurface;
use crate::wire_divide::WireDivide;

/// Port of `ShapeUpgrade_ShapeDivide`.
#[derive(Clone)]
pub struct ShapeDivide {
    pub shape: Shape,
    pub result: Shape,
    pub context: Option<ShapeBuildReShape>,
    pub split_face_tool: Option<FaceDivide>,
    pub precision: f64,
    pub min_tol: f64,
    pub max_tol: f64,
    pub segment_mode: bool,
    pub edge_mode: i32,
    pub status: i32,
}

impl Default for ShapeDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivide {
    pub fn new() -> Self {
        let p = precision::confusion();
        Self {
            shape: Shape::default(),
            result: Shape::default(),
            context: Some(ShapeBuildReShape::new()),
            split_face_tool: Some(FaceDivide::new()),
            precision: p,
            min_tol: p,
            max_tol: 1.0,
            segment_mode: true,
            edge_mode: 2,
            status: 0,
        }
    }

    pub fn from_shape(s: Shape) -> Self {
        let mut d = Self::new();
        d.init(s);
        d
    }

    pub fn init(&mut self, s: Shape) {
        self.shape = s;
    }

    pub fn set_precision(&mut self, prec: f64) {
        self.precision = prec;
    }

    pub fn set_max_tolerance(&mut self, max_tol: f64) {
        self.max_tol = max_tol;
    }

    pub fn set_min_tolerance(&mut self, min_tol: f64) {
        self.min_tol = min_tol;
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.segment_mode = segment;
    }

    pub fn set_edge_mode(&mut self, mode: i32) {
        self.edge_mode = mode;
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.context = ctx;
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.context.as_ref()
    }

    pub fn set_split_face_tool(&mut self, tool: Option<FaceDivide>) {
        self.split_face_tool = tool;
    }

    pub fn result(&self) -> &Shape {
        &self.result
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        self.status = encode_status(Status::Ok);
        if self.shape.is_null() {
            self.status |= encode_status(Status::Fail1);
            return false;
        }
        if new_context || self.context.is_none() {
            self.context = Some(ShapeBuildReShape::new());
        }

        if self.shape.shape_type() == ShapeEnum::Compound {
            let mut loc_status = self.status;
            let b = Builder;
            let comp = b.make_compound();
            let sav_shape = self.shape.clone();
            for child in crate::children(&sav_shape) {
                let loc = child.location().clone();
                let mut sub = child.clone();
                let consider_loc = self
                    .context
                    .as_ref()
                    .map(|c| c.mode_consider_location())
                    .unwrap_or(false);
                if consider_loc {
                    sub = sub.located(Location::default());
                }
                self.shape = self
                    .context
                    .as_mut()
                    .unwrap()
                    .apply(&sub, ShapeEnum::Shape);
                self.perform(false);
                let mut res = self.result.clone();
                if consider_loc {
                    res = res.located(loc);
                }
                let ori = res.orientation().compose(sav_shape.orientation());
                res = res.oriented(ori);
                let _ = b.add(&comp, &res);
                loc_status |= self.status;
            }
            self.shape = sav_shape;
            self.status = loc_status;
            if self.status(Status::Done) {
                self.result = self
                    .context
                    .as_mut()
                    .unwrap()
                    .apply(&comp.into(), ShapeEnum::Shape);
                let r = self.result.clone();
                self.context.as_mut().unwrap().replace(&self.shape, &r);
                return true;
            }
            self.result = self.shape.clone();
            return false;
        }

        if let Some(mut split_face) = self.split_face_tool.take() {
            split_face.tool.set_precision(self.precision);
            split_face.tool.set_max_tolerance(self.max_tol);
            split_face.set_surface_segment_mode(self.segment_mode);
            if let Some(ref mut wd) = split_face.wire_divide_tool {
                wd.tool.set_min_tolerance(self.min_tol);
                wd.set_edge_mode(self.edge_mode);
            }

            let mut exp = top_exp::Explorer::new(&self.shape.clone(), ShapeEnum::Face, ShapeEnum::Shape);
            while exp.more() {
                let tmp_f = exp.current().oriented(occt_topo::Orientation::Forward);
                exp.next();
                let sh = self.context.as_mut().unwrap().apply(&tmp_f, ShapeEnum::Shape);
                let mut exp2 = top_exp::Explorer::new(&sh, ShapeEnum::Face, ShapeEnum::Shape);
                while exp2.more() {
                    let Some(face) = crate::as_face(exp2.current()) else {
                        exp2.next();
                        continue;
                    };
                    exp2.next();
                    split_face.init(face.clone());
                    split_face.tool.set_context(self.context.clone());
                    split_face.perform(0.0);
                    if let Some(ctx) = split_face.tool.context() {
                        self.context = Some(ctx.clone());
                    }
                    if split_face.status(Status::Fail) {
                        self.status |= encode_status(Status::Fail2);
                    }
                    if split_face.status(Status::Done) {
                        let r = split_face.result().clone();
                        self.context.as_mut().unwrap().replace(&face.into(), &r);
                        if split_face.status(Status::Done1) {
                            self.status |= encode_status(Status::Done1);
                        }
                        if split_face.status(Status::Done2) {
                            self.status |= encode_status(Status::Done2);
                        }
                    }
                }
            }

            // Free wires & edges
            if let Some(mut split_wire) = split_face.wire_divide_tool.take() {
                split_wire.set_face(None);
                split_wire.tool.set_precision(self.precision);
                split_wire.tool.set_max_tolerance(self.max_tol);
                split_wire.tool.set_min_tolerance(self.min_tol);
                split_wire.set_edge_mode(self.edge_mode);

                let mut exp_w = top_exp::Explorer::new(&self.shape.clone(), ShapeEnum::Wire, ShapeEnum::Face);
                while exp_w.more() {
                    let tmp_w = exp_w.current().oriented(occt_topo::Orientation::Forward);
                    exp_w.next();
                    let sh = self.context.as_mut().unwrap().apply(&tmp_w, ShapeEnum::Shape);
                    let mut exp2 = top_exp::Explorer::new(&sh, ShapeEnum::Wire, ShapeEnum::Shape);
                    while exp2.more() {
                        let Some(wire) = crate::as_wire(exp2.current()) else {
                            exp2.next();
                            continue;
                        };
                        exp2.next();
                        split_wire.load_wire(wire.clone());
                        split_wire.tool.set_context(self.context.clone());
                        split_wire.perform();
                        if let Some(ctx) = split_wire.tool.context() {
                            self.context = Some(ctx.clone());
                        }
                        if split_wire.status(Status::Fail) {
                            self.status |= encode_status(Status::Fail3);
                        }
                        if split_wire.status(Status::Done) {
                            let rw: Shape = split_wire.wire().clone().into();
                            self.context.as_mut().unwrap().replace(&wire.into(), &rw);
                            self.status |= encode_status(Status::Done1);
                        }
                    }
                }

                let mut exp_e = top_exp::Explorer::new(&self.shape.clone(), ShapeEnum::Edge, ShapeEnum::Wire);
                while exp_e.more() {
                    let tmp_e = exp_e.current().oriented(occt_topo::Orientation::Forward);
                    exp_e.next();
                    let Some(e) = crate::as_edge(&tmp_e) else { continue };
                    let (v1, v2) = top_exp::vertices(&e, false);
                    if v1.is_null() && v2.is_null() {
                        continue;
                    }
                    let sh = self.context.as_mut().unwrap().apply(&e.into(), ShapeEnum::Shape);
                    let mut exp2 = top_exp::Explorer::new(&sh, ShapeEnum::Edge, ShapeEnum::Shape);
                    while exp2.more() {
                        let Some(edge) = crate::as_edge(exp2.current()) else {
                            exp2.next();
                            continue;
                        };
                        exp2.next();
                        split_wire.load_edge(&edge);
                        split_wire.tool.set_context(self.context.clone());
                        split_wire.perform();
                        if let Some(ctx) = split_wire.tool.context() {
                            self.context = Some(ctx.clone());
                        }
                        if split_wire.status(Status::Fail) {
                            self.status |= encode_status(Status::Fail3);
                        }
                        if split_wire.status(Status::Done) {
                            let rw: Shape = split_wire.wire().clone().into();
                            self.context.as_mut().unwrap().replace(&edge.into(), &rw);
                            self.status |= encode_status(Status::Done1);
                        }
                    }
                }

                split_face.wire_divide_tool = Some(split_wire);
            }

            self.split_face_tool = Some(split_face);
        }

        self.result = self
            .context
            .as_mut()
            .unwrap()
            .apply(&self.shape, ShapeEnum::Shape);
        !self.result.is_same(&self.shape)
    }
}

/// Port of `ShapeUpgrade_ShapeDivideAngle`.
#[derive(Clone)]
pub struct ShapeDivideAngle(pub ShapeDivide);

impl ShapeDivideAngle {
    pub fn new(max_angle: f64) -> Self {
        let mut s = ShapeDivide::new();
        Self::init_tool(&mut s, max_angle);
        Self(s)
    }

    pub fn from_shape(max_angle: f64, shape: Shape) -> Self {
        let mut s = ShapeDivide::from_shape(shape);
        Self::init_tool(&mut s, max_angle);
        Self(s)
    }

    fn init_tool(s: &mut ShapeDivide, max_angle: f64) {
        let mut fd = s.split_face_tool.take().unwrap_or_default();
        fd.set_split_surface_tool(Some(SplitSurface::new_angle(max_angle)));
        fd.set_wire_divide_tool(None);
        s.set_split_face_tool(Some(fd));
    }

    pub fn set_max_angle(&mut self, max_angle: f64) {
        Self::init_tool(&mut self.0, max_angle);
    }

    pub fn max_angle(&self) -> f64 {
        self.0
            .split_face_tool
            .as_ref()
            .and_then(|f| f.split_surface_tool.as_ref())
            .map(|s| match s.kind {
                crate::split_surface::SplitSurfaceKind::Angle { max_angle } => max_angle,
                _ => 0.0,
            })
            .unwrap_or(0.0)
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        self.0.perform(new_context)
    }

    pub fn result(&self) -> &Shape {
        self.0.result()
    }
}

/// Port of `ShapeUpgrade_ShapeDivideArea`.
#[derive(Clone)]
pub struct ShapeDivideArea {
    pub base: ShapeDivide,
    pub max_area: f64,
    pub nb_parts: i32,
    pub u_nb_split: i32,
    pub v_nb_split: i32,
    pub splitting_by_number: bool,
}

impl Default for ShapeDivideArea {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivideArea {
    pub fn new() -> Self {
        Self {
            base: ShapeDivide::new(),
            max_area: precision::infinite(),
            nb_parts: 0,
            u_nb_split: -1,
            v_nb_split: -1,
            splitting_by_number: false,
        }
    }

    pub fn from_shape(s: Shape) -> Self {
        let mut d = Self::new();
        d.base.init(s);
        d
    }

    pub fn set_max_area(&mut self, a: f64) {
        self.max_area = a;
    }

    pub fn set_nb_parts(&mut self, n: i32) {
        self.nb_parts = n;
    }

    pub fn set_splitting_by_number(&mut self, v: bool) {
        self.splitting_by_number = v;
    }

    pub fn set_numbers_uv_splits(&mut self, u: i32, v: i32) {
        self.u_nb_split = u;
        self.v_nb_split = v;
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        let mut fd = FaceDivide::new_area();
        if let Some(ref mut cfg) = fd.area_cfg {
            cfg.max_area = self.max_area;
            cfg.nb_parts = self.nb_parts;
            cfg.u_nb_split = self.u_nb_split;
            cfg.v_nb_split = self.v_nb_split;
            cfg.splitting_by_number = self.splitting_by_number;
        }
        self.base.set_split_face_tool(Some(fd));
        self.base.perform(new_context)
    }

    pub fn result(&self) -> &Shape {
        self.base.result()
    }
}

/// Port of `ShapeUpgrade_ShapeDivideClosed`.
#[derive(Clone)]
pub struct ShapeDivideClosed(pub ShapeDivide);

impl ShapeDivideClosed {
    pub fn from_shape(s: Shape) -> Self {
        let mut d = ShapeDivide::from_shape(s);
        let fd = FaceDivide::new_closed(1);
        d.set_split_face_tool(Some(fd));
        Self(d)
    }

    pub fn set_nb_split_points(&mut self, num: i32) {
        let fd = FaceDivide::new_closed(num);
        self.0.set_split_face_tool(Some(fd));
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        self.0.perform(new_context)
    }

    pub fn result(&self) -> &Shape {
        self.0.result()
    }
}

/// Port of `ShapeUpgrade_ShapeDivideClosedEdges`.
#[derive(Clone)]
pub struct ShapeDivideClosedEdges(pub ShapeDivide);

impl ShapeDivideClosedEdges {
    pub fn from_shape(s: Shape) -> Self {
        let mut d = Self(ShapeDivide::from_shape(s));
        d.set_nb_split_points(1);
        d
    }

    pub fn set_nb_split_points(&mut self, _num: i32) {
        let ed = EdgeDivide::new_closed();
        let mut wd = WireDivide::new();
        wd.set_edge_divide_tool(ed);
        let mut fd = FaceDivide::new();
        fd.set_wire_divide_tool(Some(wd));
        fd.set_split_surface_tool(None);
        self.0.set_split_face_tool(Some(fd));
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        self.0.perform(new_context)
    }

    pub fn result(&self) -> &Shape {
        self.0.result()
    }
}

/// Port of `ShapeUpgrade_ShapeDivideContinuity`.
#[derive(Clone)]
pub struct ShapeDivideContinuity {
    pub base: ShapeDivide,
    pub curve3d_criterion: GeomAbsShape,
    pub curve2d_criterion: GeomAbsShape,
    pub surface_criterion: GeomAbsShape,
    pub tolerance3d: f64,
    pub tolerance2d: f64,
}

impl Default for ShapeDivideContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivideContinuity {
    pub fn new() -> Self {
        Self {
            base: ShapeDivide::new(),
            curve3d_criterion: GeomAbsShape::C1,
            curve2d_criterion: GeomAbsShape::C1,
            surface_criterion: GeomAbsShape::C1,
            tolerance3d: precision::confusion(),
            tolerance2d: precision::p_confusion(),
        }
    }

    pub fn from_shape(s: Shape) -> Self {
        let mut d = Self::new();
        d.base.init(s);
        d
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance3d = tol;
    }

    pub fn set_tolerance2d(&mut self, tol: f64) {
        self.tolerance2d = tol;
    }

    pub fn set_boundary_criterion(&mut self, c: GeomAbsShape) {
        self.curve3d_criterion = c;
    }

    pub fn set_pcurve_criterion(&mut self, c: GeomAbsShape) {
        self.curve2d_criterion = c;
    }

    pub fn set_surface_criterion(&mut self, c: GeomAbsShape) {
        self.surface_criterion = c;
    }

    pub fn perform(&mut self, new_context: bool) -> bool {
        let mut sc2d = SplitCurve2d::new_continuity();
        sc2d.set_criterion(self.curve2d_criterion);
        sc2d.set_tolerance(self.tolerance2d);
        let mut sc3d = SplitCurve3d::new_continuity();
        sc3d.set_criterion(self.curve3d_criterion);
        sc3d.set_tolerance(self.tolerance3d);
        let mut ss = SplitSurface::new_continuity();
        ss.set_criterion(self.surface_criterion);
        ss.set_tolerance(self.tolerance3d);

        let mut wd = WireDivide::new();
        wd.set_split_curve2d_tool(sc2d);
        wd.set_split_curve3d_tool(sc3d);
        let mut fd = FaceDivide::new();
        fd.set_split_surface_tool(Some(ss));
        fd.set_wire_divide_tool(Some(wd));
        self.base.set_split_face_tool(Some(fd));
        self.base.perform(new_context)
    }

    pub fn result(&self) -> &Shape {
        self.base.result()
    }

    pub fn status(&self, s: Status) -> bool {
        self.base.status(s)
    }
}
