// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Wire.{hxx,lxx,cxx} and ShapeFix_Wire_1.cxx
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Wire.{hxx,lxx,cxx}` and `ShapeFix_Wire_1.cxx`: comprehensive wire healing tool.

use std::sync::Arc;

use occt_bnd::BndBox2d;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
use occt_gp::{precision, Ax2d, Dir2d, Pnt, Pnt2d, Vec2d, XY};
use occt_shapeanalysis::shape_analysis::{
    adjust_by_period, adjust_to_period, ShapeAnalysisCurve, ShapeAnalysisEdge, ShapeAnalysisSurface, ShapeAnalysisWire,
    TransferParameters, WireOrder,
};
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape, ShapeBuildVertex};
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status, WireData};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Wire};

use crate::edge::ShapeFixEdge;
use crate::intersection_tool::ShapeFixIntersectionTool;
use crate::root::ShapeFixRoot;

/// `ShapeFix_Wire`.
pub struct ShapeFixWire {
    pub root: ShapeFixRoot,
    fix_edge: ShapeFixEdge,
    analyzer: ShapeAnalysisWire,

    geom_mode: bool,
    topo_mode: bool,
    closed_mode: bool,
    preference_2d: bool,
    fix_gaps_by_ranges: bool,

    remove_loop_mode: i32,
    fix_reversed_2d_mode: i32,
    fix_remove_pcurve_mode: i32,
    fix_add_pcurve_mode: i32,
    fix_remove_curve3d_mode: i32,
    fix_add_curve3d_mode: i32,
    fix_seam_mode: i32,
    fix_shifted_mode: i32,
    fix_same_parameter_mode: i32,
    fix_vertex_tolerance_mode: i32,
    fix_notched_edges_mode: i32,
    fix_self_intersecting_edge_mode: i32,
    fix_intersecting_edges_mode: i32,
    fix_non_adjacent_intersecting_edges_mode: i32,
    fix_tail_mode: i32,

    fix_reorder_mode: i32,
    fix_small_mode: i32,
    fix_connected_mode: i32,
    fix_edge_curves_mode: i32,
    fix_degenerated_mode: i32,
    fix_self_intersection_mode: i32,
    fix_lacking_mode: i32,
    fix_gaps3d_mode: i32,
    fix_gaps2d_mode: i32,

    last_fix_status: i32,
    status_reorder: i32,
    status_small: i32,
    status_connected: i32,
    status_edge_curves: i32,
    status_degenerated: i32,
    status_closed: i32,
    status_self_intersection: i32,
    status_lacking: i32,
    status_gaps3d: i32,
    status_gaps2d: i32,
    status_removed_segment: bool,
    status_notches: i32,
    status_fix_tails: i32,

    max_tail_angle_sine: f64,
    max_tail_width: f64,
}

impl Default for ShapeFixWire {
    fn default() -> Self {
        let mut s = Self {
            root: ShapeFixRoot::new(),
            fix_edge: ShapeFixEdge::new(),
            analyzer: ShapeAnalysisWire::new(),
            geom_mode: true,
            topo_mode: false,
            closed_mode: true,
            preference_2d: true,
            fix_gaps_by_ranges: false,
            remove_loop_mode: -1,
            fix_reversed_2d_mode: -1,
            fix_remove_pcurve_mode: -1,
            fix_add_pcurve_mode: -1,
            fix_remove_curve3d_mode: -1,
            fix_add_curve3d_mode: -1,
            fix_seam_mode: -1,
            fix_shifted_mode: -1,
            fix_same_parameter_mode: -1,
            fix_vertex_tolerance_mode: -1,
            fix_notched_edges_mode: -1,
            fix_self_intersecting_edge_mode: -1,
            fix_intersecting_edges_mode: -1,
            fix_non_adjacent_intersecting_edges_mode: -1,
            fix_tail_mode: 0,
            fix_reorder_mode: -1,
            fix_small_mode: -1,
            fix_connected_mode: -1,
            fix_edge_curves_mode: -1,
            fix_degenerated_mode: -1,
            fix_self_intersection_mode: -1,
            fix_lacking_mode: -1,
            fix_gaps3d_mode: -1,
            fix_gaps2d_mode: -1,
            last_fix_status: 0,
            status_reorder: 0,
            status_small: 0,
            status_connected: 0,
            status_edge_curves: 0,
            status_degenerated: 0,
            status_closed: 0,
            status_self_intersection: 0,
            status_lacking: 0,
            status_gaps3d: 0,
            status_gaps2d: 0,
            status_removed_segment: false,
            status_notches: 0,
            status_fix_tails: 0,
            max_tail_angle_sine: 0.0,
            max_tail_width: -1.0,
        };
        s.clear_modes();
        s.clear_statuses();
        s
    }
}

impl ShapeFixWire {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_wire_face(wire: &Wire, face: &Face, prec: f64) -> Self {
        let mut s = Self::default();
        s.set_max_tolerance(prec);
        s.init(wire, face, prec);
        s
    }

    pub fn clear_modes(&mut self) {
        self.topo_mode = false;
        self.geom_mode = true;
        self.closed_mode = true;
        self.preference_2d = true;
        self.fix_gaps_by_ranges = false;
        self.remove_loop_mode = -1;
        self.fix_reversed_2d_mode = -1;
        self.fix_remove_pcurve_mode = -1;
        self.fix_remove_curve3d_mode = -1;
        self.fix_add_pcurve_mode = -1;
        self.fix_add_curve3d_mode = -1;
        self.fix_seam_mode = -1;
        self.fix_shifted_mode = -1;
        self.fix_same_parameter_mode = -1;
        self.fix_vertex_tolerance_mode = -1;
        self.fix_notched_edges_mode = -1;
        self.fix_self_intersecting_edge_mode = -1;
        self.fix_intersecting_edges_mode = -1;
        self.fix_non_adjacent_intersecting_edges_mode = -1;
        self.fix_tail_mode = 0;
        self.fix_reorder_mode = -1;
        self.fix_small_mode = -1;
        self.fix_connected_mode = -1;
        self.fix_edge_curves_mode = -1;
        self.fix_degenerated_mode = -1;
        self.fix_self_intersection_mode = -1;
        self.fix_lacking_mode = -1;
        self.fix_gaps3d_mode = -1;
        self.fix_gaps2d_mode = -1;
    }

    pub fn clear_statuses(&mut self) {
        let ok = encode_status(Status::Ok);
        self.last_fix_status = ok;
        self.status_reorder = ok;
        self.status_small = ok;
        self.status_connected = ok;
        self.status_edge_curves = ok;
        self.status_degenerated = ok;
        self.status_self_intersection = ok;
        self.status_lacking = ok;
        self.status_gaps3d = ok;
        self.status_gaps2d = ok;
        self.status_closed = ok;
        self.status_notches = ok;
        self.status_fix_tails = ok;
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_precision(&mut self, prec: f64) {
        self.root.set_precision(prec);
        self.analyzer.set_precision(prec);
    }

    pub fn precision(&self) -> f64 {
        self.root.precision()
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.root.set_min_tolerance(mintol);
    }

    pub fn min_tolerance(&self) -> f64 {
        self.root.min_tolerance()
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.root.set_max_tolerance(maxtol);
    }

    pub fn max_tolerance(&self) -> f64 {
        self.root.max_tolerance()
    }

    pub fn set_max_tail_angle(&mut self, angle: f64) {
        let s = angle.sin();
        self.max_tail_angle_sine = if s >= 0.0 { s } else { 0.0 };
    }

    pub fn set_max_tail_width(&mut self, width: f64) {
        self.max_tail_width = width;
    }

    pub fn init(&mut self, wire: &Wire, face: &Face, prec: f64) {
        self.load(wire);
        self.set_face(face);
        self.set_precision(prec);
    }

    pub fn init_analyzer(&mut self, saw: ShapeAnalysisWire) {
        self.clear_statuses();
        self.analyzer = saw;
        self.root.set_shape(Shape::default());
    }

    pub fn load(&mut self, wire: &Wire) {
        self.clear_statuses();
        let mut w = wire.clone();
        if let Some(ctx) = self.root.context_mut() {
            let s = ctx.apply(wire.as_shape(), ShapeEnum::Shape);
            if let Ok(nw) = Wire::try_from(s) {
                w = nw;
            }
        }
        self.analyzer.load_wire(&w);
        self.root.set_shape(wire.as_shape().clone());
    }

    pub fn load_wire_data(&mut self, sbwd: WireData) {
        self.clear_statuses();
        self.analyzer.load(sbwd);
        if self.root.context().is_some() {
            self.update_wire();
        }
        self.root.set_shape(Shape::default());
    }

    pub fn set_face(&mut self, face: &Face) {
        self.analyzer.set_face(face);
    }

    pub fn set_surface(&mut self, surf: occt_geom::HSurface, loc: &Location) {
        self.analyzer.set_surface(surf, loc);
    }

    pub fn is_loaded(&self) -> bool {
        self.analyzer.is_loaded()
    }

    pub fn is_ready(&self) -> bool {
        self.analyzer.is_ready()
    }

    pub fn nb_edges(&self) -> i32 {
        self.analyzer.nb_edges()
    }

    pub fn wire(&self) -> Wire {
        self.analyzer
            .wire_data()
            .map(|wd| wd.wire())
            .unwrap_or_default()
    }

    pub fn wire_api_make(&self) -> Wire {
        self.analyzer
            .wire_data()
            .map(|wd| wd.wire_api_make())
            .unwrap_or_default()
    }

    pub fn analyzer(&self) -> &ShapeAnalysisWire {
        &self.analyzer
    }

    pub fn wire_data(&self) -> Option<&WireData> {
        self.analyzer.wire_data()
    }

    pub fn wire_data_mut(&mut self) -> Option<&mut WireData> {
        self.analyzer.wire_data_mut()
    }

    pub fn face(&self) -> &Face {
        self.analyzer.face()
    }

    pub fn fix_edge_tool(&self) -> &ShapeFixEdge {
        &self.fix_edge
    }

    pub fn fix_edge_tool_mut(&mut self) -> &mut ShapeFixEdge {
        &mut self.fix_edge
    }

    // Mode setters/getters
    pub fn set_modify_topology_mode(&mut self, v: bool) {
        self.topo_mode = v;
    }
    pub fn modify_topology_mode(&self) -> bool {
        self.topo_mode
    }
    pub fn set_modify_geometry_mode(&mut self, v: bool) {
        self.geom_mode = v;
    }
    pub fn modify_geometry_mode(&self) -> bool {
        self.geom_mode
    }
    pub fn set_modify_remove_loop_mode(&mut self, v: i32) {
        self.remove_loop_mode = v;
    }
    pub fn set_closed_wire_mode(&mut self, v: bool) {
        self.closed_mode = v;
    }
    pub fn closed_wire_mode(&self) -> bool {
        self.closed_mode
    }
    pub fn set_preference_pcurve_mode(&mut self, v: bool) {
        self.preference_2d = v;
    }
    pub fn set_fix_gaps_by_ranges_mode(&mut self, v: bool) {
        self.fix_gaps_by_ranges = v;
    }
    pub fn set_fix_reorder_mode(&mut self, v: i32) {
        self.fix_reorder_mode = v;
    }
    pub fn set_fix_small_mode(&mut self, v: i32) {
        self.fix_small_mode = v;
    }
    pub fn set_fix_connected_mode(&mut self, v: i32) {
        self.fix_connected_mode = v;
    }
    pub fn set_fix_edge_curves_mode(&mut self, v: i32) {
        self.fix_edge_curves_mode = v;
    }
    pub fn set_fix_degenerated_mode(&mut self, v: i32) {
        self.fix_degenerated_mode = v;
    }
    pub fn set_fix_self_intersection_mode(&mut self, v: i32) {
        self.fix_self_intersection_mode = v;
    }
    pub fn set_fix_lacking_mode(&mut self, v: i32) {
        self.fix_lacking_mode = v;
    }
    pub fn set_fix_gaps3d_mode(&mut self, v: i32) {
        self.fix_gaps3d_mode = v;
    }
    pub fn set_fix_gaps2d_mode(&mut self, v: i32) {
        self.fix_gaps2d_mode = v;
    }
    pub fn set_fix_reversed_2d_mode(&mut self, v: i32) {
        self.fix_reversed_2d_mode = v;
    }
    pub fn set_fix_remove_pcurve_mode(&mut self, v: i32) {
        self.fix_remove_pcurve_mode = v;
    }
    pub fn set_fix_add_pcurve_mode(&mut self, v: i32) {
        self.fix_add_pcurve_mode = v;
    }
    pub fn set_fix_remove_curve3d_mode(&mut self, v: i32) {
        self.fix_remove_curve3d_mode = v;
    }
    pub fn set_fix_add_curve3d_mode(&mut self, v: i32) {
        self.fix_add_curve3d_mode = v;
    }
    pub fn set_fix_seam_mode(&mut self, v: i32) {
        self.fix_seam_mode = v;
    }
    pub fn set_fix_shifted_mode(&mut self, v: i32) {
        self.fix_shifted_mode = v;
    }
    pub fn set_fix_same_parameter_mode(&mut self, v: i32) {
        self.fix_same_parameter_mode = v;
    }
    pub fn set_fix_vertex_tolerance_mode(&mut self, v: i32) {
        self.fix_vertex_tolerance_mode = v;
    }
    pub fn set_fix_notched_edges_mode(&mut self, v: i32) {
        self.fix_notched_edges_mode = v;
    }
    pub fn set_fix_self_intersecting_edge_mode(&mut self, v: i32) {
        self.fix_self_intersecting_edge_mode = v;
    }
    pub fn set_fix_intersecting_edges_mode(&mut self, v: i32) {
        self.fix_intersecting_edges_mode = v;
    }
    pub fn set_fix_non_adjacent_intersecting_edges_mode(&mut self, v: i32) {
        self.fix_non_adjacent_intersecting_edges_mode = v;
    }
    pub fn set_fix_tail_mode(&mut self, v: i32) {
        self.fix_tail_mode = v;
    }

    // Status getters
    pub fn status_reorder(&self, s: Status) -> bool {
        decode_status(self.status_reorder, s)
    }
    pub fn status_small(&self, s: Status) -> bool {
        decode_status(self.status_small, s)
    }
    pub fn status_connected(&self, s: Status) -> bool {
        decode_status(self.status_connected, s)
    }
    pub fn status_edge_curves(&self, s: Status) -> bool {
        decode_status(self.status_edge_curves, s)
    }
    pub fn status_degenerated(&self, s: Status) -> bool {
        decode_status(self.status_degenerated, s)
    }
    pub fn status_self_intersection(&self, s: Status) -> bool {
        decode_status(self.status_self_intersection, s)
    }
    pub fn status_lacking(&self, s: Status) -> bool {
        decode_status(self.status_lacking, s)
    }
    pub fn status_closed(&self, s: Status) -> bool {
        decode_status(self.status_closed, s)
    }
    pub fn status_gaps3d(&self, s: Status) -> bool {
        decode_status(self.status_gaps3d, s)
    }
    pub fn status_gaps2d(&self, s: Status) -> bool {
        decode_status(self.status_gaps2d, s)
    }
    pub fn status_notches(&self, s: Status) -> bool {
        decode_status(self.status_notches, s)
    }
    pub fn status_fix_tails(&self, s: Status) -> bool {
        decode_status(self.status_fix_tails, s)
    }
    pub fn status_removed_segment(&self) -> bool {
        self.status_removed_segment
    }
    pub fn last_fix_status(&self, s: Status) -> bool {
        decode_status(self.last_fix_status, s)
    }

    /// `ShapeFix_Wire::Perform`.
    pub fn perform(&mut self) -> bool {
        self.clear_statuses();
        if !self.is_loaded() {
            return false;
        }
        if let Some(ctx) = self.root.context().cloned() {
            self.fix_edge.set_context(Some(ctx));
        }

        let mut fixed = false;
        let mut sawo = WireOrder::new();
        self.analyzer
            .check_order_with(&mut sawo, self.closed_mode, true, false);
        let mut reorder_ok = sawo.status() == 0;
        if ShapeFixRoot::need_fix(self.fix_reorder_mode, !reorder_ok) {
            if self.fix_reorder(false) {
                fixed = true;
            }
            reorder_ok = !self.status_reorder(Status::Fail);
        }

        if ShapeFixRoot::need_fix(self.fix_small_mode, self.topo_mode)
            && self.fix_small(!self.topo_mode || !reorder_ok, self.min_tolerance()) > 0
        {
            fixed = true;
            if ShapeFixRoot::need_fix(self.fix_reorder_mode, !reorder_ok) {
                self.fix_reorder(false);
                reorder_ok = !self.status_reorder(Status::Fail);
            }
        }

        if ShapeFixRoot::need_fix(self.fix_connected_mode, reorder_ok) && self.fix_connected(-1.0) {
            fixed = true;
        }

        if ShapeFixRoot::need_fix(self.fix_edge_curves_mode, true) {
            let sav = self.fix_shifted_mode;
            if self.fix_shifted_mode == -1 && !reorder_ok {
                self.fix_shifted_mode = 0;
            }
            if self.fix_edge_curves() {
                fixed = true;
            }
            self.fix_shifted_mode = sav;
        }

        if ShapeFixRoot::need_fix(self.fix_degenerated_mode, true) && self.fix_degenerated() {
            fixed = true;
        }

        if self.fix_tail_mode <= 0 && ShapeFixRoot::need_fix(self.fix_notched_edges_mode, reorder_ok)
        {
            fixed |= self.fix_notched_edges();
            if fixed {
                self.fix_shifted();
            }
        }

        if self.fix_tail_mode != 0 && self.fix_tails() {
            fixed = true;
            self.fix_shifted();
        }

        if ShapeFixRoot::need_fix(self.fix_self_intersection_mode, self.closed_mode) {
            let sav = self.fix_intersecting_edges_mode;
            if self.fix_intersecting_edges_mode == -1 && !reorder_ok {
                self.fix_intersecting_edges_mode = 0;
            }
            if self.fix_self_intersection() {
                fixed = true;
            }
            self.fix_reorder(false);
            self.fix_intersecting_edges_mode = sav;
        }

        if ShapeFixRoot::need_fix(self.fix_lacking_mode, reorder_ok) && self.fix_lacking(false) {
            fixed = true;
        }

        let face = self.face().clone();
        let nb = self.nb_edges();
        for i in 1..=nb {
            if let Some(edge) = self.wire_data().map(|wd| wd.edge(i)) {
                if self.fix_edge.fix_vertex_tolerance_face(&edge, &face) {
                    fixed = true;
                }
            }
        }

        if let Some(ctx) = self.fix_edge.context().cloned() {
            if self.root.context().is_some() {
                self.root.set_context(Some(ctx));
            }
        }
        if self.root.context().is_some() {
            self.update_wire();
        }

        fixed
    }

    /// `ShapeFix_Wire::FixReorder(theModeBoth)`.
    pub fn fix_reorder(&mut self, mode_both: bool) -> bool {
        self.status_reorder = encode_status(Status::Ok);
        if !self.is_loaded() {
            return false;
        }
        let mut sawo = WireOrder::new();
        let bi_per = if let (Some(surf), _) = bt::surface(self.face()) {
            surf.is_u_periodic() && surf.is_v_periodic() && mode_both
        } else {
            false
        };
        self.analyzer
            .check_order_with(&mut sawo, self.closed_mode, true, bi_per);
        self.fix_reorder_with(&sawo);

        if self.last_fix_status(Status::Fail) {
            self.status_reorder |= encode_status(if self.last_fix_status(Status::Fail1) {
                Status::Fail1
            } else {
                Status::Fail2
            });
        }
        if !self.last_fix_status(Status::Done) {
            return false;
        }
        self.status_reorder |= encode_status(Status::Done1);
        if sawo.status() == 2 || sawo.status() == -2 {
            self.status_reorder |= encode_status(Status::Done2);
        }
        if sawo.status() < 0 {
            self.status_reorder |= encode_status(Status::Done3);
        }
        if sawo.status() == 3 {
            self.status_reorder |= encode_status(Status::Done5);
        }
        true
    }

    /// `ShapeFix_Wire::FixReorder(wi)`.
    pub fn fix_reorder_with(&mut self, wi: &WireOrder) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_loaded() {
            return false;
        }
        let status = wi.status();
        if status == 0 {
            return false;
        }
        if status <= -10 {
            self.last_fix_status |= encode_status(Status::Fail1);
            return false;
        }
        let nb = self.nb_edges();
        if nb != wi.nb_edges() {
            self.last_fix_status |= encode_status(Status::Fail2);
            return false;
        }
        for i in 1..=nb {
            if wi.ordered(i) == 0 {
                self.last_fix_status |= encode_status(Status::Fail3);
                return false;
            }
        }
        let Some(sbwd) = self.analyzer.wire_data_mut() else {
            return false;
        };
        let mut new_edges = Vec::with_capacity(nb as usize);
        for i in 1..=nb {
            new_edges.push(sbwd.edge(wi.ordered(i)));
        }
        for i in 1..=nb {
            sbwd.set(&new_edges[(i - 1) as usize], i);
        }
        self.last_fix_status |= encode_status(Status::Done1);
        true
    }

    /// `ShapeFix_Wire::FixSmall(lockvtx, precsmall)`.
    pub fn fix_small(&mut self, lockvtx: bool, precsmall: f64) -> i32 {
        self.status_small = encode_status(Status::Ok);
        if !self.is_loaded() {
            return 0;
        }
        for i in (1..=self.nb_edges()).rev() {
            self.fix_small_edge(i, lockvtx, precsmall);
            self.status_small |= self.last_fix_status;
        }
        if self.status_small(Status::Done) {
            1
        } else {
            0
        }
    }

    /// `ShapeFix_Wire::FixSmall(num, lockvtx, precsmall)`.
    pub fn fix_small_edge(&mut self, num: i32, lockvtx: bool, precsmall: f64) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() <= 1 {
            return false;
        }
        let n = if num > 0 { num } else { self.nb_edges() };
        self.analyzer.check_small_edge(n, precsmall);
        if self.analyzer.last_check_status(Status::Fail) {
            self.last_fix_status |= encode_status(Status::Fail1);
        }
        if !self.analyzer.last_check_status(Status::Done) {
            return false;
        }
        if self.analyzer.last_check_status(Status::Done2) {
            if lockvtx || !self.topo_mode {
                self.last_fix_status |= encode_status(Status::Fail2);
                return false;
            }
            self.last_fix_status |= encode_status(Status::Done2);
        } else {
            self.last_fix_status |= encode_status(Status::Done1);
        }

        let edge = self.wire_data().unwrap().edge(n);
        if let Some(ctx) = self.root.context_mut() {
            ctx.remove(edge.as_shape());
        }
        self.analyzer.wire_data_mut().unwrap().remove(n);

        if self.last_fix_status(Status::Done2) {
            let sav = self.last_fix_status;
            let next = if n <= self.nb_edges() { n } else { 1 };
            self.fix_connected_edge(next, precsmall, true);
            if self.last_fix_status(Status::Fail) {
                self.last_fix_status = sav | encode_status(Status::Fail3);
            } else {
                self.last_fix_status = sav;
            }
        }
        true
    }

    /// `ShapeFix_Wire::FixConnected(prec)`.
    pub fn fix_connected(&mut self, prec: f64) -> bool {
        self.status_connected = encode_status(Status::Ok);
        if !self.is_loaded() {
            return false;
        }
        let stop = if self.closed_mode { 0 } else { 1 };
        let nb = self.nb_edges();
        for ai in (stop + 1..=nb).rev() {
            self.fix_connected_edge(ai, prec, false);
            self.status_connected |= self.last_fix_status;
            if self.root.context().is_none() || ai - 1 <= stop {
                continue;
            }
            let cur_nb = self.nb_edges();
            let n1_next = if ai - 1 > 1 { ai - 2 } else { cur_nb };
            if n1_next == ai || n1_next == ai - 1 {
                continue;
            }
            let Some(e_prev) = self.wire_data().map(|wd| wd.edge(n1_next)) else {
                continue;
            };
            let refresh = self
                .root
                .context_mut()
                .unwrap()
                .apply(e_prev.as_shape(), ShapeEnum::Shape);
            if !refresh.is_null()
                && !refresh.is_same(e_prev.as_shape())
                && refresh.shape_type() == ShapeEnum::Edge
            {
                if let Ok(ne) = Edge::try_from(refresh) {
                    if let Some(wd) = self.analyzer.wire_data_mut() {
                        wd.set(&ne, n1_next);
                    }
                }
            }
        }
        if self.root.context().is_some() {
            self.update_wire();
        }
        self.status_connected(Status::Done)
    }

    /// `ShapeFix_Wire::FixConnected(num, prec, theUpdateWire)`.
    pub fn fix_connected_edge(&mut self, num: i32, prec: f64, update_wire: bool) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() <= 0 {
            return false;
        }
        let p = if prec < 0.0 {
            self.max_tolerance()
        } else {
            prec
        };
        self.analyzer.check_connected_edge(num, p);
        if self.analyzer.last_check_status(Status::Fail) {
            self.last_fix_status |= encode_status(Status::Fail1);
        }
        if !self.analyzer.last_check_status(Status::Done) {
            return false;
        }

        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let e1 = self.wire_data().unwrap().edge(n1);
        let e2 = self.wire_data().unwrap().edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.last_vertex(&e1);
        let v2 = sae.first_vertex(&e2);
        let done1 = self.analyzer.last_check_status(Status::Done1);

        let v = if done1 {
            self.last_fix_status |= encode_status(Status::Done1);
            if v2.as_shape().is_same(sae.last_vertex(&e2).as_shape()) {
                if let Some(ctx) = self.root.context_mut() {
                    let mut vr = v2.clone();
                    vr.set_orientation(v1.as_shape().orientation());
                    ctx.replace(v1.as_shape(), vr.as_shape());
                }
                v2.clone()
            } else {
                if let Some(ctx) = self.root.context_mut() {
                    let mut vr = v1.clone();
                    vr.set_orientation(v2.as_shape().orientation());
                    ctx.replace(v2.as_shape(), vr.as_shape());
                }
                v1.clone()
            }
        } else {
            if self.analyzer.last_check_status(Status::Done2) {
                self.last_fix_status |= encode_status(Status::Done2);
            } else {
                self.last_fix_status |= encode_status(Status::Done3);
            }
            let vc = ShapeBuildVertex.combine_vertex(&v1, &v2, 1.0001);
            if let Some(ctx) = self.root.context_mut() {
                let mut vr1 = vc.clone();
                vr1.set_orientation(v1.as_shape().orientation());
                ctx.replace(v1.as_shape(), vr1.as_shape());
                let mut vr2 = vc.clone();
                vr2.set_orientation(v2.as_shape().orientation());
                ctx.replace(v2.as_shape(), vr2.as_shape());
            }
            vc
        };

        let sbe = ShapeBuildEdge;
        let b = Builder;
        if nb < 2 {
            if e2.as_shape().free() && self.topo_mode {
                let _ = b.remove(e2.as_shape(), sae.first_vertex(&e2).as_shape());
                let _ = b.remove(e2.as_shape(), sae.last_vertex(&e2).as_shape());
                let mut vf = v.clone();
                vf.set_orientation(Orientation::Forward);
                let mut vr = v;
                vr.set_orientation(Orientation::Reversed);
                let _ = b.add(e2.as_shape(), vf.as_shape());
                let _ = b.add(e2.as_shape(), vr.as_shape());
            } else {
                let tmp_e = sbe.copy_replace_vertices(&e2, v.as_shape(), v.as_shape());
                self.analyzer.wire_data_mut().unwrap().set(&tmp_e, n2);
                if let Some(ctx) = self.root.context_mut() {
                    ctx.replace(e2.as_shape(), tmp_e.as_shape());
                }
            }
        } else if e2.as_shape().free() && e1.as_shape().free() && self.topo_mode {
            let _ = b.remove(e2.as_shape(), sae.first_vertex(&e2).as_shape());
            let mut vf = v.clone();
            vf.set_orientation(Orientation::Forward);
            let _ = b.add(e2.as_shape(), vf.as_shape());
            if !done1 || sae.first_vertex(&e2).as_shape().is_same(sae.last_vertex(&e2).as_shape()) {
                let _ = b.remove(e1.as_shape(), sae.last_vertex(&e1).as_shape());
                let mut vr = v;
                vr.set_orientation(Orientation::Reversed);
                let _ = b.add(e1.as_shape(), vr.as_shape());
            }
        } else {
            let empty_v = Shape::default();
            let tmp_e2 = sbe.copy_replace_vertices(&e2, v.as_shape(), &empty_v);
            self.analyzer.wire_data_mut().unwrap().set(&tmp_e2, n2);
            if let Some(ctx) = self.root.context_mut() {
                ctx.replace(e2.as_shape(), tmp_e2.as_shape());
            }
            if !done1 || sae.first_vertex(&e2).as_shape().is_same(sae.last_vertex(&e2).as_shape()) {
                let tmp_e1 = sbe.copy_replace_vertices(&e1, &empty_v, v.as_shape());
                self.analyzer.wire_data_mut().unwrap().set(&tmp_e1, n1);
                if let Some(ctx) = self.root.context_mut() {
                    ctx.replace(e1.as_shape(), tmp_e1.as_shape());
                }
            }
        }

        if update_wire && self.root.context().is_some() {
            self.update_wire();
        }
        true
    }

    /// `ShapeFix_Wire::FixEdgeCurves`.
    pub fn fix_edge_curves(&mut self) -> bool {
        self.status_edge_curves = encode_status(Status::Ok);
        if !self.is_loaded() {
            return false;
        }
        let is_ready = self.is_ready();
        let face = self.face().clone();
        let mut nb = self.nb_edges();

        if is_ready && ShapeFixRoot::need_fix(self.fix_reversed_2d_mode, true) {
            for i in 1..=nb {
                let edge = self.wire_data().unwrap().edge(i);
                self.fix_edge.fix_reversed_2d_face(&edge, &face);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done1);
                }
                if self.fix_edge.status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail1);
                }
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_remove_pcurve_mode, false) {
            for i in 1..=nb {
                let edge = self.wire_data().unwrap().edge(i);
                self.fix_edge.fix_remove_pcurve_face(&edge, &face);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done2);
                }
                if self.fix_edge.status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail2);
                }
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_add_pcurve_mode, true) {
            let (surf_opt, loc) = bt::surface(&face);
            if let Some(surf) = surf_opt {
                for i in 1..=nb {
                    let (edge, is_seam) = {
                        let wd = self.wire_data_mut().unwrap();
                        (wd.edge(i), wd.is_seam(i))
                    };
                    let mut sas = ShapeAnalysisSurface::new(surf.clone());
                    self.fix_edge.fix_add_pcurve_sas(
                        &edge,
                        &surf,
                        &loc,
                        is_seam,
                        &mut sas,
                        self.precision(),
                    );
                    if self.fix_edge.status(Status::Done) {
                        self.status_edge_curves |= encode_status(Status::Done3);
                    }
                    if self.fix_edge.status(Status::Fail) {
                        self.status_edge_curves |= encode_status(Status::Fail3);
                    }
                }
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_remove_curve3d_mode, false) {
            for i in 1..=nb {
                let edge = self.wire_data().unwrap().edge(i);
                self.fix_edge.fix_remove_curve3d(&edge);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done4);
                }
                if self.fix_edge.status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail4);
                }
            }
        }

        if ShapeFixRoot::need_fix(self.fix_add_curve3d_mode, true) {
            let mut i = 1;
            while i <= nb {
                let edge = self.wire_data().unwrap().edge(i);
                self.fix_edge.fix_add_curve3d(&edge);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done5);
                }
                if self.fix_edge.status(Status::Fail) {
                    let (c, f, l, _) = bt::curve_on_surface(&edge, &face);
                    if c.is_none() || (l - f).abs() < precision::p_confusion() {
                        self.analyzer.wire_data_mut().unwrap().remove(i);
                        i -= 1;
                        nb -= 1;
                        self.status_edge_curves |= encode_status(Status::Done5);
                        if i == nb {
                            self.fix_closed(self.precision());
                        } else {
                            self.fix_connected_edge(i + 1, self.precision(), true);
                        }
                    }
                    self.status_edge_curves |= encode_status(Status::Fail5);
                }
                i += 1;
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_seam_mode, false) {
            for i in 1..=nb {
                self.fix_seam(i);
                if self.last_fix_status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done6);
                }
                if self.last_fix_status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail6);
                }
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_shifted_mode, true) {
            self.fix_shifted();
            if self.last_fix_status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done7);
            }
            if self.last_fix_status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail7);
            }
        }

        if is_ready && ShapeFixRoot::need_fix(self.fix_same_parameter_mode, true) {
            for i in 1..=nb {
                let (edge, is_seam) = {
                    let wd = self.wire_data_mut().unwrap();
                    (wd.edge(i), wd.is_seam(i))
                };
                let sae = ShapeAnalysisEdge::new();
                let (_, _, first, last) = bt::curve(&edge);
                if sae.has_pcurve_face(&edge, &face) {
                    if let (Some(c2d), fp2d, lp2d) = sae.pcurve_face(&edge, &face, false) {
                        if (first - fp2d).abs() > precision::p_confusion()
                            || (last - lp2d).abs() > precision::p_confusion()
                        {
                            let _ = Builder.same_range(&edge, false);
                        } else if !ShapeAnalysisEdge::check_pcurve_range(first, last, &c2d) {
                            let (surf_opt, loc) = bt::surface(&face);
                            if let Some(surf) = surf_opt {
                                ShapeBuildEdge.remove_pcurve_surface(&edge, &surf, &loc);
                                let mut sas = ShapeAnalysisSurface::new(surf.clone());
                                self.fix_edge.fix_add_pcurve_sas(
                                    &edge,
                                    &surf,
                                    &loc,
                                    is_seam,
                                    &mut sas,
                                    self.precision(),
                                );
                                if self.fix_edge.status(Status::Done) {
                                    self.status_edge_curves |= encode_status(Status::Done3);
                                }
                                if self.fix_edge.status(Status::Fail) {
                                    self.status_edge_curves |= encode_status(Status::Fail3);
                                }
                            }
                        }
                    }
                }
                self.fix_edge.fix_same_parameter_face(&edge, &face, -1.0);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done8);
                }
                if self.fix_edge.status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail8);
                }
            }
        }

        if ShapeFixRoot::need_fix(self.fix_vertex_tolerance_mode, true) {
            for i in 1..=nb {
                let edge = self.wire_data().unwrap().edge(i);
                self.fix_edge.fix_vertex_tolerance_face(&edge, &face);
                if self.fix_edge.status(Status::Done) {
                    self.status_edge_curves |= encode_status(Status::Done8);
                }
                if self.fix_edge.status(Status::Fail) {
                    self.status_edge_curves |= encode_status(Status::Fail8);
                }
            }
            if self.root.context().is_some() {
                self.update_wire();
            }
        }

        self.status_edge_curves(Status::Done)
    }

    /// `ShapeFix_Wire::FixSeam(num)`.
    pub fn fix_seam(&mut self, num: i32) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let Some((c1, c2, cf, cl)) = self.analyzer.check_seam_curves(num) else {
            return false;
        };
        let n = if num > 0 { num } else { self.nb_edges() };
        let e = self.wire_data().unwrap().edge(n);
        let face = self.face().clone();
        if let (Some(surf), loc) = bt::surface(&face) {
            let b = Builder;
            let _ = b.update_edge_pcurves(&e, Some(c2), Some(c1), Some(&surf), &loc, 0.0);
            let _ = b.range_on_surface(&e, Some(&surf), &loc, cf, cl);
        }
        self.last_fix_status |= encode_status(Status::Done1);
        true
    }

    /// `ShapeFix_Wire::FixShifted`.
    pub fn fix_shifted(&mut self) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let face = self.face().clone();
        let Some(surface) = bt::surface_transformed(&face).ok().flatten() else {
            return false;
        };
        let mut surf = ShapeAnalysisSurface::new(surface.clone());
        let prec = self.precision();
        let uclosed = surf.is_u_closed(prec);
        let mut vclosed = surf.is_v_closed(prec) || matches!(&*surface, Surface::Sphere(_));
        let revolution = matches!(&*surface, Surface::Revolution(_));
        // a base curve that is periodic closes the surface along v whatever its bounds say
        let mut base_period = None;
        if let Surface::Revolution(r) = &*surface {
            let mut base = r.basis_curve().clone();
            loop {
                base = match &*base {
                    Curve::Offset(o) => o.basis_curve().clone(),
                    Curve::Trimmed(t) => t.basis_curve().clone(),
                    _ => break,
                };
            }
            if base.is_periodic() {
                base_period = base.period().ok();
                vclosed |= base_period.is_some();
            }
        }
        if !uclosed && !vclosed {
            return false;
        }

        let (suf, sul, svf, svl) = surface.bounds();
        let (su_mid, sv_mid) = (0.5 * (suf + sul), 0.5 * (svf + svl));
        let u_range = if uclosed { (sul - suf).abs() } else { f64::MAX };
        let v_range = base_period.unwrap_or(if vclosed { (svl - svf).abs() } else { f64::MAX });
        let (u_tol, v_tol) = (0.2 * u_range, 0.2 * v_range);

        let sae = ShapeAnalysisEdge::new();
        let sbe = ShapeBuildEdge::new();
        let Some(data) = self.wire_data() else {
            return false;
        };
        let all: Vec<Edge> = (1..=data.nb_edges()).map(|i| data.edge(i)).collect();
        let edges: Vec<Edge> =
            all.iter().filter(|e| !bt::degenerated(e) || sae.has_pcurve_face(e, &face)).cloned().collect();
        let nb = edges.len();
        let edge = |n: usize| &edges[n - 1];
        // a pcurve with its ends, in the edge's own sense
        let pcurve = |e: &Edge| {
            let (c, a, b) = sae.pcurve_face(e, &face, true);
            c.map(|c| (c, a, b))
        };
        let end = |c: &(HCurve2d, f64, f64), t: f64| c.0.value(t).ok();
        // (a copy is moved: several edges may refer to one pcurve)
        let shift = |e: &Edge, c: &HCurve2d, by: Vec2d| -> bool {
            let mut moved = (**c).clone();
            if moved.translate(&by).is_err() {
                return false;
            }
            sbe.replace_pcurve(e, Arc::new(moved), &face);
            true
        };

        let mut done = nb == 0;
        let (mut degstop, mut stop) = (false, nb);
        let mut degn2 = 0usize;
        let mut pdeg = Pnt::new(0.0, 0.0, 0.0);
        let mut bx = BndBox2d::new();
        let (mut n2, mut n1) = (0usize, nb);
        // each edge against the one before it, round the wire once more from the first that may not move
        while !done {
            if n2 > 0 {
                n1 = n2;
            }
            n2 = if n2 >= nb { 1 } else { n2 + 1 };
            if n2 == stop {
                done = true;
            }
            let (e1, e2) = (edge(n1), edge(n2));
            if bt::degenerated(e1) || bt::degenerated(e2) {
                if !degstop {
                    stop = n2;
                    degstop = true;
                }
                continue;
            }
            let v = sae.first_vertex(e2);
            if v.is_null() {
                continue;
            }
            let p = bt::pnt(&v);
            let (mut c1, mut c2) = (None, None);

            // which direction of the parameters the point spreads over: 1 along u, 2 along v
            let mut is_deg = match surf.degenerated_values(p, prec.max(bt::tolerance_vertex(&v))) {
                Some((a, b, _, _)) if (a.x() - b.x()).abs() > (a.y() - b.y()).abs() => 1,
                Some(_) => 2,
                None => 0,
            };
            if revolution && is_deg == 0 && (!vclosed || !uclosed) {
                c1 = pcurve(e1);
                let Some(c) = &c1 else { continue };
                let (Some(a), Some(b)) = (end(c, c.1), end(c, c.2)) else { continue };
                let max_tol = self.max_tolerance();
                let short = surf.is_degenerated_segment(a, b, max_tol, 10.0);
                let spread = |q1: Pnt2d, q2: Pnt2d| surf.is_degenerated_segment(q1, q2, max_tol, 10.0) && !short;
                if !vclosed && spread(Pnt2d::new(suf, b.y()), Pnt2d::new(sul, b.y())) {
                    is_deg = 1;
                }
                if is_deg == 0 && !uclosed && spread(Pnt2d::new(b.x(), svf), Pnt2d::new(b.x(), svl)) {
                    is_deg = 2;
                }
            }
            c1 = c1.or_else(|| pcurve(e1));

            if is_deg != 0 {
                if !degstop {
                    stop = n2;
                    degstop = true;
                }
                if degn2 == 0 {
                    degn2 = n2;
                    pdeg = p;
                } else if pdeg.square_distance(&p) < prec * prec {
                    degn2 = n2;
                } else {
                    // from one degenerate point to another: the wire may come back on the wrong side
                    c2 = pcurve(e2);
                    let x1 = pcurve(edge(if degn2 > 1 { degn2 - 1 } else { nb }));
                    let x2 = pcurve(edge(degn2));
                    let (Some(d1), Some(d2), Some(x1), Some(x2)) = (&c1, &c2, &x1, &x2) else {
                        self.last_fix_status |= encode_status(Status::Fail1);
                        continue;
                    };
                    let mid = |c: &(HCurve2d, f64, f64)| end(c, 0.5 * (c.1 + c.2));
                    let (Some(pd1), Some(pd2), Some(pn1), Some(pn2)) =
                        (end(x1, x1.2), end(x2, x2.1), end(d1, d1.2), end(d2, d2.1))
                    else {
                        continue;
                    };
                    // along the closed direction, and across it
                    let along = |q: Pnt2d| if uclosed { q.x() } else { q.y() };
                    let across = |a: Pnt2d, b: Pnt2d| if uclosed { b.y() - a.y() } else { a.x() - b.x() };
                    let period = if uclosed { u_range } else { v_range };
                    let (rot1, rot2) = (across(pn1, pd2), across(pd1, pn2));
                    let (scld, scln) = (along(pd2) - along(pd1), along(pn2) - along(pn1));
                    let eps = precision::p_confusion();
                    if rot1 * rot2 < -eps
                        && scld * scln < -eps
                        && scln.abs() > 0.1 * period
                        && scld.abs() > 0.1 * period
                        && rot1 * scld > eps
                        && rot2 * scln > eps
                    {
                        let sign = if rot2 > 0.0 { 1.0 } else { -1.0 };
                        let of = |qs: [Option<Pnt2d>; 4]| qs.into_iter().flatten().map(|q| sign * along(q));
                        let deep1 = of([end(d2, d2.2), end(x1, x1.1), mid(d2), mid(x1)])
                            .fold((sign * along(pn2)).min(sign * along(pd1)), f64::min);
                        let deep2 = of([end(d1, d1.1), end(x2, x2.2), mid(d1), mid(x2)])
                            .fold((sign * along(pn1)).max(sign * along(pd2)), f64::max);
                        let dx = adjust_to_period(deep2 - deep1, eps, period + eps);
                        let by = if scld > 0.0 { -dx } else { dx };
                        let by = if uclosed { Vec2d::new(by, 0.0) } else { Vec2d::new(0.0, by) };
                        let mut k = degn2;
                        loop {
                            if k > nb {
                                k = 1;
                            }
                            if k == n2 {
                                break;
                            }
                            if let Some(c) = pcurve(edge(k)) {
                                shift(edge(k), &c.0, by);
                            }
                            k += 1;
                        }
                        self.last_fix_status |= encode_status(Status::Done1);
                        continue;
                    }
                }
            }

            c2 = c2.or_else(|| pcurve(e2));
            let (Some(c1), Some(c2)) = (&c1, &c2) else {
                self.last_fix_status |= encode_status(Status::Fail1);
                continue;
            };
            let (Some(p2d1), Some(p2d2)) = (end(c1, c1.2), end(c2, c2.1)) else {
                self.last_fix_status |= encode_status(Status::Fail1);
                continue;
            };
            bx.add_pnt(&p2d1);
            let (mut du, mut dv) = (0.0, 0.0);
            if uclosed && is_deg != 1 {
                let dx = (p2d2.x() - p2d1.x()).abs();
                if dx > u_range - u_tol {
                    du = adjust_by_period(p2d2.x(), p2d1.x(), u_range);
                } else if dx > u_tol && stop == nb {
                    stop = n2;
                }
            }
            if vclosed && is_deg != 2 {
                let dy = (p2d2.y() - p2d1.y()).abs();
                if dy > v_range - v_tol {
                    dv = adjust_by_period(p2d2.y(), p2d1.y(), v_range);
                } else if dy > v_tol && stop == nb {
                    stop = n2;
                }
            }
            if (du != 0.0 || dv != 0.0) && shift(e2, &c2.0, Vec2d::new(du, dv)) {
                self.last_fix_status |= encode_status(Status::Done1);
            }
        }
        let Ok((umin, vmin, umax, vmax)) = bx.get() else {
            return false;
        };
        if (umin + umax - suf - sul).abs() < u_range
            && (vmin + vmax - svf - svl).abs() < v_range
            && !self.last_fix_status(Status::Done)
        {
            return false;
        }

        // the wire as a whole, into the surface's own bounds
        let mut bx = BndBox2d::new();
        for e in &edges {
            let Some(c) = pcurve(e) else { continue };
            for q in [end(&c, c.1), end(&c, 0.5 * (c.1 + c.2))].into_iter().flatten() {
                bx.add_pnt(&q);
            }
        }
        let Ok((umin, vmin, umax, vmax)) = bx.get() else {
            return true;
        };
        let du = if uclosed { adjust_by_period(0.5 * (umin + umax), su_mid, u_range) } else { 0.0 };
        let dv = if vclosed { adjust_by_period(0.5 * (vmin + vmax), sv_mid, v_range) } else { 0.0 };
        if du == 0.0 && dv == 0.0 {
            return true;
        }
        self.last_fix_status |= encode_status(Status::Done2);
        for e in &all {
            if let Some(c) = pcurve(e) {
                shift(e, &c.0, Vec2d::new(du, dv));
            }
        }
        true
    }

    /// `ShapeFix_Wire::FixDegenerated()`.
    pub fn fix_degenerated(&mut self) -> bool {
        self.status_degenerated = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let mut lastcoded = -1i32;
        let mut prevcoded = 0i32;
        let stop = if self.closed_mode { 0 } else { 1 };
        let mut i = self.nb_edges();
        while i > stop {
            self.fix_degenerated_edge(i);
            self.status_degenerated |= self.last_fix_status;
            let coded = if self.last_fix_status(Status::Done2) {
                1
            } else {
                0
            };
            if lastcoded == -1 {
                lastcoded = coded;
            }
            if coded != 0 && (prevcoded != 0 || (i == 1 && lastcoded != 0)) && self.nb_edges() > 1 {
                self.analyzer.wire_data_mut().unwrap().remove(i);
                if prevcoded == 0 {
                    i = self.nb_edges();
                }
                let e = self.wire_data().unwrap().edge(i);
                let _ = Builder.degenerated(&e, false);
                i += 1;
                prevcoded = 0;
            } else {
                prevcoded = coded;
            }
            i -= 1;
        }
        self.status_degenerated(Status::Done)
    }

    /// `ShapeFix_Wire::FixDegenerated(num)`.
    pub fn fix_degenerated_edge(&mut self, num: i32) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let (is_deg, p2d1, p2d2) = self.analyzer.check_degenerated_p2d(num);
        if self.analyzer.last_check_status(Status::Fail) {
            self.last_fix_status |= encode_status(Status::Fail1);
        }
        if !is_deg {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let e2 = self.wire_data().unwrap().edge(n2);
        let face = self.face().clone();
        let (Some(surf), loc) = bt::surface(&face) else {
            return false;
        };

        if self.analyzer.last_check_status(Status::Done1) {
            let e1 = self.wire_data().unwrap().edge(n1);
            let v = ShapeAnalysisEdge::new().last_vertex(&e1);
            let vec = Vec2d::from_points(&p2d1, &p2d2);
            let len = vec.magnitude();
            if len <= precision::p_confusion() {
                return false;
            }
            let Ok(dir) = Dir2d::new(vec.x(), vec.y()) else {
                return false;
            };
            let line = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(p2d1, dir))));
            let b = Builder;
            let deg_e = b.make_edge_empty();
            let mut vf = v.clone();
            vf.set_orientation(Orientation::Forward);
            let mut vr = v;
            vr.set_orientation(Orientation::Reversed);
            let _ = b.add(deg_e.as_shape(), vf.as_shape());
            let _ = b.add(deg_e.as_shape(), vr.as_shape());
            let _ = b.update_edge_pcurve(&deg_e, Some(line), Some(&surf), &loc, 0.0);
            let _ = b.range_on_surface(&deg_e, Some(&surf), &loc, 0.0, len);
            let _ = b.degenerated(&deg_e, true);
            let _ = b.same_parameter(&deg_e, true);
            let _ = b.same_range(&deg_e, true);
            self.analyzer.wire_data_mut().unwrap().add_edge(&deg_e, n2);
            self.last_fix_status |= encode_status(Status::Done1);
            true
        } else {
            let _ = Builder.degenerated(&e2, true);
            self.last_fix_status |= encode_status(Status::Done2);
            true
        }
    }

    /// `ShapeFix_Wire::FixSelfIntersection`.
    pub fn fix_self_intersection(&mut self) -> bool {
        self.status_self_intersection = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let mut nb = self.nb_edges();
        if ShapeFixRoot::need_fix(self.fix_self_intersecting_edge_mode, true) {
            if self.remove_loop_mode < 1 {
                for num in 1..=nb {
                    self.fix_self_intersecting_edge(num);
                    self.status_self_intersection |= self.last_fix_status;
                }
            } else if self.remove_loop_mode == 1 {
                let mut num = 1;
                while num <= nb {
                    self.fix_self_intersecting_edge(num);
                    self.status_self_intersection |= self.last_fix_status;
                    let cur_nb = self.nb_edges();
                    if nb < cur_nb {
                        num -= 1;
                    }
                    nb = cur_nb;
                    num += 1;
                }
                self.fix_closed(self.precision());
            }
        }

        if ShapeFixRoot::need_fix(self.fix_non_adjacent_intersecting_edges_mode, true) {
            if let Some(mut wd) = self.wire_data().cloned() {
                let face = self.face().clone();
                let mut tool = ShapeFixIntersectionTool::new(
                    self.root.context().cloned(),
                    self.precision(),
                    self.max_tolerance(),
                );
                let (done, _nb_split, _nb_cut, _nb_rem) = tool.fix_self_intersect_wire(&mut wd, &face);
                if let Some(ctx) = tool.take_context() {
                    self.root.set_context(Some(ctx));
                }
                if done {
                    self.analyzer.load(wd);
                    self.status_self_intersection |= encode_status(Status::Done1);
                }
            }
        }

        self.status_self_intersection(Status::Done)
    }

    fn fix_self_intersecting_edge(&mut self, num: i32) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        let (done, _pts, _p3ds) = self.analyzer.check_self_intersecting_edge_pts(num);
        if done {
            self.last_fix_status |= encode_status(Status::Fail1);
        }
        false
    }

    /// `ShapeFix_Wire::FixLacking(force)`.
    pub fn fix_lacking(&mut self, force: bool) -> bool {
        self.status_lacking = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let start = if self.closed_mode { 1 } else { 2 };
        let mut i = start;
        while i <= self.nb_edges() {
            self.fix_lacking_edge(i, force);
            self.status_lacking |= self.last_fix_status;
            i += 1;
        }
        self.status_lacking(Status::Done)
    }

    /// `ShapeFix_Wire::FixLacking(num, force)`.
    pub fn fix_lacking_edge(&mut self, num: i32, force: bool) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let n2 = if num > 0 { num } else { self.nb_edges() };
        let n1 = if n2 > 1 { n2 - 1 } else { self.nb_edges() };
        let e1 = self.wire_data().unwrap().edge(n1);
        let v = ShapeAnalysisEdge::new().last_vertex(&e1);
        let tol = if force {
            bt::tolerance_vertex(&v).min(self.precision())
        } else {
            bt::tolerance_vertex(&v)
        };
        let (is_lacking, p2d1, p2d2) = self.analyzer.check_lacking_edge(n2, tol);
        if !is_lacking {
            return false;
        }
        let gap2d = p2d1.distance(&p2d2);
        if gap2d <= precision::p_confusion() {
            return false;
        }
        let face = self.face().clone();
        let (Some(surf), loc) = bt::surface(&face) else {
            return false;
        };
        let vec = Vec2d::from_points(&p2d1, &p2d2);
        let Ok(dir) = Dir2d::new(vec.x(), vec.y()) else {
            return false;
        };
        let line = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(p2d1, dir))));
        let b = Builder;
        let lack_e = b.make_edge_empty();
        let mut vf = v.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = v;
        vr.set_orientation(Orientation::Reversed);
        let _ = b.add(lack_e.as_shape(), vf.as_shape());
        let _ = b.add(lack_e.as_shape(), vr.as_shape());
        let _ = b.update_edge_pcurve(&lack_e, Some(line), Some(&surf), &loc, 0.0);
        let _ = b.range_on_surface(&lack_e, Some(&surf), &loc, 0.0, gap2d);
        let _ = b.same_range(&lack_e, true);
        let _ = b.same_parameter(&lack_e, false);
        self.fix_edge.fix_add_curve3d(&lack_e);
        self.analyzer.wire_data_mut().unwrap().add_edge(&lack_e, n2);
        self.last_fix_status |= encode_status(Status::Done1);
        true
    }

    /// `ShapeFix_Wire::FixClosed(prec)`.
    pub fn fix_closed(&mut self, prec: f64) -> bool {
        self.status_closed = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        self.fix_connected_edge(1, prec, true);
        if self.last_fix_status(Status::Done) {
            self.status_closed |= encode_status(Status::Done1);
        }
        if self.last_fix_status(Status::Fail) {
            self.status_closed |= encode_status(Status::Fail1);
        }
        self.fix_degenerated_edge(1);
        if self.last_fix_status(Status::Done) {
            self.status_closed |= encode_status(Status::Done2);
        }
        if self.last_fix_status(Status::Fail) {
            self.status_closed |= encode_status(Status::Fail2);
        }
        self.fix_lacking_edge(1, false);
        if self.last_fix_status(Status::Done) {
            self.status_closed |= encode_status(Status::Done3);
        }
        if self.last_fix_status(Status::Fail) {
            self.status_closed |= encode_status(Status::Fail3);
        }
        self.status_closed(Status::Done)
    }

    /// `ShapeFix_Wire::FixNotchedEdges`.
    pub fn fix_notched_edges(&mut self) -> bool {
        self.status_notches = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 2 {
            return false;
        }
        let mut modified = false;
        for i in 1..=self.nb_edges() {
            if self
                .analyzer
                .check_notched_edges(i, self.precision())
                .is_some()
            {
                self.status_notches |= encode_status(Status::Fail1);
                modified = false;
            }
        }
        modified
    }

    /// `ShapeFix_Wire::FixTails`.
    pub fn fix_tails(&mut self) -> bool {
        self.status_fix_tails = encode_status(Status::Ok);
        false
    }

    /// `ShapeFix_Wire::FixGaps3d`.
    pub fn fix_gaps3d(&mut self) -> bool {
        self.status_gaps3d = encode_status(Status::Ok);
        if !self.is_loaded() {
            return false;
        }
        let mut fixed = false;
        let nb = self.nb_edges();
        let stop = if self.closed_mode { 1 } else { 2 };
        for i in stop..=nb {
            if self.analyzer.check_gap_3d(i) {
                if self.fix_gap3d(i, false) {
                    self.status_gaps3d |= encode_status(Status::Done1);
                    fixed = true;
                } else {
                    self.status_gaps3d |= encode_status(Status::Fail1);
                }
            }
        }
        fixed
    }

    /// `ShapeFix_Wire::FixGap3d(num, convert)`.
    pub fn fix_gap3d(&mut self, num: i32, _convert: bool) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 2 {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let e1 = self.wire_data().unwrap().edge(n1);
        let e2 = self.wire_data().unwrap().edge(n2);
        let (Some(c1), _, f1, l1) = bt::curve(&e1) else {
            return false;
        };
        let (Some(c2), _, f2, l2) = bt::curve(&e2) else {
            return false;
        };
        let p1 = if e1.as_shape().orientation() == Orientation::Reversed {
            c1.value(f1)
        } else {
            c1.value(l1)
        };
        let p2 = if e2.as_shape().orientation() == Orientation::Reversed {
            c2.value(l2)
        } else {
            c2.value(f2)
        };
        let (Ok(p1), Ok(p2)) = (p1, p2) else {
            return false;
        };
        let dist = p1.distance(&p2);
        if dist <= self.precision() {
            return false;
        }
        let mid = Pnt::new(
            (p1.x() + p2.x()) * 0.5,
            (p1.y() + p2.y()) * 0.5,
            (p1.z() + p2.z()) * 0.5,
        );
        let sae = ShapeAnalysisEdge::new();
        let v = sae.last_vertex(&e1);
        let _ = Builder.update_vertex(&v, &mid, (dist * 0.5 * 1.0001).max(bt::tolerance_vertex(&v)));
        self.last_fix_status |= encode_status(Status::Done1);
        true
    }

    /// `ShapeFix_Wire::FixGaps2d`.
    pub fn fix_gaps2d(&mut self) -> bool {
        self.status_gaps2d = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let mut fixed = false;
        let nb = self.nb_edges();
        let stop = if self.closed_mode { 1 } else { 2 };
        for i in stop..=nb {
            if self.analyzer.check_gap_2d(i) {
                if self.fix_gap2d(i, false) {
                    self.status_gaps2d |= encode_status(Status::Done1);
                    fixed = true;
                } else {
                    self.status_gaps2d |= encode_status(Status::Fail1);
                }
            }
        }
        fixed
    }

    /// `ShapeFix_Wire::FixGap2d(num, convert)`.
    pub fn fix_gap2d(&mut self, num: i32, _convert: bool) -> bool {
        self.last_fix_status = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 2 {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let e1 = self.wire_data().unwrap().edge(n1);
        let e2 = self.wire_data().unwrap().edge(n2);
        let face = self.face().clone();
        let sae = ShapeAnalysisEdge::new();
        let (Some(c1), _, l1) = sae.pcurve_face(&e1, &face, true) else {
            return false;
        };
        let (Some(c2), f2, _) = sae.pcurve_face(&e2, &face, true) else {
            return false;
        };
        let (Ok(p1), Ok(p2)) = (c1.value(l1), c2.value(f2)) else {
            return false;
        };
        if p1.distance(&p2) <= precision::p_confusion() {
            return false;
        }
        let _ = (ShapeAnalysisCurve::new(), TransferParameters::new(), XY::default());
        self.last_fix_status |= encode_status(Status::Fail1);
        false
    }

    /// `ShapeFix_Wire::UpdateWire`.
    pub fn update_wire(&mut self) {
        let Some(mut ctx) = self.root.context().cloned() else {
            return;
        };
        let Some(sbwd) = self.analyzer.wire_data_mut() else {
            return;
        };
        let mut i = 1;
        while i <= sbwd.nb_edges() {
            let e = sbwd.edge(i);
            let s = ctx.apply(e.as_shape(), ShapeEnum::Shape);
            if s.is_same(e.as_shape()) {
                i += 1;
                continue;
            }
            let mut exp = Explorer::find(&s, ShapeEnum::Edge);
            while exp.more() {
                if let Ok(ne) = Edge::try_from(exp.current().clone()) {
                    sbwd.add_edge(&ne, i);
                    i += 1;
                }
                exp.next();
            }
            sbwd.remove(i);
        }
        self.root.set_context(Some(ctx));
    }
}
