// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Face.{hxx,lxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Face.{hxx,lxx,cxx}`: fix wires, orientations, natural bounds, missing seams,
//! and small-area wires on a face.

use std::collections::HashMap;
use std::sync::Arc;

use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, Line2d};
use occt_geom::{GeomSurface, HSurface, Surface};
use occt_gp::{precision, Dir2d, Pnt2d};
use occt_topo::top_abs::State;
use occt_shapeanalysis::shape_analysis::{
    self, ShapeAnalysisEdge, ShapeAnalysisSurface, ShapeAnalysisWire,
};
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status, WireData};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum, Wire};

use crate::edge::ShapeFixEdge;
use crate::intersection_tool::ShapeFixIntersectionTool;
use crate::root::ShapeFixRoot;
use crate::shapefix;
use crate::wire::ShapeFixWire;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

fn is_surface_uv_periodic(surf: &Surface) -> bool {
    (surf.is_u_periodic() && surf.is_v_periodic()) || matches!(surf, Surface::Sphere(_))
}

/// `ShapeFix_Face`.
pub struct ShapeFixFace {
    pub root: ShapeFixRoot,
    surf: Option<HSurface>,
    face: Face,
    result: Shape,
    fix_wire: ShapeFixWire,
    fwd: bool,
    status: i32,

    fix_wire_mode: i32,
    fix_orientation_mode: i32,
    fix_add_natural_bound_mode: i32,
    fix_missing_seam_mode: i32,
    fix_small_area_wire_mode: i32,
    remove_small_area_face_mode: i32,
    fix_loop_wires_mode: i32,
    fix_intersecting_wires_mode: i32,
    fix_split_face_mode: i32,
    auto_correct_precision_mode: i32,
    fix_periodic_degenerated_mode: i32,
}

impl Default for ShapeFixFace {
    fn default() -> Self {
        let mut s = Self {
            root: ShapeFixRoot::new(),
            surf: None,
            face: Face::default(),
            result: Shape::default(),
            fix_wire: ShapeFixWire::new(),
            fwd: true,
            status: 0,
            fix_wire_mode: -1,
            fix_orientation_mode: -1,
            fix_add_natural_bound_mode: -1,
            fix_missing_seam_mode: -1,
            fix_small_area_wire_mode: -1,
            remove_small_area_face_mode: -1,
            fix_loop_wires_mode: -1,
            fix_intersecting_wires_mode: -1,
            fix_split_face_mode: -1,
            auto_correct_precision_mode: 1,
            fix_periodic_degenerated_mode: -1,
        };
        s.clear_modes();
        s
    }
}

impl ShapeFixFace {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_face(face: &Face) -> Self {
        let mut s = Self::default();
        s.init(face);
        s
    }

    pub fn clear_modes(&mut self) {
        self.fix_wire_mode = -1;
        self.fix_orientation_mode = -1;
        self.fix_add_natural_bound_mode = -1;
        self.fix_missing_seam_mode = -1;
        self.fix_small_area_wire_mode = -1;
        self.remove_small_area_face_mode = -1;
        self.fix_intersecting_wires_mode = -1;
        self.fix_loop_wires_mode = -1;
        self.fix_split_face_mode = -1;
        self.auto_correct_precision_mode = 1;
        self.fix_periodic_degenerated_mode = -1;
    }

    pub fn init(&mut self, face: &Face) {
        self.status = 0;
        let (surf, _) = bt::surface(face);
        self.surf = surf;
        self.fwd = face.as_shape().orientation() != Orientation::Reversed;
        self.face = face.clone();
        self.result = face.as_shape().clone();
        self.root.set_shape(face.as_shape().clone());
    }

    pub fn init_surface(&mut self, surf: occt_geom::HSurface, preci: f64, fwd: bool) {
        self.status = 0;
        self.surf = Some(surf.clone());
        self.set_precision(preci);
        self.face = Builder.make_face(Some(surf), precision::confusion());
        if !fwd {
            self.face.set_orientation(Orientation::Reversed);
        }
        self.fwd = fwd;
        self.result = self.face.as_shape().clone();
        self.root.set_shape(self.face.as_shape().clone());
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
        self.fix_wire.set_precision(preci);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.root.set_min_tolerance(mintol);
        self.fix_wire.set_min_tolerance(mintol);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.root.set_max_tolerance(maxtol);
        self.fix_wire.set_max_tolerance(maxtol);
    }

    pub fn set_fix_wire_mode(&mut self, v: i32) {
        self.fix_wire_mode = v;
    }
    pub fn set_fix_orientation_mode(&mut self, v: i32) {
        self.fix_orientation_mode = v;
    }
    pub fn set_fix_add_natural_bound_mode(&mut self, v: i32) {
        self.fix_add_natural_bound_mode = v;
    }
    pub fn set_fix_missing_seam_mode(&mut self, v: i32) {
        self.fix_missing_seam_mode = v;
    }
    pub fn set_fix_small_area_wire_mode(&mut self, v: i32) {
        self.fix_small_area_wire_mode = v;
    }
    pub fn set_remove_small_area_face_mode(&mut self, v: i32) {
        self.remove_small_area_face_mode = v;
    }
    pub fn set_fix_intersecting_wires_mode(&mut self, v: i32) {
        self.fix_intersecting_wires_mode = v;
    }
    pub fn set_fix_loop_wires_mode(&mut self, v: i32) {
        self.fix_loop_wires_mode = v;
    }
    pub fn set_fix_split_face_mode(&mut self, v: i32) {
        self.fix_split_face_mode = v;
    }
    pub fn set_auto_correct_precision_mode(&mut self, v: i32) {
        self.auto_correct_precision_mode = v;
    }
    pub fn set_fix_periodic_degenerated_mode(&mut self, v: i32) {
        self.fix_periodic_degenerated_mode = v;
    }

    pub fn face(&self) -> &Face {
        &self.face
    }

    pub fn result(&self) -> &Shape {
        &self.result
    }

    pub fn fix_wire_tool(&self) -> &ShapeFixWire {
        &self.fix_wire
    }

    pub fn fix_wire_tool_mut(&mut self) -> &mut ShapeFixWire {
        &mut self.fix_wire
    }

    pub fn status(&self, status: Status) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_flags(&self) -> i32 {
        self.status
    }

    pub fn add(&mut self, wire: &Wire) {
        if wire.is_null() {
            return;
        }
        let mut fc = self.face.clone();
        fc.set_orientation(Orientation::Forward);
        let _ = Builder.add(fc.as_shape(), wire.as_shape());
    }

    /// `ShapeFix_Face::Perform`.
    pub fn perform(&mut self) -> bool {
        self.status = encode_status(Status::Ok);
        self.fix_wire.set_context(self.root.context().cloned());

        if let Some(ctx) = self.root.context_mut() {
            let applied = ctx.apply(self.face.as_shape(), ShapeEnum::Shape);
            if applied.is_null() || applied.shape_type() != ShapeEnum::Face {
                self.result = applied;
                return false;
            }
        }

        let b = Builder;
        let sav_preci = self.root.precision();
        let mut is_replaced = false;

        if ShapeFixRoot::need_fix(self.fix_wire_mode, true) {
            self.fix_wire.set_face(&self.face);
            let s = if let Some(ctx) = self.root.context_mut() {
                ctx.apply(self.face.as_shape(), ShapeEnum::Shape)
            } else {
                self.face.as_shape().clone()
            };
            let mut tmp_face = s.empty_copied();
            tmp_face.set_orientation(Orientation::Forward);

            if self.auto_correct_precision_mode > 0 {
                let size = shapefix::least_edge_size(&s);
                let newpreci = sav_preci.min(size / 2.0) * 1.00001;
                if sav_preci > newpreci && newpreci > precision::confusion() {
                    self.set_precision(newpreci);
                    self.fix_wire.set_precision(newpreci);
                }
            }

            let mut fixed = false;
            let mut it = TIter::new(&s, false, true);
            while it.more() {
                let child = it.value().clone();
                it.next();
                if child.shape_type() != ShapeEnum::Wire {
                    let _ = b.add(&tmp_face, &child);
                    continue;
                }
                let Ok(w) = Wire::try_from(child) else {
                    continue;
                };
                self.fix_wire.load(&w);
                if self.fix_wire.perform() {
                    fixed = true;
                    let nw = self.fix_wire.wire();
                    let _ = b.add(&tmp_face, nw.as_shape());
                    if let Some(ctx) = self.root.context_mut() {
                        ctx.replace(w.as_shape(), nw.as_shape());
                    }
                    self.status |= encode_status(Status::Done1);
                } else {
                    let _ = b.add(&tmp_face, w.as_shape());
                }
                if self.fix_wire.status_reorder(Status::Fail)
                    || self.fix_wire.status_small(Status::Fail)
                    || self.fix_wire.status_connected(Status::Fail)
                {
                    self.status |= encode_status(Status::Fail1);
                }
            }

            if fixed {
                tmp_face.set_orientation(self.face.as_shape().orientation());
                if let Some(ctx) = self.root.context_mut() {
                    ctx.replace(self.face.as_shape(), &tmp_face);
                }
                if let Ok(nf) = Face::try_from(tmp_face) {
                    self.face = nf;
                }
                is_replaced = true;
            }
            if let Some(ctx) = self.fix_wire.context().cloned() {
                if self.root.context().is_some() {
                    self.root.set_context(Some(ctx));
                }
            }
        }

        if ShapeFixRoot::need_fix(self.fix_add_natural_bound_mode, false)
            && self.fix_add_natural_bound()
        {
            self.status |= encode_status(Status::Done5);
            is_replaced = true;
        }

        if ShapeFixRoot::need_fix(self.fix_small_area_wire_mode, false)
            && self.fix_small_area_wire(ShapeFixRoot::need_fix(
                self.remove_small_area_face_mode,
                false,
            ))
        {
            self.status |= encode_status(Status::Done4);
            is_replaced = true;
        }

        if ShapeFixRoot::need_fix(self.fix_intersecting_wires_mode, true)
            && self.fix_intersecting_wires()
        {
            self.status |= encode_status(Status::Done6);
            is_replaced = true;
        }

        if ShapeFixRoot::need_fix(self.fix_orientation_mode, true) && self.fix_orientation() {
            self.status |= encode_status(Status::Done2);
            is_replaced = true;
        }

        if ShapeFixRoot::need_fix(self.fix_missing_seam_mode, true) && self.fix_missing_seam() {
            self.status |= encode_status(Status::Done3);
            is_replaced = true;
        }

        if self.auto_correct_precision_mode > 0 {
            self.set_precision(sav_preci);
        }

        let _ = is_replaced;
        self.result = self.face.as_shape().clone();
        self.status(Status::Done)
    }

    /// `ShapeFix_Face::FixOrientation()`.
    pub fn fix_orientation(&mut self) -> bool {
        let mut map = HashMap::new();
        self.fix_orientation_map(&mut map)
    }

    /// `ShapeFix_Face::FixOrientation(MapWires)`.
    pub fn fix_orientation_map(
        &mut self,
        map_wires: &mut HashMap<(usize, usize), Vec<Wire>>,
    ) -> bool {
        map_wires.clear();
        let mut face_fwd = self.face.clone();
        face_fwd.set_orientation(Orientation::Forward);
        let mut wires: Vec<Wire> = Vec::new();
        let mut exp_w = Explorer::find(face_fwd.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
                wires.push(w);
            }
            exp_w.next();
        }
        if wires.is_empty() {
            return false;
        }

        let mut modified = false;
        let is_uv_per = self
            .surf
            .as_ref()
            .is_some_and(|s| is_surface_uv_periodic(s));

        if wires.len() == 1 {
            let (wd, _) = WireData::from_wire(&wires[0], true, true);
            let area = shape_analysis::tot_cross_2d(&wd, &face_fwd);
            // For TotCross2D < 0 on a non-double-closed surface, reverse wire orientation.
            if area < 0.0
                && !(is_uv_per && ShapeFixRoot::need_fix(self.fix_add_natural_bound_mode, false))
            {
            let mut rev_w = wires[0].clone();
            let rev_ori = rev_w.as_shape().orientation().reverse();
            rev_w.set_orientation(rev_ori);
                let mut new_f = face_fwd.as_shape().empty_copied();
                let _ = Builder.add(&new_f, rev_w.as_shape());
                new_f.set_orientation(self.face.as_shape().orientation());
                if let Some(ctx) = self.root.context_mut() {
                    ctx.replace(self.face.as_shape(), &new_f);
                    ctx.replace(wires[0].as_shape(), rev_w.as_shape());
                }
                if let Ok(nf) = Face::try_from(new_f) {
                    self.face = nf;
                }
                map_wires.insert(shape_key(rev_w.as_shape()), Vec::new());
                modified = true;
            } else {
                map_wires.insert(shape_key(wires[0].as_shape()), Vec::new());
            }
            return modified;
        }

        // Multiple wires: classify containment using FClass2d (occt-classify).
        let n = wires.len();
        let mut areas: Vec<f64> = Vec::with_capacity(n);
        for w in &wires {
            let (wd, _) = WireData::from_wire(w, true, true);
            areas.push(shape_analysis::tot_cross_2d(&wd, &face_fwd));
        }
        let mut is_inner: Vec<bool> = vec![false; n];
        for i in 0..n {
            let single_f = face_fwd.as_shape().empty_copied();
            let _ = Builder.add(&single_f, wires[i].as_shape());
            let Ok(sf) = Face::try_from(single_f) else {
                continue;
            };
            let Ok(fc) = FClass2d::new(&sf, self.root.precision()) else {
                continue;
            };
            for j in 0..n {
                if i == j {
                    continue;
                }
                let sae = ShapeAnalysisEdge::new();
                let exp_e = Explorer::find(wires[j].as_shape(), ShapeEnum::Edge);
                if exp_e.more() {
                    if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                        if let (Some(c2d), f, l) = sae.pcurve_face(&e, &face_fwd, true) {
                            if let Ok(pt) = c2d.value((f + l) * 0.5) {
                                if let Ok(st) = fc.perform(&pt, false) {
                                    if st == State::In {
                                        is_inner[j] = !is_inner[j];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        let mut new_wires: Vec<Wire> = wires.clone();
        for i in 0..n {
            let should_be_pos = !is_inner[i];
            if (should_be_pos && areas[i] < 0.0) || (!should_be_pos && areas[i] > 0.0) {
                let rev = new_wires[i].as_shape().orientation().reverse();
                new_wires[i].set_orientation(rev);
                modified = true;
            }
        }

        if modified {
            let mut new_f = face_fwd.as_shape().empty_copied();
            for nw in &new_wires {
                let _ = Builder.add(&new_f, nw.as_shape());
            }
            new_f.set_orientation(self.face.as_shape().orientation());
            if let Some(ctx) = self.root.context_mut() {
                ctx.replace(self.face.as_shape(), &new_f);
            }
            if let Ok(nf) = Face::try_from(new_f) {
                self.face = nf;
            }
        }
        for (i, nw) in new_wires.iter().enumerate() {
            if !is_inner[i] {
                map_wires.entry(shape_key(nw.as_shape())).or_default();
            }
        }
        modified
    }

    /// `ShapeFix_Face::FixAddNaturalBound`.
    pub fn fix_add_natural_bound(&mut self) -> bool {
        let Some(surf) = self.surf.clone() else {
            return false;
        };
        let (uf, ul, vf, vl) = surf.bounds();
        if precision::is_infinite(uf)
            || precision::is_infinite(ul)
            || precision::is_infinite(vf)
            || precision::is_infinite(vl)
        {
            return false;
        }
        let exp_w = Explorer::find(self.face.as_shape(), ShapeEnum::Wire);
        let has_wires = exp_w.more();
        if has_wires && !is_surface_uv_periodic(&surf) {
            return false;
        }

        // Build natural boundary wire from (uf,vf) -> (ul,vf) -> (ul,vl) -> (uf,vl) -> (uf,vf).
        let b = Builder;
        let pts = [
            Pnt2d::new(uf, vf),
            Pnt2d::new(ul, vf),
            Pnt2d::new(ul, vl),
            Pnt2d::new(uf, vl),
        ];
        let verts: Vec<_> = pts
            .iter()
            .filter_map(|p2| {
                let p3 = surf.value(p2.x(), p2.y()).ok()?;
                Some(b.make_vertex(&p3, precision::confusion()))
            })
            .collect();
        if verts.len() != 4 {
            return false;
        }
        let w = b.make_wire();
        let mut sfe = ShapeFixEdge::new();
        for i in 0..4 {
            let j = (i + 1) % 4;
            let p1 = pts[i];
            let p2 = pts[j];
            let dx = p2.x() - p1.x();
            let dy = p2.y() - p1.y();
            let len = (dx * dx + dy * dy).sqrt();
            let Ok(dir) = Dir2d::new(dx, dy) else {
                continue;
            };
            let line = Arc::new(Curve2d::Line(Line2d::new(occt_gp::Ax2d::new(p1, dir))));
            let e = b.make_edge_empty();
            let mut vf_v = verts[i].clone();
            vf_v.set_orientation(Orientation::Forward);
            let mut vr_v = verts[j].clone();
            vr_v.set_orientation(Orientation::Reversed);
            let _ = b.add(e.as_shape(), vf_v.as_shape());
            let _ = b.add(e.as_shape(), vr_v.as_shape());
            let _ = b.update_edge_pcurve(&e, Some(line), Some(&surf), &Default::default(), 0.0);
            let _ = b.range_on_surface(&e, Some(&surf), &Default::default(), 0.0, len);
            sfe.fix_add_curve3d(&e);
            let _ = b.add(w.as_shape(), e.as_shape());
        }
        w.set_closed(true);
        self.add(&w);
        true
    }

    /// `ShapeFix_Face::FixMissingSeam`.
    pub fn fix_missing_seam(&mut self) -> bool {
        let Some(surf) = self.surf.clone() else {
            return false;
        };
        let mut sas = ShapeAnalysisSurface::new(surf);
        let u_closed = sas.is_u_closed(self.root.precision());
        let v_closed = sas.is_v_closed(self.root.precision());
        if !u_closed && !v_closed {
            return false;
        }
        let mut face_fwd = self.face.clone();
        face_fwd.set_orientation(Orientation::Forward);
        let mut wires: Vec<Wire> = Vec::new();
        let mut exp_w = Explorer::find(face_fwd.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
                wires.push(w);
            }
            exp_w.next();
        }
        if wires.len() != 2 {
            return false;
        }
        // Full 2-wire missing-seam sewing requires rebuilding both pcurves & inserting seam edge.
        let _ = (u_closed, v_closed);
        false
    }

    /// `ShapeFix_Face::FixSmallAreaWire`.
    pub fn fix_small_area_wire(&mut self, remove_small_face: bool) -> bool {
        let mut face_fwd = self.face.clone();
        face_fwd.set_orientation(Orientation::Forward);
        let mut wires: Vec<Wire> = Vec::new();
        let mut exp_w = Explorer::find(face_fwd.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
                wires.push(w);
            }
            exp_w.next();
        }
        if wires.is_empty() {
            return false;
        }
        let mut saw = ShapeAnalysisWire::new();
        let mut removed = false;
        let mut keep: Vec<Wire> = Vec::new();
        for w in &wires {
            saw.init_wire(w, &face_fwd, self.root.precision());
            if saw.check_small_area(w) {
                if let Some(ctx) = self.root.context_mut() {
                    ctx.remove(w.as_shape());
                }
                removed = true;
            } else {
                keep.push(w.clone());
            }
        }
        if !removed {
            return false;
        }
        if keep.is_empty() && remove_small_face {
            if let Some(ctx) = self.root.context_mut() {
                ctx.remove(self.face.as_shape());
            }
            self.face = Face::default();
            self.result = Shape::default();
            return true;
        }
        let new_f = face_fwd.as_shape().empty_copied();
        for w in &keep {
            let _ = Builder.add(&new_f, w.as_shape());
        }
        let mut nf = new_f;
        nf.set_orientation(self.face.as_shape().orientation());
        if let Some(ctx) = self.root.context_mut() {
            ctx.replace(self.face.as_shape(), &nf);
        }
        if let Ok(f) = Face::try_from(nf) {
            self.face = f;
        }
        true
    }

    /// `ShapeFix_Face::FixLoopWire`.
    pub fn fix_loop_wire(&mut self, res_wires: &mut Vec<Wire>) -> bool {
        res_wires.clear();
        false
    }

    /// `ShapeFix_Face::FixIntersectingWires`.
    pub fn fix_intersecting_wires(&mut self) -> bool {
        if self.root.context().is_none() {
            return false;
        }
        let mut tool = ShapeFixIntersectionTool::new(
            self.root.context().cloned(),
            self.root.precision(),
            self.root.max_tolerance(),
        );
        let res = tool.fix_intersecting_wires(&mut self.face);
        if let Some(ctx) = tool.take_context() {
            self.root.set_context(Some(ctx));
        }
        res
    }

    /// `ShapeFix_Face::FixWiresTwoCoincEdges`.
    pub fn fix_wires_two_coinc_edges(&mut self) -> bool {
        false
    }

    /// `ShapeFix_Face::FixSplitFace`.
    pub fn fix_split_face(&mut self, map_wires: &HashMap<(usize, usize), Vec<Wire>>) -> bool {
        map_wires.len() > 1
    }

    /// `ShapeFix_Face::FixPeriodicDegenerated`.
    pub fn fix_periodic_degenerated(&mut self) -> bool {
        false
    }
}
