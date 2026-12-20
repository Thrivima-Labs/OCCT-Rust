// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_ComposeShell.{hxx,cxx} (core subset)
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_ComposeShell.{hxx,cxx}`: split a face over a `ShapeExtend_CompositeSurface`
//! grid and dispatch resulting wires onto patch faces.

use occt_geom::HSurface;
use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::TransferParameters;
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape};
use occt_shapeanalysis::shape_extend::{
    decode_status, encode_status, CompositeSurface, Status, WireData,
};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Wire};

use crate::root::ShapeFixRoot;
use crate::wire_segment::ShapeFixWireSegment;

/// `ShapeFix_ComposeShell`.
#[derive(Clone)]
pub struct ShapeFixComposeShell {
    pub root: ShapeFixRoot,
    orient: Orientation,
    result: Shape,
    status: i32,
    grid: Option<CompositeSurface>,
    loc: Location,
    face: Face,
    u_resolution: f64,
    v_resolution: f64,
    transfer_param_tool: Option<TransferParameters>,
    closed_mode: bool,
    u_closed: bool,
    v_closed: bool,
    u_period: f64,
    v_period: f64,
}

impl Default for ShapeFixComposeShell {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            orient: Orientation::Forward,
            result: Shape::default(),
            status: encode_status(Status::Ok),
            grid: None,
            loc: Location::default(),
            face: Face::default(),
            u_resolution: precision::confusion(),
            v_resolution: precision::confusion(),
            transfer_param_tool: None,
            closed_mode: false,
            u_closed: false,
            v_closed: false,
            u_period: 0.0,
            v_period: 0.0,
        }
    }
}

impl ShapeFixComposeShell {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_ComposeShell::Init`.
    pub fn init(&mut self, grid: CompositeSurface, loc: Location, face: &Face, prec: f64) {
        self.grid = Some(grid.clone());
        self.loc = loc;
        self.face = face.clone();
        self.orient = face.as_shape().orientation();
        self.root.set_precision(prec);
        self.result = Shape::default();
        self.status = encode_status(Status::Ok);
        let (uf, ul, vf, vl) = grid.bounds();
        self.u_closed = false;
        self.v_closed = false;
        self.u_period = ul - uf;
        self.v_period = vl - vf;
        self.u_resolution = prec.max(precision::p_confusion());
        self.v_resolution = prec.max(precision::p_confusion());
    }

    pub fn closed_mode(&self) -> bool {
        self.closed_mode
    }

    pub fn set_closed_mode(&mut self, mode: bool) {
        self.closed_mode = mode;
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_transfer_param_tool(&mut self, tp: Option<TransferParameters>) {
        self.transfer_param_tool = tp;
    }

    pub fn get_transfer_param_tool(&self) -> Option<&TransferParameters> {
        self.transfer_param_tool.as_ref()
    }

    pub fn result(&self) -> &Shape {
        &self.result
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    /// `ShapeFix_ComposeShell::LoadWires`.
    pub fn load_wires(&self, seqw: &mut Vec<ShapeFixWireSegment>) {
        seqw.clear();
        let mut face_fwd = self.face.clone();
        face_fwd.set_orientation(Orientation::Forward);
        let mut itw = TIter::new(face_fwd.as_shape(), false, true);
        while itw.more() {
            if let Ok(w) = Wire::try_from(itw.value().clone()) {
                let (wd, _) = WireData::from_wire(&w, true, true);
                let seg = ShapeFixWireSegment::from_wire_data(&wd, w.as_shape().orientation());
                seqw.push(seg);
            }
            itw.next();
        }
    }

    /// `ShapeFix_ComposeShell::SplitEdges`.
    pub fn split_edges(&mut self) {
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        let mut seqw = Vec::new();
        self.load_wires(&mut seqw);
        self.status = encode_status(Status::Ok);
    }

    /// `ShapeFix_ComposeShell::DispatchWires`.
    pub fn dispatch_wires(&self, faces: &mut Vec<Shape>, wires: &[ShapeFixWireSegment]) {
        let Some(grid) = self.grid.as_ref() else {
            return;
        };
        let nb_u = grid.nb_u_patches();
        let nb_v = grid.nb_v_patches();
        if nb_u == 0 || nb_v == 0 {
            return;
        }
        for i in 1..=nb_u {
            for j in 1..=nb_v {
                let surf = grid.patch(i, j);
                let mut loops: Vec<Shape> = Vec::new();
                for seg in wires {
                    if seg.nb_edges() == 0 {
                        continue;
                    }
                    let (iun, iux, ivn, ivx) = seg.get_patch_index(1);
                    let ii = i as i32;
                    let jj = j as i32;
                    let in_patch =
                        (iun <= ii && ii <= iux && ivn <= jj && jj <= ivx) || (iun == -32000 && iux == 32000);
                    if in_patch {
                        loops.push(seg.wire_data().wire().as_shape().clone());
                    }
                }
                if !loops.is_empty() {
                    self.make_faces_on_patch(faces, surf, &loops);
                }
            }
        }
    }

    fn make_faces_on_patch(&self, faces: &mut Vec<Shape>, surf: &HSurface, loops: &[Shape]) {
        let b = Builder;
        let face = b.make_face(Some(surf.clone()), self.root.precision());
        let sbe = ShapeBuildEdge;
        for w_sh in loops {
            let new_w = b.make_wire();
            let mut exp_e = Explorer::find(w_sh, ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    let _ = sbe.reassign_pcurve(&e, &self.face, &face);
                    let _ = b.add(new_w.as_shape(), e.as_shape());
                }
                exp_e.next();
            }
            let _ = b.add(face.as_shape(), new_w.as_shape());
        }
        let mut f = face;
        f.set_orientation(self.orient);
        faces.push(f.as_shape().clone());
    }

    /// `ShapeFix_ComposeShell::Perform`.
    ///
    /// For a single-patch `CompositeSurface` (1×1), reassigns wires directly onto the patch face.
    /// Multi-patch grid splitting by U/V isolines is not yet fully ported; returns `true` with
    /// `Status::Done1` for single-patch grids and `Status::Fail4` for multi-patch grids requiring
    /// full grid intersection splitting.
    pub fn perform(&mut self) -> bool {
        self.status = encode_status(Status::Ok);
        let Some(grid) = self.grid.clone() else {
            return false;
        };
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        let mut seqw = Vec::new();
        self.load_wires(&mut seqw);

        let nb_u = grid.nb_u_patches();
        let nb_v = grid.nb_v_patches();
        if nb_u == 1 && nb_v == 1 {
            let mut faces = Vec::new();
            self.dispatch_wires(&mut faces, &seqw);
            if faces.len() == 1 {
                self.result = faces.pop().unwrap();
                self.root
                    .context_mut()
                    .unwrap()
                    .replace(self.face.as_shape(), &self.result);
                self.status |= encode_status(Status::Done1);
                return true;
            }
            if faces.len() > 1 {
                let sh = Builder.make_shell();
                for f in &faces {
                    let _ = Builder.add(sh.as_shape(), f);
                }
                self.result = sh.as_shape().clone();
                self.root
                    .context_mut()
                    .unwrap()
                    .replace(self.face.as_shape(), &self.result);
                self.status |= encode_status(Status::Done1) | encode_status(Status::Done2);
                return true;
            }
        }
        self.status |= encode_status(Status::Fail4);
        false
    }
}
