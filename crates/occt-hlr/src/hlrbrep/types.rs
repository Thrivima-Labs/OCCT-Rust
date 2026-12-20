//! Port of `HLRBRep_TypeOfResultingEdge.hxx`, `HLRBRep_BiPoint.hxx`, `HLRBRep_BiPnt2D.hxx`,
//! `HLRBRep_ShapeBounds.{hxx,lxx,cxx}`, `HLRBRep_AreaLimit.{hxx,cxx}`,
//! `HLRBRep_EdgeFaceTool.{hxx,cxx}`.

use crate::hlralgo::MinMaxIndices;
use crate::hlrbrep::surface::HlrSurface;
use occt_gp::{Circ2d, Dir, Elips2d, Lin2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_topo::top_abs::State;
use occt_topo::topods::Shape;

/// `HLRBRep_TypeOfResultingEdge`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TypeOfResultingEdge {
    Undefined,
    IsoLine,
    OutLine,
    Rg1Line,
    RgNLine,
    Sharp,
}

/// Kind of a 2D projected curve segment produced by `HLRBRep_HLRToShape` / `HLRBRep_PolyHLRToShape`.
#[derive(Clone, Debug)]
pub enum HlrEdge2dKind {
    Line(Lin2d),
    Circle(Circ2d),
    Ellipse(Elips2d),
    Polyline(Vec<Pnt2d>),
}

/// A projected 2D edge segment with its parameter bounds and classification flags.
#[derive(Clone, Debug)]
pub struct HlrEdge2d {
    pub kind: HlrEdge2dKind,
    pub p_start: Pnt2d,
    pub p_end: Pnt2d,
    pub u1: f64,
    pub u2: f64,
    pub edge_type: TypeOfResultingEdge,
    pub visible: bool,
    pub source_index: i32,
}

/// Collected HLR output buckets (visible and hidden for each resulting edge type).
#[derive(Clone, Debug, Default)]
pub struct HlrResult {
    pub v_sharp: Vec<HlrEdge2d>,
    pub h_sharp: Vec<HlrEdge2d>,
    pub v_rg1: Vec<HlrEdge2d>,
    pub h_rg1: Vec<HlrEdge2d>,
    pub v_rgn: Vec<HlrEdge2d>,
    pub h_rgn: Vec<HlrEdge2d>,
    pub v_outline: Vec<HlrEdge2d>,
    pub h_outline: Vec<HlrEdge2d>,
    pub v_iso: Vec<HlrEdge2d>,
    pub h_iso: Vec<HlrEdge2d>,
}

/// `HLRBRep_BiPoint`.
#[derive(Clone, Debug)]
pub struct BiPoint {
    pub p1: Pnt,
    pub p2: Pnt,
    pub shape: Shape,
    pub rg1_line: bool,
    pub rgn_line: bool,
    pub out_line: bool,
    pub int_line: bool,
}

impl BiPoint {
    pub fn new(
        x1: f64, y1: f64, z1: f64,
        x2: f64, y2: f64, z2: f64,
        shape: Shape,
        reg1: bool, regn: bool, outl: bool, intl: bool,
    ) -> Self {
        Self {
            p1: Pnt::new(x1, y1, z1),
            p2: Pnt::new(x2, y2, z2),
            shape,
            rg1_line: reg1,
            rgn_line: regn,
            out_line: outl,
            int_line: intl,
        }
    }
}

/// `HLRBRep_BiPnt2D`.
#[derive(Clone, Debug)]
pub struct BiPnt2D {
    pub p1: Pnt2d,
    pub p2: Pnt2d,
    pub shape: Shape,
    pub shape_index: i32,
    pub rg1_line: bool,
    pub rgn_line: bool,
    pub out_line: bool,
    pub int_line: bool,
}

impl BiPnt2D {
    pub fn new(
        p1: Pnt2d,
        p2: Pnt2d,
        shape: Shape,
        shape_index: i32,
        reg1: bool,
        regn: bool,
        outl: bool,
        intl: bool,
    ) -> Self {
        Self { p1, p2, shape, shape_index, rg1_line: reg1, rgn_line: regn, out_line: outl, int_line: intl }
    }

    pub fn from_coords(
        x1: f64, y1: f64, x2: f64, y2: f64,
        shape: Shape, shape_index: i32,
        reg1: bool, regn: bool, outl: bool, intl: bool,
    ) -> Self {
        Self::new(Pnt2d::new(x1, y1), Pnt2d::new(x2, y2), shape, shape_index, reg1, regn, outl, intl)
    }

    #[inline]
    pub fn vec(&self) -> Vec2d {
        Vec2d::from_points(&self.p1, &self.p2)
    }
}

/// `HLRBRep_ShapeBounds`.
#[derive(Clone, Debug)]
pub struct ShapeBounds {
    pub shape: Shape,
    pub nb_iso: i32,
    pub vert_start: usize,
    pub vert_end: usize,
    pub edge_start: usize,
    pub edge_end: usize,
    pub face_start: usize,
    pub face_end: usize,
    pub min_max: MinMaxIndices,
}

impl ShapeBounds {
    pub fn new(
        shape: Shape,
        nb_iso: i32,
        v1: usize, v2: usize,
        e1: usize, e2: usize,
        f1: usize, f2: usize,
    ) -> Self {
        Self {
            shape,
            nb_iso,
            vert_start: v1,
            vert_end: v2,
            edge_start: e1,
            edge_end: e2,
            face_start: f1,
            face_end: f2,
            min_max: MinMaxIndices::default(),
        }
    }

    pub fn translate(&mut self, nv: usize, ne: usize, nf: usize) {
        self.vert_start += nv;
        self.vert_end += nv;
        self.edge_start += ne;
        self.edge_end += ne;
        self.face_start += nf;
        self.face_end += nf;
    }

    pub fn sizes(&self) -> (usize, usize, usize) {
        (
            self.vert_end + 1 - self.vert_start,
            self.edge_end + 1 - self.edge_start,
            self.face_end + 1 - self.face_start,
        )
    }

    pub fn bounds(&self) -> (usize, usize, usize, usize, usize, usize) {
        (self.vert_start, self.vert_end, self.edge_start, self.edge_end, self.face_start, self.face_end)
    }

    pub fn update_min_max(&mut self, mm: MinMaxIndices) {
        self.min_max = mm;
    }
}

/// `HLRBRep_AreaLimit`.
#[derive(Clone, Debug)]
pub struct AreaLimit {
    pub vertex: Option<occt_intss::intsurf::transition::Transition>,
    pub boundary: bool,
    pub state_before: State,
    pub state_after: State,
    pub edge_before: State,
    pub edge_after: State,
    pub param: f64,
    pub previous: Option<Box<AreaLimit>>,
    pub next: Option<Box<AreaLimit>>,
}

impl AreaLimit {
    pub fn new(
        boundary: bool,
        state_before: State,
        state_after: State,
        edge_before: State,
        edge_after: State,
        param: f64,
    ) -> Self {
        Self {
            vertex: None,
            boundary,
            state_before,
            state_after,
            edge_before,
            edge_after,
            param,
            previous: None,
            next: None,
        }
    }
}

/// `HLRBRep_EdgeFaceTool`.
pub struct EdgeFaceTool;

impl EdgeFaceTool {
    /// `HLRBRep_EdgeFaceTool::CurvatureValue`.
    pub fn curvature_value(f: &HlrSurface, u: f64, v: f64, tg: &Dir) -> f64 {
        let Ok(d) = f.d2(u, v) else {
            return 0.0;
        };
        let tg_v = Vec3::from_dir(tg);
        let d1ut = d.d1u.dot(&tg_v);
        let d1vt = d.d1v.dot(&tg_v);
        let d1ud1v = d.d1u.dot(&d.d1v);
        let nmu2 = d.d1u.dot(&d.d1u);
        let nmv2 = d.d1v.dot(&d.d1v);
        let det = nmu2 * nmv2 - d1ud1v * d1ud1v;
        if det > occt_gp::gp::resolution() {
            let alfa = (d1ut * nmv2 - d1vt * d1ud1v) / det;
            let beta = (d1vt * nmu2 - d1ut * d1ud1v) / det;
            let alfa2 = alfa * alfa;
            let beta2 = beta * beta;
            let alfabeta = alfa * beta;
            let mut nm = d.d1u.crossed(&d.d1v);
            if nm.normalize().is_err() {
                return 0.0;
            }
            let num = nm.dot(&d.d2u) * alfa2 + 2.0 * nm.dot(&d.d2uv) * alfabeta + nm.dot(&d.d2v) * beta2;
            let den = nmu2 * alfa2 + 2.0 * d1ud1v * alfabeta + nmv2 * beta2;
            num / den
        } else {
            0.0
        }
    }
}
