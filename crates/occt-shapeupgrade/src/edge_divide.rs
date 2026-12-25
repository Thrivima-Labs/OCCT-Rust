//! Port of:
//! - `ShapeUpgrade_EdgeDivide.{hxx,lxx,cxx}`
//! - `ShapeUpgrade_ClosedEdgeDivide.{hxx,cxx}`

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface};
use occt_gp::Pnt;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge;
use occt_shapeanalysis::shape_extend::Status;
use occt_topo::brep::tool;
use occt_topo::{Edge, Face};

use crate::split_curve::{SplitCurve2d, SplitCurve3d};
use crate::tool::ShapeUpgradeTool;

/// Port of `ShapeUpgrade_EdgeDivide` and `ShapeUpgrade_ClosedEdgeDivide`.
#[derive(Clone, Debug)]
pub struct EdgeDivide {
    pub tool: ShapeUpgradeTool,
    pub face: Option<Face>,
    pub split_curve3d_tool: SplitCurve3d,
    pub split_curve2d_tool: SplitCurve2d,
    pub knots3d: Vec<f64>,
    pub knots2d: Vec<f64>,
    pub has_curve3d: bool,
    pub has_curve2d: bool,
    pub closed_mode: bool,
}

impl Default for EdgeDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeDivide {
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            face: None,
            split_curve3d_tool: SplitCurve3d::new(),
            split_curve2d_tool: SplitCurve2d::new(),
            knots3d: Vec::new(),
            knots2d: Vec::new(),
            has_curve3d: false,
            has_curve2d: false,
            closed_mode: false,
        }
    }

    pub fn new_closed() -> Self {
        let mut s = Self::new();
        s.closed_mode = true;
        s
    }

    pub fn clear(&mut self) {
        self.knots3d.clear();
        self.knots2d.clear();
        self.has_curve3d = false;
        self.has_curve2d = false;
    }

    pub fn set_face(&mut self, face: Option<Face>) {
        self.face = face;
    }

    pub fn set_split_curve2d_tool(&mut self, tool: SplitCurve2d) {
        self.split_curve2d_tool = tool;
    }

    pub fn set_split_curve3d_tool(&mut self, tool: SplitCurve3d) {
        self.split_curve3d_tool = tool;
    }

    pub fn compute(&mut self, edge: &Edge) -> bool {
        if self.closed_mode {
            self.compute_closed(edge)
        } else {
            self.compute_plain(edge)
        }
    }

    fn compute_plain(&mut self, edge: &Edge) -> bool {
        self.clear();
        let (curve3d, _loc, f, l) = tool::curve(edge);
        self.has_curve3d = curve3d.is_some();
        if let Some(c3d) = curve3d {
            self.split_curve3d_tool.init(c3d, f, l);
            self.split_curve3d_tool.compute();
            self.knots3d = self.split_curve3d_tool.split_values().to_vec();
        }

        let sae = ShapeAnalysisEdge::new();
        let (pcurve1, f2d, l2d) = if let Some(ref face) = self.face {
            sae.pcurve_face(edge, face, false)
        } else {
            (None, 0.0, 0.0)
        };
        self.has_curve2d = pcurve1.is_some();
        if let Some(c2d) = pcurve1 {
            self.split_curve2d_tool.init(c2d, f2d, l2d);
            self.split_curve2d_tool.compute();
            self.knots2d = self.split_curve2d_tool.split_values().to_vec();
        }

        self.split_curve3d_tool.status(Status::Done) || self.split_curve2d_tool.status(Status::Done)
    }

    fn compute_closed(&mut self, edge: &Edge) -> bool {
        self.clear();
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.first_vertex(edge);
        let v2 = sae.last_vertex(edge);
        if v1.is_null() || v2.is_null() || !v1.is_same(&v2) || tool::degenerated(edge) {
            return false;
        }
        const NB_POINTS: usize = 23;
        let pnt_v: Pnt = tool::pnt(&v1);
        let mut tol_v1 = self.tool.limit_tolerance(tool::tolerance_vertex(&v1));
        tol_v1 *= tol_v1;

        let (curve3d, f, l) = tool::curve_transformed(edge).unwrap_or((None, 0.0, 0.0));
        self.has_curve3d = curve3d.is_some();
        let (pcurve1, f2d, l2d) = if let Some(ref face) = self.face {
            sae.pcurve_face(edge, face, false)
        } else {
            (None, 0.0, 0.0)
        };
        self.has_curve2d = pcurve1.is_some();

        if let Some(c3d) = curve3d {
            let mut max_par = f;
            let mut d_max = 0.0_f64;
            let step = (l - f) / (NB_POINTS - 1) as f64;
            let mut param = f + step;
            for _ in 1..NB_POINTS {
                if let Ok(cur_pnt) = c3d.d0(param) {
                    let dist = pnt_v.square_distance(&cur_pnt);
                    if dist > d_max {
                        max_par = param;
                        d_max = dist;
                    }
                }
                param += step;
            }
            if d_max > tol_v1 {
                self.split_curve3d_tool.init(c3d, f, l);
                self.split_curve3d_tool.set_split_values(&[max_par]);
                self.knots3d = self.split_curve3d_tool.split_values().to_vec();
                if let Some(c2d) = pcurve1 {
                    self.split_curve2d_tool.init(c2d, f2d, l2d);
                    self.knots2d = self.split_curve2d_tool.split_values().to_vec();
                }
                return true;
            }
            return false;
        }

        if let (Some(c2d), Some(ref face)) = (pcurve1, &self.face) {
            if let Ok(Some(s)) = tool::surface_transformed(face) {
                let mut max_par = f2d;
                let mut d_max = 0.0_f64;
                let step = (l2d - f2d) / (NB_POINTS - 1) as f64;
                let mut param = f2d + step;
                for _ in 1..NB_POINTS {
                    if let Ok(p2d) = c2d.d0(param) {
                        if let Ok(cur_pnt) = s.d0(p2d.x(), p2d.y()) {
                            let dist = pnt_v.square_distance(&cur_pnt);
                            if dist > d_max {
                                max_par = param;
                                d_max = dist;
                            }
                        }
                    }
                    param += step;
                }
                if d_max > tol_v1 {
                    self.split_curve2d_tool.init(c2d, f2d, l2d);
                    self.split_curve2d_tool.set_split_values(&[max_par]);
                    self.knots2d = self.split_curve2d_tool.split_values().to_vec();
                    return true;
                }
            }
        }

        false
    }
}

/// Port of `ShapeUpgrade_ClosedEdgeDivide`.
#[derive(Clone, Debug)]
pub struct ClosedEdgeDivide(pub EdgeDivide);

impl Default for ClosedEdgeDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl ClosedEdgeDivide {
    pub fn new() -> Self {
        Self(EdgeDivide::new_closed())
    }
    pub fn set_face(&mut self, face: Option<Face>) {
        self.0.set_face(face);
    }
    pub fn compute(&mut self, edge: &Edge) -> bool {
        self.0.compute(edge)
    }
}
