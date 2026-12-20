//! Port of `ShapeUpgrade_WireDivide.{hxx,cxx}`.

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface};
use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::{ShapeAnalysisEdge, TransferParameters};
use occt_shapeanalysis::shape_build::ShapeBuildEdge;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::brep::tool;
use occt_topo::{top_exp, Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Vertex, Wire};

use crate::edge_divide::EdgeDivide;
use crate::split_curve::{SplitCurve2d, SplitCurve3d};
use crate::tool::ShapeUpgradeTool;

/// Port of `ShapeUpgrade_WireDivide`.
#[derive(Clone, Debug)]
pub struct WireDivide {
    pub tool: ShapeUpgradeTool,
    pub wire: Wire,
    pub face: Option<Face>,
    pub edge_divide: EdgeDivide,
    pub transfer_param_tool: TransferParameters,
    pub edge_mode: i32,
    pub status: i32,
}

impl Default for WireDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl WireDivide {
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            wire: Wire::default(),
            face: None,
            edge_divide: EdgeDivide::new(),
            transfer_param_tool: TransferParameters::new(),
            edge_mode: 2,
            status: 0,
        }
    }

    pub fn init(&mut self, w: Wire, f: Option<Face>) {
        self.wire = w;
        self.face = f;
        self.status = encode_status(Status::Ok);
    }

    pub fn load_wire(&mut self, w: Wire) {
        self.wire = w;
    }

    pub fn load_edge(&mut self, e: &Edge) {
        let mut mw = occt_brepbuilder2::make_wire::MakeWire::new();
        let _ = mw.add_edge(e);
        if mw.is_done() {
            if let Ok(w) = mw.wire() {
                self.load_wire(w.clone());
            }
        }
    }

    pub fn set_face(&mut self, f: Option<Face>) {
        self.face = f;
    }

    pub fn set_edge_mode(&mut self, mode: i32) {
        self.edge_mode = mode;
    }

    pub fn set_edge_divide_tool(&mut self, ed: EdgeDivide) {
        self.edge_divide = ed;
    }

    pub fn set_split_curve3d_tool(&mut self, t: SplitCurve3d) {
        self.edge_divide.set_split_curve3d_tool(t);
    }

    pub fn set_split_curve2d_tool(&mut self, t: SplitCurve2d) {
        self.edge_divide.set_split_curve2d_tool(t);
    }

    pub fn set_transfer_param_tool(&mut self, tp: TransferParameters) {
        self.transfer_param_tool = tp;
    }

    pub fn wire(&self) -> &Wire {
        &self.wire
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    pub fn perform(&mut self) {
        self.status = encode_status(Status::Ok);
        let b = Builder;
        let sae = ShapeAnalysisEdge::new();
        let sbe = ShapeBuildEdge::new();

        let new_wire = b.make_wire();
        let is_split_3d = match self.edge_mode {
            0 => self.face.is_none(),
            1 => self.face.is_some(),
            _ => true,
        };
        self.edge_divide.set_face(self.face.clone());
        self.edge_divide.tool.set(&self.tool);
        if !is_split_3d {
            self.edge_divide.split_curve3d_tool.criterion = None;
        }

        let children = crate::children(self.wire.as_shape());
        for child in children {
            let sh = self.tool.ensure_context().apply(&child, ShapeEnum::Shape);
            let mut exp = top_exp::Explorer::new(&sh, ShapeEnum::Edge, ShapeEnum::Shape);
            while exp.more() {
                let Some(e) = crate::as_edge(exp.current()) else {
                    exp.next();
                    continue;
                };
                exp.next();

                if matches!(e.orientation(), Orientation::Internal | Orientation::External) {
                    let _ = b.add(&new_wire, &e.into());
                    continue;
                }

                if !self.edge_divide.compute(&e) {
                    let _ = b.add(&new_wire, &e.into());
                    continue;
                }

                let has_3d = self.edge_divide.has_curve3d;
                let has_2d = self.edge_divide.has_curve2d;

                self.transfer_param_tool.set_max_tolerance(self.tool.max_tolerance());
                if let Some(ref f) = self.face {
                    self.transfer_param_tool.init(&e, f);
                } else {
                    self.transfer_param_tool.init(&e, &Face::default());
                }
                let was_sr = self.transfer_param_tool.is_same_range();

                let orig3d = self.edge_divide.knots3d.clone();
                let orig2d = self.edge_divide.knots2d.clone();

                let mut split2d_from_3d = Vec::new();
                let mut split3d_from_2d = Vec::new();
                if has_2d && has_3d {
                    split2d_from_3d = self.transfer_param_tool.perform_seq(&orig3d, true);
                    split3d_from_2d = self.transfer_param_tool.perform_seq(&orig2d, false);
                    correct_split_values(&orig3d, &orig2d, &mut split2d_from_3d, &mut split3d_from_2d);
                }

                if has_2d {
                    if !orig3d.is_empty() && split2d_from_3d.len() > 2 {
                        let inner = &split2d_from_3d[1..split2d_from_3d.len() - 1];
                        self.edge_divide.split_curve2d_tool.set_split_values(inner);
                    }
                    self.edge_divide.split_curve2d_tool.build(true);
                }
                if has_3d {
                    if !orig2d.is_empty() && split3d_from_2d.len() > 2 {
                        let inner = &split3d_from_2d[1..split3d_from_2d.len() - 1];
                        self.edge_divide.split_curve3d_tool.set_split_values(inner);
                    }
                    self.edge_divide.split_curve3d_tool.build(true);
                }

                let knots2d = self.edge_divide.split_curve2d_tool.split_values().to_vec();
                let knots3d = self.edge_divide.split_curve3d_tool.split_values().to_vec();

                let mut is_seam = if let Some(ref f) = self.face {
                    tool::is_closed_on_face(&e, f)
                } else {
                    false
                };

                let segs2d = if has_2d {
                    self.edge_divide.split_curve2d_tool.get_curves().to_vec()
                } else {
                    Vec::new()
                };
                let mut segs2d_r = Vec::new();
                if is_seam {
                    if let Some(ref f) = self.face {
                        let erev = e.reversed();
                        let (c2, f2, l2) = sae.pcurve_face(&erev, f, false);
                        if let Some(c2) = c2 {
                            let mut rev_tool = self.edge_divide.split_curve2d_tool.clone();
                            rev_tool.init(c2, f2, l2);
                            rev_tool.set_split_values(&knots2d);
                            rev_tool.perform(true);
                            if rev_tool.split_values().len() == knots2d.len() {
                                segs2d_r = rev_tool.get_curves().to_vec();
                            } else {
                                is_seam = false;
                            }
                        } else {
                            is_seam = false;
                        }
                    }
                }

                let segs3d = if has_3d {
                    self.edge_divide.split_curve3d_tool.get_curves().to_vec()
                } else {
                    Vec::new()
                };

                let nbc = if !segs3d.is_empty() && !segs2d.is_empty() {
                    segs3d.len().min(segs2d.len())
                } else if !segs3d.is_empty() {
                    segs3d.len()
                } else {
                    segs2d.len()
                };

                if nbc <= 1
                    && !self.edge_divide.split_curve3d_tool.status(Status::Done)
                    && !self.edge_divide.split_curve2d_tool.status(Status::Done)
                {
                    let _ = b.add(&new_wire, &e.into());
                    continue;
                }

                self.status |= encode_status(Status::Done1);

                let v1o = top_exp::first_vertex(&e, false);
                let v2o = top_exp::last_vertex(&e, false);
                let is_forward = e.orientation() == Orientation::Forward;
                let tol_edge = tool::tolerance_edge(&e);
                let is_deg = tool::degenerated(&e);

                let v1_copied = Vertex::from_shape_unchecked(v1o.as_shape().empty_copied());
                self.tool.ensure_context().replace(&v1o.clone().into(), &v1_copied.clone().into());
                let v2_copied = if v1o.is_same(&v2o) {
                    v1_copied.oriented(v2o.orientation())
                } else {
                    let vc = Vertex::from_shape_unchecked(v2o.as_shape().empty_copied());
                    self.tool.ensure_context().replace(&v2o.clone().into(), &vc.clone().into());
                    vc
                };

                let res_wire = b.make_wire();
                let mut cur_v1 = v1_copied;
                let mut num_e = 0usize;

                for icurv in 0..nbc {
                    let c3d_opt = segs3d.get(icurv).cloned();
                    let c2d_opt = segs2d.get(icurv).cloned();
                    let c2d_rev_opt = if is_seam {
                        segs2d_r.get(icurv).cloned()
                    } else {
                        None
                    };

                    let next_v = if icurv + 1 < nbc && !is_deg {
                        let p = if let Some(ref c3) = c3d_opt {
                            let par = if knots3d.len() > icurv + 1 {
                                knots3d[icurv + 1]
                            } else {
                                c3.last_parameter()
                            };
                            c3.d0(par).unwrap_or_default()
                        } else if let (Some(ref c2), Some(ref f)) = (&c2d_opt, &self.face) {
                            let (surf, loc) = tool::surface(f);
                            let par = if knots2d.len() > icurv + 1 {
                                knots2d[icurv + 1]
                            } else {
                                c2.last_parameter()
                            };
                            if let (Some(s), Ok(p2)) = (surf, c2.d0(par)) {
                                let p3 = s.d0(p2.x(), p2.y()).unwrap_or_default();
                                p3.transformed(loc.transformation())
                            } else {
                                occt_gp::Pnt::new(0.0, 0.0, 0.0)
                            }
                        } else {
                            occt_gp::Pnt::new(0.0, 0.0, 0.0)
                        };
                        b.make_vertex(&p, tol_edge)
                    } else {
                        v2_copied.clone()
                    };

                    let new_edge = if is_forward {
                        let va = cur_v1.oriented(Orientation::Forward);
                        let vb = next_v.oriented(Orientation::Reversed);
                        sbe.copy_replace_vertices(&e, &va, &vb)
                    } else {
                        let va = next_v.oriented(Orientation::Forward);
                        let vb = cur_v1.oriented(Orientation::Reversed);
                        sbe.copy_replace_vertices(&e, &va, &vb)
                    };

                    sbe.copy_pcurves(&new_edge, &e);
                    if let Some(ref c3) = c3d_opt {
                        let _ = b.update_edge_curve(&new_edge, Some(c3.clone()), &Location::default(), 0.0);
                    } else if is_deg {
                        let _ = b.degenerated(&new_edge, true);
                    }

                    let (f3d, l3d) = if let Some(ref c3) = c3d_opt {
                        if knots3d.len() > icurv + 1 {
                            (knots3d[icurv], knots3d[icurv + 1])
                        } else {
                            (c3.first_parameter(), c3.last_parameter())
                        }
                    } else {
                        (0.0, 0.0)
                    };
                    let (f2d, l2d) = if let Some(ref _c2) = c2d_opt {
                        if knots2d.len() > icurv + 1 {
                            (knots2d[icurv], knots2d[icurv + 1])
                        } else {
                            (0.0, 0.0)
                        }
                    } else {
                        (0.0, 0.0)
                    };

                    if let Some(ref f) = self.face {
                        if is_seam {
                            if let (Some(ref c1), Some(ref c2)) = (&c2d_opt, &c2d_rev_opt) {
                                if new_edge.orientation() == Orientation::Forward {
                                    let _ = b.update_edge_pcurves_face(&new_edge, Some(c1.clone()), Some(c2.clone()), f, 0.0);
                                } else {
                                    let _ = b.update_edge_pcurves_face(&new_edge, Some(c2.clone()), Some(c1.clone()), f, 0.0);
                                }
                            }
                        } else if let Some(ref c1) = c2d_opt {
                            let _ = b.update_edge_pcurve_face(&new_edge, Some(c1.clone()), f, 0.0);
                        }
                    }

                    if c3d_opt.is_some() {
                        sbe.set_range_3d(&new_edge, f3d, l3d);
                    }
                    if let (Some(ref f), Some(_)) = (&self.face, &c2d_opt) {
                        let _ = b.range_face(&new_edge, f, f2d, l2d);
                    }
                    if !was_sr && !tool::degenerated(&new_edge) {
                        let _ = b.same_range(&new_edge, false);
                    }

                    let _ = b.add(&res_wire, &new_edge.clone().into());
                    let _ = b.add(&new_wire, &new_edge.into());
                    num_e += 1;
                    cur_v1 = next_v;
                }

                if num_e > 0 {
                    let rw_shape: Shape = res_wire.clone().into();
                    rw_shape.set_closed(tool::is_closed(&rw_shape));
                    self.tool.ensure_context().replace(&e.into(), &rw_shape);
                } else {
                    self.tool.ensure_context().remove(&e.into());
                }
            }
        }

        if self.status(Status::Done) {
            let nw_shape: Shape = new_wire.into();
            nw_shape.set_closed(tool::is_closed(&nw_shape));
            let applied = self
                .tool
                .ensure_context()
                .apply(&nw_shape, ShapeEnum::Shape)
                .oriented(self.wire.orientation());
            if let Some(w) = crate::as_wire(&applied) {
                self.wire = w;
            }
        }
    }
}

fn correct_split_values(
    orig3d: &[f64],
    orig2d: &[f64],
    new2d: &mut [f64],
    new3d: &mut [f64],
) {
    let preci = precision::p_confusion();
    let len3d = orig3d.len();
    let len2d = orig2d.len();
    if len3d == 0 || len2d == 0 || new2d.len() != len3d || new3d.len() != len2d {
        return;
    }
    let mut fix_new2d = vec![false; len3d];
    let mut fix_new3d = vec![false; len2d];
    let last3d = orig3d[len3d - 1];
    let last2d = orig2d[len2d - 1];

    for i in 0..len3d {
        let par = new2d[i];
        let mut index = None;
        for j in 0..len2d {
            if (par - orig2d[j]).abs() < preci {
                index = Some(j);
                break;
            }
        }
        if let Some(j) = index {
            if !fix_new3d[j] {
                new2d[i] = orig2d[j];
                fix_new2d[i] = true;
                new3d[j] = orig3d[i];
                fix_new3d[j] = true;
            }
        }
    }

    for i in 0..len2d {
        let par = new3d[i];
        let mut index = None;
        for j in 0..len3d {
            if (par - orig3d[j]).abs() < preci {
                index = Some(j);
                break;
            }
        }
        if let Some(j) = index {
            if !fix_new2d[j] {
                new3d[i] = orig3d[j];
                fix_new3d[i] = true;
                new2d[j] = orig2d[i];
                fix_new2d[j] = true;
            }
        }
    }

    let dpreci = 2.0 * preci;
    for i in 0..len3d - 1 {
        if new2d[i + 1] - new2d[i] < preci {
            if fix_new2d[i + 1] {
                let tmp = new2d[i + 1];
                new2d[i + 1] = new2d[i] + dpreci;
                new2d[i] = tmp;
                fix_new2d[i] = true;
                fix_new2d[i + 1] = false;
            } else {
                new2d[i + 1] = new2d[i] + dpreci;
            }
        }
    }
    if new2d[len3d - 1] > last3d {
        let mut ind = len3d - 1;
        while ind > 0 && !fix_new2d[ind] {
            ind -= 1;
        }
        let mut last_fix = new2d[ind];
        for i in (ind..len3d).rev() {
            new2d[i] = last_fix;
            last_fix -= dpreci;
        }
    }

    for i in 0..len2d - 1 {
        if new3d[i + 1] - new3d[i] < preci {
            if fix_new3d[i + 1] {
                let tmp = new3d[i + 1];
                new3d[i + 1] = new3d[i] + dpreci;
                new3d[i] = tmp;
                fix_new3d[i] = true;
                fix_new3d[i + 1] = false;
            } else {
                new3d[i + 1] = new3d[i] + dpreci;
            }
        }
    }
    if new3d[len2d - 1] > last2d {
        let mut ind = len2d - 1;
        while ind > 0 && !fix_new3d[ind] {
            ind -= 1;
        }
        let mut last_fix = new3d[ind];
        for i in (ind..len2d).rev() {
            new3d[i] = last_fix;
            last_fix -= dpreci;
        }
    }
}
