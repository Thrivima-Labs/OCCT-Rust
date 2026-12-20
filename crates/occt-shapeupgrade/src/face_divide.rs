//! Port of:
//! - `ShapeUpgrade_FaceDivide.{hxx,cxx}`
//! - `ShapeUpgrade_ClosedFaceDivide.{hxx,cxx}`
//! - `ShapeUpgrade_FaceDivideArea.{hxx,lxx,cxx}`

use std::sync::Arc;

use occt_bnd::BndBox2d;
use occt_geom::{GeomAdaptorSurface, GeomSurface, RectangularTrimmedSurface, Surface};
use occt_gp::precision;
use occt_gprop::brep_gprop;
use occt_shapeanalysis::shape_analysis::{self, ShapeAnalysisCurve, ShapeAnalysisEdge, ShapeAnalysisSurface};
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status, WireData};
use occt_shapefix::ShapeFixComposeShell;
use occt_topo::brep::tool;
use occt_topo::{top_exp, Builder, Face, Shape, ShapeEnum};

use crate::split_surface::{SplitSurface, SplitSurfaceKind};
use crate::tool::ShapeUpgradeTool;
use crate::wire_divide::WireDivide;

/// Port of `ShapeUpgrade_FaceDivide` and its subclasses (`ClosedFaceDivide`, `FaceDivideArea`).
#[derive(Clone, Debug)]
pub struct FaceDivide {
    pub tool: ShapeUpgradeTool,
    pub face: Face,
    pub result: Shape,
    pub segment_mode: bool,
    pub split_surface_tool: Option<SplitSurface>,
    pub wire_divide_tool: Option<WireDivide>,
    pub status: i32,
    pub closed_nb_split: Option<i32>,
    pub area_cfg: Option<FaceDivideAreaCfg>,
}

#[derive(Clone, Debug)]
pub struct FaceDivideAreaCfg {
    pub max_area: f64,
    pub nb_parts: i32,
    pub u_nb_split: i32,
    pub v_nb_split: i32,
    pub splitting_by_number: bool,
}

impl Default for FaceDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceDivide {
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            face: Face::default(),
            result: Shape::default(),
            segment_mode: true,
            split_surface_tool: Some(SplitSurface::new()),
            wire_divide_tool: Some(WireDivide::new()),
            status: 0,
            closed_nb_split: None,
            area_cfg: None,
        }
    }

    pub fn from_face(f: Face) -> Self {
        let mut s = Self::new();
        s.init(f);
        s
    }

    pub fn new_closed(nb_split: i32) -> Self {
        let mut s = Self::new();
        s.closed_nb_split = Some(nb_split.max(1));
        s.wire_divide_tool = None;
        s
    }

    pub fn new_area() -> Self {
        let mut s = Self::new();
        s.tool.set_precision(1e-5);
        s.split_surface_tool = Some(SplitSurface::new_area());
        s.area_cfg = Some(FaceDivideAreaCfg {
            max_area: precision::infinite(),
            nb_parts: 0,
            u_nb_split: -1,
            v_nb_split: -1,
            splitting_by_number: false,
        });
        s
    }

    pub fn init(&mut self, f: Face) {
        self.face = f.clone();
        self.result = f.into();
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.segment_mode = segment;
    }

    pub fn set_split_surface_tool(&mut self, t: Option<SplitSurface>) {
        self.split_surface_tool = t;
    }

    pub fn set_wire_divide_tool(&mut self, t: Option<WireDivide>) {
        self.wire_divide_tool = t;
    }

    pub fn result(&self) -> &Shape {
        &self.result
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    pub fn perform(&mut self, the_area: f64) -> bool {
        if let Some(cfg) = self.area_cfg.clone() {
            return self.perform_area(cfg);
        }
        self.perform_inner(the_area)
    }

    fn perform_inner(&mut self, the_area: f64) -> bool {
        self.status = encode_status(Status::Ok);
        if self.face.is_null() {
            return false;
        }
        self.tool.ensure_context();
        self.result = self.face.clone().into();
        if self.closed_nb_split.is_some() {
            self.split_closed_surface();
        } else {
            self.split_surface(the_area);
        }
        self.split_curves();
        self.status(Status::Done)
    }

    fn perform_area(&mut self, mut cfg: FaceDivideAreaCfg) -> bool {
        self.status = encode_status(Status::Ok);
        let props = match brep_gprop::surface_properties_eps(
            &self.face.clone().into(),
            self.tool.precision(),
            false,
        ) {
            Ok((p, _)) => p,
            Err(_) => return false,
        };
        let an_area = props.mass();
        let mut nb_parts = 0;
        if cfg.max_area == -1.0 {
            nb_parts = cfg.nb_parts;
            if nb_parts <= 0 {
                return false;
            }
            cfg.max_area = an_area / nb_parts as f64;
        }
        if (an_area - cfg.max_area) < precision::confusion() {
            return false;
        }
        if nb_parts == 0 {
            nb_parts = (an_area / cfg.max_area).ceil() as i32;
        }
        if let Some(ref mut sst) = self.split_surface_tool {
            if let SplitSurfaceKind::Area {
                nb_parts: n,
                u_nb_split: us,
                v_nb_split: vs,
                splitting_into_squares: sq,
            } = &mut sst.kind
            {
                *n = nb_parts;
                if cfg.splitting_by_number {
                    *sq = true;
                    *us = cfg.u_nb_split;
                    *vs = cfg.v_nb_split;
                }
            }
        } else {
            return false;
        }

        if !self.perform_inner(an_area) {
            return false;
        }
        let a_result = self.result.clone();
        if a_result.shape_type() == ShapeEnum::Face {
            return false;
        }
        let a_status = self.status;

        if !cfg.splitting_by_number {
            let copy_res = a_result.empty_copied();
            let b = Builder;
            let mut is_modified = false;
            let mut exp_f = top_exp::Explorer::new(&a_result, ShapeEnum::Face, ShapeEnum::Shape);
            while exp_f.more() {
                let cur = exp_f.current().clone();
                exp_f.next();
                let sh = self.tool.ensure_context().apply(&cur, ShapeEnum::Shape);
                if let Some(f) = crate::as_face(&sh) {
                    self.init(f.clone());
                    if self.perform_area(cfg.clone()) {
                        is_modified = true;
                        let mut exp_r = top_exp::Explorer::new(&self.result, ShapeEnum::Face, ShapeEnum::Shape);
                        while exp_r.more() {
                            let _ = b.add(&copy_res, exp_r.current());
                            exp_r.next();
                        }
                    } else {
                        let _ = b.add(&copy_res, &f.into());
                    }
                }
            }
            if is_modified {
                if matches!(copy_res.shape_type(), ShapeEnum::Wire | ShapeEnum::Shell) {
                    copy_res.set_closed(tool::is_closed(&copy_res));
                }
                self.tool.ensure_context().replace(&a_result, &copy_res);
            }
        }

        self.status |= a_status;
        self.result = self.tool.ensure_context().apply(&a_result, ShapeEnum::Shape);
        self.status(Status::Done)
    }

    pub fn split_surface(&mut self, the_area: f64) -> bool {
        let Some(ref mut split_surf) = self.split_surface_tool else {
            return false;
        };
        if self.result.is_null() || self.result.shape_type() != ShapeEnum::Face {
            self.status |= encode_status(Status::Fail3);
            return false;
        }
        let Some(face) = crate::as_face(&self.result) else {
            self.status |= encode_status(Status::Fail3);
            return false;
        };
        let (surf_opt, loc) = tool::surface(&face);
        let Some(surf) = surf_opt else {
            return false;
        };
        let (mut uf, mut ul, mut vf, mut vl) = shape_analysis::get_face_uv_bounds(&face);
        if precision::is_infinite(uf)
            || precision::is_infinite(ul)
            || precision::is_infinite(vf)
            || precision::is_infinite(vl)
        {
            return false;
        }

        let (asuf, asul, asvf, asvl) = surf.bounds();
        if !surf.is_u_periodic() {
            let du = (ul - uf) * 0.01;
            if uf > asuf {
                uf -= du.min(uf - asuf);
            }
            if ul < asul {
                ul += du.min(asul - ul);
            }
        }
        if !surf.is_v_periodic() {
            let dv = (vl - vf) * 0.01;
            if vf > asvf {
                vf -= dv.min(vf - asvf);
            }
            if vl < asvl {
                vl += dv.min(asvl - vl);
            }
        }

        split_surf.init(surf, uf, ul, vf, vl, the_area);
        split_surf.perform(self.segment_mode);

        if !split_surf.status(Status::Done) {
            return false;
        }

        if split_surf.status(Status::Done3) {
            let mut exp = top_exp::Explorer::new(&face.clone().into(), ShapeEnum::Vertex, ShapeEnum::Shape);
            while exp.more() {
                let cur = exp.current().clone();
                exp.next();
                if !self.tool.ensure_context().is_recorded(&cur) {
                    let v = cur.empty_copied();
                    self.tool.ensure_context().replace(&cur, &v);
                }
            }
        }

        let grid = split_surf.res_surfaces().clone();
        if grid.nb_u_patches() > 1 || grid.nb_v_patches() > 1 {
            if let Some(res) = split_face_by_grid(&face, &grid, &loc, self.tool.precision()) {
                self.tool.ensure_context().replace(face.as_shape(), &res);
                self.result = res;
                self.status |= encode_status(Status::Done2);
                return true;
            }
        }
        let mut comp = ShapeFixComposeShell::new();
        comp.init(grid, loc, &face, self.tool.precision());
        comp.set_context(Some(self.tool.ensure_context().clone()));
        if let Some(ref wd) = self.wire_divide_tool {
            comp.set_transfer_param_tool(Some(wd.transfer_param_tool.clone()));
        }
        comp.perform();
        if comp.status(Status::Fail) || !comp.status(Status::Done) {
            self.status |= encode_status(Status::Fail2);
        }
        if let Some(ctx) = comp.context() {
            self.tool.set_context(Some(ctx.clone()));
        }
        self.result = comp.result().clone();
        self.status |= encode_status(Status::Done2);
        true
    }

    pub fn split_closed_surface(&mut self) -> bool {
        let nb_split = self.closed_nb_split.unwrap_or(1);
        let Some(ref mut split_surf) = self.split_surface_tool else {
            return false;
        };
        if self.result.is_null() || self.result.shape_type() != ShapeEnum::Face {
            self.status |= encode_status(Status::Fail3);
            return false;
        }
        let Some(face) = crate::as_face(&self.result) else {
            self.status |= encode_status(Status::Fail3);
            return false;
        };
        let (uf, ul, vf, vl) = shape_analysis::get_face_uv_bounds(&self.face);
        if precision::is_infinite(uf)
            || precision::is_infinite(ul)
            || precision::is_infinite(vf)
            || precision::is_infinite(vl)
        {
            return false;
        }
        let (surf_opt, loc) = tool::surface(&face);
        let Some(surf) = surf_opt else {
            return false;
        };

        let mut is_u_split = false;
        let mut do_split = false;
        let mut split = Vec::new();
        let mut v_split_also: Option<Vec<f64>> = None;
        let sae = ShapeAnalysisEdge::new();
        let sac = ShapeAnalysisCurve::new();

        // For doubly-periodic surfaces (e.g. full torus), split both U and V in one pass.
        if surf.is_u_periodic() && surf.is_v_periodic() {
            let u_per = surf.u_period().unwrap_or(0.0);
            let v_per = surf.v_period().unwrap_or(0.0);
            let u_full = u_per > 0.0 && ((ul - uf) - u_per).abs() <= 1e-4;
            let v_full = v_per > 0.0 && ((vl - vf) - v_per).abs() <= 1e-4;
            if u_full && v_full {
                let u_step = (ul - uf) / (nb_split + 1) as f64;
                for j in 1..=nb_split {
                    split.push(uf + u_step * j as f64);
                }
                let v_step = (vl - vf) / (nb_split + 1) as f64;
                let mut vs = Vec::with_capacity(nb_split as usize);
                for j in 1..=nb_split {
                    vs.push(vf + v_step * j as f64);
                }
                v_split_also = Some(vs);
                is_u_split = true;
                do_split = true;
            }
        }

        for child in crate::children(face.as_shape()) {
            if do_split {
                break;
            }
            let Some(wire) = crate::as_wire(&child) else {
                continue;
            };
            let (mut sewd, _) = WireData::from_wire(&wire, true, false);
            for i in 1..=sewd.nb_edges() {
                if sewd.is_seam(i) {
                    do_split = true;
                    let edge = sewd.edge(i);
                    let (c1_opt, f1, l1) = sae.pcurve_face(&edge, &face, false);
                    let Some(c1) = c1_opt else { continue };
                    let erev = edge.reversed();
                    let (c2_opt, f2, l2) = sae.pcurve_face(&erev, &face, false);
                    let Some(c2) = c2_opt else { continue };
                    if Arc::ptr_eq(&c1, &c2) {
                        continue;
                    }
                    let mut b1 = BndBox2d::new();
                    let mut b2 = BndBox2d::new();
                    sac.fill_bnd_box(&c1, f1, l1, 20, true, &mut b1);
                    sac.fill_bnd_box(&c2, f2, l2, 20, true, &mut b2);
                    let Ok((x1min, y1min, x1max, y1max)) = b1.get() else {
                        continue;
                    };
                    let Ok((x2min, y2min, x2max, y2max)) = b2.get() else {
                        continue;
                    };
                    let (xf, xl) = if x1min < x2min { (x1max, x2min) } else { (x2max, x1min) };
                    let (yf, yl) = if y1min < y2min { (y1max, y2min) } else { (y2max, y1min) };
                    let du = xl - xf;
                    let dv = yl - yf;
                    if du > dv {
                        let step = du / (nb_split + 1) as f64;
                        let mut val = xf + step;
                        for _ in 0..nb_split {
                            split.push(val);
                            val += step;
                        }
                        is_u_split = true;
                    } else {
                        let step = dv / (nb_split + 1) as f64;
                        let mut val = yf + step;
                        for _ in 0..nb_split {
                            split.push(val);
                            val += step;
                        }
                        is_u_split = false;
                    }
                    break;
                }
            }
        }

        if !do_split {
            let mut sas = ShapeAnalysisSurface::new(surf.clone());
            let prec = self.tool.precision();
            let uclosed = sas.is_u_closed(prec);
            let vclosed = sas.is_v_closed(prec);
            if uclosed {
                let (u1, u2, _, _) = surf.bounds();
                if let Ok(gas) = GeomAdaptorSurface::new(&surf) {
                    let toler = gas.u_resolution(prec);
                    if (u2 - u1) - (ul - uf) < toler {
                        if let Ok(rts) = RectangularTrimmedSurface::new(
                            surf.clone(),
                            u1,
                            (u2 + u1) / 2.0,
                            0.0,
                            0.0,
                            true,
                            false,
                        ) {
                            let mut sast = ShapeAnalysisSurface::new(Arc::new(Surface::RectangularTrimmed(rts)));
                            if !sast.is_u_closed(prec) {
                                do_split = true;
                                let step = (ul - uf) / (nb_split + 1) as f64;
                                let mut val = uf + step;
                                for _ in 0..nb_split {
                                    split.push(val);
                                    val += step;
                                }
                                is_u_split = true;
                            }
                        }
                    }
                }
            }
            if vclosed && !do_split {
                let (_, _, v1, v2) = surf.bounds();
                if let Ok(gas) = GeomAdaptorSurface::new(&surf) {
                    let toler = gas.v_resolution(prec);
                    if (v2 - v1) - (vl - vf) < toler {
                        if let Ok(rts) = RectangularTrimmedSurface::new(
                            surf.clone(),
                            0.0,
                            0.0,
                            v1,
                            (v2 + v1) / 2.0,
                            false,
                            true,
                        ) {
                            let mut sast = ShapeAnalysisSurface::new(Arc::new(Surface::RectangularTrimmed(rts)));
                            if !sast.is_v_closed(prec) {
                                do_split = true;
                                let step = (vl - vf) / (nb_split + 1) as f64;
                                let mut val = vf + step;
                                for _ in 0..nb_split {
                                    split.push(val);
                                    val += step;
                                }
                                is_u_split = false;
                            }
                        }
                    }
                }
            }
        }

        if !do_split {
            return false;
        }

        split_surf.init(surf, uf, ul, vf, vl, 0.0);
        if is_u_split {
            split_surf.set_u_split_values(&split);
            if let Some(ref vs) = v_split_also {
                split_surf.set_v_split_values(vs);
            }
        } else {
            split_surf.set_v_split_values(&split);
        }
        split_surf.perform(self.segment_mode);
        if !split_surf.status(Status::Done) {
            return false;
        }
        let grid = split_surf.res_surfaces().clone();
        if grid.nb_u_patches() > 1 || grid.nb_v_patches() > 1 {
            if let Some(res) = split_face_by_grid(&face, &grid, &loc, self.tool.precision()) {
                self.tool.ensure_context().replace(face.as_shape(), &res);
                self.result = res;
                self.status |= encode_status(Status::Done2);
                return true;
            }
        }
        let mut comp = ShapeFixComposeShell::new();
        comp.init(grid, loc, &face, self.tool.precision());
        comp.set_context(Some(self.tool.ensure_context().clone()));
        comp.perform();
        if comp.status(Status::Fail) || !comp.status(Status::Done) {
            self.status |= encode_status(Status::Fail2);
        }
        if let Some(ctx) = comp.context() {
            self.tool.set_context(Some(ctx.clone()));
        }
        let res = comp.result().clone();
        self.status |= encode_status(Status::Done2);

        let mut exp = top_exp::Explorer::new(&res, ShapeEnum::Face, ShapeEnum::Shape);
        while exp.more() {
            let cur = exp.current().clone();
            exp.next();
            let tempf = self.tool.ensure_context().apply(&cur, ShapeEnum::Shape);
            if let Some(f) = crate::as_face(&tempf) {
                self.result = f.clone().into();
                if self.split_closed_surface() {
                    let r = self.result.clone();
                    self.tool.ensure_context().replace(&f.into(), &r);
                }
            }
        }
        self.result = self.tool.ensure_context().apply(&res, ShapeEnum::Shape);
        true
    }

    pub fn split_curves(&mut self) -> bool {
        let Some(mut split_wire) = self.wire_divide_tool.take() else {
            return false;
        };
        split_wire.tool.set_max_tolerance(self.tool.max_tolerance());

        let mut exp_f = top_exp::Explorer::new(&self.result.clone(), ShapeEnum::Face, ShapeEnum::Shape);
        while exp_f.more() {
            let cur = exp_f.current().clone();
            exp_f.next();
            let s = self.tool.ensure_context().apply(&cur, ShapeEnum::Shape);
            let Some(f) = crate::as_face(&s) else {
                self.status |= encode_status(Status::Fail3);
                self.wire_divide_tool = Some(split_wire);
                return false;
            };
            split_wire.set_face(Some(f.clone()));
            for child in crate::children(f.as_shape()) {
                let Some(wire) = crate::as_wire(&child) else {
                    continue;
                };
                split_wire.load_wire(wire.clone());
                split_wire.tool.set_context(Some(self.tool.ensure_context().clone()));
                split_wire.perform();
                if let Some(ctx) = split_wire.tool.context() {
                    self.tool.set_context(Some(ctx.clone()));
                }
                if split_wire.status(Status::Fail) {
                    self.status |= encode_status(Status::Fail1);
                }
                if split_wire.status(Status::Done) {
                    self.status |= encode_status(Status::Done1);
                    let w_res: Shape = split_wire.wire().clone().into();
                    self.tool.ensure_context().replace(&wire.into(), &w_res);
                }
            }
        }

        self.wire_divide_tool = Some(split_wire);
        self.result = self.tool.ensure_context().apply(&self.result.clone(), ShapeEnum::Shape);
        self.status(Status::Done)
    }
}

/// Port of `ShapeUpgrade_ClosedFaceDivide`.
#[derive(Clone, Debug)]
pub struct ClosedFaceDivide(pub FaceDivide);

impl Default for ClosedFaceDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl ClosedFaceDivide {
    pub fn new() -> Self {
        Self(FaceDivide::new_closed(1))
    }
    pub fn from_face(f: Face) -> Self {
        let mut s = Self::new();
        s.0.init(f);
        s
    }
    pub fn set_nb_split_points(&mut self, num: i32) {
        if num > 0 {
            self.0.closed_nb_split = Some(num);
        }
    }
    pub fn get_nb_split_points(&self) -> i32 {
        self.0.closed_nb_split.unwrap_or(1)
    }
    pub fn perform(&mut self) -> bool {
        self.0.perform(0.0)
    }
    pub fn result(&self) -> &Shape {
        self.0.result()
    }
}

/// Port of `ShapeUpgrade_FaceDivideArea`.
#[derive(Clone, Debug)]
pub struct FaceDivideArea(pub FaceDivide);

impl Default for FaceDivideArea {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceDivideArea {
    pub fn new() -> Self {
        Self(FaceDivide::new_area())
    }
    pub fn from_face(f: Face) -> Self {
        let mut s = Self::new();
        s.0.init(f);
        s
    }
    pub fn set_max_area(&mut self, a: f64) {
        if let Some(ref mut cfg) = self.0.area_cfg {
            cfg.max_area = a;
        }
    }
    pub fn set_nb_parts(&mut self, n: i32) {
        if let Some(ref mut cfg) = self.0.area_cfg {
            cfg.nb_parts = n;
        }
    }
    pub fn set_splitting_by_number(&mut self, v: bool) {
        if let Some(ref mut cfg) = self.0.area_cfg {
            cfg.splitting_by_number = v;
        }
    }
    pub fn set_numbers_uv_splits(&mut self, u: i32, v: i32) {
        if let Some(ref mut cfg) = self.0.area_cfg {
            cfg.u_nb_split = u;
            cfg.v_nb_split = v;
        }
    }
    pub fn perform(&mut self) -> bool {
        self.0.perform(0.0)
    }
    pub fn result(&self) -> &Shape {
        self.0.result()
    }
}

/// Splits a face over a multi-patch `CompositeSurface` grid (`nb_u > 1 || nb_v > 1`),
/// creating one face per patch with shared boundary vertices and edges.
///
/// This fills the gap where `occt_shapefix::ShapeFixComposeShell::perform` only
/// handles 1×1 grids and returns `Status::Fail4` for multi-patch grids.
fn split_face_by_grid(
    face: &Face,
    grid: &occt_shapeanalysis::shape_extend::CompositeSurface,
    loc: &occt_topo::Location,
    prec: f64,
) -> Option<Shape> {
    use occt_geom::geom2d::{Curve2d, Line2d};
    use occt_geom::HSurface;
    use occt_gp::{Dir2d, Pnt2d};
    use occt_topo::{Edge, Orientation, Vertex};

    let nu = grid.nb_u_patches();
    let nv = grid.nb_v_patches();
    if nu == 0 || nv == 0 {
        return None;
    }

    let (base_surf_opt, _) = tool::surface(face);
    let base_surf: HSurface = base_surf_opt?;
    let mut u_joints = grid.u_joint_values().to_vec();
    let mut v_joints = grid.v_joint_values().to_vec();
    if u_joints.len() != nu + 1 || v_joints.len() != nv + 1 {
        return None;
    }
    // Clamp extended bounds back to the face's actual UV bounds (matching ComposeShell clipping).
    let (fuf, ful, fvf, fvl) = shape_analysis::get_face_uv_bounds(face);
    if !precision::is_infinite(fuf) && !precision::is_infinite(ful) {
        if u_joints[0] < fuf {
            u_joints[0] = fuf;
        }
        if u_joints[nu] > ful {
            u_joints[nu] = ful;
        }
    }
    if !precision::is_infinite(fvf) && !precision::is_infinite(fvl) {
        if v_joints[0] < fvf {
            v_joints[0] = fvf;
        }
        if v_joints[nv] > fvl {
            v_joints[nv] = fvl;
        }
    }
    let u_closed = base_surf.is_u_periodic()
        && ((u_joints[nu] - u_joints[0]) - base_surf.u_period().unwrap_or(0.0)).abs()
            <= precision::p_confusion().max(1e-6);
    let v_closed = base_surf.is_v_periodic()
        && ((v_joints[nv] - v_joints[0]) - base_surf.v_period().unwrap_or(0.0)).abs()
            <= precision::p_confusion().max(1e-6);

    let b = Builder;
    let tol = prec.max(precision::confusion());
    let base_ori = face.orientation();
    let parent_area = brep_gprop::surface_properties(face.as_shape(), false)
        .map(|p| p.mass())
        .unwrap_or(1.0);

    // Grid of vertices (nu+1) x (nv+1), wrapping along closed directions.
    let nu_v = if u_closed { nu } else { nu + 1 };
    let nv_v = if v_closed { nv } else { nv + 1 };
    let mut verts: Vec<Vec<Option<Vertex>>> = vec![vec![None; nv_v]; nu_v];
    let mut is_pole_v = vec![false; nv_v];

    for i in 0..nu_v {
        let u = u_joints[i];
        for j in 0..nv_v {
            let v = v_joints[j];
            let p = base_surf.d0(u, v).ok()?.transformed(loc.transformation());
            if i > 0 {
                if let Some(ref v0) = verts[0][j] {
                    if tool::pnt(v0).distance(&p) <= tol {
                        is_pole_v[j] = true;
                        verts[i][j] = Some(v0.clone());
                        continue;
                    }
                }
            }
            verts[i][j] = Some(b.make_vertex(&p, tol));
        }
    }

    let get_vert = |i: usize, j: usize| -> Vertex {
        let ii = if u_closed { i % nu } else { i };
        let jj = if v_closed { j % nv } else { j };
        verts[ii][jj].clone().unwrap()
    };

    // Build shared U-edges (constant v = v_joints[j], spanning [u_joints[i], u_joints[i+1]]).
    let nv_he = if v_closed { nv } else { nv + 1 };
    let mut h_edges: Vec<Vec<Option<Edge>>> = vec![vec![None; nv_he]; nu];
    for i in 0..nu {
        let u0 = u_joints[i];
        let u1 = u_joints[i + 1];
        for j in 0..nv_he {
            let v = v_joints[j];
            let v_start = get_vert(i, j);
            let v_end = get_vert(i + 1, j);
            if v_start.is_same(&v_end) && is_pole_v[j] {
                let degen = b.make_edge(None, tol);
                let _ = b.degenerated(&degen, true);
                let _ = b.add(degen.as_shape(), v_start.oriented(Orientation::Forward).as_shape());
                let _ = b.add(degen.as_shape(), v_end.oriented(Orientation::Reversed).as_shape());
                let l2d = Line2d::from_pnt_dir(Pnt2d::new(u0, v), Dir2d::new(1.0, 0.0).ok()?);
                let _ = b.update_edge_pcurve(
                    &degen,
                    Some(Arc::new(Curve2d::Line(l2d))),
                    Some(&base_surf),
                    loc,
                    tol,
                );
                let _ = b.range_on_surface(&degen, Some(&base_surf), loc, 0.0, u1 - u0);
                h_edges[i][j] = Some(degen);
            } else {
                let iso = base_surf.v_iso(v).ok()?;
                let edge = b.make_edge_loc(Some(Arc::new(iso)), loc, tol);
                let _ = b.range(&edge, u0, u1, true);
                let _ = b.add(edge.as_shape(), v_start.oriented(Orientation::Forward).as_shape());
                let _ = b.add(edge.as_shape(), v_end.oriented(Orientation::Reversed).as_shape());
            let l2d = Line2d::from_pnt_dir(Pnt2d::new(u0, v), Dir2d::new(1.0, 0.0).ok()?);
            let _ = if v_closed && j == 0 {
                let l2d_end = Line2d::from_pnt_dir(Pnt2d::new(u0, v_joints[nv]), Dir2d::new(1.0, 0.0).ok()?);
                b.update_edge_pcurves(
                    &edge,
                    Some(Arc::new(Curve2d::Line(l2d_end))),
                    Some(Arc::new(Curve2d::Line(l2d))),
                    Some(&base_surf),
                    loc,
                    tol,
                )
            } else {
                b.update_edge_pcurve(
                    &edge,
                    Some(Arc::new(Curve2d::Line(l2d))),
                    Some(&base_surf),
                    loc,
                    tol,
                )
            };
                let _ = b.range_on_surface(&edge, Some(&base_surf), loc, 0.0, u1 - u0);
                h_edges[i][j] = Some(edge);
            }
        }
    }

    // Build shared V-edges (constant u = u_joints[i], spanning [v_joints[j], v_joints[j+1]]).
    let nu_ve = if u_closed { nu } else { nu + 1 };
    let mut v_edges: Vec<Vec<Option<Edge>>> = vec![vec![None; nv]; nu_ve];
    for i in 0..nu_ve {
        let u = u_joints[i];
        for j in 0..nv {
            let v0 = v_joints[j];
            let v1 = v_joints[j + 1];
            let v_start = get_vert(i, j);
            let v_end = get_vert(i, j + 1);
            let iso = base_surf.u_iso(u).ok()?;
            let edge = b.make_edge_loc(Some(Arc::new(iso)), loc, tol);
            let _ = b.range(&edge, v0, v1, true);
            let _ = b.add(edge.as_shape(), v_start.oriented(Orientation::Forward).as_shape());
            let _ = b.add(edge.as_shape(), v_end.oriented(Orientation::Reversed).as_shape());
            let l2d = Line2d::from_pnt_dir(Pnt2d::new(u, v0), Dir2d::new(0.0, 1.0).ok()?);
            let _ = if u_closed && i == 0 {
                let l2d_end = Line2d::from_pnt_dir(Pnt2d::new(u_joints[nu], v0), Dir2d::new(0.0, 1.0).ok()?);
                // Forward seam edge closes the last column (u = u_max); Reversed opens column 0 (u = u_min).
                b.update_edge_pcurves(
                    &edge,
                    Some(Arc::new(Curve2d::Line(l2d_end))),
                    Some(Arc::new(Curve2d::Line(l2d))),
                    Some(&base_surf),
                    loc,
                    tol,
                )
            } else {
                b.update_edge_pcurve(
                    &edge,
                    Some(Arc::new(Curve2d::Line(l2d))),
                    Some(&base_surf),
                    loc,
                    tol,
                )
            };
            let _ = b.range_on_surface(&edge, Some(&base_surf), loc, 0.0, v1 - v0);
            v_edges[i][j] = Some(edge);
        }
    }

    // Assemble one face per patch, sharing boundary edges.
    let shell = b.make_shell();
    for i in 0..nu {
        for j in 0..nv {
            let e_bot = h_edges[i][j].clone()?;
            let e_top = h_edges[i][if v_closed { (j + 1) % nv } else { j + 1 }].clone()?;
            let e_left = v_edges[i][j].clone()?;
            let e_right = v_edges[if u_closed { (i + 1) % nu } else { i + 1 }][j].clone()?;

            let wire = b.make_wire();
            let _ = b.add(wire.as_shape(), e_bot.oriented(Orientation::Forward).as_shape());
            let _ = b.add(wire.as_shape(), e_right.oriented(Orientation::Forward).as_shape());
            let _ = b.add(wire.as_shape(), e_top.oriented(Orientation::Reversed).as_shape());
            let _ = b.add(wire.as_shape(), e_left.oriented(Orientation::Reversed).as_shape());
            wire.as_shape().set_closed(true);

            let nf = b.make_face_loc(Some(base_surf.clone()), loc, tol);
            let _ = b.add(nf.as_shape(), wire.as_shape());
            let mut nf_ori = nf.oriented(base_ori);
            if let Ok(gp) = brep_gprop::surface_properties(nf_ori.as_shape(), false) {
                if parent_area > 0.0 && gp.mass() < 0.0 {
                    nf_ori = nf_ori.reversed();
                }
            }
            let _ = b.add(shell.as_shape(), nf_ori.as_shape());
        }
    }

    Some(shell.as_shape().clone())
}
