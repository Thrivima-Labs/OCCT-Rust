//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/BRepOffsetAPI/BRepOffsetAPI_ThruSections.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Original copyright:
//! Copyright (c) 1995-1999 Matra Datavision
//! Copyright (c) 1999-2014 OPEN CASCADE SAS

use std::collections::HashMap;
use std::sync::Arc;

use occt_approx::bspl_compute_line::ParametrizationType;
use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder::make_face::MakeFace;
use occt_brepbuilder2::brep_lib::regularity::encode_regularity;
use occt_brepbuilder2::brep_lib::same_parameter::{same_parameter_edge, same_parameter_edge_ext};
use occt_brepbuilder2::find_surface::find_plane;
use occt_brepbuilder2::find_surface::make_face_wire;
use occt_brepbuilder2::reshape::ReShape;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::CompCurveToBSplineCurve;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Curve, CurveType, GeomSurface, HCurve, HSurface,
    Shape as GeomShape, Surface,
};
use occt_geomfill::app_blend::{AppBlendApprox, AppSurf};
use occt_geomfill::profiler::{GeomFillLine, GeomFillSectionGenerator};
use occt_gp::precision::{confusion, is_infinite, p_confusion};
use occt_gp::{Dir2d, Pnt, Pnt2d};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedDataMapOfShapeListOfShape};
use occt_topo::topods::{self, Builder, Edge, Face, Iterator as TIterator, Shape, Shell, Vertex, Wire};

use crate::compatible_wires::CompatibleWires;
use crate::enums::ThruSectionErrorStatus;
use crate::generator::Generator;
use crate::helpers::{edge_to_bspline, orient_closed_solid_shell, shape_key, ShapeKey};
use crate::{Error, Result};

/// `PreciseUpar` in `BRepOffsetAPI_ThruSections.cxx`.
fn precise_u_par(an_u_par: f64, surf: &BSplineSurface) -> f64 {
    let tol = p_confusion();
    if let Ok((i1, i2)) = surf.locate_u(an_u_par, tol, false) {
        if let (Ok(u1), Ok(u2)) = (surf.u_knot(i1), surf.u_knot(i2)) {
            return if an_u_par - u1 < u2 - an_u_par {
                u1
            } else {
                u2
            };
        }
    }
    an_u_par
}

/// `PerformPlan` in `BRepOffsetAPI_ThruSections.cxx`.
fn perform_plan(w: &Wire, pres_pln: f64) -> Result<(bool, Face)> {
    let mut is_degen = true;
    let mut iter = TIterator::of(w.as_shape());
    while iter.more() {
        if let Ok(e) = topods::edge(iter.value()) {
            if !tool::degenerated(&e) {
                is_degen = false;
            }
        }
        iter.next();
    }
    if is_degen {
        return Ok((true, Face::default()));
    }
    if !w.as_shape().is_null() {
        if let Some(pl) = find_plane(w.as_shape(), pres_pln)? {
            let h_pl: HSurface = Arc::new(Surface::Plane(pl));
            if let Ok(mf) = MakeFace::surface_wire(&h_pl, w, true) {
                if mf.is_done() {
                    if let Ok(f) = mf.face_result() {
                        return Ok((true, f.clone()));
                    }
                }
            }
        }
        let (_, f_opt) = make_face_wire(w, false)?;
        if let Some(f) = f_opt {
            return Ok((true, f));
        }
    }
    Ok((false, Face::default()))
}

/// `IsSameOriented` in `BRepOffsetAPI_ThruSections.cxx`.
fn is_same_oriented(a_face: &Face, a_shell: &Shell) -> bool {
    let explo = Explorer::new(a_face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
    if !explo.more() {
        return true;
    }
    let an_edge = explo.current().clone();
    let or1 = an_edge.orientation();
    let mut ef_map = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(
        a_shell.as_shape(),
        ShapeEnum::Edge,
        ShapeEnum::Face,
        &mut ef_map,
    );
    let idx = ef_map.find_index(&an_edge);
    if idx == 0 {
        return true;
    }
    let adj_faces = ef_map.find_from_index(idx);
    if let Some(adj_face) = adj_faces.first() {
        let mut adj_exp = Explorer::new(adj_face, ShapeEnum::Edge, ShapeEnum::Shape);
        while adj_exp.more() {
            let the_edge = adj_exp.current();
            if the_edge.is_same(&an_edge) {
                return or1 != the_edge.orientation();
            }
            adj_exp.next();
        }
    }
    true
}

/// `MakeSolid` in `BRepOffsetAPI_ThruSections.cxx`.
fn make_solid_from_shell(
    shell: &Shell,
    wire1: &Wire,
    wire2: &Wire,
    pres_pln: f64,
) -> Result<(Shape, Face, Face)> {
    if shell.as_shape().is_null() {
        return Err(Error::NotDone("Thrusections is not build"));
    }
    let bb = Builder;
    let mut face1 = Face::default();
    let mut face2 = Face::default();
    let mut b = shell.as_shape().closed();
    if !b {
        let (ok1, f1) = perform_plan(wire1, pres_pln)?;
        face1 = f1;
        b = ok1;
        if b {
            let (ok2, f2) = perform_plan(wire2, pres_pln)?;
            face2 = f2;
            b = ok2;
            if b {
                if !face1.as_shape().is_null() && !is_same_oriented(&face1, shell) {
                    face1 = face1.reversed();
                }
                if !face2.as_shape().is_null() && !is_same_oriented(&face2, shell) {
                    face2 = face2.reversed();
                }
                if !face1.as_shape().is_null() {
                    bb.add(shell.as_shape(), face1.as_shape())?;
                }
                if !face2.as_shape().is_null() {
                    bb.add(shell.as_shape(), face2.as_shape())?;
                }
                shell.as_shape().set_closed(true);
            }
        }
    }
    let solid = orient_closed_solid_shell(shell.as_shape())?;
    Ok((solid, face1, face2))
}

/// Port of OCCT 8.0.2 `BRepOffsetAPI_ThruSections`.
pub struct ThruSections {
    my_wires: Vec<Wire>,
    my_input_wires: Vec<Wire>,
    my_section_loops: Vec<Vec<Wire>>,
    my_first_wire: Wire,
    my_last_wire: Wire,
    my_is_solid: bool,
    my_is_ruled: bool,
    my_w_check: bool,
    my_mutable_input: bool,
    my_pres3d: f64,
    my_first: Shape,
    my_last: Shape,
    my_shape: Shape,
    my_done: bool,
    my_edge_face: HashMap<ShapeKey, Shape>,
    my_param_type: ParametrizationType,
    my_deg_max: i32,
    my_continuity: GeomShape,
    my_crit_weights: [f64; 3],
    my_use_smoothing: bool,
    my_status: ThruSectionErrorStatus,
    my_nb_edges_in_section: usize,
    my_d_egen1: bool,
    my_d_egen2: bool,
    my_edge_new_indices: HashMap<ShapeKey, Vec<usize>>,
    my_vertex_index: HashMap<ShapeKey, i32>,
    my_generator: Option<Generator>,
}

impl ThruSections {
    pub fn new(is_solid: bool, ruled: bool, pres3d: f64) -> Self {
        Self {
            my_wires: Vec::new(),
            my_input_wires: Vec::new(),
            my_section_loops: Vec::new(),
            my_first_wire: Wire::default(),
            my_last_wire: Wire::default(),
            my_is_solid: is_solid,
            my_is_ruled: ruled,
            my_w_check: true,
            my_mutable_input: true,
            my_pres3d: pres3d,
            my_first: Shape::default(),
            my_last: Shape::default(),
            my_shape: Shape::default(),
            my_done: false,
            my_edge_face: HashMap::new(),
            my_param_type: ParametrizationType::ChordLength,
            my_deg_max: 8,
            my_continuity: GeomShape::C2,
            my_crit_weights: [0.4, 0.2, 0.4],
            my_use_smoothing: false,
            my_status: ThruSectionErrorStatus::NotDone,
            my_nb_edges_in_section: 0,
            my_d_egen1: false,
            my_d_egen2: false,
            my_edge_new_indices: HashMap::new(),
            my_vertex_index: HashMap::new(),
            my_generator: None,
        }
    }

    pub fn init(&mut self, is_solid: bool, ruled: bool, pres3d: f64) {
        self.my_is_solid = is_solid;
        self.my_is_ruled = ruled;
        self.my_pres3d = pres3d;
        self.my_w_check = true;
        self.my_mutable_input = true;
        self.my_param_type = ParametrizationType::ChordLength;
        self.my_deg_max = 6; // faithful OCCT quirk: 8 in ctor, 6 in Init
        self.my_continuity = GeomShape::C2;
        self.my_crit_weights = [0.4, 0.2, 0.4];
        self.my_use_smoothing = false;
        self.my_status = ThruSectionErrorStatus::NotDone;
    }

    pub fn add_wire(&mut self, wire: &Wire) {
        self.my_wires.push(wire.clone());
        self.my_input_wires.push(wire.clone());
    }

    /// Add a section defined by multiple closed loops (one outer loop and one or more hole loops,
    /// in any order). All sections added this way must have the same number of loops.
    pub fn add_section_wires(&mut self, wires: &[Wire]) {
        if wires.len() == 1 && self.my_section_loops.is_empty() {
            self.add_wire(&wires[0]);
        } else {
            self.my_section_loops.push(wires.to_vec());
        }
    }

    pub fn add_vertex(&mut self, a_vertex: &Vertex) -> Result<()> {
        let bb = Builder;
        let deg_edge = bb.make_edge_empty();
        let vf = a_vertex.oriented(Orientation::Forward);
        let vr = a_vertex.oriented(Orientation::Reversed);
        bb.add(deg_edge.as_shape(), vf.as_shape())?;
        bb.add(deg_edge.as_shape(), vr.as_shape())?;
        bb.degenerated(&deg_edge, true)?;

        let deg_wire = bb.make_wire();
        bb.add(deg_wire.as_shape(), deg_edge.as_shape())?;
        deg_wire.as_shape().set_closed(true);
        self.my_wires.push(deg_wire.clone());
        self.my_input_wires.push(deg_wire);
        Ok(())
    }

    pub fn check_compatibility(&mut self, check: bool) {
        self.my_w_check = check;
    }

    pub fn set_par_type(&mut self, par_type: ParametrizationType) {
        self.my_param_type = par_type;
    }

    pub fn par_type(&self) -> ParametrizationType {
        self.my_param_type
    }

    pub fn set_continuity(&mut self, cont: GeomShape) {
        self.my_continuity = cont;
    }

    pub fn continuity(&self) -> GeomShape {
        self.my_continuity
    }

    pub fn set_criterium_weight(&mut self, w1: f64, w2: f64, w3: f64) {
        if w1 < 0.0 || w2 < 0.0 || w3 < 0.0 {
            self.my_status = ThruSectionErrorStatus::Failed;
            return;
        }
        self.my_crit_weights = [w1, w2, w3];
    }

    pub fn criterium_weight(&self) -> (f64, f64, f64) {
        (
            self.my_crit_weights[0],
            self.my_crit_weights[1],
            self.my_crit_weights[2],
        )
    }

    pub fn set_max_degree(&mut self, max_deg: i32) {
        self.my_deg_max = max_deg;
    }

    pub fn max_degree(&self) -> i32 {
        self.my_deg_max
    }

    pub fn set_smoothing(&mut self, use_var: bool) {
        self.my_use_smoothing = use_var;
    }

    pub fn use_smoothing(&self) -> bool {
        self.my_use_smoothing
    }

    pub fn set_mutable_input(&mut self, is_mutable: bool) {
        self.my_mutable_input = is_mutable;
    }

    pub fn is_mutable_input(&self) -> bool {
        self.my_mutable_input
    }

    pub fn get_status(&self) -> ThruSectionErrorStatus {
        self.my_status
    }

    pub fn is_done(&self) -> bool {
        self.my_done
    }

    pub fn shape(&self) -> &Shape {
        &self.my_shape
    }

    pub fn first_shape(&self) -> &Shape {
        &self.my_first
    }

    pub fn last_shape(&self) -> &Shape {
        &self.my_last
    }

    pub fn generated_face(&self, edge: &Shape) -> Shape {
        self.my_edge_face
            .get(&shape_key(edge))
            .cloned()
            .unwrap_or_default()
    }

    pub fn build(&mut self) -> Result<()> {
        self.my_status = ThruSectionErrorStatus::Done;
        self.my_done = false;
        self.my_generator = None;
        self.my_edge_face.clear();
        self.my_edge_new_indices.clear();
        self.my_vertex_index.clear();
        self.my_first = Shape::default();
        self.my_last = Shape::default();
        self.my_first_wire = Wire::default();
        self.my_last_wire = Wire::default();

        if !self.my_section_loops.is_empty() {
            return self.build_multi_loop();
        }

        // Finite-range + endpoints check
        for sec in &self.my_wires {
            let mut explo = Explorer::new(sec.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
            while explo.more() {
                if let Ok(e) = topods::edge(explo.current()) {
                    if !tool::degenerated(&e) {
                        let (a_first, a_last) = tool::range(&e);
                        let (vf, vl) = top_exp::vertices(&e, false);
                        if vf.as_shape().is_null()
                            || vl.as_shape().is_null()
                            || !a_first.is_finite()
                            || !a_last.is_finite()
                            || is_infinite(a_first)
                            || is_infinite(a_last)
                        {
                            self.my_status = ThruSectionErrorStatus::ProfilesInconsistent;
                            self.my_done = false;
                            return Ok(());
                        }
                    }
                }
                explo.next();
            }
        }

        // Check punctual sections configuration
        let n_wires = self.my_wires.len();
        if n_wires >= 3 {
            for w in &self.my_wires[1..n_wires - 1] {
                let mut wdeg = true;
                let mut explo = Explorer::new(w.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
                while explo.more() {
                    if let Ok(e) = topods::edge(explo.current()) {
                        wdeg = wdeg && tool::degenerated(&e);
                    }
                    explo.next();
                }
                if wdeg {
                    self.my_status = ThruSectionErrorStatus::WrongUsage;
                    return Ok(());
                }
            }
        }
        if n_wires <= 2 {
            let mut wdeg = true;
            for w in &self.my_wires {
                let mut explo = Explorer::new(w.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
                while explo.more() {
                    if let Ok(e) = topods::edge(explo.current()) {
                        wdeg = wdeg && tool::degenerated(&e);
                    }
                    explo.next();
                }
            }
            if wdeg {
                self.my_status = ThruSectionErrorStatus::WrongUsage;
                return Ok(());
            }
        }

        // Reject coplanar or non-monotonic parallel planar sections when building a solid.
        if self.my_is_solid && n_wires >= 2 {
            let mut section_planes: Vec<(occt_gp::Pnt, occt_gp::Dir)> = Vec::with_capacity(n_wires);
            let mut all_planar = true;
            for w in &self.my_wires {
                let mut pts: Vec<occt_gp::Pnt> = Vec::new();
                let mut ex = Explorer::new(w.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
                while ex.more() {
                    if let Ok(e) = topods::edge(ex.current()) {
                        if let (Some(c), cloc, t0, t1) = tool::curve(&e) {
                            let loc = cloc.transformation();
                            for k in 0..4 {
                                let t = t0 + (t1 - t0) * (k as f64 / 4.0);
                                if let Ok(p) = occt_geom::GeomCurve::d0(c.as_ref(), t) {
                                    pts.push(p.transformed(loc));
                                }
                            }
                        }
                    }
                    ex.next();
                }
                if pts.len() < 3 {
                    all_planar = false;
                    break;
                }
                // Mean point + Newell normal of sampled wire points
                let mut cx = 0.0;
                let mut cy = 0.0;
                let mut cz = 0.0;
                for p in &pts {
                    cx += p.x();
                    cy += p.y();
                    cz += p.z();
                }
                let inv = 1.0 / pts.len() as f64;
                let centroid = occt_gp::Pnt::new(cx * inv, cy * inv, cz * inv);
                let mut nx = 0.0;
                let mut ny = 0.0;
                let mut nz = 0.0;
                for i in 0..pts.len() {
                    let a = pts[i];
                    let b = pts[(i + 1) % pts.len()];
                    nx += (a.y() - b.y()) * (a.z() + b.z());
                    ny += (a.z() - b.z()) * (a.x() + b.x());
                    nz += (a.x() - b.x()) * (a.y() + b.y());
                }
                let Ok(ndir) = occt_gp::Dir::new(nx, ny, nz) else {
                    all_planar = false;
                    break;
                };
                let nvec = occt_gp::Vec3::from_dir(&ndir);
                let flat = pts.iter().all(|p| {
                    occt_gp::Vec3::from_points(&centroid, p).dot(&nvec).abs() <= self.my_pres3d.max(1e-6)
                });
                if !flat {
                    all_planar = false;
                    break;
                }
                section_planes.push((centroid, ndir));
            }
            if all_planar && section_planes.len() == n_wires {
                let ref_dir = section_planes[0].1;
                let parallel = section_planes[1..]
                    .iter()
                    .all(|(_, d)| ref_dir.is_parallel(d, 1e-6));
                if parallel {
                    let ref_v = occt_gp::Vec3::from_dir(&ref_dir);
                    let ref_p = section_planes[0].0;
                    let hs: Vec<f64> = section_planes
                        .iter()
                        .map(|(p, _)| occt_gp::Vec3::from_points(&ref_p, p).dot(&ref_v))
                        .collect();
                    let d0 = hs[1] - hs[0];
                    if d0.abs() <= self.my_pres3d.max(1e-7) {
                        self.my_status = ThruSectionErrorStatus::ProfilesInconsistent;
                        return Ok(());
                    }
                    let sign = d0.signum();
                    for w in hs.windows(2) {
                        if (w[1] - w[0]) * sign <= self.my_pres3d.max(1e-7) {
                            self.my_status = ThruSectionErrorStatus::ProfilesInconsistent;
                            return Ok(());
                        }
                    }
                }
            }
        }

        self.my_nb_edges_in_section = 0;
        self.my_d_egen1 = false;
        self.my_d_egen2 = false;

        if self.my_w_check {
            let mut georges = CompatibleWires::from_sections(&self.my_wires);
            georges.perform(true)?;
            if !georges.is_done() {
                self.my_status = georges.get_status();
                self.my_done = false;
                return Ok(());
            }
            let working_sections: Vec<Wire> = georges.shapes().to_vec();
            self.my_d_egen1 = georges.is_degenerated_first_section();
            self.my_d_egen2 = georges.is_degenerated_last_section();
            let ind_first_sec = if self.my_d_egen1 { 1 } else { 0 };
            if let Some(ws) = working_sections.get(ind_first_sec) {
                self.my_nb_edges_in_section += ws.as_shape().nb_children();
            }
            for (ii, orig_w) in self.my_wires.iter().enumerate() {
                let mut itw = TIterator::of(orig_w.as_shape());
                while itw.more() {
                    if let Ok(an_edge) = topods::edge(itw.value()) {
                        let (vf, vl) = top_exp::vertices(&an_edge, false);
                        let new_edges = georges.generated_shapes(&an_edge);
                        let mut i_list = Vec::new();
                        let nb_new = new_edges.len();
                        let ws = &working_sections[ii];
                        for (kk, ne_s) in new_edges.iter().enumerate() {
                            if let Ok(a_new_edge) = topods::edge(ne_s) {
                                let mut inde = 1usize;
                                let mut a_sign = 1_i32;
                                if let Ok(mut wexp) = WireExplorer::new(ws) {
                                    while wexp.more() {
                                        let we = wexp.current();
                                        if we.as_shape().is_same(a_new_edge.as_shape()) {
                                            a_sign = if we.as_shape().orientation()
                                                == Orientation::Forward
                                            {
                                                1
                                            } else {
                                                -1
                                            };
                                            break;
                                        }
                                        inde += 1;
                                        let _ = wexp.next();
                                    }
                                }
                                i_list.push(inde);
                                if kk == 0 || kk + 1 == nb_new {
                                    let (nvf, nvl) = top_exp::vertices(&a_new_edge, false);
                                    if nvf.as_shape().is_same(vf.as_shape()) {
                                        self.my_vertex_index
                                            .entry(shape_key(vf.as_shape()))
                                            .or_insert(a_sign * inde as i32);
                                    }
                                    if nvl.as_shape().is_same(vl.as_shape()) {
                                        self.my_vertex_index
                                            .entry(shape_key(vl.as_shape()))
                                            .or_insert(a_sign * -(inde as i32));
                                    }
                                }
                            }
                        }
                        self.my_edge_new_indices
                            .insert(shape_key(an_edge.as_shape()), i_list);
                    }
                    itw.next();
                }
            }
            self.my_wires = working_sections;
        } else {
            for (ii, w) in self.my_wires.iter().enumerate() {
                let mut explo = Explorer::new(w.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
                let mut inde = 0usize;
                let mut last_edge = Edge::default();
                while explo.more() {
                    inde += 1;
                    if let Ok(an_edge) = topods::edge(explo.current()) {
                        self.my_edge_new_indices
                            .insert(shape_key(an_edge.as_shape()), vec![inde]);
                        let (v1, v2) = top_exp::vertices(&an_edge, false);
                        self.my_vertex_index
                            .entry(shape_key(v1.as_shape()))
                            .or_insert(inde as i32);
                        self.my_vertex_index
                            .entry(shape_key(v2.as_shape()))
                            .or_insert(-(inde as i32));
                        last_edge = an_edge;
                    }
                    explo.next();
                }
                if inde > self.my_nb_edges_in_section {
                    self.my_nb_edges_in_section = inde;
                }
                if inde == 1 && !last_edge.as_shape().is_null() && tool::degenerated(&last_edge) {
                    if ii == 0 {
                        self.my_d_egen1 = true;
                    } else {
                        self.my_d_egen2 = true;
                    }
                }
            }
        }

        let res = if self.my_wires.len() == 2 || self.my_is_ruled {
            self.create_ruled()
        } else {
            self.create_smoothed()
        };
        if res.is_err() {
            self.my_done = false;
            return res;
        }
        if self.my_status != ThruSectionErrorStatus::Done {
            self.my_done = false;
            return Ok(());
        }
        let _ = encode_regularity(&self.my_shape, 1.0e-2);
        Ok(())
    }

    fn create_ruled(&mut self) -> Result<()> {
        let nb_sects = self.my_wires.len();
        let mut generator = Generator::new();
        generator.set_mutable_input(self.my_mutable_input);
        for w in &self.my_wires {
            generator.add_wire(w);
        }
        generator.perform()?;
        let a_status = generator.get_status();
        if a_status != ThruSectionErrorStatus::Done {
            self.my_status = a_status;
            return Ok(());
        }
        let shell = generator.shell().clone();
        if self.my_is_solid {
            let v_closed = self.my_wires[0]
                .as_shape()
                .is_same(self.my_wires[nb_sects - 1].as_shape());
            if v_closed {
                self.my_shape = orient_closed_solid_shell(shell.as_shape())?;
            } else {
                let w1_s = generator.result_shape(self.my_wires[0].as_shape());
                let w2_s = generator.result_shape(self.my_wires[nb_sects - 1].as_shape());
                let wire1 = topods::wire(&w1_s)?;
                let wire2 = topods::wire(&w2_s)?;
                let (solid, f1, f2) = make_solid_from_shell(&shell, &wire1, &wire2, self.my_pres3d)?;
                self.my_shape = solid;
                self.my_first = f1.into_shape();
                self.my_last = f2.into_shape();
            }
        } else {
            self.my_shape = shell.as_shape().clone();
        }
        self.my_done = true;

        // History
        let mut ef_map = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(
            shell.as_shape(),
            ShapeEnum::Edge,
            ShapeEnum::Face,
            &mut ef_map,
        );
        let mut vf_map = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(
            shell.as_shape(),
            ShapeEnum::Vertex,
            ShapeEnum::Face,
            &mut vf_map,
        );
        for i in 0..nb_sects - 1 {
            let mut exp1 = WireExplorer::new(&self.my_wires[i])?;
            let mut exp2 = WireExplorer::new(&self.my_wires[i + 1])?;
            while exp1.more() && exp2.more() {
                let e1 = exp1.current().clone();
                let e2 = exp2.current().clone();
                let degen1 = tool::degenerated(&e1);
                let degen2 = tool::degenerated(&e2);
                let mut faces2 = Vec::new();
                if degen2 {
                    let (vf2, _) = top_exp::vertices(&e2, false);
                    let vd = generator.result_shape(vf2.as_shape());
                    let idx = vf_map.find_index(&vd);
                    if idx > 0 {
                        for f in vf_map.find_from_index(idx) {
                            faces2.push(shape_key(f));
                        }
                    }
                } else {
                    let r2 = generator.result_shape(e2.as_shape());
                    let idx = ef_map.find_index(&r2);
                    if idx > 0 {
                        for f in ef_map.find_from_index(idx) {
                            faces2.push(shape_key(f));
                        }
                    }
                }
                if degen1 {
                    let (vf1, _) = top_exp::vertices(&e1, false);
                    let vd = generator.result_shape(vf1.as_shape());
                    let idx = vf_map.find_index(&vd);
                    if idx > 0 {
                        for f in vf_map.find_from_index(idx) {
                            if faces2.contains(&shape_key(f)) {
                                self.my_edge_face
                                    .insert(shape_key(e1.as_shape()), f.clone());
                                break;
                            }
                        }
                    }
                } else {
                    let r1 = generator.result_shape(e1.as_shape());
                    let idx = ef_map.find_index(&r1);
                    if idx > 0 {
                        for f in ef_map.find_from_index(idx) {
                            if faces2.contains(&shape_key(f)) {
                                self.my_edge_face
                                    .insert(shape_key(e1.as_shape()), f.clone());
                                break;
                            }
                        }
                    }
                }
                if !degen1 {
                    let _ = exp1.next();
                }
                if !degen2 {
                    let _ = exp2.next();
                }
            }
        }
        self.my_generator = Some(generator);
        Ok(())
    }

    fn create_smoothed(&mut self) -> Result<()> {
        let nb_sects = self.my_wires.len();
        let mut w1_point = true;
        {
            let mut exp = WireExplorer::new(&self.my_wires[0])?;
            while exp.more() {
                w1_point = w1_point && tool::degenerated(exp.current());
                let _ = exp.next();
            }
        }
        let mut w2_point = true;
        {
            let mut exp = WireExplorer::new(&self.my_wires[nb_sects - 1])?;
            while exp.more() {
                w2_point = w2_point && tool::degenerated(exp.current());
                let _ = exp.next();
            }
        }
        let v_closed = self.my_wires[0]
            .as_shape()
            .is_same(self.my_wires[nb_sects - 1].as_shape());

        let ref_wire = if !w1_point {
            &self.my_wires[0]
        } else {
            &self.my_wires[1]
        };
        let mut nb_edges = 0usize;
        {
            let mut exp = WireExplorer::new(ref_wire)?;
            while exp.more() {
                nb_edges += 1;
                let _ = exp.next();
            }
        }

        let mut u_closed = true;
        let mut shapes: Vec<Edge> = Vec::with_capacity(nb_sects * nb_edges);
        for (i, wire) in self.my_wires.iter().enumerate() {
            if !wire.as_shape().closed() {
                let (v1, v2) = top_exp::wire_vertices(wire);
                if v1.as_shape().is_null() || !v1.as_shape().is_same(v2.as_shape()) {
                    u_closed = false;
                }
            }
            let mut exp = WireExplorer::new(wire)?;
            if (i == 0 && w1_point) || (i + 1 == nb_sects && w2_point) {
                let de = exp.current().clone();
                for _ in 0..nb_edges {
                    shapes.push(de.clone());
                }
            } else {
                while exp.more() {
                    shapes.push(exp.current().clone());
                    let _ = exp.next();
                }
            }
        }

        let ts_opt = self.total_surf(&shapes, nb_sects, nb_edges, w1_point, w2_point, v_closed)?;
        let ts = match ts_opt {
            Some(s) => s,
            None => {
                self.my_status = ThruSectionErrorStatus::Failed;
                return Ok(());
            }
        };

        let bb = Builder;
        let shell = bb.make_shell();
        let new_w1 = bb.make_wire();
        let new_w2 = bb.make_wire();
        let mut v_couture = vec![Edge::default(); nb_edges];
        let mut couture = Edge::default();
        let mut edge4_prev = Edge::default();

        for i in 0..nb_edges {
            let mut surface = ts.clone();
            let ui1 = precise_u_par(i as f64, &surface);
            let ui2 = precise_u_par((i + 1) as f64, &surface);
            let v0 = surface.v_knot(surface.first_v_knot_index())?;
            let v1 = surface.v_knot(surface.last_v_knot_index())?;
            surface.segment(ui1, ui2, v0, v1, p_confusion(), p_confusion())?;
            let h_surf: HSurface = Arc::new(Surface::BSpline(surface.clone()));

            let e_first = &shapes[i];
            let (mut v1f, mut v1l) = top_exp::vertices(e_first, false);
            if e_first.as_shape().orientation() == Orientation::Reversed {
                std::mem::swap(&mut v1f, &mut v1l);
            }
            let first_edge = e_first.as_shape().clone();

            let e_last = &shapes[(nb_sects - 1) * nb_edges + i];
            let (mut v2f, mut v2l) = top_exp::vertices(e_last, false);
            if e_last.as_shape().orientation() == Orientation::Reversed {
                std::mem::swap(&mut v2f, &mut v2l);
            }

            let face = bb.make_face(Some(h_surf.clone()), confusion());
            let w = bb.make_wire();
            let (f1, l1, f2, l2) = surface.bounds();

            // edge 1
            let edge1 = if w1_point {
                shapes[0].empty_copied().oriented(Orientation::Forward)
            } else {
                let c: HCurve = Arc::new(surface.v_iso_check(f2, true)?);
                bb.make_edge(Some(c), confusion())
            };
            bb.add(edge1.as_shape(), v1f.oriented(Orientation::Forward).as_shape())?;
            bb.add(edge1.as_shape(), v1l.oriented(Orientation::Reversed).as_shape())?;
            bb.range(&edge1, f1, l1, false)?;
            if v_closed {
                v_couture[i] = edge1.clone();
            }

            // edge 2
            let mut edge2 = if v_closed {
                v_couture[i].clone()
            } else {
                let e2 = if w2_point {
                    shapes[nb_sects * nb_edges - 1]
                        .empty_copied()
                        .oriented(Orientation::Forward)
                } else {
                    let c: HCurve = Arc::new(surface.v_iso_check(l2, true)?);
                    bb.make_edge(Some(c), confusion())
                };
                bb.add(e2.as_shape(), v2f.oriented(Orientation::Forward).as_shape())?;
                bb.add(e2.as_shape(), v2l.oriented(Orientation::Reversed).as_shape())?;
                bb.range(&e2, f1, l1, false)?;
                e2
            };
            edge2 = edge2.reversed();

            // edge 3
            let mut edge3 = if i == 0 {
                let c: HCurve = Arc::new(surface.u_iso_check(f1, true)?);
                let e3 = bb.make_edge(Some(c), confusion());
                bb.add(e3.as_shape(), v1f.oriented(Orientation::Forward).as_shape())?;
                bb.add(e3.as_shape(), v2f.oriented(Orientation::Reversed).as_shape())?;
                bb.range(&e3, f2, l2, false)?;
                if u_closed {
                    couture = e3.clone();
                }
                e3
            } else {
                edge4_prev.clone()
            };
            edge3 = edge3.reversed();

            // edge 4
            let edge4 = if u_closed && i + 1 == nb_edges {
                couture.clone()
            } else {
                let c: HCurve = Arc::new(surface.u_iso_check(l1, true)?);
                let e4 = bb.make_edge(Some(c), confusion());
                bb.add(e4.as_shape(), v1l.oriented(Orientation::Forward).as_shape())?;
                bb.add(e4.as_shape(), v2l.oriented(Orientation::Reversed).as_shape())?;
                bb.range(&e4, f2, l2, false)?;
                e4
            };
            edge4_prev = edge4.clone();

            bb.add(w.as_shape(), edge1.as_shape())?;
            bb.add(w.as_shape(), edge4.as_shape())?;
            bb.add(w.as_shape(), edge2.as_shape())?;
            bb.add(w.as_shape(), edge3.as_shape())?;

            // PCurves
            let dx = Dir2d::new(1.0, 0.0)?;
            let dy = Dir2d::new(0.0, 1.0)?;
            if v_closed {
                let pc1: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, f2), dx)));
                let pc2: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, l2), dx)));
                bb.update_edge_pcurves_face(&edge1, Some(pc1), Some(pc2), &face, confusion())?;
                bb.range_face(&edge1, &face, f1, l1)?;
            } else {
                let pc1: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, f2), dx)));
                let pc2: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, l2), dx)));
                bb.update_edge_pcurve_face(&edge1, Some(pc1), &face, confusion())?;
                bb.range_face(&edge1, &face, f1, l1)?;
                bb.update_edge_pcurve_face(&edge2, Some(pc2), &face, confusion())?;
                bb.range_face(&edge2, &face, f1, l1)?;
            }
            if u_closed && nb_edges == 1 {
                let pc3: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(l1, 0.0), dy)));
                let pc4: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(f1, 0.0), dy)));
                bb.update_edge_pcurves_face(&edge3, Some(pc3), Some(pc4), &face, confusion())?;
                bb.range_face(&edge3, &face, f2, l2)?;
            } else {
                let pc3: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(f1, 0.0), dy)));
                let pc4: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(l1, 0.0), dy)));
                bb.update_edge_pcurve_face(&edge3, Some(pc3), &face, confusion())?;
                bb.range_face(&edge3, &face, f2, l2)?;
                bb.update_edge_pcurve_face(&edge4, Some(pc4), &face, confusion())?;
                bb.range_face(&edge4, &face, f2, l2)?;
            }
            bb.add(face.as_shape(), w.as_shape())?;
            bb.add(shell.as_shape(), face.as_shape())?;

            bb.add(new_w1.as_shape(), edge1.reversed().as_shape())?;
            bb.add(new_w2.as_shape(), edge2.reversed().as_shape())?;
            self.my_edge_face
                .insert(shape_key(&first_edge), face.into_shape());
        }

        if u_closed && w1_point && w2_point {
            shell.as_shape().set_closed(true);
        }

        if self.my_is_solid {
            if v_closed {
                self.my_shape = orient_closed_solid_shell(shell.as_shape())?;
            } else {
                let (solid, f1, f2) =
                    make_solid_from_shell(&shell, &new_w1, &new_w2, self.my_pres3d)?;
                self.my_shape = solid;
                self.my_first = f1.into_shape();
                self.my_last = f2.into_shape();
            }
        } else {
            self.my_shape = shell.into_shape();
            self.my_first_wire = new_w1;
            self.my_last_wire = new_w2;
        }
        self.my_done = true;

        // SameParameter pass
        let mut vertex_tol_map: IndexedDataMapOfShape<f64> = IndexedDataMapOfShape::new();
        let mut explo = Explorer::new(&self.my_shape, ShapeEnum::Edge, ShapeEnum::Shape);
        while explo.more() {
            let cur_edge = topods::edge(explo.current())?;
            bb.same_range(&cur_edge, false)?;
            bb.same_parameter(&cur_edge, false)?;
            let tol = tool::tolerance_edge(&cur_edge);
            if self.my_mutable_input {
                same_parameter_edge(&cur_edge, tol)?;
            } else {
                let (_, new_tol) = same_parameter_edge_ext(&cur_edge, tol, true)?;
                if new_tol > 0.0 {
                    let (v1, v2) = top_exp::vertices(&cur_edge, false);
                    for v in [v1, v2].iter().filter(|v| !v.is_null()) {
                        let at = vertex_tol_map.add(v.as_shape(), new_tol);
                        let most = vertex_tol_map.change_from_index(at);
                        *most = most.max(new_tol);
                    }
                }
            }
            explo.next();
        }

        if !self.my_mutable_input && !vertex_tol_map.is_empty() {
            let mut reshaper = ReShape::new();
            for i in 1..=vertex_tol_map.extent() {
                let v = topods::vertex(vertex_tol_map.find_key(i))?;
                let new_tol = *vertex_tol_map.find_from_index(i);
                if tool::tolerance_vertex(&v) < new_tol {
                    let nv = v.empty_copied();
                    bb.update_vertex_tol(&nv, new_tol)?;
                    reshaper.replace(v.as_shape(), nv.as_shape());
                }
            }
            if let Ok(s) = reshaper.apply(&self.my_shape, ShapeEnum::Shape) {
                self.my_shape = s;
            }
        }
        Ok(())
    }

    fn total_surf(
        &self,
        shapes: &[Edge],
        nb_sects: usize,
        nb_edges: usize,
        w1_point: bool,
        w2_point: bool,
        v_closed: bool,
    ) -> Result<Option<BSplineSurface>> {
        let mut jdeb = 1usize;
        let mut jfin = nb_sects;
        let mut section = GeomFillSectionGenerator::new();
        let mut bs1: Option<BSplineCurve> = None;

        if w1_point {
            jdeb += 1;
            let (vl, vf) = top_exp::vertices(&shapes[0], false);
            let pts = vec![tool::pnt(&vf), tool::pnt(&vl)];
            let bs_pt = BSplineCurve::new(pts, vec![0.0, 1.0], vec![2, 2], 1, false)?;
            section.add_curve(&Arc::new(Curve::BSpline(bs_pt)))?;
        }
        if w2_point {
            jfin -= 1;
        }

        for j in jdeb..=jfin {
            if j == jfin && v_closed {
                if let Some(ref b1) = bs1 {
                    section.add_curve(&Arc::new(Curve::BSpline(b1.clone())))?;
                }
            } else {
                let first_e = &shapes[(j - 1) * nb_edges];
                let curv_bs = edge_to_bspline(first_e)?;
                let mut comp = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
                let _ = comp.add(&Curve::BSpline(curv_bs), confusion(), true, false, 1)?;
                for i in 1..nb_edges {
                    let next_e = &shapes[(j - 1) * nb_edges + i];
                    let (vf, vl) = top_exp::vertices(next_e, false);
                    let tol_v = confusion()
                        .max(tool::tolerance_vertex(&vf))
                        .max(tool::tolerance_vertex(&vl))
                        .min(1.0e-3);
                    let c_bs = edge_to_bspline(next_e)?;
                    let _ = comp.add(&Curve::BSpline(c_bs), tol_v, true, false, 1)?;
                }
                let bs = comp
                    .bspline_curve()
                    .cloned()
                    .ok_or(Error::Failure("ThruSections: CompCurveToBSplineCurve failed"))?;
                section.add_curve(&Arc::new(Curve::BSpline(bs.clone())))?;
                if j == jdeb && v_closed {
                    bs1 = Some(bs);
                }
            }
        }

        if w2_point {
            let (vl, vf) = top_exp::vertices(&shapes[nb_sects * nb_edges - 1], false);
            let pts = vec![tool::pnt(&vf), tool::pnt(&vl)];
            let bs_pt = BSplineCurve::new(pts, vec![0.0, 1.0], vec![2, 2], 1, false)?;
            section.add_curve(&Arc::new(Curve::BSpline(bs_pt)))?;
        }

        section.perform(p_confusion())?;
        let line = GeomFillLine::new(nb_sects as i32);
        let nb_it = if self.my_pres3d <= 1.0e-3 { 0 } else { 3 };
        let degmin = 2;
        let degmax = self.my_deg_max.max(degmin);
        let mut an_approx =
            AppSurf::with_params(degmin, degmax, self.my_pres3d, self.my_pres3d, nb_it, false);
        an_approx.set_continuity(self.my_continuity);
        if self.my_use_smoothing {
            an_approx.set_criterium_weight(
                self.my_crit_weights[0],
                self.my_crit_weights[1],
                self.my_crit_weights[2],
            )?;
            an_approx.perform_smoothing(&line, &section)?;
        } else {
            an_approx.set_par_type(self.my_param_type);
            an_approx.perform(&line, &section, true)?;
        }

        if an_approx.is_done() {
            let (udeg, vdeg, _nup, nvp, _nuk, _nvk) = an_approx.surf_shape()?;
            let surf = BSplineSurface::new_rational(
                an_approx.surf_poles(),
                an_approx.surf_weights(),
                nvp,
                an_approx.surf_u_knots(),
                an_approx.surf_v_knots(),
                an_approx.surf_u_mults(),
                an_approx.surf_v_mults(),
                udeg,
                vdeg,
                false,
                false,
            )?;
            Ok(Some(surf))
        } else {
            Ok(None)
        }
    }

    /// Build a lofted solid (or open shells) through sections that contain outer + hole loops.
    fn build_multi_loop(&mut self) -> Result<()> {
        let n_secs = self.my_section_loops.len();
        if n_secs < 2 {
            self.my_status = ThruSectionErrorStatus::NotDone;
            return Ok(());
        }
        let n_loops = self.my_section_loops[0].len();
        if n_loops < 2 || self.my_section_loops.iter().any(|s| s.len() != n_loops) {
            self.my_status = ThruSectionErrorStatus::ProfilesInconsistent;
            return Ok(());
        }

        // Helper: sample wire points in traversal order and compute 3D centroid + projected 2D signed area on a plane.
        let wire_stats = |w: &Wire, pl: &occt_geom::Plane| -> Result<(f64, Pnt)> {
            let ax = pl.position();
            let o = ax.location();
            let xd = ax.x_direction();
            let yd = ax.y_direction();
            let mut pts2: Vec<[f64; 2]> = Vec::new();
            let mut cx = 0.0;
            let mut cy = 0.0;
            let mut cz = 0.0;
            let mut exp = WireExplorer::new(w)?;
            while exp.more() {
                let e = exp.current();
                if !tool::degenerated(e) {
                    if let Ok((Some(c), f, l)) = tool::curve_transformed(e) {
                        let rev = e.as_shape().orientation() == Orientation::Reversed;
                        let ns = 16usize;
                        for k in 0..ns {
                            let s = k as f64 / ns as f64;
                            let t = if rev { l + (f - l) * s } else { f + (l - f) * s };
                            if let Ok(p) = occt_geom::GeomCurve::d0(c.as_ref(), t) {
                                cx += p.x();
                                cy += p.y();
                                cz += p.z();
                                let dx = p.x() - o.x();
                                let dy = p.y() - o.y();
                                let dz = p.z() - o.z();
                                pts2.push([
                                    dx * xd.x() + dy * xd.y() + dz * xd.z(),
                                    dx * yd.x() + dy * yd.y() + dz * yd.z(),
                                ]);
                            }
                        }
                    }
                }
                let _ = exp.next();
            }
            if pts2.is_empty() {
                return Ok((0.0, Pnt::new(0.0, 0.0, 0.0)));
            }
            let inv = 1.0 / pts2.len() as f64;
            let mut area2 = 0.0;
            for i in 0..pts2.len() {
                let a = pts2[i];
                let b = pts2[(i + 1) % pts2.len()];
                area2 += a[0] * b[1] - a[1] * b[0];
            }
            Ok((0.5 * area2, Pnt::new(cx * inv, cy * inv, cz * inv)))
        };

        // Classify outer vs hole loops in every section.
        let mut outer_wires: Vec<Wire> = Vec::with_capacity(n_secs);
        let mut section_holes: Vec<Vec<(Wire, Pnt)>> = Vec::with_capacity(n_secs);
        let mut ref_normal: Option<occt_gp::Vec3> = None;
        for sec in &self.my_section_loops {
            let pl = find_plane(sec[0].as_shape(), self.my_pres3d)?
                .ok_or(Error::Failure("ThruSections: non-planar multi-loop section"))?;
            if ref_normal.is_none() {
                ref_normal = Some(occt_gp::Vec3::from_dir(pl.position().direction()));
            }
            let mut stats: Vec<(usize, f64, Pnt)> = Vec::with_capacity(sec.len());
            for (idx, w) in sec.iter().enumerate() {
                let (a, c) = wire_stats(w, &pl)?;
                stats.push((idx, a, c));
            }
            let outer_idx = stats
                .iter()
                .max_by(|x, y| x.1.abs().total_cmp(&y.1.abs()))
                .map(|x| x.0)
                .unwrap_or(0);
            outer_wires.push(sec[outer_idx].clone());
            let mut holes = Vec::with_capacity(sec.len() - 1);
            for (idx, _, c) in stats {
                if idx != outer_idx {
                    holes.push((sec[idx].clone(), c));
                }
            }
            section_holes.push(holes);
        }

        // Pair holes across consecutive sections by projected distance perpendicular to the loft axis.
        let n_holes = n_loops - 1;
        let axis_n = ref_normal.unwrap_or_else(|| occt_gp::Vec3::new(0.0, 0.0, 1.0));
        let proj_sq_dist = |a: &Pnt, b: &Pnt| -> f64 {
            let d = occt_gp::Vec3::from_points(a, b);
            let axial = axis_n.multiplied(d.dot(&axis_n));
            d.subtracted(&axial).square_magnitude()
        };

        let mut hole_chains: Vec<Vec<Wire>> = (0..n_holes)
            .map(|h| {
                let mut v = Vec::with_capacity(n_secs);
                v.push(section_holes[0][h].0.clone());
                v
            })
            .collect();
        let mut prev_centers: Vec<Pnt> = section_holes[0].iter().map(|(_, c)| *c).collect();

        for sec_holes in &section_holes[1..] {
            // Find minimum-cost matching between prev_centers and sec_holes.
            let mut used = vec![false; n_holes];
            let mut best_perm = vec![0usize; n_holes];
            if n_holes <= 6 {
                fn search(
                    idx: usize,
                    cost: f64,
                    cur: &mut Vec<usize>,
                    used: &mut [bool],
                    best_cost: &mut f64,
                    best: &mut Vec<usize>,
                    dists: &[Vec<f64>],
                ) {
                    if cost >= *best_cost {
                        return;
                    }
                    if idx == dists.len() {
                        *best_cost = cost;
                        *best = cur.clone();
                        return;
                    }
                    for j in 0..dists.len() {
                        if !used[j] {
                            used[j] = true;
                            cur.push(j);
                            search(idx + 1, cost + dists[idx][j], cur, used, best_cost, best, dists);
                            cur.pop();
                            used[j] = false;
                        }
                    }
                }
                let dists: Vec<Vec<f64>> = (0..n_holes)
                    .map(|i| {
                        (0..n_holes)
                            .map(|j| proj_sq_dist(&prev_centers[i], &sec_holes[j].1))
                            .collect()
                    })
                    .collect();
                let mut best_cost = f64::INFINITY;
                let mut cur = Vec::with_capacity(n_holes);
                search(0, 0.0, &mut cur, &mut used, &mut best_cost, &mut best_perm, &dists);
            } else {
                for i in 0..n_holes {
                    let mut best_j = 0;
                    let mut best_d = f64::INFINITY;
                    for j in 0..n_holes {
                        if !used[j] {
                            let d = proj_sq_dist(&prev_centers[i], &sec_holes[j].1);
                            if d < best_d {
                                best_d = d;
                                best_j = j;
                            }
                        }
                    }
                    used[best_j] = true;
                    best_perm[i] = best_j;
                }
            }
            for i in 0..n_holes {
                let j = best_perm[i];
                hole_chains[i].push(sec_holes[j].0.clone());
                prev_centers[i] = sec_holes[j].1;
            }
        }

        // Helper to loft one chain of wires into an open shell + exact boundary wires.
        let loft_open = |wires: &[Wire]| -> Result<(Shell, Wire, Wire)> {
            let mut ts = ThruSections::new(false, self.my_is_ruled, self.my_pres3d);
            ts.my_w_check = self.my_w_check;
            ts.my_param_type = self.my_param_type;
            ts.my_deg_max = self.my_deg_max;
            ts.my_continuity = self.my_continuity;
            ts.my_use_smoothing = self.my_use_smoothing;
            for w in wires {
                ts.add_wire(w);
            }
            ts.build()?;
            if !ts.is_done() {
                return Err(Error::Failure("ThruSections: multi-loop shell loft failed"));
            }
            let sh = topods::shell(ts.shape())?;
            Ok((sh, ts.my_first_wire, ts.my_last_wire))
        };

        let (shell_out, w_out_1, w_out_2) = loft_open(&outer_wires)?;
        let mut hole_lofts: Vec<(Shell, Wire, Wire)> = Vec::with_capacity(n_holes);
        for chain in &hole_chains {
            hole_lofts.push(loft_open(chain)?);
        }

        let bb = Builder;
        if !self.my_is_solid {
            let comp = bb.make_compound();
            bb.add(comp.as_shape(), shell_out.as_shape())?;
            for (sh, _, _) in hole_lofts {
                bb.add(comp.as_shape(), sh.as_shape())?;
            }
            self.my_shape = comp.into_shape();
            self.my_done = true;
            return Ok(());
        }

        // Build holed planar cap face from outer wire + hole boundary wires.
        let make_holed_cap = |w_out: &Wire, w_holes: &[&Wire]| -> Result<Face> {
            let pl = find_plane(w_out.as_shape(), self.my_pres3d)?
                .ok_or(Error::Failure("ThruSections: non-planar cap section"))?;
            let h_pl: HSurface = Arc::new(Surface::Plane(pl.clone()));
            let mut mf = MakeFace::surface_wire(&h_pl, w_out, true)
                .map_err(|_| Error::Failure("ThruSections: MakeFace cap outer failed"))?;
            let f_outer = mf
                .face_result()
                .map_err(|_| Error::Failure("ThruSections: MakeFace cap outer not done"))?;
            let outer_wire_on_face = {
                let it = TIterator::of(f_outer.as_shape());
                Wire::from_shape_unchecked(it.value().clone())
            };
            let (outer_area, _) = wire_stats(&outer_wire_on_face, &pl)?;
            for wh in w_holes {
                let (h_area, _) = wire_stats(wh, &pl)?;
                let mut hw = (*wh).clone();
                if outer_area * h_area > 0.0 {
                    hw = Wire::from_shape_unchecked(hw.as_shape().reversed());
                }
                mf.add(&hw)
                    .map_err(|_| Error::Failure("ThruSections: MakeFace cap hole failed"))?;
            }
            let f = mf
                .face_result()
                .map_err(|_| Error::Failure("ThruSections: MakeFace cap not done"))?
                .clone();
            Ok(f)
        };

        let w_holes_1: Vec<&Wire> = hole_lofts.iter().map(|(_, w1, _)| w1).collect();
        let w_holes_2: Vec<&Wire> = hole_lofts.iter().map(|(_, _, w2)| w2).collect();
        let mut face1 = make_holed_cap(&w_out_1, &w_holes_1)?;
        let mut face2 = make_holed_cap(&w_out_2, &w_holes_2)?;
        if !is_same_oriented(&face1, &shell_out) {
            face1 = face1.reversed();
        }
        if !is_same_oriented(&face2, &shell_out) {
            face2 = face2.reversed();
        }

        // Assemble outer shell + consistently oriented hole shells + cap faces into one closed shell.
        let full_shell = bb.make_shell();
        let mut fex = Explorer::new(shell_out.as_shape(), ShapeEnum::Face, ShapeEnum::Shape);
        while fex.more() {
            bb.add(full_shell.as_shape(), fex.current())?;
            fex.next();
        }
        for (mut sh, w1, _) in hole_lofts {
            // Check orientation of this hole shell relative to face1 along its boundary wire w1.
            let mut needs_flip = false;
            let mut ef_map = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(sh.as_shape(), ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);
            let mut f1_edges = Explorer::new(face1.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
            while f1_edges.more() {
                let fe = f1_edges.current();
                let idx = ef_map.find_index(fe);
                if idx != 0 {
                    let adj_faces = ef_map.find_from_index(idx);
                    if let Some(af) = adj_faces.first() {
                        let mut aex = Explorer::new(af, ShapeEnum::Edge, ShapeEnum::Shape);
                        while aex.more() {
                            if aex.current().is_same(fe) {
                                needs_flip = aex.current().orientation() == fe.orientation();
                                break;
                            }
                            aex.next();
                        }
                    }
                    break;
                }
                f1_edges.next();
            }
            let _ = w1;
            if needs_flip {
                sh = Shell::from_shape_unchecked(sh.as_shape().reversed());
            }
            let mut hex = Explorer::new(sh.as_shape(), ShapeEnum::Face, ShapeEnum::Shape);
            while hex.more() {
                bb.add(full_shell.as_shape(), hex.current())?;
                hex.next();
            }
        }
        bb.add(full_shell.as_shape(), face1.as_shape())?;
        bb.add(full_shell.as_shape(), face2.as_shape())?;
        full_shell.as_shape().set_closed(true);

        let solid = orient_closed_solid_shell(full_shell.as_shape())?;
        self.my_shape = solid;
        self.my_first = face1.into_shape();
        self.my_last = face2.into_shape();
        self.my_done = true;
        Ok(())
    }

    /// Silence unused import lint if `BRepAdaptorSurface`/`CurveType` aren't needed later.
    #[allow(dead_code)]
    fn _unused_types(_: Option<BRepAdaptorSurface>, _: Option<CurveType>, _: Option<Pnt>) {}
}
