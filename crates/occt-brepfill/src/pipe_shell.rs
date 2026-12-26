//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBool/BRepFill/BRepFill_PipeShell.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Original copyright:
//! Copyright (c) 1998-1999 Matra Datavision
//! Copyright (c) 1999-2014 OPEN CASCADE SAS
//!
//! Guide-curve modes (`set_auxiliary_spine`) and Darboux mode (`set_spine_support`)
//! return `Err(Error::NotImplemented)` because `GeomFill_LocationGuide` and
//! `TrihedronLaw` for `GeomFill_Darboux` are not yet implemented in `occt-geomfill`.

use std::collections::{HashMap, HashSet};

use occt_bnd::brep_bnd_lib::add as bnd_add;
use occt_bnd::BndBox;
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder2::modifier::api::Transform as BRepTransform;
use occt_brepbuilder2::find_surface::make_face_wire;
use occt_brepbuilder2::modifier::api::Copy as BRepCopy;
use occt_geom::Shape as GeomShape;
use occt_geomfill::law::LawFunc;
use occt_geomfill::sweep::ApproxStyle;
use occt_geomfill::trihedron::{PipeError, TrihedronKind};
use occt_gp::{Ax2, Dir, Trsf};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::IndexedDataMapOfShapeListOfShape;
use occt_topo::topods::{self, Builder, Edge, Iterator as TIterator, Shape, Vertex, Wire};

use crate::compatible_wires::CompatibleWires;
use crate::enums::{TransitionStyle, TypeOfContact};
use crate::helpers::{orient_closed_solid_shell, shape_key, ShapeKey};
use crate::location_law::{LocationLaw, LocationLawKind};
use crate::section::Section;
use crate::section_law::{NSections, SectionLaw, ShapeLaw};
use crate::section_placement::SectionPlacement;
use crate::sweep::{RailMap, ShapeGrid, Sweep, TapeMap};
use crate::{Error, Result};

/// `ComputeSection` in `BRepFill_PipeShell.cxx`.
fn compute_section(w1: &Wire, w2: &Wire, p1: f64, p2: f64) -> Result<Wire> {
    let mut cw = CompatibleWires::from_sections(&[w1.clone(), w2.clone()]);
    cw.set_percent(0.1);
    cw.perform(true)?;
    if !cw.is_done() {
        return Err(Error::NotDone("Uncompatible wires"));
    }
    let shapes: Vec<Shape> = cw.shapes().iter().map(|w| w.as_shape().clone()).collect();
    let mut sl = NSections::with_params(&shapes, &[], &[0.0, 1.0], 0.0, 1.0, false)?;
    let us = p1 / (p1 + p2);
    let res = sl.d0(us)?;
    Ok(topods::wire(&res)?)
}

/// `PerformTransition` in `BRepFill_PipeShell.cxx`.
fn perform_transition(mode: TransitionStyle, loc: &mut LocationLaw, angmin: f64) -> Result<()> {
    loc.delete_transform();
    if mode == TransitionStyle::Modified {
        loc.transform_in_g0_law()?;
    } else {
        loc.transform_in_compatible_law(angmin)?;
    }
    Ok(())
}

/// `PerformPlan` in `BRepFill_PipeShell.cxx`.
fn perform_plan(s: &mut Shape) -> Result<bool> {
    let mut is_degen = true;
    let mut explo = Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Shape);
    while explo.more() {
        if let Ok(e) = topods::edge(explo.current()) {
            if !tool::degenerated(&e) {
                is_degen = false;
            }
        }
        explo.next();
    }
    if is_degen {
        *s = Shape::default();
        return Ok(true);
    }
    let w = topods::wire(s)?;
    let (_, face_opt) = make_face_wire(&w, true)?;
    if let Some(f) = face_opt {
        *s = f.into_shape();
        Ok(true)
    } else {
        Ok(false)
    }
}

/// `IsSameOriented` in `BRepFill_PipeShell.cxx`.
fn is_same_oriented(the_face: &Shape, the_shell: &Shape) -> bool {
    let mut ef_map = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(the_shell, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);

    let mut face_exp = Explorer::new(the_face, ShapeEnum::Edge, ShapeEnum::Shape);
    while face_exp.more() {
        let cur_edge = face_exp.current();
        let idx = ef_map.find_index(cur_edge);
        if idx == 0 {
            face_exp.next();
            continue;
        }
        let cur_ori = cur_edge.orientation();
        let adj_faces = ef_map.find_from_index(idx);
        if let Some(adj_face) = adj_faces.first() {
            let mut adj_exp = Explorer::new(adj_face, ShapeEnum::Edge, ShapeEnum::Shape);
            while adj_exp.more() {
                let adj_edge = adj_exp.current();
                if adj_edge.is_same(cur_edge) {
                    return cur_ori != adj_edge.orientation();
                }
                adj_exp.next();
            }
        }
        face_exp.next();
    }
    true
}

/// Reject a constant-binormal helical sweep whose consecutive turns collide (`2π·|rise| < axial profile extent`
/// when total sweep angle exceeds one full turn).
fn check_helical_turn_collision(spine: &Wire, sections: &[Section]) -> Result<()> {
    use occt_geom::geom2d::{Curve2d, GeomCurve2d};
    use occt_geom::{GeomCurve, Surface};
    use occt_gp::Vec3;
    use std::f64::consts::TAU;

    // Inspect spine for a single helical edge on a cylindrical surface with a linear 2D pcurve.
    let mut eex = Explorer::find(spine.as_shape(), ShapeEnum::Edge);
    let mut edges = Vec::new();
    while eex.more() {
        edges.push(Edge::from_shape_unchecked(eex.current().clone()));
        eex.next();
    }
    if edges.len() != 1 || sections.is_empty() {
        return Ok(());
    }
    let edge = &edges[0];
    let Some((Some(pc), Some(surf), loc, fpar, lpar)) = tool::curve_on_surface_index(edge, 1) else {
        return Ok(());
    };
    let Surface::Cylinder(cyl) = &*surf else {
        return Ok(());
    };
    let Curve2d::Line(_) = &*pc else {
        return Ok(());
    };
    let (Ok(uv0), Ok(uv1)) = (pc.value(fpar), pc.value(lpar)) else {
        return Ok(());
    };
    let d_phi = (uv1.x() - uv0.x()).abs();
    let d_z = (uv1.y() - uv0.y()).abs();
    if d_phi <= TAU + 1e-7 {
        return Ok(());
    }
    let pitch = TAU * (d_z / d_phi);
    let axis_dir = cyl.axis().direction().transformed(loc.transformation());
    let axis_vec = Vec3::from_dir(&axis_dir);

    // Measure the untransformed world-space section's axial extent along the cylinder axis.
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    let mut pex = Explorer::find(sections[0].original_shape(), ShapeEnum::Edge);
    while pex.more() {
        let pe = Edge::from_shape_unchecked(pex.current().clone());
        pex.next();
        if tool::degenerated(&pe) {
            continue;
        }
        if let Ok((Some(c), pf, pl)) = tool::curve_transformed(&pe) {
            for k in 0..=32 {
                let t = pf + (pl - pf) * (k as f64 / 32.0);
                if let Ok(p) = c.value(t) {
                    let z = p.x() * axis_vec.x() + p.y() * axis_vec.y() + p.z() * axis_vec.z();
                    z_min = z_min.min(z);
                    z_max = z_max.max(z);
                }
            }
        }
    }
    if z_min < z_max && (z_max - z_min) > pitch + 1e-6 {
        return Err(Error::Failure(
            "BRepFill_PipeShell: helical sweep turns collide",
        ));
    }
    Ok(())
}

/// `BuildBoundaries` in `BRepFill_PipeShell.cxx`.
fn build_boundaries(
    v_edges: &ShapeGrid,
    section: &dyn SectionLaw,
) -> Result<Option<(Shape, Shape)>> {
    let bb = Builder;
    let bottom_wire = bb.make_wire();
    let top_wire = bb.make_wire();
    let mut b_found_bottom = false;
    let mut b_found_top = false;
    let mut b_all_same = true;

    let nb_cols = v_edges.nb_cols();
    if nb_cols == 0 {
        return Ok(None);
    }
    for i in 1..=section.nb_law() {
        let bottom_edge = v_edges.get(i, 1);
        if !bottom_edge.is_null() && bottom_edge.shape_type() == ShapeEnum::Edge {
            bb.add(bottom_wire.as_shape(), bottom_edge)?;
            b_found_bottom = true;
        }
        let top_edge = v_edges.get(i, nb_cols);
        if !top_edge.is_null() && top_edge.shape_type() == ShapeEnum::Edge {
            bb.add(top_wire.as_shape(), top_edge)?;
            b_found_top = true;
        }
        if !bottom_edge.is_null() && !top_edge.is_null() && !bottom_edge.is_same(top_edge) {
            b_all_same = false;
        }
    }
    if section.is_u_closed() {
        bottom_wire.as_shape().set_closed(true);
        top_wire.as_shape().set_closed(true);
    }
    if !b_found_bottom && !b_found_top {
        return Ok(None);
    }
    let bottom = if b_found_bottom {
        bottom_wire.into_shape()
    } else {
        Shape::default()
    };
    let top = if b_all_same && b_found_bottom && b_found_top {
        bottom.clone()
    } else if b_found_top {
        top_wire.into_shape()
    } else {
        Shape::default()
    };
    Ok(Some((bottom, top)))
}

/// Port of OCCT 8.0.2 `BRepFill_PipeShell`.
pub struct PipeShell {
    my_spine: Wire,
    my_first: Shape,
    my_last: Shape,
    my_shape: Shape,
    my_seq: Vec<Section>,
    w_seq: Vec<Wire>,
    my_ind_of_sec: Vec<usize>,
    my_edge_new_edges: HashMap<ShapeKey, Vec<Edge>>,
    my_gen_map: HashMap<ShapeKey, Vec<Shape>>,
    my_tol3d: f64,
    my_bound_tol: f64,
    my_tol_angular: f64,
    my_tol_custom: bool,
    angmin: f64,
    angmax: f64,
    my_max_degree: i32,
    my_max_segments: i32,
    my_force_approx_c1: bool,
    my_law: Option<LawFunc>,
    my_location: Option<LocationLaw>,
    my_loc_kind: Option<LocationLawKind>,
    my_section: Option<Box<dyn SectionLaw>>,
    my_trihedron: TrihedronKind,
    my_transition: TransitionStyle,
    my_status: PipeError,
    my_error_on_surf: f64,
    my_is_build_history: bool,
}

impl PipeShell {
    pub fn new(spine: &Wire) -> Self {
        let s = spine.clone();
        if !s.as_shape().closed() {
            let (vf, vl) = top_exp::wire_vertices(&s);
            if !vf.is_null() && vf.as_shape().is_same(vl.as_shape()) {
                s.as_shape().set_closed(true);
            }
        }
        Self {
            my_spine: s,
            my_first: Shape::default(),
            my_last: Shape::default(),
            my_shape: Shape::default(),
            my_seq: Vec::new(),
            w_seq: Vec::new(),
            my_ind_of_sec: Vec::new(),
            my_edge_new_edges: HashMap::new(),
            my_gen_map: HashMap::new(),
            my_tol3d: 1.0e-4,
            my_bound_tol: 1.0e-4,
            my_tol_angular: 1.0e-2,
            my_tol_custom: false,
            angmin: 1.0e-2,
            angmax: 6.0,
            my_max_degree: 11,
            my_max_segments: 100,
            my_force_approx_c1: false,
            my_law: None,
            my_location: None,
            my_loc_kind: None,
            my_section: None,
            my_trihedron: TrihedronKind::CorrectedFrenet,
            my_transition: TransitionStyle::Modified,
            my_status: PipeError::PipeOk,
            my_error_on_surf: 0.0,
            my_is_build_history: true,
        }
    }

    /// Port of `BRepFill_PipeShell::Set(bool IsFrenet)`.
    ///
    /// Preserves OCCT quirk: `myTrihedron` is set to `Frenet` in both branches,
    /// while the `else` branch uses `CorrectedFrenet` as the trihedron law.
    pub fn set_frenet(&mut self, is_frenet: bool) -> Result<()> {
        let kind = if is_frenet {
            self.my_trihedron = TrihedronKind::Frenet;
            LocationLawKind::Frenet
        } else {
            self.my_trihedron = TrihedronKind::Frenet;
            LocationLawKind::CorrectedFrenet { with_trihedron: false }
        };
        self.my_location = Some(LocationLaw::edge_3d_law(&self.my_spine, &kind)?);
        self.my_loc_kind = Some(kind);
        self.my_section = None;
        Ok(())
    }

    pub fn set_discrete(&mut self) -> Result<()> {
        self.my_trihedron = TrihedronKind::DiscreteTrihedron;
        let kind = LocationLawKind::DiscreteTrihedron;
        self.my_location = Some(LocationLaw::edge_3d_law(&self.my_spine, &kind)?);
        self.my_loc_kind = Some(kind);
        self.my_section = None;
        Ok(())
    }

    pub fn set_fixed(&mut self, axe: &Ax2) -> Result<()> {
        self.my_trihedron = TrihedronKind::Fixed;
        let v1 = occt_gp::Vec3::from_xyz(axe.direction().xyz());
        let v2 = occt_gp::Vec3::from_xyz(axe.x_direction().xyz());
        let kind = LocationLawKind::Fixed(*axe);
        self.my_location = Some(LocationLaw::edge_3d_law(&self.my_spine, &kind)?);
        self.my_loc_kind = Some(kind);
        let _ = (v1, v2);
        self.my_section = None;
        Ok(())
    }

    pub fn set_constant_binormal(&mut self, binormal: &Dir) -> Result<()> {
        self.my_trihedron = TrihedronKind::ConstantNormal;
        let kind = LocationLawKind::ConstantBiNormal(*binormal);
        self.my_location = Some(LocationLaw::edge_3d_law(&self.my_spine, &kind)?);
        self.my_loc_kind = Some(kind);
        self.my_section = None;
        Ok(())
    }

    /// Use an exact continuous rotation-minimizing (Bishop) frame along the spine, with optional
    /// uniform twist `twist` (radians) evenly in arc length from start to end.
    pub fn set_rotation_minimizing_twist(&mut self, twist: f64) -> Result<()> {
        self.my_trihedron = TrihedronKind::CorrectedFrenet;
        let kind = LocationLawKind::RmfTwist(twist);
        self.my_location = Some(LocationLaw::edge_3d_law(&self.my_spine, &kind)?);
        self.my_loc_kind = Some(kind);
        if twist.abs() > std::f64::consts::PI {
            let needed = ((twist.abs() / std::f64::consts::PI).ceil() as i32 * 2).min(4096);
            if needed > self.my_max_segments {
                self.my_max_segments = needed;
            }
        }
        self.my_section = None;
        Ok(())
    }

    /// Creates a fresh `PipeShell` with the same spine, location law, tolerances, and approximation
    /// settings, ready to sweep an additional profile loop (e.g. a hole wire of a face profile).
    pub(crate) fn clone_config(&self) -> Result<Self> {
        let mut p = Self::new(&self.my_spine);
        p.my_tol3d = self.my_tol3d;
        p.my_bound_tol = self.my_bound_tol;
        p.my_tol_angular = self.my_tol_angular;
        p.my_tol_custom = self.my_tol_custom;
        p.angmin = self.angmin;
        p.angmax = self.angmax;
        p.my_max_degree = self.my_max_degree;
        p.my_max_segments = self.my_max_segments;
        p.my_force_approx_c1 = self.my_force_approx_c1;
        p.my_trihedron = self.my_trihedron;
        p.my_transition = self.my_transition;
        p.my_is_build_history = false;
        if let Some(ref kind) = self.my_loc_kind {
            p.my_location = Some(LocationLaw::edge_3d_law(&p.my_spine, kind)?);
            p.my_loc_kind = Some(kind.clone());
        }
        Ok(p)
    }

    pub(crate) fn make_solid_with_holes(&mut self, holes: &mut [PipeShell]) -> Result<bool> {
        if self.my_shape.is_null() {
            return Err(Error::NotDone("PipeShell is not built"));
        }
        if self.my_first.is_null() || self.my_last.is_null() {
            return Ok(false);
        }
        if !self.my_first.closed() || !self.my_last.closed() {
            return Ok(false);
        }
        let mut hole_first_wires = Vec::with_capacity(holes.len());
        let mut hole_last_wires = Vec::with_capacity(holes.len());
        for h in holes.iter() {
            if h.my_first.is_null() || h.my_last.is_null() || !h.my_first.closed() || !h.my_last.closed() {
                return Ok(false);
            }
            hole_first_wires.push(topods::wire(&h.my_first)?);
            hole_last_wires.push(topods::wire(&h.my_last)?);
        }
        let outer_first = topods::wire(&self.my_first)?;
        let outer_last = topods::wire(&self.my_last)?;
        let (_, first_base) = make_face_wire(&outer_first, true)?;
        let (_, last_base) = make_face_wire(&outer_last, true)?;
        let (Some(first_base), Some(last_base)) = (first_base, last_base) else {
            return Ok(false);
        };
        let (Some(first_surf), _) = tool::surface(&first_base) else {
            return Ok(false);
        };
        let (Some(last_surf), _) = tool::surface(&last_base) else {
            return Ok(false);
        };
        let mut first_face = occt_brepbuilder::MakeFace::planar_profile(
            &first_surf,
            &outer_first,
            &hole_first_wires,
        )?
        .into_shape();
        let mut last_face = occt_brepbuilder::MakeFace::planar_profile(
            &last_surf,
            &outer_last,
            &hole_last_wires,
        )?
        .into_shape();
        if !is_same_oriented(&first_face, &self.my_shape) {
            first_face = first_face.reversed();
        }
        if !is_same_oriented(&last_face, &self.my_shape) {
            last_face = last_face.reversed();
        }
        let bs = Builder;
        let combined = bs.make_shell().into_shape();
        let mut fex = Explorer::find(&self.my_shape, ShapeEnum::Face);
        while fex.more() {
            bs.add(&combined, fex.current())?;
            fex.next();
        }
        bs.add(&combined, &first_face)?;
        bs.add(&combined, &last_face)?;
        for h in holes.iter() {
            let rev = !is_same_oriented(&first_face, &h.my_shape);
            let mut hfex = Explorer::find(&h.my_shape, ShapeEnum::Face);
            while hfex.more() {
                let f = if rev {
                    hfex.current().reversed()
                } else {
                    hfex.current().clone()
                };
                bs.add(&combined, &f)?;
                hfex.next();
            }
        }
        combined.set_closed(true);
        self.my_first = first_face;
        self.my_last = last_face;
        self.my_shape = orient_closed_solid_shell(&combined)?;
        Ok(true)
    }

    pub fn set_spine_support(&mut self, spine_support: &Shape) -> Result<bool> {
        let _ = LocationLaw::edge_on_surf_law(&self.my_spine, spine_support)?;
        Ok(false)
    }

    pub fn set_auxiliary_spine(
        &mut self,
        auxiliary_spine: &Wire,
        curvilinear_equivalence: bool,
        keep_contact: TypeOfContact,
    ) -> Result<()> {
        let scale_contact = keep_contact == TypeOfContact::ContactOnBorder;
        self.my_trihedron = match (curvilinear_equivalence, keep_contact) {
            (true, TypeOfContact::NoContact) => TrihedronKind::GuideAC,
            (false, TypeOfContact::NoContact) => TrihedronKind::GuidePlan,
            (true, _) => TrihedronKind::GuideACWithContact,
            (false, _) => TrihedronKind::GuidePlanWithContact,
        };
        self.my_location = Some(LocationLaw::guide_law(
            &self.my_spine,
            auxiliary_spine,
            curvilinear_equivalence,
            scale_contact,
        )?);
        self.my_section = None;
        Ok(())
    }

    pub fn set_max_degree(&mut self, deg: i32) {
        self.my_max_degree = deg;
    }

    pub fn set_max_segments(&mut self, seg: i32) {
        self.my_max_segments = seg;
    }

    pub fn set_force_approx_c1(&mut self, force: bool) {
        self.my_force_approx_c1 = force;
    }

    pub fn set_build_history(&mut self, enable: bool) {
        self.my_is_build_history = enable;
    }

    pub fn add(&mut self, profile: &Shape, with_contact: bool, with_correction: bool) -> Result<()> {
        self.add_at(profile, &Vertex::default(), with_contact, with_correction)
    }

    pub fn add_at(
        &mut self,
        profile: &Shape,
        location: &Vertex,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.delete_profile(profile);
        let s = Section::new(profile, location, with_contact, with_correction)?;
        self.my_seq.push(s);
        self.my_section = None;
        Ok(())
    }

    pub fn set_law(
        &mut self,
        profile: &Shape,
        law: LawFunc,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.set_law_at(profile, law, &Vertex::default(), with_contact, with_correction)
    }

    pub fn set_law_at(
        &mut self,
        profile: &Shape,
        law: LawFunc,
        location: &Vertex,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<()> {
        self.my_seq.clear();
        let mut s = Section::new(profile, location, with_contact, with_correction)?;
        s.set(true);
        self.my_seq.push(s);
        self.my_law = Some(law);
        self.my_section = None;
        Ok(())
    }

    pub fn delete_profile(&mut self, profile: &Shape) {
        let orig_len = self.my_seq.len();
        self.my_seq
            .retain(|sec| !profile.is_same(sec.original_shape()));
        if self.my_seq.len() != orig_len {
            self.my_section = None;
        }
    }

    pub fn is_ready(&self) -> bool {
        !self.my_seq.is_empty()
    }

    pub fn get_status(&self) -> PipeError {
        self.my_status
    }

    pub fn set_tolerance(&mut self, tol3d: f64, bound_tol: f64, tol_angular: f64) {
        self.my_tol3d = tol3d;
        self.my_bound_tol = bound_tol;
        self.my_tol_angular = tol_angular;
        self.my_tol_custom = true;
    }

    pub fn set_transition(&mut self, mode: TransitionStyle, angmin: f64, angmax: f64) {
        if self.my_transition != mode {
            self.my_section = None;
        }
        self.my_transition = mode;
        self.angmin = angmin;
        self.angmax = angmax;
    }

    pub fn shape(&self) -> &Shape {
        &self.my_shape
    }

    pub fn error_on_surface(&self) -> f64 {
        self.my_error_on_surf
    }

    pub fn first_shape(&self) -> &Shape {
        &self.my_first
    }

    pub fn last_shape(&self) -> &Shape {
        &self.my_last
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.my_gen_map
            .get(&shape_key(s))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    fn place(&mut self, sec: &Section) -> Result<(Wire, Trsf, f64)> {
        let loc = self
            .my_location
            .as_mut()
            .ok_or(Error::Construction("PipeShell: missing location law"))?;
        let place = SectionPlacement::with_vertex(
            loc,
            sec.wire().as_shape(),
            sec.vertex(),
            sec.with_contact(),
            sec.with_correction(),
        )?;
        let a_trsf = *place.transformation();
        let w_shape = BRepTransform::new(sec.wire().as_shape(), &a_trsf, true)?
            .shape()?
            .clone();
        let w = topods::wire(&w_shape)?;
        let param = place.abscissa_on_path(loc)?;
        Ok((w, a_trsf, param))
    }

    fn prepare(&mut self) -> Result<()> {
        self.w_seq.clear();
        self.my_ind_of_sec.clear();
        self.my_edge_new_edges.clear();

        if !self.is_ready() {
            return Err(Error::NotDone("PipeShell"));
        }
        if self.my_location.is_some() && self.my_section.is_some() {
            return Ok(());
        }

        // Check punctual sections configuration
        let n = self.my_seq.len();
        if n >= 3 {
            for sec in &self.my_seq[1..n - 1] {
                let mut wdeg = true;
                let mut it = TIterator::of(sec.wire().as_shape());
                while it.more() {
                    if let Ok(e) = topods::edge(it.value()) {
                        wdeg = wdeg && tool::degenerated(&e);
                    }
                    it.next();
                }
                if wdeg {
                    return Err(Error::Failure("Wrong usage of punctual sections"));
                }
            }
        }
        if n <= 2 {
            let mut wdeg = true;
            for sec in &self.my_seq {
                let mut it = TIterator::of(sec.wire().as_shape());
                while it.more() {
                    if let Ok(e) = topods::edge(it.value()) {
                        wdeg = wdeg && tool::degenerated(&e);
                    }
                    it.next();
                }
            }
            if wdeg {
                return Err(Error::Failure("Wrong usage of punctual sections"));
            }
        }

        // Build default location law if needed
        if self.my_location.is_none() {
            match self.my_trihedron {
                TrihedronKind::CorrectedFrenet => {
                    self.my_location = Some(LocationLaw::edge_3d_law(
                        &self.my_spine,
                        &LocationLawKind::CorrectedFrenet { with_trihedron: false },
                    )?);
                }
                _ => {
                    return Err(Error::Construction("PipeShell"));
                }
            }
        }

        if let Some(ref mut loc) = self.my_location {
            perform_transition(self.my_transition, loc, self.angmin)?;
        }

        // Build section law
        if n == 1 {
            let sec0 = self.my_seq[0].clone();
            let (the_sect, _, _) = self.place(&sec0)?;
            let sec_law: Box<dyn SectionLaw> = if sec0.is_law() {
                let law = self
                    .my_law
                    .clone()
                    .ok_or(Error::NullObject("PipeShell: missing law"))?;
                Box::new(ShapeLaw::from_wire_and_law(&the_sect, law, true)?)
            } else {
                Box::new(ShapeLaw::from_wire(&the_sect, true)?)
            };
            self.w_seq.push(the_sect.clone());
            self.my_ind_of_sec.push(1);
            let mut itw = TIterator::of(the_sect.as_shape());
            while itw.more() {
                if let Ok(e) = topods::edge(itw.value()) {
                    self.my_edge_new_edges
                        .insert(shape_key(e.as_shape()), vec![e]);
                }
                itw.next();
            }
            self.my_section = Some(sec_law);
        } else {
            let mut param_seq = Vec::new();
            let mut ind_sec = Vec::new();
            let mut transforms = Vec::new();
            let (_, v2) = {
                let loc = self.my_location.as_mut().unwrap();
                let nb_l = loc.nb_law();
                loc.curvilinear_bounds(nb_l)?
            };
            let v1 = 0.0_f64;
            let mut ideb = 0usize;
            let mut ifin = 0usize;
            for iseq in 0..n {
                ind_sec.push(iseq + 1);
                let sec_i = self.my_seq[iseq].clone();
                let (w, trsf, p) = self.place(&sec_i)?;
                param_seq.push(p);
                self.w_seq.push(w);
                transforms.push(trsf);
                if p == v1 {
                    ideb = iseq + 1;
                }
                if p == v2 {
                    ifin = iseq + 1;
                }
            }

            if self.my_location.as_ref().unwrap().is_closed() {
                if ideb > 0 {
                    param_seq.push(v2);
                    let w = self.w_seq[ideb - 1].clone();
                    self.w_seq.push(w);
                    ind_sec.push(self.w_seq.len());
                } else if ifin > 0 {
                    param_seq.push(v1);
                    let w = self.w_seq[ifin - 1].clone();
                    self.w_seq.push(w);
                    ind_sec.push(self.w_seq.len());
                } else {
                    let mut pmin = f64::MAX;
                    let mut pmax = f64::MIN;
                    let mut wmin = Wire::default();
                    let mut wmax = Wire::default();
                    for iseq in 0..self.w_seq.len() {
                        if param_seq[iseq] < pmin {
                            pmin = param_seq[iseq];
                            wmin = self.w_seq[iseq].clone();
                        }
                        if param_seq[iseq] > pmax {
                            pmax = param_seq[iseq];
                            wmax = self.w_seq[iseq].clone();
                        }
                    }
                    let dmin = (pmin - v1).abs();
                    let dmax = (pmax - v2).abs();
                    let wres = compute_section(&wmin, &wmax, dmin, dmax)?;
                    param_seq.push(v1);
                    self.w_seq.push(wres.clone());
                    ind_sec.push(self.w_seq.len());
                    param_seq.push(v2);
                    self.w_seq.push(wres);
                    ind_sec.push(self.w_seq.len());
                }
            }

            // Sort sections by increasing parameter (bubble sort matching OCCT)
            let mut play_again = true;
            while play_again {
                play_again = false;
                for i in 0..self.w_seq.len() {
                    for j in i + 1..self.w_seq.len() {
                        if param_seq[i] > param_seq[j] {
                            param_seq.swap(i, j);
                            self.w_seq.swap(i, j);
                            ind_sec.swap(i, j);
                            play_again = true;
                        }
                    }
                }
            }
            for ii in 1..=n {
                for (jj, &val) in ind_sec.iter().enumerate() {
                    if val == ii {
                        self.my_ind_of_sec.push(jj + 1);
                        break;
                    }
                }
            }

            let mut cw = CompatibleWires::from_sections(&self.w_seq);
            cw.set_percent(0.1);
            cw.perform(false)?;
            if !cw.is_done() {
                return Err(Error::Construction("PipeShell : uncompatible wires"));
            }
            let working_sections: Vec<Shape> =
                cw.shapes().iter().map(|w| w.as_shape().clone()).collect();
            for w in &self.w_seq {
                let mut explo = Explorer::new(w.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
                while explo.more() {
                    if let Ok(e) = topods::edge(explo.current()) {
                        let new_edges: Vec<Edge> = cw
                            .generated_shapes(&e)
                            .iter()
                            .filter_map(|s| topods::edge(s).ok())
                            .collect();
                        self.my_edge_new_edges
                            .insert(shape_key(e.as_shape()), new_edges);
                    }
                    explo.next();
                }
            }
            let ns = NSections::with_params(&working_sections, &transforms, &param_seq, v1, v2, true)?;
            self.my_section = Some(Box::new(ns));
        }

        self.my_status = self.my_location.as_ref().unwrap().get_status();
        if !self.my_section.as_ref().unwrap().is_done() {
            self.my_status = PipeError::PipeNotOk;
        }
        Ok(())
    }

    pub fn simulate(&mut self, n: i32) -> Result<Vec<Shape>> {
        self.prepare()?;
        let mut list = Vec::new();
        let loc = self.my_location.as_mut().unwrap();
        let sec = self.my_section.as_mut().unwrap();
        let nb_l = loc.nb_law();
        let (first_s, last_s) = sec.law(1)?.get_domain();
        let delta_s = last_s - first_s;
        let (_, length) = loc.curvilinear_bounds(nb_l)?;
        let mut delta = length;
        if n > 1 {
            delta /= (n - 1) as f64;
        }
        let mut u = 0.0_f64;
        let mut finis = false;
        while !finis {
            if u >= length {
                u = length;
                finis = true;
            }
            let us = if length > 0.0 {
                first_s + (u / length) * delta_s
            } else {
                first_s
            };
            let w = sec.d0(us)?;
            let w = loc.d0_shape(u, &w)?;
            list.push(w);
            u += delta;
        }
        Ok(list)
    }

    pub fn build(&mut self) -> Result<bool> {
        self.prepare()?;
        if self.my_status != PipeError::PipeOk {
            let sh = Builder.make_shell();
            self.my_shape = sh.into_shape();
            return Ok(false);
        }
        if self.my_trihedron == TrihedronKind::ConstantNormal {
            check_helical_turn_collision(&self.my_spine, &self.my_seq)?;
        }

        let (first_s, last_s) = self.my_section.as_ref().unwrap().law(1)?.get_domain();
        let f_sec = self.my_section.as_mut().unwrap().d0(first_s)?;
        self.my_first = self.my_location.as_mut().unwrap().d0_shape(0.0, &f_sec)?;

        let is_v_closed = self.my_section.as_ref().unwrap().is_v_closed();
        let is_loc_closed = self.my_location.as_ref().unwrap().is_closed();
        if is_v_closed && is_loc_closed {
            if self.my_location.as_mut().unwrap().is_g1(0, 1.0e-7, 1.0e-2)? >= 0 {
                self.my_last = self.my_first.clone();
            } else {
                self.my_first = Shape::default();
                self.my_last = Shape::default();
            }
        } else {
            let nb_l = self.my_location.as_ref().unwrap().nb_law();
            let (_, length) = self.my_location.as_mut().unwrap().curvilinear_bounds(nb_l)?;
            let l_sec = self.my_section.as_mut().unwrap().d0(last_s)?;
            self.my_last = self
                .my_location
                .as_mut()
                .unwrap()
                .d0_shape(length, &l_sec)?;
            if self.my_first.is_partner(&self.my_last) {
                let copier = BRepCopy::new(&self.my_last, true)?;
                if copier.is_done() {
                    self.my_last = copier.shape()?.clone();
                }
            }
        }

        let the_continuity = if self.my_trihedron == TrihedronKind::DiscreteTrihedron {
            GeomShape::C0
        } else {
            GeomShape::C2
        };

        let mut dummy: HashSet<ShapeKey> = HashSet::new();
        let mut dummy2: TapeMap = HashMap::new();
        let mut dummy3: RailMap = HashMap::new();

        let wf = topods::wire(&self.my_first).unwrap_or_default();
        let wl = topods::wire(&self.my_last).unwrap_or_default();

        let (eff_tol3d, eff_bound_tol) = if !self.my_tol_custom {
            let mut bb = BndBox::new();
            for w in &self.w_seq {
                let _ = bnd_add(w.as_shape(), &mut bb, false);
            }
            let diag = bb.get().ok().map_or(0.0, |(x0, y0, z0, x1, y1, z1)| {
                ((x1 - x0).powi(2) + (y1 - y0).powi(2) + (z1 - z0).powi(2)).sqrt()
            });
            if diag > 0.0 && diag < 0.5 {
                let t = (diag * 1.0e-5).clamp(1.0e-12, self.my_tol3d);
                (t, t.min(self.my_bound_tol))
            } else {
                (self.my_tol3d, self.my_bound_tol)
            }
        } else {
            (self.my_tol3d, self.my_bound_tol)
        };

        let mut loc = self.my_location.take().unwrap();
        let mut sec = self.my_section.take().unwrap();
        let nb_sec = sec.nb_law();
        let mut sw = Sweep::new(sec.as_mut(), &mut loc, true);
        sw.set_tolerance(eff_tol3d, eff_bound_tol, 1.0e-5, self.my_tol_angular);
        sw.set_angular_control(self.angmin, self.angmax);
        sw.set_force_approx_c1(self.my_force_approx_c1);
        sw.set_bounds(&wf, &wl);
        let build_res = sw.build(
            &mut dummy,
            &mut dummy2,
            &mut dummy3,
            self.my_transition,
            the_continuity,
            ApproxStyle::Location,
            self.my_max_degree,
            self.my_max_segments,
        );
        let sw_done = sw.is_done();
        let sw_shape = sw.shape().clone();
        let sw_err = sw.error_on_surface();
        let faces = sw.sub_shape().clone();
        let u_edges = sw.inter_faces().clone();
        let v_edges = sw.sections().clone();
        let tapes: Vec<_> = sw.tapes().to_vec();
        let _ = nb_sec;
        drop(sw);
        self.my_location = Some(loc);
        self.my_section = Some(sec);
        build_res?;

        self.my_status = self.my_location.as_ref().unwrap().get_status();
        let ok = sw_done && self.my_status == PipeError::PipeOk;
        if ok {
            self.my_shape = sw_shape;
            self.my_error_on_surf = sw_err;

            if let Some((b, t)) = build_boundaries(&v_edges, self.my_section.as_ref().unwrap().as_ref())? {
                self.my_first = b;
                self.my_last = t;
            }

            if self.my_section.as_ref().unwrap().is_u_closed() {
                let mut degen_first = true;
                let mut explo = Explorer::new(&self.my_first, ShapeEnum::Edge, ShapeEnum::Shape);
                while explo.more() {
                    if let Ok(e) = topods::edge(explo.current()) {
                        degen_first = degen_first && tool::degenerated(&e);
                    }
                    explo.next();
                }
                let mut degen_last = true;
                let mut explo = Explorer::new(&self.my_last, ShapeEnum::Edge, ShapeEnum::Shape);
                while explo.more() {
                    if let Ok(e) = topods::edge(explo.current()) {
                        degen_last = degen_last && tool::degenerated(&e);
                    }
                    explo.next();
                }
                if degen_first && degen_last {
                    self.my_shape.set_closed(true);
                }
            }

            if self.my_is_build_history {
                self.build_history(&faces, &u_edges, &v_edges, &tapes)?;
            }
        } else {
            self.my_shape = Builder.make_shell().into_shape();
            if self.my_status == PipeError::PipeOk {
                self.my_status = PipeError::PipeNotOk;
            }
        }
        Ok(ok)
    }

    pub fn make_solid(&mut self) -> Result<bool> {
        if self.my_shape.is_null() {
            return Err(Error::NotDone("PipeShell is not built"));
        }
        let mut b = self.my_shape.closed();
        let bs = Builder;
        if !b {
            if !self.my_first.is_null() && !self.my_last.is_null() {
                b = self.my_first.closed() && self.my_last.closed();
            }
            if b {
                b = perform_plan(&mut self.my_first)?;
                if b {
                    b = perform_plan(&mut self.my_last)?;
                    if b {
                        if !self.my_first.is_null()
                            && !is_same_oriented(&self.my_first, &self.my_shape)
                        {
                            self.my_first = self.my_first.reversed();
                        }
                        if !self.my_last.is_null()
                            && !is_same_oriented(&self.my_last, &self.my_shape)
                        {
                            self.my_last = self.my_last.reversed();
                        }
                        if !self.my_first.is_null() {
                            bs.add(&self.my_shape, &self.my_first)?;
                        }
                        if !self.my_last.is_null() {
                            bs.add(&self.my_shape, &self.my_last)?;
                        }
                        self.my_shape.set_closed(true);
                    }
                }
            }
        }
        if b {
            self.my_shape = orient_closed_solid_shell(&self.my_shape)?;
        }
        Ok(b)
    }

    fn build_history(
        &mut self,
        a_faces: &ShapeGrid,
        an_u_edges: &ShapeGrid,
        a_v_edges: &ShapeGrid,
        tapes: &[occt_topo::topods::Shell],
    ) -> Result<()> {
        let bb = Builder;
        self.my_gen_map.clear();
        let mut ind_wire_map: HashMap<usize, Vec<Shape>> = HashMap::new();

        for (indw, sec_info) in self.my_seq.iter().enumerate() {
            let orig_sec = sec_info.original_shape();
            if sec_info.is_punctual() {
                let mut elist = Vec::new();
                for i in 1..=an_u_edges.nb_rows() {
                    for j in 1..=an_u_edges.nb_cols() {
                        elist.push(an_u_edges.get(i, j).clone());
                    }
                }
                self.my_gen_map.insert(shape_key(orig_sec), elist);
                continue;
            }
            let a_section = topods::wire(orig_sec)?;
            let ind_of_w = self.my_ind_of_sec.get(indw).copied().unwrap_or(1);
            let the_wire = &self.w_seq[ind_of_w - 1];
            let mut wexp_sec = WireExplorer::new(&a_section)?;
            let mut inde = 1usize;
            while wexp_sec.more() {
                let an_orig_edge = wexp_sec.current().clone();
                let mod_shape = sec_info.modified_shape(an_orig_edge.as_shape());
                let an_edge = topods::edge(&mod_shape).unwrap_or_else(|_| an_orig_edge.clone());
                if tool::degenerated(&an_edge) {
                    let _ = wexp_sec.next();
                    continue;
                }
                let a_shell = bb.make_shell();
                let (v0, v1) = top_exp::vertices(&an_orig_edge, false);
                let sign_orig = if an_orig_edge.as_shape().orientation() == Orientation::Forward {
                    1_i32
                } else {
                    -1_i32
                };

                let mut wexp = WireExplorer::new(the_wire)?;
                let mut the_edge = Edge::default();
                let mut ii = 1usize;
                while wexp.more() {
                    the_edge = wexp.current().clone();
                    if ii == inde {
                        break;
                    }
                    ii += 1;
                    let _ = wexp.next();
                }

                let new_edges = match self.my_edge_new_edges.get(&shape_key(the_edge.as_shape())) {
                    Some(v) if !v.is_empty() => v,
                    _ => {
                        inde += 1;
                        let _ = wexp_sec.next();
                        continue;
                    }
                };

                let sec_law = self.my_section.as_ref().unwrap();
                let mut sign_new = 1_i32;
                let mut sign_idx = 1_i32;
                for a_new_edge in new_edges {
                    sign_new = if a_new_edge.as_shape().orientation() == Orientation::Forward {
                        1
                    } else {
                        -1
                    };
                    if let Some(mut an_ind_e) = sec_law.index_of_edge(a_new_edge) {
                        sign_idx = if an_ind_e > 0 { 1 } else { -1 };
                        an_ind_e = an_ind_e.abs();
                        if let Some(tape) = tapes.get(an_ind_e as usize - 1) {
                            let mut itsh = TIterator::of(tape.as_shape());
                            while itsh.more() {
                                let _ = bb.add(a_shell.as_shape(), itsh.value());
                                itsh.next();
                            }
                        }
                    }
                }

                let to_rev = sign_orig * sign_new * sign_idx;
                let first_idx = sec_law
                    .index_of_edge(new_edges.first().unwrap())
                    .map(|i| i.unsigned_abs() as usize)
                    .unwrap_or(1);
                let last_idx = sec_law
                    .index_of_edge(new_edges.last().unwrap())
                    .map(|i| i.unsigned_abs() as usize)
                    .unwrap_or(1);
                let mut u_idx = [
                    first_idx as i32,
                    last_idx as i32 + to_rev,
                ];
                if to_rev == -1 {
                    u_idx[0] += 1;
                    u_idx[1] += 1;
                }
                if sec_law.is_u_closed() {
                    let nb = sec_law.nb_law() as i32;
                    if u_idx[0] > nb {
                        u_idx[0] = 1;
                    }
                    if u_idx[1] > nb {
                        u_idx[1] = 1;
                    }
                }
                if sign_orig == -1 || sign_new == -1 {
                    u_idx.swap(0, 1);
                }

                for (kk, v) in [v0, v1].iter().enumerate() {
                    let vk = shape_key(v.as_shape());
                    if self.my_gen_map.contains_key(&vk) {
                        continue;
                    }
                    let uid = u_idx[kk].max(1) as usize;
                    if let Some(cached) = ind_wire_map.get(&uid) {
                        self.my_gen_map.insert(vk, cached.clone());
                        continue;
                    }
                    if uid > an_u_edges.nb_rows() {
                        continue;
                    }
                    let mut elist = Vec::new();
                    for jj in 1..=an_u_edges.nb_cols() {
                        let ue = an_u_edges.get(uid, jj);
                        if !ue.is_null() {
                            elist.push(ue.clone());
                        }
                    }
                    ind_wire_map.insert(uid, elist.clone());
                    self.my_gen_map.insert(vk, elist);
                }

                let mut flist = Vec::new();
                let mut itsh = TIterator::of(a_shell.as_shape());
                while itsh.more() {
                    flist.push(itsh.value().clone());
                    itsh.next();
                }
                self.my_gen_map
                    .insert(shape_key(an_orig_edge.as_shape()), flist);

                inde += 1;
                let _ = wexp_sec.next();
            }
        }

        // Subshapes of spine
        let mut wexp = WireExplorer::new(&self.my_spine)?;
        let mut inde = 0usize;
        loop {
            let to_exit = !wexp.more();
            inde += 1;
            if !to_exit {
                let e_spine = wexp.current().clone();
                let mut flist = Vec::new();
                for i in 1..=a_faces.nb_rows() {
                    let af = a_faces.get(i, inde);
                    if af.shape_type() == ShapeEnum::Face {
                        flist.push(af.clone());
                    }
                }
                self.my_gen_map.insert(shape_key(e_spine.as_shape()), flist);
            }
            if !to_exit && inde <= a_v_edges.nb_cols() {
                let v_spine = wexp.current_vertex().clone();
                let mut vlist = Vec::new();
                for i in 1..=a_v_edges.nb_rows() {
                    let vs = a_v_edges.get(i, inde);
                    if vs.is_null() {
                        continue;
                    }
                    if vs.shape_type() == ShapeEnum::Edge || vs.shape_type() == ShapeEnum::Face {
                        vlist.push(vs.clone());
                    } else {
                        let mut itv = TIterator::of(vs);
                        while itv.more() {
                            let sub = itv.value();
                            if sub.shape_type() == ShapeEnum::Edge
                                || sub.shape_type() == ShapeEnum::Face
                            {
                                vlist.push(sub.clone());
                            } else {
                                let mut itw = TIterator::of(sub);
                                while itw.more() {
                                    vlist.push(itw.value().clone());
                                    itw.next();
                                }
                            }
                            itv.next();
                        }
                    }
                }
                self.my_gen_map.insert(shape_key(v_spine.as_shape()), vlist);
            }
            if to_exit {
                break;
            }
            let _ = wexp.next();
        }
        Ok(())
    }
}
