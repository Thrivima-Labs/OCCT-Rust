//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBool/BRepFill/BRepFill_Pipe.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Original copyright:
//! Copyright (c) 1994-1999 Matra Datavision
//! Copyright (c) 1999-2014 OPEN CASCADE SAS

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_brepbuilder2::modifier::api::Transform as BRepTransform;
use occt_geom::{Curve, Geom2dAdaptorCurve, GeomAdaptorSurface, GeomCurve, Shape as GeomShape};
use occt_geomfill::sweep::ApproxStyle;
use occt_geomfill::trihedron::TrihedronKind;
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::{Pnt, Trsf};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_loc::Location;
use occt_topo::topods::{self, Builder, Edge, Face, Iterator as TIterator, Shape, Vertex, Wire};
use occt_brepadaptor::wire_explorer::WireExplorer;

use crate::enums::TransitionStyle;
use crate::helpers::{orient_closed_solid_shell, remove_locations_compound, trsf_from_mat_vec, shape_key, ShapeKey};
use crate::location_law::{LocationLaw, LocationLawKind};
use crate::section_law::{SectionLaw, ShapeLaw};
use crate::section_placement::SectionPlacement;
use crate::sweep::{RailMap, ShapeGrid, Sweep, TapeMap};
use crate::{Error, Result};

/// Reject sweeps where a profile extends strictly past the center of curvature of any circular arc
/// spine segment (which causes the swept volume to cross itself around the bend axis).
fn check_bend_self_intersection(loc: &mut LocationLaw, profile: &Shape, trsf: &Trsf) -> Result<()> {
    use occt_gp::Vec3;
    let nb_law = loc.nb_law();
    for i in 1..=nb_law {
        let edge = loc.edge(i)?;
        let Ok((Some(c3d), fpar, _lpar)) = tool::curve_transformed(&edge) else {
            continue;
        };
        let Curve::Circle(circ) = &*c3d else {
            continue;
        };
        let radius = circ.radius();
        let center = *circ.location();
        let (first, _) = loc.law(i)?.get_domain();
        let Some((m, v)) = loc.law_mut(i)?.d0(first)? else {
            continue;
        };
        let Ok(mut placement) = trsf_from_mat_vec(&m, &v) else {
            continue;
        };
        placement.multiply(trsf);
        let Ok(spine_pt) = c3d.value(fpar) else {
            continue;
        };
        let to_center = Vec3::from_points(&spine_pt, &center);
        let mag = to_center.magnitude();
        if mag <= 1e-12 {
            continue;
        }
        let inward = to_center.multiplied(1.0 / mag);

        let mut ex = Explorer::find(profile, ShapeEnum::Edge);
        while ex.more() {
            let pe = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if tool::degenerated(&pe) {
                continue;
            }
            let Ok((Some(pc), pf, pl)) = tool::curve_transformed(&pe) else {
                continue;
            };
            // Check exact analytical bound for full/partial circle profile edges as well as dense samples.
            if let Curve::Circle(pcirc) = &*pc {
                let p_center = pcirc.location().transformed(&placement);
                let p_rad = pcirc.radius();
                let center_proj = Vec3::from_points(&spine_pt, &p_center).dot(&inward);
                if (pl - pf).abs() >= 2.0 * std::f64::consts::PI - 1e-9 && center_proj + p_rad > radius + 1e-6 {
                    return Err(Error::Failure("BRepFill_Pipe: profile extends past bend radius"));
                }
            }
            const NSAMP: usize = 64;
            for k in 0..=NSAMP {
                let t = pf + (pl - pf) * (k as f64 / NSAMP as f64);
                if let Ok(pt) = pc.value(t) {
                    let pt_w = pt.transformed(&placement);
                    let proj = Vec3::from_points(&spine_pt, &pt_w).dot(&inward);
                    if proj > radius + 1e-6 {
                        return Err(Error::Failure("BRepFill_Pipe: profile extends past bend radius"));
                    }
                }
            }
        }
    }
    Ok(())
}

fn update_map(key: &Shape, value: &Shape, map: &mut HashMap<ShapeKey, Vec<Shape>>) -> bool {
    let list = map.entry(shape_key(key)).or_default();
    let found = list.iter().any(|s| s.is_same(value));
    if !found {
        list.push(value.clone());
    }
    !found
}

fn update_tol_from_top_or_bottom_pcurve(face: &Face, edge: &Edge) {
    let (pcurve_opt, fpar, lpar, _) = tool::curve_on_surface(edge, face);
    let pcurve = match pcurve_opt {
        Some(c) => c,
        None => return,
    };
    let (curve_opt, _, _) = tool::curve_transformed(edge).unwrap_or((None, 0.0, 0.0));
    let curve = match curve_opt {
        Some(c) => c,
        None => return,
    };
    let Ok(Some(surf)) = tool::surface_transformed(face) else { return };
    let ga_c2d = match Geom2dAdaptorCurve::with_bounds(&pcurve, fpar, lpar) {
        Ok(g) => g,
        Err(_) => return,
    };
    let ga_s = match GeomAdaptorSurface::new(&surf) {
        Ok(g) => g,
        Err(_) => return,
    };

    let mut tol = tool::tolerance_edge(edge);
    let init_tol = tol;
    let mut tol_tol = tol * tol;
    let ncontrol = 22;
    let delta = (lpar - fpar) / ncontrol as f64;
    for i in 0..=ncontrol {
        let par = fpar + i as f64 * delta;
        if let (Ok(pnt), Ok(p2d)) = (curve.value(par), ga_c2d.value(par)) {
            if let Ok(prj) = ga_s.value(p2d.x(), p2d.y()) {
                let sqdist = pnt.square_distance(&prj);
                if sqdist > tol_tol {
                    tol_tol = sqdist;
                }
            }
        }
    }
    tol = 1.00005 * tol_tol.sqrt();
    if tol >= init_tol {
        let bb = Builder;
        let _ = bb.update_edge_tol(edge, tol);
        let mut itv = TIterator::of(edge.as_shape());
        while itv.more() {
            if let Ok(v) = topods::vertex(itv.value()) {
                let _ = bb.update_vertex_tol(&v, tol);
            }
            itv.next();
        }
    }
}

fn concat_grids_rows(a: &ShapeGrid, b: &ShapeGrid) -> ShapeGrid {
    let cols = b.nb_cols();
    let rows = a.nb_rows() + b.nb_rows();
    let mut out = ShapeGrid::new(rows, cols);
    for j in 1..=a.nb_cols() {
        for i in 1..=a.nb_rows() {
            out.set(i, j, a.get(i, j).clone());
        }
        for k in 1..=b.nb_rows() {
            out.set(a.nb_rows() + k, j, b.get(k, j).clone());
        }
    }
    out
}

/// Port of OCCT 8.0.2 `BRepFill_Pipe`.
pub struct Pipe {
    my_spine: Wire,
    my_profile: Shape,
    my_shape: Shape,
    my_trsf: Trsf,
    my_loc: Option<LocationLaw>,
    my_sections: Option<ShapeGrid>,
    my_faces: Option<ShapeGrid>,
    my_edges: Option<ShapeGrid>,
    my_reversed_edges: HashSet<ShapeKey>,
    my_tapes: TapeMap,
    my_rails: RailMap,
    my_cur_index_of_section_edge: usize,
    my_first: Shape,
    my_last: Shape,
    my_degmax: i32,
    my_segmax: i32,
    my_continuity: GeomShape,
    my_mode: TrihedronKind,
    my_force_approx_c1: bool,
    my_error_on_surf: f64,
    my_gen_map: HashMap<ShapeKey, Vec<Shape>>,
}

impl Default for Pipe {
    fn default() -> Self {
        Self::empty()
    }
}

impl Pipe {
    pub fn empty() -> Self {
        Self {
            my_spine: Wire::default(),
            my_profile: Shape::default(),
            my_shape: Shape::default(),
            my_trsf: Trsf::default(),
            my_loc: None,
            my_sections: None,
            my_faces: None,
            my_edges: None,
            my_reversed_edges: HashSet::new(),
            my_tapes: HashMap::new(),
            my_rails: HashMap::new(),
            my_cur_index_of_section_edge: 1,
            my_first: Shape::default(),
            my_last: Shape::default(),
            my_degmax: 11,
            my_segmax: 100,
            my_continuity: GeomShape::C2,
            my_mode: TrihedronKind::CorrectedFrenet,
            my_force_approx_c1: false,
            my_error_on_surf: 0.0,
            my_gen_map: HashMap::new(),
        }
    }

    pub fn new(spine: &Wire, profile: &Shape) -> Result<Self> {
        let mut p = Self::empty();
        p.perform(spine, profile)?;
        Ok(p)
    }

    pub fn with_mode(
        spine: &Wire,
        profile: &Shape,
        mode: TrihedronKind,
        force_approx_c1: bool,
    ) -> Result<Self> {
        let mut p = Self::empty();
        p.my_mode = match mode {
            TrihedronKind::Frenet
            | TrihedronKind::CorrectedFrenet
            | TrihedronKind::DiscreteTrihedron => mode,
            _ => TrihedronKind::CorrectedFrenet,
        };
        if p.my_mode == TrihedronKind::DiscreteTrihedron {
            p.my_continuity = GeomShape::C0;
        }
        p.my_force_approx_c1 = force_approx_c1;
        p.perform(spine, profile)?;
        Ok(p)
    }

    pub fn perform(&mut self, spine: &Wire, profile: &Shape) -> Result<()> {
        self.my_sections = None;
        self.my_faces = None;
        self.my_edges = None;
        self.my_reversed_edges.clear();
        self.my_tapes.clear();
        self.my_rails.clear();
        self.my_gen_map.clear();
        self.my_cur_index_of_section_edge = 1;
        self.my_error_on_surf = 0.0;

        self.my_spine = spine.clone();
        self.my_profile = profile.clone();
        self.define_real_segmax();

        let kind = match self.my_mode {
            TrihedronKind::Frenet => LocationLawKind::Frenet,
            TrihedronKind::DiscreteTrihedron => LocationLawKind::DiscreteTrihedron,
            _ => LocationLawKind::CorrectedFrenet { with_trihedron: false },
        };
        let mut loc = LocationLaw::edge_3d_law(&self.my_spine, &kind)?;
        if loc.nb_law() == 0 {
            self.my_loc = Some(loc);
            return Ok(());
        }
        loc.transform_in_g0_law()?;

        let place = SectionPlacement::new(&mut loc, profile, false, false)?;
        self.my_trsf = *place.transformation();

        // Reject sweeps where the profile extends past the center of curvature of a circular arc bend.
        check_bend_self_intersection(&mut loc, &self.my_profile, &self.my_trsf)?;

        let loc2 = Location::new(&self.my_trsf);
        let loc1 = profile.location().clone();
        let the_prof = self.my_profile.located(loc2.multiplied(&loc1));

        // Construct First and Last shapes
        let nb_law = loc.nb_law();
        let (first, _) = loc.law(1)?.get_domain();
        let (m, v) = loc.law_mut(1)?.d0(first)?.ok_or(Error::Failure("BRepFill_Pipe: D0 failed"))?;
        let mut fila = trsf_from_mat_vec(&m, &v)?;
        fila.multiply(&self.my_trsf);
        let loc_first = Location::new(&fila);
        let my_first_raw = if !loc_first.is_identity() {
            BRepTransform::new(&self.my_profile, &fila, true)?.shape()?.clone()
        } else {
            self.my_profile.clone()
        };
        self.my_first = remove_locations_compound(&my_first_raw)?;

        let (_, last) = loc.law(nb_law)?.get_domain();
        let (m, v) = loc.law_mut(nb_law)?.d0(last)?.ok_or(Error::Failure("BRepFill_Pipe: D0 failed"))?;
        let mut fila = trsf_from_mat_vec(&m, &v)?;
        fila.multiply(&self.my_trsf);
        let loc_last = Location::new(&fila);
        let my_last_raw = if !loc.is_closed() || loc_first != loc_last {
            if !loc_last.is_identity() {
                BRepTransform::new(&self.my_profile, &fila, true)?.shape()?.clone()
            } else {
                self.my_profile.clone()
            }
        } else {
            self.my_first.clone()
        };
        self.my_last = remove_locations_compound(&my_last_raw)?;

        self.my_loc = Some(loc);
        let first_copy = self.my_first.clone();
        let last_copy = self.my_last.clone();
        let orig_prof = self.my_profile.clone();
        self.my_shape = self.make_shape(&the_prof, &orig_prof, &first_copy, &last_copy)?;
        Ok(())
    }

    pub fn spine(&self) -> &Wire {
        &self.my_spine
    }

    pub fn profile(&self) -> &Shape {
        &self.my_profile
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

    pub fn face(&self, e_spine: &Edge, e_profile: &Edge) -> Result<Face> {
        if tool::degenerated(e_profile) {
            return Ok(Face::default());
        }
        let mut count = 0usize;
        let iprof = self.find_edge(&self.my_profile, e_profile, &mut count)?;
        if iprof == 0 {
            return Err(Error::Domain("BRepFill_Pipe::Face : Edge not in the Profile"));
        }
        let loc = self.my_loc.as_ref().ok_or(Error::Domain("BRepFill_Pipe::Face : no location"))?;
        let mut ispin = 0usize;
        for ii in 1..=loc.nb_law() {
            if e_spine.as_shape().is_same(loc.edge(ii)?.as_shape()) {
                ispin = ii;
                break;
            }
        }
        if ispin == 0 {
            return Err(Error::Domain("BRepFill_Pipe::Edge : Edge not in the Spine"));
        }
        let faces = self.my_faces.as_ref().ok_or(Error::Domain("BRepFill_Pipe::Face : no faces"))?;
        Ok(topods::face(faces.get(iprof, ispin))?)
    }

    pub fn edge(&self, e_spine: &Edge, v_profile: &Vertex) -> Result<Edge> {
        let mut count = 0usize;
        let iprof = self.find_vertex(&self.my_profile, v_profile, &mut count)?;
        if iprof == 0 {
            return Err(Error::Domain("BRepFill_Pipe::Edge : Vertex not in the Profile"));
        }
        let loc = self.my_loc.as_ref().ok_or(Error::Domain("BRepFill_Pipe::Edge : no location"))?;
        let mut ispin = 0usize;
        for ii in 1..=loc.nb_law() {
            if e_spine.as_shape().is_same(loc.edge(ii)?.as_shape()) {
                ispin = ii;
                break;
            }
        }
        if ispin == 0 {
            return Err(Error::Domain("BRepFill_Pipe::Edge : Edge not in the Spine"));
        }
        let edges = self.my_edges.as_ref().ok_or(Error::Domain("BRepFill_Pipe::Edge : no edges"))?;
        Ok(topods::edge(edges.get(iprof, ispin))?)
    }

    pub fn section(&self, v_spine: &Vertex) -> Result<Shape> {
        let loc = self.my_loc.as_ref().ok_or(Error::Domain("BRepFill_Pipe::Section : no location"))?;
        let mut ispin = 0usize;
        for ii in 1..=loc.nb_law() + 1 {
            if v_spine.as_shape().is_same(loc.vertex(ii).as_shape()) {
                ispin = ii;
                break;
            }
        }
        if ispin == 0 {
            return Err(Error::Domain("BRepFill_Pipe::Section : Vertex not in the Spine"));
        }
        let bb = Builder;
        let comp = bb.make_compound();
        if let Some(secs) = self.my_sections.as_ref() {
            for ii in 1..=secs.nb_rows() {
                bb.add(comp.as_shape(), secs.get(ii, ispin))?;
            }
        }
        Ok(comp.into_shape())
    }

    pub fn pipe_line(&mut self, point: &Pnt) -> Result<Wire> {
        let p = point.transformed(&self.my_trsf);
        let v_sec = Builder.make_vertex(&p, confusion());
        let mut sec = ShapeLaw::from_vertex(&v_sec, true)?;
        let mut loc = self.my_loc.take().ok_or(Error::NotDone("BRepFill_Pipe::PipeLine"))?;
        let nb_sec = sec.nb_law();
        let mut sw = Sweep::new(&mut sec, &mut loc, true);
        sw.set_force_approx_c1(self.my_force_approx_c1);
        let build_res = sw.build(
            &mut self.my_reversed_edges,
            &mut self.my_tapes,
            &mut self.my_rails,
            TransitionStyle::Modified,
            self.my_continuity,
            ApproxStyle::Location,
            self.my_degmax,
            self.my_segmax,
        );
        let res_shape = sw.shape().clone();
        let err = sw.error_on_surface();
        let faces = sw.sub_shape().clone();
        let u_edges = sw.inter_faces().clone();
        let v_edges = sw.sections().clone();
        let tapes: Vec<_> = sw.tapes().to_vec();
        let _ = nb_sec;
        drop(sw);
        self.my_loc = Some(loc);
        build_res?;
        self.my_error_on_surf = err;
        self.build_history_from_grids(&faces, &u_edges, &v_edges, &tapes, v_sec.as_shape());
        Ok(topods::wire(&res_shape)?)
    }

    fn make_shape(
        &mut self,
        s: &Shape,
        the_original_s: &Shape,
        first_shape: &Shape,
        last_shape: &Shape,
    ) -> Result<Shape> {
        let bb = Builder;
        let mut result = Shape::default();
        let mut explode = false;
        let mut the_s = s.clone();
        let mut the_first = first_shape.clone();
        let mut the_last = last_shape.clone();
        let initial_length = self.my_faces.as_ref().map(|f| f.nb_rows()).unwrap_or(0);

        match s.shape_type() {
            ShapeEnum::Vertex => {
                result = bb.make_wire().into_shape();
            }
            ShapeEnum::Edge => {
                result = bb.make_shell().into_shape();
                let w = bb.make_wire();
                bb.add(w.as_shape(), s)?;
                w.as_shape().set_closed(tool::is_closed(s));
                the_s = w.into_shape();
                if !first_shape.is_null() {
                    let wf = bb.make_wire();
                    bb.add(wf.as_shape(), first_shape)?;
                    wf.as_shape().set_closed(tool::is_closed(first_shape));
                    the_first = wf.into_shape();
                }
                if !last_shape.is_null() {
                    let wl = bb.make_wire();
                    bb.add(wl.as_shape(), last_shape)?;
                    wl.as_shape().set_closed(tool::is_closed(last_shape));
                    the_last = wl.into_shape();
                }
                result.set_closed(tool::is_closed(&result));
            }
            ShapeEnum::Wire => {
                result = bb.make_shell().into_shape();
            }
            ShapeEnum::Face => {
                result = bb.make_shell().into_shape();
                explode = true;
                if !self.my_spine.as_shape().closed() && !the_first.is_null() {
                    bb.add(&result, &the_first.reversed())?;
                }
                result.set_closed(tool::is_closed(&result));
            }
            ShapeEnum::Shell => {
                result = bb.make_compsolid().into_shape();
                explode = true;
            }
            ShapeEnum::Solid | ShapeEnum::CompSolid => {
                return Err(Error::Domain("BRepFill_Pipe::profile contains solids"));
            }
            ShapeEnum::Compound => {
                result = bb.make_compound().into_shape();
                explode = true;
            }
            _ => {}
        }

        if explode {
            let mut it_first = if !the_first.is_null() {
                Some(TIterator::of(&the_first))
            } else {
                None
            };
            let mut it_last = if !the_last.is_null() {
                Some(TIterator::of(&the_last))
            } else {
                None
            };
            let mut it = TIterator::of(s);
            let mut it_orig = TIterator::of(the_original_s);
            while it.more() {
                let first = it_first
                    .as_ref()
                    .filter(|i| i.more())
                    .map(|i| i.value().clone())
                    .unwrap_or_default();
                let last = it_last
                    .as_ref()
                    .filter(|i| i.more())
                    .map(|i| i.value().clone())
                    .unwrap_or_default();
                let orig = if it_orig.more() {
                    it_orig.value().clone()
                } else {
                    it.value().clone()
                };
                if the_s.shape_type() == ShapeEnum::Face {
                    let _ = self.make_shape(it.value(), &orig, &first, &last)?;
                } else {
                    let child = self.make_shape(it.value(), &orig, &first, &last)?;
                    bb.add(&result, &child)?;
                }
                if let Some(ref mut i) = it_first {
                    if i.more() {
                        i.next();
                    }
                }
                if let Some(ref mut i) = it_last {
                    if i.more() {
                        i.next();
                    }
                }
                it.next();
                if it_orig.more() {
                    it_orig.next();
                }
            }
        } else if the_s.shape_type() == ShapeEnum::Vertex {
            let v = topods::vertex(&the_s)?;
            let mut sec = ShapeLaw::from_vertex(&v, true)?;
            let mut loc = self.my_loc.take().ok_or(Error::NotDone("BRepFill_Pipe"))?;
            let nb_sec = sec.nb_law();
            let mut sw = Sweep::new(&mut sec, &mut loc, true);
            sw.set_force_approx_c1(self.my_force_approx_c1);
            let build_res = sw.build(
                &mut self.my_reversed_edges,
                &mut self.my_tapes,
                &mut self.my_rails,
                TransitionStyle::Modified,
                self.my_continuity,
                ApproxStyle::Location,
                self.my_degmax,
                self.my_segmax,
            );
            result = sw.shape().clone();
            let err = sw.error_on_surface();
            let faces = sw.sub_shape().clone();
            let u_edges = sw.inter_faces().clone();
            let v_edges = sw.sections().clone();
            let tapes: Vec<_> = sw.tapes().to_vec();
        let _ = nb_sec;
            drop(sw);
            self.my_loc = Some(loc);
            build_res?;
            update_map(the_original_s, &result, &mut self.my_gen_map);
            self.my_error_on_surf = err;
            if v_edges.nb_rows() >= 1 && v_edges.nb_cols() >= 1 {
                self.my_first = v_edges.get(1, 1).clone();
                self.my_last = v_edges.get(1, v_edges.nb_cols()).clone();
            }
            self.build_history_from_grids(&faces, &u_edges, &v_edges, &tapes, the_original_s);
        } else if the_s.shape_type() == ShapeEnum::Wire {
            let w = topods::wire(&the_s)?;
            let mut sec = ShapeLaw::from_wire(&w, true)?;
            let mut loc = self.my_loc.take().ok_or(Error::NotDone("BRepFill_Pipe"))?;
            let nb_sec = sec.nb_law();
            let mut sw = Sweep::new(&mut sec, &mut loc, true);
            let wf = topods::wire(&the_first).unwrap_or_default();
            let wl = topods::wire(&the_last).unwrap_or_default();
            sw.set_bounds(&wf, &wl);
            sw.set_force_approx_c1(self.my_force_approx_c1);
            let build_res = sw.build(
                &mut self.my_reversed_edges,
                &mut self.my_tapes,
                &mut self.my_rails,
                TransitionStyle::Modified,
                self.my_continuity,
                ApproxStyle::Location,
                self.my_degmax,
                self.my_segmax,
            );
            result = sw.shape().clone();
            let err = sw.error_on_surface();
            let faces = sw.sub_shape().clone();
            let u_edges = sw.inter_faces().clone();
            let v_edges = sw.sections().clone();
            let tapes: Vec<_> = sw.tapes().to_vec();
        let _ = nb_sec;
            drop(sw);
            self.my_loc = Some(loc);
            build_res?;
            self.my_error_on_surf = err;

            if self.my_sections.is_none() {
                self.my_faces = Some(faces.clone());
                self.my_sections = Some(v_edges.clone());
                self.my_edges = Some(u_edges.clone());
            } else {
                self.my_faces = Some(concat_grids_rows(self.my_faces.as_ref().unwrap(), &faces));
                let cur_idx = self.my_sections.as_ref().unwrap().nb_rows() + 1;
                self.my_cur_index_of_section_edge = cur_idx;
                self.my_sections =
                    Some(concat_grids_rows(self.my_sections.as_ref().unwrap(), &v_edges));
                self.my_edges = Some(concat_grids_rows(self.my_edges.as_ref().unwrap(), &u_edges));
            }
            self.build_history_from_grids(&faces, &u_edges, &v_edges, &tapes, the_original_s);
        }

        if the_s.shape_type() == ShapeEnum::Face {
            let mut explo = Explorer::new(&result, ShapeEnum::Face, ShapeEnum::Shape);
            while explo.more() {
                let a_face = explo.current().reversed();
                self.rebuild_top_or_bottom_face(&a_face, true);
                explo.next();
            }
            if let Some(ref faces) = self.my_faces {
                for ii in initial_length + 1..=faces.nb_rows() {
                    for jj in 1..=faces.nb_cols() {
                        let fs = faces.get(ii, jj);
                        if fs.shape_type() == ShapeEnum::Face && !fs.is_null() {
                            bb.add(&result, fs)?;
                        }
                    }
                }
            }
            if !self.my_spine.as_shape().closed() && !the_last.is_null() {
                self.rebuild_top_or_bottom_face(&the_last, false);
                bb.add(&result, &the_last)?;
            }
            result.set_closed(true);
            let solid = orient_closed_solid_shell(&result)?;
            update_map(the_original_s, &solid, &mut self.my_gen_map);
            Ok(solid)
        } else {
            Ok(result)
        }
    }

    fn find_edge(&self, s: &Shape, e: &Edge, initial_length: &mut usize) -> Result<usize> {
        let mut result = 0usize;
        match s.shape_type() {
            ShapeEnum::Edge => {
                *initial_length += 1;
                if s.is_same(e.as_shape()) {
                    result = *initial_length;
                }
            }
            ShapeEnum::Wire => {
                let w = topods::wire(s)?;
                let sec = ShapeLaw::from_wire(&w, false)?;
                let nb_law = sec.nb_law();
                for ii in 1..=nb_law {
                    if e.as_shape().is_same(sec.edge_at(ii)?.as_shape()) {
                        result = *initial_length + ii;
                        break;
                    }
                }
                *initial_length += nb_law;
            }
            ShapeEnum::Face | ShapeEnum::Shell | ShapeEnum::Compound => {
                let mut it = TIterator::of(s);
                while it.more() && result == 0 {
                    result = self.find_edge(it.value(), e, initial_length)?;
                    it.next();
                }
            }
            ShapeEnum::Solid | ShapeEnum::CompSolid => {
                return Err(Error::Domain("BRepFill_Pipe::SOLID or COMPSOLID"));
            }
            _ => {}
        }
        Ok(result)
    }

    fn find_vertex(&self, s: &Shape, v: &Vertex, initial_length: &mut usize) -> Result<usize> {
        let mut result = 0usize;
        match s.shape_type() {
            ShapeEnum::Vertex => {
                *initial_length += 1;
                if s.is_same(v.as_shape()) {
                    result = *initial_length;
                }
            }
            ShapeEnum::Edge => {
                let e = topods::edge(s)?;
                let (mut vf, mut vl) = top_exp::vertices(&e, false);
                if s.orientation() == Orientation::Reversed {
                    std::mem::swap(&mut vf, &mut vl);
                }
                if vf.as_shape().is_same(v.as_shape()) {
                    result = *initial_length + 1;
                } else if vl.as_shape().is_same(v.as_shape()) {
                    result = *initial_length + 2;
                }
                *initial_length += 2;
            }
            ShapeEnum::Wire => {
                let w = topods::wire(s)?;
                let mut sec = ShapeLaw::from_wire(&w, false)?;
                let start = *initial_length + 1;
                *initial_length += sec.nb_law() + 1;
                for ii in start..=*initial_length {
                    if let Ok(sv) = sec.vertex(ii - start + 1, 0.0) {
                        if v.as_shape().is_same(sv.as_shape()) {
                            result = ii;
                            break;
                        }
                    }
                }
            }
            ShapeEnum::Face | ShapeEnum::Shell | ShapeEnum::Compound => {
                let mut it = TIterator::of(s);
                while it.more() && result == 0 {
                    result = self.find_vertex(it.value(), v, initial_length)?;
                    it.next();
                }
            }
            ShapeEnum::Solid | ShapeEnum::CompSolid => {
                return Err(Error::Domain("BRepFill_Pipe::SOLID or COMPSOLID"));
            }
            _ => {}
        }
        Ok(result)
    }

    fn define_real_segmax(&mut self) {
        let mut real_segmax = 0i32;
        let mut iter = TIterator::of(self.my_spine.as_shape());
        while iter.more() {
            if let Ok(e) = topods::edge(iter.value()) {
                let (c_opt, _, first, last) = tool::curve(&e);
                if let Some(mut c) = c_opt {
                    loop {
                        match c.as_ref() {
                            Curve::Trimmed(tc) => c = tc.basis_curve().clone(),
                            Curve::Offset(oc) => c = oc.basis_curve().clone(),
                            _ => break,
                        }
                    }
                    if let Curve::BSpline(bc) = c.as_ref() {
                        let nb_knots = bc.nb_knots();
                        let mut real_nb_knots = nb_knots;
                        if first > bc.first_parameter() {
                            let (i1, _) = bc.locate_u(first, p_confusion(), false);
                            real_nb_knots -= i1 - 1;
                        }
                        if last < bc.last_parameter() {
                            let (_, i2) = bc.locate_u(last, p_confusion(), false);
                            real_nb_knots -= nb_knots - i2;
                        }
                        real_segmax += (real_nb_knots - 1).max(0);
                    }
                }
            }
            iter.next();
        }
        if self.my_segmax < real_segmax {
            self.my_segmax = real_segmax;
        }
    }

    fn rebuild_top_or_bottom_face(&self, a_face: &Shape, is_top: bool) {
        let secs = match self.my_sections.as_ref() {
            Some(s) => s,
            None => return,
        };
        let index_of_section = if is_top { 1 } else { secs.nb_cols() };
        let bb = Builder;
        let face = match topods::face(a_face) {
            Ok(f) => f,
            Err(_) => return,
        };
        let mut itf = TIterator::of(a_face);
        while itf.more() {
            let a_wire = itf.value().clone();
            let mut init_edges = Vec::new();
            let mut res_edges = Vec::new();
            let mut itw = TIterator::of(&a_wire);
            while itw.more() {
                let an_edge = itw.value();
                for ii in self.my_cur_index_of_section_edge..=secs.nb_rows() {
                    let a_viso = secs.get(ii, index_of_section);
                    if an_edge.is_same(a_viso) {
                        init_edges.push(an_edge.clone());
                        res_edges.push(a_viso.clone());
                        break;
                    }
                }
                itw.next();
            }
            a_wire.set_free(true);
            for (init_e, res_e) in init_edges.iter().zip(res_edges.iter()) {
                let _ = bb.remove(&a_wire, init_e);
                if let Ok(re) = topods::edge(res_e) {
                    update_tol_from_top_or_bottom_pcurve(&face, &re);
                }
                let _ = bb.add(&a_wire, res_e);
            }
            itf.next();
        }
    }

    fn build_history_from_grids(
        &mut self,
        a_faces: &ShapeGrid,
        an_u_edges: &ShapeGrid,
        a_v_edges: &ShapeGrid,
        tapes: &[occt_topo::topods::Shell],
        the_section: &Shape,
    ) {
        if the_section.shape_type() == ShapeEnum::Wire {
            if let Ok(a_section) = topods::wire(the_section) {
                if let Ok(mut wexp_sec) = WireExplorer::new(&a_section) {
                    let mut inde = 0usize;
                    while wexp_sec.more() {
                        inde += 1;
                        let an_edge = wexp_sec.current().clone();
                        let _ = wexp_sec.next();
                        if tool::degenerated(&an_edge) {
                            continue;
                        }
                        if self.my_gen_map.contains_key(&shape_key(an_edge.as_shape())) {
                            continue;
                        }
                        let (v0, v1) = top_exp::vertices(&an_edge, false);
                        let mut u_idx = [inde, inde + 1];
                        if an_edge.as_shape().orientation() == Orientation::Reversed {
                            u_idx.swap(0, 1);
                        }
                        for (kk, v) in [v0, v1].iter().enumerate() {
                            let vk = shape_key(v.as_shape());
                            if self.my_gen_map.contains_key(&vk) {
                                continue;
                            }
                            let mut elist = Vec::new();
                            for jj in 1..=an_u_edges.nb_cols() {
                                let ue = an_u_edges.get(u_idx[kk], jj);
                                if !ue.is_null() {
                                    elist.push(ue.clone());
                                }
                            }
                            self.my_gen_map.insert(vk, elist);
                        }
                        let mut flist = Vec::new();
                        if let Some(tape) = tapes.get(inde - 1) {
                            let mut itsh = TIterator::of(tape.as_shape());
                            while itsh.more() {
                                flist.push(itsh.value().clone());
                                itsh.next();
                            }
                        }
                        self.my_gen_map.insert(shape_key(an_edge.as_shape()), flist);
                    }
                }
            }
        }

        // Subshapes of spine
        if let Ok(mut wexp) = WireExplorer::new(&self.my_spine) {
            let mut inde = 0usize;
            loop {
                let to_exit = !wexp.more();
                inde += 1;
                if !to_exit {
                    let e_spine = wexp.current().clone();
                    for i in 1..=a_faces.nb_rows() {
                        update_map(e_spine.as_shape(), a_faces.get(i, inde), &mut self.my_gen_map);
                    }
                }
                if !to_exit && inde <= a_v_edges.nb_cols() {
                    let v_spine = wexp.current_vertex().clone();
                    for i in 1..=a_v_edges.nb_rows() {
                        let vs = a_v_edges.get(i, inde);
                        if vs.is_null() {
                            continue;
                        }
                        if vs.shape_type() == ShapeEnum::Edge || vs.shape_type() == ShapeEnum::Face
                        {
                            update_map(v_spine.as_shape(), vs, &mut self.my_gen_map);
                        } else {
                            let mut itv = TIterator::of(vs);
                            while itv.more() {
                                let sub = itv.value();
                                if sub.shape_type() == ShapeEnum::Edge
                                    || sub.shape_type() == ShapeEnum::Face
                                {
                                    update_map(v_spine.as_shape(), sub, &mut self.my_gen_map);
                                } else {
                                    let mut itw = TIterator::of(sub);
                                    while itw.more() {
                                        update_map(
                                            v_spine.as_shape(),
                                            itw.value(),
                                            &mut self.my_gen_map,
                                        );
                                        itw.next();
                                    }
                                }
                                itv.next();
                            }
                        }
                    }
                }
                if to_exit {
                    break;
                }
                let _ = wexp.next();
            }
        }
    }
}

/// Keep `Arc` import used if Curve::BSpline path changes.
#[allow(dead_code)]
fn _arc_check<T>(_: Arc<T>) {}
