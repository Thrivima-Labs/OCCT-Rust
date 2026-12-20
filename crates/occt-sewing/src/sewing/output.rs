//! EdgeProcessing (free wires too small to keep made degenerated), CreateSewedShape, EdgeRegularity,
//! SameParameterShape and CreateOutputInformations.

use occt_brepbuilder2::brep_lib;
use occt_brepbuilder2::gcpnts::AbscissaPoint;
use occt_geom::{GeomAdaptorCurve, GeomCurve};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Explorer, Orientation, Shape, ShapeEnum};

use super::cutting::curve_located;
use super::merging::replace_edge;
use super::{bind, edge, face, vertex, List, Sewing};
use crate::quilt::Quilt;
use crate::Result;

const SHAPE: ShapeEnum = ShapeEnum::Shape;

/// GetSeqEdges: the free edges connected to `e` through their vertices, inserted before it (from its first
/// vertex) or after it (from the others), depth first.
fn get_seq_edges(e: &Shape, seq: &mut List, vert_edge: &IndexedDataMapOfShape<List>) {
    let mut num_v = 0;
    for v1 in TIter::new(e, false, true) {
        num_v += 1;
        let Some(list) = vert_edge.seek(&v1) else { continue };
        for edge1 in list {
            if edge1.is_same(e) {
                continue;
            }
            let mut contained = false;
            let mut index = 1;
            let mut i = 1;
            while i <= seq.len() && !contained {
                contained = seq[i - 1].is_same(edge1);
                if !contained && seq[i - 1].is_same(e) {
                    index = i;
                }
                i += 1;
            }
            if !contained {
                if num_v == 1 {
                    seq.insert(index - 1, edge1.clone());
                } else {
                    seq.insert(index, edge1.clone());
                }
                get_seq_edges(edge1, seq, vert_edge);
            }
        }
    }
}

/// IsDegeneratedWire: every edge is shorter than its vertex tolerances, or the whole wire is shorter than the
/// tolerances of its two ends.
fn is_degenerated_wire(wire: &Shape) -> Result<bool> {
    if wire.shape_type() != ShapeEnum::Wire {
        return Ok(false);
    }
    let mut v1 = Shape::default();
    let mut v2 = Shape::default();
    let mut wire_length = 0.0;
    let mut nume = 0;
    let mut is_small = 0;
    for es in TIter::new(wire, false, true) {
        nume += 1;
        let e = edge(&es);
        let (ve1, ve2) = top_exp::vertices(&e, false);
        let (ve1, ve2): (Shape, Shape) = (ve1.into(), ve2.into());
        if nume == 1 {
            v1 = ve1.clone();
            v2 = ve2.clone();
        } else {
            if ve1.is_same(&v1) {
                v1 = ve2.clone();
            } else if ve1.is_same(&v2) {
                v2 = ve2.clone();
            }
            if ve2.is_same(&v1) {
                v1 = ve1.clone();
            } else if ve2.is_same(&v2) {
                v2 = ve1.clone();
            }
        }
        let (c3d, first, last) = curve_located(&e)?;
        if let Some(c3d) = c3d {
            let pfirst = c3d.d0(first)?;
            let plast = c3d.d0(last)?;
            let pmid = c3d.d0((first + last) * 0.5)?;
            let length = if pfirst.distance(&plast) > pfirst.distance(&pmid) {
                pfirst.distance(&plast)
            } else {
                let ca = GeomAdaptorCurve::new(&c3d)?;
                AbscissaPoint::length(&ca, first, last, None)?
            };
            let tole = bt::tolerance_vertex(&vertex(&ve1)) + bt::tolerance_vertex(&vertex(&ve2));
            if length <= tole {
                is_small += 1;
            }
            wire_length += length;
        }
    }
    if is_small == nume {
        return Ok(true);
    }
    let tol = bt::tolerance_vertex(&vertex(&v1)) + bt::tolerance_vertex(&vertex(&v2));
    Ok(wire_length <= tol)
}

/// DegeneratedSection: an empty copy of the section made degenerated, on one vertex (one of its own when they
/// are close, else a new one at its middle point), keeping its pcurve on the face.
fn degenerated_section(section: &Shape, fc: &Shape) -> Result<Shape> {
    let sec = edge(section);
    if bt::degenerated(&sec) {
        return Ok(section.clone());
    }
    let b = Builder;
    let (c3d, first, last) = curve_located(&sec)?;
    let Some(c3d) = c3d else {
        b.degenerated(&sec, true)?;
        return Ok(section.clone());
    };
    let (v1, v2) = top_exp::vertices(&sec, false);
    let p1 = bt::pnt(&v1);
    let p3 = bt::pnt(&v2);
    let p2 = c3d.d0(0.5 * (first + last))?;
    let mut e: Shape = section.clone();
    e.empty_copy();
    if v1.is_same(&v2) {
        let an = e.oriented(Orientation::Forward);
        b.add(&an, &v1.oriented(Orientation::Forward))?;
        b.add(&an, &v2.oriented(Orientation::Reversed))?;
    } else {
        let new_vertex: Shape = if p1.distance(&p3) < bt::tolerance_vertex(&v1) {
            v1.clone().into()
        } else if p1.distance(&p3) < bt::tolerance_vertex(&v2) {
            v2.clone().into()
        } else {
            let d1 = bt::tolerance_vertex(&v1) + p2.distance(&p1);
            let d2 = bt::tolerance_vertex(&v2) + p2.distance(&p3);
            b.make_vertex(&p2, d1.max(d2)).into()
        };
        let an = e.oriented(Orientation::Forward);
        b.add(&an, &new_vertex.oriented(Orientation::Forward))?;
        b.add(&an, &new_vertex.oriented(Orientation::Reversed))?;
    }
    let (first, last) = bt::range(&sec);
    let ee = edge(&e);
    b.range(&edge(&e.oriented(Orientation::Forward)), first, last, false)?;
    b.degenerated(&ee, true)?;
    if !fc.is_null() {
        let f = face(fc);
        let (c2dt, _, _, _) = bt::curve_on_surface(&sec, &f);
        b.update_edge_curve(&ee, None, &occt_topo::Location::default(), 0.)?;
        let (c2dn, _, _, _) = bt::curve_on_surface(&ee, &f);
        if c2dn.is_none() {
            b.update_edge_pcurve_face(&ee, c2dt, &f, 0.)?;
        }
    }
    Ok(e)
}

impl Sewing {
    /// GetFreeWires: the free edges chained into wires through their vertices.
    fn get_free_wires(&self, map_free: &mut IndexedMapOfShape, seq_wires: &mut List) -> Result<()> {
        // VertEdge is a DataMap (looked up only).
        let mut vert_edge: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
        let mut seq_free: List = Vec::new();
        for i in 1..=map_free.extent() {
            let e = map_free.find_key(i).clone();
            seq_free.push(e.clone());
            for v in TIter::new(&e, false, true) {
                match vert_edge.change_seek(&v) {
                    Some(l) => l.push(e.clone()),
                    None => {
                        vert_edge.add(&v, vec![e.clone()]);
                    }
                }
            }
        }
        let b = Builder;
        for e in &seq_free {
            if !map_free.contains(e) {
                continue;
            }
            let mut seq: List = vec![e.clone()];
            get_seq_edges(e, &mut seq, &vert_edge);
            let wire: Shape = b.make_wire().into();
            for s in &seq {
                b.add(&wire, s)?;
                map_free.remove_key(s);
            }
            seq_wires.push(wire);
            if map_free.is_empty() {
                break;
            }
        }
        Ok(())
    }

    /// EdgeProcessing: the free sections and bounds chained into wires; a wire too small to keep has its edges
    /// made degenerated.
    pub(crate) fn edge_processing(&mut self) -> Result<()> {
        let mut map_free = IndexedMapOfShape::new();
        // EdgeFace is a DataMap (looked up only).
        let mut edge_face: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
        for ib in 1..=self.bound_faces.extent() {
            let bound = self.bound_faces.find_key(ib).clone();
            let list_faces = self.bound_faces.find_from_index(ib).clone();
            if list_faces.len() != 1 {
                continue;
            }
            if let Some(secs) = self.bound_sections.seek(&bound).cloned() {
                for s in &secs {
                    if !self.merged_edges.contains(s) {
                        let e = self.reshape.apply(s, SHAPE)?;
                        if !map_free.contains(&e) {
                            bind(&mut edge_face, &e, list_faces[0].clone());
                            map_free.add(&e);
                        }
                    }
                }
            } else if !self.merged_edges.contains(&bound) {
                let e = self.reshape.apply(&bound, SHAPE)?;
                if !map_free.contains(&e) {
                    bind(&mut edge_face, &e, list_faces[0].clone());
                    map_free.add(&e);
                }
            }
        }
        if map_free.is_empty() {
            return Ok(());
        }
        let mut seq_wires: List = Vec::new();
        self.get_free_wires(&mut map_free, &mut seq_wires)?;
        for wire in &seq_wires {
            if !is_degenerated_wire(wire)? {
                continue;
            }
            for ie in TIter::new(wire, false, true) {
                let e = self.reshape.apply(&ie, SHAPE)?;
                let fc = edge_face.seek(&e).cloned().unwrap_or_default();
                let degedge = degenerated_section(&e, &fc)?;
                if degedge.is_null() {
                    continue;
                }
                if !degedge.is_same(&e) {
                    replace_edge(&e, &degedge, &mut self.reshape)?;
                }
                if bt::degenerated(&edge(&degedge)) {
                    self.degenerated.add(&degedge);
                }
            }
        }
        Ok(())
    }

    /// EdgeRegularity: the continuity of each merged edge between its two faces in the sewn shape. OCCT walks
    /// the merged-edge map in address order; each step touches only its own edge, so the order does not show.
    pub(crate) fn edge_regularity(&mut self) -> Result<()> {
        let mut map_ef = occt_topo::IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(&self.sewed_shape, ShapeEnum::Edge, ShapeEnum::Face, &mut map_ef);
        let merged: Vec<Shape> = self.merged_edges.iter().cloned().collect();
        for me in &merged {
            let e = edge(&self.reshape.apply(me, SHAPE)?);
            if let Some(faces) = map_ef.seek(&e) {
                if faces.len() == 2 {
                    let (f1, f2) = (face(&faces[0]), face(&faces[faces.len() - 1]));
                    brep_lib::encode_regularity_edge(&e, &f1, &f2, 1.0e-10)?;
                }
            }
        }
        self.merged_edges.clear();
        Ok(())
    }

    /// CreateSewedShape: the shapes rebuilt through the replacements and glued into shells (BRepTools_Quilt);
    /// shells of one face give the face; in non-manifold mode the shells sharing edges are merged. A single
    /// component is returned alone, several in a compound.
    pub(crate) fn create_sewed_shape(&mut self) -> Result<()> {
        let mut quilt = Quilt::new();
        let is_local = !self.shape.is_null();
        if is_local {
            let s = self.shape.clone();
            let ns = self.reshape.apply(&s, SHAPE)?;
            quilt.add(&ns)?;
        }
        for i in 1..=self.old_shapes.extent() {
            let mut sh = self.old_shapes.find_from_index(i).clone();
            if !sh.is_null() {
                sh = self.reshape.apply(&sh, SHAPE)?;
                *self.old_shapes.change_from_index(i) = sh.clone();
                if !is_local {
                    quilt.add(&sh)?;
                }
            }
        }
        let new_shape = quilt.shells()?;
        let mut numsh = 0;
        let mut old_shells = IndexedMapOfShape::new();
        let b = Builder;
        let comp: Shape = b.make_compound().into();
        for sh0 in TIter::new(&new_shape, false, true) {
            let mut sh = sh0.clone();
            let mut has_edges = false;
            if sh.shape_type() == ShapeEnum::Shell {
                if self.nonmanifold {
                    has_edges = !old_shells.contains(&sh);
                } else {
                    let (fc, numf) = first_faces(&sh);
                    if numf == 1 {
                        b.add(&comp, &fc)?;
                    } else if numf > 1 {
                        b.add(&comp, &sh)?;
                    }
                    if numf > 0 {
                        numsh += 1;
                    }
                }
            } else if sh.shape_type() == ShapeEnum::Face {
                if self.nonmanifold {
                    let ss: Shape = b.make_shell().into();
                    b.add(&ss, &sh)?;
                    sh = ss;
                    has_edges = true;
                } else {
                    b.add(&comp, &sh)?;
                    numsh += 1;
                }
            } else {
                b.add(&comp, &sh)?;
                numsh += 1;
            }
            if has_edges {
                old_shells.add(&sh);
            }
        }
        if self.nonmanifold {
            let nb_old = old_shells.extent();
            if nb_old == 1 {
                let sh = old_shells.find_key(1).clone();
                let (fc, numf) = first_faces(&sh);
                if numf == 1 {
                    b.add(&comp, &fc)?;
                } else if numf > 1 {
                    b.add(&comp, &sh)?;
                }
                if numf > 0 {
                    numsh += 1;
                }
            } else if nb_old > 0 {
                let mut index_merged: Vec<bool> = vec![false; nb_old + 1];
                let mut nb_merged = 0;
                while nb_merged < nb_old {
                    let mut new_shell = Shape::default();
                    let mut new_edges = MapOfShape::new();
                    for i in 1..=nb_old {
                        if index_merged[i] {
                            continue;
                        }
                        let shell = old_shells.find_key(i).clone();
                        if new_shell.is_null() {
                            new_shell = b.make_shell().into();
                            for c in TIter::of(&shell) {
                                b.add(&new_shell, &c)?;
                            }
                            for e in Explorer::find(&shell, ShapeEnum::Edge) {
                                new_edges.add(&e);
                            }
                            index_merged[i] = true;
                            nb_merged += 1;
                        } else {
                            let shared = Explorer::find(&shell, ShapeEnum::Edge).any(|e| new_edges.contains(&e));
                            if shared {
                                for e in Explorer::find(&shell, ShapeEnum::Edge) {
                                    new_edges.add(&e);
                                }
                                for f in Explorer::find(&shell, ShapeEnum::Face) {
                                    b.add(&new_shell, &f)?;
                                }
                                index_merged[i] = true;
                                nb_merged += 1;
                            }
                        }
                    }
                    let (fc, numf) = first_faces(&new_shell);
                    if numf == 1 {
                        b.add(&comp, &fc)?;
                    } else if numf > 1 {
                        b.add(&comp, &new_shell)?;
                    }
                    if numf > 0 {
                        numsh += 1;
                    }
                }
            }
        }
        self.sewed_shape = if numsh == 1 {
            std::iter::Iterator::next(&mut TIter::new(&comp, false, true)).unwrap_or_default()
        } else {
            comp
        };
        Ok(())
    }

    /// SameParameterShape: BRepLib::SameParameter(edge, its tolerance) on every edge of the sewn shape (failures
    /// are skipped).
    pub(crate) fn same_parameter_shape(&mut self) -> Result<()> {
        if !self.same_parameter_mode {
            return Ok(());
        }
        let edges: Vec<Shape> = Explorer::find(&self.sewed_shape, ShapeEnum::Edge).collect();
        for s in &edges {
            let sec: Edge = edge(s);
            if let Err(e) = brep_lib::same_parameter_edge(&sec, bt::tolerance_edge(&sec)) {
                self.swallow(e.into());
            }
        }
        Ok(())
    }

    /// CreateOutputInformations: each edge of the reshaped bounds with the sections it came from: one section
    /// makes a free (or degenerated) edge, two a contiguous edge, more a multiple edge; then the sections bound
    /// to their bound for the contiguous edges.
    pub(crate) fn create_output_informations(&mut self) -> Result<()> {
        let mut edge_sections: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
        for i in 1..=self.bound_faces.extent() {
            let bound = self.bound_faces.find_key(i).clone();
            let lsect: List = self.bound_sections.seek(&bound).cloned().unwrap_or_default();
            let ab = self.reshape.apply(&bound, SHAPE)?;
            let edges: Vec<Shape> = Explorer::find(&ab, ShapeEnum::Edge).collect();
            for e in &edges {
                let mut sec = bound.clone();
                for section in &lsect {
                    if e.is_same(&self.reshape.apply(section, SHAPE)?) {
                        sec = section.clone();
                        break;
                    }
                }
                match edge_sections.change_seek(e) {
                    Some(l) => l.push(sec),
                    None => {
                        edge_sections.add(e, vec![sec]);
                    }
                }
            }
        }
        for i in 1..=edge_sections.extent() {
            let e = edge_sections.find_key(i).clone();
            let ls = edge_sections.find_from_index(i).clone();
            if ls.len() == 1 {
                if bt::degenerated(&edge(&e)) {
                    self.degenerated.add(&e);
                } else {
                    self.free_edges.add(&e);
                }
            } else if ls.len() == 2 {
                if !self.contigous_edges.contains(&e) {
                    self.contigous_edges.add(&e, ls);
                }
            } else {
                self.multiple_edges.add(&e);
            }
        }
        for i in 1..=self.bound_faces.extent() {
            let bound = self.bound_faces.find_key(i).clone();
            let Some(secs) = self.bound_sections.seek(&bound).cloned() else { continue };
            for section in &secs {
                if !self.merged_edges.contains(section) {
                    continue;
                }
                let nedge = self.reshape.apply(section, SHAPE)?;
                if nedge.is_null() {
                    continue;
                }
                if !bound.is_same(section) && self.contigous_edges.contains(&nedge) {
                    bind(&mut self.contig_sec_bound, section, bound.clone());
                }
            }
        }
        Ok(())
    }
}

/// The first face of a shape and the number of faces (counting stops at 2).
fn first_faces(s: &Shape) -> (Shape, i32) {
    let mut fc = Shape::default();
    let mut numf = 0;
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() && numf < 2 {
        fc = ex.current().clone();
        numf += 1;
        ex.next();
    }
    (fc, numf)
}
