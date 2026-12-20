//! FaceAnalysis and FindFreeBoundaries.

use occt_geom::GeomCurve;
use occt_gp::{precision, Pnt, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Explorer, Orientation, Shape, ShapeEnum};

use super::{edge, face, vertex, List, Sewing};
use crate::{Error, Result};

impl Sewing {
    /// FaceAnalysis: an edge whose 3D curve stays within MinTolerance/2 of its middle point is made degenerated
    /// (its vertices glued); a face whose edges are all degenerated is removed (recorded in the deleted faces).
    pub(crate) fn face_analysis(&mut self) -> Result<()> {
        if !self.shape.is_null() && self.old_shapes.is_empty() {
            let s = self.shape.clone();
            self.add(&s)?;
            self.shape = Shape::default();
        }
        let b = Builder;
        let mut small_edges = MapOfShape::new();
        let mut glued: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
        for i in 1..=self.old_shapes.extent() {
            let os = self.old_shapes.find_from_index(i).clone();
            for fsh in Explorer::find(&os, ShapeEnum::Face) {
                let fc = face(&fsh);
                let mut nb_edges = 0;
                let mut nb_small = 0;
                let nface = fsh.empty_copied().oriented(Orientation::Forward);
                let mut is_face_changed = false;
                for wsh in TIter::of(&fsh.oriented(Orientation::Forward)) {
                    if wsh.shape_type() != ShapeEnum::Wire {
                        continue;
                    }
                    let nwire = wsh.empty_copied().oriented(Orientation::Forward);
                    let mut is_wire_changed = false;
                    for esh in TIter::of(&wsh.oriented(Orientation::Forward)) {
                        let e = edge(&esh);
                        nb_edges += 1;
                        if bt::degenerated(&e) {
                            b.add(&nwire, &esh)?;
                            self.degenerated.add(&esh);
                            nb_small += 1;
                            continue;
                        }
                        let mut is_small = small_edges.contains(&esh);
                        if !is_small {
                            let (c3d, first, last) = bt::curve_transformed(&e)?;
                            if let Some(c3d) = c3d {
                                const NPT: i32 = 5;
                                let cp =
                                    Pnt((c3d.d0(first)?.0 + c3d.d0(last)?.0) * 0.5);
                                let mut maxdist = 0.0f64;
                                let delta = (last - first) / (NPT - 1) as f64;
                                for idx in 0..NPT {
                                    let dist = cp.distance(&c3d.d0(first + idx as f64 * delta)?);
                                    if maxdist < dist {
                                        maxdist = dist;
                                    }
                                }
                                is_small = 2. * maxdist <= self.min_tolerance;
                            }
                            if is_small {
                                small_edges.add(&esh);
                                let (v1, v2) = top_exp::vertices(&e, false);
                                let (v1, v2): (Shape, Shape) = (v1.into(), v2.into());
                                let nv1 = self.reshape.apply(&v1, ShapeEnum::Shape)?;
                                let nv2 = self.reshape.apply(&v2, ShapeEnum::Shape)?;
                                if !nv1.is_same(&v1) {
                                    if !nv2.is_same(&v2) {
                                        if !nv1.is_same(&nv2) {
                                            let l2 = glued
                                                .seek(&nv2)
                                                .cloned()
                                                .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::FindFromKey"))?;
                                            for v in &l2 {
                                                self.reshape.replace(v, &nv1.oriented(v.orientation()));
                                                glued
                                                    .change_seek(&nv1)
                                                    .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                                                    .push(v.clone());
                                            }
                                            super::remove_key(&mut glued, &nv2);
                                        }
                                    } else {
                                        glued
                                            .change_seek(&nv1)
                                            .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                                            .push(v2.clone());
                                        self.reshape.replace(&v2, &nv1.oriented(v2.orientation()));
                                    }
                                } else if !nv2.is_same(&v2) {
                                    glued
                                        .change_seek(&nv2)
                                        .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                                        .push(v1.clone());
                                    self.reshape.replace(&v1, &nv2.oriented(v1.orientation()));
                                } else if !v1.is_same(&v2) {
                                    let nv: Shape = b.make_vertex_empty().into();
                                    glued.add(&nv, vec![v1.clone(), v2.clone()]);
                                    self.reshape.replace(&v1, &nv.oriented(v1.orientation()));
                                    self.reshape.replace(&v2, &nv.oriented(v2.orientation()));
                                }
                            }
                        }
                        if is_small {
                            nb_small += 1;
                            let fedge = edge(&esh.oriented(Orientation::Forward));
                            let (c2d, pfirst, plast, _) = bt::curve_on_surface(&fedge, &fc);
                            if c2d.is_some() {
                                let nedge = b.make_edge_empty();
                                b.update_edge_pcurve_face(&nedge, c2d, &fc, precision::confusion())?;
                                b.range(&nedge, pfirst, plast, false)?;
                                b.degenerated(&nedge, true)?;
                                let (v1, v2) = top_exp::vertices(&fedge, false);
                                let a1 = self.reshape.apply(&v1, ShapeEnum::Shape)?.oriented(v1.orientation());
                                b.add(&nedge, &a1)?;
                                let a2 = self.reshape.apply(&v2, ShapeEnum::Shape)?.oriented(v2.orientation());
                                b.add(&nedge, &a2)?;
                                b.add(&nwire, &nedge.oriented(esh.orientation()))?;
                                self.degenerated.add(&nedge);
                            }
                            is_wire_changed = true;
                        } else {
                            b.add(&nwire, &esh)?;
                        }
                    }
                    if is_wire_changed {
                        b.add(&nface, &nwire.oriented(wsh.orientation()))?;
                        is_face_changed = true;
                    } else {
                        b.add(&nface, &wsh)?;
                    }
                }
                if nb_small == nb_edges {
                    self.little_face.add(&fsh);
                    self.reshape.remove(&fsh);
                } else if is_face_changed {
                    self.reshape.replace(&fsh, &nface.oriented(fsh.orientation()));
                }
            }
        }

        // Update the glued vertices: the mean point, with a tolerance covering every vertex glued.
        for i in 1..=glued.extent() {
            let vnew = vertex(glued.find_key(i));
            let vlist = glued.find_from_index(i);
            let mut coord = XYZ::new(0., 0., 0.);
            let mut nb = 0;
            for v in vlist {
                coord += bt::pnt(&vertex(v)).0;
                nb += 1;
            }
            if nb > 0 {
                let vp = Pnt(coord.divided(nb as f64));
                let mut tol = 0.0f64;
                let mut mtol = 0.0f64;
                for v in vlist {
                    let mut vtol = bt::tolerance_vertex(&vertex(v));
                    if mtol < vtol {
                        mtol = vtol;
                    }
                    vtol = vp.distance(&bt::pnt(&vertex(v)));
                    if tol < vtol {
                        tol = vtol;
                    }
                }
                b.update_vertex(&vnew, &vp, tol + mtol)?;
            }
        }

        for i in 1..=self.old_shapes.extent() {
            let s = self.old_shapes.find_from_index(i).clone();
            let n = self.reshape.apply(&s, ShapeEnum::Shape)?;
            *self.old_shapes.change_from_index(i) = n;
        }
        Ok(())
    }

    /// FindFreeBoundaries: the bounds (edges of one face, or of any number of faces in non-manifold mode, or of
    /// none in floating-edges mode) with their faces, and their vertices as the first nodes.
    pub(crate) fn find_free_boundaries(&mut self) -> Result<()> {
        let mut new_shapes = IndexedMapOfShape::new();
        if !self.shape.is_null() {
            if self.old_shapes.is_empty() {
                let s = self.shape.clone();
                self.add(&s)?;
                self.shape = Shape::default();
            } else {
                let s = self.shape.clone();
                let ns = self.reshape.apply(&s, ShapeEnum::Shape)?;
                if !ns.is_null() {
                    new_shapes.add(&ns);
                }
            }
        }
        let mut edge_faces: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
        for i in 1..=self.old_shapes.extent() {
            let s = self.old_shapes.find_from_index(i).clone();
            if s.is_null() {
                continue;
            }
            new_shapes.add(&s);
            for e in Explorer::find(&s, ShapeEnum::Edge) {
                if !edge_faces.contains(&e) {
                    edge_faces.add(&e, Vec::new());
                }
            }
        }
        let mut map_faces = MapOfShape::new();
        for i in 1..=new_shapes.extent() {
            let ns = new_shapes.find_key(i).clone();
            for f in Explorer::find(&ns, ShapeEnum::Face) {
                if map_faces.contains(&f) {
                    continue;
                }
                map_faces.add(&f);
                for w in TIter::of(&f) {
                    if w.shape_type() != ShapeEnum::Wire {
                        continue;
                    }
                    for e in TIter::of(&w) {
                        if let Some(l) = edge_faces.change_seek(&e) {
                            l.push(f.clone());
                        }
                    }
                }
            }
        }
        let b = Builder;
        for i in 1..=edge_faces.extent() {
            let list_faces = edge_faces.find_from_index(i).clone();
            let nb_faces = list_faces.len();
            let mut e = edge_faces.find_key(i).clone();
            if e.orientation() == Orientation::Internal {
                continue;
            }
            let mut is_seam = false;
            if nb_faces == 1 {
                let f = face(&list_faces[0]);
                is_seam = bt::is_closed_on_face(&edge(&e), &f);
                if is_seam {
                    // A seam of a face alone: rebuilt with one pcurve (the one of the edge's orientation).
                    let ne = e.empty_copied();
                    for v in TIter::of(&e) {
                        b.add(&ne, &v)?;
                    }
                    let (c2dold, first2d, last2d, _) = bt::curve_on_surface(&edge(&e), &f);
                    let nee = edge(&ne);
                    b.update_edge_pcurves_face(&nee, None, None, &f, 0.)?;
                    b.update_edge_pcurve_face(&nee, c2dold, &f, 0.)?;
                    let (af, al) = bt::range(&edge(&e));
                    b.range(&nee, af, al, false)?;
                    b.range_face(&nee, &f, first2d, last2d)?;
                    self.reshape.replace(&e, &ne);
                    e = ne;
                    is_seam = false;
                }
            }
            let is_bound_float = self.floating_edges_mode && nb_faces == 0;
            let is_bound = self.face_mode && ((self.nonmanifold && nb_faces > 0) || (nb_faces == 1 && !is_seam));
            if is_bound || is_bound_float {
                if bt::degenerated(&edge(&e)) {
                    continue;
                }
                self.bound_faces.add(&e, list_faces);
                let (vf, vl) = top_exp::vertices(&edge(&e), false);
                if vf.is_null() || vl.is_null() {
                    continue;
                }
                if vf.orientation() == Orientation::Internal || vl.orientation() == Orientation::Internal {
                    continue;
                }
                let (vf, vl): (Shape, Shape) = (vf.into(), vl.into());
                let m = if is_bound { &mut self.vertex_node } else { &mut self.vertex_node_free };
                if !m.contains(&vf) {
                    m.add(&vf, vf.clone());
                }
                if !m.contains(&vl) {
                    m.add(&vl, vl.clone());
                }
            }
        }
        Ok(())
    }
}

