//! BRepTools_Quilt (TKBRep/BRepTools/BRepTools_Quilt.cxx): glues faces sharing edges into shells.
//!
//! Add() binds every face (and the loose wires, edges and vertices) of a shape to itself, or to a copy when one of
//! its edges or vertices was bound by Bind() to another one. Shells() then groups the faces into shells along their
//! shared edges, orienting each face consistently with the shell (a shell whose faces cannot all be oriented is
//! marked not Orientable, one with a free edge not Closed).
//!
//! One difference from OCCT: the loose (non-face) shapes are added to the result in the order they were bound;
//! OCCT walks an NCollection_Map of them, i.e. in the order of their TShape addresses, which changes from run to
//! run. It only shows with two loose shapes or more (see docs/occt-sewing.md).

use occt_topo::brep::tool as bt;
use occt_topo::top_tools::{IndexedDataMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Explorer, Orientation, Shape, ShapeEnum, Vertex};

use crate::Result;

/// BRepTools_Quilt
#[derive(Default)]
pub struct Quilt {
    bounds: IndexedDataMapOfShape<Shape>,
    has_copy: bool,
}

/// NeedCopied: a direct sub-shape is bound.
fn need_copied(s: &Shape, bounds: &IndexedDataMapOfShape<Shape>) -> bool {
    TIter::of(s).any(|c| bounds.contains(&c))
}

/// CopyShape(E): an empty copy of the edge with its bound vertices replaced, bound to the edge.
fn copy_shape(e: &Shape, bounds: &mut IndexedDataMapOfShape<Shape>) -> Result<()> {
    let b = Builder;
    let mut ne = e.empty_copied();
    ne.set_orientation(Orientation::Forward);
    for v in TIter::new(e, false, true) {
        match bounds.seek(&v) {
            Some(nv) => {
                let nv = nv.oriented(v.orientation());
                b.add(&ne, &nv)?
            }
            None => b.add(&ne, &v)?,
        }
    }
    let ee = Edge::from_shape_unchecked(e.clone());
    let (f, l) = bt::range(&ee);
    b.range(&Edge::from_shape_unchecked(ne.clone()), f, l, false)?;
    bounds.add(e, ne.oriented(Orientation::Forward));
    Ok(())
}

impl Quilt {
    pub fn new() -> Self {
        Quilt::default()
    }

    /// Add(S)
    pub fn add(&mut self, s: &Shape) -> Result<()> {
        if self.bounds.contains(s) {
            return Ok(());
        }
        let b = Builder;
        for w in Explorer::new(s, ShapeEnum::Wire, ShapeEnum::Face) {
            self.bounds.add(&w, w.clone());
        }
        for e in Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Wire) {
            self.bounds.add(&e, e.clone());
        }
        for v in Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Edge) {
            self.bounds.add(&v, v.clone());
        }
        for f in Explorer::find(s, ShapeEnum::Face) {
            let mut copy_face = false;
            if self.has_copy {
                for e in Explorer::find(&f, ShapeEnum::Edge) {
                    if self.bounds.contains(&e) {
                        copy_face = true;
                    } else if need_copied(&e, &self.bounds) {
                        copy_face = true;
                        copy_shape(&e, &mut self.bounds)?;
                    }
                }
            }
            let mut nf = f.clone();
            if copy_face {
                let face = occt_topo::Face::from_shape_unchecked(f.clone());
                nf.empty_copy();
                nf.set_orientation(Orientation::Forward);
                for w in TIter::new(&f, false, true) {
                    let nw = b.make_wire();
                    for e in TIter::new(&w, false, true) {
                        let mut oe = e.orientation();
                        if let Some(ne) = self.bounds.seek(&e).cloned() {
                            let ne = Edge::from_shape_unchecked(ne);
                            let ee = Edge::from_shape_unchecked(e.clone());
                            let (ce, mut ufirst, mut ulast, _) = bt::curve_on_surface(&ee, &face);
                            if ne.orientation() == Orientation::Forward {
                                b.update_edge_pcurve_face(&ne, ce, &face, bt::tolerance_edge(&ee))?;
                            } else {
                                oe = oe.reverse();
                                // OCCT dereferences the pcurve: a missing one would crash it.
                                let ce = ce.ok_or(crate::Error::NoSuchObject("BRepTools_Quilt::Add: no pcurve"))?;
                                let nce = std::sync::Arc::new(ce.reversed());
                                b.update_edge_pcurve_face(&ne, Some(nce), &face, bt::tolerance_edge(&ee))?;
                                let tmp = ufirst;
                                ufirst = occt_geom::geom2d::GeomCurve2d::reversed_parameter(ce.as_ref(), ulast);
                                ulast = occt_geom::geom2d::GeomCurve2d::reversed_parameter(ce.as_ref(), tmp);
                            }
                            b.range_face(&ne, &face, ufirst, ulast)?;
                            b.add(&nw, &ne.oriented(oe))?;
                        } else {
                            b.add(&nw, &e)?;
                        }
                    }
                    let nw = nw.oriented(w.orientation());
                    b.add(&nf, &nw)?;
                }
                nf.set_orientation(f.orientation());
            }
            self.bounds.add(&f, nf);
        }
        Ok(())
    }

    /// Bind(Vold, Vnew)
    pub fn bind_vertex(&mut self, vold: &Vertex, vnew: &Vertex) {
        if !self.bounds.contains(vold) {
            self.bounds.add(vold, vnew.as_shape().clone());
        }
    }

    /// Bind(Eold, Enew)
    pub fn bind_edge(&mut self, eold: &Edge, enew: &Edge) -> Result<()> {
        if self.bounds.contains(eold) {
            return Ok(());
        }
        let mut enew2: Shape = enew.as_shape().clone();
        if self.is_copied(enew) {
            enew2 = self.copy(enew)?.clone();
            enew2.set_orientation(enew.orientation());
        }
        if eold.orientation() != enew2.orientation() {
            self.bounds.add(&eold.oriented(Orientation::Forward), enew2.oriented(Orientation::Reversed));
        } else {
            self.bounds.add(&eold.oriented(Orientation::Forward), enew2.oriented(Orientation::Forward));
        }
        for vo in TIter::of(eold) {
            if !self.bounds.contains(&vo) {
                let o = vo.orientation();
                for vn in TIter::of(&enew2) {
                    if vn.orientation() == o {
                        let mut vnew = vn.clone();
                        if self.is_copied(&vnew) {
                            vnew = self.copy(&vnew)?.clone();
                        }
                        self.bounds.add(&vo, vnew);
                        break;
                    }
                }
            }
        }
        self.has_copy = true;
        Ok(())
    }

    /// IsCopied(S)
    pub fn is_copied(&self, s: &Shape) -> bool {
        match self.bounds.seek(s) {
            Some(n) => !s.is_same(n),
            None => false,
        }
    }

    /// Copy(S): Err(NoSuchObject) when S is not copied (a check that release OCCT compiles out).
    pub fn copy(&self, s: &Shape) -> Result<&Shape> {
        if !self.is_copied(s) {
            return Err(crate::Error::NoSuchObject("BRepTools_Quilt::Copy"));
        }
        Ok(self.bounds.seek(s).expect("copied"))
    }

    /// Shells(): a compound of the shells (and of the loose shapes that are in no face).
    pub fn shells(&self) -> Result<Shape> {
        let b = Builder;
        let mut m: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
        let mut mf: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
        let result: Shape = b.make_compound().into_shape();
        let mut map_other = MapOfShape::new();
        let mut edges_faces = MapOfShape::new();

        fn bind(map: &mut IndexedDataMapOfShape<Shape>, k: &Shape, v: Shape) {
            match map.change_seek(k) {
                Some(x) => *x = v,
                None => {
                    map.add(k, v);
                }
            }
        }
        fn unbind(map: &mut IndexedDataMapOfShape<Shape>, k: &Shape) {
            let i = map.find_index(k);
            if i > 0 {
                map.remove_from_index(i);
            }
        }
        fn find(map: &IndexedDataMapOfShape<Shape>, k: &Shape) -> Result<Shape> {
            map.seek(k).cloned().ok_or(crate::Error::NoSuchObject("NCollection_DataMap::Find"))
        }

        for ii in 1..=self.bounds.extent() {
            let shape = self.bounds.find_from_index(ii).clone();
            if shape.shape_type() != ShapeEnum::Face {
                map_other.add(&shape);
                continue;
            }
            for e in Explorer::find(&shape, ShapeEnum::Edge) {
                edges_faces.add(&e);
            }
            let mut sh = Shape::default();
            for e in Explorer::find(&shape, ShapeEnum::Edge) {
                if let Some(s) = m.seek(&e) {
                    sh = s.clone();
                    let newo =
                        if sh.orientation() == e.orientation() { shape.orientation().reverse() } else { shape.orientation() };
                    bind(&mut mf, &shape, sh.oriented(newo));
                    break;
                }
            }
            if sh.is_null() {
                sh = b.make_shell().into_shape();
                sh.set_closed(true);
                b.add(&result, &sh)?;
                bind(&mut mf, &shape, sh.oriented(shape.orientation()));
            }
            sh.set_free(true);
            let aref = sh.oriented(Orientation::Forward);
            b.add(&aref, &shape.oriented(find(&mf, &shape)?.orientation()))?;

            for e in Explorer::find(&shape.oriented(Orientation::Forward), ShapeEnum::Edge) {
                if let Some(old_shell) = m.seek(&e).cloned() {
                    if !old_shell.is_same(&sh) {
                        let mut o = e.orientation();
                        if find(&mf, &shape)?.orientation() == Orientation::Reversed {
                            o = o.reverse();
                        }
                        let rev = o == old_shell.orientation();
                        for fo in TIter::of(&old_shell) {
                            let mfo = find(&mf, &fo)?.orientation();
                            let newofo = if rev { mfo.reverse() } else { mfo };
                            bind(&mut mf, &fo, sh.oriented(newofo));
                            let aref_fo = sh.oriented(Orientation::Forward);
                            b.add(&aref_fo, &fo.oriented(newofo))?;
                        }
                        for ae in Explorer::find(&sh, ShapeEnum::Edge) {
                            let Some(as_) = m.seek(&ae).cloned() else { continue };
                            if as_.is_same(&old_shell) {
                                let newo = if rev { as_.orientation().reverse() } else { as_.orientation() };
                                bind(&mut m, &ae, sh.oriented(newo));
                            }
                        }
                        b.remove(&result, &old_shell.oriented(Orientation::Forward))?;
                    }
                    let mut o = e.orientation();
                    if find(&mf, &shape)?.orientation() == Orientation::Reversed {
                        o = o.reverse();
                    }
                    if find(&m, &e)?.orientation() == o {
                        sh.set_orientable(false);
                    }
                    unbind(&mut m, &e);
                } else {
                    let mut newo = e.orientation();
                    if find(&mf, &shape)?.orientation() == Orientation::Reversed {
                        newo = newo.reverse();
                    }
                    if !e.is_null() {
                        bind(&mut m, &e, sh.oriented(newo));
                    }
                }
            }
            sh.set_free(false);
        }

        for s in m.values() {
            s.set_closed(false);
        }
        for o in map_other.iter() {
            if !edges_faces.contains(o) {
                if let Some(ash) = self.bounds.seek(o) {
                    b.add(&result, ash)?;
                }
            }
        }
        Ok(result)
    }
}
