//! BRepLib_MakeWire / BRepBuilderAPI_MakeWire (TKTopAlgo/BRepLib/BRepLib_MakeWire.cxx): a wire built edge by edge.
//! An edge must share a vertex with the wire, or have a vertex within tolerance of one (then the edge is copied onto
//! the wire's vertex, which grows to cover both: the "copyedge" path). The edge is reversed to follow the wire when
//! it connects at the free ends.
//!
//! Not ported: Add(list of edges) (BRepLib_MakeWire_1.cxx, the sorted multi-edge connection).

use crate::error::{Error, Result};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Builder, Edge, IndexedMapOfShape, Orientation, Vertex, Wire};

/// BRepLib_WireError.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WireError {
    WireDone,
    EmptyWire,
    DisconnectedWire,
    NonManifoldWire,
}

#[derive(Clone)]
pub struct MakeWire {
    wire: Wire,
    edge: Edge,
    vertex: Vertex,
    vertices: IndexedMapOfShape,
    vf: Vertex,
    vl: Vertex,
    error: WireError,
    done: bool,
}

impl std::fmt::Debug for MakeWire {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "MakeWire({:?}, {:?})", self.error, self.wire)
    }
}

impl Default for MakeWire {
    fn default() -> Self {
        MakeWire {
            wire: Wire::default(),
            edge: Edge::default(),
            vertex: Vertex::default(),
            vertices: IndexedMapOfShape::new(),
            vf: Vertex::default(),
            vl: Vertex::default(),
            error: WireError::EmptyWire,
            done: false,
        }
    }
}

impl MakeWire {
    pub fn new() -> MakeWire {
        MakeWire::default()
    }
    /// MakeWire(E1, E2, ...): the edges added in order.
    pub fn from_edges(es: &[Edge]) -> Result<MakeWire> {
        let mut m = MakeWire::new();
        for e in es {
            m.add_edge(e)?;
        }
        Ok(m)
    }
    /// Add(W): its edges, stopping at the first failure.
    pub fn add_wire(&mut self, w: &Wire) -> Result<()> {
        let mut it = TIter::of(w.as_shape());
        while it.more() {
            self.add_edge(&Edge::from_shape_unchecked(it.value().clone()))?;
            if self.error != WireError::WireDone {
                break;
            }
            it.next();
        }
        Ok(())
    }
    /// Add(E).
    pub fn add_edge(&mut self, e: &Edge) -> Result<()> {
        self.add_edge_check(e, true)
    }

    /// Add(E, IsCheckGeometryProximity) (private in OCCT: only the unported Add(list) turns the check off).
    fn add_edge_check(&mut self, e: &Edge, check_proximity: bool) -> Result<()> {
        let mut forward = false;
        let mut reverse = false;
        let init;
        let b = Builder;
        if self.edge.is_null() {
            init = true;
            self.wire = b.make_wire();
            self.edge = e.clone();
            let mut it = TIter::of(self.edge.as_shape());
            while it.more() {
                self.vertices.add(it.value());
                it.next();
            }
        } else {
            init = self.wire.closed();
            let ee = e.oriented(Orientation::Forward);
            let mut connected = false;
            let mut copyedge = false;
            if self.error != WireError::NonManifoldWire && (self.vf.is_null() || self.vl.is_null()) {
                self.error = WireError::NonManifoldWire;
            }
            let mut it = TIter::of(ee.as_shape());
            while it.more() {
                let ve = Vertex::from_shape_unchecked(it.value().clone());
                if self.vertices.contains(ve.as_shape()) {
                    connected = true;
                    self.vertex = ve.clone();
                    self.orient_by(&ve, &ve, &mut forward, &mut reverse);
                } else if check_proximity {
                    let pe = bt::pnt(&ve);
                    for i in 1..=self.vertices.extent() {
                        let vw = Vertex::from_shape_unchecked(self.vertices[i].clone());
                        let l = pe.distance(&bt::pnt(&vw));
                        if l < bt::tolerance_vertex(&ve) || l < bt::tolerance_vertex(&vw) {
                            copyedge = true;
                            self.orient_by(&vw, &ve, &mut forward, &mut reverse);
                            break;
                        }
                    }
                    if copyedge {
                        connected = true;
                    }
                }
                it.next();
            }
            if !connected {
                self.error = WireError::DisconnectedWire;
                self.done = false;
                return Ok(());
            }
            if !copyedge {
                self.edge = ee.clone();
                let mut it = TIter::of(ee.as_shape());
                while it.more() {
                    self.vertices.add(it.value());
                    it.next();
                }
            } else {
                self.edge = ee.empty_copied();
                let mut it = TIter::of(ee.as_shape());
                while it.more() {
                    let ve = Vertex::from_shape_unchecked(it.value().clone());
                    let pe = bt::pnt(&ve);
                    let mut newvertex = false;
                    for i in 1..=self.vertices.extent() {
                        let vw = Vertex::from_shape_unchecked(self.vertices[i].clone());
                        let pw = bt::pnt(&vw);
                        let l = pe.distance(&pw);
                        let tolw = bt::tolerance_vertex(&vw);
                        let tole = bt::tolerance_vertex(&ve);
                        if l < tole || l < tolw {
                            let mut maxtol = 0.5 * (tolw + tole + l);
                            let (cw, ce);
                            if maxtol > tolw && maxtol > tole {
                                cw = (maxtol - tole) / l;
                                ce = 1. - cw;
                            } else if maxtol > tolw {
                                maxtol = tole;
                                cw = 0.;
                                ce = 1.;
                            } else {
                                maxtol = tolw;
                                cw = 1.;
                                ce = 0.;
                            }
                            let pc = occt_gp::Pnt::new(
                                cw * pw.x() + ce * pe.x(),
                                cw * pw.y() + ce * pe.y(),
                                cw * pw.z() + ce * pe.z(),
                            );
                            b.update_vertex(&vw, &pc, maxtol)?;
                            newvertex = true;
                            self.vertex = vw.clone();
                            self.vertex.set_orientation(ve.orientation());
                            b.add(self.edge.as_shape(), self.vertex.as_shape())?;
                            b.transfert_vertex(&ee, &self.edge, &ve, &self.vertex)?;
                            break;
                        }
                    }
                    if !newvertex {
                        self.vertices.add(ve.as_shape());
                        b.add(self.edge.as_shape(), ve.as_shape())?;
                        b.transfert_vertex(&ee, &self.edge, &ve, &ve)?;
                    }
                    it.next();
                }
            }
            if (forward == reverse && e.orientation() == Orientation::Reversed) || (reverse && !forward) {
                self.edge.reverse();
            }
        }
        b.add(self.wire.as_shape(), self.edge.as_shape())?;
        self.wire.set_closed(false);
        if init {
            (self.vf, self.vl) = top_exp::wire_vertices(&self.wire);
        } else {
            if self.error == WireError::WireDone {
                let (v1, v2) = top_exp::vertices(&self.edge, false);
                let mut vref = Vertex::default();
                if v1.is_same(self.vertex.as_shape()) {
                    vref = v2;
                } else if v2.is_same(self.vertex.as_shape()) {
                    vref = v1;
                } else {
                    self.error = WireError::NonManifoldWire;
                }
                if !self.vf.is_same(self.vl.as_shape()) {
                    if self.vf.is_same(self.vertex.as_shape()) {
                        self.vf = vref;
                    } else if self.vl.is_same(self.vertex.as_shape()) {
                        self.vl = vref;
                    } else {
                        self.error = WireError::NonManifoldWire;
                    }
                }
            }
            if self.error == WireError::NonManifoldWire {
                self.vf = Vertex::default();
                self.vl = Vertex::default();
            }
        }
        if !self.vf.is_null() && !self.vl.is_null() && self.vf.is_same(self.vl.as_shape()) {
            self.wire.set_closed(true);
        }
        self.error = WireError::WireDone;
        self.done = true;
        Ok(())
    }

    /// The orientation logic shared by the shared-vertex and the proximity paths: `vw` the wire's vertex, `ve` the
    /// edge's.
    fn orient_by(&mut self, vw: &Vertex, ve: &Vertex, forward: &mut bool, reverse: &mut bool) {
        if self.error == WireError::NonManifoldWire {
            return;
        }
        if self.vf.is_same(self.vl.as_shape()) {
            if !self.vf.is_same(vw.as_shape()) {
                self.error = WireError::NonManifoldWire;
            }
        } else if self.vf.is_same(vw.as_shape()) {
            if ve.orientation() == Orientation::Forward {
                *reverse = true;
            } else {
                *forward = true;
            }
        } else if self.vl.is_same(vw.as_shape()) {
            if ve.orientation() == Orientation::Reversed {
                *reverse = true;
            } else {
                *forward = true;
            }
        } else {
            self.error = WireError::NonManifoldWire;
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn error(&self) -> WireError {
        self.error
    }
    /// Wire() (StdFail_NotDone when not done).
    pub fn wire(&self) -> Result<&Wire> {
        if self.done {
            Ok(&self.wire)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
    /// Edge(): the last edge added (copied or reversed as it went in).
    pub fn edge(&self) -> &Edge {
        &self.edge
    }
    /// Vertex(): the vertex the last edge connected by.
    pub fn vertex(&self) -> &Vertex {
        &self.vertex
    }
}
