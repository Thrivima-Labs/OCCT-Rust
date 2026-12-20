//! BRepLib_MakePolygon / BRepBuilderAPI_MakePolygon (TKTopAlgo/BRepLib/BRepLib_MakePolygon.cxx): a wire of
//! segments through points or vertices. A point within a vertex tolerance of the first vertex closes the polygon; a
//! segment that cannot be made (identical points) is skipped.

use crate::error::{Error, Result};
use crate::make_edge::MakeEdge;
use crate::tools::compare_vertices;
use occt_gp::{precision as prec, Pnt};
use occt_topo::{Builder, Edge, Vertex, Wire};

#[derive(Clone, Debug, Default)]
pub struct MakePolygon {
    wire: Wire,
    first_vertex: Vertex,
    last_vertex: Vertex,
    edge: Edge,
    done: bool,
}

impl MakePolygon {
    pub fn new() -> MakePolygon {
        MakePolygon::default()
    }
    /// The polygon through the points, closed when asked.
    pub fn from_points(pts: &[Pnt], close: bool) -> Result<MakePolygon> {
        let mut m = MakePolygon::new();
        for p in pts {
            m.add_point(p)?;
        }
        if close {
            m.close()?;
        }
        Ok(m)
    }
    pub fn from_vertices(vs: &[Vertex], close: bool) -> Result<MakePolygon> {
        let mut m = MakePolygon::new();
        for v in vs {
            m.add_vertex(v)?;
        }
        if close {
            m.close()?;
        }
        Ok(m)
    }
    /// Add(P): a vertex with tolerance Precision::Confusion.
    pub fn add_point(&mut self, p: &Pnt) -> Result<()> {
        let v = Builder.make_vertex(p, prec::confusion());
        self.add_vertex(&v)
    }
    /// Add(V).
    pub fn add_vertex(&mut self, v: &Vertex) -> Result<()> {
        if self.first_vertex.is_null() {
            self.first_vertex = v.clone();
            return Ok(());
        }
        self.edge = Edge::default();
        let b = Builder;
        let last;
        let second = self.last_vertex.is_null();
        if second {
            last = self.first_vertex.clone();
            self.last_vertex = v.clone();
            self.wire = b.make_wire();
            self.wire.set_closed(false);
            self.wire.set_orientable(true);
        } else {
            last = self.last_vertex.clone();
            if compare_vertices(v, &self.first_vertex) {
                self.last_vertex = self.first_vertex.clone();
                self.wire.set_closed(true);
            } else {
                self.last_vertex = v.clone();
            }
        }
        let me = MakeEdge::from_vertices(&last, &self.last_vertex)?;
        if me.is_done() {
            self.edge = me.edge()?.clone();
            b.add(self.wire.as_shape(), self.edge.as_shape())?;
            self.done = true;
        } else if second {
            self.last_vertex = Vertex::default();
        } else {
            self.last_vertex = last;
        }
        Ok(())
    }
    /// Added(): the last Add made an edge.
    pub fn added(&self) -> bool {
        !self.edge.is_null()
    }
    /// Close(): the closing segment, unless already closed.
    pub fn close(&mut self) -> Result<()> {
        if self.first_vertex.is_null() || self.last_vertex.is_null() || self.wire.closed() {
            return Ok(());
        }
        self.edge = Edge::default();
        let me = MakeEdge::from_vertices(&self.last_vertex, &self.first_vertex)?;
        if me.is_done() {
            self.edge = me.edge()?.clone();
            Builder.add(self.wire.as_shape(), self.edge.as_shape())?;
            self.wire.set_closed(true);
        }
        Ok(())
    }
    pub fn first_vertex(&self) -> &Vertex {
        &self.first_vertex
    }
    pub fn last_vertex(&self) -> &Vertex {
        &self.last_vertex
    }
    pub fn edge(&self) -> &Edge {
        &self.edge
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Wire() (StdFail_NotDone before the first edge).
    pub fn wire(&self) -> Result<&Wire> {
        if self.done {
            Ok(&self.wire)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
}
