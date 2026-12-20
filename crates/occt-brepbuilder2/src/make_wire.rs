//! BRepLib_MakeWire with Add(list of edges) (TKTopAlgo/BRepLib/BRepLib_MakeWire_1.cxx). The edge-by-edge part is
//! occt-brepbuilder's `make_wire.rs` copied unchanged (its state is private there); Add(list) first merges the
//! vertices of all the edges lying within each other's tolerance (BRepLib::BoundingVertex of each group, keeping a
//! vertex of the wire when the group has one), rebuilds the edges on the merged vertices, then adds them in
//! breadth-first order of connection from the wire (or from the first edge), with the proximity check off.
//!
//! Order: OCCT groups the coincident vertices through hash maps keyed by TShape address. The groups themselves
//! (connected components) do not depend on that order, nor does BoundingVertex (symmetric for two vertices, sorted
//! for more); only a group holding two vertices of the wire would pick its kept vertex by map order. Here the
//! groups are walked in index order.

use crate::error::{Error, Result};
use occt_brepbuilder::WireError;
use occt_gp::{Pnt, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape, Orientation,
    Shape, ShapeEnum, Vertex, Wire,
};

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

    /// Add(E, IsCheckGeometryProximity) (private in OCCT: only Add(list) turns the check off).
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


/// BRepLib::BoundingVertex(list of vertices): the centre and tolerance of a vertex covering all of them (None for
/// fewer than two: OCCT leaves the outputs as they were).
pub fn bounding_vertex(lv: &[Vertex]) -> Option<(Pnt, f64)> {
    let nb = lv.len();
    if nb < 2 {
        return None;
    }
    if nb == 2 {
        let eps = occt_gp::precision::REAL_EPSILON;
        let p = [bt::pnt(&lv[0]), bt::pnt(&lv[1])];
        let r = [bt::tolerance_vertex(&lv[0]), bt::tolerance_vertex(&lv[1])];
        let (m, n) = if r[0] < r[1] { (1, 0) } else { (0, 1) };
        let dr = r[m] - r[n];
        let vd = Vec3::from_points(&p[m], &p[n]);
        let d = vd.magnitude();
        if d <= dr || d < eps {
            return Some((p[m], r[m]));
        }
        let rr = 0.5 * (r[m] + r[n] + d);
        let xyz = (p[m].xyz() + p[n].xyz() - vd.xyz() * (dr / d)) * 0.5;
        return Some((Pnt(xyz), rr));
    }
    let mut pts: Vec<Pnt> = lv.iter().map(bt::pnt).collect();
    pts.sort_by(|a, b| {
        for i in 1..=3 {
            if a.coord_index(i).unwrap_or(0.) < b.coord_index(i).unwrap_or(0.) {
                return std::cmp::Ordering::Less;
            } else if a.coord_index(i).unwrap_or(0.) > b.coord_index(i).unwrap_or(0.) {
                return std::cmp::Ordering::Greater;
            }
        }
        std::cmp::Ordering::Equal
    });
    let mut xyz = XYZ::new(0., 0., 0.);
    for p in &pts {
        xyz += p.xyz();
    }
    xyz.divide(nb as f64);
    let p = Pnt(xyz);
    let mut dmax = -1.;
    for v in lv {
        let di = p.square_distance(&bt::pnt(v)).sqrt() + bt::tolerance_vertex(v);
        if di > dmax {
            dmax = di;
        }
    }
    Some((p, dmax))
}

impl MakeWire {
    /// Add(list of edges): see the module notes. DisconnectedWire (not done) when some edge is not reached.
    pub fn add_list(&mut self, l: &[Edge]) -> Result<()> {
        self.error = WireError::WireDone;
        let mut lsize = 0usize;
        let ref_size = l.len();
        if !l.is_empty() {
            let groups = self.collect_coincident_vertices(l);
            let o2n = self.create_new_vertices(&groups)?;
            let new_edges = create_new_list_of_edges(l, &o2n)?;
            let mut map_ve = IndexedDataMapOfShapeListOfShape::new();
            if !self.wire.is_null() {
                top_exp::map_shapes_and_ancestors(self.wire.as_shape(), ShapeEnum::Vertex, ShapeEnum::Edge, &mut map_ve);
            }
            let mut processed = MapOfShape::new();
            let mut act: Vec<Shape> = Vec::new();
            if self.edge.is_null() {
                let fe = new_edges[0].clone();
                self.add_edge(&fe)?;
                processed.add(fe.as_shape());
                act.push(fe.as_shape().clone());
                lsize += 1;
            } else {
                let mut ex = Explorer::find(self.wire.as_shape(), ShapeEnum::Edge);
                while ex.more() {
                    processed.add(ex.current());
                    act.push(ex.current().clone());
                    ex.next();
                }
            }
            for e in &new_edges {
                top_exp::map_shapes_and_ancestors(e.as_shape(), ShapeEnum::Vertex, ShapeEnum::Edge, &mut map_ve);
            }
            // anActEdges.Append(aNeighEdges) moves the list: each round walks only the edges found in the last one.
            while !act.is_empty() {
                let mut neigh: Vec<Shape> = Vec::new();
                for ce in &act {
                    let mut ex = Explorer::find(ce, ShapeEnum::Vertex);
                    while ex.more() {
                        let cv = ex.current().clone();
                        ex.next();
                        let list: Vec<Shape> = map_ve.seek(&cv).map(|l| l.to_vec()).unwrap_or_default();
                        for ne in list {
                            if !processed.contains(&ne) {
                                self.add_edge_check(&Edge::from_shape_unchecked(ne.clone()), false)?;
                                neigh.push(ne.clone());
                                processed.add(&ne);
                                lsize += 1;
                            }
                        }
                    }
                }
                act = neigh;
            }
        }
        if lsize == ref_size {
            self.done = true;
        } else {
            self.done = false;
            self.error = WireError::DisconnectedWire;
        }
        Ok(())
    }

    fn collect_coincident_vertices(&self, l: &[Edge]) -> Vec<Vec<Vertex>> {
        let mut all = IndexedMapOfShape::new();
        if !self.wire.is_null() {
            top_exp::map_shapes(self.wire.as_shape(), ShapeEnum::Vertex, &mut all);
        }
        for e in l {
            top_exp::map_shapes(e.as_shape(), ShapeEnum::Vertex, &mut all);
        }
        let n = all.extent();
        // aV2CV and aNonGroupedV by index into `all`.
        let mut v2cv: Vec<Option<Vec<usize>>> = vec![None; n + 1];
        let mut non_grouped: Vec<usize> = Vec::new();
        let add_unique = |v: &mut Vec<usize>, x: usize| {
            if !v.contains(&x) {
                v.push(x);
            }
        };
        for i in 1..=n {
            let v = Vertex::from_shape_unchecked(all[i].clone());
            if self.vertices.contains(v.as_shape()) {
                continue;
            }
            let p = bt::pnt(&v);
            let tp = bt::tolerance_vertex(&v);
            let mut res = Vec::new();
            for j in 1..=n {
                if j == i {
                    continue;
                }
                let cv = Vertex::from_shape_unchecked(all[j].clone());
                let stol = bt::tolerance_vertex(&cv) + tp;
                if p.square_distance(&bt::pnt(&cv)) <= stol * stol {
                    res.push(j);
                }
            }
            if !res.is_empty() {
                let mut vm = Vec::new();
                for &j in &res {
                    add_unique(&mut vm, j);
                    if self.vertices.contains(&all[j]) {
                        match &mut v2cv[j] {
                            Some(e) => add_unique(e, i),
                            None => {
                                v2cv[j] = Some(vec![i]);
                                add_unique(&mut non_grouped, j);
                            }
                        }
                    }
                }
                v2cv[i] = Some(vm);
                add_unique(&mut non_grouped, i);
            }
        }
        let mut groups = Vec::new();
        let mut grouped = vec![false; n + 1];
        non_grouped.sort_unstable();
        for &s in &non_grouped {
            if grouped[s] {
                continue;
            }
            let mut one = Vec::new();
            let mut start = vec![s];
            grouped[s] = true;
            while !start.is_empty() {
                let mut cur = Vec::new();
                for &sv in &start {
                    one.push(sv);
                    if let Some(cs) = &v2cv[sv] {
                        for &cv in cs {
                            if non_grouped.contains(&cv) && !grouped[cv] {
                                grouped[cv] = true;
                                cur.push(cv);
                            }
                        }
                    }
                }
                start = cur;
            }
            groups.push(one.into_iter().map(|k| Vertex::from_shape_unchecked(all[k].clone())).collect());
        }
        groups
    }

    fn create_new_vertices(&self, groups: &[Vec<Vertex>]) -> Result<Vec<(Shape, Vertex)>> {
        let b = Builder;
        let mut o2n = Vec::new();
        for g in groups {
            let mut new_v: Option<Vertex> = None;
            for vv in g {
                if self.vertices.contains(vv.as_shape()) {
                    new_v = Some(vv.clone());
                }
            }
            let (c, tol) = bounding_vertex(g).unwrap_or((Pnt::new(0., 0., 0.), 0.));
            let nv = match new_v {
                None => {
                    let v = b.make_vertex(&c, occt_brepbuilder::precision());
                    b.update_vertex_tol(&v, tol)?;
                    v
                }
                Some(v) => {
                    b.update_vertex(&v, &c, tol)?;
                    v
                }
            };
            for vv in g {
                o2n.push((vv.as_shape().clone(), nv.clone()));
            }
        }
        Ok(o2n)
    }
}

fn create_new_list_of_edges(l: &[Edge], o2n: &[(Shape, Vertex)]) -> Result<Vec<Edge>> {
    let b = Builder;
    let mut out = Vec::new();
    for ce in l {
        let mut is_new = false;
        let mut vl: Vec<Shape> = Vec::new();
        let mut ex = Explorer::find(ce.as_shape(), ShapeEnum::Vertex);
        while ex.more() {
            let v = ex.current();
            match o2n.iter().find(|(o, _)| o.is_same(v)) {
                Some((_, nv)) => {
                    is_new = true;
                    vl.push(nv.as_shape().oriented(v.orientation()));
                }
                None => vl.push(v.clone()),
            }
            ex.next();
        }
        if is_new {
            let ne = ce.empty_copied();
            for v in &vl {
                b.add(ne.as_shape(), v)?;
            }
            out.push(ne);
        } else {
            out.push(ce.clone());
        }
    }
    Ok(out)
}
