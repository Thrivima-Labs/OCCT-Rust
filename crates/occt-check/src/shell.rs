//! BRepCheck_Shell: a shell on its own (empty, connected) and in a solid (closed, orientable).
//!
//! Port of BRepCheck_Shell.cxx. `Closed` counts the faces on each edge (RedundantFace, NotConnected,
//! InvalidMultiConnexity, NotClosed); `Orientation` checks that every edge between two faces is used once in each
//! direction (and, when asked to record, tries to reorient the faces to find UnorientableShape).

use crate::error::{Error, Result};
use crate::result::ResultBase;
use crate::status::{add, Status};
use occt_topo::brep::tool as bt;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape, IndexedDataMapOfShapeListOfShape, MapOfShape};
use occt_topo::{top_exp, Edge, Explorer, Orientation, Shape, ShapeEnum, Shell};

type MapEF = IndexedDataMapOfShape<Vec<Shape>>;

fn is_oriented(s: &Shape) -> bool {
    matches!(s.orientation(), Orientation::Forward | Orientation::Reversed)
}

/// Propagate(mapEF, Face, mapF): the faces reachable from `face` through shared edges.
fn propagate(map_ef: &MapEF, face: &Shape, map_f: &mut IndexedMapOfShape) {
    map_f.add(face);
    let mut idx = 1;
    while idx <= map_f.extent() {
        let f = map_f.find_key(idx).clone();
        let mut ex = Explorer::find(&f, ShapeEnum::Edge);
        while ex.more() {
            if let Some(l) = map_ef.seek(ex.current()) {
                for g in l {
                    map_f.add(g);
                }
            }
            ex.next();
        }
        idx += 1;
    }
}

/// The edge `edg` as explored in `f`, from the explorer position after `skip` matches (TopExp_Explorer::Current on
/// an exhausted explorer is the explored shape itself, as in release OCCT).
fn edge_in(f: &Shape, edg: &Shape, skip: usize) -> Shape {
    let mut n = 0;
    let mut ede = Explorer::find(f, ShapeEnum::Edge);
    while ede.more() {
        if ede.current().is_same(edg) {
            if n == skip {
                break;
            }
            n += 1;
        }
        ede.next();
    }
    ede.current().clone()
}

/// BRepCheck_Shell
#[derive(Clone, Default)]
pub struct ShellCheck {
    pub(crate) base: ResultBase,
    nbori: usize,
    cdone: bool,
    cstat: Status,
    odone: bool,
    ostat: Status,
    map_ef: MapEF,
}

/// A DataMap<Shape, int, ShapeMapHasher> (Bind replaces and answers whether the key was new).
#[derive(Default)]
struct OriMap(Vec<(Shape, Orientation)>);

impl OriMap {
    fn bind(&mut self, s: &Shape, o: Orientation) -> bool {
        match self.0.iter_mut().find(|(k, _)| k.is_same(s)) {
            Some(e) => {
                e.1 = o;
                false
            }
            None => {
                self.0.push((s.clone(), o));
                true
            }
        }
    }
    fn find(&self, s: &Shape) -> Option<Orientation> {
        self.0.iter().find(|(k, _)| k.is_same(s)).map(|(_, o)| *o)
    }
}

impl ShellCheck {
    /// BRepCheck_Shell(S): Init, then Minimum.
    pub fn new(s: &Shell) -> ShellCheck {
        let mut r = ShellCheck::default();
        r.base.init(s);
        r.minimum();
        r
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }

    /// Minimum: EmptyShell, NotConnected.
    pub fn minimum(&mut self) {
        self.cdone = false;
        self.odone = false;
        if self.base.min {
            return;
        }
        let me = self.base.shape.clone();
        let mut lst = std::mem::take(self.base.own_mut());
        let mut exp = Explorer::find(&me, ShapeEnum::Face);
        let mut nbface = 0;
        self.map_ef.clear();
        while exp.more() {
            nbface += 1;
            let mut expe = Explorer::find(exp.current(), ShapeEnum::Edge);
            while expe.more() {
                let mut index = self.map_ef.find_index(expe.current());
                if index == 0 {
                    index = self.map_ef.add(expe.current(), Vec::new());
                }
                self.map_ef.change_from_index(index).push(exp.current().clone());
                expe.next();
            }
            exp.next();
        }
        if nbface == 0 {
            add(&mut lst, Status::EmptyShell);
        } else if nbface >= 2 {
            let mut map_f = IndexedMapOfShape::new();
            exp.reinit();
            propagate(&self.map_ef, exp.current(), &mut map_f);
            if map_f.extent() != nbface {
                add(&mut lst, Status::NotConnected);
            }
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        *self.base.own_mut() = lst;
        self.map_ef.clear();
        self.base.min = true;
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    /// InContext(S): in a solid, Closed, then Orientation when closed.
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        if self.base.map.is_bound(s) {
            return Ok(());
        }
        self.base.map.bound(s);
        let me = self.base.shape.clone();
        let mut exp = Explorer::find(s, ShapeEnum::Shell);
        while exp.more() {
            if exp.current().is_same(&me) {
                break;
            }
            exp.next();
        }
        if !exp.more() {
            add(self.base.map.bound(s), Status::SubshapeNotInShape);
            return Ok(());
        }
        let mut lst = std::mem::take(self.base.map.bound(s));
        let r = (|| -> Result<()> {
            if s.shape_type() == ShapeEnum::Solid {
                let fst = self.closed(false)?;
                if (fst == Status::NotClosed && s.closed()) || fst != Status::NoError {
                    add(&mut lst, fst);
                } else if !self.is_unorientable() {
                    let fst = self.orientation(false)?;
                    add(&mut lst, fst);
                }
            }
            Ok(())
        })();
        if r.is_ok() && lst.is_empty() {
            lst.push(Status::NoError);
        }
        *self.base.map.bound(s) = lst;
        r
    }

    fn record(&mut self, update: bool, s: Status) -> Status {
        if update {
            add(self.base.own_mut(), s);
        }
        s
    }

    /// Closed(Update): RedundantFace, NotConnected, InvalidMultiConnexity, NotClosed (computed once).
    pub fn closed(&mut self, update: bool) -> Result<Status> {
        if self.cdone {
            let r = self.cstat;
            return Ok(self.record(update, r));
        }
        self.cdone = true;
        let first = self.base.status().first().copied().unwrap_or(Status::NoError);
        if first != Status::NoError {
            self.cstat = first;
            return Ok(self.cstat);
        }
        self.cstat = Status::NoError;
        let me = self.base.shape.clone();
        let mut map_s = IndexedMapOfShape::new();
        let mut avoid = MapOfShape::new();
        self.map_ef.clear();
        let mut exp = Explorer::find(&me, ShapeEnum::Face);
        while exp.more() {
            if is_oriented(exp.current()) {
                let mut ede = Explorer::find(exp.current(), ShapeEnum::Edge);
                while ede.more() {
                    if !is_oriented(ede.current()) {
                        avoid.add(ede.current());
                    }
                    ede.next();
                }
            }
            exp.next();
        }
        let mut exp = Explorer::find(&me, ShapeEnum::Face);
        while exp.more() {
            let af = exp.current().clone();
            exp.next();
            if !is_oriented(&af) {
                continue;
            }
            // `if (!mapS.Add(aF))`: NCollection_IndexedMap::Add answers the (non-zero) index, so OCCT never
            // reports RedundantFace here.
            map_s.add(&af);
            let mut ede = Explorer::find(&af, ShapeEnum::Edge);
            while ede.more() {
                let ae = ede.current();
                if !avoid.contains(ae) {
                    let mut index = self.map_ef.find_index(ae);
                    if index == 0 {
                        index = self.map_ef.add(ae, Vec::new());
                    }
                    self.map_ef.change_from_index(index).push(af.clone());
                }
                ede.next();
            }
        }
        self.nbori = map_s.extent();
        if self.nbori >= 2 {
            map_s.clear();
            let mut af = Shape::default();
            let mut exp = Explorer::find(&me, ShapeEnum::Face);
            while exp.more() {
                af = exp.current().clone();
                if is_oriented(&af) {
                    break;
                }
                exp.next();
            }
            propagate(&self.map_ef, &af, &mut map_s);
        }
        if self.nbori != map_s.extent() {
            self.cstat = Status::NotConnected;
            let r = self.cstat;
            return Ok(self.record(update, r));
        }
        let nbedges = self.map_ef.extent();
        for i in 1..=nbedges {
            let nboc = self.map_ef.find_from_index(i).len();
            if nboc == 0 || nboc >= 3 {
                let nb_set = self.nb_connected_set();
                if nb_set > 1 {
                    self.cstat = Status::InvalidMultiConnexity;
                    let r = self.cstat;
                    return Ok(self.record(update, r));
                }
            } else if nboc == 1 && !bt::degenerated(&Edge::from_shape_unchecked(self.map_ef.find_key(i).clone())) {
                self.cstat = Status::NotClosed;
                let r = self.cstat;
                return Ok(self.record(update, r));
            }
        }
        let r = self.cstat;
        Ok(self.record(update, r))
    }

    /// Orientation(Update): RedundantFace, SubshapeNotInShape, BadOrientationOfSubshape, UnorientableShape.
    pub fn orientation(&mut self, update: bool) -> Result<Status> {
        if self.odone {
            let r = self.ostat;
            return Ok(self.record(update, r));
        }
        self.odone = true;
        self.ostat = self.closed(false)?;
        if self.ostat != Status::NotClosed && self.ostat != Status::NoError {
            let r = self.ostat;
            return Ok(self.record(update, r));
        }
        self.ostat = Status::NoError;
        let me = self.base.shape.clone();
        let mut map_ori = OriMap::default();
        let mut exp = Explorer::find(&me, ShapeEnum::Face);
        while exp.more() {
            if !map_ori.bind(exp.current(), exp.current().orientation()) {
                self.ostat = Status::RedundantFace;
                if update {
                    add(self.base.own_mut(), Status::RedundantFace);
                } else {
                    return Ok(self.ostat);
                }
            }
            exp.next();
        }
        let nbedges = self.map_ef.extent();
        let mut fref = Shape::default();
        for i in 1..=nbedges {
            let edg = self.map_ef.find_key(i).clone();
            if bt::degenerated(&Edge::from_shape_unchecked(edg.clone())) {
                continue;
            }
            let lface = self.map_ef.find_from_index(i).clone();
            if lface.len() <= 2 {
                fref = lface[0].clone();
                let Some(orf) = map_ori.find(&fref) else {
                    self.ostat = Status::SubshapeNotInShape;
                    let r = self.ostat;
                    return Ok(self.record(update, r));
                };
                if lface.len() > 1 {
                    fref.set_orientation(orf);
                    if !lface[1].is_same(&fref) {
                        let orient = edge_in(&fref, &edg, 0).orientation();
                        let mut fcur = lface[1].clone();
                        let Some(orf) = map_ori.find(&fcur) else {
                            self.ostat = Status::SubshapeNotInShape;
                            let r = self.ostat;
                            return Ok(self.record(update, r));
                        };
                        fcur.set_orientation(orf);
                        if edge_in(&fcur, &edg, 0).orientation() == orient {
                            // The edge again further on in Fcur (a closed edge), or the explored face when none.
                            let mut ede = Explorer::find(&fcur, ShapeEnum::Edge);
                            while ede.more() {
                                if ede.current().is_same(&edg) {
                                    break;
                                }
                                ede.next();
                            }
                            ede.next();
                            let mut bfound = false;
                            while ede.more() {
                                if ede.current().is_same(&edg) {
                                    bfound = true;
                                    break;
                                }
                                ede.next();
                            }
                            if !bfound || ede.current().orientation() == orient {
                                self.ostat = Status::BadOrientationOfSubshape;
                                if update {
                                    add(self.base.own_mut(), Status::BadOrientationOfSubshape);
                                    break;
                                }
                                return Ok(self.ostat);
                            }
                        }
                    }
                }
            } else {
                let (mut num_f, mut num_r) = (0, 0);
                let mut fmap = MapOfShape::new();
                for f in &lface {
                    let mut fcur = f.clone();
                    let Some(orf) = map_ori.find(&fcur) else {
                        self.ostat = Status::SubshapeNotInShape;
                        let r = self.ostat;
                        return Ok(self.record(update, r));
                    };
                    fcur.set_orientation(orf);
                    let skip = if fmap.contains(&fcur) { 1 } else { 0 };
                    let orient = edge_in(&fcur, &edg, skip).orientation();
                    if orient == Orientation::Forward {
                        num_f += 1;
                    } else {
                        num_r += 1;
                    }
                    fmap.add(&fcur);
                }
                if num_f != num_r {
                    self.ostat = Status::BadOrientationOfSubshape;
                    if update {
                        add(self.base.own_mut(), Status::BadOrientationOfSubshape);
                        break;
                    }
                    return Ok(self.ostat);
                }
            }
        }
        if self.ostat == Status::BadOrientationOfSubshape && !fref.is_null() && nbedges > 0 {
            let mut alre = MapOfShape::new();
            let mut voisin: std::collections::VecDeque<Shape> = std::collections::VecDeque::new();
            voisin.push_back(fref.clone());
            while let Some(f) = voisin.pop_front() {
                let mut fref = f;
                let Some(orf) = map_ori.find(&fref) else {
                    self.ostat = Status::SubshapeNotInShape;
                    let r = self.ostat;
                    return Ok(self.record(update, r));
                };
                fref.set_orientation(orf);
                alre.add(&fref);
                let mut ede = Explorer::find(&fref, ShapeEnum::Edge);
                while ede.more() {
                    let edg = ede.current().clone();
                    ede.next();
                    let orient = edg.orientation();
                    let lface = self
                        .map_ef
                        .seek(&edg)
                        .ok_or(Error::NotImplemented("undefined behaviour in OCCT: BRepCheck_Shell edge not in map"))?;
                    let mut fcur = lface[0].clone();
                    if fcur.is_same(&fref) {
                        if lface.len() > 1 {
                            fcur = lface[1].clone();
                        } else {
                            continue;
                        }
                    }
                    let Some(orf) = map_ori.find(&fcur) else {
                        self.ostat = Status::SubshapeNotInShape;
                        let r = self.ostat;
                        return Ok(self.record(update, r));
                    };
                    fcur.set_orientation(orf);
                    if edge_in(&fcur, &edg, 0).orientation() == orient {
                        if alre.contains(&fcur) {
                            self.ostat = Status::UnorientableShape;
                            let r = self.ostat;
                            return Ok(self.record(update, r));
                        }
                        map_ori.bind(&fcur, orf.reverse());
                    }
                    if alre.add(&fcur) {
                        voisin.push_back(fcur);
                    }
                }
            }
        }
        let r = self.ostat;
        Ok(self.record(update, r))
    }

    /// SetUnorientable()
    pub fn set_unorientable(&mut self) {
        add(self.base.own_mut(), Status::UnorientableShape);
    }

    /// IsUnorientable()
    pub fn is_unorientable(&self) -> bool {
        if self.odone {
            return self.ostat != Status::NoError;
        }
        self.base.status().contains(&Status::UnorientableShape)
    }

    /// NbConnectedSet(): the number of face sets connected through edges shared by at most two faces, started
    /// from the faces of the edges shared by more. OCCT walks those edges in the bucket order of a map keyed by
    /// TShape address; the port walks them in the order of TopExp::MapShapesAndAncestors (see
    /// docs/occt-check.md).
    pub fn nb_connected_set(&self) -> usize {
        let me = &self.base.shape;
        let mut parents = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(me, ShapeEnum::Edge, ShapeEnum::Face, &mut parents);
        let mut faces = MapOfShape::new();
        let mut exsh = Explorer::find(me, ShapeEnum::Face);
        while exsh.more() {
            faces.add(exsh.current());
            exsh.next();
        }
        let mut multi = MapOfShape::new();
        let mut unori = MapOfShape::new();
        for i in 1..=parents.extent() {
            let ed = parents.find_key(i);
            if parents.find_from_index(i).len() > 2 {
                multi.add(ed);
            }
            if !is_oriented(ed) {
                unori.add(ed);
            }
        }
        let mut nb_sets = 0;
        'outer: for ed in multi.iter() {
            if !unori.contains(ed) {
                let lconx1 = parents.seek(ed).expect("edge").clone();
                for f1 in &lconx1 {
                    if faces.contains(f1) {
                        let mut ad_fac = f1.clone();
                        faces.remove(&ad_fac);
                        if faces.is_empty() {
                            break;
                        }
                        let mut les_cur: std::collections::VecDeque<Shape> = std::collections::VecDeque::new();
                        les_cur.push_back(ad_fac.clone());
                        while let Some(f) = les_cur.pop_front() {
                            ad_fac = f;
                            let mut ex = Explorer::find(&ad_fac, ShapeEnum::Edge);
                            while ex.more() {
                                let ced = ex.current().clone();
                                ex.next();
                                if !multi.contains(&ced) {
                                    let lconx2 = parents.seek(&ced).expect("edge").clone();
                                    for f2 in &lconx2 {
                                        if faces.contains(f2) {
                                            faces.remove(f2);
                                                                if faces.is_empty() {
                                                break;
                                            }
                                            les_cur.push_back(f2.clone());
                                        }
                                    }
                                }
                                if faces.is_empty() {
                                    break;
                                }
                            }
                        }
                        // `if (!newCur)`: always true here (a face was just taken).
                        nb_sets += 1;
                    }
                    if faces.is_empty() {
                        break;
                    }
                }
            }
            if faces.is_empty() {
                break 'outer;
            }
        }
        nb_sets
    }
}
