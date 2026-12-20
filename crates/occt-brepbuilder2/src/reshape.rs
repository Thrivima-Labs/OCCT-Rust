//! BRepTools_ReShape (TKBRep/BRepTools/BRepTools_ReShape.cxx): recorded replace / remove / merge requests on
//! sub-shapes, then applied to a shape by rebuilding every container above a changed sub-shape. Not ported:
//! History() (BRepTools_History is not ported).
//!
//! The replacement map is OCCT's DataMap keyed by IsSame (TShape and location); only History iterates it, so its
//! order does not show here.

use std::collections::HashSet;
use std::sync::Arc;

use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Face, IndexedDataMapOfShape, Location, MapOfShape, Orientation, Shape, ShapeEnum, Vertex};
use occt_gp::Pnt;

use crate::Result;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Remove = 1,
    Modify = 2,
    MergeMain = 4,
    MergeOrdinary = 8,
}

#[derive(Clone, Debug)]
struct Replacement {
    result: Shape,
    kind: Kind,
}

impl Replacement {
    /// TReplacement::Result(): an ordinary merged part answers a null shape.
    fn result(&self) -> Shape {
        if self.kind != Kind::MergeOrdinary {
            self.result.clone()
        } else {
            Shape::default()
        }
    }
}

/// EncodeStatus (ShapeExtend statuses).
fn encode_status(s: i32) -> i32 {
    match s {
        0 => 0x0000,
        1 => 0x0001,
        2 => 0x0002,
        3 => 0x0004,
        4 => 0x0008,
        5 => 0x0010,
        6 => 0x0020,
        7 => 0x0040,
        8 => 0x0080,
        9 => 0x00ff,
        10 => 0x0100,
        11 => 0x0200,
        12 => 0x0400,
        13 => 0x0800,
        14 => 0x1000,
        15 => 0x2000,
        16 => 0x4000,
        17 => 0x8000,
        18 => 0xff00,
        _ => 0,
    }
}

fn tkey(s: &Shape) -> usize {
    s.tshape().map(|t| Arc::as_ptr(t) as usize).unwrap_or(0)
}

/// CopyRanges(toedge, fromedge, alpha, beta): each 3D curve and pcurve range of `to` set from the matching one of
/// `from` (same surface handle and location for pcurves), as first + alpha * len, first + beta * len.
fn copy_ranges(to: &Shape, from: &Shape, alpha: f64, beta: f64) {
    let from_reps = match from.tshape().and_then(|t| t.edge_data()) {
        Some(te) => te.curves.clone(),
        None => return,
    };
    let Some(ts) = to.tshape() else { return };
    let Some(mut te) = ts.edge_data_mut() else { return };
    for fr in &from_reps {
        let Some(g) = fr.gcurve() else { continue };
        let is_c3d = fr.is_curve3d();
        if is_c3d {
            if fr.curve3d().is_none() {
                continue;
            }
        } else if fr.pcurve().is_none() {
            continue;
        }
        if !is_c3d && !fr.is_curve_on_surface() {
            continue;
        }
        let (surface, l) = if is_c3d { (None, Location::default()) } else { (fr.surface().cloned(), fr.location().clone()) };
        for tr in te.curves.iter_mut() {
            if tr.gcurve().is_none() {
                continue;
            }
            if is_c3d {
                if !tr.is_curve3d() {
                    continue;
                }
            } else {
                let same_surface = match (&surface, tr.surface()) {
                    (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                    (None, None) => true,
                    _ => false,
                };
                if !tr.is_curve_on_surface() || !same_surface || !l.is_equal(tr.location()) {
                    continue;
                }
            }
            let first = g.first;
            let last = g.last;
            let len = last - first;
            tr.set_range(first + alpha * len, first + beta * len);
            break;
        }
    }
}

#[derive(Clone)]
pub struct ReShape {
    map: IndexedDataMapOfShape<Replacement>,
    new_shapes: MapOfShape,
    status: i32,
    consider_location: bool,
}

impl Default for ReShape {
    fn default() -> Self {
        ReShape { map: IndexedDataMapOfShape::new(), new_shapes: MapOfShape::new(), status: -1, consider_location: false }
    }
}

impl ReShape {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn clear(&mut self) {
        self.map.clear();
        self.new_shapes.clear();
    }
    /// ModeConsiderLocation.
    pub fn set_consider_location(&mut self, b: bool) {
        self.consider_location = b;
    }
    pub fn status_code(&self) -> i32 {
        self.status
    }
    pub fn remove(&mut self, s: &Shape) {
        self.replace_kind(s, &Shape::default(), Kind::Remove);
    }
    pub fn replace(&mut self, s: &Shape, n: &Shape) {
        self.replace_kind(s, n, Kind::Modify);
    }
    /// Merge(parts, product): the first part replaced by the product, the others removed (merged).
    pub fn merge(&mut self, parts: &[Shape], product: &Shape) {
        for (i, p) in parts.iter().enumerate() {
            self.replace_kind(p, product, if i == 0 { Kind::MergeMain } else { Kind::MergeOrdinary });
        }
    }

    fn replace_kind(&mut self, ashape: &Shape, anew: &Shape, kind: Kind) {
        let mut shape = ashape.clone();
        let mut newshape = anew.clone();
        if shape.is_null() || shape.is_equal(&newshape) {
            return;
        }
        match shape.orientation() {
            Orientation::Reversed => {
                shape.reverse();
                newshape.reverse();
            }
            o @ (Orientation::Internal | Orientation::External) => {
                let no = if newshape.orientation() == o { Orientation::Forward } else { Orientation::Reversed };
                newshape.set_orientation(no);
                shape.set_orientation(Orientation::Forward);
            }
            _ => {}
        }
        if self.consider_location {
            let l = newshape.location().multiplied(&shape.location().inverted());
            newshape.set_location(l);
            shape.set_location(Location::default());
        }
        let r = Replacement { result: newshape.clone(), kind };
        match self.map.change_seek(&shape) {
            Some(v) => *v = r,
            None => {
                self.map.add(&shape, r);
            }
        }
        self.new_shapes.add(&newshape);
    }

    pub fn is_recorded(&self, ashape: &Shape) -> bool {
        let mut shape = ashape.clone();
        if self.consider_location {
            shape.set_location(Location::default());
        }
        if shape.is_null() {
            return false;
        }
        self.map.contains(&shape)
    }

    pub fn value(&self, ashape: &Shape) -> Shape {
        if ashape.is_null() {
            return Shape::default();
        }
        let mut shape = ashape.clone();
        if self.consider_location {
            shape.set_location(Location::default());
        }
        let mut from_map = false;
        let mut res = match self.map.seek(&shape) {
            None => shape.clone(),
            Some(r) => {
                let mut res = r.result();
                if shape.orientation() == Orientation::Reversed {
                    res.reverse();
                }
                from_map = true;
                res
            }
        };
        if matches!(shape.orientation(), Orientation::Internal | Orientation::External) {
            res.set_orientation(shape.orientation());
        }
        if self.consider_location {
            if from_map {
                let l = ashape.location().multiplied(res.location());
                res.set_location(l);
            } else {
                res.set_location(ashape.location().clone());
            }
        }
        res
    }

    /// ValueLeaf: Value() iterated to a fixpoint (a removal, an IsSame answer, or a cycle).
    pub fn value_leaf(&self, s: &Shape) -> Shape {
        if s.is_null() {
            return Shape::default();
        }
        let mut cur = s.clone();
        let mut visited = HashSet::new();
        visited.insert(tkey(&cur));
        loop {
            let next = self.value(&cur);
            if next.is_null() || next.is_same(&cur) || !visited.insert(tkey(&next)) {
                return next;
            }
            cur = next;
        }
    }

    /// Status(shape, newsh, last): (status, new shape).
    pub fn status(&mut self, ashape: &Shape, last: bool) -> Result<(i32, Shape)> {
        if ashape.is_null() {
            return Ok((0, Shape::default()));
        }
        let mut shape = ashape.clone();
        let loc_sh = shape.location().clone();
        if self.consider_location {
            shape.set_location(Location::default());
        }
        let (mut newsh, mut res) = match self.map.seek(&shape) {
            None => (shape.clone(), 0),
            Some(r) => (r.result(), 1),
        };
        if res > 0 {
            if newsh.is_null() {
                res = -1;
            } else if newsh.is_equal(&shape) {
                res = 0;
            } else if last && ((self.consider_location && !newsh.is_partner(&shape)) || (!self.consider_location && !newsh.is_same(&shape))) {
                newsh = self.apply(&shape, ShapeEnum::Shape)?;
                if newsh.is_null() {
                    res = -1;
                }
                if newsh.is_equal(&shape) {
                    res = 0;
                }
            }
        }
        if self.consider_location && !newsh.is_null() {
            let l = if res > 0 && !newsh.location().is_identity() { loc_sh.multiplied(newsh.location()) } else { loc_sh };
            newsh.set_location(l);
        }
        Ok((res, newsh))
    }

    /// Apply(shape, until).
    pub fn apply(&mut self, s: &Shape, until: ShapeEnum) -> Result<Shape> {
        let mut in_flight = HashSet::new();
        self.apply_impl(s, until, &mut in_flight)
    }

    fn apply_impl(&mut self, shape: &Shape, until: ShapeEnum, in_flight: &mut HashSet<usize>) -> Result<Shape> {
        self.status = encode_status(0);
        if shape.is_null() {
            return Ok(shape.clone());
        }
        let newsh = self.value(shape);
        if newsh.is_null() {
            self.status = encode_status(2);
            return Ok(newsh);
        }
        if in_flight.contains(&tkey(shape)) {
            return Ok(newsh);
        }
        if (self.consider_location && !newsh.is_partner(shape)) || (!self.consider_location && !newsh.is_same(shape)) {
            in_flight.insert(tkey(shape));
            let res = self.apply_impl(&newsh, until, in_flight)?;
            in_flight.remove(&tkey(shape));
            self.status |= encode_status(1);
            return Ok(res);
        }
        let st = shape.shape_type();
        if st > until || (st == until && until > ShapeEnum::Compound) {
            return Ok(newsh);
        }
        if st == ShapeEnum::Vertex || st == ShapeEnum::Shape {
            return Ok(shape.clone());
        }
        let b = Builder;
        let mut result = shape.empty_copied();
        let orien = shape.orientation();
        result.set_orientation(Orientation::Forward);
        let mut modif = false;
        let mut loc_status = self.status;
        let mut is_empty = true;
        in_flight.insert(tkey(shape));
        for sh in TIter::new(shape, false, true) {
            let newsh = self.apply_impl(&sh, until, in_flight)?;
            if !newsh.is_equal(&sh) {
                if self.status & encode_status(4) != 0 {
                    loc_status |= encode_status(4);
                }
                modif = true;
            }
            if newsh.is_null() {
                loc_status |= encode_status(4);
                continue;
            }
            is_empty = false;
            loc_status |= encode_status(3);
            if st == ShapeEnum::Compound || newsh.shape_type() == sh.shape_type() {
                b.add(&result, &newsh)?;
                continue;
            }
            let mut nitems = 0;
            for subsh in TIter::of(&newsh) {
                if subsh.shape_type() == sh.shape_type() {
                    b.add(&result, &subsh)?;
                } else {
                    loc_status |= encode_status(10);
                }
                nitems += 1;
            }
            if nitems == 0 {
                loc_status |= encode_status(10);
            }
        }
        in_flight.remove(&tkey(shape));
        if !modif {
            return Ok(shape.clone());
        }
        if is_empty && st != ShapeEnum::Vertex && st != ShapeEnum::Edge && st != ShapeEnum::Face {
            result = Shape::default();
        } else {
            match st {
                ShapeEnum::Edge => copy_ranges(&result, shape, 0., 1.),
                ShapeEnum::Face => {
                    if bt::natural_restriction(&Face::from_shape_unchecked(shape.clone())) {
                        b.natural_restriction(&Face::from_shape_unchecked(result.clone()), true)?;
                    }
                }
                ShapeEnum::Wire | ShapeEnum::Shell => result.set_closed(bt::is_closed(&result)),
                _ => {}
            }
            result.set_orientation(orien);
        }
        let kind = if result.is_null() { Kind::Remove } else { Kind::Modify };
        self.replace_kind(shape, &result, kind);
        self.status = loc_status;
        Ok(result)
    }

    /// CopyVertex(V, P, Tol): a copy of the vertex (or its recorded replacement) moved to P, recorded as V's
    /// replacement when V was not recorded; Tol <= 0 keeps V's tolerance.
    pub fn copy_vertex_at(&mut self, v: &Vertex, p: &Pnt, tol: f64) -> Result<Vertex> {
        let recorded = self.is_recorded(v.as_shape());
        let copy = if recorded {
            Vertex::from_shape_unchecked(self.apply(v.as_shape(), ShapeEnum::Shape)?)
        } else {
            Vertex::from_shape_unchecked(v.as_shape().empty_copied())
        };
        let nt = if tol > 0.0 { tol } else { bt::tolerance_vertex(v) };
        Builder.update_vertex(&copy, p, nt)?;
        if !recorded {
            self.replace(v.as_shape(), copy.as_shape());
        }
        Ok(copy)
    }

    /// CopyVertex(V, Tol).
    pub fn copy_vertex(&mut self, v: &Vertex, tol: f64) -> Result<Vertex> {
        self.copy_vertex_at(v, &bt::pnt(v), tol)
    }

    pub fn is_new_shape(&self, s: &Shape) -> bool {
        self.new_shapes.contains(s)
    }
}

/// BRepTools_Substitution (TKBRep/BRepTools/BRepTools_Substitution.cxx): sub-shapes replaced by lists of shapes,
/// the containers above them rebuilt. Substitute's ConstructionError check is a `_Raise_if`, compiled out of
/// OCCT's release build: a second substitution of a copied shape just rebinds it.
#[derive(Clone, Default)]
pub struct Substitution {
    map: IndexedDataMapOfShape<Vec<Shape>>,
}

impl Substitution {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn clear(&mut self) {
        self.map.clear();
    }
    pub fn substitute(&mut self, os: &Shape, ns: &[Shape]) {
        match self.map.change_seek(os) {
            Some(v) => *v = ns.to_vec(),
            None => {
                self.map.add(os, ns.to_vec());
            }
        }
    }
    fn find(&self, s: &Shape) -> Result<&Vec<Shape>> {
        self.map.seek(s).ok_or(crate::Error::NoSuchObject("NCollection_DataMap::Find"))
    }
    pub fn build(&mut self, s: &Shape) -> Result<()> {
        if self.is_copied(s) {
            return Ok(());
        }
        let b = Builder;
        let sf = s.oriented(Orientation::Forward);
        let mut is_modified = false;
        let mut has_sub = false;
        for ss in TIter::of(&sf) {
            self.build(&ss)?;
            if self.is_copied(&ss) {
                is_modified = true;
            }
        }
        let mut news = sf.clone();
        if is_modified {
            news = news.empty_copied();
            if news.shape_type() == ShapeEnum::Edge {
                let (f, l) = bt::range(&occt_topo::Edge::from_shape_unchecked(s.clone()));
                b.range(&occt_topo::Edge::from_shape_unchecked(news.clone()), f, l, false)?;
            }
            for child in TIter::of(&sf) {
                let os = child.orientation();
                let l = self.find(&child)?.clone();
                for nss in l {
                    self.build(&nss)?;
                    let nl = self.find(&nss)?.clone();
                    let new_or = os.compose(nss.orientation());
                    for x in nl {
                        b.add(&news, &x.oriented(new_or))?;
                        has_sub = true;
                    }
                }
            }
            if !has_sub && matches!(news.shape_type(), ShapeEnum::Wire | ShapeEnum::Shell | ShapeEnum::Solid | ShapeEnum::Compound) {
                news = Shape::default();
            }
        }
        let l = if news.is_null() { vec![] } else { vec![news.oriented(Orientation::Forward)] };
        self.substitute(s, &l);
        Ok(())
    }
    pub fn is_copied(&self, s: &Shape) -> bool {
        match self.map.seek(s) {
            None => false,
            Some(l) => l.first().is_none_or(|f| !s.is_same(f)),
        }
    }
    /// Copy(S) (Standard_NoSuchObject_Raise_if is compiled out: the map's own Find still throws when unbound).
    pub fn copy(&self, s: &Shape) -> Result<&Vec<Shape>> {
        self.find(s)
    }
}
