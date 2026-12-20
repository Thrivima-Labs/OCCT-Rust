//! BRepCheck_Face: a face's surface, and its wires against each other (intersections, imbrication, orientation).
//!
//! Port of BRepCheck_Face.cxx. `IntersectWires` intersects the pcurves of every pair of wires (Geom2dInt_GInter,
//! tolerance 1e-10) and accepts contacts at common vertices; `ClassifyWires` classifies each wire against a face
//! bounded by that wire alone (BRepTopAdaptor_FClass2d) to find the outer wire and the holes;
//! `OrientationOfWires` checks that the outer wire and the holes have opposite orientations.
//!
//! The imbrication map (myMapImb) is a DataMap keyed by IsSame in OCCT; it is iterated in bucket order, which
//! follows TShape addresses. Every use of that order here gives the same answer in any order (see
//! docs/occt-check.md), so the port keeps insertion order.

use crate::error::{Error, Result};
use crate::result::ResultBase;
use crate::status::{add, Status};
use crate::tool::curve_on_surface;
use occt_bnd::{geom_bnd_lib2d, BndBox2d};
use occt_brepadaptor::BRepAdaptorSurface;
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomCurve};
use occt_gp::{precision, Pnt, Vec2d};
use occt_int2d::ginter::GInter;
use occt_int2d::intres2d::Domain;
use occt_topo::brep::tool as bt;
use occt_topo::top_tools::MapOfShape;
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, State, Vertex, Wire};

/// A DataMap keyed by IsEqual (the default hasher of TopoDS_Shape).
type BoxMap = Vec<(Shape, BndBox2d)>;

fn box_seek<'a>(m: &'a BoxMap, s: &Shape) -> Option<&'a BndBox2d> {
    m.iter().find(|(k, _)| k.is_equal(s)).map(|(_, b)| b)
}
fn box_bind(m: &mut BoxMap, s: &Shape, b: BndBox2d) {
    match m.iter_mut().find(|(k, _)| k.is_equal(s)) {
        Some(e) => e.1 = b,
        None => m.push((s.clone(), b)),
    }
}

fn load(c: &mut Geom2dAdaptorCurve, pc: Option<HCurve2d>) -> Result<()> {
    match pc {
        Some(pc) => Ok(c.load(&pc)?),
        None => Err(Error::Failure("Standard_NullObject: Geom2dAdaptor_Curve::Load")),
    }
}

/// BRepCheck_Face
#[derive(Clone, Default)]
pub struct FaceCheck {
    pub(crate) base: ResultBase,
    intdone: bool,
    intres: Status,
    imbdone: bool,
    imbres: Status,
    oridone: bool,
    orires: Status,
    gctrl: bool,
    /// myMapImb: wire (IsSame) -> the wires inside it.
    map_imb: Vec<(Shape, Vec<Shape>)>,
}

impl FaceCheck {
    /// BRepCheck_Face(F): Init (with Minimum), geometric controls on.
    pub fn new(f: &Face) -> FaceCheck {
        let mut r = FaceCheck::default();
        r.base.init(f);
        r.minimum();
        r.intdone = false;
        r.imbdone = false;
        r.oridone = false;
        r.gctrl = true;
        r
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }

    fn imb_find(&self, s: &Shape) -> Option<usize> {
        self.map_imb.iter().position(|(k, _)| k.is_same(s))
    }

    /// Minimum: NoSurface.
    pub fn minimum(&mut self) {
        if self.base.min {
            return;
        }
        let me = self.base.shape.clone();
        let no_surface = me.tshape().expect("face").face_data().expect("BRep_TFace").surface.is_none();
        let lst = self.base.own_mut();
        if no_surface {
            add(lst, Status::NoSurface);
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        self.base.min = true;
    }

    /// InContext(S): only SubshapeNotInShape.
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        if self.base.map.is_bound(s) {
            return Ok(());
        }
        let me = self.base.shape.clone();
        let mut exp = Explorer::find(s, ShapeEnum::Face);
        while exp.more() {
            if exp.current().is_same(&me) {
                break;
            }
            exp.next();
        }
        let found = exp.more();
        let lst = self.base.map.bound(s);
        if !found {
            add(lst, Status::SubshapeNotInShape);
            return Ok(());
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        Ok(())
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    pub fn geometric_controls(&self) -> bool {
        self.gctrl
    }
    pub fn set_geometric_controls(&mut self, b: bool) {
        if self.gctrl != b {
            if b {
                self.intdone = false;
                self.imbdone = false;
                self.oridone = false;
            }
            self.gctrl = b;
        }
    }

    /// SetUnorientable(): UnorientableShape in the own list.
    pub fn set_unorientable(&mut self) {
        add(self.base.own_mut(), Status::UnorientableShape);
    }
    /// SetStatus(S)
    pub fn set_status(&mut self, s: Status) {
        add(self.base.own_mut(), s);
    }
    /// IsUnorientable()
    pub fn is_unorientable(&self) -> bool {
        if self.oridone {
            return self.orires != Status::NoError;
        }
        self.base.status().contains(&Status::UnorientableShape)
    }

    fn record(&mut self, update: bool, s: Status) -> Status {
        if update {
            add(self.base.own_mut(), s);
        }
        s
    }

    /// IntersectWires(Update): RedundantWire, IntersectingWires.
    pub fn intersect_wires(&mut self, update: bool) -> Result<Status> {
        if self.intdone {
            let r = self.intres;
            return Ok(self.record(update, r));
        }
        self.intdone = true;
        self.intres = Status::NoError;
        let me = self.base.shape.clone();
        let face = Face::from_shape_unchecked(me.clone());
        let mut exp1 = Explorer::find(&me.oriented(Orientation::Forward), ShapeEnum::Wire);
        while exp1.more() {
            if self.imb_find(exp1.current()).is_none() {
                self.map_imb.push((exp1.current().clone(), Vec::new()));
            } else {
                self.intres = Status::RedundantWire;
                let r = self.intres;
                return Ok(self.record(update, r));
            }
            exp1.next();
        }
        let mut c = Geom2dAdaptorCurve::default();
        let mut map_box: BoxMap = Vec::new();
        let mut exp1 = Explorer::find(&me, ShapeEnum::Wire);
        while exp1.more() {
            let wire = exp1.current().clone();
            let mut box_w = BndBox2d::default();
            let mut exp2 = Explorer::find(&wire, ShapeEnum::Edge);
            while exp2.more() {
                let edge = Edge::from_shape_unchecked(exp2.current().clone());
                let (pc, mut first, mut last) = curve_on_surface(&edge, &face)?;
                load(&mut c, pc)?;
                if c.first_parameter() > first {
                    first = c.first_parameter();
                }
                if c.last_parameter() < last {
                    last = c.last_parameter();
                }
                let mut box_e = BndBox2d::default();
                geom_bnd_lib2d::add_curve2d_range(&c, first, last, 0., &mut box_e)?;
                box_bind(&mut map_box, exp2.current(), box_e);
                box_w.add(&box_e);
                exp2.next();
            }
            box_bind(&mut map_box, &wire, box_w);
            exp1.next();
        }
        let nbwire = self.map_imb.len();
        let mut index = 1;
        while index < nbwire {
            let mut exp1 = Explorer::find(&me, ShapeEnum::Wire);
            let mut indexbis = 0;
            while exp1.more() {
                indexbis += 1;
                if indexbis == index {
                    break;
                }
                exp1.next();
            }
            let wir1 = exp1.current().clone();
            let mut box1 = BndBox2d::default();
            let mut box2 = BndBox2d::default();
            if let Some(b) = box_seek(&map_box, &wir1) {
                box1 = *b;
            }
            exp1.next();
            while exp1.more() {
                let wir2 = exp1.current().clone();
                exp1.next();
                if let Some(b) = box_seek(&map_box, &wir2) {
                    box2 = *b;
                }
                if !box1.is_void() && !box2.is_void() && box1.is_out(&box2) {
                    continue;
                }
                if intersect(&wir1, &wir2, &face, &map_box)? {
                    self.intres = Status::IntersectingWires;
                    let r = self.intres;
                    return Ok(self.record(update, r));
                }
            }
            index += 1;
        }
        let r = self.intres;
        Ok(self.record(update, r))
    }

    /// ClassifyWires(Update): InvalidImbricationOfWires.
    pub fn classify_wires(&mut self, update: bool) -> Result<Status> {
        if self.imbdone {
            let r = self.imbres;
            return Ok(self.record(update, r));
        }
        self.imbdone = true;
        self.imbres = self.intersect_wires(false)?;
        if self.imbres != Status::NoError {
            let r = self.imbres;
            return Ok(self.record(update, r));
        }
        let nbwire = self.map_imb.len();
        if nbwire < 1 {
            let r = self.imbres;
            return Ok(self.record(update, r));
        }
        let me = self.base.shape.clone();
        let forward_face = Face::from_shape_unchecked(me.oriented(Orientation::Forward));
        let mut wire_boxes: BoxMap = Vec::new();
        let mut exp1 = Explorer::find(&forward_face, ShapeEnum::Wire);
        while exp1.more() {
            let w = Wire::from_shape_unchecked(exp1.current().clone());
            if let Some(b) = compute_wire_uv_bounds(&forward_face, &w)? {
                box_bind(&mut wire_boxes, &w, b);
            }
            exp1.next();
        }
        let builder = Builder;
        let mut exp1 = Explorer::find(&forward_face, ShapeEnum::Wire);
        while exp1.more() {
            let wir1 = exp1.current().clone();
            exp1.next();
            let mut new_face = me.empty_copied();
            new_face.set_orientation(Orientation::Forward);
            builder.add(&new_face, &wir1)?;
            let new_face = Face::from_shape_unchecked(new_face);
            let fclass = FClass2d::new(&new_face, precision::p_confusion())?;
            let mut bien_oriente = false;
            if fclass.perform_infinite_point()? != State::Out {
                bien_oriente = true;
                if let Some(i) = self.imb_find(&wir1) {
                    self.map_imb.remove(i);
                }
                self.map_imb.push((wir1.reversed(), Vec::new()));
            }
            let box1 = box_seek(&wire_boxes, &wir1).cloned();
            let mut exp2 = Explorer::find(&forward_face, ShapeEnum::Wire);
            while exp2.more() {
                let wir2 = exp2.current().clone();
                exp2.next();
                if wir2.is_same(&wir1) {
                    continue;
                }
                let box2 = box_seek(&wire_boxes, &wir2);
                if let (Some(b1), Some(b2)) = (&box1, box2) {
                    if b1.is_out(b2) {
                        continue;
                    }
                }
                if is_inside(&wir2, bien_oriente, &fclass, &new_face)? {
                    let i = self.imb_find(&wir1).ok_or(Error::Failure("Standard_NoSuchObject: myMapImb"))?;
                    self.map_imb[i].1.push(wir2);
                }
            }
        }
        let mut wext: Option<Shape> = None;
        for (k, v) in &self.map_imb {
            if !v.is_empty() {
                if wext.is_none() {
                    wext = Some(k.clone());
                } else {
                    self.imbres = Status::InvalidImbricationOfWires;
                    let r = self.imbres;
                    return Ok(self.record(update, r));
                }
            }
        }
        if let Some(w) = wext {
            let i = self.imb_find(&w).expect("bound");
            if self.map_imb[i].1.len() != nbwire - 1 {
                self.imbres = Status::InvalidImbricationOfWires;
                let r = self.imbres;
                return Ok(self.record(update, r));
            }
        }
        let r = self.imbres;
        Ok(self.record(update, r))
    }

    /// OrientationOfWires(Update): InvalidImbricationOfWires, BadOrientationOfSubshape.
    pub fn orientation_of_wires(&mut self, update: bool) -> Result<Status> {
        let me = self.base.shape.clone();
        let infinite = me.infinite();
        if self.oridone {
            let r = self.orires;
            return Ok(self.record(update, r));
        }
        self.oridone = true;
        self.orires = self.classify_wires(false)?;
        if self.orires != Status::NoError {
            let r = self.orires;
            return Ok(self.record(update, r));
        }
        let nbwire = self.map_imb.len();
        let mut wext: Option<Shape> = None;
        if nbwire == 1 {
            if !infinite {
                wext = Some(self.map_imb[0].0.clone());
            }
        } else {
            for (k, v) in &self.map_imb {
                if !v.is_empty() {
                    wext = Some(k.clone());
                }
            }
        }
        if wext.is_none() && !infinite {
            if nbwire > 0 {
                self.orires = Status::InvalidImbricationOfWires;
            }
            let r = self.orires;
            return Ok(self.record(update, r));
        }
        let fwd = me.oriented(Orientation::Forward);
        let mut exp = Explorer::find(&fwd, ShapeEnum::Wire);
        while exp.more() {
            let wir = exp.current().clone();
            exp.next();
            match &wext {
                Some(w) if wir.is_same(w) => {
                    if wir.orientation() != w.orientation() {
                        if check_thin(&wir, &fwd)? {
                            return Ok(self.orires);
                        }
                        self.orires = Status::BadOrientationOfSubshape;
                        let r = self.orires;
                        return Ok(self.record(update, r));
                    }
                }
                _ => {
                    let Some(i) = self.imb_find(&wir) else {
                        // itm.Key() on an exhausted iterator.
                        return Err(Error::NotImplemented(
                            "undefined behaviour in OCCT: BRepCheck_Face::OrientationOfWires wire not in map",
                        ));
                    };
                    if self.map_imb[i].0.orientation() == wir.orientation() {
                        self.orires = Status::BadOrientationOfSubshape;
                        let r = self.orires;
                        return Ok(self.record(update, r));
                    }
                }
            }
        }
        let r = self.orires;
        Ok(self.record(update, r))
    }
}

/// Intersect(Wire1, Wire2, Face, MapEdgeBox): the pcurves of the two wires cross away from their common vertices.
fn intersect(wir1: &Shape, wir2: &Shape, f: &Face, map_box: &BoxMap) -> Result<bool> {
    let inter2d_tol = 1.0e-10;
    let mut map_w1 = MapOfShape::new();
    let mut exp1 = Explorer::find(wir1, ShapeEnum::Vertex);
    while exp1.more() {
        map_w1.add(exp1.current());
        exp1.next();
    }
    let mut common: Vec<Vertex> = Vec::new();
    let mut exp2 = Explorer::find(wir2, ShapeEnum::Vertex);
    while exp2.more() {
        if map_w1.contains(exp2.current()) {
            common.push(Vertex::from_shape_unchecked(exp2.current().clone()));
        }
        exp2.next();
    }
    let surf = BRepAdaptorSurface::new(f, false)?;
    let mut pnt_seq: Vec<Pnt> = Vec::new();
    for v in &common {
        let p2d = bt::parameters(v, f)?;
        pnt_seq.push(surf.d0(p2d.x(), p2d.y())?);
    }
    let mut c1 = Geom2dAdaptorCurve::default();
    let mut c2 = Geom2dAdaptorCurve::default();
    let mut inter = GInter::new();
    let mut d1 = Domain::default();
    let mut d2 = Domain::default();
    let mut exp1 = Explorer::find(wir1, ShapeEnum::Edge);
    while exp1.more() {
        let edg1 = Edge::from_shape_unchecked(exp1.current().clone());
        exp1.next();
        let (pc1, mut first1, mut last1) = curve_on_surface(&edg1, f)?;
        load(&mut c1, pc1)?;
        if c1.first_parameter() > first1 {
            first1 = c1.first_parameter();
        }
        if c1.last_parameter() < last1 {
            last1 = c1.last_parameter();
        }
        let mut box1 = BndBox2d::default();
        if let Some(b) = box_seek(map_box, &edg1) {
            box1 = *b;
        }
        if box1.is_void() {
            geom_bnd_lib2d::add_curve2d_range(&c1, first1, last1, 0., &mut box1)?;
        }
        let mut exp2 = Explorer::find(wir2, ShapeEnum::Edge);
        while exp2.more() {
            let edg2 = Edge::from_shape_unchecked(exp2.current().clone());
            exp2.next();
            if edg1.is_same(&edg2) {
                continue;
            }
            let (pc2, mut first2, mut last2) = curve_on_surface(&edg2, f)?;
            load(&mut c2, pc2)?;
            if c2.first_parameter() > first2 {
                first2 = c2.first_parameter();
            }
            if c2.last_parameter() < last2 {
                last2 = c2.last_parameter();
            }
            let mut box2 = BndBox2d::default();
            if let Some(b) = box_seek(map_box, &edg2) {
                box2 = *b;
            }
            if box2.is_void() {
                geom_bnd_lib2d::add_curve2d_range(&c2, first2, last2, 0., &mut box2)?;
            }
            if box1.is_out(&box2) {
                continue;
            }
            let (pf1, pl1) = bt::uv_points_face(&edg1, f);
            d1.set_values(&pf1, first1, inter2d_tol, &pl1, last1, inter2d_tol);
            let (pf2, pl2) = bt::uv_points_face(&edg2, f);
            d2.set_values(&pf2, first2, inter2d_tol, &pl2, last2, inter2d_tol);
            inter.perform_domains(&c1, &d1, &c2, &d2, inter2d_tol, inter2d_tol)?;
            if !inter.is_done() {
                return Ok(true);
            }
            let nbs = inter.nb_segments()?;
            if nbs > 0 {
                if pnt_seq.is_empty() {
                    return Ok(true);
                }
                let mut nb_coinc = 0;
                for i in 1..=nbs {
                    let seg = inter.segment(i)?;
                    if !seg.has_first_point() || !seg.has_last_point() {
                        return Ok(true);
                    }
                    let fp2 = *seg.first_point()?.value();
                    let lp2 = *seg.last_point()?.value();
                    let fp = surf.d0(fp2.x(), fp2.y())?;
                    let lp = surf.d0(lp2.x(), lp2.y())?;
                    for (j, p) in pnt_seq.iter().enumerate() {
                        let tolv = bt::tolerance_vertex(&common[j]);
                        if fp.distance(p) <= tolv || lp.distance(p) <= tolv {
                            nb_coinc += 1;
                            break;
                        }
                    }
                }
                return Ok(nb_coinc != nbs);
            }
            let nbp = inter.nb_points()?;
            if nbp > 0 {
                if pnt_seq.is_empty() {
                    return Ok(true);
                }
                let mut nb_coinc = 0;
                for i in 1..=nbp {
                    let p2d = *inter.point(i)?.value();
                    let p = surf.d0(p2d.x(), p2d.y())?;
                    for (j, q) in pnt_seq.iter().enumerate() {
                        let mut tolv = bt::tolerance_vertex(&common[j]);
                        tolv += 1.0e-8;
                        if p.square_distance(q) <= tolv * tolv {
                            nb_coinc += 1;
                            break;
                        }
                    }
                }
                return Ok(nb_coinc != nbp);
            }
        }
    }
    Ok(false)
}

/// ComputeWireUVBounds(Face, Wire): the UV box of a closed wire with finite pcurves inside their curves.
fn compute_wire_uv_bounds(f: &Face, w: &Wire) -> Result<Option<BndBox2d>> {
    if !bt::is_closed(w) {
        return Ok(None);
    }
    let mut bx = BndBox2d::default();
    let mut exp = Explorer::find(w, ShapeEnum::Edge);
    while exp.more() {
        let e = Edge::from_shape_unchecked(exp.current().clone());
        exp.next();
        let (pc, first, last) = curve_on_surface(&e, f)?;
        let Some(pc) = pc else { return Ok(None) };
        let ca = Geom2dAdaptorCurve::new(&pc)?;
        if precision::is_infinite(first)
            || precision::is_infinite(last)
            || first < ca.first_parameter()
            || last > ca.last_parameter()
        {
            return Ok(None);
        }
        geom_bnd_lib2d::add_curve2d_range(&ca, first, last, precision::p_confusion(), &mut bx)?;
    }
    if bx.is_void() || bx.is_open_x_min() || bx.is_open_x_max() || bx.is_open_y_min() || bx.is_open_y_max() {
        return Ok(None);
    }
    Ok(Some(bx))
}

/// IsInside(Wire, WireBienOriente, FClass2d, Face): the first usable point of the wire is outside the classified
/// wire (when that wire bounds a finite region) or inside it.
fn is_inside(w: &Shape, bien_oriente: bool, fclass: &FClass2d, f: &Face) -> Result<bool> {
    let mut exp = Explorer::find(w, ShapeEnum::Edge);
    while exp.more() {
        let e = Edge::from_shape_unchecked(exp.current().clone());
        exp.next();
        let (c2d, first, last) = curve_on_surface(&e, f)?;
        let parameter;
        if !precision::is_negative_infinite(first) && !precision::is_positive_infinite(last) {
            parameter = (first + last) * 0.5;
            if (parameter - first).abs() < precision::p_confusion() {
                continue;
            }
            let (c3, f3, l3) = bt::curve_transformed(&e)?;
            let Some(c3) = c3 else { continue };
            let p0 = c3.d0(first)?;
            let p1 = c3.d0((f3 + l3) / 2.)?;
            if p0.distance(&p1) < precision::confusion() {
                continue;
            }
        } else if precision::is_negative_infinite(first) && precision::is_positive_infinite(last) {
            parameter = 0.;
        } else if precision::is_negative_infinite(first) {
            parameter = last - 1.;
        } else {
            parameter = first + 1.;
        }
        let Some(c2d) = c2d else {
            return Err(Error::NotImplemented("undefined behaviour in OCCT: BRepCheck_Face IsInside without pcurve"));
        };
        let p2d = c2d.d0(parameter)?;
        let state = fclass.perform(&p2d, false)?;
        return Ok(if bien_oriente { state == State::Out } else { state == State::In });
    }
    Ok(false)
}

/// CheckThin(Wire, Face): a wire of two edges between the same two vertices that run back over each other.
fn check_thin(w: &Shape, f: &Shape) -> Result<bool> {
    let face = Face::from_shape_unchecked(f.clone());
    let mut le: Vec<Edge> = Vec::new();
    let mut exp = Explorer::find(w, ShapeEnum::Edge);
    while exp.more() {
        le.push(Edge::from_shape_unchecked(exp.current().clone()));
        exp.next();
    }
    if le.len() != 2 {
        return Ok(false);
    }
    let (e1, e2) = (&le[0], &le[1]);
    let (v1, v2) = top_exp::vertices(e1, false);
    let (v3, v4) = top_exp::vertices(e2, false);
    if v1.is_null() || v2.is_null() || v3.is_null() || v4.is_null() {
        return Ok(false);
    }
    if v1.is_same(&v2) || v3.is_same(&v4) {
        return Ok(false);
    }
    let sf = v1.is_same(&v3) || v1.is_same(&v4);
    let sl = v2.is_same(&v3) || v2.is_same(&v4);
    if !sf || !sl {
        return Ok(false);
    }
    let (pc1, f1, l1) = curve_on_surface(e1, &face)?;
    let (pc2, f2, l2) = curve_on_surface(e2, &face)?;
    let (Some(pc1), Some(pc2)) = (pc1, pc2) else { return Ok(false) };
    let d1 = (l1 - f1).abs() / 100.;
    let d2 = (l2 - f2).abs() / 100.;
    let m1 = (l1 + f1) * 0.5;
    let m2 = (l2 + f2) * 0.5;
    let p1f = pc1.d0(m1 - d1)?;
    let p1l = pc1.d0(m1 + d1)?;
    let p2f = pc2.d0(m2 - d2)?;
    let p2l = pc2.d0(m2 + d2)?;
    let vc1 = Vec2d::from_points(&p1f, &p1l);
    let vc2 = Vec2d::from_points(&p2f, &p2l);
    Ok(vc1.dot(&vc2) < 0. || e1.orientation() != e2.orientation())
}
