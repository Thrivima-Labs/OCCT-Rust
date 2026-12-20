//! BRepCheck_Wire: a wire on its own (empty, connected) and in a face (self-intersection of the pcurves, closure in
//! 3D and in 2D, orientation of the edges along the wire).
//!
//! Port of BRepCheck_Wire.cxx. `SelfIntersect` intersects every pcurve with itself and with every other pcurve of
//! the wire (Geom2dInt_GInter, tolerance 1e-10) and accepts crossings near a common vertex; `Orientation` walks the
//! wire from vertex to vertex, choosing in 2D (ChoixUV) where more than one edge leaves a vertex.

use crate::error::{Error, Result};
use crate::result::ResultBase;
use crate::status::{add, Status};
use crate::tool::{curve_on_surface, dir_nc, EqualMap};
use occt_bnd::{geom_bnd_lib2d, BndBox2d};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, WireExplorer};
use occt_geom::geom2d::HCurve2d;
use occt_geom::{CurveType, Geom2dAdaptorCurve, GeomCurve};
use occt_gp::{elclib, precision, Lin, Pnt, Pnt2d, Vec2d};
use occt_int2d::ginter::GInter;
use occt_int2d::intres2d::{Domain, IntersectionPoint, Position};
use occt_topo::brep::tool as bt;
use occt_topo::top_tools::{IndexedDataMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{top_exp, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

type MapVE = IndexedDataMapOfShape<Vec<Shape>>;

fn is_oriented(s: &Shape) -> bool {
    matches!(s.orientation(), Orientation::Forward | Orientation::Reversed)
}

/// OCCT's IsEqual(double, double): |a - b| < RealSmall.
fn real_is_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < f64::MIN_POSITIVE
}

/// BRepCheck_Wire
#[derive(Clone, Default)]
pub struct WireCheck {
    pub(crate) base: ResultBase,
    cdone: bool,
    cstat: Status,
    gctrl: bool,
    map_ve: MapVE,
}

impl WireCheck {
    /// BRepCheck_Wire(W): Init, then Minimum.
    pub fn new(w: &Wire) -> WireCheck {
        let mut r = WireCheck::default();
        r.base.init(w);
        r.minimum();
        r
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }

    /// Minimum: EmptyWire, NotConnected.
    pub fn minimum(&mut self) {
        self.cdone = false;
        self.gctrl = true;
        if self.base.min {
            return;
        }
        let me = self.base.shape.clone();
        let mut lst = std::mem::take(self.base.own_mut());
        let mut exp = Explorer::find(&me, ShapeEnum::Edge);
        let mut nbedge = 0;
        self.map_ve.clear();
        while exp.more() {
            nbedge += 1;
            let mut expv = Explorer::find(exp.current(), ShapeEnum::Vertex);
            while expv.more() {
                let vtx = expv.current();
                let mut index = self.map_ve.find_index(vtx);
                if index == 0 {
                    index = self.map_ve.add(vtx, Vec::new());
                }
                self.map_ve.change_from_index(index).push(exp.current().clone());
                expv.next();
            }
            exp.next();
        }
        if nbedge == 0 {
            add(&mut lst, Status::EmptyWire);
        } else if nbedge >= 2 {
            let mut map_e = MapOfShape::new();
            exp.reinit();
            propagate(&self.map_ve, exp.current(), &mut map_e);
            exp.reinit();
            while exp.more() {
                if !map_e.contains(exp.current()) {
                    add(&mut lst, Status::NotConnected);
                    break;
                }
                exp.next();
            }
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        *self.base.own_mut() = lst;
        self.map_ve.clear();
        self.base.min = true;
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    /// SetStatus(S): add S to the wire's own list.
    pub fn set_status(&mut self, s: Status) {
        add(self.base.own_mut(), s);
    }

    pub fn geometric_controls(&self) -> bool {
        self.gctrl
    }
    pub fn set_geometric_controls(&mut self, b: bool) {
        if self.gctrl != b {
            if b {
                self.cdone = false;
            }
            self.gctrl = b;
        }
    }

    /// InContext(S): in a face, SelfIntersect (updating the own list), Closed, Orientation, Closed2d; the first
    /// failure is recorded.
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        if self.base.map.is_bound(s) {
            return Ok(());
        }
        self.base.map.bound(s);
        let me = self.base.shape.clone();
        let mut exp = Explorer::find(s, ShapeEnum::Wire);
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
        let mut st = Status::NoError;
        if s.shape_type() == ShapeEnum::Face {
            let f = Face::from_shape_unchecked(s.clone());
            if self.gctrl {
                st = self.self_intersect(&f, true)?.0;
            }
            if st == Status::NoError {
                st = self.closed(false)?;
                if st == Status::NoError {
                    st = self.orientation(&f, false)?;
                    if st == Status::NoError {
                        st = self.closed2d(&f, false)?;
                    }
                }
            }
        }
        let lst = self.base.map.bound(s);
        if st != Status::NoError {
            add(lst, st);
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        Ok(())
    }

    /// Closed(Update): NotConnected, RedundantEdge, NotClosed (computed once).
    pub fn closed(&mut self, update: bool) -> Result<Status> {
        if self.cdone {
            if update {
                let c = self.cstat;
                add(self.base.own_mut(), c);
            }
            return Ok(self.cstat);
        }
        self.cdone = true;
        let first = self.base.status().first().copied().unwrap_or(Status::NoError);
        if first != Status::NoError {
            self.cstat = first;
            return Ok(self.cstat);
        }
        self.cstat = Status::NoError;
        let me = self.base.shape.clone();
        let mut map_s = MapOfShape::new();
        // Cradoc: edge (IsSame) -> its occurrences; only the counts and orientations matter.
        let mut cradoc: Vec<(Shape, Vec<Orientation>)> = Vec::new();
        self.map_ve.clear();
        let mut exp = Explorer::find(&me, ShapeEnum::Edge);
        while exp.more() {
            let e = exp.current().clone();
            if is_oriented(&e) {
                match cradoc.iter_mut().find(|(k, _)| k.is_same(&e)) {
                    Some((_, v)) => v.push(e.orientation()),
                    None => cradoc.push((e.clone(), vec![e.orientation()])),
                }
                map_s.add(&e);
                let mut expv = Explorer::find(&e, ShapeEnum::Vertex);
                while expv.more() {
                    if is_oriented(expv.current()) {
                        let mut index = self.map_ve.find_index(expv.current());
                        if index == 0 {
                            index = self.map_ve.add(expv.current(), Vec::new());
                        }
                        self.map_ve.change_from_index(index).push(e.clone());
                    }
                    expv.next();
                }
            }
            exp.next();
        }
        let nbori = map_s.extent();
        if nbori >= 2 {
            map_s.clear();
            exp.reinit();
            while exp.more() {
                if is_oriented(exp.current()) {
                    break;
                }
                exp.next();
            }
            let start = exp.current().clone();
            propagate(&self.map_ve, &start, &mut map_s);
        }
        if nbori != map_s.extent() {
            self.cstat = Status::NotConnected;
            if update {
                add(self.base.own_mut(), Status::NotConnected);
            }
            return Ok(self.cstat);
        }
        for (_, v) in &cradoc {
            let yabug = v.len() >= 3 || (v.len() == 2 && v[0] == v[1]);
            if yabug {
                self.cstat = Status::RedundantEdge;
                if update {
                    add(self.base.own_mut(), Status::RedundantEdge);
                }
                return Ok(self.cstat);
            }
        }
        for i in 1..=self.map_ve.extent() {
            if !self.map_ve.find_from_index(i).len().is_multiple_of(2) {
                self.cstat = Status::NotClosed;
                if update {
                    add(self.base.own_mut(), Status::NotClosed);
                }
                return Ok(self.cstat);
            }
        }
        if update {
            let c = self.cstat;
            add(self.base.own_mut(), c);
        }
        Ok(self.cstat)
    }

    /// Closed2d(F, Update): the wire closed in the face's parametric space and in 3D.
    pub fn closed2d(&mut self, face: &Face, update: bool) -> Result<Status> {
        let mut closed_stat = self.closed(false)?;
        if closed_stat != Status::NoError {
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        }
        let face_surface = BRepAdaptorSurface::new(face, false)?;
        let me = self.base.shape.clone();
        let mut nb_oriented = 0;
        let mut exp = Explorer::find(&me, ShapeEnum::Edge);
        while exp.more() {
            if is_oriented(exp.current()) {
                nb_oriented += 1;
            }
            exp.next();
        }
        if nb_oriented == 0 {
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        }
        let mut nb_found = 0;
        let mut wexp = WireExplorer::with_face(&Wire::from_shape_unchecked(me.clone()), face)?;
        let first_edge = wexp.current().clone();
        let first_vertex = wexp.current_vertex().clone();
        let mut last_edge = Edge::default();
        while wexp.more() {
            nb_found += 1;
            last_edge = wexp.current().clone();
            wexp.next()?;
        }
        if nb_found != nb_oriented {
            closed_stat = Status::NotClosed;
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        }
        let (af, al) = bt::range(&first_edge);
        let first_inf = (first_edge.orientation() == Orientation::Forward && precision::is_negative_infinite(af))
            || (first_edge.orientation() == Orientation::Reversed && precision::is_positive_infinite(al));
        let (af, al) = bt::range(&last_edge);
        let last_inf = (last_edge.orientation() == Orientation::Forward && precision::is_positive_infinite(al))
            || (last_edge.orientation() == Orientation::Reversed && precision::is_negative_infinite(af));
        if first_inf && last_inf {
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        } else if first_vertex.is_null() {
            closed_stat = Status::NotClosed;
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        }
        let (p_temp, mut p_last) = bt::uv_points_face(&last_edge, face);
        if last_edge.orientation() == Orientation::Reversed {
            p_last = p_temp;
        }
        let p_first = if first_edge.orientation() == Orientation::Reversed {
            bt::uv_points_face(&first_edge, face).1
        } else {
            bt::uv_points_face(&first_edge, face).0
        };
        if !is_closed2d_for_periodic_face(face, &p_first, &p_last, &first_vertex)? {
            closed_stat = Status::NotClosed;
            if update {
                add(self.base.own_mut(), closed_stat);
            }
            return Ok(closed_stat);
        }
        let cur_vertex = wexp.current_vertex().clone();
        let tol3d = bt::tolerance_vertex(&first_vertex).max(bt::tolerance_vertex(&cur_vertex));
        let pnt_ref = bt::pnt(&first_vertex);
        let pnt = bt::pnt(&cur_vertex);
        if !is_distance_in_2d_tolerance(&face_surface, &p_first, &p_last, tol3d)? {
            closed_stat = Status::NotClosed;
        }
        if !(pnt_ref.distance(&pnt) < tol3d) {
            closed_stat = Status::NotClosed;
        }
        if update {
            add(self.base.own_mut(), closed_stat);
        }
        Ok(closed_stat)
    }

    /// Orientation(F, Update): the edges chain from vertex to vertex (BadOrientationOfSubshape, NotClosed,
    /// InvalidDegeneratedFlag).
    pub fn orientation(&mut self, f: &Face, update: bool) -> Result<Status> {
        let mut ostat = self.closed(false)?;
        if ostat != Status::NotClosed && ostat != Status::NoError {
            if update {
                add(self.base.own_mut(), ostat);
            }
            return Ok(ostat);
        }
        ostat = Status::NoError;
        let me = self.base.shape.clone();
        let mut vf = Shape::default();
        let mut vl = Shape::default();
        let mut ortmp = Orientation::Forward;
        let mut map_s = MapOfShape::new();
        let mut the_edge = Shape::default();
        let mut the_ref = Shape::default();
        let mut exp = Explorer::find(&me, ShapeEnum::Edge);
        while exp.more() {
            let edg = exp.current().clone();
            if is_oriented(&edg) {
                map_s.add(&edg);
                the_edge = edg.clone();
                the_ref = edg.clone();
                let mut vte = Explorer::find(&edg, ShapeEnum::Vertex);
                while vte.more() {
                    let vto = vte.current().orientation();
                    if vto == Orientation::Forward {
                        vf = vte.current().clone();
                    } else if vto == Orientation::Reversed {
                        vl = vte.current().clone();
                    }
                    if !vf.is_null() && !vl.is_null() {
                        break;
                    }
                    vte.next();
                }
                if vf.is_null() && vl.is_null() {
                    ostat = Status::InvalidDegeneratedFlag;
                }
                break;
            }
            exp.next();
        }
        let mycstat = self.cstat;
        if ostat == Status::NoError {
            let mut index = 1;
            let nb_ori_no_degen = self.map_ve.extent() as i32;
            let is_go_fwd = !vl.is_null();
            while index < nb_ori_no_degen {
                let mut ledge: Vec<Shape> = Vec::new();
                let ind = if !vl.is_null() {
                    self.map_ve.find_index(&vl)
                } else if !vf.is_null() {
                    self.map_ve.find_index(&vf)
                } else {
                    ostat = Status::InvalidDegeneratedFlag;
                    break;
                };
                if ind == 0 {
                    // myMapVE(0): Standard_OutOfRange, compiled out in release; OCCT reads out of bounds.
                    return Err(Error::NotImplemented("undefined behaviour in OCCT: BRepCheck_Wire::Orientation index 0"));
                }
                let edges = self.map_ve.find_from_index(ind).clone();
                for edg in &edges {
                    let orient = edg.orientation();
                    let contains = map_s.contains(edg);
                    if contains {
                        ortmp = map_s.iter().find(|k| k.is_same(edg)).expect("in map").orientation();
                    }
                    if contains && ortmp == orient && !edg.is_same(&the_edge) {
                        // ListOfPassedEdge: filled and never read.
                    }
                    if !contains || ortmp != orient {
                        let mut vte = Explorer::find(edg, ShapeEnum::Vertex);
                        while vte.more() {
                            let vto = vte.current().orientation();
                            if !vl.is_null() {
                                if vto == Orientation::Forward && vl.is_same(vte.current()) {
                                    ledge.push(edg.clone());
                                    break;
                                }
                            } else if vto == Orientation::Reversed && vf.is_same(vte.current()) {
                                ledge.push(edg.clone());
                                break;
                            }
                            vte.next();
                        }
                    }
                }
                let mut nbconnex = ledge.len();
                let mut changedesens = false;
                if nbconnex == 0 {
                    if mycstat == Status::NotClosed {
                        if vl.is_null() {
                            if update {
                                add(self.base.own_mut(), ostat);
                            }
                            return Ok(ostat);
                        } else {
                            index -= 1;
                            vl.nullify();
                            the_edge = the_ref.clone();
                            changedesens = true;
                        }
                    } else {
                        ostat = Status::BadOrientationOfSubshape;
                        if update {
                            add(self.base.own_mut(), ostat);
                        }
                        return Ok(ostat);
                    }
                } else {
                    let pivot = if !vl.is_null() { vl.clone() } else { vf.clone() };
                    choix_uv(&pivot, &the_edge, f, &mut ledge)?;
                    nbconnex = ledge.len();
                }
                if nbconnex >= 2 {
                    ostat = Status::BadOrientationOfSubshape;
                    if update {
                        add(self.base.own_mut(), ostat);
                    }
                    return Ok(ostat);
                } else if nbconnex == 1 {
                    let mut found = false;
                    let mut vte = Explorer::find(&ledge[0], ShapeEnum::Vertex);
                    while vte.more() {
                        let vto = vte.current().orientation();
                        if !vl.is_null() {
                            if vto == Orientation::Reversed {
                                vl = vte.current().clone();
                                found = true;
                                break;
                            }
                        } else if vto == Orientation::Forward {
                            vf = vte.current().clone();
                            found = true;
                            break;
                        }
                        vte.next();
                    }
                    map_s.add(&ledge[0]);
                    the_edge = ledge[0].clone();
                    if !found {
                        if !vl.is_null() {
                            vl.nullify();
                        } else {
                            vf.nullify();
                        }
                    }
                } else if !changedesens {
                    ostat = Status::NotClosed;
                    if update {
                        add(self.base.own_mut(), ostat);
                    }
                    return Ok(ostat);
                }
                let mut v_ref = Shape::default();
                let mut is_check_close = false;
                if is_go_fwd && !vf.is_null() {
                    v_ref = vf.clone();
                    is_check_close = true;
                } else if !is_go_fwd && !vl.is_null() {
                    v_ref = vl.clone();
                    is_check_close = true;
                }
                if index == 1 && mycstat != Status::NotClosed && is_check_close {
                    ledge.clear();
                    let ind = self.map_ve.find_index(&v_ref);
                    if ind == 0 {
                        return Err(Error::NotImplemented(
                            "undefined behaviour in OCCT: BRepCheck_Wire::Orientation index 0",
                        ));
                    }
                    let edges = self.map_ve.find_from_index(ind).clone();
                    for edg in &edges {
                        if !the_ref.is_same(edg) {
                            let mut vte = Explorer::find(edg, ShapeEnum::Vertex);
                            while vte.more() {
                                if vte.current().orientation() == Orientation::Reversed && v_ref.is_same(vte.current()) {
                                    ledge.push(edg.clone());
                                    break;
                                }
                                vte.next();
                            }
                        }
                    }
                    choix_uv(&v_ref, &the_ref, f, &mut ledge)?;
                    if ledge.is_empty() {
                        ostat = Status::NotClosed;
                        if update {
                            add(self.base.own_mut(), ostat);
                        }
                        return Ok(ostat);
                    }
                }
                index += 1;
            }
        }
        if update {
            add(self.base.own_mut(), ostat);
        }
        Ok(ostat)
    }

    /// SelfIntersect(F, E1, E2, Update): SelfIntersectingWire with the edge(s) involved, NoCurveOnSurface or
    /// InvalidRange (never recorded), EmptyWire, else NoError.
    pub fn self_intersect(&mut self, f: &Face, update: bool) -> Result<(Status, Option<Edge>, Option<Edge>)> {
        let st = self.self_intersect_impl(f)?;
        if update && !matches!(st.0, Status::NoCurveOnSurface | Status::InvalidRange) {
            add(self.base.own_mut(), st.0);
        }
        Ok(st)
    }

    fn self_intersect_impl(&mut self, f: &Face) -> Result<(Status, Option<Edge>, Option<Edge>)> {
        let tolint = 1.0e-10;
        let me = self.base.shape.clone();
        let hs = BRepAdaptorSurface::new(f, false)?;
        let mut emap = EqualMap::default();
        let mut it = TIterator::of(&me);
        while it.more() {
            if it.value().shape_type() == ShapeEnum::Edge {
                emap.add(it.value());
            }
            it.next();
        }
        let nbedges = emap.extent();
        if nbedges == 0 {
            return Ok((Status::EmptyWire, None, None));
        }
        let mut tab_dom: Vec<Domain> = vec![Domain::default(); nbedges];
        let mut tab_cur: Vec<Option<HCurve2d>> = vec![None; nbedges + 1];
        let mut boxes: Vec<BndBox2d> = vec![BndBox2d::default(); nbedges + 1];
        let mut inter = GInter::new();
        let mut c1 = Geom2dAdaptorCurve::default();
        let mut c2 = Geom2dAdaptorCurve::default();
        let mut my_domain1 = Domain::default();
        // The 3D point of a parameter of a pcurve: on the 3D curve when there is one, else on the surface.
        let p3d_of = |c3: &Option<(occt_geom::HCurve, occt_gp::Trsf)>, c2d: &Geom2dAdaptorCurve, u: f64| -> Result<Pnt> {
            match c3 {
                Some((c, t)) => Ok(c.d0(u)?.transformed(t)),
                None => {
                    let p2 = c2d.value(u)?;
                    Ok(hs.d0(p2.x(), p2.y())?)
                }
            }
        };
        let curve3d = |e: &Edge| -> Option<(occt_geom::HCurve, occt_gp::Trsf)> {
            let (c, l, _, _) = bt::curve(e);
            c.map(|c| (c, *l.transformation()))
        };
        for i in 1..=nbedges {
            let e1 = Edge::from_shape_unchecked(emap.find_key(i).clone());
            if i == 1 {
                let (pcu, mut first1, mut last1) = curve_on_surface(&e1, f)?;
                let Some(pcu) = pcu else {
                    return Ok((Status::SelfIntersectingWire, Some(e1), None));
                };
                c1.load(&pcu)?;
                if !c1.is_periodic()? {
                    if c1.first_parameter() > first1 {
                        first1 = c1.first_parameter();
                    }
                    if c1.last_parameter() < last1 {
                        last1 = c1.last_parameter();
                    }
                }
                let (pfirst1, plast1) = bt::uv_points_face(&e1, f);
                my_domain1.set_values(&pfirst1, first1, tolint, &plast1, last1, tolint);
                geom_bnd_lib2d::add_curve2d_range(&c1, first1, last1, precision::p_confusion(), &mut boxes[i])?;
            } else {
                c1.load(tab_cur[i].as_ref().expect("pcurve"))?;
                my_domain1 = tab_dom[i - 1];
            }
            // Inter.Perform(C1, myDomain1, tolint, tolint): the self-intersection of one curve.
            let self_points: Vec<IntersectionPoint> = match c1.get_type() {
                CurveType::Line
                | CurveType::Circle
                | CurveType::Ellipse
                | CurveType::Parabola
                | CurveType::Hyperbola => Vec::new(),
                _ if !auto_intersection_is_possible(&c1, &my_domain1)? => Vec::new(),
                _ => {
                    return Err(Error::NotImplemented(
                        "Geom2dInt_GInter::Perform(C, D, ...): self-intersection of a free-form pcurve",
                    ))
                }
            };
            let c3_1 = curve3d(&e1);
            for ip in &self_points {
                if ip.transition_of_first().position_on_curve() == Position::Middle
                    || ip.transition_of_second().position_on_curve() == Position::Middle
                {
                    let p3d = p3d_of(&c3_1, &c1, ip.param_on_first())?;
                    let mut localok = false;
                    let mut ev = Explorer::find(&e1, ShapeEnum::Vertex);
                    while !localok && ev.more() {
                        let vtt = Vertex::from_shape_unchecked(ev.current().clone());
                        let mut tolvtt = bt::tolerance_vertex(&vtt);
                        tolvtt *= tolvtt;
                        if bt::pnt(&vtt).square_distance(&p3d) <= tolvtt {
                            localok = true;
                        }
                        ev.next();
                    }
                    if !localok {
                        return Ok((Status::SelfIntersectingWire, Some(e1), None));
                    }
                }
            }
            for j in i + 1..=nbedges {
                let e2 = Edge::from_shape_unchecked(emap.find_key(j).clone());
                if i == 1 {
                    let (pc, mut first2, mut last2) = curve_on_surface(&e2, f)?;
                    tab_cur[j] = pc.clone();
                    match pc {
                        Some(pc) if last2 > first2 => {
                            c2.load(&pc)?;
                            if !c2.is_periodic()? {
                                if c2.first_parameter() > first2 {
                                    first2 = c2.first_parameter();
                                }
                                if c2.last_parameter() < last2 {
                                    last2 = c2.last_parameter();
                                }
                            }
                            let (pfirst2, plast2) = bt::uv_points_face(&e2, f);
                            tab_dom[j - 1].set_values(&pfirst2, first2, tolint, &plast2, last2, tolint);
                            geom_bnd_lib2d::add_curve2d_range(
                                &c2,
                                first2,
                                last2,
                                precision::p_confusion(),
                                &mut boxes[j],
                            )?;
                        }
                        Some(_) => return Ok((Status::InvalidRange, None, None)),
                        None => return Ok((Status::NoCurveOnSurface, None, None)),
                    }
                } else {
                    c2.load(tab_cur[j].as_ref().expect("pcurve"))?;
                }
                if boxes[i].is_out(&boxes[j]) {
                    continue;
                }
                if e1.is_same(&e2) {
                    continue;
                }
                inter.perform_domains(&c1, &my_domain1, &c2, &tab_dom[j - 1], tolint, tolint)?;
                if !inter.is_done() {
                    continue;
                }
                let mut vmap = MapOfShape::new();
                let mut it = TIterator::of(&e1);
                while it.more() {
                    vmap.add(it.value());
                    it.next();
                }
                let mut common: Vec<Vertex> = Vec::new();
                let mut it = TIterator::of(&e2);
                while it.more() {
                    if vmap.contains(it.value()) {
                        common.push(Vertex::from_shape_unchecked(it.value().clone()));
                    }
                    it.next();
                }
                let c3_2 = curve3d(&e2);
                let nbp = inter.nb_points()?;
                let nbs = inter.nb_segments()?;
                for p in 1..=nbp {
                    let ip = *inter.point(p)?;
                    let ip1 = ip.param_on_first();
                    let ip2 = ip.param_on_second();
                    if !(ip.transition_of_first().position_on_curve() == Position::Middle
                        || ip.transition_of_second().position_on_curve() == Position::Middle)
                    {
                        continue;
                    }
                    let mut localok = false;
                    let (_, _, f1, l1) = bt::curve(&e1);
                    let (_, _, f2, l2) = bt::curve(&e2);
                    let pc = precision::p_confusion();
                    if f1 - ip1 > pc || ip1 - l1 > pc || f2 - ip2 > pc || ip2 - l2 > pc {
                        continue;
                    }
                    let p3d = p3d_of(&c3_1, &c1, ip1)?;
                    let p3d2 = p3d_of(&c3_2, &c2, ip2)?;
                    for vtt in &common {
                        let mut tolvtt = bt::tolerance_vertex(vtt);
                        tolvtt *= 1.1;
                        tolvtt *= tolvtt;
                        let pv = bt::pnt(vtt);
                        if pv.square_distance(&p3d) <= tolvtt && pv.square_distance(&p3d2) <= tolvtt {
                            localok = true;
                            break;
                        }
                    }
                    if !localok && !common.is_empty() {
                        let mut vpara1 = 0.;
                        let mut vpara2 = 0.;
                        let mut dist_min = precision::REAL_LAST;
                        let mut v_closest = Pnt::default();
                        for vtt in &common {
                            let pv = bt::pnt(vtt);
                            let d = p3d.distance(&pv);
                            if d < dist_min {
                                v_closest = pv;
                                dist_min = d;
                                vpara1 = bt::parameter(vtt, &e1)?;
                                vpara2 = bt::parameter(vtt, &e2)?;
                            } else if real_is_equal(dist_min, d) {
                                let n1 = bt::parameter(vtt, &e1)?;
                                let n2 = bt::parameter(vtt, &e2)?;
                                if (ip1 - vpara1).abs() + (ip2 - vpara2).abs() > (ip1 - n1).abs() + (ip2 - n2).abs() {
                                    v_closest = pv;
                                    vpara1 = n1;
                                    vpara2 = n2;
                                }
                            }
                        }
                        let res = occt_gp::gp::resolution();
                        if v_closest.distance(&p3d) <= res || v_closest.distance(&p3d2) <= res {
                            localok = true;
                        } else {
                            let d = p3d.xyz().subtracted(v_closest.xyz());
                            let mut lig = Lin::from_pnt_dir(v_closest, dir_nc(d.x, d.y, d.z));
                            let du1 = 0.1 * (ip1 - vpara1);
                            let du2 = 0.1 * (ip2 - vpara2);
                            localok = true;
                            let tole1 = bt::tolerance_edge(&e1);
                            let mut k = 2;
                            while localok && k < 9 {
                                let u = vpara1 + k as f64 * du1;
                                let p1 = p3d_of(&c3_1, &c1, u)?;
                                if lig.distance(&p1) > tole1 * 2.0 {
                                    localok = false;
                                }
                                k += 1;
                            }
                            let d = p3d2.xyz().subtracted(v_closest.xyz());
                            lig.set_direction(dir_nc(d.x, d.y, d.z));
                            let tole2 = bt::tolerance_edge(&e2);
                            let mut k = 2;
                            while localok && k < 9 {
                                let u = vpara2 + k as f64 * du2;
                                let p2 = p3d_of(&c3_2, &c2, u)?;
                                if lig.distance(&p2) > tole2 * 2.0 {
                                    localok = false;
                                }
                                k += 1;
                            }
                        }
                    }
                    if !localok {
                        return Ok((Status::SelfIntersectingWire, Some(e1), Some(e2)));
                    }
                }
                for s in 1..=nbs {
                    let seg = *inter.segment(s)?;
                    if !(seg.has_first_point() && seg.has_last_point()) {
                        continue;
                    }
                    let mut localok = false;
                    let pseg = [*seg.first_point()?, *seg.last_point()?];
                    for k in 0..2 {
                        let ip1 = pseg[k].param_on_first();
                        let ip2 = pseg[k].param_on_second();
                        let pcr1 = pseg[k].transition_of_first().position_on_curve();
                        let pcr2 = pseg[k].transition_of_second().position_on_curve();
                        if pcr1 != Position::Middle && pcr2 != Position::Middle {
                            if c1.get_type() == CurveType::Line && c2.get_type() == CurveType::Line {
                                let par_t = 0.43213918;
                                let tole1 = bt::tolerance_edge(&e1);
                                let tole2 = bt::tolerance_edge(&e2);
                                let mut tol2 = tole1 + tole2;
                                tol2 *= tol2;
                                let l1 = c1.line()?;
                                let l2 = c2.line()?;
                                let t11 = pseg[0].param_on_first();
                                let t12 = pseg[1].param_on_first();
                                let t21 = pseg[0].param_on_second();
                                let t22 = pseg[1].param_on_second();
                                let t1m = (1. - par_t) * t11 + par_t * t12;
                                let p1m = c1.value(t1m)?;
                                let d2 = l2.square_distance(&p1m);
                                if d2 < tol2 {
                                    let t2m = elclib::parameter_lin2d(&l2, &p1m);
                                    if t2m > t21 && t2m < t22 && l1.direction().is_parallel(l2.direction(), precision::angular())
                                    {
                                        localok = false;
                                        break;
                                    }
                                }
                            }
                            localok = true;
                            break;
                        }
                        let p3d = p3d_of(&c3_1, &c1, ip1)?;
                        let p3d2 = p3d_of(&c3_2, &c2, ip2)?;
                        for vtt in &common {
                            let mut tolvtt = bt::tolerance_vertex(vtt);
                            tolvtt *= 1.1;
                            tolvtt *= tolvtt;
                            let pv = bt::pnt(vtt);
                            if pv.square_distance(&p3d) <= tolvtt && pv.square_distance(&p3d2) <= tolvtt {
                                localok = true;
                                break;
                            }
                        }
                        if localok {
                            break;
                        }
                    }
                    if !localok {
                        return Ok((Status::SelfIntersectingWire, Some(e1), Some(e2)));
                    }
                }
            }
        }
        Ok((Status::NoError, None, None))
    }
}

/// Propagate: every edge reachable from `edg` through common vertices.
fn propagate(map_ve: &MapVE, edg: &Shape, map_e: &mut MapOfShape) {
    let mut current = vec![edg.clone()];
    loop {
        let mut next: Vec<Shape> = Vec::new();
        for edge in &current {
            if !map_e.contains(edge) {
                map_e.add(edge);
            }
            let mut ex = Explorer::find(edge, ShapeEnum::Vertex);
            while ex.more() {
                let indv = map_ve.find_index(ex.current());
                if indv != 0 {
                    for e in map_ve.find_from_index(indv) {
                        if !edge.is_same(e) && !map_e.contains(e) {
                            map_e.add(e);
                            next.push(e.clone());
                        }
                    }
                }
                ex.next();
            }
        }
        current = next;
        if current.is_empty() {
            break;
        }
    }
}

/// IsDistanceIn2DTolerance(FaceSurface, P, PRef, Tol3d)
fn is_distance_in_2d_tolerance(s: &BRepAdaptorSurface, p: &Pnt2d, pref: &Pnt2d, tol3d: f64) -> Result<bool> {
    let mut dumax = 0.01 * (s.last_u_parameter() - s.first_u_parameter());
    let mut dvmax = 0.01 * (s.last_v_parameter() - s.first_v_parameter());
    let dumin = (p.x() - pref.x()).abs();
    let dvmin = (p.y() - pref.y()).abs();
    if dumin < dumax && dvmin < dvmax {
        return Ok(true);
    }
    dumax = s.u_resolution(tol3d);
    dvmax = s.v_resolution(tol3d);
    let um = (p.x() + pref.x()) / 2.;
    let vm = (p.y() + pref.y()) / 2.;
    let d1 = s.d1(um, vm)?;
    let mdu = d1.d1u.magnitude();
    if mdu > precision::confusion() {
        dumax = (tol3d / mdu).max(dumax);
    }
    let mdv = d1.d1v.magnitude();
    if mdv > precision::confusion() {
        dvmax = (tol3d / mdv).max(dvmax);
    }
    let tol2d = 2. * dumax.max(dvmax);
    let dist = dumin.max(dvmin);
    Ok(dist < tol2d)
}

/// CurveDirForParameter: the first non-null derivative of the pcurve at the parameter.
fn curve_dir_for_parameter(c: &Geom2dAdaptorCurve, prm: f64) -> Result<(Pnt2d, Vec2d)> {
    let tol = occt_gp::gp::resolution();
    let r = c.d1(prm)?;
    let mut v = r.d1;
    if v.magnitude() <= tol {
        for i in 2..=100 {
            v = c.dn(prm, i)?;
            if v.magnitude() > tol {
                break;
            }
        }
    }
    Ok((r.p, v))
}

/// ChoixUV(Vertex, Edge, Face, List): keeps in the list the one edge that leaves the vertex with the smallest
/// angle in 2D (the largest on a reversed face), or none.
fn choix_uv(vertex: &Shape, edge: &Shape, face: &Face, lst: &mut Vec<Shape>) -> Result<()> {
    lst.retain(|e| !edge.is_same(e));
    let vertex = Vertex::from_shape_unchecked(vertex.clone());
    let edge = Edge::from_shape_unchecked(edge.clone());
    let tol3d = bt::tolerance_vertex(&vertex);
    let mut index = 0;
    let mut ind_min = 0;
    let face_surface = BRepAdaptorSurface::new(face, false)?;
    let (c2d, first, last) = curve_on_surface(&edge, face)?;
    let Some(c2d) = c2d else { return Ok(()) };
    let v_or = vertex.orientation();
    let e_or = edge.orientation();
    let par_piv = if v_or == e_or { first } else { last };
    let mut min_angle = precision::REAL_LAST;
    let mut max_angle = precision::REAL_FIRST;
    let (pnt_ref, mut der_ref) = curve_dir_for_parameter(&Geom2dAdaptorCurve::new(&c2d)?, par_piv)?;
    if v_or != e_or {
        der_ref.reverse();
    }
    let mut pnt = Pnt2d::new(0., 0.);
    let mut param = 0.0;
    let res = occt_gp::gp::resolution();
    for e in lst.iter() {
        index += 1;
        let ane = Edge::from_shape_unchecked(e.clone());
        let (c, f, l) = curve_on_surface(&ane, face)?;
        let Some(c) = c else { continue };
        let ca = Geom2dAdaptorCurve::new(&c)?;
        param = if v_or != ane.orientation() { f } else { l };
        pnt = ca.value(param)?;
        if !is_distance_in_2d_tolerance(&face_surface, &pnt, &pnt_ref, tol3d)? {
            continue;
        }
        let (p, mut der) = curve_dir_for_parameter(&ca, param)?;
        pnt = p;
        if v_or == ane.orientation() {
            der.reverse();
        }
        if der_ref.magnitude() <= res || der.magnitude() <= res {
            continue;
        }
        let mut angle = -der_ref.angle(&der)?;
        if angle < 0. {
            angle += 2. * std::f64::consts::PI;
        }
        if face.orientation() == Orientation::Forward {
            if angle < min_angle {
                ind_min = index;
                min_angle = angle;
            }
        } else if angle > max_angle {
            ind_min = index;
            max_angle = angle;
        }
    }
    if ind_min == 0 {
        if lst.len() == 1 {
            let found = Edge::from_shape_unchecked(lst[0].clone());
            let is_found = if found.is_null() || bt::degenerated(&edge) || bt::degenerated(&found) {
                false
            } else if !is_distance_in_2d_tolerance(&face_surface, &pnt, &pnt_ref, tol3d)? {
                false
            } else {
                let bc_edg = BRepAdaptorCurve::on_face(&edge, face)?;
                let bc_vois = BRepAdaptorCurve::on_face(&found, face)?;
                let p_edg = bc_edg.d0(par_piv)?;
                let p_found = bc_vois.d0(param)?;
                p_edg.distance(&p_found) < tol3d
            };
            if !is_found {
                lst.clear();
            }
        } else {
            lst.clear();
        }
    } else {
        let keep = lst[ind_min - 1].clone();
        lst.clear();
        lst.push(keep);
    }
    Ok(())
}

/// GetPnt2d(Vertex, Edge, Face): the UV point of the vertex on the edge's pcurve.
fn get_pnt2d(v: &Vertex, e: &Edge, f: &Face) -> Result<Option<Pnt2d>> {
    let (vf, vl) = top_exp::vertices(e, false);
    if !v.is_same(&vf) && !v.is_same(&vl) {
        return Ok(None);
    }
    let (pc, _, _) = curve_on_surface(e, f)?;
    let Some(pc) = pc else { return Ok(None) };
    let par = bt::parameter(v, e)?;
    use occt_geom::geom2d::GeomCurve2d;
    Ok(Some(pc.d0(par)?))
}

/// IsClosed2dForPeriodicFace: at a seam vertex, the wire ends must be on the same side of the seam.
fn is_closed2d_for_periodic_face(face: &Face, p1: &Pnt2d, p2: &Pnt2d, vertex: &Vertex) -> Result<bool> {
    let mut seams: Vec<Edge> = Vec::new();
    let mut not_seams = MapOfShape::new();
    let mut closed_edges = MapOfShape::new();
    let mut exp = Explorer::find(face, ShapeEnum::Edge);
    while exp.more() {
        let e = Edge::from_shape_unchecked(exp.current().clone());
        exp.next();
        if not_seams.contains(&e) {
            continue;
        }
        if !is_oriented(&e) || !bt::is_closed_on_face(&e, face) {
            not_seams.add(&e);
            continue;
        }
        if !closed_edges.add(&e) {
            seams.push(e);
        }
    }
    if seams.is_empty() {
        return Ok(true);
    }
    let fs = BRepAdaptorSurface::new(face, false)?;
    let tol = bt::tolerance_vertex(vertex);
    let ures = fs.u_resolution(tol);
    let vres = fs.v_resolution(tol);
    let vicinity = (ures * ures + vres * vres).sqrt();
    let dist12 = p1.distance(p2);
    for seam in &seams {
        let mut ev = Explorer::find(seam, ShapeEnum::Vertex);
        while ev.more() {
            let vtx = ev.current().clone();
            ev.next();
            if is_oriented(&vtx) && vtx.is_same(vertex) {
                let Some(pnt1) = get_pnt2d(vertex, seam, face)? else { continue };
                let rev = Edge::from_shape_unchecked(seam.as_shape().reversed());
                let Some(pnt2) = get_pnt2d(vertex, &rev, face)? else { continue };
                let mut tol2d = pnt1.distance(&pnt2) * 1.0e-2;
                tol2d = tol2d.max(vicinity);
                if dist12 > tol2d {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The first steps of IntCurve_IntPolyPolyGen::Perform(C, D, TolConf, Tol) (the self-intersection of a free-form
/// curve, NbIter 0): the IntCurve_ThePolygon2d of twice NbSamples(C, D) points and its AutoIntersectionIsPossible
/// (some polygon segment points against the first one). When it is false OCCT finds no point and is done. The polygon
/// lives in occt-int2d, which keeps it private: this is a copy of the part that decides.
fn auto_intersection_is_possible(c: &Geom2dAdaptorCurve, d: &Domain) -> Result<bool> {
    let tool = occt_int2d::curve_tool::CurveTool(c);
    let nbsamples = 2 * tool.nb_samples_range(d.first_parameter()?, d.last_parameter()?)?;
    let nb_pts = if nbsamples < 3 { 3 } else { nbsamples };
    let mut u = d.first_parameter()?;
    let u1 = d.last_parameter()?;
    let du = (u1 - u) / (nb_pts - 1) as f64;
    let mut pnts = Vec::with_capacity(nb_pts as usize);
    for _ in 0..nb_pts {
        pnts.push(c.value(u)?);
        u += du;
    }
    let vref = Vec2d::from_points(&pnts[0], &pnts[1]);
    for i in 2..pnts.len() {
        if Vec2d::from_points(&pnts[i - 1], &pnts[i]).dot(&vref) < 0.0 {
            return Ok(true);
        }
    }
    Ok(false)
}
