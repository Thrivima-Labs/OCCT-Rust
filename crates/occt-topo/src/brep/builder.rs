//! BRep_Builder (ModelingData/TKBRep/BRep/BRep_Builder.cxx/.lxx): the BRep additions to TopoDS_Builder, as more
//! methods on [`crate::Builder`]. Every operation keeps OCCT's order, including its quirks (noted per method).
//!
//! OCCT's `Make*(TopoDS_X& S, ...)` overwrite an out-parameter (and throw TopoDS_LockedShape when its previous
//! value was a Locked shape); the port returns the new shape, so that check has no counterpart. `Update*` keep
//! their Locked check (`Err(LockedShape)`), thrown by release OCCT too.

use super::{CurveRepresentation, PointRepresentation, TEdge, TFace, TVertex};
use crate::error::{Error, Result};
use crate::top_abs::Orientation;
use crate::top_loc::Location;
use crate::topods::{Builder, Edge, Face, Iterator as TIterator, Shape, TShape, Vertex};
use occt_geom::geom2d::HCurve2d;
use occt_geom::{HCurve, HSurface};
use occt_gp::{precision, Pnt, Pnt2d};

fn locked(s: &Shape, what: &'static str) -> Result<()> {
    if s.tshape().is_some_and(|t| t.locked()) {
        return Err(Error::LockedShape(what));
    }
    Ok(())
}

/// UpdateCurves(lcr, C, L) for the 3D curve.
fn update_curves_3d(lcr: &mut Vec<CurveRepresentation>, c: Option<HCurve>, l: Location) {
    // OCCT keeps the range of the last GCurve inspected (the loop stops at the 3D curve).
    let mut last_gc: Option<(f64, f64)> = None;
    let mut found = None;
    for (i, cr) in lcr.iter().enumerate() {
        if cr.is_gcurve() {
            last_gc = Some(cr.range());
            if cr.is_curve3d() {
                found = Some(i);
                break;
            }
        } else {
            // occ::down_cast gives a null GC for a non-GCurve representation.
            last_gc = None;
        }
    }
    match found {
        Some(i) => {
            lcr[i].set_curve3d(c);
            lcr[i].set_location(l);
        }
        None => {
            let mut c3d = CurveRepresentation::new_curve3d(c, l);
            if let Some((f, la)) = last_gc {
                c3d.set_range(f, la);
            }
            lcr.push(c3d);
        }
    }
}

/// UpdateCurves(lcr, C, S, L[, Pf, Pl]) for one pcurve: every representation on (S, L) is removed.
fn update_curves_pcurve(
    lcr: &mut Vec<CurveRepresentation>,
    c: Option<HCurve2d>,
    s: Option<&HSurface>,
    l: &Location,
    uv: Option<(Pnt2d, Pnt2d)>,
) {
    let (mut f, mut la) = (-precision::infinite(), precision::infinite());
    let mut i = 0;
    while i < lcr.len() {
        let cr = &lcr[i];
        if cr.is_gcurve() {
            if cr.is_curve3d() {
                (f, la) = cr.range();
            }
            if cr.is_curve_on_surface_sl(s, l) {
                lcr.remove(i);
                continue;
            }
        }
        i += 1;
    }
    if let Some(c) = c {
        let mut cos = CurveRepresentation::new_curve_on_surface(c, s.cloned(), l.clone());
        let (mut fc, mut lc) = cos.range();
        if !precision::is_infinite(f) {
            fc = f;
        }
        if !precision::is_infinite(la) {
            lc = la;
        }
        cos.set_range(fc, lc);
        if let Some((pf, pl)) = uv {
            cos.set_uv_points(pf, pl);
        }
        lcr.push(cos);
    }
}

/// UpdateCurves(lcr, C1, C2, S, L[, Pf, Pl]) for a seam: the first representation on (S, L) is removed.
fn update_curves_pcurves(
    lcr: &mut Vec<CurveRepresentation>,
    c1: Option<HCurve2d>,
    c2: Option<HCurve2d>,
    s: Option<&HSurface>,
    l: &Location,
    uv2: Option<(Pnt2d, Pnt2d)>,
) {
    let (mut f, mut la) = (-precision::infinite(), precision::infinite());
    let mut found = None;
    for (i, cr) in lcr.iter().enumerate() {
        if cr.is_gcurve() {
            if cr.is_curve3d() {
                (f, la) = cr.range();
            }
            if cr.is_curve_on_surface_sl(s, l) {
                found = Some(i);
                break;
            }
        }
    }
    if let Some(i) = found {
        lcr.remove(i);
    }
    if let (Some(c1), Some(c2)) = (c1, c2) {
        let mut cos = CurveRepresentation::new_curve_on_closed_surface(c1, c2, s.cloned(), l.clone(), super::Continuity::C0);
        let (mut fc, mut lc) = cos.range();
        if !precision::is_infinite(f) {
            fc = f;
        }
        if !precision::is_infinite(la) {
            lc = la;
        }
        cos.set_range(fc, lc);
        if let Some((pf, pl)) = uv2 {
            // OCCT's closed-surface overload with UV points sets the second pair only.
            cos.set_uv_points2(pf, pl);
        }
        lcr.push(cos);
    }
}

/// UpdateCurves(lcr, S1, S2, L1, L2, C): the regularity.
fn update_curves_regularity(
    lcr: &mut Vec<CurveRepresentation>,
    s1: Option<&HSurface>,
    s2: Option<&HSurface>,
    l1: &Location,
    l2: &Location,
    c: super::Continuity,
) {
    if let Some(cr) = lcr.iter_mut().find(|cr| cr.is_regularity_ssll(s1, s2, l1, l2)) {
        cr.set_continuity(c);
    } else {
        lcr.push(CurveRepresentation::CurveOn2Surfaces {
            location: l1.clone(),
            surface: s1.cloned(),
            surface2: s2.cloned(),
            location2: l2.clone(),
            continuity: c,
        });
    }
}

fn update_points_curve(lpr: &mut Vec<PointRepresentation>, p: f64, c: Option<&HCurve>, l: &Location) {
    if let Some(pr) = lpr.iter_mut().find(|pr| pr.is_point_on_curve(c, l)) {
        pr.set_parameter(p);
    } else {
        lpr.push(PointRepresentation::OnCurve { parameter: p, curve: c.cloned(), location: l.clone() });
    }
}

fn update_points_pcurve(
    lpr: &mut Vec<PointRepresentation>,
    p: f64,
    pc: Option<&HCurve2d>,
    s: Option<&HSurface>,
    l: &Location,
) {
    if let Some(pr) = lpr.iter_mut().find(|pr| pr.is_point_on_curve_on_surface(pc, s, l)) {
        pr.set_parameter(p);
    } else {
        lpr.push(PointRepresentation::OnCurveOnSurface {
            parameter: p,
            pcurve: pc.cloned(),
            surface: s.cloned(),
            location: l.clone(),
        });
    }
}

fn update_points_surface(lpr: &mut Vec<PointRepresentation>, p1: f64, p2: f64, s: Option<&HSurface>, l: &Location) {
    if let Some(pr) = lpr.iter_mut().find(|pr| pr.is_point_on_surface(s, l)) {
        pr.set_parameter(p1);
        pr.set_parameter2(p2);
    } else {
        lpr.push(PointRepresentation::OnSurface { parameter: p1, parameter2: p2, surface: s.cloned(), location: l.clone() });
    }
}

fn tshape(s: &Shape) -> &TShape {
    s.tshape().expect("null shape").as_ref()
}

/// The orientation of `v` in `e` as UpdateVertex finds it: INTERNAL unless a vertex of `e` (FORWARD) IsSame `v`;
/// for an edge without vertices that is degenerated, `v`'s own orientation.
fn vertex_orientation_in_edge(v: &Vertex, e: &Edge, degenerated: bool) -> Orientation {
    let mut ori = Orientation::Internal;
    let mut itv = TIterator::of(&e.oriented(Orientation::Forward));
    if !itv.more() && degenerated {
        ori = v.orientation();
    }
    while itv.more() {
        let vcur = itv.value();
        if v.is_same(vcur) {
            ori = vcur.orientation();
            if ori == v.orientation() {
                break;
            }
        }
        itv.next();
    }
    ori
}

impl Builder {
    // ---- vertices

    /// BRep_Builder::MakeVertex(V): a vertex at the origin with tolerance RealEpsilon.
    pub fn make_vertex_empty(&self) -> Vertex {
        Vertex::from_shape_unchecked(Shape::from_tshape(TShape::new_vertex(TVertex::default())))
    }
    /// BRep_Builder::MakeVertex(V, P, Tol)
    pub fn make_vertex(&self, p: &Pnt, tol: f64) -> Vertex {
        let v = self.make_vertex_empty();
        self.update_vertex(&v, p, tol).expect("a new vertex is not locked");
        v
    }
    /// BRep_Builder::UpdateVertex(V, P, Tol): the point is stored in the vertex's own frame; the tolerance only
    /// grows.
    pub fn update_vertex(&self, v: &Vertex, p: &Pnt, tol: f64) -> Result<()> {
        locked(v, "BRep_Builder::UpdateVertex")?;
        let ts = tshape(v);
        {
            let mut tv = ts.vertex_data_mut().expect("BRep_TVertex");
            tv.pnt = p.transformed(v.location().inverted().transformation());
            tv.update_tolerance(tol);
        }
        ts.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::UpdateVertex(V, Tol)
    pub fn update_vertex_tol(&self, v: &Vertex, tol: f64) -> Result<()> {
        locked(v, "BRep_Builder::UpdateVertex")?;
        let ts = tshape(v);
        ts.vertex_data_mut().expect("BRep_TVertex").update_tolerance(tol);
        ts.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::UpdateVertex(V, Par, E, Tol): sets the range end of every GCurve of `e` at which `v` sits
    /// (FORWARD: First, REVERSED: Last), or for an INTERNAL vertex records a point representation per GCurve.
    pub fn update_vertex_on_edge(&self, v: &Vertex, par: f64, e: &Edge, tol: f64) -> Result<()> {
        if precision::is_positive_infinite(par) || precision::is_negative_infinite(par) {
            return Err(Error::Domain("BRep_Builder::Infinite parameter"));
        }
        locked(v, "BRep_Builder::UpdateVertex")?;
        locked(e, "BRep_Builder::UpdateVertex")?;
        let l = e.location().predivided(v.location());
        let (tv_s, te_s) = (tshape(v), tshape(e));
        let degenerated = te_s.edge_data().expect("BRep_TEdge").degenerated();
        let ori = vertex_orientation_in_edge(v, e, degenerated);
        {
            let mut te = te_s.edge_data_mut().unwrap();
            for gc in te.curves.iter_mut().filter(|c| c.is_gcurve()) {
                match ori {
                    Orientation::Forward => gc.set_first(par),
                    Orientation::Reversed => gc.set_last(par),
                    _ => {
                        let lgc = l.multiplied(gc.location());
                        let mut tv = tv_s.vertex_data_mut().unwrap();
                        if gc.is_curve3d() {
                            update_points_curve(&mut tv.points, par, gc.curve3d(), &lgc);
                        } else if gc.is_curve_on_surface() {
                            update_points_pcurve(&mut tv.points, par, gc.pcurve(), gc.surface(), &lgc);
                        }
                    }
                }
            }
        }
        if ori != Orientation::Forward && ori != Orientation::Reversed {
            tv_s.set_modified(true);
        }
        tv_s.vertex_data_mut().unwrap().update_tolerance(tol);
        te_s.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::UpdateVertex(V, Par, E, S, L, Tol): the same on the pcurve of `e` on (S, L). OCCT looks the
    /// pcurve up with `L` itself (not relative to the edge's location). Err(Domain) when there is none.
    pub fn update_vertex_on_pcurve(
        &self,
        v: &Vertex,
        par: f64,
        e: &Edge,
        s: Option<&HSurface>,
        l: &Location,
        tol: f64,
    ) -> Result<()> {
        if precision::is_positive_infinite(par) || precision::is_negative_infinite(par) {
            return Err(Error::Domain("BRep_Builder::Infinite parameter"));
        }
        let lv = l.predivided(v.location());
        locked(v, "BRep_Builder::UpdateVertex")?;
        locked(e, "BRep_Builder::UpdateVertex")?;
        let (tv_s, te_s) = (tshape(v), tshape(e));
        let degenerated = te_s.edge_data().expect("BRep_TEdge").degenerated();
        let ori = vertex_orientation_in_edge(v, e, degenerated);
        let mut found = false;
        {
            let mut te = te_s.edge_data_mut().unwrap();
            if let Some(gc) = te.curves.iter_mut().find(|c| c.is_gcurve() && c.is_curve_on_surface_sl(s, l)) {
                match ori {
                    Orientation::Forward => gc.set_first(par),
                    Orientation::Reversed => gc.set_last(par),
                    _ => {
                        let mut tv = tv_s.vertex_data_mut().unwrap();
                        update_points_pcurve(&mut tv.points, par, gc.pcurve(), s, &lv);
                        drop(tv);
                        tv_s.set_modified(true);
                    }
                }
                found = true;
            }
        }
        if !found {
            return Err(Error::Domain("BRep_Builder:: no pcurve"));
        }
        tv_s.vertex_data_mut().unwrap().update_tolerance(tol);
        te_s.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::UpdateVertex(V, Par, E, F, Tol)
    pub fn update_vertex_on_edge_face(&self, v: &Vertex, par: f64, e: &Edge, f: &Face, tol: f64) -> Result<()> {
        let (s, l) = super::tool::surface(f);
        self.update_vertex_on_pcurve(v, par, e, s.as_ref(), &l, tol)
    }
    /// BRep_Builder::UpdateVertex(V, U, V, F, Tol): the (u, v) of the vertex on the face's surface.
    pub fn update_vertex_on_face(&self, ve: &Vertex, u: f64, v: f64, f: &Face, tol: f64) -> Result<()> {
        locked(ve, "BRep_Builder::UpdateVertex")?;
        let (s, l) = super::tool::surface(f);
        let l = l.predivided(ve.location());
        let ts = tshape(ve);
        {
            let mut tv = ts.vertex_data_mut().expect("BRep_TVertex");
            update_points_surface(&mut tv.points, u, v, s.as_ref(), &l);
            tv.update_tolerance(tol);
        }
        ts.set_modified(true);
        Ok(())
    }

    // ---- edges

    /// BRep_Builder::MakeEdge(E): an edge without geometry (tolerance RealEpsilon, SameParameter, SameRange).
    pub fn make_edge_empty(&self) -> Edge {
        Edge::from_shape_unchecked(Shape::from_tshape(TShape::new_edge(TEdge::default())))
    }
    /// BRep_Builder::MakeEdge(E, C, Tol)
    pub fn make_edge(&self, c: Option<HCurve>, tol: f64) -> Edge {
        self.make_edge_loc(c, &Location::default(), tol)
    }
    /// BRep_Builder::MakeEdge(E, C, L, Tol)
    pub fn make_edge_loc(&self, c: Option<HCurve>, l: &Location, tol: f64) -> Edge {
        let e = self.make_edge_empty();
        self.update_edge_curve(&e, c, l, tol).expect("a new edge is not locked");
        e
    }
    fn edge_op<R>(&self, e: &Edge, what: &'static str, f: impl FnOnce(&mut TEdge) -> R) -> Result<R> {
        locked(e, what)?;
        let ts = tshape(e);
        let r = f(&mut ts.edge_data_mut().expect("BRep_TEdge"));
        ts.set_modified(true);
        Ok(r)
    }
    /// BRep_Builder::UpdateEdge(E, C, L, Tol): sets (or adds) the 3D curve.
    pub fn update_edge_curve(&self, e: &Edge, c: Option<HCurve>, l: &Location, tol: f64) -> Result<()> {
        let l = l.predivided(e.location());
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| {
            update_curves_3d(&mut te.curves, c, l);
            te.update_tolerance(tol);
        })
    }
    /// BRep_Builder::UpdateEdge(E, C, S, L, Tol): sets the pcurve on (S, L) (a null `c` removes it).
    pub fn update_edge_pcurve(
        &self,
        e: &Edge,
        c: Option<HCurve2d>,
        s: Option<&HSurface>,
        l: &Location,
        tol: f64,
    ) -> Result<()> {
        let l = l.predivided(e.location());
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| {
            update_curves_pcurve(&mut te.curves, c, s, &l, None);
            te.update_tolerance(tol);
        })
    }
    /// BRep_Builder::UpdateEdge(E, C, S, L, Tol, Pf, Pl)
    #[allow(clippy::too_many_arguments)]
    pub fn update_edge_pcurve_uv(
        &self,
        e: &Edge,
        c: Option<HCurve2d>,
        s: Option<&HSurface>,
        l: &Location,
        tol: f64,
        pf: Pnt2d,
        pl: Pnt2d,
    ) -> Result<()> {
        let l = l.predivided(e.location());
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| {
            update_curves_pcurve(&mut te.curves, c, s, &l, Some((pf, pl)));
            te.update_tolerance(tol);
        })
    }
    /// BRep_Builder::UpdateEdge(E, C1, C2, S, L, Tol): the two pcurves of a seam edge (null ones remove it).
    pub fn update_edge_pcurves(
        &self,
        e: &Edge,
        c1: Option<HCurve2d>,
        c2: Option<HCurve2d>,
        s: Option<&HSurface>,
        l: &Location,
        tol: f64,
    ) -> Result<()> {
        let l = l.predivided(e.location());
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| {
            update_curves_pcurves(&mut te.curves, c1, c2, s, &l, None);
            te.update_tolerance(tol);
        })
    }
    /// BRep_Builder::UpdateEdge(E, C1, C2, S, L, Tol, Pf, Pl) (sets the UV points of the second pcurve only).
    #[allow(clippy::too_many_arguments)]
    pub fn update_edge_pcurves_uv(
        &self,
        e: &Edge,
        c1: Option<HCurve2d>,
        c2: Option<HCurve2d>,
        s: Option<&HSurface>,
        l: &Location,
        tol: f64,
        pf: Pnt2d,
        pl: Pnt2d,
    ) -> Result<()> {
        let l = l.predivided(e.location());
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| {
            update_curves_pcurves(&mut te.curves, c1, c2, s, &l, Some((pf, pl)));
            te.update_tolerance(tol);
        })
    }
    /// BRep_Builder::UpdateEdge(E, C, F, Tol)
    pub fn update_edge_pcurve_face(&self, e: &Edge, c: Option<HCurve2d>, f: &Face, tol: f64) -> Result<()> {
        let (s, l) = super::tool::surface(f);
        self.update_edge_pcurve(e, c, s.as_ref(), &l, tol)
    }
    /// BRep_Builder::UpdateEdge(E, C1, C2, F, Tol)
    pub fn update_edge_pcurves_face(
        &self,
        e: &Edge,
        c1: Option<HCurve2d>,
        c2: Option<HCurve2d>,
        f: &Face,
        tol: f64,
    ) -> Result<()> {
        let (s, l) = super::tool::surface(f);
        self.update_edge_pcurves(e, c1, c2, s.as_ref(), &l, tol)
    }
    /// BRep_Builder::UpdateEdge(E, Tol)
    pub fn update_edge_tol(&self, e: &Edge, tol: f64) -> Result<()> {
        self.edge_op(e, "BRep_Builder::UpdateEdge", |te| te.update_tolerance(tol))
    }
    /// BRep_Builder::Continuity(E, S1, S2, L1, L2, C)
    pub fn continuity(
        &self,
        e: &Edge,
        s1: Option<&HSurface>,
        s2: Option<&HSurface>,
        l1: &Location,
        l2: &Location,
        c: super::Continuity,
    ) -> Result<()> {
        let l1 = l1.predivided(e.location());
        let l2 = l2.predivided(e.location());
        self.edge_op(e, "BRep_Builder::Continuity", |te| update_curves_regularity(&mut te.curves, s1, s2, &l1, &l2, c))
    }
    /// BRep_Builder::Continuity(E, F1, F2, C)
    pub fn continuity_faces(&self, e: &Edge, f1: &Face, f2: &Face, c: super::Continuity) -> Result<()> {
        let (s1, l1) = super::tool::surface(f1);
        let (s2, l2) = super::tool::surface(f2);
        self.continuity(e, s1.as_ref(), s2.as_ref(), &l1, &l2, c)
    }
    /// BRep_Builder::SameParameter
    pub fn same_parameter(&self, e: &Edge, s: bool) -> Result<()> {
        self.edge_op(e, "BRep_Builder::SameParameter", |te| te.set_same_parameter(s))
    }
    /// BRep_Builder::SameRange
    pub fn same_range(&self, e: &Edge, s: bool) -> Result<()> {
        self.edge_op(e, "BRep_Builder::SameRange", |te| te.set_same_range(s))
    }
    /// BRep_Builder::Degenerated: setting it also nulls the 3D curve (with the edge's own location, as OCCT).
    pub fn degenerated(&self, e: &Edge, d: bool) -> Result<()> {
        let l = e.location().clone();
        self.edge_op(e, "BRep_Builder::Degenerated", |te| {
            te.set_degenerated(d);
            if d {
                update_curves_3d(&mut te.curves, None, l);
            }
        })
    }
    /// BRep_Builder::Range(E, First, Last, Only3d): the range of every GCurve (or of the 3D curve only).
    pub fn range(&self, e: &Edge, first: f64, last: f64, only3d: bool) -> Result<()> {
        self.edge_op(e, "BRep_Builder::Range", |te| {
            for gc in te.curves.iter_mut() {
                if gc.is_gcurve() && (!only3d || gc.is_curve3d()) {
                    gc.set_range(first, last);
                }
            }
        })
    }
    /// BRep_Builder::Range(E, S, L, First, Last): the range of the pcurve on (S, L); Err(Domain) when there is none
    /// (and then, unlike the other errors, the edge is not marked Modified).
    pub fn range_on_surface(&self, e: &Edge, s: Option<&HSurface>, l: &Location, first: f64, last: f64) -> Result<()> {
        locked(e, "BRep_Builder::Range")?;
        let l = l.predivided(e.location());
        let ts = tshape(e);
        {
            let mut te = ts.edge_data_mut().expect("BRep_TEdge");
            match te.curves.iter_mut().find(|gc| gc.is_gcurve() && gc.is_curve_on_surface_sl(s, &l)) {
                Some(gc) => gc.set_range(first, last),
                None => return Err(Error::Domain("BRep_Builder::Range, no pcurve")),
            }
        }
        ts.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::Range(E, F, First, Last)
    pub fn range_face(&self, e: &Edge, f: &Face, first: f64, last: f64) -> Result<()> {
        let (s, l) = super::tool::surface(f);
        self.range_on_surface(e, s.as_ref(), &l, first, last)
    }
    /// BRep_Builder::Transfert(Ein, Eout): copies the pcurves and regularities of `ein` onto `eout` with
    /// `ein`'s tolerance. As in OCCT, a seam (closed-surface) representation goes through the single-pcurve branch
    /// (IsCurveOnSurface is true for it), so only its first pcurve is transferred.
    pub fn transfert(&self, ein: &Edge, eout: &Edge) -> Result<()> {
        let (tol, curves) = {
            let te = tshape(ein).edge_data().expect("BRep_TEdge");
            (te.tolerance, te.curves.clone())
        };
        for cr in &curves {
            if cr.is_curve_on_surface() {
                self.update_edge_pcurve(eout, cr.pcurve().cloned(), cr.surface(), &ein.location().multiplied(cr.location()), tol)?;
            }
            if cr.is_regularity() {
                self.continuity(
                    eout,
                    cr.surface(),
                    cr.surface2(),
                    &ein.location().multiplied(cr.location()),
                    &ein.location().multiplied(cr.location2()),
                    cr.continuity(),
                )?;
            }
        }
        Ok(())
    }
    /// BRep_Builder::Transfert(Ein, Eout, Vin, Vout): the parameter of `vin` on `ein` onto `vout` on `eout`.
    pub fn transfert_vertex(&self, ein: &Edge, eout: &Edge, vin: &Vertex, vout: &Vertex) -> Result<()> {
        let tol = super::tool::tolerance_vertex(vin);
        let parin = super::tool::parameter(vin, ein)?;
        self.update_vertex_on_edge(vout, parin, eout, tol)
    }

    // ---- faces

    /// BRep_Builder::MakeFace(F): a face without surface.
    pub fn make_face_empty(&self) -> Face {
        Face::from_shape_unchecked(Shape::from_tshape(TShape::new_face(TFace::default())))
    }
    /// BRep_Builder::MakeFace(F, S, Tol): note the tolerance is set, not raised (TFace::Tolerance(Tol)).
    pub fn make_face(&self, s: Option<HSurface>, tol: f64) -> Face {
        self.make_face_loc(s, &Location::default(), tol)
    }
    /// BRep_Builder::MakeFace(F, S, L, Tol)
    pub fn make_face_loc(&self, s: Option<HSurface>, l: &Location, tol: f64) -> Face {
        let tf = TFace { surface: s, location: l.clone(), tolerance: tol, natural_restriction: false };
        Face::from_shape_unchecked(Shape::from_tshape(TShape::new_face(tf)))
    }
    fn face_op(&self, f: &Face, what: &'static str, op: impl FnOnce(&mut TFace)) -> Result<()> {
        locked(f, what)?;
        let ts = tshape(f);
        op(&mut ts.face_data_mut().expect("BRep_TFace"));
        ts.set_modified(true);
        Ok(())
    }
    /// BRep_Builder::UpdateFace(F, S, L, Tol): surface, location relative to the face's, tolerance (set).
    pub fn update_face(&self, f: &Face, s: Option<HSurface>, l: &Location, tol: f64) -> Result<()> {
        let l = l.predivided(f.location());
        self.face_op(f, "BRep_Builder::UpdateFace", |tf| {
            tf.surface = s;
            tf.tolerance = tol;
            tf.location = l;
        })
    }
    /// BRep_Builder::UpdateFace(F, Tol): sets the tolerance (it may decrease, unlike edges and vertices).
    pub fn update_face_tol(&self, f: &Face, tol: f64) -> Result<()> {
        self.face_op(f, "BRep_Builder::UpdateFace", |tf| tf.tolerance = tol)
    }
    /// BRep_Builder::NaturalRestriction
    pub fn natural_restriction(&self, f: &Face, n: bool) -> Result<()> {
        self.face_op(f, "BRep_Builder::NaturalRestriction", |tf| tf.natural_restriction = n)
    }
}
