//! BRepLib::SameParameter (TKTopAlgo/BRepLib/BRepLib.cxx): the edge form (EvalTol, ComputeTol, GetCurve3d,
//! UpdateVTol, SameParameter(E, Tol, NewTol, IsUseOldEdge)) and the shape form on the input shape
//! (InternalSameParameter with IsMutableInput, GetEdgeTol, UpdTolMap, UpdShTol, then UpdateTolerances).
//!
//! The pcurve branch for C0 B-spline pcurves (Geom2dConvert::C0BSplineToC1BSplineCurve and
//! Approx_CurvilinearParameter) is not ported: it returns `NotImplemented` (see docs/occt-brepbuilder2.md).

use crate::error::{Error, Result};
use crate::gcpnts::tangential::cmax;
use occt_approx2::approx_same_parameter::SameParameter as ApproxSameParameter;
use occt_approx2::geomlib;
use occt_brepadaptor::{BRepAdaptorSurface, Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{
    Curve, CurveType, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Shape as Cont,
    Surface, SurfaceType,
};
use occt_gp::{elslib, precision as prec};
use occt_math::poly::epsilon;
use occt_topo::brep::tool as bt;
use occt_topo::brep::CurveRepresentation;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Location, MapOfShape, Shape, ShapeEnum, Vertex};
use std::sync::Arc;

pub(crate) fn transformed_surface(s: &HSurface, l: &Location) -> Result<HSurface> {
    let mut c: Surface = (**s).clone();
    c.transform(l.transformation())?;
    Ok(Arc::new(c))
}

pub(crate) fn transformed_curve(c: &HCurve, l: &Location) -> Result<HCurve> {
    Ok(Arc::new(c.transformed(l.transformation())?))
}

/// EvalTol: the largest distance from 5 points of the pcurve on the surface to the 3D curve (Extrema_LocateExtPC
/// from the same parameter); true when more than 2 projections succeeded.
#[allow(dead_code)] // called by the C0 B-spline pcurve branch of SameParameter, which is not ported yet
fn eval_tol(pc: &HCurve2d, s: &HSurface, gac: &GeomAdaptorCurve, tol: f64) -> Result<(bool, f64)> {
    let mut ok = 0;
    let f = gac.first_parameter();
    let l = gac.last_parameter();
    let ca = CurveAdaptor::Geom(gac.clone());
    let mut projector = occt_approx2::extrema_pc::LocateExtPC::new(&ca, f, l, tol)?;
    let mut tolbail = tol;
    for i in 1..=5 {
        let mut t = i as f64 / 6.;
        t = (1. - t) * f + t * l;
        let uv = pc.value(t)?;
        let p = s.value(uv.x(), uv.y())?;
        projector.perform(&p, t)?;
        if projector.is_done() {
            let dist2 = projector.square_distance()?;
            if dist2 > tolbail * tolbail {
                tolbail = dist2.sqrt();
            }
            ok += 1;
        }
    }
    Ok((ok > 2, tolbail))
}

/// ComputeTol: 1.5 times the largest distance between the 3D curve and the curve on surface at nbp + 1 samples
/// (points far outside a non-periodic surface's box count by their parametric distance).
fn compute_tol(c3d: &GeomAdaptorCurve, c2d: &Geom2dAdaptorCurve, surf: &GeomAdaptorSurface, nbp: i32) -> Result<f64> {
    let mut dist = vec![-1.0f64; (nbp + 10) as usize];
    let uf = surf.first_u_parameter();
    let ul = surf.last_u_parameter();
    let vf = surf.first_v_parameter();
    let vl = surf.last_v_parameter();
    let du = 0.01 * (ul - uf);
    let dv = 0.01 * (vl - vf);
    let is_up = surf.is_u_periodic();
    let is_vp = surf.is_v_periodic();
    let dsdu = 1. / surf.u_resolution(1.);
    let dsdv = 1. / surf.v_resolution(1.);
    let mut d2 = 0.;
    let first = c3d.first_parameter();
    let last = c3d.last_parameter();
    let mut dapp = -1.;
    for i in 0..=nbp {
        let t = i as f64 / nbp as f64;
        let u = first * (1. - t) + last * t;
        let pc3d = c3d.value(u)?;
        let puv = c2d.value(u)?;
        if !is_up {
            if puv.x() < uf - du {
                dapp = cmax(dapp, dsdu * (uf - puv.x()));
                continue;
            } else if puv.x() > ul + du {
                dapp = cmax(dapp, dsdu * (puv.x() - ul));
                continue;
            }
        }
        if !is_vp {
            if puv.y() < vf - dv {
                dapp = cmax(dapp, dsdv * (vf - puv.y()));
                continue;
            } else if puv.y() > vl + dv {
                dapp = cmax(dapp, dsdv * (puv.y() - vl));
                continue;
            }
        }
        let pcons = surf.value(puv.x(), puv.y())?;
        if prec::is_infinite(pcons.x()) || prec::is_infinite(pcons.y()) || prec::is_infinite(pcons.z()) {
            d2 = prec::infinite();
            break;
        }
        let temp = pc3d.square_distance(&pcons);
        dist[i as usize] = temp;
        d2 = cmax(d2, temp);
    }
    if prec::is_infinite(d2) {
        return Ok(d2);
    }
    d2 = d2.sqrt();
    if dapp > d2 {
        return Ok(dapp);
    }
    let mut ana = false;
    let mut dd2 = 0.;
    let (mut n1, mut n2, mut n3) = (0, 0, 0);
    for &d in &dist {
        if d > 0. {
            if d < 1.0 {
                n1 += 1;
            } else {
                n2 += 1;
            }
        }
    }
    if n1 > n2 && n2 != 0 {
        n3 = 100 * n2 / (n1 + n2);
    }
    if n3 < 10 && n3 != 0 {
        ana = true;
        for &d in &dist {
            if d > 0. && d < 1.0 {
                dd2 = cmax(dd2, d);
            }
        }
    }
    d2 = if !ana { 1.5 * d2 } else { 1.5 * dd2.sqrt() };
    d2 = cmax(d2, 1.0e-7);
    Ok(d2)
}

/// GetCurve3d: the first BRep_GCurve that is a 3D curve representation (its curve may be null).
fn get_curve3d(e: &Edge) -> (Option<HCurve>, f64, f64, Location, bool) {
    let ts = e.tshape().expect("null edge");
    let te = ts.edge_data().expect("BRep_TEdge");
    for cr in &te.curves {
        if let CurveRepresentation::Curve3D { g, curve } = cr {
            return (curve.clone(), g.first, g.last, g.location.clone(), true);
        }
    }
    (None, 0., 0., Location::default(), false)
}

/// UpdateVTol: raises the tolerances of the (non-null) vertices.
fn update_vtol(v1: &Vertex, v2: &Vertex, tol: f64) -> Result<()> {
    let b = Builder;
    if !v1.is_null() {
        b.update_vertex_tol(v1, tol)?;
    }
    if !v2.is_null() {
        b.update_vertex_tol(v2, tol)?;
    }
    Ok(())
}

/// BRepLib::SameParameter(E, Tolerance): the edge made same parameter in place, its vertices' tolerances raised
/// to the edge's new tolerance.
pub fn same_parameter_edge(e: &Edge, tolerance: f64) -> Result<()> {
    let (_, new_tol) = same_parameter_edge_ext(e, tolerance, true)?;
    if new_tol > 0. {
        let (v1, v2) = top_exp::vertices(e, false);
        update_vtol(&v1, &v2, new_tol)?;
    }
    Ok(())
}

fn set_pcurve(cr: &mut CurveRepresentation, i: usize, c: HCurve2d) {
    match (cr, i) {
        (CurveRepresentation::CurveOnSurface { pcurve, .. }, 0)
        | (CurveRepresentation::CurveOnClosedSurface { pcurve, .. }, 0)
        | (CurveRepresentation::CurveOnClosedSurface { pcurve2: pcurve, .. }, 1) => *pcurve = c,
        _ => {}
    }
}

/// BRepLib::SameParameter(E, Tolerance, NewTol, IsUseOldEdge): the edge (`e` itself, or an empty copy with its
/// vertices when `use_old_edge` is false) with every pcurve reparametrised on the 3D curve (Approx_SameParameter)
/// and its tolerance set to the deviation reached; None when the edge is already SameParameter or has no 3D curve.
/// The second value is NewTol (-1 when the tolerance was not set).
pub fn same_parameter_edge_ext(e: &Edge, tolerance: f64, use_old_edge: bool) -> Result<(Option<Edge>, f64)> {
    let mut new_tol = -1.;
    if bt::same_parameter(e) {
        return Ok((None, new_tol));
    }
    let (c3d0, mut f3d, mut l3d, l3dloc, _) = get_curve3d(e);
    let Some(mut c3d) = c3d0 else { return Ok((None, new_tol)) };
    let b = Builder;
    let ne: Edge = if use_old_edge {
        e.clone()
    } else {
        let ne = Edge::from_shape_unchecked(e.as_shape().empty_copied());
        for c in TIter::of(e.as_shape()) {
            b.add(ne.as_shape(), &c)?;
        }
        ne
    };
    let nts = ne.tshape().expect("edge").clone();

    let mut trimmed_periodical = false;
    if let Curve::Trimmed(t) = c3d.as_ref() {
        trimmed_periodical = t.basis_curve().is_periodic();
    }
    if !c3d.is_periodic() {
        let udeb = c3d.first_parameter();
        let ufin = c3d.last_parameter();
        if !trimmed_periodical {
            if udeb > f3d {
                f3d = udeb;
            }
            if l3d > ufin {
                l3d = ufin;
            }
        }
    }
    if !l3dloc.is_identity() {
        c3d = transformed_curve(&c3d, &l3dloc)?;
    }
    let gac = GeomAdaptorCurve::with_bounds(&c3d, f3d, l3d)?;
    let prec_c3d = occt_check::validate_edge::prec_curve(&CurveAdaptor::Geom(gac.clone()))?;

    let mut is_same_p = true;
    let mut maxdist: f64 = 0.;
    let an_edge_tol = bt::tolerance_edge(&ne);
    let same_range = bt::same_range(&ne);
    let mut ya_pcu = false;
    const BIG_ERROR: f64 = 1.0e10;
    const NCONTROL: i32 = 22;

    let ncurves = nts.edge_data().expect("BRep_TEdge").curves.len();
    for ci in 0..ncurves {
        // The representation as it is now (an earlier pass may not have touched it, but read it fresh).
        let cr = nts.edge_data().expect("BRep_TEdge").curves[ci].clone();
        let is_ana = false;
        let is_bsp = false;
        if !(cr.is_gcurve() && cr.is_curve_on_surface()) {
            continue;
        }
        ya_pcu = true;
        let mut pc: [Option<HCurve2d>; 2] = [cr.pcurve().cloned(), None];
        let pcloc = cr.location().clone();
        let mut s = cr.surface().cloned().ok_or(Error::NullObject("BRep_CurveOnSurface surface"))?;
        if !pcloc.is_identity() {
            s = transformed_surface(&s, &pcloc)?;
        }
        let gas = GeomAdaptorSurface::new(&s)?;
        if cr.is_curve_on_closed_surface() {
            pc[1] = cr.pcurve2().cloned();
        }
        let (gfirst, glast) = cr.range();
        let tol_same_range = cmax(gac.resolution(tolerance), prec::p_confusion());
        for i in 0..2 {
            let Some(pci) = pc[i].clone() else { break };
            let mut cur_pc = pci.clone();
            let mut updatepc = false;
            if !same_range {
                if let Some(n) = geomlib::same_range(tol_same_range, &pci, gfirst, glast, f3d, l3d)? {
                    cur_pc = n;
                }
                updatepc = !Arc::ptr_eq(&cur_pc, &pci);
            }
            let mut goodpc = true;
            let gac2d = Geom2dAdaptorCurve::with_bounds(&cur_pc, f3d, l3d)?;
            let error = compute_tol(&gac, &gac2d, &gas, NCONTROL)?;
            if error > BIG_ERROR {
                maxdist = error;
                break;
            }
            if gac2d.get_type() == CurveType::BSplineCurve && gac2d.continuity()? == Cont::C0 {
                // Geom2dConvert::C0BSplineToC1BSplineCurve and Approx_CurvilinearParameter: not ported.
                let _ = (is_ana, is_bsp, &mut goodpc);
                return Err(Error::NotImplemented("BRepLib::SameParameter on a C0 B-spline pcurve"));
            }
            if goodpc {
                let a_tol = if is_ana && is_bsp { 1.0e-7 } else { tolerance };
                let samep = ApproxSameParameter::with_adaptors(
                    CurveAdaptor::Geom(gac.clone()),
                    Curve2dAdaptor::Geom(gac2d.clone()),
                    SurfaceAdaptor::Geom(gas.clone()),
                    a_tol,
                )?;
                if samep.is_same_parameter() {
                    maxdist = cmax(maxdist, samep.tol_reached());
                    if updatepc {
                        set_pcurve(&mut nts.edge_data_mut().expect("BRep_TEdge").curves[ci], i, cur_pc.clone());
                    }
                } else if samep.is_done() {
                    let tolreached = samep.tol_reached();
                    if tolreached <= error {
                        cur_pc = samep.curve2d().cloned().ok_or(Error::NullObject("Approx_SameParameter::Curve2d"))?;
                        updatepc = true;
                        maxdist = cmax(maxdist, tolreached);
                    } else {
                        maxdist = cmax(maxdist, error);
                    }
                    if updatepc {
                        set_pcurve(&mut nts.edge_data_mut().expect("BRep_TEdge").curves[ci], i, cur_pc.clone());
                    }
                } else {
                    // Approx_SameParameter failed: maybe the 3D and 2D curves do not have the same range.
                    if let Some(n) = geomlib::same_range(tol_same_range, &pci, gfirst, glast, f3d, l3d)? {
                        cur_pc = n;
                    }
                    set_pcurve(&mut nts.edge_data_mut().expect("BRep_TEdge").curves[ci], i, cur_pc.clone());
                    is_same_p = false;
                }
            } else {
                is_same_p = false;
            }
            if !is_same_p {
                let prec_surf = occt_check::validate_edge::prec_surface(&SurfaceAdaptor::Geom(gas.clone()))?;
                let cur_tol = an_edge_tol + cmax(prec_c3d, prec_surf);
                if cur_tol >= error {
                    maxdist = cmax(maxdist, an_edge_tol);
                    is_same_p = true;
                }
            }
        }
    }
    b.range(&ne, f3d, l3d, false)?;
    b.same_range(&ne, true)?;
    if is_same_p {
        if ya_pcu {
            maxdist = cmax(maxdist, prec::confusion());
            new_tol = maxdist;
            nts.set_modified(true);
            nts.edge_data_mut().expect("BRep_TEdge").tolerance = maxdist;
        }
        b.same_parameter(&ne, true)?;
    }
    Ok((Some(ne), new_tol))
}

/// GetEdgeTol: for an edge on a plane without a pcurve there, 1.05 times the largest distance between its 3D
/// curve and the curve's projection on the plane (24 samples); None when the edge has a pcurve on the plane.
fn get_edge_tol(e: &Edge, f: &Face) -> Result<Option<f64>> {
    let (s, l) = bt::surface(f);
    let s = s.ok_or(Error::NullObject("BRep_Tool::Surface"))?;
    let le = l.predivided(e.location());
    {
        let ts = e.tshape().expect("edge");
        let te = ts.edge_data().expect("BRep_TEdge");
        for cr in &te.curves {
            if cr.is_curve_on_surface_sl(Some(&s), &le) {
                return Ok(None);
            }
        }
    }
    let mut gp: HSurface = match s.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => s.clone(),
    };
    // OCCT down-casts to Geom_Plane; only planar faces get here.
    let (c, lc, first, last) = bt::curve(e);
    let c = c.ok_or(Error::NullObject("BRep_Tool::Curve"))?;
    let hc = GeomAdaptorCurve::new(&c)?;
    let lc = l.predivided(&lc);
    if !lc.is_identity() {
        gp = transformed_surface(&gp, &lc)?;
    }
    let gas = GeomAdaptorSurface::new(&gp)?;
    let proj = occt_extrema::proj_lib::projected_curve::ProjectedCurve::with_default_tolerance(&gas, &hc)?;
    let pc = proj.make_curve()?;
    let pln = gas.plane()?;
    let mut d2: f64 = 0.;
    let nn = 23;
    let unsurnn = 1. / nn as f64;
    for i in 0..=nn {
        let t = unsurnn * i as f64;
        let u = first * (1. - t) + last * t;
        let pc3d = hc.value(u)?;
        let p2d = pc.value(u)?;
        let pcons = elslib::plane_value(p2d.x(), p2d.y(), pln.position());
        let mut eps = cmax(pc3d.xyz().square_modulus(), pcons.xyz().square_modulus());
        eps = epsilon(eps);
        let mut temp = pc3d.square_distance(&pcons);
        if temp <= eps {
            temp = 0.;
        }
        if temp > d2 {
            d2 = temp;
        }
    }
    d2 = 1.05 * d2.sqrt();
    Ok(Some(d2))
}

/// The ShToTol map of InternalSameParameter: shapes with the tolerance to raise them to, in bind order (the
/// values do not depend on the order: vertices and edges only ever go up).
#[derive(Default)]
pub(crate) struct ShToTol {
    pub keys: Vec<Shape>,
    map: std::collections::HashMap<(usize, u64), (usize, f64)>,
}

impl ShToTol {
    fn key(s: &Shape) -> (usize, u64) {
        (s.tshape_addr(), s.location().hash_code())
    }
    pub fn seek(&self, s: &Shape) -> Option<f64> {
        self.map.get(&Self::key(s)).map(|e| e.1)
    }
    /// UpdTolMap: binds (or raises) the tolerance of a vertex or edge when it is above the shape's own.
    pub fn upd_tol_map(&mut self, s: &Shape, new_tol: f64) {
        let sh_tol = match s.shape_type() {
            ShapeEnum::Vertex => bt::tolerance_vertex(&Vertex::from_shape_unchecked(s.clone())),
            ShapeEnum::Edge => bt::tolerance_edge(&Edge::from_shape_unchecked(s.clone())),
            _ => return,
        };
        if new_tol > sh_tol {
            match self.map.get_mut(&Self::key(s)) {
                None => {
                    self.map.insert(Self::key(s), (self.keys.len(), new_tol));
                    self.keys.push(s.clone());
                }
                Some(e) => e.1 = cmax(e.1, new_tol),
            }
        }
    }
}

/// UpdShTol on the input shape (IsMutableInput, VForceUpdate false): faces and edges through the builder,
/// vertices raised.
fn upd_sh_tol_mutable(m: &ShToTol) -> Result<()> {
    let b = Builder;
    for k in &m.keys {
        let t = m.seek(k).expect("bound");
        match k.shape_type() {
            ShapeEnum::Face => b.update_face_tol(&Face::from_shape_unchecked(k.clone()), t)?,
            ShapeEnum::Edge => b.update_edge_tol(&Edge::from_shape_unchecked(k.clone()), t)?,
            ShapeEnum::Vertex => {
                let ts = k.tshape().expect("vertex");
                ts.vertex_data_mut().expect("BRep_TVertex").update_tolerance(t);
                ts.set_modified(true);
            }
            _ => {}
        }
    }
    Ok(())
}

/// BRepLib::SameParameter(S, Tolerance, forced): every edge of the shape made same parameter in place
/// (with `forced`, also those already flagged SameParameter or SameRange), vertex tolerances raised, edges on
/// planes without pcurves checked against the plane, then BRepLib::UpdateTolerances(S).
pub fn same_parameter_shape(s: &Shape, tolerance: f64, forced: bool) -> Result<()> {
    let b = Builder;
    let mut sh = ShToTol::default();
    let mut done = MapOfShape::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let ce = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if !done.add(ce.as_shape()) {
            continue;
        }
        let ne = ce.clone();
        if forced && (bt::same_range(&ce) || bt::same_parameter(&ce)) {
            b.same_range(&ne, false)?;
            b.same_parameter(&ne, false)?;
        }
        let (_, new_tol) = same_parameter_edge_ext(&ne, tolerance, true)?;
        if new_tol > 0. {
            let (v1, v2) = top_exp::vertices(&ce, false);
            if !v1.is_null() {
                sh.upd_tol_map(v1.as_shape(), new_tol);
            }
            if !v2.is_null() {
                sh.upd_tol_map(v2.as_shape(), new_tol);
            }
        }
    }
    done.clear();
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let curface = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        if !done.add(curface.as_shape()) {
            continue;
        }
        let bs = BRepAdaptorSurface::new(&curface, true)?;
        if bs.to_surface().get_type()? != SurfaceType::Plane {
            continue;
        }
        let mut ex2 = Explorer::find(curface.as_shape(), ShapeEnum::Edge);
        while ex2.more() {
            let e = Edge::from_shape_unchecked(ex2.current().clone());
            ex2.next();
            if bt::degenerated(&e) {
                continue;
            }
            if let Some(t) = get_edge_tol(&e, &curface)? {
                if t >= 0. {
                    sh.upd_tol_map(e.as_shape(), t);
                }
            }
        }
    }
    upd_sh_tol_mutable(&sh)?;
    occt_brepbuilder::brep_lib::update_tolerances(s, false)?;
    Ok(())
}
