//! `BOPTools_AlgoTools::CorrectTolerances` (BOPTools_AlgoTools_1.cxx): after a Boolean has split and rebuilt
//! faces, raise the vertex and edge tolerances to what the geometry really needs.
//!
//! - `CorrectPointOnCurve` (`CheckEdge`): each vertex against its points on the edge's 3D curve and the curve's
//!   ends, with a tenth of the tolerance as margin.
//! - `CorrectCurveOnSurface`: first `CorrectWires` on every face (each vertex against the ends of the pcurves
//!   that meet there, and against the points near it where two of those pcurves cross), then
//!   `CorrectEdgeTolerance` on every edge of every face: BRepLib_ValidateEdge (23 samples) of each pcurve on
//!   the face against the 3D curve, projecting the curve on a plane that holds no pcurve.
//!
//! The faces and edges are handled in OCCT's order. OCCT may run each pass in parallel; every update only raises
//! a tolerance, but a later check reads the tolerances earlier ones raised, so the sequential order is the one
//! whose results do not depend on scheduling.

use std::collections::HashMap;
use std::sync::Arc;

use occt_brepadaptor::{
    BRepAdaptorCurve, Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor,
};
use occt_check::validate_edge::ValidateEdge;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{
    Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve,
    HSurface, Surface,
};
use occt_int2d::intres2d::Domain;
use occt_int2d::GInter;
use occt_topo::brep::tool as brep_tool;
use occt_topo::brep::CurveRepresentation;
use occt_topo::top_tools::IndexedDataMapOfShapeListOfShape;
use occt_topo::{
    Builder as BRepBuilder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::shape_ext::{IndexedSet, ShapeExt, ShapeKey};

/// `BOPTools_AlgoTools::CorrectTolerances`.
pub fn correct_tolerances(shape: &Shape, map_to_avoid: &IndexedSet<ShapeKey>, max_tol: f64) {
    correct_point_on_curve(shape, map_to_avoid, max_tol);
    correct_curve_on_surface(shape, map_to_avoid, max_tol);
}

/// `BOPTools_AlgoTools::CorrectPointOnCurve`: `CheckEdge` on every edge the explorer meets.
pub fn correct_point_on_curve(shape: &Shape, map_to_avoid: &IndexedSet<ShapeKey>, max_tol: f64) {
    let mut exp = Explorer::find(shape, ShapeEnum::Edge);
    while exp.more() {
        if let Some(e) = exp.current().as_edge() {
            check_edge(&e, max_tol, map_to_avoid);
        }
        exp.next();
    }
}

/// `BOPTools_AlgoTools::CorrectCurveOnSurface`: `CorrectWires` on every face, then `CorrectEdgeTolerance` on every
/// (edge, face).
pub fn correct_curve_on_surface(shape: &Shape, map_to_avoid: &IndexedSet<ShapeKey>, max_tol: f64) {
    let mut faces = Vec::new();
    let mut pairs = Vec::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        if let Some(f) = exp_f.current().as_face() {
            let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Some(e) = exp_e.current().as_edge() {
                    pairs.push((e, f.clone()));
                }
                exp_e.next();
            }
            faces.push(f);
        }
        exp_f.next();
    }
    for f in &faces {
        correct_wires(f, map_to_avoid);
    }
    for (e, f) in &pairs {
        correct_edge_tolerance(e, f, max_tol, map_to_avoid);
    }
}

/// `UpdateShape`: raise the tolerance of an edge or a vertex unless the map says to leave it.
fn update_shape(s: &Shape, tol: f64, map_to_avoid: &IndexedSet<ShapeKey>) {
    if map_to_avoid.contains(&ShapeKey(s.clone())) {
        return;
    }
    let bb = BRepBuilder;
    match s.shape_type() {
        ShapeEnum::Edge => {
            if let Some(e) = s.as_edge() {
                let _ = bb.update_edge_tol(&e, tol);
            }
        }
        ShapeEnum::Vertex => {
            if let Some(v) = s.as_vertex() {
                let _ = bb.update_vertex_tol(&v, tol);
            }
        }
        _ => {}
    }
}

fn edge_curves(e: &Edge) -> Vec<CurveRepresentation> {
    e.tshape()
        .and_then(|t| t.edge_data().map(|d| d.curves.clone()))
        .unwrap_or_default()
}

/// `CheckEdge`: each vertex of the edge against its parameter points on the 3D curve and against the curve's end
/// it bounds; a vertex farther than its tolerance (at least the edge's) gets the distance plus a tenth.
fn check_edge(ed: &Edge, max_tol: f64, map_to_avoid: &IndexedSet<ShapeKey>) {
    let mut es = ed.as_shape().clone();
    es.set_orientation(Orientation::Forward);
    let Some(e) = es.as_edge() else { return };
    let tol_e = brep_tool::tolerance_edge(&e);
    let curves = edge_curves(&e);
    let eloc = es.location().clone();

    let mut it = occt_topo::topods::Iterator::new(&es, true, true);
    while it.more() {
        let vs = it.value().clone();
        it.next();
        let Some(v) = vs.as_vertex() else { continue };
        let (pv, points) = match v
            .tshape()
            .and_then(|t| t.vertex_data().map(|d| (d.pnt, d.points.clone())))
        {
            Some(x) => x,
            None => continue,
        };
        let tol = brep_tool::tolerance_vertex(&v).max(tol_e);
        let dd = 0.1 * tol;
        let tol2 = tol * tol;
        for cr in &curves {
            if !cr.is_curve3d() {
                continue;
            }
            let Some(c) = cr.curve3d() else { continue };
            let l = eloc.multiplied(cr.location()).predivided(vs.location());
            for pr in &points {
                if pr.is_point_on_curve(Some(c), &l) {
                    if let Ok(mut pc) = c.value(pr.parameter()) {
                        pc.transform(l.transformation());
                        let d2 = pv.square_distance(&pc);
                        if d2 > tol2 {
                            let new_tol = d2.sqrt() + dd;
                            if new_tol < max_tol {
                                update_shape(&vs, new_tol, map_to_avoid);
                            }
                        }
                    }
                }
            }
            let or_v = vs.orientation();
            if or_v == Orientation::Forward || or_v == Orientation::Reversed {
                let Some(g) = cr.gcurve() else { continue };
                let t = if or_v == Orientation::Forward {
                    g.first
                } else {
                    g.last
                };
                if let Ok(mut pc) = c.value(t) {
                    pc.transform(l.transformation());
                    let d2 = pv.square_distance(&pc);
                    if d2 > tol2 {
                        let new_tol = d2.sqrt() + dd;
                        if new_tol < max_tol {
                            update_shape(&vs, new_tol, map_to_avoid);
                        }
                    }
                }
            }
        }
    }
}

/// `MapEdgeLength`: the length of a non-degenerated edge, kept per edge.
fn map_edge_length(e: &Edge, lens: &mut HashMap<ShapeKey, f64>) -> f64 {
    *lens
        .entry(ShapeKey(e.as_shape().clone()))
        .or_insert_with(|| {
            if brep_tool::degenerated(e) {
                return 0.0;
            }
            BRepAdaptorCurve::new(e)
                .ok()
                .and_then(|c| {
                    let ca = CurveAdaptor::BRep(Box::new(c));
                    occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint::length_all(&ca, None).ok()
                })
                .unwrap_or(0.0)
        })
}

/// `EdgeData` of CorrectWires.
struct EdgeData {
    edge: Edge,
    v_parameter: f64,
    is_closed: bool,
    adaptor: Geom2dAdaptorCurve,
    first: f64,
    last: f64,
}

/// `IntersectCurves2d`: the largest squared distance from the vertex to the points near it where the two pcurves
/// cross (within their ranges, on the vertex's half of each open edge, and closer than 0.3 of the shorter edge).
fn intersect_curves_2d(
    v: &Vertex,
    s: &HSurface,
    d1: &EdgeData,
    d2: &EdgeData,
    lens: &mut HashMap<ShapeKey, f64>,
) -> f64 {
    let (t11, t12) = (d1.first, d1.last);
    let (t21, t22) = (d2.first, d2.last);
    let mut max_dist = 0.0;
    let tol2d = 1.0e-10;
    let (Ok(p11), Ok(p12), Ok(p21), Ok(p22)) = (
        d1.adaptor.value(t11),
        d1.adaptor.value(t12),
        d2.adaptor.value(t21),
        d2.adaptor.value(t22),
    ) else {
        return max_dist;
    };
    let dom1 = Domain::new(&p11, t11, tol2d, &p12, t12, tol2d);
    let dom2 = Domain::new(&p21, t21, tol2d, &p22, t22, tol2d);
    let mut inter = GInter::default();
    if inter
        .perform_domains(&d1.adaptor, &dom1, &d2.adaptor, &dom2, tol2d, tol2d)
        .is_err()
        || !inter.is_done()
    {
        return max_dist;
    }
    let nb_seg = inter.nb_segments().unwrap_or(0);
    let nb_pnt = inter.nb_points().unwrap_or(0);
    if nb_seg == 0 && nb_pnt == 0 {
        return max_dist;
    }
    let mut lp = Vec::new();
    for i in 1..=nb_seg {
        if let Ok(seg) = inter.segment(i) {
            if let Ok(p) = seg.first_point() {
                lp.push(*p);
            }
            if let Ok(p) = seg.last_point() {
                lp.push(*p);
            }
        }
    }
    for i in 1..=nb_pnt {
        if let Ok(p) = inter.point(i) {
            lp.push(*p);
        }
    }
    let pv = brep_tool::pnt(v);
    let (t1, t2) = (d1.v_parameter, d2.v_parameter);
    let half_r1 = (t12 - t11) / 2.0;
    let half_r2 = (t22 - t21) / 2.0;
    let len1 = map_edge_length(&d1.edge, lens);
    let len2 = map_edge_length(&d2.edge, lens);
    const MAX_EDGE_PART_COVERED_BY_VERTEX: f64 = 0.3;
    let mut max_thres = len1.min(len2) * MAX_EDGE_PART_COVERED_BY_VERTEX;
    max_thres *= max_thres;
    for p in &lp {
        let tint1 = p.param_on_first();
        let tint2 = p.param_on_second();
        if tint1 < t11 || tint1 > t12 || tint2 < t21 || tint2 > t22 {
            continue;
        }
        if (!d1.is_closed && (tint1 - t1).abs() > half_r1)
            || (!d2.is_closed && (tint2 - t2).abs() > half_r2)
        {
            continue;
        }
        let p2d = p.value();
        let Ok(p3) = s.value(p2d.x(), p2d.y()) else {
            continue;
        };
        let dist = pv.square_distance(&p3);
        if dist > max_dist && dist < max_thres {
            max_dist = dist;
        }
    }
    max_dist
}

/// `CorrectWires`: every vertex of the face against the ends of the pcurves meeting there and the crossings of
/// those pcurves near it; a vertex short of them gets 1.01 times the largest distance.
fn correct_wires(fx: &Face, map_to_avoid: &IndexedSet<ShapeKey>) {
    let mut fs = fx.as_shape().clone();
    fs.set_orientation(Orientation::Forward);
    let Some(f) = fs.as_face() else { return };
    let Ok(Some(s)) = brep_tool::surface_transformed(fx) else {
        return;
    };

    let mut mve = IndexedDataMapOfShapeListOfShape::new();
    occt_topo::top_exp::map_shapes_and_unique_ancestors(
        &fs,
        ShapeEnum::Vertex,
        ShapeEnum::Edge,
        &mut mve,
        true,
    );

    let mut lens: HashMap<ShapeKey, f64> = HashMap::new();
    for i in 1..=mve.extent() {
        let Some(v) = mve.find_key(i).as_vertex() else {
            continue;
        };
        let pv = brep_tool::pnt(&v);
        let tol = brep_tool::tolerance_vertex(&v);
        let tol2 = tol * tol;
        let mut d2max = -1.0f64;
        let mut lepars: Vec<EdgeData> = Vec::new();
        for es in mve.find_from_index(i) {
            let Some(e) = es.as_edge() else { continue };
            let (Some(c2d), t1, t2, _) = brep_tool::curve_on_surface(&e, &f) else {
                continue;
            };
            let Ok(t) = brep_tool::parameter(&v, &e) else {
                continue;
            };
            let is_closed = {
                let (v1, v2) = occt_topo::top_exp::vertices(&e, false);
                v1.as_shape().is_same(v2.as_shape())
            };
            let (Ok(p2d), Ok(adaptor)) = (c2d.value(t), Geom2dAdaptorCurve::new(&c2d)) else {
                continue;
            };
            if let Ok(p) = s.value(p2d.x(), p2d.y()) {
                let d2 = pv.square_distance(&p);
                if d2 > d2max {
                    d2max = d2;
                }
            }
            lepars.push(EdgeData {
                edge: e,
                v_parameter: t,
                is_closed,
                adaptor,
                first: t1,
                last: t2,
            });
        }
        for a in 0..lepars.len() {
            for b in a + 1..lepars.len() {
                if lepars[a].edge.as_shape().is_same(lepars[b].edge.as_shape()) {
                    continue;
                }
                let d2 = intersect_curves_2d(&v, &s, &lepars[a], &lepars[b], &mut lens);
                if d2 > d2max {
                    d2max = d2;
                }
            }
        }
        if d2max > tol2 {
            update_shape(v.as_shape(), 1.01 * d2max.sqrt(), map_to_avoid);
        }
    }
}

/// `CorrectVertexTolerance`: the edge's vertices up to the edge's tolerance.
fn correct_vertex_tolerance(e: &Edge, map_to_avoid: &IndexedSet<ShapeKey>) {
    let tol_e = brep_tool::tolerance_edge(e);
    let mut it = occt_topo::topods::Iterator::new(e.as_shape(), true, true);
    while it.more() {
        if let Some(v) = it.value().as_vertex() {
            if brep_tool::tolerance_vertex(&v) < tol_e {
                update_shape(v.as_shape(), tol_e, map_to_avoid);
            }
        }
        it.next();
    }
}

fn transformed_surface(s: &HSurface, t: &occt_gp::Trsf) -> Option<HSurface> {
    let mut c: Surface = (**s).clone();
    c.transform(t).ok()?;
    Some(Arc::new(c))
}

fn curve_on_surface(pc: &HCurve2d, f: f64, l: f64, s: &HSurface) -> Option<CurveOnSurface> {
    let c2 = Geom2dAdaptorCurve::with_bounds(pc, f, l).ok()?;
    let gs = GeomAdaptorSurface::new(s).ok()?;
    CurveOnSurface::new(Curve2dAdaptor::Geom(c2), SurfaceAdaptor::Geom(gs)).ok()
}

/// BRepLib_ValidateEdge of `other` against `reference` (23 samples): the raised tolerance when the deviation
/// passes `tol` and the precision.
fn validate(
    reference: &CurveAdaptor,
    other: &CurveOnSurface,
    same_parameter: bool,
    tol: f64,
    new_tol: &mut f64,
) -> bool {
    let mut ve = ValidateEdge::new(reference, other, same_parameter);
    if ve.process().is_err() {
        return false;
    }
    ve.update_tolerance(new_tol);
    ve.is_done() && matches!(ve.check_tolerance(tol), Ok(false))
}

/// `CorrectEdgeTolerance`: each pcurve of the edge on the face's surface against the reference curve (the 3D
/// curve, else the first pcurve), and on a plane without pcurve the 3D curve's projection; the edge (and its
/// vertices) are raised to the deviation found.
fn correct_edge_tolerance(e: &Edge, s: &Face, max_tol: f64, map_to_avoid: &IndexedSet<ShapeKey>) {
    let me = e.as_shape();
    let (degenerated, same_parameter, same_range) = match e.tshape().and_then(|t| {
        t.edge_data()
            .map(|d| (d.degenerated(), d.same_parameter(), d.same_range()))
    }) {
        Some(x) => x,
        None => return,
    };
    if !same_range && same_parameter {
        return;
    }
    let curves = edge_curves(e);

    // 1. The reference representation.
    let mut cref: Option<usize> = None;
    let mut unique = 0;
    for (i, cr) in curves.iter().enumerate() {
        if cr.is_curve3d() {
            unique += 1;
            if cref.is_none() && cr.curve3d().is_some() {
                cref = Some(i);
            }
        }
    }
    if unique != 1 {
        return;
    }
    if cref.is_none() && !degenerated {
        cref = curves.iter().position(|cr| cr.is_curve_on_surface());
    } else if cref.is_some() && degenerated {
        return;
    }
    let Some(ci) = cref else { return };
    let Some(g) = curves[ci].gcurve() else { return };
    let (first, last) = (g.first, g.last);
    if last <= first {
        return;
    }
    let hcurve: CurveAdaptor = if let Some(c) = curves[ci].curve3d() {
        let Ok(c3dx) = c.transformed(curves[ci].location().transformation()) else {
            return;
        };
        let c3dx: HCurve = Arc::new(c3dx);
        let Ok(gac) = GeomAdaptorCurve::with_bounds(&c3dx, first, last) else {
            return;
        };
        CurveAdaptor::Geom(gac)
    } else {
        let Some(sref) = curves[ci].surface() else {
            return;
        };
        let Some(sref) = transformed_surface(sref, curves[ci].location().transformation()) else {
            return;
        };
        let Some(pcref) = curves[ci].pcurve() else {
            return;
        };
        let Some(acs) = curve_on_surface(pcref, first, last, &sref) else {
            return;
        };
        CurveAdaptor::OnSurface(Box::new(acs))
    };

    // 2. The pcurves on this face.
    let tol = brep_tool::tolerance_edge(e);
    let mut new_tol = tol;
    let first = hcurve.first_parameter();
    let last = hcurve.last_parameter();
    let (su, tfloc) = match s.tshape().and_then(|t| {
        t.face_data()
            .map(|d| (d.surface.clone(), d.location.clone()))
    }) {
        Some(x) => x,
        None => return,
    };
    let floc = s.location().clone();
    let l = floc.multiplied(&tfloc).predivided(me.location());
    let mut pcurvefound = false;
    for (i, cr) in curves.iter().enumerate() {
        if i == ci || !cr.is_curve_on_surface_sl(su.as_ref(), &l) {
            continue;
        }
        pcurvefound = true;
        let Some(gc) = cr.gcurve() else { continue };
        let (f, lp) = (gc.first, gc.last);
        if same_range && (f != first || lp != last) {
            return;
        }
        let Some(su) = su.as_ref() else { return };
        let Some(sb) = transformed_surface(su, l.transformation()) else {
            continue;
        };
        let Some(pc) = cr.pcurve() else { continue };
        let Some(acs) = curve_on_surface(pc, f, lp, &sb) else {
            continue;
        };
        if validate(&hcurve, &acs, same_parameter, tol, &mut new_tol) && new_tol < max_tol {
            update_shape(me, new_tol, map_to_avoid);
            correct_vertex_tolerance(e, map_to_avoid);
        }
        if cr.is_curve_on_closed_surface() {
            let Some(pc2) = cr.pcurve2() else { continue };
            let Some(acs2) = curve_on_surface(pc2, f, lp, &sb) else {
                continue;
            };
            if validate(&hcurve, &acs2, same_parameter, tol, &mut new_tol) && new_tol < max_tol {
                update_shape(me, new_tol, map_to_avoid);
                correct_vertex_tolerance(e, map_to_avoid);
            }
        }
    }

    if !pcurvefound {
        let plane = match su.as_deref() {
            Some(Surface::Plane(p)) => *p,
            Some(Surface::RectangularTrimmed(t)) => match &**t.basis_surface() {
                Surface::Plane(p) => *p,
                _ => return,
            },
            _ => return,
        };
        let ph: HSurface = Arc::new(Surface::Plane(plane));
        let Some(ph) = transformed_surface(&ph, l.transformation()) else {
            return;
        };
        let Surface::Plane(pp) = &*ph else { return };
        let Ok(gahs) = GeomAdaptorSurface::new(&ph) else {
            return;
        };
        // OCCT down-casts the reference to GeomAdaptor_Curve here; a curve-on-surface reference would be a null
        // dereference there, and is left alone here.
        let CurveAdaptor::Geom(gac) = &hcurve else {
            return;
        };
        let Some(c3dx) = gac.curve().cloned() else {
            return;
        };
        let Ok(trimmed) = occt_geom::TrimmedCurve::new(c3dx, first, last, true, true) else {
            return;
        };
        let trimmed: HCurve = Arc::new(trimmed.into());
        let pos = *pp.pln().position();
        let Ok(Some(proj)) =
            occt_extrema::geom_proj_lib::project_on_plane(&trimmed, &pos, pos.direction(), true)
        else {
            return;
        };
        let Ok(ahcurve) = GeomAdaptorCurve::new(&proj) else {
            return;
        };
        let Ok(pr) =
            occt_extrema::proj_lib::projected_curve::ProjectedCurve::with_default_tolerance(
                &gahs, &ahcurve,
            )
        else {
            return;
        };
        let Ok(pc) = pr.make_curve() else { return };
        let Some(acs) = curve_on_surface(&pc, first, last, &ph) else {
            return;
        };
        if validate(&hcurve, &acs, true, tol, &mut new_tol) && new_tol < max_tol {
            update_shape(me, new_tol, map_to_avoid);
            correct_vertex_tolerance(e, map_to_avoid);
        }
    }
}
