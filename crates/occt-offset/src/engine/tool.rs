//! The parts of `BRepOffset_Tool` (OCCT 8.0.2) that the general offset engine calls to connect
//! offset faces: `Inter3D` (with its plane/plane short cut `PerformPlanes`), `PipeInter`,
//! `OrientSection`, `FindCommonShapes`, and the pcurve helpers `PutInBounds` / `BuildPCurves`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_bopds::{AlgoTools2D, PaveFiller};
use occt_brepadaptor::brep::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_edge;
use occt_brepbuilder2::gcpnts::{AbscissaPoint, GcCurve, PolyFacts};
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{
    CurveType, GeomCurve, GeomSurface, HCurve, Shape as GeomAbsShape, Surface, SurfaceType,
};
use occt_gp::{precision, Pnt, Vec2d, Vec3};
use occt_inttools::{Context as IntContext, FaceFace};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex};

use crate::error::Result;

/// `TopAbs_State` of the side the offset goes to, as `BRepOffset_Inter3d` keeps it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    In,
    Out,
}

/// `TopAbs::Reverse`.
#[inline]
pub(crate) fn reverse_ori(o: Orientation) -> Orientation {
    match o {
        Orientation::Forward => Orientation::Reversed,
        Orientation::Reversed => Orientation::Forward,
        x => x,
    }
}

/// `BRepOffset_Tool::FindCommonShapes(S1, S2, Type, LSC)`.
pub fn find_common_shapes_of(s1: &Shape, s2: &Shape, ty: ShapeEnum) -> Vec<Shape> {
    let mut ms = HashSet::new();
    let mut exp = Explorer::find(s1, ty);
    while exp.more() {
        ms.insert(ShapeKey(exp.current().clone()));
        exp.next();
    }
    let mut out = Vec::new();
    if ms.is_empty() {
        return out;
    }
    let mut fence = HashSet::new();
    let mut exp = Explorer::find(s2, ty);
    while exp.more() {
        let k = ShapeKey(exp.current().clone());
        if ms.contains(&k) && fence.insert(k) {
            out.push(exp.current().clone());
        }
        exp.next();
    }
    out
}

/// `BRepOffset_Tool::FindCommonShapes(F1, F2, LE, LV)`: true if the faces share an edge or a vertex.
pub fn find_common_shapes(f1: &Face, f2: &Face, le: &mut Vec<Shape>, lv: &mut Vec<Shape>) -> bool {
    *le = find_common_shapes_of(f1.as_shape(), f2.as_shape(), ShapeEnum::Edge);
    *lv = find_common_shapes_of(f1.as_shape(), f2.as_shape(), ShapeEnum::Vertex);
    !le.is_empty() || !lv.is_empty()
}

struct BRepCurveRef<'a>(&'a BRepAdaptorCurve);

impl GcCurve for BRepCurveRef<'_> {
    const IS_3D: bool = true;
    fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.nb_intervals(s)?)
    }
    fn intervals(&self, s: GeomAbsShape) -> occt_brepbuilder2::Result<Vec<f64>> {
        Ok(self.0.intervals(s)?)
    }
    fn resolution(&self, r: f64) -> occt_brepbuilder2::Result<f64> {
        Ok(self.0.resolution(r)?)
    }
    fn is_periodic(&self) -> occt_brepbuilder2::Result<bool> {
        Ok(self.0.is_periodic()?)
    }
    fn is_rational(&self) -> occt_brepbuilder2::Result<bool> {
        Ok(self.0.is_rational()?)
    }
    fn degree(&self) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.degree()?)
    }
    fn nb_poles(&self) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.nb_poles()?)
    }
    fn circle_radius(&self) -> occt_brepbuilder2::Result<f64> {
        Ok(self.0.circle()?.radius())
    }
    fn d0(&self, u: f64) -> occt_brepbuilder2::Result<Pnt> {
        Ok(self.0.d0(u)?)
    }
    fn d1(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3)> {
        let r = self.0.d1(u)?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3, Vec3)> {
        let r = self.0.d2(u)?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.dn(u, n)?)
    }
    fn bezier_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bezier()?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: 0.0,
        })
    }
    fn bspline_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bspline()?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: b.knots()[0],
        })
    }
    fn bezier_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.bezier()?.dn(u, n)?)
    }
    fn bspline_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.bspline()?.dn(u, n)?)
    }
}

/// `BRepOffset_Tool::OrientSection`: the orientations the section edge `E` of `F1` and `F2` takes in
/// each face so that the material lies on the side of the other face's normal.
pub fn orient_section(e: &Edge, f1: &Face, f2: &Face) -> Result<(Orientation, Orientation)> {
    let (s1, l1) = bt::surface(f1);
    let (s2, l2) = bt::surface(f2);
    let s1 = s1.ok_or(crate::error::Error::Construction(
        "OrientSection: face without surface",
    ))?;
    let s2 = s2.ok_or(crate::error::Error::Construction(
        "OrientSection: face without surface",
    ))?;
    let (c1, _, _, _) = bt::curve_on_surface(e, f1);
    let (c2, _, _, _) = bt::curve_on_surface(e, f2);
    let c1 = c1.ok_or(crate::error::Error::Construction(
        "OrientSection: no pcurve on F1",
    ))?;
    let c2 = c2.ok_or(crate::error::Error::Construction(
        "OrientSection: no pcurve on F2",
    ))?;
    let (c, loc, f, l) = bt::curve(e);
    let c = c.ok_or(crate::error::Error::Construction(
        "OrientSection: edge without 3D curve",
    ))?;

    let ba = BRepAdaptorCurve::new(e)?;
    let par_on_c = match AbscissaPoint::length_all(&BRepCurveRef(&ba), None)
        .and_then(|len| AbscissaPoint::new(&BRepCurveRef(&ba), len / 2.0, f))
    {
        Ok(ap) if ap.is_done() => ap
            .parameter()
            .unwrap_or_else(|_| AlgoTools2D::intermediate_point(f, l)),
        _ => AlgoTools2D::intermediate_point(f, l),
    };

    let mut t1 = c.dn(par_on_c, 1)?;
    if !loc.is_identity() {
        t1 = t1.transformed(loc.transformation());
    }
    if t1.square_magnitude() > occt_gp::gp::resolution() {
        let _ = t1.normalize();
    }

    let normal = |s: &occt_geom::HSurface,
                  loc: &occt_topo::Location,
                  c2d: &HCurve2d,
                  rev: bool|
     -> Result<Vec3> {
        let p = c2d.value(par_on_c)?;
        let d1 = s.d1(p.x(), p.y())?;
        let mut dn = d1.d1u.crossed(&d1.d1v);
        if !loc.is_identity() {
            dn = dn.transformed(loc.transformation());
        }
        if rev {
            dn.reverse();
        }
        Ok(dn)
    };
    let dn1 = normal(&s1, &l1, &c1, f1.orientation() == Orientation::Reversed)?;
    let dn2 = normal(&s2, &l2, &c2, f2.orientation() == Orientation::Reversed)?;

    let mut o1 = if dn1.dot(&dn2.crossed(&t1)) < 0.0 {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let mut o2 = if dn2.dot(&dn1.crossed(&t1)) < 0.0 {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    if f1.orientation() == Orientation::Reversed {
        o1 = reverse_ori(o1);
    }
    if f2.orientation() == Orientation::Reversed {
        o2 = reverse_ori(o2);
    }
    Ok((o1, o2))
}

/// `IsInf` of `BRepOffset_Tool.cxx`: close to `TheInfini` (1e7, the size `EnLargeFace` gives).
fn is_inf(v: f64) -> bool {
    v > super::extent::THE_INFINI * 0.9
}

/// `UpdateVertexTolerances` of `BRepOffset_Tool.cxx`: the vertices of `face` take the distance to the
/// ends of their edges' curves and pcurves.
fn update_vertex_tolerances(face: &Face) -> Result<()> {
    let bb = Builder;
    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let e = Edge::from_shape_unchecked(exp.current().clone());
        exp.next();
        let (v1, v2) = top_exp::vertices(&e, false);
        let (fpar, lpar) = bt::range(&e);
        for (v, par) in [(&v1, fpar), (&v2, lpar)] {
            if v.is_null() {
                continue;
            }
            let p = bt::pnt(v);
            if !bt::degenerated(&e) {
                if let Ok(ba) = BRepAdaptorCurve::new(&e) {
                    if let Ok(q) = ba.d0(par) {
                        bb.update_vertex_tol(v, p.distance(&q))?;
                    }
                }
            }
            if let Ok(ba) = BRepAdaptorCurve::on_face(&e, face) {
                if let Ok(q) = ba.d0(par) {
                    bb.update_vertex_tol(v, p.distance(&q))?;
                }
            }
        }
    }
    Ok(())
}

/// `PerformPlanes` of `BRepOffset_Tool.cxx`: two unbounded planes cut along one line.
fn perform_planes(f1: &Face, f2: &Face, side: Side) -> Result<(Vec<Shape>, Vec<Shape>)> {
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, precision::confusion());
    let mut ctx = IntContext::new();
    ff.perform(f1, f2, &mut ctx)?;
    if !ff.is_done() {
        return Ok((vec![], vec![]));
    }
    let lines = ff.lines()?;
    let Some(ic) = lines.first() else {
        return Ok((vec![], vec![]));
    };
    let bb = Builder;
    let c3d = ic.curve().cloned();
    let e = bb.make_edge(c3d, ic.tolerance());
    let Some((tf, tl, pf, pl)) = ic.bounds()? else {
        return Ok((vec![], vec![]));
    };
    let vf = bb.make_vertex(&pf, ic.tolerance());
    let vl = bb.make_vertex(&pl, ic.tolerance());
    bb.add(e.as_shape(), &vf.as_shape().oriented(Orientation::Forward))?;
    bb.add(e.as_shape(), &vl.as_shape().oriented(Orientation::Reversed))?;
    bb.update_edge_pcurve_face(&e, ic.first_curve2d().cloned(), f1, ic.tolerance())?;
    bb.update_edge_pcurve_face(&e, ic.second_curve2d().cloned(), f2, ic.tolerance())?;
    bb.range(&e, tf, tl, false)?;
    let (mut o1, mut o2) = orient_section(&e, f1, f2)?;
    if side == Side::Out {
        o1 = reverse_ori(o1);
        o2 = reverse_ori(o2);
    }
    bb.same_parameter(&e, false)?;
    same_parameter_edge(&e, precision::confusion())?;
    Ok((
        vec![e.as_shape().oriented(o1)],
        vec![e.as_shape().oriented(o2)],
    ))
}

fn is_plane(f: &Face) -> bool {
    matches!(
        BRepAdaptorSurface::new(f, false).map(|s| s.get_type()),
        Ok(SurfaceType::Plane)
    )
}

/// `BRepOffset_Tool::Inter3D`: the section edges of two offset faces, each oriented in each face so
/// that the material is kept (and both reversed when the offset goes outwards).
///
/// Departure: when several pave blocks come out of a non-elementary pair, OCCT glues them into one
/// edge (`AssembleEdge`); here they stay separate edges, which the loop builder joins at their
/// common vertices just as well.
pub fn inter3d(
    f1: &Face,
    f2: &Face,
    side: Side,
    ref_edge: Option<&Edge>,
) -> Result<(Vec<Shape>, Vec<Shape>)> {
    // if necessary PerformPlanes
    if is_plane(f1) && is_plane(f2) {
        let a1 = BRepAdaptorSurface::new(f1, true)?;
        if is_inf(a1.last_u_parameter()) && is_inf(a1.last_v_parameter()) {
            let a2 = BRepAdaptorSurface::new(f2, true)?;
            if is_inf(a2.last_u_parameter()) && is_inf(a2.last_v_parameter()) {
                return perform_planes(f1, f2, side);
            }
        }
    }
    build_curves3d(f1.as_shape(), 1e-5, Continuity::C1, 14, 0)?;
    build_curves3d(f2.as_shape(), 1e-5, Continuity::C1, 14, 0)?;
    update_vertex_tolerances(f1)?;
    update_vertex_tolerances(f2)?;

    let mut pf = PaveFiller::new();
    pf.set_arguments(vec![f1.as_shape().clone(), f2.as_shape().clone()]);
    pf.perform();
    if pf.has_errors() {
        return Ok((vec![], vec![]));
    }

    let true_edges = match ref_edge {
        Some(re) => check_inters_ff(&pf, re)?,
        None => HashSet::new(),
    };

    let bb = Builder;
    let mut l1 = Vec::new();
    let mut l2 = Vec::new();
    let ds = pf.ds();
    let mut sect: Vec<(Edge, Option<HCurve2d>, Option<HCurve2d>)> = Vec::new();
    for ffi in ds.interf_ff() {
        for bc in ffi.curves() {
            for pb in bc.pave_blocks() {
                let n_sect = pb.borrow().edge();
                if n_sect < 0 {
                    continue;
                }
                let e = Edge::from_shape_unchecked(ds.shape(n_sect).clone());
                if !true_edges.is_empty() && !true_edges.contains(&ShapeKey(e.as_shape().clone())) {
                    continue;
                }
                sect.push((
                    e,
                    bc.curve().first_curve2d().cloned(),
                    bc.curve().second_curve2d().cloned(),
                ));
            }
        }
    }
    let ctx = pf.context_mut();
    for (e, c2d1, c2d2) in sect {
        let (c3d, _, f, l) = bt::curve(&e);
        let tol_e = bt::tolerance_edge(&e);
        for (face, c2d) in [(f1, c2d1), (f2, c2d2)] {
            if AlgoTools2D::has_curve_on_surface(&e, face) {
                continue;
            }
            let Some(mut c2d) = c2d else { continue };
            if let Some(c3) = &c3d {
                c2d = AlgoTools2D::adjust_pcurve_on_face(face, f, l, &c2d, Some(&mut *ctx))?;
                let _ = c3;
            }
            bb.update_edge_pcurve_face(&e, Some(c2d), face, tol_e)?;
        }
        let (mut o1, mut o2) = orient_section(&e, f1, f2)?;
        if side == Side::Out {
            o1 = reverse_ori(o1);
            o2 = reverse_ori(o2);
        }
        l1.push(e.as_shape().oriented(o1));
        l2.push(e.as_shape().oriented(o2));
    }

    let same_par_tol = precision::confusion();
    let is_el = |f: &Face| -> (bool, bool) {
        // (is a plane, is elementary)
        let (s, _) = bt::surface(f);
        match s.as_deref().map(basis_of_trimmed) {
            Some(Surface::Plane(_)) => (true, false),
            Some(Surface::Cylinder(_))
            | Some(Surface::Cone(_))
            | Some(Surface::Sphere(_))
            | Some(Surface::Torus(_)) => (false, true),
            _ => (false, false),
        }
    };
    let (_, is_el1) = is_el(f1);
    let (_, is_el2) = is_el(f2);

    // Of several sections of an open reference edge on closed surfaces keep the one seen
    // straightest from the reference edge's middle.
    if l1.len() > 1 && (!is_el1 || !is_el2) {
        if let Some(re) = ref_edge {
            let (rv1, rv2) = top_exp::vertices(re, false);
            if !rv1.is_same(rv2.as_shape()) {
                let ref_ba = BRepAdaptorCurve::new(re)?;
                let ref_pnt =
                    ref_ba.d0(0.5 * (ref_ba.first_parameter() + ref_ba.last_parameter()))?;
                let mut min_angle = f64::INFINITY;
                let mut keep: Option<usize> = None;
                for (i, es) in l1.iter().enumerate() {
                    let e = Edge::from_shape_unchecked(es.clone());
                    let ba = BRepAdaptorCurve::new(&e)?;
                    let mid = ba.d0(0.5 * (ba.first_parameter() + ba.last_parameter()))?;
                    let ref_to_mid = Vec3::from_points(&ref_pnt, &mid);
                    if let Some(proj) = nearest_on_edge(&ref_pnt, &e) {
                        let ref_to_proj = Vec3::from_points(&ref_pnt, &proj);
                        if let Ok(a) = ref_to_proj.angle(&ref_to_mid) {
                            if a < min_angle {
                                min_angle = a;
                                keep = Some(i);
                            }
                        }
                    }
                }
                if let Some(k) = keep {
                    l1 = vec![l1[k].clone()];
                    l2 = vec![l2[k].clone()];
                }
            }
        }
    }
    for es in &l1 {
        let e = Edge::from_shape_unchecked(es.clone());
        bb.same_parameter(&e, false)?;
        same_parameter_edge(&e, same_par_tol)?;
    }
    Ok((l1, l2))
}

fn basis_of_trimmed(s: &Surface) -> &Surface {
    match s {
        Surface::RectangularTrimmed(t) => basis_of_trimmed(t.basis_surface()),
        x => x,
    }
}

/// `CheckIntersFF` of `BRepOffset_Tool.cxx`: of the connected chains of section edges keep the one
/// nearest the middle of the reference edge.
fn check_inters_ff(pf: &PaveFiller, ref_edge: &Edge) -> Result<HashSet<ShapeKey>> {
    let ds = pf.ds();
    let mut edges = Vec::new();
    for ffi in ds.interf_ff() {
        for bc in ffi.curves() {
            for pb in bc.pave_blocks() {
                let n = pb.borrow().edge();
                if n >= 0 {
                    edges.push(ds.shape(n).clone());
                }
            }
        }
    }
    let mut out = HashSet::new();
    if edges.is_empty() {
        return Ok(out);
    }
    let blocks = connexity_blocks(&edges);
    let chosen = if blocks.len() == 1 {
        blocks.into_iter().next().unwrap_or_default()
    } else {
        let ba = BRepAdaptorCurve::new(ref_edge)?;
        let pref = ba.d0(0.5 * (ba.first_parameter() + ba.last_parameter()))?;
        let mut best = (f64::INFINITY, Vec::new());
        for blk in blocks {
            let mut d = f64::INFINITY;
            for es in &blk {
                let e = Edge::from_shape_unchecked(es.clone());
                if let Some(p) = nearest_on_edge(&pref, &e) {
                    d = d.min(p.distance(&pref));
                }
            }
            if d < best.0 {
                best = (d, blk);
            }
        }
        best.1
    };
    for e in chosen {
        out.insert(ShapeKey(e));
    }
    Ok(out)
}

/// Groups edges that share vertices (`BOPTools_AlgoTools::MakeConnexityBlocks` over vertices).
pub(crate) fn connexity_blocks(edges: &[Shape]) -> Vec<Vec<Shape>> {
    let n = edges.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], i: usize) -> usize {
        let mut r = i;
        while p[r] != r {
            r = p[r];
        }
        let mut j = i;
        while p[j] != r {
            let nx = p[j];
            p[j] = r;
            j = nx;
        }
        r
    }
    let mut by_vertex: std::collections::HashMap<ShapeKey, usize> =
        std::collections::HashMap::new();
    for (i, es) in edges.iter().enumerate() {
        let mut exp = Explorer::find(es, ShapeEnum::Vertex);
        while exp.more() {
            let k = ShapeKey(exp.current().clone());
            if let Some(&j) = by_vertex.get(&k) {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                parent[a] = b;
            } else {
                by_vertex.insert(k, i);
            }
            exp.next();
        }
    }
    let mut groups: Vec<(usize, Vec<Shape>)> = Vec::new();
    for (i, es) in edges.iter().enumerate() {
        let r = find(&mut parent, i);
        if let Some(g) = groups.iter_mut().find(|g| g.0 == r) {
            g.1.push(es.clone());
        } else {
            groups.push((r, vec![es.clone()]));
        }
    }
    groups.into_iter().map(|g| g.1).collect()
}

/// `ToSmall` of `BRepOffset_Tool.cxx`.
fn to_small(c: &HCurve) -> Result<bool> {
    let tol = 10.0 * precision::confusion();
    let (f, l) = (c.first_parameter(), c.last_parameter());
    let m = f * 0.668 + l * 0.332;
    let p1 = c.value(f)?;
    let p2 = c.value(l)?;
    let p3 = c.value(m)?;
    Ok(p1.distance(&p2) <= tol && p2.distance(&p3) <= tol)
}

/// `FindPeriod` + `PutInBounds` of `BRepOffset_Tool.cxx`: translates the pcurve `c2d` of `e` by
/// periods into the parametric box of the face's other pcurves.
pub(crate) fn put_in_bounds(f: &Face, e: &Edge, c2d: &HCurve2d) -> Result<HCurve2d> {
    let (fe, le) = bt::range(e);
    let (s, _) = bt::surface(f);
    let Some(s) = s else { return Ok(c2d.clone()) };
    let s = basis_of_trimmed(&s).clone();
    let (up, vp) = (s.is_u_periodic(), s.is_v_periodic());
    if !up && !vp {
        return Ok(c2d.clone());
    }
    // FindPeriod: the box of the last edge with a pcurve (as OCCT, whose loop keeps only the last).
    let (mut umin, mut umax, mut vmin, mut vmax) = (0.0, 0.0, 0.0, 0.0);
    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let ee = Edge::from_shape_unchecked(exp.current().clone());
        exp.next();
        let (pc, mut pf, pl, _) = bt::curve_on_surface(&ee, f);
        let Some(pc) = pc else { return Ok(c2d.clone()) };
        let line = matches!(
            occt_geom::adaptor2d::Geom2dAdaptorCurve::with_bounds(&pc, pf, pl)
                .map(|a| a.get_type()),
            Ok(CurveType::Line)
        );
        let nbp = if line { 2.0 } else { 20.0 };
        let step = (pl - pf) / nbp;
        let mut bx = occt_bnd::BndBox2d::new();
        bx.add_pnt(&pc.value(pf)?);
        let mut i = 2.0;
        while i < nbp {
            pf += step;
            bx.add_pnt(&pc.value(pf)?);
            i += 1.0;
        }
        bx.add_pnt(&pc.value(pl)?);
        if let Ok((a, b, cc, d)) = bx.get() {
            umin = a;
            vmin = b;
            umax = cc;
            vmax = d;
        }
    }
    let mut c = (**c2d).clone();
    for dir_u in [true, false] {
        let periodic = if dir_u { up } else { vp };
        if !periodic {
            continue;
        }
        let period = if dir_u { s.u_period()? } else { s.v_period()? };
        let (lo, hi) = if dir_u { (umin, umax) } else { (vmin, vmax) };
        let eps = period * 1e-6;
        let pick = |p: occt_gp::Pnt2d| if dir_u { p.x() } else { p.y() };
        let pf = pick(c.value(fe)?);
        let pl = pick(c.value(le)?);
        let pm = pick(c.value(0.34 * fe + 0.66 * le)?);
        let mut min_c = pf.min(pl).min(pm);
        let mut max_c = pf.max(pl).max(pm);
        let mut du = 0.0;
        if min_c < lo - eps {
            du = (((lo - min_c) / period) as i64 + 1) as f64 * period;
        }
        if min_c > hi + eps {
            du = -((((min_c - hi) / period) as i64 + 1) as f64) * period;
        }
        if du != 0.0 {
            c.translate(&if dir_u {
                Vec2d::new(du, 0.0)
            } else {
                Vec2d::new(0.0, du)
            })?;
            min_c += du;
            max_c += du;
        }
        if max_c > hi + 100.0 * eps {
            let d1 = max_c - hi;
            let d2 = lo - min_c + period;
            if d2 < d1 {
                du = -period;
            }
            if du != 0.0 {
                c.translate(&if dir_u {
                    Vec2d::new(du, 0.0)
                } else {
                    Vec2d::new(0.0, du)
                })?;
            }
        }
    }
    Ok(Arc::new(c))
}

/// `BuildPCurves` of `BRepOffset_Tool.cxx`: projects the edge on the face when it has no pcurve
/// there yet.
pub(crate) fn build_pcurves(e: &Edge, f: &Face) -> Result<()> {
    if bt::curve_on_surface(e, f).0.is_some() {
        return Ok(());
    }
    let (c, a, b) = bt::curve_transformed(e)?;
    let c = c.ok_or(crate::error::Error::Construction(
        "BRepOffset_Tool::BuildPCurves",
    ))?;
    let mut tol2d = 0.0;
    let c2d = AlgoTools2D::make_pcurve_on_face(f, &c, a, b, &mut tol2d, None)?;
    let c2d = put_in_bounds(f, e, &c2d)?;
    Builder.update_edge_pcurve_face(e, Some(c2d), f, bt::tolerance_edge(e))?;
    Ok(())
}

/// `BRepOffset_Tool::PipeInter`: the intersection of two tubes (offsets of edges).
pub fn pipe_inter(f1: &Face, f2: &Face, side: Side) -> Result<(Vec<Shape>, Vec<Shape>)> {
    let s1 = bt::surface_transformed(f1)?;
    let s2 = bt::surface_transformed(f2)?;
    let (Some(s1), Some(s2)) = (s1, s2) else {
        return Ok((vec![], vec![]));
    };
    let mut inter = occt_geomint::IntSS::new();
    inter.perform(&s1, &s2, precision::confusion(), true, true, true)?;
    let mut l1 = Vec::new();
    let mut l2 = Vec::new();
    if !inter.is_done() {
        return Ok((l1, l2));
    }
    let bb = Builder;
    for i in 1..=inter.nb_lines() {
        let ci = inter.line(i)?.clone();
        if to_small(&ci)? {
            continue;
        }
        let e = occt_brepbuilder::MakeEdge::curve(&ci)?.edge()?.clone();
        for (k, face) in [(1, f1), (2, f2)] {
            let has = if k == 1 {
                inter.has_line_on_s1(i)?
            } else {
                inter.has_line_on_s2(i)?
            };
            let line = if k == 1 {
                inter.line_on_s1(i)?
            } else {
                inter.line_on_s2(i)?
            };
            match (has, line) {
                (true, Some(c2)) => {
                    let c2 = put_in_bounds(face, &e, c2)?;
                    bb.update_edge_pcurve_face(&e, Some(c2), face, bt::tolerance_edge(&e))?;
                }
                _ => build_pcurves(&e, face)?,
            }
        }
        let (mut o1, mut o2) = orient_section(&e, f1, f2)?;
        if side == Side::Out {
            o1 = reverse_ori(o1);
            o2 = reverse_ori(o2);
        }
        l1.push(e.as_shape().oriented(o1));
        l2.push(e.as_shape().oriented(o2));
    }
    Ok((l1, l2))
}

/// `BRepOffset_Tool::EdgeVertices`.
pub fn edge_vertices(e: &Edge) -> (Vertex, Vertex) {
    let (v1, v2) = top_exp::vertices(e, false);
    if e.orientation() == Orientation::Reversed {
        (v2, v1)
    } else {
        (v1, v2)
    }
}

/// The point of the edge's curve nearest `p` (`Extrema_ExtPC` on the edge's range).
pub(crate) fn nearest_on_edge(p: &Pnt, e: &Edge) -> Option<Pnt> {
    let (c, loc, f, l) = bt::curve(e);
    let c = c?;
    let (q, back) = if loc.is_identity() {
        (*p, None)
    } else {
        let t = loc.transformation();
        (p.transformed(&t.inverted().ok()?), Some(t))
    };
    let proj = occt_extrema::ProjectPointOnCurve::with_range(&q, &c, f, l).ok()?;
    if proj.nb_points() == 0 {
        return None;
    }
    let r = proj.nearest_point().ok()?;
    Some(match back {
        Some(t) => r.transformed(t),
        None => r,
    })
}
