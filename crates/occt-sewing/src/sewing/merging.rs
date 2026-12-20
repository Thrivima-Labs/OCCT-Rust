//! Merging: pairing the bounds and sections within the tolerance (MergedNearestEdges, FindCandidates,
//! AnalysisNearestEdges, EvaluateDistances, IsMergedClosed) and replacing each group by one same-parameter edge
//! (SameParameterEdge, ComputeToleranceVertex, ReplaceEdge).

use std::sync::Arc;

use occt_bnd::geom_bnd_lib2d;
use occt_bnd::BndBox2d;
use occt_brepbuilder2::brep_lib;
use occt_brepbuilder2::gcpnts::AbscissaPoint;
use occt_brepbuilder2::reshape::ReShape;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::{precision, Pnt, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::{Builder, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Vertex};

use super::cutting::{curve_located, find_nm_vertices, replace_nm_vertices};
use super::{edge, face, find, remove_key, unbind, List, Sewing};
use crate::{Error, Result};

const SHAPE: ShapeEnum = ShapeEnum::Shape;

/// IsClosedByIsos: the two isolines through the ends of the pcurve are closed curves (their ends nearer than
/// their middle).
fn is_closed_by_isos(surf: &HSurface, c2d: &HCurve2d, f2d: f64, l2d: f64, is_u_isos: bool) -> Result<bool> {
    let ps1 = if c2d.is_periodic() { c2d.value(f2d)? } else { c2d.value(f2d.max(c2d.first_parameter()))? };
    let ps2 = if c2d.is_periodic() { c2d.value(l2d)? } else { c2d.value(l2d.min(c2d.last_parameter()))? };
    let (c1, c2) = if is_u_isos {
        (surf.u_iso(ps1.x())?, surf.u_iso(ps2.x())?)
    } else {
        (surf.v_iso(ps1.y())?, surf.v_iso(ps2.y())?)
    };
    let (af1, al1) = (c1.first_parameter(), c1.last_parameter());
    let (af2, al2) = (c2.first_parameter(), c2.last_parameter());
    let p11 = c1.d0(af1)?;
    let p1m = c1.d0((af1 + al1) * 0.5)?;
    let p12 = c1.d0(al1)?;
    let p21 = c2.d0(af2)?;
    let p2m = c2.d0((af2 + al2) * 0.5)?;
    let p22 = c2.d0(al2)?;
    Ok(((p11.0 - p12.0).modulus() < (p11.0 - p1m.0).modulus() - precision::confusion())
        && ((p21.0 - p22.0).modulus() < (p21.0 - p2m.0).modulus() - precision::confusion()))
}

/// IsUClosedSurface / IsVClosedSurface: through trimmed and offset surfaces to the basis, closed in U (V), or
/// closed by the isolines through the edge's pcurve ends (V isos for U closure, as in OCCT). The recursion passes
/// the basis as the surface of the pcurve lookup, as OCCT does.
fn is_closed_surface(surf: &HSurface, e: &Shape, loc: &Location, u: bool) -> Result<bool> {
    let next = match surf.as_ref() {
        Surface::RectangularTrimmed(t) => t.basis_surface().clone(),
        Surface::Offset(o) => o.basis_surface().clone(),
        _ => {
            let mut closed = if u { surf.is_u_closed() } else { surf.is_v_closed() };
            if !closed {
                let (c2d, f2d, l2d, _) = bt::curve_on_surface_sl(&edge(e), Some(surf), loc);
                if let Some(c2d) = c2d {
                    closed = is_closed_by_isos(surf, &c2d, f2d, l2d, !u)?;
                }
            }
            return Ok(closed);
        }
    };
    is_closed_surface(&next, e, loc, u)
}

pub(crate) fn is_u_closed_surface(surf: &Option<HSurface>, e: &Shape, loc: &Location) -> Result<bool> {
    match surf {
        Some(s) => is_closed_surface(s, e, loc, true),
        None => Err(Error::NullObject("BRepBuilderAPI_Sewing::IsUClosedSurface")),
    }
}
pub(crate) fn is_v_closed_surface(surf: &Option<HSurface>, e: &Shape, loc: &Location) -> Result<bool> {
    match surf {
        Some(s) => is_closed_surface(s, e, loc, false),
        None => Err(Error::NullObject("BRepBuilderAPI_Sewing::IsVClosedSurface")),
    }
}

/// ComputeToleranceVertex(V1, V2): the smallest ball holding both tolerance balls.
fn compute_tolerance_vertex2(v1: &Vertex, v2: &Vertex) -> Shape {
    let eps = precision::REAL_EPSILON;
    let ap = [bt::pnt(v1), bt::pnt(v2)];
    let ar = [bt::tolerance_vertex(v1), bt::tolerance_vertex(v2)];
    let (mut m, mut n) = (0usize, 1usize);
    if ar[0] < ar[1] {
        m = 1;
        n = 0;
    }
    let dr = ar[m] - ar[n];
    let vd = Vec3(ap[n].0 - ap[m].0);
    let d = vd.magnitude();
    let b = Builder;
    if d <= dr || d < eps {
        b.make_vertex(&ap[m], ar[m]).into()
    } else {
        let rr = 0.5 * (ar[m] + ar[n] + d);
        let xyzr = (ap[m].0 + ap[n].0 - vd.0 * (dr / d)) * 0.5;
        b.make_vertex(&Pnt(xyzr), rr).into()
    }
}

/// ComputeToleranceVertex(V1, V2, V3): the centroid, with a tolerance reaching every tolerance ball.
fn compute_tolerance_vertex3(v1: &Vertex, v2: &Vertex, v3: &Vertex) -> Shape {
    let vs = [v1, v2, v3];
    let mut ap = [Pnt::default(); 3];
    let mut ar = [0.0; 3];
    let mut xyz = XYZ::new(0., 0., 0.);
    for i in 0..3 {
        ap[i] = bt::pnt(vs[i]);
        ar[i] = bt::tolerance_vertex(vs[i]);
        xyz += ap[i].0;
    }
    let center = Pnt(xyz.divided(3.0));
    let mut dmax = -1.0f64;
    for i in 0..3 {
        let mut di = center.distance(&ap[i]);
        di += ar[i];
        if di > dmax {
            dmax = di;
        }
    }
    Builder.make_vertex(&center, dmax).into()
}

/// GCPnts_AbscissaPoint::Length of a GeomAdaptor_Curve over [f, l].
fn curve_length(c: &Option<HCurve>, f: f64, l: f64) -> Result<f64> {
    let c = c.as_ref().ok_or(Error::NullObject("GeomAdaptor_Curve::Load"))?;
    let ca = GeomAdaptorCurve::new(c)?;
    Ok(AbscissaPoint::length(&ca, f, l, None)?)
}

fn bnd2d_get(b: &BndBox2d) -> Result<(f64, f64, f64, f64)> {
    b.get().map_err(|_| Error::Construction("Bnd_Box2d is void"))
}

/// A pcurve copied (Geom2d_Curve::Copy), as a line trimmed to [f, l] when reversed, then reversed with its range
/// when the section runs backwards.
fn copy_oriented(c: &HCurve2d, f: &mut f64, l: &mut f64, forward: bool) -> Result<Curve2d> {
    let mut cc: Curve2d = (**c).clone();
    if !forward {
        if matches!(cc, Curve2d::Line(_)) {
            cc = Curve2d::Trimmed(occt_geom::geom2d::trimmed::TrimmedCurve2d::new(Arc::new(cc), *f, *l, true, true)?);
        }
        let (f2, l2) = (*f, *l);
        *f = cc.reversed_parameter(l2);
        *l = cc.reversed_parameter(f2);
        cc.reverse();
    }
    Ok(cc)
}

/// ReplaceEdge(oldEdge, newShape, reshape): records the replacement of the (reshaped) old edge by the (reshaped)
/// new edge or wire, and of the old end vertices by the new ones (keeping the INTERNAL vertices on the new edge).
pub(crate) fn replace_edge(old_edge: &Shape, new_shape: &Shape, rs: &mut ReShape) -> Result<()> {
    let old_shape = rs.apply(old_edge, SHAPE)?;
    let new_shape = rs.apply(new_shape, SHAPE)?;
    if old_shape.is_same(&new_shape) || rs.is_recorded(&new_shape) {
        return Ok(());
    }
    rs.replace(&old_shape, &new_shape);
    let (v1old, v2old) = top_exp::vertices(&edge(&old_shape), false);
    let (v1old, v2old): (Shape, Shape) = (v1old.into(), v2old.into());
    let orold = old_shape.orientation();
    let mut ornew = orold;
    let mut v1new = Shape::default();
    let mut v2new = Shape::default();
    if new_shape.shape_type() == ShapeEnum::Edge {
        let en = edge(&new_shape);
        let (a, b) = top_exp::vertices(&en, false);
        v1new = a.into();
        v2new = b.into();
        ornew = en.orientation();
        replace_nm_vertices(&en, &v1new, &v2new, rs)?;
    } else if new_shape.shape_type() == ShapeEnum::Wire {
        for ed in Explorer::find(&new_shape, ShapeEnum::Edge) {
            ornew = ed.orientation();
            let (a1, a2) = top_exp::vertices(&edge(&ed), false);
            let (a1, a2): (Shape, Shape) = (a1.into(), a2.into());
            replace_nm_vertices(&edge(&ed), &a1, &a2, rs)?;
            if v1new.is_null() {
                v1new = a1;
            }
            v2new = a2;
        }
    }
    v1new.set_orientation(v1old.orientation());
    v2new.set_orientation(v2old.orientation());
    if v1old.is_same(&v2old) && !v1old.is_same(&v1new) && !rs.is_recorded(&v1new) {
        rs.replace(&v1old, &v1new);
        return Ok(());
    }
    if orold == ornew {
        if !v1old.is_same(&v1new) && !v1old.is_same(&v2new) && !rs.is_recorded(&v1new) {
            rs.replace(&v1old, &v1new);
        }
        if !v2old.is_same(&v2new) && !v2old.is_same(&v1new) && !rs.is_recorded(&v2new) {
            rs.replace(&v2old, &v2new);
        }
    } else {
        v1new.set_orientation(v2old.orientation());
        v2new.set_orientation(v1old.orientation());
        if !v1old.is_same(&v2new) && !v1old.is_same(&v1new) && !rs.is_recorded(&v2new) {
            rs.replace(&v1old, &v2new);
        }
        if !v2old.is_same(&v2new) && !v2old.is_same(&v1new) && !rs.is_recorded(&v1new) {
            rs.replace(&v2old, &v1new);
        }
    }
    Ok(())
}

impl Sewing {
    fn bnd_of(&self, s: &Shape) -> Shape {
        match self.section_bound.seek(s) {
            Some(b) => b.clone(),
            None => s.clone(),
        }
    }

    /// SameRange: GeomLib::SameRange with PConfusion; null when it throws.
    fn same_range_2d(&mut self, c: &HCurve2d, f: f64, l: f64, rf: f64, rl: f64) -> Option<HCurve2d> {
        match occt_approx2::geomlib::same_range(precision::p_confusion(), c, f, l, rf, rl) {
            Ok(r) => r,
            Err(e) => {
                self.swallow(e.into());
                None
            }
        }
    }

    /// SameParameterEdge(edge, seqEdges, seqForward, mapMerged, locReShape): the edge merged with the candidate
    /// sections in turn (only the first in manifold mode); `loc` None stands for myReShape itself.
    pub(crate) fn same_parameter_edge_seq(
        &mut self,
        edge_s: &Shape,
        seq_edges: &[Shape],
        seq_forward: &[bool],
        map_merged: &mut MapOfShape,
        mut loc: Option<&mut ReShape>,
    ) -> Result<Shape> {
        let mut edge1 = self.reshape.apply(edge_s, SHAPE)?;
        let tmp = match loc.as_deref_mut() {
            Some(r) => r.apply(&edge1, SHAPE)?,
            None => self.reshape.apply(&edge1, SHAPE)?,
        };
        if loc.is_some() {
            edge1 = tmp;
        }
        let mut is_done = false;
        let mut list_faces1: List = Vec::new();
        let mut merged_faces = MapOfShape::new();
        if self.sewing {
            let bnd1 = self.bnd_of(edge_s);
            if let Some(l) = self.bound_faces.seek(&bnd1) {
                for f in l {
                    if merged_faces.add(f) {
                        list_faces1.push(f.clone());
                    }
                }
            }
        } else {
            let (a, b) = top_exp::vertices(&edge(&edge1), false);
            let (mut v1, mut v2): (Shape, Shape) = (a.into(), b.into());
            if let Some(n) = self.vertex_node.seek(&v1) {
                v1 = n.clone();
            }
            if let Some(n) = self.vertex_node.seek(&v2) {
                v2 = n.clone();
            }
            let mut ne = edge1.clone();
            ne.empty_copy();
            let an = ne.oriented(Orientation::Forward);
            Builder.add(&an, &v1.oriented(Orientation::Forward))?;
            Builder.add(&an, &v2.oriented(Orientation::Reversed))?;
            edge1 = ne;
        }
        let mut is_forward = true;
        for i in 0..seq_edges.len() {
            let oedge2 = &seq_edges[i];
            if self.sewing {
                let mut edge2 = self.reshape.apply(oedge2, SHAPE)?;
                let tmp = match loc.as_deref_mut() {
                    Some(r) => r.apply(&edge2, SHAPE)?,
                    None => self.reshape.apply(&edge2, SHAPE)?,
                };
                if loc.is_some() {
                    edge2 = tmp;
                }
                let mut orientation = *seq_forward.get(i).ok_or(Error::OutOfRange("NCollection_Sequence::Value"))?;
                if !is_forward {
                    orientation = !orientation;
                }
                let bnd2 = self.bnd_of(oedge2);
                let Some(list_faces2) = self.bound_faces.seek(&bnd2).cloned() else { continue };
                let mut which_sec = 1;
                let ne = self.same_parameter_edge(
                    &edge(&edge1),
                    &edge(&edge2),
                    &list_faces1,
                    &list_faces2,
                    orientation,
                    &mut which_sec,
                    true,
                )?;
                if ne.is_null() {
                    continue;
                }
                for f in &list_faces2 {
                    if merged_faces.add(f) {
                        list_faces1.push(f.clone());
                    }
                }
                if !orientation && which_sec != 1 {
                    is_forward = !is_forward;
                }
                edge1 = ne.into();
            }
            map_merged.add(oedge2);
            is_done = true;
            if !self.nonmanifold {
                break;
            }
        }
        if is_done {
            edge1.set_orientation(if is_forward { Orientation::Forward } else { Orientation::Reversed });
        } else {
            edge1 = Shape::default();
        }
        Ok(edge1)
    }

    /// SameParameterEdge(edgeFirst, edgeLast, listFacesFirst, listFacesLast, secForward, whichSec, firstCall): a
    /// new edge on the 3D curve of the longer edge (on the first call) carrying the pcurves of both, made
    /// same-parameter; when that fails or the tolerance reached is above the sewing tolerance, the other way
    /// round is tried. Null for floating edges, for edges whose vertices cross, and above MaxTolerance.
    pub(crate) fn same_parameter_edge(
        &mut self,
        edge_first: &Edge,
        edge_last: &Edge,
        list_first: &[Shape],
        list_last: &[Shape],
        sec_forward: bool,
        which_sec: &mut i32,
        first_call: bool,
    ) -> Result<Edge> {
        if list_first.is_empty() || list_last.is_empty() {
            return Ok(Edge::default());
        }
        let (edge1, edge2);
        if first_call {
            let (c1, f, l) = bt::curve_transformed(edge_first)?;
            let len1 = curve_length(&c1, f, l)?;
            let (c2, f, l) = bt::curve_transformed(edge_last)?;
            let len2 = curve_length(&c2, f, l)?;
            if len1 < len2 {
                edge1 = edge_last.clone();
                edge2 = edge_first.clone();
                *which_sec = 2;
            } else {
                edge1 = edge_first.clone();
                edge2 = edge_last.clone();
                *which_sec = 1;
            }
        } else if *which_sec == 1 {
            edge1 = edge_last.clone();
            edge2 = edge_first.clone();
            *which_sec = 2;
        } else {
            edge1 = edge_first.clone();
            edge2 = edge_last.clone();
            *which_sec = 1;
        }

        let (mut first, mut last) = bt::range(&edge1);
        let b = Builder;
        let mut nm: Vec<Shape> = Vec::new();
        let mut nm_pars: Vec<f64> = Vec::new();
        find_nm_vertices(&edge1, &mut nm, &mut nm_pars)?;
        find_nm_vertices(&edge2, &mut nm, &mut nm_pars)?;

        let mut new_edge = b.make_edge_empty();
        new_edge.set_orientation(edge1.orientation());
        let (c3d0, loc3d, first3d, last3d) = bt::curve(&edge1);
        let c3d = match c3d0 {
            Some(c) if !loc3d.is_identity() => Some(Arc::new(c.transformed(loc3d.transformation())?)),
            c => c,
        };
        b.update_edge_curve(&new_edge, c3d.clone(), &Location::default(), bt::tolerance_edge(&edge1))?;
        b.range(&new_edge, first, last, false)?;
        b.same_range(&new_edge, false)?;
        b.same_parameter(&new_edge, false)?;
        {
            let (v11, v12) = top_exp::vertices(&edge1, false);
            let (v21, v22) = top_exp::vertices(&edge2, false);
            let closed1 = v11.is_same(&v12);
            let closed2 = v21.is_same(&v22);
            if !closed1 && !closed2 {
                if sec_forward {
                    if v11.is_same(&v22) || v12.is_same(&v21) {
                        return Ok(Edge::default());
                    }
                } else if v11.is_same(&v21) || v12.is_same(&v22) {
                    return Ok(Edge::default());
                }
            }
            let (v1new, v2new): (Shape, Shape);
            if closed1 || closed2 {
                let v = if closed1 && closed2 {
                    compute_tolerance_vertex2(&v11, &v21)
                } else if closed1 {
                    compute_tolerance_vertex3(&v22, &v21, &v11)
                } else {
                    compute_tolerance_vertex3(&v11, &v12, &v21)
                };
                v1new = v.clone();
                v2new = v;
            } else {
                let is_old_first = if sec_forward { v11.is_same(&v21) } else { v11.is_same(&v22) };
                let is_old_last = if sec_forward { v12.is_same(&v22) } else { v12.is_same(&v21) };
                let mut a = Shape::default();
                let mut c = Shape::default();
                if sec_forward {
                    if !is_old_first {
                        a = compute_tolerance_vertex2(&v11, &v21);
                    }
                    if !is_old_last {
                        c = compute_tolerance_vertex2(&v12, &v22);
                    }
                } else {
                    if !is_old_first {
                        a = compute_tolerance_vertex2(&v11, &v22);
                    }
                    if !is_old_last {
                        c = compute_tolerance_vertex2(&v12, &v21);
                    }
                }
                if is_old_first {
                    a = v11.clone().into();
                }
                if is_old_last {
                    c = v12.clone().into();
                }
                v1new = a;
                v2new = c;
            }
            let an = new_edge.oriented(Orientation::Forward);
            b.add(&an, &v1new.oriented(Orientation::Forward))?;
            b.add(&an, &v2new.oriented(Orientation::Reversed))?;
            for v in &nm {
                b.add(&an, v)?;
            }
        }

        let mut loc2 = Location::default();
        let mut surf2: Option<HSurface> = None;
        let faces2 = if *which_sec == 1 { list_last } else { list_first };
        let faces1 = if *which_sec == 1 { list_first } else { list_last };
        let mut is_res_edge = false;
        for f2s in faces2 {
            let mut c2d21: Option<HCurve2d> = None;
            let fac2 = face(f2s);
            let (s2, l2) = bt::surface(&fac2);
            surf2 = s2;
            loc2 = l2;
            let is_seam2 = (is_u_closed_surface(&surf2, &edge2, &loc2)? || is_v_closed_surface(&surf2, &edge2, &loc2)?)
                && bt::is_closed_on_face(&edge2, &fac2);
            if is_seam2 {
                if !self.nonmanifold {
                    return Ok(Edge::default());
                }
                c2d21 = bt::curve_on_surface(&edge2.reversed(), &fac2).0;
            }
            // firstOld / lastOld are shared by the two pcurves: the second one sees the range the first one's
            // reversal left (as in OCCT).
            let (c2d2_0, mut first_old, mut last_old, _) = bt::curve_on_surface(&edge2, &fac2);
            if c2d2_0.is_none() && c2d21.is_none() {
                continue;
            }
            if let Some(c) = c2d21.take() {
                let cc = copy_oriented(&c, &mut first_old, &mut last_old, sec_forward)?;
                c2d21 = self.same_range_2d(&Arc::new(cc), first_old, last_old, first, last);
            }
            // A pcurve missing here (but not on the reversed seam side) is dereferenced by OCCT.
            let c2d2_0 = c2d2_0.ok_or(Error::NullObject("BRepBuilderAPI_Sewing::SameParameterEdge: pcurve"))?;
            let cc = copy_oriented(&c2d2_0, &mut first_old, &mut last_old, sec_forward)?;
            let Some(c2d2) = self.same_range_2d(&Arc::new(cc), first_old, last_old, first, last) else { continue };

            let mut is_seam = false;
            let mut i1 = 0;
            while i1 < faces1.len() && !is_seam {
                let fac1 = face(&faces1[i1]);
                i1 += 1;
                let (surf1, loc1) = bt::surface(&fac1);
                let is_seam1 = (is_u_closed_surface(&surf1, &edge1, &loc1)?
                    || is_v_closed_surface(&surf1, &edge1, &loc1)?)
                    && bt::is_closed_on_face(&edge1, &fac1);
                let (c2d1, _, _, _) = bt::curve_on_surface(&edge1, &fac1);
                let mut c2d11 = None;
                let mut ori = edge1.orientation();
                if fac1.orientation() == Orientation::Reversed {
                    ori = ori.reverse();
                }
                if is_seam1 {
                    if !self.nonmanifold {
                        return Ok(Edge::default());
                    }
                    c2d11 = bt::curve_on_surface(&edge1.reversed(), &fac1).0;
                    if ori == Orientation::Forward {
                        b.update_edge_pcurves_face(&new_edge, c2d1.clone(), c2d11.clone(), &fac1, 0.)?;
                    } else {
                        b.update_edge_pcurves_face(&new_edge, c2d11.clone(), c2d1.clone(), &fac1, 0.)?;
                    }
                } else {
                    b.update_edge_pcurve_face(&new_edge, c2d1.clone(), &fac1, 0.)?;
                }
                if c2d1.is_none() && c2d11.is_none() {
                    continue;
                }
                let same_surf = match (&surf2, &surf1) {
                    (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                    (None, None) => true,
                    _ => false,
                };
                if same_surf && loc2 == loc1 {
                    let uclosed = is_u_closed_surface(&surf2, &edge2, &loc2)?;
                    let vclosed = is_v_closed_surface(&surf2, &edge2, &loc2)?;
                    if uclosed || vclosed {
                        let c1 = c2d1.as_ref().ok_or(Error::NullObject("BRepBuilderAPI_Sewing::SameParameterEdge"))?;
                        let pf = c1.first_parameter();
                        let p1n = c1.value(first.max(pf))?;
                        let p21n = c2d2.value(first.max(c2d2.first_parameter()))?;
                        let p22n = c2d2.value(last.min(c2d2.last_parameter()))?;
                        let dist = p1n.distance(&p21n).min(p1n.distance(&p22n));
                        let (u1, u2, v1, v2) = surf2.as_ref().expect("surface").bounds();
                        is_seam = (uclosed && dist > 0.75 * (u2 - u1).abs()) || (vclosed && dist > 0.75 * (v2 - v1).abs());
                        if !is_seam && bt::is_closed_on_face(&new_edge, &fac1) {
                            continue;
                        }
                    }
                }
                is_res_edge = true;
                let conf = precision::confusion();
                if is_seam {
                    if ori == Orientation::Forward {
                        b.update_edge_pcurves(&new_edge, c2d1.clone(), Some(c2d2.clone()), surf2.as_ref(), &loc2, conf)?;
                    } else {
                        b.update_edge_pcurves(&new_edge, Some(c2d2.clone()), c2d1.clone(), surf2.as_ref(), &loc2, conf)?;
                    }
                } else if is_seam2 {
                    let mut init_ori = edge2.orientation();
                    if fac2.orientation() == Orientation::Reversed {
                        init_ori = init_ori.reverse();
                    }
                    if !sec_forward {
                        init_ori = init_ori.reverse();
                    }
                    if init_ori == Orientation::Forward {
                        b.update_edge_pcurves(&new_edge, Some(c2d2.clone()), c2d21.clone(), surf2.as_ref(), &loc2, conf)?;
                    } else {
                        b.update_edge_pcurves(&new_edge, c2d21.clone(), Some(c2d2.clone()), surf2.as_ref(), &loc2, conf)?;
                    }
                } else {
                    b.update_edge_pcurve(&new_edge, Some(c2d2.clone()), surf2.as_ref(), &loc2, conf)?;
                }
            }
        }

        let mut tol_reached = precision::infinite();
        let mut is_same_par = false;
        if is_res_edge {
            // BRepBuilderAPI_Sewing::SameParameter: BRepLib::SameParameter(edge) in its own try/catch.
            if let Err(e) = brep_lib::same_parameter_edge(&new_edge, 1.0e-5) {
                self.swallow(e.into());
            }
        }
        if bt::same_parameter(&new_edge) {
            is_same_par = true;
            tol_reached = bt::tolerance_edge(&new_edge);
        }

        if first_call && (!is_res_edge || !is_same_par || tol_reached > self.tolerance) {
            let mut which_secn = *which_sec;
            let mut second_ok = false;
            let s_edge =
                self.same_parameter_edge(edge_first, edge_last, list_first, list_last, sec_forward, &mut which_secn, false)?;
            if !s_edge.is_null() {
                let tol2 = bt::tolerance_edge(&s_edge);
                second_ok = bt::same_parameter(&s_edge) && tol2 < tol_reached;
                if second_ok {
                    new_edge = s_edge;
                    *which_sec = which_secn;
                    tol_reached = tol2;
                }
            }
            if !second_ok && !new_edge.is_null() {
                let c = c3d.as_ref().ok_or(Error::NullObject("GeomAdaptor_Curve::Load"))?;
                let c3d_adapt = GeomAdaptorCurve::new(c)?;
                const NBP: i32 = 23;
                let mut delta_t = (last3d - first3d) / (NBP - 1) as f64;
                let mut c3dpnt = Vec::with_capacity(NBP as usize);
                for i in 1..=NBP {
                    c3dpnt.push(c3d_adapt.value(first3d + (i - 1) as f64 * delta_t)?);
                }
                let mut max_tol = -1.0f64;
                let mut j = 1;
                // Only the last pcurve's distance counts (as in OCCT).
                while let Some((c2d2, s, l, f, la)) = bt::curve_on_surface_index(&new_edge, j) {
                    surf2 = s;
                    loc2 = l;
                    first = f;
                    last = la;
                    let Some(c2d2) = c2d2 else { break };
                    let surf = surf2.as_ref().ok_or(Error::NullObject("Geom_Surface"))?;
                    let a_s: HSurface =
                        if !loc2.is_identity() { Arc::new(surf.transformed(loc2.transformation())?) } else { surf.clone() };
                    let mut dist2 = 0.0f64;
                    delta_t = (last - first) / (NBP - 1) as f64;
                    for i in 1..=NBP {
                        let p2d = c2d2.value(first + (i - 1) as f64 * delta_t)?;
                        let p2 = a_s.d0(p2d.x(), p2d.y())?;
                        let dist = p2.square_distance(&c3dpnt[(i - 1) as usize]);
                        if dist > dist2 {
                            dist2 = dist;
                        }
                    }
                    max_tol = (dist2.sqrt() * (1. + 1e-7)).max(precision::confusion());
                    j += 1;
                }
                if max_tol >= 0. && max_tol < tol_reached {
                    if tol_reached > self.max_tolerance {
                        // Set directly, overwriting a too large tolerance (no Modified flag, as in OCCT).
                        new_edge.tshape().expect("edge").edge_data_mut().expect("BRep_TEdge").tolerance = max_tol;
                    } else {
                        b.update_edge_tol(&new_edge, max_tol)?;
                    }
                }
                b.same_parameter(&new_edge, true)?;
            }
        }
        let _ = (first, last, surf2, loc2);
        if bt::tolerance_edge(&new_edge) > self.max_tolerance {
            new_edge = Edge::default();
        }
        Ok(new_edge)
    }

    /// EvaluateDistances: the distance from the reference section (indRef) to each following one (the larger
    /// of the point-to-point distances over 8 points, forward or reversed, or of the projections when the points
    /// do not lie along the reference), their mutual orientation, length and minimal distance.
    pub(crate) fn evaluate_distances(
        &mut self,
        seq: &[Shape],
        sec_forward: &mut [bool],
        tab_dst: &mut [f64],
        arr_len: &mut [f64],
        tab_min_dist: &mut [f64],
        ind_ref: usize,
    ) -> Result<()> {
        sec_forward.iter_mut().for_each(|x| *x = true);
        tab_dst.iter_mut().for_each(|x| *x = -1.0);
        arr_len.iter_mut().for_each(|x| *x = 0.);
        tab_min_dist.iter_mut().for_each(|x| *x = precision::infinite());
        const NPT: usize = 8;
        let mut pts_ref = [Pnt::default(); NPT];
        let mut pts_sec = [Pnt::default(); NPT];
        let mut c3d_ref: Option<HCurve> = None;
        let (mut first_ref, mut last_ref) = (0., 0.);
        for i in ind_ref..=seq.len() {
            let sec = edge(&seq[i - 1]);
            let (c3d, first, last) = curve_located(&sec)?;
            let Some(c3d) = c3d else { continue };
            if i == ind_ref {
                c3d_ref = Some(c3d.clone());
                first_ref = first;
                last_ref = last;
            }
            let mut dist;
            let mut dist_for = -1.0f64;
            let mut dist_rev = -1.0f64;
            let mut min_dist = precision::infinite();
            let delta_t = (last - first) / (NPT - 1) as f64;
            let mut len_sec2 = 0.;
            let mut nb_found = 0;
            for j in 1..=NPT {
                let t = if j == 1 {
                    first
                } else if j == NPT {
                    last
                } else {
                    first + (j - 1) as f64 * delta_t
                };
                let pt = c3d.d0(t)?;
                if i == ind_ref {
                    pts_ref[j - 1] = pt;
                    if j > 1 {
                        len_sec2 += pt.square_distance(&pts_ref[j - 2]);
                    }
                } else {
                    pts_sec[j - 1] = pt;
                    if j > 1 {
                        len_sec2 += pt.square_distance(&pts_sec[j - 2]);
                    }
                    dist = pt.distance(&pts_ref[j - 1]);
                    if min_dist > dist {
                        min_dist = dist;
                    }
                    if dist_for < dist {
                        dist_for = dist;
                    }
                    dist = pt.distance(&pts_ref[NPT - j]);
                    if min_dist > dist {
                        min_dist = dist;
                    }
                    if dist_rev < dist {
                        dist_rev = dist;
                    }
                    let p11 = pts_ref[0];
                    let p12 = pts_ref[NPT - 1];
                    let v1 = Vec3(p11.0 - pt.0);
                    let v2 = Vec3(p12.0 - pt.0);
                    let vref = Vec3(p12.0 - p11.0);
                    if (vref.dot(&v1)) * (vref.dot(&v2)) < 0. {
                        nb_found += 1;
                    }
                }
            }
            arr_len[i - 1] = len_sec2.sqrt();
            let is_forward = dist_for < dist_rev;
            sec_forward[i - 1] = is_forward;
            dist = if is_forward { dist_for } else { dist_rev };
            if i == ind_ref || (dist < self.tolerance && nb_found as f64 >= NPT as f64 * 0.5) {
                tab_dst[i - 1] = dist;
                tab_min_dist[i - 1] = min_dist;
            } else {
                nb_found = 0;
                min_dist = precision::infinite();
                dist = -1.;
                let mut arr_proj = vec![Pnt::default(); NPT];
                let mut arr_dist = vec![0.0; NPT];
                let mut arr_para = vec![0.0; NPT];
                if arr_len[ind_ref - 1] >= arr_len[i - 1] {
                    let cr = c3d_ref.clone().ok_or(Error::NullObject("GeomAdaptor_Curve::Load"))?;
                    self.project_points_on_curve(&pts_sec, &cr, first_ref, last_ref, &mut arr_dist, &mut arr_para, &mut arr_proj, false)?;
                } else {
                    self.project_points_on_curve(&pts_ref, &c3d, first, last, &mut arr_dist, &mut arr_para, &mut arr_proj, false)?;
                }
                for j in 0..NPT {
                    if arr_dist[j] < 0. {
                        continue;
                    }
                    if dist < arr_dist[j] {
                        dist = arr_dist[j];
                    }
                    if min_dist > arr_dist[j] {
                        min_dist = arr_dist[j];
                    }
                    nb_found += 1;
                }
                if nb_found > 1 {
                    tab_dst[i - 1] = dist;
                    tab_min_dist[i - 1] = min_dist;
                }
            }
        }
        Ok(())
    }

    /// IsMergedClosed: two edges of one face on a closed surface may merge (across the seam) when they overlap
    /// along the seam direction and are nearer the other way round the period.
    pub(crate) fn is_merged_closed(&self, e1: &Edge, e2: &Edge, fc: &Face) -> Result<bool> {
        let (surf, loc) = bt::surface(fc);
        let u_closed = is_u_closed_surface(&surf, e1, &loc)?;
        let v_closed = is_v_closed_surface(&surf, e1, &loc)?;
        if !u_closed && !v_closed {
            return Ok(false);
        }
        let (c2d1, f1, l1, _) = bt::curve_on_surface(e1, fc);
        let (c2d2, f2, l2, _) = bt::curve_on_surface(e2, fc);
        let (Some(c2d1), Some(c2d2)) = (c2d1, c2d2) else { return Ok(false) };
        let mut b1 = BndBox2d::default();
        let mut b2 = BndBox2d::default();
        let a1 = Geom2dAdaptorCurve::new(&c2d1)?;
        let a2 = Geom2dAdaptorCurve::new(&c2d2)?;
        geom_bnd_lib2d::add_curve2d_range(&a1, f1, l1, precision::p_confusion(), &mut b1)?;
        geom_bnd_lib2d::add_curve2d_range(&a2, f2, l2, precision::p_confusion(), &mut b2)?;
        let (c1umin, c1vmin, c1umax, c1vmax) = bnd2d_get(&b1)?;
        let (c2umin, c2vmin, c2umax, c2vmax) = bnd2d_get(&b2)?;
        let (du, dv) = (c1umax - c1umin, c1vmax - c1vmin);
        let is_u_long_c1 = dv <= du;
        let is_v_long_c1 = du <= dv;
        let (du, dv) = (c2umax - c2umin, c2vmax - c2vmin);
        let is_u_long_c2 = dv <= du;
        let is_v_long_c2 = du <= dv;
        let (su_min, su_max, sv_min, sv_max) = surf.as_ref().expect("surface").bounds();
        if u_closed && is_v_long_c1 && is_v_long_c2 {
            let dist = (c2vmin - c1vmax).max(c1vmin - c2vmax);
            if dist < 0.0 {
                let dist_inner = (c2umin - c1umax).max(c1umin - c2umax);
                let dist_outer = (su_max - su_min) - (c2umax - c1umin).max(c1umax - c2umin);
                if dist_outer <= dist_inner {
                    return Ok(true);
                }
            }
        }
        if v_closed && is_u_long_c1 && is_u_long_c2 {
            let dist = (c2umin - c1umax).max(c1umin - c2umax);
            if dist < 0.0 {
                let dist_inner = (c2vmin - c1vmax).max(c1vmin - c2vmax);
                let dist_outer = (sv_max - sv_min) - (c2vmax - c1vmin).max(c1vmax - c2vmin);
                if dist_outer <= dist_inner {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// AnalysisNearestEdges: removes from the candidates the work edge (the first), the edges sharing a face with
    /// it (unless mergeable across a seam), and, with evalDist, those nearer to another edge of the work face.
    pub(crate) fn analysis_nearest_edges(
        &mut self,
        seq: &[Shape],
        cand: &mut Vec<usize>,
        oris: &mut Vec<bool>,
        eval_dist: bool,
    ) -> Result<()> {
        let work_index = cand[0];
        let workedge = seq[work_index - 1].clone();
        let bnd = self.bnd_of(&workedge);
        let workfaces: List = self.bound_faces.seek(&bnd).cloned().unwrap_or_default();
        if workfaces.is_empty() {
            return Ok(());
        }
        let mut map_faces = MapOfShape::new();
        for f in &workfaces {
            map_faces.add(f);
        }
        let mut not_cand: Vec<usize> = vec![work_index];
        let mut i = 0;
        while i < cand.len() {
            let index = cand[i];
            let mut is_remove = false;
            if index == work_index {
                cand.remove(i);
                oris.remove(i);
                is_remove = true;
            }
            if !is_remove {
                let bnd2 = self.bnd_of(&seq[index - 1]);
                if let Some(listfaces) = self.bound_faces.seek(&bnd2).cloned() {
                    let mut is_merged = true;
                    let mut k = 0;
                    while k < listfaces.len() && is_merged {
                        let f = &listfaces[k];
                        k += 1;
                        if map_faces.contains(f) {
                            let (surf, loc) = bt::surface(&face(f));
                            is_merged = (is_u_closed_surface(&surf, &bnd2, &loc)? || is_v_closed_surface(&surf, &bnd2, &loc)?)
                                && self.is_merged_closed(&edge(&seq[index - 1]), &edge(&workedge), &face(f))?;
                        }
                    }
                    if !is_merged {
                        not_cand.push(index);
                        cand.remove(i);
                        oris.remove(i);
                        is_remove = true;
                    }
                } else {
                    cand.remove(i);
                    oris.remove(i);
                    is_remove = true;
                }
            }
            if !is_remove {
                i += 1;
            }
        }
        if cand.is_empty() || not_cand.len() == 1 || !eval_dist {
            return Ok(());
        }
        // TotTabDist(1, n) is read uninitialised in OCCT only for an n already in MapIndex (no effect): zeros here.
        let mut tot_tab_dist = vec![0.0f64; cand.len() + 1];
        let mut map_index: Vec<usize> = Vec::new();
        for k in 1..=not_cand.len() {
            let index1 = not_cand[k - 1];
            let mut tmp: Vec<Shape> = vec![seq[index1 - 1].clone()];
            for &kk in cand.iter() {
                tmp.push(seq[kk - 1].clone());
            }
            let leng = tmp.len();
            let mut tab_forward = vec![false; leng];
            let mut tab_dist = vec![-1.0; leng];
            let mut arr_len = vec![0.0; leng];
            let mut tab_min = vec![0.0; leng];
            self.evaluate_distances(&tmp, &mut tab_forward, &mut tab_dist, &mut arr_len, &mut tab_min, 1)?;
            // 1-based n: tabDist(n + 1) is tab_dist[n], tabDist(n) is tab_dist[n - 1].
            if k == 1 {
                for n in 1..leng {
                    if tab_dist[n] == -1. || tab_dist[n] > self.tolerance {
                        if !map_index.contains(&n) {
                            map_index.push(n);
                        }
                        continue;
                    }
                    tot_tab_dist[n] = tab_dist[n];
                }
            } else {
                for n in 1..leng {
                    if tab_dist[n - 1] == -1. || tab_dist[n - 1] > self.tolerance {
                        continue;
                    }
                    if tab_dist[n] < tot_tab_dist[n] && !map_index.contains(&n) {
                        map_index.push(n);
                    }
                }
            }
        }
        let mut i2 = cand.len();
        while i2 >= 1 {
            if map_index.contains(&i2) {
                cand.remove(i2 - 1);
                oris.remove(i2 - 1);
            }
            i2 -= 1;
        }
        Ok(())
    }

    /// FindCandidates: the sections within the tolerance of the last reference (nearest first); in manifold mode,
    /// the best candidate is the one whose own best candidate is the reference (or another reference of the
    /// chain); in non-manifold mode, AnalysisNearestEdges picks the candidates.
    pub(crate) fn find_candidates(
        &mut self,
        seq_sections: &[Shape],
        map_reference: &mut Vec<usize>,
        seq_candidates: &mut Vec<usize>,
        seq_orientations: &mut Vec<bool>,
    ) -> Result<bool> {
        let nb_sections = seq_sections.len();
        if nb_sections <= 1 {
            return Ok(false);
        }
        let ind_reference = *map_reference.last().expect("a reference");
        let mut faces1 = MapOfShape::new();
        let edge1 = seq_sections[ind_reference - 1].clone();
        if let Some(l) = self.bound_faces.seek(&self.bnd_of(&edge1)) {
            for f in l {
                faces1.add(f);
            }
        }
        let mut sections_new: Vec<Shape> = Vec::new();
        let mut candidates_new: Vec<usize> = Vec::new();
        for i in 1..=nb_sections {
            if i == ind_reference {
                sections_new.insert(0, edge1.clone());
                candidates_new.insert(0, i);
            } else {
                sections_new.push(seq_sections[i - 1].clone());
                candidates_new.push(i);
            }
        }
        let n_new = sections_new.len();
        let mut arr_forward = vec![false; n_new];
        let mut arr_distance = vec![0.0; n_new];
        let mut arr_len = vec![0.0; n_new];
        let mut arr_min_dist = vec![0.0; n_new];
        self.evaluate_distances(&sections_new, &mut arr_forward, &mut arr_distance, &mut arr_len, &mut arr_min_dist, 1)?;
        for i in 2..=n_new {
            let max_dist = arr_distance[i - 1];
            if max_dist >= 0.0 && max_dist <= self.tolerance && arr_len[i - 1] > self.min_tolerance {
                let mut ins = false;
                let ori = arr_forward[i - 1];
                let mut j = 0;
                while j < seq_candidates.len() && !ins {
                    let cj = seq_candidates[j];
                    let delta = arr_distance[i - 1] - arr_distance[cj - 1];
                    if delta < precision::confusion()
                        && (delta.abs() > precision::REAL_SMALL || arr_min_dist[i - 1] < arr_min_dist[cj - 1])
                    {
                        seq_candidates.insert(j, i);
                        seq_orientations.insert(j, ori);
                        ins = true;
                    }
                    j += 1;
                }
                if !ins {
                    seq_candidates.push(i);
                    seq_orientations.push(ori);
                }
            }
        }
        let mut nb_candidates = seq_candidates.len();
        if nb_candidates == 0 {
            return Ok(false);
        }
        for c in seq_candidates.iter_mut() {
            *c = candidates_new[*c - 1];
        }
        if self.nonmanifold && nb_candidates > 1 {
            let mut new_cand: Vec<usize> = Vec::new();
            let mut new_oris: Vec<bool> = Vec::new();
            seq_candidates.insert(0, 1);
            seq_orientations.insert(0, true);
            let mut k = 1;
            while k <= seq_sections.len() && seq_candidates.len() > 1 {
                self.analysis_nearest_edges(seq_sections, seq_candidates, seq_orientations, k == 1)?;
                if k == 1 && seq_candidates.is_empty() {
                    return Ok(false);
                }
                if !seq_candidates.is_empty() {
                    new_cand.push(seq_candidates[0]);
                    new_oris.push(*seq_orientations.first().ok_or(Error::OutOfRange("NCollection_Sequence::First"))?);
                }
                k += 1;
            }
            seq_candidates.splice(0..0, new_cand);
            seq_orientations.splice(0..0, new_oris);
            return Ok(true);
        }
        while nb_candidates > 0 {
            let ind_candidate = seq_candidates[0];
            if map_reference.contains(&ind_candidate) {
                break;
            }
            map_reference.push(ind_candidate);
            let mut cand1: Vec<usize> = Vec::new();
            let mut oris1: Vec<bool> = Vec::new();
            let mut is_found = self.find_candidates(seq_sections, map_reference, &mut cand1, &mut oris1)?;
            map_reference.pop();
            if is_found {
                is_found = !cand1.is_empty();
            }
            if is_found {
                let ind_candidate1 = cand1[0];
                if ind_candidate1 == ind_reference {
                    break;
                }
                if map_reference.contains(&ind_candidate1) {
                    // As in OCCT, nothing is prepended to the orientations (they fall out of step).
                    seq_candidates.insert(0, ind_candidate1);
                    nb_candidates += 1;
                    break;
                }
                is_found = false;
            }
            if !is_found {
                seq_candidates.remove(0);
                if seq_orientations.is_empty() {
                    return Err(Error::OutOfRange("NCollection_Sequence::Remove"));
                }
                seq_orientations.remove(0);
                nb_candidates -= 1;
            }
        }
        if nb_candidates > 0 {
            let edge2 = seq_sections[seq_candidates[0] - 1].clone();
            if let Some(l) = self.bound_faces.seek(&self.bnd_of(&edge2)).cloned() {
                let mut is_ok = true;
                let mut k = 0;
                while k < l.len() && is_ok {
                    let face2 = face(&l[k]);
                    k += 1;
                    is_ok = !faces1.contains(&face2);
                    if !is_ok {
                        is_ok = self.is_merged_closed(&edge(&edge1), &edge(&edge2), &face2)?;
                    }
                }
                if !is_ok {
                    return Ok(false);
                }
            }
        }
        Ok(nb_candidates > 0)
    }

    /// MergedNearestEdges: the bounds and sections joining the nodes of the edge's ends (through the cutting
    /// nodes), then the candidates to merge with it (FindCandidates), with their orientations.
    pub(crate) fn merged_nearest_edges(&mut self, e: &Shape, seq_merged: &mut List, seq_ori: &mut Vec<bool>) -> Result<bool> {
        let (no1, no2) = top_exp::vertices(&edge(e), false);
        let (no1, no2): (Shape, Shape) = (no1.into(), no2.into());
        let is_node1 = self.vertex_node.contains(&no1);
        let is_node2 = self.vertex_node.contains(&no2);
        let nno1 = self.vertex_node.seek(&no1).cloned().unwrap_or_else(|| no1.clone());
        let nno2 = self.vertex_node.seek(&no2).cloned().unwrap_or_else(|| no2.clone());

        let mut map_vert1 = IndexedMapOfShape::new();
        map_vert1.add(&nno1);
        if let Some(l) = self.cutting_node.seek(&nno1) {
            for v1 in l {
                map_vert1.add(v1);
                if !is_node1 {
                    if let Some(ln) = self.cutting_node.seek(v1) {
                        for vn in ln {
                            map_vert1.add(vn);
                        }
                    }
                }
            }
        }
        let mut map_vert2 = MapOfShape::new();
        map_vert2.add(&nno2);
        if let Some(l) = self.cutting_node.seek(&nno2) {
            for v1 in l {
                map_vert2.add(v1);
                if !is_node2 {
                    if let Some(ln) = self.cutting_node.seek(v1) {
                        for vn in ln {
                            map_vert2.add(vn);
                        }
                    }
                }
            }
        }
        let mut seq_edges: Vec<Shape> = vec![e.clone()];
        let mut map_edges = MapOfShape::new();
        map_edges.add(e);
        for i in 1..=map_vert1.extent() {
            let node1 = map_vert1.find_key(i).clone();
            let Some(secs) = self.node_sections.seek(&node1).cloned() else { continue };
            for sec in &secs {
                if sec.is_same(e) {
                    continue;
                }
                let (vs1, vs2) = top_exp::vertices(&edge(sec), false);
                let vs1n: Shape = self.vertex_node.seek(&vs1).cloned().unwrap_or_else(|| vs1.clone().into());
                let vs2n: Shape = self.vertex_node.seek(&vs2).cloned().unwrap_or_else(|| vs2.clone().into());
                if ((map_vert1.contains(&vs1n) && map_vert2.contains(&vs2n))
                    || (map_vert1.contains(&vs2n) && map_vert2.contains(&vs1n)))
                    && map_edges.add(sec)
                {
                    let mut is_rejected = self.merged_edges.contains(sec);
                    if !is_rejected {
                        if let Some(bs) = self.bound_sections.seek(sec) {
                            is_rejected = bs.iter().any(|s| self.merged_edges.contains(s));
                        }
                    }
                    if !is_rejected {
                        if let Some(bnd) = self.section_bound.seek(sec) {
                            is_rejected = !self.bound_sections.contains(bnd) || self.merged_edges.contains(bnd);
                        }
                    }
                    if !is_rejected {
                        seq_edges.push(sec.clone());
                    }
                }
            }
        }
        let mut success = false;
        let nb_section = seq_edges.len();
        if nb_section > 1 {
            let mut ind_ref = 1;
            if self.nonmanifold {
                let mut len_ref = 0.;
                for i in 1..=nb_section {
                    let (c3d, f, l) = bt::curve_transformed(&edge(&seq_edges[i - 1]))?;
                    let len = curve_length(&c3d, f, l)?;
                    if len > len_ref {
                        ind_ref = i;
                        len_ref = len;
                    }
                }
                if ind_ref != 1 {
                    seq_edges.swap(ind_ref - 1, 0);
                }
            }
            let mut seq_forward: Vec<bool> = Vec::new();
            let mut seq_candidates: Vec<usize> = Vec::new();
            // The longest edge was swapped into first place, but its old index is the reference (as in OCCT).
            let mut map_reference: Vec<usize> = vec![ind_ref];
            if self.find_candidates(&seq_edges, &mut map_reference, &mut seq_candidates, &mut seq_forward)? {
                let nb_candidates = seq_candidates.len();
                for i in 1..=nb_candidates {
                    let iedge = seq_edges[seq_candidates[i - 1] - 1].clone();
                    let ori = *seq_forward.get(i - 1).ok_or(Error::OutOfRange("NCollection_Sequence::Value"))?;
                    seq_merged.push(iedge);
                    seq_ori.push(ori);
                    if !self.nonmanifold {
                        break;
                    }
                }
                success = nb_candidates != 0;
            }
        }
        Ok(success)
    }

    /// The edges merged with a bound or section: those already merged (or whose sections or bound are) are
    /// dropped, the rest merged by SameParameterEdge, each recorded with its orientation. `sections` None: the
    /// bound with myReShape; Some: a cutting section with SectionsReShape (which records the replacements too).
    fn merge_with(
        &mut self,
        target: &Shape,
        seq: &mut List,
        seq_ori: &mut Vec<bool>,
        map: &mut IndexedDataMapOfShape<Shape>,
        mut sections: Option<&mut ReShape>,
    ) -> Result<()> {
        map.add(target, target.clone());
        let mut ii = 0;
        while ii < seq.len() {
            let iedge = seq[ii].clone();
            let mut is_rejected = self.merged_edges.contains(&iedge) || map.contains(&iedge);
            if !is_rejected {
                if let Some(bs) = self.bound_sections.seek(&iedge) {
                    for sec in bs {
                        if is_rejected {
                            break;
                        }
                        is_rejected = self.merged_edges.contains(sec) || map.contains(sec);
                    }
                }
                if !is_rejected {
                    if let Some(bnd) = self.section_bound.seek(&iedge) {
                        is_rejected = self.merged_edges.contains(bnd) || map.contains(bnd);
                    }
                }
            }
            if is_rejected {
                seq.remove(ii);
                seq_ori.remove(ii);
            } else {
                map.add(&iedge, iedge.clone());
                ii += 1;
            }
        }
        let mut nb_merged = seq.len();
        if nb_merged > 0 {
            let mut actually = MapOfShape::new();
            let merged_edge = self.same_parameter_edge_seq(target, seq, seq_ori, &mut actually, sections.as_deref_mut())?;
            let is_forward = !merged_edge.is_null() && merged_edge.orientation() == Orientation::Forward;
            let mut nb_actually = 0;
            for ii in 0..nb_merged {
                let iedge = seq[ii].clone();
                if actually.contains(&iedge) {
                    nb_actually += 1;
                    let mut orient = iedge.orientation();
                    if !is_forward {
                        orient = orient.reverse();
                    }
                    if !seq_ori[ii] {
                        orient = orient.reverse();
                    }
                    let oedge = merged_edge.oriented(orient);
                    *map.change_seek(&iedge).expect("merged edge") = oedge.clone();
                    if let Some(r) = sections.as_deref_mut() {
                        let a = self.reshape.apply(&iedge, SHAPE)?;
                        replace_edge(&a, &oedge, r)?;
                    }
                } else {
                    remove_key(map, &iedge);
                }
            }
            if nb_actually > 0 {
                let mut orient = target.orientation();
                if !is_forward {
                    orient = orient.reverse();
                }
                let oedge = merged_edge.oriented(orient);
                *map.change_seek(target).expect("merged target") = oedge.clone();
                if let Some(r) = sections {
                    let a = self.reshape.apply(target, SHAPE)?;
                    replace_edge(&a, &oedge, r)?;
                }
            }
            nb_merged = nb_actually;
        }
        if nb_merged == 0 {
            remove_key(map, target);
        }
        Ok(())
    }

    /// Merging: for each bound, the merge with the bound itself and with its cutting sections, keeping the one
    /// with the better tolerance (the sections in non-manifold mode); records the replacements.
    pub(crate) fn merging(&mut self) -> Result<()> {
        let b = Builder;
        for ib in 1..=self.bound_faces.extent() {
            let bound = self.bound_faces.find_key(ib).clone();
            if self.merged_edges.contains(&bound) {
                continue;
            }
            if self.bound_faces.find_from_index(ib).is_empty() {
                // A floating edge: only its vertices are merged.
                let (no1, no2) = top_exp::vertices(&edge(&bound), false);
                let (no1, no2): (Shape, Shape) = (no1.into(), no2.into());
                let mut nno1 = self.vertex_node_free.seek(&no1).cloned().unwrap_or_else(|| no1.clone());
                let mut nno2 = self.vertex_node_free.seek(&no2).cloned().unwrap_or_else(|| no2.clone());
                if !no1.is_same(&nno1) {
                    nno1.set_orientation(no1.orientation());
                    self.reshape.replace(&no1, &nno1);
                }
                if !no2.is_same(&nno2) {
                    nno2.set_orientation(no2.orientation());
                    self.reshape.replace(&no2, &nno2);
                }
                self.merged_edges.add(&bound);
                continue;
            }

            let mut bound_wire = Shape::default();
            let mut is_prev_split = false;
            let has_cutting_sections = self.bound_sections.contains(&bound);
            if has_cutting_sections {
                bound_wire = b.make_wire().into_shape();
                bound_wire.set_orientation(bound.orientation());
                for section in self.bound_sections.seek(&bound).expect("sections").clone() {
                    b.add(&bound_wire, &section)?;
                    if self.merged_edges.contains(&section) {
                        is_prev_split = true;
                    }
                }
            }

            let mut with_bound: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
            if !is_prev_split {
                let mut seq: List = Vec::new();
                let mut seq_ori: Vec<bool> = Vec::new();
                if self.merged_nearest_edges(&bound, &mut seq, &mut seq_ori)? {
                    self.merge_with(&bound, &mut seq, &mut seq_ori, &mut with_bound, None)?;
                }
            }
            let is_merged = !with_bound.is_empty();

            let mut sections_reshape = ReShape::new();
            let mut with_sections: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
            if has_cutting_sections {
                for section in self.bound_sections.seek(&bound).expect("sections").clone() {
                    if self.merged_edges.contains(&section) {
                        continue;
                    }
                    let mut seq: List = Vec::new();
                    let mut seq_ori: Vec<bool> = Vec::new();
                    if self.merged_nearest_edges(&section, &mut seq, &mut seq_ori)? {
                        self.merge_with(&section, &mut seq, &mut seq_ori, &mut with_sections, Some(&mut sections_reshape))?;
                    } else if is_merged {
                        with_sections.clear();
                        break;
                    }
                }
            }
            let is_merged_split = !with_sections.is_empty();

            if !is_merged && !is_merged_split {
                if is_prev_split {
                    let a = self.reshape.apply(&bound_wire, SHAPE)?;
                    let o = self.reshape.apply(&bound, SHAPE)?;
                    self.reshape.replace(&o, &a);
                }
                continue;
            }
            let mut is_splitted = (!is_merged && is_merged_split) || is_prev_split;
            if is_merged && is_merged_split && !is_prev_split {
                let mut map_split = IndexedMapOfShape::new();
                for k in with_sections.keys() {
                    map_split.add(k);
                }
                for k in with_bound.keys() {
                    if map_split.contains(k) {
                        map_split.remove_key(k);
                    }
                    if let Some(bs) = self.bound_sections.seek(k) {
                        for sec in bs {
                            if map_split.contains(sec) {
                                map_split.remove_key(sec);
                            }
                        }
                    }
                }
                let mut min_split_tol = precision::REAL_LAST;
                for ii in 1..=map_split.extent() {
                    let e = edge(find(&with_sections, map_split.find_key(ii), "NCollection_IndexedDataMap::FindFromKey")?);
                    min_split_tol = min_split_tol.min(bt::tolerance_edge(&e));
                }
                let bound_edge = edge(find(&with_bound, &bound, "NCollection_IndexedDataMap::FindFromKey")?);
                let bound_edge_tol = bt::tolerance_edge(&bound_edge);
                is_splitted = (min_split_tol < bound_edge_tol + self.min_tolerance) || self.nonmanifold;
                is_splitted = !map_split.is_empty() && is_splitted;
            }

            if is_splitted {
                let a = self.reshape.apply(&bound_wire, SHAPE)?;
                let o = self.reshape.apply(&bound, SHAPE)?;
                self.reshape.replace(&o, &a);
                for i in 1..=with_sections.extent() {
                    let oldedge = with_sections.find_key(i).clone();
                    let newedge = sections_reshape.apply(with_sections.find_from_index(i), SHAPE)?;
                    let a = self.reshape.apply(&oldedge, SHAPE)?;
                    replace_edge(&a, &newedge, &mut self.reshape)?;
                    self.merged_edges.add(&oldedge);
                    unbind(&mut self.bound_sections, &oldedge);
                }
            } else {
                for i in 1..=with_bound.extent() {
                    let oldedge = with_bound.find_key(i).clone();
                    let newedge = with_bound.find_from_index(i).clone();
                    let a = self.reshape.apply(&oldedge, SHAPE)?;
                    replace_edge(&a, &newedge, &mut self.reshape)?;
                    self.merged_edges.add(&oldedge);
                    unbind(&mut self.bound_sections, &oldedge);
                }
                unbind(&mut self.bound_sections, &bound);
                if !self.merged_edges.contains(&bound) {
                    self.merged_edges.add(&bound);
                }
            }
        }
        self.nb_vertices = (self.vertex_node.extent() + self.vertex_node_free.extent()) as i32;
        self.node_sections.clear();
        self.vertex_node.clear();
        self.vertex_node_free.clear();
        self.cutting_node.clear();
        Ok(())
    }
}
