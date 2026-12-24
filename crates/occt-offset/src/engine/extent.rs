//! The parts of `BRepOffset_Tool` (OCCT 8.0.2) that the intersection join uses to extend the
//! offset faces before they are cut against each other: `EnLargeFace` with its static helpers
//! (`EnlargeGeometry`, `MakeFace`, `UpdatePCurves`, `CompactUVBounds`), `CheckBounds`, `Gabarit`,
//! `MapVertexEdges`, and `BRepTools::DetectClosedness`.
//!
//! Not ported (refused with `NotImplemented`): the extension of surfaces of linear extrusion, of
//! revolution, Bezier and B-spline surfaces (`GeomLib::ExtendSurfByLength`), the change of basis of
//! an offset surface, and `ShapeCustom_Curve2d::ConvertToLine2d` in `CheckBounds`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::sync::Arc;

use occt_bnd::{geom_bnd_lib, BndBox, BndBox2d};
use occt_bop::ShapeKey;
use occt_brepadaptor::brep::BRepAdaptorCurve2d;
use occt_geom::adaptor::GeomAdaptorCurve;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{GeomSurface, HCurve, HSurface, RectangularTrimmedSurface, Surface};
use occt_gp::{elslib, precision, Dir2d, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use super::inter3d::explore;
use crate::analyse::Analyse;
use crate::enums::TypeOfConcavity;
use crate::error::{Error, Result};

/// `TheInfini` of `BRepOffset_Tool.cxx`.
pub(crate) const THE_INFINI: f64 = 1.0e7;

/// `BRepOffset_Tool::Gabarit`: the largest side of the curve's bounding box.
pub(crate) fn gabarit(c: &HCurve) -> Result<f64> {
    let gc = GeomAdaptorCurve::new(c)?;
    let mut b = BndBox::new();
    geom_bnd_lib::add_curve(&gc, precision::confusion(), &mut b)?;
    let [xmin, xmax, ymin, ymax, zmin, zmax] = b.limits();
    Ok((xmax - xmin).max(ymax - ymin).max(zmax - zmin))
}

/// `BRepOffset_Tool::MapVertexEdges`: each vertex of `s` with the edges of `s` it bounds, in the
/// order they are met (OCCT's `DataMap` iteration order is a hash order; the callers only bind
/// independent results per vertex, so the order is immaterial).
pub(crate) fn map_vertex_edges(s: &Shape) -> Vec<(Shape, Vec<Shape>)> {
    let mut out: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut deja_vu = std::collections::HashSet::new();
    let push = |v: &Shape, e: &Shape, out: &mut Vec<(Shape, Vec<Shape>)>| {
        if let Some((_, l)) = out.iter_mut().find(|(k, _)| k.is_same(v)) {
            l.push(e.clone());
        } else {
            out.push((v.clone(), vec![e.clone()]));
        }
    };
    for es in explore(&s.oriented(Orientation::Forward), ShapeEnum::Edge) {
        if !deja_vu.insert(ShapeKey(es.clone())) {
            continue;
        }
        let (v1, v2) = top_exp::vertices(&Edge::from_shape_unchecked(es.clone()), false);
        push(v1.as_shape(), &es, &mut out);
        if !v1.is_same(v2.as_shape()) {
            push(v2.as_shape(), &es, &mut out);
        }
    }
    out
}

/// `BRepTools::DetectClosedness`: whether the face has a seam along u (`uclosed`) or v.
pub(crate) fn detect_closedness(f: &Face) -> Result<(bool, bool)> {
    let (mut uclosed, mut vclosed) = (false, false);
    for es in explore(f.as_shape(), ShapeEnum::Edge) {
        let e = Edge::from_shape_unchecked(es.clone());
        if bt::is_closed_on_face(&e, f) && occt_brepbuilder::tools::is_really_closed(&e, f) {
            let (pc1, fpar, _, _) = bt::curve_on_surface(&e, f);
            let er = Edge::from_shape_unchecked(es.reversed());
            let (pc2, _, _, _) = bt::curve_on_surface(&er, f);
            let (Some(pc1), Some(pc2)) = (pc1, pc2) else {
                return Err(Error::Construction(
                    "DetectClosedness: seam without pcurves",
                ));
            };
            let p1 = pc1.value(fpar)?;
            let p2 = pc2.value(fpar)?;
            if (p1.x() - p2.x()).abs() > (p1.y() - p2.y()).abs() {
                uclosed = true;
            } else {
                vclosed = true;
            }
        }
    }
    Ok((uclosed, vclosed))
}

fn line2d(p: Pnt2d, d: Dir2d) -> HCurve2d {
    Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
}

fn is_elementary(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

/// The apex parameter `v` of a conical surface (`ElSLib::Parameters(Cone, Apex)`).
fn cone_apex_v(s: &Surface) -> Result<Option<f64>> {
    let base = match s {
        Surface::RectangularTrimmed(t) => t.basis_surface().as_ref(),
        x => x,
    };
    if let Surface::Cone(c) = base {
        let cone = c.cone()?;
        let apex = cone.apex();
        let (_u, v) =
            elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &apex);
        return Ok(Some(v));
    }
    Ok(None)
}

/// The static `MakeFace` of `BRepOffset_Tool.cxx`: the face of `s` bounded by the iso-lines
/// `u = um, uM`, `v = vm, vM` (an infinite bound has no edge), closed along u or v as asked.
#[allow(clippy::too_many_arguments)]
fn make_face(
    s: &HSurface,
    um: f64,
    u_m: f64,
    vm: f64,
    v_m: f64,
    uclosed: bool,
    vclosed: bool,
    is_vmin_degen: bool,
    is_vmax_degen: bool,
) -> Result<Face> {
    let (umin, umax, vmin, vmax) = (um, u_m, vm, v_m);
    // compute infinite flags
    let umininf = precision::is_negative_infinite(umin);
    let umaxinf = precision::is_positive_infinite(umax);
    let vmininf = precision::is_negative_infinite(vmin);
    let vmaxinf = precision::is_positive_infinite(vmax);

    // degenerated flags (for cones)
    let (mut vmindegen, mut vmaxdegen) = (is_vmin_degen, is_vmax_degen);
    if let Some(vapex) = cone_apex_v(s)? {
        if (vmin - vapex).abs() <= precision::confusion() {
            vmindegen = true;
        }
        if (vmax - vapex).abs() <= precision::confusion() {
            vmaxdegen = true;
        }
    }

    // compute vertices
    let b = Builder;
    let tol = precision::confusion();
    let mut v00: Option<Vertex> = None;
    let mut v10: Option<Vertex> = None;
    let mut v11: Option<Vertex> = None;
    let mut v01: Option<Vertex> = None;
    if !umininf {
        if !vmininf {
            v00 = Some(b.make_vertex(&s.value(umin, vmin)?, tol));
        }
        if !vmaxinf {
            v01 = Some(b.make_vertex(&s.value(umin, vmax)?, tol));
        }
    }
    if !umaxinf {
        if !vmininf {
            v10 = Some(b.make_vertex(&s.value(umax, vmin)?, tol));
        }
        if !vmaxinf {
            v11 = Some(b.make_vertex(&s.value(umax, vmax)?, tol));
        }
    }
    if uclosed {
        v10 = v00.clone();
        v11 = v01.clone();
    }
    if vclosed {
        v01 = v00.clone();
        v11 = v10.clone();
    }
    if vmindegen {
        v10 = v00.clone();
    }
    if vmaxdegen {
        v11 = v01.clone();
    }

    // make the lines
    let lumin = (!umininf).then(|| line2d(Pnt2d::new(umin, 0.0), Dir2d::DY));
    let lumax = (!umaxinf).then(|| line2d(Pnt2d::new(umax, 0.0), Dir2d::DY));
    let lvmin = (!vmininf).then(|| line2d(Pnt2d::new(0.0, vmin), Dir2d::DX));
    let lvmax = (!vmaxinf).then(|| line2d(Pnt2d::new(0.0, vmax), Dir2d::DX));

    let tol_apex = 1.0e-5;
    let hasiso = is_elementary(s);
    let (mut cumin, mut cumax, mut cvmin, mut cvmax): (
        Option<HCurve>,
        Option<HCurve>,
        Option<HCurve>,
        Option<HCurve>,
    ) = (None, None, None, None);
    if hasiso {
        if !umininf {
            cumin = Some(Arc::new(s.u_iso(umin)?));
        }
        if !umaxinf {
            cumax = Some(Arc::new(s.u_iso(umax)?));
        }
        if !vmininf {
            let c = Arc::new(s.v_iso(vmin)?);
            if gabarit(&c)? <= tol_apex {
                vmindegen = true;
            }
            cvmin = Some(c);
        }
        if !vmaxinf {
            let c = Arc::new(s.v_iso(vmax)?);
            if gabarit(&c)? <= tol_apex {
                vmaxdegen = true;
            }
            cvmax = Some(c);
        }
    }

    // make the face
    let f = b.make_face(Some(s.clone()), tol);

    let add_v = |e: &Edge, v: &Option<Vertex>, o: Orientation| -> Result<()> {
        if let Some(v) = v {
            b.add(e.as_shape(), &v.as_shape().oriented(o))?;
        }
        Ok(())
    };

    // make the edges
    let mut eumin: Option<Edge> = None;
    let mut eumax: Option<Edge> = None;
    let mut evmin: Option<Edge> = None;
    let mut evmax: Option<Edge> = None;
    if !umininf {
        let e = if hasiso {
            b.make_edge(cumin.take(), tol)
        } else {
            b.make_edge_empty()
        };
        if uclosed {
            b.update_edge_pcurves_face(&e, lumax.clone(), lumin.clone(), &f, tol)?;
        } else {
            b.update_edge_pcurve_face(&e, lumin.clone(), &f, tol)?;
        }
        if !vmininf {
            add_v(&e, &v00, Orientation::Forward)?;
        }
        if !vmaxinf {
            add_v(&e, &v01, Orientation::Reversed)?;
        }
        b.range(&e, vmin, vmax, false)?;
        eumin = Some(e);
    }
    if !umaxinf {
        if uclosed {
            eumax = eumin.clone();
        } else {
            let e = if hasiso {
                b.make_edge(cumax.take(), tol)
            } else {
                b.make_edge_empty()
            };
            b.update_edge_pcurve_face(&e, lumax.clone(), &f, tol)?;
            if !vmininf {
                add_v(&e, &v10, Orientation::Forward)?;
            }
            if !vmaxinf {
                add_v(&e, &v11, Orientation::Reversed)?;
            }
            b.range(&e, vmin, vmax, false)?;
            eumax = Some(e);
        }
    }
    if !vmininf {
        let e = if hasiso && !vmindegen {
            b.make_edge(cvmin.take(), tol)
        } else {
            b.make_edge_empty()
        };
        if vclosed {
            b.update_edge_pcurves_face(&e, lvmin.clone(), lvmax.clone(), &f, tol)?;
        } else {
            b.update_edge_pcurve_face(&e, lvmin.clone(), &f, tol)?;
        }
        if !umininf {
            add_v(&e, &v00, Orientation::Forward)?;
        }
        if !umaxinf {
            add_v(&e, &v10, Orientation::Reversed)?;
        }
        b.range(&e, umin, umax, false)?;
        if vmindegen {
            b.degenerated(&e, true)?;
        }
        evmin = Some(e);
    }
    if !vmaxinf {
        if vclosed {
            evmax = evmin.clone();
        } else {
            let e = if hasiso && !vmaxdegen {
                b.make_edge(cvmax.take(), tol)
            } else {
                b.make_edge_empty()
            };
            b.update_edge_pcurve_face(&e, lvmax.clone(), &f, tol)?;
            if !umininf {
                add_v(&e, &v01, Orientation::Forward)?;
            }
            if !umaxinf {
                add_v(&e, &v11, Orientation::Reversed)?;
            }
            b.range(&e, umin, umax, false)?;
            if vmaxdegen {
                b.degenerated(&e, true)?;
            }
            evmax = Some(e);
        }
    }

    // make the wires and add them to the face
    let eumin = eumin.map(|e| e.oriented(Orientation::Reversed));
    let evmax = evmax.map(|e| e.oriented(Orientation::Reversed));
    let add_e = |w: &Shape, e: &Option<Edge>| -> Result<()> {
        if let Some(e) = e {
            b.add(w, e.as_shape())?;
        }
        Ok(())
    };
    if !umininf && !umaxinf && vmininf && vmaxinf {
        // two wires in u
        let w = b.make_wire();
        add_e(w.as_shape(), &eumin)?;
        b.add(f.as_shape(), w.as_shape())?;
        let w = b.make_wire();
        add_e(w.as_shape(), &eumax)?;
        b.add(f.as_shape(), w.as_shape())?;
        f.as_shape().set_closed(uclosed);
    } else if umininf && umaxinf && !vmininf && !vmaxinf {
        // two wires in v
        let w = b.make_wire();
        add_e(w.as_shape(), &evmin)?;
        b.add(f.as_shape(), w.as_shape())?;
        let w = b.make_wire();
        add_e(w.as_shape(), &evmax)?;
        b.add(f.as_shape(), w.as_shape())?;
        f.as_shape().set_closed(vclosed);
    } else if !umininf || !umaxinf || !vmininf || !vmaxinf {
        // one wire
        let w = b.make_wire();
        if !umininf {
            add_e(w.as_shape(), &eumin)?;
        }
        if !vmininf {
            add_e(w.as_shape(), &evmin)?;
        }
        if !umaxinf {
            add_e(w.as_shape(), &eumax)?;
        }
        if !vmaxinf {
            add_e(w.as_shape(), &evmax)?;
        }
        b.add(f.as_shape(), w.as_shape())?;
        w.as_shape()
            .set_closed(!umininf && !umaxinf && !vmininf && !vmaxinf);
        f.as_shape().set_closed(uclosed && vclosed);
    }
    Ok(f)
}

/// The extension lengths asked of `EnlargeGeometry` (`-1` for the default).
struct EnlargeLengths {
    before_ufirst: f64,
    after_ulast: f64,
    before_vfirst: f64,
    after_vlast: f64,
}

/// The parameter box of `EnlargeGeometry`.
struct UvBox {
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
}

/// The static `EnlargeGeometry` of `BRepOffset_Tool.cxx`: the surface `s` extended (or replaced by
/// its basis), and the parameter box `bx` cut to what the surface allows. True if the surface
/// changed.
///
/// OCCT's arguments `IsV1degen`, `IsV2degen`, `uf1`, `uf2`, `coeff` and the extension lengths only
/// serve the extension of swept and free-form surfaces (`GeomLib::ExtendSurfByLength`), which is
/// refused here, so they are left out.
fn enlarge_geometry(
    s: &mut HSurface,
    bx: &mut UvBox,
    vf: (f64, f64),
    enlarge: (bool, bool, bool),
) -> Result<bool> {
    let (_global_enlarge_u, global_enlarge_vfirst, global_enlarge_vlast) = enlarge;
    let surface_change;
    match s.as_ref() {
        Surface::RectangularTrimmed(t) => {
            let mut bs = t.basis_surface().clone();
            enlarge_geometry(&mut bs, bx, vf, enlarge)?;
            if !global_enlarge_vfirst {
                bx.v1 = vf.0;
            }
            if !global_enlarge_vlast {
                bx.v2 = vf.1;
            }
            if !global_enlarge_vfirst || !global_enlarge_vlast {
                *s = Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::new(
                    bs, bx.u1, bx.u2, bx.v1, bx.v2, true, true,
                )?));
            } else {
                *s = bs;
            }
            surface_change = true;
        }
        Surface::Offset(o) => {
            let mut surf = o.basis_surface().clone();
            let before = surf.clone();
            surface_change = enlarge_geometry(&mut surf, bx, vf, enlarge)?;
            if !Arc::ptr_eq(&surf, &before) {
                return Err(Error::NotImplemented(
                    "BRepOffset_Tool::EnlargeGeometry: Geom_OffsetSurface::SetBasisSurface",
                ));
            }
        }
        Surface::LinearExtrusion(_) | Surface::Revolution(_) => {
            return Err(Error::NotImplemented(
                "BRepOffset_Tool::EnlargeGeometry: surfaces of extrusion and revolution (GeomLib::ExtendSurfByLength)",
            ));
        }
        Surface::Bezier(_) | Surface::BSpline(_) => {
            return Err(Error::NotImplemented(
                "BRepOffset_Tool::EnlargeGeometry: Bezier and B-spline surfaces (GeomLib::ExtendSurfByLength)",
            ));
        }
        _ => {
            let (uu1, uu2, vv1, vv2) = s.bounds();
            // no extension beyond the bounds of the surface
            bx.u1 = uu1.max(bx.u1);
            bx.v1 = vv1.max(bx.v1);
            bx.u2 = uu2.min(bx.u2);
            bx.v2 = vv2.min(bx.v2);
            surface_change = false;
        }
    }
    Ok(surface_change)
}

/// The static `UpdatePCurves` of `BRepOffset_Tool.cxx`: the pcurves of the edges of `f` moved from
/// the surface of `f` to that of `bf` (both FORWARD).
fn update_pcurves(f: &Face, bf: &Face) -> Result<()> {
    let b = Builder;
    let mut seen = std::collections::HashSet::new();
    for es in explore(f.as_shape(), ShapeEnum::Edge) {
        if !seen.insert(ShapeKey(es.clone())) {
            continue;
        }
        let ce = Edge::from_shape_unchecked(es.oriented(Orientation::Forward));
        let (c2, mut fp, mut lp, _) = bt::curve_on_surface(&ce, f);
        let Some(c2) = c2 else { continue };
        let tol = bt::tolerance_edge(&ce);
        if bt::is_closed_on_face(&ce, f) {
            let cer = Edge::from_shape_unchecked(ce.as_shape().reversed());
            let (c2r, f2, l2, _) = bt::curve_on_surface(&cer, f);
            fp = f2;
            lp = l2;
            b.update_edge_pcurves_face(&cer, None, None, f, tol)?;
            b.update_edge_pcurves_face(&cer, Some(c2), c2r, bf, tol)?;
            b.range(&cer, fp, lp, false)?;
        } else {
            b.update_edge_pcurve_face(&ce, None, f, tol)?;
            b.update_edge_pcurve_face(&ce, Some(c2), bf, tol)?;
            b.range(&ce, fp, lp, false)?;
        }
    }
    Ok(())
}

/// The static `CompactUVBounds` of `BRepOffset_Tool.cxx`: the parameter box of the face's pcurves,
/// sampled so that it covers no more than one period.
fn compact_uv_bounds(f: &Face) -> Result<(f64, f64, f64, f64)> {
    let n = 33.0;
    let mut bx = BndBox2d::new();
    for es in explore(f.as_shape(), ShapeEnum::Edge) {
        let e = Edge::from_shape_unchecked(es);
        let c = BRepAdaptorCurve2d::new(&e, f)?;
        let (u1, u2) = bt::range(&e);
        let mut u = u1;
        let du = (u2 - u1) / (n - 1.0);
        for _ in 1..(n as i32) {
            bx.add_pnt(&c.d0(u)?);
            u += du;
        }
        bx.add_pnt(&c.d0(u2)?);
    }
    if !bx.is_void() {
        let (umin, vmin, umax, vmax) = bx
            .get()
            .map_err(|_| Error::Construction("CompactUVBounds"))?;
        Ok((umin, umax, vmin, vmax))
    } else {
        let (s, _) = bt::surface(f);
        let s = s.ok_or(Error::Construction("CompactUVBounds: face without surface"))?;
        Ok(s.bounds())
    }
}

/// `BRepOffset_Tool::CheckBounds`: whether the face may be enlarged in u and at either end in v
/// (not across the tangent iso-edges of a swept or free-form surface that bound it).
pub(crate) fn check_bounds(f: &Face, analyse: &Analyse) -> Result<(bool, bool, bool)> {
    let (mut enlarge_u, mut enlarge_vfirst, mut enlarge_vlast) = (true, true, true);
    let (mut ubound, mut vbound) = (0, 0);
    let (mut ufirst, mut ulast) = (precision::REAL_LAST, precision::REAL_FIRST);
    let (mut vfirst, mut vlast) = (precision::REAL_LAST, precision::REAL_FIRST);
    let (uf1, uf2, vf1, vf2) = compact_uv_bounds(f)?;
    let (s, _) = bt::surface(f);
    let s = s.ok_or(Error::Construction("CheckBounds: face without surface"))?;
    let the_surf = match s.as_ref() {
        Surface::RectangularTrimmed(t) => t.basis_surface().clone(),
        _ => s.clone(),
    };
    if matches!(
        the_surf.as_ref(),
        Surface::LinearExtrusion(_)
            | Surface::Revolution(_)
            | Surface::Bezier(_)
            | Surface::BSpline(_)
    ) {
        for es in explore(f.as_shape(), ShapeEnum::Edge) {
            let e = Edge::from_shape_unchecked(es);
            let l = analyse.edge_type(&e);
            if !l.is_empty() || bt::degenerated(&e) {
                let ot = l.first().map(|i| i.kind()).ok_or(Error::Construction(
                    "CheckBounds: degenerated edge without type",
                ))?;
                if ot == TypeOfConcavity::Tangential || bt::degenerated(&e) {
                    let (c, _fp, _lp, _) = bt::curve_on_surface(&e, f);
                    let c = c.ok_or(Error::Construction("CheckBounds: edge without pcurve"))?;
                    let mut base = c.as_ref();
                    while let Curve2d::Trimmed(t) = base {
                        base = t.basis_curve().as_ref();
                    }
                    let the_line = match base {
                        Curve2d::Line(l) => Some(*l),
                        Curve2d::Bezier(_) | Curve2d::BSpline(_) => {
                            return Err(Error::NotImplemented(
                                "BRepOffset_Tool::CheckBounds: ShapeCustom_Curve2d::ConvertToLine2d",
                            ));
                        }
                        _ => None,
                    };
                    if let Some(line) = the_line {
                        let dir = *line.direction();
                        let loc = *line.location();
                        if dir.is_parallel(&Dir2d::DX, precision::angular()) {
                            vbound += 1;
                            if bt::degenerated(&e) {
                                if (loc.y() - vf1).abs() <= precision::confusion() {
                                    enlarge_vfirst = false;
                                } else {
                                    enlarge_vlast = false;
                                }
                            } else {
                                if loc.y() < vfirst {
                                    vfirst = loc.y();
                                }
                                if loc.y() > vlast {
                                    vlast = loc.y();
                                }
                            }
                        } else if dir.is_parallel(&Dir2d::DY, precision::angular()) {
                            ubound += 1;
                            if loc.x() < ufirst {
                                ufirst = loc.x();
                            }
                            if loc.x() > ulast {
                                ulast = loc.x();
                            }
                        }
                    }
                }
            }
        }
    }
    if ubound >= 2 || vbound >= 2 {
        if ubound >= 2
            && (uf1 - ufirst).abs() <= precision::confusion()
            && (uf2 - ulast).abs() <= precision::confusion()
        {
            enlarge_u = false;
        }
        if vbound >= 2
            && (vf1 - vfirst).abs() <= precision::confusion()
            && (vf2 - vlast).abs() <= precision::confusion()
        {
            enlarge_vfirst = false;
            enlarge_vlast = false;
        }
    }
    Ok((enlarge_u, enlarge_vfirst, enlarge_vlast))
}

/// `BRepOffset_Tool::EnLargeFace(F, BF, CanExtentSurface, UpdatePCurve, enlargeU, enlargeVfirst,
/// enlargeVlast)` with the default extension mode 1 (a surface that may be infinite is extended to
/// `TheInfini`): the face of the (extended) surface of `f` bounded only by iso-lines, oriented as
/// `f`. True if the surface changed.
pub(crate) fn en_large_face(
    f: &Face,
    can_extent_surface: bool,
    update_pcurve: bool,
    enlarge: (bool, bool, bool),
) -> Result<(Face, bool)> {
    let (the_enlarge_u, the_enlarge_vfirst, the_enlarge_vlast) = enlarge;
    let lens = EnlargeLengths {
        before_ufirst: -1.0,
        after_ulast: -1.0,
        before_vfirst: -1.0,
        after_vlast: -1.0,
    };
    // extension of the geometry
    let (s0, l) = bt::surface(f);
    let mut s = s0.ok_or(Error::Construction("EnLargeFace: face without surface"))?;
    // set by EnlargeGeometry only for the swept and free-form surfaces it refuses
    let (is_vv1_degen, is_vv2_degen) = (false, false);
    let (uf1, uf2, vf1, vf2) = if s.is_u_periodic() || s.is_v_periodic() {
        compact_uv_bounds(f)?
    } else {
        occt_bnd::brep_bnd_lib::uv_bounds(f)?
    };
    let (us1, us2, vs1, vs2) = s.bounds();
    // theExtensionMode == 1
    let mut bx = UvBox {
        u1: -THE_INFINI,
        u2: THE_INFINI,
        v1: -THE_INFINI,
        v2: THE_INFINI,
    };
    let mut surface_change = false;
    if can_extent_surface {
        surface_change = enlarge_geometry(&mut s, &mut bx, (vf1, vf2), enlarge)?;
    } else {
        bx.u1 = us1.max(bx.u1);
        bx.u2 = bx.u2.min(us2);
        bx.v1 = vs1.max(bx.v1);
        bx.v2 = bx.v2.min(vs2);
    }
    let (mut uperiodic, mut vperiodic) = (false, false);
    if s.is_u_periodic() {
        uperiodic = true;
        let period = s.u_period()?;
        let delta = period - (uf2 - uf1);
        let alpha = 0.1;
        bx.u1 = uf1 - alpha * delta;
        bx.u2 = uf2 + alpha * delta;
        if (bx.u2 - bx.u1) > period {
            bx.u2 = bx.u1 + period;
        }
    }
    if s.is_v_periodic() {
        vperiodic = true;
        let period = s.v_period()?;
        let delta = period - (vf2 - vf1);
        let alpha = 0.1;
        bx.v1 = vf1 - alpha * delta;
        bx.v2 = vf2 + alpha * delta;
        if (bx.v2 - bx.v1) > period {
            bx.v2 = bx.v1 + period;
        }
    }
    // special treatment for conical surfaces
    if let Some(vapex) = cone_apex_v(&s)? {
        if bx.v1 < vapex && vapex < bx.v2 {
            // consider that VF1 and VF2 are on the same side from apex
            let tol_apex = 1.0e-5;
            if vapex - vf1 >= tol_apex || vapex - vf2 >= tol_apex {
                bx.v2 = vapex;
            } else {
                bx.v1 = vapex;
            }
        }
    }
    if !the_enlarge_u {
        bx.u1 = uf1;
        bx.u2 = uf2;
    }
    if !the_enlarge_vfirst {
        bx.v1 = vf1;
    }
    if !the_enlarge_vlast {
        bx.v2 = vf2;
    }
    // detect closedness in U and V directions
    let (mut uclosed, mut vclosed) = detect_closedness(f)?;
    if uclosed && !uperiodic && (lens.before_ufirst != 0.0 || lens.after_ulast != 0.0) {
        uclosed = false;
    }
    if vclosed && !vperiodic && (lens.before_vfirst != 0.0 && lens.after_vlast != 0.0) {
        vclosed = false;
    }
    let bf = make_face(
        &s,
        bx.u1,
        bx.u2,
        bx.v1,
        bx.v2,
        uclosed,
        vclosed,
        is_vv1_degen,
        is_vv2_degen,
    )?;
    let mut bfs = bf.as_shape().clone();
    bfs.set_location(l.clone());
    let bf = Face::from_shape_unchecked(bfs);
    if surface_change && update_pcurve {
        let ff = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
        update_pcurves(&ff, &bf)?;
        Builder.update_face(f, Some(s.clone()), &l, bt::tolerance_face(f))?;
    }
    Ok((bf.oriented(f.orientation()), surface_change))
}
