//! BRep_Tool (ModelingData/TKBRep/BRep/BRep_Tool.cxx): geometric queries on vertices, edges and faces.
//!
//! Not ported: the polygon and triangulation queries. `CurveOnPlane` (the pcurve OCCT computes on the fly for an
//! edge without a stored pcurve on a plane) runs on occt-extrema's GeomProjLib/ProjLib; where OCCT would need an
//! approximation that occt-extrema does not have (the projection of an offset curve, of a conic seen at an angle
//! with KeepParametrization), [`curve_on_plane`] returns `Err` and `curve_on_surface` returns `None`.

use super::{CurveRepresentation, Continuity};
use crate::error::{Error, Result};
use crate::top_abs::{Orientation, ShapeEnum};
use crate::top_exp::{self, Explorer};
use crate::top_loc::Location;
use crate::top_tools::MapOfShape;
use crate::topods::{Edge, Face, Iterator as TIterator, Shape, Vertex};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{GeomCurve, HCurve, HSurface, Surface};
use occt_gp::{precision, Ax3, Pnt, Pnt2d, Vec3};
use std::sync::Arc;

fn tedge<R>(e: &Edge, f: impl FnOnce(&super::TEdge) -> R) -> R {
    f(&e.tshape().expect("null edge").edge_data().expect("BRep_TEdge"))
}

// ---- faces

/// BRep_Tool::Surface(F, L): the stored surface and L = F.Location() * TFace.Location().
pub fn surface(f: &Face) -> (Option<HSurface>, Location) {
    let tf = f.tshape().expect("null face").face_data().expect("BRep_TFace");
    (tf.surface.clone(), f.location().multiplied(&tf.location))
}

/// BRep_Tool::Surface(F): the surface, transformed into a new copy when the location is not the identity.
pub fn surface_transformed(f: &Face) -> Result<Option<HSurface>> {
    let (s, l) = surface(f);
    match s {
        None => Ok(None),
        Some(s) if l.is_identity() => Ok(Some(s)),
        Some(s) => {
            let c = s.transformed(l.transformation()).map_err(|_| Error::Construction("Geom_Surface::Transformed"))?;
            Ok(Some(Arc::new(c)))
        }
    }
}

/// BRep_Tool::Tolerance(F): at least Precision::Confusion.
pub fn tolerance_face(f: &Face) -> f64 {
    let p = f.tshape().expect("null face").face_data().expect("BRep_TFace").tolerance;
    let pmin = precision::confusion();
    if p > pmin {
        p
    } else {
        pmin
    }
}

/// BRep_Tool::NaturalRestriction
pub fn natural_restriction(f: &Face) -> bool {
    f.tshape().expect("null face").face_data().expect("BRep_TFace").natural_restriction
}

/// BRep_Tool::IsGeometric(F)
pub fn is_geometric_face(f: &Face) -> bool {
    f.tshape().expect("null face").face_data().expect("BRep_TFace").surface.is_some()
}

// ---- edges

/// BRep_Tool::Curve(E, L, First, Last): the first 3D curve representation (L = E.Location() * its location), or
/// (None, identity, 0, 0).
pub fn curve(e: &Edge) -> (Option<HCurve>, Location, f64, f64) {
    tedge(e, |te| {
        for cr in &te.curves {
            if let CurveRepresentation::Curve3D { g, curve } = cr {
                return (curve.clone(), e.location().multiplied(&g.location), g.first, g.last);
            }
        }
        (None, Location::default(), 0.0, 0.0)
    })
}

/// BRep_Tool::Curve(E, First, Last): the 3D curve, transformed into a new copy when located.
pub fn curve_transformed(e: &Edge) -> Result<(Option<HCurve>, f64, f64)> {
    let (c, l, f, la) = curve(e);
    match c {
        Some(c) if !l.is_identity() => {
            let t = c.transformed(l.transformation()).map_err(|_| Error::Construction("Geom_Curve::Transformed"))?;
            Ok((Some(Arc::new(t)), f, la))
        }
        c => Ok((c, f, la)),
    }
}

/// BRep_Tool::IsGeometric(E): a non-null 3D curve or any pcurve.
pub fn is_geometric_edge(e: &Edge) -> bool {
    tedge(e, |te| {
        for cr in &te.curves {
            if cr.is_curve3d() {
                if cr.curve3d().is_some() {
                    return true;
                }
            } else if cr.is_curve_on_surface() {
                return true;
            }
        }
        false
    })
}

/// BRep_Tool::CurveOnSurface(E, F, First, Last, &stored): the pcurve of `e` on `f` (for a seam, the one matching the
/// edge's orientation, reversed when the face is). Returns (pcurve, first, last, stored).
pub fn curve_on_surface(e: &Edge, f: &Face) -> (Option<HCurve2d>, f64, f64, bool) {
    let (s, l) = surface(f);
    let mut le = e.clone();
    if f.orientation() == Orientation::Reversed {
        le.reverse();
    }
    curve_on_surface_sl(&le, s.as_ref(), &l)
}

/// BRep_Tool::CurveOnSurface(E, S, L, First, Last, &stored).
pub fn curve_on_surface_sl(e: &Edge, s: Option<&HSurface>, l: &Location) -> (Option<HCurve2d>, f64, f64, bool) {
    let reversed = e.orientation() == Orientation::Reversed;
    let r = tedge(e, |te| {
        if te.curves.is_empty() {
            return None;
        }
        let loc = l.predivided(e.location());
        for cr in &te.curves {
            if cr.is_curve_on_surface_sl(s, &loc) {
                let (f, la) = cr.range();
                let pc = if cr.is_curve_on_closed_surface() && reversed { cr.pcurve2() } else { cr.pcurve() };
                return Some((pc.cloned(), f, la, true));
            }
        }
        None
    });
    match r {
        Some(r) => r,
        // Curve is not found: try the projection on a plane (falling back to our C1 cubic
        // Hermite approximation where occt-extrema returns NotImplemented for PerformApprox).
        None => match curve_on_plane(e, s, l) {
            Ok((pc, f, la)) => (pc, f, la, false),
            Err(occt_extrema::Error::NotImplemented(_)) => {
                match curve_on_plane_approx(e, s, l) {
                    Ok((pc, f, la)) => (pc, f, la, false),
                    Err(_) => (None, 0.0, 0.0, false),
                }
            }
            Err(_) => (None, 0.0, 0.0, false),
        },
    }
}

/// The plane of a Geom_Plane or of a Geom_RectangularTrimmedSurface on one (the GP of CurveOnPlane / UVPoints).
fn plane_of(s: Option<&HSurface>) -> Option<&occt_geom::Plane> {
    match s.map(|s| &**s) {
        Some(Surface::Plane(p)) => Some(p),
        Some(Surface::RectangularTrimmed(t)) => match &**t.basis_surface() {
            Surface::Plane(p) => Some(p),
            _ => None,
        },
        _ => None,
    }
}

/// isValidTrimRange (BRep_Tool.cxx): First < Last after ordering, and inside the basis curve (nested trims
/// unwrapped) unless it is periodic.
fn is_valid_trim_range(c: &HCurve, first: f64, last: f64) -> bool {
    let tf = first.min(last);
    let tl = first.max(last);
    // OCCT's !(First < Last): false for NaN too.
    if tf.partial_cmp(&tl) != Some(std::cmp::Ordering::Less) {
        return false;
    }
    let mut b: &HCurve = c;
    while let occt_geom::Curve::Trimmed(t) = &**b {
        b = t.basis_curve();
    }
    b.is_periodic() || (b.first_parameter() - tf <= precision::p_confusion() && tl - b.last_parameter() <= precision::p_confusion())
}

/// BRep_Tool::CurveOnPlane(E, S, L, First, Last): for a plane (or a rectangular trimmed plane), the projection of
/// the edge's 3D curve as a 2D curve, with the 3D curve's range. `Ok((None, ..))` where OCCT returns a null handle;
/// `Err` where OCCT would approximate (not ported in occt-extrema) or raise.
pub fn curve_on_plane(e: &Edge, s: Option<&HSurface>, l: &Location) -> std::result::Result<(Option<HCurve2d>, f64, f64), occt_extrema::Error> {
    let Some(gp) = plane_of(s) else {
        return Ok((None, 0.0, 0.0));
    };
    let (c3d, cloc, f, la) = curve(e);
    let Some(mut c3d) = c3d else {
        return Ok((None, 0.0, 0.0));
    };
    let cloc = cloc.predivided(l);
    let (first, last) = (f, la);
    let pos = *gp.pln().position();
    let trsf_bits = if cloc.is_identity() {
        [0u64; 12]
    } else {
        let t_ref = cloc.transformation();
        [
            t_ref.value(1, 1).unwrap_or(0.0).to_bits(),
            t_ref.value(1, 2).unwrap_or(0.0).to_bits(),
            t_ref.value(1, 3).unwrap_or(0.0).to_bits(),
            t_ref.value(1, 4).unwrap_or(0.0).to_bits(),
            t_ref.value(2, 1).unwrap_or(0.0).to_bits(),
            t_ref.value(2, 2).unwrap_or(0.0).to_bits(),
            t_ref.value(2, 3).unwrap_or(0.0).to_bits(),
            t_ref.value(2, 4).unwrap_or(0.0).to_bits(),
            t_ref.value(3, 1).unwrap_or(0.0).to_bits(),
            t_ref.value(3, 2).unwrap_or(0.0).to_bits(),
            t_ref.value(3, 3).unwrap_or(0.0).to_bits(),
            t_ref.value(3, 4).unwrap_or(0.0).to_bits(),
        ]
    };
    let loc = pos.location();
    let dir = pos.direction();
    let xd = pos.x_direction();
    let yd = pos.y_direction();
    let plane_bits = [
        loc.x().to_bits(),
        loc.y().to_bits(),
        loc.z().to_bits(),
        dir.x().to_bits(),
        dir.y().to_bits(),
        dir.z().to_bits(),
        xd.x().to_bits(),
        xd.y().to_bits(),
        xd.z().to_bits(),
        yd.x().to_bits(),
        yd.y().to_bits(),
        yd.z().to_bits(),
    ];
    let key = super::PlaneCurveKey {
        c3d_ptr: Arc::as_ptr(&c3d) as usize,
        first_bits: first.to_bits(),
        last_bits: last.to_bits(),
        is_identity: cloc.is_identity(),
        trsf_bits,
        plane_bits,
    };
    if let Some(cached) = tedge(e, |te| te.plane_cache.get(&key)) {
        return Ok((Some(cached), first, last));
    }
    let (mut f, mut la) = (f, la);
    if !cloc.is_identity() {
        let t = cloc.transformation();
        let tc = c3d.transformed(t)?;
        f = tc.transformed_parameter(f, t);
        la = tc.transformed_parameter(la, t);
        c3d = Arc::new(tc);
    }
    if !is_valid_trim_range(&c3d, f, la) {
        return Ok((None, first, last));
    }
    let trimmed: HCurve = Arc::new(occt_geom::TrimmedCurve::new(c3d, f, la, true, false)?.into());
    let Some(proj) = occt_extrema::geom_proj_lib::project_on_plane(&trimmed, &pos, pos.direction(), true)? else {
        // OCCT goes on with a null curve (and dereferences it).
        return Err(occt_extrema::Error::NotImplemented("BRep_Tool::CurveOnPlane: no projected curve"));
    };
    let gp_h: HSurface = Arc::new(Surface::Plane(*gp));
    let hs = occt_geom::GeomAdaptorSurface::new(&gp_h)?;
    let hc = occt_geom::GeomAdaptorCurve::new(&proj)?;
    let pr = occt_extrema::proj_lib::projected_curve::ProjectedCurve::with_default_tolerance(&hs, &hc)?;
    let mut pc = pr.make_curve()?;
    if let Curve2d::Trimmed(t) = &*pc {
        pc = t.basis_curve().clone();
    }
    tedge(e, |te| te.plane_cache.insert(key, pc.clone()));
    Ok((Some(pc), first, last))
}

/// Like [`curve_on_plane`], but falls back to an adaptive C1 cubic Hermite 2D B-spline when
/// `occt-extrema` returns `NotImplemented` for `PerformApprox` (e.g., a slightly tilted circle
/// on a planar face with `KeepParametrization = true`).
fn curve_on_plane_approx(
    e: &Edge,
    s: Option<&HSurface>,
    l: &Location,
) -> std::result::Result<(Option<HCurve2d>, f64, f64), occt_extrema::Error> {
    let Some(gp) = plane_of(s) else {
        return Ok((None, 0.0, 0.0));
    };
    let (c3d, cloc, f, la) = curve(e);
    let Some(mut c3d) = c3d else {
        return Ok((None, 0.0, 0.0));
    };
    let cloc = cloc.predivided(l);
    let (first, last) = (f, la);
    let pos = *gp.pln().position();
    let (mut f, mut la) = (f, la);
    if !cloc.is_identity() {
        let t = cloc.transformation();
        let tc = c3d.transformed(t)?;
        f = tc.transformed_parameter(f, t);
        la = tc.transformed_parameter(la, t);
        c3d = Arc::new(tc);
    }
    if !is_valid_trim_range(&c3d, f, la) {
        return Ok((None, first, last));
    }
    let Some(pc) = project_on_plane_2d(&c3d, f, la, &pos)? else {
        return Ok((None, first, last));
    };
    Ok((Some(pc), first, last))
}

/// Project a 3D curve `c3d` on `[first, last]` orthogonally onto the plane `pos` as a 2D pcurve
/// keeping `c3d`'s parameterization. Uses OCCT's exact `ProjLib_ProjectOnPlane` closed forms,
/// falling back to an adaptive C1 cubic Hermite `BSplineCurve2d` where `occt-extrema` does not
/// implement `PerformApprox` (e.g., a slightly tilted circle or ellipse on a planar face).
pub fn project_on_plane_2d(
    c3d: &HCurve,
    first: f64,
    last: f64,
    pos: &Ax3,
) -> std::result::Result<Option<HCurve2d>, occt_extrema::Error> {
    let trimmed: HCurve = Arc::new(occt_geom::TrimmedCurve::new(c3d.clone(), first, last, true, false)?.into());
    match occt_extrema::geom_proj_lib::project_on_plane(&trimmed, pos, pos.direction(), true) {
        Ok(Some(proj)) => {
            let gp_h: HSurface = Arc::new(Surface::Plane(occt_geom::Plane::new(*pos)));
            let hs = occt_geom::GeomAdaptorSurface::new(&gp_h)?;
            let hc = occt_geom::GeomAdaptorCurve::new(&proj)?;
            let pr = occt_extrema::proj_lib::projected_curve::ProjectedCurve::with_default_tolerance(&hs, &hc)?;
            let mut pc = pr.make_curve()?;
            if let Curve2d::Trimmed(t) = &*pc {
                pc = t.basis_curve().clone();
            }
            Ok(Some(pc))
        }
        Ok(None) => Ok(None),
        Err(occt_extrema::Error::NotImplemented(_)) => {
            if !first.is_finite() || !last.is_finite() || last <= first {
                return Ok(None);
            }
            Ok(approx_project_on_plane_2d(c3d, first, last, pos))
        }
        Err(e) => Err(e),
    }
}

/// Adaptive C1 cubic Hermite 2D B-spline projection of `c3d` on `[first, last]` onto `pos`.
fn approx_project_on_plane_2d(c3d: &HCurve, first: f64, last: f64, pos: &Ax3) -> Option<HCurve2d> {
    let o = *pos.location();
    let xd = Vec3::from_dir(pos.x_direction());
    let yd = Vec3::from_dir(pos.y_direction());
    let proj_p = |p: &Pnt| -> Pnt2d {
        let v = Vec3::from_points(&o, p);
        Pnt2d::new(v.dot(&xd), v.dot(&yd))
    };
    let proj_v = |v: &Vec3| -> (f64, f64) { (v.dot(&xd), v.dot(&yd)) };

    #[allow(clippy::too_many_arguments)]
    fn subdivide(
        c3d: &HCurve,
        proj_p: &impl Fn(&Pnt) -> Pnt2d,
        proj_v: &impl Fn(&Vec3) -> (f64, f64),
        a: f64,
        pa: Pnt2d,
        ta: (f64, f64),
        b: f64,
        pb: Pnt2d,
        tb: (f64, f64),
        tol2: f64,
        depth: u32,
        out: &mut Vec<(f64, Pnt2d, Pnt2d, Pnt2d, Pnt2d)>,
    ) -> bool {
        let h = b - a;
        let q1 = Pnt2d::new(pa.x() + h * ta.0 / 3.0, pa.y() + h * ta.1 / 3.0);
        let q2 = Pnt2d::new(pb.x() - h * tb.0 / 3.0, pb.y() - h * tb.1 / 3.0);
        let mut ok = true;
        if depth < 10 {
            for &s in &[0.25, 0.5, 0.75] {
                let Ok(p3) = c3d.d0(a + s * h) else { return false };
                let pe = proj_p(&p3);
                let om = 1.0 - s;
                let b0 = om * om * om;
                let b1 = 3.0 * om * om * s;
                let b2 = 3.0 * om * s * s;
                let b3 = s * s * s;
                let cx = b0 * pa.x() + b1 * q1.x() + b2 * q2.x() + b3 * pb.x();
                let cy = b0 * pa.y() + b1 * q1.y() + b2 * q2.y() + b3 * pb.y();
                let dx = cx - pe.x();
                let dy = cy - pe.y();
                if dx * dx + dy * dy > tol2 {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            out.push((b, pa, q1, q2, pb));
            return true;
        }
        let m = 0.5 * (a + b);
        let Ok(dm) = c3d.d1(m) else { return false };
        let pm = proj_p(&dm.p);
        let tm = proj_v(&dm.d1);
        subdivide(c3d, proj_p, proj_v, a, pa, ta, m, pm, tm, tol2, depth + 1, out)
            && subdivide(c3d, proj_p, proj_v, m, pm, tm, b, pb, tb, tol2, depth + 1, out)
    }

    let n0 = if last - first > std::f64::consts::PI { 8 } else { 4 };
    let tol2 = 1e-8 * 1e-8;
    let mut segs: Vec<(f64, Pnt2d, Pnt2d, Pnt2d, Pnt2d)> = Vec::new();
    let mut prev_t = first;
    let d0 = c3d.d1(prev_t).ok()?;
    let mut prev_p = proj_p(&d0.p);
    let mut prev_d = proj_v(&d0.d1);
    for i in 1..=n0 {
        let cur_t = if i == n0 { last } else { first + (last - first) * (i as f64) / (n0 as f64) };
        let dc = c3d.d1(cur_t).ok()?;
        let cur_p = proj_p(&dc.p);
        let cur_d = proj_v(&dc.d1);
        if !subdivide(c3d, &proj_p, &proj_v, prev_t, prev_p, prev_d, cur_t, cur_p, cur_d, tol2, 0, &mut segs) {
            return None;
        }
        prev_t = cur_t;
        prev_p = cur_p;
        prev_d = cur_d;
    }
    let m = segs.len();
    let mut knots = Vec::with_capacity(m + 1);
    let mut mults = Vec::with_capacity(m + 1);
    let mut poles = Vec::with_capacity(3 * m + 1);
    knots.push(first);
    mults.push(4);
    for (idx, &(t_end, q0, q1, q2, q3)) in segs.iter().enumerate() {
        if idx == 0 {
            poles.push(q0);
        }
        poles.push(q1);
        poles.push(q2);
        poles.push(q3);
        knots.push(t_end);
        mults.push(if idx + 1 == m { 4 } else { 3 });
    }
    let bsp = BSplineCurve2d::new(poles, knots, mults, 3, false).ok()?;
    Some(Arc::new(Curve2d::BSpline(bsp)))
}

/// BRep_Tool::CurveOnSurface(E, C, S, L, First, Last): the first pcurve of the edge with its surface and location.
pub fn curve_on_surface_first(e: &Edge) -> (Option<HCurve2d>, Option<HSurface>, Location, f64, f64) {
    tedge(e, |te| {
        for cr in &te.curves {
            if cr.is_curve_on_surface() {
                let (f, la) = cr.range();
                return (cr.pcurve().cloned(), cr.surface().cloned(), e.location().multiplied(cr.location()), f, la);
            }
        }
        (None, None, Location::default(), 0.0, 0.0)
    })
}

/// A pcurve with its surface, location and range, as BRep_Tool::CurveOnSurface(E, C, S, L, f, l, Index) gives it.
pub type PCurveOnSurface = (Option<HCurve2d>, Option<HSurface>, Location, f64, f64);

/// BRep_Tool::CurveOnSurface(E, C, S, L, First, Last, Index): the Index-th pcurve (1-based, a seam counting two).
/// None when Index < 1 (OCCT leaves the outputs untouched) or out of range.
pub fn curve_on_surface_index(e: &Edge, index: i32) -> Option<PCurveOnSurface> {
    if index < 1 {
        return None;
    }
    tedge(e, |te| {
        let mut i = 0;
        for cr in &te.curves {
            if cr.is_curve_on_surface() {
                i += 1;
                let c = if i == index {
                    cr.pcurve()
                } else if cr.is_curve_on_closed_surface() && {
                    i += 1;
                    i == index
                } {
                    cr.pcurve2()
                } else {
                    continue;
                };
                let (f, la) = cr.range();
                return Some((c.cloned(), cr.surface().cloned(), e.location().multiplied(cr.location()), f, la));
            }
        }
        // OCCT nulls C and S past the last pcurve; None says the same and stops `while let` loops.
        None
    })
}

/// IsPlane (static in BRep_Tool.cxx): a plane, or a rectangular trimmed or offset surface whose basis is a plane.
pub fn is_plane(s: Option<&HSurface>) -> bool {
    match s.map(|s| &**s) {
        Some(Surface::Plane(_)) => true,
        Some(Surface::Offset(o)) => matches!(&**o.basis_surface(), Surface::Plane(_)),
        Some(Surface::RectangularTrimmed(t)) => matches!(&**t.basis_surface(), Surface::Plane(_)),
        _ => false,
    }
}

/// BRep_Tool::IsClosed(E, F): the edge is a seam of the face (two pcurves on its surface). The triangulation test
/// that follows in OCCT is not ported (no triangulations).
pub fn is_closed_on_face(e: &Edge, f: &Face) -> bool {
    let (s, l) = surface(f);
    is_closed_on_surface(e, s.as_ref(), &l)
}

/// BRep_Tool::IsClosed(E, S, L)
pub fn is_closed_on_surface(e: &Edge, s: Option<&HSurface>, l: &Location) -> bool {
    if is_plane(s) {
        return false;
    }
    let l = l.predivided(e.location());
    tedge(e, |te| te.curves.iter().any(|cr| cr.is_curve_on_surface_sl(s, &l) && cr.is_curve_on_closed_surface()))
}

/// BRep_Tool::Tolerance(E): at least Precision::Confusion.
pub fn tolerance_edge(e: &Edge) -> f64 {
    let p = tedge(e, |te| te.tolerance);
    let pmin = precision::confusion();
    if p > pmin {
        p
    } else {
        pmin
    }
}

/// BRep_Tool::SameParameter
pub fn same_parameter(e: &Edge) -> bool {
    tedge(e, |te| te.same_parameter())
}
/// BRep_Tool::SameRange
pub fn same_range(e: &Edge) -> bool {
    tedge(e, |te| te.same_range())
}
/// BRep_Tool::Degenerated
pub fn degenerated(e: &Edge) -> bool {
    tedge(e, |te| te.degenerated())
}

/// BRep_Tool::Range(E): the range of the 3D curve if not null, else of the first pcurve, else (0, 0).
pub fn range(e: &Edge) -> (f64, f64) {
    tedge(e, |te| {
        for cr in &te.curves {
            if cr.is_curve3d() {
                if cr.curve3d().is_some() {
                    return cr.range();
                }
            } else if cr.is_curve_on_surface() {
                return cr.range();
            }
        }
        (0.0, 0.0)
    })
}

/// BRep_Tool::Range(E, S, L): the range of the pcurve on (S, L), else Range(E). Marks the edge Modified, as OCCT
/// does.
pub fn range_on_surface(e: &Edge, s: Option<&HSurface>, l: &Location) -> (f64, f64) {
    let l = l.predivided(e.location());
    let r = tedge(e, |te| te.curves.iter().find(|cr| cr.is_curve_on_surface_sl(s, &l)).map(|cr| cr.range()));
    let r = r.unwrap_or_else(|| range(e));
    e.tshape().unwrap().set_modified(true);
    r
}

/// BRep_Tool::Range(E, F)
pub fn range_on_face(e: &Edge, f: &Face) -> (f64, f64) {
    let (s, l) = surface(f);
    range_on_surface(e, s.as_ref(), &l)
}

/// BRep_Tool::UVPoints(E, S, L): the UV points of the pcurve ends (second pcurve for a reversed seam); for a plane
/// without a stored pcurve, the projections of the vertices; else (0, 0).
pub fn uv_points(e: &Edge, s: Option<&HSurface>, l: &Location) -> (Pnt2d, Pnt2d) {
    let le = l.predivided(e.location());
    let reversed = e.orientation() == Orientation::Reversed;
    let r = tedge(e, |te| {
        te.curves.iter().find(|cr| cr.is_curve_on_surface_sl(s, &le)).map(|cr| {
            if cr.is_curve_on_closed_surface() && reversed {
                cr.uv_points2()
            } else {
                cr.uv_points()
            }
        })
    });
    if let Some(r) = r {
        return r;
    }
    // GRTS / GP: a plane or a rectangular trimmed plane.
    if let Some(gp) = plane_of(s) {
        let (mut vf, mut vl) = top_exp::vertices(e, false);
        let linv = l.inverted();
        vf.move_(&linv);
        vl.move_(&linv);
        let pln = gp.pln();
        let (mut u, mut v) = (0.0, 0.0);
        if !vf.is_null() {
            (u, v) = occt_gp::elslib::parameters_pln(&pln, &pnt(&vf));
        }
        let pf = Pnt2d::new(u, v);
        (u, v) = (0.0, 0.0);
        if !vl.is_null() {
            (u, v) = occt_gp::elslib::parameters_pln(&pln, &pnt(&vl));
        }
        (pf, Pnt2d::new(u, v))
    } else {
        (Pnt2d::new(0., 0.), Pnt2d::new(0., 0.))
    }
}

/// BRep_Tool::UVPoints(E, F)
pub fn uv_points_face(e: &Edge, f: &Face) -> (Pnt2d, Pnt2d) {
    let (s, l) = surface(f);
    let mut le = e.clone();
    if f.orientation() == Orientation::Reversed {
        le.reverse();
    }
    uv_points(&le, s.as_ref(), &l)
}

/// BRep_Tool::SetUVPoints(E, S, L, PFirst, PLast): on every pcurve on (S, L).
pub fn set_uv_points(e: &Edge, s: Option<&HSurface>, l: &Location, pf: Pnt2d, pl: Pnt2d) {
    let le = l.predivided(e.location());
    let reversed = e.orientation() == Orientation::Reversed;
    let mut te = e.tshape().expect("null edge").edge_data_mut().expect("BRep_TEdge");
    for cr in te.curves.iter_mut() {
        if cr.is_curve_on_surface_sl(s, &le) {
            if cr.is_curve_on_closed_surface() && reversed {
                cr.set_uv_points2(pf, pl);
            } else {
                cr.set_uv_points(pf, pl);
            }
        }
    }
}

/// BRep_Tool::SetUVPoints(E, F, PFirst, PLast)
pub fn set_uv_points_face(e: &Edge, f: &Face, pf: Pnt2d, pl: Pnt2d) {
    let (s, l) = surface(f);
    let mut le = e.clone();
    if f.orientation() == Orientation::Reversed {
        le.reverse();
    }
    set_uv_points(&le, s.as_ref(), &l, pf, pl)
}

/// BRep_Tool::HasContinuity(E, S1, S2, L1, L2)
pub fn has_continuity_ss(e: &Edge, s1: Option<&HSurface>, s2: Option<&HSurface>, l1: &Location, l2: &Location) -> bool {
    let l1 = l1.predivided(e.location());
    let l2 = l2.predivided(e.location());
    tedge(e, |te| te.curves.iter().any(|cr| cr.is_regularity_ssll(s1, s2, &l1, &l2)))
}
/// BRep_Tool::HasContinuity(E, F1, F2)
pub fn has_continuity_faces(e: &Edge, f1: &Face, f2: &Face) -> bool {
    let (s1, l1) = surface(f1);
    let (s2, l2) = surface(f2);
    has_continuity_ss(e, s1.as_ref(), s2.as_ref(), &l1, &l2)
}
/// BRep_Tool::Continuity(E, S1, S2, L1, L2): C0 when there is none.
pub fn continuity_ss(e: &Edge, s1: Option<&HSurface>, s2: Option<&HSurface>, l1: &Location, l2: &Location) -> Continuity {
    let l1 = l1.predivided(e.location());
    let l2 = l2.predivided(e.location());
    tedge(e, |te| {
        te.curves.iter().find(|cr| cr.is_regularity_ssll(s1, s2, &l1, &l2)).map_or(Continuity::C0, |cr| cr.continuity())
    })
}
/// BRep_Tool::Continuity(E, F1, F2)
pub fn continuity_faces(e: &Edge, f1: &Face, f2: &Face) -> Continuity {
    let (s1, l1) = surface(f1);
    let (s2, l2) = surface(f2);
    continuity_ss(e, s1.as_ref(), s2.as_ref(), &l1, &l2)
}
/// BRep_Tool::HasContinuity(E)
pub fn has_continuity(e: &Edge) -> bool {
    tedge(e, |te| te.curves.iter().any(|cr| cr.is_regularity()))
}
/// BRep_Tool::MaxContinuity
pub fn max_continuity(e: &Edge) -> Continuity {
    tedge(e, |te| {
        let mut m = Continuity::C0;
        for cr in te.curves.iter().filter(|cr| cr.is_regularity()) {
            let c = cr.continuity();
            if c > m {
                m = c;
            }
        }
        m
    })
}

// ---- vertices

/// BRep_Tool::Pnt: the point, transformed by the vertex's location.
pub fn pnt(v: &Vertex) -> Pnt {
    let p = v.tshape().expect("BRep_Tool:: TopoDS_Vertex hasn't gp_Pnt").vertex_data().expect("BRep_TVertex").pnt;
    if v.location().is_identity() {
        p
    } else {
        p.transformed(v.location().transformation())
    }
}

/// BRep_Tool::Tolerance(V): at least Precision::Confusion.
pub fn tolerance_vertex(v: &Vertex) -> f64 {
    let p = v.tshape().expect("BRep_Tool:: TopoDS_Vertex hasn't gp_Pnt").vertex_data().expect("BRep_TVertex").tolerance;
    let pmin = precision::confusion();
    if p > pmin {
        p
    } else {
        pmin
    }
}

/// The orientation search shared by the Parameter overloads: (VF, rev).
fn find_vertex(v: &Vertex, e: &Edge) -> (Option<Shape>, bool) {
    let mut rev = false;
    let mut vf: Option<Shape> = None;
    let mut itv = TIterator::of(&e.oriented(Orientation::Forward));
    while itv.more() {
        let vcur = itv.value();
        if v.is_same(vcur) {
            if vf.is_none() {
                vf = Some(vcur.clone());
            } else {
                rev = e.orientation() == Orientation::Reversed;
                if vcur.orientation() == v.orientation() {
                    vf = Some(vcur.clone());
                }
            }
        }
        itv.next();
    }
    (vf, rev)
}

/// The INTERNAL-vertex lookup on the 3D curve shared by both Parameter overloads.
fn parameter_on_curve3d(v: &Vertex, c: Option<&HCurve>, l: &Location, f: f64, la: f64) -> Option<f64> {
    let tv = v.tshape().unwrap().vertex_data().expect("BRep_TVertex");
    for pr in &tv.points {
        if pr.is_point_on_curve(c, l) {
            let p = pr.parameter();
            let mut res = p;
            if let Some(c) = c {
                if precision::is_negative_infinite(f) || precision::is_positive_infinite(la) {
                    return Some(pr.parameter());
                }
                let pf = c.value(f).ok()?.transformed(l.transformation());
                let pl = c.value(la).ok()?.transformed(l.transformation());
                drop(tv);
                let tol = tolerance_vertex(v);
                if pf.distance(&pl) < tol && pf.distance(&pnt(v)) < tol {
                    res = if v.orientation() == Orientation::Forward { f } else { la };
                }
            }
            return Some(res);
        }
    }
    None
}

/// BRep_Tool::Parameter(V, E, &param): the parameter of the vertex on the edge's curve: the range end for a
/// FORWARD/REVERSED vertex (swapped when the vertex appears twice on a REVERSED edge), else a stored point
/// representation. None when not found (OCCT returns false).
pub fn parameter_opt(v: &Vertex, e: &Edge) -> Option<f64> {
    let deg = degenerated(e);
    let mut orient = Orientation::Internal;
    {
        let itv = TIterator::of(&e.oriented(Orientation::Forward));
        if !itv.more() && deg {
            orient = v.orientation();
        }
    }
    let (vf, rev) = find_vertex(v, e);
    if let Some(vf) = vf {
        orient = vf.orientation();
    }
    match orient {
        Orientation::Forward => {
            let (f, l) = range(e);
            Some(if rev { l } else { f })
        }
        Orientation::Reversed => {
            let (f, l) = range(e);
            Some(if rev { f } else { l })
        }
        _ => {
            let (c, l, f, la) = curve(e);
            let l = l.predivided(v.location());
            if c.is_some() || deg {
                parameter_on_curve3d(v, c.as_ref(), &l, f, la)
            } else {
                let (pc, s, l, _f, _la) = curve_on_surface_first(e);
                let l = l.predivided(v.location());
                let tv = v.tshape().unwrap().vertex_data().expect("BRep_TVertex");
                for pr in &tv.points {
                    if pr.is_point_on_curve_on_surface(pc.as_ref(), s.as_ref(), &l) {
                        let mut p = pr.parameter();
                        let pc = pc.as_ref().expect("pcurve");
                        if pc.is_closed() && (p == pc.first_parameter() || p == pc.last_parameter()) {
                            p = if v.orientation() == Orientation::Forward {
                                pc.first_parameter()
                            } else {
                                pc.last_parameter()
                            };
                        }
                        return Some(p);
                    }
                }
                None
            }
        }
    }
}

/// BRep_Tool::Parameter(V, E): Err(NoSuchObject) when there is none.
pub fn parameter(v: &Vertex, e: &Edge) -> Result<f64> {
    parameter_opt(v, e).ok_or(Error::NoSuchObject("BRep_Tool:: no parameter on edge"))
}

/// BRep_Tool::Parameter(V, E, F)
pub fn parameter_on_face(v: &Vertex, e: &Edge, f: &Face) -> Result<f64> {
    let (s, l) = surface(f);
    parameter_on_surface(v, e, s.as_ref(), &l)
}

/// BRep_Tool::Parameter(V, E, S, L): as Parameter(V, E) but with the pcurve on (S, L), falling back to the 3D
/// curve's point representations.
pub fn parameter_on_surface(v: &Vertex, e: &Edge, s: Option<&HSurface>, l: &Location) -> Result<f64> {
    let (vf, rev) = find_vertex(v, e);
    let orient = vf.map_or(Orientation::Internal, |x| x.orientation());
    match orient {
        Orientation::Forward => {
            let (f, la) = range_on_surface(e, s, l);
            return Ok(if rev { la } else { f });
        }
        Orientation::Reversed => {
            let (f, la) = range_on_surface(e, s, l);
            return Ok(if rev { f } else { la });
        }
        _ => {
            let (pc, _, _, _) = curve_on_surface_sl(e, s, l);
            let tv = v.tshape().unwrap().vertex_data().expect("BRep_TVertex");
            if let Some(pr) = tv.points.iter().find(|pr| pr.is_point_on_curve_on_surface(pc.as_ref(), s, l)) {
                return Ok(pr.parameter());
            }
        }
    }
    let (c, l1, f, la) = curve(e);
    let l1 = l1.predivided(v.location());
    if c.is_some() || degenerated(e) {
        if let Some(p) = parameter_on_curve3d(v, c.as_ref(), &l1, f, la) {
            return Ok(p);
        }
    }
    Err(Error::NoSuchObject("BRep_Tool:: no parameter on edge"))
}

/// BRep_Tool::Parameters(V, F): the (u, v) of the vertex on the face: a stored point on the surface, else the UV
/// point of the first edge of the face (explorer order) bounded by the vertex.
pub fn parameters(v: &Vertex, f: &Face) -> Result<Pnt2d> {
    let (s, l) = surface(f);
    let l = l.predivided(v.location());
    {
        let tv = v.tshape().unwrap().vertex_data().expect("BRep_TVertex");
        if let Some(pr) = tv.points.iter().find(|pr| pr.is_point_on_surface(s.as_ref(), &l)) {
            return Ok(Pnt2d::new(pr.parameter(), pr.parameter2()));
        }
    }
    let mut ex = Explorer::find(f, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let (vf, vl) = top_exp::vertices(&e, false);
        if v.is_same(&vf) || v.is_same(&vl) {
            let (pf, pl) = uv_points_face(&e, f);
            return Ok(if v.is_same(&vf) { pf } else { pl });
        }
        ex.next();
    }
    Err(Error::NoSuchObject("BRep_Tool:: no parameters on surface"))
}

/// BRep_Tool::IsClosed(S): a shell whose edges are all shared twice, a wire whose vertices are, an edge with
/// the same first and last vertex; else the Closed flag.
pub fn is_closed(s: &Shape) -> bool {
    match s.shape_type() {
        ShapeEnum::Shell => {
            let mut map = MapOfShape::new();
            let mut has_bound = false;
            let mut ex = Explorer::find(&s.oriented(Orientation::Forward), ShapeEnum::Edge);
            while ex.more() {
                let e = Edge::from_shape_unchecked(ex.current().clone());
                ex.next();
                if degenerated(&e) || matches!(e.orientation(), Orientation::Internal | Orientation::External) {
                    continue;
                }
                has_bound = true;
                if !map.add(&e) {
                    map.remove(&e);
                }
            }
            has_bound && map.is_empty()
        }
        ShapeEnum::Wire => {
            let mut map = MapOfShape::new();
            let mut has_bound = false;
            let mut ex = Explorer::find(&s.oriented(Orientation::Forward), ShapeEnum::Vertex);
            while ex.more() {
                let v = ex.current().clone();
                ex.next();
                if matches!(v.orientation(), Orientation::Internal | Orientation::External) {
                    continue;
                }
                has_bound = true;
                if !map.add(&v) {
                    map.remove(&v);
                }
            }
            has_bound && map.is_empty()
        }
        ShapeEnum::Edge => {
            let (f, l) = top_exp::vertices(&Edge::from_shape_unchecked(s.clone()), false);
            !f.is_null() && f.is_same(&l)
        }
        _ => s.closed(),
    }
}

/// BRep_Tool::MaxTolerance(S, T) for T in FACE, EDGE, VERTEX (0 otherwise).
pub fn max_tolerance(s: &Shape, t: ShapeEnum) -> f64 {
    let mut tol: f64 = 0.0;
    let mut ex = Explorer::find(s, t);
    while ex.more() {
        let c = ex.current().clone();
        tol = match t {
            ShapeEnum::Face => tol.max(tolerance_face(&Face::from_shape_unchecked(c))),
            ShapeEnum::Edge => tol.max(tolerance_edge(&Edge::from_shape_unchecked(c))),
            ShapeEnum::Vertex => tol.max(tolerance_vertex(&Vertex::from_shape_unchecked(c))),
            _ => tol,
        };
        ex.next();
    }
    tol
}
