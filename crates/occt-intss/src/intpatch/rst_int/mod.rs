//! Port of IntPatch_RstInt.cxx: PutVertexOnLine, which finds where a walking (or restriction) line crosses the
//! restriction arcs of one surface and puts vertices there (with their arcs, arc parameters, transitions and
//! domain vertices), with the IntPatch_CurvIntSurf / IntPatch_CSFunction refinement (`curv_int_surf`) and the
//! Intf_InterferencePolygon2d (IntPatch_SearchPnt) polygon intersection it uses (`intf`).

mod curv_int_surf;
mod intf;

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::{HCurve2d, HVertexHandle, Surface};
use crate::intimp::eval;
use crate::intpatch::hinter_tool;
use crate::intpatch::line::{IType, Line};
use crate::intpatch::point::{same_arc, Point};
use crate::intpatch::poly::{PolyArc, PolyLine, Polygo, Polygon2d};
use crate::intpatch::rline::RLine;
use crate::intpatch::wline::WLine;
use crate::intsurf::util::make_transition;
use crate::intsurf::{Transition, TypeTrans};
use crate::{Error, Result};
use curv_int_surf::{CSFunction, CurvIntSurf};
use intf::InterferencePolygon2d;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::elclib;
use occt_gp::precision::{self, REAL_LAST};
use occt_gp::{Dir, Pnt, Pnt2d, Vec2d, Vec3};
use std::f64::consts::PI;

/// myInfinite: the same as in Adaptor3d_TopolTool.
const MY_INFINITE: f64 = 1.0e15;

fn is_periodic_type(t: SurfaceType) -> bool {
    matches!(t, SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus)
}

/// Recadre: brings (U1, V1, U2, V2) to within 1.5 PI of the line point of index Param (clamped to the line).
/// OCCT's quirk kept: the lower V2 test of a torus compares with V1p.
#[allow(clippy::too_many_arguments)]
fn recadre(
    type_s1: SurfaceType,
    type_s2: SurfaceType,
    wlin: &WLine,
    mut param: i32,
    u1: &mut f64,
    v1: &mut f64,
    u2: &mut f64,
    v2: &mut f64,
) {
    let nbpnts = wlin.nb_pnts();
    if param < 1 {
        param = 1;
    } else if param > nbpnts {
        param = nbpnts;
    }
    let (u1p, v1p, u2p, v2p) = wlin.point(param).parameters();
    if is_periodic_type(type_s1) {
        while *u1 < (u1p - 1.5 * PI) {
            *u1 += PI + PI;
        }
        while *u1 > (u1p + 1.5 * PI) {
            *u1 -= PI + PI;
        }
    }
    if type_s1 == SurfaceType::Torus {
        while *v1 < (v1p - 1.5 * PI) {
            *v1 += PI + PI;
        }
        while *v1 > (v1p + 1.5 * PI) {
            *v1 -= PI + PI;
        }
    }
    if is_periodic_type(type_s2) {
        while *u2 < (u2p - 1.5 * PI) {
            *u2 += PI + PI;
        }
        while *u2 > (u2p + 1.5 * PI) {
            *u2 -= PI + PI;
        }
    }
    if type_s2 == SurfaceType::Torus {
        while *v2 < (v1p - 1.5 * PI) {
            *v2 += PI + PI;
        }
        while *v2 > (v2p + 1.5 * PI) {
            *v2 -= PI + PI;
        }
    }
}

/// Tol3d(vtx or arc, Domain, tolDef): Adaptor3d_TopolTool has no 3D representation, so max(tolDef, Confusion).
#[inline]
fn tol3d(domain: &TopolTool, tol_def: f64) -> f64 {
    debug_assert!(!domain.has_3d());
    if tol_def < precision::confusion() {
        precision::confusion()
    } else {
        tol_def
    }
}

/// CoincideOnArc: the best domain vertex of arc A within tolerance of Ptsommet (Vtx is left as it is otherwise).
fn coincide_on_arc(
    ptsommet: &Pnt,
    a: &HCurve2d,
    surf: &Surface,
    toler: f64,
    domain: &mut TopolTool,
    vtx: &mut Option<HVertexHandle>,
) -> Result<bool> {
    let mut distmin = REAL_LAST;
    let tolarc = toler.max(tol3d(domain, 0.0));
    domain.initialize_arc(a)?;
    domain.init_vertex_iterator();
    while domain.more_vertex() {
        let vtx1 = domain.vertex()?;
        let prm = hinter_tool::parameter(&vtx1, a)?;
        let p2d = a.value(prm)?;
        let point = eval::value(surf, p2d.x(), p2d.y())?;
        let dist = point.distance(ptsommet);
        let tol = tolarc.max(tol3d(domain, 0.0));
        if dist <= tol && dist <= distmin {
            distmin = dist;
            *vtx = Some(vtx1);
        }
        domain.next_vertex();
    }
    Ok(distmin < REAL_LAST)
}

#[inline]
fn tiny(t: &Vec3, tol: f64) -> bool {
    t.x().abs() < tol && t.y().abs() < tol && t.z().abs() < tol
}

/// VerifyTgline: a longer tangent from the line points when Tgl is tiny (to avoid very close points in Walking).
fn verify_tgline(wlin: &WLine, param: i32, tol: f64, tgl: &mut Vec3) {
    if !tiny(tgl, tol) {
        return;
    }
    let nbpt = wlin.nb_pnts();
    let mut forward = (nbpt - param) >= (param - 1);
    for _ in 0..2 {
        if forward {
            for i in (param + 1)..=nbpt {
                let t = Vec3::from_points(wlin.point(param).value(), wlin.point(i).value());
                if !tiny(&t, tol) {
                    *tgl = t;
                    return;
                }
            }
        } else {
            let mut i = param - 1;
            while i >= 1 {
                let t = Vec3::from_points(wlin.point(i).value(), wlin.point(param).value());
                if !tiny(&t, tol) {
                    *tgl = t;
                    return;
                }
                i -= 1;
            }
        }
        forward = !forward;
    }
}

/// The line the vertices are put on, as PutVertexOnLine reads it (its points do not change in the arc loop).
enum Src<'a> {
    W(&'a WLine),
    R(&'a RLine),
}

impl Src<'_> {
    fn nb_pnts(&self) -> Result<i32> {
        match self {
            Src::W(w) => Ok(w.nb_pnts()),
            Src::R(r) => r.nb_pnts(),
        }
    }
    fn uv(&self, i: i32, on_first: bool) -> Result<(f64, f64)> {
        let p = match self {
            Src::W(w) => w.point(i),
            Src::R(r) => r.point(i)?,
        };
        Ok(if on_first { p.parameters_on_s1() } else { p.parameters_on_s2() })
    }
}

/// GetLinePoint2d: the UV point at a (fractional, 1-based) parameter on the line.
fn get_line_point_2d(l: &Src, param: f64, on_first: bool) -> Result<(f64, f64)> {
    let nbptlin = l.nb_pnts()?;
    let mut par = param.trunc();
    let mut irang = par as i32;
    if irang == nbptlin {
        irang -= 1;
        par = 1.0;
    } else {
        par = (param - par).abs();
    }
    let (us1, vs1) = l.uv(irang, on_first)?;
    let (us2, vs2) = l.uv(irang + 1, on_first)?;
    Ok(((1. - par) * us1 + par * us2, (1. - par) * vs1 + par * vs2))
}

/// FindParameter: the parameter of Ptsom on the line and the line tangent there. `param` is written as OCCT
/// writes it (also when the result is false for a restriction line).
#[allow(clippy::too_many_arguments)]
fn find_parameter(
    l: &Src,
    other_surf: &Surface,
    tol: f64,
    ptsom: &Pnt,
    ptsom2d: &Pnt2d,
    param: &mut f64,
    tgl: &mut Vec3,
    param_approche: i32,
    on_first: bool,
) -> Result<bool> {
    let tol2 = tol * tol;
    tgl.set_coord(0.0, 0.0, 0.0);
    match l {
        Src::R(rlin) => {
            let arc = if !on_first && rlin.is_arc_on_s1() {
                rlin.arc_on_s1()
            } else if on_first && rlin.is_arc_on_s2() {
                rlin.arc_on_s2()
            } else {
                return Ok(false);
            };
            let arc = arc.ok_or(Error::Domain("IntPatch_RstInt: null arc"))?;
            // Project leaves Param as it is when it fails; the projected point is overwritten by D1.
            if let Some((prm, _)) = hinter_tool::project(arc, ptsom2d)? {
                *param = prm;
            }
            let d = arc.d1(*param)?;
            let (p2d, d2d): (Pnt2d, Vec2d) = (d.p, d.d1);
            let r = eval::d1(other_surf, p2d.x(), p2d.y())?;
            if r.p.square_distance(ptsom) > tol2 {
                return Ok(false);
            }
            tgl.set_linear_form_a2(d2d.x(), &r.d1u, d2d.y(), &r.d1v);
            Ok(true)
        }
        Src::W(wlin) => {
            let nbpt = wlin.nb_pnts();
            let mut param_search_inf = 1;
            let mut param_search_sup = nbpt;
            if (param_approche - 2) > param_search_inf {
                param_search_inf = param_approche - 2;
            }
            if (param_approche + 2) < param_search_sup {
                param_search_sup = param_approche + 2;
            }
            let mut inf = [0i32; 3];
            let mut sup = [0i32; 3];
            inf[0] = param_search_inf;
            sup[0] = param_search_sup;
            if param_search_inf - 1 < nbpt - param_search_sup {
                inf[1] = 1;
                sup[1] = param_search_inf;
                inf[2] = param_search_sup;
                sup[2] = nbpt;
            } else {
                inf[1] = param_search_sup;
                sup[1] = nbpt;
                inf[2] = 1;
                sup[2] = param_search_inf;
            }
            let mut found = false;
            let mut is = 0;
            while is < 3 && !found {
                let mut p1 = *wlin.point(inf[is]).value();
                let mut v1 = Vec3::from_points(ptsom, &p1);
                let mut norm1 = v1.square_magnitude();
                let mut normmin = tol2;
                let mut ibest = 0;
                if norm1 <= normmin {
                    normmin = norm1;
                    ibest = inf[is];
                }
                let mut i = inf[is] + 1;
                while i <= sup[is] && !found {
                    let p2 = *wlin.point(i).value();
                    let v2 = Vec3::from_points(ptsom, &p2);
                    let norm2 = v2.square_magnitude();
                    if v1.dot(&v2) < 0. {
                        *param = (i - 1) as f64 + 1. / (1. + (norm2 / norm1).sqrt());
                        *tgl = Vec3::from_points(&p1, &p2);
                        found = true;
                    } else if norm2 < normmin {
                        normmin = norm2;
                        ibest = i;
                    }
                    v1 = v2;
                    p1 = p2;
                    norm1 = norm2;
                    i += 1;
                }
                if !found && ibest != 0 {
                    *param = ibest as f64;
                    found = true;
                }
                is += 1;
            }
            Ok(found)
        }
    }
}

// Access to the vertices of the line being modified.
fn add_vertex(l: &mut Line, p: &Point) {
    match l {
        Line::W(w) => w.add_vertex(p, false),
        Line::R(r) => r.add_vertex(p, false),
        _ => unreachable!(),
    }
}
fn replace(l: &mut Line, i: i32, p: &Point) {
    match l {
        Line::W(w) => w.replace(i, p),
        Line::R(r) => r.replace(i, p),
        _ => unreachable!(),
    }
}
fn arc_of(p: &Point, on_first: bool) -> Option<&HCurve2d> {
    p.arc(on_first)
}
fn is_on_dom(p: &Point, on_first: bool) -> bool {
    if on_first {
        p.is_on_dom_s1()
    } else {
        p.is_on_dom_s2()
    }
}
fn is_vertex_on(p: &Point, on_first: bool) -> bool {
    if on_first {
        p.is_vertex_on_s1()
    } else {
        p.is_vertex_on_s2()
    }
}
fn vertex_on(p: &Point, on_first: bool) -> Result<Option<HVertexHandle>> {
    Ok(if on_first { p.vertex_on_s1()?.cloned() } else { p.vertex_on_s2()?.cloned() })
}
/// Domain->Identical(V1, V2) on two (possibly null) handles: OCCT dereferences them.
fn identical(domain: &TopolTool, a: &Option<HVertexHandle>, b: &Option<HVertexHandle>) -> Result<bool> {
    match (a, b) {
        (Some(a), Some(b)) => Ok(domain.identical(a, b)),
        _ => Err(Error::Domain("IntPatch_RstInt: null vertex handle")),
    }
}

/// IntPatch_RstInt::PutVertexOnLine(L, Surf, Domain, OtherSurf, OnFirst, Tol). `l` must be a walking or a
/// restriction line (DomainError otherwise, as OCCT).
pub fn put_vertex_on_line(
    l: &mut Line,
    surf: &Surface,
    domain: &mut TopolTool,
    other_surf: &Surface,
    on_first: bool,
    tol: f64,
) -> Result<()> {
    let typ_l = l.arc_type();
    if typ_l != IType::Walking && typ_l != IType::Restriction {
        return Err(Error::Domain("IntPatch_RstInt::PutVertexOnLine"));
    }
    // The points of the line do not change until the end; PLin and the parameter searches read this copy while
    // vertices are added to `l`.
    let snapshot = l.clone();
    let src = match &snapshot {
        Line::W(w) => Src::W(w),
        Line::R(r) => Src::R(r),
        _ => unreachable!(),
    };

    let mut u: f64;
    let mut v: f64;
    let mut w: f64;
    let mut u1: f64;
    let mut v1: f64;
    let mut u2 = 0.0;
    let mut v2 = 0.0;
    let mut paramarc = 0.0;
    let mut paramline = 0.0;
    let mut nbvtx: i32;
    let mut tol_p_lin = surf.u_resolution(precision::confusion())?;
    tol_p_lin = tol_p_lin.max(surf.v_resolution(precision::confusion())?);
    tol_p_lin = tol_p_lin.min(precision::confusion());
    let mut p_lin = PolyLine::with_deflection(tol_p_lin);
    match &snapshot {
        Line::W(wl) => {
            nbvtx = wl.nb_vertex();
            p_lin.set_wline(on_first, wl)?;
        }
        Line::R(rl) => {
            nbvtx = rl.nb_vertex();
            p_lin.set_rline(on_first, rl)?;
        }
        _ => unreachable!(),
    }
    if !domain.has_3d() {
        p_lin.reset_error();
    }

    let mut ptsommet = Pnt::default();
    let mut tgline = Vec3::default();
    let mut tgrst = Vec3::default();
    let mut sommet = Point::new();
    let mut ptline = Point::new();
    let mut vtxarc: Option<HVertexHandle> = None;
    let mut transarc = Transition::default();
    let mut transline = Transition::default();

    let surface_is_u_closed = surf.is_u_closed()?;
    let surface_is_v_closed = surf.is_v_closed()?;
    let o_surface_is_u_closed = other_surf.is_u_closed()?;
    let o_surface_is_v_closed = other_surf.is_v_closed()?;
    let possibly_closed = surface_is_u_closed || surface_is_v_closed || o_surface_is_u_closed || o_surface_is_v_closed;
    let (mut tol_u_closed, mut tol_v_closed, mut tol_ou_closed, mut tol_ov_closed) = (0., 0., 0., 0.);
    if possibly_closed {
        if surface_is_u_closed {
            tol_u_closed = (surf.last_u_parameter() - surf.first_u_parameter()) * 0.01;
        }
        if surface_is_v_closed {
            tol_v_closed = (surf.last_v_parameter() - surf.first_v_parameter()) * 0.01;
        }
        if o_surface_is_u_closed {
            tol_ou_closed = (other_surf.last_u_parameter() - other_surf.first_u_parameter()) * 0.01;
        }
        if o_surface_is_v_closed {
            tol_ov_closed = (other_surf.last_v_parameter() - other_surf.first_v_parameter()) * 0.01;
        }
    }

    let surf1 = if on_first { surf } else { other_surf };
    let surf2 = if on_first { other_surf } else { surf };
    let type_s1 = surf1.get_type()?;
    let type_s2 = surf2.get_type()?;
    let mut surface_is_periodic = false;
    let mut surface_is_bi_periodic = false;
    let surfacetype = if on_first { type_s1 } else { type_s2 };
    if is_periodic_type(surfacetype) {
        surface_is_periodic = true;
        if surfacetype == SurfaceType::Torus {
            surface_is_bi_periodic = true;
        }
    }

    let arcs: Vec<HCurve2d> = domain.arcs().to_vec();
    for arc in &arcs {
        let edge_tol = tol3d(domain, tol);
        let (mut p_first, mut p_last) = hinter_tool::bounds(arc);
        if precision::is_negative_infinite(p_first) {
            p_first = -MY_INFINITE;
        }
        if precision::is_positive_infinite(p_last) {
            p_last = MY_INFINITE;
        }
        // p2dFirst / p2dLast are computed and never used (as in OCCT).
        domain.initialize_arc(arc)?;
        domain.init_vertex_iterator();
        while domain.more_vertex() {
            let vtx = domain.vertex()?;
            let prm = hinter_tool::parameter(&vtx, arc)?;
            if (prm - p_first).abs() < precision::p_confusion() {
                arc.d0(p_first)?;
            } else if (prm - p_last).abs() < precision::p_confusion() {
                arc.d0(p_last)?;
            }
            domain.next_vertex();
        }

        let mut bp_lin = *p_lin.bounding();
        let (plin_xmin, plin_ymin, plin_xmax, _plin_ymax) =
            bp_lin.get().map_err(|_| Error::Construction("Bnd_Box2d::Get: void box"))?;
        let mut offset_v = 0.0;
        let mut offset_u = 0.0;
        let nb_echant: i32 = match arc.get_type() {
            CurveType::Line => {
                let (axmin, aymin) = (plin_xmin, plin_ymin);
                let a_lin = arc.line()?;
                let a_loc = *a_lin.location();
                let a_dir = *a_lin.direction();
                let is_along_u = a_dir.x().abs() > a_dir.y().abs();
                if surface_is_periodic && !is_along_u {
                    let new_location = elclib::in_period(a_loc.x(), axmin, axmin + PI + PI);
                    offset_u = new_location - a_loc.x();
                } else if surface_is_bi_periodic && is_along_u {
                    let new_location = elclib::in_period(a_loc.y(), aymin, aymin + PI + PI);
                    offset_v = new_location - a_loc.y();
                }
                10
            }
            CurveType::BezierCurve => (3 + arc.nb_poles()?).clamp(10, 50),
            CurveType::BSplineCurve => {
                let nbs = ((arc.nb_knots()? * arc.degree()?) as f64) * (p_last - p_first)
                    / (arc.last_parameter() - arc.first_parameter());
                let n = if nbs < 2.0 { 2 } else { nbs as i32 };
                n.clamp(10, 50)
            }
            _ => 25,
        };

        if surface_is_periodic {
            let (xmin, ymin, xmax, ymax) = bp_lin.get().map_err(|_| Error::Construction("Bnd_Box2d::Get: void box"))?;
            let g = bp_lin.get_gap();
            bp_lin.set_void();
            bp_lin.update(xmin - PI - PI, ymin, xmax + PI + PI, ymax);
            bp_lin.set_gap(g);
        }
        if surface_is_bi_periodic {
            let (xmin, ymin, xmax, ymax) = bp_lin.get().map_err(|_| Error::Construction("Bnd_Box2d::Get: void box"))?;
            let g = bp_lin.get_gap();
            bp_lin.set_void();
            bp_lin.update(xmin, ymin - PI - PI, xmax, ymax + PI + PI);
            bp_lin.set_gap(g);
        }

        let mut brise = PolyArc::new(arc, nb_echant, p_first, p_last, &bp_lin)?;

        let mut indice_offset_bi_periodic = 0;
        let mut indice_offset_periodic = 0;
        let (a_ref_ou, a_ref_ov) = (offset_u, offset_v);
        let period_u = PI + PI;
        let mut extra_u_offsets: Vec<f64> = Vec::new();
        if surface_is_periodic && !surface_is_bi_periodic {
            if let Ok((bxmin, _, bxmax, _)) = brise.bounding().get() {
                if plin_xmin < bxmin + a_ref_ou - period_u || plin_xmax > bxmax + a_ref_ou + period_u {
                    let k_lo = ((plin_xmin - bxmax - a_ref_ou) / period_u).floor() as i32;
                    let k_hi = ((plin_xmax - bxmin - a_ref_ou) / period_u).ceil() as i32;
                    if k_hi - k_lo <= 256 {
                        for k in k_lo..=k_hi {
                            if (-1..=1).contains(&k) {
                                continue;
                            }
                            extra_u_offsets.push(a_ref_ou + (k as f64) * period_u);
                        }
                    }
                }
            }
        }

        loop {
            if indice_offset_bi_periodic == 1 {
                offset_v = a_ref_ov - PI - PI;
            } else if indice_offset_bi_periodic == 2 {
                offset_v = a_ref_ov + PI + PI;
            }
            let max_periodic_idx = 2 + extra_u_offsets.len() as i32;
            loop {
                if indice_offset_periodic == 1 {
                    offset_u = a_ref_ou - PI - PI;
                } else if indice_offset_periodic == 2 {
                    offset_u = a_ref_ou + PI + PI;
                } else if indice_offset_periodic >= 3 {
                    let extra_i = (indice_offset_periodic - 3) as usize;
                    if let Some(&ou) = extra_u_offsets.get(extra_i) {
                        offset_u = ou;
                    }
                }
                brise.set_offset(offset_u, offset_v);

                let commun = InterferencePolygon2d::new(&p_lin, &brise);
                let mut locpt: Vec<Pnt> = Vec::new();
                let mut locpt2: Vec<Pnt2d> = Vec::new();

                let a_nb_section_pts = commun.nb_section_points();
                for i in 1..=a_nb_section_pts {
                    let a_w1 = commun.pnt_value(i).param_on_first();
                    let a_w2 = commun.pnt_value(i).param_on_second();

                    let mut nb_treated = 0;
                    (u, v) = get_line_point_2d(&src, a_w1 + 1., !on_first)?;

                    let mut par = a_w2.trunc();
                    let mut irang = par as i32 + 1;
                    if irang == brise.nb_points() {
                        irang -= 1;
                        par = 1.;
                    } else {
                        par = (a_w2 - par).abs();
                    }
                    w = (1. - par) * brise.parameter(irang) + par * brise.parameter(irang + 1);

                    let thefunc = CSFunction::new(other_surf, arc, surf);
                    let marg_coef = 0.004;
                    let mut refined = false;
                    let int_cs = CurvIntSurf::new(u, v, w, thefunc, edge_tol, marg_coef)?;
                    if int_cs.is_done() && !int_cs.is_empty()? {
                        ptsommet = *int_cs.point()?;
                        (u2, v2) = int_cs.parameter_on_surface()?;
                        let an_old_pnt = other_surf.d0(u, v)?;
                        let a_new_pnt = other_surf.d0(u2, v2)?;
                        let a_tol_conf = precision::confusion().max(edge_tol);
                        if an_old_pnt.square_distance(&a_new_pnt) < a_tol_conf * a_tol_conf {
                            u2 = u;
                            v2 = v;
                        }
                        paramarc = int_cs.parameter_on_curve()?;
                        refined = true;
                    }

                    if refined {
                        let mut duplicate = false;
                        for j in 0..locpt.len() {
                            if ptsommet.distance(&locpt[j]) <= edge_tol {
                                if possibly_closed {
                                    (u, v) = locpt2[j].coord();
                                    if (o_surface_is_u_closed && (u - u2).abs() > tol_ou_closed)
                                        || (o_surface_is_v_closed && (v - v2).abs() > tol_ov_closed)
                                    {
                                        continue;
                                    }
                                }
                                duplicate = true;
                                break;
                            }
                        }

                        if !duplicate {
                            let param_approx_on_line = a_w1 as i32 + 1;
                            let d = arc.d1(paramarc)?;
                            let d2d = d.d1;
                            u1 = d.p.x();
                            v1 = d.p.y();
                            if let (IType::Walking, true, Src::W(wl)) = (typ_l, surface_is_periodic, &src) {
                                if on_first {
                                    recadre(type_s1, type_s2, wl, param_approx_on_line, &mut u1, &mut v1, &mut u2, &mut v2);
                                } else {
                                    recadre(type_s1, type_s2, wl, param_approx_on_line, &mut u2, &mut v2, &mut u1, &mut v1);
                                }
                            }
                            locpt.push(ptsommet);
                            locpt2.push(Pnt2d::new(u2, v2));

                            let mut found = find_parameter(
                                &src,
                                other_surf,
                                edge_tol,
                                &ptsommet,
                                &Pnt2d::new(u2, v2),
                                &mut paramline,
                                &mut tgline,
                                param_approx_on_line,
                                on_first,
                            )?;

                            if typ_l == IType::Walking && found && possibly_closed {
                                if surface_is_u_closed || surface_is_v_closed {
                                    (u, v) = get_line_point_2d(&src, paramline, on_first)?;
                                    if (surface_is_u_closed && (u - u1).abs() > tol_u_closed)
                                        || (surface_is_v_closed && (v - v1).abs() > tol_v_closed)
                                    {
                                        found = false;
                                    }
                                }
                                if found && (o_surface_is_u_closed || o_surface_is_v_closed) {
                                    (u, v) = get_line_point_2d(&src, paramline, !on_first)?;
                                    if (o_surface_is_u_closed && (u - u2).abs() > tol_ou_closed)
                                        || (o_surface_is_v_closed && (v - v2).abs() > tol_ov_closed)
                                    {
                                        found = false;
                                    }
                                }
                            }
                            if !found {
                                continue;
                            }

                            let mut vtx_on_arc = coincide_on_arc(&ptsommet, arc, surf, edge_tol, domain, &mut vtxarc)?;
                            let mut vtx_tol;
                            if vtx_on_arc {
                                vtx_tol = tol3d(domain, 0.0);
                                if edge_tol > vtx_tol {
                                    vtx_tol = edge_tol;
                                }
                            } else {
                                vtx_tol = edge_tol;
                            }

                            let mut ivtx = 0;
                            let mut dmin = REAL_LAST;
                            for j in 1..=nbvtx {
                                let rptline = l.vertex(j);
                                let a_point_on_rst_still_exist = is_on_dom(rptline, on_first)
                                    && same_arc(arc_of(rptline, on_first), Some(arc));
                                if !a_point_on_rst_still_exist {
                                    if possibly_closed {
                                        if surface_is_u_closed || surface_is_v_closed {
                                            (u, v) = if on_first {
                                                rptline.parameters_on_s1()
                                            } else {
                                                rptline.parameters_on_s2()
                                            };
                                            if (surface_is_u_closed && (u - u1).abs() > tol_u_closed)
                                                || (surface_is_v_closed && (v - v1).abs() > tol_v_closed)
                                            {
                                                continue;
                                            }
                                        }
                                        if o_surface_is_u_closed || o_surface_is_v_closed {
                                            (u, v) = if on_first {
                                                rptline.parameters_on_s2()
                                            } else {
                                                rptline.parameters_on_s1()
                                            };
                                            if (o_surface_is_u_closed && (u - u2).abs() > tol_ou_closed)
                                                || (o_surface_is_v_closed && (v - v2).abs() > tol_ov_closed)
                                            {
                                                continue;
                                            }
                                        }
                                    }
                                    let dist = ptsommet.distance(rptline.value());
                                    let dt = vtx_tol.max(rptline.tolerance());
                                    if dist < dmin {
                                        if dist <= dt {
                                            ptline = rptline.clone();
                                            ivtx = j;
                                            if surfacetype == SurfaceType::Cone {
                                                ivtx = 0;
                                            }
                                        } else {
                                            ivtx = 0;
                                        }
                                        dmin = dist;
                                    }
                                }
                            }
                            if ivtx != 0 && ptline.tolerance() > vtx_tol {
                                vtx_tol = ptline.tolerance();
                                if !vtx_on_arc {
                                    vtx_on_arc = coincide_on_arc(&ptsommet, arc, surf, vtx_tol, domain, &mut vtxarc)?;
                                    if vtx_on_arc {
                                        let t = tol3d(domain, 0.0);
                                        if t > vtx_tol {
                                            vtx_tol = t;
                                        }
                                    }
                                }
                            }

                            if let Src::W(wl) = &src {
                                verify_tgline(wl, paramline as i32, edge_tol, &mut tgline);
                            }

                            let r = eval::d1(surf, u1, v1)?;
                            tgrst.set_linear_form_a2(d2d.x(), &r.d1u, d2d.y(), &r.d1v);
                            let normsurf = r.d1u.crossed(&r.d1v);
                            if normsurf.magnitude() < occt_gp::gp::resolution() {
                                transline.set_value_type(true, TypeTrans::Undecided);
                                transarc.set_value_type(true, TypeTrans::Undecided);
                            } else {
                                let n = Dir::from_vec(normsurf)?;
                                make_transition(&tgline, &tgrst, &n, &mut transline, &mut transarc);
                            }

                            nb_treated += 1;
                            if ivtx == 0 {
                                sommet.set_value_tol(&ptsommet, vtx_tol, false);
                                if on_first {
                                    sommet.set_parameters(u1, v1, u2, v2);
                                } else {
                                    sommet.set_parameters(u2, v2, u1, v1);
                                }
                                if vtx_on_arc {
                                    sommet.set_vertex(on_first, vtxarc.clone());
                                }
                                sommet.set_parameter(paramline);
                                sommet.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                add_vertex(l, &sommet);
                                nbvtx += 1;
                            } else {
                                let on_different_rst = is_on_dom(&ptline, on_first)
                                    && !same_arc(arc_of(&ptline, on_first), Some(arc));
                                ptline.set_tolerance(vtx_tol);
                                if !is_vertex_on(&ptline, on_first) || on_different_rst {
                                    if !is_on_dom(&ptline, on_first) || on_different_rst {
                                        ptline.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                        if vtx_on_arc {
                                            ptline.set_vertex(on_first, vtxarc.clone());
                                        }
                                        if on_different_rst {
                                            add_vertex(l, &ptline);
                                            nbvtx += 1;
                                        } else {
                                            replace(l, ivtx, &ptline);
                                        }
                                    } else if is_vertex_on(&ptline, !on_first) {
                                        sommet = ptline.clone();
                                        sommet.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                        if vtx_on_arc {
                                            sommet.set_vertex(on_first, vtxarc.clone());
                                        }
                                        add_vertex(l, &sommet);
                                        nbvtx += 1;
                                    }
                                } else {
                                    let vtxref = vertex_on(&ptline, on_first)?;
                                    if !is_on_dom(&ptline, !on_first) {
                                        ptline.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                        if vtx_on_arc {
                                            ptline.set_vertex(on_first, vtxarc.clone());
                                        }
                                        replace(l, ivtx, &ptline);
                                        for k in 1..=nbvtx {
                                            if k != ivtx {
                                                ptline = l.vertex(k).clone();
                                                if is_vertex_on(&ptline, on_first)
                                                    && identical(domain, &vtxref, &vertex_on(&ptline, on_first)?)?
                                                {
                                                    if ptline.tolerance() < vtx_tol {
                                                        ptline.set_tolerance(vtx_tol);
                                                    }
                                                    ptline.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                                    if vtx_on_arc {
                                                        ptline.set_vertex(on_first, vtxarc.clone());
                                                    }
                                                    replace(l, k, &ptline);
                                                }
                                            }
                                        }
                                    } else if is_vertex_on(&ptline, !on_first) {
                                        sommet = ptline.clone();
                                        sommet.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                        add_vertex(l, &sommet);
                                        nbvtx += 1;
                                        // Nbvtx grows inside this loop when a vertex is added (as in OCCT).
                                        let mut k = 1;
                                        while k <= nbvtx {
                                            if k != ivtx {
                                                ptline = l.vertex(k).clone();
                                                if is_vertex_on(&ptline, on_first)
                                                    && identical(domain, &vtxref, &vertex_on(&ptline, on_first)?)?
                                                {
                                                    if ptline.tolerance() < vtx_tol {
                                                        ptline.set_tolerance(vtx_tol);
                                                    }
                                                    sommet = ptline.clone();
                                                    sommet.set_arc(on_first, Some(arc.clone()), paramarc, transline, transarc);
                                                    replace(l, k, &ptline);
                                                    add_vertex(l, &sommet);
                                                    nbvtx += 1;
                                                }
                                            }
                                            k += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    // A tangent zone with both ends treated would mark the WLine as having the arc; nbTreated is
                    // reset for every section point, so this never happens (kept as in OCCT).
                    if nb_treated == 2 {
                        if let Line::W(wl) = l {
                            if on_first {
                                wl.set_arc_on_s1(Some(arc.clone()));
                            } else {
                                wl.set_arc_on_s2(Some(arc.clone()));
                            }
                        }
                    }
                }
                indice_offset_periodic += 1;
                if !(surface_is_periodic && indice_offset_periodic <= max_periodic_idx) {
                    break;
                }
            }
            indice_offset_bi_periodic += 1;
            if !(surface_is_bi_periodic && indice_offset_bi_periodic <= 2) {
                break;
            }
        }
    }

    match l {
        Line::W(wlin) => {
            let (pu1, pv1) = periods(surf1, type_s1)?;
            let (pu2, pv2) = periods(surf2, type_s2)?;
            wlin.set_period(pu1, pv1, pu2, pv2);
            wlin.compute_vertex_parameters(tol)?;
        }
        Line::R(rlin) => rlin.compute_vertex_parameters(tol),
        _ => unreachable!(),
    }
    Ok(())
}

/// The periods PutVertexOnLine gives a walking line: 2 PI on the quadrics' periodic directions, otherwise the
/// period, or the range of a closed direction.
fn periods(s: &Surface, t: SurfaceType) -> Result<(f64, f64)> {
    Ok(match t {
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => (PI + PI, 0.0),
        SurfaceType::Torus => (PI + PI, PI + PI),
        _ => {
            let mut pu = 0.0;
            let mut pv = 0.0;
            if s.is_u_periodic()? {
                pu = s.u_period()?;
            } else if s.is_u_closed()? {
                pu = s.last_u_parameter() - s.first_u_parameter();
            }
            if s.is_v_periodic()? {
                pv = s.v_period()?;
            } else if s.is_v_closed()? {
                pv = s.last_v_parameter() - s.first_v_parameter();
            }
            (pu, pv)
        }
    })
}
