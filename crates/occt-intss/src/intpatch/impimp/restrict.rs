//! The restriction post-processing of IntPatch_ImpImpIntersection.cxx (OCCT 8.0.2): IntersectionWithAnArc,
//! Recadre, PutPointsOnLine, MultiplePoint, PointOnSecondDom, FindLine, SingleLine, ProcessSegments,
//! SquareDistance, IsRLineGood and ProcessRLine.
//!
//! Sequences are `Vec`s indexed with OCCT's 1-based numbers (`v[i - 1]`); handles of OCCT that several places
//! modify (the lines of `slin`) are the elements of `slin` themselves.

use super::search::{PathPoint, Segment};
use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::{HCurve2d, HVertexHandle, Surface};
use crate::intpatch::aline::ALine;
use crate::intpatch::line::{IType, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::rline::RLine;
use crate::intsurf::quadric::Quadric;
use crate::intsurf::util::make_transition;
use crate::intsurf::{Transition, TypeTrans};
use crate::{Error, Result};
use occt_geom::SurfaceType;
use occt_gp::{elclib, precision, Dir, Pnt, Pnt2d, Vec2d, Vec3};
use std::f64::consts::PI;
use std::sync::Arc;

const REAL_LAST: f64 = f64::MAX;
const REAL_FIRST: f64 = -f64::MAX;

/// Curve2d D1 as (P, V).
#[inline]
fn arc_d1(arc: &HCurve2d, u: f64) -> Result<(Pnt2d, Vec2d)> {
    let r = arc.d1(u)?;
    Ok((r.p, r.d1))
}

/// gp_Vec::SetLinearForm(A1, V1, A2, V2)
#[inline]
fn linear_form(a1: f64, v1: &Vec3, a2: f64, v2: &Vec3) -> Vec3 {
    let mut v = Vec3::default();
    v.set_linear_form_a2(a1, v1, a2, v2);
    v
}

/// IntSurf::MakeTransition with the gp_Vec normal converted to gp_Dir (callers guard |N|^2 >= 1e-16).
fn transition(tg_line: &Vec3, tg_arc: &Vec3, normal: &Vec3, tline: &mut Transition, tarc: &mut Transition) -> Result<()> {
    let n = Dir::from_vec(*normal)?;
    make_transition(tg_line, tg_arc, &n, tline, tarc);
    Ok(())
}

/// The transitions of a point on an arc: Undecided when the normal is null (a cone apex), MakeTransition
/// otherwise.
fn arc_transitions(tg_line: &Vec3, tg_arc: &Vec3, normal: &Vec3, tline: &mut Transition, tarc: &mut Transition) -> Result<()> {
    if normal.square_magnitude() < 1e-16 {
        tline.set_value_type(true, TypeTrans::Undecided);
        tarc.set_value_type(true, TypeTrans::Undecided);
        Ok(())
    } else {
        transition(tg_line, tg_arc, normal, tline, tarc)
    }
}

/// down_cast<IntPatch_ALine or IntPatch_GLine>(lin)->AddVertex(pnt) (RLine where OCCT tests for it).
fn add_vertex(lin: &mut Line, pnt: &Point) {
    match lin {
        Line::A(l) => l.add_vertex(pnt),
        Line::G(l) => l.add_vertex(pnt),
        Line::R(l) => l.add_vertex(pnt, false),
        Line::W(l) => l.add_vertex(pnt, false),
    }
}

/// down_cast<...>(lin)->Replace(k, pnt)
fn replace(lin: &mut Line, k: i32, pnt: &Point) {
    match lin {
        Line::A(l) => l.replace(k, pnt),
        Line::G(l) => l.replace(k, pnt),
        Line::R(l) => l.replace(k, pnt),
        Line::W(l) => l.replace(k, pnt),
    }
}

/// IntersectionWithAnArc: a crude search for the point of `alin` nearest to the arc (OCCT's own comment says
/// the distance computation is wrong; kept as is).
fn intersection_with_an_arc(
    psurf: &mut Pnt,
    alin: &ALine,
    para: &mut f64,
    thearc: &HCurve2d,
    theparameteronarc_io: &mut f64,
    thepointonarc: &mut Pnt,
    quad_surf: &Quadric,
    u0alin: f64,
    u1alin: f64,
) -> Result<bool> {
    let dtheta = (u1alin - u0alin) * 0.01;
    let mut du = 0.000000001;
    if du >= dtheta {
        du = dtheta / 2.0;
    }
    let mut distmin = REAL_LAST;
    let mut thetamin = 0.0;
    let mut theparameteronarc = *theparameteronarc_io;
    let mut theta_ = u0alin + dtheta;
    while theta_ <= u1alin - dtheta {
        let p = alin.value(theta_)?;
        let d = p.distance(psurf);
        if d < distmin {
            thetamin = theta_;
            distmin = d;
        }
        theta_ += dtheta;
    }

    let (mut bestpara, mut besttheta) = (0.0, 0.0);
    // initial distance
    let distinit = {
        let pp0 = alin.value(thetamin)?;
        let (ua0, va0) = quad_surf.parameters(&pp0);
        let (p2d, _d2d) = arc_d1(thearc, theparameteronarc)?;
        Vec2d::from_points(&Pnt2d::new(ua0, va0), &p2d).magnitude()
    };
    let mut theta = thetamin;
    let mut cpasok = true;
    let mut nbiter = 0;
    let drmax = (thearc.last_parameter() - thearc.first_parameter()) * 0.05;
    let damax = (u1alin - u0alin) * 0.05;
    let mut bestdist = REAL_LAST;

    loop {
        let pp0 = alin.value(theta)?;
        let pp1 = alin.value(theta + du)?;
        let (ua0, va0) = quad_surf.parameters(&pp0);
        let (ua1, va1) = quad_surf.parameters(&pp1);

        let mut d1a = Vec2d::new((ua1 - ua0) / du, (va1 - va0) / du);
        let (p2d, d2d) = arc_d1(thearc, theparameteronarc)?;
        let papr = Vec2d::from_points(&Pnt2d::new(ua0, va0), &p2d);

        let pbd = papr.magnitude();
        if bestdist > pbd {
            bestdist = pbd;
            bestpara = theparameteronarc;
            besttheta = theta;
        }

        d1a.set_coord(-d1a.x(), -d1a.y());

        let d = d1a.x() * d2d.y() - d1a.y() * d2d.x();
        let mut da = (-papr.x()) * d2d.y() - (-papr.y()) * d2d.x();
        let mut dr = d1a.x() * (-papr.y()) - d1a.y() * (-papr.x());
        if d.abs() > 1e-15 {
            da /= d;
            dr /= d;
        } else if papr.x().abs() > papr.y().abs() {
            let mut xx = papr.x();
            xx *= 0.5;
            if d1a.x() != 0.0 {
                da = -xx / d1a.x();
            }
            if d2d.x() != 0.0 {
                dr = -xx / d2d.x();
            }
        } else {
            let mut yy = papr.y();
            yy *= 0.5;
            if d1a.y() != 0.0 {
                da = -yy / d1a.y();
            }
            if d2d.y() != 0.0 {
                dr = -yy / d2d.y();
            }
        }

        if da < -damax {
            da = -damax;
        } else if da > damax {
            da = damax;
        }
        if dr < -drmax {
            dr = -drmax;
        } else if dr > drmax {
            dr = drmax;
        }

        if da.abs() < 1e-10 && dr.abs() < 1e-10 {
            *para = theta;
            *psurf = alin.value(*para)?;
            *theparameteronarc_io = theparameteronarc;
            *thepointonarc = alin.value(*para)?;
            return Ok(true);
        } else {
            theta += da;
            theparameteronarc += dr;
            if theparameteronarc > thearc.last_parameter() {
                theparameteronarc = thearc.last_parameter();
            }
            if theparameteronarc < thearc.first_parameter() {
                theparameteronarc = thearc.first_parameter();
            }
            if theta < u0alin {
                theta = u0alin;
            }
            if theta > u1alin - du {
                theta = u1alin - du - du;
            }
        }
        nbiter += 1;
        if !(cpasok && nbiter < 20) {
            break;
        }
        cpasok = true;
    }
    if bestdist < distinit {
        *para = besttheta;
        *psurf = alin.value(*para)?;
        *theparameteronarc_io = bestpara;
        *thepointonarc = alin.value(*para)?;
        return Ok(true);
    }
    Ok(false)
}

/// (U periodic, V periodic) as Recadre sees a surface type.
fn periodicity(t: SurfaceType) -> (bool, bool) {
    match t {
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => (true, false),
        SurfaceType::Torus => (true, true),
        _ => (false, false),
    }
}

/// One periodic parameter of Recadre: moved by 2*PI towards the middle of [f, l].
fn recadre_one(x: &mut f64, f: f64, l: f64) {
    let lmf = PI + PI;
    let fpls2 = 0.5 * (f + l);
    while (*x < f) && ((fpls2 - *x) > (*x + lmf - fpls2)) {
        *x += lmf;
    }
    while (*x > l) && ((*x - fpls2) > (fpls2 - (*x - lmf))) {
        *x -= lmf;
    }
}

/// Recadre: brings the parameters of periodic directions into (or towards) the surfaces' domains.
fn recadre(hs1: &Surface, hs2: &Surface, u1: &mut f64, v1: &mut f64, u2: &mut f64, v2: &mut f64) -> Result<()> {
    let (s1u, s1v) = periodicity(hs1.get_type()?);
    let (s2u, s2v) = periodicity(hs2.get_type()?);
    if s1u {
        recadre_one(u1, hs1.first_u_parameter(), hs1.last_u_parameter());
    }
    if s1v {
        recadre_one(v1, hs1.first_v_parameter(), hs1.last_v_parameter());
    }
    if s2u {
        recadre_one(u2, hs2.first_u_parameter(), hs2.last_u_parameter());
    }
    if s2v {
        recadre_one(v2, hs2.first_v_parameter(), hs2.last_v_parameter());
    }
    Ok(())
}

/// The arc tangent at a point on a restriction: (Vtgrst, d1u, d1v).
fn arc_tangent(quad: &Quadric, arc: &HCurve2d, param: f64) -> Result<(Pnt2d, Vec3, Vec3, Vec3)> {
    let (p2d, d2d) = arc_d1(arc, param)?;
    let (_ptbid, d1u, d1v) = quad.d1(p2d.x(), p2d.y());
    let vtgrst = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
    Ok((p2d, vtgrst, d1u, d1v))
}

/// PutPointsOnLine: puts the points found on the restrictions (`listpnt`) on the intersection lines, with
/// their transitions.
pub(super) fn put_points_on_line(
    s1: &Surface,
    s2: &Surface,
    listpnt: &[PathPoint],
    slin: &mut [Line],
    on_first: bool,
    domain: &TopolTool,
    quad_surf: &Quadric,
    other_quad: &Quadric,
    multpoint: bool,
    tolarc: f64,
) -> Result<()> {
    let nbpnt = listpnt.len();
    let nblin = slin.len();
    if nblin == 0 || nbpnt == 0 {
        return Ok(());
    }

    let mut normale;
    let mut vtgint = Vec3::default();
    let mut vtgrst;
    let mut d1u;
    let mut d1v;
    let mut p2d;
    let mut transline = Transition::default();
    let mut transarc = Transition::default();
    let mut solpnt = Point::new();
    // kept from one point to the next, as in OCCT
    let mut vtx: Option<HVertexHandle> = None;

    let mut used_line = vec![0i32; nblin + 1];
    let mut done = vec![0i32; nbpnt + 1];

    for i in 1..=nbpnt {
        if done[i] == 1 {
            continue;
        }
        let mut currentpointonrst = &listpnt[i - 1];
        let mut psurf = *currentpointonrst.value();
        let mut tolerance;

        for u in used_line.iter_mut() {
            *u = 0;
        }

        let mut goon = true;
        if multpoint {
            normale = quad_surf.normale(&psurf)?;
            let currentarc = currentpointonrst.arc().clone();
            let currentparameter = currentpointonrst.parameter();
            let (_p2d, _vtgrst, _d1u, _d1v) = arc_tangent(quad_surf, &currentarc, currentparameter)?;
            goon = multiple_point(listpnt, domain, quad_surf, &normale, slin, &mut done, &mut used_line, i, on_first, tolarc)?;
        }
        if !goon {
            continue;
        }
        for indiceline in 1..=slin.len() {
            if used_line[indiceline] != 0 {
                continue;
            }
            let mut linenumber = indiceline;

            // the points may have moved: start again from the original one
            currentpointonrst = &listpnt[i - 1];
            let currentarc = currentpointonrst.arc().clone();
            let mut currentparameter = currentpointonrst.parameter();
            psurf = *currentpointonrst.value();
            tolerance = currentpointonrst.tolerance();

            // OCC4455
            if !currentpointonrst.is_new() {
                let a_vtx = currentpointonrst.vertex()?;
                let a_vtx_tol = a_vtx.resolution();
                let a_tol_ang = 0.01 * tolerance;
                tolerance = tolerance.max(a_vtx_tol);
                let a_norm1 = quad_surf.normale(&psurf)?;
                let a_norm2 = other_quad.normale(&psurf)?;
                if a_norm1.magnitude() > occt_gp::gp::resolution() && a_norm2.magnitude() > occt_gp::gp::resolution() {
                    if a_norm1.is_parallel(&a_norm2, a_tol_ang)? {
                        tolerance = tolerance.sqrt();
                    }
                }
            }
            let mut pointonarc = Pnt::default();
            vtgint.set_coord(0.0, 0.0, 0.0);
            let mut a_vert_tol = tolarc;
            let mut lparams: Vec<f64> = Vec::new();
            let linefound = find_line(
                &mut psurf,
                slin,
                tolerance,
                &mut lparams,
                &mut vtgint,
                &mut linenumber,
                indiceline,
                &currentarc,
                &mut currentparameter,
                &mut pointonarc,
                quad_surf,
                other_quad,
                &mut a_vert_tol,
            )?;
            if linefound {
                normale = quad_surf.normale(&psurf)?;
                let currentarc = currentpointonrst.arc().clone();
                let t = arc_tangent(quad_surf, &currentarc, currentparameter)?;
                p2d = t.0;
                vtgrst = t.1;
                d1u = t.2;
                d1v = t.3;

                let the_type = slin[linenumber - 1].arc_type();

                if !on_first {
                    // match the points on the domain of the first surface with those on the second's
                    goon = point_on_second_dom(
                        listpnt,
                        domain,
                        quad_surf,
                        &normale,
                        &vtgint,
                        &mut slin[linenumber - 1],
                        &mut done,
                        i,
                        a_vert_tol,
                    )?;
                }

                if goon {
                    // the vertex keeps the input tolerance, not the one FindLine used
                    solpnt.set_value_tol(&psurf, a_vert_tol, false);

                    let mut u1 = p2d.x();
                    let mut v1 = p2d.y();
                    let (mut u2, mut v2) = other_quad.parameters(&psurf);

                    if on_first {
                        recadre(s1, s2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                        solpnt.set_parameters(u1, v1, u2, v2);
                    } else {
                        recadre(s1, s2, &mut u2, &mut v2, &mut u1, &mut v1)?;
                        solpnt.set_parameters(u2, v2, u1, v1);
                    }

                    if !currentpointonrst.is_new() {
                        vtx = Some(currentpointonrst.vertex()?.clone());
                        solpnt.set_vertex(on_first, vtx.clone());
                    }

                    arc_transitions(&vtgint, &vtgrst, &normale, &mut transline, &mut transarc)?;
                    solpnt.set_arc(on_first, Some(currentarc.clone()), currentparameter, transline, transarc);

                    let lin = &mut slin[linenumber - 1];
                    if currentpointonrst.is_new()
                        && holds_vertex_of_arc(
                            lin,
                            on_first,
                            &currentarc,
                            &psurf,
                            currentpointonrst.tolerance(),
                        )
                    {
                        // the same contact as a vertex of its arc already on the line: see holds_vertex_of_arc
                        done[i] = 1;
                        continue;
                    }
                    for &p in &lparams {
                        solpnt.set_parameter(p);
                        if the_type == IType::Analytic {
                            lin.as_aline_mut().ok_or(Error::TypeMismatch("IntPatch_ALine"))?.add_vertex(&solpnt);
                        } else {
                            lin.as_gline_mut().ok_or(Error::TypeMismatch("IntPatch_GLine"))?.add_vertex(&solpnt);
                        }
                    }

                    done[i] = 1;

                    if goon {
                        for k in (i + 1)..=nbpnt {
                            if done[k] == 1 {
                                continue;
                            }
                            currentpointonrst = &listpnt[k - 1];
                            if currentpointonrst.is_new() {
                                continue;
                            }
                            let vtxbis = currentpointonrst.vertex()?.clone();
                            let Some(v) = vtx.as_ref() else { continue };
                            if domain.identical(v, &vtxbis) {
                                solpnt.set_vertex(on_first, Some(vtxbis));
                                solpnt.set_tolerance(tolarc);
                                let currentarc = currentpointonrst.arc().clone();
                                let currentparameter = currentpointonrst.parameter();
                                let (_p, d2d) = arc_d1(&currentarc, currentparameter)?;
                                vtgrst = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                arc_transitions(&vtgint, &vtgrst, &normale, &mut transline, &mut transarc)?;
                                solpnt.set_arc(on_first, Some(currentarc), currentparameter, transline, transarc);
                                add_vertex(lin, &solpnt);
                                done[k] = 1;
                            }
                        }
                    }
                }
            } else {
                done[i] = 1; // should test IsNew and act accordingly
            }
        }
    }
    Ok(())
}

/// Whether `lin` already has a vertex at a vertex of `arc` (on the side `on_first`) within `tol` of `p`.
///
/// A root found on a restriction and kept as a new point carries the tolerance SearchOnBoundaries gives it,
/// a thousand times the boundary tolerance: that is all it knows of where the root lies. Where the arc meets
/// the other surface tangentially at its own vertex, the root lands well inside that tolerance of the vertex
/// but farther than the vertex's own (3.6e-6 from the corner, on a radius 3, where the end of one ball sweep
/// touches the next one's cylinder along a generator), and OCCT 8.0.2 puts both on the line. The section
/// edge then ends in two vertices with a micro edge between them that no shell closes, and the boolean of
/// consecutive moves loses its joint. Departure: such a root is that vertex's contact and is not put on the
/// line again.
fn holds_vertex_of_arc(lin: &Line, on_first: bool, arc: &HCurve2d, p: &Pnt, tol: f64) -> bool {
    let vertices: Vec<&Point> = match lin {
        Line::G(g) => (1..=g.nb_vertex()).map(|k| g.vertex(k)).collect(),
        Line::A(a) => (1..=a.nb_vertex()).map(|k| a.vertex(k)).collect(),
        _ => return false,
    };
    vertices.into_iter().any(|v| {
        let is_vertex = if on_first {
            v.is_vertex_on_s1()
        } else {
            v.is_vertex_on_s2()
        };
        is_vertex
            && crate::intpatch::point::same_arc(v.arc(on_first), Some(arc))
            && v.value().distance(p) <= tol
    })
}

/// MultiplePoint: the treatment of "multiple" points.
fn multiple_point(
    listpnt: &[PathPoint],
    domain: &TopolTool,
    quad_surf: &Quadric,
    normale: &Vec3,
    slin: &mut [Line],
    done: &mut [i32],
    used_line: &mut [i32],
    index: usize,
    on_first: bool,
    the_toler: f64,
) -> Result<bool> {
    let nblin = slin.len();
    let nbpnt = listpnt.len();
    let currentpointonrst = &listpnt[index - 1];
    let point = *currentpointonrst.value();
    let mut localdone = vec![0i32; nbpnt + 1];
    localdone[1..=nbpnt].copy_from_slice(&done[1..=nbpnt]);

    let mut transline = Transition::default();
    let mut transarc = Transition::default();
    let mut vtx: Option<HVertexHandle> = None;
    let mut paraint = 0.0;
    let mut vtgint = Vec3::default();
    let mut retvalue = true;

    for ii in 1..=nblin {
        
        let nbvtx = slin[ii - 1].nb_vertex();
        let mut jj = 1;
        while jj <= nbvtx {
            let mut intpt = slin[ii - 1].vertex(jj).clone();
            if intpt.is_multiple() && ((on_first && !intpt.is_on_dom_s1()) || (!on_first && !intpt.is_on_dom_s2())) {
                if point.distance(intpt.value()) <= intpt.tolerance() {
                    retvalue = false;
                    let on_line = single_line(&point, &slin[ii - 1], intpt.tolerance(), &mut paraint, &mut vtgint)?;
                    if !on_line {
                        return Ok(false); // should not happen
                    }
                    let goon;
                    if !currentpointonrst.is_new() {
                        goon = true;
                        vtx = Some(currentpointonrst.vertex()?.clone());
                        intpt.set_vertex(on_first, vtx.clone());
                    } else {
                        goon = false;
                    }
                    let currentarc = currentpointonrst.arc().clone();
                    let currentparameter = currentpointonrst.parameter();
                    let (_p2d, vtgrst, d1u, d1v) = arc_tangent(quad_surf, &currentarc, currentparameter)?;

                    // a null normal (cone apex) simulates an UNKNOWN transition
                    arc_transitions(&vtgint, &vtgrst, normale, &mut transline, &mut transarc)?;

                    intpt.set_value(&point);
                    intpt.set_arc(on_first, Some(currentarc), currentparameter, transline, transarc);
                    intpt.set_tolerance(the_toler);

                    replace(&mut slin[ii - 1], jj, &intpt);
                    localdone[index] = 1;
                    if goon {
                        for k in (index + 1)..=nbpnt {
                            if done[k] == 1 {
                                continue;
                            }
                            let otherpt = &listpnt[k - 1];
                            if otherpt.is_new() {
                                continue;
                            }
                            let vtxbis = otherpt.vertex()?.clone();
                            if domain.identical(vtx.as_ref().expect("set when goon"), &vtxbis) {
                                intpt.set_vertex(on_first, Some(vtxbis));
                                let currentarc = otherpt.arc().clone();
                                let currentparameter = otherpt.parameter();
                                let (_p, d2d) = arc_d1(&currentarc, currentparameter)?;
                                let vtgrst = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                arc_transitions(&vtgint, &vtgrst, normale, &mut transline, &mut transarc)?;
                                intpt.set_arc(on_first, Some(currentarc), currentparameter, transline, transarc);
                                intpt.set_tolerance(the_toler);
                                add_vertex(&mut slin[ii - 1], &intpt);
                                used_line[ii] = 1;
                                retvalue = true;
                                localdone[k] = 1;
                            }
                        }
                    }
                }
                jj += 1;
            } else {
                jj += 1;
            }
        }
    }
    done[1..=nbpnt].copy_from_slice(&localdone[1..=nbpnt]);
    Ok(retvalue)
}

/// PointOnSecondDom: duplicates the points on the domain of the other surface.
fn point_on_second_dom(
    listpnt: &[PathPoint],
    domain: &TopolTool,
    quad_surf: &Quadric,
    normale: &Vec3,
    vtgint: &Vec3,
    lin: &mut Line,
    done: &mut [i32],
    index: usize,
    the_toler: f64,
) -> Result<bool> {
    let nbpnt = listpnt.len();
    let mut currentpointonrst = &listpnt[index - 1];
    let mut transline = Transition::default();
    let mut transarc = Transition::default();
    let mut vtx: Option<HVertexHandle> = None;
    let mut retvalue = true;

    let mut nbvtx = lin.nb_vertex();
    let mut jj = 1;
    while jj <= nbvtx {
        let mut intpt = lin.vertex(jj).clone();
        if !intpt.is_on_dom_s2() {
            if currentpointonrst.value().distance(intpt.value()) <= intpt.tolerance() {
                retvalue = false;
                let goon;
                if !currentpointonrst.is_new() {
                    goon = true;
                    vtx = Some(currentpointonrst.vertex()?.clone());
                    intpt.set_vertex(false, vtx.clone());
                } else {
                    goon = false;
                }
                let currentarc = currentpointonrst.arc().clone();
                let currentparameter = currentpointonrst.parameter();
                let (_p2d, vtgrst, d1u, d1v) = arc_tangent(quad_surf, &currentarc, currentparameter)?;
                arc_transitions(vtgint, &vtgrst, normale, &mut transline, &mut transarc)?;
                intpt.set_arc(false, Some(currentarc), currentparameter, transline, transarc);
                intpt.set_tolerance(the_toler);

                replace(lin, jj, &intpt);
                done[index] = 1;

                if goon {
                    for k in (index + 1)..=nbpnt {
                        if done[k] == 1 {
                            continue;
                        }
                        currentpointonrst = &listpnt[k - 1];
                        if currentpointonrst.is_new() {
                            continue;
                        }
                        let vtxbis = currentpointonrst.vertex()?.clone();
                        if domain.identical(vtx.as_ref().expect("set when goon"), &vtxbis) {
                            intpt.set_vertex(false, Some(vtxbis));
                            let currentarc = currentpointonrst.arc().clone();
                            let currentparameter = currentpointonrst.parameter();
                            let (_p, d2d) = arc_d1(&currentarc, currentparameter)?;
                            let vtgrst = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                            arc_transitions(vtgint, &vtgrst, normale, &mut transline, &mut transarc)?;
                            intpt.set_arc(false, Some(currentarc), currentparameter, transline, transarc);
                            intpt.set_tolerance(the_toler);
                            add_vertex(lin, &intpt);
                            done[k] = 1;
                        }
                    }
                }
                jj += 1;
            } else {
                jj += 1;
            }
        } else {
            jj += 1;
        }
        nbvtx = lin.nb_vertex();
    }
    Ok(retvalue)
}

/// FindLine: finds the intersection line through Psurf; returns its index, the parameter(s) of the point on it
/// and the tangent.
fn find_line(
    psurf: &mut Pnt,
    slin: &[Line],
    tol: f64,
    the_lparams: &mut Vec<f64>,
    vtgtint: &mut Vec3,
    the_line_idx: &mut usize,
    only_this_line: usize,
    thearc: &HCurve2d,
    theparameteronarc: &mut f64,
    thepointonarc: &mut Pnt,
    quad_surf1: &Quadric,
    quad_surf2: &Quadric,
    the_output_toler: &mut f64,
) -> Result<bool> {
    if (quad_surf1.distance(psurf) > tol) || (quad_surf2.distance(psurf) > tol) {
        return Ok(false);
    }
    let a_sq_tol = tol * tol;
    let mut a_sq_dist_min = REAL_LAST;
    let mut a_sq_dist;
    let mut para = 0.0;
    let mut pt;
    let mut a_para_int = REAL_LAST;
    let mut nblin = slin.len();
    let mut i = 1;
    while i <= nblin {
        if only_this_line != 0 {
            i = only_this_line;
            nblin = 0;
        }
        let lin = &slin[i - 1];
        let typarc = lin.arc_type();
        let (lower, upper);
        if typarc == IType::Analytic {
            let al = lin.as_aline().ok_or(Error::TypeMismatch("IntPatch_ALine"))?;
            lower = al.first_parameter()?.0;
            upper = al.last_parameter()?.0;
        } else {
            let gl = lin.as_gline().ok_or(Error::TypeMismatch("IntPatch_GLine"))?;
            lower = if gl.has_first_point() { gl.first_point()?.parameter_on_line() } else { REAL_FIRST };
            upper = if gl.has_last_point() { gl.last_point()?.parameter_on_line() } else { REAL_LAST };
        }

        match typarc {
            IType::Lin => {
                let l = lin.as_gline().unwrap().line()?;
                para = elclib::parameter_lin(&l, psurf);
                if para <= upper && para >= lower {
                    pt = elclib::value_lin(para, &l);
                    a_sq_dist = psurf.square_distance(&pt);
                    if (a_sq_dist < a_sq_tol) && (a_sq_dist < a_sq_dist_min) {
                        a_sq_dist_min = a_sq_dist;
                        a_para_int = para;
                        *the_line_idx = i;
                    }
                }
            }
            IType::Circle | IType::Ellipse => {
                let gl = lin.as_gline().unwrap();
                let (c, e) = if typarc == IType::Circle { (Some(gl.circle()?), None) } else { (None, Some(gl.ellipse()?)) };
                para = match (&c, &e) {
                    (Some(c), _) => elclib::parameter_circ(c, psurf),
                    (_, Some(e)) => elclib::parameter_elips(e, psurf),
                    _ => unreachable!(),
                };
                if (para <= upper && para >= lower)
                    || (para + 2. * PI <= upper && para + 2. * PI >= lower)
                    || (para - 2. * PI <= upper && para - 2. * PI >= lower)
                {
                    pt = match (&c, &e) {
                        (Some(c), _) => elclib::value_circ(para, c),
                        (_, Some(e)) => elclib::value_elips(para, e),
                        _ => unreachable!(),
                    };
                    a_sq_dist = psurf.square_distance(&pt);
                    if (a_sq_dist < a_sq_tol) && (a_sq_dist < a_sq_dist_min) {
                        a_sq_dist_min = a_sq_dist;
                        a_para_int = para;
                        *the_line_idx = i;
                    }
                }
            }
            IType::Parabola => {
                // ElCLib's parameter on a parabola is poor for sharp parabolas: refine it (Newton on the distance).
                let parab = lin.as_gline().unwrap().parabola()?;
                para = elclib::parameter_parab(&parab, psurf);
                if para <= upper && para >= lower {
                    let mut amelioration = 0;
                    loop {
                        let parabis = para + 0.0000001;
                        pt = elclib::value_parab(para, &parab);
                        a_sq_dist = psurf.square_distance(&pt);
                        let ptbis = elclib::value_parab(parabis, &parab);
                        let distbis = psurf.distance(&ptbis);
                        let a_dist = a_sq_dist.sqrt();
                        let ddist = distbis - a_dist;
                        if (a_sq_dist < a_sq_tol) && (a_sq_dist < a_sq_dist_min) {
                            a_sq_dist_min = a_sq_dist;
                            a_para_int = para;
                            *the_line_idx = i;
                        }
                        if a_sq_dist < precision::square_p_confusion() {
                            amelioration = 100;
                        }
                        if ddist > 1.0e-9 || ddist < -1.0e-9 {
                            para = para - a_dist * (parabis - para) / ddist;
                        } else {
                            amelioration = 100;
                        }
                        amelioration += 1;
                        if amelioration >= 5 {
                            break;
                        }
                    }
                }
            }
            IType::Hyperbola => {
                let h = lin.as_gline().unwrap().hyperbola()?;
                para = elclib::parameter_hypr(&h, psurf);
                if para <= upper && para >= lower {
                    pt = elclib::value_hypr(para, &h);
                    a_sq_dist = psurf.square_distance(&pt);
                    if (a_sq_dist < a_sq_tol) && (a_sq_dist < a_sq_dist_min) {
                        a_sq_dist_min = a_sq_dist;
                        a_para_int = para;
                        *the_line_idx = i;
                    }
                }
            }
            IType::Analytic => {
                let alin = lin.as_aline().unwrap();
                let lparams = alin.find_parameter(psurf)?;
                if !lparams.is_empty() {
                    // the distances found are already within FindParameter's internal tolerance
                    a_sq_dist = REAL_LAST;
                    for &p in &lparams {
                        pt = alin.value(p)?;
                        let a_sq_d = psurf.square_distance(&pt);
                        if a_sq_d < a_sq_dist {
                            a_sq_dist = a_sq_d;
                        }
                    }
                    if a_sq_dist < a_sq_dist_min {
                        a_sq_dist_min = a_sq_dist;
                        *the_lparams = lparams;
                        *the_line_idx = i;
                    }
                } else {
                    // not found by projection: try the intersection with the restriction in 2D
                    let mut theparamonarc = *theparameteronarc;
                    let mut copie_psurf = *psurf;
                    let intersect_is_ok = intersection_with_an_arc(
                        &mut copie_psurf,
                        alin,
                        &mut para,
                        thearc,
                        &mut theparamonarc,
                        thepointonarc,
                        quad_surf1,
                        lower,
                        upper,
                    )?;
                    a_sq_dist = copie_psurf.square_distance(psurf);
                    if intersect_is_ok {
                        if a_sq_dist < a_sq_tol {
                            *theparameteronarc = theparamonarc;
                            *psurf = *thepointonarc;
                            a_sq_dist_min = a_sq_dist;
                            the_lparams.push(para);
                            *the_line_idx = i;
                        }
                    }
                }
            }
            IType::Walking | IType::Restriction => {}
        }
        i += 1;
    }

    if a_sq_dist_min == REAL_LAST {
        return Ok(false);
    }
    *the_output_toler = the_output_toler.max(a_sq_dist_min.sqrt());

    let lin = &slin[*the_line_idx - 1];
    match lin.arc_type() {
        IType::Lin => {
            the_lparams.push(a_para_int);
            *vtgtint = Vec3::from_dir(lin.as_gline().unwrap().line()?.direction());
        }
        IType::Circle => {
            the_lparams.push(a_para_int);
            *vtgtint = elclib::dn_circ(a_para_int, &lin.as_gline().unwrap().circle()?, 1);
        }
        IType::Ellipse => {
            the_lparams.push(a_para_int);
            *vtgtint = elclib::dn_elips(a_para_int, &lin.as_gline().unwrap().ellipse()?, 1);
        }
        IType::Parabola => {
            the_lparams.push(a_para_int);
            *vtgtint = elclib::dn_parab(a_para_int, &lin.as_gline().unwrap().parabola()?, 1);
        }
        IType::Hyperbola => {
            the_lparams.push(a_para_int);
            *vtgtint = elclib::dn_hypr(a_para_int, &lin.as_gline().unwrap().hyperbola()?, 1);
        }
        IType::Analytic => {
            // NCollection_List::Last() on an empty list is undefined in OCCT; it cannot be empty here.
            let last = *the_lparams.last().ok_or(Error::NotDone("FindLine"))?;
            match lin.as_aline().unwrap().d1(last)? {
                (_, Some(v)) => *vtgtint = v,
                // since fix #29807 singularities are left to IntPatch_SpecialPoints
                (_, None) => vtgtint.set_coord(0.0, 0.0, 0.0),
            }
        }
        IType::Walking | IType::Restriction => {}
    }
    Ok(true)
}

/// SingleLine: projects Psurf on `lin`; false when the projection is farther than Tol.
fn single_line(psurf: &Pnt, lin: &Line, tol: f64, paraint: &mut f64, vtgtint: &mut Vec3) -> Result<bool> {
    let typarc = lin.arc_type();
    let mut parproj = 0.0;
    let mut tgint = Vec3::default();
    let mut ptproj = Pnt::default();
    match typarc {
        IType::Lin => {
            let l = lin.as_gline().unwrap().line()?;
            parproj = elclib::parameter_lin(&l, psurf);
            (ptproj, tgint) = elclib::d1_lin(parproj, &l);
        }
        IType::Circle => {
            let c = lin.as_gline().unwrap().circle()?;
            parproj = elclib::parameter_circ(&c, psurf);
            (ptproj, tgint) = elclib::d1_circ(parproj, &c);
        }
        IType::Ellipse => {
            let c = lin.as_gline().unwrap().ellipse()?;
            parproj = elclib::parameter_elips(&c, psurf);
            (ptproj, tgint) = elclib::d1_elips(parproj, &c);
        }
        IType::Parabola => {
            let c = lin.as_gline().unwrap().parabola()?;
            parproj = elclib::parameter_parab(&c, psurf);
            (ptproj, tgint) = elclib::d1_parab(parproj, &c);
        }
        IType::Hyperbola => {
            let c = lin.as_gline().unwrap().hyperbola()?;
            parproj = elclib::parameter_hypr(&c, psurf);
            (ptproj, tgint) = elclib::d1_hypr(parproj, &c);
        }
        IType::Analytic => {
            let alin = lin.as_aline().unwrap();
            let lparams = alin.find_parameter(psurf)?;
            if let Some(&last) = lparams.last() {
                ptproj = *psurf;
                parproj = last;
                match alin.d1(parproj)? {
                    (_, Some(v)) => tgint = v,
                    (_, None) => tgint.set_coord(0.0, 0.0, 0.0),
                }
            } else {
                return Ok(false);
            }
        }
        IType::Walking | IType::Restriction => {}
    }
    if psurf.distance(&ptproj) <= tol {
        *paraint = parproj;
        *vtgtint = tgint;
        Ok(true)
    } else {
        Ok(false)
    }
}

/// The transitions of a vertex at a segment end: recomputed on each domain the vertex lies on.
fn segment_end_vertex(
    ptvtx: &Point,
    param: f64,
    arc_ref: &HCurve2d,
    on_first: bool,
    quad1: &Quadric,
    quad2: &Quadric,
    trest: &mut Transition,
    tarc: &mut Transition,
) -> Result<Point> {
    let mut newptvtx = ptvtx.clone();
    newptvtx.set_parameter(param);
    let (p2d, d2d) = arc_d1(arc_ref, param)?;
    let (_v, d1u, d1v) = if on_first { quad1.d1(p2d.x(), p2d.y()) } else { quad2.d1(p2d.x(), p2d.y()) };
    let tgline = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
    for (on1, quad) in [(true, quad1), (false, quad2)] {
        let on_dom = if on1 { ptvtx.is_on_dom_s1() } else { ptvtx.is_on_dom_s2() };
        if !on_dom {
            continue;
        }
        let thearc = ptvtx.arc(on1).cloned();
        let prm = if on1 { ptvtx.parameter_on_arc1()? } else { ptvtx.parameter_on_arc2()? };
        let arc = thearc.as_ref().ok_or(Error::Domain("IntPatch_Point::ArcOnS"))?;
        let (p2d, d2d) = arc_d1(arc, prm)?;
        let (_v, d1u, d1v) = quad.d1(p2d.x(), p2d.y());
        let tgarc = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
        let norm = d1u.crossed(&d1v);
        arc_transitions(&tgline, &tgarc, &norm, trest, tarc)?;
        newptvtx.set_arc(on1, thearc, prm, *trest, *tarc);
    }
    Ok(newptvtx)
}

/// ProcessSegments: a restriction line for each arc segment that lies on the other surface.
pub(super) fn process_segments(
    listedg: &[Segment],
    slin: &mut Vec<Line>,
    quad1: &Quadric,
    quad2: &Quadric,
    on_first: bool,
    tol_arc: f64,
) -> Result<()> {
    let mut ptvtx = Point::new();
    let (mut paramf, mut paraml) = (0.0, 0.0);
    // TRest/TArc live across segments as in OCCT (SetValue keeps the fields it does not set)
    let mut trest = Transition::default();
    let mut tarc = Transition::default();

    let new_rline = |trans: LineTrans, arc: &HCurve2d| {
        let mut r = RLine::new(false, trans);
        if on_first {
            r.set_arc_on_s1(Some(arc.clone()));
        } else {
            r.set_arc_on_s2(Some(arc.clone()));
        }
        r
    };

    for thesegsol in listedg {
        let mut edge_degenere = false;
        let arc_ref = thesegsol.curve().clone();
        let mut rline;

        let mut dofirst = false;
        let mut dolast = false;
        let mut procf = false;
        let mut procl = false;
        let mut pstartf: Option<&PathPoint> = None;
        let mut pstartl: Option<&PathPoint> = None;

        if thesegsol.has_first_point() {
            dofirst = true;
            let p = thesegsol.first_point()?;
            paramf = p.parameter();
            pstartf = Some(p);
        }
        if thesegsol.has_last_point() {
            dolast = true;
            let p = thesegsol.last_point()?;
            paraml = p.parameter();
            pstartl = Some(p);
        }

        if dofirst && dolast {
            // the transition of the line
            let (p2d, d2d) = arc_d1(&arc_ref, 0.5 * (paramf + paraml))?;
            let (valpt, mut d1u, d1v) = if on_first { quad1.d1(p2d.x(), p2d.y()) } else { quad2.d1(p2d.x(), p2d.y()) };
            let tgline = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);

            if d1u.magnitude() < 1e-7 {
                // degenerated edge?
                edge_degenere = true;
                for edg in 0..=10 {
                    let (p2d, _d2d) = arc_d1(&arc_ref, paramf + (paraml - paramf) * edg as f64 * 0.1)?;
                    (_, d1u, _) = if on_first { quad1.d1(p2d.x(), p2d.y()) } else { quad2.d1(p2d.x(), p2d.y()) };
                    if d1u.magnitude() > 1e-7 {
                        edge_degenere = false;
                    }
                }
                rline = new_rline(LineTrans::Undecided, &arc_ref);
            } else {
                let norm2 = quad2.normale(&valpt)?;
                let norm1 = quad1.normale(&valpt)?;
                let (t1, t2) = if tgline.dot_cross(&norm2, &norm1) > 0.000000001 {
                    (TypeTrans::Out, TypeTrans::In)
                } else if tgline.dot_cross(&norm2, &norm1) < -0.000000001 {
                    (TypeTrans::In, TypeTrans::Out)
                } else {
                    (TypeTrans::Undecided, TypeTrans::Undecided)
                };
                rline = new_rline(LineTrans::Trans(t1, t2), &arc_ref);
            }
        } else {
            rline = new_rline(LineTrans::Undecided, &arc_ref);
        }

        if dofirst || dolast {
            let nblines = slin.len();
            for j in 1..=nblines {
                let slinj = &mut slin[j - 1];
                let nbpts = slinj.nb_vertex();
                for k in 1..=nbpts {
                    ptvtx = slinj.vertex(k).clone();
                    if !edge_degenere && dofirst {
                        let pf = pstartf.unwrap();
                        if ptvtx.value().distance(pf.value()) <= tol_arc {
                            ptvtx.set_multiple(true);
                            ptvtx.set_tolerance(tol_arc);
                            replace(slinj, k, &ptvtx);
                            let newptvtx = segment_end_vertex(&ptvtx, paramf, &arc_ref, on_first, quad1, quad2, &mut trest, &mut tarc)?;
                            rline.add_vertex(&newptvtx, false);
                            if !procf {
                                procf = true;
                                rline.set_first_point(rline.nb_vertex());
                            }
                        }
                    }
                    if !edge_degenere && dolast {
                        let pl = pstartl.unwrap();
                        if ptvtx.value().distance(pl.value()) <= tol_arc {
                            ptvtx.set_multiple(true);
                            ptvtx.set_tolerance(tol_arc);
                            replace(slinj, k, &ptvtx);
                            let newptvtx = segment_end_vertex(&ptvtx, paraml, &arc_ref, on_first, quad1, quad2, &mut trest, &mut tarc)?;
                            rline.add_vertex(&newptvtx, false);
                            if !procl {
                                procl = true;
                                rline.set_last_point(rline.nb_vertex());
                            }
                        }
                    }
                }
                // a start/end point found on one line is not processed again (multiple point)
                if procf {
                    dofirst = false;
                }
                if procl {
                    dolast = false;
                }
            }
        }
        // the start/end points not found on an intersection line still go on the restriction line
        if dofirst {
            let pf = pstartf.unwrap();
            ptvtx.set_value_tol(pf.value(), pf.tolerance(), false);
            let (u1, v1) = quad1.parameters(pf.value());
            let (u2, v2) = quad2.parameters(pf.value());
            ptvtx.set_parameters(u1, v1, u2, v2);
            ptvtx.set_parameter(paramf);
            if !pf.is_new() {
                ptvtx.set_vertex(on_first, Some(pf.vertex()?.clone()));
                ptvtx.set_arc(on_first, Some(pf.arc().clone()), pf.parameter(), Transition::default(), Transition::default());
            }
            rline.add_vertex(&ptvtx, false);
            rline.set_first_point(rline.nb_vertex());
        }
        if dolast {
            let pl = pstartl.unwrap();
            ptvtx.set_value_tol(pl.value(), pl.tolerance(), false);
            let (u1, v1) = quad1.parameters(pl.value());
            let (u2, v2) = quad2.parameters(pl.value());
            ptvtx.set_parameters(u1, v1, u2, v2);
            ptvtx.set_parameter(paraml);
            if !pl.is_new() {
                ptvtx.set_vertex(on_first, Some(pl.vertex()?.clone()));
                ptvtx.set_arc(on_first, Some(pl.arc().clone()), pl.parameter(), Transition::default(), Transition::default());
            }
            rline.add_vertex(&ptvtx, false);
            rline.set_last_point(rline.nb_vertex());
        }
        slin.push(Line::R(rline));
    }
    Ok(())
}

/// SquareDistance(GLine, P, Extrema): the squared distance from P to the conic of the line.
fn square_distance(gline: &crate::intpatch::gline::GLine, p: &Pnt, extr: &mut Option<super::extpc::ConicExtPC>) -> Result<f64> {
    let mut a_sq_dist = REAL_LAST;
    match gline.arc_type() {
        IType::Lin => a_sq_dist = gline.line()?.square_distance(p),
        IType::Circle => a_sq_dist = gline.circle()?.square_distance(p),
        _ => {
            let Some(e) = extr.as_mut() else { return Ok(a_sq_dist) };
            let ext = e.perform(p)?;
            if ext.is_empty() {
                // lines are not overlapped
                return Ok(a_sq_dist);
            }
            a_sq_dist = ext[0];
            for &d in &ext[1..] {
                if d < a_sq_dist {
                    a_sq_dist = d;
                }
            }
        }
    }
    Ok(a_sq_dist)
}

/// IsRLineGood: false when the restriction line coincides with the geometric line (it is then redundant).
fn is_rline_good(quad1: &Quadric, quad2: &Quadric, gline: &crate::intpatch::gline::GLine, rline: &RLine, tol: f64) -> Result<bool> {
    let a_sq_tol = tol * tol;
    let has_polygon = rline.has_polygon();
    let a_nb_pnts_m1 = if has_polygon { rline.nb_pnts()? - 1 } else { rline.nb_vertex() - 1 };
    let value = |i: i32| -> Result<Pnt> {
        if has_polygon {
            Ok(*rline.point(i)?.value())
        } else {
            Ok(*rline.vertex(i).value())
        }
    };
    if a_nb_pnts_m1 < 1 {
        return Ok(false);
    }

    let mut extr = super::extpc::ConicExtPC::for_gline(gline)?;

    if a_nb_pnts_m1 == 1 {
        let p1 = value(1)?;
        let p2 = value(2)?;
        if p1.square_distance(&p2) < a_sq_tol {
            // degenerated RLine
            return Ok(false);
        }
        let pmid = if rline.is_arc_on_s1() {
            let ac = rline.arc_on_s1().unwrap();
            let p2d = ac.value(0.5 * (ac.first_parameter() + ac.last_parameter()))?;
            quad1.value(p2d.x(), p2d.y())
        } else {
            let ac = rline.arc_on_s2().ok_or(Error::Domain("IntPatch_RLine::ArcOnS2"))?;
            let p2d = ac.value(0.5 * (ac.first_parameter() + ac.last_parameter()))?;
            quad2.value(p2d.x(), p2d.y())
        };
        let a_sq_dist = square_distance(gline, &pmid, &mut extr)?;
        return Ok(a_sq_dist > a_sq_tol);
    }

    for i in 2..=a_nb_pnts_m1 {
        let p = value(i)?;
        let a_sq_dist = square_distance(gline, &p, &mut extr)?;
        if a_sq_dist > a_sq_tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// ProcessRLine: puts the multiple points of the other lines on the restriction lines, and (unless
/// `is_req_to_keep_rline`) removes the restriction lines that coincide with a geometric line.
pub(super) fn process_rline(
    slin: &mut Vec<Line>,
    quad1: &Quadric,
    quad2: &Quadric,
    tol_arc_in: f64,
    is_req_to_keep_rline: bool,
) -> Result<()> {
    let mut tol_arc = 100.0 * tol_arc_in;
    if tol_arc > 0.1 {
        tol_arc = 0.1;
    }
    let mut on_first = false;
    let mut arcref: Option<HCurve2d> = None;
    let mut seq_pnt3d: Vec<Pnt> = Vec::new();
    let mut seq_real: Vec<f64> = Vec::new();
    let mut paramproj = 0.0;
    let mut trest = Transition::default();
    let mut tarc = Transition::default();

    let mut nblin = slin.len();
    let mut i = 1usize;
    while i <= nblin {
        let typ1 = slin[i - 1].arc_type();
        let mut has_to_delete_rline = false;
        if typ1 == IType::Restriction {
            seq_pnt3d.clear();
            seq_real.clear();

            for j in 1..=nblin {
                let nbpt = seq_pnt3d.len(); // must be read here
                let typ2 = slin[j - 1].arc_type();
                if typ2 == IType::Restriction {
                    continue;
                }
                let (paramf, paraml);
                {
                    let rl = slin[i - 1].as_rline().unwrap();
                    if rl.is_arc_on_s1() {
                        on_first = true;
                        arcref = rl.arc_on_s1().cloned();
                    } else if rl.is_arc_on_s2() {
                        arcref = rl.arc_on_s2().cloned();
                        on_first = false;
                    }
                    paramf = if rl.has_first_point() { rl.first_point()?.parameter_on_line() } else { REAL_FIRST };
                    paraml = if rl.has_last_point() { rl.last_point()?.parameter_on_line() } else { REAL_LAST };
                }
                let arc = arcref.clone().ok_or(Error::Domain("ProcessRLine: no arc"))?;
                let nbvtx = slin[j - 1].nb_vertex();

                let mut edge_degenere = true;
                let mut edg = 0;
                while edge_degenere && edg <= 10 {
                    let (p2d, _d2d) = arc_d1(&arc, paramf + (paraml - paramf) * edg as f64 * 0.1)?;
                    let (_v, d1u, _d1v) = if on_first { quad1.d1(p2d.x(), p2d.y()) } else { quad2.d1(p2d.x(), p2d.y()) };
                    if d1u.magnitude() > 1e-7 {
                        edge_degenere = false;
                    }
                    edg += 1;
                }

                let mut k = 1;
                while !edge_degenere && k <= nbvtx {
                    let mut ptvtx = slin[j - 1].vertex(k).clone();
                    if (on_first && !ptvtx.is_on_dom_s1()) || (!on_first && !ptvtx.is_on_dom_s2()) {
                        // OnFirst && OnDomS1 is an end point, handled by ProcessSegments
                        let mut project = true;
                        let mut keeppoint = false;
                        let toproj = *ptvtx.value();
                        let mut newptvtx = Point::new();

                        let mut jj = 1;
                        while jj <= nbpt {
                            if toproj.distance(&seq_pnt3d[jj - 1]) < tol_arc_in {
                                project = false;
                                break;
                            }
                            jj += 1;
                        }
                        if project {
                            // project to find the point on the rline
                            let (u, v) = if on_first { ptvtx.parameters_on_s1() } else { ptvtx.parameters_on_s2() };
                            let mut p2d = Pnt2d::default();
                            project = super::search::project(&arc, &Pnt2d::new(u, v), &mut paramproj, &mut p2d)?;
                            if project {
                                let ptproj = if on_first { quad1.value(p2d.x(), p2d.y()) } else { quad2.value(p2d.x(), p2d.y()) };
                                if (toproj.distance(&ptproj) <= 100.0 * tol_arc) && (paramproj >= paramf) && (paramproj <= paraml) {
                                    newptvtx = ptvtx.clone();
                                    newptvtx.set_parameter(paramproj);
                                    keeppoint = true;
                                    seq_pnt3d.push(toproj);
                                    seq_real.push(paramproj);

                                    // the restriction lines on arcref carry this vertex
                                    for ri in 1..=nblin {
                                        if let Line::R(rl) = &mut slin[ri - 1] {
                                            if on_first && rl.is_arc_on_s1() {
                                                if Arc::ptr_eq(&arc, rl.arc_on_s1().unwrap()) {
                                                    rl.add_vertex(&newptvtx, false);
                                                }
                                            } else if !on_first && rl.is_arc_on_s2() {
                                                if Arc::ptr_eq(&arc, rl.arc_on_s2().unwrap()) {
                                                    rl.add_vertex(&newptvtx, false);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        } else {
                            keeppoint = true;
                            newptvtx = ptvtx.clone();
                            newptvtx.set_parameter(seq_real[jj - 1]);
                        }
                        if keeppoint {
                            ptvtx.set_multiple(true);
                            ptvtx.set_tolerance(tol_arc_in);
                            newptvtx.set_multiple(true);

                            replace(&mut slin[j - 1], k, &ptvtx);

                            if ptvtx.is_on_dom_s1() || ptvtx.is_on_dom_s2() {
                                let (p2d, d2d) = arc_d1(&arc, newptvtx.parameter_on_line())?;
                                if on_first {
                                    // so OnDomS2
                                    let (_v, d1u, d1v) = quad1.d1(p2d.x(), p2d.y());
                                    let tgrest = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                    let thearc = ptvtx.arc(false).cloned();
                                    let prm = ptvtx.parameter_on_arc2()?;
                                    let (p2d, d2d) = arc_d1(thearc.as_ref().ok_or(Error::Domain("ArcOnS2"))?, prm)?;
                                    let (_v, d1u, d1v) = quad2.d1(p2d.x(), p2d.y());
                                    let tgarc = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                    let norm = d1u.crossed(&d1v);
                                    arc_transitions(&tgrest, &tgarc, &norm, &mut trest, &mut tarc)?;
                                    newptvtx.set_arc(false, thearc, prm, trest, tarc);
                                } else {
                                    // so OnDomS1
                                    let (_v, d1u, d1v) = quad2.d1(p2d.x(), p2d.y());
                                    let tgrest = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                    let thearc = ptvtx.arc(true).cloned();
                                    let prm = ptvtx.parameter_on_arc1()?;
                                    let (p2d, d2d) = arc_d1(thearc.as_ref().ok_or(Error::Domain("ArcOnS1"))?, prm)?;
                                    let (_v, d1u, d1v) = quad1.d1(p2d.x(), p2d.y());
                                    let tgarc = linear_form(d2d.x(), &d1u, d2d.y(), &d1v);
                                    let norm = d1u.crossed(&d1v);
                                    arc_transitions(&tgrest, &tgarc, &norm, &mut trest, &mut tarc)?;
                                    newptvtx.set_arc(true, thearc, prm, trest, tarc);
                                }
                            }
                            if let Line::R(rl) = &mut slin[i - 1] {
                                rl.add_vertex(&newptvtx, false);
                            }
                        }
                    }
                    k += 1;
                }

                if !is_req_to_keep_rline {
                    if let (Line::G(gl), Line::R(rl)) = (&slin[j - 1], &slin[i - 1]) {
                        has_to_delete_rline = !is_rline_good(quad1, quad2, gl, rl, tol_arc)?;
                    }
                    if has_to_delete_rline {
                        break;
                    }
                }
            }
        }
        if has_to_delete_rline {
            slin.remove(i - 1);
            nblin = slin.len();
            continue;
        }
        i += 1;
    }
    Ok(())
}
