//! The analytic pairs of IntPatch_ImpImpIntersection.cxx (OCCT 8.0.2): IntPP, IntPCy, IntPSp, IntPCo, IntPTo,
//! AdjustToSeam, SeamPosition, ProcessBounds, IntCySp, IntCyCo, ExploreCurve, IntCoCo, IntCoSp, IntSpSp,
//! IntCyTo, IntCoTo, IntSpTo, IntToTo and TreatResultTorus.
//!
//! Each function keeps OCCT's signature shape: `Ok(false)` where OCCT returns false, `Err` where OCCT throws.

use super::api::{aline_plain, aline_trans, gline_situ, gline_trans, Conic};
use crate::intpatch::aline::ALine;
use crate::intpatch::line::Line;
use crate::intpatch::point::Point;
use crate::intsurf::quadric::Quadric;
use crate::intsurf::{Situation, TypeTrans};
use crate::{Error, Result};
use occt_gp::{elclib, precision, Ax1, Ax2, Ax3, Circ, Cone, Cylinder, Lin, Pnt, Sphere, Torus, Vec3};
use occt_intana::{Curve, IntQuadQuad, QuadQuadGeo, Quadric as AnaQuadric, ResultType};

type Lines = Vec<Line>;
type Points = Vec<Point>;

/// The (trans1, trans2) pair of OCCT's `if (x > 0) Out/In else In/Out`.
#[inline]
fn trans_sign(positive: bool) -> (TypeTrans, TypeTrans) {
    if positive {
        (TypeTrans::Out, TypeTrans::In)
    } else {
        (TypeTrans::In, TypeTrans::Out)
    }
}

/// The (trans1, trans2) pair of OCCT's three-way test against +-eps.
#[inline]
fn trans_eps(q: f64, eps: f64) -> (TypeTrans, TypeTrans) {
    if q > eps {
        (TypeTrans::Out, TypeTrans::In)
    } else if q < -eps {
        (TypeTrans::In, TypeTrans::Out)
    } else {
        (TypeTrans::Undecided, TypeTrans::Undecided)
    }
}

/// A point on both quadrics: SetValue(P, Tol, Tangent) + SetParameters(Quad1(P), Quad2(P)).
fn point_on(quad1: &Quadric, quad2: &Quadric, p: &Pnt, tol: f64, tangent: bool) -> Point {
    let (u1, v1) = quad1.parameters(p);
    let (u2, v2) = quad2.parameters(p);
    let mut pt = Point::new();
    pt.set_value_tol(p, tol, tangent);
    pt.set_parameters(u1, v1, u2, v2);
    pt
}

/// IntPP: plane/plane.
pub(super) fn int_pp(
    quad1: &Quadric,
    quad2: &Quadric,
    tolang: f64,
    tol_tang: f64,
    same: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let pl1 = quad1.plane();
    let pl2 = quad2.plane();
    let inter = QuadQuadGeo::pln_pln(&pl1, &pl2, tolang, tol_tang);
    if !inter.is_done() {
        return Ok(false);
    }
    *same = false;
    let typint = inter.type_inter()?;
    if typint == ResultType::Same {
        *same = true;
    } else if typint != ResultType::Empty {
        let linsol = inter.line(1)?;
        let loc = *linsol.location();
        let discri =
            Vec3::from_dir(linsol.direction()).dot_cross(&quad2.normale(&loc)?, &quad1.normale(&loc)?);
        let (t1, t2) = trans_sign(discri > 0.0);
        slin.push(Line::G(gline_trans(Conic::Lin(linsol), false, t1, t2)?));
    }
    Ok(true)
}

/// IntPCy: plane/cylinder (either order).
pub(super) fn int_pcy(
    quad1: &Quadric,
    quad2: &Quadric,
    tolang: f64,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
    h: f64,
) -> Result<bool> {
    let (pl, cy) = if !reversed { (quad1.plane(), quad2.cylinder()?) } else { (quad2.plane(), quad1.cylinder()?) };
    let inter = QuadQuadGeo::pln_cylinder(&pl, &cy, tolang, tol_tang, h);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Line => {
            let mut linsol = inter.line(1)?;
            let mut orig = *linsol.location();
            if nb_sol == 1 {
                // tangency line
                let test_curvature = Vec3::from_points(&orig, cy.location());
                let (normp, normcyl) = if !reversed {
                    (quad1.normale(&orig)?, quad2.normale(&orig)?)
                } else {
                    (quad2.normale(&orig)?, quad1.normale(&orig)?)
                };
                let (situcyl, situp);
                if normp.dot(&test_curvature) > 0.0 {
                    situcyl = Situation::Outside;
                    situp = if normp.dot(&normcyl) > 0.0 { Situation::Inside } else { Situation::Outside };
                } else {
                    situcyl = Situation::Inside;
                    situp = if normp.dot(&normcyl) > 0.0 { Situation::Outside } else { Situation::Inside };
                }
                let glig = if !reversed {
                    gline_situ(Conic::Lin(linsol), true, situp, situcyl)?
                } else {
                    gline_situ(Conic::Lin(linsol), true, situcyl, situp)?
                };
                slin.push(Line::G(glig));
            } else {
                // two lines: compute the transitions of each
                let d = Vec3::from_dir(linsol.direction());
                let (t1, t2) = trans_sign(d.dot_cross(&quad2.normale(&orig)?, &quad1.normale(&orig)?) > 0.0);
                slin.push(Line::G(gline_trans(Conic::Lin(linsol), false, t1, t2)?));

                linsol = inter.line(2)?;
                orig = *linsol.location();
                let d = Vec3::from_dir(linsol.direction());
                let (t1, t2) = trans_sign(d.dot_cross(&quad2.normale(&orig)?, &quad1.normale(&orig)?) > 0.0);
                slin.push(Line::G(gline_trans(Conic::Lin(linsol), false, t1, t2)?));
            }
        }
        ResultType::Circle => {
            let mut cirsol = inter.circle(1)?;
            adjust_to_seam_cylinder(&cy, &mut cirsol)?;
            let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
            let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
            slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
        }
        ResultType::Ellipse => {
            let elipsol = inter.ellipse(1)?;
            let (ptref, tgt) = elclib::d1_elips(0.0, &elipsol);
            let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
            slin.push(Line::G(gline_trans(Conic::Elips(elipsol), false, t1, t2)?));
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntPSp: plane/sphere (either order).
pub(super) fn int_psp(
    quad1: &Quadric,
    quad2: &Quadric,
    tolang: f64,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let (pl, sp) = if !reversed { (quad1.plane(), quad2.sphere()?) } else { (quad2.plane(), quad1.sphere()?) };
    let inter = QuadQuadGeo::pln_sphere(&pl, &sp);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Point => {
            let psol = inter.point(1)?;
            spnt.push(point_on(quad1, quad2, &psol, tol_tang, true));
        }
        ResultType::Circle => {
            let mut cirsol = inter.circle(1)?;
            adjust_to_seam_sphere(&sp, &mut cirsol, tolang)?;
            let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
            let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
            slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntPCo: plane/cone (either order).
pub(super) fn int_pco(
    quad1: &Quadric,
    quad2: &Quadric,
    tolang: f64,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    multpoint: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let (pl, co) = if !reversed { (quad1.plane(), quad2.cone()?) } else { (quad2.plane(), quad1.cone()?) };
    let apex = co.apex();
    let inter = QuadQuadGeo::pln_cone(&pl, &co, tolang, tol_tang);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Point => {
            let psol = inter.point(1)?;
            spnt.push(point_on(quad1, quad2, &psol, tol_tang, false));
        }
        ResultType::Line => {
            let co_dir = *co.axis().direction();
            let mut linsol = inter.line(1)?;
            if linsol.direction().dot(&co_dir) < 0.0 {
                linsol.set_direction(linsol.direction().reversed());
            }
            let mut para = elclib::parameter_lin(&linsol, &apex);
            let mut ptbid = elclib::value_lin(para + 5.0, &linsol);
            let (u1, v1) = quad1.parameters(&apex);
            let (u2, v2) = quad2.parameters(&apex);

            if nb_sol == 1 {
                // tangency line
                let mut ptsol = Point::new();
                ptsol.set_value_tol(&apex, tol_tang, false);
                ptsol.set_parameters(u1, v1, u2, v2);
                ptsol.set_parameter(para);
                let ptbid2 = Pnt::from_xyz(apex.xyz().added(co_dir.xyz().multiplied(5.0)));
                let test_curvature = Vec3::from_points(&ptbid, &ptbid2);
                let (normp, normco) = if !reversed {
                    (quad1.normale(&ptbid)?, quad2.normale(&ptbid)?)
                } else {
                    (quad2.normale(&ptbid)?, quad1.normale(&ptbid)?)
                };
                let (situco, situco_otherside, situp, situp_otherside);
                if normp.dot(&test_curvature) > 0.0 {
                    situco = Situation::Outside;
                    situco_otherside = Situation::Inside;
                    if normp.dot(&normco) > 0.0 {
                        situp = Situation::Inside;
                        situp_otherside = Situation::Outside;
                    } else {
                        situp = Situation::Outside;
                        situp_otherside = Situation::Inside;
                    }
                } else {
                    situco = Situation::Inside;
                    situco_otherside = Situation::Outside;
                    if normp.dot(&normco) > 0.0 {
                        situp = Situation::Outside;
                        situp_otherside = Situation::Inside;
                    } else {
                        situp = Situation::Inside;
                        situp_otherside = Situation::Outside;
                    }
                }
                // Apex ---> Cone.Direction
                let mut glig = if !reversed {
                    gline_situ(Conic::Lin(linsol), true, situp, situco)?
                } else {
                    gline_situ(Conic::Lin(linsol), true, situco, situp)?
                };
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
                // -Cone.Direction <------- Apex
                linsol.set_direction(linsol.direction().reversed());
                let mut glig = if !reversed {
                    gline_situ(Conic::Lin(linsol), true, situp_otherside, situco_otherside)?
                } else {
                    gline_situ(Conic::Lin(linsol), true, situco_otherside, situp_otherside)?
                };
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
            } else {
                // Two lines, each oriented along the cone axis; the transitions of the second are the
                // reverse of the first's.
                let d = Vec3::from_dir(linsol.direction());
                let (mut t1, mut t2) =
                    trans_sign(d.dot_cross(&quad2.normale(&ptbid)?, &quad1.normale(&ptbid)?) > 0.0);

                *multpoint = true;
                // line 1
                let mut ptsol = Point::new();
                ptsol.set_value_tol(&apex, tol_tang, false);
                ptsol.set_parameters(u1, v1, u2, v2);
                ptsol.set_parameter(para);
                ptsol.set_multiple(true);
                let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
                // other side: transitions stay the same
                linsol.set_direction(linsol.direction().reversed());
                let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                para = elclib::parameter_lin(&linsol, &apex);
                ptsol.set_parameter(para);
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));

                // line 2
                linsol = inter.line(2)?;
                if linsol.direction().dot(&co_dir) < 0.0 {
                    linsol.set_direction(linsol.direction().reversed());
                }
                para = elclib::parameter_lin(&linsol, &apex);
                ptbid = elclib::value_lin(para + 5.0, &linsol);
                let d = Vec3::from_dir(linsol.direction());
                (t1, t2) = trans_sign(d.dot_cross(&quad2.normale(&ptbid)?, &quad1.normale(&ptbid)?) > 0.0);
                ptsol.set_parameter(para);
                let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                para = elclib::parameter_lin(&linsol, &apex);
                ptsol.set_parameter(para);
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
                // other side
                linsol.set_direction(linsol.direction().reversed());
                let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                para = elclib::parameter_lin(&linsol, &apex);
                ptsol.set_parameter(para);
                glig.add_vertex(&ptsol);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
            }
        }
        ResultType::Circle => {
            let mut cirsol = inter.circle(1)?;
            adjust_to_seam_cone(&co, &mut cirsol)?;
            let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
            let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
            slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
        }
        ResultType::Ellipse => {
            let elipsol = inter.ellipse(1)?;
            let (ptref, tgt) = elclib::d1_elips(0.0, &elipsol);
            let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
            slin.push(Line::G(gline_trans(Conic::Elips(elipsol), false, t1, t2)?));
        }
        ResultType::Parabola => {
            let parabsol = inter.parabola(1)?;
            let tgtorig = Vec3::from_dir(parabsol.y_axis().direction());
            let loc = *parabsol.location();
            let ptran = tgtorig.dot_cross(&quad2.normale(&loc)?, &quad1.normale(&loc)?);
            let (t1, t2) = trans_eps(ptran, 0.00000001);
            slin.push(Line::G(gline_trans(Conic::Parab(parabsol), false, t1, t2)?));
        }
        ResultType::Hyperbola => {
            for i in 1..=2 {
                let hyprsol = inter.hyperbola(i)?;
                let tophypr = elclib::line_value(hyprsol.major_radius(), &hyprsol.x_axis());
                let tgttop = Vec3::from_dir(hyprsol.y_axis().direction());
                let qwe = tgttop.dot_cross(&quad2.normale(&tophypr)?, &quad1.normale(&tophypr)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                slin.push(Line::G(gline_trans(Conic::Hypr(hyprsol), false, t1, t2)?));
            }
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntPTo: plane/torus (either order).
pub(super) fn int_pto(
    quad1: &Quadric,
    quad2: &Quadric,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let pln = if reversed { quad2.plane() } else { quad1.plane() };
    let torus = if reversed { quad1.torus()? } else { quad2.torus()? };
    let inter = QuadQuadGeo::pln_torus(&pln, &torus, tol_tang);
    let mut ret = inter.is_done();
    if !ret {
        return Ok(ret);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Circle => {
            for i in 1..=nb_sol {
                let mut c = inter.circle(i)?;
                if !pln.axis().is_normal(torus.axis(), precision::angular()) {
                    adjust_to_seam_torus(&torus, &mut c)?;
                }
                let (ptref, tgt) = elclib::d1_circ(0.0, &c);
                let (t1, t2) = trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
                slin.push(Line::G(gline_trans(Conic::Circ(c), false, t1, t2)?));
            }
        }
        _ => ret = false,
    }
    Ok(ret)
}

/// AdjustToSeam(gp_Cone, gp_Circ)
fn adjust_to_seam_cone(quad: &Cone, circ: &mut Circ) -> Result<()> {
    let a2 = seam_position(circ.location(), quad.position())?;
    circ.set_position(a2);
    Ok(())
}

/// AdjustToSeam(gp_Sphere, gp_Circ, TolAng)
fn adjust_to_seam_sphere(quad: &Sphere, circ: &mut Circ, tol_ang: f64) -> Result<()> {
    let ax3 = quad.position();
    if circ.axis().direction().is_parallel(ax3.axis().direction(), tol_ang) {
        let a2 = seam_position(circ.location(), ax3)?;
        circ.set_position(a2);
    }
    Ok(())
}

/// AdjustToSeam(gp_Cylinder, gp_Circ)
fn adjust_to_seam_cylinder(quad: &Cylinder, circ: &mut Circ) -> Result<()> {
    let a2 = seam_position(circ.location(), quad.position())?;
    circ.set_position(a2);
    Ok(())
}

/// AdjustToSeam(gp_Torus, gp_Circ)
fn adjust_to_seam_torus(quad: &Torus, circ: &mut Circ) -> Result<()> {
    let a2 = seam_position(circ.location(), quad.position())?;
    circ.set_position(a2);
    Ok(())
}

/// SeamPosition: gp_Ax2(PLoc, Pos.Direction(), Pos.XDirection()). The directions of an Ax3 are orthonormal,
/// so the (checked) constructor cannot fail.
fn seam_position(ploc: &Pnt, pos: &Ax3) -> Result<Ax2> {
    Ok(Ax2::new(*ploc, *pos.direction(), *pos.x_direction())?)
}

/// ProcessBounds: puts the end points of the new analytic line `alig` on it, reusing (and marking multiple)
/// the vertices of the lines already in `slin` that lie within `tol`.
///
/// OCCT never advances past a non-analytic line in `slin` (an endless loop); the callers only ever hold
/// analytic lines there, and the port skips such a line instead.
pub(super) fn process_bounds(
    alig: &mut ALine,
    slin: &mut Lines,
    quad1: &Quadric,
    quad2: &Quadric,
    procf: &mut bool,
    ptf: &Pnt,
    first: f64,
    procl: &mut bool,
    ptl: &Pnt,
    last: f64,
    multpoint: &mut bool,
    tol: f64,
) {
    // The point is reused from one use to the next, as in OCCT: fields SetValue(P, Tol, Tangent) does not reset
    // (arcs, transitions, parameters on arcs) carry over.
    let mut ptsol = Point::new();
    let nlin = slin.len();
    let mut j = if *procf && *procl { nlin + 1 } else { 1 };

    while j <= nlin {
        if let Line::A(aligold) = &mut slin[j - 1] {
            let mut k = 1;
            while k <= aligold.nb_vertex() {
                ptsol = aligold.vertex(k).clone();
                if !*procf {
                    let d = ptf.distance(ptsol.value());
                    if d <= tol {
                        ptsol.set_tolerance(tol);
                        if !ptsol.is_multiple() {
                            *multpoint = true;
                            ptsol.set_multiple(true);
                            aligold.replace(k, &ptsol);
                        }
                        ptsol.set_parameter(first);
                        alig.add_vertex(&ptsol);
                        alig.set_first_point(alig.nb_vertex());
                        *procf = true;
                        ptsol = aligold.vertex(k).clone();
                    }
                }
                if !*procl {
                    if ptl.distance(ptsol.value()) <= tol {
                        ptsol.set_tolerance(tol);
                        if !ptsol.is_multiple() {
                            *multpoint = true;
                            ptsol.set_multiple(true);
                            aligold.replace(k, &ptsol);
                        }
                        ptsol.set_parameter(last);
                        alig.add_vertex(&ptsol);
                        alig.set_last_point(alig.nb_vertex());
                        *procl = true;
                        ptsol = aligold.vertex(k).clone();
                    }
                }
                if *procf && *procl {
                    k = aligold.nb_vertex() + 1;
                } else {
                    k += 1;
                }
            }
            if *procf && *procl {
                j = nlin + 1;
            } else {
                j += 1;
            }
        } else {
            j += 1;
        }
    }

    ptsol.set_tolerance(tol);
    if !*procf && !*procl {
        let (u1, v1) = quad1.parameters(ptf);
        let (u2, v2) = quad2.parameters(ptf);
        ptsol.set_value_tol(ptf, tol, false);
        ptsol.set_parameters(u1, v1, u2, v2);
        ptsol.set_parameter(first);
        if ptf.distance(ptl) <= tol {
            ptsol.set_multiple(true);
            *multpoint = true;
            alig.add_vertex(&ptsol);
            alig.set_first_point(alig.nb_vertex());

            ptsol.set_parameter(last);
            alig.add_vertex(&ptsol);
            alig.set_last_point(alig.nb_vertex());
        } else {
            alig.add_vertex(&ptsol);
            alig.set_first_point(alig.nb_vertex());
            let (u1, v1) = quad1.parameters(ptl);
            let (u2, v2) = quad2.parameters(ptl);
            ptsol.set_value_tol(ptl, tol, false);
            ptsol.set_parameters(u1, v1, u2, v2);
            ptsol.set_parameter(last);
            alig.add_vertex(&ptsol);
            alig.set_last_point(alig.nb_vertex());
        }
    } else if !*procf {
        let (u1, v1) = quad1.parameters(ptf);
        let (u2, v2) = quad2.parameters(ptf);
        ptsol.set_value_tol(ptf, tol, false);
        ptsol.set_parameters(u1, v1, u2, v2);
        ptsol.set_parameter(first);
        alig.add_vertex(&ptsol);
        alig.set_first_point(alig.nb_vertex());
    } else if !*procl {
        let (u1, v1) = quad1.parameters(ptl);
        let (u2, v2) = quad2.parameters(ptl);
        ptsol.set_value_tol(ptl, tol, false);
        ptsol.set_parameters(u1, v1, u2, v2);
        ptsol.set_parameter(last);
        alig.add_vertex(&ptsol);
        alig.set_last_point(alig.nb_vertex());
    }
}

/// The tangent search shared by the IntQuadQuad branches: `para = (1.123*first + para)/2.123` until D1u
/// succeeds (at most 5 tries). Returns (para, kount, ptvalid, tgvalid). `small_tangent_fails` adds IntCoCo's
/// extra test (a tangent of square magnitude < 1e-14 counts as a failure).
fn find_tangent(
    curvsol: &Curve,
    first: f64,
    last: f64,
    small_tangent_fails: bool,
) -> Result<(f64, i32, Pnt, Vec3)> {
    let mut para = last;
    let mut kount = 1;
    let mut tgfound = false;
    let mut ptvalid = Pnt::new(0.0, 0.0, 0.0);
    let mut tgvalid = Vec3::new(0.0, 0.0, 0.0);
    while !tgfound {
        para = (1.123 * first + para) / 2.123;
        let (p, v) = curvsol.d1u(para)?;
        ptvalid = p;
        tgfound = v.is_some();
        if let Some(v) = v {
            tgvalid = v;
        }
        if small_tangent_fails && tgvalid.square_magnitude() < 1e-14 {
            tgfound = false;
        }
        if !tgfound {
            kount += 1;
            tgfound = kount > 5;
        }
    }
    Ok((para, kount, ptvalid, tgvalid))
}

/// IntCySp: cylinder/sphere (either order).
pub(super) fn int_cysp(
    quad1: &Quadric,
    quad2: &Quadric,
    tol: f64,
    reversed: bool,
    empty: &mut bool,
    multpoint: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let (cy, sp) = if !reversed { (quad1.cylinder()?, quad2.sphere()?) } else { (quad2.cylinder()?, quad1.sphere()?) };
    let inter = QuadQuadGeo::cylinder_sphere(&cy, &sp, tol);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Point => {
            let psol = inter.point(1)?;
            spnt.push(point_on(quad1, quad2, &psol, tol, true));
        }
        ResultType::Circle => {
            let mut cirsol = inter.circle(1)?;
            let (mut ptref, mut tgt) = elclib::d1_circ(0.0, &cirsol);
            if nb_sol == 1 {
                let test_curvature = Vec3::from_points(&ptref, sp.location());
                let (normcyl, normsp) = if !reversed {
                    (quad1.normale(&ptref)?, quad2.normale(&ptref)?)
                } else {
                    (quad2.normale(&ptref)?, quad1.normale(&ptref)?)
                };
                let (situcyl, situsp);
                if normcyl.dot(&test_curvature) > 0.0 {
                    situsp = Situation::Outside;
                    situcyl = if normsp.dot(&normcyl) > 0.0 { Situation::Inside } else { Situation::Outside };
                } else {
                    situsp = Situation::Inside;
                    situcyl = if normsp.dot(&normcyl) > 0.0 { Situation::Outside } else { Situation::Inside };
                }
                let glig = if !reversed {
                    gline_situ(Conic::Circ(cirsol), true, situcyl, situsp)?
                } else {
                    gline_situ(Conic::Circ(cirsol), true, situsp, situcyl)?
                };
                slin.push(Line::G(glig));
            } else {
                let (t1, t2) =
                    trans_sign(tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?) > 0.0);
                slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));

                cirsol = inter.circle(2)?;
                (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.0000001);
                slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
            }
        }
        ResultType::NoGeometricSolution => {
            let anaint = IntQuadQuad::cylinder(&cy, &AnaQuadric::from_sphere(&sp), tol);
            if !anaint.is_done() {
                return Ok(false);
            }
            if anaint.nb_pnt()? == 0 && anaint.nb_curve()? == 0 {
                *empty = true;
            } else {
                // OCCT reuses one IntPatch_Point for all of them
                let mut ptsol = Point::new();
                for i in 1..=anaint.nb_pnt()? {
                    let psol = *anaint.point(i)?;
                    let (u1, v1) = quad1.parameters(&psol);
                    let (u2, v2) = quad2.parameters(&psol);
                    ptsol.set_value_tol(&psol, tol, true);
                    ptsol.set_parameters(u1, v1, u2, v2);
                    spnt.push(ptsol.clone());
                }
                for i in 1..=anaint.nb_curve()? {
                    let curvsol = *anaint.curve(i)?;
                    let (first, last) = curvsol.domain()?;
                    let ptf = curvsol.value(first)?;
                    let ptl = curvsol.value(last)?;
                    let (_para, kount, ptvalid, tgvalid) = find_tangent(&curvsol, first, last, false)?;
                    let mut alig = if kount <= 5 {
                        let qwe = tgvalid.dot_cross(&quad2.normale(&ptvalid)?, &quad1.normale(&ptvalid)?);
                        let (t1, t2) = trans_eps(qwe, 0.00000001);
                        aline_trans(curvsol, false, t1, t2)
                    } else {
                        aline_plain(curvsol, false)
                    };
                    let mut temp_false1a = false;
                    let mut temp_false2a = false;
                    process_bounds(
                        &mut alig,
                        slin,
                        quad1,
                        quad2,
                        &mut temp_false1a,
                        &ptf,
                        first,
                        &mut temp_false2a,
                        &ptl,
                        last,
                        multpoint,
                        tol,
                    );
                    slin.push(Line::A(alig));
                }
            }
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntCyCo: cylinder/cone (either order).
pub(super) fn int_cyco(
    quad1: &Quadric,
    quad2: &Quadric,
    tol: f64,
    reversed: bool,
    empty: &mut bool,
    multpoint: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let mut ptsol = Point::new();
    let (cy, co) = if !reversed { (quad1.cylinder()?, quad2.cone()?) } else { (quad2.cylinder()?, quad1.cone()?) };
    let inter = QuadQuadGeo::cylinder_cone(&cy, &co, tol);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Point => {
            let psol = inter.point(1)?;
            let (u1, v1) = quad1.parameters(&psol);
            // OCCT quirk kept: the parameters on the second surface are taken from Quad1 too.
            let (u2, v2) = quad1.parameters(&psol);
            ptsol.set_value_tol(&psol, tol, true);
            ptsol.set_parameters(u1, v1, u2, v2);
            spnt.push(ptsol.clone());
        }
        ResultType::Circle => {
            for j in 1..=2 {
                let cirsol = inter.circle(j)?;
                let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
            }
        }
        ResultType::NoGeometricSolution => {
            let anaint = IntQuadQuad::cylinder(&cy, &AnaQuadric::from_cone(&co), tol);
            if !anaint.is_done() {
                return Ok(false);
            }
            if anaint.nb_pnt()? == 0 && anaint.nb_curve()? == 0 {
                *empty = true;
            } else {
                for i in 1..=anaint.nb_pnt()? {
                    let psol = *anaint.point(i)?;
                    let (u1, v1) = quad1.parameters(&psol);
                    let (u2, v2) = quad2.parameters(&psol);
                    ptsol.set_value_tol(&psol, tol, true);
                    ptsol.set_parameters(u1, v1, u2, v2);
                    spnt.push(ptsol.clone());
                }
                // ptf and ptl keep their value from one curve to the next, as in OCCT (only read when set)
                let mut ptf = Pnt::new(0.0, 0.0, 0.0);
                let mut ptl = Pnt::new(0.0, 0.0, 0.0);
                for i in 1..=anaint.nb_curve()? {
                    let ac = *anaint.curve(i)?;
                    let lc = explore_curve(&co, &ac, 10.0 * tol)?;
                    for curvsol in lc {
                        let (first, last) = curvsol.domain()?;
                        let firstp = !curvsol.is_first_open();
                        let lastp = !curvsol.is_last_open();
                        if firstp {
                            ptf = curvsol.value(first)?;
                        }
                        if lastp {
                            ptl = curvsol.value(last)?;
                        }
                        let (para, kount, ptvalid, tgvalid) = find_tangent(&curvsol, first, last, false)?;
                        let mut alig = if kount <= 5 {
                            let qwe = tgvalid.dot_cross(&quad2.normale(&ptvalid)?, &quad1.normale(&ptvalid)?);
                            let (t1, t2) = trans_eps(qwe, 0.00000001);
                            aline_trans(curvsol, false, t1, t2)
                        } else {
                            let _ptvalid = curvsol.value(para)?;
                            aline_plain(curvsol, false)
                        };
                        let mut nfirstp = !firstp;
                        let mut nlastp = !lastp;
                        process_bounds(
                            &mut alig,
                            slin,
                            quad1,
                            quad2,
                            &mut nfirstp,
                            &ptf,
                            first,
                            &mut nlastp,
                            &ptl,
                            last,
                            multpoint,
                            tol,
                        );
                        slin.push(Line::A(alig));
                    }
                }
            }
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// ExploreCurve: splits the curve at the cone apex points.
fn explore_curve(co: &Cone, crv: &Curve, tol: f64) -> Result<Vec<Curve>> {
    let sq_tol = tol * tol;
    let papx = co.apex();
    let (mut t1, t2) = crv.domain()?;
    let mut lc = Vec::new();
    let params = crv.find_parameter(&papx)?;
    if params.is_empty() {
        lc.push(*crv);
        return Ok(lc);
    }
    for &p in &params {
        let mut prm = p;
        if (prm - t1) < precision::p_confusion() {
            continue;
        }
        let mut is_last = false;
        if (t2 - prm) < precision::p_confusion() {
            prm = t2;
            is_last = true;
        }
        let pp = crv.value(prm)?;
        let sq_d = pp.square_distance(&papx);
        if sq_d < sq_tol {
            let mut c1 = *crv;
            c1.set_domain(t1, prm)?;
            t1 = prm;
            lc.push(c1);
        }
        if is_last {
            break;
        }
    }
    if lc.is_empty() {
        lc.push(*crv);
        return Ok(lc);
    }
    if (t2 - t1) > precision::p_confusion() {
        let mut c1 = *crv;
        c1.set_domain(t1, t2)?;
        lc.push(c1);
    }
    Ok(lc)
}

/// The vertex at the characteristic point of a cone pair with a common generatrix.
fn pchar_vertex(quad1: &Quadric, quad2: &Quadric, inter: &QuadQuadGeo, tol: f64, pt: &mut Point) {
    let pchar = *inter.p_char();
    let (u1, v1) = quad1.parameters(&pchar);
    let (u2, v2) = quad2.parameters(&pchar);
    pt.set_value_tol(&pchar, tol, false);
    pt.set_parameters(u1, v1, u2, v2);
    pt.set_parameter(0.0);
}

/// IntCoCo: cone/cone.
pub(super) fn int_coco(
    quad1: &Quadric,
    quad2: &Quadric,
    tol: f64,
    empty: &mut bool,
    same: &mut bool,
    multpoint: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let co1 = quad1.cone()?;
    let co2 = quad2.cone()?;
    let inter = QuadQuadGeo::cone_cone(&co1, &co2, tol);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    *same = false;

    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Same => *same = true,
        ResultType::Line => {
            let apex1 = co1.apex();
            let apex2 = co2.apex();
            let mut pt = Point::new();
            if nb_sol == 1 {
                let mut linsol = inter.line(1)?;
                let mut para = elclib::parameter_lin(&linsol, &apex1);
                let ptbid = elclib::value_lin(para + 5.0, &linsol);
                let (u1, v1) = quad1.parameters(&apex1);
                let (u2, v2) = quad2.parameters(&apex1);
                pt.set_value_tol(&apex1, tol, false);
                pt.set_parameters(u1, v1, u2, v2);
                pt.set_parameter(para);

                let norm_c1 = quad1.normale(&ptbid)?;
                let norm_c2 = quad2.normale(&ptbid)?;
                let dot = norm_c1.dot(&norm_c2);
                let (mut situ_c1, mut situ_c2);
                if dot < 0.0 {
                    situ_c1 = Situation::Outside;
                    situ_c2 = Situation::Outside;
                } else {
                    let lax1 = Lin::new(Ax1::new(apex1, *co1.axis().direction()));
                    let lax2 = Lin::new(Ax1::new(apex2, *co2.axis().direction()));
                    let r1 = lax1.distance(&ptbid);
                    let r2 = lax2.distance(&ptbid);
                    situ_c1 = Situation::Inside;
                    situ_c2 = Situation::Outside;
                    if r1 > r2 {
                        // the line runs from Apex1 to Apex2: cone 2 is inside cone 1
                        situ_c1 = Situation::Outside;
                        situ_c2 = Situation::Inside;
                    }
                }
                let mut glig = gline_situ(Conic::Lin(linsol), true, situ_c1, situ_c2)?;
                glig.add_vertex(&pt);
                glig.set_first_point(1);
                slin.push(Line::G(glig));

                linsol.set_direction(linsol.direction().reversed());
                para = elclib::parameter_lin(&linsol, &apex1);
                pt.set_parameter(para);
                let mut glig = gline_situ(Conic::Lin(linsol), true, situ_c2, situ_c1)?;
                glig.add_vertex(&pt);
                glig.set_first_point(1);
                slin.push(Line::G(glig));
            } else if nb_sol == 2 {
                for i in 1..=2 {
                    let mut linsol = inter.line(i)?;
                    let mut para = elclib::parameter_lin(&linsol, &apex1);
                    let ptbid = elclib::value_lin(para + 5.0, &linsol);
                    let (u1, v1) = quad1.parameters(&apex1);
                    let (u2, v2) = quad2.parameters(&apex1);
                    let d = Vec3::from_dir(linsol.direction());
                    let (t1, t2) =
                        trans_sign(d.dot_cross(&quad2.normale(&ptbid)?, &quad1.normale(&ptbid)?) > 0.0);
                    *multpoint = true;
                    pt.set_value_tol(&apex1, tol, false);
                    pt.set_parameters(u1, v1, u2, v2);
                    pt.set_parameter(para);
                    pt.set_multiple(true);
                    let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                    glig.add_vertex(&pt);
                    glig.set_first_point(1);
                    slin.push(Line::G(glig));

                    linsol.set_direction(linsol.direction().reversed());
                    para = elclib::parameter_lin(&linsol, &apex1);
                    pt.set_parameter(para);
                    let mut glig = gline_trans(Conic::Lin(linsol), false, t1, t2)?;
                    glig.add_vertex(&pt);
                    glig.set_first_point(1);
                    slin.push(Line::G(glig));
                }
            }
        }
        ResultType::Point => {
            let apex1 = co1.apex();
            let apex2 = co2.apex();
            let paramapex1 = elclib::line_parameter(co1.axis(), &apex1);
            let paramapex2 = elclib::line_parameter(co2.axis(), &apex2);
            for i in 1..=nb_sol {
                let ptcontact = inter.point(i)?;
                let param1 = elclib::line_parameter(co1.axis(), &ptcontact);
                let param2 = elclib::line_parameter(co2.axis(), &ptcontact);
                if apex1.distance(&ptcontact) <= tol && apex2.distance(&ptcontact) <= tol {
                    spnt.push(point_on(quad1, quad2, &ptcontact, tol, false));
                } else if param1 >= paramapex1 && param2 >= paramapex2 {
                    spnt.push(point_on(quad1, quad2, &ptcontact, tol, true));
                }
            }
        }
        ResultType::Circle => {
            let mut pt = Point::new();
            for i in 1..=nb_sol {
                let cirsol = inter.circle(i)?;
                let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                let mut glig = gline_trans(Conic::Circ(cirsol), false, t1, t2)?;
                if inter.has_common_gen() {
                    pchar_vertex(quad1, quad2, &inter, tol, &mut pt);
                    glig.add_vertex(&pt);
                }
                slin.push(Line::G(glig));
            }
        }
        ResultType::Ellipse => {
            let mut pt = Point::new();
            let elipsol = inter.ellipse(1)?;
            let (ptref, tgt) = elclib::d1_elips(0.0, &elipsol);
            let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
            let (t1, t2) = trans_eps(qwe, 0.00000001);
            let mut glig = gline_trans(Conic::Elips(elipsol), false, t1, t2)?;
            if inter.has_common_gen() {
                pchar_vertex(quad1, quad2, &inter, tol, &mut pt);
                glig.add_vertex(&pt);
            }
            slin.push(Line::G(glig));
        }
        ResultType::Hyperbola => {
            let mut pt = Point::new();
            for i in 1..=2 {
                let hyprsol = inter.hyperbola(i)?;
                let (ptref, tgt) = elclib::d1_hypr(0.0, &hyprsol);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                let mut glig = gline_trans(Conic::Hypr(hyprsol), false, t1, t2)?;
                if inter.has_common_gen() {
                    pchar_vertex(quad1, quad2, &inter, tol, &mut pt);
                    glig.add_vertex(&pt);
                }
                slin.push(Line::G(glig));
            }
        }
        ResultType::Parabola => {
            let mut pt = Point::new();
            let parabsol = inter.parabola(1)?;
            let tgtorig = Vec3::from_dir(parabsol.y_axis().direction());
            let loc = *parabsol.location();
            let ptran = tgtorig.dot_cross(&quad2.normale(&loc)?, &quad1.normale(&loc)?);
            let (t1, t2) = trans_eps(ptran, 0.00000001);
            let mut glig = gline_trans(Conic::Parab(parabsol), false, t1, t2)?;
            if inter.has_common_gen() {
                pchar_vertex(quad1, quad2, &inter, tol, &mut pt);
                glig.add_vertex(&pt);
            }
            slin.push(Line::G(glig));
        }
        ResultType::NoGeometricSolution => {
            let anaint = IntQuadQuad::cone(&co1, &AnaQuadric::from_cone(&co2), tol);
            if !anaint.is_done() {
                return Ok(false);
            }
            if anaint.nb_pnt()? == 0 && anaint.nb_curve()? == 0 {
                *empty = true;
            } else {
                for i in 1..=anaint.nb_pnt()? {
                    let psol = *anaint.point(i)?;
                    spnt.push(point_on(quad1, quad2, &psol, tol, true));
                }
                let mut ptf = Pnt::new(0.0, 0.0, 0.0);
                let mut ptl = Pnt::new(0.0, 0.0, 0.0);
                for i in 1..=anaint.nb_curve()? {
                    let curvsol = *anaint.curve(i)?;
                    let (first, last) = curvsol.domain()?;
                    let firstp = !curvsol.is_first_open();
                    let lastp = !curvsol.is_last_open();
                    if firstp {
                        ptf = curvsol.value(first)?;
                    }
                    if lastp {
                        ptl = curvsol.value(last)?;
                    }
                    let (para, kount, ptvalid, tgvalid) = find_tangent(&curvsol, first, last, true)?;
                    let mut alig = if kount <= 5 {
                        let qwe = tgvalid.dot_cross(&quad2.normale(&ptvalid)?, &quad1.normale(&ptvalid)?);
                        let (t1, t2) = trans_eps(qwe, 0.000000001);
                        aline_trans(curvsol, false, t1, t2)
                    } else {
                        let _ptvalid = curvsol.value(para)?;
                        aline_plain(curvsol, false)
                    };
                    let mut nfirstp = !firstp;
                    let mut nlastp = !lastp;
                    process_bounds(
                        &mut alig,
                        slin,
                        quad1,
                        quad2,
                        &mut nfirstp,
                        &ptf,
                        first,
                        &mut nlastp,
                        &ptl,
                        last,
                        multpoint,
                        tol,
                    );
                    slin.push(Line::A(alig));
                }
            }
        }
        _ => return Ok(false),
    }

    // Two cones with a common generatrix through their apexes: add it as a solution.
    if inter.has_common_gen() {
        let apex1 = co1.apex();
        let apex2 = co2.apex();
        let linsol = gce_make_lin(&apex1, &apex2)?;
        let mut glig = gline_trans(Conic::Lin(linsol), true, TypeTrans::Undecided, TypeTrans::Undecided)?;
        let pchar = *inter.p_char();
        let (u1, v1) = quad1.parameters(&pchar);
        let (u2, v2) = quad2.parameters(&pchar);
        let mut pt = Point::new();
        pt.set_value_tol(&pchar, tol, false);
        pt.set_parameters(u1, v1, u2, v2);
        let para = elclib::parameter_lin(&linsol, &pchar);
        pt.set_parameter(para);
        glig.add_vertex(&pt);
        slin.push(Line::G(glig));
    }
    Ok(true)
}

/// gce_MakeLin(P1, P2).Value(): StdFail_NotDone when the points are confused (gp::Resolution()).
fn gce_make_lin(p1: &Pnt, p2: &Pnt) -> Result<Lin> {
    if p1.distance(p2) <= occt_gp::gp::resolution() {
        return Err(Error::NotDone("gce_MakeLin::Value"));
    }
    let d = occt_gp::Dir::from_xyz(p2.xyz().subtracted(p1.xyz()))?;
    Ok(Lin::new(Ax1::new(*p1, d)))
}

/// IntCoSp: cone/sphere (either order).
pub(super) fn int_cosp(
    quad1: &Quadric,
    quad2: &Quadric,
    tol: f64,
    reversed: bool,
    empty: &mut bool,
    multpoint: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let (co, sp) = if !reversed { (quad1.cone()?, quad2.sphere()?) } else { (quad2.cone()?, quad1.sphere()?) };
    let inter = QuadQuadGeo::sphere_cone(&sp, &co, tol);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Point => {
            let apex = co.apex();
            let paramapex = elclib::line_parameter(co.axis(), &apex);
            for i in 1..=nb_sol {
                let ptcontact = inter.point(i)?;
                let param = elclib::line_parameter(co.axis(), &ptcontact);
                if apex.distance(&ptcontact) <= tol {
                    spnt.push(point_on(quad1, quad2, &ptcontact, tol, false));
                } else if param >= paramapex {
                    spnt.push(point_on(quad1, quad2, &ptcontact, tol, true));
                }
            }
        }
        ResultType::Circle => {
            for i in 1..=nb_sol {
                let cirsol = inter.circle(i)?;
                let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
            }
        }
        ResultType::PointAndCircle => {
            let apex = co.apex();
            let paramapex = elclib::line_parameter(co.axis(), &apex);
            // the point is necessarily the apex
            spnt.push(point_on(quad1, quad2, &apex, tol, false));

            let cirsol = inter.circle(1)?;
            let param = elclib::line_parameter(co.axis(), cirsol.location());
            let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
            let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
            let pc = precision::p_confusion();
            let (t1, t2) = if param >= paramapex {
                trans_eps(qwe, pc)
            } else if qwe < -pc {
                (TypeTrans::Out, TypeTrans::In)
            } else if qwe > pc {
                (TypeTrans::In, TypeTrans::Out)
            } else {
                (TypeTrans::Undecided, TypeTrans::Undecided)
            };
            slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
        }
        ResultType::NoGeometricSolution => {
            let anaint = IntQuadQuad::cone(&co, &AnaQuadric::from_sphere(&sp), tol);
            if !anaint.is_done() {
                return Ok(false);
            }
            if anaint.nb_pnt()? == 0 && anaint.nb_curve()? == 0 {
                *empty = true;
            } else {
                for i in 1..=anaint.nb_pnt()? {
                    let psol = *anaint.point(i)?;
                    spnt.push(point_on(quad1, quad2, &psol, tol, true));
                }
                let mut ptf = Pnt::new(0.0, 0.0, 0.0);
                let mut ptl = Pnt::new(0.0, 0.0, 0.0);
                for i in 1..=anaint.nb_curve()? {
                    let curvsol = *anaint.curve(i)?;
                    let (first, last) = curvsol.domain()?;
                    let firstp = !curvsol.is_first_open();
                    let lastp = !curvsol.is_last_open();
                    if firstp {
                        ptf = curvsol.value(first)?;
                    }
                    if lastp {
                        ptl = curvsol.value(last)?;
                    }
                    let (para, kount, ptvalid, tgvalid) = find_tangent(&curvsol, first, last, false)?;
                    let mut alig = if kount <= 5 {
                        let qwe = tgvalid.dot_cross(&quad2.normale(&ptvalid)?, &quad1.normale(&ptvalid)?);
                        let (t1, t2) = trans_eps(qwe, 0.000000001);
                        aline_trans(curvsol, false, t1, t2)
                    } else {
                        let _ptvalid = curvsol.value(para)?;
                        aline_plain(curvsol, false)
                    };
                    let mut nfirstp = !firstp;
                    let mut nlastp = !lastp;
                    process_bounds(
                        &mut alig,
                        slin,
                        quad1,
                        quad2,
                        &mut nfirstp,
                        &ptf,
                        first,
                        &mut nlastp,
                        &ptl,
                        last,
                        multpoint,
                        tol,
                    );
                    slin.push(Line::A(alig));
                }
            }
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntSpSp: sphere/sphere.
pub(super) fn int_spsp(
    quad1: &Quadric,
    quad2: &Quadric,
    tol: f64,
    empty: &mut bool,
    same: &mut bool,
    slin: &mut Lines,
    spnt: &mut Points,
) -> Result<bool> {
    let sph1 = quad1.sphere()?;
    let sph2 = quad2.sphere()?;
    let inter = QuadQuadGeo::sphere_sphere(&sph1, &sph2, tol);
    if !inter.is_done() {
        return Ok(false);
    }
    let typint = inter.type_inter()?;
    *empty = false;
    *same = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Same => *same = true,
        ResultType::Point => {
            let psol = inter.point(1)?;
            spnt.push(point_on(quad1, quad2, &psol, tol, true));
        }
        ResultType::Circle => {
            let cirsol = inter.circle(1)?;
            let (ptref, tgt) = elclib::d1_circ(0.0, &cirsol);
            let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
            let (t1, t2) = trans_eps(qwe, 0.00000001);
            slin.push(Line::G(gline_trans(Conic::Circ(cirsol), false, t1, t2)?));
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// IntCyTo: cylinder/torus (either order).
pub(super) fn int_cyto(
    quad1: &Quadric,
    quad2: &Quadric,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let cyl = if reversed { quad2.cylinder()? } else { quad1.cylinder()? };
    let torus = if reversed { quad1.torus()? } else { quad2.torus()? };
    let inter = QuadQuadGeo::cylinder_torus(&cyl, &torus, tol_tang);
    treat_result_torus(quad1, quad2, &inter, empty, slin)
}

/// IntCoTo: cone/torus (either order).
pub(super) fn int_coto(
    quad1: &Quadric,
    quad2: &Quadric,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let cone = if reversed { quad2.cone()? } else { quad1.cone()? };
    let torus = if reversed { quad1.torus()? } else { quad2.torus()? };
    let inter = QuadQuadGeo::cone_torus(&cone, &torus, tol_tang);
    treat_result_torus(quad1, quad2, &inter, empty, slin)
}

/// IntSpTo: sphere/torus (either order).
pub(super) fn int_spto(
    quad1: &Quadric,
    quad2: &Quadric,
    tol_tang: f64,
    reversed: bool,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let sphere = if reversed { quad2.sphere()? } else { quad1.sphere()? };
    let torus = if reversed { quad1.torus()? } else { quad2.torus()? };
    let inter = QuadQuadGeo::sphere_torus(&sphere, &torus, tol_tang);
    treat_result_torus(quad1, quad2, &inter, empty, slin)
}

/// IntToTo: torus/torus.
pub(super) fn int_toto(
    quad1: &Quadric,
    quad2: &Quadric,
    tol_tang: f64,
    same_surf: &mut bool,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let torus1 = quad1.torus()?;
    let torus2 = quad2.torus()?;
    let inter = QuadQuadGeo::torus_torus(&torus1, &torus2, tol_tang);
    let mut ret = inter.is_done();
    if ret {
        if inter.type_inter()? == ResultType::Same {
            *empty = false;
            *same_surf = true;
        } else {
            ret = treat_result_torus(quad1, quad2, &inter, empty, slin)?;
        }
    }
    Ok(ret)
}

/// TreatResultTorus: the circles of a torus intersection as lines.
fn treat_result_torus(
    quad1: &Quadric,
    quad2: &Quadric,
    inter: &QuadQuadGeo,
    empty: &mut bool,
    slin: &mut Lines,
) -> Result<bool> {
    let mut ret = inter.is_done();
    if !ret {
        return Ok(ret);
    }
    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    match typint {
        ResultType::Empty => *empty = true,
        ResultType::Circle => {
            for i in 1..=nb_sol {
                let mut c = inter.circle(i)?;
                if quad1.type_quadric() == quad2.type_quadric() {
                    adjust_to_seam_torus(&quad1.torus()?, &mut c)?;
                }
                let (ptref, tgt) = elclib::d1_circ(0.0, &c);
                let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                let (t1, t2) = trans_eps(qwe, 0.00000001);
                slin.push(Line::G(gline_trans(Conic::Circ(c), false, t1, t2)?));
            }
        }
        _ => ret = false,
    }
    Ok(ret)
}
