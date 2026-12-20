//! Port of IntPatch_ImpPrmIntersection (IntPatch_ImpPrmIntersection.cxx/.lxx): intersection of an implicit
//! surface (plane, cylinder, sphere, cone) with a parametric one. Start points on the parametric surface's
//! restrictions (IntPatch_TheSOnBounds, made path points by ComputeTangency) and inside it
//! (IntPatch_TheSearchInside), the marching of IntPatch_TheIWalking, the walking lines with their vertices and
//! transitions, the junctions of lines at tangency points, the restriction segments (RLines with a 100-point
//! polygon), the vertices on the implicit surface's restrictions (IntPatch_RstInt::PutVertexOnLine), the removal of
//! short lines and of lines lying on a restriction (IsCoincide), and for cones, spheres and cylinders the
//! decomposition of the lines at seams and poles (DecomposeResult, in `decompose.rs`).
//!
//! `top_trans.rs` is a private copy of TopTrans_CurveTransition (occt-classify's port, not a dependency here).

mod decompose;
mod top_trans;

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::{HCurve2d, Surface};
use crate::intpatch::arc_function::ArcFunction;
use crate::intpatch::line::{IType, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::rline::RLine;
use crate::intpatch::rst_int::put_vertex_on_line;
use crate::intpatch::surf_function::SurfFunction;
use crate::intpatch::wline::{WLType, WLine};
use crate::intstart::search_inside::SearchInside;
use crate::intstart::search_on_boundaries::SearchOnBoundaries;
use crate::intsurf::path_point::PathPoint;
use crate::intsurf::quadric::Quadric;
use crate::intsurf::{quadric_tool, util as intsurf_util, LineOn2S, PntOn2S, Transition, TypeTrans};
use crate::intwalk::iwalking::IWalking;
use crate::{Error, Result};
use occt_geom::{CurveType, Shape, SurfaceType};
use occt_gp::{elclib, precision, Dir, Pnt2d, Vec3, XYZ};
use occt_math::function::{FunctionSet, FunctionSetWithDerivatives};
use occt_math::{Matrix, Vector};
use occt_topo::top_abs::{Orientation, State};
use std::f64::consts::PI;
use top_trans::CurveTransition;

/// IntPatch_ImpPrmIntersection
#[derive(Clone, Debug, Default)]
pub struct ImpPrmIntersection {
    done: bool,
    empt: bool,
    slin: Vec<Line>,
    spnt: Vec<Point>,
    my_is_start_pnt: bool,
    my_u_start: f64,
    my_v_start: f64,
}

/// gp_Vec::SetLinearForm(A1, V1, A2, V2)
#[inline]
fn lf(a1: f64, v1: &Vec3, a2: f64, v2: &Vec3) -> Vec3 {
    Vec3::new(a1 * v1.x() + a2 * v2.x(), a1 * v1.y() + a2 * v2.y(), a1 * v1.z() + a2 * v2.z())
}

/// gp_Dir(gp_Vec) with No_Exception: no zero check, a unit input kept as is.
#[inline]
fn dir_nc(v: &Vec3) -> Dir {
    let (x, y, z) = (v.x(), v.y(), v.z());
    let sq = x * x + y * y + z * z;
    let res = occt_gp::gp::resolution();
    if sq >= (1.0 - res) && sq <= (1.0 + res) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

fn arc_d1(a: &HCurve2d, t: f64) -> Result<(Pnt2d, occt_gp::Vec2d)> {
    let r = a.d1(t)?;
    Ok((r.p, r.d1))
}

/// ComputeTangency: the path points of the walk from the points on the restrictions (tangent ones, potential
/// start points with their direction oriented by the arc, vertices met by several arcs merged through
/// TopTrans_CurveTransition). Destination(i) is the index in `seqpdep` of the path point made from point i.
fn compute_tangency(
    solrst: &SearchOnBoundaries,
    seqpdep: &mut Vec<PathPoint>,
    domain: &TopolTool,
    func: &mut SurfFunction,
    psurf: &Surface,
    destination: &mut [i32],
) -> Result<()> {
    let mut seqlength: i32 = 0;
    let nb_points = solrst.nb_points();
    let mut ppoint = PathPoint::default();
    let mut x = Vector::new(1, 2);
    let mut fv = Vector::new(1, 1);
    let mut dm = Matrix::new(1, 1, 1, 2);
    for i in 1..=nb_points {
        if destination[i] != 0 {
            continue;
        }
        let pstart = solrst.point(i)?;
        let mut thearc = pstart.arc().clone();
        let mut theparam = pstart.parameter();
        let mut arcorien = domain.orientation_arc(&thearc);
        let mut ispassing = arcorien == Orientation::Internal || arcorien == Orientation::External;
        let p2d = thearc.value(theparam)?;
        x[1] = p2d.x();
        x[2] = p2d.y();
        ppoint.set_value(*pstart.value(), x[1], x[2]);
        func.values(&x, &mut fv, &mut dm);
        if let Some(e) = func.take_error() {
            return Err(e);
        }
        if func.is_tangent()? {
            ppoint.set_tangency(true);
            destination[i] = seqlength + 1;
            if !pstart.is_new() {
                let vtx = pstart.vertex()?.clone();
                for k in (i + 1)..=nb_points {
                    if destination[k] == 0 {
                        let pk = solrst.point(k)?;
                        if !pk.is_new() {
                            let vtxbis = pk.vertex()?;
                            if domain.identical(&vtx, vtxbis) {
                                thearc = pk.arc().clone();
                                theparam = pk.parameter();
                                arcorien = domain.orientation_arc(&thearc);
                                ispassing = ispassing
                                    && (arcorien == Orientation::Internal || arcorien == Orientation::External);
                                let p2d = thearc.value(theparam)?;
                                ppoint.add_uv(p2d.x(), p2d.y());
                                destination[k] = seqlength + 1;
                            }
                        }
                    }
                }
            }
            ppoint.set_passing(ispassing);
            seqpdep.push(ppoint.clone());
            seqlength += 1;
        } else {
            let mut vectg = func.direction_3d()?;
            let mut dirtg = func.direction_2d()?;
            let d = psurf.d1(x[1], x[2])?;
            let (d1u, d1v) = (d.d1u, d.d1v);
            let (_, d2d) = arc_d1(&thearc, theparam)?;
            let mut v2 = lf(d2d.x(), &d1u, d2d.y(), &d1v);
            let v1 = d1u.crossed(&d1v);
            let mut test = vectg.dot(&v1.crossed(&v2));
            if pstart.is_new() {
                if (test < 0.0 && arcorien == Orientation::Forward) || (test > 0.0 && arcorien == Orientation::Reversed) {
                    vectg = vectg.reversed();
                    dirtg = dirtg.reversed();
                }
                ppoint.set_directions(vectg, dirtg);
                ppoint.set_passing(ispassing);
                destination[i] = seqlength + 1;
                seqpdep.push(ppoint.clone());
                seqlength += 1;
            } else {
                let bidnorm = Dir::new(1.0, 1.0, 1.0)?;
                let tole = 1.0e-8;
                let mut comptrans = CurveTransition::default();
                comptrans.reset_full(dir_nc(&vectg), bidnorm, 0.0);
                let vtx = pstart.vertex()?.clone();
                if arcorien == Orientation::Forward || arcorien == Orientation::Reversed {
                    let vtxorien = domain.orientation_vertex(&vtx);
                    let loc_trans;
                    if test.abs() <= tole {
                        loc_trans = Orientation::External;
                    } else {
                        loc_trans = if (test > 0.0 && arcorien == Orientation::Forward)
                            || (test < 0.0 && arcorien == Orientation::Reversed)
                        {
                            Orientation::Forward
                        } else {
                            Orientation::Reversed
                        };
                        if arcorien == Orientation::Reversed {
                            v2 = v2.reversed();
                        }
                    }
                    comptrans.compare(tole, &dir_nc(&v2), &bidnorm, 0.0, loc_trans, vtxorien);
                }
                destination[i] = seqlength + 1;
                for k in (i + 1)..=nb_points {
                    if destination[k] == 0 {
                        let pk = solrst.point(k)?;
                        if !pk.is_new() {
                            let vtxbis = pk.vertex()?;
                            if domain.identical(&vtx, vtxbis) {
                                thearc = pk.arc().clone();
                                theparam = pk.parameter();
                                arcorien = domain.orientation_arc(&thearc);
                                ppoint.add_uv(x[1], x[2]);
                                let (p2d, d2d) = arc_d1(&thearc, theparam)?;
                                ppoint.add_uv(p2d.x(), p2d.y());
                                if arcorien == Orientation::Forward || arcorien == Orientation::Reversed {
                                    ispassing = false;
                                    v2 = lf(d2d.x(), &d1u, d2d.y(), &d1v);
                                    test = vectg.dot(&v1.crossed(&v2));
                                    let vtxorien = domain.orientation_vertex(pk.vertex()?);
                                    let loc_trans;
                                    if test.abs() <= tole {
                                        loc_trans = Orientation::External;
                                    } else {
                                        loc_trans = if (test > 0.0 && arcorien == Orientation::Forward)
                                            || (test < 0.0 && arcorien == Orientation::Reversed)
                                        {
                                            Orientation::Forward
                                        } else {
                                            Orientation::Reversed
                                        };
                                        if arcorien == Orientation::Reversed {
                                            v2 = v2.reversed();
                                        }
                                    }
                                    comptrans.compare(tole, &dir_nc(&v2), &bidnorm, 0.0, loc_trans, vtxorien);
                                }
                                destination[k] = seqlength + 1;
                            }
                        }
                    }
                }
                let mut fairpt = true;
                if !ispassing {
                    let before = comptrans.state_before();
                    let after = comptrans.state_after();
                    if before == State::Unknown || after == State::Unknown {
                        fairpt = false;
                    } else if before == State::In {
                        if after == State::In {
                            ispassing = true;
                        } else {
                            vectg = vectg.reversed();
                            dirtg = dirtg.reversed();
                        }
                    } else if after != State::In {
                        fairpt = false;
                    }
                }
                if fairpt {
                    ppoint.set_directions(vectg, dirtg);
                    ppoint.set_passing(ispassing);
                    seqpdep.push(ppoint.clone());
                    seqlength += 1;
                } else {
                    for k in i..=nb_points {
                        if destination[k] == seqlength + 1 {
                            destination[k] = -destination[k];
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Recadre: the vertex parameters brought within 1.5 PI of the line's point `param` on the periodic quadrics and
/// tori.
#[allow(clippy::too_many_arguments)]
fn recadre(
    type_s1: SurfaceType,
    type_s2: SurfaceType,
    pt: &mut Point,
    line: &LineOn2S,
    param: i32,
    mut u1: f64,
    mut v1: f64,
    mut u2: f64,
    mut v2: f64,
) {
    let (u1p, v1p, u2p, v2p) = line.value(param).parameters();
    let fix = |x: &mut f64, xp: f64| {
        while *x < xp - 1.5 * PI {
            *x += PI + PI;
        }
        while *x > xp + 1.5 * PI {
            *x -= PI + PI;
        }
    };
    match type_s1 {
        SurfaceType::Torus => {
            fix(&mut v1, v1p);
            fix(&mut u1, u1p);
        }
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => fix(&mut u1, u1p),
        _ => {}
    }
    match type_s2 {
        SurfaceType::Torus => {
            fix(&mut v2, v2p);
            fix(&mut u2, u2p);
        }
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => fix(&mut u2, u2p),
        _ => {}
    }
    pt.set_parameters(u1, v1, u2, v2);
}

/// GetLocalStep: a smaller step on surfaces with tiny resolutions and high degrees or with short C1 intervals.
fn get_local_step(s: &Surface, the_step: f64) -> Result<f64> {
    let mut a_local_step = the_step;
    let (uc, vc) = (s.u_continuity()?, s.v_continuity()?);
    if uc > Shape::C0 && vc > Shape::C0 {
        let a_s_type = s.get_type()?;
        if a_s_type == SurfaceType::BezierSurface || a_s_type == SurfaceType::BSplineSurface {
            let a_lim_res = 1.0e-10;
            let (ur, vr) = (s.u_resolution(precision::confusion())?, s.v_resolution(precision::confusion())?);
            let a_min_res = if vr < ur { vr } else { ur };
            let (du, dv) = (s.u_degree()?, s.v_degree()?);
            let a_max_deg = if du < dv { dv } else { du };
            if a_min_res < a_lim_res && a_max_deg > 3 {
                a_local_step = 0.0001;
            }
        }
    }
    if uc == Shape::C0 {
        let a_nb_int = s.nb_u_intervals(Shape::C1)?;
        if a_nb_int > 1 {
            let ints = s.u_intervals(Shape::C1)?;
            let mut a_min_int = precision::infinite();
            for i in 0..a_nb_int as usize {
                let d = ints[i + 1] - ints[i];
                if d < a_min_int {
                    a_min_int = d;
                }
            }
            a_min_int /= s.last_u_parameter() - s.first_u_parameter();
            if a_min_int < 0.002 {
                a_local_step = 0.0001;
            }
        }
    }
    if vc == Shape::C0 {
        let a_nb_int = s.nb_v_intervals(Shape::C1)?;
        if a_nb_int > 1 {
            let ints = s.v_intervals(Shape::C1)?;
            let mut a_min_int = precision::infinite();
            for i in 0..a_nb_int as usize {
                let d = ints[i + 1] - ints[i];
                if d < a_min_int {
                    a_min_int = d;
                }
            }
            a_min_int /= s.last_v_parameter() - s.first_v_parameter();
            if a_min_int < 0.002 {
                a_local_step = 0.0001;
            }
        }
    }
    Ok(if a_local_step < the_step { a_local_step } else { the_step })
}

fn check_segm_segm(the_ref_par_f: f64, the_ref_par_l: f64, the_par_f: f64, the_par_l: f64) -> bool {
    if the_par_f < the_ref_par_f || the_par_f > the_ref_par_l {
        return false;
    }
    if the_par_l < the_ref_par_f || the_par_l > the_ref_par_l {
        return false;
    }
    true
}

fn arc_of_rline(r: &RLine) -> Option<&HCurve2d> {
    if r.is_arc_on_s1() {
        r.arc_on_s1()
    } else {
        r.arc_on_s2()
    }
}

/// IsCoincide: does the line lie on the restriction `the_arc` (an iso line)? A restriction line: parallel, at the
/// same place (or one period away) and overlapping; a walking line: every point projects inside the arc and either
/// lies on it or the function vanishes at 7 points between the point and its projection.
#[allow(clippy::too_many_arguments)]
fn is_coincide(
    the_func: &mut SurfFunction,
    the_line: &Line,
    the_arc: &HCurve2d,
    is_the_surface1_using: bool,
    the_toler_3d: f64,
    the_toler_2d: f64,
    the_period: f64,
) -> Result<bool> {
    const COEFFS: [f64; 7] =
        [0.02447174185, 0.09549150281, 0.20610737385, 0.34549150281, 0.5, 0.65450849719, 0.79389262615];
    if the_line.arc_type() == IType::Restriction {
        let a_rl2 = the_line.as_rline().ok_or(Error::TypeMismatch("IsCoincide"))?;
        let Some(an_arc) = arc_of_rline(a_rl2) else {
            return Err(Error::Failure("IsCoincide: null arc"));
        };
        if an_arc.get_type() != CurveType::Line {
            return Ok(false);
        }
        let a_lin1 = the_arc.line()?;
        let a_lin2 = an_arc.line()?;
        if !a_lin1.direction().is_parallel(a_lin2.direction(), precision::angular()) {
            return Ok(false);
        }
        let a_dist = a_lin1.distance_lin(&a_lin2);
        if a_dist < the_toler_2d || (a_dist - the_period).abs() < the_toler_2d {
            let (a_rf, a_rl) = (the_arc.first_parameter(), the_arc.last_parameter());
            let (a_parf, a_parl) = (an_arc.first_parameter(), an_arc.last_parameter());
            let a_p1 = elclib::value_lin2d(a_parf, &a_lin2);
            let a_p2 = elclib::value_lin2d(a_parl, &a_lin2);
            let a_param1 = elclib::parameter_lin2d(&a_lin1, &a_p1);
            let a_param2 = elclib::parameter_lin2d(&a_lin1, &a_p2);
            if check_segm_segm(a_rf, a_rl, a_param1, a_param2) {
                return Ok(true);
            }
            return Ok(check_segm_segm(a_param1, a_param2, a_rf, a_rl));
        }
        return Ok(false);
    }
    let a_nb_pnts = the_line.nb_pnts()?;
    let (a_uaf, a_ual) = (the_arc.first_parameter(), the_arc.last_parameter());
    let an_arc_lin = the_arc.line()?;
    let mut a_x = Vector::new(1, 2);
    let mut a_val = Vector::new(1, 1);
    for a_pt_id in 1..=a_nb_pnts {
        let (a_uf, a_vf) = if is_the_surface1_using {
            the_line.point(a_pt_id)?.parameters_on_s1()
        } else {
            the_line.point(a_pt_id)?.parameters_on_s2()
        };
        let a_ploc = Pnt2d::new(a_uf, a_vf);
        let a_rparam = elclib::parameter_lin2d(&an_arc_lin, &a_ploc);
        if a_rparam < a_uaf || a_rparam > a_ual {
            return Ok(false);
        }
        let a_pmin = elclib::value_lin2d(a_rparam, &an_arc_lin);
        let a_dist = a_ploc.distance(&a_pmin);
        if a_dist < the_toler_2d || (a_dist - the_period).abs() < the_toler_2d {
            continue;
        }
        let (a_ul, a_vl) = (a_pmin.x(), a_pmin.y());
        let (du, dv) = (a_ul - a_uf, a_vl - a_vf);
        for c in COEFFS {
            a_x[1] = a_uf + c * du;
            a_x[2] = a_vf + c * dv;
            if !the_func.value(&a_x, &mut a_val) {
                if let Some(e) = the_func.take_error() {
                    return Err(e);
                }
                return Ok(false);
            }
            if the_func.root().abs() > the_toler_3d {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn clamp_v(v: &mut f64, vmin: f64, vmax: f64, tol_v: f64) {
    if *v < vmin && vmin - *v < tol_v {
        *v = vmin;
    }
    if *v > vmax && *v - vmax < tol_v {
        *v = vmax;
    }
}

impl ImpPrmIntersection {
    pub fn new() -> ImpPrmIntersection {
        ImpPrmIntersection::default()
    }

    /// SetStartPoint(U, V): the interior search starts from (U, V) instead of sampling the domain.
    pub fn set_start_point(&mut self, u: f64, v: f64) {
        self.my_is_start_pnt = true;
        self.my_u_start = u;
        self.my_v_start = v;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_ImpPrmIntersection::IsEmpty"));
        }
        Ok(self.empt)
    }
    pub fn nb_pnts(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_ImpPrmIntersection::NbPnts"));
        }
        Ok(self.spnt.len())
    }
    pub fn point(&self, index: usize) -> Result<&Point> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_ImpPrmIntersection::Point"));
        }
        index
            .checked_sub(1)
            .and_then(|i| self.spnt.get(i))
            .ok_or(Error::OutOfRange("IntPatch_ImpPrmIntersection::Point"))
    }
    pub fn nb_lines(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_ImpPrmIntersection::NbLines"));
        }
        Ok(self.slin.len())
    }
    pub fn line(&self, index: usize) -> Result<&Line> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_ImpPrmIntersection::Line"));
        }
        index
            .checked_sub(1)
            .and_then(|i| self.slin.get(i))
            .ok_or(Error::OutOfRange("IntPatch_ImpPrmIntersection::Line"))
    }
    pub fn lines(&self) -> &[Line] {
        &self.slin
    }

    /// IntPatch_ImpPrmIntersection(Surf1, D1, Surf2, D2, TolArc, TolTang, Fleche, Pas)
    #[allow(clippy::too_many_arguments)]
    pub fn with<'a>(
        surf1: &'a Surface,
        d1: &mut TopolTool<'a>,
        surf2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        fleche: f64,
        pas: f64,
    ) -> Result<ImpPrmIntersection> {
        let mut r = ImpPrmIntersection::new();
        r.perform(surf1, d1, surf2, d2, tol_arc, tol_tang, fleche, pas)?;
        Ok(r)
    }

    /// Perform(Surf1, D1, Surf2, D2, TolArc, TolTang, Fleche, Pas). One of the surfaces must be a plane, a
    /// cylinder, a sphere or a cone (Surf1 first): Standard_ConstructionError otherwise.
    #[allow(clippy::too_many_arguments)]
    pub fn perform<'a>(
        &mut self,
        surf1: &'a Surface,
        d1: &mut TopolTool<'a>,
        surf2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        fleche: f64,
        pas: f64,
    ) -> Result<()> {
        let type_s1 = surf1.get_type()?;
        let type_s2 = surf2.get_type()?;
        let mut trans1 = TypeTrans::Undecided;
        let mut trans2 = TypeTrans::Undecided;
        let mut paramf = 0.0;
        let mut paraml = 0.0;
        self.done = false;
        self.empt = true;
        self.slin.clear();
        self.spnt.clear();

        let mut reversed = false;
        let quad_of = |s: &Surface, t: SurfaceType| -> Result<Option<Quadric>> {
            Ok(match t {
                SurfaceType::Plane => Some(Quadric::from_plane(&s.plane()?)),
                SurfaceType::Cylinder => Some(Quadric::from_cylinder(&s.cylinder()?)),
                SurfaceType::Sphere => Some(Quadric::from_sphere(&s.sphere()?)),
                SurfaceType::Cone => Some(Quadric::from_cone(&s.cone()?)),
                _ => None,
            })
        };
        let quad = match quad_of(surf1, type_s1)? {
            Some(q) => q,
            None => {
                reversed = true;
                quad_of(surf2, type_s2)?.ok_or(Error::Construction("IntPatch_ImpPrmIntersection::Perform"))?
            }
        };
        let a_local_pas = if reversed { get_local_step(surf1, pas)? } else { get_local_step(surf2, pas)? };

        let mut func = SurfFunction::new(&quad);
        func.set_tolerance(quadric_tool::tolerance(&quad)?);
        let mut afunc = ArcFunction::new();
        afunc.set_quadric(&quad);
        let psurf: &'a Surface = if reversed { surf1 } else { surf2 };
        func.set_surface(psurf);
        afunc.set_surface(psurf);

        let mut solrst = SearchOnBoundaries::new();
        {
            let pdom: &mut TopolTool<'a> = if reversed { &mut *d1 } else { &mut *d2 };
            solrst.perform(&mut afunc, pdom, tol_arc, tol_tang, false)?;
        }
        if !solrst.is_done() {
            return Ok(());
        }
        let mut seqpdep: Vec<PathPoint> = Vec::new();
        let mut seqpins = Vec::new();
        let nb_point_rst = solrst.nb_points();
        let mut destination = vec![0i32; nb_point_rst + 2];
        if nb_point_rst != 0 {
            let pdom: &TopolTool = if reversed { &*d1 } else { &*d2 };
            compute_tangency(&solrst, &mut seqpdep, pdom, &mut func, psurf, &mut destination)?;
        }

        let mut search_ins = true;
        if quad.type_quadric() == SurfaceType::Plane && solrst.nb_segments() > 0 {
            search_ins = false;
            let t: &mut TopolTool<'a> = if reversed { &mut *d1 } else { &mut *d2 };
            let a_nb_samples = t.nb_samples()?;
            let mut valf = Vector::new(1, 1);
            let mut uvap = Vector::new(1, 2);
            let (s2d, _) = t.sample_point(1)?;
            uvap[1] = s2d.x();
            uvap[2] = s2d.y();
            func.value(&uvap, &mut valf);
            if let Some(e) = func.take_error() {
                return Err(e);
            }
            let rvalf = 1.0f64.copysign(valf[1]);
            for i in 2..=a_nb_samples {
                let (s2d, _) = t.sample_point(i)?;
                uvap[1] = s2d.x();
                uvap[2] = s2d.y();
                func.value(&uvap, &mut valf);
                if let Some(e) = func.take_error() {
                    return Err(e);
                }
                if rvalf * valf[1] < 0.0 {
                    search_ins = true;
                    break;
                }
            }
        }
        if search_ins {
            let mut solins = SearchInside::new();
            if self.my_is_start_pnt {
                solins.perform_from(&mut func, psurf, self.my_u_start, self.my_v_start)?;
            } else {
                let t: &mut TopolTool<'a> = if reversed { &mut *d1 } else { &mut *d2 };
                solins.perform(&mut func, psurf, t, tol_tang)?;
            }
            for i in 1..=solins.nb_points()? {
                seqpins.push(*solins.value(i)?);
            }
        }

        if !seqpdep.is_empty() || !seqpins.is_empty() {
            let mut iwalk = IWalking::new(tol_tang, fleche, a_local_pas, false);
            iwalk.perform(&seqpdep, &seqpins, &mut func, psurf, reversed)?;
            if !iwalk.is_done() {
                return Ok(());
            }
            let tol_v = 1.0e-14;
            let (vmin, vmax) = if !reversed {
                (surf1.first_v_parameter(), surf1.last_v_parameter())
            } else {
                (surf2.first_v_parameter(), surf2.last_v_parameter())
            };
            let mut ptdeb = Point::new();
            let mut ptfin = Point::new();
            let mut ppoint;
            let nblines = iwalk.nb_lines()?;
            for j in 1..=nblines {
                let iwline = &mut iwalk.lines_mut()[j - 1];
                let mut thelin = iwline.take_line();
                let iwline = &*iwline;
                let nbpts = thelin.nb_points();
                if nbpts < 2 {
                    continue;
                }
                let (tgl, mut k) = iwline.tangent_vector();
                let mut tgline = tgl;
                if !(k >= 1 && k <= nbpts) {
                    k = nbpts >> 1;
                }
                let valpt = *thelin.value(k).value();
                let (norm1, norm2);
                if !reversed {
                    let (u2, v2) = thelin.value(k).parameters_on_s2();
                    norm1 = quad.normale(&valpt)?;
                    let d = surf2.d1(u2, v2)?;
                    norm2 = d.d1u.crossed(&d.d1v);
                } else {
                    let (u2, v2) = thelin.value(k).parameters_on_s1();
                    norm2 = quad.normale(&valpt)?;
                    let d = surf1.d1(u2, v2)?;
                    norm1 = d.d1u.crossed(&d.d1v);
                }
                if tgline.dot_cross(&norm2, &norm1) > 0.0 {
                    trans1 = TypeTrans::Out;
                    trans2 = TypeTrans::In;
                } else {
                    trans1 = TypeTrans::In;
                    trans2 = TypeTrans::Out;
                }

                let typ_quad = quad.type_quadric();
                let valpt = *thelin.value(1).value();
                let (mut an_u1, mut v1) = quad.parameters(&valpt);
                clamp_v(&mut v1, vmin, vmax, tol_v);
                let (mut an_u2, mut an_v2);
                if reversed {
                    thelin.set_uv(1, false, an_u1, v1);
                    (an_u2, an_v2) = thelin.value(1).parameters_on_s1();
                } else {
                    thelin.set_uv(1, true, an_u1, v1);
                    (an_u2, an_v2) = thelin.value(1).parameters_on_s2();
                }
                let arecadr =
                    typ_quad == SurfaceType::Cylinder || typ_quad == SurfaceType::Cone || typ_quad == SurfaceType::Sphere;
                for k in 2..=nbpts {
                    let valpt = *thelin.value(k).value();
                    let (mut u1, mut v1) = quad.parameters(&valpt);
                    clamp_v(&mut v1, vmin, vmax, tol_v);
                    if arecadr {
                        let mut a_cf = 0.0;
                        let a_two_pi = PI + PI;
                        if (u1 - an_u1) > 1.5 * PI {
                            while (u1 - an_u1) > (1.5 * PI + a_cf * a_two_pi) {
                                a_cf += 1.0;
                            }
                            u1 -= a_cf * a_two_pi;
                        } else {
                            while (u1 - an_u1) < (-1.5 * PI - a_cf * a_two_pi) {
                                a_cf += 1.0;
                            }
                            u1 += a_cf * a_two_pi;
                        }
                    }
                    let (on_q, on_p, type_for_u) = if reversed { (false, true, type_s1) } else { (true, false, type_s2) };
                    thelin.set_uv(k, on_q, u1, v1);
                    let (mut u2, mut v2) = if reversed {
                        thelin.value(k).parameters_on_s1()
                    } else {
                        thelin.value(k).parameters_on_s2()
                    };
                    // OCCT tests typeS1 for U when reversed (the parametric surface) and typeS2 for V in both cases.
                    if matches!(
                        type_for_u,
                        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus
                    ) {
                        while u2 < an_u2 - 1.5 * PI {
                            u2 += PI + PI;
                        }
                        while u2 > an_u2 + 1.5 * PI {
                            u2 -= PI + PI;
                        }
                    }
                    if type_s2 == SurfaceType::Torus {
                        while v2 < an_v2 - 1.5 * PI {
                            v2 += PI + PI;
                        }
                        while v2 > an_v2 + 1.5 * PI {
                            v2 -= PI + PI;
                        }
                    }
                    thelin.set_uv(k, on_p, u2, v2);
                    an_u1 = u1;
                    an_u2 = u2;
                    an_v2 = v2;
                }

                let mut wline = WLine::new(thelin, false, LineTrans::Trans(trans1, trans2));
                wline.set_creating_way_info(WLType::ImpPrm);

                if iwline.has_first_point() && !iwline.is_tangent_at_begining() {
                    let indfirst = iwline.first_point_index()?;
                    ppoint = seqpdep[(indfirst - 1) as usize].clone();
                    tgline = ppoint.direction_3d()?;
                    let mut themult = ppoint.multiplicity();
                    for i in (1..=nb_point_rst).rev() {
                        if destination[i] == indfirst {
                            let (u1, v1, u2, v2, d);
                            if !reversed {
                                let (a, mut b) = quad.parameters(ppoint.value());
                                clamp_v(&mut b, vmin, vmax, tol_v);
                                (u1, v1) = (a, b);
                                (u2, v2) = ppoint.parameters(themult)?;
                                d = surf2.d1(u2, v2)?;
                            } else {
                                let (a, mut b) = quad.parameters(ppoint.value());
                                clamp_v(&mut b, vmin, vmax, tol_v);
                                (u2, v2) = (a, b);
                                (u1, v1) = ppoint.parameters(themult)?;
                                d = surf1.d1(u1, v1)?;
                            }
                            let vec_normale = d.d1u.crossed(&d.d1v);
                            ptdeb.set_value_tol(ppoint.value(), tol_arc, false);
                            ptdeb.set_parameters(u1, v1, u2, v2);
                            ptdeb.set_parameter(1.0);
                            recadre(type_s1, type_s2, &mut ptdeb, wline.curve(), 1, u1, v1, u2, v2);
                            let sp = solrst.point(i)?;
                            let currentarc = sp.arc().clone();
                            let currentparam = sp.parameter();
                            let (_, d2d) = arc_d1(&currentarc, currentparam)?;
                            let tgrst = lf(d2d.x(), &d.d1u, d2d.y(), &d.d1v);
                            let (mut tline, mut tarc) = (Transition::default(), Transition::default());
                            if vec_normale.square_magnitude() > 1e-13 {
                                let dn = dir_nc(&vec_normale);
                                intsurf_util::make_transition(&tgline, &tgrst, &dn, &mut tline, &mut tarc);
                            } else {
                                tline.set_value_type(true, TypeTrans::Undecided);
                                tarc.set_value_type(true, TypeTrans::Undecided);
                            }
                            ptdeb.set_arc(reversed, Some(currentarc), currentparam, tline, tarc);
                            if !sp.is_new() {
                                ptdeb.set_vertex(reversed, Some(sp.vertex()?.clone()));
                            }
                            wline.add_vertex(&ptdeb, false);
                            if themult == 0 {
                                wline.set_first_point(wline.nb_vertex());
                            }
                            themult -= 1;
                        }
                    }
                } else {
                    let tang = iwline.is_tangent_at_begining();
                    let p0 = *wline.curve().value(1);
                    let (u1, v1) = p0.parameters_on_s1();
                    let (u2, v2) = p0.parameters_on_s2();
                    ptdeb.set_value_tol(p0.value(), tol_arc, tang);
                    ptdeb.set_parameters(u1, v1, u2, v2);
                    ptdeb.set_parameter(1.0);
                    wline.add_vertex(&ptdeb, false);
                    wline.set_first_point(wline.nb_vertex());
                }
                if iwline.has_last_point() && !iwline.is_tangent_at_end() {
                    let indlast = iwline.last_point_index()?;
                    ppoint = seqpdep[(indlast - 1) as usize].clone();
                    tgline = ppoint.direction_3d()?.reversed();
                    let mut themult = ppoint.multiplicity();
                    for i in (1..=nb_point_rst).rev() {
                        if destination[i] == indlast {
                            let (u1, v1, u2, v2, d);
                            if !reversed {
                                let (a, mut b) = quad.parameters(ppoint.value());
                                clamp_v(&mut b, vmin, vmax, tol_v);
                                (u1, v1) = (a, b);
                                (u2, v2) = ppoint.parameters(themult)?;
                                d = surf2.d1(u2, v2)?;
                            } else {
                                let (a, mut b) = quad.parameters(ppoint.value());
                                clamp_v(&mut b, vmin, vmax, tol_v);
                                (u2, v2) = (a, b);
                                (u1, v1) = ppoint.parameters(themult)?;
                                d = surf1.d1(u1, v1)?;
                            }
                            let vec_normale = d.d1u.crossed(&d.d1v);
                            ptfin.set_value_tol(ppoint.value(), tol_arc, false);
                            ptfin.set_parameters(u1, v1, u2, v2);
                            ptfin.set_parameter(nbpts as f64);
                            recadre(type_s1, type_s2, &mut ptfin, wline.curve(), nbpts - 1, u1, v1, u2, v2);
                            let sp = solrst.point(i)?;
                            let currentarc = sp.arc().clone();
                            let currentparam = sp.parameter();
                            let (_, d2d) = arc_d1(&currentarc, currentparam)?;
                            let tgrst = lf(d2d.x(), &d.d1u, d2d.y(), &d.d1v);
                            let (mut tline, mut tarc) = (Transition::default(), Transition::default());
                            if vec_normale.square_magnitude() > 1e-13 {
                                let dn = dir_nc(&vec_normale);
                                intsurf_util::make_transition(&tgline, &tgrst, &dn, &mut tline, &mut tarc);
                            } else {
                                tline.set_value_type(true, TypeTrans::Undecided);
                                tarc.set_value_type(true, TypeTrans::Undecided);
                            }
                            ptfin.set_arc(reversed, Some(currentarc), currentparam, tline, tarc);
                            if !sp.is_new() {
                                ptfin.set_vertex(reversed, Some(sp.vertex()?.clone()));
                            }
                            wline.add_vertex(&ptfin, false);
                            if themult == 0 {
                                wline.set_last_point(wline.nb_vertex());
                            }
                            themult -= 1;
                        }
                    }
                } else {
                    let tang = iwline.is_tangent_at_end();
                    let pn = *wline.curve().value(nbpts);
                    let (u1, v1) = pn.parameters_on_s1();
                    let (u2, v2) = pn.parameters_on_s2();
                    ptfin.set_value_tol(pn.value(), tol_arc, tang);
                    ptfin.set_parameters(u1, v1, u2, v2);
                    ptfin.set_parameter(nbpts as f64);
                    wline.add_vertex(&ptfin, false);
                    wline.set_last_point(wline.nb_vertex());
                }
                self.slin.push(Line::W(wline));
            }

            // Junctions between lines: only at tangency points.
            let nblines = self.slin.len();
            for j in 1..nblines {
                let (mut dofirst, mut dolast) = (false, false);
                let (mut indfirst, mut indlast) = (0, 0);
                {
                    let wlin1 = self.slin[j - 1].as_wline().expect("walking line");
                    if wlin1.has_first_point() {
                        let (p, i) = wlin1.first_point_index()?;
                        ptdeb = p.clone();
                        indfirst = i;
                        if ptdeb.is_tangency_point() {
                            dofirst = true;
                        }
                    }
                    if wlin1.has_last_point() {
                        let (p, i) = wlin1.last_point_index()?;
                        ptfin = p.clone();
                        indlast = i;
                        if ptfin.is_tangency_point() {
                            dolast = true;
                        }
                    }
                }
                if dofirst || dolast {
                    for k in (j + 1)..=nblines {
                        let wlin2 = self.slin[k - 1].as_wline_mut().expect("walking line");
                        for at_last in [false, true] {
                            let has = if at_last { wlin2.has_last_point() } else { wlin2.has_first_point() };
                            if !has {
                                continue;
                            }
                            let (p, ind2) = if at_last { wlin2.last_point_index()? } else { wlin2.first_point_index()? };
                            let mut ptbis = p.clone();
                            if ptbis.is_tangency_point() {
                                if dofirst && ptdeb.value().distance(ptbis.value()) <= tol_arc {
                                    ptdeb.set_multiple(true);
                                    if !ptbis.is_multiple() {
                                        ptbis.set_multiple(true);
                                        wlin2.replace(ind2, &ptbis);
                                    }
                                }
                                if dolast && ptfin.value().distance(ptbis.value()) <= tol_arc {
                                    ptfin.set_multiple(true);
                                    if !ptbis.is_multiple() {
                                        ptbis.set_multiple(true);
                                        wlin2.replace(ind2, &ptbis);
                                    }
                                }
                            }
                        }
                    }
                    let wlin1 = self.slin[j - 1].as_wline_mut().expect("walking line");
                    if dofirst {
                        wlin1.replace(indfirst, &ptdeb);
                    }
                    if dolast {
                        wlin1.replace(indlast, &ptfin);
                    }
                }
            }
        }

        // The segments.
        let nb_segm = solrst.nb_segments();
        for i in 1..=nb_segm {
            let thesegm = solrst.segment(i)?.clone();
            if thesegm.has_first_point() && thesegm.has_last_point() {
                let mut tol2 = precision::confusion();
                tol2 *= tol2;
                let a_pf = *thesegm.first_point()?.value();
                let a_pl = *thesegm.last_point()?.value();
                if a_pf.square_distance(&a_pl) <= tol2 {
                    paramf = thesegm.first_point()?.parameter();
                    paraml = thesegm.last_point()?.parameter();
                    let p2d = thesegm.curve().value(0.57735 * paramf + 0.42265 * paraml)?;
                    let a_pm = if reversed { surf1.d0(p2d.x(), p2d.y())? } else { surf2.d0(p2d.x(), p2d.y())? };
                    if a_pm.square_distance(&a_pf) <= tol2 {
                        continue;
                    }
                }
            }
            let (mut dofirst, mut dolast) = (false, false);
            let (mut procf, mut procl) = (false, false);
            let mut the_point_at_beg = Point::new();
            let mut the_point_at_end = Point::new();
            let mut transition_ok = false;
            let mut pstart_f = None;
            let mut pstart_l = None;
            for at_end in [false, true] {
                let has = if at_end { thesegm.has_last_point() } else { thesegm.has_first_point() };
                if !has {
                    continue;
                }
                let ps = if at_end { thesegm.last_point()?.clone() } else { thesegm.first_point()?.clone() };
                let param = ps.parameter();
                let p2d = thesegm.curve().value(param)?;
                let pt = if at_end { &mut the_point_at_end } else { &mut the_point_at_beg };
                if at_end {
                    dolast = true;
                    paraml = param;
                } else {
                    dofirst = true;
                    paramf = param;
                }
                let pp = *ps.value();
                pt.set_value_tol(&pp, ps.tolerance(), false);
                let (u1, v1, u2, v2);
                if !reversed {
                    (u1, v1) = quad.parameters(&pp);
                    (u2, v2) = (p2d.x(), p2d.y());
                } else {
                    (u2, v2) = quad.parameters(&pp);
                    (u1, v1) = (p2d.x(), p2d.y());
                }
                pt.set_parameters(u1, v1, u2, v2);
                pt.set_parameter(param);
                if !ps.is_new() {
                    pt.set_vertex(reversed, Some(ps.vertex()?.clone()));
                }
                pt.set_arc(reversed, Some(thesegm.curve().clone()), param, Transition::default(), Transition::default());
                let da = surf1.d1(u1, v1)?;
                let norm1 = da.d1u.crossed(&da.d1v);
                let db = surf2.d1(u2, v2)?;
                let norm2 = db.d1u.crossed(&db.d1v);
                let (_, d2d) = arc_d1(thesegm.curve(), param)?;
                let tgline =
                    if reversed { lf(d2d.x(), &da.d1u, d2d.y(), &da.d1v) } else { lf(d2d.x(), &db.d1u, d2d.y(), &db.d1v) };
                let t = tgline.dot_cross(&norm2, &norm1);
                transition_ok = true;
                if t > 0.00000001 {
                    trans1 = TypeTrans::Out;
                    trans2 = TypeTrans::In;
                } else if t < -0.00000001 {
                    trans1 = TypeTrans::In;
                    trans2 = TypeTrans::Out;
                } else {
                    transition_ok = false;
                }
                if at_end {
                    pstart_l = Some(ps);
                } else {
                    pstart_f = Some(ps);
                }
            }
            let mut rline = if !transition_ok {
                RLine::new(false, LineTrans::Undecided)
            } else {
                RLine::new(false, LineTrans::Trans(trans1, trans2))
            };
            if reversed {
                rline.set_arc_on_s1(Some(thesegm.curve().clone()));
            } else {
                rline.set_arc_on_s2(Some(thesegm.curve().clone()));
            }
            if thesegm.has_first_point() {
                rline.add_vertex(&the_point_at_beg, false);
                rline.set_first_point(rline.nb_vertex());
            }
            if thesegm.has_last_point() {
                rline.add_vertex(&the_point_at_end, false);
                rline.set_last_point(rline.nb_vertex());
            }
            if dofirst && dolast {
                let mut thelin = LineOn2S::new();
                let arcsegm = thesegm.curve();
                let nbsample = 100;
                let mut p2s = PntOn2S::new();
                for j in 1..=nbsample {
                    let prm = paramf + (j - 1) as f64 * (paraml - paramf) / (nbsample - 1) as f64;
                    let p2d = arcsegm.value(prm)?;
                    if !reversed {
                        let ptpoly = surf2.d0(p2d.x(), p2d.y())?;
                        let (u1, v1) = quad.parameters(&ptpoly);
                        p2s.set_value(&ptpoly, u1, v1, p2d.x(), p2d.y());
                    } else {
                        let ptpoly = surf1.d0(p2d.x(), p2d.y())?;
                        let (u2, v2) = quad.parameters(&ptpoly);
                        p2s.set_value(&ptpoly, p2d.x(), p2d.y(), u2, v2);
                    }
                    thelin.add(&p2s);
                }
                rline.add(thelin);
            }
            if dofirst || dolast {
                let pf = pstart_f.as_ref().map(|p| *p.value());
                let pl = pstart_l.as_ref().map(|p| *p.value());
                for slinj in self.slin.iter_mut() {
                    let nbpts = slinj.nb_vertex();
                    for k in 1..=nbpts {
                        let mut ptd = slinj.vertex(k).clone();
                        if dofirst && ptd.value().distance(&pf.unwrap()) <= tol_arc {
                            ptd.set_multiple(true);
                            replace_vertex(slinj, k, &ptd);
                            ptd.set_parameter(paramf);
                            rline.add_vertex(&ptd, false);
                            if !procf {
                                procf = true;
                                rline.set_first_point(rline.nb_vertex());
                            }
                        }
                        if dolast {
                            if dofirst {
                                ptd = slinj.vertex(k).clone();
                            }
                            if ptd.value().distance(&pl.unwrap()) <= tol_arc {
                                ptd.set_multiple(true);
                                replace_vertex(slinj, k, &ptd);
                                ptd.set_parameter(paraml);
                                rline.add_vertex(&ptd, false);
                                if !procl {
                                    procl = true;
                                    rline.set_last_point(rline.nb_vertex());
                                }
                            }
                        }
                    }
                }
            }
            self.slin.push(Line::R(rline));
        }

        // The restrictions of the implicit surface.
        let mut i = 1usize;
        let mut a_nb_lin = self.slin.len();
        while i <= a_nb_lin {
            {
                let l = &mut self.slin[i - 1];
                if !reversed {
                    put_vertex_on_line(l, surf1, d1, surf2, true, tol_tang)?;
                } else {
                    put_vertex_on_line(l, surf2, d2, surf1, false, tol_tang)?;
                }
            }
            let a_l = &self.slin[i - 1];
            if a_l.nb_pnts()? <= 2 {
                let mut a_cond = a_l.nb_pnts()? < 2;
                if !a_cond {
                    a_cond = a_l.point(1)?.is_same(a_l.point(2)?, precision::confusion(), -1.0);
                }
                if a_cond {
                    self.slin.remove(i - 1);
                    a_nb_lin -= 1;
                    continue;
                }
            }
            if a_l.arc_type() == IType::Walking {
                let w = self.slin.remove(i - 1);
                self.slin.push(w);
                a_nb_lin -= 1;
                continue;
            }
            i += 1;
        }

        // Restriction lines first, then walking lines.
        let a_tol3d = if func.tolerance() < tol_tang { tol_tang } else { func.tolerance() };
        let a_qsurf = if reversed { surf2 } else { surf1 };
        let an_other_surf = if reversed { surf1 } else { surf2 };
        let mut i = 1usize;
        while i <= self.slin.len() {
            let (an_arc, arc1_on_s1) = match self.slin[i - 1].as_rline() {
                None => break,
                Some(r) => (arc_of_rline(r).cloned().ok_or(Error::Failure("ImpPrm: null arc"))?, r.is_arc_on_s1()),
            };
            if an_arc.get_type() != CurveType::Line {
                break;
            }
            let mut is_first_deleted = false;
            let mut j = i + 1;
            while j <= self.slin.len() {
                let al2_is_r = self.slin[j - 1].as_rline().is_some();
                if let Some(r2) = self.slin[j - 1].as_rline() {
                    let a2 = arc_of_rline(r2).ok_or(Error::Failure("ImpPrm: null arc"))?;
                    if a2.get_type() != CurveType::Line {
                        j += 1;
                        continue;
                    }
                }
                let a_dir = *an_arc.line()?.direction();
                let mut a_tol2d = an_other_surf.u_resolution(a_tol3d)?;
                let mut a_period = if an_other_surf.is_v_periodic()? { an_other_surf.v_period()? } else { 0.0 };
                if a_dir.x().abs() < 0.5 {
                    a_tol2d = an_other_surf.v_resolution(a_tol3d)?;
                    a_period = if an_other_surf.is_u_periodic()? { an_other_surf.u_period()? } else { 0.0 };
                }
                let is_coinc =
                    is_coincide(&mut func, &self.slin[j - 1], &an_arc, arc1_on_s1, a_tol3d, a_tol2d, a_period)?;
                if is_coinc {
                    if !al2_is_r {
                        self.slin.remove(j - 1);
                        continue;
                    }
                    let a2 = arc_of_rline(self.slin[j - 1].as_rline().unwrap()).unwrap();
                    let a_range2 = a2.last_parameter() - a2.first_parameter();
                    let a_range1 = an_arc.last_parameter() - an_arc.first_parameter();
                    if a_range2 > a_range1 {
                        is_first_deleted = true;
                        break;
                    }
                    self.slin.remove(j - 1);
                    continue;
                }
                j += 1;
            }
            if is_first_deleted {
                self.slin.remove(i - 1);
                continue;
            }
            i += 1;
        }

        self.empt = self.slin.is_empty() && self.spnt.is_empty();
        self.done = true;
        if self.slin.is_empty() {
            return Ok(());
        }
        let tq = quad.type_quadric();
        let is_decompose_required = matches!(
            tq,
            SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Cylinder | SurfaceType::Torus
        );
        if !is_decompose_required {
            return Ok(());
        }
        let pdomain: &mut TopolTool<'a> = if reversed { d1 } else { d2 };
        let mut dslin: Vec<Line> = Vec::new();
        let mut is_decompose = false;
        for l in self.slin.iter_mut() {
            if decompose::decompose_result(
                l,
                reversed,
                &quad,
                pdomain,
                a_qsurf,
                an_other_surf,
                tol_arc,
                a_tol3d,
                &mut dslin,
            )? {
                is_decompose = true;
            }
        }
        if !is_decompose {
            return Ok(());
        }
        self.slin = dslin;
        Ok(())
    }
}

fn replace_vertex(l: &mut Line, k: i32, p: &Point) {
    match l {
        Line::W(w) => w.replace(k, p),
        Line::R(r) => r.replace(k, p),
        _ => {}
    }
}

