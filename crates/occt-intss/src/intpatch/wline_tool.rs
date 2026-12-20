//! Port of IntPatch_WLineTool.cxx: ComputePurgedWLine (removes coincident, out-of-domain and collinear points
//! from a walking line), JoinWLines (joins walking lines that share an end) and ExtendTwoWLines (extends and joins
//! walking lines across a seam or a singular point), with all their static helpers.
//!
//! OCCT shares point sequences between handles and keeps references to sequence nodes across modifications;
//! the port reproduces the observable results (see the notes on each function).

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intimp::eval;
use crate::intpatch::line::{curvature_radius_of_inters_line, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::special_points::adjust_point_and_vertex;
use crate::intpatch::wline::{WLType, WLine};
use crate::intsurf::line_on_2s::LineOn2S;
use crate::intsurf::pnt_on_2s::PntOn2S;
use crate::{Error, Result};
use occt_bnd::bnd_range::IntersectStatus;
use occt_bnd::{BndBox2d, BndRange};
use occt_geom::{Shape, SurfaceType};
use occt_gp::gp::resolution;
use occt_gp::precision;
use occt_gp::{elclib, elslib, Dir, Pnt, Pnt2d, Vec2d, Vec3, XY, XYZ};
use occt_topo::top_abs::State;

/// IntPatch_WLineTool::myMaxConcatAngle ("pure empirical value").
pub const MAX_CONCAT_ANGLE: f64 = std::f64::consts::PI / 6.0;

const DIS_LAST_LAST: u32 = 0x01;
const DIS_LAST_FIRST: u32 = 0x02;
const DIS_FIRST_LAST: u32 = 0x04;
const DIS_FIRST_FIRST: u32 = 0x08;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ConnectionType {
    NotConnected,
    Singular,
    Common,
    ReqExtend,
}

const MIN_NB_BAD_DISTR: i32 = 15;
const NB_SINGLE_BEZIER: i32 = 30;

/// gp_Dir(XYZ) as release OCCT builds it (No_Exception: the zero-norm check is compiled out, a null vector gives
/// NaN coordinates).
#[inline]
fn release_dir(v: XYZ) -> Dir {
    let sq = v.x * v.x + v.y * v.y + v.z * v.z;
    if sq >= (1.0 - resolution()) && sq <= (1.0 + resolution()) {
        return Dir::from_xyz_unchecked(v);
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(v.x / d, v.y / d, v.z / d))
}

/// gp_Vec::Angle in release OCCT: no null-magnitude check, NaN for a null vector (so `angle > x` is false).
#[inline]
fn release_angle(a: &Vec3, b: &Vec3) -> f64 {
    release_dir(a.xyz()).angle(&release_dir(b.xyz()))
}

/// Vertex(i) of a line, with the release-OCCT out-of-range read (undefined behaviour) reported as an error.
fn vtx(w: &WLine, i: i32) -> Result<&Point> {
    if i < 1 || i > w.nb_vertex() {
        return Err(Error::OutOfRange("IntPatch_WLine::Vertex (undefined in release OCCT)"));
    }
    Ok(w.vertex(i))
}

fn new_local_wline(line: LineOn2S, way: WLType, vertices: &[Point]) -> WLine {
    let mut w = WLine::new(line, false, LineTrans::Undecided);
    w.set_creating_way_info(way);
    for v in vertices {
        w.add_vertex(v, false);
    }
    w
}

/// FillPointsHash: 0 keep, 1 delete, -1 vertex (1-based, index 0 unused).
fn fill_points_hash(w: &WLine) -> Result<Vec<i32>> {
    let mut hash = vec![0i32; w.nb_pnts() as usize + 1];
    for v in w.vertices() {
        let idx = v.parameter_on_line() as i32;
        if idx < 1 || idx > w.nb_pnts() {
            return Err(Error::OutOfRange("FillPointsHash: vertex index (undefined in release OCCT)"));
        }
        hash[idx as usize] = -1;
    }
    Ok(hash)
}

/// MakeNewWLine: the walking line of the points the hash keeps (`hash` is changed as in OCCT).
fn make_new_wline(w: &WLine, hash: &mut [i32], is_outer: bool) -> Result<WLine> {
    let mut purged = LineOn2S::new();
    let mut vertices: Vec<Point> = Vec::new();
    let mut old_line_idx = 1;
    let mut vertex_idx = 1;
    let mut index_prev: i32 = -1;
    let mut idx_old: i32 = -1;
    let mut pprev = Pnt::default();
    let mut pold = Pnt::default();
    let upper = hash.len() as i32 - 1;
    let mut i = 1;
    while i <= upper {
        if hash[i as usize] == 0 {
            let p = *w.point(i).value();
            let sq_dist_prev = pprev.square_distance(&pold);
            let sq_dist = pprev.square_distance(&p);
            let ratio = if sq_dist_prev < resolution() { 0.0 } else { 9.0 * sq_dist / sq_dist_prev };
            if is_outer
                || ratio < resolution()
                || (1.0 < ratio && ratio < 81.0)
                || (i - index_prev <= 1)
                || (i - idx_old <= 1)
            {
                purged.add(w.point(i));
                old_line_idx += 1;
                pold = pprev;
                pprev = p;
                idx_old = index_prev;
                index_prev = i;
            } else if sq_dist >= sq_dist_prev * 9.0 {
                i = (i + index_prev) / 2;
                hash[i as usize] = 0;
                i -= 1;
            } else {
                if index_prev - idx_old > 1 {
                    purged.remove_point(purged.nb_points());
                    old_line_idx -= 1;
                    i = (idx_old + index_prev) / 2;
                    hash[i as usize] = 0;
                    pprev = pold;
                    index_prev = idx_old;
                } else {
                    pold = pprev;
                    idx_old = index_prev;
                }
                i -= 1;
            }
        } else if hash[i as usize] == -1 {
            let mut v = vtx(w, vertex_idx)?.clone();
            vertex_idx += 1;
            v.set_parameter(old_line_idx as f64);
            old_line_idx += 1;
            vertices.push(v);
            purged.add(w.point(i));
            pprev = *w.point(i).value();
            pold = pprev;
            index_prev = i;
            idx_old = i;
        }
        i += 1;
    }
    Ok(new_local_wline(purged, w.get_creating_way(), &vertices))
}

/// MovePoint: clamps (U, V) to the surface's parameter range.
fn move_point(s: &Surface, u: &mut f64, v: &mut f64) {
    if *u < s.first_u_parameter() {
        *u = s.first_u_parameter();
    }
    if *u > s.last_u_parameter() {
        *u = s.last_u_parameter();
    }
    if *v < s.first_v_parameter() {
        *v = s.first_v_parameter();
    }
    if *v > s.last_v_parameter() {
        *v = s.last_v_parameter();
    }
}

/// DeleteOuterPoints: `None` stands for OCCT returning the input line itself.
fn delete_outer_points(
    w: &WLine,
    s1: &Surface,
    s2: &Surface,
    dom1: &TopolTool,
    dom2: &TopolTool,
) -> Result<Option<WLine>> {
    let mut hash = fill_points_hash(w)?;
    if s1.is_u_periodic()? || s1.is_v_periodic()? || s2.is_u_periodic()? || s2.is_v_periodic()? {
        return Ok(None);
    }
    let nb = w.nb_pnts();
    let mut is_all_deleted = true;
    let mut changed_first = false;
    let mut first_geom_idx = 1;
    for i in 1..=nb {
        let (x1, y1, x2, y2) = w.point(i).parameters();
        let st1 = dom1.classify(&Pnt2d::new(x1, y1), precision::confusion(), true);
        let st2 = dom2.classify(&Pnt2d::new(x2, y2), precision::confusion(), true);
        if st1 == State::Out || st2 == State::Out {
            hash[i as usize] = 1;
            changed_first = true;
        } else {
            is_all_deleted = false;
            first_geom_idx = (i - 1).max(1);
            if hash[i as usize] == -1 {
                first_geom_idx = i;
            }
            hash[i as usize] = -1;
            break;
        }
    }
    if is_all_deleted {
        return Ok(None);
    }
    let mut changed_last = false;
    let mut last_geom_idx = nb;
    let mut i = nb;
    while i >= 1 {
        let (x1, y1, x2, y2) = w.point(i).parameters();
        let st1 = dom1.classify(&Pnt2d::new(x1, y1), precision::confusion(), true);
        let st2 = dom2.classify(&Pnt2d::new(x2, y2), precision::confusion(), true);
        if st1 == State::Out || st2 == State::Out {
            hash[i as usize] = 1;
            changed_last = true;
        } else {
            last_geom_idx = (i + 1).min(nb);
            if hash[i as usize] == -1 {
                last_geom_idx = i;
            }
            hash[i as usize] = -1;
            break;
        }
        i -= 1;
    }
    if !changed_first && !changed_last {
        return Ok(None);
    }
    let mut local = make_new_wline(w, &mut hash, true)?;
    if changed_first {
        let mut v = vtx(&local, 1)?.clone();
        v.set_value(w.point(first_geom_idx).value());
        let (mut u1, mut v1, mut u2, mut v2) = w.point(first_geom_idx).parameters();
        move_point(s1, &mut u1, &mut v1);
        move_point(s2, &mut u2, &mut v2);
        v.set_parameters(u1, v1, u2, v2);
        local.replace(1, &v);
        local.set_point(1, &v);
    }
    if changed_last {
        let nv = local.nb_vertex();
        let mut v = vtx(&local, nv)?.clone();
        v.set_value(w.point(last_geom_idx).value());
        let (mut u1, mut v1, mut u2, mut v2) = w.point(last_geom_idx).parameters();
        move_point(s1, &mut u1, &mut v1);
        move_point(s2, &mut u2, &mut v2);
        v.set_parameters(u1, v1, u2, v2);
        local.replace(nv, &v);
        let np = local.nb_pnts();
        local.set_point(np, &v);
    }
    Ok(Some(local))
}

fn is_inside_in_2d(base_pnt: &Pnt2d, base_vec: &Vec2d, next_pnt: &Pnt2d, square_max_dist: f64) -> bool {
    let v = Vec2d::from_points(base_pnt, next_pnt);
    let sq_mag = base_vec.square_magnitude();
    if sq_mag < precision::square_computational() {
        return false;
    }
    let cross = v.crossed(base_vec);
    let square_dist = cross * cross / sq_mag;
    square_dist <= square_max_dist
}

fn is_inside_in_3d(base_pnt: &Pnt, base_vec: &Vec3, next_pnt: &Pnt, square_max_dist: f64) -> bool {
    let v = Vec3::from_points(base_pnt, next_pnt);
    let sq_mag = base_vec.square_magnitude();
    if sq_mag < precision::square_computational() {
        return false;
    }
    let square_dist = v.cross_square_magnitude(base_vec) / sq_mag;
    square_dist <= square_max_dist
}

fn is_surf_plane_like(s: &Surface) -> Result<bool> {
    let t = s.get_type()?;
    if t == SurfaceType::Plane {
        return Ok(true);
    }
    if t == SurfaceType::BSplineSurface && s.u_degree()? == 1 && s.v_degree()? == 1 {
        return Ok(true);
    }
    Ok(false)
}

/// DeleteByTube: `None` stands for OCCT returning the input line itself.
fn delete_by_tube(w: &WLine, s1: &Surface, s2: &Surface) -> Result<Option<WLine>> {
    let mut nb_pnt = 0;
    if w.nb_pnts() <= 2 {
        return Ok(None);
    }
    let mut hash = fill_points_hash(w)?;
    let mut u_on_s1 = [0.0f64; 3];
    let mut v_on_s1 = [0.0f64; 3];
    let mut u_on_s2 = [0.0f64; 3];
    let mut v_on_s2 = [0.0f64; 3];
    (u_on_s1[0], v_on_s1[0]) = w.point(1).parameters_on_s1();
    (u_on_s1[1], v_on_s1[1]) = w.point(2).parameters_on_s1();
    (u_on_s2[0], v_on_s2[0]) = w.point(1).parameters_on_s2();
    (u_on_s2[1], v_on_s2[1]) = w.point(2).parameters_on_s2();

    let mut base_2d_pnt1 = Pnt2d::new(u_on_s1[0], v_on_s1[0]);
    let mut base_2d_pnt2 = Pnt2d::new(u_on_s2[0], v_on_s2[0]);
    let mut base_2d_vec1 = Vec2d::new(u_on_s1[1] - u_on_s1[0], v_on_s1[1] - v_on_s1[0]);
    let mut base_2d_vec2 = Vec2d::new(u_on_s2[1] - u_on_s2[0], v_on_s2[1] - v_on_s2[0]);
    let mut base_3d_pnt = *w.point(1).value();
    let mut base_3d_vec = Vec3::from_points(w.point(1).value(), w.point(2).value());
    let mut prev_step = base_3d_vec.square_magnitude();

    let base_tolerance = precision::approximation();
    let res_s1_tol = s1.u_resolution(base_tolerance)?.min(s1.v_resolution(base_tolerance)?);
    let res_s2_tol = s2.u_resolution(base_tolerance)?.min(s2.v_resolution(base_tolerance)?);
    let tol1 = res_s1_tol * res_s1_tol;
    let tol2 = res_s2_tol * res_s2_tol;
    let tol3d = base_tolerance * base_tolerance;

    let limit_coeff = 0.99 * 0.99;
    let max_sqr_ratio = 15. * 15.;
    let is_plane_plane = is_surf_plane_like(s1)? && is_surf_plane_like(s2)?;
    let nb = w.nb_pnts();
    for i in 3..=nb {
        let mut is_delete_state = false;
        (u_on_s1[2], v_on_s1[2]) = w.point(i).parameters_on_s1();
        (u_on_s2[2], v_on_s2[2]) = w.point(i).parameters_on_s2();
        let pnt2d_on_s1 = Pnt2d::new(u_on_s1[2], v_on_s1[2]);
        let pnt2d_on_s2 = Pnt2d::new(u_on_s2[2], v_on_s2[2]);
        let pnt3d = *w.point(i).value();

        if hash[(i - 1) as usize] != -1
            && is_inside_in_2d(&base_2d_pnt1, &base_2d_vec1, &pnt2d_on_s1, tol1)
            && is_inside_in_2d(&base_2d_pnt2, &base_2d_vec2, &pnt2d_on_s2, tol2)
            && is_inside_in_3d(&base_3d_pnt, &base_3d_vec, &pnt3d, tol3d)
        {
            let pnt_on_s1 = [
                XY::new(u_on_s1[1] - u_on_s1[0], v_on_s1[1] - v_on_s1[0]),
                XY::new(u_on_s1[2] - u_on_s1[1], v_on_s1[2] - v_on_s1[1]),
            ];
            let pnt_on_s2 = [
                XY::new(u_on_s2[1] - u_on_s2[0], v_on_s2[1] - v_on_s2[0]),
                XY::new(u_on_s2[2] - u_on_s2[1], v_on_s2[2] - v_on_s2[1]),
            ];
            let sq_mod_s1 = pnt_on_s1[1].square_modulus();
            let sq_mod_s2 = pnt_on_s2[1].square_modulus();
            if sq_mod_s1 < precision::square_computational() || sq_mod_s2 < precision::square_computational() {
                continue;
            }
            let step_on_s1 = pnt_on_s1[0].square_modulus() / sq_mod_s1;
            let step_on_s2 = pnt_on_s2[0].square_modulus() / sq_mod_s2;
            if step_on_s1.min(step_on_s2) >= limit_coeff * step_on_s1.max(step_on_s2) {
                let curr_step = base_3d_pnt.square_distance(&pnt3d);
                let mut sqr_ratio = 0.;
                if !is_plane_plane {
                    sqr_ratio =
                        if curr_step > precision::square_computational() { prev_step / curr_step } else { max_sqr_ratio };
                    if sqr_ratio < 1. {
                        sqr_ratio = 1. / sqr_ratio;
                    }
                }
                if sqr_ratio < max_sqr_ratio {
                    is_delete_state = true;
                    hash[(i - 1) as usize] = 1;
                    u_on_s1[1] = u_on_s1[2];
                    u_on_s2[1] = u_on_s2[2];
                    v_on_s1[1] = v_on_s1[2];
                    v_on_s2[1] = v_on_s2[2];
                }
            }
        }

        if !is_delete_state {
            u_on_s1[0] = u_on_s1[1];
            v_on_s1[0] = v_on_s1[1];
            u_on_s2[0] = u_on_s2[1];
            v_on_s2[0] = v_on_s2[1];
            u_on_s1[1] = u_on_s1[2];
            v_on_s1[1] = v_on_s1[2];
            u_on_s2[1] = u_on_s2[2];
            v_on_s2[1] = v_on_s2[2];
            base_2d_pnt1.set_coord(u_on_s1[0], v_on_s1[0]);
            base_2d_pnt2.set_coord(u_on_s2[0], v_on_s2[0]);
            base_2d_vec1.set_coord(u_on_s1[1] - u_on_s1[0], v_on_s1[1] - v_on_s1[0]);
            base_2d_vec2.set_coord(u_on_s2[1] - u_on_s2[0], v_on_s2[1] - v_on_s2[0]);
            base_3d_pnt = *w.point(i - 1).value();
            base_3d_vec = Vec3::from_points(w.point(i - 1).value(), w.point(i).value());
            prev_step = base_3d_vec.square_magnitude();
            nb_pnt += 1;
        }
    }

    if hash[1] == -1 && hash[2] == -1 && nb_pnt <= 3 {
        hash[1] = 1;
    }
    if hash[(nb - 1) as usize] == -1 && hash[nb as usize] == -1 && nb_pnt <= 3 {
        hash[nb as usize] = 1;
    }
    if nb_pnt <= 2 {
        for h in hash.iter_mut().skip(1) {
            if *h != -1 {
                *h = 1;
            }
        }
    }
    if nb_pnt + 2 > MIN_NB_BAD_DISTR && nb_pnt + 2 < NB_SINGLE_BEZIER {
        for idx in 1..=8 {
            let hash_idx = (idx * nb / 9) as usize;
            if hash[hash_idx] != -1 {
                hash[hash_idx] = 0;
            }
        }
    }
    Ok(Some(make_new_wline(w, &mut hash, false)?))
}

/// IntPatch_WLineTool::ComputePurgedWLine. `None` is OCCT's null handle. The new lines OCCT builds here have
/// no arcs and zero periods, and they share the purged point sequence (so the result is one line).
pub fn compute_purged_wline(
    wline: &WLine,
    s1: &Surface,
    s2: &Surface,
    dom1: &TopolTool,
    dom2: &TopolTool,
) -> Result<Option<WLine>> {
    let nbvtx = wline.nb_vertex();
    let mut nb = wline.nb_pnts();
    if nb == 2 && wline.point(1).value().is_equal(wline.point(2).value(), resolution()) {
        return Ok(None);
    }
    let way = wline.get_creating_way();
    let mut line = LineOn2S::new();
    for i in 1..=nb {
        line.add(wline.point(i));
    }
    let mut vertices: Vec<Point> = (1..=nbvtx).map(|v| wline.vertex(v).clone()).collect();

    // I: Delete equal points.
    let mut i = 1;
    while i <= line.nb_points() {
        let start_index = i + 1;
        let mut end_index = i + 5;
        nb = line.nb_points();
        end_index = if end_index > nb { nb } else { end_index };
        if start_index > nb || end_index <= 1 {
            i += 1;
            continue;
        }
        let mut k = start_index;
        while k <= end_index {
            if i != k {
                let p1 = *line.value(i);
                let p2 = *line.value(k);
                let (a0, a1, a2, a3) = p1.parameters();
                let (a4, a5, a6, a7) = p2.parameters();
                let uv = [a0, a1, a2, a3, a4, a5, a6, a7];
                let mut amax = uv[0].abs();
                for x in uv.iter().skip(1) {
                    if amax < x.abs() {
                        amax = x.abs();
                    }
                }
                if p1.value().is_equal(p2.value(), resolution())
                    || (uv[0] - uv[4]).abs() + (uv[1] - uv[5]).abs() < 1.0e-16 * amax
                    || (uv[2] - uv[6]).abs() + (uv[3] - uv[7]).abs() < 1.0e-16 * amax
                {
                    for v in vertices.iter_mut() {
                        let vindex = v.parameter_on_line() as i32;
                        if vindex >= k {
                            v.set_parameter(v.parameter_on_line() - 1.);
                        }
                    }
                    line.remove_point(k);
                    end_index -= 1;
                    continue;
                }
            }
            k += 1;
        }
        i += 1;
    }

    let local = new_local_wline(line, way, &vertices);
    if local.nb_pnts() <= 2 {
        return Ok(if local.nb_pnts() == 2 { Some(local) } else { None });
    }

    if s1.u_continuity()? == Shape::C0
        || s1.v_continuity()? == Shape::C0
        || s2.u_continuity()? == Shape::C0
        || s2.v_continuity()? == Shape::C0
        || nb < NB_SINGLE_BEZIER
    {
        return Ok(Some(local));
    }

    // II: Delete out of borders points.
    let local = delete_outer_points(&local, s1, s2, dom1, dom2)?.unwrap_or(local);
    // III: Delete points by tube criteria.
    let tube = delete_by_tube(&local, s1, s2)?.unwrap_or(local);
    Ok(if tube.nb_pnts() > 1 { Some(tube) } else { None })
}

/// IsSeamOrBound
fn is_seam_or_bound(
    ptf: &PntOn2S,
    ptl: &PntOn2S,
    ptmid: &PntOn2S,
    periods: &[f64; 4],
    fbound: &[f64; 4],
    lbound: &[f64; 4],
) -> bool {
    let (f0, f1, f2, f3) = ptf.parameters();
    let (l0, l1, l2, l3) = ptl.parameters();
    let par_f = [f0, f1, f2, f3];
    let par_l = [l0, l1, l2, l3];
    let mut bndr = [BndRange::default(); 4];
    for i in 0..4 {
        bndr[i].add(par_f[i]);
        bndr[i].add(par_l[i]);
        if bndr[i].is_intersected(fbound[i], periods[i]) == IntersectStatus::In {
            return true;
        }
        if bndr[i].is_intersected(lbound[i], periods[i]) == IntersectStatus::In {
            return true;
        }
    }
    for i in 0..4 {
        if periods[i] == 0.0 {
            continue;
        }
        let delta = (par_l[i] - par_f[i]).abs();
        if 2.0 * delta > periods[i] {
            return true;
        }
        if bndr[i].is_intersected(0.0, periods[i]) == IntersectStatus::In {
            return true;
        }
    }
    let (m0, m1, m2, m3) = ptmid.parameters();
    let mpar = [m0, m1, m2, m3];
    for i in 0..4 {
        let br = BndRange { first: mpar[i], last: mpar[i] };
        // OCCT tests the status as a bool: Boundary counts too.
        if br.is_intersected(fbound[i], periods[i]) != IntersectStatus::Out {
            return true;
        }
        if br.is_intersected(lbound[i], periods[i]) != IntersectStatus::Out {
            return true;
        }
        if br.is_intersected(0.0, periods[i]) != IntersectStatus::Out {
            return true;
        }
    }
    false
}

fn quadric_parameters(s: &Surface, p: &Pnt) -> Result<Option<(f64, f64)>> {
    Ok(Some(match s.get_type()? {
        SurfaceType::Plane => elslib::parameters_pln(&s.plane()?, p),
        SurfaceType::Cylinder => elslib::parameters_cylinder(&s.cylinder()?, p),
        SurfaceType::Sphere => elslib::parameters_sphere(&s.sphere()?, p),
        SurfaceType::Cone => elslib::parameters_cone(&s.cone()?, p),
        SurfaceType::Torus => elslib::parameters_torus(&s.torus()?, p),
        _ => return Ok(None),
    }))
}

/// IsIntersectionPoint
fn is_intersection_point(
    pmid: &Pnt,
    s1: &Surface,
    s2: &Surface,
    ref_pt: &PntOn2S,
    tol: f64,
    periods: &[f64; 4],
    new_pt: &mut PntOn2S,
) -> Result<bool> {
    let Some((u1, v1)) = quadric_parameters(s1, pmid)? else { return Ok(false) };
    let Some((u2, v2)) = quadric_parameters(s2, pmid)? else { return Ok(false) };
    new_pt.set_value(pmid, u1, v1, u2, v2);
    adjust_point_and_vertex(ref_pt, periods, new_pt, None);
    let p1 = eval::value(s1, u1, v1)?;
    let p2 = eval::value(s2, u2, v2)?;
    Ok(p1.square_distance(&p2) <= tol * tol)
}

/// ExtendFirst: returns the number of points inserted at the front (0 or 1).
fn extend_first(w: &mut WLine, added: &PntOn2S) -> i32 {
    let (u1, v1, u2, v2) = added.parameters();
    if added.is_same(w.point(1), precision::confusion(), -1.0) {
        w.curve_mut().set_value(1, added);
        for i in 1..=w.nb_vertex() {
            let vert = w.vertex_mut(i);
            if vert.parameter_on_line() != 1.0 {
                break;
            }
            vert.set_parameters(u1, v1, u2, v2);
            vert.set_value(added.value());
        }
        return 0;
    }
    w.curve_mut().insert_before(1, added);
    for i in 1..=w.nb_vertex() {
        let vert = w.vertex_mut(i);
        if vert.parameter_on_line() == 1.0 {
            vert.set_parameters(u1, v1, u2, v2);
            vert.set_value(added.value());
        } else {
            vert.set_parameter(vert.parameter_on_line() + 1.0);
        }
    }
    1
}

/// ExtendLast
fn extend_last(w: &mut WLine, added: &PntOn2S) {
    let (u1, v1, u2, v2) = added.parameters();
    let nb_pnts = w.nb_pnts();
    if added.is_same(w.point(nb_pnts), precision::confusion(), -1.0) {
        w.curve_mut().set_value(nb_pnts, added);
    } else {
        w.curve_mut().add(added);
    }
    let new_nb = w.nb_pnts();
    let mut i = w.nb_vertex();
    while i >= 1 {
        let vert = w.vertex_mut(i);
        if vert.parameter_on_line() != nb_pnts as f64 {
            break;
        }
        vert.set_parameters(u1, v1, u2, v2);
        vert.set_value(added.value());
        vert.set_parameter(new_nb as f64);
        i -= 1;
    }
}

fn box_get(b: &BndBox2d) -> Result<(f64, f64, f64, f64)> {
    b.get().map_err(|_| Error::Construction("Bnd_Box is void"))
}

/// IsOutOfDomain
fn is_out_of_domain(box1: &BndBox2d, box2: &BndBox2d, p: &PntOn2S, periods: &[f64; 4]) -> Result<bool> {
    let (mut u1, mut v1, mut u2, mut v2) = p.parameters();
    let (u1min, v1min, _, _) = box_get(box1)?;
    let (u2min, v2min, _, _) = box_get(box2)?;
    u1 = elclib::in_period(u1, u1min, u1min + periods[0]);
    v1 = elclib::in_period(v1, v1min, v1min + periods[1]);
    u2 = elclib::in_period(u2, u2min, u2min + periods[2]);
    v2 = elclib::in_period(v2, v2min, v2min + periods[3]);
    Ok(box1.is_out_pnt(&Pnt2d::new(u1, v1)) || box2.is_out_pnt(&Pnt2d::new(u2, v2)))
}

#[inline]
fn min_max(a: &mut f64, b: &mut f64) {
    if *a > *b {
        std::mem::swap(a, b);
    }
}

/// The arguments the four ExtendTwoWL* functions share.
struct ExtendArgs<'a> {
    s1: &'a Surface,
    s2: &'a Surface,
    box1: &'a BndBox2d,
    box2: &'a BndBox2d,
    toler3d: f64,
    periods: &'a [f64; 4],
}

/// CheckArgumentsToExtend
fn check_arguments_to_extend(
    a: &ExtendArgs,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    new_point: &mut PntOn2S,
    vec1: &Vec3,
    vec2: &Vec3,
    vec3: &Vec3,
) -> Result<ConnectionType> {
    let sq_toler = a.toler3d * a.toler3d;
    let mut ret = ConnectionType::NotConnected;
    if vec3.square_magnitude() <= sq_toler {
        if release_angle(vec1, vec2) > MAX_CONCAT_ANGLE {
            return Ok(ret);
        } else {
            ret = ConnectionType::Common;
        }
    } else if release_angle(vec1, vec2) > MAX_CONCAT_ANGLE
        || release_angle(vec1, vec3) > MAX_CONCAT_ANGLE
        || release_angle(vec2, vec3) > MAX_CONCAT_ANGLE
    {
        return Ok(ret);
    }

    let pmid = Pnt::from_xyz((pt_wl1.value().xyz() + pt_wl2.value().xyz()) * 0.5);
    let mut par_lbc = [0.0f64; 4];
    let (x, y, _, _) = box_get(a.box1)?;
    par_lbc[0] = x;
    par_lbc[1] = y;
    let (x, y, _, _) = box_get(a.box2)?;
    par_lbc[2] = x;
    par_lbc[3] = y;

    if !is_intersection_point(&pmid, a.s1, a.s2, pt_wl1, a.toler3d, a.periods, new_point)? {
        return Ok(ConnectionType::NotConnected);
    }
    if is_out_of_domain(a.box1, a.box2, new_point, a.periods)? {
        return Ok(ConnectionType::NotConnected);
    }

    let (w0, w1, w2, w3) = pt_wl1.parameters();
    let mut par_wl1 = [w0, w1, w2, w3];
    let (w0, w1, w2, w3) = pt_wl2.parameters();
    let mut par_wl2 = [w0, w1, w2, w3];
    let (n0, n1, n2, n3) = new_point.parameters();
    let new_par = [n0, n1, n2, n3];

    let mut r1 = BndRange::default();
    let mut r2 = BndRange::default();
    let mut is_on_boundary = false;
    for i in 0..4 {
        if a.periods[i] == 0.0 {
            continue;
        }
        r1.set_void();
        r1.add(par_wl1[i]);
        r1.add(par_wl2[i]);
        if r1.is_intersected(par_lbc[i], a.periods[i]) != IntersectStatus::Out {
            min_max(&mut par_wl1[i], &mut par_wl2[i]);
            if new_par[i] > par_wl2[i] {
                let par = par_wl1[i] + a.periods[i] * ((new_par[i] - par_wl1[i]) / a.periods[i]).ceil();
                par_wl1[i] = par_wl2[i];
                par_wl2[i] = par;
            } else if new_par[i] < par_wl1[i] {
                let par = par_wl2[i] - a.periods[i] * ((par_wl2[i] - new_par[i]) / a.periods[i]).ceil();
                par_wl2[i] = par_wl1[i];
                par_wl1[i] = par;
            }
            r1.set_void();
            r2.set_void();
            r1.add(par_wl1[i]);
            r1.add(new_par[i]);
            r2.add(new_par[i]);
            r2.add(par_wl2[i]);
            if r1.is_intersected(par_lbc[i], a.periods[i]) != IntersectStatus::Out
                || r2.is_intersected(par_lbc[i], a.periods[i]) != IntersectStatus::Out
            {
                return Ok(ConnectionType::NotConnected);
            } else {
                is_on_boundary = true;
            }
        }
    }
    if is_on_boundary {
        return Ok(ConnectionType::Singular);
    }
    if ret == ConnectionType::Common {
        return Ok(ConnectionType::Common);
    }
    Ok(ConnectionType::ReqExtend)
}

/// CheckArgumentsToJoin
fn check_arguments_to_join(
    s1: &Surface,
    s2: &Surface,
    pnt: &PntOn2S,
    p1: &Pnt,
    p2: &Pnt,
    p3: &Pnt,
    min_rad: f64,
) -> Result<bool> {
    let rad = curvature_radius_of_inters_line(s1, s2, pnt)?;
    if rad > min_rad {
        return Ok(true);
    } else if rad > 0.0 {
        return Ok(false);
    }
    let v12f = Vec3::from_points(p1, p2);
    let v12l = Vec3::from_points(p2, p3);
    if release_angle(&v12f, &v12l) > MAX_CONCAT_ANGLE {
        return Ok(false);
    }
    let v13 = Vec3::from_points(p1, p3);
    let sq13 = v13.square_magnitude();
    Ok(v12f.cross_square_magnitude(&v13) < 1.0e-4 * sq13 * sq13)
}

/// Removes the vertices at the start (or end) of a line that share the parameter of the first (last) one.
fn remove_end_vertices(w: &mut WLine, at_start: bool) -> Result<()> {
    let idx = |w: &WLine| if at_start { 1 } else { w.nb_vertex() };
    let prm = vtx(w, idx(w))?.parameter_on_line();
    while vtx(w, idx(w))?.parameter_on_line() == prm {
        let i = idx(w);
        w.remove_vertex(i)?;
    }
    Ok(())
}

/// The number of points each ExtendTwoWL* call inserted at the front of each line (OCCT's references to the
/// sequence nodes follow them).
type FrontShift = (i32, i32);

#[allow(clippy::too_many_arguments)]
fn extend_two_wl_first_first(
    a: &ExtendArgs,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vecs: (&Vec3, &Vec3, &Vec3),
    check_result: &mut u32,
    has_been_joined: &mut bool,
) -> Result<FrontShift> {
    let mut pon2s = PntOn2S::new();
    let res = check_arguments_to_extend(a, pt_wl1, pt_wl2, &mut pon2s, vecs.0, vecs.1, vecs.2)?;
    if res != ConnectionType::NotConnected {
        *check_result |= DIS_FIRST_LAST | DIS_LAST_FIRST;
    } else {
        return Ok((0, 0));
    }
    adjust_point_and_vertex(pt_wl1, a.periods, &mut pon2s, None);
    let mut sh1 = extend_first(wl1, &pon2s);
    adjust_point_and_vertex(pt_wl2, a.periods, &mut pon2s, None);
    let sh2 = extend_first(wl2, &pon2s);
    if *has_been_joined || res == ConnectionType::Singular {
        return Ok((sh1, sh2));
    }
    remove_end_vertices(wl1, true)?;
    remove_end_vertices(wl2, true)?;
    let nb_pts = wl2.nb_pnts();
    for npt in 2..=nb_pts {
        let p = *wl2.point(npt);
        wl1.curve_mut().insert_before(1, &p);
    }
    sh1 += nb_pts - 1;
    for nv in 1..=wl1.nb_vertex() {
        let v = wl1.vertex_mut(nv);
        let cur = v.parameter_on_line();
        v.set_parameter(nb_pts as f64 + cur - 1.0);
    }
    for nv in 1..=wl2.nb_vertex() {
        let v = wl2.vertex_mut(nv);
        let cur = v.parameter_on_line();
        v.set_parameter(nb_pts as f64 - cur + 1.0);
        let v = v.clone();
        wl1.add_vertex(&v, true);
    }
    *has_been_joined = true;
    Ok((sh1, sh2))
}

#[allow(clippy::too_many_arguments)]
fn extend_two_wl_first_last(
    a: &ExtendArgs,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vecs: (&Vec3, &Vec3, &Vec3),
    check_result: &mut u32,
    has_been_joined: &mut bool,
) -> Result<FrontShift> {
    let mut pon2s = PntOn2S::new();
    let res = check_arguments_to_extend(a, pt_wl1, pt_wl2, &mut pon2s, vecs.0, vecs.1, vecs.2)?;
    if res != ConnectionType::NotConnected {
        *check_result |= DIS_LAST_LAST;
    } else {
        return Ok((0, 0));
    }
    adjust_point_and_vertex(pt_wl1, a.periods, &mut pon2s, None);
    let mut sh1 = extend_first(wl1, &pon2s);
    adjust_point_and_vertex(pt_wl2, a.periods, &mut pon2s, None);
    extend_last(wl2, &pon2s);
    if *has_been_joined || res == ConnectionType::Singular {
        return Ok((sh1, 0));
    }
    remove_end_vertices(wl1, true)?;
    remove_end_vertices(wl2, false)?;
    let nb_pts = wl2.nb_pnts();
    let mut npt = nb_pts - 1;
    while npt >= 1 {
        let p = *wl2.point(npt);
        wl1.curve_mut().insert_before(1, &p);
        npt -= 1;
    }
    sh1 += (nb_pts - 1).max(0);
    for nv in 1..=wl1.nb_vertex() {
        let v = wl1.vertex_mut(nv);
        let cur = v.parameter_on_line();
        v.set_parameter(nb_pts as f64 + cur - 1.0);
    }
    let mut nv = wl2.nb_vertex();
    while nv >= 1 {
        let v = wl2.vertex(nv).clone();
        wl1.add_vertex(&v, true);
        nv -= 1;
    }
    *has_been_joined = true;
    Ok((sh1, 0))
}

#[allow(clippy::too_many_arguments)]
fn extend_two_wl_last_first(
    a: &ExtendArgs,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vecs: (&Vec3, &Vec3, &Vec3),
    check_result: &mut u32,
    has_been_joined: &mut bool,
) -> Result<FrontShift> {
    let mut pon2s = PntOn2S::new();
    let res = check_arguments_to_extend(a, pt_wl1, pt_wl2, &mut pon2s, vecs.0, vecs.1, vecs.2)?;
    if res != ConnectionType::NotConnected {
        *check_result |= DIS_LAST_LAST;
    } else {
        return Ok((0, 0));
    }
    adjust_point_and_vertex(pt_wl1, a.periods, &mut pon2s, None);
    extend_last(wl1, &pon2s);
    adjust_point_and_vertex(pt_wl2, a.periods, &mut pon2s, None);
    let sh2 = extend_first(wl2, &pon2s);
    if *has_been_joined || res == ConnectionType::Singular {
        return Ok((0, sh2));
    }
    remove_end_vertices(wl1, false)?;
    remove_end_vertices(wl2, true)?;
    let nb_pts = wl1.nb_pnts();
    for npt in 2..=wl2.nb_pnts() {
        let p = *wl2.point(npt);
        wl1.curve_mut().add(&p);
    }
    for nv in 1..=wl2.nb_vertex() {
        let v = wl2.vertex_mut(nv);
        let cur = v.parameter_on_line();
        v.set_parameter(nb_pts as f64 + cur - 1.0);
        let v = v.clone();
        wl1.add_vertex(&v, false);
    }
    *has_been_joined = true;
    Ok((0, sh2))
}

#[allow(clippy::too_many_arguments)]
fn extend_two_wl_last_last(
    a: &ExtendArgs,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vecs: (&Vec3, &Vec3, &Vec3),
    check_result: &mut u32,
    has_been_joined: &mut bool,
) -> Result<FrontShift> {
    let mut pon2s = PntOn2S::new();
    let res = check_arguments_to_extend(a, pt_wl1, pt_wl2, &mut pon2s, vecs.0, vecs.1, vecs.2)?;
    if res != ConnectionType::NotConnected {
        *check_result |= DIS_LAST_LAST;
    } else {
        return Ok((0, 0));
    }
    adjust_point_and_vertex(pt_wl1, a.periods, &mut pon2s, None);
    extend_last(wl1, &pon2s);
    adjust_point_and_vertex(pt_wl2, a.periods, &mut pon2s, None);
    extend_last(wl2, &pon2s);
    if *has_been_joined || res == ConnectionType::Singular {
        return Ok((0, 0));
    }
    remove_end_vertices(wl1, false)?;
    remove_end_vertices(wl2, false)?;
    let nb_pts = wl1.nb_pnts() + wl2.nb_pnts();
    let mut npt = wl2.nb_pnts() - 1;
    while npt >= 1 {
        let p = *wl2.point(npt);
        wl1.curve_mut().add(&p);
        npt -= 1;
    }
    let mut nv = wl2.nb_vertex();
    while nv >= 1 {
        let v = wl2.vertex_mut(nv);
        let cur = v.parameter_on_line();
        v.set_parameter(nb_pts as f64 - cur);
        let v = v.clone();
        wl1.add_vertex(&v, false);
        nv -= 1;
    }
    *has_been_joined = true;
    Ok((0, 0))
}

/// IntPatch_WLineTool::JoinWLines(theSlin, theSPnt, theS1, theS2, theTol3D). Both surfaces must be cylinders
/// (OCCT reads their radii; NoSuchObject otherwise, as an error here).
pub fn join_wlines(slin: &mut Vec<Line>, spnt: &mut Vec<Point>, s1: &Surface, s2: &Surface, tol3d: f64) -> Result<()> {
    if slin.is_empty() {
        return Ok(());
    }
    let min_rad = 1.0e-3 * s1.cylinder()?.radius().min(s2.cylinder()?.radius());
    let periods = [
        if s1.is_u_periodic()? { s1.u_period()? } else { 0.0 },
        if s1.is_v_periodic()? { s1.v_period()? } else { 0.0 },
        if s2.is_u_periodic()? { s2.u_period()? } else { 0.0 },
        if s2.is_v_periodic()? { s2.v_period()? } else { 0.0 },
    ];
    let fbonds = [s1.first_u_parameter(), s1.first_v_parameter(), s2.first_u_parameter(), s2.first_v_parameter()];
    let lbonds = [s1.last_u_parameter(), s1.last_v_parameter(), s2.last_u_parameter(), s2.last_v_parameter()];

    let mut n1: i32 = 1;
    while n1 <= slin.len() as i32 {
        let Some(wl1) = slin[(n1 - 1) as usize].as_wline() else {
            n1 += 1;
            continue;
        };
        let nb1 = wl1.nb_pnts();
        let pf1 = *wl1.point(1);
        let pl1 = *wl1.point(nb1);

        let mut np: i32 = 1;
        while np <= spnt.len() as i32 {
            let cur = *spnt[(np - 1) as usize].pnt_on_2s();
            if cur.is_same(&pf1, precision::confusion(), -1.0) || cur.is_same(&pl1, precision::confusion(), -1.0) {
                spnt.remove((np - 1) as usize);
                np -= 1;
            }
            np += 1;
        }

        let mut list_fc: Vec<i32> = Vec::new();
        let mut list_lc: Vec<i32> = Vec::new();
        for n2 in 1..=slin.len() as i32 {
            if n2 == n1 {
                continue;
            }
            let Some(wl2) = slin[(n2 - 1) as usize].as_wline() else { continue };
            let mut is_first_connected = false;
            let mut is_last_connected = false;
            let nb2 = wl2.nb_pnts();
            let pf2 = wl2.point(1);
            let pl2 = wl2.point(nb2);

            let mut sq_dist_f = pf1.value().square_distance(pf2.value());
            let mut sq_dist_l = pf1.value().square_distance(pl2.value());
            let sq_min_f_dist = sq_dist_f.min(sq_dist_l);
            if sq_min_f_dist < precision::square_confusion() {
                let is_fm = sq_dist_f < sq_dist_l;
                let pt1 = wl1.point(2);
                let pt2 = if is_fm { wl2.point(2) } else { wl2.point(nb2 - 1) };
                if !is_seam_or_bound(pt1, pt2, &pf1, &periods, &fbonds, &lbonds) {
                    is_first_connected = true;
                }
            }
            sq_dist_f = pl1.value().square_distance(pf2.value());
            sq_dist_l = pl1.value().square_distance(pl2.value());
            let sq_min_l_dist = sq_dist_f.min(sq_dist_l);
            if sq_min_l_dist < precision::square_confusion() {
                let is_fm = sq_dist_f < sq_dist_l;
                let pt1 = wl1.point(nb1 - 1);
                let pt2 = if is_fm { wl2.point(2) } else { wl2.point(nb2 - 1) };
                if !is_seam_or_bound(pt1, pt2, &pl1, &periods, &fbonds, &lbonds) {
                    is_last_connected = true;
                }
            }
            if is_first_connected && is_last_connected {
                if sq_min_f_dist < sq_min_l_dist {
                    list_fc.push(n2);
                } else {
                    list_lc.push(n2);
                }
            } else if is_first_connected {
                list_fc.push(n2);
            } else if is_last_connected {
                list_lc.push(n2);
            }
        }

        let is_first_connected = list_fc.len() == 1;
        let is_last_connected = list_lc.len() == 1;
        if !(is_first_connected || is_last_connected) {
            n1 += 1;
            continue;
        }
        let index_wl2 = if is_first_connected { list_fc[0] } else { list_lc[0] };
        let wl2 = slin[(index_wl2 - 1) as usize].as_wline().expect("a walking line");
        let nb2 = wl2.nb_pnts();
        let pf2 = *wl2.point(1);
        let pl2 = *wl2.point(nb2);
        let wl2_points: Vec<PntOn2S> = wl2.curve().points().to_vec();

        let (pend1, pt1, is_fm) = if is_first_connected {
            let is_fm = pf1.value().square_distance(pf2.value()) < pf1.value().square_distance(pl2.value());
            (pf1, *wl1.point(2), is_fm)
        } else {
            let is_fm = pl1.value().square_distance(pf2.value()) < pl1.value().square_distance(pl2.value());
            (pl1, *wl1.point(nb1 - 1), is_fm)
        };
        let pt2 = if is_fm { *wl2.point(2) } else { *wl2.point(nb2 - 1) };
        if !check_arguments_to_join(s1, s2, &pend1, pt1.value(), pend1.value(), pt2.value(), min_rad)? {
            n1 += 1;
            continue;
        }

        let wl1 = slin[(n1 - 1) as usize].as_wline_mut().expect("a walking line");
        wl1.clear_vertexes();
        match (is_first_connected, is_fm) {
            // First-First
            (true, true) => {
                for p in &wl2_points {
                    wl1.curve_mut().insert_before(1, p);
                }
            }
            // First-Last
            (true, false) => {
                for p in wl2_points.iter().rev() {
                    wl1.curve_mut().insert_before(1, p);
                }
            }
            // Last-First
            (false, true) => {
                for p in &wl2_points {
                    wl1.curve_mut().add(p);
                }
            }
            // Last-Last
            (false, false) => {
                for p in wl2_points.iter().rev() {
                    wl1.curve_mut().add(p);
                }
            }
        }
        wl1.compute_vertex_parameters(tol3d)?;
        slin.remove((index_wl2 - 1) as usize);
        // OCCT's aN1-- followed by the loop's increment: the joined line is processed again.
    }
    Ok(())
}

/// IsNeedSkipWL
fn is_need_skip_wl(w: &WLine, box1: &BndBox2d, box2: &BndBox2d, periods: &[f64; 4]) -> Result<bool> {
    let nb_vtx = w.nb_vertex();
    for i in 1..nb_vtx {
        let firstp = w.vertex(i).parameter_on_line();
        let lastp = w.vertex(i + 1).parameter_on_line();
        let pmid = ((firstp + lastp) / 2.0) as i32;
        if is_out_of_domain(box1, box2, w.point(pmid), periods)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// IntPatch_WLineTool::ExtendTwoWLines(theSlin, theS1, theS2, theToler3D, theArrPeriods, theBoxS1, theBoxS2,
/// theListOfCriticalPoints). OCCT holds references to the end points of both lines (sequence nodes) across the
/// extensions and joins; the port reads them through indices shifted by the points inserted at the front since.
#[allow(clippy::too_many_arguments)]
pub fn extend_two_wlines(
    slin: &mut Vec<Line>,
    s1: &Surface,
    s2: &Surface,
    toler3d: f64,
    periods: &[f64; 4],
    box1: &BndBox2d,
    box2: &BndBox2d,
    critical_points: &[Pnt],
) -> Result<()> {
    if slin.len() < 2 {
        return Ok(());
    }
    let args = ExtendArgs { s1, s2, box1, box2, toler3d, periods };
    let mut has_been_joined_counter = 0u32;
    let mut n1: i32 = 1;
    while n1 <= slin.len() as i32 {
        if has_been_joined_counter > 0 {
            n1 -= 1;
        }
        has_been_joined_counter = 0;
        // The body; `break 'body` is OCCT's `continue`.
        'body: {
            let Some(wl1) = slin[(n1 - 1) as usize].as_wline() else { break 'body };
            let nb1 = wl1.nb_pnts();
            if vtx(wl1, 1)?.parameter_on_line() != 1.0 {
                break 'body;
            }
            if vtx(wl1, wl1.nb_vertex())?.parameter_on_line() != wl1.nb_pnts() as f64 {
                break 'body;
            }
            // References into the first line: original indices, shifted by `sh1`.
            let (i_f1, i_fp1, i_l1, i_lm1) = (1, 2, nb1, nb1 - 1);
            let mut sh1 = 0;
            if is_need_skip_wl(wl1, box1, box2, periods)? {
                break 'body;
            }
            let mut check_result = 0u32;
            {
                let pf1 = wl1.point(i_f1);
                let pl1 = wl1.point(i_l1);
                for n2 in (n1 + 1)..=slin.len() as i32 {
                    let Some(wl2) = slin[(n2 - 1) as usize].as_wline() else { continue };
                    let pf2 = wl2.point(1);
                    let pl2 = wl2.point(wl2.nb_pnts());
                    if !pf1.is_same(pf2, toler3d, precision::p_confusion())
                        && !pf1.is_same(pl2, toler3d, precision::p_confusion())
                        && (pf1.is_same(pf2, toler3d, -1.0) || pf1.is_same(pl2, toler3d, -1.0))
                    {
                        check_result |= DIS_FIRST_FIRST | DIS_FIRST_LAST;
                    }
                    if !pl1.is_same(pf2, toler3d, precision::p_confusion())
                        && !pl1.is_same(pl2, toler3d, precision::p_confusion())
                        && (pl1.is_same(pf2, toler3d, -1.0) || pl1.is_same(pl2, toler3d, -1.0))
                    {
                        check_result |= DIS_LAST_FIRST | DIS_LAST_LAST;
                    }
                    for pt in critical_points {
                        if check_result & (DIS_FIRST_FIRST | DIS_FIRST_LAST) == 0
                            && pt.square_distance(pf1.value()) < precision::confusion()
                        {
                            check_result |= DIS_FIRST_FIRST | DIS_FIRST_LAST;
                        }
                        if check_result & (DIS_LAST_FIRST | DIS_LAST_LAST) == 0
                            && pt.square_distance(pl1.value()) < precision::confusion()
                        {
                            check_result |= DIS_LAST_FIRST | DIS_LAST_LAST;
                        }
                        if check_result & (DIS_FIRST_FIRST | DIS_LAST_FIRST) == 0
                            && pt.square_distance(pf2.value()) < precision::confusion()
                        {
                            check_result |= DIS_FIRST_FIRST | DIS_LAST_FIRST;
                        }
                        if check_result & (DIS_FIRST_LAST | DIS_LAST_LAST) == 0
                            && pt.square_distance(pl2.value()) < precision::confusion()
                        {
                            check_result |= DIS_FIRST_LAST | DIS_LAST_LAST;
                        }
                    }
                }
            }
            if check_result == (DIS_FIRST_FIRST | DIS_FIRST_LAST | DIS_LAST_FIRST | DIS_LAST_LAST) {
                break 'body;
            }

            let mut n2 = n1 + 1;
            while n2 <= slin.len() as i32 {
                'inner: {
                    let (head, tail) = slin.split_at_mut((n2 - 1) as usize);
                    let Some(wl2) = tail[0].as_wline_mut() else { break 'inner };
                    let wl1 = head[(n1 - 1) as usize].as_wline_mut().expect("a walking line");
                    if vtx(wl2, 1)?.parameter_on_line() != 1.0 {
                        break 'inner;
                    }
                    if vtx(wl2, wl2.nb_vertex())?.parameter_on_line() != wl2.nb_pnts() as f64 {
                        break 'inner;
                    }
                    let mut has_been_joined = false;
                    let nb2 = wl2.nb_pnts();
                    let (i_f2, i_fp2, i_l2, i_lm2) = (1, 2, nb2, nb2 - 1);
                    let mut sh2 = 0;
                    if is_need_skip_wl(wl2, box1, box2, periods)? {
                        break 'inner;
                    }
                    let p1 = |w: &WLine, i: i32, sh: i32| *w.point(i + sh);

                    if check_result & DIS_FIRST_FIRST == 0 {
                        let (pf1, pfp1) = (p1(wl1, i_f1, sh1), p1(wl1, i_fp1, sh1));
                        let (pf2, pfp2) = (p1(wl2, i_f2, sh2), p1(wl2, i_fp2, sh2));
                        let v1 = Vec3::from_xyz(pfp1.value().xyz() - pf1.value().xyz());
                        let v2 = Vec3::from_xyz(pf2.value().xyz() - pfp2.value().xyz());
                        let v3 = Vec3::from_xyz(pf1.value().xyz() - pf2.value().xyz());
                        let (a, b) = extend_two_wl_first_first(
                            &args,
                            wl1,
                            wl2,
                            &pf1,
                            &pf2,
                            (&v1, &v2, &v3),
                            &mut check_result,
                            &mut has_been_joined,
                        )?;
                        sh1 += a;
                        sh2 += b;
                    }
                    if check_result & DIS_FIRST_LAST == 0 {
                        let (pf1, pfp1) = (p1(wl1, i_f1, sh1), p1(wl1, i_fp1, sh1));
                        let (pl2, plm2) = (p1(wl2, i_l2, sh2), p1(wl2, i_lm2, sh2));
                        let v1 = Vec3::from_xyz(pfp1.value().xyz() - pf1.value().xyz());
                        let v2 = Vec3::from_xyz(pl2.value().xyz() - plm2.value().xyz());
                        let v3 = Vec3::from_xyz(pf1.value().xyz() - pl2.value().xyz());
                        let (a, b) = extend_two_wl_first_last(
                            &args,
                            wl1,
                            wl2,
                            &pf1,
                            &pl2,
                            (&v1, &v2, &v3),
                            &mut check_result,
                            &mut has_been_joined,
                        )?;
                        sh1 += a;
                        sh2 += b;
                    }
                    if check_result & DIS_LAST_FIRST == 0 {
                        let (pl1, plm1) = (p1(wl1, i_l1, sh1), p1(wl1, i_lm1, sh1));
                        let (pf2, pfp2) = (p1(wl2, i_f2, sh2), p1(wl2, i_fp2, sh2));
                        let v1 = Vec3::from_xyz(pl1.value().xyz() - plm1.value().xyz());
                        let v2 = Vec3::from_xyz(pfp2.value().xyz() - pf2.value().xyz());
                        let v3 = Vec3::from_xyz(pf2.value().xyz() - pl1.value().xyz());
                        let (a, b) = extend_two_wl_last_first(
                            &args,
                            wl1,
                            wl2,
                            &pl1,
                            &pf2,
                            (&v1, &v2, &v3),
                            &mut check_result,
                            &mut has_been_joined,
                        )?;
                        sh1 += a;
                        sh2 += b;
                    }
                    if check_result & DIS_LAST_LAST == 0 {
                        let (pl1, plm1) = (p1(wl1, i_l1, sh1), p1(wl1, i_lm1, sh1));
                        let (pl2, plm2) = (p1(wl2, i_l2, sh2), p1(wl2, i_lm2, sh2));
                        let v1 = Vec3::from_xyz(pl1.value().xyz() - plm1.value().xyz());
                        let v2 = Vec3::from_xyz(plm2.value().xyz() - pl2.value().xyz());
                        let v3 = Vec3::from_xyz(pl2.value().xyz() - pl1.value().xyz());
                        let (a, b) = extend_two_wl_last_last(
                            &args,
                            wl1,
                            wl2,
                            &pl1,
                            &pl2,
                            (&v1, &v2, &v3),
                            &mut check_result,
                            &mut has_been_joined,
                        )?;
                        sh1 += a;
                        sh2 += b;
                    }
                    let _ = sh2;
                    if has_been_joined {
                        has_been_joined_counter += 1;
                        slin.remove((n2 - 1) as usize);
                        n2 -= 1;
                    }
                }
                n2 += 1;
            }
        }
        n1 += 1;
    }
    Ok(())
}
