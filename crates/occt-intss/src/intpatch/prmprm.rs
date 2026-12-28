//! Port of IntPatch_PrmPrmIntersection.cxx (+ .lxx, IntPatch_PrmPrmIntersection_T3Bits): the intersection of two
//! parametric surfaces by walking (IntWalk_PWalking) from start points found by IntPolyh (or, above 2500 samples,
//! by the PointDepart 3D grid), with the post-processing of the lines (restriction vertices, duplicates, seams).
//!
//! Ported: the Perform overloads IntPatch_Intersection uses (the ClearFlag one, the list-of-points one and the
//! start-point one), NewLine, PointDepart, Remplit*, the accessors and all the static helpers. Not ported: the
//! IntPatch_Polyhedron overloads (two surfaces, self-intersection), which IntPatch_Intersection does not call.
//!
//! OCCT gives the walking line PW.Line() by handle to each new IntPatch_WLine and reads PW.Line() again after
//! PutVertexOnLine changed that shared line; the port copies the line and reads the copy (the same points).

use crate::adaptor::hsurface_tool::real_to_int_x86;
use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intimp::eval;
use crate::intpatch::line::{IType, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::rst_int::put_vertex_on_line;
use crate::intpatch::wline::{WLType, WLine};
use crate::intpolyh::intersection::PolyhIntersection;
use crate::intsurf::line_on_2s::LineOn2S;
use crate::intsurf::pnt_on_2s::PntOn2S;
use crate::intsurf::TypeTrans;
use crate::intwalk::pwalking::PWalking;
use crate::{Error, Result};
use occt_bnd::BndBox;
use occt_gp::gp::resolution;
use occt_gp::precision::{self, REAL_LAST};
use occt_gp::{Dir, Pnt, Pnt2d, Vec3, XYZ};

const DECAL: i32 = 7;
const DECAL2: i32 = 14;
const BASE: i32 = 128;
const BASEM1: i32 = 127;

/// gp_Dir(x, y, z) as release OCCT builds it (no zero-norm check: NaN for a null vector).
#[inline]
fn release_dir(x: f64, y: f64, z: f64) -> Dir {
    let sq = x * x + y * y + z * z;
    if sq >= (1.0 - resolution()) && sq <= (1.0 + resolution()) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

/// IntPatch_PrmPrmIntersection_T3Bits: a 3D bit grid of size^3 bits.
struct T3Bits {
    p: Vec<u32>,
}

impl T3Bits {
    fn new(size: i32) -> T3Bits {
        let nb = (size * size * size) >> 5;
        T3Bits { p: vec![0; nb as usize] }
    }
    #[inline]
    fn add(&mut self, t: i32) {
        self.p[(t >> 5) as usize] |= 1u32 << ((t as u32) & 31);
    }
    #[inline]
    fn val(&self, t: i32) -> bool {
        self.p[(t >> 5) as usize] & (1u32 << ((t as u32) & 31)) != 0
    }
    #[inline]
    fn raz(&mut self, t: i32) {
        self.p[(t >> 5) as usize] &= !(1u32 << ((t as u32) & 31));
    }
    /// And(Oth, indice): the next common bit from the word of `indice` on, cleared in both grids.
    fn and(&mut self, oth: &mut T3Bits, indice: &mut i32) -> bool {
        let mut k = *indice >> 5;
        let isize = self.p.len() as i32;
        while k < isize {
            let mut r = self.p[k as usize] & oth.p[k as usize];
            if r != 0 {
                let mut c = 0u32;
                loop {
                    if r & 1 != 0 {
                        let op = (k << 5) | (c as i32);
                        self.raz(op);
                        oth.raz(op);
                        *indice = op;
                        return true;
                    }
                    c += 1;
                    r >>= 1;
                    if c >= 32 {
                        break;
                    }
                }
            }
            k += 1;
        }
        false
    }
}

#[inline]
fn grille_integer(ix: i32, iy: i32, iz: i32) -> i32 {
    let tz = iz << DECAL2;
    let ty = iy << DECAL;
    ix | ty | tz
}
#[inline]
fn integer_grille(tt: i32) -> (i32, i32, i32) {
    let mut t = tt;
    let ix = t & BASEM1;
    t >>= DECAL;
    let iy = t & BASEM1;
    t >>= DECAL;
    (ix, iy, t)
}
#[inline]
fn dans_grille(t: i32) -> bool {
    (0..BASE).contains(&t)
}
#[allow(clippy::too_many_arguments)]
#[inline]
fn code_reject(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64, x: f64, y: f64, z: f64) -> i32 {
    let mut code = 0;
    if x < x0 {
        code = 1;
    }
    if y < y0 {
        code |= 2;
    }
    if z < z0 {
        code |= 4;
    }
    if x > x1 {
        code |= 8;
    }
    if y > y1 {
        code |= 16;
    }
    if z > z1 {
        code |= 32;
    }
    code
}

#[allow(clippy::too_many_arguments)]
fn remplit_lin(x1: i32, y1: i32, z1: i32, x2: i32, y2: i32, z2: i32, map: &mut T3Bits) {
    let xg = (x1 - x2).abs();
    let yg = (y1 - y2).abs();
    let zg = (z1 - z2).abs();
    if dans_grille(x1) && dans_grille(y1) && dans_grille(z1) {
        map.add(grille_integer(x1, y1, z1));
    }
    if xg <= 1 && yg <= 1 && zg <= 1 {
        return;
    }
    let xg = (x1 + x2) >> 1;
    let yg = (y1 + y2) >> 1;
    let zg = (z1 + z2) >> 1;
    remplit_lin(x1, y1, z1, xg, yg, zg, map);
    remplit_lin(x2, y2, z2, xg, yg, zg, map);
}

#[allow(clippy::too_many_arguments)]
fn remplit_tri(x1: i32, y1: i32, z1: i32, x2: i32, y2: i32, z2: i32, x3: i32, y3: i32, z3: i32, map: &mut T3Bits) {
    if x1 == x2 && x1 == x3 && y1 == y2 && y1 == y3 && z1 == z2 && z1 == z3 {
        if dans_grille(x1) && dans_grille(y1) && dans_grille(z1) {
            map.add(grille_integer(x1, y1, z1));
        }
        return;
    }
    let xg = (x1 + x2 + x3) / 3;
    let yg = (y1 + y2 + y3) / 3;
    let zg = (z1 + z2 + z3) / 3;
    if xg == x1 && yg == y1 && zg == z1 {
        remplit_lin(x1, y1, z1, x2, y2, z2, map);
        remplit_lin(x1, y1, z1, x3, y3, z3, map);
        return;
    }
    if xg == x2 && yg == y2 && zg == z2 {
        remplit_lin(x2, y2, z2, x1, y1, z1, map);
        remplit_lin(x2, y2, z2, x3, y3, z3, map);
        return;
    }
    if xg == x3 && yg == y3 && zg == z3 {
        remplit_lin(x3, y3, z3, x2, y2, z2, map);
        remplit_lin(x3, y3, z3, x1, y1, z1, map);
        return;
    }
    if dans_grille(xg) && dans_grille(yg) && dans_grille(zg) {
        map.add(grille_integer(xg, yg, zg));
    }
    if xg != x3 || yg != y3 || zg != z3 {
        remplit_tri(x1, y1, z1, x2, y2, z2, xg, yg, zg, map);
    }
    if xg != x1 || yg != y1 || zg != z1 {
        remplit_tri(xg, yg, zg, x2, y2, z2, x3, y3, z3, map);
    }
    if xg != x2 || yg != y2 || zg != z2 {
        remplit_tri(x1, y1, z1, xg, yg, zg, x3, y3, z3, map);
    }
}

fn remplit(a: i32, b: i32, c: i32, map: &mut T3Bits) {
    if a != -1 {
        map.add(a);
    }
    if b != -1 {
        map.add(b);
    }
    if c != -1 {
        map.add(c);
    }
    if a != -1 && b != -1 && c != -1 {
        let (iax, iay, iaz) = integer_grille(a);
        let (ibx, iby, ibz) = integer_grille(b);
        let (icx, icy, icz) = integer_grille(c);
        remplit_tri(iax, iay, iaz, ibx, iby, ibz, icx, icy, icz, map);
    }
}

/// IsPointOnLine: is the point within Deflection of a segment of the line (or between its ends)?
fn is_point_on_line(pon2s: &PntOn2S, wline: &mut WLine, deflection: f64) -> bool {
    let mut is_on_line = false;
    let deflection2 = deflection * deflection;
    let (pu1, pv1, pu2, pv2) = pon2s.parameters();
    if !wline.is_out_surf1_box(&Pnt2d::new(pu1, pv1))
        && !wline.is_out_surf2_box(&Pnt2d::new(pu2, pv2))
        && !wline.is_out_box(pon2s.value())
    {
        let nb = wline.nb_pnts();
        let mut ll = 1;
        while ll < nb && !is_on_line {
            let pa = *wline.point(ll).value();
            let pb = *wline.point(ll + 1).value();
            let pstart = *pon2s.value();
            let am = Vec3::from_points(&pa, &pstart);
            let mb = Vec3::from_points(&pstart, &pb);
            let ammb = am.dot(&mb);
            if ammb > 0.0 {
                let abn = release_dir(pb.x() - pa.x(), pb.y() - pa.y(), pb.z() - pa.z()).xyz();
                let lan = abn.x * am.x() + abn.y * am.y() + abn.z * am.z();
                let ah = Vec3::new(lan * abn.x, lan * abn.y, lan * abn.z);
                let hm = Vec3::new(am.x() - ah.x(), am.y() - ah.y(), am.z() - ah.z());
                let mut d = 0.0;
                if hm.x() < deflection {
                    d += hm.x() * hm.x();
                    if hm.y() < deflection {
                        d += hm.y() * hm.y();
                        if hm.z() < deflection {
                            d += hm.z() * hm.z();
                        } else {
                            d = deflection2;
                        }
                    } else {
                        d = deflection2;
                    }
                } else {
                    d = deflection2;
                }
                if d < deflection2 {
                    is_on_line = true;
                }
            } else {
                let dab = pa.square_distance(&pb);
                let dap = pa.square_distance(&pstart);
                if dap < dab {
                    is_on_line = true;
                } else {
                    let dbp = pb.square_distance(&pstart);
                    if dbp < dab {
                        is_on_line = true;
                    }
                }
            }
            ll += 1;
        }
    }
    is_on_line
}

/// `*((Handle(IntPatch_WLine)*)&SLin.Value(i))`: OCCT reinterprets the handle; every line this class stores is a
/// walking line.
fn wline_at(slin: &mut [Line], i: i32) -> Result<&mut WLine> {
    slin.get_mut((i - 1) as usize)
        .and_then(|l| l.as_wline_mut())
        .ok_or(Error::TypeMismatch("IntPatch_PrmPrmIntersection: not a walking line"))
}

/// AddWLine: removes the lines whose middle point and vertices lie on the new line, then appends it.
fn add_wline(lines: &mut Vec<Line>, wline: WLine, deflection: f64) {
    let mut wline = wline;
    let mut i = 1;
    let mut nb_lines = lines.len() as i32;
    while i <= nb_lines {
        let mut is_to_remove = false;
        if let Some(a) = lines[(i - 1) as usize].as_wline() {
            let mid_index = (a.nb_pnts() + 1) / 2;
            if mid_index > 0 {
                let pnt = *a.point(mid_index);
                if is_point_on_line(&pnt, &mut wline, deflection) {
                    is_to_remove = true;
                    let a = lines[(i - 1) as usize].as_wline().expect("a walking line");
                    let vtx: Vec<PntOn2S> = a.vertices().iter().map(|v| *v.pnt_on_2s()).collect();
                    for p in &vtx {
                        if !is_point_on_line(p, &mut wline, deflection) {
                            is_to_remove = false;
                            break;
                        }
                    }
                }
            }
        }
        if is_to_remove {
            lines.remove((i - 1) as usize);
            nb_lines -= 1;
        } else {
            i += 1;
        }
    }
    lines.push(Line::W(wline));
}

/// MakeNewPoint: replacePnt's point with its parameters moved by a period towards oldPnt's.
fn make_new_point(replace_pnt: &PntOn2S, old_pnt: &PntOn2S, periods: &[f64; 4]) -> PntOn2S {
    let mut new_point = PntOn2S::new();
    new_point.set_value_pnt(replace_pnt.value());
    let (a, b, c, d) = old_pnt.parameters();
    let old = [a, b, c, d];
    let (a, b, c, d) = replace_pnt.parameters();
    let mut np = [a, b, c, d];
    for i in 0..4 {
        if periods[i] != 0. && (np[i] - old[i]).abs() >= 0.5 * periods[i] {
            if np[i] < old[i] {
                np[i] += periods[i];
            } else {
                np[i] -= periods[i];
            }
        }
    }
    new_point.set_params(np[0], np[1], np[2], np[3]);
    new_point
}

/// SeveralWlinesProcessing: moves the vertices of the new line onto close vertices of the lines found before.
#[allow(clippy::too_many_arguments)]
fn several_wlines_processing(
    surf1: &Surface,
    surf2: &Surface,
    slin: &[Line],
    periods: &[f64; 4],
    trans1: TypeTrans,
    trans2: TypeTrans,
    tol: f64,
    max_step_s1: f64,
    max_step_s2: f64,
    mut wl: WLine,
) -> Result<WLine> {
    if slin.is_empty() {
        return Ok(wl);
    }
    let cnb_v = wl.nb_vertex();
    for ci_v in 1..=cnb_v {
        let mut pnt_d_min = 1.0e100;
        let mut vd_min = 0;
        let mut wld_min = 0;
        let cpv = *wl.vertex(ci_v).value();
        let (u1, v1, u2, v2) = wl.vertex(ci_v).parameters();
        let pcs1 = Pnt2d::new(u1, v1);
        let pcs2 = Pnt2d::new(u2, v2);
        for (il, sline) in slin.iter().enumerate() {
            if sline.arc_type() != IType::Walking {
                continue;
            }
            let wline = sline.as_wline().expect("a walking line");
            for ti_v in 1..=wline.nb_vertex() {
                let tpv = *wline.vertex(ti_v).value();
                let (u1, v1, u2, v2) = wline.vertex(ti_v).parameters();
                let pts1 = Pnt2d::new(u1, v1);
                let pts2 = Pnt2d::new(u2, v2);
                let t_distance = cpv.distance(&tpv);
                let u_rs1 = surf1.u_resolution(t_distance)?;
                let v_rs1 = surf1.v_resolution(t_distance)?;
                let u_rs2 = surf2.u_resolution(t_distance)?;
                let v_rs2 = surf2.v_resolution(t_distance)?;
                let rmax_s1 = u_rs1.max(v_rs1);
                let rmax_s2 = u_rs2.max(v_rs2);
                if rmax_s1 < max_step_s1
                    && rmax_s2 < max_step_s2
                    && pnt_d_min > t_distance
                    && t_distance > precision::p_confusion()
                {
                    let sq_dist1 = pcs1.square_distance(&pts1);
                    let sq_dist2 = pcs2.square_distance(&pts2);
                    if sq_dist1 < rmax_s1 * rmax_s1 && sq_dist2 < rmax_s2 * rmax_s2 {
                        pnt_d_min = t_distance;
                        vd_min = ti_v;
                        wld_min = il as i32 + 1;
                    }
                }
            }
        }

        if vd_min != 0 {
            let wline = slin[(wld_min - 1) as usize].as_wline().expect("a walking line");
            let ti_vpar = wline.vertex(vd_min).parameter_on_line() as i32;
            let ci_vpar = wl.vertex(ci_v).parameter_on_line() as i32;
            let (u21, v21, u22, v22) = wline.point(ti_vpar).parameters();
            let replace_pnt = *wline.point(ti_vpar);
            let c_nb_p = wl.nb_pnts();

            // VPold, 1-based.
            let mut vp_old: Vec<i32> = vec![0];
            for ipo in 1..=cnb_v {
                vp_old.push(wl.vertex(ipo).parameter_on_line() as i32);
            }
            let vp = |vp_old: &Vec<i32>, i: i32| -> Result<i32> {
                vp_old
                    .get(i as usize)
                    .copied()
                    .filter(|_| i >= 1)
                    .ok_or(Error::OutOfRange("SeveralWlinesProcessing: VPold (undefined in release OCCT)"))
            };
            let mut remove_next = false;
            let mut remove_prev = false;
            if ci_v == 1 {
                let dpar = (vp(&vp_old, ci_v)? - vp(&vp_old, ci_v + 1)?).abs();
                if dpar > 10 {
                    remove_next = true;
                    for ipo in (ci_v + 1)..=cnb_v {
                        vp_old[ipo as usize] -= 1;
                    }
                }
            } else if ci_v == cnb_v {
                let dpar = (vp(&vp_old, ci_v)? - vp(&vp_old, ci_v - 1)?).abs();
                if dpar > 10 {
                    remove_prev = true;
                    vp_old[ci_v as usize] -= 1;
                }
            } else {
                let dpar_mi = (vp_old[ci_v as usize] - vp_old[(ci_v - 1) as usize]).abs();
                let dpar_ma = (vp_old[ci_v as usize] - vp_old[(ci_v + 1) as usize]).abs();
                if dpar_mi > 10 {
                    remove_prev = true;
                    vp_old[ci_v as usize] -= 1;
                }
                if dpar_ma > 10 {
                    remove_next = true;
                    for ipo in (ci_v + 1)..=cnb_v {
                        if dpar_mi > 10 {
                            vp_old[ipo as usize] -= 2;
                        } else {
                            vp_old[ipo as usize] -= 1;
                        }
                    }
                } else if dpar_mi > 10 {
                    for ipo in (ci_v + 1)..=cnb_v {
                        vp_old[ipo as usize] -= 1;
                    }
                }
            }

            let pi = ci_vpar;
            let mut new_l2s = LineOn2S::new();
            for ip in 1..=c_nb_p {
                if pi == ip {
                    new_l2s.add(&make_new_point(&replace_pnt, wl.point(ip), periods));
                } else if (remove_next && ip == pi + 1) || (remove_prev && ip == pi - 1) {
                    continue;
                } else {
                    new_l2s.add(wl.point(ip));
                }
            }

            let mut new_vtx = Point::new();
            let pnt3d_v = *wline.vertex(vd_min).value();
            new_vtx.set_value_tol(&pnt3d_v, tol, false);
            new_vtx.set_parameters(u21, v21, u22, v22);
            new_vtx.set_parameter(vp_old[ci_v as usize] as f64);

            let mut nw = WLine::new(new_l2s, false, LineTrans::Trans(trans1, trans2));
            nw.set_creating_way_info(WLType::PrmPrm);
            for iv in 1..=cnb_v {
                if iv == ci_v {
                    nw.add_vertex(&new_vtx, false);
                } else {
                    let mut v = wl.vertex(iv).clone();
                    v.set_parameter(vp_old[iv as usize] as f64);
                    nw.add_vertex(&v, false);
                }
            }
            wl = nw;
        }
    }
    Ok(wl)
}

/// DublicateOfLinesProcessing: keeps the longer of the walked line and line `wl_id` (removing the latter and
/// clearing the rejection when the walked one is longer).
fn dublicate_of_lines_processing(pw: &PWalking, wl_id: i32, lines: &mut Vec<Line>, is_reject_req: &mut bool) -> Result<()> {
    let exist = wline_at(lines, wl_id)?;
    let nb_prev = exist.nb_pnts();
    let nb_curr = pw.nb_points()?;
    if nb_prev < nb_curr {
        lines.remove((wl_id - 1) as usize);
        *is_reject_req = false;
    } else if nb_prev == nb_curr {
        let mut lprev = 0.0;
        let mut lcurr = 0.0;
        for i in 1..nb_prev {
            let p1prev = *exist.point(i).value();
            let p2prev = *exist.point(i + 1).value();
            let p1curr = *pw.value(i)?.value();
            let p2curr = *pw.value(i + 1)?.value();
            lprev += p1prev.distance(&p2prev);
            lcurr += p1curr.distance(&p2curr);
        }
        if lprev < lcurr {
            lines.remove((wl_id - 1) as usize);
            *is_reject_req = false;
        }
    }
    Ok(())
}

/// AdjustOnPeriodic: moves an end parameter lying on 0 or on the period to the other side when the next point is
/// more than a quarter period away. OCCT's bModified is not reset between the four parameters.
fn adjust_on_periodic(surf1: &Surface, surf2: &Surface, slin: &mut [Line]) -> Result<()> {
    let eps = precision::confusion();
    let is_periodic = [surf1.is_u_periodic()?, surf1.is_v_periodic()?, surf2.is_u_periodic()?, surf2.is_v_periodic()?];
    let mut period = [0.0f64; 4];
    if is_periodic[0] {
        period[0] = surf1.u_period()?;
    }
    if is_periodic[1] {
        period[1] = surf1.v_period()?;
    }
    if is_periodic[2] {
        period[2] = surf2.u_period()?;
    }
    if is_periodic[3] {
        period[3] = surf2.v_period()?;
    }
    let mut dperiod = [0.0f64; 4];
    for k in 0..4 {
        dperiod[k] = 0.25 * period[k];
    }
    for i in 1..=slin.len() as i32 {
        let il = wline_at(slin, i)?;
        let l = il.curve_mut();
        let nb_px = l.nb_points();
        if nb_px < 10 {
            continue;
        }
        for j in 0..2 {
            let mut modified = false;
            let (indx, indq) = if j != 0 { (nb_px, nb_px - 1) } else { (1, 2) };
            let psx = *l.value(indx);
            let psq = *l.value(indq);
            let (a, b, c, d) = psx.parameters();
            let mut ux = [a, b, c, d];
            let (a, b, c, d) = psq.parameters();
            let uq = [a, b, c, d];
            for k in 0..4 {
                let mut is_null = false;
                let mut is_period = false;
                if !is_periodic[k] {
                    continue;
                }
                if ux[k].abs() < eps {
                    modified = true;
                    is_null = true;
                } else if (ux[k] - period[k]).abs() < eps {
                    modified = true;
                    is_period = true;
                }
                if modified {
                    let du = (ux[k] - uq[k]).abs();
                    if du > dperiod[k] {
                        if is_null {
                            ux[k] = period[k];
                        }
                        if is_period {
                            ux[k] = 0.;
                        }
                    }
                }
            }
            if modified {
                let mut p = psx;
                p.set_params(ux[0], ux[1], ux[2], ux[3]);
                l.set_value(indx, &p);
            }
        }
    }
    Ok(())
}

/// How a section of Perform turns a walk into a line.
#[derive(Clone, Copy)]
struct LineRules {
    /// The transitions are Out/In when tgline.DotCross(norm2, norm1) > 0 (true) or >= 0 (false).
    strict_transition: bool,
    /// EnablePurging(value), when the section calls it.
    purging: Option<bool>,
}

/// The walked line with its transitions, restriction vertices and (when none) its two end vertices. `None` when
/// PutVertexOnLine left fewer than two points (OCCT's `continue`).
#[allow(clippy::too_many_arguments)]
fn make_walked_line(
    pw: &PWalking,
    surf1: &Surface,
    d1: &mut TopolTool,
    surf2: &Surface,
    d2: &mut TopolTool,
    tol_tang: f64,
    rules: LineRules,
    p3d_debut: &Pnt,
    p3d_fin: &Pnt,
) -> Result<Option<(WLine, TypeTrans, TypeTrans)>> {
    let (tg, indextg) = pw.tangent_at_line()?;
    line_from_points(pw.line()?, Vec3(tg.xyz()), indextg, surf1, d1, surf2, d2, tol_tang, rules, p3d_debut, p3d_fin)
}

/// The rest of `make_walked_line`, for the points `line` with the tangent `tgline` at point `indextg`.
#[allow(clippy::too_many_arguments)]
fn line_from_points(
    line: &LineOn2S,
    tgline: Vec3,
    indextg: i32,
    surf1: &Surface,
    d1: &mut TopolTool,
    surf2: &Surface,
    d2: &mut TopolTool,
    tol_tang: f64,
    rules: LineRules,
    p3d_debut: &Pnt,
    p3d_fin: &Pnt,
) -> Result<Option<(WLine, TypeTrans, TypeTrans)>> {
    let (locu, locv) = line.value(indextg).parameters_on_s1();
    let r1 = eval::d1(surf1, locu, locv)?;
    let norm1 = r1.d1u.crossed(&r1.d1v);
    let (locu, locv) = line.value(indextg).parameters_on_s2();
    let r2 = eval::d1(surf2, locu, locv)?;
    let norm2 = r2.d1u.crossed(&r2.d1v);
    let dc = tgline.dot_cross(&norm2, &norm1);
    let out_in = if rules.strict_transition { dc > 0. } else { dc >= 0. };
    let (trans1, trans2) = if out_in { (TypeTrans::Out, TypeTrans::In) } else { (TypeTrans::In, TypeTrans::Out) };

    let mut wline = WLine::new(line.clone(), false, LineTrans::Trans(trans1, trans2));
    wline.set_creating_way_info(WLType::PrmPrm);
    if let Some(p) = rules.purging {
        wline.enable_purging(p);
    }
    let mut l = Line::W(wline);
    put_vertex_on_line(&mut l, surf1, d1, surf2, true, tol_tang)?;
    if l.as_wline().expect("a walking line").nb_pnts() < 2 {
        return Ok(None);
    }
    put_vertex_on_line(&mut l, surf2, d2, surf1, false, tol_tang)?;
    let Line::W(mut wline) = l else { unreachable!() };
    if wline.nb_pnts() < 2 {
        return Ok(None);
    }
    if wline.nb_vertex() == 0 {
        // PW.Line() is the line of the WLine in OCCT (shared handle).
        let mut vtx = Point::new();
        let (pu1, pv1, pu2, pv2) = wline.point(1).parameters();
        vtx.set_value_tol(p3d_debut, tol_tang, false);
        vtx.set_parameters(pu1, pv1, pu2, pv2);
        vtx.set_parameter(1.0);
        wline.add_vertex(&vtx, false);
        let nb = wline.nb_pnts();
        let (pu1, pv1, pu2, pv2) = wline.point(nb).parameters();
        vtx.set_value_tol(p3d_fin, tol_tang, false);
        vtx.set_parameters(pu1, pv1, pu2, pv2);
        vtx.set_parameter(nb as f64);
        wline.add_vertex(&vtx, false);
    }
    Ok(Some((wline, trans1, trans2)))
}

/// Is the start point on one of the first `nb` lines (the `dminiPointLigne` loop)?
fn start_on_lines(start: &PntOn2S, slin: &mut [Line], nb: i32, seuil: f64, deflection: f64) -> Result<f64> {
    let mut dmini = seuil + seuil;
    let mut l = 1;
    while l <= nb && dmini >= seuil {
        if is_point_on_line(start, wline_at(slin, l)?, deflection) {
            dmini = 0.0;
        }
        l += 1;
    }
    Ok(dmini)
}

fn periods_of(s1: &Surface, s2: &Surface) -> Result<[f64; 4]> {
    Ok([
        if s1.is_u_periodic()? { s1.u_period()? } else { 0. },
        if s1.is_v_periodic()? { s1.v_period()? } else { 0. },
        if s2.is_u_periodic()? { s2.u_period()? } else { 0. },
        if s2.is_v_periodic()? { s2.v_period()? } else { 0. },
    ])
}

/// IntPatch_PrmPrmIntersection.
#[derive(Clone, Debug)]
pub struct PrmPrmIntersection {
    done: bool,
    empt: bool,
    slin: Vec<Line>,
}

impl Default for PrmPrmIntersection {
    fn default() -> Self {
        Self::new()
    }
}

impl PrmPrmIntersection {
    /// IntPatch_PrmPrmIntersection(): not done, empty.
    pub fn new() -> PrmPrmIntersection {
        PrmPrmIntersection { done: false, empt: true, slin: Vec::new() }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsEmpty: NotDone before a successful Perform.
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_PrmPrmIntersection"));
        }
        Ok(self.empt)
    }
    pub fn nb_lines(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_PrmPrmIntersection"));
        }
        Ok(self.slin.len() as i32)
    }
    /// Line(n), 1-based.
    pub fn line(&self, n: i32) -> Result<&Line> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_PrmPrmIntersection"));
        }
        self.slin.get((n - 1) as usize).filter(|_| n >= 1).ok_or(Error::OutOfRange("IntPatch_PrmPrmIntersection::Line"))
    }
    /// All the lines (no NotDone check).
    pub fn lines(&self) -> &[Line] {
        &self.slin
    }

    /// Perform(Surf1, D1, Surf2, D2, TolTangency, Epsilon, Deflection, Increment, ClearFlag): start points from
    /// IntPolyh's section lines and tangent zones when both surfaces have at most 2500 samples, otherwise from the
    /// PointDepart grid.
    #[allow(clippy::too_many_arguments)]
    pub fn perform(
        &mut self,
        surf1: &Surface,
        d1: &mut TopolTool,
        surf2: &Surface,
        d2: &mut TopolTool,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
        clear_flag: bool,
    ) -> Result<()> {
        let limit = 2500;
        d1.sample_pnts(deflection, 10, 10)?;
        d2.sample_pnts(deflection, 10, 10)?;
        let nb_u1 = d1.nb_samples_u()?;
        let nb_v1 = d1.nb_samples_v()?;
        let nb_u2 = d2.nb_samples_u()?;
        let nb_v2 = d2.nb_samples_v()?;
        let pars = |d: &TopolTool, n: i32, u: bool| -> Result<Vec<f64>> {
            let p = if u { d.u_parameters() } else { d.v_parameters() };
            let p = p.ok_or(Error::Failure("Adaptor3d_TopolTool: no sample parameters (null handle in OCCT)"))?;
            if (p.len() as i32) < n || d.samples_undefined() {
                return Err(Error::Failure("Adaptor3d_TopolTool: undefined sample parameters (UB in OCCT)"));
            }
            Ok(p[..n as usize].to_vec())
        };
        let upars1 = pars(d1, nb_u1, true)?;
        let vpars1 = pars(d1, nb_v1, false)?;
        let upars2 = pars(d2, nb_u2, true)?;
        let vpars2 = pars(d2, nb_v2, false)?;
        let periods = periods_of(surf1, surf2)?;

        if !(nb_u1 * nb_v1 <= limit && nb_v2 * nb_u2 <= limit) {
            return self.perform_grid(surf1, d1, surf2, d2, nb_u1, nb_v1, nb_u2, nb_v2, tol_tangency, epsilon, deflection, increment);
        }

        self.empt = true;
        if clear_flag {
            self.slin.clear();
        }
        let interference = if d1.is_uniform_sampling()? || d2.is_uniform_sampling()? {
            PolyhIntersection::new(surf1, nb_u1, nb_v1, surf2, nb_u2, nb_v2)?
        } else {
            PolyhIntersection::with_params(surf1, &upars1, &vpars1, surf2, &upars2, &vpars2)?
        };
        self.done = interference.is_done();
        if !self.done {
            return Ok(());
        }
        let nb_lig_sec = interference.nb_section_lines();
        let nb_tan_zon = interference.nb_tangent_zones();
        let seuil = 15.0 * increment * increment;
        let mut nb_lig_calculee;
        let mut pw = PWalking::new(surf1, surf2, tol_tangency, epsilon, deflection, increment)?;

        if nb_lig_sec >= 1 {
            // 1.1: the section lines by decreasing number of points (bubble sort).
            let mut tab_l: Vec<i32> = (0..=nb_lig_sec).collect();
            loop {
                let mut triok = true;
                for b in 2..=nb_lig_sec as usize {
                    let nb_b = interference.nb_points_in_line(tab_l[b]);
                    let nb_a = interference.nb_points_in_line(tab_l[b - 1]);
                    if nb_b > nb_a {
                        tab_l.swap(b, b - 1);
                        triok = false;
                    }
                }
                if triok {
                    break;
                }
            }

            for ls in 1..=nb_lig_sec as usize {
                let nbp = interference.nb_points_in_line(tab_l[ls]);
                if nbp == 0 {
                    continue;
                }
                let mut tab_pt_dep = vec![0u8; nbp as usize + 1];
                // 1.2: the UV bounds of the section line.
                let p = interference.get_line_point(tab_l[ls], 1);
                let (mut umin1, mut vmin1, mut umin2, mut vmin2) = (p.u1, p.v1, p.u2, p.v2);
                let (mut umax1, mut vmax1, mut umax2, mut vmax2) = (umin1, vmin1, umin2, vmin2);
                for ilig in 2..=nbp {
                    let p = interference.get_line_point(tab_l[ls], ilig);
                    if p.u1 > umax1 {
                        umax1 = p.u1;
                    }
                    if p.v1 > vmax1 {
                        vmax1 = p.v1;
                    }
                    if p.u2 > umax2 {
                        umax2 = p.u2;
                    }
                    if p.v2 > vmax2 {
                        vmax2 = p.v2;
                    }
                    if p.u1 < umin1 {
                        umin1 = p.u1;
                    }
                    if p.v1 < vmin1 {
                        vmin1 = p.v1;
                    }
                    if p.u2 < umin2 {
                        umin2 = p.u2;
                    }
                    if p.v2 < vmin2 {
                        vmin2 = p.v2;
                    }
                }

                // 1.3: up to five start points (more while no line is found).
                let mut nbps2;
                let mut n_start = 0;
                let mut lignetrouvee = false;
                let limit_start = 5;
                loop {
                    // `break 'iter` is OCCT's `continue` (to the do-while condition).
                    'iter: {
                        n_start += 1;
                        match n_start {
                            1 => {
                                nbps2 = if nbp > 1 { nbp / 2 } else { 1 };
                                if nbp < 3 {
                                    n_start = limit_start;
                                }
                            }
                            2 => nbps2 = 1,
                            3 => nbps2 = nbp - 1,
                            4 => nbps2 = 3 * nbp / 4,
                            5 => nbps2 = nbp / 4,
                            _ => {
                                nbps2 = n_start - 3;
                                n_start += 1;
                            }
                        }
                        let slot = tab_pt_dep
                            .get_mut(nbps2 as usize)
                            .ok_or(Error::OutOfRange("IntPatch_PrmPrmIntersection: TabPtDep (UB in OCCT)"))?;
                        if *slot != 0 {
                            break 'iter;
                        }
                        *slot = 1;
                        let p = interference.get_line_point(tab_l[ls], nbps2);
                        let start_params = [p.u1, p.v1, p.u2, p.v2];
                        let Some(start) = pw.perform_first_point(&start_params)? else { break 'iter };
                        nb_lig_calculee = self.slin.len() as i32;
                        let dmini = start_on_lines(&start, &mut self.slin, nb_lig_calculee, seuil, deflection)?;
                        if dmini <= seuil {
                            break 'iter;
                        }
                        pw.perform_bounded(&start_params, umin1, vmin1, umin2, vmin2, umax1, vmax1, umax2, vmax2)?;
                        if !pw.is_done() || pw.nb_points()? <= 2 {
                            break 'iter;
                        }
                        pw.put_to_boundary(surf1, surf2)?;
                        if pw.nb_points()? < 3 {
                            break 'iter;
                        }
                        let min_nb_points = 40;
                        let mut has_been_added = false;
                        if pw.nb_points()? < min_nb_points {
                            has_been_added = pw.seek_additional_points(surf1, surf2, min_nb_points)?;
                        }
                        let ipw_nb_points = pw.nb_points()?;
                        let mut reject_line = false;
                        let p3d_debut = *pw.value(1)?.value();
                        let p3d_fin = *pw.value(ipw_nb_points)?.value();
                        let mut ver = 1;
                        while !reject_line && ver <= nb_lig_calculee {
                            'ver: {
                                let verwline = wline_at(&mut self.slin, ver)?;
                                let nb_ver = verwline.nb_pnts();
                                if nb_ver < 3 {
                                    break 'ver;
                                }
                                let p21 = *verwline.point(1).value();
                                let p22 = *verwline.point(nb_ver).value();
                                let d11 = p3d_debut.distance(&p21);
                                let d12 = p3d_debut.distance(&p22);
                                let d21 = p3d_fin.distance(&p21);
                                let d22 = p3d_fin.distance(&p22);
                                if (d11 <= tol_tangency && d22 <= tol_tangency)
                                    || (d12 <= tol_tangency && d21 <= tol_tangency)
                                {
                                    let mut mx = nb_ver / 2;
                                    if nb_ver % 2 != 0 {
                                        mx += 1;
                                    }
                                    let px = *verwline.point(mx).value();
                                    for m in 1..ipw_nb_points {
                                        let p1 = *pw.value(m)?.value();
                                        let p2 = *pw.value(m + 1)?.value();
                                        let v12 = Vec3::from_points(&p1, &p2);
                                        if v12.square_magnitude() < 1.0e-20 {
                                            continue;
                                        }
                                        let dir12 = release_dir(v12.x(), v12.y(), v12.z());
                                        // gp_Lin(aP1, aDir12).Distance(aPx)
                                        let c = (px.xyz() - p1.xyz()).crossed(dir12.xyz());
                                        let dx = c.modulus();
                                        if dx <= 2. * epsilon {
                                            reject_line = true;
                                            // OCCT's ver-- then the loop's ++ver: ver stays the matched line.
                                            ver -= 1;
                                            break;
                                        }
                                    }
                                }
                            }
                            ver += 1;
                        }
                        if reject_line {
                            dublicate_of_lines_processing(&pw, ver, &mut self.slin, &mut reject_line)?;
                        }
                        if reject_line {
                            break 'iter;
                        }
                        let rules = LineRules { strict_transition: false, purging: Some(!has_been_added) };
                        let Some((wline, trans1, trans2)) =
                            make_walked_line(&pw, surf1, d1, surf2, d2, tol_tangency, rules, &p3d_debut, &p3d_fin)?
                        else {
                            break 'iter;
                        };
                        lignetrouvee = true;
                        let wline = several_wlines_processing(
                            surf1,
                            surf2,
                            &self.slin,
                            &periods,
                            trans1,
                            trans2,
                            tol_tangency,
                            pw.max_step(0)?.max(pw.max_step(1)?),
                            pw.max_step(2)?.max(pw.max_step(3)?),
                            wline,
                        )?;
                        add_wline(&mut self.slin, wline, deflection);
                        self.empt = false;
                    }
                    if !(nbp > 5 && (n_start < limit_start || !lignetrouvee) && (n_start - 3 < nbp || lignetrouvee)) {
                        break;
                    }
                }
            }
        }

        adjust_on_periodic(surf1, surf2, &mut self.slin)?;

        // The start points of the tangent zones, walked within the box of all of them.
        let (mut umin1, mut vmin1, mut umin2, mut vmin2) = (REAL_LAST, REAL_LAST, REAL_LAST, REAL_LAST);
        let (mut umax1, mut vmax1, mut umax2, mut vmax2) = (-REAL_LAST, -REAL_LAST, -REAL_LAST, -REAL_LAST);
        for z in 1..=nb_tan_zon {
            let p = interference.get_tangent_zone_point(z, 1);
            if p.u1 > umax1 {
                umax1 = p.u1;
            }
            if p.v1 > vmax1 {
                vmax1 = p.v1;
            }
            if p.u2 > umax2 {
                umax2 = p.u2;
            }
            if p.v2 > vmax2 {
                vmax2 = p.v2;
            }
            if p.u1 < umin1 {
                umin1 = p.u1;
            }
            if p.v1 < vmin1 {
                vmin1 = p.v1;
            }
            if p.u2 < umin2 {
                umin2 = p.u2;
            }
            if p.v2 < vmin2 {
                vmin2 = p.v2;
            }
        }
        for z in 1..=nb_tan_zon {
            let p = interference.get_tangent_zone_point(z, 1);
            let start_params = [p.u1, p.v1, p.u2, p.v2];
            let Some(start) = pw.perform_first_point(&start_params)? else { continue };
            nb_lig_calculee = self.slin.len() as i32;
            let dmini = start_on_lines(&start, &mut self.slin, nb_lig_calculee, seuil, deflection)?;
            if dmini <= seuil {
                continue;
            }
            pw.perform_bounded(&start_params, umin1, vmin1, umin2, vmin2, umax1, vmax1, umax2, vmax2)?;
            if !pw.is_done() || pw.nb_points()? <= 2 {
                continue;
            }
            let min_nb_points = 40;
            let mut has_been_added = false;
            if pw.nb_points()? < min_nb_points {
                has_been_added = pw.seek_additional_points(surf1, surf2, min_nb_points)?;
            }
            let mut reject_line = false;
            let p3d_debut = *pw.value(1)?.value();
            let point_fin = *pw.value(pw.nb_points()?)?;
            let p3d_fin = *point_fin.value();
            let mut ver = 1;
            while !reject_line && ver <= nb_lig_calculee {
                let verwline = wline_at(&mut self.slin, ver)?;
                if is_point_on_line(&point_fin, verwline, deflection) {
                    reject_line = true;
                    break;
                }
                let vdeb = *verwline.point(1).value();
                let vfin = *verwline.point(verwline.nb_pnts()).value();
                if p3d_debut.distance(&vdeb) < tol_tangency || p3d_fin.distance(&vfin) < tol_tangency {
                    reject_line = true;
                }
                ver += 1;
            }
            if reject_line {
                continue;
            }
            let rules = LineRules { strict_transition: true, purging: Some(!has_been_added) };
            let Some((wline, _, _)) =
                make_walked_line(&pw, surf1, d1, surf2, d2, tol_tangency, rules, &p3d_debut, &p3d_fin)?
            else {
                continue;
            };
            add_wline(&mut self.slin, wline, deflection);
            self.empt = false;
        }
        Ok(())
    }

    /// The branch of the ClearFlag Perform for more than 2500 samples: start points from PointDepart, walks without
    /// bounds.
    #[allow(clippy::too_many_arguments)]
    fn perform_grid(
        &mut self,
        surf1: &Surface,
        d1: &mut TopolTool,
        surf2: &Surface,
        d2: &mut TopolTool,
        nb_u1: i32,
        nb_v1: i32,
        nb_u2: i32,
        nb_v2: i32,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
    ) -> Result<()> {
        let mut lon2s = LineOn2S::new();
        point_depart(&mut lon2s, surf1, nb_u1, nb_v1, surf2, nb_u2, nb_v2)?;
        self.empt = true;
        self.done = true;
        let mut pw = PWalking::new(surf1, surf2, tol_tangency, epsilon, deflection, increment)?;
        let seuil = 15.0 * increment * increment;
        let nb_tan_zon = lon2s.nb_points();
        for z in 1..=nb_tan_zon {
            let (u1, v1, u2, v2) = lon2s.value(z).parameters();
            let start_params = [u1, v1, u2, v2];
            let Some(start) = pw.perform_first_point(&start_params)? else { continue };
            let nb_lig_calculee = self.slin.len() as i32;
            let dmini = start_on_lines(&start, &mut self.slin, nb_lig_calculee, seuil, deflection)?;
            if dmini <= seuil {
                continue;
            }
            pw.perform(&start_params)?;
            if !pw.is_done() || pw.nb_points()? <= 2 {
                continue;
            }
            let mut rejet = false;
            let p3d_debut = *pw.value(1)?.value();
            let point_fin = *pw.value(pw.nb_points()?)?;
            let p3d_fin = *point_fin.value();
            let mut ver = 1;
            while ver <= nb_lig_calculee {
                let verwline = wline_at(&mut self.slin, ver)?;
                if is_point_on_line(&point_fin, verwline, deflection) {
                    rejet = true;
                    break;
                }
                let vdeb = *verwline.point(1).value();
                let vfin = *verwline.point(verwline.nb_pnts()).value();
                if p3d_debut.distance(&vdeb) < tol_tangency || p3d_fin.distance(&vfin) < tol_tangency {
                    rejet = true;
                    break;
                }
                ver += 1;
            }
            if rejet {
                dublicate_of_lines_processing(&pw, ver, &mut self.slin, &mut rejet)?;
            }
            if rejet {
                continue;
            }
            let rules = LineRules { strict_transition: true, purging: None };
            let Some((wline, _, _)) =
                make_walked_line(&pw, surf1, d1, surf2, d2, tol_tangency, rules, &p3d_debut, &p3d_fin)?
            else {
                continue;
            };
            add_wline(&mut self.slin, wline, deflection);
            self.empt = false;
        }
        Ok(())
    }

    /// Perform(Surf1, D1, Surf2, D2, TolTangency, Epsilon, Deflection, Increment, LOfPnts): walks from the given
    /// points (plus their images across the closed directions, appended to `lof_pnts` as OCCT does; those carry
    /// only parameters, their 3D point is the origin).
    #[allow(clippy::too_many_arguments)]
    pub fn perform_list(
        &mut self,
        surf1: &Surface,
        d1: &mut TopolTool,
        surf2: &Surface,
        d2: &mut TopolTool,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
        lof_pnts: &mut Vec<PntOn2S>,
    ) -> Result<()> {
        if lof_pnts.is_empty() {
            self.done = true;
            return Ok(());
        }
        self.empt = true;
        self.slin.clear();
        let mut umin1 = surf1.first_u_parameter();
        let mut vmin1 = surf1.first_v_parameter();
        let mut umax1 = surf1.last_u_parameter();
        let mut vmax1 = surf1.last_v_parameter();
        let mut umin2 = surf2.first_u_parameter();
        let mut vmin2 = surf2.first_v_parameter();
        let mut umax2 = surf2.last_u_parameter();
        let mut vmax2 = surf2.last_v_parameter();
        let periods = periods_of(surf1, surf2)?;

        if surf1.is_u_closed()? || surf1.is_v_closed()? || surf2.is_u_closed()? || surf2.is_v_closed()? {
            let tol_par = precision::p_confusion();
            let mut additional: Vec<PntOn2S> = Vec::new();
            for pnt in lof_pnts.iter() {
                let (u1, v1, u2, v2) = pnt.parameters();
                let mut new_pnt = PntOn2S::new();
                if surf1.is_u_closed()? {
                    if (u1 - surf1.first_u_parameter()).abs() <= tol_par {
                        new_pnt.set_params(surf1.last_u_parameter(), v1, u2, v2);
                        additional.push(new_pnt);
                    } else if (u1 - surf1.last_u_parameter()).abs() <= tol_par {
                        new_pnt.set_params(surf1.first_u_parameter(), v1, u2, v2);
                        additional.push(new_pnt);
                    }
                }
                if surf1.is_v_closed()? {
                    if (v1 - surf1.first_v_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, surf1.last_v_parameter(), u2, v2);
                        additional.push(new_pnt);
                    } else if (v1 - surf1.last_v_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, surf1.first_v_parameter(), u2, v2);
                        additional.push(new_pnt);
                    }
                }
                if surf2.is_u_closed()? {
                    if (u2 - surf2.first_u_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, v1, surf2.last_u_parameter(), v2);
                        additional.push(new_pnt);
                    } else if (u2 - surf2.last_u_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, v1, surf2.first_u_parameter(), v2);
                        additional.push(new_pnt);
                    }
                }
                if surf2.is_v_closed()? {
                    if (v2 - surf2.first_v_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, v1, u2, surf2.last_v_parameter());
                        additional.push(new_pnt);
                    } else if (v2 - surf2.last_v_parameter()).abs() <= tol_par {
                        new_pnt.set_params(u1, v1, u2, surf2.first_v_parameter());
                        additional.push(new_pnt);
                    }
                }
            }
            // Cut repeated points.
            for pnt in lof_pnts.iter() {
                let (u1, v1, u2, v2) = pnt.parameters();
                additional.retain(|n| {
                    let (nu1, nv1, nu2, nv2) = n.parameters();
                    !((u1 - nu1).abs() <= tol_par
                        && (v1 - nv1).abs() <= tol_par
                        && (u2 - nu2).abs() <= tol_par
                        && (v2 - nv2).abs() <= tol_par)
                });
            }
            lof_pnts.extend(additional);
        }

        for pnt in lof_pnts.iter() {
            let (u1, v1, u2, v2) = pnt.parameters();
            if u1 > umax1 {
                umax1 = u1;
            }
            if v1 > vmax1 {
                vmax1 = v1;
            }
            if u2 > umax2 {
                umax2 = u2;
            }
            if v2 > vmax2 {
                vmax2 = v2;
            }
            if u1 < umin1 {
                umin1 = u1;
            }
            if v1 < vmin1 {
                vmin1 = v1;
            }
            if u2 < umin2 {
                umin2 = u2;
            }
            if v2 < vmin2 {
                vmin2 = v2;
            }
        }

        let seuil = 15.0 * increment * increment;
        let mut pw = PWalking::new(surf1, surf2, tol_tangency, epsilon, deflection, increment)?;
        let pnts: Vec<PntOn2S> = lof_pnts.clone();
        for cpnt in &pnts {
            let (u1, v1, u2, v2) = cpnt.parameters();
            let start_params = [u1, v1, u2, v2];
            let Some(start) = pw.perform_first_point(&start_params)? else { continue };
            let nb_lig_calculee = self.slin.len() as i32;
            let dmini = start_on_lines(&start, &mut self.slin, nb_lig_calculee, seuil, deflection)?;
            if dmini <= seuil {
                continue;
            }
            pw.perform_bounded(&start_params, umin1, vmin1, umin2, vmin2, umax1, vmax1, umax2, vmax2)?;
            if !pw.is_done() || pw.nb_points()? <= 2 {
                continue;
            }
            pw.put_to_boundary(surf1, surf2)?;
            let mut rejet = false;
            let p3d_debut = *pw.value(1)?.value();
            let point_fin = *pw.value(pw.nb_points()?)?;
            let p3d_fin = *point_fin.value();
            let mut ver = 1;
            while ver <= nb_lig_calculee {
                let verwline = wline_at(&mut self.slin, ver)?;
                if is_point_on_line(&point_fin, verwline, deflection) {
                    rejet = true;
                    break;
                }
                let vdeb = *verwline.point(1).value();
                let vfin = *verwline.point(verwline.nb_pnts()).value();
                if p3d_debut.distance(&vdeb) <= tol_tangency && p3d_fin.distance(&vfin) <= tol_tangency {
                    rejet = true;
                    break;
                }
                ver += 1;
            }
            if rejet {
                dublicate_of_lines_processing(&pw, ver, &mut self.slin, &mut rejet)?;
            }
            if rejet {
                continue;
            }
            let rules = LineRules { strict_transition: false, purging: None };
            let Some((wline, trans1, trans2)) =
                make_walked_line(&pw, surf1, d1, surf2, d2, tol_tangency, rules, &p3d_debut, &p3d_fin)?
            else {
                continue;
            };
            let wline = several_wlines_processing(
                surf1,
                surf2,
                &self.slin,
                &periods,
                trans1,
                trans2,
                tol_tangency,
                pw.max_step(0)?.max(pw.max_step(1)?),
                pw.max_step(2)?.max(pw.max_step(3)?),
                wline,
            )?;
            add_wline(&mut self.slin, wline, deflection);
            self.empt = false;
        }
        self.done = true;
        Ok(())
    }

    /// Perform(Surf1, D1, Surf2, D2, U1Depart, V1Depart, U2Depart, V2Depart, TolTangency, Epsilon, Deflection,
    /// Increment): one walk from the given start point.
    #[allow(clippy::too_many_arguments)]
    pub fn perform_start(
        &mut self,
        surf1: &Surface,
        d1: &mut TopolTool,
        surf2: &Surface,
        d2: &mut TopolTool,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
    ) -> Result<()> {
        self.empt = true;
        self.done = true;
        self.slin.clear();
        let mut pw = PWalking::new(surf1, surf2, tol_tangency, epsilon, deflection, increment)?;
        let start_params = [u1, v1, u2, v2];
        if pw.perform_first_point(&start_params)?.is_none() {
            return Ok(());
        }
        pw.perform(&start_params)?;
        if !pw.is_done() || pw.nb_points()? <= 2 {
            return Ok(());
        }
        let p3d_debut = *pw.value(1)?.value();
        let p3d_fin = *pw.value(pw.nb_points()?)?.value();
        let rules = LineRules { strict_transition: true, purging: None };
        let Some((wline, _, _)) =
            make_walked_line(&pw, surf1, d1, surf2, d2, tol_tangency, rules, &p3d_debut, &p3d_fin)?
        else {
            return Ok(());
        };
        self.slin.push(Line::W(wline));
        self.empt = false;
        Ok(())
    }

    /// Not in OCCT: the line through `points`, found by other means where the walk cannot start, with the
    /// transitions and vertices a walked line gets. `tangent` is the direction at point `index`.
    #[allow(clippy::too_many_arguments)]
    pub fn perform_points(
        &mut self,
        points: &LineOn2S,
        (tangent, index): (Vec3, i32),
        surf1: &Surface,
        d1: &mut TopolTool,
        surf2: &Surface,
        d2: &mut TopolTool,
        tol_tangency: f64,
    ) -> Result<()> {
        self.empt = true;
        self.done = true;
        self.slin.clear();
        let (first, last) = (*points.value(1).value(), *points.value(points.nb_points()).value());
        let rules = LineRules { strict_transition: true, purging: None };
        let line =
            line_from_points(points, tangent, index, surf1, d1, surf2, d2, tol_tangency, rules, &first, &last)?;
        if let Some((wline, _, _)) = line {
            self.slin.push(Line::W(wline));
            self.empt = false;
        }
        Ok(())
    }

    /// NewLine(Surf1, Surf2, NumLine, Low, High, NbPntsToInsert): points Low..High of walking line NumLine
    /// resampled at constant arc length in (U1, V1), the new points projected by PerformFirstPoint.
    pub fn new_line(
        &self,
        surf1: &Surface,
        surf2: &Surface,
        num_line: i32,
        low: i32,
        high: i32,
        nb_pnts_to_insert: i32,
    ) -> Result<Line> {
        let nb_pnts = nb_pnts_to_insert + high - low;
        if num_line > self.nb_lines()? || num_line < 1 || low >= high {
            return Err(Error::OutOfRange(" IntPatch_PrmPrmIntersection NewLine "));
        }
        let the_line = self
            .line(num_line)?
            .as_wline()
            .ok_or(Error::TypeMismatch("IntPatch_PrmPrmIntersection::NewLine: not a walking line"))?;
        let n = (high - low + 1) as usize;
        let mut u1a = vec![0.0; n];
        let mut v1a = vec![0.0; n];
        let mut u2a = vec![0.0; n];
        let mut v2a = vec![0.0; n];
        let mut ac = vec![0.0; n];
        let k = |i: i32| (i - low) as usize;
        let (u1, v1, u2, v2) = the_line.point(low).parameters();
        u1a[0] = u1;
        v1a[0] = v1;
        u2a[0] = u2;
        v2a[0] = v2;
        ac[0] = 0.0;
        let mut pw = PWalking::new(surf1, surf2, 0.000001, 0.000001, 0.001, 0.001)?;
        for i in (low + 1)..=high {
            let (u1, v1, u2, v2) = the_line.point(i).parameters();
            u1a[k(i)] = u1;
            v1a[k(i)] = v1;
            u2a[k(i)] = u2;
            v2a[k(i)] = v2;
            let du1 = u1 - u1a[k(i - 1)];
            let dv1 = v1 - v1a[k(i - 1)];
            ac[k(i)] = ac[k(i - 1)] + ((du1 * du1) + (dv1 * dv1)).sqrt();
        }
        let at = |v: &Vec<f64>, i: i32| -> Result<f64> {
            if i < low || i > high {
                return Err(Error::OutOfRange("IntPatch_PrmPrmIntersection::NewLine (UB in OCCT)"));
            }
            Ok(v[k(i)])
        };
        let mut result = LineOn2S::new();
        result.add(the_line.point(low));
        let ds = ac[k(high)] / (nb_pnts - 1) as f64;
        let mut indice = low;
        let dsmin = ds * 0.3;
        let smax = ac[k(high)];
        let mut i = 2;
        let mut s = ds;
        while i < nb_pnts && s < smax {
            while at(&ac, indice + 1)? <= s {
                result.add(the_line.point(indice));
                indice += 1;
            }
            let a = s - at(&ac, indice)?;
            let b = at(&ac, indice + 1)? - s;
            let nab = 1.0 / (a + b);
            if nab > ds && a > dsmin && b > dsmin {
                let sp = [
                    (u1a[k(indice)] * b + u1a[k(indice + 1)] * a) * nab,
                    (v1a[k(indice)] * b + v1a[k(indice + 1)] * a) * nab,
                    (u2a[k(indice)] * b + u2a[k(indice + 1)] * a) * nab,
                    (v2a[k(indice)] * b + v2a[k(indice + 1)] * a) * nab,
                ];
                if let Some(p) = pw.perform_first_point(&sp)? {
                    result.add(&p);
                }
            } else {
                s += dsmin;
            }
            i += 1;
            s += ds;
        }
        result.add(the_line.point(high));
        let mut rwl = WLine::new(result, false, LineTrans::Undecided);
        rwl.set_creating_way_info(WLType::PrmPrm);
        Ok(Line::W(rwl))
    }
}

/// IntPatch_InfoPD: the sample grids of PointDepart (NBI x NBI).
struct InfoPD {
    nbi: usize,
    p1ds2: Vec<i32>,
    p2ds1: Vec<i32>,
    ip1: Vec<i32>,
    ip2: Vec<i32>,
    p1: Vec<Pnt>,
    p2: Vec<Pnt>,
}

impl InfoPD {
    fn new(nbi: usize) -> InfoPD {
        let n = nbi * nbi;
        InfoPD {
            nbi,
            p1ds2: vec![0; n],
            p2ds1: vec![0; n],
            ip1: vec![0; n],
            ip2: vec![0; n],
            p1: vec![Pnt::default(); n],
            p2: vec![Pnt::default(); n],
        }
    }
    #[inline]
    fn index(&self, i: i32, j: i32) -> usize {
        i as usize * self.nbi + j as usize
    }
}

/// Fills `d3` with the three samples nearest to P (OCCT's swap order kept), returns the mean parameters.
fn three_nearest(
    pts: &[Pnt],
    info: &InfoPD,
    su: i32,
    sv: i32,
    u0: f64,
    v0: f64,
    du: f64,
    dv: f64,
    p: &Pnt,
    u3: &mut [f64; 3],
    v3: &mut [f64; 3],
) -> (f64, f64) {
    let mut dist3 = [REAL_LAST; 3];
    let mut u = u0;
    for i in 0..su {
        let mut v = v0;
        for j in 0..sv {
            let t = pts[info.index(i, j)].square_distance(p);
            if dist3[0] < dist3[1] {
                dist3.swap(0, 1);
                u3.swap(0, 1);
                v3.swap(0, 1);
            }
            if dist3[1] < dist3[2] {
                dist3.swap(1, 2);
                u3.swap(1, 2);
                v3.swap(1, 2);
            }
            if dist3[0] < dist3[1] {
                dist3.swap(0, 1);
                u3.swap(0, 1);
                v3.swap(0, 1);
            }
            if t < dist3[0] {
                dist3[0] = t;
                u3[0] = u;
                v3[0] = v;
            }
            v += dv;
        }
        u += du;
    }
    ((u3[0] + u3[1] + u3[2]) / 3.0, (v3[0] + v3[1] + v3[2]) / 3.0)
}

/// PointDepart: start points from the cells of a 128^3 grid that both sampled surfaces cross.
fn point_depart(
    line_on_2s: &mut LineOn2S,
    s1: &Surface,
    su_1: i32,
    sv_1: i32,
    s2: &Surface,
    su_2: i32,
    sv_2: i32,
) -> Result<()> {
    let xnbi = 200;
    let mut ipd = InfoPD::new(xnbi as usize);
    let ic15 = 15;
    let su1 = (ic15 * su_1).min(xnbi);
    let sv1 = (ic15 * sv_1).min(xnbi);
    let su2 = (ic15 * su_2).min(xnbi);
    let sv2 = (ic15 * sv_2).min(xnbi);
    let mut box1 = BndBox::new();
    let mut box2 = BndBox::new();

    let mut u0 = s1.first_u_parameter();
    let mut u1 = s1.last_u_parameter();
    let mut v0 = s1.first_v_parameter();
    let mut v1 = s1.last_v_parameter();
    let resu0 = u0;
    let resv0 = v0;
    let mut dmax_on1 = 0.0;
    let mut dmax_on2 = 0.0;
    let du1 = (u1 - u0) / (su1 - 1) as f64;
    let dv1 = (v1 - v0) / (sv1 - 1) as f64;
    let mut u = u0;
    for i in 0..su1 {
        let mut v = v0;
        for j in 0..sv1 {
            let p = eval::value(s1, u, v)?;
            let idx = ipd.index(i, j);
            ipd.p1[idx] = p;
            box1.add_pnt(&p);
            if i > 0 && j > 0 {
                let q = ipd.p1[ipd.index(i - 1, j - 1)];
                let d = (q.x() - p.x()).abs() + (q.y() - p.y()).abs() + (q.z() - p.z()).abs();
                if d > dmax_on1 {
                    dmax_on1 = d;
                }
            }
            v += dv1;
        }
        u += du1;
    }
    box1.enlarge(1.0e-8);

    u0 = s2.first_u_parameter();
    u1 = s2.last_u_parameter();
    v0 = s2.first_v_parameter();
    v1 = s2.last_v_parameter();
    let du2 = (u1 - u0) / (su2 - 1) as f64;
    let dv2 = (v1 - v0) / (sv2 - 1) as f64;
    let mut u = u0;
    for i in 0..su2 {
        let mut v = v0;
        for j in 0..sv2 {
            let p = eval::value(s2, u, v)?;
            let idx = ipd.index(i, j);
            ipd.p2[idx] = p;
            box2.add_pnt(&p);
            if i > 0 && j > 0 {
                let q = ipd.p2[ipd.index(i - 1, j - 1)];
                let d = (q.x() - p.x()).abs() + (q.y() - p.y()).abs() + (q.z() - p.z()).abs();
                if d > dmax_on2 {
                    dmax_on2 = d;
                }
            }
            v += dv2;
        }
        u += du2;
    }
    box2.enlarge(1.0e-8);

    if box1.is_out(&box2) {
        return Ok(());
    }
    let void = |_| Error::Construction("Bnd_Box is void");
    let (mut x10, mut y10, mut z10, mut x11, mut y11, mut z11) = box1.get().map_err(void)?;
    let (mut x20, mut y20, mut z20, mut x21, mut y21, mut z21) = box2.get().map_err(void)?;
    let mut x0 = if x10 > x20 { x10 } else { x20 };
    let mut y0 = if y10 > y20 { y10 } else { y20 };
    let mut z0 = if z10 > z20 { z10 } else { z20 };
    let mut x1 = if x11 < x21 { x11 } else { x21 };
    let mut y1 = if y11 < y21 { y11 } else { y21 };
    let mut z1 = if z11 < z21 { z11 } else { z21 };
    if dmax_on2 > dmax_on1 {
        dmax_on1 = dmax_on2;
    }
    dmax_on1 += dmax_on1;
    x0 -= dmax_on1;
    y0 -= dmax_on1;
    z0 -= dmax_on1;
    x1 += dmax_on1;
    y1 += dmax_on1;
    z1 += dmax_on1;
    x10 -= dmax_on1;
    y10 -= dmax_on1;
    z10 -= dmax_on1;
    x11 += dmax_on1;
    y11 += dmax_on1;
    z11 += dmax_on1;
    x20 -= dmax_on1;
    y20 -= dmax_on1;
    z20 -= dmax_on1;
    x21 += dmax_on1;
    y21 += dmax_on1;
    z21 += dmax_on1;

    let nb_pg = BASE as f64;
    let mut dx = (x1 - x0) / nb_pg;
    let mut dy = (y1 - y0) / nb_pg;
    let mut dz = (z1 - z0) / nb_pg;
    let mut dmax = dx;
    if dy > dmax {
        dmax = dy;
    }
    if dz > dmax {
        dmax = dz;
    }
    if dx < dmax * 0.01 {
        dx = dmax * 0.01;
    }
    if dy < dmax * 0.01 {
        dy = dmax * 0.01;
    }
    if dz < dmax * 0.01 {
        dz = dmax * 0.01;
    }
    let dx2 = dx * 0.5;
    let dy2 = dy * 0.5;
    let dz2 = dz * 0.5;

    let mut m1 = T3Bits::new(BASE);
    let mut m2 = T3Bits::new(BASE);
    let cell = |p: &Pnt| -> i32 {
        let ix = real_to_int_x86((p.x() - x0 + dx2) / dx);
        if dans_grille(ix) {
            let iy = real_to_int_x86((p.y() - y0 + dy2) / dy);
            if dans_grille(iy) {
                let iz = real_to_int_x86((p.z() - z0 + dz2) / dz);
                if dans_grille(iz) {
                    return grille_integer(ix, iy, iz);
                }
            }
        }
        -1
    };
    for i in 0..su1 {
        for j in 0..sv1 {
            let idx = ipd.index(i, j);
            let p = ipd.p1[idx];
            // (char)CodeReject: the codes fit in 6 bits.
            ipd.p1ds2[idx] = code_reject(x20, y20, z20, x21, y21, z21, p.x(), p.y(), p.z());
            ipd.ip1[idx] = cell(&p);
        }
    }
    for i in 0..su2 {
        for j in 0..sv2 {
            let idx = ipd.index(i, j);
            let p = ipd.p2[idx];
            ipd.p2ds1[idx] = code_reject(x10, y10, z10, x11, y11, z11, p.x(), p.y(), p.z());
            ipd.ip2[idx] = cell(&p);
        }
    }
    for i in 0..su1 - 1 {
        for j in 0..sv1 - 1 {
            let (a, b, c, d) = (ipd.index(i, j), ipd.index(i + 1, j), ipd.index(i + 1, j + 1), ipd.index(i, j + 1));
            if !((ipd.p1ds2[a] & ipd.p1ds2[b]) != 0 || (ipd.p1ds2[a] & ipd.p1ds2[c]) != 0) {
                remplit(ipd.ip1[a], ipd.ip1[b], ipd.ip1[c], &mut m1);
            }
            if !((ipd.p1ds2[a] & ipd.p1ds2[d]) != 0 || (ipd.p1ds2[a] & ipd.p1ds2[c]) != 0) {
                remplit(ipd.ip1[a], ipd.ip1[d], ipd.ip1[c], &mut m1);
            }
        }
    }
    for i in 0..su2 - 1 {
        for j in 0..sv2 - 1 {
            let (a, b, c, d) = (ipd.index(i, j), ipd.index(i + 1, j), ipd.index(i + 1, j + 1), ipd.index(i, j + 1));
            if !((ipd.p2ds1[a] & ipd.p2ds1[b]) != 0 || (ipd.p2ds1[a] & ipd.p2ds1[c]) != 0) {
                remplit(ipd.ip2[a], ipd.ip2[b], ipd.ip2[c], &mut m2);
            }
            if !((ipd.p2ds1[a] & ipd.p2ds1[d]) != 0 || (ipd.p2ds1[a] & ipd.p2ds1[c]) != 0) {
                remplit(ipd.ip2[a], ipd.ip2[d], ipd.ip2[c], &mut m2);
            }
        }
    }

    let mut newind = 0;
    let mut indicepointtraite = 0;
    loop {
        indicepointtraite -= 1;
        let ok = m1.and(&mut m2, &mut newind);
        if !ok {
            break;
        }
        let (i, j, k) = integer_grille(newind);
        let mut nb = 0;
        let lim = 3;
        if dans_grille(i - 1)
            && dans_grille(j - 1)
            && dans_grille(k - 1)
            && dans_grille(i + 1)
            && dans_grille(j + 1)
            && dans_grille(k + 1)
        {
            let mut si = -1;
            while si <= 1 && nb < lim {
                let mut sj = -1;
                while sj <= 1 && nb < lim {
                    let mut sk = -1;
                    while sk <= 1 && nb < lim {
                        let lu = grille_integer(i + si, j + sj, k + sk);
                        if m1.val(lu) && m2.val(lu) {
                            nb += 1;
                        }
                        sk += 1;
                    }
                    sj += 1;
                }
                si += 1;
            }
            if nb >= lim {
                for si in -1..=1 {
                    for sj in -1..=1 {
                        for sk in -1..=1 {
                            if si != 0 || sj != 0 || sk != 0 {
                                m1.raz(grille_integer(i + si, j + sj, k + sk));
                            }
                        }
                    }
                }
            }
        }
        let p = Pnt::new(dx * i as f64 + x0, dy * j as f64 + y0, dz * k as f64 + z0);
        let mut nu1 = -1;
        let mut nu2 = -1;
        let mut nv1 = 0;
        let mut nv2 = 0;
        let mut nu = 0;
        while nu1 < 0 && nu < su1 {
            let mut nv = 0;
            while nu1 < 0 && nv < sv1 {
                let idx = ipd.index(nu, nv);
                if ipd.ip1[idx] == newind {
                    ipd.ip1[idx] = indicepointtraite;
                    nu1 = nu;
                    nv1 = nv;
                }
                nv += 1;
            }
            nu += 1;
        }
        if nu1 >= 0 {
            let mut nu = 0;
            while nu2 < 0 && nu < su2 {
                let mut nv = 0;
                while nu2 < 0 && nv < sv2 {
                    let idx = ipd.index(nu, nv);
                    if ipd.ip2[idx] == newind {
                        ipd.ip2[idx] = indicepointtraite;
                        nu2 = nu;
                        nv2 = nv;
                    }
                    nv += 1;
                }
                nu += 1;
            }
        }
        let mut pon2s = PntOn2S::new();
        if nu1 >= 0 && nu2 >= 0 {
            pon2s.set_value(
                &p,
                s1.first_u_parameter() + nu1 as f64 * du1,
                s1.first_v_parameter() + nv1 as f64 * dv1,
                s2.first_u_parameter() + nu2 as f64 * du2,
                s2.first_v_parameter() + nv2 as f64 * dv2,
            );
        } else {
            // No sample of the cell found: the means of the three nearest samples (u3, v3 are not reset between
            // the two searches, as in OCCT).
            let mut u3 = [0.0f64; 3];
            let mut v3 = [0.0f64; 3];
            let (u1_3, v1_3) = three_nearest(&ipd.p1, &ipd, su1, sv1, resu0, resv0, du1, dv1, &p, &mut u3, &mut v3);
            let (u2_3, v2_3) = three_nearest(&ipd.p2, &ipd, su2, sv2, u0, v0, du2, dv2, &p, &mut u3, &mut v3);
            pon2s.set_value(&p, u1_3, v1_3, u2_3, v2_3);
        }
        line_on_2s.add(&pon2s);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_codes_round_trip() {
        let t = grille_integer(5, 77, 127);
        assert_eq!(integer_grille(t), (5, 77, 127));
        let mut a = T3Bits::new(BASE);
        let mut b = T3Bits::new(BASE);
        a.add(t);
        b.add(t);
        a.add(31);
        b.add(4000);
        let mut ind = 0;
        assert!(a.and(&mut b, &mut ind));
        assert_eq!(ind, t);
        assert!(!a.val(t) && !b.val(t));
        assert!(!a.and(&mut b, &mut ind));
    }
}
