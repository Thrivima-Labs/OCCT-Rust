//! Port of `IntTools_WLineTool.{hxx,cxx}` (OCCT 8.0.2).

use occt_geom::{GeomAdaptorSurface, GeomSurface, HSurface};
use occt_geomint::geom_int::adjust_periodic;
use occt_geomint::LineConstructor;
use occt_gp::{gp, precision, Dir2d, Pnt2d, Vec2d};
use occt_intss::intpatch::line::{Line, LineTrans};
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::line_on_2s::LineOn2S;
use occt_intss::intsurf::pnt_on_2s::PntOn2S;
use occt_topo::brep::tool as bt;
use occt_topo::Face;

use crate::context::Context;
use crate::error::Result;
use crate::helpers::cmin;

fn make_wline(pts: Vec<PntOn2S>, tang: bool) -> WLine {
    let mut l = LineOn2S::new();
    for p in pts {
        l.add(&p);
    }
    WLine::new(l, tang, LineTrans::Undecided)
}

#[inline]
fn make_p2s(pt: occt_gp::Pnt, u1: f64, v1: f64, u2: f64, v2: f64) -> PntOn2S {
    PntOn2S { pt, u1, v1, u2, v2 }
}

/// Port of `IntTools_WLineTool`.
pub struct WLineTool;

impl WLineTool {
    /// Returns `true` if either endpoint of `wl[ifprm..=ilprm]` lies in a degenerated
    /// zone on `f1` or `f2` (`IntTools_WLineTool::NotUseSurfacesForApprox`).
    /// `ifprm` and `ilprm` are 1-based indices matching OCCT's `IntSurf_LineOn2S`.
    pub fn not_use_surfaces_for_approx(
        f1: &Face,
        f2: &Face,
        wl: &WLine,
        ifprm: i32,
        ilprm: i32,
    ) -> Result<bool> {
        let p_first = wl.point(ifprm);
        if is_point_in_degenerated_zone(p_first, f1, f2)? {
            return Ok(true);
        }
        let p_last = wl.point(ilprm);
        is_point_in_degenerated_zone(p_last, f1, f2)
    }

    /// Splits walking line `wl` at periodic seams / natural boundaries and adjusts
    /// endpoints (`IntTools_WLineTool::DecompositionOfWLine`).
    #[allow(clippy::too_many_arguments)]
    pub fn decomposition_of_wline(
        wl: &WLine,
        surface1: &GeomAdaptorSurface,
        surface2: &GeomAdaptorSurface,
        face1: &Face,
        face2: &Face,
        l_constructor: &LineConstructor,
        avoid_l_constructor: bool,
        the_tol: f64,
        new_lines: &mut Vec<Line>,
        ctx: &mut Context,
    ) -> Result<bool> {
        let nb_pnts = wl.nb_pnts();
        if nb_pnts == 0 {
            return Ok(false);
        }
        if !avoid_l_constructor && l_constructor.nb_parts()? == 0 {
            return Ok(false);
        }

        let a_tol = 0.5 * precision::confusion();
        let mut lines: Vec<(Vec<i32>, bool)> = Vec::new();
        let mut cur_list: Vec<i32> = Vec::new();
        let mut prev_on_bnd = false;

        // 1. Partition points into interior (false) and on-boundary (true) runs.
        for pit in 1..=nb_pnts {
            let mut cur_on_bnd = false;
            let pt = wl.point(pit);
            for i in 0..2 {
                let s = if i == 0 { surface1 } else { surface2 };
                let (umin, umax, vmin, vmax) = s.surface().unwrap().bounds();
                let (u, v) = if i == 0 {
                    pt.parameters_on_s1()
                } else {
                    pt.parameters_on_s2()
                };
                for j in 0..2 {
                    let is_per = if j == 0 {
                        s.is_u_periodic()
                    } else {
                        s.is_v_periodic()
                    };
                    if !is_per {
                        continue;
                    }
                    let (res, period, lo, hi, par) = if j == 0 {
                        (s.u_resolution(a_tol), s.u_period()?, umin, umax, u)
                    } else {
                        (s.v_resolution(a_tol), s.v_period()?, vmin, vmax, v)
                    };
                    let (_, adj, _) = adjust_periodic(par, lo, hi, period, precision::p_confusion());
                    if is_point_on_boundary(adj, lo, hi, res).is_some() {
                        cur_on_bnd = true;
                        break;
                    }
                }
                if cur_on_bnd {
                    break;
                }
            }
            if cur_on_bnd != prev_on_bnd {
                if !cur_list.is_empty() {
                    lines.push((std::mem::take(&mut cur_list), prev_on_bnd));
                }
                prev_on_bnd = cur_on_bnd;
            }
            cur_list.push(pit);
        }
        if !cur_list.is_empty() {
            lines.push((cur_list, prev_on_bnd));
        }

        let nb_lines = lines.len();
        if nb_lines <= 1 {
            return Ok(false);
        }

        // 2. Correct endpoints of interior runs.
        let mut seq_pnts: Vec<PntOn2S> = Vec::new();
        let mut line_ends: Vec<Vec<usize>> = vec![Vec::new(); nb_lines];

        for i in 0..nb_lines {
            if lines[i].1 {
                continue;
            }
            let list_idx = &lines[i].0;
            let mut fl_idx = Vec::new();
            for j in 0..2 {
                let nb_idx = if j == 0 {
                    if i == 0 {
                        continue;
                    }
                    i - 1
                } else {
                    if i + 1 >= nb_lines {
                        continue;
                    }
                    i + 1
                };
                if !lines[nb_idx].1 {
                    continue;
                }
                let neighbour = &lines[nb_idx].0;
                let idx = if j == 0 {
                    *neighbour.last().unwrap()
                } else {
                    neighbour[0]
                };
                let orig_pt = wl.point(idx);
                let mut new_p = *orig_pt;

                if list_idx.len() < 2 {
                    seq_pnts.push(new_p);
                    fl_idx.push(seq_pnts.len() - 1);
                    continue;
                }

                let i_first = list_idx[0];
                let i_last = *list_idx.last().unwrap();

                for surfit in 0..2 {
                    let s = if surfit == 0 { surface1 } else { surface2 };
                    let (umin, umax, vmin, vmax) = s.surface().unwrap().bounds();
                    let (u, v) = if surfit == 0 {
                        new_p.parameters_on_s1()
                    } else {
                        new_p.parameters_on_s2()
                    };

                    let mut nb_bnd = 0;
                    let mut near_bnd = false;
                    let mut is_u_bnd = false;
                    let mut is_first_bnd = false;

                    for parit in 0..2 {
                        let is_per = if parit == 0 {
                            s.is_u_periodic()
                        } else {
                            s.is_v_periodic()
                        };
                        let res = if parit == 0 {
                            s.u_resolution(a_tol)
                        } else {
                            s.v_resolution(a_tol)
                        };
                        let (lo, hi, par) = if parit == 0 {
                            (umin, umax, u)
                        } else {
                            (vmin, vmax, v)
                        };
                        if !is_per {
                            if let Some(first_flag) = is_point_on_boundary(par, lo, hi, res) {
                                is_u_bnd = parit == 0;
                                is_first_bnd = first_flag;
                                nb_bnd += 1;
                            }
                        } else {
                            let period = if parit == 0 {
                                s.u_period()?
                            } else {
                                s.v_period()?
                            };
                            let (_, adj, _) = adjust_periodic(par, lo, hi, period, precision::p_confusion());
                            if let Some(first_flag) = is_point_on_boundary(adj, lo, hi, res) {
                                is_u_bnd = parit == 0;
                                is_first_bnd = first_flag;
                                nb_bnd += 1;
                            } else {
                                let eps = cmin(res * 100.0, (hi - lo) * 0.1);
                                if is_point_on_boundary(adj, lo, hi, eps).is_some() {
                                    near_bnd = true;
                                }
                            }
                        }
                    }

                    let mut compute_end = false;
                    if nb_bnd == 2 {
                        compute_end = true;
                    } else if nb_bnd == 1 {
                        let is_per = if is_u_bnd {
                            s.is_u_periodic()
                        } else {
                            s.is_v_periodic()
                        };
                        if is_per {
                            let (lo, hi, period, par) = if is_u_bnd {
                                (umin, umax, s.u_period()?, u)
                            } else {
                                (vmin, vmax, s.v_period()?, v)
                            };
                            let (_, adj, offset) = adjust_periodic(par, lo, hi, period, precision::p_confusion());
                            let dist = if is_first_bnd {
                                (adj - lo).abs()
                            } else {
                                (adj - hi).abs()
                            };
                            let another_par = if is_first_bnd {
                                hi - dist
                            } else {
                                lo + dist
                            } + offset;
                            let nb_pt_idx = if j == 0 { i_first } else { i_last };
                            let nb_pt = wl.point(nb_pt_idx);
                            let (nu1, nv1) = if surfit == 0 {
                                nb_pt.parameters_on_s1()
                            } else {
                                nb_pt.parameters_on_s2()
                            };
                            let dist1 = if is_u_bnd {
                                (nu1 - u).abs()
                            } else {
                                (nv1 - v).abs()
                            };
                            let dist2 = if is_u_bnd {
                                (nu1 - another_par).abs()
                            } else {
                                (nv1 - another_par).abs()
                            };
                            compute_end = true;
                            let mut check_a1 = false;
                            let mut check_a2 = false;
                            let mut new_vec = Vec2d::default();
                            let new_u = if is_u_bnd { another_par } else { u };
                            let new_v = if is_u_bnd { v } else { another_par };

                            if (dist1 - dist2) > precision::p_confusion() && dist2 < period / 4.0 {
                                check_a1 = true;
                                new_vec = Vec2d::from_points(&Pnt2d::new(nu1, nv1), &Pnt2d::new(new_u, new_v));
                                if new_vec.square_magnitude() < gp::resolution() {
                                    if surfit == 0 {
                                        new_p.u1 = new_u; new_p.v1 = new_v;
                                    } else {
                                        new_p.u2 = new_u; new_p.v2 = new_v;
                                    }
                                    check_a1 = false;
                                }
                            } else if dist1 < period / 4.0 {
                                check_a2 = true;
                                new_vec = Vec2d::from_points(&Pnt2d::new(nu1, nv1), &Pnt2d::new(u, v));
                                if new_vec.square_magnitude() < gp::resolution() {
                                    check_a2 = false;
                                }
                            }

                            if check_a1 || check_a2 {
                                let mut other_idx = nb_pt_idx;
                                while other_idx <= i_last && other_idx >= i_first {
                                    other_idx = if j == 0 {
                                        other_idx + 1
                                    } else {
                                        other_idx - 1
                                    };
                                    if other_idx < 1 || other_idx > nb_pnts {
                                        break;
                                    }
                                    let prev_nb = wl.point(other_idx);
                                    let (nu2, nv2) = if surfit == 0 {
                                        prev_nb.parameters_on_s1()
                                    } else {
                                        prev_nb.parameters_on_s2()
                                    };
                                    let vec_old = Vec2d::from_points(
                                        &Pnt2d::new(nu2, nv2),
                                        &Pnt2d::new(nu1, nv1),
                                    );
                                    if vec_old.square_magnitude() <= gp::resolution() {
                                        continue;
                                    }
                                    let ang = new_vec.angle(&vec_old)?;
                                    if ang.abs() < std::f64::consts::FRAC_PI_4
                                        && new_vec.dot(&vec_old) > 0.0
                                    {
                                        if check_a1 {
                                            let mut tmp = new_p;
                                            if surfit == 0 {
                                                tmp.u1 = new_u; tmp.v1 = new_v;
                                            } else {
                                                tmp.u2 = new_u; tmp.v2 = new_v;
                                            }
                                            let (u1, v1, u2, v2) = tmp.parameters();
                                            let p1 = surface1.value(u1, v1)?;
                                            let p2 = surface2.value(u2, v2)?;
                                            let p0 = orig_pt.value();
                                            if p0.is_equal(&p1, a_tol)
                                                && p0.is_equal(&p2, a_tol)
                                                && p1.is_equal(&p2, a_tol)
                                            {
                                                compute_end = false;
                                                if surfit == 0 {
                                                    new_p.u1 = new_u; new_p.v1 = new_v;
                                                } else {
                                                    new_p.u2 = new_u; new_p.v2 = new_v;
                                                }
                                            }
                                        }
                                        if check_a2 {
                                            compute_end = false;
                                        }
                                    }
                                    break;
                                }
                            }
                        }
                    } else if near_bnd {
                        compute_end = true;
                    }

                    if compute_end {
                        let mut new_pt2d = Pnt2d::default();
                        let mut found = false;
                        if near_bnd {
                            let (u1, v1, u2, v2) = new_p.parameters();
                            new_pt2d = if surfit == 0 {
                                Pnt2d::new(u1, v1)
                            } else {
                                Pnt2d::new(u2, v2)
                            };
                            let nb_idx1 = if j == 0 { i_first } else { i_last };
                            let nb_pt = wl.point(nb_idx1);
                            let (nu1, nv1) = if surfit == 0 {
                                nb_pt.parameters_on_s1()
                            } else {
                                nb_pt.parameters_on_s2()
                            };
                            let ap1 = Pnt2d::new(nu1, nv1);
                            if s.is_u_periodic() || s.is_v_periodic() {
                                let ap2 = adjust_by_neighbour(&ap1, &new_pt2d, s)?;
                                if ap2.x() < umin
                                    || ap2.x() > umax
                                    || ap2.y() < vmin
                                    || ap2.y() > vmax
                                {
                                    if let Some(p) = find_point(&ap1, &ap2, umin, umax, vmin, vmax)
                                    {
                                        new_pt2d = p;
                                        found = true;
                                    }
                                } else {
                                    new_pt2d = ap2;
                                    if surfit == 0 {
                                        new_p.u1 = new_pt2d.x(); new_p.v1 = new_pt2d.y();
                                    } else {
                                        new_p.u2 = new_pt2d.x(); new_p.v2 = new_pt2d.y();
                                    }
                                }
                            }
                        } else {
                            let nb_idx1 = if j == 0 { i_first } else { i_last };
                            let nb_pt = wl.point(nb_idx1);
                            let (nu1, nv1) = if surfit == 0 {
                                nb_pt.parameters_on_s1()
                            } else {
                                nb_pt.parameters_on_s2()
                            };
                            let ap1 = Pnt2d::new(nu1, nv1);
                            let mut ap2 = ap1;
                            let mut nb_idx2 = nb_idx1;
                            while nb_idx2 <= i_last && nb_idx2 >= i_first {
                                nb_idx2 = if j == 0 { nb_idx2 + 1 } else { nb_idx2 - 1 };
                                if nb_idx2 < 1 || nb_idx2 > nb_pnts {
                                    break;
                                }
                                let prev_nb = wl.point(nb_idx2);
                                let (nu2, nv2) = if surfit == 0 {
                                    prev_nb.parameters_on_s1()
                                } else {
                                    prev_nb.parameters_on_s2()
                                };
                                ap2 = Pnt2d::new(nu2, nv2);
                                if ap1.square_distance(&ap2) > gp::resolution() {
                                    break;
                                }
                            }
                            if let Some(p) = find_point(&ap2, &ap1, umin, umax, vmin, vmax) {
                                new_pt2d = p;
                                found = true;
                            }
                        }

                        if found {
                            let other_face = if surfit == 0 { face2 } else { face1 };
                            let other_surf = if surfit == 0 { surface2 } else { surface1 };
                            let p3d = s.value(new_pt2d.x(), new_pt2d.y())?;
                            if let Some((fu, fv, dist)) =
                                ctx.project_point_on_face_surf_pub(&p3d, other_face)?
                            {
                                if dist < the_tol {
                                    let ne_idx = if j == 0 { i_first } else { i_last };
                                    let ne_pt = wl.point(ne_idx);
                                    let (nun, nvn) = if surfit == 0 {
                                        ne_pt.parameters_on_s2()
                                    } else {
                                        ne_pt.parameters_on_s1()
                                    };
                                    let adj = adjust_by_neighbour(
                                        &Pnt2d::new(nun, nvn),
                                        &Pnt2d::new(fu, fv),
                                        other_surf,
                                    )?;
                                    let (found_u, found_v) = (adj.x(), adj.y());
                                    if surfit == 0 {
                                        new_p = make_p2s(
                                            p3d,
                                            new_pt2d.x(),
                                            new_pt2d.y(),
                                            found_u,
                                            found_v,
                                        );
                                    } else {
                                        new_p = make_p2s(
                                            p3d,
                                            found_u,
                                            found_v,
                                            new_pt2d.x(),
                                            new_pt2d.y(),
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
                seq_pnts.push(new_p);
                fl_idx.push(seq_pnts.len() - 1);
            }
            line_ends[i] = fl_idx;
        }

        // 3. Emit decomposed WLines.
        let nb_iter = if avoid_l_constructor {
            1
        } else {
            l_constructor.nb_parts()?
        };
        for j in 0..nb_iter {
            let (ifprm, ilprm) = if avoid_l_constructor {
                (1, nb_pnts)
            } else {
                let (fp, lp) = l_constructor.part(j + 1)?;
                (fp as i32, lp as i32)
            };

            let mut line_pts: Vec<PntOn2S> = Vec::new();
            for i in 0..nb_lines {
                if lines[i].1 {
                    continue;
                }
                let list_idx = &lines[i].0;
                let fl = &line_ends[i];
                let has_first = fl.len() == 2 || (!fl.is_empty() && i != 0);
                let has_last = fl.len() == 2 || (!fl.is_empty() && i + 1 != nb_lines);

                let i_first = list_idx[0];
                let i_last = *list_idx.last().unwrap();
                let first_in = ifprm >= i_first && ifprm <= i_last;
                let last_in = ilprm >= i_first && ilprm <= i_last;

                if !first_in && !last_in {
                    if ifprm < i_first && ilprm > i_last {
                        if has_first {
                            line_pts.push(seq_pnts[fl[0]]);
                        }
                        for &pit in list_idx {
                            line_pts.push(*wl.point(pit));
                        }
                        if has_last {
                            line_pts.push(seq_pnts[*fl.last().unwrap()]);
                        }
                        let end_of_line = if i + 1 < nb_lines {
                            !(lines[i + 1].1 && lines[i + 1].0.is_empty())
                        } else {
                            true
                        };
                        if end_of_line {
                            if line_pts.len() > 1 {
                                new_lines.push(Line::W(make_wline(
                                    std::mem::take(&mut line_pts),
                                    false,
                                )));
                            } else {
                                line_pts.clear();
                            }
                        }
                    }
                    continue;
                }

                if first_in && last_in {
                    for &pit in list_idx {
                        if pit >= ifprm && pit <= ilprm {
                            line_pts.push(*wl.point(pit));
                        }
                    }
                } else {
                    if first_in {
                        for &pit in list_idx {
                            if pit >= ifprm {
                                line_pts.push(*wl.point(pit));
                            }
                        }
                        if has_last {
                            line_pts.push(seq_pnts[*fl.last().unwrap()]);
                        }
                        let end_of_line = if i + 1 < nb_lines {
                            !(lines[i + 1].1 && lines[i + 1].0.is_empty())
                        } else {
                            true
                        };
                        if end_of_line {
                            if line_pts.len() > 1 {
                                new_lines.push(Line::W(make_wline(
                                    std::mem::take(&mut line_pts),
                                    false,
                                )));
                            } else {
                                line_pts.clear();
                            }
                        }
                    }
                    if last_in {
                        if has_first {
                            line_pts.push(seq_pnts[fl[0]]);
                        }
                        for &pit in list_idx {
                            if pit <= ilprm {
                                line_pts.push(*wl.point(pit));
                            }
                        }
                    }
                }
            }
            if line_pts.len() > 1 {
                new_lines.push(Line::W(make_wline(line_pts, false)));
            }
        }
        Ok(true)
    }
}

fn is_degenerated_zone(p2d: &Pnt2d, s: &HSurface, i_dir: i32) -> Result<bool> {
    let (us1, us2, vs1, vs2) = s.bounds();
    let (xm, ym) = (p2d.x(), p2d.y());
    let pm = s.d0(xm, ym)?;
    const DX: f64 = 1.0e-5;
    const DY: f64 = 1.0e-5;
    const DD: f64 = 1.0e-12;
    if i_dir == 1 {
        let yb = (ym - DY).max(vs1);
        let ye = (ym + DY).min(vs2);
        let pb = s.d0(xm, yb)?;
        let pe = s.d0(xm, ye)?;
        Ok(pm.distance(&pb) < DD && pm.distance(&pe) < DD)
    } else if i_dir == 2 {
        let xb = (xm - DX).max(us1);
        let xe = (xm + DX).min(us2);
        let pb = s.d0(xb, ym)?;
        let pe = s.d0(xe, ym)?;
        Ok(pm.distance(&pb) < DD && pm.distance(&pe) < DD)
    } else {
        Ok(false)
    }
}

fn is_point_in_degenerated_zone(p2s: &PntOn2S, f1: &Face, f2: &Face) -> Result<bool> {
    let s1 = bt::surface_transformed(f1)?
        .ok_or(crate::error::Error::NoSuchObject("WLineTool: null S1"))?;
    let (us11, us12, vs11, vs12) = s1.bounds();
    let gas1 = GeomAdaptorSurface::new(&s1)?;

    let s2 = bt::surface_transformed(f2)?
        .ok_or(crate::error::Error::NoSuchObject("WLineTool: null S2"))?;
    // Faithful OCCT quirk (IntTools_WLineTool.cxx:143): queries aS1->Bounds() for S2.
    let (us21, us22, vs21, vs22) = s1.bounds();
    let gas2 = GeomAdaptorSurface::new(&s2)?;

    let (u1, v1, u2, v2) = p2s.parameters();
    const DELTA: f64 = 1.0e-7;

    let d = gas1.u_resolution(DELTA);
    let p1 = Pnt2d::new(u1, v1);
    if ((u1 - us11).abs() < d || (u1 - us12).abs() < d) && is_degenerated_zone(&p1, &s1, 1)? {
        return Ok(true);
    }
    let _ = gas1.v_resolution(DELTA);
    if ((v1 - vs11).abs() < DELTA || (v1 - vs12).abs() < DELTA) && is_degenerated_zone(&p1, &s1, 2)?
    {
        return Ok(true);
    }

    let _ = gas2.u_resolution(DELTA);
    let p2 = Pnt2d::new(u2, v2);
    if ((u2 - us21).abs() < DELTA || (u2 - us22).abs() < DELTA) && is_degenerated_zone(&p2, &s2, 1)?
    {
        return Ok(true);
    }
    let _ = gas2.v_resolution(DELTA);
    if ((v2 - vs21).abs() < DELTA || (v2 - vs22).abs() < DELTA) && is_degenerated_zone(&p2, &s2, 2)?
    {
        return Ok(true);
    }
    // Faithful OCCT quirk (IntTools_WLineTool.cxx:222): returns `!bFlag` (= true) when no
    // degenerated zone triggered an early return.
    Ok(true)
}

fn is_point_on_boundary(par: f64, lo: f64, hi: f64, res: f64) -> Option<bool> {
    if (par - lo).abs() < res {
        Some(true)
    } else if (par - hi).abs() < res {
        Some(false)
    } else {
        None
    }
}

fn adjust_by_neighbour(
    nb: &Pnt2d,
    orig: &Pnt2d,
    s: &GeomAdaptorSurface,
) -> Result<Pnt2d> {
    let mut ap2 = *orig;
    if s.is_u_periodic() {
        let period = s.u_period()?;
        let mut p_test = ap2;
        let mut sq_min = 1.0e100;
        for pit in -1..=1 {
            p_test.set_x(orig.x() + period * (pit as f64));
            let dd = nb.square_distance(&p_test);
            if dd < sq_min {
                ap2 = p_test;
                sq_min = dd;
            }
        }
    }
    if s.is_v_periodic() {
        let period = s.v_period()?;
        let mut p_test = ap2;
        let mut sq_min = 1.0e100;
        for pit in -1..=1 {
            p_test.set_y(orig.y() + period * (pit as f64));
            let dd = nb.square_distance(&p_test);
            if dd < sq_min {
                ap2 = p_test;
                sq_min = dd;
            }
        }
    }
    Ok(ap2)
}

fn refine_vector(v: &mut Vec2d) {
    let eps = f64::EPSILON;
    let r1 = 1.0 - eps;
    let r2 = 1.0 + eps;
    let mut c = [v.x(), v.y()];
    for k in 0..2 {
        let m = (k + 1) % 2;
        let num = c[k].abs();
        if num > r1 && num < r2 {
            c[k] = if c[k] < 0.0 { -1.0 } else { 1.0 };
            c[m] = 0.0;
            break;
        }
    }
    v.set_coord(c[0], c[1]);
}

fn find_point(
    first_pt: &Pnt2d,
    last_pt: &Pnt2d,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
) -> Option<Pnt2d> {
    let a_vec = Vec2d::from_points(first_pt, last_pt);
    for i in 0..4 {
        let (other_vec, other_normal, mut proj_pt) = if i % 2 == 0 {
            let mut p = *last_pt;
            p.set_x(if i < 2 { umin } else { umax });
            (Vec2d::new(0.0, 1.0), Vec2d::new(1.0, 0.0), p)
        } else {
            let mut p = *last_pt;
            p.set_y(if i < 2 { vmin } else { vmax });
            (Vec2d::new(1.0, 0.0), Vec2d::new(0.0, 1.0), p)
        };
        let _ = &mut proj_pt;
        let Ok(d_norm) = Dir2d::from_vec(&a_vec) else {
            continue;
        };
        let mut norm_vec = Vec2d::from_dir(&d_norm);
        refine_vector(&mut norm_vec);
        let dot1 = norm_vec.dot(&other_normal);
        if dot1.abs() < precision::angular() {
            continue;
        }
        let (dist, is_out) = if i % 2 == 0 {
            if i < 2 {
                ((last_pt.x() - umin).abs(), last_pt.x() < umin)
            } else {
                ((last_pt.x() - umax).abs(), last_pt.x() > umax)
            }
        } else if i < 2 {
            ((last_pt.y() - vmin).abs(), last_pt.y() < vmin)
        } else {
            ((last_pt.y() - vmax).abs(), last_pt.y() > vmax)
        };
        let mut offset = dist * other_vec.dot(&norm_vec) / dot1;
        for j in 0..2 {
            if j == 1 {
                offset = -offset;
            }
            let cur_pt = Pnt2d::new(
                proj_pt.x() + other_vec.x() * offset,
                proj_pt.y() + other_vec.y() * offset,
            );
            let mut cur_vec = Vec2d::from_points(last_pt, &cur_pt);
            if is_out {
                cur_vec.reverse();
            }
            let dot_x = a_vec.dot(&cur_vec);
            let Ok(ang_x) = a_vec.angle(&cur_vec) else {
                continue;
            };
            if dot_x > 0.0 && ang_x.abs() < precision::p_confusion() {
                if i % 2 == 0 {
                    if cur_pt.y() >= vmin && cur_pt.y() <= vmax {
                        return Some(cur_pt);
                    }
                } else if cur_pt.x() >= umin && cur_pt.x() <= umax {
                    return Some(cur_pt);
                }
            }
        }
    }
    None
}
