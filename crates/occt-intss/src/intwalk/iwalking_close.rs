//! IntWalk_IWalking_4.gxx: ComputeCloseLine (the lines started from the interior points; a line that cannot close
//! is opened and walked the other way).

use super::{chk, loop_direction_2d, uv2, IWFunction, IWLine, IWalking, StatusDeflection, MAX_DIVISION};
use crate::intsurf::interior_point::{tool as loop_tool, InteriorPoint};
use crate::intsurf::path_point::PathPoint;
use crate::intsurf::PntOn2S;
use crate::Result;
use occt_gp::{gp, precision};
use occt_math::{FunctionSetRoot, Matrix, Vector};

impl IWalking {
    fn remove_first(seq: &mut Vec<i32>, v: i32) {
        if let Some(p) = seq.iter().position(|&x| x == v) {
            seq.remove(p);
        }
    }

    pub(super) fn compute_close_line<'a, F: IWFunction<'a>>(
        &mut self,
        umult: &[f64],
        vmult: &[f64],
        pnts1: &[PathPoint],
        pnts2: &[InteriorPoint],
        func: &mut F,
        rajout: &mut bool,
    ) -> Result<()> {
        use StatusDeflection as S;
        let mut n: i32 = 0;
        let mut save_n: i32 = 0;
        let mut born_inf = uv2(self.um, self.vm);
        let mut born_sup = uv2(self.umx, self.vmx);
        let mut uvap = Vector::new(1, 2);
        let mut pas_c;
        let mut pas_sav;
        let mut arrive;
        let mut cadre;
        let mut arret_ajout = false;
        let mut psol = PntOn2S::new();
        let mut tgtbeg;
        let mut tgtend;
        let mut step_sign;
        let mut a_status = S::OK;
        let mut status_precedent;
        let mut nb_division = 0;
        let mut ipass = 0i32;
        let tol1 = self.tolerance[1];
        let tol2 = self.tolerance[2];

        let mut rsnld = FunctionSetRoot::with_tolerance(&*func, &self.tolerance, 100);
        let nb_loop = pnts2.len();

        // Check borders for degeneracy.
        let mut d = Matrix::new(1, 1, 1, 2);
        let a_nb_sample_pnt = 10;
        let mut is_left_degenerated_border = [true, true];
        let mut is_right_degenerated_border = [true, true];
        let mut a_step = Vector::new(1, 2);
        for k in 1..=2 {
            a_step[k] = (born_sup[k] - born_inf[k]) / (a_nb_sample_pnt - 1) as f64;
        }
        for a_border_idx in 1..=2i32 {
            let a_change_idx = if a_border_idx == 2 { 1 } else { 2 };
            let mut uv = Vector::new(1, 2);
            uv[a_border_idx] = born_inf[a_border_idx];
            for a_param_idx in 0..a_nb_sample_pnt {
                let a_param = born_inf[a_change_idx] + a_param_idx as f64 * a_step[a_change_idx];
                uv[a_change_idx] = a_param;
                func.derivatives(&uv, &mut d);
                chk(func)?;
                if d[(1, a_change_idx)].abs() > precision::confusion() {
                    is_left_degenerated_border[(a_border_idx - 1) as usize] = false;
                    break;
                }
            }
            uv[a_border_idx] = born_sup[a_border_idx];
            for a_param_idx in 0..a_nb_sample_pnt {
                let a_param = born_inf[a_change_idx] + a_param_idx as f64 * a_step[a_change_idx];
                uv[a_change_idx] = a_param;
                func.derivatives(&uv, &mut d);
                chk(func)?;
                if d[(1, a_change_idx)].abs() > precision::confusion() {
                    is_right_degenerated_border[(a_border_idx - 1) as usize] = false;
                    break;
                }
            }
        }

        let mut a_func_for_duplicate = func.duplicate();

        for ii in 1..=nb_loop {
            let i = ii as i32;
            if self.wd2[ii].etat <= 12 {
                continue;
            }
            let loop_pnt = &pnts2[ii - 1];
            // previousPoint.SetValue(P, reversed, U, V) keeps the parameters on the other surface.
            let mut prev = self.previous_point;
            prev.set_value_on(&loop_tool::value_3d(loop_pnt), self.reversed, self.wd2[ii].ustart, self.wd2[ii].vstart);
            self.previous_point = prev;

            if self.is_point_on_line_3d(&prev, &born_inf, &born_sup, &mut rsnld, &mut a_func_for_duplicate)? {
                self.wd2[ii].etat = -self.wd2[ii].etat;
                continue;
            }

            self.previousd3d = loop_tool::direction_3d(loop_pnt);
            self.previousd2d = loop_direction_2d(loop_pnt)?;

            let mut current_line = IWLine::new();
            current_line.add_point(&self.previous_point);
            current_line.set_tangent_vector(&self.previousd3d, 1);
            tgtbeg = false;
            tgtend = false;
            uvap[1] = self.wd2[ii].ustart;
            uvap[2] = self.wd2[ii].vstart;
            step_sign = 1;

            let d2dx = self.previousd2d.x().abs();
            let d2dy = self.previousd2d.y().abs();
            if d2dx < tol1 {
                pas_c = self.pas * (self.vmx - self.vm) / d2dy;
            } else if d2dy < tol2 {
                pas_c = self.pas * (self.umx - self.um) / d2dx;
            } else {
                pas_c = self.pas * super::smin((self.umx - self.um) / d2dx, (self.vmx - self.vm) / d2dy);
            }
            pas_sav = pas_c;

            arrive = false;
            arret_ajout = false;
            nb_division = 0;
            status_precedent = S::OK;
            let mut a_nb_iter = 10;
            let mut a_nb_bad_root_iter = 0;
            while !arrive {
                cadre = self.cadrage(&mut born_inf, &mut born_sup, &mut uvap, &mut pas_c, step_sign);
                rsnld.perform_bounded(func, &uvap, &born_inf, &born_sup, false);
                chk(func)?;
                let mut is_on_degenerated_border = false;
                if cadre {
                    born_inf = uv2(self.um, self.vm);
                    born_sup = uv2(self.umx, self.vmx);
                }
                if rsnld.is_done() {
                    if func.root().abs() > func.tolerance() {
                        pas_c /= 2.0;
                        let pas_cu = (pas_c * self.previousd2d.x()).abs();
                        let pas_cv = (pas_c * self.previousd2d.y()).abs();
                        a_nb_bad_root_iter += 1;
                        if (pas_cu <= tol1 && pas_cv <= tol2) || a_nb_bad_root_iter > MAX_DIVISION {
                            if current_line.nb_points() == 1 {
                                self.remove_two_end_points(i);
                                break;
                            }
                            if self.wd2[ii].etat > 12 {
                                self.wd2[ii].etat = 12;
                                arret_ajout = false;
                                self.open_line(0, &psol, pnts1, func, &mut current_line)?;
                                step_sign = -1;
                                status_precedent = S::OK;
                                arrive = false;
                                pas_c = pas_sav;
                                a_nb_bad_root_iter = 0;
                                *rajout = true;
                                let k = -(self.lines.len() as i32) - 1;
                                self.seq_alone.push(k);
                                self.seq_ajout.push(k);
                            } else {
                                arrive = true;
                                current_line.add_status_last(false);
                                *rajout = true;
                                let k = self.lines.len() as i32 + 1;
                                self.seq_alone.push(k);
                                self.seq_ajout.push(k);
                                tgtend = true;
                            }
                        }
                    } else {
                        a_nb_bad_root_iter = 0;
                        uvap = rsnld.root()?.clone();

                        if current_line.nb_points() > 2 {
                            for a_coord_idx in 1..=2i32 {
                                let ci = (a_coord_idx - 1) as usize;
                                if (is_left_degenerated_border[ci]
                                    && (uvap[a_coord_idx] - born_inf[a_coord_idx]).abs() < precision::p_confusion())
                                    || (is_right_degenerated_border[ci]
                                        && (uvap[a_coord_idx] - born_sup[a_coord_idx]).abs() < precision::p_confusion())
                                {
                                    let nbp = current_line.nb_points();
                                    let (p0, p1) = self.uv_of(current_line.value(nbp - 1));
                                    let uvprev = [p0, p1];
                                    let (q0, q1) = self.uv_of(current_line.value(nbp));
                                    let uvc = [q0, q1];
                                    let mut a_scale_coeff = 0.0;
                                    if a_status != S::PasTropGrand {
                                        if (uvc[ci] - uvprev[ci]).abs() > gp::resolution() {
                                            a_scale_coeff = ((uvap[a_coord_idx] - uvc[ci]) / (uvc[ci] - uvprev[ci])).abs();
                                        }
                                        let a_fix_idx: i32 = if a_coord_idx == 1 { 2 } else { 1 };
                                        let fi = (a_fix_idx - 1) as usize;
                                        uvap[a_fix_idx] = uvc[fi] + (uvc[fi] - uvprev[fi]) * a_scale_coeff;
                                        is_on_degenerated_border = true;
                                    }
                                }
                            }
                        }

                        arrive = self.test_arret_passage_close(umult, vmult, &uvap, i, &mut ipass);
                        if arrive {
                            psol = *current_line.value(1);
                            (uvap[1], uvap[2]) = self.uv_of(&psol);
                            cadre = false;
                        } else {
                            if *rajout {
                                arret_ajout = self.test_arret_ajout(func, &mut uvap, &mut n, &mut psol)?;
                                save_n = n;
                                if arret_ajout {
                                    if n > 0 {
                                        tgtend = self.line_at(n)?.is_tangent_at_end();
                                        n = -n;
                                    } else {
                                        tgtend = self.line_at(-n)?.is_tangent_at_begining();
                                    }
                                    arrive = self.wd2[ii].etat == 12;
                                }
                            }
                            if !arret_ajout && cadre {
                                if current_line.nb_points() == 1 {
                                    self.remove_two_end_points(i);
                                    break;
                                }
                                self.test_arret_cadre(umult, vmult, &mut current_line, func, &mut uvap, &mut n)?;
                                save_n = n;
                                if n <= 0 {
                                    self.make_walking_point(2, uvap[1], uvap[2], func, &mut psol)?;
                                    tgtend = func.is_tangent()?;
                                    if is_on_degenerated_border {
                                        tgtend = true;
                                    }
                                    n = -n;
                                }
                                arrive = self.wd2[ii].etat == 12;
                            }
                        }
                        a_status = self.test_deflection(
                            func,
                            arrive,
                            &uvap,
                            status_precedent,
                            &mut nb_division,
                            &mut pas_c,
                            step_sign,
                        )?;
                        if is_on_degenerated_border && tgtend {
                            a_status = S::ArretSurPoint;
                        }
                        status_precedent = a_status;
                        if a_status == S::PasTropGrand {
                            arrive = false;
                            arret_ajout = false;
                            tgtend = false;
                            (uvap[1], uvap[2]) = self.uv_prev();
                        } else if arret_ajout || cadre {
                            if arrive {
                                current_line.add_status_last(false);
                                current_line.add_point(&psol);
                                if self.is_valid_end_point(i, save_n) {
                                    Self::remove_first(&mut self.seq_alone, save_n);
                                    if current_line.nb_points() <= 3 {
                                        Self::remove_first(&mut self.seq_ajout, save_n);
                                    }
                                } else {
                                    if self.seq_alone.last() == Some(&(-(self.lines.len() as i32) - 1)) {
                                        self.seq_alone.pop();
                                        self.seq_ajout.pop();
                                    }
                                    self.remove_two_end_points(i);
                                    arrive = false;
                                    break;
                                }
                                if cadre && n == 0 {
                                    *rajout = true;
                                    self.seq_ajout.push(self.lines.len() as i32 + 1);
                                }
                            } else {
                                self.wd2[ii].etat = 12;
                                tgtbeg = tgtend;
                                tgtend = false;
                                arret_ajout = false;
                                step_sign = -1;
                                status_precedent = S::OK;
                                pas_c = pas_sav;
                                if arrive || *rajout || (!arret_ajout && cadre && save_n <= 0) {
                                    if a_status == S::ArretSurPointPrecedent {
                                        current_line.add_point(&psol);
                                        self.open_line(0, &psol, pnts1, func, &mut current_line)?;
                                    } else {
                                        let k = -(self.lines.len() as i32) - 1;
                                        self.open_line(k, &psol, pnts1, func, &mut current_line)?;
                                    }
                                }
                                if self.is_valid_end_point(i, save_n) {
                                    Self::remove_first(&mut self.seq_alone, save_n);
                                    if current_line.nb_points() <= 2 {
                                        Self::remove_first(&mut self.seq_ajout, save_n);
                                    }
                                } else {
                                    self.remove_two_end_points(i);
                                    break;
                                }
                                if cadre && n == 0 {
                                    *rajout = true;
                                    self.seq_ajout.push(-(self.lines.len() as i32) - 1);
                                }
                            }
                        } else if a_status == S::ArretSurPointPrecedent {
                            if current_line.nb_points() == 1 {
                                arrive = false;
                                self.remove_two_end_points(i);
                                break;
                            }
                            if self.wd2[ii].etat > 12 {
                                self.wd2[ii].etat = 12;
                                arret_ajout = false;
                                self.open_line(0, &psol, pnts1, func, &mut current_line)?;
                                step_sign = -1;
                                status_precedent = S::OK;
                                arrive = false;
                                pas_c = pas_sav;
                                a_nb_bad_root_iter = 0;
                                *rajout = true;
                                let k = -(self.lines.len() as i32) - 1;
                                self.seq_alone.push(k);
                                self.seq_ajout.push(k);
                            } else {
                                arrive = true;
                                current_line.add_status_last(false);
                                *rajout = true;
                                let k = self.lines.len() as i32 + 1;
                                self.seq_alone.push(k);
                                self.seq_ajout.push(k);
                            }
                        } else if arrive {
                            if self.wd2[ii].etat > 12 {
                                current_line.add_status_first_last(true, false, false);
                                let p1 = *current_line.value(1);
                                current_line.add_point(&p1);
                            } else if n > 0 && pnts1.len() as i32 >= n {
                                let path_pnt = pnts1[(n - 1) as usize].clone();
                                current_line.add_status_last_pt(true, n, &path_pnt);
                                self.add_point_in_current_line(n, &path_pnt, &mut current_line);
                            }
                        } else if a_status == S::ArretSurPoint {
                            if self.wd2[ii].etat > 12 {
                                self.wd2[ii].etat = 12;
                                tgtbeg = true;
                                tgtend = false;
                                n = -(self.lines.len() as i32) - 1;
                                psol.set_value_on(&func.point(), self.reversed, uvap[1], uvap[2]);
                                self.open_line(n, &psol, pnts1, func, &mut current_line)?;
                                step_sign = -1;
                                *rajout = true;
                                self.seq_alone.push(n);
                                self.seq_ajout.push(n);
                                status_precedent = S::OK;
                                arrive = false;
                                pas_c = pas_sav;
                                a_nb_bad_root_iter = 0;
                            } else {
                                arrive = true;
                                if ipass != 0 {
                                    let path_pnt = pnts1[(ipass - 1) as usize].clone();
                                    current_line.add_status_last_pt(true, ipass, &path_pnt);
                                    self.add_point_in_current_line(ipass, &path_pnt, &mut current_line);
                                } else {
                                    current_line.add_status_last(false);
                                    let mut new_p = PntOn2S::new();
                                    new_p.set_value_on(&func.point(), self.reversed, uvap[1], uvap[2]);
                                    current_line.add_point(&new_p);
                                    *rajout = true;
                                    let k = self.lines.len() as i32 + 1;
                                    self.seq_alone.push(k);
                                    self.seq_ajout.push(k);
                                }
                            }
                        } else if a_status == S::OK {
                            if ipass != 0 {
                                current_line.add_index_passing(ipass);
                            }
                            let mut pp = self.previous_point;
                            pp.set_value_on(&func.point(), self.reversed, uvap[1], uvap[2]);
                            self.previous_point = pp;
                            self.previousd3d = func.direction_3d()?;
                            self.previousd2d = func.direction_2d()?;
                            current_line.add_point(&self.previous_point);
                        } else if a_status == S::PointConfondu {
                            a_nb_iter -= 1;
                        }
                    }
                } else {
                    pas_c /= 2.0;
                    let pas_cu = (pas_c * self.previousd2d.x()).abs();
                    let pas_cv = (pas_c * self.previousd2d.y()).abs();
                    if pas_cu <= tol1 && pas_cv <= tol2 {
                        if current_line.nb_points() == 1 {
                            self.remove_two_end_points(i);
                            break;
                        }
                        if self.wd2[ii].etat > 12 {
                            self.wd2[ii].etat = 12;
                            arret_ajout = false;
                            self.open_line(0, &psol, pnts1, func, &mut current_line)?;
                            step_sign = -1;
                            status_precedent = S::OK;
                            arrive = false;
                            pas_c = pas_sav;
                            a_nb_bad_root_iter = 0;
                            *rajout = true;
                            let k = -(self.lines.len() as i32) - 1;
                            self.seq_alone.push(k);
                            self.seq_ajout.push(k);
                        } else {
                            arrive = true;
                            current_line.add_status_last(false);
                            tgtend = true;
                            *rajout = true;
                            let k = self.lines.len() as i32 + 1;
                            self.seq_alone.push(k);
                            self.seq_ajout.push(k);
                        }
                    }
                }
                if a_nb_iter < 0 {
                    break;
                }
            }
            if arrive {
                current_line.set_tangency_at_begining(tgtbeg);
                current_line.set_tangency_at_end(tgtend);
                self.lines.push(current_line);
                self.wd2[ii].etat = -self.wd2[ii].etat;
            }
        }
        let _ = (nb_division, arret_ajout);
        Ok(())
    }
}
