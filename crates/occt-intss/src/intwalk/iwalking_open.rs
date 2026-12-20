//! IntWalk_IWalking_3.gxx: ComputeOpenLine (the lines started from the path points) and the file-static
//! TestPassedSolutionWithNegativeState.

use super::{chk, uv2, values_at, IWFunction, IWLine, IWalking, StatusDeflection, MAX_DIVISION};
use crate::intsurf::path_point::{tool as path_tool, PathPoint};
use crate::intsurf::PntOn2S;
use crate::{Error, Result};
use occt_math::{FunctionSetRoot, Vector};

fn path_at(pnts1: &[PathPoint], n: i32) -> Result<&PathPoint> {
    n.checked_sub(1)
        .and_then(|i| usize::try_from(i).ok())
        .and_then(|i| pnts1.get(i))
        .ok_or(Error::OutOfRange("IntWalk_IWalking: path point index"))
}

impl IWalking {
    fn push_alone_ajout(&mut self) {
        let k = self.lines.len() as i32 + 1;
        self.seq_alone.push(k);
        self.seq_ajout.push(k);
    }

    pub(super) fn compute_open_line<'a, F: IWFunction<'a>>(
        &mut self,
        umult: &[f64],
        vmult: &[f64],
        pnts1: &[PathPoint],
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
        let mut arrive;
        let mut cadre;
        let mut arret_ajout;
        let mut psol = PntOn2S::new();
        let mut tgtend;
        let mut a_status = S::OK;
        let mut status_precedent;
        let mut nb_division = 0;
        let mut step_sign;

        let mut rsnld = FunctionSetRoot::with_tolerance(&*func, &self.tolerance, 100);
        let nb_path = pnts1.len();
        let mut mdi = vec![0i32; nb_path + 1];
        let mut a_func_for_duplicate = func.duplicate();
        let tol1 = self.tolerance[1];
        let tol2 = self.tolerance[2];

        for ii in 1..=nb_path {
            let i = ii as i32;
            if !((self.wd1[ii].etat > 11) || ((self.wd1[ii].etat < -11) && (mdi[ii] != 0))) {
                continue;
            }
            let mut path_pnt = pnts1[ii - 1].clone();
            uvap[1] = self.wd1[ii].ustart;
            uvap[2] = self.wd1[ii].vstart;
            let mut pp = self.previous_point;
            self.make_walking_point(11, uvap[1], uvap[2], func, &mut pp)?;
            self.previous_point = pp;

            if self.is_point_on_line_3d(&pp, &born_inf, &born_sup, &mut rsnld, &mut a_func_for_duplicate)? {
                self.wd1[ii].etat = -self.wd1[ii].etat.abs();
                continue;
            }

            let mut current_line = IWLine::new();
            current_line.set_tangency_at_begining(false);
            tgtend = false;
            current_line.add_status_first_pt(false, true, i, &path_pnt);
            self.previousd3d = func.direction_3d()?;
            self.previousd2d = func.direction_2d()?;
            current_line.add_point(&self.previous_point);
            if mdi[ii] != 0 {
                if mdi[ii] < 0 {
                    step_sign = -1;
                    current_line.set_tangent_vector(&self.previousd3d.reversed(), 1);
                } else {
                    step_sign = 1;
                    current_line.set_tangent_vector(&self.previousd3d, 1);
                }
            } else {
                let tyutuyt = path_tool::direction_3d(&path_pnt)?.dot(&self.previousd3d);
                if tyutuyt < 0.0 {
                    step_sign = -1;
                    current_line.set_tangent_vector(&self.previousd3d.reversed(), 1);
                } else {
                    step_sign = 1;
                    current_line.set_tangent_vector(&self.previousd3d, 1);
                }
            }

            self.wd1[ii].etat = -self.wd1[ii].etat.abs();
            mdi[ii] = if mdi[ii] == 0 { step_sign } else { 0 };

            let d2dx = self.previousd2d.x().abs();
            let d2dy = self.previousd2d.y().abs();
            if d2dx < tol1 {
                pas_c = self.pas * (self.vmx - self.vm) / d2dy;
            } else if d2dy < tol2 {
                pas_c = self.pas * (self.umx - self.um) / d2dx;
            } else {
                pas_c = self.pas * super::smin((self.umx - self.um) / d2dx, (self.vmx - self.vm) / d2dy);
            }

            arrive = false;
            arret_ajout = false;
            nb_division = 0;
            status_precedent = S::OK;
            let mut index_of_path_point_do_not_check = 0i32;
            let mut a_nb_iter = 10;
            let mut a_nb_bad_root_iter = 0;
            while !arrive {
                cadre = self.cadrage(&mut born_inf, &mut born_sup, &mut uvap, &mut pas_c, step_sign);
                rsnld.perform_bounded(func, &uvap, &born_inf, &born_sup, false);
                chk(func)?;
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
                                break;
                            }
                            arrive = true;
                            current_line.add_status_last(false);
                            tgtend = true;
                            *rajout = true;
                            self.push_alone_ajout();
                        }
                    } else {
                        a_nb_bad_root_iter = 0;
                        uvap = rsnld.root()?.clone();
                        arrive = self.test_arret_passage_open(umult, vmult, func, &mut uvap, &mut n)?;
                        if arrive {
                            cadre = false;
                        } else {
                            if *rajout {
                                arret_ajout = self.test_arret_ajout(func, &mut uvap, &mut n, &mut psol)?;
                                save_n = n;
                                if arret_ajout {
                                    tgtend = self.line_at(n)?.is_tangent_at_end();
                                    n = -n;
                                }
                            }
                            if !(*rajout && arret_ajout) {
                                let (prev_up, prev_vp) = self.uv_prev();
                                arrive = self.test_passed_solution_with_negative_state(
                                    umult, vmult, prev_up, prev_vp, func, &mut uvap, &mut n,
                                )?;
                                if arrive {
                                    cadre = false;
                                }
                            }
                            if !arret_ajout && cadre {
                                if current_line.nb_points() == 1 {
                                    break;
                                }
                                self.test_arret_cadre(umult, vmult, &mut current_line, func, &mut uvap, &mut n)?;
                                if n <= 0 {
                                    self.make_walking_point(2, uvap[1], uvap[2], func, &mut psol)?;
                                    tgtend = func.is_tangent()?;
                                    n = -n;
                                }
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
                        status_precedent = a_status;
                        if a_status == S::PasTropGrand {
                            arrive = false;
                            arret_ajout = false;
                            tgtend = false;
                            (uvap[1], uvap[2]) = self.uv_prev();
                        } else if arret_ajout || cadre {
                            arrive = true;
                            current_line.add_status_last(false);
                            current_line.add_point(&psol);
                            if let Some(p) = self.seq_alone.iter().position(|&x| x == save_n) {
                                self.seq_alone.remove(p);
                            }
                            if cadre && n == 0 {
                                *rajout = true;
                                self.seq_ajout.push(self.lines.len() as i32 + 1);
                            }
                        } else if a_status == S::ArretSurPointPrecedent {
                            if current_line.nb_points() == 1 {
                                arrive = false;
                                break;
                            }
                            arrive = true;
                            *rajout = true;
                            self.push_alone_ajout();
                            current_line.add_status_last(false);
                            tgtend = true;
                        } else if arrive {
                            if current_line.nb_points() == 1 && (n == i || a_status == S::PointConfondu) {
                                arrive = false;
                                break;
                            }
                            path_pnt = path_at(pnts1, n)?.clone();
                            let etat1n = self.wd1[n as usize].etat;
                            if etat1n.abs() < 11 {
                                if a_status == S::ArretSurPoint {
                                    current_line.add_status_last(false);
                                    tgtend = true;
                                } else {
                                    arrive = false;
                                }
                                current_line.add_index_passing(n);
                            } else {
                                if etat1n == 11 {
                                    tgtend = true;
                                }
                                current_line.add_status_last_pt(true, n, &path_pnt);
                            }
                            self.add_point_in_current_line(n, &path_pnt, &mut current_line);
                            if etat1n != 1 && etat1n != 11 {
                                let nu = n as usize;
                                self.wd1[nu].etat = -etat1n.abs();
                                mdi[nu] = if mdi[nu] == 0 { step_sign } else { 0 };
                                if arrive && mdi[nu] != 0 {
                                    index_of_path_point_do_not_check = n;
                                }
                                if arrive {
                                    *rajout = true;
                                    self.seq_ajout.push(self.lines.len() as i32 + 1);
                                }
                            }
                        } else if a_status == S::ArretSurPoint {
                            arrive = true;
                            current_line.add_status_last(false);
                            tgtend = true;
                            self.make_walking_point(1, uvap[1], uvap[2], func, &mut psol)?;
                            current_line.add_point(&psol);
                            *rajout = true;
                            self.push_alone_ajout();
                        } else if a_status == S::OK {
                            let mut pp = self.previous_point;
                            self.make_walking_point(2, uvap[1], uvap[2], func, &mut pp)?;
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
                            break;
                        }
                        arrive = true;
                        current_line.add_status_last(false);
                        tgtend = true;
                        *rajout = true;
                        self.push_alone_ajout();
                    }
                }
                if a_nb_iter < 0 {
                    break;
                }
            }

            if arrive {
                current_line.set_tangency_at_end(tgtend);
                self.lines.push(current_line);
                mdi[ii] = 0;
                if self.wd1[ii].etat > 0 {
                    self.wd1[ii].etat = -self.wd1[ii].etat;
                }
                let li = self.lines.len() - 1;
                for av in 1..=nb_path {
                    let ai = av as i32;
                    if (self.wd1[av].etat > 11)
                        || ((ai != i) && (ai != index_of_path_point_do_not_check) && (self.wd1[av].etat < -11) && (mdi[av] != 0))
                    {
                        let mut uav = self.wd1[av].ustart;
                        let mut vav = self.wd1[av].vstart;
                        let last = *self.lines[li].value(self.lines[li].nb_points());
                        let (uavp, vavp) = self.uv_of(&last);
                        uav -= uavp;
                        vav -= vavp;
                        uav *= 0.001;
                        vav *= 0.001;
                        if uav.abs() < tol1 && vav.abs() < tol2 {
                            if self.wd1[av].etat < 0 {
                                mdi[av] = 0;
                            } else {
                                self.wd1[av].etat = -self.wd1[av].etat;
                                mdi[av] = step_sign;
                            }
                            self.lines[li].add_status_last_pt(true, ai, &pnts1[av - 1]);
                        }

                        let first = *self.lines[li].value(1);
                        let (uavp, vavp) = self.uv_of(&first);
                        uav = self.wd1[av].ustart;
                        vav = self.wd1[av].vstart;
                        uav -= uavp;
                        vav -= vavp;
                        uav *= 0.001;
                        vav *= 0.001;
                        if uav.abs() < tol1 && vav.abs() < tol2 {
                            if self.wd1[av].etat < 0 {
                                mdi[av] = 0;
                            } else {
                                self.wd1[av].etat = -self.wd1[av].etat;
                                mdi[av] = -step_sign;
                            }
                            self.lines[li].add_status_first_pt(false, true, ai, &pnts1[av - 1]);
                        }
                    }
                }
            }
        }
        let _ = (a_status, nb_division, save_n);
        Ok(())
    }

    /// lines.Value(N), 1-based (OCCT does not check the range in release).
    pub(super) fn line_at(&self, n: i32) -> Result<&IWLine> {
        n.checked_sub(1)
            .and_then(|i| usize::try_from(i).ok())
            .and_then(|i| self.lines.get(i))
            .ok_or(Error::OutOfRange("IntWalk_IWalking: line index"))
    }

    /// TestPassedSolutionWithNegativeState: a stop on a processed (state < -11) path point between the previous
    /// point and UV.
    #[allow(clippy::too_many_arguments)]
    fn test_passed_solution_with_negative_state<'a, F: IWFunction<'a>>(
        &self,
        umult: &[f64],
        vmult: &[f64],
        prev_up: f64,
        prev_vp: f64,
        sp: &mut F,
        uv: &mut Vector,
        irang: &mut i32,
    ) -> Result<bool> {
        let mut arrive = false;
        let tolu = self.tolerance[1];
        let tolv = self.tolerance[2];
        let wd = &self.wd1;
        for i in 1..wd.len() {
            if wd[i].etat < -11 {
                let utest = wd[i].ustart;
                let vtest = wd[i].vstart;
                let dup = prev_up - utest;
                let dvp = prev_vp - vtest;
                if dup.abs() >= tolu || dvp.abs() >= tolv {
                    let uv1m_utest = uv[1] - utest;
                    let uv2m_vtest = uv[2] - vtest;
                    if ((dup * uv1m_utest + dvp * uv2m_vtest) < 0.0) || (uv1m_utest.abs() < tolu && uv2m_vtest.abs() < tolv) {
                        *irang = i as i32;
                        arrive = true;
                        uv[1] = utest;
                        uv[2] = vtest;
                    } else if self.nb_multiplicities[i] > 0 {
                        let mut n = 0;
                        for k in 1..i {
                            n += self.nb_multiplicities[k];
                        }
                        for j in (n + 1)..=(n + self.nb_multiplicities[i]) {
                            let (umj, vmj) = (umult[(j - 1) as usize], vmult[(j - 1) as usize]);
                            if ((prev_up - umj) * (uv[1] - umj) + (prev_vp - vmj) * (uv[2] - vmj) < 0.0)
                                || ((uv[1] - umj).abs() < tolu && (uv[2] - vmj).abs() < tolv)
                            {
                                *irang = i as i32;
                                arrive = true;
                                uv[1] = utest;
                                uv[2] = vtest;
                                break;
                            }
                        }
                    }
                    if arrive {
                        values_at(sp, uv)?;
                        break;
                    }
                }
            }
        }
        Ok(arrive)
    }
}

