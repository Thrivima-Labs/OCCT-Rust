//! IntWalk_PWalking::ExtendLineInCommonZone (IntWalk_PWalking.cxx): marching on through a tangent zone.

use super::{PWalking, StatusDeflection};
use crate::intimp::ConstIsoparametric;
use crate::intsurf::PntOn2S;
use crate::Result;
use occt_gp::{gp, precision, Dir2d, Pnt2d, Vec2d};
use std::f64::consts::PI;

impl PWalking<'_> {
    /// ExtendLineInCommonZone(theChoixIso, theDirectionFlag): extends the line inside the tangent zone in the
    /// direction of `the_choix_iso`. True when the line went through the zone and the last computed point (not
    /// added) is outside it.
    #[allow(unused_assignments)]
    pub fn extend_line_in_common_zone(
        &mut self,
        the_choix_iso: ConstIsoparametric,
        the_direction_flag: bool,
    ) -> Result<bool> {
        let caro1 = self.caro1();
        let caro2 = self.caro2();
        let ufirst1 = caro1.first_u_parameter();
        let vfirst1 = caro1.first_v_parameter();
        let ulast1 = caro1.last_u_parameter();
        let vlast1 = caro1.last_v_parameter();
        let ufirst2 = caro2.first_u_parameter();
        let vfirst2 = caro2.first_v_parameter();
        let ulast2 = caro2.last_u_parameter();
        let vlast2 = caro2.last_v_parameter();

        let mut b_out_of_tangent_zone = false;
        let mut b_stop = !self.inter.is_tangent()?;
        let mut d_inc_key = 1i32;
        let mut a_status = StatusDeflection::OK;
        let mut nb_iter_without_append = 0i32;
        let mut nb_equal_points = 0i32;
        let mut a_seq_of_new_point: Vec<PntOn2S> = Vec::new();

        let (a, b, c, d) = self.previous_point.parameters();
        let mut param = [a, b, c, d];

        if param[0] - ufirst1 < self.reso_u1
            || param[1] - vfirst1 < self.reso_v1
            || param[2] - ufirst2 < self.reso_u2
            || param[3] - vfirst2 < self.reso_v2
        {
            return Ok(b_out_of_tangent_zone);
        }
        if param[0] - ulast1 > -self.reso_u1
            || param[1] - vlast1 > -self.reso_v1
            || param[2] - ulast2 > -self.reso_u2
            || param[3] - vlast2 > -self.reso_v2
        {
            return Ok(b_out_of_tangent_zone);
        }

        while !b_stop {
            nb_iter_without_append += 1;
            if nb_iter_without_append > 20 || nb_equal_points > 20 {
                break;
            }
            let f = self.step_divisor(the_choix_iso);
            let (a, b, c, d) = self.previous_point.parameters();
            param = [a, b, c, d];
            let sens = self.sens_cheminement as f64;
            let mut dp1 = sens * self.pasuv[0] * self.previousd1.x() / f;
            let mut dp2 = sens * self.pasuv[1] * self.previousd1.y() / f;
            let mut dp3 = sens * self.pasuv[2] * self.previousd2.x() / f;
            let mut dp4 = sens * self.pasuv[3] * self.previousd2.y() / f;
            if the_choix_iso == ConstIsoparametric::UIsoparametricOnCaro1 && dp1.abs() < 1.0e-7 {
                dp1 *= 5.0 * d_inc_key as f64;
            }
            if the_choix_iso == ConstIsoparametric::VIsoparametricOnCaro1 && dp2.abs() < 1.0e-7 {
                dp2 *= 5.0 * d_inc_key as f64;
            }
            if the_choix_iso == ConstIsoparametric::UIsoparametricOnCaro2 && dp3.abs() < 1.0e-7 {
                dp3 *= 5.0 * d_inc_key as f64;
            }
            if the_choix_iso == ConstIsoparametric::VIsoparametricOnCaro2 && dp4.abs() < 1.0e-7 {
                dp4 *= 5.0 * d_inc_key as f64;
            }
            param[0] += dp1;
            param[1] += dp2;
            param[2] += dp3;
            param[3] += dp4;
            let sv_param = param;
            let mut rsnld = self.inter.new_solver();
            let mut choix_iso = self.inter.perform_iso(&param, &mut rsnld, the_choix_iso)?;
            if !self.inter.is_done() {
                return Ok(b_out_of_tangent_zone);
            }
            if self.inter.is_empty() {
                return Ok(b_out_of_tangent_zone);
            }
            a_status = self.test_deflection(choix_iso, a_status)?;
            if a_status == StatusDeflection::OK {
                for uvit in 0..4 {
                    if self.pasuv[uvit] < self.pas_init[uvit] {
                        self.pasuv[uvit] = self.pas_init[uvit];
                    }
                }
            }
            match a_status {
                StatusDeflection::ArretSurPointPrecedent => {
                    b_stop = true;
                    b_out_of_tangent_zone = !self.inter.is_tangent()?;
                }
                StatusDeflection::PasTropGrand => {
                    param = sv_param;
                    let mut b_decrease = false;
                    for uvit in 0..4 {
                        if self.pas_sav[uvit] < self.pas_init[uvit] {
                            self.pas_init[uvit] -= (self.pas_init[uvit] - self.pas_sav[uvit]) * 0.1;
                            b_decrease = true;
                        }
                    }
                    if b_decrease {
                        nb_iter_without_append -= 1;
                    }
                }
                StatusDeflection::PointConfondu => {
                    for uvit in 0..4 {
                        if self.pasuv[uvit] < self.pas_init[uvit] {
                            self.pasuv[uvit] += (self.pas_init[uvit] - self.pasuv[uvit]) * 0.1;
                        }
                    }
                }
                StatusDeflection::OK | StatusDeflection::ArretSurPoint => {
                    b_stop = self.test_arret(the_direction_flag, &mut param, &mut choix_iso)?;
                    if !b_stop {
                        let (u11, v11, u12, v12) = self.inter.point()?.parameters();
                        let (u21, v21, u22, v22) = self.previous_point.parameters();
                        if ((u11 - u21).abs() < self.reso_u1 && (v11 - v21).abs() < self.reso_v1)
                            || ((u12 - u22).abs() < self.reso_u2 && (v12 - v22).abs() < self.reso_v2)
                        {
                            nb_equal_points += 1;
                        } else {
                            nb_equal_points = 0;
                        }
                    }
                    b_stop = b_stop || !self.inter.is_tangent()?;
                    b_out_of_tangent_zone = !self.inter.is_tangent()?;

                    if !b_stop {
                        let (u1, v1, u2, v2) = self.inter.point()?.parameters();
                        let pointisvalid = self.in_box(u1, v1, u2, v2);
                        if pointisvalid {
                            self.take_current_as_previous()?;
                            let mut b_add_point = true;
                            if self.line.nb_points() >= 1 {
                                let pf = *self.line.value(1).value();
                                let pl = *self.previous_point.value();
                                if pf.distance(&pl) < precision::confusion() {
                                    d_inc_key += 1;
                                    if d_inc_key == 5000 {
                                        return Ok(b_out_of_tangent_zone);
                                    } else {
                                        b_add_point = false;
                                    }
                                }
                            }
                            if b_add_point {
                                a_seq_of_new_point.push(self.previous_point);
                                nb_iter_without_append = 0;
                            }
                        }
                        if self.line.nb_points() == 2 {
                            self.pas_sav = self.pasuv;
                        }
                        if !pointisvalid {
                            // Decrease the step out of bounds, or the same computations repeat.
                            if u1 > self.uu1 || u1 < self.um1 {
                                self.pasuv[0] *= 0.5;
                            }
                            if v1 > self.vv1 || v1 < self.vm1 {
                                self.pasuv[1] *= 0.5;
                            }
                            if u2 > self.uu2 || u2 < self.um2 {
                                self.pasuv[2] *= 0.5;
                            }
                            if v2 > self.vv2 || v2 < self.vm2 {
                                self.pasuv[3] *= 0.5;
                            }
                        }
                    } else if self.close && self.line.nb_points() >= 1 {
                        if !b_out_of_tangent_zone {
                            // The end of the line.
                            a_seq_of_new_point.push(*self.line.value(1));
                        }
                        nb_iter_without_append = 0;
                    } else {
                        let _ = self.inter.perform_iso(&param, &mut rsnld, the_choix_iso)?;
                        if self.inter.is_empty() {
                            b_stop = true;
                            b_out_of_tangent_zone = false;
                        } else {
                            let mut b_add_point = true;
                            let mut pointisvalid = false;
                            self.previous_point = *self.inter.point()?;
                            let (u1, v1, u2, v2) = self.previous_point.parameters();
                            if self.in_box(u1, v1, u2, v2) {
                                pointisvalid = true;
                            }
                            if pointisvalid {
                                if self.line.nb_points() >= 1 {
                                    let pf = *self.line.value(1).value();
                                    let pl = *self.previous_point.value();
                                    if pf.distance(&pl) < precision::confusion() {
                                        d_inc_key += 1;
                                        if d_inc_key == 5000 {
                                            return Ok(b_out_of_tangent_zone);
                                        } else {
                                            b_add_point = false;
                                        }
                                    }
                                }
                                if b_add_point && !b_out_of_tangent_zone {
                                    a_seq_of_new_point.push(self.previous_point);
                                    nb_iter_without_append = 0;
                                }
                            }
                        }
                    }
                }
                StatusDeflection::StepTooSmall => {}
            }
        }

        let mut b_extend_line = false;
        let (mut u1, mut v1, mut u2, mut v2);
        for pit in 0..2 {
            if b_extend_line {
                break;
            }
            if pit == 0 {
                (u1, v1, u2, v2) = self.previous_point.parameters();
            } else if let Some(last) = a_seq_of_new_point.last() {
                (u1, v1, u2, v2) = last.parameters();
            } else {
                break;
            }
            if (u1 - self.um1) < self.reso_u1
                || (self.uu1 - u1) < self.reso_u1
                || (u2 - self.um2) < self.reso_u2
                || (self.uu2 - u2) < self.reso_u2
                || (v1 - self.vm1) < self.reso_v1
                || (self.vv1 - v1) < self.reso_v1
                || (v2 - self.vm2) < self.reso_v2
                || (self.vv2 - v2) < self.reso_v2
            {
                b_extend_line = true;
            }
        }

        if !b_extend_line && a_status == StatusDeflection::OK {
            b_extend_line = true;
            let n = a_seq_of_new_point.len();
            if n > 1 {
                let indexofiso = the_choix_iso.index();
                let afirstindex = if indexofiso < 2 { 0 } else { 2 };
                let uv = |p: &PntOn2S| -> Pnt2d {
                    let (a, b, c, d) = p.parameters();
                    let q = [a, b, c, d];
                    Pnt2d::new(q[afirstindex], q[afirstindex + 1])
                };
                let a_tangent_zone_dir = Vec2d::from_points(&uv(&a_seq_of_new_point[0]), &uv(&a_seq_of_new_point[n - 1]));
                let an_iso_dir = if indexofiso == 1 || indexofiso == 3 { Dir2d::DX } else { Dir2d::DY };
                if a_tangent_zone_dir.square_magnitude() > gp::resolution() {
                    let piquota = PI * 0.25;
                    if a_tangent_zone_dir.angle(&Vec2d::from_dir(&an_iso_dir))?.abs() > piquota {
                        // 1-based OCCT indices ii, jj: points ii and ii + 1 are a_seq[ii - 1], a_seq[ii].
                        let mut ii = 1usize;
                        let asqresol = gp::resolution() * gp::resolution();
                        let mut d1;
                        loop {
                            d1 = Vec2d::from_points(&uv(&a_seq_of_new_point[ii - 1]), &uv(&a_seq_of_new_point[ii]));
                            ii += 1;
                            if !(d1.square_magnitude() < asqresol && ii < n) {
                                break;
                            }
                        }
                        let mut nextii = ii;
                        while nextii < n {
                            let mut jj = nextii;
                            let mut nextd1;
                            loop {
                                nextd1 =
                                    Vec2d::from_points(&uv(&a_seq_of_new_point[jj - 1]), &uv(&a_seq_of_new_point[jj]));
                                jj += 1;
                                if !(nextd1.square_magnitude() < asqresol && jj < n) {
                                    break;
                                }
                            }
                            nextii = jj;
                            if d1.angle(&nextd1)?.abs() > piquota {
                                b_extend_line = false;
                                break;
                            }
                            d1 = nextd1;
                        }
                    }
                }
            }
        }

        if !b_extend_line {
            return Ok(false);
        }
        for p in &a_seq_of_new_point {
            self.add_a_point(p);
        }
        Ok(b_out_of_tangent_zone)
    }
}
