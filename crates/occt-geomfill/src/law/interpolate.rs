//! Port of `Law_Interpolate.cxx`.

use occt_bspl::bsplclib;
use occt_gp::precision::REAL_SMALL;

use crate::law::bspline::LawBSpline;
use crate::plib::eval_lagrange;
use crate::{Error, Result};

fn check_parameters(parameters: &[f64]) -> bool {
    if parameters.is_empty() {
        return true;
    }
    for i in 0..parameters.len() - 1 {
        let distance = parameters[i + 1] - parameters[i];
        if distance < REAL_SMALL {
            return false;
        }
    }
    true
}

fn build_parameters(periodic: bool, points: &[f64]) -> Vec<f64> {
    let n = points.len();
    let num_parameters = if periodic { n + 1 } else { n };
    let mut parameters = vec![0.0; num_parameters];
    for i in 0..n.saturating_sub(1) {
        let distance = (points[i] - points[i + 1]).abs();
        parameters[i + 1] = parameters[i] + distance;
    }
    if periodic && n >= 1 {
        let distance = (points[n - 1] - points[0]).abs();
        parameters[n] = parameters[n - 1] + distance;
    }
    parameters
}

fn build_periodic_tangent(
    points: &[f64],
    tangents: &mut [f64],
    tangent_flags: &mut [bool],
    parameters: &[f64],
) {
    if points.len() < 2 {
        tangent_flags[0] = true;
        tangents[0] = 0.0;
    } else if !tangent_flags[0] {
        let degree = 2;
        let last_p = parameters.len() - 1;
        let period = parameters[last_p] - parameters[0];
        let point_array = [points[points.len() - 1], points[0], points[1]];
        let param_array = [parameters[last_p - 1] - period, parameters[0], parameters[1]];
        tangent_flags[0] = true;
        let mut eval_result = [0.0; 2];
        eval_lagrange(
            param_array[1],
            1,
            degree,
            1,
            &point_array,
            &param_array,
            &mut eval_result,
        );
        tangents[0] = eval_result[1];
    }
}

fn build_tangents(
    points: &[f64],
    tangents: &mut [f64],
    tangent_flags: &mut [bool],
    parameters: &[f64],
) -> Result<()> {
    let mut degree = 3usize;
    if points.len() < 3 {
        return Err(Error::Construction("Law_Interpolate: fewer than 3 points"));
    }
    if points.len() == 3 {
        degree = 2;
    }
    let mut eval_result = [0.0; 2];
    if !tangent_flags[0] {
        tangent_flags[0] = true;
        eval_lagrange(
            parameters[0],
            1,
            degree as i32,
            1,
            &points[..=degree],
            &parameters[..=degree],
            &mut eval_result,
        );
        tangents[0] = eval_result[1];
    }
    let last_f = tangent_flags.len() - 1;
    if !tangent_flags[last_f] {
        let start = points.len() - 1 - degree;
        let pstart = parameters.len() - 1 - degree;
        tangent_flags[last_f] = true;
        eval_lagrange(
            parameters[parameters.len() - 1],
            1,
            degree as i32,
            1,
            &points[start..],
            &parameters[pstart..],
            &mut eval_result,
        );
        tangents[last_f] = eval_result[1];
    }
    Ok(())
}

/// Port of `Law_Interpolate`.
#[derive(Clone, Debug)]
pub struct LawInterpolate {
    _tolerance: f64,
    points: Vec<f64>,
    parameters: Vec<f64>,
    tangents: Vec<f64>,
    tangent_flags: Vec<bool>,
    periodic: bool,
    tangent_request: bool,
    is_done: bool,
    curve: Option<LawBSpline>,
}

impl LawInterpolate {
    pub fn new(points: &[f64], periodic: bool, tolerance: f64) -> Self {
        let n = points.len();
        let parameters = build_parameters(periodic, points);
        Self {
            _tolerance: tolerance,
            points: points.to_vec(),
            parameters,
            tangents: vec![0.0; n],
            tangent_flags: vec![false; n],
            periodic,
            tangent_request: false,
            is_done: false,
            curve: None,
        }
    }

    pub fn with_parameters(
        points: &[f64],
        parameters: &[f64],
        periodic: bool,
        tolerance: f64,
    ) -> Result<Self> {
        if periodic && points.len() + 1 != parameters.len() {
            return Err(Error::Construction(
                "Law_Interpolate: periodic parameter count mismatch",
            ));
        }
        if !check_parameters(parameters) {
            return Err(Error::Construction("Law_Interpolate: bad parameters"));
        }
        let n = points.len();
        Ok(Self {
            _tolerance: tolerance,
            points: points.to_vec(),
            parameters: parameters.to_vec(),
            tangents: vec![0.0; n],
            tangent_flags: vec![false; n],
            periodic,
            tangent_request: false,
            is_done: false,
            curve: None,
        })
    }

    pub fn load_tangents(&mut self, tangents: &[f64], tangent_flags: &[bool]) -> Result<()> {
        self.tangent_request = true;
        if tangents.len() != self.points.len() || tangent_flags.len() != self.points.len() {
            return Err(Error::Construction("Law_Interpolate::Load: length mismatch"));
        }
        self.tangents = tangents.to_vec();
        self.tangent_flags = tangent_flags.to_vec();
        Ok(())
    }

    pub fn load_end_tangents(&mut self, initial_tangent: f64, final_tangent: f64) {
        self.tangent_request = true;
        self.tangent_flags[0] = true;
        self.tangents[0] = initial_tangent;
        let last = self.points.len() - 1;
        self.tangent_flags[last] = true;
        self.tangents[last] = final_tangent;
    }

    pub fn perform(&mut self) -> Result<()> {
        if self.periodic {
            self.perform_periodic()
        } else {
            self.perform_non_periodic()
        }
    }

    fn perform_periodic(&mut self) -> Result<()> {
        let num_points = self.points.len();
        let period = self.parameters[self.parameters.len() - 1] - self.parameters[0];
        let mut num_poles = num_points + 1;
        let num_distinct_knots = num_points + 1;
        let half_order = 2usize;
        let degree = 3usize;
        num_poles += 2;
        if self.tangent_request {
            for i in 1..self.tangent_flags.len() {
                if self.tangent_flags[i] {
                    num_poles += 1;
                }
            }
        }
        let mut parameters = vec![0.0; num_poles];
        let mut flatknots = vec![0.0; num_poles + degree + 1];
        let mut mults = vec![1i32; num_distinct_knots];
        let mut contact_order = vec![0i32; num_poles];
        let mut poles = vec![0.0; num_poles];

        let p_up = self.parameters.len() - 1;
        for ii in 0..half_order {
            flatknots[ii] = self.parameters[p_up - 1] - period;
            flatknots[ii + half_order] = self.parameters[0];
            flatknots[num_poles + ii] = self.parameters[p_up];
            flatknots[num_poles + half_order + ii] = self.parameters[half_order - 1] + period;
        }
        mults[0] = half_order as i32;
        mults[num_distinct_knots - 1] = half_order as i32;

        build_periodic_tangent(
            &self.points,
            &mut self.tangents,
            &mut self.tangent_flags,
            &self.parameters,
        );

        contact_order[1] = 1;
        parameters[0] = self.parameters[0];
        parameters[1] = self.parameters[0];
        poles[0] = self.points[0];
        poles[1] = self.tangents[0];
        if self.tangent_request {
            let mut mult_index = 1usize;
            let mut index = 2usize;
            let mut index1 = degree + 1;
            for ii in 1..self.tangent_flags.len() {
                parameters[index] = self.parameters[ii];
                flatknots[index1] = self.parameters[ii];
                poles[index] = self.points[ii];
                index += 1;
                index1 += 1;
                if self.tangent_flags[ii] {
                    mults[mult_index] += 1;
                    contact_order[index] = 1;
                    parameters[index] = self.parameters[ii];
                    flatknots[index1] = self.parameters[ii];
                    poles[index] = self.tangents[ii];
                    index += 1;
                    index1 += 1;
                }
                mult_index += 1;
            }
        } else {
            let mut index = degree;
            let mut index1 = 1usize;
            for ii in 0..self.parameters.len() {
                parameters[index1] = self.parameters[ii];
                flatknots[index] = self.parameters[ii];
                index += 1;
                index1 += 1;
            }
            let mut index = 2usize;
            for ii in 1..self.points.len() {
                poles[index] = self.points[ii];
                index += 1;
            }
        }
        contact_order[num_poles - 2] = 1;
        parameters[num_poles - 2] = self.parameters[p_up];
        poles[num_poles - 2] = self.tangents[0];
        parameters[num_poles - 1] = self.parameters[p_up];
        poles[num_poles - 1] = self.points[0];

        if bsplclib::interpolate(
            degree as i32,
            &flatknots,
            &parameters,
            &contact_order,
            1,
            &mut poles,
        )
        .is_ok()
        {
            let newpoles = poles[..num_poles - 2].to_vec();
            self.curve = Some(LawBSpline::new(
                &newpoles,
                &self.parameters,
                &mults,
                degree as i32,
                true,
            )?);
            self.is_done = true;
        }
        Ok(())
    }

    fn perform_non_periodic(&mut self) -> Result<()> {
        let num_points = self.points.len();
        let mut num_distinct_knots = num_points;
        let mut num_poles = num_points;
        let degree = if num_poles == 2 && !self.tangent_request {
            1usize
        } else if num_poles == 3 && !self.tangent_request {
            num_distinct_knots = 2;
            2usize
        } else {
            num_poles += 2;
            if self.tangent_request {
                for i in 1..self.tangent_flags.len().saturating_sub(1) {
                    if self.tangent_flags[i] {
                        num_poles += 1;
                    }
                }
            }
            3usize
        };
        let mut parameters = vec![0.0; num_poles];
        let mut flatknots = vec![0.0; num_poles + degree + 1];
        let mut mults = vec![1i32; num_distinct_knots];
        let mut contact_order = vec![0i32; num_poles];
        let mut poles = vec![0.0; num_poles];

        for ii in 0..=degree {
            flatknots[ii] = self.parameters[0];
            flatknots[ii + num_poles] = self.parameters[num_points - 1];
        }
        mults[0] = degree as i32 + 1;
        mults[num_distinct_knots - 1] = degree as i32 + 1;

        match degree {
            1 => {
                poles.copy_from_slice(&self.points);
                self.curve = Some(LawBSpline::new(
                    &poles,
                    &self.parameters,
                    &mults,
                    1,
                    false,
                )?);
                self.is_done = true;
            }
            2 => {
                let knots = [self.parameters[0], self.parameters[num_poles - 1]];
                poles.copy_from_slice(&self.points);
                if bsplclib::interpolate(
                    2,
                    &flatknots,
                    &self.parameters,
                    &contact_order,
                    1,
                    &mut poles,
                )
                .is_ok()
                {
                    self.curve = Some(LawBSpline::new(&poles, &knots, &mults, 2, false)?);
                    self.is_done = true;
                }
            }
            3 => {
                if num_points >= 3 {
                    build_tangents(
                        &self.points,
                        &mut self.tangents,
                        &mut self.tangent_flags,
                        &self.parameters,
                    )?;
                }
                contact_order[1] = 1;
                parameters[0] = self.parameters[0];
                parameters[1] = self.parameters[0];
                poles[0] = self.points[0];
                poles[1] = self.tangents[0];
                if self.tangent_request {
                    let mut mult_index = 1usize;
                    let mut index = 2usize;
                    let mut index3 = degree + 1;
                    for ii in 1..self.parameters.len() - 1 {
                        parameters[index] = self.parameters[ii];
                        poles[index] = self.points[ii];
                        flatknots[index3] = self.parameters[ii];
                        index += 1;
                        index3 += 1;
                        if self.tangent_flags[ii] {
                            mults[mult_index] += 1;
                            contact_order[index] = 1;
                            flatknots[index3] = self.parameters[ii];
                            parameters[index] = self.parameters[ii];
                            poles[index] = self.tangents[ii];
                            index += 1;
                            index3 += 1;
                        }
                        mult_index += 1;
                    }
                } else {
                    for ii in 0..self.parameters.len() {
                        parameters[1 + ii] = self.parameters[ii];
                    }
                    for ii in 1..self.points.len() - 1 {
                        poles[1 + ii] = self.points[ii];
                    }
                    for ii in 0..self.parameters.len() {
                        flatknots[degree + ii] = self.parameters[ii];
                    }
                }
                poles[num_poles - 2] = self.tangents[num_points - 1];
                contact_order[num_poles - 2] = 1;
                parameters[num_poles - 1] = self.parameters[self.parameters.len() - 1];
                parameters[num_poles - 2] = self.parameters[self.parameters.len() - 1];
                poles[num_poles - 1] = self.points[num_points - 1];

                if bsplclib::interpolate(
                    3,
                    &flatknots,
                    &parameters,
                    &contact_order,
                    1,
                    &mut poles,
                )
                .is_ok()
                {
                    self.curve = Some(LawBSpline::new(
                        &poles,
                        &self.parameters,
                        &mults,
                        3,
                        false,
                    )?);
                    self.is_done = true;
                }
            }
            _ => unreachable!(),
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn curve(&self) -> Result<&LawBSpline> {
        if !self.is_done {
            return Err(Error::NotDone("Law_Interpolate::Curve"));
        }
        self.curve.as_ref().ok_or(Error::NotDone("Law_Interpolate::Curve"))
    }

    pub fn into_curve(self) -> Result<LawBSpline> {
        if !self.is_done {
            return Err(Error::NotDone("Law_Interpolate::Curve"));
        }
        self.curve.ok_or(Error::NotDone("Law_Interpolate::Curve"))
    }
}
