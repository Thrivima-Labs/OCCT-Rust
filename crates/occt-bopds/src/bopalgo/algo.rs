//! Port of `BOPAlgo_Algo.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::bopalgo::options::Options;

/// Relative contribution of each step of an algorithm (`BOPAlgo_PISteps`).
#[derive(Debug, Clone)]
pub struct PISteps {
    steps: Vec<f64>,
}

impl PISteps {
    pub fn new(nb_op: usize) -> Self {
        Self {
            steps: vec![0.0; nb_op],
        }
    }

    #[inline]
    pub fn steps(&self) -> &[f64] {
        &self.steps
    }

    #[inline]
    pub fn change_steps(&mut self) -> &mut [f64] {
        &mut self.steps
    }

    #[inline]
    pub fn set_step(&mut self, operation: usize, step: f64) {
        if operation < self.steps.len() {
            self.steps[operation] = step;
        }
    }

    #[inline]
    pub fn get_step(&self, operation: usize) -> f64 {
        self.steps.get(operation).copied().unwrap_or(0.0)
    }
}

/// Root interface for Boolean component algorithms (`BOPAlgo_Algo`).
pub trait Algo {
    fn options(&self) -> &Options;
    fn options_mut(&mut self) -> &mut Options;

    fn perform(&mut self);

    fn check_data(&mut self) {
        self.options_mut().report_mut().clear_errors();
    }

    fn check_result(&mut self) {
        self.options_mut().report_mut().clear_errors();
    }

    fn fill_pi_constants(&self, _whole: f64, _steps: &mut PISteps) {}
    fn fill_pi_steps(&self, _steps: &mut PISteps) {}

    fn analyze_progress(&self, whole: f64, steps: &mut PISteps) {
        let mut rem = whole;
        self.fill_pi_constants(whole, steps);
        let s = steps.change_steps();
        let mut is_const = vec![false; s.len()];
        for (i, val) in s.iter().enumerate() {
            if *val > 0.0 {
                is_const[i] = true;
                rem -= *val;
            }
        }
        self.fill_pi_steps(steps);
        let s = steps.change_steps();
        let mut sum = 0.0;
        for (i, val) in s.iter().enumerate() {
            if !is_const[i] {
                sum += *val;
            }
        }
        if sum > 0.0 {
            for (i, val) in s.iter_mut().enumerate() {
                if !is_const[i] {
                    *val = rem * *val / sum;
                }
            }
        }
    }
}
