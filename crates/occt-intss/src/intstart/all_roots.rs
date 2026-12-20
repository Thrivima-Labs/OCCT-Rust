//! Private copy of math_FunctionSample and math_FunctionAllRoots (TKMath), which occt-math does not have.
//! Based on occt-int2d's private copy (all_roots.rs), extended with the state numbers (GetIntervalState,
//! GetPointState) that IntStart_SearchOnBoundaries reads. Follow-up: one public copy in occt-math.
//!
//! OCCT asserts the inner root searches with Standard_NumericError_Raise_if, compiled out in release
//! (No_Exception); a failed search then reads past the end of its solution sequence. Those reads give 0 here.
//! `(int)std::trunc(x)` of a NaN is INT_MIN on x86, as `real_to_int_x86` gives.

use occt_math::function::FunctionWithDerivative;
use occt_math::FunctionRoots;

use crate::adaptor::hsurface_tool::real_to_int_x86;

/// math_FunctionSample(A, B, N)
#[derive(Clone, Copy, Debug)]
pub(crate) struct FunctionSample {
    a: f64,
    b: f64,
    n: i32,
}

impl FunctionSample {
    pub fn new(a: f64, b: f64, n: i32) -> Self {
        FunctionSample { a, b, n }
    }
    pub fn nb_points(&self) -> i32 {
        self.n
    }
    /// GetParameter(Index), 1-based.
    pub fn get_parameter(&self, index: i32) -> f64 {
        ((self.n - index) as f64 * self.a + (index - 1) as f64 * self.b) / (self.n - 1) as f64
    }
}

#[derive(Debug, Default)]
pub(crate) struct FunctionAllRoots {
    done: bool,
    pdeb: Vec<f64>,
    pfin: Vec<f64>,
    ideb: Vec<i32>,
    ifin: Vec<i32>,
    piso: Vec<f64>,
    iiso: Vec<i32>,
}

#[inline]
fn root(r: &FunctionRoots, i: i32) -> f64 {
    r.value(i).unwrap_or(0.0)
}
#[inline]
fn state(r: &FunctionRoots, i: i32) -> i32 {
    r.state_number(i).unwrap_or(0)
}

impl FunctionAllRoots {
    pub fn new<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        s: &FunctionSample,
        eps_x: f64,
        eps_f: f64,
        eps_nul: f64,
    ) -> Self {
        let mut me = FunctionAllRoots::default();
        let mut deb_nul = 0.0;
        let mut fin_nul;
        let (mut indd, mut indf);
        indd = 0;
        let mut val = 0.0;
        let mut valsav = 0.0;
        let mut valbid = 0.0;
        let nbp = s.nb_points();
        f.value(s.get_parameter(1), &mut val);
        let mut p_nul = val.abs() <= eps_nul;
        if !p_nul {
            valsav = val;
        }
        let mut inter_nul = false;
        let mut nuld = false;
        let mut nulf = false;
        let mut i = 2;
        let mut fini = i > nbp;
        while !fini {
            f.value(s.get_parameter(i), &mut val);
            let nul = val.abs() <= eps_nul;
            if !nul {
                valsav = val;
            }
            if inter_nul && !nul {
                inter_nul = false;
                me.pdeb.push(deb_nul);
                me.ideb.push(indd);
                let mut cst = if val > 0.0 { eps_nul } else { -eps_nul };
                let res1 =
                    FunctionRoots::new(f, s.get_parameter(i - 1), s.get_parameter(i), 10, eps_x, eps_f, 0.0, cst);
                fin_nul = root(&res1, 1);
                indf = state(&res1, 1);
                cst = -cst;
                let res2 =
                    FunctionRoots::new(f, s.get_parameter(i - 1), s.get_parameter(i), 10, eps_x, eps_f, 0.0, cst);
                if res2.nb_solutions().unwrap_or(0) != 0 && root(&res2, 1) < fin_nul {
                    fin_nul = root(&res2, 1);
                    indf = state(&res2, 1);
                }
                me.pfin.push(fin_nul);
                me.ifin.push(indf);
            } else if !inter_nul && p_nul && nul {
                inter_nul = true;
                if i == 2 {
                    deb_nul = s.get_parameter(1);
                    f.value(deb_nul, &mut valbid);
                    indd = f.get_state_number();
                    nuld = true;
                } else {
                    let mut cst = if valsav > 0.0 { eps_nul } else { -eps_nul };
                    let res1 = FunctionRoots::new(
                        f,
                        s.get_parameter(i - 2),
                        s.get_parameter(i - 1),
                        10,
                        eps_x,
                        eps_f,
                        0.0,
                        cst,
                    );
                    let n1 = res1.nb_solutions().unwrap_or(0);
                    deb_nul = root(&res1, n1);
                    indd = state(&res1, n1);
                    cst = -cst;
                    let res3 = FunctionRoots::new(
                        f,
                        s.get_parameter(i - 2),
                        s.get_parameter(i - 1),
                        10,
                        eps_x,
                        eps_f,
                        0.0,
                        cst,
                    );
                    let n3 = res3.nb_solutions().unwrap_or(0);
                    if n3 != 0 && root(&res3, n3) > deb_nul {
                        deb_nul = root(&res3, n3);
                        indd = state(&res3, n3);
                    }
                }
            }
            i += 1;
            p_nul = nul;
            fini = i > nbp;
        }
        if inter_nul {
            me.pdeb.push(deb_nul);
            me.ideb.push(indd);
            fin_nul = s.get_parameter(nbp);
            f.value(fin_nul, &mut valbid);
            indf = f.get_state_number();
            me.pfin.push(fin_nul);
            me.ifin.push(indf);
            nulf = true;
        }
        let s1 = s.get_parameter(1);
        let sn = s.get_parameter(nbp);
        let collect = |me: &mut FunctionAllRoots, r: FunctionRoots| {
            let n = r.nb_solutions().unwrap_or(0);
            for j in 1..=n {
                me.piso.push(root(&r, j));
                me.iiso.push(state(&r, j));
            }
        };
        if me.pdeb.is_empty() {
            let res = FunctionRoots::new(f, s1, sn, nbp, eps_x, eps_f, 0.0, 0.0);
            collect(&mut me, res);
        } else {
            let nbp_min = 3;
            if !nuld {
                let nbrpt = real_to_int_x86((((me.pdeb[0] - s1) / (sn - s1)).abs() * nbp as f64).trunc());
                let res = FunctionRoots::new(f, s1, me.pdeb[0], nbrpt.max(nbp_min), eps_x, eps_f, 0.0, 0.0);
                collect(&mut me, res);
            }
            for k in 1..me.pdeb.len() {
                let nbrpt = real_to_int_x86((((me.pdeb[k] - me.pfin[k - 1]) / (sn - s1)).abs() * nbp as f64).trunc());
                let res =
                    FunctionRoots::new(f, me.pfin[k - 1], me.pdeb[k], nbrpt.max(nbp_min), eps_x, eps_f, 0.0, 0.0);
                collect(&mut me, res);
            }
            if !nulf {
                let last = me.pfin[me.pdeb.len() - 1];
                let nbrpt = real_to_int_x86((((sn - last) / (sn - s1)).abs() * nbp as f64).trunc());
                let res = FunctionRoots::new(f, last, sn, nbrpt.max(nbp_min), eps_x, eps_f, 0.0, 0.0);
                collect(&mut me, res);
            }
        }
        me.done = true;
        me
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_intervals(&self) -> usize {
        self.pdeb.len()
    }
    /// GetInterval(i), 1-based.
    pub fn get_interval(&self, i: usize) -> (f64, f64) {
        (self.pdeb[i - 1], self.pfin[i - 1])
    }
    /// GetIntervalState(i), 1-based.
    pub fn get_interval_state(&self, i: usize) -> (i32, i32) {
        (self.ideb[i - 1], self.ifin[i - 1])
    }
    pub fn nb_points(&self) -> usize {
        self.piso.len()
    }
    /// GetPoint(i), 1-based.
    pub fn get_point(&self, i: usize) -> f64 {
        self.piso[i - 1]
    }
    /// GetPointState(i), 1-based.
    pub fn get_point_state(&self, i: usize) -> i32 {
        self.iiso[i - 1]
    }
}
