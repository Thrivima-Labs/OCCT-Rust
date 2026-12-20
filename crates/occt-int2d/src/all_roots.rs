//! math_FunctionSample and math_FunctionAllRoots (FoundationClasses/TKMath/math), which occt-math does not
//! port yet: all the roots and null intervals of a function on a sampled range. Private here; a follow-up for
//! occt-math (docs/occt-int2d.md).

use occt_math::function::FunctionWithDerivative;
use occt_math::function_roots::FunctionRoots;

/// math_FunctionSample: N evenly spaced parameters on [A, B].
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
    #[inline]
    pub fn nb_points(&self) -> i32 {
        self.n
    }
    #[inline]
    pub fn get_parameter(&self, index: i32) -> f64 {
        ((self.n - index) as f64 * self.a + (index - 1) as f64 * self.b) / (self.n - 1) as f64
    }
}

/// math_FunctionAllRoots
#[derive(Clone, Debug, Default)]
pub(crate) struct FunctionAllRoots {
    done: bool,
    pdeb: Vec<f64>,
    pfin: Vec<f64>,
    piso: Vec<f64>,
}

/// Res.Value(i) of a math_FunctionRoots whose index may be out of range (OCCT's release build reads the
/// sequence without a check; such a read only happens on a failed root search, which OCCT asserts against with
/// a compiled-out Standard_NumericError).
#[inline]
fn root(r: &FunctionRoots, i: i32) -> f64 {
    r.value(i).unwrap_or(0.0)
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
                let mut cst = if val > 0.0 { eps_nul } else { -eps_nul };
                let res1 =
                    FunctionRoots::new(f, s.get_parameter(i - 1), s.get_parameter(i), 10, eps_x, eps_f, 0.0, cst);
                fin_nul = root(&res1, 1);
                cst = -cst;
                let res2 =
                    FunctionRoots::new(f, s.get_parameter(i - 1), s.get_parameter(i), 10, eps_x, eps_f, 0.0, cst);
                if res2.nb_solutions().unwrap_or(0) != 0 && root(&res2, 1) < fin_nul {
                    fin_nul = root(&res2, 1);
                }
                me.pfin.push(fin_nul);
            } else if !inter_nul && p_nul && nul {
                inter_nul = true;
                if i == 2 {
                    deb_nul = s.get_parameter(1);
                    f.value(deb_nul, &mut valbid);
                    let _ = f.get_state_number();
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
                    deb_nul = root(&res1, res1.nb_solutions().unwrap_or(0));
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
                    }
                }
            }
            i += 1;
            p_nul = nul;
            fini = i > nbp;
        }
        if inter_nul {
            me.pdeb.push(deb_nul);
            fin_nul = s.get_parameter(nbp);
            f.value(fin_nul, &mut valbid);
            let _ = f.get_state_number();
            me.pfin.push(fin_nul);
            nulf = true;
        }
        let s1 = s.get_parameter(1);
        let sn = s.get_parameter(nbp);
        let collect = |me: &mut FunctionAllRoots, r: FunctionRoots| {
            me.piso.extend_from_slice(r.roots());
        };
        if me.pdeb.is_empty() {
            let res = FunctionRoots::new(f, s1, sn, nbp, eps_x, eps_f, 0.0, 0.0);
            collect(&mut me, res);
        } else {
            let nbp_min = 3;
            if !nuld {
                let nbrpt = (((me.pdeb[0] - s1) / (sn - s1)).abs() * nbp as f64).trunc() as i32;
                let res = FunctionRoots::new(f, s1, me.pdeb[0], nbrpt.max(nbp_min), eps_x, eps_f, 0.0, 0.0);
                collect(&mut me, res);
            }
            for k in 1..me.pdeb.len() {
                let nbrpt = (((me.pdeb[k] - me.pfin[k - 1]) / (sn - s1)).abs() * nbp as f64).trunc() as i32;
                let res =
                    FunctionRoots::new(f, me.pfin[k - 1], me.pdeb[k], nbrpt.max(nbp_min), eps_x, eps_f, 0.0, 0.0);
                collect(&mut me, res);
            }
            if !nulf {
                let last = me.pfin[me.pdeb.len() - 1];
                let nbrpt = (((sn - last) / (sn - s1)).abs() * nbp as f64).trunc() as i32;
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
    pub fn nb_points(&self) -> usize {
        self.piso.len()
    }
    /// GetPoint(i), 1-based.
    pub fn get_point(&self, i: usize) -> f64 {
        self.piso[i - 1]
    }
}
