//! Port of IntImp_ZerParFunc.gxx/.lxx as instantiated by IntWalk_TheFunctionOfTheInt2S(_0.cxx): the function
//! S1(u1, v1) - S2(u2, v2) of three free parameters, the fourth one held constant (`chxIso`), with its Jacobian,
//! for math_FunctionSetRoot.

use crate::adaptor::Surface;
use crate::intimp::{compute_tangence, eval, ConstIsoparametric};
use crate::{Error, Result};
use occt_gp::{precision, Dir, Dir2d, Pnt, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

/// IntWalk_TheFunctionOfTheInt2S (IntImp_ZerParFunc).
pub struct ZerParFunc<'a> {
    surf1: &'a Surface,
    surf2: &'a Surface,
    pntsol1: Pnt,
    pntsol2: Pnt,
    f: [f64; 3],
    tangent: bool,
    tgduv: [f64; 4],
    dpuv: [Vec3; 4],
    chx_iso: ConstIsoparametric,
    param_const: f64,
    ua0: f64,
    va0: f64,
    ua1: f64,
    va1: f64,
    ub0: f64,
    vb0: f64,
    ub1: f64,
    vb1: f64,
    ures1: f64,
    ures2: f64,
    vres1: f64,
    vres2: f64,
    /// The first surface evaluation error met inside the solver (OCCT would have thrown out of it).
    pub(crate) err: Option<Error>,
}

impl<'a> ZerParFunc<'a> {
    /// IntImp_ZerParFunc(S1, S2)
    pub fn new(s1: &'a Surface, s2: &'a Surface) -> Result<ZerParFunc<'a>> {
        Ok(ZerParFunc {
            surf1: s1,
            surf2: s2,
            pntsol1: Pnt::default(),
            pntsol2: Pnt::default(),
            f: [0.0; 3],
            tangent: false,
            tgduv: [0.0; 4],
            dpuv: [Vec3::default(); 4],
            // Uninitialised in OCCT; ComputeParameters always sets it before use.
            chx_iso: ConstIsoparametric::UIsoparametricOnCaro1,
            param_const: 0.0,
            ua0: s1.first_u_parameter(),
            va0: s1.first_v_parameter(),
            ua1: s1.last_u_parameter(),
            va1: s1.last_v_parameter(),
            ub0: s2.first_u_parameter(),
            vb0: s2.first_v_parameter(),
            ub1: s2.last_u_parameter(),
            vb1: s2.last_v_parameter(),
            ures1: s1.u_resolution(precision::confusion())?,
            vres1: s1.v_resolution(precision::confusion())?,
            ures2: s2.u_resolution(precision::confusion())?,
            vres2: s2.v_resolution(precision::confusion())?,
            err: None,
        })
    }

    #[inline]
    fn stash<T>(&mut self, r: Result<T>) -> Option<T> {
        match r {
            Ok(v) => Some(v),
            Err(e) => {
                self.err.get_or_insert(e);
                None
            }
        }
    }

    /// Takes the evaluation error recorded inside the solver, if any.
    pub(crate) fn take_err(&mut self) -> Result<()> {
        match self.err.take() {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }

    /// The four point evaluations of Value (two D0) or Derivatives/Values (two D1).
    fn eval_points(&mut self, x: &Vector) -> bool {
        let (p1, p2) = match self.chx_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => (
                eval::value(self.surf1, self.param_const, x[1]),
                eval::value(self.surf2, x[2], x[3]),
            ),
            ConstIsoparametric::VIsoparametricOnCaro1 => (
                eval::value(self.surf1, x[1], self.param_const),
                eval::value(self.surf2, x[2], x[3]),
            ),
            ConstIsoparametric::UIsoparametricOnCaro2 => (
                eval::value(self.surf1, x[1], x[2]),
                eval::value(self.surf2, self.param_const, x[3]),
            ),
            ConstIsoparametric::VIsoparametricOnCaro2 => (
                eval::value(self.surf1, x[1], x[2]),
                eval::value(self.surf2, x[3], self.param_const),
            ),
        };
        let (Some(p1), Some(p2)) = (self.stash(p1), self.stash(p2)) else {
            return false;
        };
        self.pntsol1 = p1;
        self.pntsol2 = p2;
        true
    }

    fn eval_jacobian(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let (r1, r2) = match self.chx_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => (
                eval::d1(self.surf1, self.param_const, x[1]),
                eval::d1(self.surf2, x[2], x[3]),
            ),
            ConstIsoparametric::VIsoparametricOnCaro1 => (
                eval::d1(self.surf1, x[1], self.param_const),
                eval::d1(self.surf2, x[2], x[3]),
            ),
            ConstIsoparametric::UIsoparametricOnCaro2 => (
                eval::d1(self.surf1, x[1], x[2]),
                eval::d1(self.surf2, self.param_const, x[3]),
            ),
            ConstIsoparametric::VIsoparametricOnCaro2 => (
                eval::d1(self.surf1, x[1], x[2]),
                eval::d1(self.surf2, x[3], self.param_const),
            ),
        };
        let (Some(r1), Some(r2)) = (self.stash(r1), self.stash(r2)) else {
            return false;
        };
        self.pntsol1 = r1.p;
        self.dpuv[0] = r1.d1u;
        self.dpuv[1] = r1.d1v;
        self.pntsol2 = r2.p;
        self.dpuv[2] = r2.d1u;
        self.dpuv[3] = r2.d1v;
        let dp = &self.dpuv;
        // Columns: the two free parameters of one surface (+) and of the other (-), as OCCT fills them.
        let (c1, c2, c3) = match self.chx_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => (dp[1], -dp[2], -dp[3]),
            ConstIsoparametric::VIsoparametricOnCaro1 => (dp[0], -dp[2], -dp[3]),
            ConstIsoparametric::UIsoparametricOnCaro2 => (dp[0], dp[1], -dp[3]),
            ConstIsoparametric::VIsoparametricOnCaro2 => (dp[0], dp[1], -dp[2]),
        };
        d[(1, 1)] = c1.x();
        d[(1, 2)] = c2.x();
        d[(1, 3)] = c3.x();
        d[(2, 1)] = c1.y();
        d[(2, 2)] = c2.y();
        d[(2, 3)] = c3.y();
        d[(3, 1)] = c1.z();
        d[(3, 2)] = c2.z();
        d[(3, 3)] = c3.z();
        true
    }

    fn set_f(&mut self, f: &mut Vector) {
        self.f[0] = self.pntsol1.x() - self.pntsol2.x();
        self.f[1] = self.pntsol1.y() - self.pntsol2.y();
        self.f[2] = self.pntsol1.z() - self.pntsol2.z();
        f[1] = self.f[0];
        f[2] = self.f[1];
        f[3] = self.f[2];
    }

    /// ComputeParameters(ChoixIso, Param, UVap, BornInf, BornSup, Tolerance). `param` is (u1, v1, u2, v2).
    pub fn compute_parameters(
        &mut self,
        choix_iso: ConstIsoparametric,
        param: &[f64; 4],
        uvap: &mut Vector,
        born_inf: &mut Vector,
        born_sup: &mut Vector,
        tolerance: &mut Vector,
    ) {
        self.chx_iso = choix_iso;
        match choix_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => {
                self.param_const = param[0];
                uvap[1] = param[1];
                uvap[2] = param[2];
                uvap[3] = param[3];
                born_inf[1] = self.va0;
                born_sup[1] = self.va1;
                born_inf[2] = self.ub0;
                born_inf[3] = self.vb0;
                born_sup[2] = self.ub1;
                born_sup[3] = self.vb1;
                tolerance[1] = self.vres1;
                tolerance[2] = self.ures2;
                tolerance[3] = self.vres2;
            }
            ConstIsoparametric::VIsoparametricOnCaro1 => {
                self.param_const = param[1];
                uvap[1] = param[0];
                uvap[2] = param[2];
                uvap[3] = param[3];
                born_inf[1] = self.ua0;
                born_sup[1] = self.ua1;
                born_inf[2] = self.ub0;
                born_sup[2] = self.ub1;
                born_inf[3] = self.vb0;
                born_sup[3] = self.vb1;
                tolerance[1] = self.ures1;
                tolerance[2] = self.ures2;
                tolerance[3] = self.vres2;
            }
            ConstIsoparametric::UIsoparametricOnCaro2 => {
                self.param_const = param[2];
                uvap[1] = param[0];
                uvap[2] = param[1];
                uvap[3] = param[3];
                born_inf[1] = self.ua0;
                born_sup[1] = self.ua1;
                born_inf[2] = self.va0;
                born_sup[2] = self.va1;
                born_inf[3] = self.vb0;
                born_sup[3] = self.vb1;
                tolerance[1] = self.ures1;
                tolerance[2] = self.vres1;
                tolerance[3] = self.vres2;
            }
            ConstIsoparametric::VIsoparametricOnCaro2 => {
                self.param_const = param[3];
                uvap[1] = param[0];
                uvap[2] = param[1];
                uvap[3] = param[2];
                born_inf[1] = self.ua0;
                born_sup[1] = self.ua1;
                born_inf[2] = self.va0;
                born_sup[2] = self.va1;
                born_inf[3] = self.ub0;
                born_sup[3] = self.ub1;
                tolerance[1] = self.ures1;
                tolerance[2] = self.vres1;
                tolerance[3] = self.ures2;
            }
        }
        let incr1 = (born_sup[1] - born_inf[1]) * 0.01;
        let incr2 = (born_sup[2] - born_inf[2]) * 0.01;
        let incr3 = (born_sup[3] - born_inf[3]) * 0.01;
        born_inf[1] -= incr1;
        born_sup[1] += incr1;
        born_inf[2] -= incr2;
        born_sup[2] += incr2;
        born_inf[3] -= incr3;
        born_sup[3] += incr3;
    }

    /// Root(): the sum of the squared residuals.
    #[inline]
    pub fn root(&self) -> f64 {
        self.f[0] * self.f[0] + self.f[1] * self.f[1] + self.f[2] * self.f[2]
    }

    /// Point(): the middle of the two surface points.
    #[inline]
    pub fn point(&self) -> Pnt {
        Pnt::from_xyz((self.pntsol1.xyz() + self.pntsol2.xyz()).divided(2.))
    }

    /// IsTangent(UVap, Param, BestChoix): fills `param` (u1, v1, u2, v2) from the solution, computes the
    /// tangency from the last derivatives and returns (tangent, best isoparametric choice).
    pub fn is_tangent(&mut self, uvap: &Vector, param: &mut [f64; 4]) -> (bool, ConstIsoparametric) {
        match self.chx_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => {
                param[0] = self.param_const;
                param[1] = uvap[1];
                param[2] = uvap[2];
                param[3] = uvap[3];
            }
            ConstIsoparametric::VIsoparametricOnCaro1 => {
                param[1] = self.param_const;
                param[0] = uvap[1];
                param[2] = uvap[2];
                param[3] = uvap[3];
            }
            ConstIsoparametric::UIsoparametricOnCaro2 => {
                param[2] = self.param_const;
                param[0] = uvap[1];
                param[1] = uvap[2];
                param[3] = uvap[3];
            }
            ConstIsoparametric::VIsoparametricOnCaro2 => {
                param[3] = self.param_const;
                param[0] = uvap[1];
                param[1] = uvap[2];
                param[2] = uvap[3];
            }
        }
        let mut tab_iso = [ConstIsoparametric::UIsoparametricOnCaro1; 4];
        let eps_uv = [self.ures1, self.vres1, self.ures2, self.vres2];
        self.tangent = compute_tangence(&self.dpuv, &eps_uv, &mut self.tgduv, &mut tab_iso);
        if !self.tangent {
            self.chx_iso = tab_iso[0];
        }
        (self.tangent, self.chx_iso)
    }

    /// Direction(): the 3D tangent of the intersection. Err (StdFail_UndefinedDerivative) when tangent.
    pub fn direction(&self) -> Result<Dir> {
        if self.tangent {
            return Err(Error::Failure("StdFail_UndefinedDerivative: IntImp_ZerParFunc::Direction"));
        }
        Ok(Dir::from_xyz(self.tgduv[0] * self.dpuv[0].xyz() + self.tgduv[1] * self.dpuv[1].xyz())?)
    }

    /// DirectionOnS1()
    pub fn direction_on_s1(&self) -> Result<Dir2d> {
        if self.tangent {
            return Err(Error::Failure("StdFail_UndefinedDerivative: IntImp_ZerParFunc::DirectionOnS1"));
        }
        Ok(Dir2d::new(self.tgduv[0], self.tgduv[1])?)
    }

    /// DirectionOnS2()
    pub fn direction_on_s2(&self) -> Result<Dir2d> {
        if self.tangent {
            return Err(Error::Failure("StdFail_UndefinedDerivative: IntImp_ZerParFunc::DirectionOnS2"));
        }
        Ok(Dir2d::new(self.tgduv[2], self.tgduv[3])?)
    }

    /// AuxillarSurface1()
    #[inline]
    pub fn auxillar_surface1(&self) -> &'a Surface {
        self.surf1
    }

    /// AuxillarSurface2()
    #[inline]
    pub fn auxillar_surface2(&self) -> &'a Surface {
        self.surf2
    }
}

impl FunctionSet for ZerParFunc<'_> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        if !self.eval_points(x) {
            return false;
        }
        self.set_f(f);
        true
    }
}

impl FunctionSetWithDerivatives for ZerParFunc<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        self.eval_jacobian(x, d)
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        if !self.eval_jacobian(x, d) {
            return false;
        }
        self.set_f(f);
        true
    }
}
