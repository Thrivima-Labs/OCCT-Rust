//! Port of IntImp_Int2S.gxx/.lxx as instantiated by IntWalk_TheInt2S(_0.cxx): one intersection point of two
//! parametric surfaces near a start (u1, v1, u2, v2) by math_FunctionSetRoot on [`ZerParFunc`], with the
//! tangency test, the choice of the best isoparametric and the re-framing on the surfaces' bounds.

use crate::adaptor::Surface;
use crate::intimp::{choix_ref, compute_tangence, eval, ConstIsoparametric, ZerParFunc};
use crate::intsurf::PntOn2S;
use crate::{Error, Result};
use occt_gp::{precision, Dir, Dir2d, Vec3};
use occt_math::{FunctionSetRoot, Vector};

/// IntWalk_TheInt2S (IntImp_Int2S).
pub struct Int2S<'a> {
    done: bool,
    empty: bool,
    pint: PntOn2S,
    tangent: bool,
    d3d: Dir,
    d2d1: Dir2d,
    d2d2: Dir2d,
    func: ZerParFunc<'a>,
    tol: f64,
    ua0: f64,
    va0: f64,
    ua1: f64,
    va1: f64,
    ub0: f64,
    vb0: f64,
    ub1: f64,
    vb1: f64,
}

impl<'a> Int2S<'a> {
    /// IntImp_Int2S(S1, S2, TolTangency): use [`Int2S::perform`] / [`Int2S::perform_iso`] next.
    pub fn new(s1: &'a Surface, s2: &'a Surface, tol_tangency: f64) -> Result<Int2S<'a>> {
        let func = ZerParFunc::new(s1, s2)?;
        // OCCT also computes the four resolutions here and never reads them.
        Ok(Int2S {
            done: true,
            empty: true,
            pint: PntOn2S::default(),
            tangent: false,
            d3d: occt_gp::gp::DZ,
            d2d1: Dir2d::DX,
            d2d2: Dir2d::DX,
            func,
            tol: tol_tangency * tol_tangency,
            ua0: s1.first_u_parameter(),
            va0: s1.first_v_parameter(),
            ua1: s1.last_u_parameter(),
            va1: s1.last_v_parameter(),
            ub0: s2.first_u_parameter(),
            vb0: s2.first_v_parameter(),
            ub1: s2.last_u_parameter(),
            vb1: s2.last_v_parameter(),
        })
    }

    /// IntImp_Int2S(Param, S1, S2, TolTangency): constructs and performs at once with a solver of 15 iterations.
    pub fn with_param(param: &[f64; 4], s1: &'a Surface, s2: &'a Surface, tol_tangency: f64) -> Result<Int2S<'a>> {
        let mut s = Int2S::new(s1, s2, tol_tangency)?;
        let mut rsnld = FunctionSetRoot::new(&s.func, 15);
        s.perform(param, &mut rsnld)?;
        Ok(s)
    }

    /// A math_FunctionSetRoot for this intersector's function, as OCCT's `math_FunctionSetRoot Rsnld(Function())`
    /// (100 iterations).
    pub fn new_solver(&self) -> FunctionSetRoot {
        FunctionSetRoot::new(&self.func, 100)
    }

    /// Perform(Param, Rsnld, ChoixIso): one solve with the given isoparametric held constant. Returns the best
    /// isoparametric choice for the next step. `param` is (u1, v1, u2, v2).
    pub fn perform_iso(
        &mut self,
        param: &[f64; 4],
        rsnld: &mut FunctionSetRoot,
        choix_iso: ConstIsoparametric,
    ) -> Result<ConstIsoparametric> {
        let mut born_inf = Vector::new(1, 3);
        let mut born_sup = Vector::new(1, 3);
        let mut tolerance = Vector::new(1, 3);
        let mut uvap = Vector::new(1, 3);
        let mut uvres = [0.0f64; 4];
        self.func.compute_parameters(choix_iso, param, &mut uvap, &mut born_inf, &mut born_sup, &mut tolerance);
        rsnld.set_tolerance(&tolerance);
        rsnld.perform_bounded(&mut self.func, &uvap, &born_inf, &born_sup, false);
        self.func.take_err()?;
        let mut best_choix = choix_iso;
        if rsnld.is_done() {
            if self.func.root().abs() <= self.tol {
                uvap.assign(rsnld.root()?);
                self.empty = false;
                let (tg, bc) = self.func.is_tangent(&uvap, &mut uvres);
                self.tangent = tg;
                best_choix = bc;
                self.pint.set_value(&self.func.point(), uvres[0], uvres[1], uvres[2], uvres[3]);
                if !self.tangent {
                    self.d3d = self.func.direction()?;
                    self.d2d1 = self.func.direction_on_s1()?;
                    self.d2d2 = self.func.direction_on_s2()?;
                }
            } else {
                self.empty = true;
            }
        } else {
            self.empty = true;
        }
        Ok(best_choix)
    }

    /// Perform(Param, Rsnld): chooses the isoparametric from the derivatives at `param`, tries the four choices
    /// from the best until one converges, then re-frames a solution out of a surface's bounds on that bound.
    pub fn perform(&mut self, param: &[f64; 4], rsnld: &mut FunctionSetRoot) -> Result<ConstIsoparametric> {
        let caro1 = self.func.auxillar_surface1();
        let caro2 = self.func.auxillar_surface2();
        let r1 = eval::d1(caro1, param[0], param[1])?;
        let r2 = eval::d1(caro2, param[2], param[3])?;
        let dpuv: [Vec3; 4] = [r1.d1u, r1.d1v, r2.d1u, r2.d1v];
        let epsuv = [
            caro1.u_resolution(precision::confusion())?,
            caro1.v_resolution(precision::confusion())?,
            caro2.u_resolution(precision::confusion())?,
            caro2.v_resolution(precision::confusion())?,
        ];
        let mut uvd = *param;
        let mut choix_iso = [ConstIsoparametric::UIsoparametricOnCaro1; 4];
        let mut best_choix = choix_ref(0);
        self.empty = true;
        // OCCT passes UVd as the tangent output buffer; it is overwritten below before any read.
        let tangent = compute_tangence(&dpuv, &epsuv, &mut uvd, &mut choix_iso);
        if tangent {
            return Ok(best_choix);
        }
        let mut i = 0usize;
        while self.empty && i <= 3 {
            let current = self.perform_iso(param, rsnld, choix_iso[i])?;
            if !self.empty {
                best_choix = current;
            }
            i += 1;
        }
        if !self.empty {
            // Check that the solution does not leave the bounds. Duv is 1-based in OCCT: duv[k - 1] = Duv(k).
            let (a, b, c, d) = self.pint.parameters();
            let mut duv = [a, b, c, d];
            uvd = [self.ua0, self.va0, self.ub0, self.vb0];
            let uvf = [self.ua1, self.va1, self.ub1, self.vb1];
            let mut nc: usize;
            let iiso: usize;
            if duv[0] <= uvd[0] - epsuv[0] {
                duv[0] = uvd[0];
                nc = 0;
                iiso = 0;
            } else if duv[0] >= uvf[0] + epsuv[0] {
                duv[0] = uvf[0];
                nc = 0;
                iiso = 0;
            } else if duv[1] <= uvd[1] - epsuv[1] {
                duv[1] = uvd[1];
                nc = 0;
                iiso = 1;
            } else if duv[1] >= uvf[1] + epsuv[1] {
                duv[1] = uvf[1];
                nc = 0;
                iiso = 1;
            } else if duv[2] <= uvd[2] - epsuv[2] {
                duv[2] = uvd[2];
                nc = 2;
                iiso = 2;
            } else if duv[2] >= uvf[2] + epsuv[2] {
                duv[2] = uvf[2];
                nc = 2;
                iiso = 2;
            } else if duv[3] <= uvd[3] - epsuv[3] {
                duv[3] = uvd[3];
                nc = 2;
                iiso = 3;
            } else if duv[3] >= uvf[3] + epsuv[3] {
                duv[3] = uvf[3];
                nc = 2;
                iiso = 3;
            } else {
                return Ok(best_choix);
            }
            self.empty = true;
            best_choix = choix_ref(iiso);
            best_choix = self.perform_iso(&duv, rsnld, best_choix)?;
            if !self.empty {
                // Duv is not refreshed from the new solution (OCCT): the checks read the re-framed start.
                nc = 3 - nc;
                // Duv(Nc) is duv[nc - 1]; UVd[Nc - 1] is uvd[nc - 1]; Duv(Nc + 1) is duv[nc].
                if duv[nc - 1] <= uvd[nc - 1] - epsuv[nc - 1] {
                    duv[nc - 1] = uvd[nc - 1];
                } else if duv[nc - 1] >= uvf[nc - 1] + epsuv[nc - 1] {
                    duv[nc - 1] = uvf[nc - 1];
                } else if duv[nc] <= uvd[nc] {
                    nc += 1;
                    duv[nc - 1] = uvd[nc - 1];
                } else if duv[nc] >= uvf[nc] {
                    nc += 1;
                    duv[nc - 1] = uvf[nc - 1];
                } else {
                    return Ok(best_choix);
                }
                self.empty = true;
                if nc == 4 {
                    nc = 0;
                }
                best_choix = choix_ref(nc);
                best_choix = self.perform_iso(&duv, rsnld, best_choix)?;
            }
        }
        Ok(best_choix)
    }

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// IsEmpty()
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.empty
    }

    /// Point(): Err (Standard_DomainError) when empty.
    pub fn point(&self) -> Result<&PntOn2S> {
        if self.empty {
            return Err(Error::Domain("IntImp_Int2S::Point()"));
        }
        Ok(&self.pint)
    }

    /// The point without the emptiness check (OCCT code that reads it after a failed solve gets the last one).
    #[inline]
    pub fn point_unchecked(&self) -> &PntOn2S {
        &self.pint
    }

    /// IsTangent(): Err (Standard_DomainError) when empty.
    pub fn is_tangent(&self) -> Result<bool> {
        if self.empty {
            return Err(Error::Domain("IntImp_Int2S::IsTangent()"));
        }
        Ok(self.tangent)
    }

    /// The tangency flag without the emptiness check.
    #[inline]
    pub fn is_tangent_unchecked(&self) -> bool {
        self.tangent
    }

    fn check_dir(&self, what: &'static str) -> Result<()> {
        if self.empty {
            return Err(Error::Domain(what));
        }
        if self.tangent {
            return Err(Error::Failure(what));
        }
        Ok(())
    }

    /// Direction(): Err when empty (Standard_DomainError) or tangent (StdFail_UndefinedDerivative).
    pub fn direction(&self) -> Result<Dir> {
        self.check_dir("IntImp_Int2S::Direction()")?;
        Ok(self.d3d)
    }

    /// DirectionOnS1()
    pub fn direction_on_s1(&self) -> Result<Dir2d> {
        self.check_dir("IntImp_Int2S::DirectionOnS1()")?;
        Ok(self.d2d1)
    }

    /// DirectionOnS2()
    pub fn direction_on_s2(&self) -> Result<Dir2d> {
        self.check_dir("IntImp_Int2S::DirectionOnS2()")?;
        Ok(self.d2d2)
    }

    /// Function()
    #[inline]
    pub fn function(&self) -> &ZerParFunc<'a> {
        &self.func
    }

    /// Function() (mutable)
    #[inline]
    pub fn function_mut(&mut self) -> &mut ZerParFunc<'a> {
        &mut self.func
    }

    /// ChangePoint()
    #[inline]
    pub fn change_point(&mut self) -> &mut PntOn2S {
        &mut self.pint
    }
}
