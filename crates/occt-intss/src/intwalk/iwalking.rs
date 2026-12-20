//! Port of IntWalk_IWalking.gxx/.lxx as instantiated by IntPatch_TheIWalking (IntPatch_TheIWalking_0.cxx):
//! marching along the intersection of an implicit surface (IntSurf_Quadric through IntPatch_TheSurfFunction) and
//! a parametric one, from the path points on the parametric surface's restrictions (open lines) and from interior
//! points (closed lines), with step control by deflection and UV angles, re-framing on the domain's bounds and the
//! stopping tests on the path points, the added points and the line itself.
//!
//! Split for size: this file holds the walker, Perform, Cadrage, the stopping tests (TestArretPassage,
//! TestArretAjout, TestArretCadre), TestDeflection, FillPntsInHoles and the small helpers;
//! `iwalking_open.rs` ComputeOpenLine; `iwalking_close.rs` ComputeCloseLine; `iwalking_line.rs` the IWLine.
//!
//! The function is generic (`IWFunction`): `SurfFunction` is IntPatch_TheSurfFunction; `CountingFunction` wraps it
//! and counts the Value/Derivatives/Values calls, as the oracle's subclass of IntPatch_TheSurfFunction does.

#[path = "iwalking_close.rs"]
mod close;
#[path = "iwalking_open.rs"]
mod open;

pub use super::iwalking_line::IWLine;
pub use super::pwalking::StatusDeflection;

use super::pwalking::{smax, smin};
use crate::adaptor::Surface;
use crate::intpatch::surf_function::SurfFunction;
use crate::intsurf::interior_point::{tool as loop_tool, InteriorPoint};
use crate::intsurf::path_point::{tool as path_tool, PathPoint};
use crate::intsurf::PntOn2S;
use crate::{Error, Result};
use occt_bnd::BndRange;
use occt_gp::precision;
use occt_gp::{gp, Dir2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::function::{FunctionSet, FunctionSetWithDerivatives};
use occt_math::{FunctionSetRoot, Matrix, Vector};
use std::collections::{HashMap, HashSet};

const COS_REF_3D: f64 = 0.98;
const COS_REF_2D: f64 = 0.88;
const MAX_DIVISION: i32 = 60;

/// The function IntWalk_IWalking is instantiated with (TheIWFunction): IntPatch_TheSurfFunction's interface.
pub trait IWFunction<'a>: FunctionSetWithDerivatives {
    /// The type of `TheIWFunction aCopy = Func;` (the copy slices a subclass down to the base function).
    type Dup: IWFunction<'a>;
    fn root(&self) -> f64;
    fn tolerance(&self) -> f64;
    fn point(&self) -> Pnt;
    fn is_tangent(&mut self) -> Result<bool>;
    fn direction_3d(&mut self) -> Result<Vec3>;
    fn direction_2d(&mut self) -> Result<Dir2d>;
    fn psurface(&self) -> Option<&'a Surface>;
    /// Set(PS)
    fn set_psurface(&mut self, ps: &'a Surface);
    /// The first evaluation error since the last call (math's interface returns only `false`).
    fn take_error(&mut self) -> Option<Error>;
    fn duplicate(&self) -> Self::Dup;
}

impl<'a> IWFunction<'a> for SurfFunction<'a> {
    type Dup = SurfFunction<'a>;
    fn root(&self) -> f64 {
        SurfFunction::root(self)
    }
    fn tolerance(&self) -> f64 {
        SurfFunction::tolerance(self)
    }
    fn point(&self) -> Pnt {
        *SurfFunction::point(self)
    }
    fn is_tangent(&mut self) -> Result<bool> {
        SurfFunction::is_tangent(self)
    }
    fn direction_3d(&mut self) -> Result<Vec3> {
        SurfFunction::direction_3d(self)
    }
    fn direction_2d(&mut self) -> Result<Dir2d> {
        SurfFunction::direction_2d(self)
    }
    fn psurface(&self) -> Option<&'a Surface> {
        SurfFunction::psurface(self)
    }
    fn set_psurface(&mut self, ps: &'a Surface) {
        self.set_surface(ps);
    }
    fn take_error(&mut self) -> Option<Error> {
        SurfFunction::take_error(self)
    }
    /// The copy only matters through the surface, the quadric and the tolerance: every use starts with a
    /// Value/Values call that rewrites the rest of the state.
    fn duplicate(&self) -> SurfFunction<'a> {
        let mut f = SurfFunction::new(self.isurface());
        if let Some(s) = SurfFunction::psurface(self) {
            f.set_surface(s);
        }
        f.set_tolerance(SurfFunction::tolerance(self));
        f
    }
}

/// A function that counts its Value, Derivatives and Values calls (`counts[0..3]`).
pub struct CountingFunction<F> {
    pub inner: F,
    pub counts: [u64; 3],
}

impl<F> CountingFunction<F> {
    pub fn new(inner: F) -> Self {
        CountingFunction { inner, counts: [0; 3] }
    }
}

impl<F: FunctionSet> FunctionSet for CountingFunction<F> {
    fn nb_variables(&self) -> i32 {
        self.inner.nb_variables()
    }
    fn nb_equations(&self) -> i32 {
        self.inner.nb_equations()
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        self.counts[0] += 1;
        self.inner.value(x, f)
    }
}
impl<F: FunctionSetWithDerivatives> FunctionSetWithDerivatives for CountingFunction<F> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        self.counts[1] += 1;
        self.inner.derivatives(x, d)
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.counts[2] += 1;
        self.inner.values(x, f, d)
    }
}
impl<'a, F: IWFunction<'a>> IWFunction<'a> for CountingFunction<F> {
    type Dup = F::Dup;
    fn root(&self) -> f64 {
        self.inner.root()
    }
    fn tolerance(&self) -> f64 {
        self.inner.tolerance()
    }
    fn point(&self) -> Pnt {
        self.inner.point()
    }
    fn is_tangent(&mut self) -> Result<bool> {
        self.inner.is_tangent()
    }
    fn direction_3d(&mut self) -> Result<Vec3> {
        self.inner.direction_3d()
    }
    fn direction_2d(&mut self) -> Result<Dir2d> {
        self.inner.direction_2d()
    }
    fn psurface(&self) -> Option<&'a Surface> {
        self.inner.psurface()
    }
    fn set_psurface(&mut self, ps: &'a Surface) {
        self.inner.set_psurface(ps)
    }
    fn take_error(&mut self) -> Option<Error> {
        self.inner.take_error()
    }
    fn duplicate(&self) -> F::Dup {
        self.inner.duplicate()
    }
}

#[inline]
fn chk<'a, F: IWFunction<'a> + ?Sized>(f: &mut F) -> Result<()> {
    match f.take_error() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// `sp.Values(UV, F, D)` with the results dropped (the walk only wants the function's state).
fn values_at<'a, F: IWFunction<'a>>(sp: &mut F, uv: &Vector) -> Result<()> {
    let mut f = Vector::new(1, 1);
    let mut d = Matrix::new(1, 1, 1, 2);
    sp.values(uv, &mut f, &mut d);
    chk(sp)
}

fn uv2(u: f64, v: f64) -> Vector {
    let mut x = Vector::new(1, 2);
    x[1] = u;
    x[2] = v;
    x
}

/// gp_Vec::Normalized with No_Exception (a null vector divides by zero).
#[inline]
fn normalized_nc(v: &Vec3) -> XYZn {
    let d = v.magnitude();
    XYZn(v.x() / d, v.y() / d, v.z() / d)
}
#[derive(Clone, Copy)]
struct XYZn(f64, f64, f64);

/// IntWalk_WalkingData
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WalkingData {
    pub ustart: f64,
    pub vstart: f64,
    pub etat: i32,
}

const DUMMY: WalkingData = WalkingData { ustart: 0.0, vstart: 0.0, etat: -10 };

/// IntPatch_TheIWalking.
#[derive(Clone, Debug)]
pub struct IWalking {
    done: bool,
    seq_single: Vec<PathPoint>,
    fleche: f64,
    pas: f64,
    tolerance: Vector,
    epsilon: f64,
    reversed: bool,
    wd1: Vec<WalkingData>,
    wd2: Vec<WalkingData>,
    nb_multiplicities: Vec<i32>,
    my_s_range_u: BndRange,
    my_s_range_v: BndRange,
    um: f64,
    umx: f64,
    vm: f64,
    vmx: f64,
    previous_point: PntOn2S,
    previousd3d: Vec3,
    previousd2d: Dir2d,
    seq_ajout: Vec<i32>,
    seq_alone: Vec<i32>,
    point_line_line: HashMap<i32, Vec<i32>>,
    lines: Vec<IWLine>,
    to_fill_holes: bool,
}

impl IWalking {
    /// IntPatch_TheIWalking(Epsilon, Deflection, Step, theToFillHoles)
    pub fn new(epsilon: f64, deflection: f64, increment: f64, to_fill_holes: bool) -> IWalking {
        IWalking {
            done: false,
            seq_single: Vec::new(),
            fleche: deflection,
            pas: increment,
            tolerance: Vector::new(1, 2),
            epsilon: epsilon * epsilon,
            reversed: false,
            wd1: Vec::new(),
            wd2: Vec::new(),
            nb_multiplicities: Vec::new(),
            my_s_range_u: BndRange::default(),
            my_s_range_v: BndRange::default(),
            um: 0.0,
            umx: 0.0,
            vm: 0.0,
            vmx: 0.0,
            previous_point: PntOn2S::new(),
            previousd3d: Vec3::default(),
            previousd2d: Dir2d::default(),
            seq_ajout: Vec::new(),
            seq_alone: Vec::new(),
            point_line_line: HashMap::new(),
            lines: Vec::new(),
            to_fill_holes,
        }
    }

    pub fn set_tolerance(&mut self, epsilon: f64, deflection: f64, increment: f64) {
        self.fleche = deflection;
        self.pas = increment;
        self.epsilon = epsilon * epsilon;
    }

    /// Clear: the walking data restart with a dummy entry so that they are indexed from 1. The estimated section
    /// ranges, seqAlone and seqSingle are not cleared (as in OCCT).
    fn clear(&mut self) {
        self.wd1.clear();
        self.wd2.clear();
        self.wd1.push(DUMMY);
        self.wd2.push(DUMMY);
        self.nb_multiplicities.clear();
        self.nb_multiplicities.push(-1);
        self.done = false;
        self.seq_ajout.clear();
        self.lines.clear();
    }

    fn uv_prev(&self) -> (f64, f64) {
        if !self.reversed {
            self.previous_point.parameters_on_s2()
        } else {
            self.previous_point.parameters_on_s1()
        }
    }
    fn uv_of(&self, p: &PntOn2S) -> (f64, f64) {
        if !self.reversed {
            p.parameters_on_s2()
        } else {
            p.parameters_on_s1()
        }
    }
    fn set_point(&self, p: &mut PntOn2S, pt: &Pnt, u: f64, v: f64) {
        p.set_value_on(pt, self.reversed, u, v);
    }

    fn load_path_points(&mut self, pnts1: &[PathPoint], umult: &mut Vec<f64>, vmult: &mut Vec<f64>, with_range: bool) -> Result<()> {
        for path_pnt in pnts1 {
            let mut wd = WalkingData { etat: 1, ..Default::default() };
            if !path_tool::is_passing_pnt(path_pnt) {
                wd.etat = 11;
            }
            if !path_tool::is_tangent(path_pnt) {
                wd.etat += 1;
            }
            if with_range && wd.etat == 2 {
                wd.etat = 11;
            }
            (wd.ustart, wd.vstart) = path_tool::value_2d(path_pnt);
            if with_range {
                self.my_s_range_u.add(wd.ustart);
                self.my_s_range_v.add(wd.vstart);
            }
            self.wd1.push(wd);
            let nb_mult = path_tool::multiplicity(path_pnt);
            self.nb_multiplicities.push(nb_mult);
            for j in 1..=nb_mult {
                let (u, v) = path_tool::parameters(path_pnt, j)?;
                umult.push(u);
                vmult.push(v);
            }
        }
        Ok(())
    }

    fn load_bounds(&mut self, caro: &Surface) {
        self.um = caro.first_u_parameter();
        self.vm = caro.first_v_parameter();
        self.umx = caro.last_u_parameter();
        self.vmx = caro.last_v_parameter();
        if self.umx < self.um {
            std::mem::swap(&mut self.um, &mut self.umx);
        }
        if self.vmx < self.vm {
            std::mem::swap(&mut self.vm, &mut self.vmx);
        }
    }

    /// Perform(Pnts1, Pnts2, Func, S, Reversed): open lines from the path points, then closed lines from the
    /// interior points.
    pub fn perform<'a, F: IWFunction<'a>>(
        &mut self,
        pnts1: &[PathPoint],
        pnts2: &[InteriorPoint],
        func: &mut F,
        caro: &'a Surface,
        reversed: bool,
    ) -> Result<()> {
        let mut rajout = false;
        let nb_pnts1 = pnts1.len();
        let nb_pnts2 = pnts2.len();
        self.clear();
        self.reversed = reversed;
        self.load_bounds(caro);
        let a_step_u = self.pas * (self.umx - self.um);
        let a_step_v = self.pas * (self.vmx - self.vm);

        let mut umult = Vec::new();
        let mut vmult = Vec::new();
        self.load_path_points(pnts1, &mut umult, &mut vmult, true)?;

        for ip in pnts2 {
            let mut wd = WalkingData { etat: 1, ..Default::default() };
            (wd.ustart, wd.vstart) = loop_tool::value_2d(ip);
            self.my_s_range_u.add(wd.ustart);
            self.my_s_range_v.add(wd.vstart);
            if !is_tangent_ext_check(func, wd.ustart, wd.vstart, a_step_u, a_step_v, self.um, self.umx, self.vm, self.vmx)? {
                wd.etat = 13;
            }
            self.wd2.push(wd);
        }

        self.tolerance[1] = caro.u_resolution(precision::confusion())?;
        self.tolerance[2] = caro.v_resolution(precision::confusion())?;

        func.set_psurface(caro);

        let full_u = BndRange::new(self.um, self.umx).unwrap_or_default();
        let full_v = BndRange::new(self.vm, self.vmx).unwrap_or_default();
        if self.my_s_range_u.delta() > smax(self.tolerance[1], precision::p_confusion()) {
            let d = self.my_s_range_u.delta();
            self.my_s_range_u.enlarge(d);
            self.my_s_range_u.common(&full_u);
        } else {
            self.my_s_range_u = full_u;
        }
        if self.my_s_range_v.delta() > smax(self.tolerance[2], precision::p_confusion()) {
            let d = self.my_s_range_v.delta();
            self.my_s_range_v.enlarge(d);
            self.my_s_range_v.common(&full_v);
        } else {
            self.my_s_range_v = full_v;
        }

        if nb_pnts1 != 0 {
            self.compute_open_line(&umult, &vmult, pnts1, func, &mut rajout)?;
        }
        if nb_pnts2 != 0 {
            self.compute_close_line(&umult, &vmult, pnts1, pnts2, func, &mut rajout)?;
        }

        if self.to_fill_holes {
            let max_nb_iter = 10;
            let mut nb_iter = 0;
            while self.seq_alone.len() > 1 && nb_iter < max_nb_iter {
                nb_iter += 1;
                let mut pnts_in_holes = Vec::new();
                let mut copy_seq_alone = self.seq_alone.clone();
                self.fill_pnts_in_holes(func, &mut copy_seq_alone, &mut pnts_in_holes)?;
                self.wd2.clear();
                self.wd2.push(DUMMY);
                for ip in &pnts_in_holes {
                    let mut wd = WalkingData { etat: 13, ..Default::default() };
                    (wd.ustart, wd.vstart) = loop_tool::value_2d(ip);
                    self.wd2.push(wd);
                }
                self.compute_close_line(&umult, &vmult, pnts1, &pnts_in_holes, func, &mut rajout)?;
            }
        }

        for i in 1..=nb_pnts1 {
            if self.wd1[i].etat > 0 {
                self.seq_single.push(pnts1[i - 1].clone());
            }
        }
        self.done = true;
        Ok(())
    }

    /// Perform(Pnts1, Func, S, Reversed): open lines only. OCCT does not call Clear() here, so on a fresh walker its
    /// walking data lack the dummy first entry and the 1-based reads run one past the end (undefined behaviour);
    /// the port restarts the data with the dummy entry as Clear() does. The section ranges stay void.
    pub fn perform_open<'a, F: IWFunction<'a>>(
        &mut self,
        pnts1: &[PathPoint],
        func: &mut F,
        caro: &'a Surface,
        reversed: bool,
    ) -> Result<()> {
        let mut rajout = false;
        let nb_pnts1 = pnts1.len();
        self.reversed = reversed;
        if self.wd1.is_empty() {
            self.wd1.push(DUMMY);
            self.nb_multiplicities.push(-1);
        }
        if self.wd2.is_empty() {
            self.wd2.push(DUMMY);
        }
        let mut umult = Vec::new();
        let mut vmult = Vec::new();
        self.load_path_points(pnts1, &mut umult, &mut vmult, false)?;
        self.tolerance[1] = caro.u_resolution(precision::confusion())?;
        self.tolerance[2] = caro.v_resolution(precision::confusion())?;
        self.load_bounds(caro);
        func.set_psurface(caro);
        if nb_pnts1 != 0 {
            self.compute_open_line(&umult, &vmult, pnts1, func, &mut rajout)?;
        }
        for i in 1..=nb_pnts1 {
            if self.wd1[i].etat > 0 {
                self.seq_single.push(pnts1[i - 1].clone());
            }
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_lines(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_TheIWalking::NbLines"));
        }
        Ok(self.lines.len())
    }
    /// Value(Index), 1-based.
    pub fn value(&self, index: usize) -> Result<&IWLine> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_TheIWalking::Value"));
        }
        index
            .checked_sub(1)
            .and_then(|i| self.lines.get(i))
            .ok_or(Error::OutOfRange("IntPatch_TheIWalking::Value"))
    }
    /// All the lines (for ImpPrm, which takes their LineOn2S over).
    pub fn lines_mut(&mut self) -> &mut [IWLine] {
        &mut self.lines
    }
    pub fn nb_single_pnts(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_TheIWalking::NbSinglePnts"));
        }
        Ok(self.seq_single.len())
    }
    pub fn single_pnt(&self, index: usize) -> Result<&PathPoint> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_TheIWalking::SinglePnt"));
        }
        index
            .checked_sub(1)
            .and_then(|i| self.seq_single.get(i))
            .ok_or(Error::OutOfRange("IntPatch_TheIWalking::SinglePnt"))
    }

    // ---------------------------------------------------------------------------------------------------------
    // IntWalk_IWalking_2.gxx
    // ---------------------------------------------------------------------------------------------------------

    /// Cadrage: frames the next approach point on the domain's bounds, shortening the step and blocking one
    /// parameter when it leaves the domain. Returns true when framed.
    fn cadrage(&self, born_inf: &mut Vector, born_sup: &mut Vector, uvap: &mut Vector, step: &mut f64, step_sign: i32) -> bool {
        let duvx = self.previousd2d.x();
        let duvy = self.previousd2d.y();
        (uvap[1], uvap[2]) = self.uv_prev();
        let ss = step_sign as f64;
        let u1 = uvap[1] + *step * duvx * ss;
        let v1 = uvap[2] + *step * duvy * ss;
        let pc = precision::p_confusion();
        let infu = u1 <= born_inf[1] + pc;
        let supu = u1 >= born_sup[1] - pc;
        let infv = v1 <= born_inf[2] + pc;
        let supv = v1 >= born_sup[2] - pc;

        if !infu && !supu && !infv && !supv {
            uvap[1] = u1;
            uvap[2] = v1;
            return false;
        }
        if (infu || supu) && (infv || supv) {
            let the_step_u = if infu {
                if duvx != 0.0 {
                    ((born_inf[1] - uvap[1]) / duvx).abs()
                } else {
                    *step
                }
            } else if duvx != 0.0 {
                ((born_sup[1] - uvap[1]) / duvx).abs()
            } else {
                *step
            };
            let the_step_v = if infv {
                if duvy != 0.0 {
                    ((born_inf[2] - uvap[2]) / duvy).abs()
                } else {
                    *step
                }
            } else if duvy != 0.0 {
                ((born_sup[2] - uvap[2]) / duvy).abs()
            } else {
                *step
            };
            if the_step_u <= the_step_v {
                *step = the_step_u;
                if infu {
                    uvap[1] = born_inf[1];
                    born_sup[1] = born_inf[1];
                } else {
                    uvap[1] = born_sup[1];
                    born_inf[1] = born_sup[1];
                }
                uvap[2] += *step * duvy * ss;
            } else {
                *step = the_step_v;
                if infv {
                    uvap[2] = born_inf[2];
                    born_sup[2] = born_inf[2];
                } else {
                    uvap[2] = born_sup[2];
                    born_inf[2] = born_sup[2];
                }
                uvap[1] += *step * duvx * ss;
            }
            return true;
        }
        if infu {
            if duvx != 0.0 {
                let a_step = ((born_inf[1] - uvap[1]) / duvx).abs();
                if a_step < *step {
                    *step = a_step;
                }
            }
            born_sup[1] = born_inf[1];
            uvap[1] = born_inf[1];
            uvap[2] += *step * duvy * ss;
            return true;
        }
        if supu {
            if duvx != 0.0 {
                let a_step = ((born_sup[1] - uvap[1]) / duvx).abs();
                if a_step < *step {
                    *step = a_step;
                }
            }
            born_inf[1] = born_sup[1];
            uvap[1] = born_sup[1];
            uvap[2] += *step * duvy * ss;
            return true;
        }
        if infv {
            if duvy != 0.0 {
                let a_step = ((born_inf[2] - uvap[2]) / duvy).abs();
                if a_step < *step {
                    *step = a_step;
                }
            }
            born_sup[2] = born_inf[2];
            uvap[1] += *step * duvx * ss;
            uvap[2] = born_inf[2];
            return true;
        }
        if supv {
            if duvy != 0.0 {
                let a_step = ((born_sup[2] - uvap[2]) / duvy).abs();
                if a_step < *step {
                    *step = a_step;
                }
            }
            born_inf[2] = born_sup[2];
            uvap[1] += *step * duvx * ss;
            uvap[2] = born_sup[2];
            return true;
        }
        true
    }

    /// TestArretPassage for an OPEN line: marks the interior points crossed, then looks for a path point between
    /// the previous point and UV (not yet processed points first, then processed ones).
    fn test_arret_passage_open<'a, F: IWFunction<'a>>(
        &mut self,
        umult: &[f64],
        vmult: &[f64],
        sp: &mut F,
        uv: &mut Vector,
        irang: &mut i32,
    ) -> Result<bool> {
        let tolu = self.tolerance[1];
        let tolv = self.tolerance[2];
        let tolu2 = 10.0 * self.tolerance[1];
        let tolv2 = 10.0 * self.tolerance[2];
        let mut arrive = false;
        let (up, vp) = self.uv_prev();

        for i in 1..self.wd2.len() {
            if self.wd2[i].etat > 0 {
                let utest = self.wd2[i].ustart;
                let vtest = self.wd2[i].vstart;
                let du = uv[1] - utest;
                let dv = uv[2] - vtest;
                let dup = up - utest;
                let dvp = vp - vtest;
                if (du.abs() < tolu2 && dv.abs() < tolv2) || (dup.abs() < tolu2 && dvp.abs() < tolv2) {
                    self.wd2[i].etat = -self.wd2[i].etat;
                } else {
                    let ddu = uv[1] - up;
                    let ddv = uv[2] - vp;
                    let ddd = ddu * ddu + ddv * ddv;
                    let dd1 = du * du + dv * dv;
                    if dd1 <= ddd {
                        let dd2 = dup * dup + dvp * dvp;
                        if dd2 <= ddd && ((du * dup) + (dv * dvp * tolu / tolv) <= 0.0) {
                            self.wd2[i].etat = -self.wd2[i].etat;
                        }
                    }
                }
            }
        }

        let mut i_candidates: Vec<i32> = Vec::new();
        let mut sq_dist_candidates: Vec<f64> = Vec::new();
        let mut l = 1;
        while l <= 2 && !arrive {
            for i in 1..self.wd1.len() {
                let is_to_check = if l == 1 { self.wd1[i].etat > 0 } else { self.wd1[i].etat < 0 };
                if is_to_check {
                    let utest = self.wd1[i].ustart;
                    let vtest = self.wd1[i].vstart;
                    let dup = up - utest;
                    let dvp = vp - vtest;
                    if dup.abs() >= tolu || dvp.abs() >= tolv {
                        let uv1m_utest = uv[1] - utest;
                        let uv2m_vtest = uv[2] - vtest;
                        if ((dup * uv1m_utest + dvp * uv2m_vtest) < 0.0) || (uv1m_utest.abs() < tolu && uv2m_vtest.abs() < tolv) {
                            i_candidates.push(i as i32);
                            sq_dist_candidates.push(dup * dup + dvp * dvp);
                        } else if self.nb_multiplicities[i] > 0 && i_candidates.is_empty() {
                            let mut n = 0;
                            for k in 1..i {
                                n += self.nb_multiplicities[k];
                            }
                            for j in (n + 1)..=(n + self.nb_multiplicities[i]) {
                                let (umj, vmj) = (umult[(j - 1) as usize], vmult[(j - 1) as usize]);
                                if ((up - umj) * (uv[1] - umj) + (vp - vmj) * (uv[2] - vmj) < 0.0)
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
            if !i_candidates.is_empty() {
                let mut min_sq_dist = precision::REAL_LAST;
                for ind in 0..i_candidates.len() {
                    if sq_dist_candidates[ind] < min_sq_dist {
                        min_sq_dist = sq_dist_candidates[ind];
                        *irang = i_candidates[ind];
                    }
                }
                arrive = true;
                uv[1] = self.wd1[*irang as usize].ustart;
                uv[2] = self.wd1[*irang as usize].vstart;
            }
            l += 1;
        }
        Ok(arrive)
    }

    /// TestArretPassage for a CLOSED line started at interior point `index`: marks the interior points crossed,
    /// detects the return to the start, and finds a passing path point (Irang).
    fn test_arret_passage_close(&mut self, umult: &[f64], vmult: &[f64], uv: &Vector, index: i32, irang: &mut i32) -> bool {
        let mut arrive = false;
        let mut tolu = self.tolerance[1];
        let mut tolv = self.tolerance[2];
        let (mut up, mut vp) = self.uv_prev();
        let mut uv1 = uv[1];
        let mut uv2 = uv[2];

        let is_highly_anisotropic = smax(tolu, tolv) > 1000.0 * smin(tolu, tolv);
        let deltau = if self.my_s_range_u.is_void() {
            self.umx - self.um
        } else if is_highly_anisotropic {
            self.my_s_range_u.delta()
        } else {
            smax(self.my_s_range_u.delta(), 1.0)
        };
        let deltav = if self.my_s_range_v.is_void() {
            self.vmx - self.vm
        } else if is_highly_anisotropic {
            self.my_s_range_v.delta()
        } else {
            smax(self.my_s_range_v.delta(), 1.0)
        };

        up /= deltau;
        uv1 /= deltau;
        vp /= deltav;
        uv2 /= deltav;
        tolu /= deltau;
        tolv /= deltav;
        let tolu2 = tolu + tolu;
        let tolv2 = tolv + tolv;

        let d_previous_current = (up - uv1) * (up - uv1) + (vp - uv2) * (vp - uv2);
        for k in 1..self.wd2.len() as i32 {
            let ku = k as usize;
            if self.wd2[ku].etat > 0 {
                let mut utest = self.wd2[ku].ustart;
                let mut vtest = self.wd2[ku].vstart;
                utest /= deltau;
                vtest /= deltav;
                let uv1m_utest = uv1 - utest;
                let uv2m_vtest = uv2 - vtest;
                if (uv1m_utest < tolu2 && uv1m_utest > -tolu2) && (uv2m_vtest < tolv2 && uv2m_vtest > -tolv2) {
                    if index != k {
                        self.wd2[ku].etat = -self.wd2[ku].etat;
                    } else {
                        arrive = true;
                    }
                } else {
                    let upm_utest = up - utest;
                    let vpm_vtest = vp - vtest;
                    let d_previous_start = upm_utest * upm_utest + vpm_vtest * vpm_vtest;
                    let d_current_start = uv1m_utest * uv1m_utest + uv2m_vtest * uv2m_vtest;
                    let scal = upm_utest * uv1m_utest + vpm_vtest * uv2m_vtest;
                    if upm_utest.abs() < tolu && vpm_vtest.abs() < tolv {
                        if index != k {
                            self.wd2[ku].etat = -self.wd2[ku].etat;
                        }
                    } else if scal < 0.0 && (d_previous_start + d_current_start < d_previous_current) {
                        if index == k {
                            arrive = true;
                        } else {
                            self.wd2[ku].etat = -self.wd2[ku].etat;
                        }
                    } else if k != index {
                        // OCCT tests the two distances in two branches with the same body.
                        if d_previous_start < d_previous_current * 0.25 || d_current_start < d_previous_current * 0.25 {
                            self.wd2[ku].etat = -self.wd2[ku].etat;
                        } else {
                            let umid_utest = 0.5 * (uv1 + up) - utest;
                            let vmid_vtest = 0.5 * (uv2 + vp) - vtest;
                            let d_middle_start = umid_utest * umid_utest + vmid_vtest * vmid_vtest;
                            if d_middle_start < d_previous_current * 0.5 {
                                self.wd2[ku].etat = -self.wd2[ku].etat;
                            }
                        }
                    }
                }
            }
        }

        *irang = 0;
        for i in 1..self.wd1.len() {
            if self.wd1[i].etat > 0 && self.wd1[i].etat < 11 {
                let mut utest = self.wd1[i].ustart;
                let mut vtest = self.wd1[i].vstart;
                utest /= deltau;
                vtest /= deltav;
                if ((up - utest) * (uv1 - utest) + (vp - vtest) * (uv2 - vtest) < 0.0)
                    || ((uv1 - utest).abs() < tolu && (uv2 - vtest).abs() < tolv)
                {
                    *irang = i as i32;
                } else if self.nb_multiplicities[i] > 0 {
                    let mut n = 0;
                    for k in 1..i {
                        n += self.nb_multiplicities[k];
                    }
                    for j in (n + 1)..=(n + self.nb_multiplicities[i]) {
                        let umultj = umult[(j - 1) as usize] / deltau;
                        let vmultj = vmult[(j - 1) as usize] / deltav;
                        if ((up - umultj) * (uv1 - umultj) + (vp - vmultj) * (uv2 - vmultj) < 0.0)
                            || ((uv1 - umultj).abs() < tolu && (uv2 - vmultj).abs() < tolv)
                        {
                            *irang = i as i32;
                            break;
                        }
                    }
                }
            }
        }
        arrive
    }

    /// TestArretAjout: a stop on an end of an already computed line (the added points).
    fn test_arret_ajout<'a, F: IWFunction<'a>>(&mut self, sp: &mut F, uv: &mut Vector, irang: &mut i32, psol: &mut PntOn2S) -> Result<bool> {
        let mut arrive = false;
        let (up, vp) = self.uv_prev();
        for i in 0..self.seq_ajout.len() {
            *irang = self.seq_ajout[i];
            if (irang.unsigned_abs() as usize) <= self.lines.len() {
                let line = &self.lines[irang.unsigned_abs() as usize - 1];
                *psol = if *irang > 0 { *line.value(line.nb_points()) } else { *line.value(1) };
                let (u1, v1) = self.uv_of(psol);
                if ((up - u1) * (uv[1] - u1) + (vp - v1) * (uv[2] - v1)) < 0.0
                    || ((uv[1] - u1).abs() < self.tolerance[1] && (uv[2] - v1).abs() < self.tolerance[2])
                {
                    arrive = true;
                    uv[1] = u1;
                    uv[2] = v1;
                    values_at(sp, uv)?;
                    break;
                }
            }
        }
        Ok(arrive)
    }

    fn alone_end(&self, irang: i32) -> PntOn2S {
        let line = &self.lines[irang.unsigned_abs() as usize - 1];
        if irang > 0 {
            *line.value(line.nb_points())
        } else {
            *line.value(1)
        }
    }

    /// FillPntsInHoles: interior points between pairs of lonely line ends (ToFillHoles).
    fn fill_pnts_in_holes<'a, F: IWFunction<'a>>(
        &mut self,
        sp: &mut F,
        copy_seq_alone: &mut [i32],
        pnts_in_holes: &mut Vec<InteriorPoint>,
    ) -> Result<()> {
        let mut born_inf = uv2(self.um, self.vm);
        let mut born_sup = uv2(self.umx, self.vmx);
        self.point_line_line.clear();
        let mut seq_to_remove: Vec<i32> = Vec::new();
        let mut bad_solutions: HashSet<i32> = HashSet::new();
        let len = copy_seq_alone.len();

        let mut i = 1usize;
        while i < len {
            let irang1 = copy_seq_alone[i - 1];
            if irang1 == 0 {
                i += 1;
                continue;
            }
            let mut to_remove = false;
            let point_alone1 = self.alone_end(irang1);
            let p2d1 = point_alone1.value_on_surface(self.reversed);
            let mut min_sq_dist = precision::REAL_LAST;
            let mut min_rang = 0;
            let mut min_index = 0usize;
            for j in (i + 1)..=len {
                let irang2 = copy_seq_alone[j - 1];
                if irang2 == 0 || bad_solutions.contains(&irang2) {
                    continue;
                }
                let point_alone2 = self.alone_end(irang2);
                let p2d2 = point_alone2.value_on_surface(self.reversed);
                let a_sq_dist = p2d1.square_distance(&p2d2);
                if a_sq_dist < min_sq_dist {
                    min_sq_dist = a_sq_dist;
                    min_rang = irang2;
                    min_index = j;
                }
            }
            if min_rang == 0 {
                seq_to_remove.push(irang1);
                bad_solutions.clear();
                i += 1;
                continue;
            }
            if irang1.abs() == min_rang.abs() && self.lines[irang1.unsigned_abs() as usize - 1].nb_points() == 2 {
                seq_to_remove.push(irang1);
                seq_to_remove.push(min_rang);
                copy_seq_alone[i - 1] = 0;
                copy_seq_alone[min_index - 1] = 0;
                bad_solutions.clear();
                i += 1;
                continue;
            }
            let point_alone2 = self.alone_end(min_rang);
            let pnt1 = *point_alone1.value();
            let pnt2 = *point_alone2.value();
            let p2d2 = point_alone2.value_on_surface(self.reversed);
            let min_sq_dist_3d = pnt1.square_distance(&pnt2);
            if min_sq_dist_3d <= self.epsilon
                || ((p2d1.x() - p2d2.x()).abs() <= self.tolerance[1] && (p2d1.y() - p2d2.y()).abs() <= self.tolerance[2])
            {
                to_remove = true;
            } else {
                let uvap = uv2((p2d1.x() + p2d2.x()) / 2.0, (p2d1.y() + p2d2.y()) / 2.0);
                let mut rsnld = FunctionSetRoot::with_tolerance(&*sp, &self.tolerance, 100);
                rsnld.perform_bounded(sp, &uvap, &born_inf, &born_sup, false);
                chk(sp)?;
                let mut ok = false;
                if rsnld.is_done() && sp.root().abs() <= sp.tolerance() && !sp.is_tangent()? {
                    let uv = rsnld.root()?.clone();
                    let pmid = Pnt2d::new(uv[1], uv[2]);
                    let p1p2 = Vec2d::from_points(&p2d1, &p2d2);
                    let p1pmid = Vec2d::from_points(&p2d1, &pmid);
                    let p2pmid = Vec2d::from_points(&p2d2, &pmid);
                    let scal_prod1 = p1p2.dot(&p1pmid);
                    let scal_prod2 = p1p2.dot(&p2pmid);
                    let mut is_pmid_valid = scal_prod1 > 0.0 && scal_prod2 < 0.0;
                    if is_pmid_valid {
                        for iline in 1..=self.lines.len() as i32 {
                            if self.is_point_on_line_2d(&pmid, iline) {
                                is_pmid_valid = false;
                                break;
                            }
                        }
                    }
                    if is_pmid_valid {
                        let d3 = sp.direction_3d()?;
                        let d2 = sp.direction_2d()?;
                        let a_point = InteriorPoint::new(sp.point(), uv[1], uv[2], d3, Vec2d::from_dir(&d2));
                        pnts_in_holes.push(a_point);
                        self.point_line_line.insert(pnts_in_holes.len() as i32, vec![irang1, min_rang]);
                        ok = true;
                    }
                }
                if !ok {
                    bad_solutions.insert(min_rang);
                    // i--; continue: the same i again.
                    continue;
                }
            }
            copy_seq_alone[i - 1] = 0;
            copy_seq_alone[min_index - 1] = 0;
            if to_remove {
                seq_to_remove.push(irang1);
                seq_to_remove.push(min_rang);
            }
            bad_solutions.clear();
            i += 1;
        }
        // The bounds are only read by the solver.
        let _ = (&mut born_inf, &mut born_sup);

        for r in &seq_to_remove {
            if let Some(j) = self.seq_alone.iter().position(|x| x == r) {
                self.seq_alone.remove(j);
            }
        }
        Ok(())
    }

    /// TestArretCadre: stop when framed on a bound, on a processed path point met along the whole current line
    /// (the line is then cut there) or between its last point and UV (Irang < 0: the point must be added).
    fn test_arret_cadre<'a, F: IWFunction<'a>>(
        &mut self,
        umult: &[f64],
        vmult: &[f64],
        line: &mut IWLine,
        sp: &mut F,
        uv: &mut Vector,
        irang: &mut i32,
    ) -> Result<()> {
        let tol1 = self.tolerance[1];
        let tol2 = self.tolerance[2];
        let cut_vec = |x: f64, y: f64| -> Vec2d {
            let mut v = Vec2d::new(x, y);
            if v.x().abs() < tol1 {
                v.set_x(0.0);
            }
            if v.y().abs() < tol2 {
                v.set_y(0.0);
            }
            v
        };
        let mut found = false;
        *irang = 0;
        for i in 1..self.wd1.len() {
            if self.wd1[i].etat < 0 {
                let mut n = 0;
                if self.nb_multiplicities[i] > 0 {
                    for k in 1..i {
                        n += self.nb_multiplicities[k];
                    }
                }
                let nm = self.nb_multiplicities[i];
                let (ws, wv) = (self.wd1[i].ustart, self.wd1[i].vstart);
                let (mut up, mut vp) = self.uv_of(line.value(1));
                let mut nbp = line.nb_points();
                let mut j = 2;
                while j <= nbp {
                    let (uc, vc) = self.uv_of(line.value(j));
                    let a_vec1 = cut_vec(up - ws, vp - wv);
                    let a_vec2 = cut_vec(uc - ws, vc - wv);
                    let scal = a_vec1.dot(&a_vec2);
                    if scal < 0.0 || ((uc - ws).abs() < tol1 && (vc - wv).abs() < tol2) {
                        line.cut(j);
                        nbp = line.nb_points();
                        *irang = i as i32;
                        uv[1] = ws;
                        uv[2] = wv;
                        found = true;
                    } else if nm > 0 {
                        for k in (n + 1)..=(n + nm) {
                            let (umk, vmk) = (umult[(k - 1) as usize], vmult[(k - 1) as usize]);
                            let a_vec1 = cut_vec(up - umk, vp - vmk);
                            let a_vec2 = cut_vec(uc - umk, vc - vmk);
                            let scal = a_vec1.dot(&a_vec2);
                            if scal < 0.0 || ((uc - umk).abs() < tol1 && (vc - vmk).abs() < tol2) {
                                line.cut(j);
                                nbp = line.nb_points();
                                *irang = i as i32;
                                uv[1] = ws;
                                uv[2] = wv;
                                found = true;
                                break;
                            }
                        }
                    }
                    if found {
                        values_at(sp, uv)?;
                        let nbp2 = line.nb_points();
                        let (_, indextg) = line.tangent_vector();
                        if indextg > nbp2 && j > 3 && j <= nbp2 + 1 {
                            let dir3d = sp.direction_3d()?;
                            let dir3d1 = Vec3::from_points(line.value(j - 2).value(), line.value(j - 1).value());
                            let _dot = dir3d.dot(&dir3d1);
                            line.set_tangent_vector(&self.previousd3d, j - 1);
                        }
                        let _ = nbp;
                        return Ok(());
                    }
                    up = uc;
                    vp = vc;
                    j += 1;
                }

                let a_vec1 = cut_vec(up - ws, vp - wv);
                let a_vec2 = cut_vec(uv[1] - ws, uv[2] - wv);
                let scal = a_vec1.dot(&a_vec2);
                if scal < 0.0 || ((uv[1] - ws).abs() < tol1 && (uv[2] - wv).abs() < tol2) {
                    *irang = i as i32;
                    uv[1] = ws;
                    uv[2] = wv;
                    found = true;
                } else if nm > 0 {
                    for jj in (n + 1)..=(n + nm) {
                        let (umj, vmj) = (umult[(jj - 1) as usize], vmult[(jj - 1) as usize]);
                        let a_vec1 = cut_vec(up - umj, vp - vmj);
                        let a_vec2 = cut_vec(uv[1] - umj, uv[2] - vmj);
                        let scal = a_vec1.dot(&a_vec2);
                        if scal < 0.0 || ((uv[1] - umj).abs() < tol1 && (uv[2] - vmj).abs() < tol2) {
                            *irang = i as i32;
                            uv[1] = ws;
                            uv[2] = wv;
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    *irang = -*irang;
                    values_at(sp, uv)?;
                    return Ok(());
                }
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------------------------------------------------------
    // IntWalk_IWalking_5.gxx
    // ---------------------------------------------------------------------------------------------------------

    /// TestDeflection: checks the step (confused points, 3D and 2D angles, tangency, deflection) and computes the
    /// next one.
    #[allow(clippy::too_many_arguments)]
    fn test_deflection<'a, F: IWFunction<'a>>(
        &self,
        sp: &mut F,
        finished: bool,
        uv: &Vector,
        status_precedent: StatusDeflection,
        nb_division: &mut i32,
        step: &mut f64,
        step_sign: i32,
    ) -> Result<StatusDeflection> {
        use StatusDeflection as S;
        let mut a_status = S::OK;
        let (paramu, paramv) = self.uv_prev();
        let du = uv[1] - paramu;
        let dv = uv[2] - paramv;
        let duv = du * du + dv * dv;
        let corde = Vec3::from_points(self.previous_point.value(), &sp.point());
        let norme = corde.square_magnitude();
        let ss = step_sign as f64;
        let (pdx, pdy) = (self.previousd2d.x(), self.previousd2d.y());
        let tol1 = self.tolerance[1];
        let tol2 = self.tolerance[2];

        if (norme <= 4.0 * precision::square_confusion())
            && ((duv <= precision::square_p_confusion()) || (status_precedent != S::OK))
        {
            a_status = S::PointConfondu;
            if status_precedent == S::PasTropGrand {
                return Ok(S::ArretSurPointPrecedent);
            }
        } else {
            let cosi = corde.dot(&self.previousd3d);
            let mut cosi2 = 0.0;
            if cosi * ss >= 0.0 {
                let a_div = self.previousd3d.square_magnitude() * norme;
                if a_div == 0.0 {
                    return Ok(a_status);
                }
                cosi2 = cosi * cosi / a_div;
            }
            if cosi2 < COS_REF_3D {
                *step /= 2.0;
                let step_u = (*step * pdx).abs();
                let step_v = (*step * pdy).abs();
                return Ok(if step_u < tol1 && step_v < tol2 { S::ArretSurPointPrecedent } else { S::PasTropGrand });
            }
        }

        let a_min_tol_u = 0.1 * (*step * pdx).abs();
        let a_min_tol_v = 0.1 * (*step * pdy).abs();
        let a_tol_u = if a_min_tol_u > 0.0 { smin(tol1, a_min_tol_u) } else { tol1 };
        let a_tol_v = if a_min_tol_v > 0.0 { smin(tol2, a_min_tol_v) } else { tol2 };
        if du.abs() < a_tol_u && dv.abs() < a_tol_v {
            return Ok(S::ArretSurPointPrecedent);
        }

        let mut cosi = ss * (du * pdx + dv * pdy);
        if cosi < 0.0 && a_status == S::PointConfondu {
            return Ok(S::ArretSurPointPrecedent);
        }
        let tangent = sp.is_tangent()?;
        if tangent {
            return Ok(S::ArretSurPoint);
        }

        if (*nb_division < MAX_DIVISION) && (a_status != S::PointConfondu) && (status_precedent != S::PointConfondu) {
            let mut cosi2 = cosi * cosi / duv;
            if cosi2 < COS_REF_2D || cosi < 0.0 {
                *step /= 2.0;
                let step_u = (*step * pdx).abs();
                let step_v = (*step * pdy).abs();
                a_status = if step_u < tol1 && step_v < tol2 { S::ArretSurPointPrecedent } else { S::PasTropGrand };
                *nb_division += 1;
                return Ok(a_status);
            }
            let d3 = sp.direction_3d()?;
            cosi = corde.dot(&d3);
            cosi2 = cosi * cosi / d3.square_magnitude() / norme;
            if cosi2 < COS_REF_3D {
                *step /= 2.0;
                let step_u = (*step * pdx).abs();
                let step_v = (*step * pdy).abs();
                return Ok(if step_u < tol1 && step_v < tol2 { S::ArretSurPoint } else { S::PasTropGrand });
            }
            let d2 = sp.direction_2d()?;
            cosi = du * d2.x() + dv * d2.y();
            cosi2 = cosi * cosi / duv;
            if cosi2 < COS_REF_2D || d2.dot(&self.previousd2d) < 0.0 {
                *step /= 2.0;
                let step_u = (*step * pdx).abs();
                let step_v = (*step * pdy).abs();
                return Ok(if step_u < tol1 && step_v < tol2 { S::ArretSurPointPrecedent } else { S::PasTropGrand });
            }
        }

        if !finished {
            let pas_u = self.pas * (self.umx - self.um);
            let pas_v = self.pas * (self.vmx - self.vm);
            if a_status == S::PointConfondu {
                let step_u = smin((1.5 * du).abs(), pas_u);
                let step_v = smin((1.5 * dv).abs(), pas_v);
                let d2dx = pdx.abs();
                let d2dy = pdy.abs();
                if d2dx < tol1 {
                    *step = step_v / d2dy;
                } else if d2dy < tol2 {
                    *step = step_u / d2dx;
                } else {
                    *step = smin(step_u / d2dx, step_v / d2dy);
                }
            } else {
                let d3 = sp.direction_3d()?;
                let a = normalized_nc(&self.previousd3d);
                let b = normalized_nc(&d3);
                let (ex, ey, ez) = (a.0 - b.0, a.1 - b.1, a.2 - b.2);
                let fleche_courante = (ex * ex + ey * ey + ez * ez) * norme / 64.0;
                if fleche_courante <= 0.25 * self.fleche * self.fleche {
                    let d2 = sp.direction_2d()?;
                    let d2dx = d2.x().abs();
                    let d2dy = d2.y().abs();
                    let step_u = smin((1.5 * du).abs(), pas_u);
                    let step_v = smin((1.5 * dv).abs(), pas_v);
                    if d2dx < tol1 {
                        *step = step_v / d2dy;
                    } else if d2dy < tol2 {
                        *step = step_u / d2dx;
                    } else {
                        *step = smin(step_u / d2dx, step_v / d2dy);
                    }
                } else if fleche_courante > self.fleche * self.fleche {
                    *step /= 2.0;
                    let step_u = (*step * pdx).abs();
                    let step_v = (*step * pdy).abs();
                    a_status = if step_u < tol1 && step_v < tol2 { S::ArretSurPointPrecedent } else { S::PasTropGrand };
                } else {
                    let d2 = sp.direction_2d()?;
                    let d2dx = d2.x().abs();
                    let d2dy = d2.y().abs();
                    let step_u = smin((1.5 * du).abs(), pas_u);
                    let step_v = smin((1.5 * dv).abs(), pas_v);
                    if d2dx < tol1 {
                        *step = smin(*step, step_v / d2dy);
                    } else if d2dy < tol2 {
                        *step = smin(*step, step_u / d2dx);
                    } else {
                        *step = smin(*step, smin(step_u / d2dx, step_v / d2dy));
                    }
                }
            }
        }
        Ok(a_status)
    }

    // ---------------------------------------------------------------------------------------------------------
    // IntWalk_IWalking_6.gxx
    // ---------------------------------------------------------------------------------------------------------

    fn add_point_in_current_line(&self, n: i32, path_pnt: &PathPoint, current_line: &mut IWLine) {
        let mut psol = PntOn2S::new();
        let w = &self.wd1[n as usize];
        self.set_point(&mut psol, &path_tool::value_3d(path_pnt), w.ustart, w.vstart);
        current_line.add_point(&psol);
    }

    /// MakeWalkingPoint(Case, U, V, sp, Psol): 1, 2 from the function's last point; 11, 12 after Values(U, V).
    fn make_walking_point<'a, F: IWFunction<'a>>(&self, case: i32, u: f64, v: f64, sp: &mut F, psol: &mut PntOn2S) -> Result<()> {
        if case == 1 || case == 2 {
            self.set_point(psol, &sp.point(), u, v);
            Ok(())
        } else if case == 11 || case == 12 {
            values_at(sp, &uv2(u, v))?;
            self.make_walking_point(case - 10, u, v, sp, psol)
        } else {
            Err(Error::Construction("IntWalk_IWalking::MakeWalkingPoint"))
        }
    }

    /// OpenLine: the closed line becomes open; restart from its first point in the other direction.
    fn open_line<'a, F: IWFunction<'a>>(&mut self, n: i32, psol: &PntOn2S, pnts1: &[PathPoint], sp: &mut F, line: &mut IWLine) -> Result<()> {
        self.previous_point = *line.value(1);
        let (u, v) = self.uv_prev();
        values_at(sp, &uv2(u, v))?;
        self.previousd3d = sp.direction_3d()?;
        self.previousd2d = sp.direction_2d()?;
        if n > 0 {
            let path_pnt = &pnts1[(n - 1) as usize];
            line.add_status_first_pt(false, true, n, path_pnt);
            self.add_point_in_current_line(n, path_pnt, line);
        } else {
            if n < 0 {
                line.add_point(psol);
            }
            line.add_status_first(false, false);
        }
        line.reverse();
        let nb = line.nb_points();
        line.set_tangent_vector(&self.previousd3d.reversed(), nb);
        Ok(())
    }

    fn is_valid_end_point(&mut self, ind_of_point: i32, ind_of_line: i32) -> bool {
        if self.point_line_line.is_empty() {
            return true;
        }
        // PointLineLine(IndOfPoint) on an unbound key raises NoSuchObject in OCCT; never happens on its paths.
        let Some(l) = self.point_line_line.get_mut(&ind_of_point) else {
            return false;
        };
        if let Some(p) = l.iter().position(|&x| x == ind_of_line) {
            l.remove(p);
            return true;
        }
        false
    }

    fn remove_two_end_points(&mut self, ind_of_point: i32) {
        if let Some(l) = self.point_line_line.get(&ind_of_point) {
            let (line1, line2) = (*l.first().unwrap_or(&0), *l.last().unwrap_or(&0));
            let mut iseq = 0;
            while iseq < self.seq_alone.len() {
                if self.seq_alone[iseq] == line1 || self.seq_alone[iseq] == line2 {
                    // seqAlone.Remove(iseq--): the element that slides into the slot is examined next.
                    self.seq_alone.remove(iseq);
                    continue;
                }
                iseq += 1;
            }
        }
    }

    /// IsPointOnLine(P2d, Irang): on a point of line |Irang| or between two consecutive ones (2D, rough).
    fn is_point_on_line_2d(&self, p2d: &Pnt2d, irang: i32) -> bool {
        let a_line = &self.lines[irang.unsigned_abs() as usize - 1];
        let nb = a_line.nb_points();
        for i in 1..=nb {
            let p2d1 = a_line.value(i).value_on_surface(self.reversed);
            if (p2d1.x() - p2d.x()).abs() <= self.tolerance[1] && (p2d1.y() - p2d.y()).abs() <= self.tolerance[2] {
                return true;
            }
            if i < nb {
                let p2d2 = a_line.value(i + 1).value_on_surface(self.reversed);
                let pp1 = Vec2d::from_points(p2d, &p2d1);
                let pp2 = Vec2d::from_points(p2d, &p2d2);
                if pp1.dot(&pp2) < 0.0 {
                    return true;
                }
            }
        }
        false
    }

    /// IsPointOnLine(thePOn2S, ...): projects the point on the nearest segment of each computed line, refines the
    /// projection with the solver and compares the distances.
    fn is_point_on_line_3d<'a, D: IWFunction<'a>>(
        &mut self,
        the_pon2s: &PntOn2S,
        inf: &Vector,
        sup: &Vector,
        solver: &mut FunctionSetRoot,
        the_func: &mut D,
    ) -> Result<bool> {
        let eps = occt_bspl::epsilon(1.0);
        let a_p3d = *the_pon2s.value();
        for a_lidx in 0..self.lines.len() {
            if self.lines[a_lidx].line_mut().is_out_box(&a_p3d) {
                continue;
            }
            let a_l = self.lines[a_lidx].line();
            let mut a_umin = 0.0;
            let mut a_vmin = 0.0;
            let mut a_min_sq_dist = precision::REAL_LAST;
            for a_pt_idx in 1..a_l.nb_points() {
                let a_p1 = a_l.value(a_pt_idx).value();
                let a_p2 = a_l.value(a_pt_idx + 1).value();
                let a_p1p = a_p3d.xyz().subtracted(a_p1.xyz());
                let a_p1p2 = a_p2.xyz().subtracted(a_p1.xyz());
                let a_sq12 = a_p1p2.square_modulus();
                if a_sq12 < gp::resolution() {
                    continue;
                }
                let a_dp = a_p1p.dot(a_p1p2);
                if a_dp < 0.0 || a_dp > a_sq12 {
                    continue;
                }
                let a_sqd = a_p1p.cross_square_magnitude(a_p1p2) / a_sq12;
                if a_sqd < a_min_sq_dist {
                    a_min_sq_dist = a_sqd;
                    let a_l1 = a_dp / a_sq12;
                    let a_l2 = 1.0 - a_l1;
                    if a_l1 < eps || a_l2 < eps {
                        return Ok(true);
                    }
                    let (a_u1, a_v1) = a_l.value(a_pt_idx).parameters_on_surface(self.reversed);
                    let (a_u2, a_v2) = a_l.value(a_pt_idx + 1).parameters_on_surface(self.reversed);
                    a_umin = a_l1 * a_u2 + a_l2 * a_u1;
                    a_vmin = a_l1 * a_v2 + a_l2 * a_v1;
                }
            }
            if a_min_sq_dist > precision::infinite() {
                continue;
            }
            let a_vec_prms = uv2(a_umin, a_vmin);
            solver.perform_bounded(the_func, &a_vec_prms, inf, sup, false);
            chk(the_func)?;
            if !solver.is_done() {
                continue;
            }
            let r = solver.root()?.clone();
            let ps = the_func.psurface().ok_or(Error::Failure("IntWalk_IWalking::IsPointOnLine: no surface"))?;
            let a_pa = ps.value(a_umin, a_vmin)?;
            let a_pb = ps.value(r[1], r[2])?;
            let a_sqd1 = a_pb.square_distance(&a_p3d);
            let a_sqd2 = a_pa.square_distance(&a_pb);
            if a_sqd1 < 4.0 * a_sqd2 {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// IsTangentExtCheck: the function vanishes (within its tolerance) at the four neighbours of (U, V).
#[allow(clippy::too_many_arguments)]
fn is_tangent_ext_check<'a, F: IWFunction<'a>>(
    the_func: &mut F,
    the_u: f64,
    the_v: f64,
    the_step_u: f64,
    the_step_v: f64,
    the_uinf: f64,
    the_usup: f64,
    the_vinf: f64,
    the_vsup: f64,
) -> Result<bool> {
    let a_tol = the_func.tolerance();
    let a_par_u = [smin(the_u + the_step_u, the_usup), smax(the_u - the_step_u, the_uinf), the_u, the_u];
    let a_par_v = [the_v, the_v, smin(the_v + the_step_v, the_vsup), smax(the_v - the_step_v, the_vinf)];
    let mut a_val = Vector::new(1, 1);
    for i in 0..4 {
        let x = uv2(a_par_u[i], a_par_v[i]);
        if !the_func.value(&x, &mut a_val) {
            chk(the_func)?;
            continue;
        }
        if the_func.root().abs() > a_tol {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Direction2d of an interior point as IntSurf_InteriorPointTool gives it.
pub(crate) fn loop_direction_2d(p: &InteriorPoint) -> Result<Dir2d> {
    loop_tool::direction_2d(p)
}
