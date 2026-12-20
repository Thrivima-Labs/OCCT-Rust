//! AppParCurves_ResolConstraint (TKGeomBase/AppParCurves/AppParCurves_ResolConstraint.gxx, instantiated by OCCT
//! as AppDef_ResConstraintOfMyGradientOfCompute and friends): the poles of a Bezier multi-curve moved, by
//! math_Uzawa, the least distance that makes the curve pass through the PassPoint constraints and be parallel to
//! the given tangents at the TangencyPoint constraints (curvature constraints are counted but not built, as in
//! OCCT, whose code for them is commented out). ConstraintDerivative gives the derivative of the constraint matrix
//! along the parameters (and, as in OCCT, rewrites the tangent cross-relation rows of the constraint matrix itself).
//!
//! Faithful quirks: in the cross-relation rows a 3D curve whose tangent is largest along Y reuses the previous T1;
//! the 2D right-hand side reads the multipoint's (i - nb3d)-th 2D point, i the constraint number (only defined when
//! the line has no 3D points and no more PassPoints than 2D points); ConstraintDerivative reads 2D tangents at the
//! curve index k (only defined without 3D points) and leaves IncCol unchanged after 2D curves. OCCT reads out of
//! its arrays in the undefined cases; the port returns `Error::OutOfRange` there.

use crate::error::{Error, Result};
use crate::math_uzawa::Uzawa;
use occt_approx::app_par_curves::{second_derivative_bernstein, ConstraintCouple, MultiCurve, MultiPoint};
use occt_approx::line_tool::MultiLineTool;
use occt_math::{Matrix, Vector};

/// AppParCurves_ResolConstraint
#[derive(Clone, Debug)]
pub struct ResolConstraint {
    done: bool,
    cont: Matrix,
    de_cont: Matrix,
    secont: Vector,
    ctcinv: Matrix,
    vardua: Vector,
    inc_pass: i32,
    inc_tan: i32,
    inc_curv: i32,
    ipas: Vec<i32>,
    itan: Vec<i32>,
    icurv: Vec<i32>,
}

fn counts(constraints: &[ConstraintCouple]) -> (i32, i32, i32) {
    let (mut p, mut t, mut c) = (0, 0, 0);
    for cc in constraints {
        let cons = cc.constraint as i32;
        if cons >= 1 {
            p += 1;
        }
        if cons >= 2 {
            t += 1;
        }
        if cons == 3 {
            c += 1;
        }
    }
    (p, t, c)
}

/// NbConstraints(SSP, FirstPoint, LastPoint, TheConstraints)
pub fn nb_constraints<L: MultiLineTool>(ssp: &L, constraints: &[ConstraintCouple]) -> i32 {
    let (p, t, c) = counts(constraints);
    let ccol = ssp.nb_p3d() * 3 + ssp.nb_p2d() * 2;
    ccol * p + t * (ccol - 1) + 3 * c
}

/// NbColumns(SSP, Deg)
pub fn nb_columns<L: MultiLineTool>(ssp: &L, deg: i32) -> i32 {
    (ssp.nb_p3d() * 3 + ssp.nb_p2d() * 2) * (deg + 1)
}

/// Local copies of OCCT's tabV / tabV2d / tabP / tabP2d (kept between calls, as the arrays are).
struct Tabs {
    v3: Vec<[f64; 3]>,
    v2: Vec<[f64; 2]>,
    p3: Vec<[f64; 3]>,
    p2: Vec<[f64; 2]>,
}

impl Tabs {
    fn new(nb3d: i32, nb2d: i32) -> Tabs {
        let (m3, m2) = (nb3d.max(1) as usize, nb2d.max(1) as usize);
        Tabs { v3: vec![[0.0; 3]; m3], v2: vec![[0.0; 2]; m2], p3: vec![[0.0; 3]; m3], p2: vec![[0.0; 2]; m2] }
    }
    fn tan3<L: MultiLineTool>(&mut self, ssp: &L, npt: i32, k: i32) -> Result<[f64; 3]> {
        ssp.tangency(npt, &mut self.v3, &mut self.v2);
        self.v3.get((k - 1) as usize).copied().ok_or(Error::OutOfRange("AppParCurves_ResolConstraint: tabV"))
    }
    fn tan2<L: MultiLineTool>(&mut self, ssp: &L, npt: i32, k: i32) -> Result<[f64; 2]> {
        ssp.tangency(npt, &mut self.v3, &mut self.v2);
        if k < 1 {
            return Err(Error::OutOfRange("AppParCurves_ResolConstraint: tabV2d"));
        }
        self.v2.get((k - 1) as usize).copied().ok_or(Error::OutOfRange("AppParCurves_ResolConstraint: tabV2d"))
    }
}

impl ResolConstraint {
    /// AppParCurves_ResolConstraint(SSP, SCurv, FirstPoint, LastPoint, TheConstraints, Bern, DerivativeBern,
    /// Tolerance): Bern and DerivativeBern have one row per point (rows FirstPoint..LastPoint).
    #[allow(clippy::too_many_arguments)]
    pub fn new<L: MultiLineTool>(
        ssp: &L,
        scurv: &mut MultiCurve,
        first_point: i32,
        last_point: i32,
        constraints: &[ConstraintCouple],
        bern: &Matrix,
        derivative_bern: &Matrix,
        tolerance: f64,
    ) -> Result<Self> {
        let nbc = nb_constraints(ssp, constraints);
        let ncols = nb_columns(ssp, scurv.nb_poles() - 1);
        let np = (last_point - first_point + 1).max(0) as usize;
        let mut r = ResolConstraint {
            done: false,
            cont: Matrix::with_value(1, nbc, 1, ncols, 0.0),
            de_cont: Matrix::with_value(1, nbc, 1, ncols, 0.0),
            secont: Vector::with_value(1, nbc, 0.0),
            ctcinv: Matrix::new(1, nbc, 1, nbc),
            vardua: Vector::new(1, nbc),
            inc_pass: 0,
            inc_tan: 0,
            inc_curv: 0,
            ipas: vec![0; np],
            itan: vec![0; np],
            icurv: vec![0; np],
        };
        let nb_cu = scurv.nb_curves();
        let def = scurv.nb_poles() - 1;
        let npol = def + 1;
        let npol2 = 2 * npol;
        let (mut t1, mut t2) = (0.0f64, 0.0f64);
        let mut t3: f64;
        let mut tmax;
        let mut ip = 0;
        let mut fc = 0;
        let mut lc = 0;
        for cc in constraints {
            let cons = cc.constraint as i32;
            if cc.index == first_point {
                fc = cons;
            }
            if cc.index == last_point {
                lc = cons;
            }
            if cons >= 1 {
                r.inc_pass += 1;
                *r.ipas.get_mut((r.inc_pass - 1) as usize).ok_or(Error::OutOfRange("ResolConstraint: IPas"))? = cc.index;
            }
            if cons >= 2 {
                r.inc_tan += 1;
                *r.itan.get_mut((r.inc_tan - 1) as usize).ok_or(Error::OutOfRange("ResolConstraint: ITan"))? = cc.index;
            }
            if cons == 3 {
                r.inc_curv += 1;
                *r.icurv.get_mut((r.inc_curv - 1) as usize).ok_or(Error::OutOfRange("ResolConstraint: ICurv"))? = cc.index;
            }
        }
        if r.inc_pass == 0 {
            r.done = true;
            return Ok(r);
        }
        let nb3d = ssp.nb_p3d();
        let nb2d = ssp.nb_p2d();
        let ccol = nb3d * 3 + nb2d * 2;
        let inc_pass = r.inc_pass;
        let inc_tan = r.inc_tan;
        let mut cont_init = Matrix::new(1, inc_pass, 1, npol);
        let mut start = Vector::new(1, ccol * npol);
        // Ibont(k, i): k = 1..NbCu, i = 1..IncTan
        let mut ibont = vec![0i32; (nb_cu.max(0) * inc_tan.max(0)) as usize];
        let ib = |k: i32, i: i32| ((k - 1) * inc_tan + (i - 1)) as usize;
        for i in 1..=inc_pass {
            let npt = r.ipas[(i - 1) as usize];
            for j in 1..=npol {
                cont_init[(i, j)] = bern[(npt, j)];
            }
        }
        for i in 1..=ccol {
            r.cont.set(inc_pass * (i - 1) + 1, inc_pass * i, npol * (i - 1) + 1, npol * i, &cont_init)?;
        }
        let mut tabs = Tabs::new(nb3d, nb2d);
        let mut inc3 = ccol * inc_pass + 1;
        let mut inc_col = 0;
        let mut inc_sec = 0;
        for k in 1..=nb_cu {
            if k <= nb3d {
                for i in 1..=inc_tan {
                    let npt = r.itan[(i - 1) as usize];
                    let v = tabs.tan3(ssp, npt, k)?;
                    (t1, t2, t3) = (v[0], v[1], v[2]);
                    tmax = t1.abs();
                    ibont[ib(k, i)] = 1;
                    if t2.abs() > tmax {
                        tmax = t2.abs();
                        ibont[ib(k, i)] = 2;
                    }
                    if t3.abs() > tmax {
                        tmax = t3.abs();
                        ibont[ib(k, i)] = 3;
                    }
                    let c = &mut r.cont;
                    match ibont[ib(k, i)] {
                        3 => {
                            for j in 1..=npol {
                                let daij = derivative_bern[(npt, j)];
                                c[(inc3, j + npol + inc_col)] = daij * t3 / tmax;
                                c[(inc3, j + npol2 + inc_col)] = -daij * t2 / tmax;
                                c[(inc3 + 1, j + inc_col)] = daij * t3 / tmax;
                                c[(inc3 + 1, j + npol2 + inc_col)] = -daij * t1 / tmax;
                            }
                        }
                        1 => {
                            for j in 1..=npol {
                                let daij = derivative_bern[(npt, j)];
                                c[(inc3, j + inc_col)] = daij * t3 / tmax;
                                c[(inc3, j + npol2 + inc_col)] = -daij * t1 / tmax;
                                c[(inc3 + 1, j + inc_col)] = daij * t2 / tmax;
                                c[(inc3 + 1, j + npol + inc_col)] = -daij * t1 / tmax;
                            }
                        }
                        _ => {
                            for j in 1..=def + 1 {
                                let daij = derivative_bern[(npt, j)];
                                c[(inc3, j + npol + inc_col)] = daij * t3 / tmax;
                                c[(inc3, j + npol2 + inc_col)] = -daij * t2 / tmax;
                                c[(inc3 + 1, j + inc_col)] = daij * t2 / tmax;
                                c[(inc3 + 1, j + npol + inc_col)] = -daij * t1 / tmax;
                            }
                        }
                    }
                    inc3 += 2;
                }
                for i in 1..=inc_pass {
                    ssp.value(r.ipas[(i - 1) as usize], &mut tabs.p3, &mut tabs.p2);
                    let poi = tabs.p3[(k - 1) as usize];
                    r.secont[i + inc_sec] = poi[0];
                    r.secont[i + inc_pass + inc_sec] = poi[1];
                    r.secont[i + 2 * inc_pass + inc_sec] = poi[2];
                }
                inc_sec += 3 * inc_pass;
                for j in 1..=npol {
                    let poi = scurv.value(j).point(k);
                    start[j + inc_col] = poi[0];
                    start[j + npol + inc_col] = poi[1];
                    start[j + npol2 + inc_col] = poi[2];
                }
                inc_col += 3 * npol;
            } else {
                for i in 1..=inc_tan {
                    let npt = r.itan[(i - 1) as usize];
                    let v = tabs.tan2(ssp, npt, k - nb3d)?;
                    t1 = v[0];
                    t2 = v[1];
                    tmax = t1.abs();
                    ibont[ib(k, i)] = 1;
                    if t2.abs() > tmax {
                        ibont[ib(k, i)] = 2;
                    }
                    for j in 1..=npol {
                        let daij = derivative_bern[(npt, j)];
                        r.cont[(inc3, j + inc_col)] = daij * t2;
                        r.cont[(inc3, j + npol + inc_col)] = -daij * t1;
                    }
                    inc3 += 1;
                }
                for i in 1..=inc_pass {
                    ssp.value(r.ipas[(i - 1) as usize], &mut tabs.p3, &mut tabs.p2);
                    // OCCT reads tabP2d(i - nb3d): the constraint number, not the curve.
                    let idx = i - nb3d;
                    if idx < 1 || idx > nb2d.max(1) {
                        return Err(Error::OutOfRange("AppParCurves_ResolConstraint: tabP2d(i - nb3d)"));
                    }
                    let poi = tabs.p2[(idx - 1) as usize];
                    r.secont[i + inc_sec] = poi[0];
                    r.secont[i + inc_pass + inc_sec] = poi[1];
                }
                inc_sec += 2 * inc_pass;
                for j in 1..=npol {
                    let poi = scurv.value(j).point2d(k);
                    start[j + inc_col] = poi[0];
                    start[j + npol + inc_col] = poi[1];
                }
                inc_col += npol2;
            }
        }
        inc3 -= 1;
        for i in 1..=inc_tan {
            inc_col = 0;
            let npt = r.itan[(i - 1) as usize];
            for k in 1..nb_cu {
                inc3 += 1;
                let mut add1 = 0;
                match ibont[ib(k, i)] {
                    1 => {
                        if k <= nb3d {
                            t1 = tabs.tan3(ssp, npt, k)?[0];
                            ip = 3 * npol;
                        } else {
                            t1 = tabs.tan2(ssp, npt, k - nb3d)?[0];
                            ip = 2 * npol;
                        }
                        add1 = 0;
                    }
                    2 => {
                        if k <= nb3d {
                            // OCCT reads the tangent but keeps the previous T1.
                            tabs.tan3(ssp, npt, k)?;
                            ip = 3 * npol;
                        } else {
                            t1 = tabs.tan2(ssp, npt, k - nb3d)?[1];
                            ip = 2 * npol;
                        }
                        add1 = npol;
                    }
                    3 => {
                        t1 = tabs.tan3(ssp, npt, k)?[2];
                        ip = 3 * npol;
                        add1 = 2 * npol;
                    }
                    _ => {}
                }
                let mut add2 = 0;
                match ibont[ib(k + 1, i)] {
                    1 => {
                        t2 = if k + 1 <= nb3d { tabs.tan3(ssp, npt, k + 1)?[0] } else { tabs.tan2(ssp, npt, k + 1 - nb3d)?[0] };
                        add2 = 0;
                    }
                    2 => {
                        t2 = if k + 1 <= nb3d { tabs.tan3(ssp, npt, k + 1)?[1] } else { tabs.tan2(ssp, npt, k + 1 - nb3d)?[1] };
                        add2 = npol;
                    }
                    3 => {
                        t2 = tabs.tan3(ssp, npt, k + 1)?[2];
                        add2 = 2 * npol;
                    }
                    _ => {}
                }
                for j in 1..=npol {
                    let daij = derivative_bern[(npt, j)];
                    r.cont[(inc3, j + inc_col + add1)] = daij * t2;
                    r.cont[(inc3, j + ip + inc_col + add2)] = -daij * t1;
                }
                inc_col += ip;
            }
        }
        let uza = Uzawa::new(&r.cont, &r.secont, &start, tolerance, 1.0e-6, 500)?;
        if !uza.is_done() {
            r.done = false;
            return Ok(r);
        }
        r.ctcinv = uza.inverse_cont()?.clone();
        r.vardua = uza.duale().clone();
        let n = r.ctcinv.row_number();
        for i in 1..=n {
            for j in i..=n {
                r.ctcinv[(i, j)] = r.ctcinv[(j, i)];
            }
        }
        r.done = true;
        let vec_poles = uza.value()?.clone();
        let polinit = if fc >= 1 { 2 } else { 1 };
        let polfin = if lc >= 1 { npol - 1 } else { npol };
        for i in polinit..=polfin {
            inc_col = 0;
            let mut mpol = MultiPoint::new(nb3d, nb2d);
            for k in 1..=nb_cu {
                if k <= nb3d {
                    mpol.set_point(k, [vec_poles[inc_col + i], vec_poles[inc_col + npol + i], vec_poles[inc_col + 2 * npol + i]]);
                    inc_col += 3 * npol;
                } else {
                    mpol.set_point2d(k, [vec_poles[inc_col + i], vec_poles[inc_col + npol + i]]);
                    inc_col += 2 * npol;
                }
            }
            scurv.set_value(i, mpol)?;
        }
        Ok(r)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn constraint_matrix(&self) -> &Matrix {
        &self.cont
    }
    pub fn inverse_matrix(&self) -> &Matrix {
        &self.ctcinv
    }
    pub fn duale(&self) -> &Vector {
        &self.vardua
    }

    /// ConstraintDerivative(SSP, Parameters, Deg, DA)
    pub fn constraint_derivative<L: MultiLineTool>(&mut self, ssp: &L, parameters: &Vector, deg: i32, da: &Matrix) -> Result<&Matrix> {
        let nb3d = ssp.nb_p3d();
        let nb2d = ssp.nb_p2d();
        let nb_cu = nb3d + nb2d;
        let npol = deg + 1;
        let npol2 = 2 * npol;
        let inc_pass = self.inc_pass;
        let inc_tan = self.inc_tan;
        let mut ibont = vec![0i32; (nb_cu.max(0) * inc_tan.max(0)) as usize];
        let ib = |k: i32, i: i32| ((k - 1) * inc_tan + (i - 1)) as usize;
        let mut decinit = Matrix::new(1, inc_pass.max(1), 1, npol);
        let mut dda = Vector::new(1, npol);
        let ccol = nb3d * 3 + nb2d * 2;
        let mut tabs = Tabs::new(nb3d, nb2d);
        self.de_cont.init(0.0);
        for i in 1..=inc_pass {
            let npt = self.ipas[(i - 1) as usize];
            for j in 1..=npol {
                decinit[(i, j)] = da[(npt, j)];
            }
        }
        for i in 1..=ccol {
            self.de_cont.set(inc_pass * (i - 1) + 1, inc_pass * i, npol * (i - 1) + 1, npol * i, &decinit)?;
        }
        let mut inc3 = ccol * inc_pass + 1;
        let mut inc_col = 0;
        for k in 1..=nb_cu {
            if k <= nb3d {
                for i in 1..=inc_tan {
                    let npt = self.itan[(i - 1) as usize];
                    let v = tabs.tan3(ssp, npt, k)?;
                    let (t1, t2, t3) = (v[0], v[1], v[2]);
                    let mut tmax = t1.abs();
                    ibont[ib(k, i)] = 1;
                    if t2.abs() > tmax {
                        tmax = t2.abs();
                        ibont[ib(k, i)] = 2;
                    }
                    if t3.abs() > tmax {
                        tmax = t3.abs();
                        ibont[ib(k, i)] = 3;
                    }
                    second_derivative_bernstein(parameters[npt], &mut dda);
                    let d = &mut self.de_cont;
                    match ibont[ib(k, i)] {
                        3 => {
                            for j in 1..=npol {
                                let x = dda[j];
                                d[(inc3, j + npol + inc_col)] = x * t3 / tmax;
                                d[(inc3, j + npol2 + inc_col)] = -x * t2 / tmax;
                                d[(inc3 + 1, j + inc_col)] = x * t3 / tmax;
                                d[(inc3 + 1, j + npol2 + inc_col)] = -x * t1 / tmax;
                            }
                        }
                        1 => {
                            for j in 1..=npol {
                                let x = dda[j];
                                d[(inc3, j + inc_col)] = x * t3 / tmax;
                                d[(inc3, j + npol2 + inc_col)] = -x * t1 / tmax;
                                d[(inc3 + 1, j + inc_col)] = x * t2 / tmax;
                                d[(inc3 + 1, j + npol + inc_col)] = -x * t1 / tmax;
                            }
                        }
                        _ => {
                            for j in 1..=npol {
                                let x = dda[j];
                                d[(inc3, j + npol + inc_col)] = x * t3 / tmax;
                                d[(inc3, j + npol2 + inc_col)] = -x * t2 / tmax;
                                d[(inc3 + 1, j + inc_col)] = x * t2 / tmax;
                                d[(inc3 + 1, j + npol + inc_col)] = -x * t1 / tmax;
                            }
                        }
                    }
                    inc3 += 2;
                }
                inc_col += 3 * npol;
            } else {
                for i in 1..=inc_tan {
                    let npt = self.itan[(i - 1) as usize];
                    second_derivative_bernstein(parameters[npt], &mut dda);
                    // OCCT reads tabV2d(k), k the curve index.
                    let v = tabs.tan2(ssp, npt, k)?;
                    let (t1, t2) = (v[0], v[1]);
                    ibont[ib(k, i)] = 1;
                    if t2.abs() > t1.abs() {
                        ibont[ib(k, i)] = 2;
                    }
                    for j in 1..=npol {
                        let x = dda[j];
                        self.de_cont[(inc3, j + inc_col)] = x * t2;
                        self.de_cont[(inc3, j + npol + inc_col)] = -x * t1;
                    }
                    inc3 += 1;
                }
            }
        }
        inc3 -= 1;
        for i in 1..=inc_tan {
            inc_col = 0;
            let npt = self.itan[(i - 1) as usize];
            second_derivative_bernstein(parameters[npt], &mut dda);
            for k in 1..nb_cu {
                inc3 += 1;
                let (t1, ip, col1) = match ibont[ib(k, i)] {
                    1 => {
                        if k <= nb3d {
                            (tabs.tan3(ssp, npt, k)?[0], 3 * npol, 0)
                        } else {
                            (tabs.tan2(ssp, npt, k)?[0], 2 * npol, 0)
                        }
                    }
                    2 => {
                        if k <= nb3d {
                            (tabs.tan3(ssp, npt, k)?[1], 3 * npol, npol)
                        } else {
                            (tabs.tan2(ssp, npt, k)?[1], 2 * npol, npol)
                        }
                    }
                    _ => (tabs.tan3(ssp, npt, k)?[2], 3 * npol, 2 * npol),
                };
                let (t2, col2) = match ibont[ib(k + 1, i)] {
                    1 => (if k + 1 <= nb3d { tabs.tan3(ssp, npt, k + 1)?[0] } else { tabs.tan2(ssp, npt, k + 1)?[0] }, 0),
                    2 => (if k + 1 <= nb3d { tabs.tan3(ssp, npt, k + 1)?[1] } else { tabs.tan2(ssp, npt, k + 1)?[1] }, npol),
                    3 => (tabs.tan3(ssp, npt, k + 1)?[2], 2 * npol),
                    _ => {
                        // Ibont is 1, 2 or 3; OCCT's else-if chain writes nothing otherwise.
                        continue;
                    }
                };
                for j in 1..=npol {
                    let x = dda[j];
                    // OCCT writes these rows into Cont, not DeCont.
                    self.cont[(inc3, j + col1 + inc_col)] = x * t2;
                    self.cont[(inc3, j + ip + col2 + inc_col)] = -x * t1;
                }
                inc_col += ip;
            }
        }
        Ok(&self.de_cont)
    }
}
