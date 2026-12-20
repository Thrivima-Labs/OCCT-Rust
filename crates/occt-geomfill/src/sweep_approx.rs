//! Private port of OCCT 8.0.2 `Approx_SweepFunction` and `Approx_SweepApproximation`
//! (from `ModelingData/TKGeomBase/Approx/`).
//!
//! Follow-up: move to `occt-approx2` so other crates can reuse it.

use occt_approx2::adv_approx::{
    ApproxAFunction, DichoCutting, EvaluatorFunction, PrefAndRec,
};
use occt_geom::Shape;
use occt_gp::{GTrsf2d, Pnt, Pnt2d, Vec2d, Vec3, XYZ};

use crate::{Error, Result};

/// Port of `Approx_SweepFunction`.
pub trait ApproxSweepFunction {
    fn d0(
        &mut self,
        param: f64,
        first: f64,
        last: f64,
        poles: &mut [Pnt],
        poles2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) -> Result<bool>;

    fn d1(
        &mut self,
        _param: f64,
        _first: f64,
        _last: f64,
        _poles: &mut [Pnt],
        _dpoles: &mut [Vec3],
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        _weights: &mut [f64],
        _dweights: &mut [f64],
    ) -> Result<bool> {
        Err(Error::NotImplemented("ApproxSweepFunction::d1"))
    }

    fn d2(
        &mut self,
        _param: f64,
        _first: f64,
        _last: f64,
        _poles: &mut [Pnt],
        _dpoles: &mut [Vec3],
        _d2poles: &mut [Vec3],
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        _d2poles2d: &mut [Vec2d],
        _weights: &mut [f64],
        _dweights: &mut [f64],
        _d2weights: &mut [f64],
    ) -> Result<bool> {
        Err(Error::NotImplemented("ApproxSweepFunction::d2"))
    }

    fn nb_2d_curves(&self) -> i32;
    /// `(nb_poles, nb_knots, degree)`.
    fn section_shape(&self) -> (usize, usize, i32);
    fn knots(&self, tknots: &mut [f64]);
    fn mults(&self, tmults: &mut [i32]);
    fn is_rational(&self) -> bool;
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()>;
    fn set_interval(&mut self, first: f64, last: f64) -> Result<()>;
    fn get_tolerance(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol3d: &mut [f64]);
    fn set_tolerance(&mut self, tol3d: f64, tol2d: f64);
    fn resolution(&self, _index: i32, _tol: f64) -> Result<(f64, f64)> {
        Err(Error::NotImplemented("ApproxSweepFunction::resolution"))
    }
    fn barycentre_of_surf(&mut self) -> Result<Pnt> {
        Err(Error::NotImplemented("ApproxSweepFunction::barycentre_of_surf"))
    }
    fn maximal_section(&self) -> Result<f64> {
        Err(Error::NotImplemented("ApproxSweepFunction::maximal_section"))
    }
    fn get_minimal_weight(&self, _weights: &mut [f64]) -> Result<()> {
        Err(Error::NotImplemented("ApproxSweepFunction::get_minimal_weight"))
    }
}

/// Port of `Approx_SweepApproximation`.
pub struct SweepApproximation<'a> {
    my_func: &'a mut dyn ApproxSweepFunction,
    done: bool,
    num_1dss: usize,
    num_2dss: usize,
    num_3dss: usize,
    udeg: i32,
    vdeg: i32,
    deg2d: i32,
    /// Poles stored row-major with shape `(num_3dss, nb_v_poles)` to match OCCT `tabPoles(1..Num3DSS, 1..aNbPoles)`.
    tab_poles: Vec<Pnt>,
    tab_weights: Vec<f64>,
    nb_v_poles: usize,
    tab_uknots: Vec<f64>,
    tab_vknots: Vec<f64>,
    tab_umults: Vec<i32>,
    tab_vmults: Vec<i32>,
    tab_2d_knots: Vec<f64>,
    tab_2d_mults: Vec<i32>,
    seq_poles2d: Vec<Vec<Pnt2d>>,
    a_affin: Vec<GTrsf2d>,
    translation: XYZ,
    m_error_1d: Vec<f64>,
    a_error_1d: Vec<f64>,
    m_error_3d: Vec<f64>,
    a_error_3d: Vec<f64>,
    tab_2d_error: Vec<f64>,
    ave_2d_error: Vec<f64>,
    c_on_surf_err: Vec<f64>,
    // Eval cache
    my_poles: Vec<Pnt>,
    my_dpoles: Vec<Vec3>,
    my_d2poles: Vec<Vec3>,
    my_weights: Vec<f64>,
    my_dweights: Vec<f64>,
    my_d2weights: Vec<f64>,
    my_poles2d: Vec<Pnt2d>,
    my_dpoles2d: Vec<Vec2d>,
    my_d2poles2d: Vec<Vec2d>,
    my_param: f64,
    my_order: i32,
    first: f64,
    last: f64,
}

impl<'a> SweepApproximation<'a> {
    pub fn new(func: &'a mut dyn ApproxSweepFunction) -> Self {
        Self {
            my_func: func,
            done: false,
            num_1dss: 0,
            num_2dss: 0,
            num_3dss: 0,
            udeg: 0,
            vdeg: 0,
            deg2d: 0,
            tab_poles: Vec::new(),
            tab_weights: Vec::new(),
            nb_v_poles: 0,
            tab_uknots: Vec::new(),
            tab_vknots: Vec::new(),
            tab_umults: Vec::new(),
            tab_vmults: Vec::new(),
            tab_2d_knots: Vec::new(),
            tab_2d_mults: Vec::new(),
            seq_poles2d: Vec::new(),
            a_affin: Vec::new(),
            translation: XYZ::new(0.0, 0.0, 0.0),
            m_error_1d: Vec::new(),
            a_error_1d: Vec::new(),
            m_error_3d: Vec::new(),
            a_error_3d: Vec::new(),
            tab_2d_error: Vec::new(),
            ave_2d_error: Vec::new(),
            c_on_surf_err: Vec::new(),
            my_poles: Vec::new(),
            my_dpoles: Vec::new(),
            my_d2poles: Vec::new(),
            my_weights: Vec::new(),
            my_dweights: Vec::new(),
            my_d2weights: Vec::new(),
            my_poles2d: Vec::new(),
            my_dpoles2d: Vec::new(),
            my_d2poles2d: Vec::new(),
            my_param: 0.0,
            my_order: -1,
            first: 1.0e100,
            last: -1.0e100,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn perform(
        &mut self,
        first: f64,
        last: f64,
        tol3d: f64,
        bound_tol: f64,
        tol2d: f64,
        tol_angular: f64,
        continuity: Shape,
        degmax: i32,
        segmax: i32,
    ) -> Result<()> {
        let mut tol3d_min = tol3d;
        let mut the_3d2d_tol = 0.0;
        let mut cont = continuity;

        // (1) Characteristics of a section
        let (nb_pol_sect, nb_knot_sect, udeg) = self.my_func.section_shape();
        self.udeg = udeg;
        self.num_2dss = self.my_func.nb_2d_curves() as usize;
        self.tab_uknots = vec![0.0; nb_knot_sect];
        self.tab_umults = vec![0; nb_knot_sect];
        self.my_func.knots(&mut self.tab_uknots);
        self.my_func.mults(&mut self.tab_umults);

        // (2) Decomposition into sub-spaces
        self.num_3dss = nb_pol_sect;
        let mut one_d_tol = vec![0.0; self.num_3dss];
        let mut three_d_tol = vec![0.0; self.num_3dss];
        self.my_func.get_tolerance(bound_tol, tol3d, tol_angular, &mut three_d_tol);

        for &t in &three_d_tol {
            if t < tol3d_min {
                tol3d_min = t;
            }
        }

        if self.my_func.is_rational() {
            self.num_1dss = nb_pol_sect;
            let mut wmin = vec![0.0; self.num_1dss];
            self.my_func.get_minimal_weight(&mut wmin)?;
            let size = self.my_func.maximal_section()?;
            self.translation = self.my_func.barycentre_of_surf()?.xyz();
            for ii in 0..self.num_3dss {
                let mut tol = three_d_tol[ii] / 2.0;
                one_d_tol[ii] = tol * wmin[ii] / size;
                tol *= wmin[ii];
                three_d_tol[ii] = tol.max(1.0e-20);
            }
        } else {
            self.num_1dss = 0;
        }

        let two_d_tol: Vec<f64> = if self.num_2dss == 0 {
            self.a_affin.clear();
            Vec::new()
        } else {
            let mut t2d = vec![0.0; self.num_2dss];
            self.a_affin = vec![GTrsf2d::new(); self.num_2dss];
            the_3d2d_tol = 0.9 * bound_tol;
            for ii in 0..self.num_2dss {
                let (tolu, tolv) = self.my_func.resolution((ii + 1) as i32, the_3d2d_tol)?;
                let res = if tolu > tolv {
                    self.a_affin[ii].set_value(1, 1, tolv / tolu)?;
                    tolv
                } else {
                    self.a_affin[ii].set_value(2, 2, tolu / tolv)?;
                    tolu
                };
                t2d[ii] = tol2d.min(res);
            }
            t2d
        };

        // (3) Init eval buffers
        self.my_poles = vec![Pnt::new(0.0, 0.0, 0.0); self.num_3dss];
        self.my_dpoles = vec![Vec3::default(); self.num_3dss];
        self.my_d2poles = vec![Vec3::default(); self.num_3dss];
        self.my_weights = vec![0.0; self.num_3dss];
        self.my_dweights = vec![0.0; self.num_3dss];
        self.my_d2weights = vec![0.0; self.num_3dss];

        if self.num_2dss > 0 {
            self.my_poles2d = vec![Pnt2d::new(0.0, 0.0); self.num_2dss];
            self.my_dpoles2d = vec![Vec2d::default(); self.num_2dss];
            self.my_d2poles2d = vec![Vec2d::default(); self.num_2dss];
            self.c_on_surf_err = vec![0.0; self.num_2dss];
        } else {
            self.my_poles2d.clear();
            self.my_dpoles2d.clear();
            self.my_d2poles2d.clear();
            self.c_on_surf_err.clear();
        }

        // Check continuity supported by my_func
        if cont >= Shape::C2 {
            let b = self.my_func.d2(
                first,
                first,
                last,
                &mut self.my_poles,
                &mut self.my_dpoles,
                &mut self.my_d2poles,
                &mut self.my_poles2d,
                &mut self.my_dpoles2d,
                &mut self.my_d2poles2d,
                &mut self.my_weights,
                &mut self.my_dweights,
                &mut self.my_d2weights,
            )?;
            if !b {
                cont = Shape::C1;
            }
        }
        if cont == Shape::C1 {
            let b = self.my_func.d1(
                first,
                first,
                last,
                &mut self.my_poles,
                &mut self.my_dpoles,
                &mut self.my_poles2d,
                &mut self.my_dpoles2d,
                &mut self.my_weights,
                &mut self.my_dweights,
            )?;
            if !b {
                cont = Shape::C0;
            }
        }

        self.my_func.set_tolerance(tol3d_min / 20.0, tol2d / 20.0);

        let nb_int_c2 = self.my_func.nb_intervals(Shape::C2)?;
        let nb_int_c3 = self.my_func.nb_intervals(Shape::C3)?;

        if nb_int_c3 > 1 {
            let mut p2 = vec![0.0; (nb_int_c2 + 1) as usize];
            self.my_func.intervals(&mut p2, Shape::C2)?;
            let mut p3 = vec![0.0; (nb_int_c3 + 1) as usize];
            self.my_func.intervals(&mut p3, Shape::C3)?;
            let pref = PrefAndRec::new(&p2, &p3, 5.0)?;
            self.approximation(
                &one_d_tol,
                &two_d_tol,
                &three_d_tol,
                the_3d2d_tol,
                first,
                last,
                cont,
                degmax,
                segmax,
                &pref,
            )?;
        } else {
            let dicho = DichoCutting;
            self.approximation(
                &one_d_tol,
                &two_d_tol,
                &three_d_tol,
                the_3d2d_tol,
                first,
                last,
                cont,
                degmax,
                segmax,
                &dicho,
            )?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn approximation(
        &mut self,
        one_d_tol: &[f64],
        two_d_tol: &[f64],
        three_d_tol: &[f64],
        bound_tol: f64,
        first: f64,
        last: f64,
        continuity: Shape,
        degmax: i32,
        segmax: i32,
        cut_tool: &dyn occt_approx2::adv_approx::Cutting,
    ) -> Result<()> {
        let num_1dss = self.num_1dss;
        let num_2dss = self.num_2dss;
        let num_3dss = self.num_3dss;
        let one_d = if num_1dss > 0 { one_d_tol } else { &[] };
        let two_d = if num_2dss > 0 { two_d_tol } else { &[] };
        let mut ev = SweepEval { tool: self };
        let approx = ApproxAFunction::with_cutting(
            num_1dss as i32,
            num_2dss as i32,
            num_3dss as i32,
            one_d,
            two_d,
            three_d_tol,
            first,
            last,
            continuity,
            degmax,
            segmax,
            &mut ev,
            cut_tool,
        )?;
        self.done = approx.has_result();
        if self.done {
            self.vdeg = approx.degree();
            let a_nb_poles = approx.nb_poles() as usize;
            self.nb_v_poles = a_nb_poles;
            self.tab_poles = vec![Pnt::new(0.0, 0.0, 0.0); self.num_3dss * a_nb_poles];
            self.tab_weights = vec![1.0; self.num_3dss * a_nb_poles];

            if self.num_1dss == self.num_3dss {
                for ii in 0..self.num_3dss {
                    let p3 = approx.poles((ii + 1) as i32);
                    let p1 = approx.poles1d((ii + 1) as i32);
                    for jj in 0..a_nb_poles {
                        let wpoid = p1[jj];
                        let mut p = p3[jj].xyz();
                        p.divide(wpoid);
                        p += self.translation;
                        let idx = ii * a_nb_poles + jj;
                        self.tab_poles[idx] = Pnt::from_xyz(p);
                        self.tab_weights[idx] = wpoid;
                    }
                }
            } else {
                for ii in 0..self.num_3dss {
                    let p3 = approx.poles((ii + 1) as i32);
                    for jj in 0..a_nb_poles {
                        self.tab_poles[ii * a_nb_poles + jj] = p3[jj];
                    }
                }
            }

            self.tab_vknots = approx.knots().to_vec();
            self.tab_vmults = approx.multiplicities().to_vec();

            self.seq_poles2d.clear();
            if self.num_2dss > 0 {
                self.deg2d = self.vdeg;
                self.tab_2d_knots = approx.knots().to_vec();
                self.tab_2d_mults = approx.multiplicities().to_vec();
                for ii in 0..self.num_2dss {
                    let trsf_inv = self.a_affin[ii].inverted()?;
                    let mut p2d = approx.poles2d((ii + 1) as i32);
                    for p in &mut p2d {
                        let mut xy = p.xy();
                        trsf_inv.transforms(&mut xy);
                        *p = Pnt2d::from_xy(xy);
                    }
                    self.seq_poles2d.push(p2d);
                }
            }

            self.m_error_3d = approx.max_error_all(3)?.to_vec();
            self.a_error_3d = approx.average_error_all(3)?.to_vec();

            if self.my_func.is_rational() {
                self.m_error_1d = approx.max_error_all(1)?.to_vec();
                self.a_error_1d = approx.average_error_all(1)?.to_vec();
            } else {
                self.m_error_1d.clear();
                self.a_error_1d.clear();
            }

            if self.num_2dss > 0 {
                self.tab_2d_error = approx.max_error_all(2)?.to_vec();
                self.ave_2d_error = approx.average_error_all(2)?.to_vec();
                for ii in 0..self.num_2dss {
                    self.c_on_surf_err[ii] = (self.tab_2d_error[ii] / two_d_tol[ii]) * bound_tol;
                }
            }
        }
        Ok(())
    }

    fn eval(
        &mut self,
        param: f64,
        deriv_req: i32,
        first: f64,
        last: f64,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        let ok = match deriv_req {
            0 => self.eval_d0(param, first, last, result),
            1 => self.eval_d1(param, first, last, result),
            2 => self.eval_d2(param, first, last, result),
            _ => return Ok(2),
        };
        match ok {
            Ok(true) => Ok(0),
            Ok(false) => Ok(1),
            Err(_) => Err(occt_approx2::Error::Construction("SweepApproximation::eval")),
        }
    }

    fn eval_d0(&mut self, param: f64, first: f64, last: f64, result: &mut [f64]) -> Result<bool> {
        let mut ok = true;
        if self.first != first || last != self.last {
            self.my_func.set_interval(first, last)?;
        }
        if param != self.my_param || self.my_order < 0 || self.first != first || last != self.last {
            ok = self.my_func.d0(
                param,
                first,
                last,
                &mut self.my_poles,
                &mut self.my_poles2d,
                &mut self.my_weights,
            )?;
            for ii in 0..self.num_1dss {
                let mut xyz = self.my_poles[ii].xyz();
                xyz.subtract(self.translation);
                xyz.multiply(self.my_weights[ii]);
                self.my_poles[ii] = Pnt::from_xyz(xyz);
            }
            for ii in 0..self.num_2dss {
                let mut xy = self.my_poles2d[ii].xy();
                self.a_affin[ii].transforms(&mut xy);
                self.my_poles2d[ii] = Pnt2d::from_xy(xy);
            }
            self.first = first;
            self.last = last;
            self.my_order = 0;
            self.my_param = param;
        }
        let mut idx = 0;
        for ii in 0..self.num_1dss {
            result[idx] = self.my_weights[ii];
            idx += 1;
        }
        for ii in 0..self.num_2dss {
            result[idx] = self.my_poles2d[ii].x();
            result[idx + 1] = self.my_poles2d[ii].y();
            idx += 2;
        }
        for ii in 0..self.num_3dss {
            result[idx] = self.my_poles[ii].x();
            result[idx + 1] = self.my_poles[ii].y();
            result[idx + 2] = self.my_poles[ii].z();
            idx += 3;
        }
        Ok(ok)
    }

    fn eval_d1(&mut self, param: f64, first: f64, last: f64, result: &mut [f64]) -> Result<bool> {
        let mut ok = true;
        if self.first != first || last != self.last {
            self.my_func.set_interval(first, last)?;
        }
        if param != self.my_param || self.my_order < 1 || self.first != first || last != self.last {
            ok = self.my_func.d1(
                param,
                first,
                last,
                &mut self.my_poles,
                &mut self.my_dpoles,
                &mut self.my_poles2d,
                &mut self.my_dpoles2d,
                &mut self.my_weights,
                &mut self.my_dweights,
            )?;
            for ii in 0..self.num_1dss {
                let mut p = self.my_poles[ii].xyz();
                p.subtract(self.translation);
                let w = self.my_weights[ii];
                let mut dp = self.my_dpoles[ii].multiplied(w);
                dp += Vec3::from_xyz(p).multiplied(self.my_dweights[ii]);
                self.my_dpoles[ii] = dp;
                p.multiply(w);
                self.my_poles[ii] = Pnt::from_xyz(p);
            }
            for ii in 0..self.num_2dss {
                let mut v = self.my_dpoles2d[ii].xy();
                self.a_affin[ii].transforms(&mut v);
                self.my_dpoles2d[ii] = Vec2d::from_xy(v);
                let mut p = self.my_poles2d[ii].xy();
                self.a_affin[ii].transforms(&mut p);
                self.my_poles2d[ii] = Pnt2d::from_xy(p);
            }
            self.first = first;
            self.last = last;
            self.my_order = 1;
            self.my_param = param;
        }
        let mut idx = 0;
        for ii in 0..self.num_1dss {
            result[idx] = self.my_dweights[ii];
            idx += 1;
        }
        for ii in 0..self.num_2dss {
            result[idx] = self.my_dpoles2d[ii].x();
            result[idx + 1] = self.my_dpoles2d[ii].y();
            idx += 2;
        }
        for ii in 0..self.num_3dss {
            result[idx] = self.my_dpoles[ii].x();
            result[idx + 1] = self.my_dpoles[ii].y();
            result[idx + 2] = self.my_dpoles[ii].z();
            idx += 3;
        }
        Ok(ok)
    }

    fn eval_d2(&mut self, param: f64, first: f64, last: f64, result: &mut [f64]) -> Result<bool> {
        let mut ok = true;
        if self.first != first || last != self.last {
            self.my_func.set_interval(first, last)?;
        }
        if param != self.my_param || self.my_order < 2 || self.first != first || last != self.last {
            ok = self.my_func.d2(
                param,
                first,
                last,
                &mut self.my_poles,
                &mut self.my_dpoles,
                &mut self.my_d2poles,
                &mut self.my_poles2d,
                &mut self.my_dpoles2d,
                &mut self.my_d2poles2d,
                &mut self.my_weights,
                &mut self.my_dweights,
                &mut self.my_d2weights,
            )?;
            for ii in 0..self.num_1dss {
                let mut p = self.my_poles[ii].xyz();
                p.subtract(self.translation);
                let w = self.my_weights[ii];
                let dw = self.my_dweights[ii];
                let d2w = self.my_d2weights[ii];
                let mut d2p = self.my_d2poles[ii].multiplied(w);
                d2p += self.my_dpoles[ii].multiplied(2.0 * dw);
                d2p += Vec3::from_xyz(p).multiplied(d2w);
                self.my_d2poles[ii] = d2p;
                let mut dp = self.my_dpoles[ii].multiplied(w);
                dp += Vec3::from_xyz(p).multiplied(dw);
                self.my_dpoles[ii] = dp;
                p.multiply(w);
                self.my_poles[ii] = Pnt::from_xyz(p);
            }
            for ii in 0..self.num_2dss {
                let mut v2 = self.my_d2poles2d[ii].xy();
                self.a_affin[ii].transforms(&mut v2);
                self.my_d2poles2d[ii] = Vec2d::from_xy(v2);
                let mut v1 = self.my_dpoles2d[ii].xy();
                self.a_affin[ii].transforms(&mut v1);
                self.my_dpoles2d[ii] = Vec2d::from_xy(v1);
                let mut p = self.my_poles2d[ii].xy();
                self.a_affin[ii].transforms(&mut p);
                self.my_poles2d[ii] = Pnt2d::from_xy(p);
            }
            self.first = first;
            self.last = last;
            self.my_order = 2;
            self.my_param = param;
        }
        let mut idx = 0;
        for ii in 0..self.num_1dss {
            result[idx] = self.my_d2weights[ii];
            idx += 1;
        }
        for ii in 0..self.num_2dss {
            result[idx] = self.my_d2poles2d[ii].x();
            result[idx + 1] = self.my_d2poles2d[ii].y();
            idx += 2;
        }
        for ii in 0..self.num_3dss {
            result[idx] = self.my_d2poles[ii].x();
            result[idx + 1] = self.my_d2poles[ii].y();
            result[idx + 2] = self.my_d2poles[ii].z();
            idx += 3;
        }
        Ok(ok)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn u_degree(&self) -> i32 {
        self.udeg
    }

    pub fn v_degree(&self) -> i32 {
        self.vdeg
    }

    pub fn surf_poles(&self) -> &[Pnt] {
        &self.tab_poles
    }

    pub fn surf_weights(&self) -> &[f64] {
        &self.tab_weights
    }

    #[allow(dead_code)]
    pub fn nb_u_poles(&self) -> usize {
        self.num_3dss
    }

    pub fn nb_v_poles(&self) -> usize {
        self.nb_v_poles
    }

    pub fn u_knots(&self) -> &[f64] {
        &self.tab_uknots
    }

    pub fn v_knots(&self) -> &[f64] {
        &self.tab_vknots
    }

    pub fn u_mults(&self) -> &[i32] {
        &self.tab_umults
    }

    pub fn v_mults(&self) -> &[i32] {
        &self.tab_vmults
    }

    pub fn max_error_on_surf(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Approx_SweepApproximation"));
        }
        let mut max_err = 0.0f64;
        if self.my_func.is_rational() {
            let mut wmin = vec![0.0; self.num_1dss];
            self.my_func.get_minimal_weight(&mut wmin)?;
            let size = self.my_func.maximal_section()?;
            for ii in 0..self.num_3dss {
                let err = (size * self.m_error_1d[ii] + self.m_error_3d[ii]) / wmin[ii];
                if err > max_err {
                    max_err = err;
                }
            }
        } else {
            for &err in &self.m_error_3d {
                if err > max_err {
                    max_err = err;
                }
            }
        }
        Ok(max_err)
    }

    pub fn curves_2d_degree(&self) -> i32 {
        self.deg2d
    }

    pub fn curves_2d_knots(&self) -> &[f64] {
        &self.tab_2d_knots
    }

    pub fn curves_2d_mults(&self) -> &[i32] {
        &self.tab_2d_mults
    }

    pub fn curve_2d_poles(&self, index: usize) -> &[Pnt2d] {
        &self.seq_poles2d[index]
    }

    pub fn max_2d_error(&self, index: usize) -> f64 {
        self.tab_2d_error[index]
    }
}

struct SweepEval<'a, 'b> {
    tool: &'a mut SweepApproximation<'b>,
}

impl EvaluatorFunction for SweepEval<'_, '_> {
    fn evaluate(
        &mut self,
        _dimension: i32,
        start_end: [f64; 2],
        parameter: f64,
        derivative_request: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        self.tool.eval(parameter, derivative_request, start_end[0], start_end[1], result)
    }
}
