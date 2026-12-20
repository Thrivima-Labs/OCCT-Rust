//! Port of `AppBlend_Approx.hxx`, `AppBlend_AppSurf.gxx`, `AppBlend_AppSurf.lxx`,
//! `GeomFill_AppSurf_0.cxx`, and `GeomFill_AppSweep_0.cxx`.

use occt_approx::app_par_curves::{Constraint, MultiBSpCurve};
use occt_approx::bspl_compute_line::{BSplComputeLine, ParametrizationType};
use occt_approx::compute_line::{mcurves_to_bspcurve, ComputeLine};
use occt_approx::line_tool::{MultiLine, MultiPointConstraint};
use occt_bspl::bsplclib;
use occt_geom::Shape;
use occt_gp::precision::{REAL_FIRST, REAL_LAST, REAL_SMALL};
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3, XYZ};
use occt_math::Vector;

use crate::profiler::GeomFillLine;
use crate::{Error, Result};

/// Trait mirroring `AppBlend_Approx`.
pub trait AppBlendApprox {
    fn is_done(&self) -> bool;
    /// `(udegree, vdegree, nb_u_poles, nb_v_poles, nb_u_knots, nb_v_knots)`.
    fn surf_shape(&self) -> Result<(i32, i32, usize, usize, usize, usize)>;
    fn u_degree(&self) -> i32;
    fn v_degree(&self) -> i32;
    fn nb_u_poles(&self) -> usize;
    fn nb_v_poles(&self) -> usize;
    fn surf_poles(&self) -> &[Pnt];
    fn surf_weights(&self) -> &[f64];
    fn surf_u_knots(&self) -> &[f64];
    fn surf_v_knots(&self) -> &[f64];
    fn surf_u_mults(&self) -> &[i32];
    fn surf_v_mults(&self) -> &[i32];
    fn nb_curves2d(&self) -> usize;
    /// `(degree, nb_poles, nb_knots)` — preserves OCCT quirk returning `nb_u_poles`.
    fn curves2d_shape(&self) -> Result<(i32, usize, usize)>;
    /// 1-based `index`, matching OCCT.
    fn curve2d_poles(&self, index: i32) -> Result<&[Pnt2d]>;
    fn curves2d_knots(&self) -> &[f64];
    fn curves2d_mults(&self) -> &[i32];
    fn tol_reached(&self) -> (f64, f64);
    fn tol_curve_on_surf(&self, index: i32) -> f64;
}

/// Trait for the `TheSectionGenerator` template parameter of `AppBlend_AppSurf`.
pub trait SectionGenerator {
    /// `(nb_u_poles, nb_u_knots, u_degree, nb_poles_2d)`.
    fn get_shape(&self) -> (usize, usize, i32, usize);
    fn knots(&self, tknots: &mut [f64]);
    fn mults(&self, tmults: &mut [i32]);
    fn section_d1(
        &self,
        p: i32,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        poles2d: &mut [Pnt2d],
        dpoles2d: &mut [Vec2d],
        weights: &mut [f64],
        dweights: &mut [f64],
    ) -> Result<bool>;
    fn section(
        &self,
        p: i32,
        poles: &mut [Pnt],
        poles2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) -> Result<()>;
    fn parameter(&self, p: i32) -> f64;
}

/// Port of `AppBlend_AppSurf` (covers both `GeomFill_AppSurf` and `GeomFill_AppSweep`).
/// Poles and weights are stored row-major: `tab_poles[j * nb_v + k]` for 0-based `j` (U) and `k` (V).
#[derive(Clone, Debug)]
pub struct AppSurf {
    done: bool,
    dmin: i32,
    dmax: i32,
    tol3d: f64,
    tol2d: f64,
    nbit: i32,
    udeg: i32,
    vdeg: i32,
    nb_u_poles: usize,
    nb_v_poles: usize,
    knownp: bool,
    tab_poles: Vec<Pnt>,
    tab_weights: Vec<f64>,
    tab_u_knots: Vec<f64>,
    tab_v_knots: Vec<f64>,
    tab_u_mults: Vec<i32>,
    tab_v_mults: Vec<i32>,
    seq_poles2d: Vec<Vec<Pnt2d>>,
    tol3d_reached: f64,
    tol2d_reached: f64,
    paramtype: ParametrizationType,
    continuity: Shape,
    critweights: [f64; 3],
}

impl Default for AppSurf {
    fn default() -> Self {
        Self::new()
    }
}

impl AppSurf {
    pub fn new() -> Self {
        Self {
            done: false,
            dmin: 0,
            dmax: 0,
            tol3d: 0.0,
            tol2d: 0.0,
            nbit: 0,
            udeg: 0,
            vdeg: 0,
            nb_u_poles: 0,
            nb_v_poles: 0,
            knownp: false,
            tab_poles: Vec::new(),
            tab_weights: Vec::new(),
            tab_u_knots: Vec::new(),
            tab_v_knots: Vec::new(),
            tab_u_mults: Vec::new(),
            tab_v_mults: Vec::new(),
            seq_poles2d: Vec::new(),
            tol3d_reached: 0.0,
            tol2d_reached: 0.0,
            paramtype: ParametrizationType::ChordLength,
            continuity: Shape::C2,
            critweights: [0.4, 0.2, 0.4],
        }
    }

    pub fn with_params(
        degmin: i32,
        degmax: i32,
        tol3d: f64,
        tol2d: f64,
        nbit: i32,
        known_parameters: bool,
    ) -> Self {
        let mut s = Self::new();
        s.init(degmin, degmax, tol3d, tol2d, nbit, known_parameters);
        s
    }

    pub fn init(
        &mut self,
        degmin: i32,
        degmax: i32,
        tol3d: f64,
        tol2d: f64,
        nbit: i32,
        known_parameters: bool,
    ) {
        self.done = false;
        self.dmin = degmin;
        self.dmax = degmax;
        self.tol3d = tol3d;
        self.tol2d = tol2d;
        self.nbit = nbit;
        self.knownp = known_parameters;
        self.continuity = Shape::C2;
        self.paramtype = ParametrizationType::ChordLength;
        self.critweights = [0.4, 0.2, 0.4];
    }

    pub fn criterium_weight(&self) -> (f64, f64, f64) {
        (self.critweights[0], self.critweights[1], self.critweights[2])
    }

    pub fn set_criterium_weight(&mut self, w1: f64, w2: f64, w3: f64) -> Result<()> {
        if w1 < 0.0 || w2 < 0.0 || w3 < 0.0 {
            return Err(Error::Domain("AppBlend_AppSurf::SetCriteriumWeight"));
        }
        self.critweights = [w1, w2, w3];
        Ok(())
    }

    pub fn set_continuity(&mut self, cont: Shape) {
        self.continuity = cont;
    }

    pub fn continuity(&self) -> Shape {
        self.continuity
    }

    pub fn set_par_type(&mut self, par_type: ParametrizationType) {
        self.paramtype = par_type;
    }

    pub fn par_type(&self) -> ParametrizationType {
        self.paramtype
    }

    pub fn perform<F: SectionGenerator>(
        &mut self,
        lin: &GeomFillLine,
        f: &F,
        sp_approx: bool,
    ) -> Result<()> {
        self.internal_perform(lin, f, sp_approx, false)
    }

    pub fn perform_smoothing<F: SectionGenerator>(
        &mut self,
        lin: &GeomFillLine,
        f: &F,
    ) -> Result<()> {
        self.internal_perform(lin, f, true, true)
    }

    fn internal_perform<F: SectionGenerator>(
        &mut self,
        lin: &GeomFillLine,
        f: &F,
        sp_approx: bool,
        use_smoothing: bool,
    ) -> Result<()> {
        self.done = false;
        self.seq_poles2d.clear();
        let nb_point = lin.nb_points() as usize;
        if nb_point < 2 {
            return Ok(());
        }
        let mut mult_l = MultiLine::new(nb_point as i32)?;
        let (nb_u_poles, nb_u_knots, udeg, nb_poles_2d) = f.get_shape();
        self.udeg = udeg;
        self.nb_u_poles = nb_u_poles;
        self.tab_u_knots = vec![0.0; nb_u_knots];
        self.tab_u_mults = vec![0i32; nb_u_knots];
        f.knots(&mut self.tab_u_knots);
        f.mults(&mut self.tab_u_mults);

        let mut tab_app_p = vec![Pnt::new(0.0, 0.0, 0.0); nb_u_poles];
        let mut tab_app_v = vec![Vec3::new(0.0, 0.0, 0.0); nb_u_poles];
        let mut tab_p2d = vec![Pnt2d::new(0.0, 0.0); nb_poles_2d.max(1)];
        let mut tab_v2d = vec![Vec2d::new(0.0, 0.0); nb_poles_2d.max(1)];
        let mut tab_w = vec![0.0; nb_u_poles];
        let mut tab_dw = vec![0.0; nb_u_poles];

        let build_mp = |with_deriv: bool,
                        tab_app_p: &[Pnt],
                        tab_app_v: &[Vec3],
                        tab_p2d: &[Pnt2d],
                        tab_v2d: &[Vec2d],
                        tab_w: &[f64],
                        tab_dw: &[f64]|
         -> Result<MultiPointConstraint> {
            let mut p3 = Vec::with_capacity(nb_u_poles);
            let mut p2 = Vec::with_capacity(nb_poles_2d + nb_u_poles);
            for j in 0..nb_poles_2d {
                p2.push([tab_p2d[j].x(), tab_p2d[j].y()]);
            }
            for j in 0..nb_u_poles {
                let p = tab_app_p[j].xyz().multiplied(tab_w[j]);
                p3.push([p.x(), p.y(), p.z()]);
                p2.push([tab_w[j], 0.0]);
            }
            let mut mp = MultiPointConstraint::from_points(p3, p2);
            if with_deriv {
                for j in 0..nb_poles_2d {
                    mp.set_tang2d((j + 1) as i32, [tab_v2d[j].x(), tab_v2d[j].y()])?;
                }
                for j in 0..nb_u_poles {
                    let mut new_dv = XYZ::default();
                    new_dv.set_linear_form_a2(
                        tab_dw[j],
                        tab_app_p[j].xyz(),
                        tab_w[j],
                        tab_app_v[j].xyz(),
                    );
                    mp.set_tang((j + 1) as i32, [new_dv.x(), new_dv.y(), new_dv.z()])?;
                    mp.set_tang2d((nb_poles_2d + j + 1) as i32, [tab_dw[j], 0.0])?;
                }
            }
            Ok(mp)
        };

        let withderiv = f.section_d1(
            lin.point(1),
            &mut tab_app_p,
            &mut tab_app_v,
            &mut tab_p2d,
            &mut tab_v2d,
            &mut tab_w,
            &mut tab_dw,
        )?;
        let cfirst = if withderiv {
            Constraint::TangencyPoint
        } else {
            Constraint::PassPoint
        };
        mult_l.set_value(
            1,
            build_mp(withderiv, &tab_app_p, &tab_app_v, &tab_p2d, &tab_v2d, &tab_w, &tab_dw)?,
        )?;

        for i in 2..nb_point {
            if sp_approx {
                f.section(lin.point(i as i32), &mut tab_app_p, &mut tab_p2d, &mut tab_w)?;
                mult_l.set_value(
                    i as i32,
                    build_mp(false, &tab_app_p, &tab_app_v, &tab_p2d, &tab_v2d, &tab_w, &tab_dw)?,
                )?;
            } else {
                let wd = f.section_d1(
                    lin.point(i as i32),
                    &mut tab_app_p,
                    &mut tab_app_v,
                    &mut tab_p2d,
                    &mut tab_v2d,
                    &mut tab_w,
                    &mut tab_dw,
                )?;
                mult_l.set_value(
                    i as i32,
                    build_mp(wd, &tab_app_p, &tab_app_v, &tab_p2d, &tab_v2d, &tab_w, &tab_dw)?,
                )?;
            }
        }

        let withderiv = f.section_d1(
            lin.point(nb_point as i32),
            &mut tab_app_p,
            &mut tab_app_v,
            &mut tab_p2d,
            &mut tab_v2d,
            &mut tab_w,
            &mut tab_dw,
        )?;
        let clast = if withderiv {
            Constraint::TangencyPoint
        } else {
            Constraint::PassPoint
        };
        mult_l.set_value(
            nb_point as i32,
            build_mp(withderiv, &tab_app_p, &tab_app_v, &tab_p2d, &tab_v2d, &tab_w, &tab_dw)?,
        )?;

        if nb_point == 2 {
            self.dmin = 1;
            if cfirst == Constraint::PassPoint && clast == Constraint::PassPoint {
                self.dmax = 1;
            }
        }

        let mult_c = if !sp_approx {
            let mut theapprox = if self.knownp {
                let mut params = Vector::new(1, nb_point as i32);
                *params.value_mut(1) = 0.0;
                *params.value_mut(nb_point as i32) = 1.0;
                let uf = f.parameter(lin.point(1));
                let ul = f.parameter(lin.point(nb_point as i32)) - uf;
                for i in 2..nb_point {
                    *params.value_mut(i as i32) = (f.parameter(lin.point(i as i32)) - uf) / ul;
                }
                ComputeLine::with_parameters(&params, self.dmin, self.dmax, self.tol3d, self.tol2d, self.nbit, true, true)
            } else {
                ComputeLine::new(self.dmin, self.dmax, self.tol3d, self.tol2d, self.nbit, true, self.paramtype, false)
            };
            theapprox.set_constraints(cfirst, clast);
            theapprox.perform(&mult_l)?;
            theapprox.spline_value()?
        } else if !use_smoothing {
            let use_squares = self.nbit == 0;
            let mut theapprox = BSplComputeLine::new(
                self.dmin,
                self.dmax,
                self.tol3d,
                self.tol2d,
                self.nbit,
                true,
                self.paramtype,
                use_squares,
            );
            let cont = match self.continuity {
                Shape::C0 => 0,
                Shape::C1 => 1,
                Shape::C2 => 2,
                _ => 3,
            };
            theapprox.set_continuity(cont);
            theapprox.set_constraints(cfirst, clast);
            if self.knownp {
                let mut params = Vector::new(1, nb_point as i32);
                *params.value_mut(1) = 0.0;
                *params.value_mut(nb_point as i32) = 1.0;
                let uf = f.parameter(lin.point(1));
                let ul = f.parameter(lin.point(nb_point as i32)) - uf;
                for i in 2..nb_point {
                    *params.value_mut(i as i32) = (f.parameter(lin.point(i as i32)) - uf) / ul;
                }
                theapprox.init(
                    self.dmin,
                    self.dmax,
                    self.tol3d,
                    self.tol2d,
                    self.nbit,
                    true,
                    ParametrizationType::IsoParametric,
                    true,
                );
                theapprox.set_parameters(&params);
            }
            theapprox.perform(&mult_l)?;
            let (mytol3d, mytol2d) = theapprox.error();
            self.tol3d_reached = mytol3d;
            self.tol2d_reached = mytol2d;
            theapprox.value().clone()
        } else {
            return Err(Error::NotImplemented(
                "AppBlend_AppSurf::PerformSmoothing (AppDef_Variational not ported)",
            ));
        };

        self.store_result(&mult_c, nb_u_poles, nb_poles_2d, lin, f, self.knownp && !use_smoothing, None);
        Ok(())
    }

    pub fn perform_with_max_p<F: SectionGenerator>(
        &mut self,
        lin: &GeomFillLine,
        f: &F,
        nb_max_p: i32,
    ) -> Result<()> {
        self.done = false;
        self.seq_poles2d.clear();
        let nb_point_tot = lin.nb_points();
        let (nb_u_poles, nb_u_knots, udeg, nb_poles_2d) = f.get_shape();
        self.udeg = udeg;
        self.nb_u_poles = nb_u_poles;
        self.tab_u_knots = vec![0.0; nb_u_knots];
        self.tab_u_mults = vec![0i32; nb_u_knots];
        f.knots(&mut self.tab_u_knots);
        f.mults(&mut self.tab_u_mults);

        let mut tab_app_p = vec![Pnt::new(0.0, 0.0, 0.0); nb_u_poles];
        let mut tab_app_v = vec![Vec3::new(0.0, 0.0, 0.0); nb_u_poles];
        let mut tab_p2d = vec![Pnt2d::new(0.0, 0.0); nb_poles_2d.max(1)];
        let mut tab_v2d = vec![Vec2d::new(0.0, 0.0); nb_poles_2d.max(1)];
        let mut tab_w = vec![0.0; nb_u_poles];
        let mut tab_dw = vec![0.0; nb_u_poles];

        let (mut x_min, mut y_min, mut z_min) = (REAL_LAST, REAL_LAST, REAL_LAST);
        let (mut dx, mut dy, mut dz) = (REAL_FIRST, REAL_FIRST, REAL_FIRST);
        let mut x2d = vec![REAL_LAST; nb_poles_2d.max(1)];
        let mut y2d = vec![REAL_LAST; nb_poles_2d.max(1)];
        let mut dx2d = vec![REAL_FIRST; nb_poles_2d.max(1)];
        let mut dy2d = vec![REAL_FIRST; nb_poles_2d.max(1)];

        for i in 1..=nb_point_tot {
            f.section_d1(
                lin.point(i),
                &mut tab_app_p,
                &mut tab_app_v,
                &mut tab_p2d,
                &mut tab_v2d,
                &mut tab_w,
                &mut tab_dw,
            )?;
            for p in &tab_app_p {
                if p.x() < x_min { x_min = p.x(); }
                if p.x() > dx { dx = p.x(); }
                if p.y() < y_min { y_min = p.y(); }
                if p.y() > dy { dy = p.y(); }
                if p.z() < z_min { z_min = p.z(); }
                if p.z() > dz { dz = p.z(); }
            }
            for j in 0..nb_poles_2d {
                let p = tab_p2d[j];
                if p.x() < x2d[j] { x2d[j] = p.x(); }
                if p.x() > dx2d[j] { dx2d[j] = p.x(); }
                if p.y() < y2d[j] { y2d[j] = p.y(); }
                if p.y() > dy2d[j] { dy2d[j] = p.y(); }
            }
        }

        let seuil = 1000.0 * self.tol3d;
        let seuil2d = 1000.0 * self.tol2d;
        let scale_pair = |lo: &mut f64, hi: &mut f64, thr: f64| {
            if (*hi - *lo) < thr {
                *hi = 1.0;
                *lo = 0.0;
            } else {
                *hi = 1.0 / (*hi - *lo);
                *lo *= -(*hi);
            }
        };
        scale_pair(&mut x_min, &mut dx, seuil);
        scale_pair(&mut y_min, &mut dy, seuil);
        scale_pair(&mut z_min, &mut dz, seuil);
        for j in 0..nb_poles_2d {
            scale_pair(&mut x2d[j], &mut dx2d[j], seuil2d);
            scale_pair(&mut y2d[j], &mut dy2d[j], seuil2d);
        }

        let mut param_seq = Vec::new();
        if self.knownp {
            param_seq.push(f.parameter(lin.point(1)));
        }

        let mut nbtronc = nb_point_tot / nb_max_p;
        let mut reste = nb_point_tot - (nbtronc * nb_max_p);
        let mut nmax = nb_max_p;
        if nbtronc > 0 && reste > 0 {
            nmax = nb_point_tot / (nbtronc + 1);
            if nmax > (2 * nb_max_p) / 3 {
                nbtronc += 1;
                reste = nb_point_tot - (nbtronc * nmax);
            } else {
                nmax = nb_max_p;
            }
        } else if nbtronc == 0 {
            nbtronc = 1;
            nmax = reste;
            reste = 0;
        }

        let mut troncsize = vec![0i32; nbtronc as usize];
        let mut troncstart = vec![0i32; nbtronc as usize];
        let rab = reste / nbtronc + 1;
        let mut start = 1i32;
        for itronc in 0..nbtronc as usize {
            troncstart[itronc] = start;
            let rabrab = rab.min(reste);
            if reste > 0 {
                reste -= rabrab;
            }
            troncsize[itronc] = nmax + rabrab + 1;
            start += nmax + rabrab;
        }
        troncsize[nbtronc as usize - 1] -= 1;

        let mut concat_curves = Vec::new();
        let mut mytol3d = 0.0f64;
        let mut mytol2d = 0.0f64;

        for itronc in 0..nbtronc as usize {
            let nb_point = troncsize[itronc];
            let st_point = troncstart[itronc];
            let mut mult_l = MultiLine::new(nb_point)?;
            let mut cfirst = Constraint::NoConstraint;
            let mut clast = Constraint::NoConstraint;
            for i in 1..=nb_point {
                let ilin = st_point + i - 1;
                let wd = f.section_d1(
                    lin.point(ilin),
                    &mut tab_app_p,
                    &mut tab_app_v,
                    &mut tab_p2d,
                    &mut tab_v2d,
                    &mut tab_w,
                    &mut tab_dw,
                )?;
                let mut p3 = Vec::with_capacity(nb_u_poles);
                let mut p2 = Vec::with_capacity(nb_poles_2d + nb_u_poles);
                for j in 0..nb_poles_2d {
                    p2.push([dx2d[j] * tab_p2d[j].x() + x2d[j], dy2d[j] * tab_p2d[j].y() + y2d[j]]);
                }
                for j in 0..nb_u_poles {
                    let p = tab_app_p[j].xyz().multiplied(tab_w[j]);
                    p3.push([dx * p.x() + x_min, dy * p.y() + y_min, dz * p.z() + z_min]);
                    p2.push([tab_w[j], 0.0]);
                }
                let mut mp = MultiPointConstraint::from_points(p3, p2);
                if wd {
                    for j in 0..nb_poles_2d {
                        mp.set_tang2d((j + 1) as i32, [dx2d[j] * tab_v2d[j].x(), dy2d[j] * tab_v2d[j].y()])?;
                    }
                    for j in 0..nb_u_poles {
                        let mut new_dv = XYZ::default();
                        new_dv.set_linear_form_a2(
                            tab_dw[j],
                            tab_app_p[j].xyz(),
                            tab_w[j],
                            tab_app_v[j].xyz(),
                        );
                        mp.set_tang((j + 1) as i32, [dx * new_dv.x(), dy * new_dv.y(), dz * new_dv.z()])?;
                        mp.set_tang2d((nb_poles_2d + j + 1) as i32, [tab_dw[j], 0.0])?;
                    }
                    if i == 1 { cfirst = Constraint::TangencyPoint; }
                    else if i == nb_point { clast = Constraint::TangencyPoint; }
                } else {
                    if i == 1 { cfirst = Constraint::PassPoint; }
                    else if i == nb_point { clast = Constraint::PassPoint; }
                }
                mult_l.set_value(i, mp)?;
            }

            if nb_point == 2 {
                self.dmin = 1;
                if cfirst == Constraint::PassPoint && clast == Constraint::PassPoint {
                    self.dmax = 1;
                }
            }

            let mut ufloc = 0.0;
            let mut ulloc = 0.0;
            let mut theapprox = if self.knownp {
                ufloc = f.parameter(lin.point(st_point));
                ulloc = f.parameter(lin.point(st_point + nb_point - 1));
                let mut params = Vector::new(1, nb_point);
                for i in 1..=nb_point {
                    let ilin = st_point + i - 1;
                    *params.value_mut(i) = (f.parameter(lin.point(ilin)) - ufloc) / (ulloc - ufloc);
                }
                ComputeLine::with_parameters(&params, self.dmin, self.dmax, self.tol3d, self.tol2d, self.nbit, true, true)
            } else {
                ComputeLine::new(self.dmin, self.dmax, self.tol3d, self.tol2d, self.nbit, true, ParametrizationType::ChordLength, false)
            };
            theapprox.set_constraints(cfirst, clast);
            theapprox.perform(&mult_l)?;

            let mut pole_dist_seq = Vec::new();
            let mut whole_dist = 0.0;
            let nb_mc = theapprox.nb_multi_curves();
            for index in 1..=nb_mc {
                let mut mucu = theapprox.value(index)?.clone();
                let (t3, t2) = theapprox.error(index)?;
                mytol3d = mytol3d.max(t3 / dx);
                mytol3d = mytol3d.max(t3 / dy);
                mytol3d = mytol3d.max(t3 / dz);
                for j in 1..=nb_u_poles as i32 {
                    mucu.transform(j, -x_min / dx, 1.0 / dx, -y_min / dy, 1.0 / dy, -z_min / dz, 1.0 / dz)?;
                }
                for j in 1..=nb_poles_2d {
                    mucu.transform2d(
                        (j + nb_u_poles) as i32,
                        -x2d[j] / dx2d[j],
                        1.0 / dx2d[j],
                        -y2d[j] / dy2d[j],
                        1.0 / dy2d[j],
                    )?;
                    mytol2d = mytol2d.max(t2 / dx2d[j]);
                    mytol2d = mytol2d.max(t2 / dy2d[j]);
                }
                if self.knownp && nb_mc > 1 {
                    let fp = mucu.pole(index, 1);
                    let lp = mucu.pole(index, mucu.nb_poles());
                    let d = Pnt::new(fp[0], fp[1], fp[2]).distance(&Pnt::new(lp[0], lp[1], lp[2]));
                    pole_dist_seq.push(d);
                    whole_dist += d;
                }
                concat_curves.push(mucu);
            }
            if self.knownp {
                let mut iu = ufloc;
                for &d in pole_dist_seq.iter().take(pole_dist_seq.len().saturating_sub(1)) {
                    iu += d / whole_dist * (ulloc - ufloc);
                    param_seq.push(iu);
                }
                param_seq.push(ulloc);
            }
        }

        self.tol3d_reached = mytol3d;
        self.tol2d_reached = mytol2d;
        let mult_c = mcurves_to_bspcurve(&concat_curves)?;
        let opt_params = if self.knownp { Some(param_seq.as_slice()) } else { None };
        self.store_result(&mult_c, nb_u_poles, nb_poles_2d, lin, f, false, opt_params);
        Ok(())
    }

    fn store_result<F: SectionGenerator>(
        &mut self,
        mult_c: &MultiBSpCurve,
        nb_u_poles: usize,
        nb_poles_2d: usize,
        lin: &GeomFillLine,
        f: &F,
        reparam: bool,
        param_seq: Option<&[f64]>,
    ) {
        self.vdeg = mult_c.degree();
        let nb_v_poles = mult_c.nb_poles() as usize;
        self.nb_v_poles = nb_v_poles;
        self.tab_v_knots = mult_c.knots().to_vec();
        if let Some(pseq) = param_seq {
            if pseq.len() != self.tab_v_knots.len() {
                bsplclib::reparametrize(
                    f.parameter(lin.point(1)),
                    f.parameter(lin.point(lin.nb_points())),
                    &mut self.tab_v_knots,
                );
            } else {
                self.tab_v_knots.copy_from_slice(pseq);
            }
        } else if reparam {
            bsplclib::reparametrize(
                f.parameter(lin.point(1)),
                f.parameter(lin.point(lin.nb_points())),
                &mut self.tab_v_knots,
            );
        }
        self.tab_v_mults = mult_c.multiplicities().to_vec();
        self.tab_poles = vec![Pnt::new(0.0, 0.0, 0.0); nb_u_poles * nb_v_poles];
        self.tab_weights = vec![0.0; nb_u_poles * nb_v_poles];
        for j in 0..nb_u_poles {
            let c3 = mult_c.curve.curve3((j + 1) as i32);
            let cw = mult_c.curve.curve2((j + nb_u_poles + nb_poles_2d + 1) as i32);
            for k in 0..nb_v_poles {
                let w = cw[k][0];
                if w < REAL_SMALL {
                    self.done = false;
                    return;
                }
                let p = Pnt::new(c3[k][0] / w, c3[k][1] / w, c3[k][2] / w);
                self.tab_poles[j * nb_v_poles + k] = p;
                self.tab_weights[j * nb_v_poles + k] = w;
            }
        }
        self.seq_poles2d.clear();
        for j in 0..nb_poles_2d {
            let c2 = mult_c.curve.curve2((nb_u_poles + j + 1) as i32);
            self.seq_poles2d
                .push(c2.into_iter().map(|p| Pnt2d::new(p[0], p[1])).collect());
        }
        self.done = true;
    }
}

impl AppBlendApprox for AppSurf {
    fn is_done(&self) -> bool {
        self.done
    }

    fn surf_shape(&self) -> Result<(i32, i32, usize, usize, usize, usize)> {
        if !self.done {
            return Err(Error::NotDone("AppBlend_AppSurf::SurfShape"));
        }
        Ok((
            self.udeg,
            self.vdeg,
            self.nb_u_poles,
            self.nb_v_poles,
            self.tab_u_knots.len(),
            self.tab_v_knots.len(),
        ))
    }

    fn u_degree(&self) -> i32 {
        self.udeg
    }

    fn v_degree(&self) -> i32 {
        self.vdeg
    }

    fn nb_u_poles(&self) -> usize {
        self.nb_u_poles
    }

    fn nb_v_poles(&self) -> usize {
        self.nb_v_poles
    }

    fn surf_poles(&self) -> &[Pnt] {
        &self.tab_poles
    }

    fn surf_weights(&self) -> &[f64] {
        &self.tab_weights
    }

    fn surf_u_knots(&self) -> &[f64] {
        &self.tab_u_knots
    }

    fn surf_v_knots(&self) -> &[f64] {
        &self.tab_v_knots
    }

    fn surf_u_mults(&self) -> &[i32] {
        &self.tab_u_mults
    }

    fn surf_v_mults(&self) -> &[i32] {
        &self.tab_v_mults
    }

    fn nb_curves2d(&self) -> usize {
        self.seq_poles2d.len()
    }

    fn curves2d_shape(&self) -> Result<(i32, usize, usize)> {
        if !self.done {
            return Err(Error::NotDone("AppBlend_AppSurf::Curves2dShape"));
        }
        if self.seq_poles2d.is_empty() {
            return Err(Error::Domain("AppBlend_AppSurf::Curves2dShape"));
        }
        // Faithful OCCT quirk: returns ColLength() = nb_u_poles.
        Ok((self.vdeg, self.nb_u_poles, self.tab_v_knots.len()))
    }

    fn curve2d_poles(&self, index: i32) -> Result<&[Pnt2d]> {
        if !self.done {
            return Err(Error::NotDone("AppBlend_AppSurf::Curve2dPoles"));
        }
        if index < 1 || index > self.seq_poles2d.len() as i32 {
            return Err(Error::OutOfRange("AppBlend_AppSurf::Curve2dPoles"));
        }
        Ok(&self.seq_poles2d[(index - 1) as usize])
    }

    fn curves2d_knots(&self) -> &[f64] {
        &self.tab_v_knots
    }

    fn curves2d_mults(&self) -> &[i32] {
        &self.tab_v_mults
    }

    fn tol_reached(&self) -> (f64, f64) {
        (self.tol3d_reached, self.tol2d_reached)
    }

    fn tol_curve_on_surf(&self, _index: i32) -> f64 {
        self.tol3d_reached
    }
}
