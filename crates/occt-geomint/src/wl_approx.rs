//! Port of ApproxInt_Approx.gxx as GeomInt_WLApprox.

use crate::error::{Error, Result};
use crate::knot_tools::{build_knots, line_points, Bounded};
use crate::multi_line::MultiLine;
use crate::sv_surfaces::{ImpPrmSvSurfaces, PrmPrmSvSurfaces, SvRef, SvSurfaces};
use occt_approx::app_par_curves::{Constraint, MultiBSpCurve, MultiCurve};
use occt_approx::bspl_compute_line::{BSplComputeLine, ParametrizationType};
use occt_approx::compute_line::{mcurves_to_bspcurve, ComputeLine};
use occt_approx::line_tool::MultiLineTool;
use occt_geom::SurfaceType;
use occt_gp::{Pnt, Pnt2d};
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::quadric::Quadric;
use occt_math::Vector;
use std::cell::RefCell;
use std::rc::Rc;

/// If quantity of points is less than MIN_NB_POINTS_FOR_APPROX then interpolation is used.
const MIN_NB_POINTS_FOR_APPROX: i32 = 5;
const RATIO_TOL: f64 = 1.5;

/// `std::max` NaN semantics: returns `a` unless `b > a`.
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

/// `std::min` NaN semantics: returns `a` unless `b < a`.
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// ComputeTrsf3d
fn compute_trsf_3d(line: &WLine) -> (f64, f64, f64) {
    let nb_pnts = line.nb_pnts();
    let (mut xmin, mut ymin, mut zmin) = (f64::MAX, f64::MAX, f64::MAX);
    for i in 1..=nb_pnts {
        let p = line.point(i).value();
        xmin = cmin(p.x(), xmin);
        ymin = cmin(p.y(), ymin);
        zmin = cmin(p.z(), zmin);
    }
    (-xmin, -ymin, -zmin)
}

/// ComputeTrsf2d
fn compute_trsf_2d(line: &WLine, on_first: bool) -> (f64, f64) {
    let nb_pnts = line.nb_pnts();
    let (mut umin, mut vmin) = (f64::MAX, f64::MAX);
    for i in 1..=nb_pnts {
        let pt = line.point(i);
        let (u, v) = if on_first { pt.parameters_on_s1() } else { pt.parameters_on_s2() };
        umin = cmin(u, umin);
        vmin = cmin(v, vmin);
    }
    (-umin, -vmin)
}

/// ApproxInt_Approx::Parameters
pub fn parameters(line: &MultiLine, first_p: i32, last_p: i32, par: ParametrizationType, the_parameters: &mut Vector) {
    if par == ParametrizationType::ChordLength || par == ParametrizationType::Centripetal {
        let nb_p3d = line.nb_p3d();
        let nb_p2d = line.nb_p2d();
        let my_nb_p3d = if nb_p3d == 0 { 1 } else { nb_p3d } as usize;
        let my_nb_p2d = if nb_p2d == 0 { 1 } else { nb_p2d } as usize;

        the_parameters[first_p] = 0.0;
        let mut tab_p = vec![[0.0f64; 3]; my_nb_p3d];
        let mut tab_pp = vec![[0.0f64; 3]; my_nb_p3d];
        let mut tab_p2d = vec![[0.0f64; 2]; my_nb_p2d];
        let mut tab_pp2d = vec![[0.0f64; 2]; my_nb_p2d];

        let p3_len = nb_p3d.max(0) as usize;
        let p2_len = nb_p2d.max(0) as usize;

        for i in first_p + 1..=last_p {
            line.value(i - 1, &mut tab_p[..p3_len], &mut tab_p2d[..p2_len]);
            line.value(i, &mut tab_pp[..p3_len], &mut tab_pp2d[..p2_len]);
            let mut dist = 0.0;
            for j in 0..p3_len {
                let a_p1 = Pnt::new(tab_p[j][0], tab_p[j][1], tab_p[j][2]);
                let a_p2 = Pnt::new(tab_pp[j][0], tab_pp[j][1], tab_pp[j][2]);
                dist += a_p2.square_distance(&a_p1);
            }
            for j in 0..p2_len {
                let a_p1 = Pnt2d::new(tab_p2d[j][0], tab_p2d[j][1]);
                let a_p2 = Pnt2d::new(tab_pp2d[j][0], tab_pp2d[j][1]);
                dist += a_p2.square_distance(&a_p1);
            }
            dist = dist.sqrt();
            if par == ParametrizationType::ChordLength {
                the_parameters[i] = the_parameters[i - 1] + dist;
            } else {
                the_parameters[i] = the_parameters[i - 1] + dist.sqrt();
            }
        }
        let last_val = the_parameters[last_p];
        for i in first_p..=last_p {
            the_parameters[i] /= last_val;
        }
    } else {
        let denom = (last_p as f64) - (first_p as f64);
        for i in first_p..=last_p {
            the_parameters[i] = ((i as f64) - (first_p as f64)) / denom;
        }
    }
}

#[derive(Clone, Debug)]
struct ApproxData {
    bezier_approx: bool,
    o: [f64; 7],
    approx_xyz: bool,
    approx_u1v1: bool,
    approx_u2v2: bool,
    indicemin: i32,
    indicemax: i32,
    nb_pnt_max: i32,
    parametrization: ParametrizationType,
}

impl Default for ApproxData {
    fn default() -> Self {
        ApproxData {
            bezier_approx: true,
            o: [0.0; 7],
            approx_xyz: true,
            approx_u1v1: true,
            approx_u2v2: true,
            indicemin: 0,
            indicemax: 0,
            nb_pnt_max: 30,
            parametrization: ParametrizationType::ChordLength,
        }
    }
}

/// GeomInt_WLApprox
pub struct WLApprox {
    compute_line: BSplComputeLine,
    compute_line_bezier: ComputeLine,
    bez_seq: Vec<MultiCurve>,
    bez_value: MultiBSpCurve,
    bspl_value: MultiBSpCurve,
    with_tangency: bool,
    tol3d: f64,
    tol2d: f64,
    deg_min: i32,
    deg_max: i32,
    nb_iter_max: i32,
    tol_reached3d: f64,
    tol_reached2d: f64,
    data: ApproxData,
    knots: Vec<i32>,
}

impl Default for WLApprox {
    fn default() -> Self {
        Self::new()
    }
}

impl WLApprox {
    pub fn new() -> Self {
        let mut compute_line = BSplComputeLine::new(4, 8, 0.001, 0.001, 5, true, ParametrizationType::ChordLength, false);
        compute_line.set_continuity(2);
        let compute_line_bezier = ComputeLine::new(4, 8, 0.001, 0.001, 5, true, ParametrizationType::ChordLength, false);
        WLApprox {
            compute_line,
            compute_line_bezier,
            bez_seq: Vec::new(),
            bez_value: MultiBSpCurve::default(),
            bspl_value: MultiBSpCurve::default(),
            with_tangency: true,
            tol3d: 0.001,
            tol2d: 0.001,
            deg_min: 4,
            deg_max: 8,
            nb_iter_max: 5,
            tol_reached3d: 0.0,
            tol_reached2d: 0.0,
            data: ApproxData::default(),
            knots: Vec::new(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_parameters(
        &mut self,
        tol3d: f64,
        tol2d: f64,
        deg_min: i32,
        deg_max: i32,
        nb_iter_max: i32,
        nb_pnt_max: i32,
        approx_with_tangency: bool,
        parametrization: ParametrizationType,
    ) {
        self.data.nb_pnt_max = nb_pnt_max;
        self.with_tangency = approx_with_tangency;
        self.tol3d = tol3d / RATIO_TOL;
        self.tol2d = tol2d / RATIO_TOL;
        self.deg_min = deg_min;
        self.deg_max = deg_max;
        self.nb_iter_max = nb_iter_max;

        self.compute_line.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, true, parametrization, false);
        self.compute_line_bezier.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, true, parametrization, false);

        if !approx_with_tangency {
            self.compute_line.set_constraints(Constraint::PassPoint, Constraint::PassPoint);
            self.compute_line_bezier.set_constraints(Constraint::PassPoint, Constraint::PassPoint);
        }
        self.data.bezier_approx = true;
    }

    /// Perform(theline, ApproxXYZ, ApproxU1V1, ApproxU2V2, indicemin, indicemax)
    #[allow(clippy::too_many_arguments)]
    pub fn perform_line(&mut self, line: &WLine, approx_xyz: bool, approx_u1v1: bool, approx_u2v2: bool, indicemin: i32, indicemax: i32) -> Result<()> {
        self.prepare_ds(approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax);
        let nbpntbez = self.data.indicemax - self.data.indicemin;
        self.data.bezier_approx = nbpntbez >= MIN_NB_POINTS_FOR_APPROX;
        self.fill_data(line);
        self.build_knots(line, None);
        if self.knots.len() == 2 && indicemax - indicemin > 2 * self.data.nb_pnt_max {
            *self.knots.last_mut().unwrap() = (indicemax - indicemin) / 2;
            self.knots.push(indicemax);
        }
        self.compute_line.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, true, self.data.parametrization, false);
        self.compute_line_bezier.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, true, self.data.parametrization, false);
        self.build_curve(line, None)
    }

    /// Perform(Surf1, Surf2, theline, ApproxXYZ, ApproxU1V1, ApproxU2V2, indicemin, indicemax)
    #[allow(clippy::too_many_arguments)]
    pub fn perform(
        &mut self,
        surf1: &Surface,
        surf2: &Surface,
        line: &WLine,
        approx_xyz: bool,
        approx_u1v1: bool,
        approx_u2v2: bool,
        indicemin: i32,
        indicemax: i32,
    ) -> Result<()> {
        self.tol_reached3d = 0.0;
        self.tol_reached2d = 0.0;

        let type_s1 = surf1.get_type()?;
        let type_s2 = surf2.get_type()?;
        let is_quad = |t: SurfaceType| matches!(t, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Sphere | SurfaceType::Cone);
        let is_quadric = is_quad(type_s1) || is_quad(type_s2);

        if is_quadric {
            let mut quad = Quadric::from_plane(&occt_gp::Pln::default());
            let mut second_is_implicit = false;
            match type_s1 {
                SurfaceType::Plane => quad.set_plane(&surf1.plane()?),
                SurfaceType::Cylinder => quad.set_cylinder(&surf1.cylinder()?),
                SurfaceType::Sphere => quad.set_sphere(&surf1.sphere()?),
                SurfaceType::Cone => quad.set_cone(&surf1.cone()?),
                _ => {
                    second_is_implicit = true;
                    match type_s2 {
                        SurfaceType::Plane => quad.set_plane(&surf2.plane()?),
                        SurfaceType::Cylinder => quad.set_cylinder(&surf2.cylinder()?),
                        SurfaceType::Sphere => quad.set_sphere(&surf2.sphere()?),
                        SurfaceType::Cone => quad.set_cone(&surf2.cone()?),
                        _ => {}
                    }
                }
            }
            let psurf = if second_is_implicit { surf1 } else { surf2 };
            return self.perform_imp_prm(&quad, psurf, line, approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax, !second_is_implicit);
        }

        self.prepare_ds(approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax);
        let sv: SvRef<'_> = Rc::new(RefCell::new(SvSurfaces::PrmPrm(PrmPrmSvSurfaces::new(surf1, surf2)?)));
        let nbpntbez = indicemax - indicemin;
        self.data.bezier_approx = nbpntbez >= MIN_NB_POINTS_FOR_APPROX;
        self.fill_data(line);
        let cut = self.data.bezier_approx;
        self.build_knots(line, Some(sv.clone()));
        self.compute_line.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, cut, self.data.parametrization, false);
        self.compute_line_bezier.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, cut, self.data.parametrization, false);
        self.build_curve(line, Some(sv))
    }

    #[allow(clippy::too_many_arguments)]
    fn perform_imp_prm(
        &mut self,
        isurf: &Quadric,
        psurf: &Surface,
        line: &WLine,
        approx_xyz: bool,
        approx_u1v1: bool,
        approx_u2v2: bool,
        indicemin: i32,
        indicemax: i32,
        is_the_quad_first: bool,
    ) -> Result<()> {
        self.prepare_ds(approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax);
        let mut imp_prm = ImpPrmSvSurfaces::new(isurf, psurf, is_the_quad_first);
        let sv_inner = {
            imp_prm.set_use_solver(false);
            imp_prm
        };
        let sv: SvRef<'_> = Rc::new(RefCell::new(SvSurfaces::ImpPrm(sv_inner)));
        let nbpntbez = indicemax - indicemin;
        self.data.bezier_approx = nbpntbez >= MIN_NB_POINTS_FOR_APPROX;
        let cut = self.data.bezier_approx;
        self.fill_data(line);
        self.build_knots(line, Some(sv.clone()));
        self.compute_line.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, cut, self.data.parametrization, false);
        self.compute_line_bezier.init(self.deg_min, self.deg_max, self.tol3d, self.tol2d, self.nb_iter_max, cut, self.data.parametrization, false);
        self.build_curve(line, Some(sv))
    }

    pub fn nb_multi_curves(&self) -> i32 {
        1
    }

    fn update_tol_reached(&mut self) {
        if self.data.bezier_approx {
            let nb_curves = self.compute_line_bezier.nb_multi_curves();
            for i_cur in 1..=nb_curves {
                if let Ok((t3, t2)) = self.compute_line_bezier.error(i_cur) {
                    self.tol_reached3d = cmax(self.tol_reached3d, t3);
                    self.tol_reached2d = cmax(self.tol_reached2d, t2);
                }
            }
        } else {
            let (t3, t2) = self.compute_line.error();
            self.tol_reached3d = t3;
            self.tol_reached2d = t2;
        }
    }

    pub fn tol_reached3d(&self) -> f64 {
        self.tol_reached3d * RATIO_TOL
    }

    pub fn tol_reached2d(&self) -> f64 {
        self.tol_reached2d * RATIO_TOL
    }

    pub fn is_done(&self) -> bool {
        if self.data.bezier_approx {
            self.compute_line_bezier.nb_multi_curves() > 0
        } else {
            self.compute_line.is_tolerance_reached()
        }
    }

    pub fn value(&self, _index: i32) -> &MultiBSpCurve {
        if self.data.bezier_approx {
            &self.bez_value
        } else {
            &self.bspl_value
        }
    }

    pub fn knots(&self) -> &[i32] {
        &self.knots
    }

    pub fn with_tangency(&self) -> bool {
        self.with_tangency
    }

    fn fill_data(&mut self, line: &WLine) {
        if self.data.approx_xyz {
            let (x, y, z) = compute_trsf_3d(line);
            self.data.o[0] = x;
            self.data.o[1] = y;
            self.data.o[2] = z;
        } else {
            self.data.o[0] = 0.0;
            self.data.o[1] = 0.0;
            self.data.o[2] = 0.0;
        }
        if self.data.approx_u1v1 {
            let (u, v) = compute_trsf_2d(line, true);
            self.data.o[3] = u;
            self.data.o[4] = v;
        } else {
            self.data.o[3] = 0.0;
            self.data.o[4] = 0.0;
        }
        if self.data.approx_u2v2 {
            let (u, v) = compute_trsf_2d(line, false);
            self.data.o[5] = u;
            self.data.o[6] = v;
        } else {
            self.data.o[5] = 0.0;
            self.data.o[6] = 0.0;
        }
    }

    fn prepare_ds(&mut self, approx_xyz: bool, approx_u1v1: bool, approx_u2v2: bool, indicemin: i32, indicemax: i32) {
        self.tol_reached3d = 0.0;
        self.tol_reached2d = 0.0;
        self.data.approx_u1v1 = approx_u1v1;
        self.data.approx_u2v2 = approx_u2v2;
        self.data.approx_xyz = approx_xyz;
        self.data.indicemin = indicemin;
        self.data.indicemax = indicemax;
        self.data.parametrization = self.compute_line_bezier.parametrization();
    }

    fn build_knots(&mut self, line: &WLine, sv: Option<SvRef<'_>>) {
        self.knots.clear();
        if !self.data.bezier_approx {
            self.knots.push(self.data.indicemin);
            self.knots.push(self.data.indicemax);
            return;
        }
        let nbp3d = if self.data.approx_xyz { 1 } else { 0 };
        let nbp2d = (if self.data.approx_u1v1 { 1 } else { 0 }) + (if self.data.approx_u2v2 { 1 } else { 0 });
        let test_line = MultiLine::new(
            Rc::new(line.curve().points().to_vec()),
            sv,
            nbp3d,
            nbp2d,
            self.data.approx_u1v1,
            self.data.approx_u2v2,
            self.data.o,
            self.data.approx_u1v1,
            self.data.indicemin,
            self.data.indicemax,
        );
        let (xyz, u1v1, u2v2) = line_points(&test_line, self.data.indicemin, self.data.indicemax, self.data.approx_u1v1);
        let min_nb_pnts = self.data.nb_pnt_max;
        let mut a_pars = Vector::new(self.data.indicemin, self.data.indicemax);
        parameters(&test_line, self.data.indicemin, self.data.indicemax, self.data.parametrization, &mut a_pars);
        let bp = Bounded {
            lower: self.data.indicemin,
            v: a_pars.as_slice().to_vec(),
        };
        self.knots = build_knots(
            &xyz,
            &u1v1,
            &u2v2,
            &bp,
            self.data.approx_xyz,
            self.data.approx_u1v1,
            self.data.approx_u2v2,
            min_nb_pnts,
        );
    }

    fn build_curve(&mut self, line: &WLine, sv: Option<SvRef<'_>>) -> Result<()> {
        if self.data.bezier_approx {
            self.bez_seq.clear();
            self.bez_value = MultiBSpCurve::default();
        }
        let pts = Rc::new(line.curve().points().to_vec());
        let mut kind = 0usize;
        let nbp3d = if self.data.approx_xyz { 1 } else { 0 };
        let nbp2d = (if self.data.approx_u1v1 { 1 } else { 0 }) + (if self.data.approx_u2v2 { 1 } else { 0 });

        let indice3d = 1;
        let mut indice2d1 = 2;
        let mut indice2d2 = 3;
        if !self.data.approx_xyz {
            indice2d1 -= 1;
            indice2d2 -= 1;
        }
        if !self.data.approx_u1v1 {
            indice2d2 -= 1;
        }

        loop {
            let imin = self.knots[kind];
            let imax = self.knots[kind + 1];
            let my_multi_line = MultiLine::new(
                pts.clone(),
                sv.clone(),
                nbp3d,
                nbp2d,
                self.data.approx_u1v1,
                self.data.approx_u2v2,
                self.data.o,
                self.data.approx_u1v1,
                imin,
                imax,
            );

            if self.data.bezier_approx {
                self.compute_line_bezier.perform(&my_multi_line)?;
                if let Some(e) = my_multi_line.take_error() {
                    return Err(e);
                }
                if self.compute_line_bezier.nb_multi_curves() == 0 {
                    return Ok(());
                }
            } else {
                self.compute_line.perform(&my_multi_line)?;
                if let Some(e) = my_multi_line.take_error() {
                    return Err(e);
                }
            }

            self.update_tol_reached();

            if self.data.bezier_approx {
                let nb = self.compute_line_bezier.nb_multi_curves();
                for nbmc in 1..=nb {
                    let mut mc = self.compute_line_bezier.value(nbmc)?.clone();
                    if self.data.approx_xyz {
                        mc.transform(indice3d, -self.data.o[0], 1.0, -self.data.o[1], 1.0, -self.data.o[2], 1.0)?;
                    }
                    if self.data.approx_u1v1 {
                        mc.transform2d(indice2d1, -self.data.o[3], 1.0, -self.data.o[4], 1.0)?;
                    }
                    if self.data.approx_u2v2 {
                        mc.transform2d(indice2d2, -self.data.o[5], 1.0, -self.data.o[6], 1.0)?;
                    }
                    self.bez_seq.push(mc);
                }
                kind += 1;
                if kind >= self.knots.len() - 1 {
                    break;
                }
            } else {
                let mut bsp = self.compute_line.value().clone();
                if self.data.approx_xyz {
                    bsp.curve.transform(indice3d, -self.data.o[0], 1.0, -self.data.o[1], 1.0, -self.data.o[2], 1.0)?;
                }
                if self.data.approx_u1v1 {
                    bsp.curve.transform2d(indice2d1, -self.data.o[3], 1.0, -self.data.o[4], 1.0)?;
                }
                if self.data.approx_u2v2 {
                    bsp.curve.transform2d(indice2d2, -self.data.o[5], 1.0, -self.data.o[6], 1.0)?;
                }
                self.bspl_value = bsp;
                break;
            }
        }

        if self.data.bezier_approx && !self.bez_seq.is_empty() {
            self.bez_value = mcurves_to_bspcurve(&self.bez_seq)?;
        }
        Ok(())
    }
}

/// Helper to make `set_use_solver` accessible inside `sv_surfaces.rs`.
#[allow(dead_code)]
fn _check_sv_err(_e: Error) {}
