//! Port of `IntTools_FaceFace.{hxx,cxx}` (OCCT 8.0.2).

use std::sync::Arc;

use occt_approx::app_par_curves::MultiBSpCurve;
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_bnd::BndBox2d;
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    BSplineCurve, Circle, Curve, CurveType, Ellipse, GeomAdaptorSurface, GeomCurve, GeomSurface,
    HCurve, Hyperbola, Line, Parabola, Surface, SurfaceType, TrimmedCurve,
};
use occt_geomint::check_bspline::{check_and_fix_tangent_2d, check_and_fix_tangent_3d};
use occt_geomint::knot_tools::define_par_type;
use occt_geomint::{IntSS, LineConstructor, WLApprox};
use occt_gp::{elclib, elslib, precision, Dir2d, Lin2d, Pnt, Pnt2d};
use occt_intana::{QuadQuadGeo, ResultType as AnaResultType};
use occt_intss::adaptor::topol_tool::TopolTool as BaseTopolTool;
use occt_intss::intpatch::intersection::{define_uv_max_step, Intersection};
use occt_intss::intpatch::line::Line as PatchLine;
use occt_intss::intsurf::pnt_on_2s::PntOn2S;
use occt_intss::intsurf::quadric::Quadric;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Orientation, ShapeEnum, State};

use crate::context::Context;
use crate::curve::Curve3d;
use crate::error::{Error, Result};
use crate::helpers::{cmax, cmin};
use crate::pnt_on_face::{PntOn2Faces, PntOnFace};
use crate::tools::Tools;
use crate::wline_tool::WLineTool;

/// Intersects the underlying surfaces of two faces (`IntTools_FaceFace`).
pub struct FaceFace {
    my_is_done: bool,
    my_intersector: Intersection,
    my_l_construct: LineConstructor,
    my_hs1: Option<GeomAdaptorSurface>,
    my_hs2: Option<GeomAdaptorSurface>,
    my_approx: bool,
    my_approx1: bool,
    my_approx2: bool,
    my_tol_approx: f64,
    my_tol_f1: f64,
    my_tol_f2: f64,
    my_tol: f64,
    my_fuzzy_value: f64,
    my_seq_of_curve: Vec<Curve3d>,
    my_tangent_faces: bool,
    my_face1: Option<Face>,
    my_face2: Option<Face>,
    my_pnts: Vec<PntOn2Faces>,
    my_list_of_pnts: Vec<PntOn2S>,
}

impl Default for FaceFace {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceFace {
    pub fn new() -> Self {
        Self {
            my_is_done: false,
            my_intersector: Intersection::new(),
            my_l_construct: LineConstructor::new(),
            my_hs1: None,
            my_hs2: None,
            my_approx: true,
            my_approx1: true,
            my_approx2: true,
            my_tol_approx: 1.0e-7,
            my_tol_f1: 0.0,
            my_tol_f2: 0.0,
            my_tol: 0.0,
            my_fuzzy_value: precision::confusion(),
            my_seq_of_curve: Vec::new(),
            my_tangent_faces: false,
            my_face1: None,
            my_face2: None,
            my_pnts: Vec::new(),
            my_list_of_pnts: Vec::new(),
        }
    }

    pub fn set_parameters(
        &mut self,
        approx_curves: bool,
        compute_curve_on_s1: bool,
        compute_curve_on_s2: bool,
        approx_tolerance: f64,
    ) {
        self.my_approx = approx_curves;
        self.my_approx1 = compute_curve_on_s1;
        self.my_approx2 = compute_curve_on_s2;
        self.my_tol_approx = approx_tolerance;
    }

    #[inline]
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.my_fuzzy_value = cmax(fuzz, precision::confusion());
    }

    #[inline]
    pub fn fuzzy_value(&self) -> f64 {
        self.my_fuzzy_value
    }

    pub fn set_list(&mut self, list: Vec<PntOn2S>) {
        self.my_list_of_pnts = list;
    }

    #[inline]
    pub fn is_done(&self) -> bool {
        self.my_is_done
    }

    pub fn lines(&self) -> Result<&[Curve3d]> {
        if !self.my_is_done {
            return Err(Error::NotDone("IntTools_FaceFace::Lines() => not done"));
        }
        Ok(&self.my_seq_of_curve)
    }

    #[inline]
    pub fn points(&self) -> &[PntOn2Faces] {
        &self.my_pnts
    }

    #[inline]
    pub fn face1(&self) -> Option<&Face> {
        self.my_face1.as_ref()
    }

    #[inline]
    pub fn face2(&self) -> Option<&Face> {
        self.my_face2.as_ref()
    }

    #[inline]
    pub fn tangent_faces(&self) -> bool {
        self.my_tangent_faces
    }

    pub fn perform(&mut self, f1: &Face, f2: &Face, ctx: &mut Context) -> Result<()> {
        self.my_seq_of_curve.clear();
        self.my_pnts.clear();
        self.my_is_done = false;
        self.my_tangent_faces = false;

        let bas1 = ctx.surface_adaptor(f1)?.clone();
        let bas2 = ctx.surface_adaptor(f2)?.clone();
        let mut type1 = bas1.to_surface().get_type()?;
        let mut type2 = bas2.to_surface().get_type()?;

        let b_reverse = sort_types(type1, type2);
        let (face1, face2) = if b_reverse {
            std::mem::swap(&mut type1, &mut type2);
            for p2s in &mut self.my_list_of_pnts {
                let (u1, v1, u2, v2) = p2s.parameters();
                p2s.set_params(u2, v2, u1, v1);
            }
            std::mem::swap(&mut self.my_approx1, &mut self.my_approx2);
            (f2.clone(), f1.clone())
        } else {
            (f1.clone(), f2.clone())
        };
        self.my_face1 = Some(face1.clone());
        self.my_face2 = Some(face2.clone());

        let s1 = bt::surface_transformed(&face1)?
            .ok_or(Error::NoSuchObject("FaceFace: null surface 1"))?;
        let s2 = bt::surface_transformed(&face2)?
            .ok_or(Error::NoSuchObject("FaceFace: null surface 2"))?;

        let fuzz = self.my_fuzzy_value / 2.0;
        self.my_tol_f1 = bt::tolerance_face(&face1) + fuzz;
        self.my_tol_f2 = bt::tolerance_face(&face2) + fuzz;
        self.my_tol = self.my_tol_f1 + self.my_tol_f2;
        let tol_arc = self.my_tol;
        let mut tol_tang = tol_arc;

        let is_f1_quad = matches!(
            type1,
            SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Torus
        );
        let is_f2_quad = matches!(
            type2,
            SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Torus
        );

        // Plane / Plane fast analytic path
        if type1 == SurfaceType::Plane && type2 == SurfaceType::Plane {
            let (u1, u2, v1, v2) = ctx.uv_bounds(&face1)?;
            let hs1 = GeomAdaptorSurface::with_bounds(&s1, u1, u2, v1, v2, 0.0, 0.0)?;
            let (u1, u2, v1, v2) = ctx.uv_bounds(&face2)?;
            let hs2 = GeomAdaptorSurface::with_bounds(&s2, u1, u2, v1, v2, 0.0, 0.0)?;
            perform_planes(
                &hs1,
                &hs2,
                self.my_tol_f1,
                self.my_tol_f2,
                1.0e-8,
                tol_tang,
                self.my_approx1,
                self.my_approx2,
                &mut self.my_seq_of_curve,
                &mut self.my_tangent_faces,
            )?;
            self.my_hs1 = Some(hs1);
            self.my_hs2 = Some(hs2);
            self.my_is_done = true;
            if !self.my_tangent_faces && b_reverse {
                for ic in &mut self.my_seq_of_curve {
                    let c1 = ic.first_curve2d().cloned();
                    let c2 = ic.second_curve2d().cloned();
                    ic.set_first_curve2d(c2);
                    ic.set_second_curve2d(c1);
                }
            }
            return Ok(());
        }

        let (mut u1f, mut u1l, mut v1f, mut v1l) = ctx.uv_bounds(&face1)?;
        let (mut u2f, mut u2l, mut v2f, mut v2l) = ctx.uv_bounds(&face2)?;
        if type1 == SurfaceType::Plane && is_f2_quad {
            correct_plane_boundaries(&mut u1f, &mut u1l, &mut v1f, &mut v1l);
            correct_surface_boundaries(&face2, self.my_tol * 2.0, &mut u2f, &mut u2l, &mut v2f, &mut v2l)?;
        } else if type2 == SurfaceType::Plane && is_f1_quad {
            correct_surface_boundaries(&face1, self.my_tol * 2.0, &mut u1f, &mut u1l, &mut v1f, &mut v1l)?;
            correct_plane_boundaries(&mut u2f, &mut u2l, &mut v2f, &mut v2l);
        } else {
            correct_surface_boundaries(&face1, self.my_tol * 2.0, &mut u1f, &mut u1l, &mut v1f, &mut v1l)?;
            correct_surface_boundaries(&face2, self.my_tol * 2.0, &mut u2f, &mut u2l, &mut v2f, &mut v2l)?;
        }

        let hs1 = GeomAdaptorSurface::with_bounds(&s1, u1f, u1l, v1f, v1l, 0.0, 0.0)?;
        let hs2 = GeomAdaptorSurface::with_bounds(&s2, u2f, u2l, v2f, v2l, 0.0, 0.0)?;
        self.my_hs1 = Some(hs1.clone());
        self.my_hs2 = Some(hs2.clone());

        let sa1 = SurfaceAdaptor::Geom(hs1.clone());
        let sa2 = SurfaceAdaptor::Geom(hs2.clone());
        let mut dom1 = BaseTopolTool::new(&sa1)?;
        let mut dom2 = BaseTopolTool::new(&sa2)?;

        tolerances(&hs1, &hs2, &mut tol_tang)?;

        let uv_max_step = define_uv_max_step(&sa1, &mut dom1, &sa2, &mut dom2, f1.as_shape().is_same(f2.as_shape()))?;
        let mut deflection = 0.1;
        if type1 == SurfaceType::BSplineSurface && type2 == SurfaceType::BSplineSurface {
            deflection /= 10.0;
        }
        self.my_intersector
            .set_tolerances(tol_arc, tol_tang, uv_max_step, deflection);

        if !matches!(
            type1,
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface | SurfaceType::OtherSurface
        ) && !matches!(
            type2,
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface | SurfaceType::OtherSurface
        ) && (type1 == SurfaceType::Torus || type2 == SurfaceType::Torus)
        {
            self.my_list_of_pnts.clear();
        }

        let is_geom_int = is_treat_analytic(&bas1.to_surface(), &bas2.to_surface(), self.my_tol)?;
        if f1.as_shape().is_same(f2.as_shape()) {
            self.my_intersector
                .perform_self(&sa1, &mut dom1, tol_arc, tol_tang)?;
        } else {
            self.my_intersector.perform_with_points(
                &sa1,
                &mut dom1,
                &sa2,
                &mut dom2,
                tol_arc,
                tol_tang,
                &mut self.my_list_of_pnts,
                is_geom_int,
                false,
                true,
            )?;
        }

        self.my_is_done = self.my_intersector.is_done();
        if self.my_is_done {
            self.my_tangent_faces = self.my_intersector.tangent_faces()?;
            if self.my_tangent_faces {
                return Ok(());
            }
            let nb_lin = self.my_intersector.nb_lines()?;
            for i in 1..=nb_lin {
                self.make_curve(i, &hs1, &hs2, &mut dom1, &mut dom2, tol_arc, ctx)?;
            }
            self.compute_tol_reached3d(&hs1, &hs2, ctx)?;

            if b_reverse {
                for ic in &mut self.my_seq_of_curve {
                    let c1 = ic.first_curve2d().cloned();
                    let c2 = ic.second_curve2d().cloned();
                    ic.set_first_curve2d(c2);
                    ic.set_second_curve2d(c1);
                }
            }

            let nb_pnts = self.my_intersector.nb_pnts()?;
            for i in 1..=nb_pnts {
                let is_pnt = self.my_intersector.point(i)?.pnt_on_2s();
                let pnt = is_pnt.value();
                let (u1, v1, u2, v2) = is_pnt.parameters();
                if !ctx.is_point_in_on_face(&face1, &Pnt2d::new(u1, v1))? {
                    continue;
                }
                if !ctx.is_point_in_on_face(&face2, &Pnt2d::new(u2, v2))? {
                    continue;
                }
                let mut pf1 = PntOnFace::new();
                pf1.init(face1.clone(), *pnt, u1, v1);
                let mut pf2 = PntOnFace::new();
                pf2.init(face2.clone(), *pnt, u2, v2);
                let p2f = if !b_reverse {
                    PntOn2Faces::new(pf1, pf2)
                } else {
                    PntOn2Faces::new(pf2, pf1)
                };
                self.my_pnts.push(p2f);
            }
        }
        Ok(())
    }

    fn compute_tol_reached3d(
        &mut self,
        hs1: &GeomAdaptorSurface,
        hs2: &GeomAdaptorSurface,
        ctx: &mut Context,
    ) -> Result<()> {
        if self.my_seq_of_curve.is_empty() {
            return Ok(());
        }
        let tol_f_max = cmax(self.my_tol_f1, self.my_tol_f2);
        let s1 = hs1.surface();
        let s2 = hs2.surface();
        let f1 = self.my_face1.clone().unwrap();
        let f2 = self.my_face2.clone().unwrap();

        for ic in &mut self.my_seq_of_curve {
            let Some(c3d) = ic.curve().cloned() else {
                continue;
            };
            let mut tol_c = ic.tolerance();
            let first = c3d.first_parameter();
            let last = c3d.last_parameter();
            let c2d1 = ic.first_curve2d().cloned();
            let c2d2 = ic.second_curve2d().cloned();

            for j in 0..2 {
                let c2d = if j == 0 { c2d1.as_ref() } else { c2d2.as_ref() };
                if let Some(c2d) = c2d {
                    let Some(s) = (if j == 0 { s1 } else { s2 }) else { continue };
                    if let Some((d, _)) =
                        Tools::compute_tolerance(&c3d, c2d, s, first, last, precision::p_confusion())?
                    {
                        if d > tol_c {
                            tol_c = d;
                        }
                    }
                } else {
                    let f = if j == 0 { &f1 } else { &f2 };
                    let d = find_max_distance_face(&c3d, first, last, f, ctx)?;
                    if d > tol_c {
                        tol_c = d;
                    }
                }
            }
            ic.set_tolerance(tol_c);
            if ic.tangential_tolerance() < tol_f_max {
                ic.set_tangential_tolerance(tol_f_max);
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn make_curve(
        &mut self,
        index: i32,
        hs1: &GeomAdaptorSurface,
        hs2: &GeomAdaptorSurface,
        dom1: &mut BaseTopolTool<'_>,
        dom2: &mut BaseTopolTool<'_>,
        the_toler: f64,
        ctx: &mut Context,
    ) -> Result<()> {
        const TOLCHECK: f64 = 1.0e-7;
        const TOLANGCHECK: f64 = 1.0e-6;

        let mut reject_surface = false;
        let mut re_approx = false;
        let mut b_pcurves_ok = true;
        let sa1 = SurfaceAdaptor::Geom(hs1.clone());
        let sa2 = SurfaceAdaptor::Geom(hs2.clone());
        let face1 = self.my_face1.clone().unwrap();
        let face2 = self.my_face2.clone().unwrap();
        let same_hs = match (hs1.surface(), hs2.surface()) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        };

        'reapprox: loop {
            let mut tol_pc = self.my_tol_approx;
            let mut avoid_lc = false;
            let line = self.my_intersector.line(index)?.clone();
            let typl = line.arc_type();

            if let PatchLine::R(_) = &line {
                avoid_lc = true;
            }

            if !avoid_lc {
                self.my_l_construct
                    .perform(&line, dom1, dom2, &sa1, &sa2)?;
                if !self.my_l_construct.is_done() {
                    return Ok(());
                }
                if !matches!(line, PatchLine::R(_)) && self.my_l_construct.nb_parts()? == 0 {
                    return Ok(());
                }
            }

            match line {
                PatchLine::G(ref gl)
                    if matches!(
                        typl,
                        occt_intss::intpatch::line::IType::Lin
                            | occt_intss::intpatch::line::IType::Parabola
                            | occt_intss::intpatch::line::IType::Hyperbola
                    ) =>
                {
                    let newc: HCurve = match typl {
                        occt_intss::intpatch::line::IType::Lin => {
                            Arc::new(Curve::Line(Line::from_lin(&gl.line()?)))
                        }
                        occt_intss::intpatch::line::IType::Parabola => {
                            Arc::new(Curve::Parabola(Parabola::from_parab(&gl.parabola()?)))
                        }
                        _ => Arc::new(Curve::Hyperbola(Hyperbola::from_hypr(&gl.hyperbola()?))),
                    };
                    let nb_parts = self.my_l_construct.nb_parts()?;
                    for i in 1..=nb_parts {
                        let (fprm, lprm) = self.my_l_construct.part(i)?;
                        let b_fn = precision::is_negative_infinite(fprm);
                        let b_lp = precision::is_positive_infinite(lprm);
                        if !b_fn && !b_lp {
                            let mut a_curve = Curve3d::empty();
                            let ct3d: HCurve =
                                Arc::new(Curve::Trimmed(TrimmedCurve::new(newc.clone(), fprm, lprm, true, true)?));
                            if typl == occt_intss::intpatch::line::IType::Parabola {
                                let tol_c = Tools::curve_tolerance(Some(&ct3d), self.my_tol)?;
                                a_curve.set_tolerance(tol_c);
                            }
                            a_curve.set_curve(Some(ct3d));
                            if self.my_approx1 {
                                let mut c2d = None;
                                IntSS::build_pcurves(
                                    fprm,
                                    lprm,
                                    &mut tol_pc,
                                    hs1.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                let Some(c2d) = c2d else { continue };
                                let t2d: HCurve2d = Arc::new(Curve2d::Trimmed(
                                    TrimmedCurve2d::new(c2d, fprm, lprm, true, true)?,
                                ));
                                a_curve.set_first_curve2d(Some(t2d));
                            }
                            if self.my_approx2 {
                                let mut c2d = None;
                                IntSS::build_pcurves(
                                    fprm,
                                    lprm,
                                    &mut tol_pc,
                                    hs2.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                let Some(c2d) = c2d else { continue };
                                let t2d: HCurve2d = Arc::new(Curve2d::Trimmed(
                                    TrimmedCurve2d::new(c2d, fprm, lprm, true, true)?,
                                ));
                                a_curve.set_second_curve2d(Some(t2d));
                            }
                            self.my_seq_of_curve.push(a_curve);
                        } else {
                            let dt = 100.0;
                            let test_prm = if b_fn && !b_lp {
                                lprm - dt
                            } else if !b_fn && b_lp {
                                fprm + dt
                            } else {
                                Tools::intermediate_point(-dt, dt)
                            };
                            let ptref = newc.d0(test_prm)?;
                            let t1 = hs1.get_type();
                            let t2 = hs2.get_type();
                            if matches!(
                                t1,
                                SurfaceType::SurfaceOfExtrusion
                                    | SurfaceType::OffsetSurface
                                    | SurfaceType::SurfaceOfRevolution
                            ) || matches!(
                                t2,
                                SurfaceType::SurfaceOfExtrusion
                                    | SurfaceType::OffsetSurface
                                    | SurfaceType::SurfaceOfRevolution
                            ) {
                                self.my_seq_of_curve
                                    .push(Curve3d::new(Some(newc.clone()), None, None, 0.0, 0.0));
                                continue;
                            }
                            let (u1, v1, u2, v2) = surf_parameters(hs1, hs2, &ptref)?;
                            let tol = precision::confusion();
                            let mut ok = dom1.classify(&Pnt2d::new(u1, v1), tol, false) != State::Out;
                            if ok {
                                ok = dom2.classify(&Pnt2d::new(u2, v2), tol, false) != State::Out;
                            }
                            if ok {
                                self.my_seq_of_curve
                                    .push(Curve3d::new(Some(newc.clone()), None, None, 0.0, 0.0));
                            }
                        }
                    }
                }
                PatchLine::G(ref gl)
                    if matches!(
                        typl,
                        occt_intss::intpatch::line::IType::Circle
                            | occt_intss::intpatch::line::IType::Ellipse
                    ) =>
                {
                    let newc: HCurve = if typl == occt_intss::intpatch::line::IType::Circle {
                        Arc::new(Curve::Circle(Circle::from_circ(&gl.circle()?)))
                    } else {
                        Arc::new(Curve::Ellipse(Ellipse::from_elips(&gl.ellipse()?)))
                    };
                    let nb_parts = self.my_l_construct.nb_parts()?;
                    let period = std::f64::consts::TAU;
                    let mut seq_f = Vec::new();
                    let mut seq_l = Vec::new();
                    for i in 1..=nb_parts {
                        let (mut fprm, mut lprm) = self.my_l_construct.part(i)?;
                        if fprm < 0.0 && lprm > 0.0 {
                            while fprm < 0.0 || fprm > period {
                                fprm += period;
                            }
                            while lprm < 0.0 || lprm > period {
                                lprm += period;
                            }
                            if period - fprm > tol_pc {
                                seq_f.push(fprm);
                                seq_l.push(period);
                            } else if newc.d0(fprm)?.distance(&newc.d0(period)?) > self.my_tol {
                                if let Some(np) = parameter_out_of_boundary(
                                    fprm, &newc, &face1, &face2, lprm, false, self.my_tol, ctx,
                                )? {
                                    fprm = np;
                                }
                                seq_f.push(fprm);
                                seq_l.push(period);
                            }
                            if lprm > tol_pc {
                                seq_f.push(0.0);
                                seq_l.push(lprm);
                            } else if newc.d0(0.0)?.distance(&newc.d0(lprm)?) > self.my_tol {
                                if let Some(np) = parameter_out_of_boundary(
                                    lprm, &newc, &face1, &face2, fprm, true, self.my_tol, ctx,
                                )? {
                                    lprm = np;
                                }
                                seq_f.push(0.0);
                                seq_l.push(lprm);
                            }
                        } else {
                            seq_f.push(fprm);
                            seq_l.push(lprm);
                        }
                    }

                    let n_seq = seq_f.len();
                    for i in 0..n_seq {
                        let (mut fprm, mut lprm) = (seq_f[i], seq_l[i]);
                        let eps = f64::EPSILON;
                        if fprm.abs() > eps || (lprm - period).abs() > eps {
                            let mut a_curve = Curve3d::empty();
                            let tc3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                                newc.clone(),
                                fprm,
                                lprm,
                                true,
                                true,
                            )?));
                            fprm = tc3d.first_parameter();
                            lprm = tc3d.last_parameter();
                            a_curve.set_curve(Some(tc3d));
                            if self.my_approx1 {
                                let mut c2d = None;
                                IntSS::build_pcurves_bounded(
                                    fprm,
                                    lprm,
                                    hs1.first_u_parameter(),
                                    hs1.last_u_parameter(),
                                    hs1.first_v_parameter(),
                                    hs1.last_v_parameter(),
                                    &mut tol_pc,
                                    hs1.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                a_curve.set_first_curve2d(c2d);
                            }
                            if self.my_approx2 {
                                let mut c2d = None;
                                IntSS::build_pcurves_bounded(
                                    fprm,
                                    lprm,
                                    hs2.first_u_parameter(),
                                    hs2.last_u_parameter(),
                                    hs2.first_v_parameter(),
                                    hs2.last_v_parameter(),
                                    &mut tol_pc,
                                    hs2.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                a_curve.set_second_curve2d(c2d);
                            }
                            self.my_seq_of_curve.push(a_curve);
                        } else if n_seq == 1 && fprm.abs() <= eps && (lprm - period).abs() <= eps {
                            let mut a_curve = Curve3d::empty();
                            let tc3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                                newc.clone(),
                                fprm,
                                lprm,
                                true,
                                true,
                            )?));
                            fprm = tc3d.first_parameter();
                            lprm = tc3d.last_parameter();
                            a_curve.set_curve(Some(tc3d));
                            if self.my_approx1 {
                                let mut c2d = None;
                                IntSS::build_pcurves(
                                    fprm,
                                    lprm,
                                    &mut tol_pc,
                                    hs1.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                a_curve.set_first_curve2d(c2d);
                            }
                            if self.my_approx2 {
                                let mut c2d = None;
                                IntSS::build_pcurves(
                                    fprm,
                                    lprm,
                                    &mut tol_pc,
                                    hs2.surface().unwrap(),
                                    &newc,
                                    &mut c2d,
                                )?;
                                a_curve.set_second_curve2d(c2d);
                            }
                            self.my_seq_of_curve.push(a_curve);
                            break;
                        } else {
                            let step = period / 17.0;
                            let tol = precision::confusion();
                            for j in 0..=17 {
                                let ptref = newc.d0((j as f64) * step)?;
                                let (u1, v1, u2, v2) = surf_parameters(hs1, hs2, &ptref)?;
                                let ok = dom1.classify(&Pnt2d::new(u1, v1), tol, false) != State::Out
                                    && dom2.classify(&Pnt2d::new(u2, v2), tol, false) != State::Out;
                                if ok {
                                    let mut a_curve = Curve3d::empty();
                                    a_curve.set_curve(Some(newc.clone()));
                                    if self.my_approx1 {
                                        let mut c2d = None;
                                        IntSS::build_pcurves_bounded(
                                            fprm,
                                            lprm,
                                            hs1.first_u_parameter(),
                                            hs1.last_u_parameter(),
                                            hs1.first_v_parameter(),
                                            hs1.last_v_parameter(),
                                            &mut tol_pc,
                                            hs1.surface().unwrap(),
                                            &newc,
                                            &mut c2d,
                                        )?;
                                        a_curve.set_first_curve2d(c2d);
                                    }
                                    if self.my_approx2 {
                                        let mut c2d = None;
                                        IntSS::build_pcurves_bounded(
                                            fprm,
                                            lprm,
                                            hs2.first_u_parameter(),
                                            hs2.last_u_parameter(),
                                            hs2.first_v_parameter(),
                                            hs2.last_v_parameter(),
                                            &mut tol_pc,
                                            hs2.surface().unwrap(),
                                            &newc,
                                            &mut c2d,
                                        )?;
                                        a_curve.set_second_curve2d(c2d);
                                    }
                                    self.my_seq_of_curve.push(a_curve);
                                    break;
                                }
                            }
                        }
                    }
                }
                PatchLine::W(ref wl_orig) => {
                    let mut wl = wl_orig.clone();
                    if !self.my_approx {
                        let nb_parts = if avoid_lc {
                            1
                        } else {
                            self.my_l_construct.nb_parts()?
                        };
                        for i in 1..=nb_parts {
                            let (ifprm, ilprm) = if avoid_lc {
                                (1, wl.nb_pnts())
                            } else {
                                let (f, l) = self.my_l_construct.part(i)?;
                                (f as i32, l as i32)
                            };
                            let h1 = if self.my_approx1 {
                                Some(Arc::new(Curve2d::BSpline(IntSS::make_bspline_2d(
                                    &wl, ifprm, ilprm, true,
                                )?)) as HCurve2d)
                            } else {
                                None
                            };
                            let h2 = if self.my_approx2 {
                                Some(Arc::new(Curve2d::BSpline(IntSS::make_bspline_2d(
                                    &wl, ifprm, ilprm, false,
                                )?)) as HCurve2d)
                            } else {
                                None
                            };
                            let bsp = IntSS::make_bspline(&wl, ifprm, ilprm)?;
                            self.my_seq_of_curve
                                .push(Curve3d::new(Some(bsp), h1, h2, 0.0, 0.0));
                        }
                    } else {
                        let mut seq_of_l = Vec::new();
                        let mut an_approx1 = self.my_approx1;
                        let mut an_approx2 = self.my_approx2;
                        let tol_approx_imp = 1.0e-5;
                        let mut tol2d = self.my_tol_approx;

                        let typs1 = hs1.get_type();
                        let typs2 = hs2.get_type();
                        let with_pc = if typs1 == SurfaceType::Cylinder
                            && typs2 == SurfaceType::Sphere
                        {
                            approx_with_pcurves(&hs1.cylinder()?, &hs2.sphere()?)
                        } else if typs1 == SurfaceType::Sphere && typs2 == SurfaceType::Cylinder {
                            approx_with_pcurves(&hs2.cylinder()?, &hs1.sphere()?)
                        } else {
                            true
                        };
                        if !with_pc {
                            self.my_tol_approx = tol_approx_imp;
                            an_approx1 = false;
                            an_approx2 = false;
                            tol2d = self.my_tol_approx;
                        }

                        let is_decomposed = WLineTool::decomposition_of_wline(
                            &wl,
                            hs1,
                            hs2,
                            &face1,
                            &face2,
                            &self.my_l_construct,
                            avoid_lc,
                            self.my_tol,
                            &mut seq_of_l,
                            ctx,
                        )?;
                        let (nb_iter, mut tol_c) = if is_decomposed {
                            (seq_of_l.len(), precision::confusion())
                        } else if avoid_lc {
                            (1, 0.0)
                        } else {
                            (self.my_l_construct.nb_parts()?, 0.0)
                        };

                        for i in 0..nb_iter {
                            let (ifprm, ilprm) = if is_decomposed {
                                if let PatchLine::W(ref dwl) = seq_of_l[i] {
                                    wl = dwl.clone();
                                    (1, wl.nb_pnts())
                                } else {
                                    continue;
                                }
                            } else if avoid_lc {
                                (1, wl.nb_pnts())
                            } else {
                                let (f, l) = self.my_l_construct.part(i + 1)?;
                                (f as i32, l as i32)
                            };

                            let mut an_approx = self.my_approx;
                            if typs1 == SurfaceType::Plane {
                                an_approx = false;
                                an_approx1 = true;
                            } else if typs2 == SurfaceType::Plane {
                                an_approx = false;
                                an_approx2 = true;
                            }

                            let par_type: ParametrizationType =
                                define_par_type(&wl, ifprm, ilprm, an_approx, an_approx1, an_approx2);
                            let mut app = WLApprox::new();
                            if same_hs {
                                app.set_parameters(
                                    self.my_tol_approx, tol2d, 4, 8, 0, 30, false, par_type,
                                );
                                reject_surface = true;
                            } else if re_approx && !reject_surface {
                                app.set_parameters(
                                    self.my_tol_approx, tol2d, 4, 8, 0, 30, false, par_type,
                                );
                            } else {
                                let (deg_min, deg_max, nb_iter_a) = approx_parameters(hs1, hs2)?;
                                app.set_parameters(
                                    self.my_tol_approx, tol2d, deg_min, deg_max, nb_iter_a, 30,
                                    true, par_type,
                                );
                            }

                            if typs1 == SurfaceType::Plane {
                                app.perform(
                                    &sa1,
                                    &sa2,
                                    &wl,
                                    false,
                                    true,
                                    self.my_approx2,
                                    ifprm,
                                    ilprm,
                                )?;
                            } else if typs2 == SurfaceType::Plane {
                                app.perform(
                                    &sa1,
                                    &sa2,
                                    &wl,
                                    false,
                                    self.my_approx1,
                                    true,
                                    ifprm,
                                    ilprm,
                                )?;
                            } else {
                                if !same_hs
                                    && matches!(
                                        typs1,
                                        SurfaceType::BezierSurface | SurfaceType::BSplineSurface
                                    )
                                    && matches!(
                                        typs2,
                                        SurfaceType::BezierSurface | SurfaceType::BSplineSurface
                                    )
                                {
                                    app.set_parameters(
                                        self.my_tol_approx, tol2d, 4, 8, 0, 30, true, par_type,
                                    );
                                    if WLineTool::not_use_surfaces_for_approx(
                                        &face1, &face2, &wl, ifprm, ilprm,
                                    )? {
                                        reject_surface = true;
                                        app.set_parameters(
                                            self.my_tol_approx, tol2d, 4, 8, 0, 30, false, par_type,
                                        );
                                    }
                                }
                                app.perform(
                                    &sa1, &sa2, &wl, true, an_approx1, an_approx2, ifprm, ilprm,
                                )?;
                            }

                            if !app.is_done() {
                                let bsp = IntSS::make_bspline(&wl, ifprm, ilprm)?;
                                let h1 = if self.my_approx1 {
                                    Some(Arc::new(Curve2d::BSpline(IntSS::make_bspline_2d(
                                        &wl, ifprm, ilprm, true,
                                    )?)) as HCurve2d)
                                } else {
                                    None
                                };
                                let h2 = if self.my_approx2 {
                                    Some(Arc::new(Curve2d::BSpline(IntSS::make_bspline_2d(
                                        &wl, ifprm, ilprm, false,
                                    )?)) as HCurve2d)
                                } else {
                                    None
                                };
                                self.my_seq_of_curve
                                    .push(Curve3d::new(Some(bsp), h1, h2, 0.0, 0.0));
                                continue;
                            }

                            if (typs1 == SurfaceType::Plane || typs2 == SurfaceType::Plane)
                                && (typs1 == SurfaceType::Torus || typs2 == SurfaceType::Torus)
                                && tol_c < 1.0e-6
                            {
                                tol_c = 1.0e-6;
                            }

                            let nb_mc = app.nb_multi_curves();
                            for j in 1..=nb_mc {
                                let mbspc = app.value(j);
                                let nb_poles = mbspc.nb_poles() as usize;
                                let knots = mbspc.knots();
                                let mults = mbspc.multiplicities();
                                let deg = mbspc.degree();

                                if typs1 == SurfaceType::Plane {
                                    let p2d = mbspc_curve2d(mbspc, 1, nb_poles);
                                    let pln = hs1.plane()?;
                                    let p3d: Vec<Pnt> = p2d
                                        .iter()
                                        .map(|p| elslib::plane_value(p.x(), p.y(), pln.position()))
                                        .collect();
                                    let mut bs = BSplineCurve::new(p3d, knots.to_vec(), mults.to_vec(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, TOLCHECK, TOLANGCHECK, true, true);
                                    let mut a_curve = Curve3d::empty();
                                    a_curve.set_curve(Some(Arc::new(Curve::BSpline(bs))));
                                    if self.my_approx1 {
                                        let mut bs1 = BSplineCurve2d::new(p2d, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs1, TOLCHECK, TOLANGCHECK, true, true);
                                        a_curve.set_first_curve2d(Some(Arc::new(Curve2d::BSpline(bs1))));
                                    }
                                    if self.my_approx2 {
                                        let p2d2 = mbspc_curve2d(mbspc, 2, nb_poles);
                                        let mut bs2 = BSplineCurve2d::new(p2d2, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, TOLCHECK, TOLANGCHECK, true, true);
                                        a_curve.set_second_curve2d(Some(Arc::new(Curve2d::BSpline(bs2))));
                                    }
                                    a_curve.set_tolerance(tol_c);
                                    self.my_seq_of_curve.push(a_curve);
                                } else if typs2 == SurfaceType::Plane {
                                    let p2d = mbspc_curve2d(
                                        mbspc,
                                        if self.my_approx1 { 2 } else { 1 },
                                        nb_poles,
                                    );
                                    let pln = hs2.plane()?;
                                    let p3d: Vec<Pnt> = p2d
                                        .iter()
                                        .map(|p| elslib::plane_value(p.x(), p.y(), pln.position()))
                                        .collect();
                                    let mut bs = BSplineCurve::new(p3d, knots.to_vec(), mults.to_vec(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, TOLCHECK, TOLANGCHECK, true, true);
                                    let mut a_curve = Curve3d::empty();
                                    a_curve.set_curve(Some(Arc::new(Curve::BSpline(bs))));
                                    a_curve.set_tolerance(tol_c);
                                    if self.my_approx2 {
                                        let mut bs1 = BSplineCurve2d::new(p2d, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs1, TOLCHECK, TOLANGCHECK, true, true);
                                        let h: HCurve2d = Arc::new(Curve2d::BSpline(bs1));
                                        b_pcurves_ok = check_pcurve(&h, &face2, ctx)?;
                                        a_curve.set_second_curve2d(Some(h));
                                    }
                                    if self.my_approx1 {
                                        let p2d1 = mbspc_curve2d(mbspc, 1, nb_poles);
                                        let mut bs2 = BSplineCurve2d::new(p2d1, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, TOLCHECK, TOLANGCHECK, true, true);
                                        let h: HCurve2d = Arc::new(Curve2d::BSpline(bs2));
                                        b_pcurves_ok = b_pcurves_ok && check_pcurve(&h, &face1, ctx)?;
                                        a_curve.set_first_curve2d(Some(h));
                                    }
                                    if !b_pcurves_ok {
                                        let bsp = IntSS::make_bspline(&wl, ifprm, ilprm)?;
                                        let mut ok2 = true;
                                        let h1 = if self.my_approx1 {
                                            let h: HCurve2d = Arc::new(Curve2d::BSpline(
                                                IntSS::make_bspline_2d(&wl, ifprm, ilprm, true)?,
                                            ));
                                            ok2 = check_pcurve(&h, &face1, ctx)?;
                                            Some(h)
                                        } else {
                                            None
                                        };
                                        let h2 = if self.my_approx2 {
                                            let h: HCurve2d = Arc::new(Curve2d::BSpline(
                                                IntSS::make_bspline_2d(&wl, ifprm, ilprm, false)?,
                                            ));
                                            ok2 = ok2 && check_pcurve(&h, &face2, ctx)?;
                                            Some(h)
                                        } else {
                                            None
                                        };
                                        if ok2 {
                                            self.my_seq_of_curve
                                                .push(Curve3d::new(Some(bsp), h1, h2, tol_c, 0.0));
                                        } else {
                                            self.my_seq_of_curve.push(a_curve);
                                        }
                                    } else {
                                        self.my_seq_of_curve.push(a_curve);
                                    }
                                } else {
                                    let p3d = mbspc_curve3d(mbspc, 1, nb_poles);
                                    let mut bs = BSplineCurve::new(p3d, knots.to_vec(), mults.to_vec(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, TOLCHECK, TOLANGCHECK, true, true);
                                    let bs_h: HCurve = Arc::new(Curve::BSpline(bs));
                                    let mut a_curve = Curve3d::empty();
                                    a_curve.set_curve(Some(bs_h.clone()));
                                    a_curve.set_tolerance(tol_c);

                                    let mut valid1 = true;
                                    let mut valid2 = true;
                                    if self.my_approx1 {
                                        if an_approx1 {
                                            let p2d1 = mbspc_curve2d(mbspc, 2, nb_poles);
                                            let mut bs1 = BSplineCurve2d::new(p2d1, knots.to_vec(), mults.to_vec(), deg, false)?;
                                            check_and_fix_tangent_2d(&mut bs1, TOLCHECK, TOLANGCHECK, true, true);
                                            let h: HCurve2d = Arc::new(Curve2d::BSpline(bs1));
                                            if !re_approx {
                                                valid1 = check_pcurve(&h, &face1, ctx)?;
                                            }
                                            a_curve.set_first_curve2d(Some(h));
                                        } else {
                                            let mut c2d = None;
                                            let mut tol_l = self.my_tol_approx;
                                            IntSS::build_pcurves(
                                                bs_h.first_parameter(),
                                                bs_h.last_parameter(),
                                                &mut tol_l,
                                                hs1.surface().unwrap(),
                                                &bs_h,
                                                &mut c2d,
                                            )?;
                                            a_curve.set_first_curve2d(c2d);
                                        }
                                    }
                                    if self.my_approx2 {
                                        if an_approx2 {
                                            let p2d2 = mbspc_curve2d(
                                                mbspc,
                                                if self.my_approx1 { 3 } else { 2 },
                                                nb_poles,
                                            );
                                            let mut bs2 = BSplineCurve2d::new(p2d2, knots.to_vec(), mults.to_vec(), deg, false)?;
                                            check_and_fix_tangent_2d(&mut bs2, TOLCHECK, TOLANGCHECK, true, true);
                                            let h: HCurve2d = Arc::new(Curve2d::BSpline(bs2));
                                            if !re_approx {
                                                valid2 = check_pcurve(&h, &face2, ctx)?;
                                            }
                                            a_curve.set_second_curve2d(Some(h));
                                        } else {
                                            let mut c2d = None;
                                            let mut tol_l = self.my_tol_approx;
                                            IntSS::build_pcurves(
                                                bs_h.first_parameter(),
                                                bs_h.last_parameter(),
                                                &mut tol_l,
                                                hs2.surface().unwrap(),
                                                &bs_h,
                                                &mut c2d,
                                            )?;
                                            a_curve.set_second_curve2d(c2d);
                                        }
                                    }
                                    if !valid1 || !valid2 {
                                        self.my_tol_approx = tol_approx_imp;
                                        re_approx = true;
                                        continue 'reapprox;
                                    }
                                    self.my_seq_of_curve.push(a_curve);
                                }
                            }
                        }
                    }
                }
                PatchLine::R(ref rl) => {
                    let (c3d, c2d1, c2d2, _tol_reached) = IntSS::treat_rline(rl, &sa1, &sa2)?;
                    let Some(c3d) = c3d else {
                        break 'reapprox;
                    };
                    let mut box1 = BndBox2d::new();
                    box1.add_pnt(&Pnt2d::new(hs1.first_u_parameter(), hs1.first_v_parameter()));
                    box1.add_pnt(&Pnt2d::new(hs1.last_u_parameter(), hs1.last_v_parameter()));
                    let mut box2 = BndBox2d::new();
                    box2.add_pnt(&Pnt2d::new(hs2.first_u_parameter(), hs2.first_v_parameter()));
                    box2.add_pnt(&Pnt2d::new(hs2.last_u_parameter(), hs2.last_v_parameter()));

                    let mut params = vec![c3d.first_parameter(), c3d.last_parameter()];
                    IntSS::trim_iline_on_surf_boundaries(c2d1.as_ref(), c2d2.as_ref(), &box1, &box2, &mut params)?;
                    box1.enlarge(the_toler);
                    box2.enlarge(the_toler);

                    let nb = params.len().saturating_sub(1);
                    for k in 0..nb {
                        let par_f = params[k];
                        let par_l = params[k + 1];
                        if (par_l - par_f) <= precision::p_confusion() {
                            if k + 1 < nb {
                                params[k + 1] = par_f;
                            }
                            continue;
                        }
                        let mid = 0.5 * (par_f + par_l);
                        let mut out_c1 = None;
                        if let Some(ref c1) = c2d1 {
                            if box1.is_out_pnt(&c1.value(mid)?) {
                                continue;
                            }
                            if self.my_approx1 {
                                out_c1 = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                                    c1.clone(),
                                    par_f,
                                    par_l,
                                    true,
                                    true,
                                )?)) as HCurve2d);
                            }
                        }
                        let mut out_c2 = None;
                        if let Some(ref c2) = c2d2 {
                            if box2.is_out_pnt(&c2.value(mid)?) {
                                continue;
                            }
                            if self.my_approx2 {
                                out_c2 = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                                    c2.clone(),
                                    par_f,
                                    par_l,
                                    true,
                                    true,
                                )?)) as HCurve2d);
                            }
                        }
                        let tc3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                            c3d.clone(),
                            par_f,
                            par_l,
                            true,
                            true,
                        )?));
                        self.my_seq_of_curve
                            .push(Curve3d::new(Some(tc3d), out_c1, out_c2, 0.0, 0.0));
                    }
                }
                _ => {}
            }
            break;
        }
        Ok(())
    }

    pub fn prepare_lines3d(&mut self, to_split: bool) -> Result<()> {
        let mut new_cvs = Vec::new();
        for ic in &self.my_seq_of_curve {
            if to_split {
                let parts = Tools::split_curve(ic)?;
                if !parts.is_empty() {
                    new_cvs.extend(parts);
                } else {
                    new_cvs.push(ic.clone());
                }
            } else {
                new_cvs.push(ic.clone());
            }
        }

        if let (Some(ref hs1), Some(ref hs2)) = (&self.my_hs1, &self.my_hs2) {
            let t1 = hs1.get_type();
            let t2 = hs2.get_type();
            if ((t1 == SurfaceType::Plane && t2 == SurfaceType::Cone)
                || (t2 == SurfaceType::Plane && t1 == SurfaceType::Cone))
                && new_cvs.len() == 4
                && new_cvs[0].curve_type()? == CurveType::Line
            {
                new_cvs = Tools::reject_lines(&mut new_cvs)?;
            }
        }
        self.my_seq_of_curve = new_cvs;
        Ok(())
    }
}

fn mbspc_curve2d(
    mbspc: &MultiBSpCurve,
    idx: usize,
    nb_poles: usize,
) -> Vec<Pnt2d> {
    let mut out = Vec::with_capacity(nb_poles);
    for p in 1..=nb_poles {
        let [x, y] = mbspc.curve.pole2d(idx as i32, p as i32);
        out.push(Pnt2d::new(x, y));
    }
    out
}

fn mbspc_curve3d(
    mbspc: &MultiBSpCurve,
    idx: usize,
    nb_poles: usize,
) -> Vec<Pnt> {
    let mut out = Vec::with_capacity(nb_poles);
    for p in 1..=nb_poles {
        let [x, y, z] = mbspc.curve.pole(idx as i32, p as i32);
        out.push(Pnt::new(x, y, z));
    }
    out
}

fn is_treat_analytic(s1: &SurfaceAdaptor, s2: &SurfaceAdaptor, tol: f64) -> Result<bool> {
    let t1 = s1.get_type()?;
    let t2 = s2.get_type()?;
    let pln = if t1 == SurfaceType::Plane {
        s1.plane()?
    } else if t2 == SurfaceType::Plane {
        s2.plane()?
    } else {
        return Ok(true);
    };
    let (cyl, vmin, vmax) = if t1 == SurfaceType::Cylinder {
        (s1.cylinder()?, s1.first_v_parameter(), s1.last_v_parameter())
    } else if t2 == SurfaceType::Cylinder {
        (s2.cylinder()?, s2.first_v_parameter(), s2.last_v_parameter())
    } else {
        return Ok(true);
    };
    if precision::is_negative_infinite(vmin) || precision::is_positive_infinite(vmax) {
        return Ok(true);
    }
    let high = vmax - vmin;
    let mut inter = QuadQuadGeo::default();
    inter.perform_pln_cylinder(&pln, &cyl, 1.0e-8, tol, high);
    if inter.type_inter()? == AnaResultType::Ellipse {
        let el = inter.ellipse(1)?;
        Ok(el.major_radius() < 100_000.0 * el.minor_radius())
    } else {
        Ok(inter.is_done())
    }
}

fn surf_parameters(
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    ptref: &Pnt,
) -> Result<(f64, f64, f64, f64)> {
    let q1 = match hs1.get_type() {
        SurfaceType::Plane => Quadric::from_plane(&hs1.plane()?),
        SurfaceType::Cylinder => Quadric::from_cylinder(&hs1.cylinder()?),
        SurfaceType::Cone => Quadric::from_cone(&hs1.cone()?),
        SurfaceType::Sphere => Quadric::from_sphere(&hs1.sphere()?),
        SurfaceType::Torus => Quadric::from_torus(&hs1.torus()?),
        _ => return Err(Error::Construction("FaceFace::Parameters")),
    };
    let q2 = match hs2.get_type() {
        SurfaceType::Plane => Quadric::from_plane(&hs2.plane()?),
        SurfaceType::Cylinder => Quadric::from_cylinder(&hs2.cylinder()?),
        SurfaceType::Cone => Quadric::from_cone(&hs2.cone()?),
        SurfaceType::Sphere => Quadric::from_sphere(&hs2.sphere()?),
        SurfaceType::Torus => Quadric::from_torus(&hs2.torus()?),
        _ => return Err(Error::Construction("FaceFace::Parameters")),
    };
    let (u1, v1) = q1.parameters(ptref);
    let (u2, v2) = q2.parameters(ptref);
    Ok((u1, v1, u2, v2))
}

#[allow(clippy::too_many_arguments)]
fn perform_planes(
    s1: &GeomAdaptorSurface,
    s2: &GeomAdaptorSurface,
    tol_f1: f64,
    tol_f2: f64,
    tol_ang: f64,
    tol_tang: f64,
    approx1: bool,
    approx2: bool,
    seq_of_curve: &mut Vec<Curve3d>,
    tangent_faces: &mut bool,
) -> Result<()> {
    let pln1 = s1.plane()?;
    let pln2 = s2.plane()?;
    let mut inter = QuadQuadGeo::default();
    inter.perform_pln_pln(&pln1, &pln2, tol_ang, tol_tang);
    if !inter.is_done() {
        *tangent_faces = false;
        return Ok(());
    }
    let rt = inter.type_inter()?;
    if rt == AnaResultType::Same {
        *tangent_faces = true;
        return Ok(());
    }
    *tangent_faces = false;
    if rt == AnaResultType::Empty {
        return Ok(());
    }

    let a_lin = inter.line(1)?;
    let lin2d1 = project_line_on_plane(&pln1, &a_lin)?;
    let lin2d2 = project_line_on_plane(&pln2, &a_lin)?;

    let Some((p11, p12)) = classify_lin2d(s1, &lin2d1, tol_tang) else {
        return Ok(());
    };
    let Some((p21, p22)) = classify_lin2d(s2, &lin2d2, tol_tang) else {
        return Ok(());
    };
    if p21 >= p12 || p22 <= p11 {
        return Ok(());
    }
    let pmin = cmax(p11, p21);
    let pmax = cmin(p12, p22);
    if pmax - pmin <= tol_tang {
        return Ok(());
    }

    let g_lin: HCurve = Arc::new(Curve::Line(Line::from_lin(&a_lin)));
    let gt_lin: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(g_lin, pmin, pmax, true, true)?));
    let mut a_curve = Curve3d::empty();
    a_curve.set_curve(Some(gt_lin));

    if approx1 {
        let c2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&lin2d1)));
        a_curve.set_first_curve2d(Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            c2d, pmin, pmax, true, true,
        )?))));
    } else {
        a_curve.set_first_curve2d(None);
    }
    if approx2 {
        let c2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&lin2d2)));
        a_curve.set_second_curve2d(Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            c2d, pmin, pmax, true, true,
        )?))));
    } else {
        // Faithful OCCT quirk (IntTools_FaceFace.cxx:2536): clears FirstCurve2d instead of SecondCurve2d.
        a_curve.set_first_curve2d(None);
    }

    let tol_c = cmax(tol_f1, tol_f2);
    a_curve.set_tolerance(tol_c);

    let d1 = *pln1.position().direction();
    let d2 = *pln2.position().direction();
    let angle = d1.angle(&d2);
    let dt = Tools::compute_int_range(tol_f1, tol_f2, angle);
    let tang_tol = (dt * dt + tol_f1 * tol_f1).sqrt();
    a_curve.set_tangential_tolerance(tang_tol);
    seq_of_curve.push(a_curve);
    Ok(())
}

/// Port of `ProjLib_Plane::Project(gp_Lin)`.
fn project_line_on_plane(pln: &occt_gp::Pln, l: &occt_gp::Lin) -> Result<Lin2d> {
    let pos = pln.position();
    let (u, v) = elslib::plane_parameters(pos, l.location());
    let p2d = Pnt2d::new(u, v);
    let dir = l.direction();
    let du = dir.dot(pos.x_direction());
    let dv = dir.dot(pos.y_direction());
    let d2d = Dir2d::new(du, dv)?;
    Ok(Lin2d::new(p2d, d2d))
}

#[inline]
fn inter_flag(d1: f64, d2: f64, tol: f64) -> bool {
    (d1 > tol && d2 < -tol)
        || (d1 < -tol && d2 > tol)
        || ((d1 <= tol && d1 >= -tol) && (d2 > tol || d2 < -tol))
        || ((d2 <= tol && d2 >= -tol) && (d1 > tol || d1 < -tol))
}

#[inline]
fn coinc_flag(d1: f64, d2: f64, tol: f64) -> bool {
    (d1 <= tol && d1 >= -tol) && (d2 <= tol && d2 >= -tol)
}

fn classify_lin2d(s: &GeomAdaptorSurface, lin: &Lin2d, tol: f64) -> Option<(f64, f64)> {
    let xmin = s.first_u_parameter();
    let xmax = s.last_u_parameter();
    let ymin = s.first_v_parameter();
    let vmax = s.last_v_parameter();
    let (a, b, c) = lin.coefficients();
    let mut par = [0.0_f64; 2];
    let mut nbi = 0usize;

    let check_done = |par: &[f64; 2], nbi: usize| -> Option<Option<(f64, f64)>> {
        if nbi == 2 {
            if (par[0] - par[1]).abs() > tol {
                Some(Some((cmin(par[0], par[1]), cmax(par[0], par[1]))))
            } else {
                Some(None)
            }
        } else {
            None
        }
    };

    let mut d1 = a * xmin + b * ymin + c;
    let mut d2 = a * xmin + b * vmax + c;
    if inter_flag(d1, d2, tol) {
        let y = -(c + a * xmin) / b;
        par[nbi] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmin, y));
        nbi += 1;
    } else if coinc_flag(d1, d2, tol) {
        par[0] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmin, ymin));
        par[1] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmin, vmax));
        nbi = 2;
    }
    if let Some(res) = check_done(&par, nbi) {
        return res;
    }

    d1 = d2;
    d2 = a * xmax + b * vmax + c;
    if d1 > tol || d1 < -tol {
        if inter_flag(d1, d2, tol) {
            let x = -(c + b * vmax) / a;
            par[nbi] = elclib::parameter_lin2d(lin, &Pnt2d::new(x, vmax));
            nbi += 1;
        } else if coinc_flag(d1, d2, tol) {
            par[0] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmin, vmax));
            par[1] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmax, vmax));
            nbi = 2;
        }
    }
    if let Some(res) = check_done(&par, nbi) {
        return res;
    }

    d1 = d2;
    d2 = a * xmax + b * ymin + c;
    if d1 > tol || d1 < -tol {
        if inter_flag(d1, d2, tol) {
            let y = -(c + a * xmax) / b;
            par[nbi] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmax, y));
            nbi += 1;
        } else if coinc_flag(d1, d2, tol) {
            par[0] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmax, vmax));
            par[1] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmax, ymin));
            nbi = 2;
        }
    }
    if let Some(res) = check_done(&par, nbi) {
        return res;
    }

    d1 = d2;
    d2 = a * xmin + b * ymin + c;
    if d1 > tol || d1 < -tol {
        if inter_flag(d1, d2, tol) {
            let x = -(c + b * ymin) / a;
            par[nbi] = elclib::parameter_lin2d(lin, &Pnt2d::new(x, ymin));
            nbi += 1;
        } else if coinc_flag(d1, d2, tol) {
            par[0] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmax, ymin));
            par[1] = elclib::parameter_lin2d(lin, &Pnt2d::new(xmin, ymin));
            nbi = 2;
        }
    }
    if let Some(res) = check_done(&par, nbi) {
        return res;
    }
    None
}

fn approx_parameters(hs1: &GeomAdaptorSurface, hs2: &GeomAdaptorSurface) -> Result<(i32, i32, i32)> {
    let mut nb_iter = 0;
    let deg_min = 4;
    let mut deg_max = 8;
    let ts1 = hs1.get_type();
    let ts2 = hs2.get_type();
    if (ts1 == SurfaceType::Cylinder && ts2 == SurfaceType::Torus)
        || (ts2 == SurfaceType::Cylinder && ts1 == SurfaceType::Torus)
    {
        let cyl = if ts1 == SurfaceType::Cylinder {
            hs1.cylinder()?
        } else {
            hs2.cylinder()?
        };
        let tor = if ts1 == SurfaceType::Torus {
            hs1.torus()?
        } else {
            hs2.torus()?
        };
        if (cyl.radius() - tor.minor_radius()).abs() < precision::confusion() {
            deg_max = 6;
        }
    }
    if ts1 == SurfaceType::Cylinder && ts2 == SurfaceType::Cylinder {
        nb_iter = 1;
    }
    Ok((deg_min, deg_max, nb_iter))
}

fn tolerances(
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    tol_tang: &mut f64,
) -> Result<()> {
    let ts1 = hs1.get_type();
    let ts2 = hs2.get_type();
    if (ts1 == SurfaceType::Cylinder && ts2 == SurfaceType::Torus)
        || (ts2 == SurfaceType::Cylinder && ts1 == SurfaceType::Torus)
    {
        let cyl = if ts1 == SurfaceType::Cylinder {
            hs1.cylinder()?
        } else {
            hs2.cylinder()?
        };
        let tor = if ts1 == SurfaceType::Torus {
            hs1.torus()?
        } else {
            hs2.torus()?
        };
        if (cyl.radius() - tor.minor_radius()).abs() < precision::confusion() {
            *tol_tang *= 0.1;
        }
    }
    Ok(())
}

fn sort_types(t1: SurfaceType, t2: SurfaceType) -> bool {
    index_type(t1) < index_type(t2)
}

fn index_type(t: SurfaceType) -> i32 {
    match t {
        SurfaceType::Plane => 0,
        SurfaceType::Cylinder => 1,
        SurfaceType::Cone => 2,
        SurfaceType::Sphere => 3,
        SurfaceType::Torus => 4,
        SurfaceType::BezierSurface => 5,
        SurfaceType::BSplineSurface => 6,
        SurfaceType::SurfaceOfRevolution => 7,
        SurfaceType::SurfaceOfExtrusion => 8,
        SurfaceType::OffsetSurface => 9,
        SurfaceType::OtherSurface => 10,
    }
}

fn correct_plane_boundaries(umin: &mut f64, umax: &mut f64, vmin: &mut f64, vmax: &mut f64) {
    if !precision::is_infinite(*umin) && !precision::is_infinite(*umax) {
        let du = 0.1 * (*umax - *umin);
        *umin -= du;
        *umax += du;
    }
    if !precision::is_infinite(*vmin) && !precision::is_infinite(*vmax) {
        let dv = 0.1 * (*vmax - *vmin);
        *vmin -= dv;
        *vmax += dv;
    }
}

fn correct_surface_boundaries(
    face: &Face,
    delta: f64,
    the_umin: &mut f64,
    the_umax: &mut f64,
    the_vmin: &mut f64,
    the_vmax: &mut f64,
) -> Result<()> {
    let (surf_opt, _) = bt::surface(face);
    let Some(surface) = surf_opt else {
        return Ok(());
    };
    let (uinf, usup, vinf, vsup) = surface.bounds();
    let ad = GeomAdaptorSurface::new(&surface)?;

    if let Surface::RectangularTrimmed(rt) = surface.as_ref() {
        if matches!(
            rt.basis_surface().as_ref(),
            Surface::RectangularTrimmed(_) | Surface::Offset(_)
        ) {
            return Ok(());
        }
    }
    if let Surface::Offset(off) = surface.as_ref() {
        if matches!(
            off.basis_surface().as_ref(),
            Surface::RectangularTrimmed(_) | Surface::Offset(_)
        ) {
            return Ok(());
        }
    }

    let is_u_per = ad.is_u_periodic();
    let is_v_per = ad.is_v_periodic();
    let a_type = ad.get_type();
    let enlarge = matches!(
        a_type,
        SurfaceType::BezierSurface
            | SurfaceType::BSplineSurface
            | SurfaceType::SurfaceOfExtrusion
            | SurfaceType::SurfaceOfRevolution
            | SurfaceType::Cylinder
    );

    if !is_u_per && enlarge {
        if !precision::is_infinite(*the_umin) && (*the_umin - uinf) > delta {
            *the_umin -= delta;
        } else {
            *the_umin = uinf;
        }
        if !precision::is_infinite(*the_umax) && (usup - *the_umax) > delta {
            *the_umax += delta;
        } else {
            *the_umax = usup;
        }
    }
    if !is_v_per && enlarge {
        if !precision::is_infinite(*the_vmin) && (*the_vmin - vinf) > delta {
            *the_vmin -= delta;
        } else {
            *the_vmin = vinf;
        }
        if !precision::is_infinite(*the_vmax) && (vsup - *the_vmax) > delta {
            *the_vmax += delta;
        } else {
            *the_vmax = vsup;
        }
    }

    if is_u_per || is_v_per {
        let mut correct = false;
        let mut correct_u = false;
        let mut correct_v = false;
        let mut bx = BndBox2d::new();
        let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            let mut edge = occt_topo::Edge::from_shape_unchecked(exp.current().clone());
            if bt::is_closed_on_face(&edge, face) {
                correct = true;
                for i in 0..2 {
                    edge.set_orientation(if i == 0 {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    });
                    let (c_opt, f, l, _) = bt::curve_on_surface(&edge, face);
                    let Some(c) = c_opt else {
                        correct = false;
                        break;
                    };
                    let Curve2d::Line(ref ln) = c.as_ref() else {
                        correct = false;
                        break;
                    };
                    let u_dir = Dir2d::new(1.0, 0.0)?;
                    let v_dir = Dir2d::new(0.0, 1.0)?;
                    let ang_tol = precision::angular();
                    correct_u = correct_u || ln.lin2d().direction().is_parallel(&v_dir, ang_tol);
                    correct_v = correct_v || ln.lin2d().direction().is_parallel(&u_dir, ang_tol);
                    bx.add_pnt(&c.value(f)?);
                    bx.add_pnt(&c.value(l)?);
                }
                if !correct {
                    break;
                }
            }
            exp.next();
        }
        if correct {
            if let Ok((umin, vmin, umax, vmax)) = bx.get() {
                if is_u_per && correct_u {
                    if *the_umin < umin {
                        *the_umin = umin;
                    }
                    if *the_umax > umax {
                        *the_umax = umax;
                    }
                }
                if is_v_per && correct_v {
                    if *the_vmin < vmin {
                        *the_vmin = vmin;
                    }
                    if *the_vmax > vmax {
                        *the_vmax = vmax;
                    }
                }
            }
        }
    }
    Ok(())
}

fn approx_with_pcurves(cyl: &occt_gp::Cylinder, sph: &occt_gp::Sphere) -> bool {
    let r1 = cyl.radius();
    let r2 = sph.radius();
    let eps = 1.0e-7;
    let rc2 = r1 * r1;
    let loc_sph = sph.position().location();
    let dir_sph = sph.position().direction();
    let lin_cyl = occt_gp::Lin::new(*cyl.axis());

    let apex1 = Pnt::from_xyz(loc_sph.xyz() + dir_sph.xyz() * r2);
    if (lin_cyl.square_distance(&apex1) - rc2).abs() < eps {
        return false;
    }
    let apex2 = Pnt::from_xyz(loc_sph.xyz() - dir_sph.xyz() * r2);
    if (lin_cyl.square_distance(&apex2) - rc2).abs() < eps {
        return false;
    }
    if r1 < 2.0 * r2 {
        return true;
    }
    let dist = lin_cyl.distance(loc_sph);
    let d_rel = (dist - r1).abs() / r2;
    if d_rel > 0.2 {
        return true;
    }
    let par = elclib::parameter_lin(&lin_cyl, loc_sph);
    let p = elclib::value_lin(par, &lin_cyl);
    let v = occt_gp::Vec3::from_points(&p, loc_sph);
    let dd = v.dot(&occt_gp::Vec3::from_dir(sph.position().x_direction()));
    if dist < r1 && dd > 0.0 {
        return false;
    }
    if dist > r1 && dd < 0.0 {
        return false;
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn parameter_out_of_boundary(
    the_par: f64,
    curve: &HCurve,
    face1: &Face,
    face2: &Face,
    other_par: f64,
    increase: bool,
    tol: f64,
    ctx: &mut Context,
) -> Result<Option<f64>> {
    let mut cur_par = the_par;
    let mut state = State::On;
    let mut iter = 0;
    let delta = cmax(tol * 0.1, precision::confusion());
    while state == State::On {
        cur_par = if increase {
            cur_par + delta
        } else {
            cur_par - delta
        };
        let p = curve.d0(cur_par)?;
        if let Some((u, v, _)) = ctx.project_point_on_face_surf_pub(&p, face1)? {
            state = ctx.state_point_face(face1, &Pnt2d::new(u, v))?;
        }
        if state != State::On {
            if let Some((u, v, _)) = ctx.project_point_on_face_surf_pub(&p, face2)? {
                state = ctx.state_point_face(face2, &Pnt2d::new(u, v))?;
            }
        }
        if iter > 11 {
            break;
        }
        iter += 1;
    }
    if iter <= 11 {
        let mut new_par = cur_par;
        if (increase && cur_par >= other_par) || (!increase && cur_par <= other_par) {
            new_par = other_par;
        }
        Ok(Some(new_par))
    } else {
        Ok(None)
    }
}

fn find_max_distance_face(
    curve: &HCurve,
    first: f64,
    last: f64,
    face: &Face,
    ctx: &mut Context,
) -> Result<f64> {
    let nb_s = 11.0;
    let dt = (last - first) / nb_s;
    let eps = 1.0e-4 * dt;
    let mut d_max = 0.0;
    let mut t2 = first;
    loop {
        let t1 = t2;
        t2 += dt;
        if t2 > last {
            break;
        }
        let d = find_max_distance_seg(curve, t1, t2, face, eps, ctx)?;
        if d > d_max {
            d_max = d;
        }
    }
    Ok(d_max)
}

fn find_max_distance_seg(
    c: &HCurve,
    first: f64,
    last: f64,
    face: &Face,
    eps: f64,
    ctx: &mut Context,
) -> Result<f64> {
    let cf = 0.618_033_988_749_894_9;
    let mut a = first;
    let mut b = last;
    let mut x1 = b - cf * (b - a);
    let mut f1 = max_distance_eval(c, x1, face, ctx)?;
    let mut x2 = a + cf * (b - a);
    let mut f2 = max_distance_eval(c, x2, face, ctx)?;
    while (x1 - x2).abs() > eps {
        if f1 > f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - cf * (b - a);
            f1 = max_distance_eval(c, x1, face, ctx)?;
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + cf * (b - a);
            f2 = max_distance_eval(c, x2, face, ctx)?;
        }
    }
    let x = 0.5 * (a + b);
    let mut f = max_distance_eval(c, x, face, ctx)?;
    if f1 > f {
        f = f1;
    }
    if f2 > f {
        f = f2;
    }
    Ok(f)
}

fn max_distance_eval(c: &HCurve, t: f64, face: &Face, ctx: &mut Context) -> Result<f64> {
    let p = c.d0(t)?;
    match ctx.project_point_on_face_surf_pub(&p, face)? {
        Some((_, _, d)) => Ok(d),
        None => Ok(0.0),
    }
}

fn check_pcurve(pc: &HCurve2d, face: &Face, ctx: &mut Context) -> Result<bool> {
    const N_POINTS: i32 = 23;
    let (mut umin, mut umax, mut vmin, mut vmax) = ctx.uv_bounds(face)?;
    let tol_u = cmax((umax - umin) * 0.01, precision::confusion());
    let tol_v = cmax((vmax - vmin) * 0.01, precision::confusion());
    let fp = pc.first_parameter();
    let lp = pc.last_parameter();

    let (surf_opt, _) = bt::surface(face);
    let Some(mut surf) = surf_opt else {
        return Ok(false);
    };
    if let Surface::RectangularTrimmed(rt) = surf.as_ref() {
        surf = rt.basis_surface().clone();
    }
    let pnt = pc.value((fp + lp) / 2.0)?;
    let (u, v) = (pnt.x(), pnt.y());
    if surf.is_u_periodic() {
        let per = surf.u_period()?;
        let mut nshift = ((u - umin) / per) as i32;
        if u < umin + per * (nshift as f64) {
            nshift -= 1;
        }
        umin += per * (nshift as f64);
        umax += per * (nshift as f64);
    }
    if surf.is_v_periodic() {
        let per = surf.v_period()?;
        let mut nshift = ((v - vmin) / per) as i32;
        if v < vmin + per * (nshift as f64) {
            nshift -= 1;
        }
        vmin += per * (nshift as f64);
        vmax += per * (nshift as f64);
    }

    let gac = occt_geom::Geom2dAdaptorCurve::new(pc)?;
    let nb_int = gac.nb_intervals(occt_geom::Shape::CN)?;
    let ti = gac.intervals(occt_geom::Shape::CN)?;
    let mut t = gac.first_parameter();
    for j in 0..(nb_int as usize) {
        let dt = (ti[j + 1] - ti[j]) / (N_POINTS as f64);
        for _ in 1..N_POINTS {
            t += dt;
            let p2d = gac.value(t)?;
            let (uu, vv) = (p2d.x(), p2d.y());
            if umin - uu > tol_u || uu - umax > tol_u || vmin - vv > tol_v || vv - vmax > tol_v {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
