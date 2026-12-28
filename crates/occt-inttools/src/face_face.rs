//! Port of `IntTools_FaceFace.{hxx,cxx}` (OCCT 8.0.2).

use std::sync::Arc;

use occt_approx::app_par_curves::MultiBSpCurve;
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::interpolate::Geom2dApiInterpolate;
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

use crate::coaxial;
use crate::parallel_extrusion;
use crate::context::Context;
use crate::curve::Curve3d;
use crate::error::{Error, Result};
use crate::exact_section::{self, Refined};
use crate::helpers::{cmax, cmin};
use crate::pnt_on_face::{PntOn2Faces, PntOnFace};
use crate::tools::Tools;
use crate::wline_tool::WLineTool;

/// How far off the surfaces a section may lie, as a length and as a part of its own length.
const FAR_OFF: f64 = 1e-2;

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

        let fuzz = self.my_fuzzy_value / 2.0;
        self.my_tol_f1 = bt::tolerance_face(&face1) + fuzz;
        self.my_tol_f2 = bt::tolerance_face(&face2) + fuzz;
        self.my_tol = self.my_tol_f1 + self.my_tol_f2;
        let tol_arc = self.my_tol;
        let mut tol_tang = tol_arc;

        // Fast exact analytic separation check for elementary surface pairs
        // (avoids expensive IntPatch / IntPolyh mesh intersections on disjoint faces
        // whose axis-aligned bounding boxes happen to overlap).
        if !f1.as_shape().is_same(f2.as_shape()) {
            let (b_a, b_b) = if b_reverse {
                (&bas2, &bas1)
            } else {
                (&bas1, &bas2)
            };
            if surfaces_are_analytically_separated(b_a, type1, b_b, type2, self.my_tol)? {
                self.my_is_done = true;
                self.my_tangent_faces = false;
                return Ok(());
            }
        }

        let s1_orig = bt::surface_transformed(&face1)?
            .ok_or(Error::NoSuchObject("FaceFace: null surface 1"))?;
        let s2_orig = bt::surface_transformed(&face2)?
            .ok_or(Error::NoSuchObject("FaceFace: null surface 2"))?;

        // Far-from-origin local-frame shift: when both faces sit far from the origin (> 1e3),
        // quadric implicit equations (Ax^2 + ... + J = 0) lose up to ~11 digits in J ~ |O|^2.
        // Translating both surfaces to the origin preserves UV parameterizations identically
        // and restores full f64 precision in IntPatch / QuadQuadGeo.
        let mut far_shift: Option<occt_gp::Vec3> = None;
        {
            let mut bb = occt_bnd::BndBox::new();
            let _ = occt_extrema2::brep_bnd::add(face1.as_shape(), &mut bb);
            let _ = occt_extrema2::brep_bnd::add(face2.as_shape(), &mut bb);
            if !bb.is_void() && !bb.is_whole() {
                if let Ok((x0, y0, z0, x1, y1, z1)) = bb.get() {
                    let cx = 0.5 * (x0 + x1);
                    let cy = 0.5 * (y0 + y1);
                    let cz = 0.5 * (z0 + z1);
                    if cx.is_finite()
                        && cy.is_finite()
                        && cz.is_finite()
                        && cx.abs().max(cy.abs()).max(cz.abs()) > 1.0e3
                    {
                        far_shift = Some(occt_gp::Vec3::new(cx, cy, cz));
                    }
                }
            }
        }
        let (s1, s2) = if let Some(sh) = far_shift {
            let mut tr_to = occt_gp::Trsf::new();
            tr_to.set_translation(&occt_gp::Vec3::new(-sh.x(), -sh.y(), -sh.z()));
            match (s1_orig.transformed(&tr_to), s2_orig.transformed(&tr_to)) {
                (Ok(ts1), Ok(ts2)) => {
                    for p2s in &mut self.my_list_of_pnts {
                        let p = *p2s.value();
                        let (u1, v1, u2, v2) = p2s.parameters();
                        p2s.set_value(&Pnt::new(p.x() - sh.x(), p.y() - sh.y(), p.z() - sh.z()), u1, v1, u2, v2);
                    }
                    (Arc::new(ts1), Arc::new(ts2))
                }
                _ => {
                    far_shift = None;
                    (s1_orig.clone(), s2_orig.clone())
                }
            }
        } else {
            (s1_orig.clone(), s2_orig.clone())
        };
        let unshift_results = |seq: &mut Vec<Curve3d>,
                               pnts: &mut Vec<PntOn2Faces>,
                               sh_opt: Option<occt_gp::Vec3>|
         -> Result<()> {
            let Some(sh) = sh_opt else {
                return Ok(());
            };
            let mut tr_back = occt_gp::Trsf::new();
            tr_back.set_translation(&sh);
            for ic in seq.iter_mut() {
                if let Some(c) = ic.curve() {
                    let tc = Arc::new(c.transformed(&tr_back)?);
                    ic.set_curve(Some(tc));
                }
            }
            for p2f in pnts.iter_mut() {
                let mut pf1 = p2f.p1().clone();
                let q1 = *pf1.pnt();
                pf1.set_pnt(Pnt::new(q1.x() + sh.x(), q1.y() + sh.y(), q1.z() + sh.z()));
                let mut pf2 = p2f.p2().clone();
                let q2 = *pf2.pnt();
                pf2.set_pnt(Pnt::new(q2.x() + sh.x(), q2.y() + sh.y(), q2.z() + sh.z()));
                *p2f = PntOn2Faces::new(pf1, pf2);
            }
            Ok(())
        };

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
            self.my_hs1 = Some(GeomAdaptorSurface::with_bounds(&s1_orig, u1, u2, v1, v2, 0.0, 0.0)?);
            let (u1b, u2b, v1b, v2b) = ctx.uv_bounds(&face2)?;
            self.my_hs2 = Some(GeomAdaptorSurface::with_bounds(&s2_orig, u1b, u2b, v1b, v2b, 0.0, 0.0)?);
            unshift_results(&mut self.my_seq_of_curve, &mut self.my_pnts, far_shift)?;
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

        // Coincident analytic quadric/plane/torus vs B-spline/Bézier surface (e.g. a swept
        // thread crest lying identically on a coaxial cylinder): IntPatch_ImpPrmIntersection
        // contouring F(S(u,v)) = 0 on an identically-zero residual produces noisy wandering
        // WLines that inflate vertex tolerances. Detect exact coincidence directly and report
        // tangent/coincident faces so PaveFiller uses the exact boundary curves instead.
        if !f1.as_shape().is_same(f2.as_shape()) {
            let b1_uv = ctx.uv_bounds(&face1)?;
            let b2_uv = ctx.uv_bounds(&face2)?;
            let tol_coinc = self.my_tol.max(1.0e-6) * 5.0;
            let is_coinc = match (
                is_f1_quad || type1 == SurfaceType::Plane || type1 == SurfaceType::Sphere,
                is_f2_quad || type2 == SurfaceType::Plane || type2 == SurfaceType::Sphere,
                matches!(type1, SurfaceType::BSplineSurface | SurfaceType::BezierSurface),
                matches!(type2, SurfaceType::BSplineSurface | SurfaceType::BezierSurface),
            ) {
                (true, _, false, true) => {
                    bspline_lies_on_analytic_surface(&s1, &s2, b2_uv, tol_coinc)
                }
                (_, true, true, false) => {
                    bspline_lies_on_analytic_surface(&s2, &s1, b1_uv, tol_coinc)
                }
                _ => false,
            };
            if is_coinc {
                self.my_is_done = true;
                self.my_tangent_faces = true;
                if far_shift.is_some() {
                    self.my_hs1 = Some(GeomAdaptorSurface::with_bounds(
                        &s1_orig, u1f, u1l, v1f, v1l, 0.0, 0.0,
                    )?);
                    self.my_hs2 = Some(GeomAdaptorSurface::with_bounds(
                        &s2_orig, u2f, u2l, v2f, v2l, 0.0, 0.0,
                    )?);
                }
                return Ok(());
            }
        }

        // Coaxial surfaces of revolution: the section is the parallels through the meridians' crossings.
        if coaxial::applies(type1, type2) && !f1.as_shape().is_same(f2.as_shape()) {
            let b1 = ctx.uv_bounds(&face1)?;
            let b2 = ctx.uv_bounds(&face2)?;
            if let Some((axis, pars, rev)) = coaxial::parallels(&hs1, b1, &hs2, b2, self.my_tol)? {
                let x = coaxial::x_direction(&axis, &rev);
                for p in &pars {
                    let c3d = coaxial::circle(&axis, p, x)?;
                    let mut a_curve = Curve3d::empty();
                    a_curve.set_curve(Some(Arc::new(Curve::Trimmed(TrimmedCurve::new(
                        c3d.clone(),
                        0.0,
                        std::f64::consts::TAU,
                        true,
                        true,
                    )?))));
                    for (k, approx) in [(0, self.my_approx1), (1, self.my_approx2)] {
                        if !approx {
                            continue;
                        }
                        let (hs, w) = if k == 0 { (&hs1, p.s1) } else { (&hs2, p.s2) };
                        let c2d = match rev[k] {
                            Some((xr, sg)) => {
                                Some(coaxial::iso_pcurve(&axis, x, p.xr[k].unwrap_or(xr), sg, w)?)
                            }
                            None => {
                                let mut tol_pc = self.my_tol_approx;
                                let mut c2d = None;
                                IntSS::build_pcurves(
                                    0.0,
                                    std::f64::consts::TAU,
                                    &mut tol_pc,
                                    hs.surface().unwrap(),
                                    &c3d,
                                    &mut c2d,
                                )?;
                                c2d
                            }
                        };
                        if k == 0 {
                            a_curve.set_first_curve2d(c2d);
                        } else {
                            a_curve.set_second_curve2d(c2d);
                        }
                    }
                    self.my_seq_of_curve.push(a_curve);
                }
                self.compute_tol_reached3d(&hs1, &hs2, ctx)?;
                unshift_results(&mut self.my_seq_of_curve, &mut self.my_pnts, far_shift)?;
                if b_reverse {
                    for ic in &mut self.my_seq_of_curve {
                        let c1 = ic.first_curve2d().cloned();
                        let c2 = ic.second_curve2d().cloned();
                        ic.set_first_curve2d(c2);
                        ic.set_second_curve2d(c1);
                    }
                }
                self.my_is_done = true;
                return Ok(());
            }
        }

        // Parallel surfaces of extrusion: the section is the straight lines through the
        // 2D crossings of their projected cross-section curves.
        if parallel_extrusion::applies(type1, type2) && !f1.as_shape().is_same(f2.as_shape()) {
            let b1 = ctx.uv_bounds(&face1)?;
            let b2 = ctx.uv_bounds(&face2)?;
            if let Some(curves) = parallel_extrusion::intersect(
                &hs1,
                b1,
                &hs2,
                b2,
                self.my_tol,
                self.my_approx1,
                self.my_approx2,
            )? {
                self.my_seq_of_curve.extend(curves);
                self.compute_tol_reached3d(&hs1, &hs2, ctx)?;
                unshift_results(&mut self.my_seq_of_curve, &mut self.my_pnts, far_shift)?;
                if b_reverse {
                    for ic in &mut self.my_seq_of_curve {
                        let c1 = ic.first_curve2d().cloned();
                        let c2 = ic.second_curve2d().cloned();
                        ic.set_first_curve2d(c2);
                        ic.set_second_curve2d(c1);
                    }
                }
                self.my_is_done = true;
                return Ok(());
            }
        }

        // Shared-apex non-coaxial obtuse cones: upstream OCCT's QuadQuadGeo::cone_cone reverses
        // the second axis when dot(d1, d2) < 0, finding only positive-vs-negative nappe lines and
        // missing positive-vs-positive nappe intersections. Solve all valid nappe pairs directly.
        if type1 == SurfaceType::Cone
            && type2 == SurfaceType::Cone
            && !f1.as_shape().is_same(f2.as_shape())
        {
            if let Some(curves) = intersect_shared_apex_obtuse_cones(
                &hs1,
                &hs2,
                self.my_tol,
                self.my_approx1,
                self.my_approx2,
            )? {
                self.my_seq_of_curve.extend(curves);
                self.compute_tol_reached3d(&hs1, &hs2, ctx)?;
                unshift_results(&mut self.my_seq_of_curve, &mut self.my_pnts, far_shift)?;
                if b_reverse {
                    for ic in &mut self.my_seq_of_curve {
                        let c1 = ic.first_curve2d().cloned();
                        let c2 = ic.second_curve2d().cloned();
                        ic.set_first_curve2d(c2);
                        ic.set_second_curve2d(c1);
                    }
                }
                self.my_is_done = true;
                return Ok(());
            }
        }

        let sa1 = SurfaceAdaptor::Geom(hs1.clone());
        let sa2 = SurfaceAdaptor::Geom(hs2.clone());
        // IntTools_TopolTool, whose sampling overrides decide IntPatch's start points.
        let mut dom1 = BaseTopolTool::new_int_tools(&sa1)?;
        let mut dom2 = BaseTopolTool::new_int_tools(&sa2)?;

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
            let mut lines = Vec::with_capacity(nb_lin as usize);
            for i in 1..=nb_lin {
                lines.push(self.my_intersector.line(i)?.clone());
            }
            carry_on_over_seams(&mut lines, (&sa1, &mut dom1), (&sa2, &mut dom2), (&hs1, &hs2), [tol_tang, tol_arc, deflection, uv_max_step])?;
            snap_tangent_wline_endpoints(&mut lines, &hs1, &hs2, &face1, &face2, tol_arc, far_shift, ctx)?;
            clean_tangent_zones(&mut lines, &hs1, &hs2, &face1, &face2, tol_arc, far_shift, ctx)?;
            for line in &lines {
                self.make_curve(line, &hs1, &hs2, &mut dom1, &mut dom2, tol_arc, ctx)?;
            }
            self.compute_tol_reached3d(&hs1, &hs2, ctx)?;
            self.lay_on_both_surfaces(&hs1, &hs2, ctx)?;

            if b_reverse {
                for ic in &mut self.my_seq_of_curve {
                    let c1 = ic.first_curve2d().cloned();
                    let c2 = ic.second_curve2d().cloned();
                    ic.set_first_curve2d(c2);
                    ic.set_second_curve2d(c1);
                }
                for p2f in &mut self.my_pnts {
                    let pf1 = p2f.p1().clone();
                    let pf2 = p2f.p2().clone();
                    *p2f = PntOn2Faces::new(pf2, pf1);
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
            unshift_results(&mut self.my_seq_of_curve, &mut self.my_pnts, far_shift)?;
            if far_shift.is_some() {
                self.my_hs1 = Some(GeomAdaptorSurface::with_bounds(&s1_orig, u1f, u1l, v1f, v1l, 0.0, 0.0)?);
                self.my_hs2 = Some(GeomAdaptorSurface::with_bounds(&s2_orig, u2f, u2l, v2f, v2l, 0.0, 0.0)?);
            }
        }
        Ok(())
    }

    /// Lays every section curve that is not where its surfaces cross again, exactly.
    fn lay_on_both_surfaces(
        &mut self,
        hs1: &GeomAdaptorSurface,
        hs2: &GeomAdaptorSurface,
        ctx: &mut Context,
    ) -> Result<()> {
        let smooth = exact_section::both_smooth(hs1, hs2);
        let better: Vec<Refined> =
            self.my_seq_of_curve.iter().map(|ic| exact_section::refined(ic, hs1, hs2, smooth)).collect();
        // Between smooth surfaces a curve only strays beside a place where they touch. The sections meet
        // there, and would no longer if one of them moved alone.
        let alone = smooth && better.iter().any(|b| matches!(b, Refined::Lost));
        let mut changed = false;
        for (ic, better) in self.my_seq_of_curve.iter_mut().zip(better) {
            if let (Refined::Laid(better), false) = (better, alone) {
                *ic = better;
                changed = true;
            }
        }
        if changed {
            self.compute_tol_reached3d(hs1, hs2, ctx)?;
        }
        // Where the surfaces only touch, the walk can run off along nothing. What is left then is a
        // curve on neither, and as an edge its tolerance would swallow the vertices around it.
        self.my_seq_of_curve.retain(|ic| {
            let tol = ic.tolerance();
            let length = || ic.curve().and_then(|c| chords(c).ok());
            tol <= FAR_OFF || length().is_none_or(|length| tol <= FAR_OFF * length)
        });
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
        input_line: &PatchLine,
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
            let line = input_line.clone();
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
                    if typl == occt_intss::intpatch::line::IType::Circle {
                        let c = gl.circle()?;
                        let (t1, t2) = (hs1.get_type(), hs2.get_type());
                        let is_phantom_tangent = match (t1, t2) {
                            (SurfaceType::Sphere, SurfaceType::Sphere) => {
                                let (s1, s2) = (hs1.sphere()?, hs2.sphere()?);
                                let d = s1.location().distance(s2.location());
                                let (r1, r2) = (s1.radius(), s2.radius());
                                let depth = (r1 + r2 - d).min(d - (r1 - r2).abs());
                                depth <= 1.0e-11 * r1.max(r2).max(1.0)
                            }
                            (SurfaceType::Plane, SurfaceType::Sphere) => {
                                let (pl, sp) = (hs1.plane()?, hs2.sphere()?);
                                let depth = sp.radius() - pl.distance(sp.location());
                                depth <= 1.0e-11 * sp.radius().max(1.0)
                            }
                            (SurfaceType::Sphere, SurfaceType::Plane) => {
                                let (sp, pl) = (hs1.sphere()?, hs2.plane()?);
                                let depth = sp.radius() - pl.distance(sp.location());
                                depth <= 1.0e-11 * sp.radius().max(1.0)
                            }
                            _ => false,
                        };
                        if is_phantom_tangent {
                            let pt = *c.location();
                            let (u1, v1, u2, v2) = surf_parameters(hs1, hs2, &pt)?;
                            if ctx.is_point_in_on_face(&face1, &Pnt2d::new(u1, v1))?
                                && ctx.is_point_in_on_face(&face2, &Pnt2d::new(u2, v2))?
                            {
                                let mut pf1 = PntOnFace::new();
                                pf1.init(face1.clone(), pt, u1, v1);
                                let mut pf2 = PntOnFace::new();
                                pf2.init(face2.clone(), pt, u2, v2);
                                self.my_pnts.push(PntOn2Faces::new(pf1, pf2));
                            }
                            break 'reapprox;
                        }
                    }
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
                                c2d = fix_sphere_meridian_pcurve(c2d, hs1, &newc, fprm, lprm);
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
                                c2d = fix_sphere_meridian_pcurve(c2d, hs2, &newc, fprm, lprm);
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
                                c2d = fix_sphere_meridian_pcurve(c2d, hs1, &newc, fprm, lprm);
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
                                c2d = fix_sphere_meridian_pcurve(c2d, hs2, &newc, fprm, lprm);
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
                                        c2d = fix_sphere_meridian_pcurve(c2d, hs1, &newc, fprm, lprm);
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
                                        c2d = fix_sphere_meridian_pcurve(c2d, hs2, &newc, fprm, lprm);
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
                    let max_wline_gap = cmax(1000.0 * the_toler, 1.0e-2);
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
                            if !wline_part_is_geometrically_valid(
                                &wl,
                                ifprm,
                                ilprm,
                                hs1,
                                hs2,
                                max_wline_gap,
                            ) {
                                continue;
                            }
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
                            if !wline_part_is_geometrically_valid(
                                &wl,
                                ifprm,
                                ilprm,
                                hs1,
                                hs2,
                                max_wline_gap,
                            ) {
                                continue;
                            }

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
                                        let h: HCurve2d = Arc::new(Curve2d::BSpline(bs1));
                                        if !reject_surface && !re_approx && !is_curve_valid(&h)? {
                                            re_approx = true;
                                            continue 'reapprox;
                                        }
                                        a_curve.set_first_curve2d(Some(h));
                                    }
                                    if self.my_approx2 {
                                        let p2d2 = mbspc_curve2d(mbspc, 2, nb_poles);
                                        let mut bs2 = BSplineCurve2d::new(p2d2, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, TOLCHECK, TOLANGCHECK, true, true);
                                        let h: HCurve2d = Arc::new(Curve2d::BSpline(bs2));
                                        if !reject_surface && !re_approx && !is_curve_valid(&h)? {
                                            re_approx = true;
                                            continue 'reapprox;
                                        }
                                        a_curve.set_second_curve2d(Some(h));
                                    }
                                    a_curve.set_tolerance(tol_c);
                                    if typs2 == SurfaceType::BSplineSurface {
                                        if let Some(refined) = maybe_refine_plane_bspline_curve(
                                            &a_curve,
                                            &wl,
                                            ifprm,
                                            ilprm,
                                            hs1,
                                            hs2,
                                            self.my_approx1,
                                            self.my_approx2,
                                            self.my_tol_approx,
                                        ) {
                                            a_curve = refined;
                                        }
                                    }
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
                                        if !reject_surface && !re_approx && !is_curve_valid(&h)? {
                                            re_approx = true;
                                            continue 'reapprox;
                                        }
                                        b_pcurves_ok = check_pcurve(&h, &face2, ctx)?;
                                        a_curve.set_second_curve2d(Some(h));
                                    }
                                    if self.my_approx1 {
                                        let p2d1 = mbspc_curve2d(mbspc, 1, nb_poles);
                                        let mut bs2 = BSplineCurve2d::new(p2d1, knots.to_vec(), mults.to_vec(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, TOLCHECK, TOLANGCHECK, true, true);
                                        let h: HCurve2d = Arc::new(Curve2d::BSpline(bs2));
                                        if !reject_surface && !re_approx && !is_curve_valid(&h)? {
                                            re_approx = true;
                                            continue 'reapprox;
                                        }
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
                                        if typs1 == SurfaceType::BSplineSurface {
                                            if let Some(refined) = maybe_refine_plane_bspline_curve(
                                                &a_curve,
                                                &wl,
                                                ifprm,
                                                ilprm,
                                                hs1,
                                                hs2,
                                                self.my_approx1,
                                                self.my_approx2,
                                                self.my_tol_approx,
                                            ) {
                                                a_curve = refined;
                                            }
                                        }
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
                                    if wline_approx_exploded(&a_curve, hs1, hs2, tol_c) {
                                        if let Some(rebuilt) = rebuild_wline_curve_from_points(
                                            &wl,
                                            ifprm,
                                            ilprm,
                                            hs1,
                                            hs2,
                                            self.my_approx1,
                                            self.my_approx2,
                                            tol_c,
                                        ) {
                                            a_curve = rebuilt;
                                        }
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

/// The length of a curve, measured along a few chords.
fn chords(c: &Curve) -> Result<f64> {
    let (first, last) = (c.first_parameter(), c.last_parameter());
    let mut length = 0.0;
    let mut before = c.d0(first)?;
    for i in 1..=16 {
        let p = c.d0(first + (last - first) * f64::from(i) / 16.0)?;
        length += p.distance(&before);
        before = p;
    }
    Ok(length)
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

fn surfaces_are_analytically_separated(
    bas1: &occt_brepadaptor::BRepAdaptorSurface,
    t1: SurfaceType,
    bas2: &occt_brepadaptor::BRepAdaptorSurface,
    t2: SurfaceType,
    tol: f64,
) -> Result<bool> {
    use occt_gp::Vec3;
    let sep_tol = 2.0 * tol + 1.0e-6;
    // Note: sort_types puts higher index_type first, so check both orders cleanly.
    match (t1, t2) {
        (SurfaceType::Sphere, SurfaceType::Sphere) => {
            let s1 = bas1.sphere()?;
            let s2 = bas2.sphere()?;
            let d = s1.location().distance(s2.location());
            let (r1, r2) = (s1.radius(), s2.radius());
            Ok(d > r1 + r2 + sep_tol || d + r1 < r2 - sep_tol || d + r2 < r1 - sep_tol)
        }
        (SurfaceType::Sphere, SurfaceType::Plane) => {
            let s = bas1.sphere()?;
            let p = bas2.plane()?;
            Ok(p.distance(s.location()) > s.radius() + sep_tol)
        }
        (SurfaceType::Plane, SurfaceType::Sphere) => {
            let p = bas1.plane()?;
            let s = bas2.sphere()?;
            Ok(p.distance(s.location()) > s.radius() + sep_tol)
        }
        (SurfaceType::Sphere, SurfaceType::Cylinder) => {
            let s = bas1.sphere()?;
            let c = bas2.cylinder()?;
            let d = occt_gp::Lin::new(*c.axis()).distance(s.location());
            let (rs, rc) = (s.radius(), c.radius());
            Ok(d - rs > rc + sep_tol || d + rs < rc - sep_tol)
        }
        (SurfaceType::Cylinder, SurfaceType::Sphere) => {
            let c = bas1.cylinder()?;
            let s = bas2.sphere()?;
            let d = occt_gp::Lin::new(*c.axis()).distance(s.location());
            let (rs, rc) = (s.radius(), c.radius());
            Ok(d - rs > rc + sep_tol || d + rs < rc - sep_tol)
        }
        (SurfaceType::Cylinder, SurfaceType::Cylinder) => {
            let c1 = bas1.cylinder()?;
            let c2 = bas2.cylinder()?;
            let (r1, r2) = (c1.radius(), c2.radius());
            let u1 = Vec3::from_dir(c1.axis().direction());
            let u2 = Vec3::from_dir(c2.axis().direction());
            let cross = u1.crossed(&u2);
            let cm = cross.magnitude();
            if cm > 1.0e-12 {
                let d = Vec3::from_points(c1.location(), c2.location())
                    .dot(&cross)
                    .abs()
                    / cm;
                Ok(d > r1 + r2 + sep_tol)
            } else {
                let d = occt_gp::Lin::new(*c1.axis()).distance(c2.location());
                Ok(d > r1 + r2 + sep_tol || d + r1 < r2 - sep_tol || d + r2 < r1 - sep_tol)
            }
        }
        (SurfaceType::Torus, SurfaceType::Plane) => {
            let tor = bas1.torus()?;
            let p = bas2.plane()?;
            let tz = Vec3::from_dir(tor.axis().direction());
            let pn = Vec3::from_dir(p.axis().direction());
            let sin_a = pn.crossed(&tz).magnitude();
            Ok(p.distance(tor.location()) > tor.major_radius() * sin_a + tor.minor_radius() + sep_tol)
        }
        (SurfaceType::Plane, SurfaceType::Torus) => {
            let p = bas1.plane()?;
            let tor = bas2.torus()?;
            let tz = Vec3::from_dir(tor.axis().direction());
            let pn = Vec3::from_dir(p.axis().direction());
            let sin_a = pn.crossed(&tz).magnitude();
            Ok(p.distance(tor.location()) > tor.major_radius() * sin_a + tor.minor_radius() + sep_tol)
        }
        (SurfaceType::Torus, SurfaceType::Sphere) => {
            let tor = bas1.torus()?;
            let s = bas2.sphere()?;
            let (rmaj, rmin, rs) = (tor.major_radius(), tor.minor_radius(), s.radius());
            let d = tor.location().distance(s.location());
            let tz = Vec3::from_dir(tor.axis().direction());
            let h = Vec3::from_points(tor.location(), s.location()).dot(&tz).abs();
            Ok(d - rs > rmaj + rmin + sep_tol
                || (rmaj > rmin && d + rs < rmaj - rmin - sep_tol)
                || h > rmin + rs + sep_tol)
        }
        (SurfaceType::Sphere, SurfaceType::Torus) => {
            let s = bas1.sphere()?;
            let tor = bas2.torus()?;
            let (rmaj, rmin, rs) = (tor.major_radius(), tor.minor_radius(), s.radius());
            let d = tor.location().distance(s.location());
            let tz = Vec3::from_dir(tor.axis().direction());
            let h = Vec3::from_points(tor.location(), s.location()).dot(&tz).abs();
            Ok(d - rs > rmaj + rmin + sep_tol
                || (rmaj > rmin && d + rs < rmaj - rmin - sep_tol)
                || h > rmin + rs + sep_tol)
        }
        (SurfaceType::Torus, SurfaceType::Cylinder) => {
            let tor = bas1.torus()?;
            let c = bas2.cylinder()?;
            let r_outer = tor.major_radius() + tor.minor_radius();
            let d = occt_gp::Lin::new(*c.axis()).distance(tor.location());
            let rc = c.radius();
            Ok(d - r_outer > rc + sep_tol || d + r_outer < rc - sep_tol)
        }
        (SurfaceType::Cylinder, SurfaceType::Torus) => {
            let c = bas1.cylinder()?;
            let tor = bas2.torus()?;
            let r_outer = tor.major_radius() + tor.minor_radius();
            let d = occt_gp::Lin::new(*c.axis()).distance(tor.location());
            let rc = c.radius();
            Ok(d - r_outer > rc + sep_tol || d + r_outer < rc - sep_tol)
        }
        (SurfaceType::Torus, SurfaceType::Torus) => {
            let t1 = bas1.torus()?;
            let t2 = bas2.torus()?;
            let (rmaj1, rmin1) = (t1.major_radius(), t1.minor_radius());
            let (rmaj2, rmin2) = (t2.major_radius(), t2.minor_radius());
            let ro1 = rmaj1 + rmin1;
            let ro2 = rmaj2 + rmin2;
            let d = t1.location().distance(t2.location());
            if d > ro1 + ro2 + sep_tol
                || (rmaj1 > rmin1 && d + ro2 < rmaj1 - rmin1 - sep_tol)
                || (rmaj2 > rmin2 && d + ro1 < rmaj2 - rmin2 - sep_tol)
            {
                return Ok(true);
            }
            let tz1 = Vec3::from_dir(t1.axis().direction());
            let tz2 = Vec3::from_dir(t2.axis().direction());
            let sin_a = tz1.crossed(&tz2).magnitude();
            let v12 = Vec3::from_points(t1.location(), t2.location());
            Ok(v12.dot(&tz1).abs() > rmin1 + rmaj2 * sin_a + rmin2 + sep_tol
                || v12.dot(&tz2).abs() > rmin2 + rmaj1 * sin_a + rmin1 + sep_tol)
        }
        _ => Ok(false),
    }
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

/// IsCurveValid(PCurve): false when an open, non-periodic pcurve crosses itself (Geom2dInt_GInter on the
/// one curve, every tolerance 1e-10). MakeCurve then approximates the line again, without the surfaces.
fn is_curve_valid(pc: &HCurve2d) -> Result<bool> {
    let tolint = 1.0e-10;
    if pc.is_closed() || pc.is_periodic() {
        return Ok(true);
    }
    // Reject B-spline pcurves whose endpoint tangent reversed (e.g. negative lambda in
    // constrained least-squares fit), producing a hairpin hook past the endpoint or seam.
    if let Curve2d::BSpline(bs) = pc.as_ref() {
        let np = bs.nb_poles();
        if np >= 4 {
            let reversed_end = |i0: i32, i1: i32, i2: i32, i3: i32| -> bool {
                let (Ok(p0), Ok(p1), Ok(p2), Ok(p3)) =
                    (bs.pole(i0), bs.pole(i1), bs.pole(i2), bs.pole(i3))
                else {
                    return false;
                };
                let v1 = (p1.x() - p0.x(), p1.y() - p0.y());
                let v2 = (p2.x() - p0.x(), p2.y() - p0.y());
                let v3 = (p3.x() - p0.x(), p3.y() - p0.y());
                let m1 = v1.0.hypot(v1.1);
                let m2 = v2.0.hypot(v2.1);
                let m3 = v3.0.hypot(v3.1);
                if m1 <= tolint || m2 <= tolint || m3 <= tolint {
                    return false;
                }
                let d12 = v1.0 * v2.0 + v1.1 * v2.1;
                let d13 = v1.0 * v3.0 + v1.1 * v3.1;
                d12 < -1.0e-6 * m1 * m2 && d13 < -1.0e-6 * m1 * m3
            };
            if reversed_end(1, 2, 3, 4) || reversed_end(np, np - 1, np - 2, np - 3) {
                return Ok(false);
            }
        }
    }
    let (mut pf, mut pl) = (pc.first_parameter(), pc.last_parameter());
    let (pntf, pntl) = (pc.d0(pf)?, pc.d0(pl)?);
    let pca = occt_geom::Geom2dAdaptorCurve::new(pc)?;
    if !pca.is_periodic()? {
        pf = pf.max(pca.first_parameter());
        pl = pl.min(pca.last_parameter());
    }
    let pcd = occt_int2d::Domain::new(&pntf, pf, tolint, &pntl, pl, tolint);
    let mut pci = occt_int2d::GInter::new();
    pci.perform_self(&pca, &pcd, tolint, tolint)?;
    Ok(!(pci.is_done() && !pci.points().is_empty()))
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

/// Guards against a degenerate pole projection in `ProjLib_Sphere` when a great-circle
/// intersection passes through a sphere pole (`v = ±π/2`): `ProjLib` may assign an arbitrary
/// meridian `u` (e.g. `0` or `π`, off by `π/2`), yielding a huge 3D/2D mismatch. When a
/// pcurve on a `Sphere` fails a midpoint check and the 3D arc is a meridian (`u = const`),
/// rebuilds the exact trimmed `Line2d` pcurve from interior samples away from the poles.
fn fix_sphere_meridian_pcurve(
    c2d: Option<HCurve2d>,
    hs: &GeomAdaptorSurface,
    c3d: &HCurve,
    fprm: f64,
    lprm: f64,
) -> Option<HCurve2d> {
    if hs.get_type() != SurfaceType::Sphere {
        return c2d;
    }
    let sph = hs.sphere().ok()?;
    let surf = hs.surface()?;
    let t_mid = 0.5 * (fprm + lprm);
    let p_mid = c3d.d0(t_mid).ok()?;

    // Fast check: if the existing pcurve already agrees with `c3d` across endpoints & interior, keep it.
    if let Some(ref pc) = c2d {
        let mut max_err = 0.0_f64;
        let mut all_ok = true;
        for &frac in &[0.0, 0.25, 0.5, 0.75, 1.0] {
            let t = fprm + frac * (lprm - fprm);
            if let (Ok(uv), Ok(p3)) = (pc.value(t), c3d.d0(t)) {
                if let Ok(q) = surf.d0(uv.x(), uv.y()) {
                    max_err = max_err.max(q.distance(&p3));
                } else {
                    all_ok = false;
                }
            } else {
                all_ok = false;
            }
        }
        // Beside a pole a pcurve on the wrong meridian is hardly off in space, nor at a few samples.
        let beside = || sphere_axis_distance(&sph, c3d, fprm, lprm).is_some_and(|d| d > precision::confusion() && d < 1.0e-2 * sph.radius());
        if all_ok && max_err <= 1.0e-5 && !beside() {
            return c2d;
        }
    }

    let t_q1 = fprm + 0.25 * (lprm - fprm);
    let t_q3 = fprm + 0.75 * (lprm - fprm);
    let p_q1 = c3d.d0(t_q1).ok()?;
    let p_q3 = c3d.d0(t_q3).ok()?;

    let pos = sph.position();
    let rad = sph.radius();
    let (mut u_mid, v_mid) = elslib::sphere_parameters(pos, rad, &p_mid);
    let (u_q1, v_q1) = elslib::sphere_parameters(pos, rad, &p_q1);
    let (u_q3, v_q3) = elslib::sphere_parameters(pos, rad, &p_q3);

    // Check constant longitude modulo 2π.
    let angle_diff = |a: f64, b: f64| {
        let mut d = (a - b) % std::f64::consts::TAU;
        if d > std::f64::consts::PI {
            d -= std::f64::consts::TAU;
        } else if d < -std::f64::consts::PI {
            d += std::f64::consts::TAU;
        }
        d.abs()
    };
    if angle_diff(u_q1, u_mid) <= 1.0e-6 && angle_diff(u_q3, u_mid) <= 1.0e-6 {
        let dt = t_q3 - t_q1;
        if dt.abs() > 1.0e-12 {
            let dv_dt = (v_q3 - v_q1) / dt;
            if (dv_dt.abs() - 1.0).abs() <= 1.0e-5 {
                let sign_v = if dv_dt > 0.0 { 1.0 } else { -1.0 };

                // Shift `u_mid` into `[hs.first_u_parameter(), hs.last_u_parameter()]`.
                let umin = hs.first_u_parameter();
                let umax = hs.last_u_parameter();
                while u_mid < umin - 1.0e-9 {
                    u_mid += std::f64::consts::TAU;
                }
                while u_mid > umax + 1.0e-9 {
                    u_mid -= std::f64::consts::TAU;
                }

                let v0_at_zero = v_mid - sign_v * t_mid;
                if let Ok(dir) = Dir2d::new(0.0, sign_v) {
                    let ln: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(occt_gp::Ax2d::new(
                        Pnt2d::new(u_mid, v0_at_zero),
                        dir,
                    ))));
                    if let Ok(tr) = TrimmedCurve2d::new(ln, fprm, lprm, true, true) {
                        let trimmed: HCurve2d = Arc::new(Curve2d::Trimmed(tr));
                        let mut meridian_ok = true;
                        for &frac in &[0.0, 0.25, 0.5, 0.75, 1.0] {
                            let t = fprm + frac * (lprm - fprm);
                            if let (Ok(uv), Ok(p3)) = (trimmed.value(t), c3d.d0(t)) {
                                if let Ok(q) = surf.d0(uv.x(), uv.y()) {
                                    if q.distance(&p3) > 1.0e-6 {
                                        meridian_ok = false;
                                        break;
                                    }
                                } else {
                                    meridian_ok = false;
                                    break;
                                }
                            } else {
                                meridian_ok = false;
                                break;
                            }
                        }
                        if meridian_ok {
                            return Some(trimmed);
                        }
                    }
                }
            }
        }
    }

    // Fallback for curves passing very close to (but not through) a sphere pole where
    // `ProjLib_Sphere` either clamped to a meridian or lost precision: build an adaptively
    // refined cubic 2D B-spline directly from exact `elslib::sphere_parameters`.
    if let Some(refined) = build_adaptive_sphere_pcurve(&sph, hs, c3d, fprm, lprm) {
        return Some(refined);
    }
    c2d
}

/// How near the curve comes to the axis through the sphere's poles.
fn sphere_axis_distance(sph: &occt_gp::Sphere, c3d: &HCurve, fprm: f64, lprm: f64) -> Option<f64> {
    const N: usize = 48;
    let axis = sph.position().axis();
    let line = occt_gp::Lin::new(*axis);
    let at = |t: f64| c3d.d0(t).ok().map(|p| line.distance(&p));
    let step = (lprm - fprm) / N as f64;
    let far: Vec<f64> = (0..=N).map(|i| at(fprm + step * i as f64)).collect::<Option<_>>()?;
    let i = (0..=N).min_by(|&a, &b| far[a].total_cmp(&far[b]))?;
    let (mut a, mut b) = ((fprm + step * (i as f64 - 1.0)).max(fprm), (fprm + step * (i as f64 + 1.0)).min(lprm));
    let mut best = far[i];
    for _ in 0..60 {
        let (p, q) = (a + (b - a) * 0.381966, b - (b - a) * 0.381966);
        let (dp, dq) = (at(p)?, at(q)?);
        best = best.min(dp).min(dq);
        if dp < dq { b = q } else { a = p }
    }
    Some(best)
}

fn build_adaptive_sphere_pcurve(
    sph: &occt_gp::Sphere,
    hs: &GeomAdaptorSurface,
    c3d: &HCurve,
    fprm: f64,
    lprm: f64,
) -> Option<HCurve2d> {
    let surf = hs.surface()?;
    let pos = sph.position();
    let rad = sph.radius();
    let total_dt = lprm - fprm;
    if total_dt <= precision::p_confusion() {
        return None;
    }

    let umin = hs.first_u_parameter();
    let umax = hs.last_u_parameter();
    let tau = std::f64::consts::TAU;

    let mut ts: Vec<f64> = (0..=24)
        .map(|i| fprm + total_dt * (i as f64) / 24.0)
        .collect();
    let mut uvs: Vec<Pnt2d> = Vec::with_capacity(ts.len());
    for &t in &ts {
        let p = c3d.d0(t).ok()?;
        let (u, v) = elslib::sphere_parameters(pos, rad, &p);
        uvs.push(Pnt2d::new(u, v));
    }

    let unwrap_from_mid = |pts: &mut [Pnt2d]| {
        let n = pts.len();
        if n == 0 {
            return;
        }
        let mid = n / 2;
        let mut um = pts[mid].x();
        while um < umin - 1.0e-9 {
            um += tau;
        }
        while um > umax + 1.0e-9 {
            um -= tau;
        }
        pts[mid].set_x(um);
        for k in (mid + 1)..n {
            let prev = pts[k - 1].x();
            let cur = pts[k].x();
            pts[k].set_x(elclib::in_period(cur, prev - std::f64::consts::PI, prev + std::f64::consts::PI));
        }
        for k in (0..mid).rev() {
            let next = pts[k + 1].x();
            let cur = pts[k].x();
            pts[k].set_x(elclib::in_period(cur, next - std::f64::consts::PI, next + std::f64::consts::PI));
        }
    };

    unwrap_from_mid(&mut uvs);

    // Reject if the curve hits a pole directly (longitude is undefined there) or if the
    // unwrapped longitude range cannot fit within the sphere's U domain without crossing the seam.
    let mut u_lo = f64::INFINITY;
    let mut u_hi = f64::NEG_INFINITY;
    for pt in &uvs {
        if rad * (std::f64::consts::FRAC_PI_2 - pt.y().abs()) <= precision::confusion() {
            return None;
        }
        u_lo = u_lo.min(pt.x());
        u_hi = u_hi.max(pt.x());
    }
    if u_hi - u_lo > (umax - umin) - 1.0e-6 {
        return None;
    }
    let shift = if u_lo < umin - 1.0e-9 && u_hi + tau <= umax + 1.0e-9 {
        tau
    } else if u_hi > umax + 1.0e-9 && u_lo - tau >= umin - 1.0e-9 {
        -tau
    } else {
        0.0
    };
    if shift != 0.0 {
        for pt in &mut uvs {
            pt.set_x(pt.x() + shift);
        }
        u_lo += shift;
        u_hi += shift;
    }
    if u_lo < umin - 1.0e-6 || u_hi > umax + 1.0e-6 {
        return None;
    }

    let fit = |ts: &[f64], uvs: &[Pnt2d]| -> Option<HCurve2d> {
        let mut interp = Geom2dApiInterpolate::with_parameters(uvs, ts, false, 1.0e-12).ok()?;
        interp.perform().ok()?;
        if !interp.is_done() {
            return None;
        }
        Some(Arc::new(Curve2d::BSpline(interp.curve().ok()?.clone())))
    };

    let mut best_c2d = fit(&ts, &uvs)?;
    let eval_err = |pc: &HCurve2d, t0: f64, t1: f64| -> f64 {
        let mut m = 0.0_f64;
        for &f in &[0.25, 0.5, 0.75] {
            let tm = t0 + (t1 - t0) * f;
            if let (Ok(uv), Ok(p3)) = (pc.value(tm), c3d.d0(tm)) {
                if let Ok(q) = surf.d0(uv.x(), uv.y()) {
                    m = m.max(q.distance(&p3));
                }
            }
        }
        m
    };

    let mut best_err = (0..ts.len() - 1)
        .map(|i| eval_err(&best_c2d, ts[i], ts[i + 1]))
        .fold(0.0_f64, f64::max);

    // Beside a pole the longitude turns within a stretch too short for samples to notice in space, but an
    // area or a volume taken over the face counts that turn, so it is followed as well.
    let turns = |a: &Pnt2d, b: &Pnt2d| (b.x() - a.x()).abs() > 0.35;
    for _ in 0..40 {
        if (best_err <= 1.0e-7 && !uvs.windows(2).any(|w| turns(&w[0], &w[1]))) || ts.len() >= 513 {
            break;
        }
        let mut new_ts = Vec::with_capacity(ts.len() * 2);
        let mut new_uvs = Vec::with_capacity(uvs.len() * 2);
        let mut inserted = 0usize;
        for i in 0..ts.len() - 1 {
            new_ts.push(ts[i]);
            new_uvs.push(uvs[i]);
            let dt = ts[i + 1] - ts[i];
            if dt <= 1.0e-11 * total_dt || ts.len() + inserted >= 513 {
                continue;
            }
            let err = eval_err(&best_c2d, ts[i], ts[i + 1]);
            if err > 1.0e-7 || turns(&uvs[i], &uvs[i + 1]) {
                let tm = 0.5 * (ts[i] + ts[i + 1]);
                if let Ok(pm) = c3d.d0(tm) {
                    let (u, v) = elslib::sphere_parameters(pos, rad, &pm);
                    new_ts.push(tm);
                    new_uvs.push(Pnt2d::new(u, v));
                    inserted += 1;
                }
            }
        }
        new_ts.push(*ts.last().unwrap());
        new_uvs.push(*uvs.last().unwrap());
        if inserted == 0 {
            break;
        }
        unwrap_from_mid(&mut new_uvs);
        ts = new_ts;
        uvs = new_uvs;
        if let Some(cand) = fit(&ts, &uvs) {
            let err = (0..ts.len() - 1)
                .map(|i| eval_err(&cand, ts[i], ts[i + 1]))
                .fold(0.0_f64, f64::max);
            if err < best_err.max(1.0e-7) {
                best_err = err;
                best_c2d = cand;
            }
        }
    }

    if best_err <= 1.0e-5 {
        Some(best_c2d)
    } else {
        None
    }
}

/// Returns true if an approximated WLine 3D/2D curve pair diverges macroscopically from either
/// surface (e.g. polynomial ringing when a walking line passes close to a sphere pole).
fn wline_approx_exploded(
    curve: &Curve3d,
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    tol_c: f64,
) -> bool {
    let Some(c3d) = curve.curve() else {
        return false;
    };
    let (f, l) = (c3d.first_parameter(), c3d.last_parameter());
    if !f.is_finite() || !l.is_finite() || l <= f {
        return false;
    }
    let thresh = cmax(100.0 * tol_c, 1.0e-3);
    let pc1 = curve.first_curve2d();
    let pc2 = curve.second_curve2d();
    let s1 = hs1.surface();
    let s2 = hs2.surface();
    for k in 0..=16 {
        let t = f + (l - f) * (k as f64) / 16.0;
        let Ok(p3) = c3d.d0(t) else {
            return true;
        };
        if let (Some(pc), Some(s)) = (pc1, s1) {
            if let Ok(uv) = pc.value(t) {
                match s.d0(uv.x(), uv.y()) {
                    Ok(q) if p3.distance(&q) <= thresh => {}
                    _ => return true,
                }
            } else {
                return true;
            }
        }
        if let (Some(pc), Some(s)) = (pc2, s2) {
            if let Ok(uv) = pc.value(t) {
                match s.d0(uv.x(), uv.y()) {
                    Ok(q) if p3.distance(&q) <= thresh => {}
                    _ => return true,
                }
            } else {
                return true;
            }
        }
    }
    false
}

/// Rebuilds a WLine's 3D curve and 2D pcurves directly from the exact walking-line points
/// `[ifprm..=ilprm]` using chord-length parameterized cubic B-spline interpolation (falling back
/// to degree-1 polyline B-splines if interpolation fails).
#[allow(clippy::too_many_arguments)]
fn rebuild_wline_curve_from_points(
    wl: &occt_intss::intpatch::wline::WLine,
    ifprm: i32,
    ilprm: i32,
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    approx1: bool,
    approx2: bool,
    tol_c: f64,
) -> Option<Curve3d> {
    let n_raw = (ilprm - ifprm + 1) as usize;
    if n_raw < 2 {
        return None;
    }
    let mut p3s: Vec<Pnt> = Vec::with_capacity(n_raw);
    let mut uv1s: Vec<Pnt2d> = Vec::with_capacity(n_raw);
    let mut uv2s: Vec<Pnt2d> = Vec::with_capacity(n_raw);
    let mut params: Vec<f64> = Vec::with_capacity(n_raw);

    let (u1_per, v1_per) = (hs1.is_u_periodic(), hs1.is_v_periodic());
    let (u2_per, v2_per) = (hs2.is_u_periodic(), hs2.is_v_periodic());
    let u1_p = if u1_per { hs1.u_period().unwrap_or(std::f64::consts::TAU) } else { 0.0 };
    let v1_p = if v1_per { hs1.v_period().unwrap_or(std::f64::consts::TAU) } else { 0.0 };
    let u2_p = if u2_per { hs2.u_period().unwrap_or(std::f64::consts::TAU) } else { 0.0 };
    let v2_p = if v2_per { hs2.v_period().unwrap_or(std::f64::consts::TAU) } else { 0.0 };

    let mut acc = 0.0_f64;
    for idx in ifprm..=ilprm {
        let pt = wl.point(idx);
        let p = *pt.value();
        let (mut u1, mut v1, mut u2, mut v2) = pt.parameters();
        if let Some(&prev_p) = p3s.last() {
            let d3 = p.distance(&prev_p);
            let prev1 = *uv1s.last().unwrap();
            let prev2 = *uv2s.last().unwrap();
            if u1_p > 0.0 {
                u1 = elclib::in_period(u1, prev1.x() - 0.5 * u1_p, prev1.x() + 0.5 * u1_p);
            }
            if v1_p > 0.0 {
                v1 = elclib::in_period(v1, prev1.y() - 0.5 * v1_p, prev1.y() + 0.5 * v1_p);
            }
            if u2_p > 0.0 {
                u2 = elclib::in_period(u2, prev2.x() - 0.5 * u2_p, prev2.x() + 0.5 * u2_p);
            }
            if v2_p > 0.0 {
                v2 = elclib::in_period(v2, prev2.y() - 0.5 * v2_p, prev2.y() + 0.5 * v2_p);
            }
            let d_uv = ((u1 - prev1.x()).hypot(v1 - prev1.y()))
                .max((u2 - prev2.x()).hypot(v2 - prev2.y()));
            let step = d3.hypot(0.05 * d_uv);
            // Skip ultra-dense walker micro-steps (e.g. thousands of 1e-6 steps near a pole)
            // while preserving sharp UV turns and curve geometry.
            if idx < ilprm && d3 < 2.0e-2 && d_uv < 0.08 {
                continue;
            }
            if step <= 1.0e-12 && idx < ilprm {
                continue;
            }
            acc += step.max(1.0e-12);
        }
        p3s.push(p);
        uv1s.push(Pnt2d::new(u1, v1));
        uv2s.push(Pnt2d::new(u2, v2));
        params.push(acc);
    }

    if p3s.len() < 2 || acc <= 1.0e-12 {
        return None;
    }

    // Refine any coarse spans (e.g. a 0.28 mm gap left by the walker at an equator) by
    // inserting exact 4x4 Newton surface-surface intersection midpoints until the chord
    // midpoint agrees with both surfaces within 1e-7.
    let newton_mid = |a3: Pnt, b3: Pnt, a1: Pnt2d, b1: Pnt2d, a2: Pnt2d, b2: Pnt2d|
     -> Option<(Pnt, Pnt2d, Pnt2d)> {
        let chord = occt_gp::Vec3::from_points(&a3, &b3);
        let len = chord.magnitude();
        if len <= 1.0e-12 {
            return None;
        }
        let dir = chord.divided(len);
        let pmid = Pnt::new(
            0.5 * (a3.x() + b3.x()),
            0.5 * (a3.y() + b3.y()),
            0.5 * (a3.z() + b3.z()),
        );
        let mut x = [
            0.5 * (a1.x() + b1.x()),
            0.5 * (a1.y() + b1.y()),
            0.5 * (a2.x() + b2.x()),
            0.5 * (a2.y() + b2.y()),
        ];
        for _ in 0..8 {
            let d1_1 = hs1.d1(x[0], x[1]).ok()?;
            let d1_2 = hs2.d1(x[2], x[3]).ok()?;
            let (q1, du1, dv1) = (d1_1.p, d1_1.d1u, d1_1.d1v);
            let (q2, du2, dv2) = (d1_2.p, d1_2.d1u, d1_2.d1v);
            let r = [
                q1.x() - q2.x(),
                q1.y() - q2.y(),
                q1.z() - q2.z(),
                (q1.x() - pmid.x()) * dir.x()
                    + (q1.y() - pmid.y()) * dir.y()
                    + (q1.z() - pmid.z()) * dir.z(),
            ];
            let err = r[0].abs().max(r[1].abs()).max(r[2].abs()).max(r[3].abs());
            if err < 1.0e-12 {
                return Some((q1, Pnt2d::new(x[0], x[1]), Pnt2d::new(x[2], x[3])));
            }
            let mut a = [
                [du1.x(), dv1.x(), -du2.x(), -dv2.x(), -r[0]],
                [du1.y(), dv1.y(), -du2.y(), -dv2.y(), -r[1]],
                [du1.z(), dv1.z(), -du2.z(), -dv2.z(), -r[2]],
                [
                    du1.x() * dir.x() + du1.y() * dir.y() + du1.z() * dir.z(),
                    dv1.x() * dir.x() + dv1.y() * dir.y() + dv1.z() * dir.z(),
                    0.0,
                    0.0,
                    -r[3],
                ],
            ];
            // Gaussian elimination with partial pivoting on 4x5 augmented matrix
            for col in 0..4 {
                let mut piv = col;
                let mut max_v = a[col][col].abs();
                for row in (col + 1)..4 {
                    if a[row][col].abs() > max_v {
                        max_v = a[row][col].abs();
                        piv = row;
                    }
                }
                if max_v < 1.0e-15 {
                    return None;
                }
                if piv != col {
                    a.swap(col, piv);
                }
                let diag = a[col][col];
                for row in (col + 1)..4 {
                    let f = a[row][col] / diag;
                    for c in col..5 {
                        a[row][c] -= f * a[col][c];
                    }
                }
            }
            let mut dx = [0.0; 4];
            for row in (0..4).rev() {
                let mut sum = a[row][4];
                for c in (row + 1)..4 {
                    sum -= a[row][c] * dx[c];
                }
                dx[row] = sum / a[row][row];
            }
            for k in 0..4 {
                x[k] += dx[k];
            }
        }
        let q1 = hs1.value(x[0], x[1]).ok()?;
        let q2 = hs2.value(x[2], x[3]).ok()?;
        if q1.distance(&q2) < 1.0e-9 {
            Some((q1, Pnt2d::new(x[0], x[1]), Pnt2d::new(x[2], x[3])))
        } else {
            None
        }
    };

    for _round in 0..6 {
        if p3s.len() >= 8192 {
            break;
        }
        let mut np3 = Vec::with_capacity(p3s.len() + 64);
        let mut nuv1 = Vec::with_capacity(uv1s.len() + 64);
        let mut nuv2 = Vec::with_capacity(uv2s.len() + 64);
        let mut inserted = 0usize;
        for i in 0..p3s.len() - 1 {
            np3.push(p3s[i]);
            nuv1.push(uv1s[i]);
            nuv2.push(uv2s[i]);
            let p_lin = Pnt::new(
                0.5 * (p3s[i].x() + p3s[i + 1].x()),
                0.5 * (p3s[i].y() + p3s[i + 1].y()),
                0.5 * (p3s[i].z() + p3s[i + 1].z()),
            );
            let u1m = 0.5 * (uv1s[i].x() + uv1s[i + 1].x());
            let v1m = 0.5 * (uv1s[i].y() + uv1s[i + 1].y());
            let u2m = 0.5 * (uv2s[i].x() + uv2s[i + 1].x());
            let v2m = 0.5 * (uv2s[i].y() + uv2s[i + 1].y());
            let e1 = hs1.value(u1m, v1m).map(|q| q.distance(&p_lin)).unwrap_or(0.0);
            let e2 = hs2.value(u2m, v2m).map(|q| q.distance(&p_lin)).unwrap_or(0.0);
            let du_jump = (uv1s[i + 1].x() - uv1s[i].x()).abs().max((uv2s[i + 1].x() - uv2s[i].x()).abs());
            if e1.max(e2) > 5.0e-4 || du_jump > 0.35 {
                if let Some((qm, q1, q2)) =
                    newton_mid(p3s[i], p3s[i + 1], uv1s[i], uv1s[i + 1], uv2s[i], uv2s[i + 1])
                {
                    np3.push(qm);
                    nuv1.push(q1);
                    nuv2.push(q2);
                    inserted += 1;
                }
            }
        }
        np3.push(*p3s.last().unwrap());
        nuv1.push(*uv1s.last().unwrap());
        nuv2.push(*uv2s.last().unwrap());
        if inserted == 0 {
            break;
        }
        p3s = np3;
        uv1s = nuv1;
        uv2s = nuv2;
    }

    // Recompute normalized parameters on the refined sequence.
    params.clear();
    params.reserve(p3s.len());
    acc = 0.0;
    params.push(0.0);
    for i in 1..p3s.len() {
        let d3 = p3s[i].distance(&p3s[i - 1]);
        let d_uv = ((uv1s[i].x() - uv1s[i - 1].x()).hypot(uv1s[i].y() - uv1s[i - 1].y()))
            .max((uv2s[i].x() - uv2s[i - 1].x()).hypot(uv2s[i].y() - uv2s[i - 1].y()));
        acc += d3.hypot(0.05 * d_uv).max(1.0e-12);
        params.push(acc);
    }
    for t in &mut params {
        *t /= acc;
    }
    *params.last_mut().unwrap() = 1.0;

    // Build a local C1 Bessel piecewise cubic B-spline (mults [4, 3, ..., 3, 4]) using identical
    // knots `params` for 3D and both 2D pcurves. Unlike global C2 interpolation, local Bessel
    // Hermite tangents never suffer Runge oscillation across extreme step-size ratios near a pole.
    let n = p3s.len();
    let m = n - 1;
    let mut mults = vec![3i32; n];
    mults[0] = 4;
    mults[n - 1] = 4;

    let build_c1_3d = |pts: &[Pnt], ts: &[f64]| -> Option<HCurve> {
        let mut tangs = vec![occt_gp::XYZ::new(0.0, 0.0, 0.0); n];
        for i in 0..n {
            tangs[i] = if i == 0 {
                (pts[1].xyz() - pts[0].xyz()).divided(ts[1] - ts[0])
            } else if i == n - 1 {
                (pts[n - 1].xyz() - pts[n - 2].xyz()).divided(ts[n - 1] - ts[n - 2])
            } else {
                let h0 = ts[i] - ts[i - 1];
                let h1 = ts[i + 1] - ts[i];
                let s0 = (pts[i].xyz() - pts[i - 1].xyz()).divided(h0);
                let s1 = (pts[i + 1].xyz() - pts[i].xyz()).divided(h1);
                (s0.multiplied(h1) + s1.multiplied(h0)).divided(h0 + h1)
            };
        }
        let mut poles = Vec::with_capacity(3 * m + 1);
        for i in 0..m {
            let dt = ts[i + 1] - ts[i];
            let chord = (pts[i + 1].xyz() - pts[i].xyz()).modulus();
            let mut h_a = tangs[i].multiplied(dt / 3.0);
            let mut h_b = tangs[i + 1].multiplied(dt / 3.0);
            let max_h = 0.6 * chord;
            if h_a.modulus() > max_h && h_a.modulus() > 0.0 {
                h_a = h_a.multiplied(max_h / h_a.modulus());
            }
            if h_b.modulus() > max_h && h_b.modulus() > 0.0 {
                h_b = h_b.multiplied(max_h / h_b.modulus());
            }
            poles.push(pts[i]);
            poles.push(Pnt::from_xyz(pts[i].xyz() + h_a));
            poles.push(Pnt::from_xyz(pts[i + 1].xyz() - h_b));
        }
        poles.push(pts[m]);
        let bs = BSplineCurve::new(poles, ts.to_vec(), mults.clone(), 3, false).ok()?;
        Some(Arc::new(Curve::BSpline(bs)))
    };

    let build_c1_2d = |pts: &[Pnt2d], ts: &[f64]| -> Option<HCurve2d> {
        let mut tangs = vec![(0.0_f64, 0.0_f64); n];
        for i in 0..n {
            tangs[i] = if i == 0 {
                let dt = ts[1] - ts[0];
                ((pts[1].x() - pts[0].x()) / dt, (pts[1].y() - pts[0].y()) / dt)
            } else if i == n - 1 {
                let dt = ts[n - 1] - ts[n - 2];
                ((pts[n - 1].x() - pts[n - 2].x()) / dt, (pts[n - 1].y() - pts[n - 2].y()) / dt)
            } else {
                let h0 = ts[i] - ts[i - 1];
                let h1 = ts[i + 1] - ts[i];
                let s0x = (pts[i].x() - pts[i - 1].x()) / h0;
                let s0y = (pts[i].y() - pts[i - 1].y()) / h0;
                let s1x = (pts[i + 1].x() - pts[i].x()) / h1;
                let s1y = (pts[i + 1].y() - pts[i].y()) / h1;
                let tx = if s0x * s1x <= 0.0 {
                    0.0
                } else {
                    (h1 * s0x + h0 * s1x) / (h0 + h1)
                };
                let ty = if s0y * s1y <= 0.0 {
                    0.0
                } else {
                    (h1 * s0y + h0 * s1y) / (h0 + h1)
                };
                (tx, ty)
            };
        }
        let mut poles = Vec::with_capacity(3 * m + 1);
        for i in 0..m {
            let dt = ts[i + 1] - ts[i];
            let dx = pts[i + 1].x() - pts[i].x();
            let dy = pts[i + 1].y() - pts[i].y();
            let clamp_handle = |t_val: f64, d: f64| -> f64 {
                let h = t_val * dt / 3.0;
                if d == 0.0 || h * d < 0.0 {
                    0.0
                } else {
                    h.clamp(-0.5 * d.abs(), 0.5 * d.abs())
                }
            };
            let ax = clamp_handle(tangs[i].0, dx);
            let ay = clamp_handle(tangs[i].1, dy);
            let bx = clamp_handle(tangs[i + 1].0, dx);
            let by = clamp_handle(tangs[i + 1].1, dy);
            poles.push(pts[i]);
            poles.push(Pnt2d::new(pts[i].x() + ax, pts[i].y() + ay));
            poles.push(Pnt2d::new(pts[i + 1].x() - bx, pts[i + 1].y() - by));
        }
        poles.push(pts[m]);
        let bs = BSplineCurve2d::new(poles, ts.to_vec(), mults.clone(), 3, false).ok()?;
        Some(Arc::new(Curve2d::BSpline(bs)))
    };

    let c3d = build_c1_3d(&p3s, &params)
        .or_else(|| IntSS::make_bspline(wl, ifprm, ilprm).ok())?;
    let c2d1 = if approx1 {
        build_c1_2d(&uv1s, &params).or_else(|| {
            IntSS::make_bspline_2d(wl, ifprm, ilprm, true)
                .ok()
                .map(|b| Arc::new(Curve2d::BSpline(b)) as HCurve2d)
        })
    } else {
        None
    };
    let c2d2 = if approx2 {
        build_c1_2d(&uv2s, &params).or_else(|| {
            IntSS::make_bspline_2d(wl, ifprm, ilprm, false)
                .ok()
                .map(|b| Arc::new(Curve2d::BSpline(b)) as HCurve2d)
        })
    } else {
        None
    };

    Some(Curve3d::new(Some(c3d), c2d1, c2d2, tol_c, 0.0))
}

/// When `WLApprox` on a `Plane`–`BSplineSurface` walking line leaves a residual larger than
/// `5 * tol_approx` (typically when the walking line steps across a repeated C¹ knot of the
/// B-spline surface without placing a point on the knot line), rebuild the curve with exact
/// knot-line crossings and adaptive midpoint refinement using exact `N1 × N2` cubic Hermite
/// spans so the 3D curve and both 2D pcurves match the true intersection within `tol_approx`.
#[allow(clippy::too_many_arguments)]
fn maybe_refine_plane_bspline_curve(
    a_curve: &Curve3d,
    wl: &occt_intss::intpatch::wline::WLine,
    ifprm: i32,
    ilprm: i32,
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    approx1: bool,
    approx2: bool,
    tol_approx: f64,
) -> Option<Curve3d> {
    let c3d_old = a_curve.curve()?;
    let (s1_arc, s2_arc) = (hs1.surface()?, hs2.surface()?);
    let plane_is_1 = matches!(s1_arc.as_ref(), Surface::Plane(_));
    let (pln, bs) = if plane_is_1 {
        let Surface::Plane(p) = s1_arc.as_ref() else { return None };
        let Surface::BSpline(b) = s2_arc.as_ref() else { return None };
        (p, b)
    } else {
        let Surface::Plane(p) = s2_arc.as_ref() else { return None };
        let Surface::BSpline(b) = s1_arc.as_ref() else { return None };
        (p, b)
    };
    let c2d_bs = if plane_is_1 { a_curve.second_curve2d()? } else { a_curve.first_curve2d()? };
    let s_bs = if plane_is_1 { s2_arc } else { s1_arc };
    let (first, last) = (c3d_old.first_parameter(), c3d_old.last_parameter());
    let (cur_dev, _) = Tools::compute_tolerance(c3d_old, c2d_bs, s_bs, first, last, precision::p_confusion()).ok()??;
    let trigger = (5.0 * tol_approx).max(5.0e-7);
    if cur_dev <= trigger {
        return None;
    }

    let n_raw = (ilprm - ifprm + 1) as usize;
    if n_raw < 2 {
        return None;
    }
    let pos = pln.position();
    let pln_o = *pos.location();
    let pln_n = occt_gp::Vec3::from_dir(pos.direction());
    let plane_dist = |p: &Pnt| occt_gp::Vec3::from_points(&pln_o, p).dot(&pln_n);
    let (u_lo, u_hi, v_lo, v_hi) = s_bs.bounds();

    // Extract `(p3, uv_bs)` from the walking line.
    let mut pts_bs: Vec<(Pnt, Pnt2d)> = Vec::with_capacity(n_raw);
    for idx in ifprm..=ilprm {
        let pt = wl.point(idx);
        let (u1, v1, u2, v2) = pt.parameters();
        let uv_b = if plane_is_1 { Pnt2d::new(u2, v2) } else { Pnt2d::new(u1, v1) };
        let p = *pt.value();
        if let Some(&(prev_p, _)) = pts_bs.last() {
            if p.distance(&prev_p) < 1e-12 && idx < ilprm {
                continue;
            }
        }
        pts_bs.push((p, uv_b));
    }
    if pts_bs.len() < 2 {
        return None;
    }

    // Solve `plane_dist(bs(u, v)) == 0` with one coordinate fixed at a knot line.
    let solve_at_u = |u_k: f64, v_init: f64| -> Option<(Pnt, Pnt2d)> {
        let mut v = v_init.clamp(v_lo, v_hi);
        for _ in 0..16 {
            let d1 = bs.d1(u_k, v).ok()?;
            let f = plane_dist(&d1.p);
            if f.abs() < 1e-13 {
                return Some((d1.p, Pnt2d::new(u_k, v)));
            }
            let df = d1.d1v.dot(&pln_n);
            if df.abs() < 1e-14 {
                return None;
            }
            v = (v - f / df).clamp(v_lo, v_hi);
        }
        let p = bs.d0(u_k, v).ok()?;
        (plane_dist(&p).abs() < 1e-10).then_some((p, Pnt2d::new(u_k, v)))
    };
    let solve_at_v = |v_k: f64, u_init: f64| -> Option<(Pnt, Pnt2d)> {
        let mut u = u_init.clamp(u_lo, u_hi);
        for _ in 0..16 {
            let d1 = bs.d1(u, v_k).ok()?;
            let f = plane_dist(&d1.p);
            if f.abs() < 1e-13 {
                return Some((d1.p, Pnt2d::new(u, v_k)));
            }
            let df = d1.d1u.dot(&pln_n);
            if df.abs() < 1e-14 {
                return None;
            }
            u = (u - f / df).clamp(u_lo, u_hi);
        }
        let p = bs.d0(u, v_k).ok()?;
        (plane_dist(&p).abs() < 1e-10).then_some((p, Pnt2d::new(u, v_k)))
    };

    // 1. Insert exact crossings of every interior U- and V-knot of the B-spline surface, and
    //    thin redundant intermediate WLine points so piecewise-polynomial spans stay compact
    //    (adaptive Hermite refinement below splits wherever curvature requires more spans).
    let u_knots: Vec<f64> = bs
        .u_knots()
        .iter()
        .copied()
        .filter(|&k| k > u_lo + 1e-12 && k < u_hi - 1e-12)
        .collect();
    let v_knots: Vec<f64> = bs
        .v_knots()
        .iter()
        .copied()
        .filter(|&k| k > v_lo + 1e-12 && k < v_hi - 1e-12)
        .collect();
    let mut with_knots: Vec<(Pnt, Pnt2d)> = Vec::with_capacity(16 + u_knots.len() + v_knots.len());
    let total_chord: f64 = pts_bs.windows(2).map(|w| w[0].0.distance(&w[1].0)).sum();
    let stride = (total_chord / 12.0).max(1e-6);
    let mut since_kept = 0.0_f64;
    with_knots.push(pts_bs[0]);
    for i in 0..pts_bs.len() - 1 {
        let (pa, uva) = pts_bs[i];
        let (pb, uvb) = pts_bs[i + 1];
        let mut mids: Vec<(f64, Pnt, Pnt2d)> = Vec::new();
        let du = uvb.x() - uva.x();
        if du.abs() > 1e-12 {
            for &uk in &u_knots {
                let frac = (uk - uva.x()) / du;
                if frac > 1e-9 && frac < 1.0 - 1e-9 {
                    let v_est = uva.y() + frac * (uvb.y() - uva.y());
                    if let Some((pk, uvk)) = solve_at_u(uk, v_est) {
                        mids.push((frac, pk, uvk));
                    }
                }
            }
        }
        let dv = uvb.y() - uva.y();
        if dv.abs() > 1e-12 {
            for &vk in &v_knots {
                let frac = (vk - uva.y()) / dv;
                if frac > 1e-9 && frac < 1.0 - 1e-9 {
                    let u_est = uva.x() + frac * (uvb.x() - uva.x());
                    if let Some((pk, uvk)) = solve_at_v(vk, u_est) {
                        mids.push((frac, pk, uvk));
                    }
                }
            }
        }
        mids.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, pk, uvk) in mids {
            if with_knots.last().is_none_or(|(prev, _)| prev.distance(&pk) > 1e-11)
                && pk.distance(&pb) > 1e-11
            {
                with_knots.push((pk, uvk));
                since_kept = 0.0;
            }
        }
        since_kept += pa.distance(&pb);
        if i + 1 == pts_bs.len() - 1 || since_kept >= stride {
            if with_knots.last().is_none_or(|(prev, _)| prev.distance(&pb) > 1e-11) {
                with_knots.push((pb, uvb));
                since_kept = 0.0;
            }
        }
    }
    if with_knots.last().is_none_or(|(prev, _)| prev.distance(&pts_bs.last().unwrap().0) > 1e-11) {
        with_knots.push(*pts_bs.last().unwrap());
    }

    // Exact 2x2 Newton midpoint on `Plane ∩ BSpline` orthogonal to chord `(pa -> pb)`.
    let newton_mid_plane_bs = |pa: Pnt, pb: Pnt, uva: Pnt2d, uvb: Pnt2d| -> Option<(Pnt, Pnt2d)> {
        let chord = occt_gp::Vec3::from_points(&pa, &pb);
        let len = chord.magnitude();
        if len < 1e-12 {
            return None;
        }
        let dir = chord.divided(len);
        let pmid = Pnt::new(0.5 * (pa.x() + pb.x()), 0.5 * (pa.y() + pb.y()), 0.5 * (pa.z() + pb.z()));
        let mut u = 0.5 * (uva.x() + uvb.x());
        let mut v = 0.5 * (uva.y() + uvb.y());
        for _ in 0..16 {
            let d1 = bs.d1(u, v).ok()?;
            let f0 = plane_dist(&d1.p);
            let f1 = occt_gp::Vec3::from_points(&pmid, &d1.p).dot(&dir);
            if f0.abs().max(f1.abs()) < 1e-13 {
                return Some((d1.p, Pnt2d::new(u, v)));
            }
            let a00 = d1.d1u.dot(&pln_n);
            let a01 = d1.d1v.dot(&pln_n);
            let a10 = d1.d1u.dot(&dir);
            let a11 = d1.d1v.dot(&dir);
            let det = a00 * a11 - a01 * a10;
            if det.abs() < 1e-15 {
                return None;
            }
            u = (u - (a11 * f0 - a01 * f1) / det).clamp(u_lo, u_hi);
            v = (v - (-a10 * f0 + a00 * f1) / det).clamp(v_lo, v_hi);
        }
        let p = bs.d0(u, v).ok()?;
        (plane_dist(&p).abs() < 1e-10).then_some((p, Pnt2d::new(u, v)))
    };

    // Exact unit 3D tangent `T = ±(N_bs × N_pln)` and corresponding UV derivative `(du/ds, dv/ds)`.
    let exact_tangent = |uv: Pnt2d, hint_dir: occt_gp::Vec3| -> Option<(occt_gp::Vec3, (f64, f64))> {
        let d1 = bs.d1(uv.x(), uv.y()).ok()?;
        let n_bs = d1.d1u.crossed(&d1.d1v);
        let mut t = n_bs.crossed(&pln_n);
        let tm = t.magnitude();
        if tm < 1e-14 {
            return None;
        }
        t = t.divided(tm);
        if t.dot(&hint_dir) < 0.0 {
            t = t.reversed();
        }
        // Solve `d1u * du + d1v * dv = t` via 2x2 Gram matrix.
        let g00 = d1.d1u.dot(&d1.d1u);
        let g01 = d1.d1u.dot(&d1.d1v);
        let g11 = d1.d1v.dot(&d1.d1v);
        let det = g00 * g11 - g01 * g01;
        if det.abs() < 1e-18 {
            return None;
        }
        let b0 = d1.d1u.dot(&t);
        let b1 = d1.d1v.dot(&t);
        let du = (g11 * b0 - g01 * b1) / det;
        let dv = (-g01 * b0 + g00 * b1) / det;
        Some((t, (du, dv)))
    };

    // 2. Adaptively subdivide any span where the cubic Hermite midpoint strays by > `0.25 * tol_approx`.
    let fit_tol = (0.25 * tol_approx).max(2.5e-8);
    let mut seq = with_knots;
    for _ in 0..8 {
        if seq.len() >= 4096 {
            break;
        }
        let mut next = Vec::with_capacity(seq.len() + 32);
        let mut inserted = 0usize;
        for i in 0..seq.len() - 1 {
            let (pa, uva) = seq[i];
            let (pb, uvb) = seq[i + 1];
            next.push((pa, uva));
            let chord = occt_gp::Vec3::from_points(&pa, &pb);
            let h = chord.magnitude();
            if h < 1e-8 {
                continue;
            }
            let need_split = match (exact_tangent(uva, chord), exact_tangent(uvb, chord)) {
                (Some((ta, duva)), Some((tb, duvb))) => {
                    let pm = Pnt::new(
                        0.5 * (pa.x() + pb.x()) + (h / 8.0) * (ta.x() - tb.x()),
                        0.5 * (pa.y() + pb.y()) + (h / 8.0) * (ta.y() - tb.y()),
                        0.5 * (pa.z() + pb.z()) + (h / 8.0) * (ta.z() - tb.z()),
                    );
                    let um = 0.5 * (uva.x() + uvb.x()) + (h / 8.0) * (duva.0 - duvb.0);
                    let vm = 0.5 * (uva.y() + uvb.y()) + (h / 8.0) * (duva.1 - duvb.1);
                    let qm = bs.d0(um.clamp(u_lo, u_hi), vm.clamp(v_lo, v_hi)).ok();
                    qm.map_or(true, |q| q.distance(&pm) > fit_tol || plane_dist(&q).abs() > fit_tol)
                }
                _ => true,
            };
            if need_split {
                if let Some((qm, uvm)) = newton_mid_plane_bs(pa, pb, uva, uvb) {
                    next.push((qm, uvm));
                    inserted += 1;
                }
            }
        }
        next.push(*seq.last().unwrap());
        seq = next;
        if inserted == 0 {
            break;
        }
    }

    // 3. Build chord-length parameters and piecewise cubic Hermite 3D & 2D B-splines (mults [4, 3, ..., 3, 4]).
    let n = seq.len();
    if n < 2 {
        return None;
    }
    let mut ts = Vec::with_capacity(n);
    let mut acc = 0.0_f64;
    ts.push(0.0);
    for i in 1..n {
        acc += seq[i].0.distance(&seq[i - 1].0).max(1e-12);
        ts.push(acc);
    }
    if acc <= 1e-12 {
        return None;
    }
    for t in &mut ts {
        *t /= acc;
    }
    *ts.last_mut().unwrap() = 1.0;

    let m = n - 1;
    let mut mults = vec![3i32; n];
    mults[0] = 4;
    mults[n - 1] = 4;

    let mut p3_poles = Vec::with_capacity(3 * m + 1);
    let mut p_pln_poles = Vec::with_capacity(3 * m + 1);
    let mut p_bs_poles = Vec::with_capacity(3 * m + 1);

    let proj_pln = |p: &Pnt| -> Pnt2d {
        let (u, v) = elslib::plane_parameters(pos, p);
        Pnt2d::new(u, v)
    };

    for i in 0..m {
        let (pa, uva) = seq[i];
        let (pb, uvb) = seq[i + 1];
        let chord = occt_gp::Vec3::from_points(&pa, &pb);
        let h_len = chord.magnitude();
        let (ta, duva) = exact_tangent(uva, chord)?;
        let (tb, duvb) = exact_tangent(uvb, chord)?;
        let s = h_len / 3.0;
        let q1 = Pnt::new(pa.x() + s * ta.x(), pa.y() + s * ta.y(), pa.z() + s * ta.z());
        let q2 = Pnt::new(pb.x() - s * tb.x(), pb.y() - s * tb.y(), pb.z() - s * tb.z());
        p3_poles.push(pa);
        p3_poles.push(q1);
        p3_poles.push(q2);

        p_pln_poles.push(proj_pln(&pa));
        p_pln_poles.push(proj_pln(&q1));
        p_pln_poles.push(proj_pln(&q2));

        p_bs_poles.push(uva);
        p_bs_poles.push(Pnt2d::new(uva.x() + s * duva.0, uva.y() + s * duva.1));
        p_bs_poles.push(Pnt2d::new(uvb.x() - s * duvb.0, uvb.y() - s * duvb.1));
    }
    let (plast, uvlast) = seq[m];
    p3_poles.push(plast);
    p_pln_poles.push(proj_pln(&plast));
    p_bs_poles.push(uvlast);

    let c3d: HCurve = Arc::new(Curve::BSpline(
        BSplineCurve::new(p3_poles, ts.clone(), mults.clone(), 3, false).ok()?,
    ));
    let c2d_pln: HCurve2d = Arc::new(Curve2d::BSpline(
        BSplineCurve2d::new(p_pln_poles, ts.clone(), mults.clone(), 3, false).ok()?,
    ));
    let c2d_bs_new: HCurve2d = Arc::new(Curve2d::BSpline(
        BSplineCurve2d::new(p_bs_poles, ts, mults, 3, false).ok()?,
    ));

    let (new_dev, _) = Tools::compute_tolerance(&c3d, &c2d_bs_new, s_bs, 0.0, 1.0, precision::p_confusion()).ok()??;
    if new_dev >= cur_dev {
        return None;
    }

    let (c2d1, c2d2) = if plane_is_1 {
        (approx1.then_some(c2d_pln), approx2.then_some(c2d_bs_new))
    } else {
        (approx1.then_some(c2d_bs_new), approx2.then_some(c2d_pln))
    };
    Some(Curve3d::new(Some(c3d), c2d1, c2d2, new_dev.max(tol_approx), 0.0))
}

/// Verifies that a trimmed walking intersection line part `[ifprm..=ilprm]` actually lies on
/// both surfaces within `max_gap`. Checked after `LineConstructor` / `decomposition_of_wline`
/// trims out-of-domain ends so a bad clamped point outside the face UV bounds does not discard
/// an otherwise valid intersection curve, while spurious un-converged parts (e.g. 2-point stubs
/// with an endpoint far off one surface) are still rejected before `WLApprox` / `PaveFiller`.
fn wline_part_is_geometrically_valid(
    wl: &occt_intss::intpatch::wline::WLine,
    ifprm: i32,
    ilprm: i32,
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    max_gap: f64,
) -> bool {
    let n_total = wl.nb_pnts();
    if ifprm < 1 || ilprm > n_total || ilprm <= ifprm {
        return false;
    }
    let count = ilprm - ifprm + 1;
    let check_idx = |idx: i32| -> bool {
        let p2s = wl.point(idx);
        let (u1, v1, u2, v2) = p2s.parameters();
        let (Ok(q1), Ok(q2)) = (hs1.value(u1, v1), hs2.value(u2, v2)) else {
            return false;
        };
        q1.distance(&q2) <= max_gap
    };
    if count <= 8 {
        (ifprm..=ilprm).all(check_idx)
    } else {
        check_idx(ifprm) && check_idx(ilprm) && check_idx(ifprm + (ilprm - ifprm) / 2)
    }
}

fn surface_unit_normal(hs: &GeomAdaptorSurface, u: f64, v: f64) -> Option<occt_gp::Vec3> {
    let d1 = hs.d1(u, v).ok()?;
    let n = d1.d1u.crossed(&d1.d1v);
    let m = n.magnitude();
    if m <= 1.0e-15 {
        None
    } else {
        Some(n.multiplied(1.0 / m))
    }
}

fn solve_3x3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if det.abs() < 1.0e-4 {
        return None;
    }
    let inv = 1.0 / det;
    let dx = b[0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (b[1] * a[2][2] - a[1][2] * b[2])
        + a[0][2] * (b[1] * a[2][1] - a[1][1] * b[2]);
    let dy = a[0][0] * (b[1] * a[2][2] - a[1][2] * b[2])
        - b[0] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * b[2] - b[1] * a[2][0]);
    let dz = a[0][0] * (a[1][1] * b[2] - b[1] * a[2][1])
        - a[0][1] * (a[1][0] * b[2] - b[1] * a[2][0])
        + b[0] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    Some([dx * inv, dy * inv, dz * inv])
}

/// What a snap needs to put points on both surfaces: the surfaces, their periods, and how far
/// apart the two may be at a point still taken as on both.
struct SnapGeom<'a> {
    hs1: &'a GeomAdaptorSurface,
    hs2: &'a GeomAdaptorSurface,
    periods: [f64; 4],
    surf_tol: f64,
}

impl<'a> SnapGeom<'a> {
    fn new(hs1: &'a GeomAdaptorSurface, hs2: &'a GeomAdaptorSurface, tol_arc: f64) -> Self {
        let period = |closed: bool, p: std::result::Result<f64, occt_geom::Error>| if closed { p.unwrap_or(0.0) } else { 0.0 };
        SnapGeom {
            hs1,
            hs2,
            periods: [
                period(hs1.is_u_periodic(), hs1.u_period()),
                period(hs1.is_v_periodic(), hs1.v_period()),
                period(hs2.is_u_periodic(), hs2.u_period()),
                period(hs2.is_v_periodic(), hs2.v_period()),
            ],
            surf_tol: cmax(10.0 * tol_arc, 1.0e-5),
        }
    }

    /// Brings each parameter of `uv` within half a period of `near`.
    fn unwrap(&self, uv: &mut [f64; 4], near: [f64; 4]) {
        for k in 0..4 {
            let per = self.periods[k];
            if per > 0.0 {
                uv[k] += per * ((near[k] - uv[k]) / per).round();
            }
        }
    }

    /// The point of S1 ∩ S2 nearest `q`: `q`'s feet on both surfaces, found from the parameters
    /// `near` (so they come out unwrapped next to them), kept only if they lie within `surf_tol`.
    /// The feet are not held to the faces' domains: a gap hugging a face edge may stray past it
    /// by a hair.
    fn on_both(&self, q: &Pnt, near: [f64; 4]) -> Result<Option<PntOn2S>> {
        let Some((u1, v1, q1)) = surface_foot(self.hs1, q, near[0], near[1])? else {
            return Ok(None);
        };
        let Some((u2, v2, q2)) = surface_foot(self.hs2, q, near[2], near[3])? else {
            return Ok(None);
        };
        if q1.distance(&q2) > self.surf_tol {
            return Ok(None);
        }
        Ok(Some(PntOn2S {
            pt: Pnt::new(
                0.5 * (q1.x() + q2.x()),
                0.5 * (q1.y() + q2.y()),
                0.5 * (q1.z() + q2.z()),
            ),
            u1,
            v1,
            u2,
            v2,
        }))
    }
}

/// The foot of `q` on `hs` near the parameters `(u, v)`, by Gauss-Newton on |S(u, v) - q|²: the
/// local projection a walk needs, where the global one would jump to another sheet or clamp to
/// the face. `None` if it does not settle.
fn surface_foot(
    hs: &GeomAdaptorSurface,
    q: &Pnt,
    u: f64,
    v: f64,
) -> Result<Option<(f64, f64, Pnt)>> {
    let (mut u, mut v) = (u, v);
    // A few units in the last place of the point's coordinates.
    let tol = 1.0e-13 * (1.0 + q.x().abs().max(q.y().abs()).max(q.z().abs()));
    for _ in 0..32 {
        let d1 = hs.d1(u, v)?;
        let r = occt_gp::Vec3::from_points(&d1.p, q);
        let (a, b, c) = (
            d1.d1u.dot(&d1.d1u),
            d1.d1u.dot(&d1.d1v),
            d1.d1v.dot(&d1.d1v),
        );
        let det = a * c - b * b;
        if det <= 1.0e-24 * (a * c) || a * c == 0.0 {
            return Ok(None);
        }
        let (gu, gv) = (d1.d1u.dot(&r), d1.d1v.dot(&r));
        let du = (c * gu - b * gv) / det;
        let dv = (a * gv - b * gu) / det;
        u += du;
        v += dv;
        // The step's length in space.
        if (a * du * du + 2.0 * b * du * dv + c * dv * dv).sqrt() <= tol {
            return Ok(Some((u, v, hs.value(u, v)?)));
        }
    }
    Ok(None)
}

fn uv4(p: &PntOn2S) -> [f64; 4] {
    [p.u1, p.v1, p.u2, p.v2]
}

/// Moves one end of `wl` to `p_star` (on S1 ∩ S2 at parameters `uv_star`): drops the walked points
/// that overshoot it, and fills the gap between the last point kept and `p_star` with points on
/// both surfaces spaced like the walk's own last step. The gap can be several hundred steps long
/// where the walk gave up in a tangency zone, and one long chord there would leave the
/// approximation a hole to bulge into. Returns `false`, leaving the line alone, when a gap point
/// is not on both surfaces within `surf_tol`: then the end is not on the way to `p_star`.
#[allow(clippy::too_many_arguments)]
fn snap_wline_end_to_point(
    wl: &mut occt_intss::intpatch::wline::WLine,
    is_start: bool,
    cand_pt: &Pnt,
    p_ref: &Pnt,
    p_star: Pnt,
    uv_star: [f64; 4],
    geom: &SnapGeom,
    tol_arc: f64,
) -> Result<bool> {
    const MAX_FILL: usize = 512;
    let n = wl.nb_pnts();
    let dir_to_star = occt_gp::Vec3::from_points(p_ref, &p_star);
    let mag = dir_to_star.magnitude();
    if mag <= 1.0e-12 {
        return Ok(false);
    }
    let dir_u = dir_to_star.multiplied(1.0 / mag);
    let dist_cand = cand_pt.distance(&p_star);
    let max_trim = cmax(2.0 * dist_cand, 1.0e-3);
    let dup_tol = cmin(cmax(10.0 * tol_arc, 1.0e-5), 0.5 * dist_cand.max(1.0e-7));

    // The walked points within reach of p_star that lie on or past it are dropped.
    let overshoots = |k: i32| {
        let pt = wl.point(k).value();
        let dist = pt.distance(&p_star);
        if dist > max_trim {
            return false;
        }
        occt_gp::Vec3::from_points(&p_star, pt).dot(&dir_u) >= -dup_tol || dist <= dup_tol
    };
    let keep = if is_start {
        let mut k = 1;
        while k < n - 1 && overshoots(k) {
            k += 1;
        }
        k
    } else {
        let mut k = n;
        while k > 2 && overshoots(k) {
            k -= 1;
        }
        k
    };
    let inward = if is_start { keep + 1 } else { keep - 1 };
    let kept = *wl.point(keep);

    // p_star's periodic parameters next to the WLine's end.
    let mut uv = uv_star;
    geom.unwrap(&mut uv, uv4(&kept));
    let p2s_star = PntOn2S {
        pt: p_star,
        u1: uv[0],
        v1: uv[1],
        u2: uv[2],
        v2: uv[3],
    };

    // The gap from the kept end to p_star, walked in steps like the WLine's last one.
    let gap = kept.value().distance(&p_star);
    let step = kept.value().distance(wl.point(inward).value());
    let nb_seg = if step > 1.0e-12 {
        (gap / step).ceil() as usize
    } else {
        1
    };
    let nb_seg = nb_seg.clamp(1, MAX_FILL);
    let mut fill: Vec<PntOn2S> = Vec::with_capacity(nb_seg.saturating_sub(1));
    let mut near = uv4(&kept);
    for i in 1..nb_seg {
        let t = i as f64 / nb_seg as f64;
        let q = Pnt::new(
            kept.value().x() + t * (p_star.x() - kept.value().x()),
            kept.value().y() + t * (p_star.y() - kept.value().y()),
            kept.value().z() + t * (p_star.z() - kept.value().z()),
        );
        let Some(p) = geom.on_both(&q, near)? else {
            return Ok(false);
        };
        near = uv4(&p);
        fill.push(p);
    }

    let mut new_line = occt_intss::intsurf::line_on_2s::LineOn2S::new();
    let delta_idx = if is_start {
        new_line.add(&p2s_star);
        for p in fill.iter().rev() {
            new_line.add(p);
        }
        for k in keep..=n {
            new_line.add(wl.point(k));
        }
        // Old index `k` moves to `k - keep + nb_seg + 1`.
        nb_seg as i32 + 1 - keep
    } else {
        for k in 1..=keep {
            new_line.add(wl.point(k));
        }
        for p in &fill {
            new_line.add(p);
        }
        new_line.add(&p2s_star);
        0
    };
    let new_len = new_line.nb_points();

    wl.set_curve(new_line);
    let nb_vtx = wl.nb_vertex();
    for vi in 1..=nb_vtx {
        let vtx = wl.vertex_mut(vi);
        let old_p = vtx.parameter_on_line();
        let at_snapped_end = if is_start {
            old_p <= (keep as f64) + 0.5
        } else {
            old_p >= (keep as f64) - 0.5
        };
        if at_snapped_end {
            let target_p = if is_start { 1.0 } else { new_len as f64 };
            vtx.set_parameter(target_p);
            vtx.set_value(&p_star);
            vtx.set_parameters(uv[0], uv[1], uv[2], uv[3]);
        } else {
            let new_p = (old_p + delta_idx as f64).clamp(1.0, new_len as f64);
            vtx.set_parameter(new_p);
        }
    }
    Ok(true)
}

/// When two smooth surfaces meet at an isolated tangency crossing (either in the interior, e.g.
/// crossing vaults, or at a boundary corner vertex, e.g. a helical sweep tangent to a planar box
/// wall), `IntPatch_PrmPrmIntersection` walks each branch independently and stops (or slightly
/// overshoots) inside the `O(sqrt(R * tol))` tangency zone, leaving dangling interior endpoints.
/// Detect clusters of interior tangent WLine endpoints (snapping them to their exact common
/// crossing point on `S1 ∩ S2`) as well as lone dangling interior tangent endpoints near a
/// verified boundary vertex of `face1` or `face2` on `S1 ∩ S2`, trim any overshoot, and snap to
/// the exact common `PntOn2S`.
fn snap_tangent_wline_endpoints(
    lines: &mut [PatchLine],
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    face1: &Face,
    face2: &Face,
    tol_arc: f64,
    far_shift: Option<occt_gp::Vec3>,
    ctx: &mut Context,
) -> Result<()> {
    let nb_wlines = lines.iter().filter(|l| matches!(l, PatchLine::W(_))).count();
    if nb_wlines == 0 {
        return Ok(());
    }

    struct Cand {
        line_idx: usize,
        is_start: bool,
        pt: Pnt,
        chord: f64,
        /// In both faces, not on an edge: only these meet at an interior crossing.
        interior: bool,
    }

    const SIN_TANG_LIMIT: f64 = 0.05;
    let mut cands: Vec<Cand> = Vec::new();

    for (li, line) in lines.iter().enumerate() {
        let PatchLine::W(wl) = line else {
            continue;
        };
        let n = wl.nb_pnts();
        if n < 3 || !is_walked(wl) {
            continue;
        }
        let p_first = wl.point(1);
        let p_last = wl.point(n);
        let mut chord = p_first.value().distance(p_last.value());
        if chord <= 1.0e-4 {
            continue;
        }
        // A piece that goes on from another over a seam is as long as the section it belongs to.
        for (lj, other) in lines.iter().enumerate() {
            let PatchLine::W(o) = other else { continue };
            if lj == li || o.nb_pnts() < 3 || !is_walked(o) {
                continue;
            }
            let (a, b) = (*o.point(1).value(), *o.point(o.nb_pnts()).value());
            if [p_first.value(), p_last.value()].iter().any(|p| p.distance(&a).min(p.distance(&b)) <= 1.0e-5) {
                chord = cmax(chord, a.distance(&b));
            }
        }
        for &(is_start, p2s) in &[(true, p_first), (false, p_last)] {
            let (u1, v1, u2, v2) = p2s.parameters();
            // An end on a face's edge counts too, for the boundary vertex pass: where the two
            // surfaces are tangent the walk can run into an edge short of the vertex the curve
            // really ends at (two tori sharing a tube circle, each tangent to a plane there).
            let st1 = ctx.state_point_face(face1, &Pnt2d::new(u1, v1))?;
            let st2 = ctx.state_point_face(face2, &Pnt2d::new(u2, v2))?;
            if !matches!(st1, State::In | State::On) || !matches!(st2, State::In | State::On) {
                continue;
            }
            let (Some(n1), Some(n2)) = (
                surface_unit_normal(hs1, u1, v1),
                surface_unit_normal(hs2, u2, v2),
            ) else {
                continue;
            };
            if n1.crossed(&n2).magnitude() >= SIN_TANG_LIMIT {
                continue;
            }
            cands.push(Cand {
                line_idx: li,
                is_start,
                pt: *p2s.value(),
                chord,
                interior: st1 == State::In && st2 == State::In,
            });
        }
    }

    if cands.is_empty() {
        return Ok(());
    }
    let geom = SnapGeom::new(hs1, hs2, tol_arc);

    // Connected components of nearby interior tangent endpoints.
    let max_gap = cmax(1.0e-2, 100.0 * tol_arc);
    let m = cands.len();
    let mut visited = vec![false; m];
    let mut snapped = vec![false; m];

    for seed in 0..m {
        if visited[seed] || !cands[seed].interior {
            continue;
        }
        let mut cluster = vec![seed];
        visited[seed] = true;
        let mut qi = 0;
        while qi < cluster.len() {
            let u = cluster[qi];
            qi += 1;
            for v in 0..m {
                if visited[v] || !cands[v].interior || cands[v].line_idx == cands[u].line_idx {
                    continue;
                }
                let d = cands[u].pt.distance(&cands[v].pt);
                let lim = cmin(max_gap, 0.05 * cmin(cands[u].chord, cands[v].chord));
                if d <= lim {
                    visited[v] = true;
                    cluster.push(v);
                }
            }
        }
        if cluster.len() < 2 {
            continue;
        }

        let mut cluster_diam = 0.0_f64;
        for &a in &cluster {
            for &b in &cluster {
                cluster_diam = cmax(cluster_diam, cands[a].pt.distance(&cands[b].pt));
            }
        }
        let ref_dist = cmax(5.0 * cluster_diam, 1.0e-3);

        // Build least-squares line intersection A * p = b from clean inward approach rays.
        let mut a_mat = [[0.0_f64; 3]; 3];
        let mut b_vec = [0.0_f64; 3];
        let mut rays: Vec<(usize, Pnt, occt_gp::Vec3)> = Vec::with_capacity(cluster.len());

        for &ci in &cluster {
            let cand = &cands[ci];
            let PatchLine::W(wl) = &lines[cand.line_idx] else {
                continue;
            };
            let n = wl.nb_pnts();
            let mut ref_idx = if cand.is_start { 2 } else { n - 1 };
            let limit_idx = if cand.is_start {
                (n / 2).max(2)
            } else {
                (n - n / 2).min(n - 1)
            };
            while ref_idx != limit_idx {
                if wl.point(ref_idx).value().distance(&cand.pt) >= ref_dist {
                    break;
                }
                ref_idx = if cand.is_start {
                    ref_idx + 1
                } else {
                    ref_idx - 1
                };
            }
            let p_ref = *wl.point(ref_idx).value();
            let v_dir = occt_gp::Vec3::from_points(&p_ref, &cand.pt);
            let mag = v_dir.magnitude();
            if mag <= 1.0e-12 {
                continue;
            }
            let d = v_dir.multiplied(1.0 / mag);
            let dv = [d.x(), d.y(), d.z()];
            let pv = [p_ref.x(), p_ref.y(), p_ref.z()];
            for r in 0..3 {
                for c in 0..3 {
                    let proj = (if r == c { 1.0 } else { 0.0 }) - dv[r] * dv[c];
                    a_mat[r][c] += proj;
                    b_vec[r] += proj * pv[c];
                }
            }
            rays.push((ci, p_ref, d));
        }

        if rays.len() < 2 {
            continue;
        }

        let p_cross = if let Some([x, y, z]) = solve_3x3(a_mat, b_vec) {
            Pnt::new(x, y, z)
        } else {
            let mut sx = 0.0;
            let mut sy = 0.0;
            let mut sz = 0.0;
            for &ci in &cluster {
                sx += cands[ci].pt.x();
                sy += cands[ci].pt.y();
                sz += cands[ci].pt.z();
            }
            let inv = 1.0 / (cluster.len() as f64);
            Pnt::new(sx * inv, sy * inv, sz * inv)
        };

        let snap_lim = cmax(2.0 * cluster_diam, max_gap);
        if cluster.iter().any(|&ci| cands[ci].pt.distance(&p_cross) > snap_lim) {
            continue;
        }

        // Project p_cross onto both surfaces to get an exact verified point on S1 ∩ S2.
        let Some((u1s, v1s, _)) = ctx.project_point_on_face_surf_pub(&p_cross, face1)? else {
            continue;
        };
        let Some((u2s, v2s, _)) = ctx.project_point_on_face_surf_pub(&p_cross, face2)? else {
            continue;
        };
        if !ctx.is_point_in_on_face(face1, &Pnt2d::new(u1s, v1s))?
            || !ctx.is_point_in_on_face(face2, &Pnt2d::new(u2s, v2s))?
        {
            continue;
        }
        let q1 = hs1.value(u1s, v1s)?;
        let q2 = hs2.value(u2s, v2s)?;
        let surf_gap = q1.distance(&q2);
        if surf_gap > cmax(10.0 * tol_arc, 1.0e-5) {
            continue;
        }
        let (Some(n1s), Some(n2s)) = (
            surface_unit_normal(hs1, u1s, v1s),
            surface_unit_normal(hs2, u2s, v2s),
        ) else {
            continue;
        };
        if n1s.crossed(&n2s).magnitude() >= SIN_TANG_LIMIT {
            continue;
        }

        let p_star = Pnt::new(
            0.5 * (q1.x() + q2.x()),
            0.5 * (q1.y() + q2.y()),
            0.5 * (q1.z() + q2.z()),
        );

        // Trim any overshoot past p_star and snap every WLine endpoint in the cluster to p_star.
        for &(ci, p_ref, _) in &rays {
            let cand = &cands[ci];
            let PatchLine::W(wl) = &mut lines[cand.line_idx] else {
                continue;
            };
            snapped[ci] = snap_wline_end_to_point(
                wl,
                cand.is_start,
                &cand.pt,
                &p_ref,
                p_star,
                [u1s, v1s, u2s, v2s],
                &geom,
                tol_arc,
            )?;
        }
    }

    // Second pass: snap any remaining lone dangling interior tangent WLine endpoint to a nearby
    // verified tangent boundary vertex of `face1` or `face2` lying on `S1 ∩ S2`.
    let has_unsnapped = snapped.iter().any(|&s| !s);
    if has_unsnapped {
        let mut face_verts: Vec<Pnt> = Vec::new();
        for f in [face1, face2] {
            let mut ex = occt_topo::Explorer::find(f.as_shape(), occt_topo::ShapeEnum::Vertex);
            while ex.more() {
                let v = occt_topo::Vertex::from_shape_unchecked(ex.current().clone());
                let mut p = bt::pnt(&v);
                if let Some(sh) = far_shift {
                    p = Pnt::new(p.x() - sh.x(), p.y() - sh.y(), p.z() - sh.z());
                }
                if !face_verts.iter().any(|q| q.distance(&p) <= 1.0e-9) {
                    face_verts.push(p);
                }
                ex.next();
            }
        }
        let surf_tol = cmax(10.0 * tol_arc, 1.0e-5);
        // Where an edge of one face crosses one of the other the section ends as at a vertex.
        for (ci, cand) in cands.iter().enumerate() {
            if !snapped[ci] {
                for p in edge_crossings_near(face1, face2, &cand.pt, 0.05 * cand.chord, surf_tol, far_shift)? {
                    if !face_verts.iter().any(|q| q.distance(&p) <= 1.0e-9) {
                        face_verts.push(p);
                    }
                }
            }
        }
        for (ci, cand) in cands.iter().enumerate() {
            if snapped[ci] {
                continue;
            }
            // Not capped at max_gap like a cluster: the bridge to the vertex is checked point by
            // point on both surfaces before the end moves.
            let lim = 0.05 * cand.chord;
            let PatchLine::W(wl) = &lines[cand.line_idx] else {
                continue;
            };
            let p_ref = wline_ref_point(wl, cand.is_start, &cand.pt);
            let approach = occt_gp::Vec3::from_points(&p_ref, &cand.pt);
            if approach.magnitude() <= 1.0e-12 {
                continue;
            }

            let mut best: Option<(f64, Pnt, f64, f64, f64, f64)> = None;
            for &pv in &face_verts {
                let d = cand.pt.distance(&pv);
                if d <= 1.0e-9 || d > lim {
                    continue;
                }
                if occt_gp::Vec3::from_points(&p_ref, &pv).dot(&approach) <= 0.0 {
                    continue;
                }
                if best.is_some_and(|(bd, ..)| d >= bd) {
                    continue;
                }
                let Some((u1s, v1s, _)) = ctx.project_point_on_face_surf_pub(&pv, face1)? else {
                    continue;
                };
                let Some((u2s, v2s, _)) = ctx.project_point_on_face_surf_pub(&pv, face2)? else {
                    continue;
                };
                if !ctx.is_point_in_on_face(face1, &Pnt2d::new(u1s, v1s))?
                    || !ctx.is_point_in_on_face(face2, &Pnt2d::new(u2s, v2s))?
                {
                    continue;
                }
                let q1 = hs1.value(u1s, v1s)?;
                let q2 = hs2.value(u2s, v2s)?;
                if q1.distance(&q2) > surf_tol {
                    continue;
                }
                let p_star = Pnt::new(
                    0.5 * (q1.x() + q2.x()),
                    0.5 * (q1.y() + q2.y()),
                    0.5 * (q1.z() + q2.z()),
                );
                if pv.distance(&p_star) > surf_tol {
                    continue;
                }
                let (Some(n1s), Some(n2s)) = (
                    surface_unit_normal(hs1, u1s, v1s),
                    surface_unit_normal(hs2, u2s, v2s),
                ) else {
                    continue;
                };
                if n1s.crossed(&n2s).magnitude() >= SIN_TANG_LIMIT {
                    continue;
                }
                best = Some((d, p_star, u1s, v1s, u2s, v2s));
            }

            if let Some((_, p_star, u1s, v1s, u2s, v2s)) = best {
                if let PatchLine::W(wl) = &mut lines[cand.line_idx] {
                    snapped[ci] = snap_wline_end_to_point(
                        wl,
                        cand.is_start,
                        &cand.pt,
                        &p_ref,
                        p_star,
                        [u1s, v1s, u2s, v2s],
                        &geom,
                        tol_arc,
                    )?;
                }
            }
        }
    }

    Ok(())
}

/// The points within `reach` of `at` where an edge of `face1` crosses an edge of `face2`, less than `gap`
/// apart (both moved back by `far_shift`).
fn edge_crossings_near(
    face1: &Face,
    face2: &Face,
    at: &Pnt,
    reach: f64,
    gap: f64,
    far_shift: Option<occt_gp::Vec3>,
) -> Result<Vec<Pnt>> {
    let shift = far_shift.unwrap_or_else(|| occt_gp::Vec3::new(0.0, 0.0, 0.0));
    let at = Pnt::new(at.x() + shift.x(), at.y() + shift.y(), at.z() + shift.z());
    // The face's edges that pass within reach, each with its parameter nearest to the point.
    let near = |f: &Face| -> Result<Vec<(HCurve, f64, f64, f64)>> {
        let mut out = Vec::new();
        let mut ex = occt_topo::Explorer::find(f.as_shape(), occt_topo::ShapeEnum::Edge);
        while ex.more() {
            let e = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            let (Some(c), t0, t1) = bt::curve_transformed(&e)? else {
                continue;
            };
            if !(t1 - t0 < 1.0e50) {
                continue;
            }
            const N: i32 = 32;
            let mut best = (f64::MAX, t0);
            for i in 0..=N {
                let t = t0 + (t1 - t0) * f64::from(i) / f64::from(N);
                let d = c.d0(t)?.distance(&at);
                if d < best.0 {
                    best = (d, t);
                }
            }
            let mut t = best.1;
            for _ in 0..20 {
                let d = c.d1(t)?;
                let g = d.d1.dot(&d.d1);
                if g <= 0.0 {
                    break;
                }
                let step = d.d1.dot(&occt_gp::Vec3::from_points(&d.p, &at)) / g;
                t = (t + step).clamp(t0, t1);
                if step.abs() <= 1.0e-10 * (t1 - t0) {
                    break;
                }
            }
            if c.d0(t)?.distance(&at) <= reach {
                out.push((c, t0, t1, t));
            }
        }
        Ok(out)
    };
    let (near1, near2) = (near(face1)?, near(face2)?);
    let mut found = Vec::new();
    for (c1, a0, a1, a) in &near1 {
        for (c2, b0, b1, b) in &near2 {
            let (mut t, mut s) = (*a, *b);
            let mut crossing = None;
            for _ in 0..30 {
                let (p, q) = (c1.d1(t)?, c2.d1(s)?);
                let e = occt_gp::Vec3::from_points(&p.p, &q.p);
                let (pp, pq, qq) = (p.d1.dot(&p.d1), p.d1.dot(&q.d1), q.d1.dot(&q.d1));
                let det = pp * qq - pq * pq;
                // (Edges that run along each other cross nowhere.)
                if det <= 1.0e-10 * pp * qq {
                    break;
                }
                let dt = (e.dot(&p.d1) * qq - e.dot(&q.d1) * pq) / det;
                let ds = (e.dot(&p.d1) * pq - e.dot(&q.d1) * pp) / det;
                t = (t + dt).clamp(*a0, *a1);
                s = (s + ds).clamp(*b0, *b1);
                if dt.abs() * pp.sqrt() + ds.abs() * qq.sqrt() <= 1.0e-10 {
                    crossing = Some((c1.d0(t)?, c2.d0(s)?));
                    break;
                }
            }
            let Some((p, q)) = crossing else { continue };
            if p.distance(&q) <= gap && p.distance(&at) <= reach {
                found.push(Pnt::new(
                    0.5 * (p.x() + q.x()) - shift.x(),
                    0.5 * (p.y() + q.y()) - shift.y(),
                    0.5 * (p.z() + q.z()) - shift.z(),
                ));
            }
        }
    }
    Ok(found)
}

/// Where two surfaces are tangent along a stretch of a section (two tori sharing a tube circle,
/// each tangent there to a plane, meeting at a seam), the section runs inside a crescent between
/// the boundary arcs of the two faces that is narrower than the walk's accuracy. The walk then
/// records a crossing of one arc a little way before the point where the section really leaves
/// the face (the end of the line on a face vertex, or another face's boundary crossing), and
/// `LineConstructor`, testing the midpoint of the short stretch in between with a parametric
/// tolerance far below that accuracy, finds it just outside and drops it: the curve stops short
/// and the Boolean makes a sliver there, or leaves the tool's region as a separate solid.
///
/// A point of the walk is only known, across the curve inside the common tangent plane, to about
/// `tol / sin θ`, θ the angle between the two normals. A crossing X is dropped in favour of the
/// next vertex B of the line when the stretch on X's other side is inside both faces, the
/// surfaces are tangent at both, and every walk point from X to B is inside X's face or nearer
/// its boundary than that band (capped at `max_band`): at the walk's accuracy the section leaves
/// the face at B.
struct TangentZone<'a> {
    hs1: &'a GeomAdaptorSurface,
    hs2: &'a GeomAdaptorSurface,
    face1: &'a Face,
    face2: &'a Face,
    tol_arc: f64,
    max_band: f64,
}

impl TangentZone<'_> {
    const SIN_TANG_LIMIT: f64 = 0.05;
    /// How much sharper than the walk's previous turn (per unit length) the turn at the point
    /// before an end must be for `even_end_step` to drop that point as a kink.
    const KINK_RATIO: f64 = 100.0;
    /// Walk points tested between X and B, at most.
    const NB_TESTS: usize = 16;

    fn sin_at(&self, p: &PntOn2S) -> Option<f64> {
        let (u1, v1, u2, v2) = p.parameters();
        let n1 = surface_unit_normal(self.hs1, u1, v1)?;
        let n2 = surface_unit_normal(self.hs2, u2, v2)?;
        Some(n1.crossed(&n2).magnitude())
    }

    fn drop_crossings(
        &self,
        wl: &mut occt_intss::intpatch::wline::WLine,
        ctx: &mut Context,
    ) -> Result<()> {
        'restart: loop {
            let nv = wl.nb_vertex();
            if nv < 3 {
                return Ok(());
            }
            let mut order: Vec<(f64, i32)> = (1..=nv)
                .map(|i| (wl.vertex(i).parameter_on_line(), i))
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            for w in 0..order.len() - 1 {
                // (X, B, the vertex on X's other side)
                let pairs = [
                    (w, w + 1, w.checked_sub(1)),
                    (w + 1, w, (w + 2 < order.len()).then_some(w + 2)),
                ];
                for (xi, bi, oi) in pairs {
                    let Some(oi) = oi else { continue };
                    if self.is_spurious(wl, order[xi], order[bi], order[oi], ctx)? {
                        wl.remove_vertex(order[xi].1)?;
                        continue 'restart;
                    }
                }
            }
            return Ok(());
        }
    }

    fn is_spurious(
        &self,
        wl: &occt_intss::intpatch::wline::WLine,
        (x_prm, x_idx): (f64, i32),
        (b_prm, b_idx): (f64, i32),
        (o_prm, _): (f64, i32),
        ctx: &mut Context,
    ) -> Result<bool> {
        let x = wl.vertex(x_idx);
        if !(x.is_on_dom_s1() || x.is_on_dom_s2()) || x.is_vertex_on_s1() || x.is_vertex_on_s2() {
            return Ok(false);
        }
        let b = wl.vertex(b_idx);
        if x.value().distance(b.value()) > self.max_band || (x_prm - b_prm).abs() < 0.5 {
            return Ok(false);
        }
        let to_pnt = |v: &occt_intss::intpatch::point::Point| {
            let mut p = PntOn2S::new();
            let (u1, v1, u2, v2) = v.parameters();
            p.set_value(v.value(), u1, v1, u2, v2);
            p
        };
        for v in [x, b] {
            if self
                .sin_at(&to_pnt(v))
                .is_none_or(|s| s >= Self::SIN_TANG_LIMIT)
            {
                return Ok(false);
            }
        }
        // LineConstructor's test point for the stretch on X's other side: inside both faces.
        if (o_prm - x_prm).abs() < 2.0 {
            return Ok(false);
        }
        let inner = *wl.point(((o_prm + x_prm) / 2.0) as i32);
        let (iu1, iv1, iu2, iv2) = inner.parameters();
        if ctx.state_point_face(self.face1, &Pnt2d::new(iu1, iv1))? == State::Out
            || ctx.state_point_face(self.face2, &Pnt2d::new(iu2, iv2))? == State::Out
        {
            return Ok(false);
        }
        // The walk points strictly between X and B, and B.
        let (lo, hi) = if x_prm < b_prm {
            (x_prm.floor() as i32 + 1, b_prm.ceil() as i32 - 1)
        } else {
            (b_prm.floor() as i32 + 1, x_prm.ceil() as i32 - 1)
        };
        let mut tests: Vec<PntOn2S> = Vec::new();
        if hi >= lo {
            let nb = (hi - lo + 1) as usize;
            let stride = nb.div_ceil(Self::NB_TESTS).max(1);
            tests.extend((lo..=hi).step_by(stride).map(|k| *wl.point(k)));
        }
        tests.push(to_pnt(b));
        let on_s = [x.is_on_dom_s1(), x.is_on_dom_s2()];
        for p in &tests {
            let Some(sin_p) = self.sin_at(p) else {
                return Ok(false);
            };
            let band = if sin_p * self.max_band > self.tol_arc {
                self.tol_arc / sin_p
            } else {
                self.max_band
            };
            let (u1, v1, u2, v2) = p.parameters();
            for (k, (face, uv)) in [
                (self.face1, Pnt2d::new(u1, v1)),
                (self.face2, Pnt2d::new(u2, v2)),
            ]
            .into_iter()
            .enumerate()
            {
                if !on_s[k] || ctx.state_point_face(face, &uv)? != State::Out {
                    continue;
                }
                if distance_to_boundary(p.value(), face, ctx)? > band {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// At an end where the surfaces are tangent, a last step much shorter than the one before it
    /// lets the approximation, which only passes through the points, overshoot the end along the
    /// common tangent and turn back: the hook is within tolerance of both surfaces, so nothing
    /// catches it, but its pcurves cross the face boundary that touches the section there. The
    /// point before the end is dropped while the last step is under half the previous one, unless
    /// a vertex of the line sits on it.
    fn even_end_step(&self, wl: &mut occt_intss::intpatch::wline::WLine, is_start: bool) {
        loop {
            let n = wl.nb_pnts();
            if n < 4 {
                return;
            }
            let (e, a, b) = if is_start {
                (1, 2, 3)
            } else {
                (n, n - 1, n - 2)
            };
            if self
                .sin_at(wl.point(e))
                .is_none_or(|s| s >= Self::SIN_TANG_LIMIT)
            {
                return;
            }
            let last = wl.point(e).value().distance(wl.point(a).value());
            let prev = wl.point(a).value().distance(wl.point(b).value());
            if last >= 0.5 * prev {
                return;
            }
            if (1..=wl.nb_vertex())
                .any(|i| (wl.vertex(i).parameter_on_line() - a as f64).abs() < 0.5)
            {
                return;
            }
            // Only a kink: the turn per unit length at the point before the end two orders above
            // the one before it. A short last step on a smoothly turning section (a trajectory
            // circle touching a cone to high order, its steps shrinking as the walk nears the
            // contact) is geometry, and dropping its point moved swept/cone-spun's fuse 1e-4 off.
            let c = if is_start { 4 } else { n - 3 };
            let turn = |p: Pnt, q: Pnt, r: Pnt| {
                let (u, w) = (q.xyz() - p.xyz(), r.xyz() - q.xyz());
                u.crossed(w).modulus().atan2(u.dot(w))
            };
            let (pe, pa, pb, pc) = (
                *wl.point(e).value(),
                *wl.point(a).value(),
                *wl.point(b).value(),
                *wl.point(c).value(),
            );
            if turn(pb, pa, pe) * prev <= Self::KINK_RATIO * turn(pc, pb, pa) * last {
                return;
            }
            wl.curve_mut().remove_point(a);
            for i in 1..=wl.nb_vertex() {
                let vtx = wl.vertex_mut(i);
                let p = vtx.parameter_on_line();
                if p > a as f64 {
                    vtx.set_parameter(p - 1.0);
                }
            }
        }
    }
}

/// Carries walked lines on over the seams of closed surfaces.
///
/// A walk ends where a surface's parameters end, on a seam too, and the piece beyond needs a start point
/// of its own. Where that piece is short, as next to a point in which the surfaces touch, the search for
/// start points misses it: the section then stops short on the seam, and the faces are not split. So a line
/// that ends on a seam where no other goes on is walked on from the same point on the seam's other side.
fn carry_on_over_seams(
    lines: &mut Vec<PatchLine>,
    (s1, d1): (&SurfaceAdaptor, &mut BaseTopolTool<'_>),
    (s2, d2): (&SurfaceAdaptor, &mut BaseTopolTool<'_>),
    (hs1, hs2): (&GeomAdaptorSurface, &GeomAdaptorSurface),
    [tol_tang, tol_arc, deflection, max_step]: [f64; 4],
) -> Result<()> {
    let bounds = [
        (s1.first_u_parameter(), s1.last_u_parameter()),
        (s1.first_v_parameter(), s1.last_v_parameter()),
        (s2.first_u_parameter(), s2.last_u_parameter()),
        (s2.first_v_parameter(), s2.last_v_parameter()),
    ];
    let mut seams: Vec<(usize, f64, f64)> = Vec::new();
    for (k, s) in [(0, s1), (2, s2)] {
        if s.is_u_closed()? {
            seams.push((k, s.first_u_parameter(), s.last_u_parameter()));
        }
        if s.is_v_closed()? {
            seams.push((k + 1, s.first_v_parameter(), s.last_v_parameter()));
        }
    }
    if seams.is_empty() {
        return Ok(());
    }
    let tol_par = occt_gp::precision::p_confusion();
    let close = cmax(10.0 * tol_arc, 1.0e-5);
    let mut li = 0;
    // (Each new line may end on a seam as well; no section crosses seams without end.)
    while li < lines.len() && lines.len() < 1000 {
        let ends = match &lines[li] {
            PatchLine::W(wl) if is_walked(wl) && wl.nb_pnts() > 2 => {
                let n = wl.nb_pnts();
                vec![(*wl.point(1), *wl.point(2)), (*wl.point(n), *wl.point(n - 1))]
            }
            _ => Vec::new(),
        };
        for (end, before) in ends {
            let (mut at, from) = (uv4(&end), uv4(&before));
            // For each seam: which way the section goes on from it, if the line ends on it.
            let mut beyond = [0.0; 4];
            for &(k, lo, hi) in &seams {
                // (A walk may note its line whole turns away from the surface's own range.)
                if at[k] < lo - tol_par || at[k] > hi + tol_par {
                    at[k] -= ((at[k] - lo) / (hi - lo)).floor() * (hi - lo);
                }
                let onward = uv4(&end)[k] - from[k];
                if (at[k] - lo).abs() <= tol_par || (at[k] - hi).abs() <= tol_par {
                    let up = if onward == 0.0 { (at[k] - hi).abs() <= tol_par } else { onward > 0.0 };
                    (at[k], beyond[k]) = if up { (lo, 1.0) } else { (hi, -1.0) };
                }
            }
            let on_seam = beyond.iter().any(|&b| b != 0.0);
            if !on_seam {
                continue;
            }
            let p = *end.value();
            // Whether a line passes here and leaves to the seams' other sides.
            let goes_on = |l: &PatchLine| match l {
                PatchLine::W(wl) => (1..=wl.nb_pnts()).any(|i| {
                    let uv = uv4(wl.point(i));
                    wl.point(i).value().distance(&p) <= close
                        && [i - 1, i + 1].iter().any(|&j| {
                            j >= 1 && j <= wl.nb_pnts() && {
                                let next = uv4(wl.point(j));
                                seams.iter().all(|&(k, lo, hi)| {
                                    let turn = hi - lo;
                                    let off = (uv[k] - at[k]) / turn;
                                    (off - off.round()).abs() < 0.25
                                        && (beyond[k] == 0.0 || (next[k] - uv[k]) * beyond[k] > 0.0)
                                })
                            }
                        })
                }),
                _ => false,
            };
            if lines.iter().any(goes_on) {
                continue;
            }
            let mut walk = occt_intss::intpatch::prmprm::PrmPrmIntersection::new();
            let [u1, v1, u2, v2] = at;
            // A walk that cannot be started is no worse than none.
            let _ = walk.perform_start(s1, d1, s2, d2, u1, v1, u2, v2, tol_tang, tol_arc, deflection, max_step);
            if walk.lines().is_empty() {
                // The surfaces all but touch there.
                let toward = occt_gp::Vec3::from_points(before.value(), &p);
                if let Some(points) = crate::exact_section::trace(hs1, hs2, at, &toward, &bounds) {
                    let mut line = occt_intss::intsurf::line_on_2s::LineOn2S::new();
                    for (q, [u1, v1, u2, v2], _) in &points {
                        line.add(&PntOn2S { pt: *q, u1: *u1, v1: *v1, u2: *u2, v2: *v2 });
                    }
                    let middle = points.len() / 2;
                    let tangent = (points[middle].2, middle as i32 + 1);
                    let _ = walk.perform_points(&line, tangent, s1, d1, s2, d2, tol_tang);
                }
            }
            if walk.is_done() {
                // (A walk along the edge of a surface's range may turn back over a line that is there already, or
                // follow one from end to end and on. And a line there may run on across the seam, over what other
                // lines have: then the pieces that keep to the range stay.)
                for new in walk.lines() {
                    let PatchLine::W(it) = new else {
                        lines.push(new.clone());
                        continue;
                    };
                    let walked = |a: &PatchLine| match a {
                        PatchLine::W(old) => Some(old.clone()),
                        _ => None,
                    };
                    let on = |a: &PatchLine| matches!(a, PatchLine::W(old) if lies_along(it, &[old], close));
                    let part = |a: &PatchLine| matches!(a, PatchLine::W(old) if lies_along(old, &[it], close));
                    if let Some(at) = lines.iter().position(on) {
                        let Some(old) = walked(&lines[at]) else { continue };
                        let crosses = (1..=old.nb_pnts()).any(|i| {
                            let uv = uv4(old.point(i));
                            seams.iter().any(|&(k, lo, hi)| uv[k] < lo - tol_par || uv[k] > hi + tol_par)
                        });
                        let rest = lines.iter().enumerate().filter(|(i, _)| *i != at);
                        let rest: Vec<_> = rest.filter_map(|(_, l)| walked(l)).collect();
                        let rest: Vec<_> = rest.iter().chain([it]).collect();
                        if crosses && lies_along(&old, &rest, close) {
                            lines[at] = new.clone();
                        }
                    } else if let Some(at) = lines.iter().position(part) {
                        lines[at] = new.clone();
                    } else {
                        lines.push(new.clone());
                    }
                }
            }
        }
        li += 1;
    }
    Ok(())
}

/// Whether the whole of `a` lies on `lines`, by points spread over it, but for the bend of a line between two points.
fn lies_along(
    a: &occt_intss::intpatch::wline::WLine,
    lines: &[&occt_intss::intpatch::wline::WLine],
    close: f64,
) -> bool {
    const SAMPLES: i32 = 16;
    let n = a.nb_pnts();
    let on = |at: &Pnt, b: &occt_intss::intpatch::wline::WLine| {
        let m = b.nb_pnts();
        let bend = |i: i32| {
            if i <= 1 || i >= m {
                return 0.0;
            }
            let to = |j: i32| occt_gp::Vec3::from_points(b.point(i).value(), b.point(j).value());
            let (p, q) = (to(i - 1), to(i + 1));
            occt_gp::Vec3::new(p.x() + q.x(), p.y() + q.y(), p.z() + q.z()).magnitude()
        };
        (1..m).any(|i| {
            let (from, to) = (b.point(i).value(), b.point(i + 1).value());
            let (along, off) = (occt_gp::Vec3::from_points(from, to), occt_gp::Vec3::from_points(from, at));
            let length = along.dot(&along);
            let t = if length > 0.0 { (off.dot(&along) / length).clamp(0.0, 1.0) } else { 0.0 };
            let foot = Pnt::new(from.x() + t * along.x(), from.y() + t * along.y(), from.z() + t * along.z());
            foot.distance(at) <= close + 0.25 * cmax(bend(i), bend(i + 1))
        })
    };
    n >= 2 && (0..=SAMPLES).all(|k| {
        let at = a.point(1 + (n - 1) * k / SAMPLES).value();
        lines.iter().any(|b| on(at, b))
    })
}

/// Where the rims of the two faces cross near a walked line in a tangent zone, the line passes that point.
/// The walk notes its crossing with each rim by itself, up to the band's width apart: both are put where the
/// rims cross.
fn gather_at_crossings(
    wl: &mut occt_intss::intpatch::wline::WLine,
    zone: &TangentZone<'_>,
    geom: &SnapGeom<'_>,
    far_shift: Option<occt_gp::Vec3>,
) -> Result<()> {
    for vi in 1..=wl.nb_vertex() {
        let n = wl.nb_pnts();
        let index = |k: i32, wl: &occt_intss::intpatch::wline::WLine| {
            (wl.vertex(k).parameter_on_line().round() as i32).clamp(1, n)
        };
        let at = *wl.point(index(vi, wl));
        let Some(sine) = zone.sin_at(&at) else { continue };
        if sine >= 0.05 {
            continue;
        }
        let band = cmin(zone.tol_arc / sine.max(1.0e-12), zone.max_band);
        let near = edge_crossings_near(zone.face1, zone.face2, at.value(), band, geom.surf_tol, far_shift)?;
        let nearest = near.into_iter().min_by(|p, q| p.distance(at.value()).total_cmp(&q.distance(at.value())));
        let Some(x) = nearest else { continue };
        let here: Vec<i32> = (1..=wl.nb_vertex())
            .filter(|&k| wl.point(index(k, wl)).value().distance(&x) <= band)
            .collect();
        let at_x = |k: &i32| wl.point(index(*k, wl)).value().distance(&x) <= 1.0e-9;
        let (lo, hi) = (here.iter().map(|&k| index(k, wl)).min(), here.iter().map(|&k| index(k, wl)).max());
        let (Some(lo), Some(hi)) = (lo, hi) else { continue };
        if (lo == hi && here.iter().all(at_x))
            || n - (hi - lo) < 3
            || (lo..=hi).any(|i| wl.point(i).value().distance(&x) > band)
        {
            continue;
        }
        let Some(p) = geom.on_both(&x, uv4(&at))? else { continue };
        let mut line = occt_intss::intsurf::line_on_2s::LineOn2S::new();
        for i in (1..lo).chain(hi..=n) {
            line.add(if i == hi { &p } else { wl.point(i) });
        }
        wl.set_curve(line);
        for k in 1..=wl.nb_vertex() {
            let v = wl.vertex_mut(k);
            let w = v.parameter_on_line();
            if here.contains(&k) {
                v.set_parameter(f64::from(lo));
                v.set_value(p.value());
                v.set_parameters(p.u1, p.v1, p.u2, p.v2);
            } else if w > f64::from(hi) {
                v.set_parameter(w - f64::from(hi - lo));
            }
        }
    }
    Ok(())
}

/// The tangent-zone clean-up of every walked line, before `LineConstructor` splits them.
fn clean_tangent_zones(
    lines: &mut [PatchLine],
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    face1: &Face,
    face2: &Face,
    tol_arc: f64,
    far_shift: Option<occt_gp::Vec3>,
    ctx: &mut Context,
) -> Result<()> {
    let geom = &SnapGeom::new(hs1, hs2, tol_arc);
    let zone = TangentZone {
        hs1,
        hs2,
        face1,
        face2,
        tol_arc,
        max_band: cmax(1.0e-2, 100.0 * tol_arc),
    };
    for line in lines.iter_mut() {
        let PatchLine::W(wl) = line else {
            continue;
        };
        if !is_walked(wl) {
            continue;
        }
        gather_at_crossings(wl, &zone, geom, far_shift)?;
        zone.drop_crossings(wl, ctx)?;
        for is_start in [true, false] {
            zone.even_end_step(wl, is_start);
        }
    }
    Ok(())
}

/// Whether the points of `wl` come from a walk, so that each is known across the curve only to
/// about the tolerance over the sine of the angle between the surfaces. The points of a line
/// sampled from an analytic curve (`ImpImp`) are exact, and ALineToWLine shortens its steps on
/// purpose where the curve turns: the tangency passes must leave such a line as it is.
fn is_walked(wl: &occt_intss::intpatch::wline::WLine) -> bool {
    wl.get_creating_way() != occt_intss::intpatch::wline::WLType::ImpImp
}

/// The 3D distance from `p` to the nearest edge of `face`.
fn distance_to_boundary(p: &Pnt, face: &Face, ctx: &mut Context) -> Result<f64> {
    let mut best = f64::INFINITY;
    let mut ex = occt_topo::Explorer::find(face.as_shape(), occt_topo::ShapeEnum::Edge);
    while ex.more() {
        let e = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if bt::degenerated(&e) {
            continue;
        }
        let Some(t) = ctx.project_point_on_edge(p, &e)? else {
            continue;
        };
        let (Some(c), _, _) = bt::curve_transformed(&e)? else {
            continue;
        };
        best = cmin(best, c.d0(t)?.distance(p));
    }
    Ok(best)
}

/// A point of `wl` some way back from its end `end` (the first or the last point), for the
/// direction the walk came in by: 1e-3 back, or half way along a shorter line.
fn wline_ref_point(wl: &occt_intss::intpatch::wline::WLine, is_start: bool, end: &Pnt) -> Pnt {
    let n = wl.nb_pnts();
    let mut ref_idx = if is_start { 2 } else { n - 1 };
    let limit_idx = if is_start {
        (n / 2).max(2)
    } else {
        (n - n / 2).min(n - 1)
    };
    while ref_idx != limit_idx {
        if wl.point(ref_idx).value().distance(end) >= 1.0e-3 {
            break;
        }
        ref_idx = if is_start { ref_idx + 1 } else { ref_idx - 1 };
    }
    *wl.point(ref_idx).value()
}

fn intersect_shared_apex_obtuse_cones(
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    tol: f64,
    approx1: bool,
    approx2: bool,
) -> Result<Option<Vec<Curve3d>>> {
    let c1 = hs1.cone()?;
    let c2 = hs2.cone()?;
    let apex1 = c1.apex();
    let apex2 = c2.apex();
    if apex1.distance(&apex2) > tol.max(1.0e-7) {
        return Ok(None);
    }
    let d1 = occt_gp::Vec3::from_dir(c1.axis().direction());
    let d2 = occt_gp::Vec3::from_dir(c2.axis().direction());
    let dot12 = d1.dot(&d2);
    if dot12 >= 0.0 {
        return Ok(None);
    }
    let cr = d1.crossed(&d2);
    let cr_norm = cr.magnitude();
    if cr_norm <= precision::angular() {
        return Ok(None);
    }
    let n_perp = occt_gp::Vec3::new(cr.x() / cr_norm, cr.y() / cr_norm, cr.z() / cr_norm);
    let denom = 1.0 - dot12 * dot12;
    if denom <= 1.0e-18 {
        return Ok(None);
    }

    let sa1 = c1.semi_angle();
    let sa2 = c2.semi_angle();
    let (sin1, cos1) = occt_libm::sin_cos(sa1);
    let (sin2, cos2) = occt_libm::sin_cos(sa2);
    if sin1.abs() <= 1.0e-12 || sin2.abs() <= 1.0e-12 {
        return Ok(None);
    }
    let v_apex1 = -c1.ref_radius() / sin1;
    let v_apex2 = -c2.ref_radius() / sin2;
    let (u1f, u1l, v1f, v1l) = (
        hs1.first_u_parameter(),
        hs1.last_u_parameter(),
        hs1.first_v_parameter(),
        hs1.last_v_parameter(),
    );
    let (u2f, u2l, v2f, v2l) = (
        hs2.first_u_parameter(),
        hs2.last_u_parameter(),
        hs2.first_v_parameter(),
        hs2.last_v_parameter(),
    );
    let apex = Pnt::new(
        0.5 * (apex1.x() + apex2.x()),
        0.5 * (apex1.y() + apex2.y()),
        0.5 * (apex1.z() + apex2.z()),
    );

    let x1 = occt_gp::Vec3::from_dir(c1.position().x_direction());
    let y1 = occt_gp::Vec3::from_dir(c1.position().y_direction());
    let x2 = occt_gp::Vec3::from_dir(c2.position().x_direction());
    let y2 = occt_gp::Vec3::from_dir(c2.position().y_direction());

    let nappe_range = |vf: f64, vl: f64, va: f64, s: f64| -> Option<(f64, f64)> {
        let (t_lo, t_hi) = if s > 0.0 {
            ((vf - va).max(0.0), vl - va)
        } else {
            ((va - vl).max(0.0), va - vf)
        };
        if t_hi - t_lo > tol {
            Some((t_lo, t_hi))
        } else {
            None
        }
    };

    let wrap_u = |u_raw: f64, uf: f64, ul: f64| -> Option<f64> {
        let tau = std::f64::consts::TAU;
        let mut u = elclib::in_period(u_raw, uf, uf + tau);
        if u > ul + 1.0e-7 && u - tau >= uf - 1.0e-7 {
            u -= tau;
        }
        if u >= uf - 1.0e-7 && u <= ul + 1.0e-7 {
            Some(u.clamp(uf, ul))
        } else {
            None
        }
    };

    let mut curves = Vec::new();
    for s1 in [1.0_f64, -1.0_f64] {
        let Some((t1_lo, t1_hi)) = nappe_range(v1f, v1l, v_apex1, s1) else {
            continue;
        };
        for s2 in [1.0_f64, -1.0_f64] {
            let Some((t2_lo, t2_hi)) = nappe_range(v2f, v2l, v_apex2, s2) else {
                continue;
            };
            let t_lo = t1_lo.max(t2_lo);
            let t_hi = t1_hi.min(t2_hi);
            let len = t_hi - t_lo;
            if len <= tol {
                continue;
            }
            let rhs1 = s1 * cos1;
            let rhs2 = s2 * cos2;
            let a = (rhs1 - rhs2 * dot12) / denom;
            let b = (rhs2 - rhs1 * dot12) / denom;
            let g_par = occt_gp::Vec3::new(
                a * d1.x() + b * d2.x(),
                a * d1.y() + b * d2.y(),
                a * d1.z() + b * d2.z(),
            );
            let rem2 = 1.0 - g_par.square_magnitude();
            if rem2 <= 1.0e-12 {
                continue;
            }
            let h = rem2.sqrt();
            for sgn in [1.0_f64, -1.0_f64] {
                let g = occt_gp::Vec3::new(
                    g_par.x() + sgn * h * n_perp.x(),
                    g_par.y() + sgn * h * n_perp.y(),
                    g_par.z() + sgn * h * n_perp.z(),
                );
                let g_dir = occt_gp::Dir::new(g.x(), g.y(), g.z())?;
                let u1_raw = (s1 * g.dot(&y1) / sin1).atan2(s1 * g.dot(&x1) / sin1);
                let u2_raw = (s2 * g.dot(&y2) / sin2).atan2(s2 * g.dot(&x2) / sin2);
                let (Some(u1), Some(u2)) = (wrap_u(u1_raw, u1f, u1l), wrap_u(u2_raw, u2f, u2l)) else {
                    continue;
                };
                let p0 = Pnt::new(
                    apex.x() + t_lo * g.x(),
                    apex.y() + t_lo * g.y(),
                    apex.z() + t_lo * g.z(),
                );
                let l3: HCurve = Arc::new(Curve::Line(Line::new(occt_gp::Ax1::new(p0, g_dir))));
                let c3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(l3, 0.0, len, true, true)?));
                let pc1: Option<HCurve2d> = if approx1 {
                    let l2: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(occt_gp::Ax2d::new(
                        Pnt2d::new(u1, v_apex1 + s1 * t_lo),
                        Dir2d::new(0.0, s1)?,
                    ))));
                    Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l2, 0.0, len, true, true)?)))
                } else {
                    None
                };
                let pc2: Option<HCurve2d> = if approx2 {
                    let l2: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(occt_gp::Ax2d::new(
                        Pnt2d::new(u2, v_apex2 + s2 * t_lo),
                        Dir2d::new(0.0, s2)?,
                    ))));
                    Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l2, 0.0, len, true, true)?)))
                } else {
                    None
                };
                curves.push(Curve3d::new(Some(c3d), pc1, pc2, 0.0, 0.0));
            }
        }
    }
    if curves.is_empty() {
        Ok(None)
    } else {
        Ok(Some(curves))
    }
}

/// Checks whether a B-spline/Bézier surface patch (`uv_bounds = (u0, u1, v0, v1)`) lies
/// identically on an analytic quadric/plane/torus surface within `tol_dist` (both in position and
/// unit normal alignment). Uses a 5-point fast reject so non-coincident pairs pay negligible cost.
fn bspline_lies_on_analytic_surface(
    ana: &Surface,
    bsp: &Surface,
    uv_bounds: (f64, f64, f64, f64),
    tol_dist: f64,
) -> bool {
    use occt_gp::Vec3;
    let (u0, u1, v0, v1) = uv_bounds;
    if !u0.is_finite() || !u1.is_finite() || !v0.is_finite() || !v1.is_finite() || u1 <= u0 || v1 <= v0 {
        return false;
    }

    let dist_and_normal = |p: &Pnt| -> Option<(f64, Vec3)> {
        match ana {
            Surface::Plane(pl) => {
                let n = Vec3::from_dir(pl.axis().direction());
                let d = Vec3::from_points(pl.location(), p).dot(&n).abs();
                Some((d, n))
            }
            Surface::Cylinder(cy) => {
                let ax = Vec3::from_dir(cy.axis().direction());
                let v = Vec3::from_points(cy.location(), p);
                let vr = v.subtracted(&ax.scaled(v.dot(&ax)));
                let rho = vr.magnitude();
                let d = (rho - cy.radius()).abs();
                if rho <= 1.0e-12 {
                    return None;
                }
                Some((d, vr.scaled(1.0 / rho)))
            }
            Surface::Cone(co) => {
                let ax = Vec3::from_dir(co.axis().direction());
                let sa = co.semi_angle();
                let (s_sa, c_sa) = sa.sin_cos();
                let v = Vec3::from_points(co.location(), p);
                let z = v.dot(&ax);
                let vr = v.subtracted(&ax.scaled(z));
                let rho = vr.magnitude();
                let d = ((rho - co.ref_radius()) * c_sa - z * s_sa).abs();
                if rho <= 1.0e-12 {
                    return None;
                }
                let n = vr.scaled(c_sa / rho).subtracted(&ax.scaled(s_sa));
                Some((d, n))
            }
            Surface::Sphere(sp) => {
                let v = Vec3::from_points(sp.location(), p);
                let rho = v.magnitude();
                let d = (rho - sp.radius()).abs();
                if rho <= 1.0e-12 {
                    return None;
                }
                Some((d, v.scaled(1.0 / rho)))
            }
            Surface::Torus(to) => {
                let ax = Vec3::from_dir(to.axis().direction());
                let v = Vec3::from_points(to.location(), p);
                let z = v.dot(&ax);
                let vr = v.subtracted(&ax.scaled(z));
                let rho = vr.magnitude();
                if rho <= 1.0e-12 {
                    return None;
                }
                let dr = rho - to.major_radius();
                let dt = dr.hypot(z);
                if dt <= 1.0e-12 {
                    return None;
                }
                let d = (dt - to.minor_radius()).abs();
                let n = vr.scaled(dr / (rho * dt)).added(&ax.scaled(z / dt));
                Some((d, n))
            }
            _ => None,
        }
    };

    let check_uv = |u: f64, v: f64| -> bool {
        let Ok(r) = bsp.d1(u, v) else { return false };
        let Some((d, n_ana)) = dist_and_normal(&r.p) else { return false };
        if d > tol_dist {
            return false;
        }
        let n_bsp = r.d1u.crossed(&r.d1v);
        let nm = n_bsp.magnitude();
        if nm > 1.0e-12 {
            let cos_ang = n_bsp.dot(&n_ana).abs() / nm;
            if cos_ang < 1.0 - 1.0e-3 {
                return false;
            }
        }
        true
    };

    // Fast reject: 4 corners + center.
    let um = 0.5 * (u0 + u1);
    let vm = 0.5 * (v0 + v1);
    for (u, v) in [(um, vm), (u0, v0), (u1, v0), (u0, v1), (u1, v1)] {
        if !check_uv(u, v) {
            return false;
        }
    }

    // Dense verification across every knot span of the B-spline/Bézier patch.
    let (nu_spans, nv_spans) = match bsp {
        Surface::BSpline(bs) => (
            (bs.nb_u_knots().saturating_sub(1)).max(1) as usize,
            (bs.nb_v_knots().saturating_sub(1)).max(1) as usize,
        ),
        _ => (4, 4),
    };
    let nu = (nu_spans * 2).clamp(4, 128);
    let nv = (nv_spans * 2).clamp(4, 256);
    for iu in 0..=nu {
        let u = u0 + (u1 - u0) * (iu as f64 / nu as f64);
        for iv in 0..=nv {
            let v = v0 + (v1 - v0) * (iv as f64 / nv as f64);
            if !check_uv(u, v) {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cubic(p: [(f64, f64); 4]) -> HCurve2d {
        let poles = p.iter().map(|&(x, y)| Pnt2d::new(x, y)).collect();
        Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap()))
    }

    /// IsCurveValid rejects an open pcurve that loops over itself and keeps one that only bends or is closed:
    /// MakeCurve then approximates the walking line again rather than keep the looped one.
    #[test]
    fn is_curve_valid_rejects_a_looped_pcurve() {
        assert!(!is_curve_valid(&cubic([(0.0, 0.0), (8.0, 6.0), (-4.0, 6.0), (4.0, 0.0)])).unwrap());
        assert!(is_curve_valid(&cubic([(0.0, 0.0), (1.0, 6.0), (3.0, 6.0), (4.0, 0.0)])).unwrap());
        assert!(is_curve_valid(&cubic([(0.0, 0.0), (8.0, 6.0), (-4.0, 6.0), (0.0, 0.0)])).unwrap());
    }
}
