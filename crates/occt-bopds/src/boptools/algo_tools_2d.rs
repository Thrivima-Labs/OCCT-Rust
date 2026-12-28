//! Port of `BOPTools_AlgoTools2D.{hxx,cxx}` and `BOPTools_AlgoTools2D_1.cxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::sync::Arc;

use occt_approx::app_par_curves::Constraint;
use occt_approx::interpolate::Geom2dApiInterpolate;
use occt_approx2::geomlib::tools::same_range;
use occt_brepadaptor::{BRepAdaptorSurface, SurfaceAdaptor};
use occt_brepbuilder2::brep_lib::curves::same_range as brep_same_range;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_edge;
use occt_classify::brep_class::FaceClassifier;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, SurfaceType};
use occt_geomint::geom_int::adjust_periodic;
use occt_gp::{precision, Dir2d, Pnt2d, Vec2d, Vec3};
use occt_inttools::tools::Tools as IntTools;
use occt_inttools::Context;
use occt_projapprox::projected_curve::ProjectedCurve;
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{Edge, Face, Orientation, State};

use crate::boptools::algo_tools::AlgoTools;
use crate::error::{Error, Result};

/// 2D curve / pcurve helpers (`BOPTools_AlgoTools2D`).
pub struct AlgoTools2D;

impl AlgoTools2D {
    /// `BOPTools_AlgoTools2D::BuildPCurveForEdgeOnFace`.
    pub fn build_pcurve_for_edge_on_face(e: &Edge, f: &Face, ctx: &mut Context) -> Result<()> {
        if Self::has_curve_on_surface(e, f) {
            return Ok(());
        }
        let (c2d, tol_pc) = Self::curve_on_surface_simple(e, f, ctx)?;
        Self::attach_new_pcurve(e, f, c2d, tol_pc)
    }

    /// The second half of `build_pcurve_for_edge_on_face`: gives the edge the curve that `make_2d` made.
    pub fn attach_new_pcurve(e: &Edge, f: &Face, c2d: HCurve2d, tol_pc: f64) -> Result<()> {
        let tol_edge = bt::tolerance_edge(e);
        let tol_fact = tol_edge.max(tol_pc);
        Builder.update_edge_pcurve_face(e, Some(c2d), f, tol_fact)?;
        Ok(())
    }

    /// `BOPTools_AlgoTools2D::EdgeTangent`.
    pub fn edge_tangent(edge: &Edge, t: f64) -> Result<Option<Vec3>> {
        if bt::degenerated(edge) {
            return Ok(None);
        }
        let (Some(c), _, _) = bt::curve_transformed(edge)? else {
            return Ok(None);
        };
        let d1 = c.d1(t)?;
        let mut tau = d1.d1;
        let mod_v = tau.magnitude();
        if mod_v > precision::REAL_SMALL {
            tau = tau.divided(mod_v);
        } else {
            return Ok(None);
        }
        if edge.orientation() == Orientation::Reversed {
            tau.reverse();
        }
        Ok(Some(tau))
    }

    /// `BOPTools_AlgoTools2D::PointOnSurface`.
    pub fn point_on_surface(
        e: &Edge,
        f: &Face,
        param: f64,
        ctx: &mut Context,
    ) -> Result<(f64, f64)> {
        let (c2d, _, _, _) = Self::curve_on_surface(e, f, ctx)?;
        let p = c2d.value(param)?;
        Ok((p.x(), p.y()))
    }

    /// `BOPTools_AlgoTools2D::CurveOnSurface` (5-arg overload).
    pub fn curve_on_surface_simple(
        e: &Edge,
        f: &Face,
        ctx: &mut Context,
    ) -> Result<(HCurve2d, f64)> {
        let (c2d, _, _, tol) = Self::curve_on_surface(e, f, ctx)?;
        Ok((c2d, tol))
    }

    /// `BOPTools_AlgoTools2D::CurveOnSurface` (7-arg overload).
    pub fn curve_on_surface(
        e: &Edge,
        f: &Face,
        ctx: &mut Context,
    ) -> Result<(HCurve2d, f64, f64, f64)> {
        if let Some((c2d, first, last, tol)) = Self::has_curve_on_surface_out(e, f) {
            return Ok((c2d, first, last, tol));
        }
        Self::make_2d(e, f, ctx)
    }

    /// `BOPTools_AlgoTools2D::HasCurveOnSurface` (6-arg overload).
    pub fn has_curve_on_surface_out(e: &Edge, f: &Face) -> Option<(HCurve2d, f64, f64, f64)> {
        let tol = bt::tolerance_edge(e);
        let (first, last) = bt::range(e);
        if (last - first) < precision::p_confusion() {
            return None;
        }
        let (c2d_opt, f2, l2, _) = bt::curve_on_surface(e, f);
        c2d_opt.map(|c2d| (c2d, f2, l2, tol))
    }

    /// `BOPTools_AlgoTools2D::HasCurveOnSurface` (2-arg overload).
    pub fn has_curve_on_surface(e: &Edge, f: &Face) -> bool {
        let (first, last) = bt::range(e);
        if (last - first) < precision::p_confusion() {
            return false;
        }
        let (c2d_opt, _, _, _) = bt::curve_on_surface(e, f);
        c2d_opt.is_some()
    }

    /// `BOPTools_AlgoTools2D::IntermediatePoint(double, double)`.
    /// Uses `PAR_T = 10 * e^(-PI) = 0.43213918`.
    #[inline]
    pub fn intermediate_point(first: f64, last: f64) -> f64 {
        const PAR_T: f64 = 0.432_139_18;
        (1.0 - PAR_T) * first + PAR_T * last
    }

    /// `BOPTools_AlgoTools2D::IntermediatePoint(const TopoDS_Edge&)`.
    pub fn intermediate_point_edge(e: &Edge) -> f64 {
        let (c_opt, _, t1_c, t2_c) = bt::curve(e);
        let (t1, t2) = if c_opt.is_some() {
            (t1_c, t2_c)
        } else {
            bt::range(e)
        };
        Self::intermediate_point(t1, t2)
    }

    /// `BOPTools_AlgoTools2D::AdjustPCurveOnFace` with `Geom_Curve`.
    pub fn adjust_pcurve_on_face_curve(
        f: &Face,
        c3d: &HCurve,
        c2d: &HCurve2d,
        ctx: Option<&mut Context>,
    ) -> Result<HCurve2d> {
        let t1 = c3d.first_parameter();
        let t2 = c3d.last_parameter();
        Self::adjust_pcurve_on_face(f, t1, t2, c2d, ctx)
    }

    /// `BOPTools_AlgoTools2D::AdjustPCurveOnFace` with range `[first, last]`.
    pub fn adjust_pcurve_on_face(
        f: &Face,
        first: f64,
        last: f64,
        c2d: &HCurve2d,
        ctx: Option<&mut Context>,
    ) -> Result<HCurve2d> {
        if let Some(c) = ctx {
            let bas = c.surface_adaptor(f)?.clone();
            Self::adjust_pcurve_on_surf(&bas, first, last, c2d)
        } else {
            let bas = BRepAdaptorSurface::new(f, true)?;
            Self::adjust_pcurve_on_surf(&bas, first, last, c2d)
        }
    }

    /// `BOPTools_AlgoTools2D::AdjustPCurveOnSurf`.
    pub fn adjust_pcurve_on_surf(
        bas: &BRepAdaptorSurface,
        first: f64,
        last: f64,
        c2d: &HCurve2d,
    ) -> Result<HCurve2d> {
        let f = bas.face();
        let umin = bas.first_u_parameter();
        let umax = bas.last_u_parameter();
        let vmin = bas.first_v_parameter();
        let vmax = bas.last_v_parameter();
        let delta = precision::p_confusion();

        let t = 0.5 * (first + last);
        let p2d = c2d.value(t)?;
        let mut u2 = p2d.x();
        let v2 = p2d.y();

        let mut du = 0.0;
        if bas.is_u_periodic() {
            let u_period = bas.u_period()?;
            if (u2 - umin).abs() < delta {
                u2 = umin;
            } else if (u2 - umin - u_period).abs() < delta {
                u2 = umin + u_period;
            }
            let (_, u_adj, du_adj) = adjust_periodic(u2, umin, umax, u_period, 0.0);
            u2 = u_adj;
            du = du_adj;

            if du == 0.0 && bas.get_type() == SurfaceType::Cylinder {
                let cyl = bas.cylinder()?;
                let r = cyl.radius();
                let tol = max_tolerance_edge(f);
                let mut dfi = tol / r;
                if dfi < delta {
                    dfi = delta;
                }
                let mincond = umin - u2 > dfi;
                let maxcond = u2 - umax > dfi;
                if mincond || maxcond {
                    du = if mincond { u_period } else { -u_period };
                }
            }
        }

        let mut dv = 0.0;
        if bas.is_v_periodic() {
            let v_period = bas.v_period()?;
            let mincond = vmin - v2 > delta;
            let maxcond = v2 - vmax > delta;
            if mincond || maxcond {
                dv = if mincond { v_period } else { -v_period };
            }
            if (vmax - vmin < v_period) && dv != 0.0 {
                let vmid = 0.5 * (vmin + vmax);
                let dvm = (v2 - vmid).abs();
                let dvr = (v2 + dv - vmid).abs();
                if dvm < dvr {
                    dv = 0.0;
                }
            }
        }

        // Check point with face classifier if period spans inside bounds
        let mut u = u2 + du;
        let v = v2 + dv;
        if bas.is_u_periodic() {
            let u_period = bas.u_period()?;
            if (umax - umin - 2.0 * delta) > u_period
                && (u > (umin + delta + u_period) || u < (umax - delta - u_period))
            {
                let mut clf = FaceClassifier::new();
                if clf.perform(f, &Pnt2d::new(u, v), delta, false, delta).is_ok()
                    && clf.state() == State::Out
                {
                    du += if u > (umin + delta + u_period) {
                        -u_period
                    } else {
                        u_period
                    };
                }
            }
        }
        u = u2 + du;
        if bas.is_v_periodic() {
            let v_period = bas.v_period()?;
            if (vmax - vmin - 2.0 * delta) > v_period
                && (v > (vmin + delta + v_period) || v < (vmax - delta - v_period))
            {
                let mut clf = FaceClassifier::new();
                if clf.perform(f, &Pnt2d::new(u, v), delta, false, delta).is_ok()
                    && clf.state() == State::Out
                {
                    dv += if v > (vmin + delta + v_period) {
                        -v_period
                    } else {
                        v_period
                    };
                }
            }
        }

        if du != 0.0 || dv != 0.0 {
            let mut copied = (**c2d).clone();
            copied.translate(&Vec2d::new(du, dv))?;
            Ok(Arc::new(copied))
        } else {
            Ok(c2d.clone())
        }
    }

    /// `BOPTools_AlgoTools2D::Make2D`.
    pub fn make_2d(
        e: &Edge,
        f: &Face,
        ctx: &mut Context,
    ) -> Result<(HCurve2d, f64, f64, f64)> {
        Self::make_2d_with_tol(e, f, bt::tolerance_edge(e), ctx)
    }

    /// `make_2d` as if the edge had the tolerance `tol`: how close the curve is made depends on it.
    pub fn make_2d_with_tol(
        e: &Edge,
        f: &Face,
        mut tol: f64,
        ctx: &mut Context,
    ) -> Result<(HCurve2d, f64, f64, f64)> {
        let (c2d_opt, f2, l2, _) = bt::curve_on_surface(e, f);
        if let Some(c2d) = c2d_opt {
            return Ok((c2d, f2, l2, tol));
        }
        let (Some(c3d), f3d, l3d) = bt::curve_transformed(e)? else {
            return Err(Error::Construction("BOPTools_AlgoTools2D::Make2D: null 3D curve"));
        };
        let c2d = Self::make_pcurve_on_face(f, &c3d, f3d, l3d, &mut tol, Some(ctx))?;
        Ok((c2d, f3d, l3d, tol))
    }

    /// `BOPTools_AlgoTools2D::MakePCurveOnFace` (with curve's own parameter range).
    pub fn make_pcurve_on_face_full(
        f: &Face,
        c3d: &HCurve,
        ctx: Option<&mut Context>,
    ) -> Result<(HCurve2d, f64)> {
        let f1 = c3d.first_parameter();
        let l1 = c3d.last_parameter();
        let mut tol_reached = 0.0;
        let c2d = Self::make_pcurve_on_face(f, c3d, f1, l1, &mut tol_reached, ctx)?;
        Ok((c2d, tol_reached))
    }

    /// `BOPTools_AlgoTools2D::MakePCurveOnFace`.
    pub fn make_pcurve_on_face(
        f: &Face,
        c3d: &HCurve,
        t1: f64,
        t2: f64,
        tol_reached_2d: &mut f64,
        ctx: Option<&mut Context>,
    ) -> Result<HCurve2d> {
        let bas = if let Some(c) = ctx {
            c.surface_adaptor(f)?.clone()
        } else {
            BRepAdaptorSurface::new(f, true)?
        };
        let surf_tr = bas.geom_surface_transformed()?.ok_or(crate::error::Error::Construction(
            "face has no surface",
        ))?;
        let sa_base = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::with_bounds(
            surf_tr,
            bas.first_u_parameter(),
            bas.last_u_parameter(),
            bas.first_v_parameter(),
            bas.last_v_parameter(),
            0.0,
            0.0,
        )?);
        let gac = GeomAdaptorCurve::with_bounds(c3d, t1, t2)?;
        let ca = occt_brepadaptor::curve::CurveAdaptor::Geom(gac);

        let mut tr = precision::confusion();
        let max_tol = 1.0e3 * tr;
        let stype = bas.get_type();
        let is_ana = matches!(
            stype,
            SurfaceType::Plane
                | SurfaceType::Cylinder
                | SurfaceType::Cone
                | SurfaceType::Sphere
                | SurfaceType::Torus
        );

        let (mut c2d_opt, mut tol_r) = if stype == SurfaceType::SurfaceOfRevolution {
            if *tol_reached_2d > tr {
                tr = *tol_reached_2d;
            }
            let pc = ProjectedCurve::new(&sa_base, &ca, tr)?;
            let c = pc.geom2d().unwrap_or(None);
            (c, pc.get_tolerance())
        } else {
            let mut max_segments = -1;
            let mut max_dist = -1.0;
            let mut bnd_pnt = Constraint::TangencyPoint;
            let mut extend_surf = false;
            if *tol_reached_2d >= 10.0 * tr && (*tol_reached_2d <= max_tol || is_ana) {
                tr = max_tol.min(0.1 * *tol_reached_2d);
                max_segments = 100;
                max_dist = 1.0e3 * *tol_reached_2d;
                if !is_ana || *tol_reached_2d > 1.0 {
                    bnd_pnt = Constraint::PassPoint;
                }
                extend_surf = true;
            } else if *tol_reached_2d > max_tol {
                tr = (*tol_reached_2d).min(1.0e3 * max_tol);
                max_dist = 1.0e2 * tr;
                max_segments = 100;
                extend_surf = true;
            }
            let mut sa_use = sa_base.clone();
            if extend_surf {
                let mut u0 = bas.first_u_parameter();
                let mut u1 = bas.last_u_parameter();
                let mut v0 = bas.first_v_parameter();
                let mut v1 = bas.last_v_parameter();
                let du = u1 - u0;
                if (!bas.is_u_periodic() || (du - bas.u_period().unwrap_or(du)).abs() > 0.01 * du)
                    && du.is_finite()
                {
                    let pad = du * 0.01;
                    u0 -= pad;
                    u1 += pad;
                }
                let dv = v1 - v0;
                if (!bas.is_v_periodic() || (dv - bas.v_period().unwrap_or(dv)).abs() > 0.01 * dv)
                    && dv.is_finite()
                {
                    let pad = dv * 0.01;
                    v0 -= pad;
                    v1 += pad;
                }
                if let Ok(s_ext) = occt_geom::GeomAdaptorSurface::with_bounds(surf_tr, u0, u1, v0, v1, 0.0, 0.0)
                {
                    sa_use = SurfaceAdaptor::Geom(s_ext);
                }
            }
            let mut pc = ProjectedCurve::empty(tr);
            pc.set_max_segments(max_segments);
            pc.set_bnd_pnt(bnd_pnt);
            pc.set_max_dist(max_dist);
            let _ = pc.perform(&sa_use, &ca);
            let c = pc.geom2d().unwrap_or(None);
            (c, pc.get_tolerance())
        };

        if c2d_opt.is_none() && (tr < max_tol || tr < *tol_reached_2d) {
            tr = (*tol_reached_2d).max(max_tol);
            let pc2 = ProjectedCurve::new(&sa_base, &ca, tr)?;
            c2d_opt = pc2.geom2d().unwrap_or(None);
            tol_r = pc2.get_tolerance();
        }

        let orig_tol = *tol_reached_2d;
        let Some(mut c2d) = c2d_opt.or_else(|| {
            if stype == SurfaceType::SurfaceOfExtrusion {
                project_curve_on_extrusion(surf_tr, &bas, c3d, t1, t2)
            } else {
                None
            }
        }) else {
            return Err(Error::Construction(
                "BOPTools_AlgoTools2D::MakePCurveOnFace : PCurve is Null",
            ));
        };

        *tol_reached_2d = tol_r;
        c2d = Self::adjust_pcurve_on_surf(&bas, t1, t2, &c2d)?;

        let mut tc_first = c2d.first_parameter();
        let mut tc_last = c2d.last_parameter();
        if (tc_first - t1) > precision::p_confusion() || (t2 - tc_last) > precision::p_confusion() {
            if tc_first < t1 {
                tc_first = t1;
            }
            if tc_last > t2 {
                tc_last = t2;
            }
            if let Ok(Some(sr)) = same_range(precision::p_confusion(), &c2d, tc_first, tc_last, t1, t2)
            {
                c2d = sr;
            }
        }

        if let Some(surf) = bas.geom_surface_transformed()? {
            if let Ok(Some((mut tol_comp, _))) =
                IntTools::compute_tolerance(c3d, &c2d, surf, t1, t2, precision::p_confusion())
            {
                // When ProjectedCurve stalls on a near-singular SurfaceOfLinearExtrusion
                // (where the extrusion direction is nearly tangent to the basis curve),
                // fall back to exact decoupled 1D u-projection + analytic v = (P - C(u)) · D.
                if stype == SurfaceType::SurfaceOfExtrusion
                    && tol_comp > 1.0e-3
                    && tol_comp > 10.0 * orig_tol.max(1.0e-5)
                {
                    if let Some(c2d_fb) = project_curve_on_extrusion(surf, &bas, c3d, t1, t2) {
                        if let Ok(Some((tol_fb, _))) = IntTools::compute_tolerance(
                            c3d,
                            &c2d_fb,
                            surf,
                            t1,
                            t2,
                            precision::p_confusion(),
                        ) {
                            if tol_fb < tol_comp {
                                c2d = c2d_fb;
                                tol_comp = tol_fb;
                                *tol_reached_2d = tol_fb;
                            }
                        }
                    }
                }
                // The same on a surface of revolution, where the projection is lost near a parallel along
                // which the surface is singular (the basis curve's tangent along the turning direction):
                // project through the meridian instead and keep whichever pcurve lies closer.
                if stype == SurfaceType::SurfaceOfRevolution
                    && tol_comp > 1.0e-3
                    && tol_comp > 10.0 * orig_tol.max(1.0e-5)
                {
                    if let Some(c2d_m) = project_curve_on_revolution(surf, &bas, c3d, t1, t2) {
                        if let Ok(c2d_m) = Self::adjust_pcurve_on_surf(&bas, t1, t2, &c2d_m) {
                            if let Ok(Some((tol_m, _))) = IntTools::compute_tolerance(
                                c3d,
                                &c2d_m,
                                surf,
                                t1,
                                t2,
                                precision::p_confusion(),
                            ) {
                                if tol_m < tol_comp {
                                    c2d = c2d_m;
                                    tol_comp = tol_m;
                                    *tol_reached_2d = tol_m;
                                }
                            }
                        }
                    }
                }
                if tol_comp > *tol_reached_2d {
                    *tol_reached_2d = tol_comp;
                }
            }
        }
        Ok(c2d)
    }

    /// `BOPTools_AlgoTools2D::IsEdgeIsoline`.
    pub fn is_edge_isoline(e: &Edge, f: &Face) -> Result<(bool, bool)> {
        let (Some(pc), first, last, _) = bt::curve_on_surface(e, f) else {
            return Ok((false, false));
        };
        let t = pc.d1(0.5 * (first + last))?.d1;
        let sq = t.square_magnitude();
        if sq <= precision::REAL_SMALL {
            return Ok((false, false));
        }
        let t = t.divided(sq.sqrt());
        let tol = precision::angular();
        let dp_v = t.cross_magnitude(&Vec2d::new(0.0, 1.0));
        let dp_u = t.cross_magnitude(&Vec2d::new(1.0, 0.0));
        Ok((dp_v <= tol, dp_u <= tol))
    }

    /// `BOPTools_AlgoTools2D::AttachExistingPCurve` (`BOPTools_AlgoTools2D_1.cxx`).
    pub fn attach_existing_pcurve(
        e2_old: &Edge,
        e1_new: &Edge,
        f_in: &Face,
        ctx: &mut Context,
    ) -> Result<i32> {
        let mut f = f_in.clone();
        f.set_orientation(Orientation::Forward);
        let mut e1 = e1_new.clone();
        e1.set_orientation(Orientation::Forward);
        let mut e2 = e2_old.clone();
        e2.set_orientation(Orientation::Forward);

        let (Some(c2d_old), mut t21, mut t22, _) = bt::curve_on_surface(&e2, &f) else {
            return Ok(1);
        };
        let mut c2d_old_c = (*c2d_old).clone();

        let to_rev = AlgoTools::is_split_to_reverse_edge(&e1, &e2, ctx).0;
        if to_rev {
            c2d_old_c.reverse();
            let t21r = c2d_old_c.reversed_parameter(t21);
            let t22r = c2d_old_c.reversed_parameter(t22);
            t21 = t22r;
            t22 = t21r;
        }
        let mut c2d_t: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            Arc::new(c2d_old_c),
            t21,
            t22,
            true,
            false,
        )?));

        let tol_ppc = precision::p_confusion();
        let (Some(ce1), t11, t12) = bt::curve_transformed(&e1)? else {
            return Ok(3);
        };
        let Ok(Some(sr)) = same_range(tol_ppc, &c2d_t, t21, t22, t11, t12) else {
            return Ok(2);
        };
        c2d_t = sr;

        let Some(sf) = bt::surface_transformed(&f)? else {
            return Ok(3);
        };
        let Ok(Some((tol_sp, _))) =
            IntTools::compute_tolerance(&ce1, &c2d_t, &sf, t11, t12, tol_ppc)
        else {
            return Ok(3);
        };

        let tol = bt::tolerance_edge(&e1);
        if tol_sp > 10.0 * tol && tol_sp > 0.1 {
            return Ok(4);
        }

        let bb = Builder;
        let e1t = bb.make_edge(Some(ce1), tol);
        bb.range(&e1t, t11, t12, false)?;
        bb.same_range(&e1t, false)?;
        bb.same_parameter(&e1t, false)?;
        bb.update_edge_pcurve_face(&e1t, Some(c2d_t), &f, tol)?;

        if same_parameter_edge(&e1t, precision::confusion()).is_err()
            || brep_same_range(&e1t, precision::p_confusion()).is_err()
        {
            return Ok(6);
        }

        if is_closed_on_face(&e2, &f) && update_closed_pcurve(&e2, &e1t, &f, ctx)? != 0 {
            return Ok(5);
        }

        bb.transfert(&e1t, &e1)?;
        let new_tol = bt::tolerance_edge(&e1t);
        for sub in e1.as_shape().children(false, true) {
            if let Some(v) = sub.as_vertex() {
                bb.update_vertex_tol(&v, new_tol)?;
            }
        }
        Ok(0)
    }
}

fn update_closed_pcurve(
    e_old: &Edge,
    e_new: &Edge,
    f: &Face,
    ctx: &mut Context,
) -> Result<i32> {
    let tol = bt::tolerance_edge(e_new);
    let (Some(c2d_old_ct), t1, t2, _) = bt::curve_on_surface(e_new, f) else {
        return Ok(1);
    };
    let mut es = e_old.clone();
    es.set_orientation(Orientation::Forward);
    let (Some(c2ds1), ts1, ts2, _) = bt::curve_on_surface(&es, f) else {
        return Ok(1);
    };
    es.set_orientation(Orientation::Reversed);
    let (Some(c2ds2), _, _, _) = bt::curve_on_surface(&es, f) else {
        return Ok(1);
    };

    let ts = AlgoTools2D::intermediate_point(ts1, ts2);
    let d1s1 = c2ds1.d1(ts)?;
    let (p2ds1, v2ds1) = (d1s1.p, d1s1.d1);
    let p2ds2 = c2ds2.d1(ts)?.p;

    let v2ds12 = Vec2d::from_points(&p2ds1, &p2ds2);
    let d2ds12 = Dir2d::from_vec(&v2ds12)?;
    let sc_pr = d2ds12.dot(&Dir2d::new(1.0, 0.0)?);
    let u_closed = sc_pr.abs() >= tol;

    let (us1, vs1) = (p2ds1.x(), p2ds1.y());
    let (_, vs2) = (p2ds2.x(), p2ds2.y());
    let us2 = p2ds2.x();
    let Some(surf) = bt::surface_transformed(f)? else {
        return Ok(1);
    };
    let p = surf.value(us1, vs1)?;

    let (Some(c_new), f_new, l_new) = bt::curve_transformed(e_new)? else {
        return Ok(1);
    };
    let proj = ProjectPointOnCurve::with_range(&p, &c_new, f_new, l_new)?;
    let _ = ctx;
    if proj.nb_points() == 0 {
        return Ok(1);
    }
    let t = proj.lower_distance_parameter()?;
    let d1_old = c2d_old_ct.d1(t)?;
    let (p2d, v2d) = (d1_old.p, d1_old.d1);
    let mut c2d_new = (*c2d_old_ct).clone();
    let mut v2dt = v2ds12;
    if !u_closed {
        if (p2d.y() - vs2).abs() < tol {
            v2dt.reverse();
        }
    } else if (p2d.x() - us2).abs() < tol {
        v2dt.reverse();
    }
    c2d_new.translate(&v2dt)?;
    let c2dt_new: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
        Arc::new(c2d_new),
        t1,
        t2,
        true,
        false,
    )?));

    let rev_order = v2d.dot(&v2ds1) < 0.0;
    let bb = occt_topo::Builder;
    if !rev_order {
        bb.update_edge_pcurves_face(e_new, Some(c2d_old_ct), Some(c2dt_new), f, tol)?;
    } else {
        bb.update_edge_pcurves_face(e_new, Some(c2dt_new), Some(c2d_old_ct), f, tol)?;
    }
    Ok(0)
}

fn is_closed_on_face(e: &Edge, f: &Face) -> bool {
    if !bt::is_closed_on_face(e, f) {
        return false;
    }
    let mut cnt = 0;
    let mut exp = occt_topo::Explorer::new(f.as_shape(), occt_topo::ShapeEnum::Edge, occt_topo::ShapeEnum::Shape);
    while exp.more() {
        if exp.current().is_same(e.as_shape()) {
            cnt += 1;
        }
        exp.next();
    }
    cnt == 2
}

fn max_tolerance_edge(f: &Face) -> f64 {
    let mut tol_max = 0.0_f64;
    let mut exp = occt_topo::Explorer::new(f.as_shape(), occt_topo::ShapeEnum::Edge, occt_topo::ShapeEnum::Shape);
    while exp.more() {
        if let Some(e) = exp.current().as_edge() {
            let t = bt::tolerance_edge(&e);
            if t > tol_max {
                tol_max = t;
            }
        }
        exp.next();
    }
    tol_max
}

/// Decoupled 1D projection fallback for `SurfaceOfLinearExtrusion` (`S(u, v) = C(u) + v * D`).
/// Immune to near-singular Jacobians (`C'(u) ∥ D`) where `ProjectedCurve` can stall.
fn project_curve_on_extrusion(
    surf: &occt_geom::HSurface,
    bas: &BRepAdaptorSurface,
    c3d: &HCurve,
    t1: f64,
    t2: f64,
) -> Option<HCurve2d> {
    let ext = match surf.as_ref() {
        occt_geom::Surface::LinearExtrusion(e) => e,
        occt_geom::Surface::RectangularTrimmed(rt) => match rt.basis_surface().as_ref() {
            occt_geom::Surface::LinearExtrusion(e) => e,
            _ => return None,
        },
        _ => return None,
    };
    let basis = ext.basis_curve();
    let dir = Vec3::from_dir(ext.direction());
    let u_min = bas.first_u_parameter();
    let u_max = bas.last_u_parameter();
    if !u_min.is_finite() || !u_max.is_finite() || u_max <= u_min {
        return None;
    }
    let v_min = bas.first_v_parameter();
    let v_max = bas.last_v_parameter();
    let clamp_v = |v: f64| -> f64 {
        let mut vc = v;
        if v_min.is_finite() && vc < v_min {
            vc = v_min;
        }
        if v_max.is_finite() && vc > v_max {
            vc = v_max;
        }
        vc
    };

    const GRID_U: usize = 64;
    let mut u_grid = [0.0_f64; GRID_U + 1];
    let mut c_grid = [occt_gp::Pnt::default(); GRID_U + 1];
    for i in 0..=GRID_U {
        let u = u_min + (u_max - u_min) * (i as f64) / (GRID_U as f64);
        u_grid[i] = u;
        c_grid[i] = basis.d0(u).ok()?;
    }

    let eval_sq_dist = |p: &occt_gp::Pnt, u: f64| -> Option<(f64, f64)> {
        let cu = basis.d0(u).ok()?;
        let diff = Vec3::from_points(&cu, p);
        let v = clamp_v(diff.dot(&dir));
        let res = diff.subtracted(&dir.multiplied(v));
        Some((res.square_magnitude(), v))
    };

    let golden = |p: &occt_gp::Pnt, mut a: f64, mut b: f64| -> Option<(f64, f64, f64)> {
        const PHI: f64 = 0.618_033_988_749_894_9;
        let mut c = b - PHI * (b - a);
        let mut d = a + PHI * (b - a);
        let mut fc = eval_sq_dist(p, c)?.0;
        let mut fd = eval_sq_dist(p, d)?.0;
        for _ in 0..55 {
            if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - PHI * (b - a);
                fc = eval_sq_dist(p, c)?.0;
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + PHI * (b - a);
                fd = eval_sq_dist(p, d)?.0;
            }
        }
        let um = 0.5 * (a + b);
        let (dm, vm) = eval_sq_dist(p, um)?;
        Some((um, vm, dm))
    };

    const N_SAMPLES: usize = 65;
    let mut params = Vec::with_capacity(N_SAMPLES);
    let mut pts = Vec::with_capacity(N_SAMPLES);
    let mut prev_u: Option<f64> = None;

    for k in 0..N_SAMPLES {
        // Chebyshev-clustered nodes on [t1, t2] accurately resolve sqrt-like endpoint derivatives.
        let s = 0.5 - 0.5 * occt_libm::cos(std::f64::consts::PI * (k as f64) / ((N_SAMPLES - 1) as f64));
        let t = if k == 0 {
            t1
        } else if k == N_SAMPLES - 1 {
            t2
        } else {
            t1 + (t2 - t1) * s
        };
        let p = c3d.d0(t).ok()?;

        // Evaluate coarse grid distances.
        let mut d_grid = [0.0_f64; GRID_U + 1];
        let mut global_min = f64::INFINITY;
        for i in 0..=GRID_U {
            let diff = Vec3::from_points(&c_grid[i], &p);
            let v = clamp_v(diff.dot(&dir));
            let res = diff.subtracted(&dir.multiplied(v));
            let d2 = res.square_magnitude();
            d_grid[i] = d2;
            if d2 < global_min {
                global_min = d2;
            }
        }

        // Collect all local minima on the grid (including endpoints) and refine the best one
        // (preferring continuity with `prev_u` when multiple branches achieve ~equal distance).
        let mut best: Option<(f64, f64, f64)> = None;
        for i in 0..=GRID_U {
            let is_loc = (i == 0 || d_grid[i] <= d_grid[i - 1])
                && (i == GRID_U || d_grid[i] <= d_grid[i + 1]);
            if !is_loc {
                continue;
            }
            let a = if i == 0 { u_grid[0] } else { u_grid[i - 1] };
            let b = if i == GRID_U { u_grid[GRID_U] } else { u_grid[i + 1] };
            let (u_cand, v_cand, d_cand) = golden(&p, a, b)?;
            match best {
                None => best = Some((u_cand, v_cand, d_cand)),
                Some((ub, _, db)) => {
                    let near_tie = (d_cand - db).abs() <= 1.0e-10
                        || (d_cand <= 1.0e-10 && db <= 1.0e-10);
                    let better = if near_tie {
                        prev_u.is_some_and(|pu| (u_cand - pu).abs() < (ub - pu).abs())
                    } else {
                        d_cand < db
                    };
                    if better {
                        best = Some((u_cand, v_cand, d_cand));
                    }
                }
            }
        }
        let (u_best, v_best, _) = best?;
        prev_u = Some(u_best);
        params.push(t);
        pts.push(Pnt2d::new(u_best, v_best));
    }

    let mut interp = Geom2dApiInterpolate::with_parameters(&pts, &params, false, 1.0e-12).ok()?;
    interp.perform().ok()?;
    if !interp.is_done() {
        return None;
    }
    let bs = interp.curve().ok()?;
    Some(Arc::new(Curve2d::BSpline(bs)))
}

/// Projection through the meridian for a `SurfaceOfRevolution` (`S(u, v)` = the basis point `C(v)` turned by `u`
/// about the axis). A point `P` goes to the basis parameter `v` whose meridian image (distance from the axis,
/// height) is nearest `P`'s, within the face's v range, and to the angle `u` from the radial direction of `C(v)`
/// to `P`'s; the angles are unwrapped along the curve. Two 1D problems, so a parallel along which the surface is
/// singular (`dS/du` parallel to `dS/dv`, where the generic projection is lost) is reached like any other.
/// `None` if the curve comes near the axis (the angle is undefined there).
fn project_curve_on_revolution(
    surf: &occt_geom::HSurface,
    bas: &BRepAdaptorSurface,
    c3d: &HCurve,
    t1: f64,
    t2: f64,
) -> Option<HCurve2d> {
    let rev = match surf.as_ref() {
        occt_geom::Surface::Revolution(r) => r,
        occt_geom::Surface::RectangularTrimmed(rt) => match rt.basis_surface().as_ref() {
            occt_geom::Surface::Revolution(r) => r,
            _ => return None,
        },
        _ => return None,
    };
    let basis = rev.basis_curve();
    let o = Vec3::from_xyz(rev.location().xyz());
    let z = Vec3::from_dir(rev.direction());
    let (v_min, v_max) = (bas.first_v_parameter(), bas.last_v_parameter());
    if !v_min.is_finite() || !v_max.is_finite() || v_max <= v_min {
        return None;
    }
    // A point's radial vector from the axis and its height along it.
    let split = |p: &occt_gp::Pnt| -> (Vec3, f64) {
        let d = Vec3::from_xyz(p.xyz()).subtracted(&o);
        let h = d.dot(&z);
        (d.subtracted(&z.multiplied(h)), h)
    };
    let meridian = |v: f64| -> Option<(Vec3, f64, f64)> {
        let (r, h) = split(&basis.d0(v).ok()?);
        let rho = r.magnitude();
        Some((r, rho, h))
    };
    let sq = |v: f64, rho: f64, h: f64| -> Option<f64> {
        let (_, rm, hm) = meridian(v)?;
        Some((rm - rho) * (rm - rho) + (hm - h) * (hm - h))
    };
    const GRID_V: usize = 64;
    let mut grid = Vec::with_capacity(GRID_V + 1);
    let mut scale: f64 = 0.0;
    for i in 0..=GRID_V {
        let v = v_min + (v_max - v_min) * i as f64 / GRID_V as f64;
        let (_, rho, h) = meridian(v)?;
        scale = scale.max(rho.abs()).max(h.abs());
        grid.push((v, rho, h));
    }
    let golden = |rho: f64, h: f64, mut a: f64, mut b: f64| -> Option<(f64, f64)> {
        const PHI: f64 = 0.618_033_988_749_894_9;
        let mut c = b - PHI * (b - a);
        let mut d = a + PHI * (b - a);
        let mut fc = sq(c, rho, h)?;
        let mut fd = sq(d, rho, h)?;
        for _ in 0..60 {
            if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - PHI * (b - a);
                fc = sq(c, rho, h)?;
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + PHI * (b - a);
                fd = sq(d, rho, h)?;
            }
        }
        // The ends of the range are candidates too: the nearest point may be where the face stops.
        let mut best = (0.5 * (a + b), sq(0.5 * (a + b), rho, h)?);
        for e in [a, b] {
            let de = sq(e, rho, h)?;
            if de < best.1 {
                best = (e, de);
            }
        }
        Some(best)
    };

    const N_SAMPLES: usize = 65;
    let mut params = Vec::with_capacity(N_SAMPLES);
    let mut pts = Vec::with_capacity(N_SAMPLES);
    let mut prev: Option<(f64, f64)> = None;
    for k in 0..N_SAMPLES {
        // Chebyshev-clustered nodes resolve sqrt-like behaviour at the ends.
        let s = 0.5 - 0.5 * occt_libm::cos(std::f64::consts::PI * k as f64 / (N_SAMPLES - 1) as f64);
        let t = if k == 0 {
            t1
        } else if k == N_SAMPLES - 1 {
            t2
        } else {
            t1 + (t2 - t1) * s
        };
        let p = c3d.d0(t).ok()?;
        let (rp, hp) = split(&p);
        let rho_p = rp.magnitude();
        if rho_p <= 1.0e-6 * scale.max(1.0) {
            return None;
        }
        let d = grid
            .iter()
            .map(|&(_, rm, hm)| (rm - rho_p) * (rm - rho_p) + (hm - hp) * (hm - hp))
            .collect::<Vec<_>>();
        let mut best: Option<(f64, f64)> = None;
        for i in 0..=GRID_V {
            let local = (i == 0 || d[i] <= d[i - 1]) && (i == GRID_V || d[i] <= d[i + 1]);
            if !local {
                continue;
            }
            let a = grid[i.saturating_sub(1)].0;
            let b = grid[(i + 1).min(GRID_V)].0;
            let (vc, dc) = golden(rho_p, hp, a, b)?;
            let better = match best {
                None => true,
                Some((vb, db)) => {
                    if (dc - db).abs() <= 1.0e-20 * scale * scale {
                        // Equal distances: stay on the branch the curve is on.
                        prev.is_some_and(|(_, pv)| (vc - pv).abs() < (vb - pv).abs())
                    } else {
                        dc < db
                    }
                }
            };
            if better {
                best = Some((vc, dc));
            }
        }
        let (v, _) = best?;
        let (rm, rho_m, _) = meridian(v)?;
        if rho_m <= 1.0e-6 * scale.max(1.0) {
            return None;
        }
        let xr = rm.divided(rho_m);
        let xp = rp.divided(rho_p);
        let mut u = xr.crossed(&xp).dot(&z).atan2(xr.dot(&xp));
        if let Some((pu, _)) = prev {
            u += std::f64::consts::TAU * ((pu - u) / std::f64::consts::TAU).round();
        }
        prev = Some((u, v));
        params.push(t);
        pts.push(Pnt2d::new(u, v));
    }
    let mut interp = Geom2dApiInterpolate::with_parameters(&pts, &params, false, 1.0e-12).ok()?;
    interp.perform().ok()?;
    if !interp.is_done() {
        return None;
    }
    let bs = interp.curve().ok()?;
    Some(Arc::new(Curve2d::BSpline(bs)))
}
