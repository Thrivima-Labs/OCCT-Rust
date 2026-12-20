//! Port of `BOPTools_AlgoTools3D.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomSurface, HSurface, Surface, SurfaceType};
use occt_gp::{precision, Dir, Dir2d, Pnt, Pnt2d, Vec2d};
use occt_inttools::tools::Tools as IntTools;
use occt_inttools::Context;
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{Edge, Explorer, Face, MapOfShape, Orientation, Shape, ShapeEnum};

use crate::boptools::algo_tools_2d::AlgoTools2D;
use crate::error::Result;

/// 3D normal/seam/orientation helpers (`BOPTools_AlgoTools3D`).
pub struct AlgoTools3D;

impl AlgoTools3D {
    #[inline]
    pub fn min_step_in_2d() -> f64 {
        1.0e-5
    }

    /// `BOPTools_AlgoTools3D::SenseFlag`.
    pub fn sense_flag(dnf1: &Dir, dnf2: &Dir) -> i32 {
        if !IntTools::is_dirs_coinside(dnf1, dnf2) {
            return 0;
        }
        let sc = dnf1.dot(dnf2);
        if sc < 0.0 {
            -1
        } else if sc > 0.0 {
            1
        } else {
            -1
        }
    }

    /// `BOPTools_AlgoTools3D::GetNormalToSurface`.
    ///
    /// Faithful quirk preserved from `BOPTools_AlgoTools3D.cxx:431`:
    /// checks `IsDirsCoinside(aDD1U, aDD1U)` instead of `(aDD1U, aDD1V)`.
    pub fn get_normal_to_surface(s: &HSurface, u: f64, v: f64) -> Option<Dir> {
        let d1 = s.d1(u, v).ok()?;
        let (d1u, d1v) = (d1.d1u, d1.d1v);
        if d1u.square_magnitude() < precision::REAL_SMALL {
            return None;
        }
        if d1v.square_magnitude() < precision::REAL_SMALL {
            return None;
        }
        let dd1u = Dir::from_vec(d1u).ok()?;
        let dd1v = Dir::from_vec(d1v).ok()?;
        let flag = IntTools::is_dirs_coinside(&dd1u, &dd1u);
        if !flag {
            return None;
        }
        dd1u.crossed(&dd1v).ok()
    }

    /// `BOPTools_AlgoTools3D::GetNormalToFaceOnEdge` (with explicit parameter).
    pub fn get_normal_to_face_on_edge_at(
        e: &Edge,
        f1: &Face,
        t: f64,
        ctx: &mut Context,
    ) -> Result<Dir> {
        let Some(s1) = bt::surface_transformed(f1)? else {
            return Err(crate::error::Error::Construction("face has no surface"));
        };
        let (c2d, _) = AlgoTools2D::curve_on_surface_simple(e, f1, ctx)?;
        let p2d = c2d.value(t)?;
        let d1 = s1.d1(p2d.x(), p2d.y())?;
        let (d1u, d1v) = (d1.d1u, d1.d1v);
        let dd1u = Dir::from_vec(d1u)?;
        let dd1v = Dir::from_vec(d1v)?;
        Ok(dd1u.crossed(&dd1v)?)
    }

    /// `BOPTools_AlgoTools3D::GetNormalToFaceOnEdge` (at intermediate parameter).
    pub fn get_normal_to_face_on_edge(e: &Edge, f: &Face, ctx: &mut Context) -> Result<Dir> {
        let (_, t1, t2, _) = bt::curve_on_surface(e, f);
        let t = AlgoTools2D::intermediate_point(t1, t2);
        let mut dnf = Self::get_normal_to_face_on_edge_at(e, f, t, ctx)?;
        if f.orientation() == Orientation::Reversed {
            dnf.reverse();
        }
        Ok(dnf)
    }

    /// `BOPTools_AlgoTools3D::DoSplitSEAMOnFace(split, face)`.
    pub fn do_split_seam_on_face(split: &Edge, f: &Face) -> Result<bool> {
        let mut sp = split.clone();
        sp.set_orientation(Orientation::Forward);
        let tol = bt::tolerance_edge(&sp);
        let Some(s) = bt::surface_transformed(f)? else {
            return Ok(false);
        };
        let (umin, umax, vmin, vmax) = s.bounds();
        let mut is_u_per = s.is_u_closed();
        let mut is_v_per = s.is_v_closed();
        let mut u_period = if is_u_per { umax - umin } else { 0.0 };
        let mut v_period = if is_v_per { vmax - vmin } else { 0.0 };

        if !is_u_per && !is_v_per {
            let Surface::RectangularTrimmed(rts) = s.as_ref() else {
                return Ok(false);
            };
            let sb = rts.basis_surface();
            is_u_per = sb.is_u_periodic();
            is_v_per = sb.is_v_periodic();
            if is_u_per || is_v_per {
                u_period = if is_u_per {
                    sb.u_period().unwrap_or(0.0)
                } else {
                    0.0
                };
                v_period = if is_v_per {
                    sb.v_period().unwrap_or(0.0)
                } else {
                    0.0
                };
            } else {
                let (gumin, gumax, gvmin, gvmax) = sb.bounds();
                if sb.is_u_closed() && (umin - gumin).abs() < tol && (umax - gumax).abs() < tol {
                    is_u_per = true;
                    u_period = umax - umin;
                }
                if sb.is_v_closed() && (vmin - gvmin).abs() < tol && (vmax - gvmax).abs() < tol {
                    is_v_per = true;
                    v_period = vmax - vmin;
                }
            }
            if !(is_u_per || is_v_per) {
                return Ok(false);
            }
        }

        let (Some(c2d1), a, b, _) = bt::curve_on_surface(&sp, f) else {
            return Ok(false);
        };
        let t = AlgoTools2D::intermediate_point(a, b);
        let d1 = c2d1.d1(t)?;
        let (p2d, v2d) = (d1.p, d1.d1);
        let dir2d = Dir2d::from_vec(&v2d)?;
        let dox = Dir2d::new(-1.0, 0.0)?;
        let doy = Dir2d::new(0.0, 1.0)?;

        let u = p2d.x();
        let v = p2d.y();
        let mut u1 = u;
        let mut v1 = v;
        let mut is_left = false;

        let gas = occt_geom::GeomAdaptorSurface::new(&s)?;
        let du = gas.u_resolution(tol);
        let dv = gas.v_resolution(tol);

        if u_period > 0.0 {
            if (u - umin).abs() < du {
                is_left = true;
                u1 = u + u_period;
            } else if (u - umax).abs() < du {
                is_left = false;
                u1 = u - u_period;
            }
        }
        if v_period > 0.0 {
            if (v - vmin).abs() < dv {
                is_left = true;
                v1 = v + v_period;
            } else if (v - vmax).abs() < dv {
                is_left = false;
                v1 = v - v_period;
            }
        }
        if u1 == u && v1 == v {
            return Ok(false);
        }

        let sc_pr = if u1 == u {
            dir2d.dot(&dox)
        } else {
            dir2d.dot(&doy)
        };
        let c1: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            Arc::new((*c2d1).clone()),
            a,
            b,
            true,
            false,
        )?));
        let mut tmp2 = (*c2d1).clone();
        tmp2.translate(&Vec2d::new(u1 - u, v1 - v))?;
        let c2: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
            Arc::new(tmp2),
            a,
            b,
            true,
            false,
        )?));

        let bb = Builder;
        if !is_left {
            if sc_pr < 0.0 {
                bb.update_edge_pcurves_face(&sp, Some(c2), Some(c1), f, tol)?;
            } else {
                bb.update_edge_pcurves_face(&sp, Some(c1), Some(c2), f, tol)?;
            }
        } else if sc_pr < 0.0 {
            bb.update_edge_pcurves_face(&sp, Some(c1), Some(c2), f, tol)?;
        } else {
            bb.update_edge_pcurves_face(&sp, Some(c2), Some(c1), f, tol)?;
        }
        Ok(true)
    }

    /// `BOPTools_AlgoTools3D::PointNearEdge` (explicit step, no context).
    pub fn point_near_edge_step(
        e: &Edge,
        f: &Face,
        t: f64,
        dt2d: f64,
    ) -> Result<Option<(Pnt2d, Pnt)>> {
        let (Some(c2d), _, _, _) = bt::curve_on_surface(e, f) else {
            return Ok(None);
        };
        let Some(s) = bt::surface_transformed(f)? else {
            return Ok(None);
        };
        let d1 = c2d.d1(t)?;
        let (p2d, v2d) = (d1.p, d1.d1);
        let dx2d = Dir2d::from_vec(&v2d)?;
        let mut dp = Dir2d::new(-dx2d.y(), dx2d.x())?;
        if e.orientation() == Orientation::Reversed {
            dp.reverse();
        }
        if f.orientation() == Orientation::Reversed {
            dp.reverse();
        }
        let etol = bt::tolerance_edge(e);
        let mut ftol = bt::tolerance_face(f);
        let gas = occt_geom::GeomAdaptorSurface::new(&s)?;
        let ts = gas.get_type();
        if ts == SurfaceType::BSplineSurface && etol > 1.0e-5 {
            ftol = etol;
        }
        let p2d_near = if etol > 1.0e-5 || ftol > 1.0e-5 {
            if ts != SurfaceType::Sphere {
                let mut trans_val = dt2d + etol + ftol;
                if ts == SurfaceType::Cylinder {
                    let r = gas.cylinder()?.radius();
                    let dt = 1.0 - trans_val / r;
                    if (-1.0..=1.0).contains(&dt) {
                        trans_val = dt.acos();
                    }
                }
                Pnt2d::new(p2d.x() + dp.x() * trans_val, p2d.y() + dp.y() * trans_val)
            } else {
                Pnt2d::new(p2d.x() + dt2d * dp.x(), p2d.y() + dt2d * dp.y())
            }
        } else {
            Pnt2d::new(p2d.x() + dt2d * dp.x(), p2d.y() + dt2d * dp.y())
        };
        let p_near = s.value(p2d_near.x(), p2d_near.y())?;
        Ok(Some((p2d_near, p_near)))
    }

    /// `BOPTools_AlgoTools3D::OrientEdgeOnFace`.
    pub fn orient_edge_on_face(e: &Edge, f: &Face) -> Edge {
        if bt::is_closed_on_face(e, f) {
            let mut er = e.clone();
            let mut found_count = 0;
            let mut last_edge = e.clone();
            let mut exp = Explorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
            while exp.more() {
                if exp.current().is_same(e.as_shape()) {
                    if let Some(ed) = exp.current().as_edge() {
                        last_edge = ed.clone();
                        found_count += 1;
                    }
                }
                exp.next();
            }
            if found_count == 1 {
                er = last_edge;
            }
            return er;
        }
        let mut exp = Explorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        while exp.more() {
            if exp.current().is_same(e.as_shape()) {
                let mut er = e.clone();
                er.set_orientation(exp.current().orientation());
                return er;
            }
            exp.next();
        }
        e.clone()
    }

    /// `BOPTools_AlgoTools3D::IsEmptyShape`.
    pub fn is_empty_shape(s: &Shape) -> bool {
        let mut visited = MapOfShape::new();
        let mut has_geom = false;
        add_has_geom(s, &mut visited, &mut has_geom);
        !has_geom
    }
}

fn add_has_geom(s: &Shape, visited: &mut MapOfShape, has_geom: &mut bool) {
    if *has_geom || s.is_null() {
        return;
    }
    if !visited.contains(s) {
        if shape_has_geometry(s) {
            *has_geom = true;
            return;
        }
        for child in s.children(false, false) {
            add_has_geom(&child, visited, has_geom);
            if *has_geom {
                return;
            }
        }
        visited.add(s);
    }
}

fn shape_has_geometry(s: &Shape) -> bool {
    match s.shape_type() {
        ShapeEnum::Vertex => true,
        ShapeEnum::Edge => {
            if let Some(e) = s.as_edge() {
                let (c, _, _, _) = bt::curve(&e);
                c.is_some()
            } else {
                false
            }
        }
        ShapeEnum::Face => {
            if let Some(f) = s.as_face() {
                let (surf, _) = bt::surface(&f);
                surf.is_some()
            } else {
                false
            }
        }
        _ => false,
    }
}

/// Keep unused import clean.
#[allow(dead_code)]
fn _keep_adaptor(_: Geom2dAdaptorCurve) {}
