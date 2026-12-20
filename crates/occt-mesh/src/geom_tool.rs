// Copyright (c) 1993-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_GeomTool.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_GeomTool`.

use occt_brepadaptor::BRepAdaptorSurface;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{gp, precision, Dir, Lin, Pnt, Pnt2d, Vec3, XY};
use occt_topo::top_abs::Orientation;

use crate::cslib::{normal_d1, normal_d2, DerivativeStatus};

/// `BRepMesh_GeomTool::IntFlag`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntFlag {
    NoIntersection,
    Cross,
    EndPointTouch,
    PointOnSegment,
    Glued,
    Same,
}

/// `BRepMesh_GeomTool::SquareDeflectionOfSegment`.
#[inline]
pub fn square_deflection_of_segment(first: &Pnt, last: &Pnt, mid: &Pnt) -> f64 {
    if first.square_distance(last) > precision::square_confusion() {
        if let Ok(d) = Dir::from_vec(Vec3::from_points(first, last)) {
            let lin = Lin::from_pnt_dir(*first, d);
            return lin.square_distance(mid);
        }
    }
    first.square_distance(mid)
}

/// `BRepMesh_GeomTool::Normal`.
pub fn normal(surface: &BRepAdaptorSurface, u: f64, v: f64) -> Option<(Pnt, Dir)> {
    let d1 = surface.d1(u, v).ok()?;
    let mut p = d1.p;
    let (status, mut n) = normal_d1(&d1.d1u, &d1.d1v, precision::angular());
    let mut is_ok = true;
    if status != DerivativeStatus::Done {
        let d2 = surface.d2(u, v).ok()?;
        p = d2.p;
        let (done, _, n2) = normal_d2(&d2.d1u, &d2.d1v, &d2.d2u, &d2.d2v, &d2.d2uv, precision::angular());
        is_ok = done;
        n = n2;
    }
    if !is_ok {
        return None;
    }
    let mut dir = n?;
    if surface.face().orientation() == Orientation::Reversed {
        dir.reverse();
    }
    Some((p, dir))
}

/// `BRepMesh_GeomTool::IntLinLin`.
pub fn int_lin_lin(
    start1: &XY,
    end1: &XY,
    start2: &XY,
    end2: &XY,
) -> (IntFlag, XY, [f64; 2]) {
    let vec1 = end1.subtracted(*start1);
    let vec2 = end2.subtracted(*start2);
    let vec_o1o2 = start2.subtracted(*start1);

    let cross_d1d2 = vec1.crossed(vec2);
    let cross_d1d3 = vec_o1o2.crossed(vec2);

    let prec = gp::resolution();
    if cross_d1d2.abs() < prec {
        if cross_d1d3.abs() < prec {
            return (IntFlag::Same, XY::new(0.0, 0.0), [0.0, 0.0]);
        }
        return (IntFlag::NoIntersection, XY::new(0.0, 0.0), [0.0, 0.0]);
    }

    let p0 = cross_d1d3 / cross_d1d2;
    let int_pnt = start1.added(vec1.multiplied(p0));
    let cross_d2d3 = vec_o1o2.crossed(vec1);
    let p1 = cross_d2d3 / cross_d1d2;

    (IntFlag::Cross, int_pnt, [p0, p1])
}

/// `BRepMesh_GeomTool::classifyPoint`.
fn classify_point(point1: &XY, point2: &XY, check: &XY) -> i32 {
    let p1 = point2.subtracted(*point1);
    let p2 = check.subtracted(*point1);

    let prec = precision::p_confusion();
    let sq_prec = prec * prec;
    let mut dist = p1.crossed(p2).abs();
    if dist > prec {
        dist = (dist * dist) / p1.square_modulus();
        if dist > sq_prec {
            return 0;
        }
    }

    let mult = p1.multiplied_xy(p2);
    if mult.x() < 0.0 || mult.y() < 0.0 {
        return 0;
    }

    if p1.square_modulus() < p2.square_modulus() {
        return 0;
    }

    if check.is_equal(point1, prec) || check.is_equal(point2, prec) {
        return -1;
    }

    1
}

/// `BRepMesh_GeomTool::IntSegSeg`.
pub fn int_seg_seg(
    start1: &XY,
    end1: &XY,
    start2: &XY,
    end2: &XY,
    consider_end_point_touch: bool,
    consider_point_on_segment: bool,
) -> (IntFlag, Pnt2d) {
    let h = [
        classify_point(start1, end1, start2),
        classify_point(start1, end1, end2),
        classify_point(start2, end2, start1),
        classify_point(start2, end2, end1),
    ];
    let pos_hash = h[0] + h[1] + h[2] + h[3];

    if h[0] < 0 || h[1] < 0 {
        if pos_hash == -1 {
            return (IntFlag::Glued, Pnt2d::new(0.0, 0.0));
        }
        if consider_end_point_touch {
            return (IntFlag::EndPointTouch, Pnt2d::new(0.0, 0.0));
        }
        return (IntFlag::NoIntersection, Pnt2d::new(0.0, 0.0));
    }

    if pos_hash == 1 {
        if consider_point_on_segment {
            let p = if h[0] == 1 {
                *start1
            } else if h[1] == 1 {
                *end1
            } else if h[2] == 1 {
                *start2
            } else {
                *end2
            };
            return (IntFlag::PointOnSegment, Pnt2d::from_xy(p));
        }
        return (IntFlag::NoIntersection, Pnt2d::new(0.0, 0.0));
    } else if pos_hash == 2 {
        return (IntFlag::Glued, Pnt2d::new(0.0, 0.0));
    }

    let (int_flag, int_xy, param) = int_lin_lin(start1, end1, start2, end2);
    if int_flag == IntFlag::NoIntersection {
        return (IntFlag::NoIntersection, Pnt2d::from_xy(int_xy));
    }

    if int_flag == IntFlag::Same {
        if pos_hash < -2 {
            return (IntFlag::Same, Pnt2d::from_xy(int_xy));
        } else if pos_hash == -1 {
            return (IntFlag::Glued, Pnt2d::from_xy(int_xy));
        }
        return (IntFlag::NoIntersection, Pnt2d::from_xy(int_xy));
    }

    let prec = precision::p_confusion();
    let end_prec = 1.0 - prec;
    for p in param {
        if p < prec || p > end_prec {
            return (IntFlag::NoIntersection, Pnt2d::from_xy(int_xy));
        }
    }

    (IntFlag::Cross, Pnt2d::from_xy(int_xy))
}

fn compute_err_factors(deflection: f64, face: &BRepAdaptorSurface) -> (f64, f64) {
    let mut err_u = deflection * 10.0;
    let mut err_v = deflection * 10.0;
    let gs = face.surface();

    match face.get_type() {
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus => {}
        SurfaceType::SurfaceOfExtrusion | SurfaceType::SurfaceOfRevolution => {
            if let Ok(curve) = gs.basis_curve() {
                if curve.get_type() == CurveType::BSplineCurve {
                    let deg = curve.degree().unwrap_or(0);
                    let nknots = curve.nb_knots().unwrap_or(1);
                    if deg > 2 {
                        err_v /= (deg * nknots) as f64;
                    }
                }
            }
        }
        SurfaceType::BezierSurface => {
            let ud = gs.u_degree().unwrap_or(0);
            let vd = gs.v_degree().unwrap_or(0);
            if ud > 2 {
                err_u /= ud as f64;
            }
            if vd > 2 {
                err_v /= vd as f64;
            }
        }
        SurfaceType::BSplineSurface => {
            let ud = gs.u_degree().unwrap_or(0);
            let vd = gs.v_degree().unwrap_or(0);
            let nuk = gs.nb_u_knots().unwrap_or(1);
            let nvk = gs.nb_v_knots().unwrap_or(1);
            if ud > 2 {
                err_u /= (ud * nuk) as f64;
            }
            if vd > 2 {
                err_v /= (vd * nvk) as f64;
            }
        }
        _ => {
            err_u = 1.0;
            err_v = 1.0;
        }
    }

    (err_u, err_v)
}

fn adjust_cells_counts(
    face: &BRepAdaptorSurface,
    nb_vertices: usize,
    cells_u: &mut i32,
    cells_v: &mut i32,
) {
    let stype = face.get_type();
    if stype == SurfaceType::OtherSurface {
        *cells_u = -1;
        *cells_v = -1;
        return;
    }

    let sq_nb_vert = nb_vertices as f64;
    let c = |n: f64| 2.0_f64.powf(n.log10()).ceil() as i32;
    let gs = face.surface();

    if stype == SurfaceType::Plane {
        let v = c(sq_nb_vert);
        *cells_u = v;
        *cells_v = v;
    } else if stype == SurfaceType::Cylinder || stype == SurfaceType::Cone {
        *cells_v = c(sq_nb_vert);
    } else if stype == SurfaceType::SurfaceOfExtrusion || stype == SurfaceType::SurfaceOfRevolution {
        if let Ok(curve) = gs.basis_curve() {
            let ct = curve.get_type();
            if ct == CurveType::Line
                || (ct == CurveType::BSplineCurve && curve.degree().unwrap_or(2) < 2)
            {
                if stype == SurfaceType::SurfaceOfExtrusion {
                    *cells_u = c(sq_nb_vert);
                } else {
                    *cells_v = c(sq_nb_vert);
                }
            }
        }
        if stype == SurfaceType::SurfaceOfExtrusion {
            *cells_v = c(sq_nb_vert);
        }
    } else if stype == SurfaceType::BezierSurface || stype == SurfaceType::BSplineSurface {
        if gs.u_degree().unwrap_or(2) < 2 {
            *cells_u = c(sq_nb_vert);
        }
        if gs.v_degree().unwrap_or(2) < 2 {
            *cells_v = c(sq_nb_vert);
        }
    }

    *cells_u = (*cells_u).max(2);
    *cells_v = (*cells_v).max(2);
}

/// `BRepMesh_GeomTool::CellsCount`.
pub fn cells_count(
    surface: &BRepAdaptorSurface,
    vertices_nb: usize,
    deflection: f64,
    range_u: (f64, f64),
    range_v: (f64, f64),
    delta: (f64, f64),
) -> (i32, i32) {
    let stype = surface.get_type();
    let (err_u, err_v) = compute_err_factors(deflection, surface);

    let (mut cu, mut cv) = if stype == SurfaceType::Torus {
        (
            2.0_f64.powf(((range_u.1 - range_u.0) / delta.0).log10()).ceil() as i32,
            2.0_f64.powf(((range_v.1 - range_v.0) / delta.1).log10()).ceil() as i32,
        )
    } else if stype == SurfaceType::Cylinder {
        (
            2.0_f64
                .powf(((range_u.1 - range_u.0) / delta.0 / (range_v.1 - range_v.0)).log10())
                .ceil() as i32,
            2.0_f64.powf(((range_v.1 - range_v.0) / err_v).log10()).ceil() as i32,
        )
    } else {
        (
            2.0_f64
                .powf(((range_u.1 - range_u.0) / delta.0 / err_u).log10())
                .ceil() as i32,
            2.0_f64
                .powf(((range_v.1 - range_v.0) / delta.1 / err_v).log10())
                .ceil() as i32,
        )
    };

    adjust_cells_counts(surface, vertices_nb, &mut cu, &mut cv);
    (cu, cv)
}
