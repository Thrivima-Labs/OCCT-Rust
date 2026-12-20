// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Private helper porting the circular-section subset of OCCT 8.0.2
//! `ModelingAlgorithms/TKGeomAlgo/GeomFill/{GeomFill.cxx, GeomFill_PolynomialConvertor.cxx,
//! GeomFill_QuasiAngularConvertor.cxx}` used by `BlendFunc`.
//!
//! Recorded as a follow-up in `docs/occt-blend.md` to expose from `occt-geomfill`.

use std::f64::consts::PI;
use std::sync::OnceLock;

use occt_approx2::plib_hermit_jacobi::hermite_coefficients;
use occt_convert::comp_polynomial::CompPolynomialToPoles;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_convert::ParameterisationType;
use occt_geom::{Circle, Curve, TrimmedCurve};
use occt_gp::{Ax2, Mat, Pnt, Vec3, XYZ};
use occt_math::{Matrix, Vector};

const NULL_ANGLE: f64 = 1.0e-6;

/// `GeomFill::GetShape(MaxAng, NbPoles, NbKnots, Degree, TConv)`.
#[allow(dead_code)]
pub(crate) fn get_shape(
    max_ang: f64,
    t_conv: &mut ParameterisationType,
) -> (i32, i32, i32) {
    match *t_conv {
        ParameterisationType::QuasiAngular => (7, 2, 6),
        ParameterisationType::Polynomial => (8, 2, 7),
        _ => {
            let nb_span = ((3.0 * max_ang.abs() / 2.0 / PI).ceil()) as i32;
            let nb_poles = 2 * nb_span + 1;
            let nb_knots = nb_span + 1;
            let degree = 2;
            if nb_span == 1 {
                *t_conv = ParameterisationType::TgtThetaOver2_1;
            } else if nb_span == 2 {
                *t_conv = ParameterisationType::TgtThetaOver2_2;
            } else if nb_span == 3 {
                *t_conv = ParameterisationType::TgtThetaOver2_3;
            }
            (nb_poles, nb_knots, degree)
        }
    }
}

/// `GeomFill::Knots(TConv, TKnots)`.
pub(crate) fn knots(t_conv: ParameterisationType, t_knots: &mut [f64]) {
    if t_conv != ParameterisationType::QuasiAngular && t_conv != ParameterisationType::Polynomial {
        let mut val = 0.0;
        for k in t_knots.iter_mut() {
            *k = val;
            val += 1.0;
        }
    } else {
        t_knots[0] = 0.0;
        t_knots[1] = 1.0;
    }
}

/// `GeomFill::Mults(TConv, TMults)`.
pub(crate) fn mults(t_conv: ParameterisationType, t_mults: &mut [i32]) {
    match t_conv {
        ParameterisationType::QuasiAngular => {
            t_mults[0] = 7;
            t_mults[1] = 7;
        }
        ParameterisationType::Polynomial => {
            t_mults[0] = 8;
            t_mults[1] = 8;
        }
        _ => {
            let n = t_mults.len();
            t_mults[0] = 3;
            for m in t_mults.iter_mut().take(n - 1).skip(1) {
                *m = 2;
            }
            t_mults[n - 1] = 3;
        }
    }
}

/// `GeomFill::GetTolerance(TConv, AngleMin, Radius, AngularTol, SpatialTol)`.
pub(crate) fn get_tolerance(
    t_conv: ParameterisationType,
    angle_min: f64,
    radius: f64,
    angular_tol: f64,
    spatial_tol: f64,
) -> f64 {
    let pop_ax2 = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), occt_gp::gp::DZ);
    let c = occt_gp::Circ::new(pop_ax2, radius).unwrap();
    let pop_circle = Curve::Circle(Circle::from_circ(&c));
    let sect = Curve::Trimmed(
        TrimmedCurve::new(std::sync::Arc::new(pop_circle), 0.0, angle_min.max(0.02), true, true).unwrap(),
    );
    let c_to_bspl = curve_to_bspline_curve(&sect, t_conv).unwrap();
    let p1 = c_to_bspl.pole(1).unwrap();
    let p2 = c_to_bspl.pole(2).unwrap();
    let dist = p1.distance(&p2) + spatial_tol;
    dist * angular_tol / 2.0
}

fn poly_bh_matrix() -> &'static Matrix {
    static BH: OnceLock<Matrix> = OnceLock::new();
    BH.get_or_init(|| {
        const ORDRE: usize = 8;
        let mut coeffs = vec![0.0; ORDRE * ORDRE];
        for ii in 0..ORDRE {
            coeffs[ii + ii * ORDRE] = 1.0;
        }
        let inter = [-1.0, 1.0];
        let true_inter = [-1.0, 1.0];
        let conv = CompPolynomialToPoles::single(
            ORDRE as i32,
            (ORDRE - 1) as i32,
            (ORDRE - 1) as i32,
            &coeffs,
            inter,
            &true_inter,
        )
        .unwrap();
        let poles = &conv.poles;
        let mut b = Matrix::new(1, ORDRE as i32, 1, ORDRE as i32);
        for jj in 1..=(ORDRE as i32) {
            for ii in 1..=(ORDRE as i32) {
                let mut term = poles[(ii as usize - 1) * ORDRE + (jj as usize - 1)];
                if (term - 1.0).abs() < 1.0e-9 {
                    term = 1.0;
                }
                if (term + 1.0).abs() < 1.0e-9 {
                    term = -1.0;
                }
                *b.value_mut(ii, jj) = term;
            }
        }
        let mut h = hermite_coefficients(-1.0, 1.0, (ORDRE / 2 - 1) as i32, (ORDRE / 2 - 1) as i32)
            .unwrap()
            .unwrap();
        let _ = h.transpose();
        let mut out = Matrix::new(1, ORDRE as i32, 1, ORDRE as i32);
        out.set_mul(&b, &h);
        out
    })
}

fn quasi_b_matrix() -> &'static Matrix {
    static B: OnceLock<Matrix> = OnceLock::new();
    B.get_or_init(|| {
        const ORDRE: usize = 7;
        let mut coeffs = vec![0.0; ORDRE * ORDRE];
        for ii in 0..ORDRE {
            coeffs[ii + ii * ORDRE] = 1.0;
        }
        let inter = [-1.0, 1.0];
        let true_inter = [-1.0, 1.0];
        let conv = CompPolynomialToPoles::single(
            ORDRE as i32,
            (ORDRE - 1) as i32,
            (ORDRE - 1) as i32,
            &coeffs,
            inter,
            &true_inter,
        )
        .unwrap();
        let poles = &conv.poles;
        let mut b = Matrix::new(1, ORDRE as i32, 1, ORDRE as i32);
        for jj in 1..=(ORDRE as i32) {
            for ii in 1..=(ORDRE as i32) {
                let mut term = poles[(ii as usize - 1) * ORDRE + (jj as usize - 1)];
                if (term - 1.0).abs() < 1.0e-9 {
                    term = 1.0;
                }
                if (term + 1.0).abs() < 1.0e-9 {
                    term = -1.0;
                }
                *b.value_mut(ii, jj) = term;
            }
        }
        b
    })
}

#[inline]
fn mat_mul_vec(m: &Matrix, v: &Vector) -> Vector {
    let nr = m.row_number();
    let nc = m.col_number();
    let mut out = Vector::new(1, nr);
    for i in 1..=nr {
        let mut s = 0.0;
        for j in 1..=nc {
            s += m.value(i, j) * v.value(j);
        }
        *out.value_mut(i) = s;
    }
    out
}

#[inline]
fn mat_from_cols2(v1: Vec3, v2: Vec3) -> Mat {
    Mat::new(
        v1.x(), v2.x(), 0.0,
        v1.y(), v2.y(), 0.0,
        v1.z(), v2.z(), 0.0,
    )
}

#[inline]
fn xyz_mul_mat(x: XYZ, m: &Mat) -> XYZ {
    x.multiplied_mat(m)
}

#[inline]
fn mat_mul_xyz(m: &Mat, x: XYZ) -> XYZ {
    // OCCT: M * P (column vector)
    XYZ::new(
        m.value(1, 1).unwrap() * x.x()
            + m.value(1, 2).unwrap() * x.y()
            + m.value(1, 3).unwrap() * x.z(),
        m.value(2, 1).unwrap() * x.x()
            + m.value(2, 2).unwrap() * x.y()
            + m.value(2, 3).unwrap() * x.z(),
        m.value(3, 1).unwrap() * x.x()
            + m.value(3, 2).unwrap() * x.y()
            + m.value(3, 3).unwrap() * x.z(),
    )
}

#[inline]
fn linform_xyz(a1: f64, v1: XYZ, a2: f64, v2: XYZ, v3: XYZ) -> XYZ {
    XYZ::new(
        a1 * v1.x() + a2 * v2.x() + v3.x(),
        a1 * v1.y() + a2 * v2.y() + v3.y(),
        a1 * v1.z() + a2 * v2.z() + v3.z(),
    )
}

#[inline]
fn linform_xyz_3(a1: f64, v1: XYZ, a2: f64, v2: XYZ, a3: f64, v3: XYZ, v4: XYZ) -> XYZ {
    XYZ::new(
        a1 * v1.x() + a2 * v2.x() + a3 * v3.x() + v4.x(),
        a1 * v1.y() + a2 * v2.y() + a3 * v3.y() + v4.y(),
        a1 * v1.z() + a2 * v2.z() + a3 * v3.z() + v4.z(),
    )
}

fn poly_section_d0(
    first_pnt: &Pnt,
    center: &Pnt,
    dir: &Vec3,
    angle: f64,
    poles: &mut [Pnt],
) {
    let bh = poly_bh_matrix();
    let cos_b = angle.cos();
    let sin_b = angle.sin();
    let v1 = Vec3::from_points(center, first_pnt);
    let v2 = dir.crossed(&v1);
    let beta = angle / 2.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;
    let m = mat_from_cols2(v1, v2);

    let mut vx = Vector::new(1, 8);
    let mut vy = Vector::new(1, 8);
    *vx.value_mut(1) = 1.0;
    *vy.value_mut(1) = 0.0;
    *vx.value_mut(2) = 0.0;
    *vy.value_mut(2) = beta;
    *vx.value_mut(3) = -beta2;
    *vy.value_mut(3) = 0.0;
    *vx.value_mut(4) = 0.0;
    *vy.value_mut(4) = -beta3;
    *vx.value_mut(5) = cos_b;
    *vy.value_mut(5) = sin_b;
    *vx.value_mut(6) = -beta * sin_b;
    *vy.value_mut(6) = beta * cos_b;
    *vx.value_mut(7) = -beta2 * cos_b;
    *vy.value_mut(7) = -beta2 * sin_b;
    *vx.value_mut(8) = beta3 * sin_b;
    *vy.value_mut(8) = -beta3 * cos_b;

    let px = mat_mul_vec(bh, &vx);
    let py = mat_mul_vec(bh, &vy);
    for ii in 1..=8 {
        let mut pnt = XYZ::new(px.value(ii), py.value(ii), 0.0);
        pnt = xyz_mul_mat(pnt, &m);
        pnt = pnt.added(center.xyz());
        poles[(ii - 1) as usize] = Pnt::from_xyz(pnt);
    }
}

#[allow(clippy::too_many_arguments)]
fn poly_section_d1(
    first_pnt: &Pnt,
    d_first_pnt: &Vec3,
    center: &Pnt,
    d_center: &Vec3,
    dir: &Vec3,
    d_dir: &Vec3,
    angle: f64,
    d_angle: f64,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
) {
    let bh = poly_bh_matrix();
    let cos_b = angle.cos();
    let sin_b = angle.sin();
    let v1 = Vec3::from_points(center, first_pnt);
    let v2 = dir.crossed(&v1);
    let beta = angle / 2.0;
    let bprim = d_angle / 2.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;

    let m = mat_from_cols2(v1, v2);
    let v1_prim = d_first_pnt.subtracted(d_center);
    let v2_prim = d_dir.crossed(&v1).added(&dir.crossed(&v1_prim));
    let m_prim = mat_from_cols2(v1_prim, v2_prim);

    let mut vx = Vector::new(1, 8);
    let mut vy = Vector::new(1, 8);
    let mut dvx = Vector::new(1, 8);
    let mut dvy = Vector::new(1, 8);
    *vx.value_mut(1) = 1.0; *vy.value_mut(1) = 0.0;
    *vx.value_mut(2) = 0.0; *vy.value_mut(2) = beta;
    *vx.value_mut(3) = -beta2; *vy.value_mut(3) = 0.0;
    *vx.value_mut(4) = 0.0; *vy.value_mut(4) = -beta3;
    *vx.value_mut(5) = cos_b; *vy.value_mut(5) = sin_b;
    *vx.value_mut(6) = -beta * sin_b; *vy.value_mut(6) = beta * cos_b;
    *vx.value_mut(7) = -beta2 * cos_b; *vy.value_mut(7) = -beta2 * sin_b;
    *vx.value_mut(8) = beta3 * sin_b; *vy.value_mut(8) = -beta3 * cos_b;

    let b_bprim = bprim * beta;
    let b2_bprim = bprim * beta2;
    *dvx.value_mut(1) = 0.0; *dvy.value_mut(1) = 0.0;
    *dvx.value_mut(2) = 0.0; *dvy.value_mut(2) = bprim;
    *dvx.value_mut(3) = -2.0 * b_bprim; *dvy.value_mut(3) = 0.0;
    *dvx.value_mut(4) = 0.0; *dvy.value_mut(4) = -3.0 * b2_bprim;
    *dvx.value_mut(5) = -2.0 * bprim * sin_b; *dvy.value_mut(5) = 2.0 * bprim * cos_b;
    *dvx.value_mut(6) = -bprim * sin_b - 2.0 * b_bprim * cos_b;
    *dvy.value_mut(6) = bprim * cos_b - 2.0 * b_bprim * sin_b;
    *dvx.value_mut(7) = 2.0 * b_bprim * (-cos_b + beta * sin_b);
    *dvy.value_mut(7) = -2.0 * b_bprim * (sin_b + beta * cos_b);
    *dvx.value_mut(8) = b2_bprim * (3.0 * sin_b + 2.0 * beta * cos_b);
    *dvy.value_mut(8) = b2_bprim * (2.0 * beta * sin_b - 3.0 * cos_b);

    let px = mat_mul_vec(bh, &vx);
    let py = mat_mul_vec(bh, &vy);
    let dpx = mat_mul_vec(bh, &dvx);
    let dpy = mat_mul_vec(bh, &dvy);

    for ii in 1..=8 {
        let p = XYZ::new(px.value(ii), py.value(ii), 0.0);
        poles[(ii - 1) as usize] = Pnt::from_xyz(mat_mul_xyz(&m, p).added(center.xyz()));
        let p = xyz_mul_mat(p, &m_prim);
        let dp = xyz_mul_mat(XYZ::new(dpx.value(ii), dpy.value(ii), 0.0), &m);
        d_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz(1.0, p, 1.0, dp, d_center.xyz()));
    }
}

#[allow(clippy::too_many_arguments)]
fn poly_section_d2(
    first_pnt: &Pnt,
    d_first_pnt: &Vec3,
    d2_first_pnt: &Vec3,
    center: &Pnt,
    d_center: &Vec3,
    d2_center: &Vec3,
    dir: &Vec3,
    d_dir: &Vec3,
    d2_dir: &Vec3,
    angle: f64,
    d_angle: f64,
    d2_angle: f64,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
    d2_poles: &mut [Vec3],
) {
    let bh = poly_bh_matrix();
    let cos_b = angle.cos();
    let sin_b = angle.sin();
    let v1 = Vec3::from_points(center, first_pnt);
    let v2 = dir.crossed(&v1);
    let beta = angle / 2.0;
    let bprim = d_angle / 2.0;
    let bsecn = d2_angle / 2.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;
    let bprim2 = bprim * bprim;

    let m = mat_from_cols2(v1, v2);
    let v1_prim = d_first_pnt.subtracted(d_center);
    let v2_prim = d_dir.crossed(&v1).added(&dir.crossed(&v1_prim));
    let m_prim = mat_from_cols2(v1_prim, v2_prim);
    let v1_secn = d2_first_pnt.subtracted(d2_center);
    let mut v2_secn = d_dir.crossed(&v1_prim);
    v2_secn.multiply(2.0);
    v2_secn = v2_secn.added(&d2_dir.crossed(&v1).added(&dir.crossed(&v1_secn)));
    let m_secn = mat_from_cols2(v1_secn, v2_secn);

    let mut vx = Vector::new(1, 8);
    let mut vy = Vector::new(1, 8);
    let mut dvx = Vector::new(1, 8);
    let mut dvy = Vector::new(1, 8);
    let mut d2vx = Vector::new(1, 8);
    let mut d2vy = Vector::new(1, 8);

    *vx.value_mut(1) = 1.0; *vy.value_mut(1) = 0.0;
    *vx.value_mut(2) = 0.0; *vy.value_mut(2) = beta;
    *vx.value_mut(3) = -beta2; *vy.value_mut(3) = 0.0;
    *vx.value_mut(4) = 0.0; *vy.value_mut(4) = -beta3;
    *vx.value_mut(5) = cos_b; *vy.value_mut(5) = sin_b;
    *vx.value_mut(6) = -beta * sin_b; *vy.value_mut(6) = beta * cos_b;
    *vx.value_mut(7) = -beta2 * cos_b; *vy.value_mut(7) = -beta2 * sin_b;
    *vx.value_mut(8) = beta3 * sin_b; *vy.value_mut(8) = -beta3 * cos_b;

    let b_bprim = bprim * beta;
    let b2_bprim = bprim * beta2;
    let b_bsecn = bsecn * beta;
    *dvx.value_mut(1) = 0.0; *dvy.value_mut(1) = 0.0;
    *dvx.value_mut(2) = 0.0; *dvy.value_mut(2) = bprim;
    *dvx.value_mut(3) = -2.0 * b_bprim; *dvy.value_mut(3) = 0.0;
    *dvx.value_mut(4) = 0.0; *dvy.value_mut(4) = -3.0 * b2_bprim;
    *dvx.value_mut(5) = -2.0 * bprim * sin_b; *dvy.value_mut(5) = 2.0 * bprim * cos_b;
    *dvx.value_mut(6) = -bprim * sin_b - 2.0 * b_bprim * cos_b;
    *dvy.value_mut(6) = bprim * cos_b - 2.0 * b_bprim * sin_b;
    *dvx.value_mut(7) = 2.0 * b_bprim * (-cos_b + beta * sin_b);
    *dvy.value_mut(7) = -2.0 * b_bprim * (sin_b + beta * cos_b);
    *dvx.value_mut(8) = b2_bprim * (3.0 * sin_b + 2.0 * beta * cos_b);
    *dvy.value_mut(8) = b2_bprim * (2.0 * beta * sin_b - 3.0 * cos_b);

    *d2vx.value_mut(1) = 0.0; *d2vy.value_mut(1) = 0.0;
    *d2vx.value_mut(2) = 0.0; *d2vy.value_mut(2) = bsecn;
    *d2vx.value_mut(3) = -2.0 * (bprim2 + b_bsecn); *d2vy.value_mut(3) = 0.0;
    *d2vx.value_mut(4) = 0.0; *d2vy.value_mut(4) = -3.0 * beta * (2.0 * bprim2 + b_bsecn);
    *d2vx.value_mut(5) = -2.0 * (bsecn * sin_b + 2.0 * bprim2 * cos_b);
    *d2vy.value_mut(5) = 2.0 * (bsecn * cos_b - 2.0 * bprim2 * sin_b);
    *d2vx.value_mut(6) = (4.0 * beta * bprim2 - bsecn) * sin_b - 2.0 * (2.0 * bprim2 + b_bsecn) * cos_b;
    *d2vy.value_mut(6) = (bsecn - 4.0 * beta * bprim2) * cos_b - 2.0 * (b_bsecn + 2.0 * bprim2) * sin_b;
    let aux = 2.0 * (bprim2 + b_bsecn);
    *d2vx.value_mut(7) = aux * (-cos_b + beta * sin_b) + 2.0 * beta * bprim2 * (2.0 * beta * cos_b + 3.0 * sin_b);
    *d2vy.value_mut(7) = -aux * (sin_b + beta * cos_b) - 2.0 * beta * bprim2 * (3.0 * cos_b - 2.0 * beta * sin_b);
    let aux = beta * (2.0 * bprim2 + b_bsecn);
    *d2vx.value_mut(8) = aux * (3.0 * sin_b + 2.0 * beta * cos_b) + 4.0 * beta2 * bprim2 * (2.0 * cos_b - beta * sin_b);
    *d2vy.value_mut(8) = aux * (2.0 * beta * sin_b - 3.0 * cos_b) + 4.0 * beta2 * bprim2 * (2.0 * sin_b + beta * cos_b);

    let px = mat_mul_vec(bh, &vx);
    let py = mat_mul_vec(bh, &vy);
    let dpx = mat_mul_vec(bh, &dvx);
    let dpy = mat_mul_vec(bh, &dvy);
    let d2px = mat_mul_vec(bh, &d2vx);
    let d2py = mat_mul_vec(bh, &d2vy);

    for ii in 1..=8 {
        let p = XYZ::new(px.value(ii), py.value(ii), 0.0);
        let dp = XYZ::new(dpx.value(ii), dpy.value(ii), 0.0);
        let d2p = XYZ::new(d2px.value(ii), d2py.value(ii), 0.0);
        poles[(ii - 1) as usize] = Pnt::from_xyz(mat_mul_xyz(&m, p).added(center.xyz()));
        d_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz(
            1.0,
            mat_mul_xyz(&m_prim, p),
            1.0,
            mat_mul_xyz(&m, dp),
            d_center.xyz(),
        ));
        let p = xyz_mul_mat(p, &m_secn);
        let dp = xyz_mul_mat(dp, &m_prim);
        let d2p = xyz_mul_mat(d2p, &m);
        d2_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz_3(1.0, p, 2.0, dp, 1.0, d2p, d2_center.xyz()));
    }
}

fn quasi_section_d0(
    first_pnt: &Pnt,
    center: &Pnt,
    dir: &Vec3,
    angle: f64,
    poles: &mut [Pnt],
    weights: &mut [f64],
) {
    let bmat = quasi_b_matrix();
    let mut v1 = Vec3::from_points(center, first_pnt);
    let mut rot = Mat::default();
    let _ = rot.set_rotation(dir.xyz(), angle / 2.0);
    v1 = Vec3::from_xyz(xyz_mul_mat(v1.xyz(), &rot));
    let v2 = dir.crossed(&v1);
    let m = mat_from_cols2(v1, v2);

    let beta = angle / 4.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;
    let beta4 = beta2 * beta2;
    let beta5 = beta3 * beta2;
    let beta6 = beta3 * beta3;

    let b = if (PI / 2.0 - beta) > NULL_ANGLE {
        if beta.abs() < NULL_ANGLE {
            let cf = 2.0 / (3.0 * 5.0 * 7.0);
            -(0.2 + cf * beta2) / (1.0 + 0.2 * beta2)
        } else {
            let tan_b = beta.tan();
            -1.0 / beta2 + beta / (3.0 * (tan_b - beta))
        }
    } else {
        -1.0 / beta2
    };
    let c = 1.0 / 3.0 + b;
    let b2 = b * b;
    let c2 = c * c;

    let mut vx = Vector::new(1, 7);
    let mut vy = Vector::new(1, 7);
    let mut vw = Vector::new(1, 7);
    *vx.value_mut(1) = 1.0;
    *vx.value_mut(3) = beta2 * (2.0 * b - 1.0);
    *vx.value_mut(5) = beta4 * (b2 - 2.0 * c);
    *vx.value_mut(7) = -beta6 * c2;

    *vy.value_mut(2) = 2.0 * beta;
    *vy.value_mut(4) = beta3 * 2.0 * (c + b);
    *vy.value_mut(6) = 2.0 * beta5 * b * c;

    *vw.value_mut(1) = 1.0;
    *vw.value_mut(3) = beta2 * (1.0 + 2.0 * b);
    *vw.value_mut(5) = beta4 * (2.0 * c + b2);
    *vw.value_mut(7) = beta6 * c2;

    let px = mat_mul_vec(bmat, &vx);
    let py = mat_mul_vec(bmat, &vy);
    let w = mat_mul_vec(bmat, &vw);

    for ii in 1..=7 {
        let wi = w.value(ii);
        let mut pnt = XYZ::new(px.value(ii) / wi, py.value(ii) / wi, 0.0);
        pnt = xyz_mul_mat(pnt, &m);
        pnt = pnt.added(center.xyz());
        poles[(ii - 1) as usize] = Pnt::from_xyz(pnt);
        weights[(ii - 1) as usize] = wi;
    }
}

#[allow(clippy::too_many_arguments)]
fn quasi_section_d1(
    first_pnt: &Pnt,
    d_first_pnt: &Vec3,
    center: &Pnt,
    d_center: &Vec3,
    dir: &Vec3,
    d_dir: &Vec3,
    angle: f64,
    d_angle: f64,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
    weights: &mut [f64],
    d_weights: &mut [f64],
) {
    let bmat = quasi_b_matrix();
    let mut v1 = Vec3::from_points(center, first_pnt);
    let mut rot = Mat::default();
    let _ = rot.set_rotation(dir.xyz(), angle / 2.0);
    let sina = (angle / 2.0).sin();
    let cosa = (angle / 2.0).cos();
    let mut d = Mat::default();
    d.set_cross(dir.xyz());
    let mut d_prim = Mat::default();
    d_prim.set_cross(d_dir.xyz());

    let mut rot_prim = d.powered(2).multiplied_scalar(sina);
    rot_prim.add_mat(&d.multiplied_scalar(cosa));
    rot_prim.multiply_scalar(d_angle / 2.0);
    rot_prim.add_mat(&d_prim.multiplied_scalar(sina));
    rot_prim.add_mat(&d_prim.multiplied(&d).added(&d.multiplied(&d_prim)).multiplied_scalar(1.0 - cosa));

    let aux = xyz_mul_mat(d_first_pnt.subtracted(d_center).xyz(), &rot)
        .added(xyz_mul_mat(v1.xyz(), &rot_prim));
    let v1_prim = Vec3::from_xyz(aux);
    v1 = Vec3::from_xyz(xyz_mul_mat(v1.xyz(), &rot));
    let v2 = dir.crossed(&v1);
    let m = mat_from_cols2(v1, v2);
    let v2_prim = d_dir.crossed(&v1).added(&dir.crossed(&v1_prim));
    let m_prim = mat_from_cols2(v1_prim, v2_prim);

    let beta = angle / 4.0;
    let betaprim = d_angle / 4.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;
    let beta4 = beta2 * beta2;
    let beta5 = beta3 * beta2;
    let beta6 = beta3 * beta3;

    let (b, bpr) = if beta.abs() < NULL_ANGLE {
        let cf = 2.0 / (3.0 * 5.0 * 7.0);
        let num = 0.2 + cf * beta2;
        let denom = 1.0 + 0.2 * beta2;
        (
            -num / denom,
            -2.0 * beta * betaprim * (cf * denom - 0.2 * num) / (denom * denom),
        )
    } else {
        let mut b = -1.0 / beta2;
        let mut bpr = (2.0 * betaprim) / beta3;
        if (PI / 2.0 - beta) > NULL_ANGLE {
            let tan_b = beta.tan();
            let dtan_b = betaprim * (1.0 + tan_b * tan_b);
            let b2 = tan_b - beta;
            b += beta / (3.0 * b2);
            bpr += (betaprim * tan_b - beta * dtan_b) / (3.0 * b2 * b2);
        }
        (b, bpr)
    };

    let c = 1.0 / 3.0 + b;
    let b2 = b * b;
    let c2 = c * c;

    let mut vx = Vector::new(1, 7);
    let mut vy = Vector::new(1, 7);
    let mut vw = Vector::new(1, 7);
    let mut dvx = Vector::new(1, 7);
    let mut dvy = Vector::new(1, 7);
    let mut dvw = Vector::new(1, 7);

    *vx.value_mut(1) = 1.0;
    *vx.value_mut(3) = beta2 * (2.0 * b - 1.0);
    *vx.value_mut(5) = beta4 * (b2 - 2.0 * c);
    *vx.value_mut(7) = -beta6 * c2;
    *dvx.value_mut(3) = 2.0 * (beta * betaprim * (2.0 * b - 1.0) + bpr * beta2);
    *dvx.value_mut(5) = 4.0 * beta3 * betaprim * (b2 - 2.0 * c) + 2.0 * beta4 * bpr * (b - 1.0);
    *dvx.value_mut(7) = -6.0 * beta5 * betaprim * c2 - 2.0 * beta6 * bpr * c;

    *vy.value_mut(2) = 2.0 * beta;
    *vy.value_mut(4) = beta3 * 2.0 * (c + b);
    *vy.value_mut(6) = 2.0 * beta5 * b * c;
    *dvy.value_mut(2) = 2.0 * betaprim;
    *dvy.value_mut(4) = 6.0 * beta2 * betaprim * (b + c) + 4.0 * beta3 * bpr;
    *dvy.value_mut(6) = 10.0 * beta4 * betaprim * b * c + 2.0 * beta5 * bpr * (b + c);

    *vw.value_mut(1) = 1.0;
    *vw.value_mut(3) = beta2 * (1.0 + 2.0 * b);
    *vw.value_mut(5) = beta4 * (2.0 * c + b2);
    *vw.value_mut(7) = beta6 * c2;
    *dvw.value_mut(3) = 2.0 * beta * (betaprim * (1.0 + 2.0 * b) + beta * bpr);
    *dvw.value_mut(5) = 2.0 * beta3 * (2.0 * betaprim * (2.0 * c + b2) + beta * bpr * (b + 1.0));
    *dvw.value_mut(7) = 2.0 * beta5 * c * (3.0 * betaprim * c + beta * bpr);

    let px = mat_mul_vec(bmat, &vx);
    let py = mat_mul_vec(bmat, &vy);
    let w = mat_mul_vec(bmat, &vw);
    let dpx = mat_mul_vec(bmat, &dvx);
    let dpy = mat_mul_vec(bmat, &dvy);
    let dw = mat_mul_vec(bmat, &dvw);

    for ii in 1..=7 {
        let wi = w.value(ii);
        let p = XYZ::new(px.value(ii) / wi, py.value(ii) / wi, 0.0);
        let dp = XYZ::new(dpx.value(ii) / wi, dpy.value(ii) / wi, 0.0).subtracted(p.multiplied(dw.value(ii) / wi));
        poles[(ii - 1) as usize] = Pnt::from_xyz(mat_mul_xyz(&m, p).added(center.xyz()));
        let p = xyz_mul_mat(p, &m_prim);
        let dp = xyz_mul_mat(dp, &m);
        d_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz(1.0, p, 1.0, dp, d_center.xyz()));
        weights[(ii - 1) as usize] = wi;
        d_weights[(ii - 1) as usize] = dw.value(ii);
    }
}

#[allow(clippy::too_many_arguments)]
fn quasi_section_d2(
    first_pnt: &Pnt,
    d_first_pnt: &Vec3,
    d2_first_pnt: &Vec3,
    center: &Pnt,
    d_center: &Vec3,
    d2_center: &Vec3,
    dir: &Vec3,
    d_dir: &Vec3,
    d2_dir: &Vec3,
    angle: f64,
    d_angle: f64,
    d2_angle: f64,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
    d2_poles: &mut [Vec3],
    weights: &mut [f64],
    d_weights: &mut [f64],
    d2_weights: &mut [f64],
) {
    let bmat = quasi_b_matrix();
    let mut v1 = Vec3::from_points(center, first_pnt);
    let mut rot = Mat::default();
    let _ = rot.set_rotation(dir.xyz(), angle / 2.0);
    let sina = (angle / 2.0).sin();
    let cosa = (angle / 2.0).cos();
    let mut d = Mat::default();
    d.set_cross(dir.xyz());
    let mut d_prim = Mat::default();
    d_prim.set_cross(d_dir.xyz());
    let mut d_secn = Mat::default();
    d_secn.set_cross(d2_dir.xyz());

    let ddp = d_prim.multiplied(&d).added(&d.multiplied(&d_prim));
    let mut rot_prim = d.powered(2).multiplied_scalar(sina);
    rot_prim.add_mat(&d.multiplied_scalar(cosa));
    rot_prim.multiply_scalar(d_angle / 2.0);
    rot_prim.add_mat(&d_prim.multiplied_scalar(sina));
    rot_prim.add_mat(&ddp.multiplied_scalar(1.0 - cosa));

    let mut rot_secn = d.powered(2).multiplied_scalar(sina);
    rot_secn.add_mat(&d.multiplied_scalar(cosa));
    rot_secn.multiply_scalar(d2_angle / 2.0);
    let mut maux = d.powered(2).multiplied_scalar(cosa);
    maux.subtract(&d.multiplied_scalar(sina));
    maux.multiply_scalar(d_angle / 2.0);
    maux.add_mat(&ddp.multiplied_scalar(2.0 * sina));
    maux.add_mat(&d_prim.multiplied_scalar(2.0 * cosa));
    maux.multiply_scalar(d_angle / 2.0);
    rot_secn.add_mat(&maux);
    let mut maux = d_secn.multiplied(&d).added(&d.multiplied(&d_secn));
    maux.add_mat(&d_prim.powered(2).multiplied_scalar(2.0));
    maux.multiply_scalar(1.0 - cosa);
    maux.add_mat(&d_secn.multiplied_scalar(sina));
    rot_secn.add_mat(&maux);

    let v1_prim_0 = d_first_pnt.subtracted(d_center);
    let aux_secn = xyz_mul_mat(d2_first_pnt.subtracted(d2_center).xyz(), &rot)
        .added(xyz_mul_mat(v1_prim_0.xyz(), &rot_prim).multiplied(2.0))
        .added(xyz_mul_mat(v1.xyz(), &rot_secn));
    let v1_secn = Vec3::from_xyz(aux_secn);
    let v1_prim = Vec3::from_xyz(
        xyz_mul_mat(v1_prim_0.xyz(), &rot).added(xyz_mul_mat(v1.xyz(), &rot_prim)),
    );
    v1 = Vec3::from_xyz(xyz_mul_mat(v1.xyz(), &rot));
    let v2 = dir.crossed(&v1);
    let m = mat_from_cols2(v1, v2);
    let v2_prim = d_dir.crossed(&v1).added(&dir.crossed(&v1_prim));
    let m_prim = mat_from_cols2(v1_prim, v2_prim);
    let mut v2_secn = d_dir.crossed(&v1_prim);
    v2_secn.multiply(2.0);
    v2_secn = v2_secn.added(&d2_dir.crossed(&v1).added(&dir.crossed(&v1_secn)));
    let m_secn = mat_from_cols2(v1_secn, v2_secn);

    let beta = angle / 4.0;
    let betaprim = d_angle / 4.0;
    let betasecn = d2_angle / 4.0;
    let beta2 = beta * beta;
    let beta3 = beta * beta2;
    let beta4 = beta2 * beta2;
    let beta5 = beta3 * beta2;
    let beta6 = beta3 * beta3;
    let betaprim2 = betaprim * betaprim;

    let (b, bpr, bsc) = if beta.abs() < NULL_ANGLE {
        let cf = -2.0 / 21.0;
        let num = 0.2 + cf * beta2;
        let denom = 1.0 + 0.2 * beta2;
        let aux = (cf * denom - 0.2 * num) / (denom * denom);
        (
            -num / denom,
            -2.0 * beta * betaprim * aux,
            2.0 * aux * (betaprim2 + beta * betasecn - 2.0 * beta * betaprim2),
        )
    } else {
        let mut b = -1.0 / beta2;
        let mut bpr = (2.0 * betaprim) / beta3;
        let mut bsc = (2.0 * betasecn - 6.0 * betaprim * (betaprim / beta)) / beta3;
        if (PI / 2.0 - beta) > NULL_ANGLE {
            let tan_b = beta.tan();
            let dtan_b = betaprim * (1.0 + tan_b * tan_b);
            let d2tan_b = betasecn * (1.0 + tan_b * tan_b) + 2.0 * betaprim * tan_b * dtan_b;
            let b2 = tan_b - beta;
            b += beta / (3.0 * b2);
            let aux = betaprim * tan_b - beta * dtan_b;
            bpr += aux / (3.0 * b2 * b2);
            let daux = betasecn * tan_b - beta * d2tan_b;
            bsc += (daux - 2.0 * aux * betaprim * tan_b * tan_b / b2) / (3.0 * b2 * b2);
        }
        (b, bpr, bsc)
    };

    let c = 1.0 / 3.0 + b;
    let b2 = b * b;
    let c2 = c * c;
    let bpr2 = bpr * bpr;

    let mut vx = Vector::new(1, 7);
    let mut vy = Vector::new(1, 7);
    let mut vw = Vector::new(1, 7);
    let mut dvx = Vector::new(1, 7);
    let mut dvy = Vector::new(1, 7);
    let mut dvw = Vector::new(1, 7);
    let mut d2vx = Vector::new(1, 7);
    let mut d2vy = Vector::new(1, 7);
    let mut d2vw = Vector::new(1, 7);

    *vx.value_mut(1) = 1.0;
    *vx.value_mut(3) = beta2 * (2.0 * b - 1.0);
    *vx.value_mut(5) = beta4 * (b2 - 2.0 * c);
    *vx.value_mut(7) = -beta6 * c2;
    *dvx.value_mut(3) = 2.0 * (beta * betaprim * (2.0 * b - 1.0) + bpr * beta2);
    *dvx.value_mut(5) = 4.0 * beta3 * betaprim * (b2 - 2.0 * c) + 2.0 * beta4 * bpr * (b - 1.0);
    *dvx.value_mut(7) = -6.0 * beta5 * betaprim * c2 - 2.0 * beta6 * bpr * c;
    *d2vx.value_mut(3) = 2.0 * ((betaprim2 + beta * betasecn) * (2.0 * b - 1.0) + 8.0 * beta * betaprim * bpr + bsc * beta2);
    *d2vx.value_mut(5) = 4.0 * (b2 - 2.0 * c) * (3.0 * beta2 * betaprim2 + beta3 * betasecn) + 16.0 * beta3 * betaprim * bpr * (b - 1.0) + 2.0 * beta4 * (bsc * (b - 1.0) + bpr2);
    *d2vx.value_mut(7) = -6.0 * c2 * (5.0 * beta4 * betaprim2 + beta5 * betasecn) - 24.0 * beta5 * betaprim * bpr * c - 2.0 * beta6 * (bsc * c + bpr2);

    *vy.value_mut(2) = 2.0 * beta;
    *vy.value_mut(4) = beta3 * 2.0 * (c + b);
    *vy.value_mut(6) = 2.0 * beta5 * b * c;
    *dvy.value_mut(2) = 2.0 * betaprim;
    *dvy.value_mut(4) = 6.0 * beta2 * betaprim * (b + c) + 4.0 * beta3 * bpr;
    *dvy.value_mut(6) = 10.0 * beta4 * betaprim * b * c + 2.0 * beta5 * bpr * (b + c);
    *d2vy.value_mut(2) = 2.0 * betasecn;
    *d2vy.value_mut(4) = 6.0 * (b + c) * (2.0 * beta * betaprim2 + beta2 * betasecn) + 24.0 * beta2 * betaprim * bpr * (b + c) + 4.0 * beta3 * bsc;
    *d2vy.value_mut(6) = 10.0 * b * c * (4.0 * beta3 * betaprim2 + beta4 * betasecn) + 40.0 * beta4 * betaprim * bpr * (b + c) + 2.0 * beta5 * (bsc * (b + c) + 2.0 * bpr2);

    *vw.value_mut(1) = 1.0;
    *vw.value_mut(3) = beta2 * (1.0 + 2.0 * b);
    *vw.value_mut(5) = beta4 * (2.0 * c + b2);
    *vw.value_mut(7) = beta6 * c2;
    *dvw.value_mut(3) = 2.0 * (beta * betaprim * (1.0 + 2.0 * b) + beta2 * bpr);
    *dvw.value_mut(5) = 4.0 * beta3 * betaprim * (2.0 * c + b2) + 2.0 * beta4 * bpr * (b + 1.0);
    *dvw.value_mut(7) = 6.0 * beta5 * betaprim * c2 + 2.0 * beta6 * bpr * c;
    *d2vw.value_mut(3) = 2.0 * ((betaprim2 + beta * betasecn) * (2.0 * b + 1.0) + 8.0 * beta * betaprim * bpr + bsc * beta2);
    // Faithful OCCT quirk: `(b + 11)` instead of `(b + 1)` in GeomFill_QuasiAngularConvertor.cxx.
    *d2vw.value_mut(5) = 4.0 * (b2 + 2.0 * c) * (3.0 * beta2 * betaprim2 + beta3 * betasecn) + 16.0 * beta3 * betaprim * bpr * (b + 11.0) + 2.0 * beta4 * (bsc * (b + 1.0) + bpr2);
    *d2vw.value_mut(7) = 6.0 * c2 * (5.0 * beta4 * betaprim2 + beta5 * betasecn) + 24.0 * beta5 * betaprim * bpr * c + 2.0 * beta6 * (bsc * c + bpr2);

    let px = mat_mul_vec(bmat, &vx);
    let py = mat_mul_vec(bmat, &vy);
    let w = mat_mul_vec(bmat, &vw);
    let dpx = mat_mul_vec(bmat, &dvx);
    let dpy = mat_mul_vec(bmat, &dvy);
    let dw = mat_mul_vec(bmat, &dvw);
    let d2px = mat_mul_vec(bmat, &d2vx);
    let d2py = mat_mul_vec(bmat, &d2vy);
    let d2w = mat_mul_vec(bmat, &d2vw);

    for ii in 1..=7 {
        let wi = w.value(ii);
        let dwi = dw.value(ii);
        let p = XYZ::new(px.value(ii) / wi, py.value(ii) / wi, 0.0);
        let mut dp = XYZ::new(dpx.value(ii) / wi, dpy.value(ii) / wi, 0.0);
        let mut d2p = XYZ::new(d2px.value(ii) / wi, d2py.value(ii) / wi, 0.0);
        d2p = d2p.subtracted(dp.multiplied(2.0 * (dwi / wi)));
        let dw_w = dwi / wi;
        d2p = d2p.added(p.multiplied(2.0 * (dw_w * dw_w) - d2w.value(ii) / wi));
        dp = dp.subtracted(p.multiplied(dwi / wi));

        poles[(ii - 1) as usize] = Pnt::from_xyz(mat_mul_xyz(&m, p).added(center.xyz()));
        d_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz(
            1.0,
            mat_mul_xyz(&m_prim, p),
            1.0,
            mat_mul_xyz(&m, dp),
            d_center.xyz(),
        ));
        let p = xyz_mul_mat(p, &m_secn);
        let dp = xyz_mul_mat(dp, &m_prim);
        let d2p = xyz_mul_mat(d2p, &m);
        d2_poles[(ii - 1) as usize] = Vec3::from_xyz(linform_xyz_3(1.0, p, 2.0, dp, 1.0, d2p, d2_center.xyz()));
        weights[(ii - 1) as usize] = wi;
        d_weights[(ii - 1) as usize] = dwi;
        d2_weights[(ii - 1) as usize] = d2w.value(ii);
    }
}

#[inline]
fn compute_angle(ns1: &Vec3, ns2: &Vec3, nplan: &Vec3) -> (f64, f64, f64) {
    let mut cosa = ns1.dot(ns2);
    let mut sina = nplan.dot(&ns1.crossed(ns2));
    if cosa < -1.0 {
        cosa = -1.0;
        sina = 0.0;
    }
    if cosa > 1.0 {
        cosa = 1.0;
        sina = 0.0;
    }
    let mut angle = cosa.acos();
    if sina < 0.0 {
        if cosa > 0.0 {
            angle = -angle;
        } else {
            angle = 2.0 * PI - angle;
        }
    }
    (cosa, sina, angle)
}

/// `GeomFill::GetCircle` (D0).
#[allow(clippy::too_many_arguments)]
pub(crate) fn get_circle(
    t_conv: ParameterisationType,
    ns1: &Vec3,
    ns2: &Vec3,
    nplan: &Vec3,
    pts1: &Pnt,
    pts2: &Pnt,
    rayon: f64,
    center: &Pnt,
    poles: &mut [Pnt],
    weights: &mut [f64],
) {
    let (_cosa, _sina, angle) = compute_angle(ns1, ns2, nplan);
    match t_conv {
        ParameterisationType::QuasiAngular => {
            quasi_section_d0(pts1, center, nplan, angle, poles, weights);
        }
        ParameterisationType::Polynomial => {
            poly_section_d0(pts1, center, nplan, angle, poles);
            weights.fill(1.0);
        }
        _ => {
            let nb_span = (poles.len() - 1) / 2;
            let upp = poles.len() - 1;
            poles[0] = *pts1;
            poles[upp] = *pts2;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            let np2 = nplan.crossed(ns1);
            let alpha = angle / (nb_span as f64);
            let cosas2 = (alpha / 2.0).cos();

            for i in 1..nb_span {
                let jj = 2 * i;
                let lambda = (i as f64) * alpha;
                let cosa = lambda.cos();
                let sina = lambda.sin();
                let temp = crate::blend_func::corde::set_linear_form_2(cosa - 1.0, *ns1, sina, np2);
                poles[jj] = Pnt::from_xyz(pts1.xyz().added(temp.xyz().multiplied(rayon)));
                weights[jj] = 1.0;
            }
            let lambda = 1.0 / (2.0 * cosas2 * cosas2);
            for i in 1..=nb_span {
                let jj = 2 * i - 1;
                let temp = poles[jj - 1]
                    .xyz()
                    .added(poles[jj + 1].xyz())
                    .subtracted(center.xyz().multiplied(2.0));
                poles[jj] = Pnt::from_xyz(center.xyz().added(temp.multiplied(lambda)));
                weights[jj] = cosas2;
            }
        }
    }
}

/// `GeomFill::GetCircle` (D1).
#[allow(clippy::too_many_arguments)]
pub(crate) fn get_circle_d1(
    t_conv: ParameterisationType,
    ns1: &Vec3,
    ns2: &Vec3,
    dn1w: &Vec3,
    dn2w: &Vec3,
    nplan: &Vec3,
    dnplan: &Vec3,
    pts1: &Pnt,
    pts2: &Pnt,
    tang1: &Vec3,
    tang2: &Vec3,
    rayon: f64,
    d_rayon: f64,
    center: &Pnt,
    d_center: &Vec3,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
    weights: &mut [f64],
    d_weights: &mut [f64],
) -> bool {
    let nb_span = (poles.len() - 1) / 2;
    let upp = poles.len() - 1;
    let (cosa, sina, angle) = compute_angle(ns1, ns2, nplan);
    let d_angle = if sina.abs() > cosa.abs() {
        -(dn1w.dot(ns2) + ns1.dot(dn2w)) / sina
    } else {
        (dnplan.dot(&ns1.crossed(ns2))
            + nplan.dot(&dn1w.crossed(ns2).added(&ns1.crossed(dn2w))))
            / cosa
    };

    poles[0] = *pts1;
    poles[upp] = *pts2;
    weights[0] = 1.0;
    weights[upp] = 1.0;
    d_poles[0] = *tang1;
    d_poles[upp] = *tang2;
    d_weights[0] = 0.0;
    d_weights[upp] = 0.0;

    match t_conv {
        ParameterisationType::QuasiAngular => {
            quasi_section_d1(
                pts1, tang1, center, d_center, nplan, dnplan, angle, d_angle, poles, d_poles,
                weights, d_weights,
            );
            true
        }
        ParameterisationType::Polynomial => {
            poly_section_d1(
                pts1, tang1, center, d_center, nplan, dnplan, angle, d_angle, poles, d_poles,
            );
            weights.fill(1.0);
            d_weights.fill(0.0);
            true
        }
        _ => {
            let np2 = nplan.crossed(ns1);
            let dnp2 = dnplan.crossed(ns1).added(&nplan.crossed(dn1w));
            let alpha = angle / (nb_span as f64);
            let cosas2 = (alpha / 2.0).cos();
            let sinas2 = (alpha / 2.0).sin();

            for i in 1..nb_span {
                let jj = 2 * i;
                let lambda = (i as f64) * alpha;
                let c = lambda.cos();
                let s = lambda.sin();
                let temp = crate::blend_func::corde::set_linear_form_2(c - 1.0, *ns1, s, np2);
                poles[jj] = Pnt::from_xyz(pts1.xyz().added(temp.xyz().multiplied(rayon)));

                let mut dp = Vec3::from_xyz(linform_xyz(d_rayon, temp.xyz(), 0.0, XYZ::default(), tang1.xyz()));
                let mut t2 = crate::blend_func::corde::set_linear_form_2(-s, *ns1, c, np2);
                t2.multiply(((i as f64) / (nb_span as f64)) * d_angle);
                t2 = t2.added(&dn1w.multiplied(c - 1.0).added(&dnp2.multiplied(s)));
                dp = dp.added(&t2.multiplied(rayon));
                d_poles[jj] = dp;
            }
            let lambda = 1.0 / (2.0 * cosas2 * cosas2);
            let d_lambda = (lambda * sinas2 * d_angle) / (cosas2 * (nb_span as f64));
            for i in 0..nb_span {
                let jj = 2 * i;
                let temp = poles[jj]
                    .xyz()
                    .added(poles[jj + 2].xyz())
                    .subtracted(center.xyz().multiplied(2.0));
                poles[jj + 1] = Pnt::from_xyz(center.xyz().added(temp.multiplied(lambda)));
                d_poles[jj + 1] = Vec3::from_xyz(linform_xyz_3(
                    d_lambda,
                    temp,
                    1.0 - 2.0 * lambda,
                    d_center.xyz(),
                    lambda,
                    d_poles[jj].added(&d_poles[jj + 2]).xyz(),
                    XYZ::default(),
                ));
            }
            let d_lambda_w = -sinas2 * d_angle / (2.0 * (nb_span as f64));
            let mut i = 0;
            while i < upp {
                weights[i] = 1.0;
                weights[i + 1] = cosas2;
                d_weights[i] = 0.0;
                d_weights[i + 1] = d_lambda_w;
                i += 2;
            }
            true
        }
    }
}

/// `GeomFill::GetCircle` (D2).
#[allow(clippy::too_many_arguments)]
pub(crate) fn get_circle_d2(
    t_conv: ParameterisationType,
    ns1: &Vec3,
    ns2: &Vec3,
    dn1w: &Vec3,
    dn2w: &Vec3,
    d2n1w: &Vec3,
    d2n2w: &Vec3,
    nplan: &Vec3,
    dnplan: &Vec3,
    d2nplan: &Vec3,
    pts1: &Pnt,
    pts2: &Pnt,
    tang1: &Vec3,
    tang2: &Vec3,
    d_tang1: &Vec3,
    d_tang2: &Vec3,
    rayon: f64,
    d_rayon: f64,
    d2_rayon: f64,
    center: &Pnt,
    d_center: &Vec3,
    d2_center: &Vec3,
    poles: &mut [Pnt],
    d_poles: &mut [Vec3],
    d2_poles: &mut [Vec3],
    weights: &mut [f64],
    d_weights: &mut [f64],
    d2_weights: &mut [f64],
) -> bool {
    let nb_span = (poles.len() - 1) / 2;
    let upp = poles.len() - 1;
    let (cosa, sina, angle) = compute_angle(ns1, ns2, nplan);
    let (d_angle, d2_angle) = if sina.abs() > cosa.abs() {
        let aux = dn1w.dot(ns2) + ns1.dot(dn2w);
        let da = -aux / sina;
        let d2a = -(d2n1w.dot(ns2) + 2.0 * dn1w.dot(dn2w) + ns1.dot(d2n2w)) / sina
            + aux
                * (dnplan.dot(&ns1.crossed(ns2))
                    + nplan.dot(&dn1w.crossed(ns2).added(&ns1.crossed(dn2w))))
                / (sina * sina);
        (da, d2a)
    } else {
        let temp = dn1w.crossed(ns2).added(&ns1.crossed(dn2w));
        let da = (dnplan.dot(&ns1.crossed(ns2)) + nplan.dot(&temp)) / cosa;
        let d2a = (d2nplan.dot(&ns1.crossed(ns2))
            + 2.0 * dnplan.dot(&temp)
            + nplan.dot(
                &d2n1w
                    .crossed(ns2)
                    .added(&dn1w.crossed(dn2w).multiplied(2.0))
                    .added(&ns1.crossed(d2n2w)),
            ))
            / cosa
            - (dn1w.dot(ns2) + ns1.dot(dn2w))
                * (dnplan.dot(&ns1.crossed(ns2)) + nplan.dot(&temp))
                / (cosa * cosa);
        (da, d2a)
    };

    poles[0] = *pts1;
    poles[upp] = *pts2;
    weights[0] = 1.0;
    weights[upp] = 1.0;
    d_poles[0] = *tang1;
    d_poles[upp] = *tang2;
    d_weights[0] = 0.0;
    d_weights[upp] = 0.0;
    d2_poles[0] = *d_tang1;
    d2_poles[upp] = *d_tang2;
    d2_weights[0] = 0.0;
    d2_weights[upp] = 0.0;

    match t_conv {
        ParameterisationType::QuasiAngular => {
            quasi_section_d2(
                pts1, tang1, d_tang1, center, d_center, d2_center, nplan, dnplan, d2nplan, angle,
                d_angle, d2_angle, poles, d_poles, d2_poles, weights, d_weights, d2_weights,
            );
            true
        }
        ParameterisationType::Polynomial => {
            poly_section_d2(
                pts1, tang1, d_tang1, center, d_center, d2_center, nplan, dnplan, d2nplan, angle,
                d_angle, d2_angle, poles, d_poles, d2_poles,
            );
            weights.fill(1.0);
            d_weights.fill(0.0);
            d2_weights.fill(0.0);
            true
        }
        _ => {
            let np2 = nplan.crossed(ns1);
            let dnp2 = dnplan.crossed(ns1).added(&nplan.crossed(dn1w));
            // Faithful OCCT quirk (GeomFill.cxx:758): uses `dn2w` rather than `d2n1w`.
            let mut d2np2 = d2nplan.crossed(ns1).added(&nplan.crossed(dn2w));
            d2np2 = d2np2.added(&dnplan.crossed(dn1w).multiplied(2.0));

            let alpha = angle / (nb_span as f64);
            let cosas2 = (alpha / 2.0).cos();
            let sinas2 = (alpha / 2.0).sin();

            for i in 1..nb_span {
                let jj = 2 * i;
                let lambda = (i as f64) * alpha;
                let c = lambda.cos();
                let s = lambda.sin();
                let temp = crate::blend_func::corde::set_linear_form_2(c - 1.0, *ns1, s, np2);
                poles[jj] = Pnt::from_xyz(pts1.xyz().added(temp.xyz().multiplied(rayon)));

                let mut dp = Vec3::from_xyz(linform_xyz(d_rayon, temp.xyz(), 0.0, XYZ::default(), tang1.xyz()));
                let mut dtemp = crate::blend_func::corde::set_linear_form_2(-s, *ns1, c, np2);
                let aux = (i as f64) / (nb_span as f64);
                dtemp.multiply(aux * d_angle);
                dtemp = dtemp.added(&dn1w.multiplied(c - 1.0).added(&dnp2.multiplied(s)));
                dp = dp.added(&dtemp.multiplied(rayon));
                d_poles[jj] = dp;

                let mut d2p = Vec3::from_xyz(linform_xyz(
                    d2_rayon,
                    temp.xyz(),
                    2.0 * d_rayon,
                    dtemp.xyz(),
                    d_tang1.xyz(),
                ));
                let mut t2 = crate::blend_func::corde::set_linear_form_2(c - 1.0, *dn2w, s, d2np2);
                let dt2 = crate::blend_func::corde::set_linear_form_2(-s, *ns1, c, np2);
                t2 = t2.added(&dt2.multiplied(aux * aux * d2_angle));
                let dt3 = Vec3::from_xyz(linform_xyz_3(
                    -s,
                    dn1w.added(&np2).xyz(),
                    c,
                    dnp2.xyz(),
                    -c,
                    ns1.xyz(),
                    XYZ::default(),
                ));
                t2 = t2.added(&dt3.multiplied(aux * d_angle));
                d2p = d2p.added(&t2.multiplied(rayon));
                d2_poles[jj] = d2p;
            }
            let lambda = 1.0 / (2.0 * cosas2 * cosas2);
            let d_lambda = (lambda * sinas2 * d_angle) / (cosas2 * (nb_span as f64));
            let aux = sinas2 / cosas2;
            let d2_lambda = (d_lambda * aux * d_angle
                + d2_angle * aux * lambda
                + (1.0 + aux * aux) * (d_angle / (2.0 * (nb_span as f64))) * d_angle * lambda)
                / (nb_span as f64);
            for i in 0..nb_span {
                let jj = 2 * i;
                let temp = poles[jj]
                    .xyz()
                    .added(poles[jj + 2].xyz())
                    .subtracted(center.xyz().multiplied(2.0));
                poles[jj + 1] = Pnt::from_xyz(center.xyz().added(temp.multiplied(lambda)));

                let dtemp = d_poles[jj]
                    .xyz()
                    .added(d_poles[jj + 2].xyz())
                    .subtracted(d_center.xyz().multiplied(2.0));
                d_poles[jj + 1] = Vec3::from_xyz(linform_xyz(
                    d_lambda,
                    temp,
                    lambda,
                    dtemp,
                    d_center.xyz(),
                ));
                let mut d2p = Vec3::from_xyz(linform_xyz_3(
                    d2_lambda,
                    temp,
                    2.0 * d_lambda,
                    dtemp,
                    lambda,
                    d2_poles[jj].added(&d2_poles[jj + 2]).xyz(),
                    XYZ::default(),
                ));
                d2p = d2p.added(&d2_center.multiplied(1.0 - 2.0 * lambda));
                d2_poles[jj + 1] = d2p;
            }
            let d_lambda_w = -sinas2 * d_angle / (2.0 * (nb_span as f64));
            let d2_lambda_w = -sinas2 * d2_angle / (2.0 * (nb_span as f64))
                - cosas2 * (d_angle / (2.0 * (nb_span as f64))).powi(2);
            let mut i = 0;
            while i < upp {
                weights[i] = 1.0;
                weights[i + 1] = cosas2;
                d_weights[i] = 0.0;
                d_weights[i + 1] = d_lambda_w;
                d2_weights[i] = 0.0;
                d2_weights[i + 1] = d2_lambda_w;
                i += 2;
            }
            true
        }
    }
}
