// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_SectionShape.hxx`, `BlendFunc.{hxx,cxx}`, and all evaluator classes.

use std::f64::consts::PI;

use occt_brepadaptor::SurfaceAdaptor;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_convert::ParameterisationType;
use occt_geom::{Circle, Curve, Shape as GeomAbsShape, TrimmedCurve};
use occt_gp::{Ax2, Circ, Pnt, Pnt2d, Vec3};

use self::cslib::{dnnormal, dnnuv, normal_singular, NormalStatus, VecArray2};

#[allow(dead_code, clippy::all)]
pub(crate) mod cslib;
pub(crate) mod geom_fill_circle;

pub mod corde;
pub mod tensor;
pub mod gen_chamfer;
pub mod chamfer;
pub mod ch_asym;
pub mod const_throat;
pub mod const_throat_pen;
pub mod ruled;
pub mod const_rad;
pub mod const_rad_inv;
pub mod evol_rad;
pub mod evol_rad_inv;
pub mod cs_circular;
pub mod cs_const_rad;

pub use corde::BlendFuncCorde;
pub use tensor::BlendFuncTensor;
pub use gen_chamfer::{BlendFuncGenChamfInv, BlendFuncGenChamfer};
pub use chamfer::{BlendFuncChamfInv, BlendFuncChamfer};
pub use ch_asym::{BlendFuncChAsym, BlendFuncChAsymInv};
pub use const_throat::{BlendFuncConstThroat, BlendFuncConstThroatInv};
pub use const_throat_pen::{
    BlendFuncConstThroatWithPenetration, BlendFuncConstThroatWithPenetrationInv,
};
pub use ruled::{BlendFuncRuled, BlendFuncRuledInv};
pub use const_rad::BlendFuncConstRad;
pub use const_rad_inv::BlendFuncConstRadInv;
pub use evol_rad::BlendFuncEvolRad;
pub use evol_rad_inv::BlendFuncEvolRadInv;
pub use cs_circular::BlendFuncCSCircular;
pub use cs_const_rad::BlendFuncCSConstRad;

/// Port of `BlendFunc_SectionShape`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum SectionShape {
    Rational = 0,
    QuasiAngular = 1,
    Polynomial = 2,
    Linear = 3,
}

/// `BlendFunc::GetShape`.
/// Returns `(nb_poles, nb_knots, degree, t_conv)`.
pub fn get_shape(
    s_shape: SectionShape,
    max_ang: f64,
    default_tconv: ParameterisationType,
) -> (i32, i32, i32, ParameterisationType) {
    match s_shape {
        SectionShape::Rational => {
            let nb_span = ((3.0 * max_ang.abs() / 2.0 / PI).ceil()) as i32;
            let nb_poles = 2 * nb_span + 1;
            let nb_knots = nb_span + 1;
            let degree = 2;
            if nb_span == 1 {
                (nb_poles, nb_knots, degree, ParameterisationType::TgtThetaOver2_1)
            } else {
                (7, 2, 6, ParameterisationType::QuasiAngular)
            }
        }
        SectionShape::QuasiAngular => (7, 2, 6, ParameterisationType::QuasiAngular),
        SectionShape::Polynomial => (8, 2, 7, ParameterisationType::Polynomial),
        SectionShape::Linear => (2, 2, 1, default_tconv),
    }
}

/// `BlendFunc::GetMinimalWeights`.
pub fn get_minimal_weights(
    s_shape: SectionShape,
    t_conv: ParameterisationType,
    min_ang: f64,
    max_ang: f64,
    weights: &mut [f64],
) {
    match s_shape {
        SectionShape::Polynomial | SectionShape::Linear => {
            weights.fill(1.0);
        }
        SectionShape::Rational | SectionShape::QuasiAngular => {
            let pop_ax2 = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), occt_gp::gp::DZ);
            let c = Circ::new(pop_ax2, 1.0).unwrap();
            let circ = std::sync::Arc::new(Curve::Circle(Circle::from_circ(&c)));
            let sect1 = Curve::Trimmed(
                TrimmedCurve::new(circ.clone(), 0.0, max_ang, true, true).unwrap(),
            );
            let c_to_bspl = curve_to_bspline_curve(&sect1, t_conv).unwrap();
            let w1 = c_to_bspl.weights();
            for (dst, &src) in weights.iter_mut().zip(w1.iter()) {
                *dst = src;
            }
            let angle_min = occt_gp::precision::p_confusion().max(min_ang);
            let sect2 = Curve::Trimmed(
                TrimmedCurve::new(circ, 0.0, angle_min, true, true).unwrap(),
            );
            let c_to_bspl2 = curve_to_bspline_curve(&sect2, t_conv).unwrap();
            let poids = c_to_bspl2.weights();
            for (dst, &src) in weights.iter_mut().zip(poids.iter()) {
                if src < *dst {
                    *dst = src;
                }
            }
        }
    }
}

/// `BlendFunc::NextShape`.
pub fn next_shape(s: GeomAbsShape) -> GeomAbsShape {
    match s {
        GeomAbsShape::C0 => GeomAbsShape::C1,
        GeomAbsShape::C1 => GeomAbsShape::C2,
        GeomAbsShape::C2 => GeomAbsShape::C3,
        _ => GeomAbsShape::CN,
    }
}

/// `BlendFunc::ComputeNormal`.
pub fn compute_normal(surf: &SurfaceAdaptor, p2d: &Pnt2d) -> Option<Vec3> {
    const MAX_ORDER: usize = 3;
    let u = p2d.x();
    let v = p2d.y();
    let mut der_surf = VecArray2::new(MAX_ORDER + 2, MAX_ORDER + 2);
    for i in 1..=MAX_ORDER + 1 {
        if let Ok(d) = surf.dn(u, v, i as i32, 0) {
            der_surf.set(i, 0, d);
        }
    }
    for i in 0..=MAX_ORDER + 1 {
        for j in 1..=MAX_ORDER + 1 {
            if let Ok(d) = surf.dn(u, v, i as i32, j as i32) {
                der_surf.set(i, j, d);
            }
        }
    }
    let mut der_nuv = VecArray2::new(MAX_ORDER + 1, MAX_ORDER + 1);
    for i in 0..=MAX_ORDER {
        for j in 0..=MAX_ORDER {
            der_nuv.set(i, j, dnnuv(i, j, &der_surf));
        }
    }
    let umin = surf.first_u_parameter();
    let umax = surf.last_u_parameter();
    let vmin = surf.first_v_parameter();
    let vmax = surf.last_v_parameter();
    let (stat, thenormal, _ou, _ov) =
        normal_singular(MAX_ORDER as i32, &der_nuv, 1.0e-9, u, v, umin, umax, vmin, vmax);
    if stat == NormalStatus::Defined {
        thenormal.map(|d| Vec3::from_xyz(d.xyz()))
    } else {
        None
    }
}

/// `BlendFunc::ComputeDNormal`.
pub fn compute_d_normal(surf: &SurfaceAdaptor, p2d: &Pnt2d) -> Option<(Vec3, Vec3, Vec3)> {
    const MAX_ORDER: usize = 3;
    let u = p2d.x();
    let v = p2d.y();
    let mut der_surf = VecArray2::new(MAX_ORDER + 2, MAX_ORDER + 2);
    for i in 1..=MAX_ORDER + 1 {
        if let Ok(d) = surf.dn(u, v, i as i32, 0) {
            der_surf.set(i, 0, d);
        }
    }
    for i in 0..=MAX_ORDER + 1 {
        for j in 1..=MAX_ORDER + 1 {
            if let Ok(d) = surf.dn(u, v, i as i32, j as i32) {
                der_surf.set(i, j, d);
            }
        }
    }
    let mut der_nuv = VecArray2::new(MAX_ORDER + 1, MAX_ORDER + 1);
    for i in 0..=MAX_ORDER {
        for j in 0..=MAX_ORDER {
            der_nuv.set(i, j, dnnuv(i, j, &der_surf));
        }
    }
    let umin = surf.first_u_parameter();
    let umax = surf.last_u_parameter();
    let vmin = surf.first_v_parameter();
    let vmax = surf.last_v_parameter();
    let (stat, thenormal, ou, ov) =
        normal_singular(MAX_ORDER as i32, &der_nuv, 1.0e-9, u, v, umin, umax, vmin, vmax);
    if stat == NormalStatus::Defined {
        let normal = Vec3::from_xyz(thenormal?.xyz());
        let dnu = dnnormal(1, 0, &der_nuv, ou as usize, ov as usize);
        let dnv = dnnormal(0, 1, &der_nuv, ou as usize, ov as usize);
        Some((normal, dnu, dnv))
    } else {
        None
    }
}
