// Copyright (c) 1991-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMath/CSLib/CSLib.cxx
//  and TKGeomBase/GeomLib/GeomLib.cxx `NormEstim`.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Private helpers porting `CSLib::Normal` (D1 and D2 overloads) and `GeomLib::NormEstim`.

use occt_geom::{GeomSurface, Surface};
use occt_gp::{gp, Dir, Pnt, Pnt2d, Vec3};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DerivativeStatus {
    Done,
    D1uIsNull,
    D1vIsNull,
    D1IsNull,
    D1uIsParallelD1v,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormalStatus {
    Singular,
    Defined,
    InfinityOfSolutions,
    D1NuIsNull,
    D1NvIsNull,
    D1NIsNull,
    D1NuNvRatioIsNull,
    D1NvNuRatioIsNull,
    D1NuIsParallelD1Nv,
}

/// `CSLib::Normal(D1U, D1V, SinTol, Status, Normal)`.
pub fn normal_d1(d1u: &Vec3, d1v: &Vec3, sin_tol: f64) -> (DerivativeStatus, Option<Dir>) {
    let d1u_mag = d1u.square_magnitude();
    let d1v_mag = d1v.square_magnitude();
    let cross = d1u.crossed(d1v);
    let res = gp::resolution();

    if d1u_mag <= res && d1v_mag <= res {
        (DerivativeStatus::D1IsNull, None)
    } else if d1u_mag <= res {
        (DerivativeStatus::D1uIsNull, None)
    } else if d1v_mag <= res {
        (DerivativeStatus::D1vIsNull, None)
    } else {
        let sin2 = cross.square_magnitude() / (d1u_mag * d1v_mag);
        if sin2 < sin_tol * sin_tol {
            (DerivativeStatus::D1uIsParallelD1v, None)
        } else {
            (DerivativeStatus::Done, Dir::from_vec(cross).ok())
        }
    }
}

/// `CSLib::Normal(D1U, D1V, D2U, D2V, D2UV, SinTol, Done, Status, Normal)`.
#[allow(clippy::too_many_arguments)]
pub fn normal_d2(
    d1u: &Vec3,
    d1v: &Vec3,
    d2u: &Vec3,
    d2v: &Vec3,
    d2uv: &Vec3,
    sin_tol: f64,
) -> (bool, NormalStatus, Option<Dir>) {
    let mut d1nu = d2u.crossed(d1v);
    d1nu = d1nu.added(&d1u.crossed(d2uv));

    let mut d1nv = d2uv.crossed(d1v);
    d1nv = d1nv.added(&d1u.crossed(d2v));

    let ld1nu = d1nu.square_magnitude();
    let ld1nv = d1nv.square_magnitude();
    let eps = f64::EPSILON;

    if ld1nu <= eps && ld1nv <= eps {
        (false, NormalStatus::D1NIsNull, None)
    } else if ld1nu < eps {
        (true, NormalStatus::D1NuIsNull, Dir::from_vec(d1nv).ok())
    } else if ld1nv < eps {
        (true, NormalStatus::D1NvIsNull, Dir::from_vec(d1nu).ok())
    } else if (ld1nv / ld1nu) <= eps {
        (false, NormalStatus::D1NvNuRatioIsNull, None)
    } else if (ld1nu / ld1nv) <= eps {
        (false, NormalStatus::D1NuNvRatioIsNull, None)
    } else {
        let cross = d1nu.crossed(&d1nv);
        let sin2 = cross.square_magnitude() / (ld1nu * ld1nv);
        if sin2 < sin_tol * sin_tol {
            (true, NormalStatus::D1NuIsParallelD1Nv, Dir::from_vec(d1nu).ok())
        } else {
            (false, NormalStatus::InfinityOfSolutions, None)
        }
    }
}

/// `GeomLib::NormEstim(Surf, UV, Tol, Norm)`.
pub fn norm_estim(surf: &Surface, uv: &Pnt2d, tol: f64) -> (i32, Option<Dir>) {
    let tol2 = tol * tol;
    let Ok(d1) = surf.d1(uv.x(), uv.y()) else {
        return (3, None);
    };
    let (du, dv) = (d1.d1u, d1.d1v);
    let mdu = du.square_magnitude();
    let mdv = dv.square_magnitude();
    if mdu >= tol2 && mdv >= tol2 {
        let n = du.crossed(&dv);
        if n.square_magnitude() < tol2 {
            return (3, None);
        }
        return match Dir::from_xyz(n.xyz()) {
            Ok(d) => (0, Some(d)),
            Err(_) => (3, None),
        };
    }

    let Ok(d2) = surf.d2(uv.x(), uv.y()) else {
        return (3, None);
    };
    let (done, status, maybe_norm) = normal_d2(&d2.d1u, &d2.d1v, &d2.d2u, &d2.d2v, &d2.d2uv, tol);
    if !done {
        return (if status == NormalStatus::D1NIsNull { 2 } else { 3 }, None);
    }
    let Some(mut normal) = maybe_norm else {
        return (3, None);
    };

    let (umin, umax, vmin, vmax) = surf.bounds();
    let step = 1.0e-5;
    let eps = 1.0e-16;
    let mut sign = -1.0;

    // Cone apex singularity check
    if uv.y() > vmin + step && uv.y() < vmax - step {
        if let Ok(dm) = surf.d1(uv.x(), uv.y() - sign * step) {
            if dm.d1u.xyz().square_modulus() > eps && dm.d1v.xyz().square_modulus() > eps {
                if let Ok(n1) = Dir::from_vec(dm.d1u.crossed(&dm.d1v)) {
                    if let Ok(dp) = surf.d1(uv.x(), uv.y() + sign * step) {
                        if dp.d1u.xyz().square_modulus() > eps && dp.d1v.xyz().square_modulus() > eps {
                            if let Ok(n2) = Dir::from_vec(dp.d1u.crossed(&dp.d1v)) {
                                if n1.is_opposite(&n2, 1.0e-4) {
                                    return (2, None);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let mut _dummy = Pnt::default();
    if mdu < tol2 && mdv >= tol2 {
        if (vmax - uv.y()) > (uv.y() - vmin) {
            sign = 1.0;
        }
        if let Ok(ds) = surf.d1(uv.x(), uv.y() + sign * step) {
            _dummy = ds.p;
            let mut norm = ds.d1u.crossed(&ds.d1v);
            if norm.square_magnitude() < eps {
                let sign1 = if (umax - uv.x()) > (uv.x() - umin) { 1.0 } else { -1.0 };
                if let Ok(ds2) = surf.d1(uv.x() + sign1 * step, uv.y() + sign * step) {
                    norm = ds2.d1u.crossed(&ds2.d1v);
                }
            }
            if norm.square_magnitude() >= eps && norm.dot(&Vec3::from_xyz(normal.xyz())) < 0.0 {
                normal.reverse();
            }
        }
    }

    if mdv < tol2 && mdu >= tol2 {
        if (umax - uv.x()) > (uv.x() - umin) {
            sign = 1.0;
        }
        if let Ok(ds) = surf.d1(uv.x() + sign * step, uv.y()) {
            _dummy = ds.p;
            let mut norm = ds.d1u.crossed(&ds.d1v);
            if norm.square_magnitude() < eps {
                let sign1 = if (vmax - uv.y()) > (uv.y() - vmin) { 1.0 } else { -1.0 };
                if let Ok(ds2) = surf.d1(uv.x() + sign * step, uv.y() + sign1 * step) {
                    norm = ds2.d1u.crossed(&ds2.d1v);
                }
            }
            if norm.square_magnitude() >= eps && norm.dot(&Vec3::from_xyz(normal.xyz())) < 0.0 {
                normal.reverse();
            }
        }
    }

    if status == NormalStatus::D1NuIsNull
        || status == NormalStatus::D1NvIsNull
        || status == NormalStatus::D1NuIsParallelD1Nv
    {
        return (1, Some(normal));
    }
    (if status == NormalStatus::InfinityOfSolutions { 2 } else { 3 }, None)
}
