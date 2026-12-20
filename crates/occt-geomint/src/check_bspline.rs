//! Private port of GeomLib_CheckBSplineCurve.cxx and GeomLib_Check2dBSplineCurve.cxx
//! (follow-up: move to occt-approx2 / GeomLib).

use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::{BSplineCurve, GeomCurve};
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};

/// GeomLib_CheckBSplineCurve::FixTangent(FirstFlag, LastFlag)
pub fn check_and_fix_tangent_3d(curve: &mut BSplineCurve, tolerance: f64, angular_tolerance: f64, first_flag: bool, last_flag: bool) -> (bool, bool) {
    let ang_tol = angular_tolerance.abs();
    let tol = tolerance.abs();
    let mut fix_first = false;
    let mut fix_last = false;
    let mut ind_second: i32 = -1;
    let mut ind_prelast: i32 = -1;
    let num_poles = curve.nb_poles();

    if !curve.is_periodic() && num_poles >= 4 {
        let cross_prod_sq_tol = ang_tol * ang_tol;

        // Near first
        let mut tangent = Vec3::from_points(&curve.pole(1).unwrap(), &curve.pole(2).unwrap());
        let mut tangent_magnitude = tangent.magnitude();
        let mut tangent_normalized = Vec3::default();
        if tangent_magnitude > tol {
            tangent_normalized = tangent.divided(tangent_magnitude);
        }
        for ii in 3..=num_poles {
            let a_vector = Vec3::from_points(&curve.pole(1).unwrap(), &curve.pole(ii).unwrap());
            let vector_magnitude = a_vector.magnitude();
            if tangent_magnitude > tol && vector_magnitude > tol {
                let avector_normalized = a_vector.divided(vector_magnitude);
                let cross_prod = tangent_normalized.crossed(&avector_normalized);
                let cross_prod_sq_length = cross_prod.square_magnitude();
                if cross_prod_sq_length > cross_prod_sq_tol {
                    break;
                }
                let value = tangent.dot(&a_vector);
                if value < 0.0 {
                    fix_first = true;
                    ind_second = ii;
                    break;
                }
            }
        }

        // Near last
        tangent = Vec3::from_points(&curve.pole(num_poles).unwrap(), &curve.pole(num_poles - 1).unwrap());
        tangent_magnitude = tangent.magnitude();
        if tangent_magnitude > tol {
            tangent_normalized = tangent.divided(tangent_magnitude);
        }
        let mut ii = num_poles - 2;
        while ii >= 1 {
            let a_vector = Vec3::from_points(&curve.pole(num_poles).unwrap(), &curve.pole(ii).unwrap());
            let vector_magnitude = a_vector.magnitude();
            if tangent_magnitude > tol && vector_magnitude > tol {
                let avector_normalized = a_vector.divided(vector_magnitude);
                let cross_prod = tangent_normalized.crossed(&avector_normalized);
                let cross_prod_sq_length = cross_prod.square_magnitude();
                if cross_prod_sq_length > cross_prod_sq_tol {
                    break;
                }
                let value = tangent.dot(&a_vector);
                if value < 0.0 {
                    fix_last = true;
                    ind_prelast = ii;
                    break;
                }
            }
            ii -= 1;
        }
    }

    if fix_first && first_flag {
        let xyz1 = curve.pole(1).unwrap().xyz();
        let xyz2 = curve.pole(ind_second).unwrap().xyz();
        let nb_samples = (ind_second - 1) as f64;
        for i in 2..ind_second {
            let ii = (i - 1) as f64;
            let a = xyz1.multiplied(1.0 - ii / nb_samples);
            let b = xyz2.multiplied(ii / nb_samples);
            let new_pole = Pnt::from_xyz(a.added(b));
            let _ = curve.set_pole(i, new_pole);
        }
    }
    if fix_last && last_flag {
        let xyz1 = curve.pole(num_poles).unwrap().xyz();
        let xyz2 = curve.pole(ind_prelast).unwrap().xyz();
        let nb_samples = (num_poles - ind_prelast) as f64;
        let mut i = num_poles - 1;
        while i > ind_prelast {
            let ii = (num_poles - i) as f64;
            let a = xyz1.multiplied(1.0 - ii / nb_samples);
            let b = xyz2.multiplied(ii / nb_samples);
            let new_pole = Pnt::from_xyz(a.added(b));
            let _ = curve.set_pole(i, new_pole);
            i -= 1;
        }
    }
    (fix_first, fix_last)
}

/// GeomLib_Check2dBSplineCurve::FixTangent(FirstFlag, LastFlag)
pub fn check_and_fix_tangent_2d(curve: &mut BSplineCurve2d, tolerance: f64, angular_tolerance: f64, first_flag: bool, last_flag: bool) -> (bool, bool) {
    let ang_tol = angular_tolerance.abs();
    let tol = tolerance.abs();
    let mut fix_first = false;
    let mut fix_last = false;
    let mut ind_second: i32 = -1;
    let mut ind_prelast: i32 = -1;
    let num_poles = curve.nb_poles();

    if !curve.is_periodic() && num_poles >= 4 {
        let cross_prod_tol = ang_tol;

        // Near first
        let mut tangent = Vec2d::from_points(&curve.pole(1).unwrap(), &curve.pole(2).unwrap());
        let mut tangent_magnitude = tangent.magnitude();
        let mut tangent_normalized = Vec2d::default();
        if tangent_magnitude > tol {
            tangent_normalized = tangent.divided(tangent_magnitude);
        }
        for ii in 3..=num_poles {
            let a_vector = Vec2d::from_points(&curve.pole(1).unwrap(), &curve.pole(ii).unwrap());
            let vector_magnitude = a_vector.magnitude();
            if tangent_magnitude > tol && vector_magnitude > tol {
                let avector_normalized = a_vector.divided(vector_magnitude);
                let cross_prod = tangent_normalized.crossed(&avector_normalized);
                if cross_prod.abs() > cross_prod_tol {
                    break;
                }
                let value = tangent.dot(&a_vector);
                if value < 0.0 {
                    fix_first = true;
                    ind_second = ii;
                    break;
                }
            }
        }

        // Near last
        tangent = Vec2d::from_points(&curve.pole(num_poles).unwrap(), &curve.pole(num_poles - 1).unwrap());
        tangent_magnitude = tangent.magnitude();
        if tangent_magnitude > tol {
            tangent_normalized = tangent.divided(tangent_magnitude);
        }
        let mut ii = num_poles - 2;
        while ii >= 1 {
            let a_vector = Vec2d::from_points(&curve.pole(num_poles).unwrap(), &curve.pole(ii).unwrap());
            let vector_magnitude = a_vector.magnitude();
            if tangent_magnitude > tol && vector_magnitude > tol {
                let avector_normalized = a_vector.divided(vector_magnitude);
                let cross_prod = tangent_normalized.crossed(&avector_normalized);
                if cross_prod.abs() > cross_prod_tol {
                    break;
                }
                let value = tangent.dot(&a_vector);
                if value < 0.0 {
                    fix_last = true;
                    ind_prelast = ii;
                    break;
                }
            }
            ii -= 1;
        }
    }

    if fix_first && first_flag {
        let xy1 = curve.pole(1).unwrap().xy();
        let xy2 = curve.pole(ind_second).unwrap().xy();
        let nb_samples = (ind_second - 1) as f64;
        for i in 2..ind_second {
            let ii = (i - 1) as f64;
            let a = xy1.multiplied(1.0 - ii / nb_samples);
            let b = xy2.multiplied(ii / nb_samples);
            let new_pole = Pnt2d::from_xy(a.added(b));
            let _ = curve.set_pole(i, new_pole);
        }
    }
    if fix_last && last_flag {
        let xy1 = curve.pole(num_poles).unwrap().xy();
        let xy2 = curve.pole(ind_prelast).unwrap().xy();
        let nb_samples = (num_poles - ind_prelast) as f64;
        let mut i = num_poles - 1;
        while i > ind_prelast {
            let ii = (num_poles - i) as f64;
            let a = xy1.multiplied(1.0 - ii / nb_samples);
            let b = xy2.multiplied(ii / nb_samples);
            let new_pole = Pnt2d::from_xy(a.added(b));
            let _ = curve.set_pole(i, new_pole);
            i -= 1;
        }
    }
    (fix_first, fix_last)
}
