//! Convert_GridPolynomialToPoles: a B-spline surface interpolating a grid of polynomial patches at the
//! Schoenberg points (TKMath/Convert/Convert_GridPolynomialToPoles.cxx), with BSplSLib::Interpolate
//! (TKMath/BSplSLib/BSplSLib.cxx, the non-rational overload; private here, occt-bspl does not have it).
//!
//! Arrays keep OCCT's layout: `coefficients` is OCCT's 1-based array as a slice (element `k` is OCCT's
//! `k + 1`); `num_coeff_per_surface` is `NbU * NbV` rows of `[nu, nv]`; poles are row-major
//! `nb_u_poles x nb_v_poles`.

use occt_bspl::{bsplclib, plib};
use occt_geom::{Error, Result};
use occt_gp::Pnt;

/// The result of Convert_GridPolynomialToPoles.
#[derive(Clone, Debug, PartialEq)]
pub struct GridPolynomialToPoles {
    pub u_degree: i32,
    pub v_degree: i32,
    pub u_knots: Vec<f64>,
    pub v_knots: Vec<f64>,
    pub u_mults: Vec<i32>,
    pub v_mults: Vec<i32>,
    pub u_flat_knots: Vec<f64>,
    pub v_flat_knots: Vec<f64>,
    pub nb_u_poles: usize,
    pub nb_v_poles: usize,
    /// Row-major `nb_u_poles x nb_v_poles`.
    pub poles: Vec<Pnt>,
}

/// BuildArray: multiplicities, flat knots and Schoenberg parameters for one direction.
fn build_array(degree: i32, knots: &[f64], continuity: i32) -> (Vec<f64>, Vec<i32>, Vec<f64>) {
    let num_curves = knots.len() as i32 - 1;
    let multiplicities = degree - continuity;
    let mut mults = vec![multiplicities; knots.len()];
    mults[0] = degree + 1;
    mults[num_curves as usize] = degree + 1;
    let num_flat_knots = multiplicities * (num_curves - 1) + 2 * degree + 2;
    let mut flat_knots = vec![0.0; num_flat_knots as usize];
    bsplclib::knot_sequence(knots, &mults, degree, false, &mut flat_knots);
    let num_poles = (num_flat_knots - degree - 1) as usize;
    let mut parameters = vec![0.0; num_poles];
    bsplclib::build_schoenberg_points(degree, &flat_knots, &mut parameters);
    (flat_knots, mults, parameters)
}

/// BSplSLib::Interpolate (non-rational): interpolate the V isos, then the U isos.
pub fn bsplslib_interpolate(
    udegree: i32,
    vdegree: i32,
    u_flat_knots: &[f64],
    v_flat_knots: &[f64],
    u_parameters: &[f64],
    v_parameters: &[f64],
    poles: &mut [Pnt],
) -> Result<()> {
    let ulength = u_parameters.len();
    let vlength = v_parameters.len();
    let dimension = 3 * ulength;
    let mut points = vec![0.0; vlength * dimension];
    for ii in 0..vlength {
        for jj in 0..ulength {
            let p = poles[jj * vlength + ii];
            let ll = ii * dimension + 3 * jj;
            points[ll] = p.x();
            points[ll + 1] = p.y();
            points[ll + 2] = p.z();
        }
    }
    bsplclib::interpolate(vdegree, v_flat_knots, v_parameters, &vec![0; vlength], dimension, &mut points)?;
    let dimension2 = vlength * 3;
    let mut iso = vec![0.0; ulength * dimension2];
    for ii in 0..ulength {
        let kk = 3 * ii;
        for jj in 0..vlength {
            let ll = ii * dimension2 + 3 * jj;
            iso[ll] = points[jj * dimension + kk];
            iso[ll + 1] = points[jj * dimension + kk + 1];
            iso[ll + 2] = points[jj * dimension + kk + 2];
        }
    }
    bsplclib::interpolate(udegree, u_flat_knots, u_parameters, &vec![0; ulength], dimension2, &mut iso)?;
    for ii in 0..ulength {
        for jj in 0..vlength {
            let ll = ii * dimension2 + 3 * jj;
            poles[ii * vlength + jj] = Pnt::new(iso[ll], iso[ll + 1], iso[ll + 2]);
        }
    }
    Ok(())
}

impl GridPolynomialToPoles {
    /// Convert_GridPolynomialToPoles(MaxUDegree, MaxVDegree, NumCoeff, Coefficients, PolynomialUIntervals,
    /// PolynomialVIntervals): one patch over its own polynomial intervals.
    pub fn single(max_u_degree: i32, max_v_degree: i32, num_coeff: [i32; 2], coefficients: &[f64], poly_u: [f64; 2], poly_v: [f64; 2]) -> Result<Self> {
        if coefficients.len() as i32 != 3 * (max_u_degree + 1) * (max_v_degree + 1) {
            return Err(Error::Domain("Convert : Wrong Coefficients"));
        }
        let udeg = num_coeff[0] - 1;
        let vdeg = num_coeff[1] - 1;
        if udeg > max_u_degree {
            return Err(Error::Domain("Convert : Incoherence between NumCoeffPerSurface and MaxUDegree"));
        }
        if vdeg > max_v_degree {
            return Err(Error::Domain("Convert : Incoherence between NumCoeffPerSurface and MaxVDegree"));
        }
        Self::perform(udeg, vdeg, 0, 0, max_u_degree, max_v_degree, &[num_coeff], coefficients, poly_u, poly_v, &poly_u, &poly_v)
    }

    /// Convert_GridPolynomialToPoles(NbUSurfaces, NbVSurfaces, UContinuity, VContinuity, MaxUDegree,
    /// MaxVDegree, NumCoeffPerSurface, Coefficients, PolynomialUIntervals, PolynomialVIntervals,
    /// TrueUIntervals, TrueVIntervals).
    pub fn new(
        nb_u_surfaces: i32,
        nb_v_surfaces: i32,
        u_continuity: i32,
        v_continuity: i32,
        max_u_degree: i32,
        max_v_degree: i32,
        num_coeff_per_surface: &[[i32; 2]],
        coefficients: &[f64],
        poly_u: [f64; 2],
        poly_v: [f64; 2],
        true_u: &[f64],
        true_v: &[f64],
    ) -> Result<Self> {
        let real_u = max_u_degree.max(2 * u_continuity + 1);
        let real_v = max_v_degree.max(2 * v_continuity + 1);
        if num_coeff_per_surface.len() as i32 != nb_u_surfaces * nb_v_surfaces {
            return Err(Error::Domain("Convert : Wrong NumCoeffPerSurface"));
        }
        if coefficients.len() as i32 != 3 * nb_u_surfaces * nb_v_surfaces * (real_u + 1) * (real_v + 1) {
            return Err(Error::Domain("Convert : Wrong Coefficients"));
        }
        let mut udeg = 0;
        let mut vdeg = 0;
        for c in num_coeff_per_surface {
            if c[0] > udeg + 1 {
                udeg = c[0] - 1;
            }
            if c[1] > vdeg + 1 {
                vdeg = c[1] - 1;
            }
        }
        if udeg > real_u {
            return Err(Error::Domain("Convert : Incoherence between NumCoeffPerSurface and MaxUDegree"));
        }
        if vdeg > real_v {
            return Err(Error::Domain("Convert : Incoherence between NumCoeffPerSurface and MaxVDegree"));
        }
        Self::perform(udeg, vdeg, u_continuity, v_continuity, real_u, real_v, num_coeff_per_surface, coefficients, poly_u, poly_v, true_u, true_v)
    }

    fn perform(
        udeg: i32,
        vdeg: i32,
        u_continuity: i32,
        v_continuity: i32,
        max_u_degree: i32,
        max_v_degree: i32,
        num_coeff: &[[i32; 2]],
        coefficients: &[f64],
        poly_u: [f64; 2],
        poly_v: [f64; 2],
        true_u: &[f64],
        true_v: &[f64],
    ) -> Result<Self> {
        let u_knots = true_u.to_vec();
        let v_knots = true_v.to_vec();
        let (u_flat, u_mults, u_params) = build_array(udeg, &u_knots, u_continuity);
        let (v_flat, v_mults, v_params) = build_array(vdeg, &v_knots, v_continuity);
        let dimension = 3 * (vdeg + 1) as usize;
        let siz_patch = 3 * (max_u_degree + 1) * (max_v_degree + 1);
        let nu = u_params.len();
        let nv = v_params.len();
        let mut poles = vec![Pnt::default(); nu * nv];
        let mut patch = vec![0.0; (udeg + 1) as usize * dimension];
        let mut digit = [0.0f64; 3];
        let mut patch_indice: i32 = 0;
        let mut uindex = 1usize;
        let nuk = u_knots.len();
        let nvk = v_knots.len();
        for ii in 0..nu {
            while u_params[ii] > true_u[uindex] && uindex < nuk - 1 {
                uindex += 1;
            }
            let mut nvalue = (u_params[ii] - true_u[uindex - 1]) / (true_u[uindex] - true_u[uindex - 1]);
            let uvalue = (1.0 - nvalue) * poly_u[0] + nvalue * poly_u[1];
            let mut vindex = 1usize;
            for jj in 0..nv {
                while v_params[jj] > true_v[vindex] && vindex < nvk - 1 {
                    vindex += 1;
                }
                nvalue = (v_params[jj] - true_v[vindex - 1]) / (true_v[vindex] - true_v[vindex - 1]);
                let vvalue = (1.0 - nvalue) * poly_v[0] + nvalue * poly_v[1];
                let want = (uindex + (nuk - 1) * (vindex - 1)) as i32;
                if patch_indice != want {
                    patch_indice = want;
                    let mut ll = 0usize;
                    let nc = num_coeff[(patch_indice - 1) as usize];
                    for k1 in 1..=nc[0] {
                        let mut pos = (siz_patch * (patch_indice - 1) + 3 * (max_v_degree + 1) * (k1 - 1)) as usize;
                        for _k2 in 1..=nc[1] {
                            patch[ll] = coefficients[pos];
                            patch[ll + 1] = coefficients[pos + 1];
                            patch[ll + 2] = coefficients[pos + 2];
                            ll += 3;
                            pos += 3;
                        }
                    }
                }
                let nc = num_coeff[(patch_indice - 1) as usize];
                plib::eval_poly2var(uvalue, vvalue, 0, 0, nc[0] - 1, nc[1] - 1, 3, &patch, &mut digit);
                poles[ii * nv + jj] = Pnt::new(digit[0], digit[1], digit[2]);
            }
        }
        bsplslib_interpolate(udeg, vdeg, &u_flat, &v_flat, &u_params, &v_params, &mut poles)?;
        Ok(GridPolynomialToPoles {
            u_degree: udeg,
            v_degree: vdeg,
            u_knots,
            v_knots,
            u_mults,
            v_mults,
            u_flat_knots: u_flat,
            v_flat_knots: v_flat,
            nb_u_poles: nu,
            nb_v_poles: nv,
            poles,
        })
    }
}
