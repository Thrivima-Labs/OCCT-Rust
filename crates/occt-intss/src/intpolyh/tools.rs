//! Port of IntPolyh_Tools (sampling, deflection, points with normals) and of the part of
//! IntCurveSurface_ThePolyhedronOfHInter (with IntCurveSurface_PolyhedronUtils.pxx) that
//! IntPolyh_Tools::ComputeDeflection uses: the grid, ComputeMaxDeflection and DeflectionOverEstimation.

use super::grid_eval;
use super::types::{ArrayOfPointNormal, PointNormal};
use crate::adaptor::Surface;
use crate::Result;
use occt_geom::SurfaceType;
use occt_gp::{gp, precision, Pnt, Vec3};

/// IntPolyh_Tools::IsEnlargePossible: (U, V) enlargeable for B-spline and Bezier surfaces that are neither
/// closed nor periodic and have finite bounds.
pub fn is_enlarge_possible(s: &Surface) -> Result<(bool, bool)> {
    let mut ue = false;
    let mut ve = false;
    let ty = s.get_type()?;
    if ty == SurfaceType::BSplineSurface || ty == SurfaceType::BezierSurface {
        if !s.is_u_closed()? && !s.is_u_periodic()? {
            if !precision::is_infinite(s.first_u_parameter()) && !precision::is_infinite(s.last_u_parameter()) {
                ue = true;
            }
        }
        if !s.is_v_closed()? && !s.is_v_periodic()? {
            if !precision::is_infinite(s.first_v_parameter()) && !precision::is_infinite(s.last_v_parameter()) {
                ve = true;
            }
        }
    }
    Ok((ue, ve))
}

/// IntPolyh_Tools::MakeSampling: `nbsu` x `nbsv` uniform parameters over the surface's bounds (enlarged by 1%
/// on each side when `enlarge_zone` and the surface allows it), the last one set to the bound exactly.
pub fn make_sampling(s: &Surface, nbsu: i32, nbsv: i32, enlarge_zone: bool) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut u0 = s.first_u_parameter();
    let mut u1 = s.last_u_parameter();
    let mut v0 = s.first_v_parameter();
    let mut v1 = s.last_v_parameter();
    if enlarge_zone {
        let (eu, ev) = is_enlarge_possible(s)?;
        if eu {
            let du = 0.01 * (u1 - u0).abs();
            u0 -= du;
            u1 += du;
        }
        if ev {
            let dv = 0.01 * (v1 - v0).abs();
            v0 -= dv;
            v1 += dv;
        }
    }
    let nu1 = nbsu - 1;
    let nv1 = nbsv - 1;
    let du = (u1 - u0) / nu1 as f64;
    let dv = (v1 - v0) / nv1 as f64;
    let mut up = Vec::with_capacity(nbsu.max(0) as usize);
    for i in 0..nbsu {
        let mut u = u0 + i as f64 * du;
        if i == nu1 {
            u = u1;
        }
        up.push(u);
    }
    let mut vp = Vec::with_capacity(nbsv.max(0) as usize);
    for i in 0..nbsv {
        let mut v = v0 + i as f64 * dv;
        if i == nv1 {
            v = v1;
        }
        vp.push(v);
    }
    Ok((up, vp))
}

const THE_MIN_EDGE_LENGTH_SQUARED: f64 = 1e-15;
const THE_MIN_DEFLECTION: f64 = 0.0001;

/// IntCurveSurface_PolyhedronUtils::ComputeDeflectionWithCenter
fn deflection_with_center(p1: &Pnt, p2: &Pnt, p3: &Pnt, c: &Pnt) -> f64 {
    if p1.square_distance(p2) <= THE_MIN_EDGE_LENGTH_SQUARED {
        return 0.0;
    }
    if p1.square_distance(p3) <= THE_MIN_EDGE_LENGTH_SQUARED {
        return 0.0;
    }
    if p2.square_distance(p3) <= THE_MIN_EDGE_LENGTH_SQUARED {
        return 0.0;
    }
    let x1 = p2.xyz().subtracted(p1.xyz());
    let x2 = p3.xyz().subtracted(p2.xyz());
    let x3 = p1.xyz().subtracted(p3.xyz());
    let n = x1.crossed(x2).added(x2.crossed(x3)).added(x3.crossed(x1));
    let mut nv = Vec3(n);
    let len = nv.magnitude();
    if len < gp::resolution() {
        return 0.0;
    }
    nv.divide(len);
    let p1p = Vec3(c.xyz().subtracted(p1.xyz()));
    p1p.dot(&nv).abs()
}

/// IntPolyh_Tools::ComputeDeflection: IntCurveSurface_ThePolyhedronOfHInter(S, U, V).DeflectionOverEstimation(),
/// i.e. max(1.2 * the largest distance from a triangle's parametric centre on the surface to its plane, 1e-4).
pub fn compute_deflection(s: &Surface, upars: &[f64], vpars: &[f64]) -> Result<f64> {
    // nbdeltaU/V = Length - 1 (OCCT's check for fewer than 2 values is compiled out of the release build).
    let ndu = upars.len() as i32 - 1;
    let ndv = vpars.len() as i32 - 1;
    let grid = grid_eval::surface_grid(s, upars, vpars)?;
    // The polyhedron's 1-based point arrays: Index = i1 * (ndv + 1) + i2 + 1.
    let pt = |index: i32| -> (Pnt, f64, f64) {
        let k = index - 1;
        let i1 = k / (ndv + 1);
        let i2 = k % (ndv + 1);
        (grid.value(i1 as usize + 1, i2 as usize + 1), upars[i1 as usize], vpars[i2 as usize])
    };
    let nbt = ndu * ndv * 2;
    let mut tol = 0.0;
    if nbt > 0 {
        for i in 1..=nbt {
            let line = 1 + ((i - 1) / (ndv * 2));
            let colon = 1 + ((i - 1) % (ndv * 2));
            let colpnt = (colon + 1) / 2;
            let i1 = (line - 1) * (ndv + 1) + colpnt;
            let i2 = line * (ndv + 1) + colpnt + ((colon - 1) % 2);
            let i3 = (line - 1 + (colon % 2)) * (ndv + 1) + colpnt + 1;
            let (p1, u1, v1) = pt(i1);
            let (p2, u2, v2) = pt(i2);
            let (p3, u3, v3) = pt(i3);
            let uc = (u1 + u2 + u3) / 3.0;
            let vc = (v1 + v2 + v3) / 3.0;
            let c = s.d0(uc, vc)?;
            let t1 = deflection_with_center(&p1, &p2, &p3, &c);
            if t1 > tol {
                tol = t1;
            }
        }
    }
    let flec = tol * 1.2;
    Ok(if flec < THE_MIN_DEFLECTION { THE_MIN_DEFLECTION } else { flec })
}

/// IntPolyh_Tools::FillArrayOfPointNormal: the surface points of the grid with their unit normals (zero where
/// the normal vanishes), U-major.
pub fn fill_array_of_point_normal(s: &Surface, upars: &[f64], vpars: &[f64], out: &mut ArrayOfPointNormal) -> Result<()> {
    let nu = upars.len() as i32;
    let nv = vpars.len() as i32;
    let mut cnt = 0;
    out.init(nu * nv);
    for &u in upars {
        for &v in vpars {
            let d = s.d1(u, v)?;
            let mut n = d.d1u.crossed(&d.d1v);
            let len = n.magnitude();
            if len > gp::resolution() {
                n.divide(len);
            } else {
                n.set_coord(0.0, 0.0, 0.0);
            }
            out[cnt] = PointNormal { point: d.p, normal: n };
            cnt += 1;
        }
    }
    out.set_nb_items(cnt);
    Ok(())
}
