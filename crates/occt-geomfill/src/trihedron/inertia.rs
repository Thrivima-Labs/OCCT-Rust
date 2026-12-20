//! Private port of `GeomLib::Inertia` and `GeomLib::AxeOfInertia` (`GeomLib.cxx:1975-2121`).
//! Follow-up: move to `occt-approx2::geomlib`.

use occt_gp::{Ax2, Dir, Pnt, XYZ};
use occt_math::linalg::Jacobi;
use occt_math::Matrix;

use crate::Result;

/// Port of `GeomLib::Inertia`.
pub(crate) fn inertia(points: &[Pnt]) -> Result<(Pnt, Dir, Dir, f64, f64, f64)> {
    let nb = points.len();
    let mut gb = XYZ::new(0.0, 0.0, 0.0);
    for p in points {
        gb += p.xyz();
    }
    gb.divide(nb as f64);

    let mut m = Matrix::new(1, 3, 1, 3);
    m.init(0.0);
    for p in points {
        let mut diff = XYZ::default();
        diff.set_linear_form_a1_xyz2(-1.0, p.xyz(), gb);
        *m.value_mut(1, 1) += diff.x() * diff.x();
        *m.value_mut(2, 2) += diff.y() * diff.y();
        *m.value_mut(3, 3) += diff.z() * diff.z();
        *m.value_mut(1, 2) += diff.x() * diff.y();
        *m.value_mut(1, 3) += diff.x() * diff.z();
        *m.value_mut(2, 3) += diff.y() * diff.z();
    }
    *m.value_mut(2, 1) = m.value(1, 2);
    *m.value_mut(3, 1) = m.value(1, 3);
    *m.value_mut(3, 2) = m.value(2, 3);
    m.divide(nb as f64)?;

    let j = Jacobi::new(&m)?;
    let vals = j.values()?;
    let n1 = vals.value(1);
    let n2 = vals.value(2);
    let n3 = vals.value(3);

    let r1 = n1.min(n2).min(n3);
    let (m1, m2, m3) = if r1 == n1 {
        let r2 = n2.min(n3);
        if r2 == n2 { (1, 2, 3) } else { (1, 3, 2) }
    } else if r1 == n2 {
        let r2 = n1.min(n3);
        if r2 == n1 { (2, 1, 3) } else { (2, 3, 1) }
    } else {
        let r2 = n1.min(n2);
        if r2 == n1 { (3, 1, 2) } else { (3, 2, 1) }
    };

    let v2 = j.vector(m2)?;
    let v3 = j.vector(m3)?;
    let bary = Pnt::from_xyz(gb);
    let xdir = Dir::new(v3.value(1), v3.value(2), v3.value(3))?;
    let ydir = Dir::new(v2.value(1), v2.value(2), v2.value(3))?;
    let zgap = vals.value(m1).abs().sqrt();
    let ygap = vals.value(m2).abs().sqrt();
    let xgap = vals.value(m3).abs().sqrt();
    Ok((bary, xdir, ydir, xgap, ygap, zgap))
}

/// Port of `GeomLib::AxeOfInertia`.
pub(crate) fn axe_of_inertia(points: &[Pnt], tol: f64) -> Result<(Ax2, bool)> {
    let (bary, ox, mut oy, _gx, gy, _gz) = inertia(points)?;
    let is_singular = if gy * points.len() as f64 <= tol {
        let axe = Ax2::from_pnt_dir(bary, ox);
        oy = *axe.x_direction();
        true
    } else {
        false
    };
    let oz = ox.crossed(&oy)?;
    let axe = Ax2::new(bary, oz, ox)?;
    Ok((axe, is_singular))
}
