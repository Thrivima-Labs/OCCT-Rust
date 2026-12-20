//! Port of `GeomFill_Filling.cxx`, `GeomFill_Stretch.cxx`, `GeomFill_Coons.cxx`,
//! and `GeomFill_Curved.cxx`.

use occt_bspl::bsplclib;
use occt_bspl::plib;
use occt_gp::{Pnt, Vec3};

use crate::{Error, Result};

/// Port of `GeomFill_FillingStyle`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FillingStyle {
    StretchStyle,
    CoonsStyle,
    CurvedStyle,
}

/// Port of `GeomFill_Filling` (poles stored row-major: `poles[i * nb_v + j]`,
/// matching `occt_geom::BSplineSurface` and `BezierSurface`).
#[derive(Clone, Debug, Default)]
pub struct Filling {
    pub(crate) is_rational: bool,
    pub(crate) nb_u: usize,
    pub(crate) nb_v: usize,
    pub(crate) poles: Vec<Pnt>,
    pub(crate) weights: Vec<f64>,
}

impl Filling {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn nb_u_poles(&self) -> usize {
        self.nb_u
    }

    pub fn nb_v_poles(&self) -> usize {
        self.nb_v
    }

    pub fn is_rational(&self) -> bool {
        self.is_rational
    }

    /// 1-based `(i, j)` pole lookup matching OCCT `Poles(i, j)`.
    pub fn pole(&self, i: usize, j: usize) -> Pnt {
        self.poles[(i - 1) * self.nb_v + (j - 1)]
    }

    /// Row-major slice of poles (`nb_u` rows of `nb_v`).
    pub fn poles(&self) -> &[Pnt] {
        &self.poles
    }

    /// Row-major slice of weights (`nb_u` rows of `nb_v`).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    #[inline]
    fn set_pole(&mut self, i: usize, j: usize, p: Pnt) {
        self.poles[(i - 1) * self.nb_v + (j - 1)] = p;
    }

    #[inline]
    fn get_pole(&self, i: usize, j: usize) -> Pnt {
        self.poles[(i - 1) * self.nb_v + (j - 1)]
    }

    #[inline]
    fn set_weight(&mut self, i: usize, j: usize, w: f64) {
        self.weights[(i - 1) * self.nb_v + (j - 1)] = w;
    }
}

/// Port of `GeomFill_Stretch`.
pub fn stretch(p1: &[Pnt], p2: &[Pnt], p3: &[Pnt], p4: &[Pnt]) -> Result<Filling> {
    if p1.len() != p3.len() || p2.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Stretch: opposite boundary lengths differ"));
    }
    let n_pol_u = p1.len();
    let n_pol_v = p2.len();
    let nu = (n_pol_u - 1) as f64;
    let nv = (n_pol_v - 1) as f64;
    let mut f = Filling {
        is_rational: false,
        nb_u: n_pol_u,
        nb_v: n_pol_v,
        poles: vec![Pnt::new(0.0, 0.0, 0.0); n_pol_u * n_pol_v],
        weights: Vec::new(),
    };
    for i in 1..=n_pol_u {
        f.set_pole(i, 1, p1[i - 1]);
        f.set_pole(i, n_pol_v, p3[i - 1]);
    }
    for j in 2..=n_pol_v.saturating_sub(1) {
        let pv = (j - 1) as f64 / nv;
        let pv1 = 1.0 - pv;
        f.set_pole(1, j, p4[j - 1]);
        f.set_pole(n_pol_u, j, p2[j - 1]);
        for i in 2..=n_pol_u.saturating_sub(1) {
            let pu = (i - 1) as f64 / nu;
            let pu1 = 1.0 - pu;
            let mut c = [0.0; 3];
            let a1 = [p1[i - 1].x(), p1[i - 1].y(), p1[i - 1].z()];
            let a3 = [p3[i - 1].x(), p3[i - 1].y(), p3[i - 1].z()];
            let a2 = [p2[j - 1].x(), p2[j - 1].y(), p2[j - 1].z()];
            let a4 = [p4[j - 1].x(), p4[j - 1].y(), p4[j - 1].z()];
            let c1 = [p1[0].x(), p1[0].y(), p1[0].z()];
            let c2 = [p2[0].x(), p2[0].y(), p2[0].z()];
            let c3 = [p3[n_pol_u - 1].x(), p3[n_pol_u - 1].y(), p3[n_pol_u - 1].z()];
            let c4 = [p4[n_pol_v - 1].x(), p4[n_pol_v - 1].y(), p4[n_pol_v - 1].z()];
            for k in 0..3 {
                c[k] = pv1 * a1[k] + pv * a3[k] + pu * a2[k] + pu1 * a4[k]
                    - (pu1 * pv1 * c1[k] + pu * pv1 * c2[k] + pu * pv * c3[k] + pu1 * pv * c4[k]);
            }
            f.set_pole(i, j, Pnt::new(c[0], c[1], c[2]));
        }
    }
    Ok(f)
}

/// Port of rational `GeomFill_Stretch`.
pub fn stretch_rational(
    p1: &[Pnt],
    p2: &[Pnt],
    p3: &[Pnt],
    p4: &[Pnt],
    w1: &[f64],
    w2: &[f64],
    w3: &[f64],
    w4: &[f64],
) -> Result<Filling> {
    if w1.len() != w3.len() || w2.len() != w4.len() {
        return Err(Error::Domain("GeomFill_Stretch: opposite weight lengths differ"));
    }
    if w1.len() != p1.len() || w2.len() != p2.len() || w3.len() != p3.len() || w4.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Stretch: weight/pole length mismatch"));
    }
    let mut f = stretch(p1, p2, p3, p4)?;
    f.is_rational = true;
    let n_pol_u = w1.len();
    let n_pol_v = w2.len();
    let nu = (n_pol_u - 1) as f64;
    let nv = (n_pol_v - 1) as f64;
    f.weights = vec![0.0; n_pol_u * n_pol_v];
    for i in 1..=n_pol_u {
        f.set_weight(i, 1, w1[i - 1]);
        f.set_weight(i, n_pol_v, w3[i - 1]);
    }
    for j in 2..=n_pol_v.saturating_sub(1) {
        let pv = (j - 1) as f64 / nv;
        let pv1 = 1.0 - pv;
        f.set_weight(1, j, w4[j - 1]);
        f.set_weight(n_pol_u, j, w2[j - 1]);
        for i in 2..=n_pol_u.saturating_sub(1) {
            let pu = (i - 1) as f64 / nu;
            let pu1 = 1.0 - pu;
            let w = 0.5 * (pv1 * w1[i - 1] + pv * w3[i - 1] + pu * w2[j - 1] + pu1 * w4[j - 1]);
            f.set_weight(i, j, w);
        }
    }
    Ok(f)
}

/// Port of `GeomFill_Coons`.
pub fn coons(p1: &[Pnt], p2: &[Pnt], p3: &[Pnt], p4: &[Pnt]) -> Result<Filling> {
    if p1.len() != p3.len() || p2.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Coons: opposite boundary lengths differ"));
    }
    let n_pol_u = p1.len();
    let n_pol_v = p2.len();
    let mut f = Filling {
        is_rational: false,
        nb_u: n_pol_u,
        nb_v: n_pol_v,
        poles: vec![Pnt::new(0.0, 0.0, 0.0); n_pol_u * n_pol_v],
        weights: Vec::new(),
    };
    for i in 1..=n_pol_u {
        f.set_pole(i, 1, p1[i - 1]);
        f.set_pole(i, n_pol_v, p3[i - 1]);
    }
    for i in 1..=n_pol_v {
        f.set_pole(1, i, p2[i - 1]);
        f.set_pole(n_pol_u, i, p4[i - 1]);
    }
    let coef = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -3.0, 3.0, 0.0, 2.0, -2.0, 0.0];
    let mut pole = [0.0f64; 12];
    plib::coefficients_poles(3, &coef, None, &mut pole, None);
    let pole_pnts = [
        Pnt::new(pole[0], pole[1], pole[2]),
        Pnt::new(pole[3], pole[4], pole[5]),
        Pnt::new(pole[6], pole[7], pole[8]),
        Pnt::new(pole[9], pole[10], pole[11]),
    ];
    let coef_u: Vec<Pnt> = if n_pol_u > 4 {
        let mut cu = vec![Pnt::new(0.0, 0.0, 0.0); n_pol_u];
        bsplclib::bezier_increase_degree::<Pnt, 3>(
            (n_pol_u - 1) as i32,
            &pole_pnts,
            None,
            &mut cu,
            None,
        );
        cu
    } else {
        pole_pnts[..n_pol_u].to_vec()
    };
    let coef_v: Vec<Pnt> = if n_pol_v > 4 {
        let mut cv = vec![Pnt::new(0.0, 0.0, 0.0); n_pol_v];
        bsplclib::bezier_increase_degree::<Pnt, 3>(
            (n_pol_v - 1) as i32,
            &pole_pnts,
            None,
            &mut cv,
            None,
        );
        cv
    } else {
        pole_pnts[..n_pol_v].to_vec()
    };
    for j in 2..n_pol_v {
        let fv = coef_v[j - 1].x();
        let gv = coef_v[j - 1].y();
        for i in 2..n_pol_u {
            let fu = coef_u[i - 1].x();
            let gu = coef_u[i - 1].y();
            let p_i1 = { let p = f.get_pole(i, 1); [p.x(), p.y(), p.z()] };
            let p_in = { let p = f.get_pole(i, n_pol_v); [p.x(), p.y(), p.z()] };
            let p_1j = { let p = f.get_pole(1, j); [p.x(), p.y(), p.z()] };
            let p_nj = { let p = f.get_pole(n_pol_u, j); [p.x(), p.y(), p.z()] };
            let p_11 = { let p = f.get_pole(1, 1); [p.x(), p.y(), p.z()] };
            let p_1n = { let p = f.get_pole(1, n_pol_v); [p.x(), p.y(), p.z()] };
            let p_n1 = { let p = f.get_pole(n_pol_u, 1); [p.x(), p.y(), p.z()] };
            let p_nn = { let p = f.get_pole(n_pol_u, n_pol_v); [p.x(), p.y(), p.z()] };
            let mut c = [0.0; 3];
            for k in 0..3 {
                c[k] = fv * p_i1[k] + gv * p_in[k] + fu * p_1j[k] + gu * p_nj[k]
                    - fu * fv * p_11[k]
                    - fu * gv * p_1n[k]
                    - gu * fv * p_n1[k]
                    - gu * gv * p_nn[k];
            }
            f.set_pole(i, j, Pnt::new(c[0], c[1], c[2]));
        }
    }
    Ok(f)
}

/// Port of rational `GeomFill_Coons`.
pub fn coons_rational(
    p1: &[Pnt],
    p2: &[Pnt],
    p3: &[Pnt],
    p4: &[Pnt],
    w1: &[f64],
    w2: &[f64],
    w3: &[f64],
    w4: &[f64],
) -> Result<Filling> {
    if w1.len() != w3.len() || w2.len() != w4.len() {
        return Err(Error::Domain("GeomFill_Coons: opposite weight lengths differ"));
    }
    if w1.len() != p1.len() || w2.len() != p2.len() || w3.len() != p3.len() || w4.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Coons: weight/pole length mismatch"));
    }
    let mut f = coons(p1, p2, p3, p4)?;
    f.is_rational = true;
    let n_pol_u = w1.len();
    let n_pol_v = w2.len();
    let nu = (n_pol_u - 1) as f64;
    let nv = (n_pol_v - 1) as f64;
    f.weights = vec![0.0; n_pol_u * n_pol_v];
    for i in 1..=n_pol_u {
        f.set_weight(i, 1, w1[i - 1]);
        f.set_weight(i, n_pol_v, w3[i - 1]);
    }
    for j in 2..=n_pol_v.saturating_sub(1) {
        let pv = (j - 1) as f64 / nv;
        let pv1 = 1.0 - pv;
        f.set_weight(1, j, w4[j - 1]);
        f.set_weight(n_pol_u, j, w2[j - 1]);
        for i in 2..=n_pol_u.saturating_sub(1) {
            let pu = (i - 1) as f64 / nu;
            let pu1 = 1.0 - pu;
            let w = pv1 * w1[i - 1] + pv * w3[i - 1] + pu * w2[j - 1] + pu1 * w4[j - 1]
                - (pu1 * pv1 * w1[0]
                    + pu * pv1 * w2[0]
                    + pu * pv * w3[n_pol_u - 1]
                    + pu1 * pv * w4[n_pol_v - 1]);
            f.set_weight(i, j, w);
        }
    }
    Ok(f)
}

/// Port of 4-curve `GeomFill_Curved`.
pub fn curved(p1: &[Pnt], p2: &[Pnt], p3: &[Pnt], p4: &[Pnt]) -> Result<Filling> {
    if p1.len() != p3.len() || p2.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Curved: opposite boundary lengths differ"));
    }
    let n_pol_u = p1.len();
    let n_pol_v = p2.len();
    let nu = (n_pol_u - 1) as f64;
    let nv = (n_pol_v - 1) as f64;
    let mut f = Filling {
        is_rational: false,
        nb_u: n_pol_u,
        nb_v: n_pol_v,
        poles: vec![Pnt::new(0.0, 0.0, 0.0); n_pol_u * n_pol_v],
        weights: Vec::new(),
    };
    for i in 1..=n_pol_u {
        f.set_pole(i, 1, p1[i - 1]);
        f.set_pole(i, n_pol_v, p3[i - 1]);
    }
    for j in 2..=n_pol_v.saturating_sub(1) {
        let mut pv = (j - 1) as f64 / nv;
        let mut pv1 = 1.0 - pv;
        pv /= 2.0;
        pv1 /= 2.0;
        f.set_pole(1, j, p4[j - 1]);
        f.set_pole(n_pol_u, j, p2[j - 1]);
        for i in 2..=n_pol_u.saturating_sub(1) {
            let mut pu = (i - 1) as f64 / nu;
            let mut pu1 = 1.0 - pu;
            pu /= 2.0;
            pu1 /= 2.0;
            let a1 = [p1[i - 1].x(), p1[i - 1].y(), p1[i - 1].z()];
            let a3 = [p3[i - 1].x(), p3[i - 1].y(), p3[i - 1].z()];
            let a2 = [p2[j - 1].x(), p2[j - 1].y(), p2[j - 1].z()];
            let a4 = [p4[j - 1].x(), p4[j - 1].y(), p4[j - 1].z()];
            f.set_pole(
                i,
                j,
                Pnt::new(
                    pv1 * a1[0] + pv * a3[0] + pu * a2[0] + pu1 * a4[0],
                    pv1 * a1[1] + pv * a3[1] + pu * a2[1] + pu1 * a4[1],
                    pv1 * a1[2] + pv * a3[2] + pu * a2[2] + pu1 * a4[2],
                ),
            );
        }
    }
    Ok(f)
}

/// Port of rational 4-curve `GeomFill_Curved`.
pub fn curved_rational(
    p1: &[Pnt],
    p2: &[Pnt],
    p3: &[Pnt],
    p4: &[Pnt],
    w1: &[f64],
    w2: &[f64],
    w3: &[f64],
    w4: &[f64],
) -> Result<Filling> {
    if w1.len() != w3.len() || w2.len() != w4.len() {
        return Err(Error::Domain("GeomFill_Curved: opposite weight lengths differ"));
    }
    if w1.len() != p1.len() || w2.len() != p2.len() || w3.len() != p3.len() || w4.len() != p4.len() {
        return Err(Error::Domain("GeomFill_Curved: weight/pole length mismatch"));
    }
    let mut f = curved(p1, p2, p3, p4)?;
    f.is_rational = true;
    let n_pol_u = w1.len();
    let n_pol_v = w2.len();
    let nu = (n_pol_u - 1) as f64;
    let nv = (n_pol_v - 1) as f64;
    f.weights = vec![0.0; n_pol_u * n_pol_v];
    for i in 1..=n_pol_u {
        f.set_weight(i, 1, w1[i - 1]);
        f.set_weight(i, n_pol_v, w3[i - 1]);
    }
    for j in 2..=n_pol_v.saturating_sub(1) {
        let mut pv = (j - 1) as f64 / nv;
        let mut pv1 = 1.0 - pv;
        pv /= 2.0;
        pv1 /= 2.0;
        f.set_weight(1, j, w4[j - 1]);
        f.set_weight(n_pol_u, j, w2[j - 1]);
        for i in 2..=n_pol_u.saturating_sub(1) {
            let mut pu = (i - 1) as f64 / nu;
            let mut pu1 = 1.0 - pu;
            pu /= 2.0;
            pu1 /= 2.0;
            let w = pv1 * w1[i - 1] + pv * w3[i - 1] + pu * w2[j - 1] + pu1 * w4[j - 1];
            f.set_weight(i, j, w);
        }
    }
    Ok(f)
}

/// Port of 2-curve `GeomFill_Curved`.
pub fn curved2(p1: &[Pnt], p2: &[Pnt]) -> Result<Filling> {
    let n_pol_u = p1.len();
    let n_pol_v = p2.len();
    let mut f = Filling {
        is_rational: false,
        nb_u: n_pol_u,
        nb_v: n_pol_v,
        poles: vec![Pnt::new(0.0, 0.0, 0.0); n_pol_u * n_pol_v],
        weights: Vec::new(),
    };
    for j in 1..=n_pol_v {
        let tra = Vec3::from_points(&p2[0], &p2[j - 1]);
        for i in 1..=n_pol_u {
            f.set_pole(i, j, p1[i - 1].translated(&tra));
        }
    }
    Ok(f)
}

/// Port of rational 2-curve `GeomFill_Curved`.
pub fn curved2_rational(p1: &[Pnt], p2: &[Pnt], w1: &[f64], w2: &[f64]) -> Result<Filling> {
    let mut f = curved2(p1, p2)?;
    f.is_rational = true;
    let n_pol_u = w1.len();
    let n_pol_v = w2.len();
    f.weights = vec![0.0; n_pol_u * n_pol_v];
    for j in 1..=n_pol_v {
        let factor = w2[j - 1] / w1[0];
        for i in 1..=n_pol_u {
            f.set_weight(i, j, w1[i - 1] * factor);
        }
    }
    Ok(f)
}
