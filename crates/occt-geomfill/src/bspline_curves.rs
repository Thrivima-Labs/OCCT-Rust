//! Port of `GeomFill_BSplineCurves.cxx`.

use occt_bspl::bsplclib;
use occt_geom::{BSplineCurve, BSplineSurface, GeomCurve};
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::Pnt;

use crate::filling::{
    coons, coons_rational, curved, curved2, curved2_rational, curved_rational, stretch,
    stretch_rational, FillingStyle,
};
use crate::{Error, Result};

fn arrange(
    c1: &BSplineCurve,
    c2: &BSplineCurve,
    c3: &BSplineCurve,
    c4: &BSplineCurve,
    tol: f64,
) -> Option<[BSplineCurve; 4]> {
    let mut gc = [c1.clone(), c2.clone(), c3.clone(), c4.clone()];
    for i in 1..=3 {
        let mut trouve = false;
        let prev_end = gc[i - 1].end_point();
        // Search for a degenerated curve matching last endpoint first
        for j in i..=3 {
            if gc[j].start_point().distance(&gc[j].end_point()) < tol
                && gc[j].start_point().distance(&prev_end) < tol
            {
                gc.swap(i, j);
                trouve = true;
                break;
            }
        }
        if !trouve {
            for j in i..=3 {
                if gc[j].start_point().distance(&prev_end) < tol {
                    gc.swap(i, j);
                    trouve = true;
                    break;
                } else if gc[j].end_point().distance(&prev_end) < tol {
                    gc[j].reverse();
                    gc.swap(i, j);
                    trouve = true;
                    break;
                }
            }
        }
        if !trouve {
            return None;
        }
    }
    gc[2].reverse();
    gc[3].reverse();
    Some(gc)
}

fn set_same_distribution(c1: &mut BSplineCurve, c2: &mut BSplineCurve) -> Result<usize> {
    let mut k1 = c1.knots().to_vec();
    let m1 = c1.multiplicities().to_vec();
    let mut k2 = c2.knots().to_vec();
    let m2 = c2.multiplicities().to_vec();
    let k11 = k1[0];
    let k12 = k1[k1.len() - 1];
    let k21 = k2[0];
    let k22 = k2[k2.len() - 1];

    if (k12 - k11) > (k22 - k21) {
        bsplclib::reparametrize(k11, k12, &mut k2);
        c2.set_knots(&k2)?;
    } else if (k12 - k11) < (k22 - k21) {
        bsplclib::reparametrize(k21, k22, &mut k1);
        c1.set_knots(&k1)?;
    } else if (k12 - k11).abs() > p_confusion() {
        bsplclib::reparametrize(k11, k12, &mut k2);
        c2.set_knots(&k2)?;
    }

    let (np, nk) = bsplclib::prepare_insert_knots(
        c1.degree(),
        false,
        &k1,
        &m1,
        &k2,
        Some(&m2),
        p_confusion(),
        false,
    )
    .ok_or(Error::Construction("GeomFill_BSplineCurves::SetSameDistribution"))?;
    let np = np as usize;
    let nk = nk as usize;

    let mut new_p = vec![Pnt::new(0.0, 0.0, 0.0); np];
    let mut new_w = vec![1.0; np];
    let mut new_k = vec![0.0; nk];
    let mut new_m = vec![0i32; nk];
    let w1 = c1.weights();
    bsplclib::insert_knots_poles::<Pnt, 3>(
        c1.degree(),
        false,
        c1.poles(),
        Some(&w1),
        &k1,
        &m1,
        &k2,
        Some(&m2),
        &mut new_p,
        Some(&mut new_w),
        &mut new_k,
        &mut new_m,
        p_confusion(),
        false,
    );
    *c1 = if c1.is_rational() {
        BSplineCurve::new_rational(new_p, new_w, new_k, new_m, c1.degree(), false, false)?
    } else {
        BSplineCurve::new(new_p, new_k, new_m, c1.degree(), false)?
    };

    let mut new_p = vec![Pnt::new(0.0, 0.0, 0.0); np];
    let mut new_w = vec![1.0; np];
    let mut new_k = vec![0.0; nk];
    let mut new_m = vec![0i32; nk];
    let w2 = c2.weights();
    bsplclib::insert_knots_poles::<Pnt, 3>(
        c2.degree(),
        false,
        c2.poles(),
        Some(&w2),
        &k2,
        &m2,
        &k1,
        Some(&m1),
        &mut new_p,
        Some(&mut new_w),
        &mut new_k,
        &mut new_m,
        p_confusion(),
        false,
    );
    *c2 = if c2.is_rational() {
        BSplineCurve::new_rational(new_p, new_w, new_k, new_m, c2.degree(), false, false)?
    } else {
        BSplineCurve::new(new_p, new_k, new_m, c2.degree(), false)?
    };
    Ok(c1.nb_poles() as usize)
}

/// Port of `GeomFill_BSplineCurves`.
#[derive(Clone, Debug)]
pub struct GeomFillBSplineCurves {
    surface: Option<BSplineSurface>,
}

impl GeomFillBSplineCurves {
    pub fn surface(&self) -> Option<&BSplineSurface> {
        self.surface.as_ref()
    }

    pub fn into_surface(self) -> Option<BSplineSurface> {
        self.surface
    }

    pub fn from_4(
        c1: &BSplineCurve,
        c2: &BSplineCurve,
        c3: &BSplineCurve,
        c4: &BSplineCurve,
        style: FillingStyle,
    ) -> Result<Self> {
        let tol = confusion();
        let mut cc = arrange(c1, c2, c3, c4, tol)
            .ok_or(Error::Construction("GeomFill_BSplineCurves: Courbes non jointives"))?;
        let deg_u = cc[0].degree().max(cc[2].degree());
        let deg_v = cc[1].degree().max(cc[3].degree());
        if cc[0].degree() < deg_u {
            cc[0].increase_degree(deg_u)?;
        }
        if cc[1].degree() < deg_v {
            cc[1].increase_degree(deg_v)?;
        }
        if cc[2].degree() < deg_u {
            cc[2].increase_degree(deg_u)?;
        }
        if cc[3].degree() < deg_v {
            cc[3].increase_degree(deg_v)?;
        }
        let (mut cc1, mut cc2, mut cc3, mut cc4) = {
            let [a, b, c, d] = cc;
            (a, b, c, d)
        };
        let nb_u_poles = set_same_distribution(&mut cc1, &mut cc3)?;
        let nb_v_poles = set_same_distribution(&mut cc2, &mut cc4)?;
        if style == FillingStyle::CoonsStyle && (nb_u_poles < 4 || nb_v_poles < 4) {
            return Err(Error::Construction("GeomFill_BSplineCurves: invalid filling style"));
        }
        let is_rat =
            cc1.is_rational() || cc2.is_rational() || cc3.is_rational() || cc4.is_rational();
        let p1 = cc1.poles();
        let p2 = cc2.poles();
        let p3 = cc3.poles();
        let p4 = cc4.poles();
        let caro = if is_rat {
            let w1 = cc1.weights();
            let w2 = cc2.weights();
            let w3 = cc3.weights();
            let w4 = cc4.weights();
            match style {
                FillingStyle::StretchStyle => stretch_rational(p1, p2, p3, p4, &w1, &w2, &w3, &w4)?,
                FillingStyle::CoonsStyle => coons_rational(p1, p4, p3, p2, &w1, &w4, &w3, &w2)?,
                FillingStyle::CurvedStyle => curved_rational(p1, p2, p3, p4, &w1, &w2, &w3, &w4)?,
            }
        } else {
            match style {
                FillingStyle::StretchStyle => stretch(p1, p2, p3, p4)?,
                FillingStyle::CoonsStyle => coons(p1, p4, p3, p2)?,
                FillingStyle::CurvedStyle => curved(p1, p2, p3, p4)?,
            }
        };
        let uknots = cc1.knots().to_vec();
        let umults = cc1.multiplicities().to_vec();
        let vknots = cc2.knots().to_vec();
        let vmults = cc2.multiplicities().to_vec();
        let surf = if caro.is_rational() {
            BSplineSurface::new_rational(
                &caro.poles,
                &caro.weights,
                caro.nb_v,
                &uknots,
                &vknots,
                &umults,
                &vmults,
                cc1.degree(),
                cc2.degree(),
                false,
                false,
            )?
        } else {
            BSplineSurface::new(
                &caro.poles,
                caro.nb_v,
                &uknots,
                &vknots,
                &umults,
                &vmults,
                cc1.degree(),
                cc2.degree(),
                false,
                false,
            )?
        };
        Ok(Self {
            surface: Some(surf),
        })
    }

    pub fn from_3(
        c1: &BSplineCurve,
        c2: &BSplineCurve,
        c3: &BSplineCurve,
        style: FillingStyle,
    ) -> Result<Self> {
        let tol2 = confusion() * confusion();
        let p0 = if c1.start_point().square_distance(&c2.start_point()) > tol2
            && c1.start_point().square_distance(&c2.end_point()) > tol2
        {
            c1.start_point()
        } else {
            c1.end_point()
        };
        let p1 = if c3.start_point().square_distance(&c2.start_point()) > tol2
            && c3.start_point().square_distance(&c2.end_point()) > tol2
        {
            c3.start_point()
        } else {
            c3.end_point()
        };
        let k0 = c2.knot(c2.first_u_knot_index())?;
        let k1 = c2.knot(c2.last_u_knot_index())?;
        let c4 = BSplineCurve::new(vec![p0, p1], vec![k0, k1], vec![2, 2], 1, false)?;
        Self::from_4(c1, c2, c3, &c4, style)
    }

    /// Note: mirrors OCCT quirk where `CurvedStyle` with `CC1->EndPoint() == CC2->StartPoint()`
    /// reverses `c1` instead of the local copy `cc1`.
    pub fn from_2(
        c1: &mut BSplineCurve,
        c2: &BSplineCurve,
        style: FillingStyle,
    ) -> Result<Self> {
        let mut cc1 = c1.clone();
        let mut cc2 = c2.clone();
        let deg1 = cc1.degree();
        let deg2 = cc2.degree();
        let is_rat = cc1.is_rational() || cc2.is_rational();
        if style != FillingStyle::CurvedStyle {
            let deg_u = deg1.max(deg2);
            if cc1.degree() < deg_u {
                cc1.increase_degree(deg_u)?;
            }
            if cc2.degree() < deg_u {
                cc2.increase_degree(deg_u)?;
            }
            let np = set_same_distribution(&mut cc1, &mut cc2)?;
            let mut poles = Vec::with_capacity(np * 2);
            for i in 0..np {
                poles.push(cc1.poles()[i]);
                poles.push(cc2.poles()[i]);
            }
            let uknots = cc1.knots().to_vec();
            let umults = cc1.multiplicities().to_vec();
            let vknots = vec![0.0, 1.0];
            let vmults = vec![2, 2];
            let surf = if is_rat {
                let w1 = cc1.weights();
                let w2 = cc2.weights();
                let mut weights = Vec::with_capacity(np * 2);
                for i in 0..np {
                    weights.push(w1[i]);
                    weights.push(w2[i]);
                }
                BSplineSurface::new_rational(
                    &poles,
                    &weights,
                    2,
                    &uknots,
                    &vknots,
                    &umults,
                    &vmults,
                    cc1.degree(),
                    1,
                    cc1.is_periodic(),
                    false,
                )?
            } else {
                BSplineSurface::new(
                    &poles,
                    2,
                    &uknots,
                    &vknots,
                    &umults,
                    &vmults,
                    cc1.degree(),
                    1,
                    false,
                    false,
                )?
            };
            Ok(Self {
                surface: Some(surf),
            })
        } else {
            let eps = confusion();
            let ok = if cc1.start_point().is_equal(&cc2.start_point(), eps) {
                true
            } else if cc1.start_point().is_equal(&cc2.end_point(), eps) {
                cc2.reverse();
                true
            } else if cc1.end_point().is_equal(&cc2.start_point(), eps) {
                // Faithful OCCT quirk: reverses C1 (caller's curve), not CC1!
                c1.reverse();
                true
            } else if cc1.end_point().is_equal(&cc2.end_point(), eps) {
                cc1.reverse();
                cc2.reverse();
                true
            } else {
                false
            };
            if !ok {
                return Err(Error::OutOfRange("GeomFill_BSplineCurves: Courbes non jointives"));
            }
            let caro = if is_rat {
                curved2_rational(cc1.poles(), cc2.poles(), &cc1.weights(), &cc2.weights())?
            } else {
                curved2(cc1.poles(), cc2.poles())?
            };
            let uknots = cc1.knots().to_vec();
            let umults = cc1.multiplicities().to_vec();
            let vknots = cc2.knots().to_vec();
            let vmults = cc2.multiplicities().to_vec();
            let surf = if caro.is_rational() {
                BSplineSurface::new_rational(
                    &caro.poles,
                    &caro.weights,
                    caro.nb_v,
                    &uknots,
                    &vknots,
                    &umults,
                    &vmults,
                    deg1,
                    deg2,
                    false,
                    false,
                )?
            } else {
                BSplineSurface::new(
                    &caro.poles, caro.nb_v, &uknots, &vknots, &umults, &vmults, deg1, deg2, false, false,
                )?
            };
            Ok(Self {
                surface: Some(surf),
            })
        }
    }
}
