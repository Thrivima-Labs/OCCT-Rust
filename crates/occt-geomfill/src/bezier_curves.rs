//! Port of `GeomFill_BezierCurves.cxx`.

use occt_geom::{BezierCurve, BezierSurface, GeomCurve};
use occt_gp::precision::confusion;

use crate::filling::{
    coons, coons_rational, curved, curved2, curved2_rational, curved_rational, stretch,
    stretch_rational, FillingStyle,
};
use crate::{Error, Result};

fn set_same_weights(w1: &[f64], w2: &mut [f64], w3: &mut [f64], w4: &mut [f64]) {
    let eps = confusion();
    let nu = w1.len();
    let nv = w2.len();
    let a = (w1[0] * w2[0]) / (w1[nu - 1] * w2[nv - 1]);
    let b = (w3[0] * w4[0]) / (w3[nu - 1] * w4[nv - 1]);
    let alfa = w1[nu - 1] / w2[0];
    for v in w2.iter_mut() {
        *v *= alfa;
    }
    let beta = w2[nv - 1] / w3[nu - 1];
    for v in w3.iter_mut() {
        *v *= beta;
    }
    let gamma = w3[0] / w4[nv - 1];
    for v in w4.iter_mut() {
        *v *= gamma;
    }
    if (a - b).abs() > eps {
        let w = (w1[0] / w4[0]).powf(1.0 / (nv - 1) as f64);
        let mut x = w;
        for i in (0..nv - 1).rev() {
            w4[i] *= x;
            x *= w;
        }
    }
}

fn arrange(
    c1: &BezierCurve,
    c2: &BezierCurve,
    c3: &BezierCurve,
    c4: &BezierCurve,
    tol: f64,
) -> Option<[BezierCurve; 4]> {
    let mut gc = [c1.clone(), c2.clone(), c3.clone(), c4.clone()];
    for i in 1..=3 {
        let mut trouve = false;
        let prev_end = gc[i - 1].end_point();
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
        if !trouve {
            return None;
        }
    }
    gc[2].reverse();
    gc[3].reverse();
    Some(gc)
}

/// Port of `GeomFill_BezierCurves`.
#[derive(Clone, Debug)]
pub struct GeomFillBezierCurves {
    surface: Option<BezierSurface>,
}

impl GeomFillBezierCurves {
    pub fn surface(&self) -> Option<&BezierSurface> {
        self.surface.as_ref()
    }

    pub fn into_surface(self) -> Option<BezierSurface> {
        self.surface
    }

    pub fn from_4(
        c1: &BezierCurve,
        c2: &BezierCurve,
        c3: &BezierCurve,
        c4: &BezierCurve,
        style: FillingStyle,
    ) -> Result<Self> {
        let tol = confusion();
        let mut cc = arrange(c1, c2, c3, c4, tol)
            .ok_or(Error::Construction("GeomFill_BezierCurves: Courbes non jointives"))?;
        let mut deg_u = cc[0].degree().max(cc[2].degree());
        let mut deg_v = cc[1].degree().max(cc[3].degree());
        if style == FillingStyle::CoonsStyle {
            deg_u = deg_u.max(3);
            deg_v = deg_v.max(3);
        }
        if cc[0].degree() < deg_u {
            cc[0].increase(deg_u)?;
        }
        if cc[1].degree() < deg_v {
            cc[1].increase(deg_v)?;
        }
        if cc[2].degree() < deg_u {
            cc[2].increase(deg_u)?;
        }
        if cc[3].degree() < deg_v {
            cc[3].increase(deg_v)?;
        }
        let is_rat = cc.iter().any(|c| c.is_rational());
        let p1 = cc[0].poles();
        let p2 = cc[1].poles();
        let p3 = cc[2].poles();
        let p4 = cc[3].poles();
        let caro = if is_rat {
            let w1 = cc[0].weights();
            let mut w2 = cc[1].weights();
            let mut w3 = cc[2].weights();
            let mut w4 = cc[3].weights();
            set_same_weights(&w1, &mut w2, &mut w3, &mut w4);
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
        let surf = if caro.is_rational() {
            BezierSurface::new_rational(&caro.poles, &caro.weights, caro.nb_v)?
        } else {
            BezierSurface::new(&caro.poles, caro.nb_v)?
        };
        Ok(Self {
            surface: Some(surf),
        })
    }

    pub fn from_3(
        c1: &BezierCurve,
        c2: &BezierCurve,
        c3: &BezierCurve,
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
        let c4 = BezierCurve::new(vec![p0, p1])?;
        Self::from_4(c1, c2, c3, &c4, style)
    }

    /// Note: mirrors OCCT quirk where `CurvedStyle` with `CC1->EndPoint() == CC2->StartPoint()`
    /// reverses `c1` instead of the local copy `cc1`.
    pub fn from_2(
        c1: &mut BezierCurve,
        c2: &BezierCurve,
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
                cc1.increase(deg_u)?;
            }
            if cc2.degree() < deg_u {
                cc2.increase(deg_u)?;
            }
            let np = (deg_u + 1) as usize;
            let mut poles = Vec::with_capacity(np * 2);
            for i in 0..np {
                poles.push(cc1.poles()[i]);
                poles.push(cc2.poles()[i]);
            }
            let surf = if is_rat {
                let w1 = cc1.weights();
                let w2 = cc2.weights();
                let mut weights = Vec::with_capacity(np * 2);
                for i in 0..np {
                    weights.push(w1[i]);
                    weights.push(w2[i]);
                }
                BezierSurface::new_rational(&poles, &weights, 2)?
            } else {
                BezierSurface::new(&poles, 2)?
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
                return Err(Error::OutOfRange("GeomFill_BezierCurves: Courbes non jointives"));
            }
            let caro = if is_rat {
                curved2_rational(cc1.poles(), cc2.poles(), &cc1.weights(), &cc2.weights())?
            } else {
                curved2(cc1.poles(), cc2.poles())?
            };
            let surf = if caro.is_rational() {
                BezierSurface::new_rational(&caro.poles, &caro.weights, caro.nb_v)?
            } else {
                BezierSurface::new(&caro.poles, caro.nb_v)?
            };
            Ok(Self {
                surface: Some(surf),
            })
        }
    }
}
