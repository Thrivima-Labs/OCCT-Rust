//! IntCurveSurface_ThePolygonOfHInter (IntCurveSurface_PolygonUtils.pxx): a curve sampled into a polyline, with
//! its box enlarged by the deflection and the map back from (segment, parameter on segment) to the curve.

use occt_bnd::BndBox;
use occt_extrema::curve_tool::CurveTool;
use occt_gp::{Dir, Lin, Pnt, Vec3};

use crate::{Error, Result};

/// IntCurveSurface_ThePolygonOfHInter
#[derive(Clone, Debug)]
pub struct Polygon {
    pnts: Vec<Pnt>,
    bnd: BndBox,
    deflection: f64,
    nb_pnt_in: i32,
    binf: f64,
    bsup: f64,
    params: Option<Vec<f64>>,
}

/// gp_Lin(P1, gp_Dir(gp_Vec(P1, P2))).Distance(Pm)
fn seg_dist(p1: &Pnt, p2: &Pnt, pm: &Pnt) -> Result<f64> {
    let d = Dir::from_vec(Vec3::from_points(p1, p2)).map_err(|_| Error::Construction("gp_Dir"))?;
    Ok(Lin::from_pnt_dir(*p1, d).distance(pm))
}

impl Polygon {
    /// IntCurveSurface_ThePolygonOfHInter(Curve, NbPnt)
    pub fn new<C: CurveTool + ?Sized>(c: &C, nb_pnt: i32) -> Result<Polygon> {
        Self::with_range(c, c.first_parameter(), c.last_parameter(), nb_pnt)
    }

    /// IntCurveSurface_ThePolygonOfHInter(Curve, U1, U2, NbPnt): InitUniform.
    pub fn with_range<C: CurveTool + ?Sized>(c: &C, u1: f64, u2: f64, nb_pnt: i32) -> Result<Polygon> {
        let n = if nb_pnt < 5 { 5 } else { nb_pnt };
        let mut me = Polygon {
            pnts: Vec::with_capacity(n as usize),
            bnd: BndBox::default(),
            deflection: 0.0,
            nb_pnt_in: n,
            binf: u1,
            bsup: u2,
            params: None,
        };
        let du = (u2 - u1) / (n - 1) as f64;
        let mut u = u1;
        for _ in 1..=n {
            let p = c.value(u)?;
            me.bnd.add_pnt(&p);
            me.pnts.push(p);
            u += du;
        }
        if n > 3 {
            u = u1 + du * 0.5;
            for i in 1..n as usize {
                let pm = c.value(u)?;
                let t = seg_dist(&me.pnts[i - 1], &me.pnts[i], &pm)?;
                if t > me.deflection {
                    me.deflection = t;
                }
                u += du;
            }
            me.bnd.enlarge(1.5 * me.deflection);
        } else {
            me.bnd.enlarge(1e-10);
        }
        Ok(me)
    }

    /// IntCurveSurface_ThePolygonOfHInter(Curve, Upars): InitWithParams.
    pub fn with_params<C: CurveTool + ?Sized>(c: &C, upars: &[f64]) -> Result<Polygon> {
        let n = upars.len() as i32;
        let mut me = Polygon {
            pnts: Vec::with_capacity(upars.len()),
            bnd: BndBox::default(),
            deflection: 0.0,
            nb_pnt_in: n,
            binf: upars[0],
            bsup: upars[upars.len() - 1],
            params: Some(upars.to_vec()),
        };
        for &u in upars {
            let p = c.value(u)?;
            me.bnd.add_pnt(&p);
            me.pnts.push(p);
        }
        if n > 3 {
            for i in 1..n as usize {
                let u = 0.5 * (upars[i - 1] + upars[i]);
                let pm = c.value(u)?;
                let t = seg_dist(&me.pnts[i - 1], &me.pnts[i], &pm)?;
                if t > me.deflection {
                    me.deflection = t;
                }
            }
            me.bnd.enlarge(1.5 * me.deflection);
        } else {
            me.bnd.enlarge(1e-10);
        }
        Ok(me)
    }

    pub fn bounding(&self) -> &BndBox {
        &self.bnd
    }
    pub fn deflection_over_estimation(&self) -> f64 {
        self.deflection
    }
    /// Closed(): always false for this polygon.
    pub fn closed(&self) -> bool {
        false
    }
    pub fn nb_segments(&self) -> i32 {
        self.nb_pnt_in - 1
    }
    pub fn begin_of_seg(&self, i: i32) -> Pnt {
        self.pnts[i as usize - 1]
    }
    pub fn end_of_seg(&self, i: i32) -> Pnt {
        self.pnts[i as usize]
    }
    pub fn inf_parameter(&self) -> f64 {
        self.binf
    }
    pub fn sup_parameter(&self) -> f64 {
        self.bsup
    }
    pub fn points(&self) -> &[Pnt] {
        &self.pnts
    }

    /// ApproxParamOnCurve(Index, ParamOnLine)
    pub fn approx_param_on_curve(&self, index: i32, param_on_line: f64) -> f64 {
        if param_on_line < 0.0 || param_on_line > 1.0 {
            return self.binf + (param_on_line * (self.bsup - self.binf)) / (self.nb_pnt_in - 1) as f64;
        }
        let mut index = index;
        let mut pol = param_on_line;
        if index == self.nb_pnt_in && pol == 0.0 {
            index -= 1;
            pol = 1.0;
        }
        let (du, mut u) = match &self.params {
            None => {
                let du = (self.bsup - self.binf) / (self.nb_pnt_in - 1) as f64;
                (du, self.binf + du * (index - 1) as f64)
            }
            Some(p) => (p[index as usize] - p[index as usize - 1], p[index as usize - 1]),
        };
        u += du * pol;
        u
    }
}
