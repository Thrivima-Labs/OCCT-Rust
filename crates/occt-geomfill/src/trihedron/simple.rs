//! Port of `GeomFill_Fixed.cxx`, `GeomFill_ConstantBiNormal.cxx`,
//! `GeomFill_DraftTrihedron.cxx`, and `GeomFill_DiscreteTrihedron.cxx`.

use occt_geom::{CurveType, GeomAdaptorCurve, Shape};
use occt_gp::precision::{angular, confusion, infinite, p_confusion, REAL_SMALL};
use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};

use crate::trihedron::frenet::Frenet;
use crate::trihedron::{d_deriv, f_deriv, TrihedronD0, TrihedronD1, TrihedronD2, TrihedronLaw};
use crate::{Error, Result};

// ---------------------------------------------------------------------------
// GeomFill_Fixed
// ---------------------------------------------------------------------------

/// Port of `GeomFill_Fixed`.
#[derive(Clone, Debug)]
pub struct Fixed {
    t: Vec3,
    n: Vec3,
    b: Vec3,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
}

impl Fixed {
    pub fn new(tangent: &Vec3, normal: &Vec3) -> Result<Self> {
        if tangent.is_parallel(normal, 0.01)? {
            return Err(Error::Construction("GeomFill_Fixed : Two parallel vectors !"));
        }
        let t = tangent.normalized()?;
        let n = normal.normalized()?;
        let b = t.crossed(&n).normalized()?;
        Ok(Self {
            t,
            n,
            b,
            my_curve: None,
            my_trimmed: None,
        })
    }
}

impl TrihedronLaw for Fixed {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        Ok(true)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = Fixed::new(&self.t, &self.n)?;
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, _param: f64) -> Result<Option<TrihedronD0>> {
        Ok(Some(TrihedronD0 { tangent: self.t, normal: self.n, binormal: self.b }))
    }

    fn d1(&mut self, _param: f64) -> Result<Option<TrihedronD1>> {
        let z = Vec3::new(0.0, 0.0, 0.0);
        Ok(Some(TrihedronD1 {
            tangent: self.t,
            dtangent: z,
            normal: self.n,
            dnormal: z,
            binormal: self.b,
            dbinormal: z,
        }))
    }

    fn d2(&mut self, _param: f64) -> Result<Option<TrihedronD2>> {
        let z = Vec3::new(0.0, 0.0, 0.0);
        Ok(Some(TrihedronD2 {
            tangent: self.t,
            dtangent: z,
            d2tangent: z,
            normal: self.n,
            dnormal: z,
            d2normal: z,
            binormal: self.b,
            dbinormal: z,
            d2binormal: z,
        }))
    }

    fn nb_intervals(&self, _s: Shape) -> Result<i32> {
        Ok(1)
    }

    fn intervals(&self, t: &mut [f64], _s: Shape) -> Result<()> {
        let last = t.len() - 1;
        t[0] = -infinite();
        t[last] = infinite();
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_Fixed"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        Ok(TrihedronD0 { tangent: self.t, normal: self.n, binormal: self.b })
    }

    fn is_constant(&self) -> bool {
        true
    }
}

// ---------------------------------------------------------------------------
// GeomFill_ConstantBiNormal
// ---------------------------------------------------------------------------

/// Port of `GeomFill_ConstantBiNormal`.
#[derive(Clone, Debug)]
pub struct ConstantBiNormal {
    bn: Vec3,
    frenet: Frenet,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
}

impl ConstantBiNormal {
    pub fn new(binormal: &Dir) -> Self {
        Self {
            bn: Vec3::from_dir(binormal),
            frenet: Frenet::new(),
            my_curve: None,
            my_trimmed: None,
        }
    }
}

impl TrihedronLaw for ConstantBiNormal {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        self.frenet.set_curve(c)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = ConstantBiNormal::new(&Dir::from_vec(self.bn)?);
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        let Some(d0) = self.frenet.d0(param)? else {
            return Ok(None);
        };
        let binormal = self.bn;
        let (tangent, normal) = if binormal.crossed(&d0.tangent).magnitude() > confusion() {
            let n = binormal.crossed(&d0.tangent).normalized()?;
            let t = n.crossed(&binormal);
            (t, n)
        } else {
            let t = d0.normal.crossed(&binormal).normalized()?;
            let n = binormal.crossed(&t);
            (t, n)
        };
        Ok(Some(TrihedronD0 { tangent, normal, binormal }))
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let Some(d1) = self.frenet.d1(param)? else {
            return Ok(None);
        };
        let binormal = self.bn;
        let dbinormal = Vec3::new(0.0, 0.0, 0.0);
        let (tangent, dtangent, normal, dnormal) =
            if binormal.crossed(&d1.tangent).magnitude() > confusion() {
                let f = binormal.crossed(&d1.tangent);
                let df = binormal.crossed(&d1.dtangent);
                let n = f.normalized()?;
                let dn = f_deriv(&f, &df);
                let t = n.crossed(&binormal);
                let dt = dn.crossed(&binormal);
                (t, dt, n, dn)
            } else {
                let f = d1.normal.crossed(&binormal);
                let df = d1.dnormal.crossed(&binormal);
                let t = f.normalized()?;
                let dt = f_deriv(&f, &df);
                let n = binormal.crossed(&t);
                let dn = binormal.crossed(&dt);
                (t, dt, n, dn)
            };
        Ok(Some(TrihedronD1 { tangent, dtangent, normal, dnormal, binormal, dbinormal }))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        let Some(d2) = self.frenet.d2(param)? else {
            return Ok(None);
        };
        let binormal = self.bn;
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (tangent, dtangent, d2tangent, normal, dnormal, d2normal) =
            if binormal.crossed(&d2.tangent).magnitude() > confusion() {
                let f = binormal.crossed(&d2.tangent);
                let df = binormal.crossed(&d2.dtangent);
                let d2f = binormal.crossed(&d2.d2tangent);
                let n = f.normalized()?;
                let dn = f_deriv(&f, &df);
                let d2n = d_deriv(&f, &df, &d2f);
                let t = n.crossed(&binormal);
                let dt = dn.crossed(&binormal);
                let d2t = d2n.crossed(&binormal);
                (t, dt, d2t, n, dn, d2n)
            } else {
                let f = d2.normal.crossed(&binormal);
                let df = d2.dnormal.crossed(&binormal);
                let d2f = d2.d2normal.crossed(&binormal);
                let t = f.normalized()?;
                let dt = f_deriv(&f, &df);
                let d2t = d_deriv(&f, &df, &d2f);
                let n = binormal.crossed(&t);
                let dn = binormal.crossed(&dt);
                let d2n = binormal.crossed(&d2t);
                (t, dt, d2t, n, dn, d2n)
            };
        Ok(Some(TrihedronD2 {
            tangent,
            dtangent,
            d2tangent,
            normal,
            dnormal,
            d2normal,
            binormal,
            dbinormal: zero,
            d2binormal: zero,
        }))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        self.frenet.nb_intervals(s)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        self.frenet.intervals(t, s)
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_ConstantBiNormal"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        self.frenet.set_interval(first, last)
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let d0 = self.frenet.get_average_law()?;
        let abn = self.bn;
        let (at, an) = if abn.crossed(&d0.tangent).magnitude() > confusion() {
            let n = abn.crossed(&d0.tangent).normalized()?;
            let t = n.crossed(&abn);
            (t, n)
        } else {
            let t = d0.normal.crossed(&abn).normalized()?;
            let n = abn.crossed(&t);
            (t, n)
        };
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: abn })
    }

    fn is_constant(&self) -> bool {
        self.frenet.is_constant()
    }

    fn is_only_by_3d_curve(&self) -> bool {
        let Some(ref c) = self.my_curve else { return false };
        let axe = match c.get_type() {
            CurveType::Circle => c.circle().ok().map(|x| *x.axis()),
            CurveType::Ellipse => c.ellipse().ok().map(|x| *x.axis()),
            CurveType::Hyperbola => c.hyperbola().ok().map(|x| *x.axis()),
            CurveType::Parabola => c.parabola().ok().map(|x| *x.axis()),
            CurveType::Line => {
                if let Ok(lin) = c.line() {
                    let v = Vec3::from_xyz(lin.direction().xyz());
                    return v.is_normal(&self.bn, angular()).unwrap_or(false);
                }
                return false;
            }
            _ => return false,
        };
        let Some(axe) = axe else { return false };
        let v = Vec3::from_xyz(axe.direction().xyz());
        v.is_parallel(&self.bn, angular()).unwrap_or(false)
    }
}

// ---------------------------------------------------------------------------
// GeomFill_DraftTrihedron
// ---------------------------------------------------------------------------

/// Port of `GeomFill_DraftTrihedron`.
#[derive(Clone, Debug)]
pub struct DraftTrihedron {
    b: Vec3,
    my_angle: f64,
    my_cos: f64,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
}

impl DraftTrihedron {
    pub fn new(binormal: &Vec3, angle: f64) -> Result<Self> {
        let b = binormal.normalized()?;
        let mut s = Self {
            b,
            my_angle: 0.0,
            my_cos: 0.0,
            my_curve: None,
            my_trimmed: None,
        };
        s.set_angle(angle);
        Ok(s)
    }

    pub fn set_angle(&mut self, angle: f64) {
        self.my_angle = std::f64::consts::FRAC_PI_2 + angle;
        self.my_cos = occt_libm::cos(self.my_angle);
    }

    fn mapped_shape(s: Shape) -> Result<Shape> {
        match s {
            Shape::C0 => Ok(Shape::C2),
            Shape::C1 => Ok(Shape::C3),
            Shape::C2 | Shape::C3 | Shape::CN => Ok(Shape::CN),
            _ => Err(Error::OutOfRange("GeomFill_DraftTrihedron")),
        }
    }
}

impl TrihedronLaw for DraftTrihedron {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        Ok(true)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = DraftTrihedron::new(&self.b, self.my_angle - std::f64::consts::FRAC_PI_2)?;
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        let r = trimmed.d1(param)?;
        let t = r.d1.normalized()?;
        let mut b = t.crossed(&self.b);
        let normb = b.magnitude();
        if normb < 1.0e-12 {
            return Ok(None);
        }
        b.divide(normb);
        let v = b.crossed(&t);
        let mu = self.my_cos;
        let rac = (1.0 - mu * mu).sqrt();
        let normal = Vec3::from_xyz(b.xyz().multiplied(rac).added(v.xyz().multiplied(mu)));
        let tangent = normal.crossed(&self.b).normalized()?;
        let binormal = tangent.crossed(&normal);
        Ok(Some(TrihedronD0 { tangent, normal, binormal }))
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        let r = trimmed.d2(param)?;
        let mut t = r.d1;
        let aux = r.d2;
        let norm_t = t.magnitude();
        t.divide(norm_t);
        let dt = t.multiplied(-t.dot(&aux)).added(&aux).divided(norm_t);

        let mut b = t.crossed(&self.b);
        let normb = b.magnitude();
        if normb < 1.0e-12 {
            return Ok(None);
        }
        b.divide(normb);
        let aux = dt.crossed(&self.b);
        let db = b.multiplied(-b.dot(&aux)).added(&aux).divided(normb);

        let v = b.crossed(&t);
        let dv = db.crossed(&t).added(&b.crossed(&dt));
        let mu = self.my_cos;
        let rac = (1.0 - mu * mu).sqrt();
        let normal = b.multiplied(rac).added(&v.multiplied(mu));
        let dnormal = db.multiplied(rac).added(&dv.multiplied(mu));

        let mut tangent = normal.crossed(&self.b);
        let norm_t2 = tangent.magnitude();
        tangent.divide(norm_t2);
        let aux = dnormal.crossed(&self.b);
        let dtangent = tangent.multiplied(-tangent.dot(&aux)).added(&aux).divided(norm_t2);

        let binormal = tangent.crossed(&normal);
        let dbinormal = dtangent.crossed(&normal).added(&tangent.crossed(&dnormal));
        Ok(Some(TrihedronD1 { tangent, dtangent, normal, dnormal, binormal, dbinormal }))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        let r = trimmed.d3(param)?;
        let (mut t, aux, aux2) = (r.d1, r.d2, r.d3);
        let d2t = d_deriv(&t, &aux, &aux2);
        let norm_t = t.magnitude();
        t.divide(norm_t);
        let dot = t.dot(&aux);
        let dt = t.multiplied(-dot).added(&aux).divided(norm_t);

        let mut b = t.crossed(&self.b);
        let normb = b.magnitude();
        if normb < 1.0e-12 {
            return Ok(None);
        }
        let aux = dt.crossed(&self.b);
        let aux2 = d2t.crossed(&self.b);
        let d2b = d_deriv(&b, &aux, &aux2);
        b.divide(normb);
        let dot = b.dot(&aux);
        let db = b.multiplied(-dot).added(&aux).divided(normb);

        let v = b.crossed(&t);
        let dv = db.crossed(&t).added(&b.crossed(&dt));
        let d2v = d2b.crossed(&t).added(&db.crossed(&dt).multiplied(2.0)).added(&b.crossed(&d2t));
        let mu = self.my_cos;
        let rac = (1.0 - mu * mu).sqrt();
        let normal = b.multiplied(rac).added(&v.multiplied(mu));
        let dnormal = db.multiplied(rac).added(&dv.multiplied(mu));
        let d2normal = d2b.multiplied(rac).added(&d2v.multiplied(mu));

        let mut tangent = normal.crossed(&self.b);
        let norm_t2 = tangent.magnitude();
        let aux = dnormal.crossed(&self.b);
        let aux2 = d2normal.crossed(&self.b);
        let d2tangent = d_deriv(&tangent, &aux, &aux2);
        tangent.divide(norm_t2);
        let dot = tangent.dot(&aux);
        let dtangent = tangent.multiplied(-dot).added(&aux).divided(norm_t2);

        let binormal = tangent.crossed(&normal);
        let dbinormal = dtangent.crossed(&normal).added(&tangent.crossed(&dnormal));
        let d2binormal = d2tangent
            .crossed(&normal)
            .added(&dtangent.crossed(&dnormal).multiplied(2.0))
            .added(&tangent.crossed(&d2normal));
        Ok(Some(TrihedronD2 {
            tangent,
            dtangent,
            d2tangent,
            normal,
            dnormal,
            d2normal,
            binormal,
            dbinormal,
            d2binormal,
        }))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let tmp_s = Self::mapped_shape(s)?;
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        Ok(c.nb_intervals(tmp_s)?)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let tmp_s = Self::mapped_shape(s)?;
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        let iv = c.intervals(tmp_s)?;
        t[..iv.len()].copy_from_slice(&iv);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_DraftTrihedron"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let num = 20;
        let (f, l) = self.get_interval();
        let step = (l - f) / num as f64;
        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        let mut abn = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..=num {
            let mut p = f + i as f64 * step;
            if p > l {
                p = l;
            }
            if let Some(d0) = self.d0(p)? {
                at += d0.tangent;
                an += d0.normal;
                abn += d0.binormal;
            }
        }
        an.divide((num + 1) as f64);
        abn.divide((num + 1) as f64);
        at.divide((num + 1) as f64);
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: abn })
    }

    fn is_constant(&self) -> bool {
        self.my_curve.as_ref().is_some_and(|c| c.get_type() == CurveType::Line)
    }

    fn is_only_by_3d_curve(&self) -> bool {
        let Some(ref c) = self.my_curve else { return false };
        let axe = match c.get_type() {
            CurveType::Circle => c.circle().ok().map(|x| *x.axis()),
            CurveType::Ellipse => c.ellipse().ok().map(|x| *x.axis()),
            CurveType::Hyperbola => c.hyperbola().ok().map(|x| *x.axis()),
            CurveType::Parabola => c.parabola().ok().map(|x| *x.axis()),
            CurveType::Line => {
                if let Ok(lin) = c.line() {
                    let v = Vec3::from_xyz(lin.direction().xyz());
                    return v.is_parallel(&self.b, angular()).unwrap_or(false);
                }
                return false;
            }
            _ => return false,
        };
        let Some(axe) = axe else { return false };
        let v = Vec3::from_xyz(axe.direction().xyz());
        v.is_parallel(&self.b, angular()).unwrap_or(false)
    }
}

// ---------------------------------------------------------------------------
// GeomFill_DiscreteTrihedron
// ---------------------------------------------------------------------------

/// Port of `GeomFill_DiscreteTrihedron`.
#[derive(Clone, Debug, Default)]
pub struct DiscreteTrihedron {
    my_frenet: Frenet,
    my_knots: Vec<f64>,
    my_trihedrons: Vec<Ax2>,
    my_use_frenet: bool,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
}

impl DiscreteTrihedron {
    pub fn new() -> Self {
        Self::default()
    }

    fn init(&mut self) -> Result<()> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DiscreteTrihedron"))?;
        let knots = trimmed.intervals(Shape::CN)?;
        let nb_intervals = knots.len() - 1;
        let nb_samples = 10usize;
        self.my_knots.clear();
        self.my_trihedrons.clear();
        for i in 0..nb_intervals {
            let delta = (knots[i + 1] - knots[i]) / nb_samples as f64;
            for j in 0..nb_samples {
                self.my_knots.push(knots[i] + j as f64 * delta);
            }
        }
        self.my_knots.push(knots[nb_intervals]);

        let origin = Pnt::new(0.0, 0.0, 0.0);
        let tol_conf = confusion();
        let mut i = 0usize;
        while i < self.my_knots.len() {
            let param = self.my_knots[i];
            let r = trimmed.d1(param)?;
            let mut tangent = r.d1;
            if tangent.magnitude() < tol_conf && i + 1 < self.my_knots.len() {
                let mut subdelta = (self.my_knots[i + 1] - self.my_knots[i]) / nb_samples as f64;
                if subdelta < p_confusion() {
                    subdelta = self.my_knots[i + 1] - self.my_knots[i];
                }
                let sub_pnt = trimmed.d0(param + subdelta)?;
                tangent = Vec3::from_points(&r.p, &sub_pnt);
            }
            let tang_dir = Dir::from_vec(tangent)?;
            let tangent = Vec3::from_dir(&tang_dir);
            if i == 0 {
                self.my_trihedrons.push(Ax2::from_pnt_dir(origin, tang_dir));
            } else {
                let last_axis = *self.my_trihedrons.last().unwrap();
                let last_tangent = Vec3::from_dir(last_axis.direction());
                let axis_of_rot = last_tangent.crossed(&tangent);
                if axis_of_rot.magnitude() <= REAL_SMALL {
                    if last_tangent.dot(&tangent) > 0.0 {
                        self.my_trihedrons.push(last_axis);
                    } else {
                        let new_param = (self.my_knots[i - 1] + self.my_knots[i]) / 2.0;
                        if new_param - self.my_knots[i - 1] < REAL_SMALL {
                            return Err(Error::Construction(
                                "GeomFill_DiscreteTrihedron : impassable singularities on path curve",
                            ));
                        }
                        self.my_knots.insert(i, new_param);
                        continue;
                    }
                } else {
                    let rot_dir = Dir::from_vec(axis_of_rot)?;
                    let the_angle = last_tangent.angle_with_ref(&tangent, &axis_of_rot)?;
                    let ax1 = Ax1::new(origin, rot_dir);
                    let mut new_axis = last_axis.rotated(&ax1, the_angle);
                    new_axis.set_direction(&tang_dir)?;
                    self.my_trihedrons.push(new_axis);
                }
            }
            i += 1;
        }
        Ok(())
    }
}

impl TrihedronLaw for DiscreteTrihedron {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        match c.get_type() {
            CurveType::Circle
            | CurveType::Ellipse
            | CurveType::Hyperbola
            | CurveType::Parabola
            | CurveType::Line => {
                self.my_use_frenet = true;
                self.my_frenet.set_curve(c)?;
            }
            _ => {
                self.my_use_frenet = false;
                self.init()?;
            }
        }
        Ok(self.my_use_frenet)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = DiscreteTrihedron::new();
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        if self.my_use_frenet {
            return self.my_frenet.d0(param);
        }
        let tol_par = p_confusion();
        let nb_samples = 10usize;
        let origin = Pnt::new(0.0, 0.0, 0.0);
        let mut i1 = 0usize;
        let mut i2 = self.my_knots.len() - 1;
        while i2 - i1 > 1 {
            let mid = (i1 + i2) / 2;
            if param <= self.my_knots[mid] {
                i2 = mid;
            } else {
                i1 = mid;
            }
        }
        let mut index = i1;
        if (param - self.my_knots[i2]).abs() < tol_par {
            index = i2;
        }
        let prev_param = self.my_knots[index];
        let prev_axis = self.my_trihedrons[index];
        let the_axis = if (param - prev_param).abs() < tol_par {
            prev_axis
        } else {
            let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DiscreteTrihedron"))?;
            let r = trimmed.d1(param)?;
            let mut tangent = r.d1;
            if tangent.magnitude() < confusion() {
                let mut subdelta = (self.my_knots[index + 1] - param) / nb_samples as f64;
                if subdelta < p_confusion() {
                    subdelta = self.my_knots[index + 1] - param;
                }
                let sub_pnt = trimmed.d0(param + subdelta)?;
                tangent = Vec3::from_points(&r.p, &sub_pnt);
            }
            let tang_dir = Dir::from_vec(tangent)?;
            let tangent = Vec3::from_dir(&tang_dir);
            let prev_tangent = Vec3::from_dir(prev_axis.direction());
            let axis_of_rot = prev_tangent.crossed(&tangent);
            let mut ax = if axis_of_rot.magnitude() <= REAL_SMALL {
                prev_axis
            } else {
                let rot_dir = Dir::from_vec(axis_of_rot)?;
                let the_angle = prev_tangent.angle_with_ref(&tangent, &axis_of_rot)?;
                let ax1 = Ax1::new(origin, rot_dir);
                prev_axis.rotated(&ax1, the_angle)
            };
            ax.set_direction(&tang_dir)?;
            ax
        };
        Ok(Some(TrihedronD0 {
            tangent: Vec3::from_dir(the_axis.direction()),
            normal: Vec3::from_dir(the_axis.x_direction()),
            binormal: Vec3::from_dir(the_axis.y_direction()),
        }))
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        if self.my_use_frenet {
            return self.my_frenet.d1(param);
        }
        let Some(d0) = self.d0(param)? else { return Ok(None) };
        let z = Vec3::new(0.0, 0.0, 0.0);
        Ok(Some(TrihedronD1 {
            tangent: d0.tangent,
            dtangent: z,
            normal: d0.normal,
            dnormal: z,
            binormal: d0.binormal,
            dbinormal: z,
        }))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        if self.my_use_frenet {
            return self.my_frenet.d2(param);
        }
        let Some(d0) = self.d0(param)? else { return Ok(None) };
        let z = Vec3::new(0.0, 0.0, 0.0);
        Ok(Some(TrihedronD2 {
            tangent: d0.tangent,
            dtangent: z,
            d2tangent: z,
            normal: d0.normal,
            dnormal: z,
            d2normal: z,
            binormal: d0.binormal,
            dbinormal: z,
            d2binormal: z,
        }))
    }

    fn nb_intervals(&self, _s: Shape) -> Result<i32> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DiscreteTrihedron"))?;
        Ok(trimmed.nb_intervals(Shape::CN)?)
    }

    fn intervals(&self, t: &mut [f64], _s: Shape) -> Result<()> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_DiscreteTrihedron"))?;
        let iv = trimmed.intervals(Shape::CN)?;
        t[..iv.len()].copy_from_slice(&iv);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_DiscreteTrihedron"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        if self.my_use_frenet {
            self.my_frenet.set_interval(first, last)?;
        }
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let num = 20;
        let (f, l) = self.get_interval();
        let step = (l - f) / num as f64;
        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..=num {
            let mut p = f + i as f64 * step;
            if p > l {
                p = l;
            }
            if let Some(d0) = self.d0(p)? {
                at += d0.tangent;
                an += d0.normal;
            }
        }
        at.divide((num + 1) as f64);
        an.divide((num + 1) as f64);
        at.normalize()?;
        let abn = at.crossed(&an).normalized()?;
        let an = abn.crossed(&at);
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: abn })
    }

    fn is_constant(&self) -> bool {
        self.my_curve.as_ref().is_some_and(|c| c.get_type() == CurveType::Line)
    }

    fn is_only_by_3d_curve(&self) -> bool {
        true
    }
}
