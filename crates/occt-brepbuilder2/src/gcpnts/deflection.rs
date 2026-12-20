//! CPnts_UniformDeflection, GCPnts_UniformDeflection and GCPnts_QuasiUniformDeflection: points such that the
//! chord deflection stays under a bound.

use occt_geom::{CurveType, Shape};
use occt_gp::{precision, Pnt, Vec3};

use super::abscissa::hunt;
use super::curve::GcCurve;
use crate::{Error, Result};

/// CPnts_UniformDeflection: an iterator giving at most three points per Perform.
#[derive(Clone, Debug, Default)]
pub struct CPntsUniformDeflection {
    done: bool,
    finish: bool,
    tol_cur: f64,
    control: bool,
    i_point: i32,
    nb_points: i32,
    params: [f64; 3],
    points: [Pnt; 3],
    dwmax: f64,
    deflection: f64,
    first_param: f64,
    last_param: f64,
    du: f64,
}

impl CPntsUniformDeflection {
    /// CPnts_UniformDeflection(C, Deflection, U1, U2, Resolution, WithControl).
    pub fn new<C: GcCurve + ?Sized>(c: &C, deflection: f64, u1: f64, u2: f64, resolution: f64, with_control: bool) -> Result<Self> {
        let mut s = Self::default();
        if u1 > u2 {
            s.first_param = u2;
            s.last_param = u1;
        } else {
            s.first_param = u1;
            s.last_param = u2;
        }
        s.dwmax = s.last_param - s.first_param;
        s.du = s.dwmax / 2.;
        s.done = true;
        s.finish = false;
        s.tol_cur = resolution;
        s.deflection = deflection;
        s.control = with_control;
        s.perform(c)?;
        Ok(s)
    }

    fn perform<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<()> {
        self.i_point = -1;
        self.nb_points = -1;
        let eps = occt_bspl::epsilon(self.first_param);
        while self.nb_points < 2 && !self.finish {
            self.nb_points += 1;
            let n = self.nb_points as usize;
            self.params[n] = self.first_param;
            let (pn, mut v1, mut v2) = c.d2(self.first_param)?;
            self.points[n] = pn;
            let mut norm_d1 = v1.magnitude();
            if norm_d1 < self.tol_cur || v2.magnitude() < self.tol_cur {
                self.du = self.dwmax.min(1.5 * self.du);
            } else {
                let norm_d2 = v2.cross_magnitude(&v1);
                if norm_d2 / norm_d1 < self.deflection {
                    self.du = self.dwmax.min(1.5 * self.du);
                } else {
                    self.du = (8. * self.deflection * norm_d1 / norm_d2).sqrt();
                    self.du = self.du.max(self.tol_cur).min(self.dwmax);
                }
            }
            if self.control {
                self.du = self.du.min(self.last_param - self.first_param);
                let p = c.d0(self.first_param + self.du)?;
                let p1 = c.d0(self.first_param + (self.du / 2.0))?;
                v1 = Vec3::from_points(&self.points[n], &p);
                norm_d1 = v1.magnitude();
                if norm_d1 >= self.deflection {
                    v2 = Vec3::from_points(&self.points[n], &p1);
                    let mut norm_d2 = v2.cross_magnitude(&v1) / norm_d1;
                    if norm_d2 > self.deflection / 5.0 {
                        norm_d2 = norm_d2.max(1.1 * self.deflection);
                        self.du *= (self.deflection / norm_d2).sqrt();
                        self.du = self.du.max(self.tol_cur).min(self.dwmax);
                    }
                }
            }
            self.first_param += self.du;
            self.finish = self.last_param - self.first_param < self.tol_cur || self.du.abs() < self.tol_cur || self.du < eps;
        }
        if self.finish {
            if self.control && self.nb_points == 1 {
                let un1 = self.params[0];
                if self.last_param - un1 < 0.33 * (self.last_param - self.first_param) {
                    self.first_param = (self.last_param + un1) / 2.0;
                    self.params[0] = self.first_param;
                    self.params[1] = self.last_param;
                    self.points[0] = c.d0(self.params[0])?;
                    self.points[1] = c.d0(self.params[1])?;
                } else {
                    let (p1, _, _) = c.d2(self.last_param)?;
                    let p = self.points[0];
                    let vv = Vec3::from_points(&p1, &p);
                    let norm_d1 = vv.magnitude();
                    if norm_d1 < self.deflection {
                        self.params[1] = self.last_param;
                        self.points[1] = p1;
                    } else {
                        self.first_param =
                            (self.last_param * (self.params[1] - un1) + un1 * self.du) / (self.first_param - un1);
                        let p2 = c.d0(self.first_param)?;
                        if (vv.cross_magnitude(&Vec3::from_points(&p2, &p)) / norm_d1 < self.deflection)
                            && (un1 >= self.last_param - self.dwmax)
                        {
                            self.params[1] = self.last_param;
                            self.points[1] = p1;
                        } else {
                            self.params[1] = self.first_param;
                            self.points[1] = p2;
                            self.params[2] = self.last_param;
                            self.points[2] = p1;
                            self.nb_points += 1;
                        }
                    }
                }
            } else {
                self.nb_points += 1;
                if self.nb_points >= 3 {
                    self.nb_points = 2;
                }
                let n = self.nb_points as usize;
                self.params[n] = self.last_param;
                self.points[n] = c.d0(self.last_param)?;
            }
        }
        Ok(())
    }

    /// More(): runs the next Perform when the current points are used up.
    pub fn more<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<bool> {
        if !self.done {
            Ok(false)
        } else if self.i_point == self.nb_points {
            if self.finish {
                Ok(false)
            } else {
                self.perform(c)?;
                Ok(self.done)
            }
        } else {
            Ok(self.i_point < self.nb_points)
        }
    }
    pub fn next(&mut self) {
        self.i_point += 1;
    }
    pub fn value(&self) -> f64 {
        self.params[(self.i_point + 1) as usize]
    }
    pub fn point(&self) -> Pnt {
        self.points[(self.i_point + 1) as usize]
    }
    pub fn is_all_done(&self) -> bool {
        self.done
    }
}

/// GCPnts_DeflectionType.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DefType {
    Linear,
    Circular,
    Curved,
    Composite,
}

fn def_type<C: GcCurve + ?Sized>(c: &C, composite_by: Shape) -> Result<DefType> {
    if c.nb_intervals(composite_by)? > 1 {
        return Ok(DefType::Composite);
    }
    Ok(match c.get_type() {
        CurveType::Line => DefType::Linear,
        CurveType::Circle => DefType::Circular,
        CurveType::BSplineCurve => {
            if c.bspline_facts()?.nb_poles == 2 {
                DefType::Linear
            } else {
                DefType::Curved
            }
        }
        CurveType::BezierCurve => {
            if c.bezier_facts()?.nb_poles == 2 {
                DefType::Linear
            } else {
                DefType::Curved
            }
        }
        _ => DefType::Curved,
    })
}

fn perform_linear<C: GcCurve + ?Sized>(c: &C, params: &mut Vec<f64>, points: &mut Vec<Pnt>, u1: f64, u2: f64) -> Result<bool> {
    params.push(u1);
    points.push(c.d0(u1)?);
    params.push(u2);
    points.push(c.d0(u2)?);
    Ok(true)
}

fn perform_circular<C: GcCurve + ?Sized>(
    c: &C,
    params: &mut Vec<f64>,
    points: &mut Vec<Pnt>,
    deflection: f64,
    u1: f64,
    u2: f64,
) -> Result<bool> {
    let mut angle = (1.0 - (deflection / c.circle_radius()?)).max(0.0);
    angle = 2.0e0 * angle.acos();
    let mut nb = ((u2 - u1) / angle) as i32;
    nb += 2;
    angle = (u2 - u1) / (nb - 1) as f64;
    let mut u = u1;
    for _ in 1..=nb {
        params.push(u);
        points.push(c.d0(u)?);
        u += angle;
    }
    Ok(true)
}

/// GCPnts_UniformDeflection.
#[derive(Clone, Debug, Default)]
pub struct UniformDeflection {
    done: bool,
    deflection: f64,
    params: Vec<f64>,
    points: Vec<Pnt>,
}

impl UniformDeflection {
    /// GCPnts_UniformDeflection(C, Deflection, U1, U2, WithControl).
    pub fn new<C: GcCurve + ?Sized>(c: &C, deflection: f64, u1: f64, u2: f64, with_control: bool) -> Result<Self> {
        let eps = c.resolution(precision::confusion())?;
        let mut s = Self { deflection, ..Default::default() };
        let a1 = u1.min(u2);
        let a2 = u1.max(u2);
        s.done = match def_type(c, Shape::C2)? {
            DefType::Linear => perform_linear(c, &mut s.params, &mut s.points, a1, a2)?,
            DefType::Circular => perform_circular(c, &mut s.params, &mut s.points, deflection, a1, a2)?,
            DefType::Curved => Self::perform_curve(&mut s.params, &mut s.points, c, deflection, a1, a2, eps, with_control)?,
            DefType::Composite => {
                Self::perform_composite(&mut s.params, &mut s.points, c, deflection, a1, a2, eps, with_control)?
            }
        };
        // Controle: the last points.
        let n = s.points.len();
        if n > 2 {
            let ua = s.params[n - 3];
            let ub = s.params[n - 2];
            if a2 - ub < 0.33 * (a2 - ua) {
                let uc = (a2 + ua) * 0.5;
                s.params[n - 2] = uc;
                s.points[n - 2] = c.d0(uc)?;
            }
        }
        Ok(s)
    }
    /// GCPnts_UniformDeflection(C, Deflection, WithControl) on the curve's range.
    pub fn new_all<C: GcCurve + ?Sized>(c: &C, deflection: f64, with_control: bool) -> Result<Self> {
        Self::new(c, deflection, c.first_parameter(), c.last_parameter(), with_control)
    }
    fn perform_curve<C: GcCurve + ?Sized>(
        params: &mut Vec<f64>,
        points: &mut Vec<Pnt>,
        c: &C,
        deflection: f64,
        u1: f64,
        u2: f64,
        eps: f64,
        with_control: bool,
    ) -> Result<bool> {
        let mut it = CPntsUniformDeflection::new(c, deflection, u1, u2, eps, with_control)?;
        while it.more(c)? {
            params.push(it.value());
            points.push(it.point());
            it.next();
        }
        Ok(it.is_all_done())
    }
    fn perform_composite<C: GcCurve + ?Sized>(
        params: &mut Vec<f64>,
        points: &mut Vec<Pnt>,
        c: &C,
        deflection: f64,
        u1: f64,
        u2: f64,
        eps: f64,
        with_control: bool,
    ) -> Result<bool> {
        let nb = c.nb_intervals(Shape::C2)?;
        let ti = c.intervals(Shape::C2)?;
        let mut index = hunt(&ti, u1);
        let mut ua = u1;
        loop {
            let ub = if index + 1 <= nb + 1 { u2.min(ti[index as usize]) } else { u2 };
            if !Self::perform_curve(params, points, c, deflection, ua, ub, eps, with_control)? {
                return Ok(false);
            }
            index += 1;
            if index > nb || u2 < ti[(index - 1) as usize] {
                return Ok(true);
            }
            params.pop();
            points.pop();
            ua = ub;
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_UniformDeflection::NbPoints"));
        }
        Ok(self.params.len() as i32)
    }
    pub fn parameter(&self, i: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_UniformDeflection::Parameter"));
        }
        Ok(self.params[(i - 1) as usize])
    }
    pub fn value(&self, i: i32) -> Result<Pnt> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_UniformDeflection::Value"));
        }
        Ok(self.points[(i - 1) as usize])
    }
    pub fn deflection(&self) -> f64 {
        self.deflection
    }
}

const MY_MAX_QUASI_FLESHE: i32 = 2000;

/// The two QuasiFleche recursions of GCPnts_QuasiUniformDeflection.cxx.
struct Quasi<'a, C: GcCurve + ?Sized> {
    c: &'a C,
    params: &'a mut Vec<f64>,
    points: &'a mut Vec<Pnt>,
    nb_calls: i32,
}

impl<C: GcCurve + ?Sized> Quasi<'_, C> {
    #[allow(clippy::too_many_arguments)]
    fn fleche_d1(
        &mut self,
        defl2: f64,
        udeb: f64,
        pdeb: &Pnt,
        vdeb: &Vec3,
        ufin: f64,
        pfin: &Pnt,
        vfin: &Vec3,
        nbmin: i32,
        eps: f64,
    ) -> Result<()> {
        self.nb_calls += 1;
        if self.nb_calls >= MY_MAX_QUASI_FLESHE {
            return Ok(());
        }
        let ptslength = self.points.len() as i32;
        if self.nb_calls > 100 && ptslength < 2 {
            return Ok(());
        }
        let mut udelta = ufin - udeb;
        let (pdelta, vdelta) = if nbmin > 2 {
            udelta /= (nbmin - 1) as f64;
            self.c.d1(udeb + udelta)?
        } else {
            (*pfin, *vfin)
        };
        let norme = Vec3::from_points(pdeb, &pdelta).square_magnitude();
        let mut fleche = 0.0;
        let mut fleche_ok = false;
        if norme > eps && norme > 16. * defl2 {
            let n1 = vdeb.square_magnitude();
            let n2 = vdelta.square_magnitude();
            if n1 > eps && n2 > eps {
                let d = vdeb.normalized()?.0 - vdelta.normalized()?.0;
                let normediff = d.square_modulus();
                if normediff > eps {
                    fleche = normediff * norme / 64.0;
                    fleche_ok = true;
                }
            }
        }
        let pmid = Pnt((pdeb.0 + pdelta.0) * 0.5);
        let pverif = self.c.d0(udeb + udelta * 0.5)?;
        let fleche_mid_mid = pmid.square_distance(&pverif);
        if fleche_ok {
            if fleche_mid_mid > norme / 4. + defl2 {
                fleche = fleche_mid_mid;
            }
        } else {
            fleche = fleche_mid_mid;
        }
        if fleche < defl2 {
            self.params.push(udeb + udelta);
            self.points.push(pdelta);
        } else {
            self.fleche_d1(defl2, udeb, pdeb, vdeb, udeb + udelta, &pdelta, &vdelta, 3, eps)?;
        }
        if nbmin > 2 {
            let nm = nbmin - (self.points.len() as i32 - ptslength);
            self.fleche_d1(defl2, udeb + udelta, &pdelta, &vdelta, ufin, pfin, vfin, nm, eps)?;
        }
        self.nb_calls -= 1;
        Ok(())
    }

    fn fleche_d0(&mut self, defl2: f64, udeb: f64, pdeb: &Pnt, ufin: f64, pfin: &Pnt, nbmin: i32) -> Result<()> {
        self.nb_calls += 1;
        if self.nb_calls >= MY_MAX_QUASI_FLESHE {
            return Ok(());
        }
        let ptslength = self.points.len() as i32;
        if self.nb_calls > 100 && ptslength < 2 {
            return Ok(());
        }
        let mut udelta = ufin - udeb;
        let pdelta = if nbmin > 2 {
            udelta /= (nbmin - 1) as f64;
            self.c.d0(udeb + udelta)?
        } else {
            *pfin
        };
        let pmid = Pnt((pdeb.0 + pdelta.0) * 0.5);
        let pverif = self.c.d0(udeb + udelta * 0.5)?;
        let fleche = pmid.square_distance(&pverif);
        if fleche < defl2 {
            self.params.push(udeb + udelta);
            self.points.push(pdelta);
        } else {
            self.fleche_d0(defl2, udeb, pdeb, udeb + udelta * 0.5, &pverif, 2)?;
            self.fleche_d0(defl2, udeb + udelta * 0.5, &pverif, udeb + udelta, &pdelta, 2)?;
        }
        if nbmin > 2 {
            let nm = nbmin - (self.points.len() as i32 - ptslength);
            self.fleche_d0(defl2, udeb + udelta, &pdelta, ufin, pfin, nm)?;
        }
        self.nb_calls -= 1;
        Ok(())
    }
}

/// GCPnts_QuasiUniformDeflection.
#[derive(Clone, Debug, Default)]
pub struct QuasiUniformDeflection {
    done: bool,
    deflection: f64,
    params: Vec<f64>,
    points: Vec<Pnt>,
    /// G1 or lower: C0 (the D0 recursion); higher: C1 (the D1 recursion).
    cont_c1: bool,
}

impl QuasiUniformDeflection {
    /// GCPnts_QuasiUniformDeflection(C, Deflection, U1, U2, Continuity).
    pub fn new<C: GcCurve + ?Sized>(c: &C, deflection: f64, u1: f64, u2: f64, continuity: Shape) -> Result<Self> {
        let mut s = Self { deflection, cont_c1: continuity > Shape::G1, ..Default::default() };
        let eps = c.resolution(precision::confusion())?.min(1.0e50);
        let t = def_type(c, Shape::C1)?;
        let a1 = u1.min(u2);
        let a2 = u1.max(u2);
        if (t == DefType::Curved || t == DefType::Composite)
            && (c.get_type() == CurveType::BSplineCurve || c.get_type() == CurveType::BezierCurve)
        {
            let max_par = c.first_parameter().abs().max(c.last_parameter().abs());
            if eps < occt_bspl::epsilon(max_par) {
                return Ok(s);
            }
        }
        s.done = match t {
            DefType::Linear => perform_linear(c, &mut s.params, &mut s.points, a1, a2)?,
            DefType::Circular => perform_circular(c, &mut s.params, &mut s.points, deflection, a1, a2)?,
            DefType::Curved => Self::perform_curve(&mut s.params, &mut s.points, c, deflection, a1, a2, eps, s.cont_c1)?,
            DefType::Composite => {
                // GetDefType tests C1 intervals, PerformComposite walks the C2 ones (OCCT's code).
                let nb = c.nb_intervals(Shape::C2)?;
                let ti = c.intervals(Shape::C2)?;
                let mut index = hunt(&ti, a1);
                let mut ua = a1;
                loop {
                    let ub = if index + 1 <= nb + 1 { a2.min(ti[index as usize]) } else { a2 };
                    if !Self::perform_curve(&mut s.params, &mut s.points, c, deflection, ua, ub, eps, s.cont_c1)? {
                        break false;
                    }
                    index += 1;
                    if index > nb || a2 < ti[(index - 1) as usize] {
                        break true;
                    }
                    s.params.pop();
                    s.points.pop();
                    ua = ub;
                }
            }
        };
        Ok(s)
    }
    /// GCPnts_QuasiUniformDeflection(C, Deflection, Continuity) on the curve's range.
    pub fn new_all<C: GcCurve + ?Sized>(c: &C, deflection: f64, continuity: Shape) -> Result<Self> {
        Self::new(c, deflection, c.first_parameter(), c.last_parameter(), continuity)
    }
    fn perform_curve<C: GcCurve + ?Sized>(
        params: &mut Vec<f64>,
        points: &mut Vec<Pnt>,
        c: &C,
        deflection: f64,
        u1: f64,
        u2: f64,
        eps: f64,
        cont_c1: bool,
    ) -> Result<bool> {
        let nbmin = 2;
        if !cont_c1 {
            let pdeb = c.d0(u1)?;
            params.push(u1);
            points.push(pdeb);
            let pfin = c.d0(u2)?;
            let mut q = Quasi { c, params, points, nb_calls: 0 };
            q.fleche_d0(deflection * deflection, u1, &pdeb, u2, &pfin, nbmin)?;
        } else {
            let (pdeb, ddeb) = c.d1(u1)?;
            params.push(u1);
            points.push(pdeb);
            let decreased_u2 = u2 - occt_bspl::epsilon(u2) * 10.0;
            let (pfin, dfin) = c.d1(decreased_u2)?;
            let mut q = Quasi { c, params, points, nb_calls: 0 };
            q.fleche_d1(deflection * deflection, u1, &pdeb, &ddeb, u2, &pfin, &dfin, nbmin, eps * eps)?;
        }
        Ok(true)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_QuasiUniformDeflection::NbPoints"));
        }
        Ok(self.params.len() as i32)
    }
    pub fn parameter(&self, i: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_QuasiUniformDeflection::Parameter"));
        }
        Ok(self.params[(i - 1) as usize])
    }
    pub fn value(&self, i: i32) -> Result<Pnt> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_QuasiUniformDeflection::Value"));
        }
        Ok(self.points[(i - 1) as usize])
    }
    pub fn deflection(&self) -> f64 {
        self.deflection
    }
}
