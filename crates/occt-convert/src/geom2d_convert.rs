//! Geom2dConvert (2D curves to B-splines, splitting) and its tools (ModelingData/TKGeomBase/Geom2dConvert:
//! Geom2dConvert.cxx, Geom2dConvert_CompCurveToBSplineCurve.cxx, Geom2dConvert_BSplineCurveKnotSplitting.cxx,
//! Geom2dConvert_BSplineCurveToBezierCurve.cxx). Offset curves need Geom2dConvert_ApproxCurve: not ported.

use crate::conic::{ConicToBSplineCurve, ParameterisationType};
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, Curve2d, GeomCurve2d};
use occt_geom::{Error, Result};
use occt_gp::gp2d::{Ax22d, Trsf2d, OX2D};
use occt_gp::{precision, Ax2d, Circ2d, Elips2d, Hypr2d, Parab2d};

const PCONF: f64 = precision::p_confusion();

/// BSplineCurveBuilder: mirror an indirect frame, then place on the conic's X axis.
fn bspline_curve_builder(position: &Ax22d, x_axis: &Ax2d, conv: &ConicToBSplineCurve) -> Result<BSplineCurve2d> {
    let mut c = BSplineCurve2d::new_rational(conv.poles.clone(), conv.weights.clone(), conv.knots.clone(), conv.mults.clone(), conv.degree, conv.periodic)?;
    if position.x_direction().crossed(position.y_direction()) < 0. {
        let mut sym = Trsf2d::default();
        sym.set_mirror_ax2d(&OX2D);
        c.transform(&sym)?;
    }
    let mut t = Trsf2d::default();
    t.set_transformation(x_axis, &OX2D);
    c.transform(&t)?;
    Ok(c)
}

fn bezier_to_bspline(b: &BezierCurve2d) -> Result<BSplineCurve2d> {
    let degree = b.degree();
    let knots = vec![0.0, 1.0];
    let mults = vec![degree + 1, degree + 1];
    if b.is_rational() {
        BSplineCurve2d::new_rational(b.poles(), b.weights(), knots, mults, degree, false)
    } else {
        BSplineCurve2d::new(b.poles(), knots, mults, degree, false)
    }
}

fn conic_arc(position: &Ax22d, x_axis: &Ax2d, make: &dyn Fn(f64, f64) -> Result<ConicToBSplineCurve>, u1: f64, u2: f64, p: ParameterisationType) -> Result<BSplineCurve2d> {
    if p != ParameterisationType::RationalC1 || u2 - u1 < 6. {
        return bspline_curve_builder(position, x_axis, &make(u1, u2)?);
    }
    let umed = (u1 + u2) * 0.5;
    let c1 = bspline_curve_builder(position, x_axis, &make(u1, umed)?)?;
    let c2 = bspline_curve_builder(position, x_axis, &make(umed, u2)?)?;
    let mut cc = CompCurveToBSplineCurve2d::with_curve(&Curve2d::BSpline(c1), p)?;
    cc.add(&Curve2d::BSpline(c2), PCONF, true)?;
    Ok(cc.bspline_curve().expect("curve").clone())
}

/// Geom2dConvert::CurveToBSplineCurve.
pub fn curve_to_bspline_curve(c: &Curve2d, p: ParameterisationType) -> Result<BSplineCurve2d> {
    if let Curve2d::Trimmed(ctrim) = c {
        let curv: &Curve2d = ctrim.basis_curve();
        let mut u1 = ctrim.first_parameter();
        let mut u2 = ctrim.last_parameter();
        if !curv.is_periodic() {
            if u1 < curv.first_parameter() {
                u1 = curv.first_parameter();
            }
            if u2 > curv.last_parameter() {
                u2 = curv.last_parameter();
            }
        }
        return match curv {
            Curve2d::Line(_) => {
                let poles = vec![ctrim.start_point()?, ctrim.end_point()?];
                let knots = vec![ctrim.first_parameter(), ctrim.last_parameter()];
                BSplineCurve2d::new(poles, knots, vec![2, 2], 1, false)
            }
            Curve2d::Circle(circ) => {
                let c2d = Circ2d::new(&OX2D, circ.radius(), true)?;
                conic_arc(circ.position(), &circ.x_axis(), &|a, b| ConicToBSplineCurve::circle_arc(&c2d, a, b, p), u1, u2, p)
            }
            Curve2d::Ellipse(e) => {
                let e2d = Elips2d::new(&OX2D, e.major_radius(), e.minor_radius(), true)?;
                conic_arc(e.position(), &e.x_axis(), &|a, b| ConicToBSplineCurve::ellipse_arc(&e2d, a, b, p), u1, u2, p)
            }
            Curve2d::Hyperbola(h) => {
                let h2d = Hypr2d::new(&OX2D, h.major_radius(), h.minor_radius(), true)?;
                bspline_curve_builder(h.position(), &h.x_axis(), &ConicToBSplineCurve::hyperbola(&h2d, u1, u2)?)
            }
            Curve2d::Parabola(pb) => {
                let p2d = Parab2d::new(&OX2D, pb.focal(), true)?;
                bspline_curve_builder(pb.position(), &pb.x_axis(), &ConicToBSplineCurve::parabola(&p2d, u1, u2)?)
            }
            Curve2d::Bezier(b) => {
                let mut cb = b.clone();
                cb.segment(u1, u2)?;
                bezier_to_bspline(&cb)
            }
            Curve2d::BSpline(b) => {
                let mut tc = b.clone();
                tc.segment(u1, u2, PCONF)?;
                Ok(tc)
            }
            Curve2d::Offset(_) => Err(Error::NotImplemented("Geom2dConvert_ApproxCurve (offset curve)")),
            _ => Err(Error::Domain("No such curve")),
        };
    }
    match c {
        Curve2d::Ellipse(e) => {
            let e2d = Elips2d::new(&OX2D, e.major_radius(), e.minor_radius(), true)?;
            let mut r = bspline_curve_builder(e.position(), &e.x_axis(), &ConicToBSplineCurve::ellipse(&e2d, p)?)?;
            r.set_periodic();
            Ok(r)
        }
        Curve2d::Circle(circ) => {
            let c2d = Circ2d::new(&OX2D, circ.radius(), true)?;
            let mut r = bspline_curve_builder(circ.position(), &circ.x_axis(), &ConicToBSplineCurve::circle(&c2d, p)?)?;
            r.set_periodic();
            Ok(r)
        }
        Curve2d::Bezier(b) => bezier_to_bspline(b),
        Curve2d::BSpline(b) => Ok(b.clone()),
        Curve2d::Offset(_) => Err(Error::NotImplemented("Geom2dConvert_ApproxCurve (offset curve)")),
        _ => Err(Error::Domain("No such curve")),
    }
}

/// Geom2dConvert::SplitBSplineCurve(C, FromK1, ToK2, SameOrientation). OCCT throws OutOfRange for knots outside
/// the curve.
pub fn split_bspline_curve_knots(c: &BSplineCurve2d, from_k1: i32, to_k2: i32, same_orientation: bool) -> Result<BSplineCurve2d> {
    if from_k1 == to_k2 {
        return Err(Error::Domain("Geom2dConvert::SplitBSplineCurve"));
    }
    let first_k = from_k1.min(to_k2);
    let last_k = from_k1.max(to_k2);
    if first_k < c.first_u_knot_index() || last_k > c.last_u_knot_index() {
        return Err(Error::OutOfRange("Geom2dConvert::SplitBSplineCurve"));
    }
    let mut nc = c.clone();
    nc.segment(c.knot(first_k)?, c.knot(last_k)?, PCONF)?;
    if c.is_periodic() {
        if !same_orientation {
            nc.reverse();
        }
    } else if from_k1 > to_k2 {
        nc.reverse();
    }
    Ok(nc)
}

/// Geom2dConvert::SplitBSplineCurve(C, FromU1, ToU2, ParametricTolerance, SameOrientation).
pub fn split_bspline_curve_params(c: &BSplineCurve2d, from_u1: f64, to_u2: f64, _tol: f64, same_orientation: bool) -> Result<BSplineCurve2d> {
    let mut c1 = c.clone();
    c1.segment(from_u1.min(to_u2), from_u1.max(to_u2), PCONF)?;
    if c.is_periodic() {
        if !same_orientation {
            c1.reverse();
        }
    } else if from_u1 > to_u2 {
        c1.reverse();
    }
    Ok(c1)
}

/// Geom2dConvert_CompCurveToBSplineCurve. Unlike the 3D tool it tests the end poles (squared distances) and
/// always applies the derivative ratio and removes the junction knot down to multiplicity 0.
#[derive(Clone, Debug)]
pub struct CompCurveToBSplineCurve2d {
    curve: Option<BSplineCurve2d>,
    tol: f64,
    ty: ParameterisationType,
}

impl CompCurveToBSplineCurve2d {
    pub fn new(p: ParameterisationType) -> Self {
        CompCurveToBSplineCurve2d { curve: None, tol: precision::confusion(), ty: p }
    }

    pub fn with_curve(basis: &Curve2d, p: ParameterisationType) -> Result<Self> {
        let curve = match basis {
            Curve2d::BSpline(b) => b.clone(),
            _ => curve_to_bspline_curve(basis, p)?,
        };
        Ok(CompCurveToBSplineCurve2d { curve: Some(curve), tol: precision::confusion(), ty: p })
    }

    /// Add(NewCurve, Tolerance, After).
    pub fn add(&mut self, new_curve: &Curve2d, tolerance: f64, after: bool) -> Result<bool> {
        let mut bs = match new_curve {
            Curve2d::BSpline(b) => b.clone(),
            _ => curve_to_bspline_curve(new_curve, self.ty)?,
        };
        let Some(my) = self.curve.take() else {
            self.curve = Some(bs);
            return Ok(true);
        };
        self.tol = tolerance;
        let sq_tol = tolerance * tolerance;
        let (lbs, lcb) = (bs.nb_poles(), my.nb_poles());
        let m1 = my.pole(1)?;
        let mn = my.pole(lcb)?;
        let b1 = bs.pole(1)?;
        let bn = bs.pole(lbs)?;
        let mut d1 = m1.square_distance(&b1);
        let mut d2 = m1.square_distance(&bn);
        let is_before_reversed = (m1.square_distance(&b1) < sq_tol) && (d1 < d2);
        let mut is_before = (m1.square_distance(&bn) < sq_tol) || is_before_reversed;
        d1 = mn.square_distance(&b1);
        d2 = mn.square_distance(&bn);
        let is_after_reversed = (mn.square_distance(&bn) < sq_tol) && (d2 < d1);
        let mut is_after = (mn.square_distance(&b1) < sq_tol) || is_after_reversed;
        if is_before && is_after {
            if after {
                is_before = false;
            } else {
                is_after = false;
            }
        }
        if is_after {
            if is_after_reversed {
                bs.reverse();
            }
            self.curve = Some(self.join(my, bs, true)?);
            Ok(true)
        } else if is_before {
            if is_before_reversed {
                bs.reverse();
            }
            self.curve = Some(self.join(bs, my, false)?);
            Ok(true)
        } else {
            self.curve = Some(my);
            Ok(false)
        }
    }

    fn join(&self, mut first: BSplineCurve2d, mut second: BSplineCurve2d, after: bool) -> Result<BSplineCurve2d> {
        let deg = first.degree().max(second.degree());
        if first.degree() < deg {
            first.increase_degree(deg)?;
        }
        if second.degree() < deg {
            second.increase_degree(deg)?;
        }
        let mut ratio = 1.0;
        let (np1, np2) = (first.nb_poles() as usize, second.nb_poles() as usize);
        let (nk1, nk2) = (first.nb_knots() as usize, second.nb_knots() as usize);
        let mut noeuds = vec![0.0; nk1 + nk2 - 1];
        let mut poles = vec![occt_gp::Pnt2d::default(); np1 + np2 - 1];
        let mut poids = vec![0.0; np1 + np2 - 1];
        let mut mults = vec![0i32; nk1 + nk2 - 1];
        let l1 = first.dn(first.last_parameter(), 1)?.magnitude();
        let l2 = second.dn(second.first_parameter(), 1)?.magnitude();
        if l1 > precision::confusion() && l2 > precision::confusion() {
            ratio = l1 / l2;
        }
        if ratio < precision::confusion() || ratio > 1. / precision::confusion() {
            ratio = 1.;
        }
        let (ratio1, delta1, ratio2, delta2, u_raccord);
        if after {
            ratio1 = 1.;
            delta1 = 0.;
            ratio2 = 1. / ratio;
            delta2 = ratio2 * second.knot(1)? - first.knot(nk1 as i32)?;
            u_raccord = first.last_parameter();
        } else {
            ratio1 = ratio;
            delta1 = ratio1 * first.knot(nk1 as i32)? - second.knot(1)?;
            ratio2 = 1.;
            delta2 = 0.;
            u_raccord = second.first_parameter();
        }
        let fk = first.knots();
        let fm = first.multiplicities();
        for ii in 0..nk1 - 1 {
            noeuds[ii] = ratio1 * fk[ii] - delta1;
            mults[ii] = fm[ii];
        }
        noeuds[nk1 - 1] = u_raccord;
        mults[nk1 - 1] = first.degree();
        let sk = second.knots();
        let sm = second.multiplicities();
        for ii in 1..nk2 {
            noeuds[nk1 - 1 + ii] = ratio2 * sk[ii] - delta2;
            mults[nk1 - 1 + ii] = sm[ii];
        }
        let mut r = first.weight(np1 as i32)?;
        r /= second.weight(1)?;
        let fp = first.poles();
        let fw = first.weights();
        poles[..np1 - 1].copy_from_slice(&fp[..np1 - 1]);
        poids[..np1 - 1].copy_from_slice(&fw[..np1 - 1]);
        let sp = second.poles();
        let sw = second.weights();
        for ii in 0..np2 {
            poles[np1 - 1 + ii] = sp[ii];
            poids[np1 - 1 + ii] = r * sw[ii];
        }
        let mut curve = BSplineCurve2d::new_rational(poles, poids, noeuds, mults.clone(), deg, false)?;
        let mut ok = true;
        let mut m = mults[nk1 - 1];
        while m > 0 && ok {
            m -= 1;
            ok = curve.remove_knot(nk1 as i32, m, self.tol)?;
        }
        Ok(curve)
    }

    pub fn bspline_curve(&self) -> Option<&BSplineCurve2d> {
        self.curve.as_ref()
    }
    pub fn clear(&mut self) {
        self.curve = None;
    }
}

/// Geom2dConvert_BSplineCurveKnotSplitting.
pub fn bspline_curve_knot_splitting(c: &BSplineCurve2d, continuity_range: i32) -> Result<Vec<i32>> {
    crate::geom_convert::knot_splitting(c.first_u_knot_index(), c.last_u_knot_index(), c.degree(), c.multiplicities(), continuity_range)
}

/// Geom2dConvert_BSplineCurveToBezierCurve (a periodic curve is first made non-periodic).
#[derive(Clone, Debug)]
pub struct BSplineCurveToBezierCurve2d {
    pub curve: BSplineCurve2d,
}

impl BSplineCurveToBezierCurve2d {
    pub fn new(basis: &BSplineCurve2d) -> Result<Self> {
        let mut c = basis.clone();
        if c.is_periodic() {
            c.set_not_periodic();
        }
        let uf = c.first_parameter();
        let ul = c.last_parameter();
        c.segment(uf, ul, PCONF)?;
        let (f, l, d) = (c.first_u_knot_index(), c.last_u_knot_index(), c.degree());
        c.increase_multiplicity_range(f, l, d)?;
        Ok(BSplineCurveToBezierCurve2d { curve: c })
    }

    pub fn with_range(basis: &BSplineCurve2d, u1: f64, u2: f64, parametric_tolerance: f64) -> Result<Self> {
        if u2 - u1 < parametric_tolerance {
            return Err(Error::Domain("GeomConvert_BSplineCurveToBezierSurface"));
        }
        let (mut uf, mut ul) = (u1, u2);
        let ptol = parametric_tolerance / 2.;
        let mut c = basis.clone();
        if c.is_periodic() {
            c.set_not_periodic();
        }
        let (i1, i2) = c.locate_u(u1, ptol, false);
        if i1 == i2 && c.knot(i1)? > u1 {
            uf = c.knot(i1)?;
        }
        let (i1, i2) = c.locate_u(u2, ptol, false);
        if i1 == i2 && c.knot(i1)? < u2 {
            ul = c.knot(i1)?;
        }
        c.segment(uf, ul, PCONF)?;
        let (f, l, d) = (c.first_u_knot_index(), c.last_u_knot_index(), c.degree());
        c.increase_multiplicity_range(f, l, d)?;
        Ok(BSplineCurveToBezierCurve2d { curve: c })
    }

    pub fn nb_arcs(&self) -> i32 {
        self.curve.nb_knots() - 1
    }

    pub fn arc(&self, index: i32) -> Result<BezierCurve2d> {
        if index < 1 || index > self.curve.nb_knots() - 1 {
            return Err(Error::OutOfRange("Geom2dConvert_BSplineCurveToBezierCurve"));
        }
        let deg = self.curve.degree();
        let mut poles = Vec::with_capacity(deg as usize + 1);
        for i in 1..=deg + 1 {
            poles.push(self.curve.pole(i + deg * (index - 1))?);
        }
        if self.curve.is_rational() {
            let mut w = Vec::with_capacity(deg as usize + 1);
            for i in 1..=deg + 1 {
                w.push(self.curve.weight(i + deg * (index - 1))?);
            }
            BezierCurve2d::new_rational(poles, &w)
        } else {
            BezierCurve2d::new(poles)
        }
    }

    pub fn knots(&self) -> &[f64] {
        self.curve.knots()
    }
}
