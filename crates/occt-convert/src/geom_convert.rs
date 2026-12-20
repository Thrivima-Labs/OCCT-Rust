//! GeomConvert (3D curves and surfaces to B-splines, splitting) and the GeomConvert_* tools
//! (ModelingData/TKGeomBase/GeomConvert: GeomConvert.cxx, GeomConvert_1.cxx, GeomConvert_CompCurveToBSplineCurve.cxx,
//! GeomConvert_BSplineCurveKnotSplitting.cxx, GeomConvert_BSplineCurveToBezierCurve.cxx,
//! GeomConvert_BSplineSurfaceKnotSplitting.cxx, GeomConvert_BSplineSurfaceToBezierSurface.cxx).
//!
//! OCCT's handles become owned values: a converter returns a new `BSplineCurve` / `BSplineSurface`; inputs are
//! never modified. The branches that need GeomConvert_ApproxCurve / GeomConvert_ApproxSurface (offset curves,
//! offset surfaces without an equivalent elementary surface) are not ported and return
//! `Error::NotImplemented`.

use crate::conic::{ConicToBSplineCurve, ParameterisationType};
use crate::elementary::ElementarySurfaceToBSplineSurface;
use crate::trig::cos1;
use occt_bspl::bsplclib;
use occt_geom::{BSplineCurve, BSplineSurface, BezierCurve, BezierSurface, Curve, Error, GeomCurve, GeomSurface, Result, Surface, TrimmedCurve};
use occt_gp::{elclib, gp, precision, Ax3, Circ2d, Elips2d, GTrsf, Hypr2d, Parab2d, Pnt, Trsf, Vec3};
use std::f64::consts::PI;
use std::sync::Arc;

const PCONF: f64 = precision::p_confusion();

/// BSplineCurveBuilder: the 2D B-spline of a conic in its own plane, placed on the conic's frame.
fn bspline_curve_builder(position: &occt_gp::Ax2, conv: &ConicToBSplineCurve) -> Result<BSplineCurve> {
    let poles: Vec<Pnt> = conv.poles.iter().map(|p| Pnt::new(p.x(), p.y(), 0.0)).collect();
    let mut c = BSplineCurve::new_rational(poles, conv.weights.clone(), conv.knots.clone(), conv.mults.clone(), conv.degree, conv.periodic, true)?;
    let mut t = Trsf::default();
    t.set_transformation(&Ax3::from_ax2(position), &Ax3::from_ax2(&gp::XOY));
    c.transform(&t)?;
    Ok(c)
}

/// A Bezier curve as a B-spline on [0, 1].
fn bezier_to_bspline(b: &BezierCurve) -> Result<BSplineCurve> {
    let degree = b.degree();
    let knots = vec![0.0, 1.0];
    let mults = vec![degree + 1, degree + 1];
    if b.is_rational() {
        BSplineCurve::new_rational(b.poles().to_vec(), b.weights(), knots, mults, degree, false, true)
    } else {
        BSplineCurve::new(b.poles().to_vec(), knots, mults, degree, false)
    }
}

/// Circle or ellipse arc, with the RationalC1 split of arcs of 6 or more.
fn conic_arc(position: &occt_gp::Ax2, make: &dyn Fn(f64, f64) -> Result<ConicToBSplineCurve>, u1: f64, u2: f64, p: ParameterisationType) -> Result<BSplineCurve> {
    if p != ParameterisationType::RationalC1 || u2 - u1 < 6. {
        return bspline_curve_builder(position, &make(u1, u2)?);
    }
    let umed = (u1 + u2) * 0.5;
    let c1 = bspline_curve_builder(position, &make(u1, umed)?)?;
    let c2 = bspline_curve_builder(position, &make(umed, u2)?)?;
    let mut cc = CompCurveToBSplineCurve::with_curve(&Curve::BSpline(c1), p)?;
    cc.add(&Curve::BSpline(c2), PCONF, true, true, 0)?;
    Ok(cc.bspline_curve().expect("curve").clone())
}

/// GeomConvert::CurveToBSplineCurve: the B-spline form of a bounded or closed curve.
pub fn curve_to_bspline_curve(c: &Curve, p: ParameterisationType) -> Result<BSplineCurve> {
    if let Curve::Trimmed(ctrim) = c {
        let curv: &Curve = ctrim.basis_curve();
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
            Curve::Line(_) => {
                let poles = vec![ctrim.start_point()?, ctrim.end_point()?];
                let knots = vec![ctrim.first_parameter(), ctrim.last_parameter()];
                BSplineCurve::new(poles, knots, vec![2, 2], 1, false)
            }
            Curve::Circle(circ) => {
                let c2d = Circ2d::new(&occt_gp::gp2d::OX2D, circ.radius(), true)?;
                conic_arc(circ.position(), &|a, b| ConicToBSplineCurve::circle_arc(&c2d, a, b, p), u1, u2, p)
            }
            Curve::Ellipse(e) => {
                let e2d = Elips2d::new(&occt_gp::gp2d::OX2D, e.major_radius(), e.minor_radius(), true)?;
                conic_arc(e.position(), &|a, b| ConicToBSplineCurve::ellipse_arc(&e2d, a, b, p), u1, u2, p)
            }
            Curve::Hyperbola(h) => {
                let h2d = Hypr2d::new(&occt_gp::gp2d::OX2D, h.major_radius(), h.minor_radius(), true)?;
                bspline_curve_builder(h.position(), &ConicToBSplineCurve::hyperbola(&h2d, u1, u2)?)
            }
            Curve::Parabola(pb) => {
                let p2d = Parab2d::new(&occt_gp::gp2d::OX2D, pb.focal(), true)?;
                bspline_curve_builder(pb.position(), &ConicToBSplineCurve::parabola(&p2d, u1, u2)?)
            }
            Curve::Bezier(b) => {
                let mut cb = b.clone();
                cb.segment(u1, u2)?;
                bezier_to_bspline(&cb)
            }
            Curve::BSpline(b) => {
                let mut tc = b.clone();
                if tc.is_periodic() {
                    let uf = tc.first_parameter();
                    let ul = tc.last_parameter();
                    let (a, bb) = elclib::adjust_periodic(uf, ul, precision::confusion(), u1, u2);
                    u1 = a;
                    u2 = bb;
                    if (u1 - uf).abs() <= precision::confusion() && (u2 - ul).abs() <= precision::confusion() {
                        tc.set_not_periodic();
                    }
                }
                tc.segment(u1, u2, PCONF)?;
                Ok(tc)
            }
            Curve::Offset(_) => Err(Error::NotImplemented("GeomConvert_ApproxCurve (offset curve)")),
            _ => Err(Error::Domain("No such curve")),
        };
    }
    match c {
        Curve::Ellipse(e) => {
            let e2d = Elips2d::new(&occt_gp::gp2d::OX2D, e.major_radius(), e.minor_radius(), true)?;
            let mut r = bspline_curve_builder(e.position(), &ConicToBSplineCurve::ellipse(&e2d, p)?)?;
            r.set_periodic();
            Ok(r)
        }
        Curve::Circle(circ) => {
            let c2d = Circ2d::new(&occt_gp::gp2d::OX2D, circ.radius(), true)?;
            let mut r = bspline_curve_builder(circ.position(), &ConicToBSplineCurve::circle(&c2d, p)?)?;
            r.set_periodic();
            Ok(r)
        }
        Curve::Bezier(b) => bezier_to_bspline(b),
        Curve::BSpline(b) => Ok(b.clone()),
        Curve::Offset(_) => Err(Error::NotImplemented("GeomConvert_ApproxCurve (offset curve)")),
        _ => Err(Error::Domain("No such curve")),
    }
}

/// GeomConvert::SplitBSplineCurve(C, FromK1, ToK2, SameOrientation): the part between two knots.
pub fn split_bspline_curve_knots(c: &BSplineCurve, from_k1: i32, to_k2: i32, same_orientation: bool) -> Result<BSplineCurve> {
    let the_first = c.first_u_knot_index();
    let the_last = c.last_u_knot_index();
    if from_k1 == to_k2 {
        return Err(Error::Domain("GeomConvert::SplitBSplineCurve"));
    }
    let first_k = from_k1.min(to_k2);
    let last_k = from_k1.max(to_k2);
    if first_k < the_first || last_k > the_last {
        return Err(Error::Domain("GeomConvert::SplitBSplineCurve"));
    }
    let mut c1 = c.clone();
    c1.segment(c.knot(first_k)?, c.knot(last_k)?, PCONF)?;
    if c.is_periodic() {
        if !same_orientation {
            c1.reverse();
        }
    } else if from_k1 > to_k2 {
        c1.reverse();
    }
    Ok(c1)
}

/// GeomConvert::SplitBSplineCurve(C, FromU1, ToU2, ParametricTolerance, SameOrientation).
pub fn split_bspline_curve_params(c: &BSplineCurve, from_u1: f64, to_u2: f64, _tol: f64, same_orientation: bool) -> Result<BSplineCurve> {
    let first_u = from_u1.min(to_u2);
    let last_u = from_u1.max(to_u2);
    let mut c1 = c.clone();
    c1.segment(first_u, last_u, PCONF)?;
    if c.is_periodic() {
        if !same_orientation {
            c1.reverse();
        }
    } else if from_u1 > to_u2 {
        c1.reverse();
    }
    Ok(c1)
}

/// GeomConvert_CompCurveToBSplineCurve: concatenation of bounded curves into one B-spline.
#[derive(Clone, Debug)]
pub struct CompCurveToBSplineCurve {
    curve: Option<BSplineCurve>,
    tol: f64,
    ty: ParameterisationType,
}

impl CompCurveToBSplineCurve {
    /// GeomConvert_CompCurveToBSplineCurve(Parameterisation): empty.
    pub fn new(p: ParameterisationType) -> Self {
        CompCurveToBSplineCurve { curve: None, tol: precision::confusion(), ty: p }
    }

    /// GeomConvert_CompCurveToBSplineCurve(BasisCurve, Parameterisation).
    pub fn with_curve(basis: &Curve, p: ParameterisationType) -> Result<Self> {
        let curve = match basis {
            Curve::BSpline(b) => b.clone(),
            _ => curve_to_bspline_curve(basis, p)?,
        };
        Ok(CompCurveToBSplineCurve { curve: Some(curve), tol: precision::confusion(), ty: p })
    }

    /// Add(NewCurve, Tolerance, After, WithRatio, MinM): joins `new_curve` at whichever end it touches (within
    /// `tolerance`), reversing it if needed. False when it touches neither end.
    pub fn add(&mut self, new_curve: &Curve, tolerance: f64, after: bool, with_ratio: bool, min_m: i32) -> Result<bool> {
        let mut bs = match new_curve {
            Curve::BSpline(b) => b.clone(),
            _ => curve_to_bspline_curve(new_curve, self.ty)?,
        };
        let Some(my) = self.curve.take() else {
            self.curve = Some(bs);
            return Ok(true);
        };
        self.tol = tolerance;
        let cs = my.start_point();
        let ce = my.end_point();
        let bs_s = bs.start_point();
        let bs_e = bs.end_point();
        let mut avant = (cs.distance(&bs_s) < self.tol) || (cs.distance(&bs_e) < self.tol);
        let mut apres = (ce.distance(&bs_s) < self.tol) || (ce.distance(&bs_e) < self.tol);
        if avant && apres {
            if after {
                avant = false;
            } else {
                apres = false;
            }
        }
        if apres {
            if ce.distance(&bs_e) < self.tol {
                bs.reverse();
            }
            self.curve = Some(self.join(my, bs, true, with_ratio, min_m)?);
            Ok(true)
        } else if avant {
            if cs.distance(&bs_s) < self.tol {
                bs.reverse();
            }
            self.curve = Some(self.join(bs, my, false, with_ratio, min_m)?);
            Ok(true)
        } else {
            self.curve = Some(my);
            Ok(false)
        }
    }

    /// The private Add(FirstCurve, SecondCurve, After, WithRatio, MinM).
    fn join(&self, mut first: BSplineCurve, mut second: BSplineCurve, after: bool, with_ratio: bool, min_m: i32) -> Result<BSplineCurve> {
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
        let mut poles = vec![Pnt::default(); np1 + np2 - 1];
        let mut poids = vec![0.0; np1 + np2 - 1];
        let mut mults = vec![0i32; nk1 + nk2 - 1];
        if with_ratio {
            let l1 = first.dn(first.last_parameter(), 1)?.magnitude();
            let l2 = second.dn(second.first_parameter(), 1)?.magnitude();
            if l1 > precision::confusion() && l2 > precision::confusion() {
                ratio = l1 / l2;
            }
            if ratio < precision::confusion() || ratio > 1. / precision::confusion() {
                ratio = 1.;
            }
        }
        let (ratio1, delta1, ratio2, delta2);
        if after {
            ratio1 = 1.;
            delta1 = 0.;
            ratio2 = 1. / ratio;
            delta2 = ratio2 * second.knot(1)? - first.knot(nk1 as i32)?;
        } else {
            ratio1 = ratio;
            delta1 = ratio1 * first.knot(nk1 as i32)? - second.knot(1)?;
            ratio2 = 1.;
            delta2 = 0.;
        }
        let fk = first.knots();
        let fm = first.multiplicities();
        for ii in 0..nk1 {
            noeuds[ii] = ratio1 * fk[ii] - delta1;
            if ii > 0 {
                let mut eps = occt_bspl::epsilon(noeuds[ii - 1].abs());
                if eps < 5.0e-10 {
                    eps = 5.0e-10;
                }
                if noeuds[ii] - noeuds[ii - 1] <= eps {
                    noeuds[ii] += eps;
                }
            }
            mults[ii] = fm[ii];
        }
        mults[nk1 - 1] = first.degree();
        let sk = second.knots();
        let sm = second.multiplicities();
        let mut jj = nk1;
        for ii in 1..nk2 {
            noeuds[jj] = ratio2 * sk[ii] - delta2;
            let mut eps = occt_bspl::epsilon(noeuds[jj - 1].abs());
            if eps < 5.0e-10 {
                eps = 5.0e-10;
            }
            if noeuds[jj] - noeuds[jj - 1] <= eps {
                noeuds[jj] += eps;
            }
            mults[jj] = sm[ii];
            jj += 1;
        }
        let mut r = first.weight(np1 as i32)?;
        r /= second.weight(1)?;
        let fp = first.poles();
        let fw = first.weights();
        for ii in 0..np1 - 1 {
            poles[ii] = fp[ii];
            poids[ii] = fw[ii];
        }
        let sp = second.poles();
        let sw = second.weights();
        for ii in 0..np2 {
            poles[np1 - 1 + ii] = sp[ii];
            poids[np1 - 1 + ii] = r * sw[ii];
        }
        let mut curve = BSplineCurve::new_rational(poles, poids, noeuds, mults.clone(), deg, false, true)?;
        let mut ok = true;
        let mut m = mults[nk1 - 1];
        while m > min_m && ok {
            m -= 1;
            ok = curve.remove_knot(nk1 as i32, m, self.tol)?;
        }
        Ok(curve)
    }

    pub fn bspline_curve(&self) -> Option<&BSplineCurve> {
        self.curve.as_ref()
    }
    pub fn clear(&mut self) {
        self.curve = None;
    }
}

/// GeomConvert_BSplineCurveKnotSplitting: the knot indices where the curve is less than C(ContinuityRange).
pub fn bspline_curve_knot_splitting(c: &BSplineCurve, continuity_range: i32) -> Result<Vec<i32>> {
    knot_splitting(c.first_u_knot_index(), c.last_u_knot_index(), c.degree(), c.multiplicities(), continuity_range)
}

pub(crate) fn knot_splitting(first: i32, last: i32, degree: i32, mults: &[i32], continuity_range: i32) -> Result<Vec<i32>> {
    if continuity_range < 0 {
        return Err(Error::Range("GeomConvert_BSplineCurveKnotSplitting"));
    }
    if continuity_range == 0 {
        return Ok(vec![first, last]);
    }
    let mmax = bsplclib::max_knot_mult(mults, first, last);
    if degree - mmax >= continuity_range {
        return Ok(vec![first, last]);
    }
    let mut split = vec![first];
    let mut index = first + 1;
    while index < last {
        if degree - mults[(index - 1) as usize] < continuity_range {
            split.push(index);
        }
        index += 1;
    }
    split.push(index);
    Ok(split)
}

/// GeomConvert_BSplineSurfaceKnotSplitting: U and V split indices. OCCT's V branch stores the V result in the U
/// array when the surface is already smooth enough in V (a bug kept here): the U splits are then replaced and
/// the V splits are `None` (OCCT leaves a null handle that NbVSplits would dereference).
pub fn bspline_surface_knot_splitting(s: &BSplineSurface, u_continuity: i32, v_continuity: i32) -> Result<(Vec<i32>, Option<Vec<i32>>)> {
    if u_continuity < 0 || v_continuity < 0 {
        return Err(Error::Range("GeomConvert_BSplineSurfaceKnotSplitting"));
    }
    let mut u = knot_splitting(s.first_u_knot_index(), s.last_u_knot_index(), s.u_degree(), s.u_multiplicities(), u_continuity)?;
    let (fv, lv) = (s.first_v_knot_index(), s.last_v_knot_index());
    let v = if v_continuity == 0 {
        Some(vec![fv, lv])
    } else if s.v_degree() - bsplclib::max_knot_mult(s.v_multiplicities(), fv, lv) >= v_continuity {
        u = vec![fv, lv];
        None
    } else {
        Some(knot_splitting(fv, lv, s.v_degree(), s.v_multiplicities(), v_continuity)?)
    };
    Ok((u, v))
}

/// GeomConvert_BSplineCurveToBezierCurve: the curve with every knot at full multiplicity; arcs are Bezier.
#[derive(Clone, Debug)]
pub struct BSplineCurveToBezierCurve {
    pub curve: BSplineCurve,
}

impl BSplineCurveToBezierCurve {
    pub fn new(basis: &BSplineCurve) -> Result<Self> {
        let mut c = basis.clone();
        let uf = c.first_parameter();
        let ul = c.last_parameter();
        c.segment(uf, ul, PCONF)?;
        let (f, l, d) = (c.first_u_knot_index(), c.last_u_knot_index(), c.degree());
        c.increase_multiplicity_range(f, l, d)?;
        Ok(BSplineCurveToBezierCurve { curve: c })
    }

    /// The (U1, U2) form: snaps U1/U2 to a knot within ParametricTolerance / 2.
    pub fn with_range(basis: &BSplineCurve, u1: f64, u2: f64, parametric_tolerance: f64) -> Result<Self> {
        if u2 - u1 < parametric_tolerance {
            return Err(Error::Domain("GeomConvert_BSplineCurveToBezierSurface"));
        }
        let (mut uf, mut ul) = (u1, u2);
        let ptol = parametric_tolerance / 2.;
        let mut c = basis.clone();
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
        Ok(BSplineCurveToBezierCurve { curve: c })
    }

    pub fn nb_arcs(&self) -> i32 {
        self.curve.nb_knots() - 1
    }

    /// Arc(Index): the Bezier arc between knots Index and Index + 1.
    pub fn arc(&self, index: i32) -> Result<BezierCurve> {
        if index < 1 || index > self.curve.nb_knots() - 1 {
            return Err(Error::OutOfRange("GeomConvert_BSplineCurveToBezierCurve"));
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
            BezierCurve::new_rational(poles, w)
        } else {
            BezierCurve::new(poles)
        }
    }

    pub fn knots(&self) -> &[f64] {
        self.curve.knots()
    }
}

/// GeomConvert_BSplineSurfaceToBezierSurface: the surface with every knot at full multiplicity.
#[derive(Clone, Debug)]
pub struct BSplineSurfaceToBezierSurface {
    pub surface: BSplineSurface,
}

impl BSplineSurfaceToBezierSurface {
    pub fn new(basis: &BSplineSurface) -> Result<Self> {
        let mut s = basis.clone();
        let (u1, u2, v1, v2) = s.bounds();
        s.segment(u1, u2, v1, v2, PCONF, PCONF)?;
        Self::finish(s)
    }

    fn finish(mut s: BSplineSurface) -> Result<Self> {
        let (f, l, d) = (s.first_u_knot_index(), s.last_u_knot_index(), s.u_degree());
        s.increase_u_multiplicity_range(f, l, d)?;
        let (f, l, d) = (s.first_v_knot_index(), s.last_v_knot_index(), s.v_degree());
        s.increase_v_multiplicity_range(f, l, d)?;
        Ok(BSplineSurfaceToBezierSurface { surface: s })
    }

    /// The (U1, U2, V1, V2) form: snaps each bound to a knot within ParametricTolerance / 2.
    pub fn with_range(basis: &BSplineSurface, u1: f64, u2: f64, v1: f64, v2: f64, parametric_tolerance: f64) -> Result<Self> {
        if (u2 - u1 < parametric_tolerance) || (v2 - v1 < parametric_tolerance) {
            return Err(Error::Domain("GeomConvert_BSplineSurfaceToBezierSurface"));
        }
        let (mut uf, mut ul, mut vf, mut vl) = (u1, u2, v1, v2);
        let ptol = parametric_tolerance / 2.;
        let mut s = basis.clone();
        let (i1, i2) = s.locate_u(u1, ptol, false)?;
        if i1 == i2 && s.u_knot(i1)? > u1 {
            uf = s.u_knot(i1)?;
        }
        let (i1, i2) = s.locate_u(u2, ptol, false)?;
        if i1 == i2 && s.u_knot(i1)? < u2 {
            ul = s.u_knot(i1)?;
        }
        let (i1, i2) = s.locate_v(v1, ptol, false)?;
        if i1 == i2 && s.v_knot(i1)? > v1 {
            vf = s.v_knot(i1)?;
        }
        let (i1, i2) = s.locate_v(v2, ptol, false)?;
        if i1 == i2 && s.v_knot(i1)? < v2 {
            vl = s.v_knot(i1)?;
        }
        s.segment(uf, ul, vf, vl, PCONF, PCONF)?;
        Self::finish(s)
    }

    pub fn nb_u_patches(&self) -> i32 {
        self.surface.nb_u_knots() - 1
    }
    pub fn nb_v_patches(&self) -> i32 {
        self.surface.nb_v_knots() - 1
    }

    /// Patch(UIndex, VIndex).
    pub fn patch(&self, ui: i32, vi: i32) -> Result<BezierSurface> {
        let s = &self.surface;
        if ui < 1 || ui > s.nb_u_knots() - 1 || vi < 1 || vi > s.nb_v_knots() - 1 {
            return Err(Error::OutOfRange("GeomConvert_BSplineSurfaceToBezierSurface"));
        }
        let (ud, vd) = (s.u_degree(), s.v_degree());
        let mut poles = Vec::with_capacity(((ud + 1) * (vd + 1)) as usize);
        let mut weights = Vec::with_capacity(poles.capacity());
        for i in 1..=ud + 1 {
            let cur_i = i + ud * (ui - 1);
            for j in 1..=vd + 1 {
                poles.push(s.pole(cur_i, j + vd * (vi - 1))?);
                weights.push(s.weight(cur_i, j + vd * (vi - 1))?);
            }
        }
        if s.is_u_rational() || s.is_v_rational() {
            BezierSurface::new_rational(&poles, &weights, (vd + 1) as usize)
        } else {
            BezierSurface::new(&poles, (vd + 1) as usize)
        }
    }
}

fn orient_u(s: &mut BSplineSurface, periodic: bool, same: bool, reversed_order: bool) {
    if periodic {
        if !same {
            s.u_reverse();
        }
    } else if reversed_order {
        s.u_reverse();
    }
}

fn orient_v(s: &mut BSplineSurface, periodic: bool, same: bool, reversed_order: bool) {
    if periodic {
        if !same {
            s.v_reverse();
        }
    } else if reversed_order {
        s.v_reverse();
    }
}

/// GeomConvert::SplitBSplineSurface(S, FromUK1, ToUK2, FromVK1, ToVK2, SameUOrientation, SameVOrientation).
pub fn split_bspline_surface_knots(s: &BSplineSurface, fu: i32, tu: i32, fv: i32, tv: i32, same_u: bool, same_v: bool) -> Result<BSplineSurface> {
    if fu == tu || fv == tv {
        return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
    }
    let (fuk, luk, fvk, lvk) = (fu.min(tu), fu.max(tu), fv.min(tv), fv.max(tv));
    if fuk < s.first_u_knot_index() || luk > s.last_u_knot_index() || fvk < s.first_v_knot_index() || lvk > s.last_v_knot_index() {
        return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
    }
    let mut s1 = s.clone();
    s1.segment(s1.u_knot(fuk)?, s1.u_knot(luk)?, s1.v_knot(fvk)?, s1.v_knot(lvk)?, PCONF, PCONF)?;
    orient_u(&mut s1, s.is_u_periodic(), same_u, fu > tu);
    orient_v(&mut s1, s.is_v_periodic(), same_v, fv > tv);
    Ok(s1)
}

/// GeomConvert::SplitBSplineSurface(S, FromK1, ToK2, USplit, SameOrientation): split in one direction.
pub fn split_bspline_surface_knots_dir(s: &BSplineSurface, from_k1: i32, to_k2: i32, u_split: bool, same: bool) -> Result<BSplineSurface> {
    if from_k1 == to_k2 {
        return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
    }
    let mut s1 = s.clone();
    let (fk, lk) = (from_k1.min(to_k2), from_k1.max(to_k2));
    if u_split {
        if fk < s.first_u_knot_index() || lk > s.last_u_knot_index() {
            return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
        }
        let (a, b) = (s1.v_knot(s1.first_v_knot_index())?, s1.v_knot(s1.last_v_knot_index())?);
        s1.segment(s1.u_knot(fk)?, s1.u_knot(lk)?, a, b, PCONF, PCONF)?;
        orient_u(&mut s1, s.is_u_periodic(), same, from_k1 > to_k2);
    } else {
        if fk < s.first_v_knot_index() || lk > s.last_v_knot_index() {
            return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
        }
        let (a, b) = (s1.u_knot(s1.first_u_knot_index())?, s1.u_knot(s1.last_u_knot_index())?);
        s1.segment(a, b, s1.v_knot(fk)?, s1.v_knot(lk)?, PCONF, PCONF)?;
        orient_v(&mut s1, s.is_v_periodic(), same, from_k1 > to_k2);
    }
    Ok(s1)
}

/// GeomConvert::SplitBSplineSurface(S, FromU1, ToU2, FromV1, ToV2, ParametricTolerance, SameUOrientation,
/// SameVOrientation).
pub fn split_bspline_surface_params(s: &BSplineSurface, fu: f64, tu: f64, fv: f64, tv: f64, _tol: f64, same_u: bool, same_v: bool) -> Result<BSplineSurface> {
    let mut ns = s.clone();
    ns.segment(fu.min(tu), fu.max(tu), fv.min(tv), fv.max(tv), PCONF, PCONF)?;
    orient_u(&mut ns, s.is_u_periodic(), same_u, fu > tu);
    orient_v(&mut ns, s.is_v_periodic(), same_v, fv > tv);
    Ok(ns)
}

/// GeomConvert::SplitBSplineSurface(S, FromParam1, ToParam2, USplit, ParametricTolerance, SameOrientation).
/// OCCT's V branch reverses (or not) in U, checking U periodicity: kept.
pub fn split_bspline_surface_params_dir(s: &BSplineSurface, p1: f64, p2: f64, u_split: bool, tol: f64, same: bool) -> Result<BSplineSurface> {
    if (p1 - p2).abs() <= tol.abs() {
        return Err(Error::Domain("GeomConvert::SplitBSplineSurface"));
    }
    let mut ns = s.clone();
    if u_split {
        let (fv, lv) = (s.v_knot(s.first_v_knot_index())?, s.v_knot(s.last_v_knot_index())?);
        ns.segment(p1.min(p2), p1.max(p2), fv, lv, PCONF, PCONF)?;
    } else {
        let (fu, lu) = (s.u_knot(s.first_u_knot_index())?, s.u_knot(s.last_u_knot_index())?);
        ns.segment(fu, lu, p1.min(p2), p1.max(p2), PCONF, PCONF)?;
    }
    orient_u(&mut ns, s.is_u_periodic(), same, p1 > p2);
    Ok(ns)
}

fn builder(c: &ElementarySurfaceToBSplineSurface) -> Result<BSplineSurface> {
    BSplineSurface::new_rational(
        &c.poles,
        &c.weights,
        c.nb_v_poles as usize,
        &c.u_knots,
        &c.v_knots,
        &c.u_mults,
        &c.v_mults,
        c.u_degree,
        c.v_degree,
        c.u_periodic,
        c.v_periodic,
    )
}

fn bezier_surface_to_bspline(b: &BezierSurface) -> Result<BSplineSurface> {
    let (ud, vd) = (b.u_degree(), b.v_degree());
    let uk = [0.0, 1.0];
    let um = [ud + 1, ud + 1];
    let vm = [vd + 1, vd + 1];
    if b.is_u_rational() || b.is_v_rational() {
        BSplineSurface::new_rational(b.poles(), b.weights(), (vd + 1) as usize, &uk, &uk, &um, &vm, ud, vd, false, false)
    } else {
        BSplineSurface::new(b.poles(), (vd + 1) as usize, &uk, &uk, &um, &vm, ud, vd, false, false)
    }
}

/// The surface of revolution of a B-spline meridian: quadratic rational arcs in U.
fn revolution_bspline(axis: &occt_gp::Ax1, c: &BSplineCurve, u_first: f64, alfa_u: f64, nb_u_poles: usize, nb_u_knots: usize, periodic: bool, cos_alfa: f64) -> Result<BSplineSurface> {
    let nb_v_poles = c.nb_poles() as usize;
    let mut poles: Vec<Pnt> = c.poles().to_vec();
    let weights = c.weights();
    let mut uknots = vec![0.0; nb_u_knots];
    let mut umults = vec![0i32; nb_u_knots];
    for i in 1..=nb_u_knots {
        uknots[i - 1] = u_first + ((i - 1) * 2) as f64 * alfa_u;
        umults[i - 1] = 2;
    }
    if !periodic {
        umults[0] += 1;
        umults[nb_u_knots - 1] += 1;
    }
    let mut new_poles = vec![Pnt::default(); nb_u_poles * nb_v_poles];
    let mut new_weights = vec![0.0; nb_u_poles * nb_v_poles];
    let mut trsf = Trsf::default();
    let mut i = 1;
    while i <= nb_u_poles {
        trsf.set_rotation(axis, u_first + (i - 1) as f64 * alfa_u);
        for j in 0..nb_v_poles {
            new_poles[(i - 1) * nb_v_poles + j] = poles[j].transformed(&trsf);
            new_weights[(i - 1) * nb_v_poles + j] = weights[j];
        }
        i += 2;
    }
    let mut aff = GTrsf::default();
    aff.set_affinity_ax1(axis, 1. / cos_alfa);
    for p in poles.iter_mut() {
        let mut coord = p.xyz();
        aff.transforms(&mut coord);
        p.set_xyz(coord);
    }
    let mut i = 2;
    while i <= nb_u_poles {
        trsf.set_rotation(axis, u_first + (i - 1) as f64 * alfa_u);
        for j in 0..nb_v_poles {
            new_poles[(i - 1) * nb_v_poles + j] = poles[j].transformed(&trsf);
            new_weights[(i - 1) * nb_v_poles + j] = weights[j] * cos_alfa;
        }
        i += 2;
    }
    BSplineSurface::new_rational(&new_poles, &new_weights, nb_v_poles, &uknots, c.knots(), &umults, c.multiplicities(), 2, c.degree(), periodic, c.is_periodic())
}

/// GeomConvert::SurfaceToBSplineSurface: the B-spline form of a bounded surface (elementary surfaces must be
/// trimmed, except the sphere and the torus). Surfaces that OCCT approximates (GeomConvert_ApproxSurface)
/// return `Error::NotImplemented`.
pub fn surface_to_bspline_surface(sr: &Surface) -> Result<BSplineSurface> {
    let (mut u1, mut u2, mut v1, mut v2) = sr.bounds();
    let mut u_first = u1.min(u2);
    let mut u_last = u1.max(u2);
    let mut v_first = v1.min(v2);
    let mut v_last = v1.max(v2);
    if precision::is_negative_infinite(u_first) || precision::is_positive_infinite(u_last) || precision::is_negative_infinite(v_first) || precision::is_positive_infinite(v_last) {
        return Err(Error::Domain("GeomConvert::SurfaceToBSplineSurface() - infinite surface"));
    }
    if let Surface::Offset(o) = sr {
        if let Some(eq) = o.surface()? {
            return surface_to_bspline_surface(&eq);
        }
    }
    if let Surface::RectangularTrimmed(strim) = sr {
        let mut surf: Arc<Surface> = strim.basis_surface().clone();
        u_first = u1;
        u_last = u2;
        v_first = v1;
        v_last = v2;
        if let Surface::Offset(o) = &*surf {
            if let Some(eq) = o.surface()? {
                surf = Arc::new(eq);
            }
        }
        if let Surface::RectangularTrimmed(_) = &*surf {
            let t = occt_geom::RectangularTrimmedSurface::new(surf.clone(), u_first, u_last, v_first, v_last, true, true)?;
            return surface_to_bspline_surface(&Surface::RectangularTrimmed(t));
        }
        let is_u_closed = ((u_last - u_first) - 2. * PI).abs() <= PCONF;
        let eps = 100. * occt_bspl::epsilon(2. * PI);
        let check_u = |s: &mut BSplineSurface| -> Result<()> {
            let nk = s.nb_u_knots();
            if (s.u_knot(1)? - u_first).abs() > eps || (s.u_knot(nk)? - u_last).abs() > eps {
                s.check_and_segment(u_first, u_last, v_first, v_last, PCONF, PCONF)?;
            }
            Ok(())
        };
        return match &*surf {
            Surface::Plane(_) => {
                let poles = [strim.value(u1, v1)?, strim.value(u1, v2)?, strim.value(u2, v1)?, strim.value(u2, v2)?];
                BSplineSurface::new(&poles, 2, &[u1, u2], &[v1, v2], &[2, 2], &[2, 2], 1, 1, false, false)
            }
            Surface::Cylinder(cs) => {
                let cyl = cs.cylinder();
                if is_u_closed {
                    let mut s = builder(&ElementarySurfaceToBSplineSurface::cylinder_periodic(&cyl, v_first, v_last)?)?;
                    check_u(&mut s)?;
                    Ok(s)
                } else {
                    builder(&ElementarySurfaceToBSplineSurface::cylinder_with(&cyl, u_first, u_last, v_first, v_last, false)?)
                }
            }
            Surface::Cone(cs) => {
                let co = cs.cone()?;
                if is_u_closed {
                    let mut s = builder(&ElementarySurfaceToBSplineSurface::cone_periodic(&co, v_first, v_last)?)?;
                    check_u(&mut s)?;
                    Ok(s)
                } else {
                    builder(&ElementarySurfaceToBSplineSurface::cone_with(&co, u_first, u_last, v_first, v_last, false)?)
                }
            }
            Surface::Sphere(ss) => {
                let sph = ss.sphere();
                if is_u_closed {
                    let mut s = builder(&ElementarySurfaceToBSplineSurface::sphere_trim_with(&sph, v_first, v_last, false, false)?)?;
                    check_u(&mut s)?;
                    Ok(s)
                } else {
                    builder(&ElementarySurfaceToBSplineSurface::sphere_with(&sph, u_first, u_last, v_first, v_last, false)?)
                }
            }
            Surface::Torus(ts) => {
                let tr = ts.torus()?;
                let is_u_first_period = u_first >= 0. && u_last <= 2. * PI;
                let is_v_first_period = v_first >= 0. && v_last <= 2. * PI;
                if is_u_closed && is_u_first_period {
                    let mut s = builder(&ElementarySurfaceToBSplineSurface::torus_trim_with(&tr, v_first, v_last, false, false)?)?;
                    check_u(&mut s)?;
                    Ok(s)
                } else if strim.is_v_closed() && is_v_first_period {
                    let mut s = builder(&ElementarySurfaceToBSplineSurface::torus_trim_with(&tr, u_first, u_last, true, false)?)?;
                    let nk = s.nb_v_knots();
                    if (s.v_knot(1)? - v_first).abs() > eps || (s.v_knot(nk)? - v_last).abs() > eps {
                        s.check_and_segment(u_first, u_last, v_first, v_last, PCONF, PCONF)?;
                    }
                    Ok(s)
                } else {
                    builder(&ElementarySurfaceToBSplineSurface::torus_with(&tr, u_first, u_last, v_first, v_last, false)?)
                }
            }
            Surface::Revolution(rev) => {
                let meridian = rev.basis_curve();
                let c = if strim.is_v_closed() {
                    curve_to_bspline_curve(meridian, ParameterisationType::TgtThetaOver2)?
                } else {
                    let ct = TrimmedCurve::new(meridian.clone(), v_first, v_last, true, true)?;
                    curve_to_bspline_curve(&Curve::Trimmed(ct), ParameterisationType::TgtThetaOver2)?
                };
                let axis = rev.axis();
                if strim.is_u_periodic() {
                    revolution_bspline(&axis, &c, u_first, PI / 3., 6, 4, true, cos1(PI / 3.))
                } else {
                    let nb_u_spans = (1.2 * (u_last - u_first) / PI).trunc() as i32 + 1;
                    let alfa_u = (u_last - u_first) / (nb_u_spans * 2) as f64;
                    revolution_bspline(&axis, &c, u_first, alfa_u, (2 * nb_u_spans + 1) as usize, (nb_u_spans + 1) as usize, false, cos1(alfa_u))
                }
            }
            Surface::LinearExtrusion(ext) => {
                let meridian = ext.basis_curve();
                let c = if strim.is_u_closed() {
                    curve_to_bspline_curve(meridian, ParameterisationType::TgtThetaOver2)?
                } else {
                    let ct = TrimmedCurve::new(meridian.clone(), u_first, u_last, true, true)?;
                    curve_to_bspline_curve(&Curve::Trimmed(ct), ParameterisationType::TgtThetaOver2)?
                };
                let np = c.nb_poles() as usize;
                let mut poles = vec![Pnt::default(); np * 2];
                let mut weights = vec![0.0; np * 2];
                let d = Vec3::from_dir(ext.direction());
                let dv1 = d.multiplied(v_first);
                let dv2 = d.multiplied(v_last);
                for i in 1..=np {
                    let p = c.pole(i as i32)?;
                    poles[(i - 1) * 2] = p.translated(&dv1);
                    poles[(i - 1) * 2 + 1] = p.translated(&dv2);
                    let w = c.weight(i as i32)?;
                    weights[(i - 1) * 2] = w;
                    weights[(i - 1) * 2 + 1] = w;
                }
                BSplineSurface::new_rational(&poles, &weights, 2, c.knots(), &[v_first, v_last], c.multiplicities(), &[2, 2], c.degree(), 1, c.is_periodic(), false)
            }
            Surface::Bezier(b) => {
                let mut sb = b.clone();
                sb.segment(u1, u2, v1, v2)?;
                bezier_surface_to_bspline(&sb)
            }
            Surface::BSpline(b) => {
                let mut bs = b.clone();
                let (umin, umax, vmin, vmax) = bs.bounds();
                if !bs.is_u_periodic() {
                    if u1 < umin {
                        u1 = umin;
                    }
                    if u2 > umax {
                        u2 = umax;
                    }
                }
                if !bs.is_v_periodic() {
                    if v1 < vmin {
                        v1 = vmin;
                    }
                    if v2 > vmax {
                        v2 = vmax;
                    }
                }
                if bs.is_u_periodic() || bs.is_v_periodic() {
                    bs.check_and_segment(u1, u2, v1, v2, PCONF, PCONF)?;
                } else {
                    bs.segment(u1, u2, v1, v2, PCONF, PCONF)?;
                }
                Ok(bs)
            }
            _ => Err(Error::NotImplemented("GeomConvert_ApproxSurface")),
        };
    }
    match sr {
        Surface::Sphere(ss) => builder(&ElementarySurfaceToBSplineSurface::sphere_full(&ss.sphere())),
        Surface::Torus(ts) => builder(&ElementarySurfaceToBSplineSurface::torus_full(&ts.torus()?)),
        Surface::Revolution(rev) => {
            let c = curve_to_bspline_curve(rev.basis_curve(), ParameterisationType::TgtThetaOver2)?;
            revolution_bspline(&rev.axis(), &c, u_first, PI / 3., 6, 4, true, cos1(PI / 3.))
        }
        Surface::Bezier(b) => bezier_surface_to_bspline(b),
        Surface::BSpline(b) => Ok(b.clone()),
        _ => Err(Error::NotImplemented("GeomConvert_ApproxSurface")),
    }
}

