//! IntImpParGen_Intersector.gxx: the intersection of an implicit conic (IntCurve_IConicTool) with a parametric
//! curve, by finding the roots of F(u) = Implicit(Curve(u)) with math_FunctionAllRoots.
//!
//! OCCT instantiates the template twice: IntCurve_IntImpConicParConic (the parametric curve is an
//! IntCurve_PConic) and Geom2dInt_TheIntersectorOfTheIntConicCurveOfGInter (an Adaptor2d_Curve2d). Here it is
//! one generic type over [`ParCurve`]; IntImpParGen_MyImpParTool is [`ImpParFunction`].

use crate::all_roots::{FunctionAllRoots, FunctionSample};
use crate::error::{Error, Result};
use crate::intres2d::{Domain, Intersection, IntersectionPoint, IntersectionSegment, Position, Transition};
use crate::pconic::{IConicTool, ParCurve};
use crate::tool::{determine_position, determine_transition, normalize_on_domain, RESOLUTION};
use occt_gp::{Pnt2d, Vec2d};
use occt_math::function::{Function, FunctionWithDerivative};

/// IntImpParGen_MyImpParTool: u -> ImpTool.Distance(ParCurve(u)) and its derivative.
pub(crate) struct ImpParFunction<'a, P: ParCurve + ?Sized> {
    imp: &'a IConicTool,
    par: &'a P,
    /// The first evaluation error (OCCT would throw out of the root finder).
    pub err: Option<Error>,
}

impl<'a, P: ParCurve + ?Sized> ImpParFunction<'a, P> {
    pub fn new(imp: &'a IConicTool, par: &'a P) -> Self {
        ImpParFunction { imp, par, err: None }
    }
}

impl<P: ParCurve + ?Sized> Function for ImpParFunction<'_, P> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.par.value(x) {
            Ok(p) => *f = self.imp.distance(&p),
            Err(e) => {
                self.err.get_or_insert(e);
                *f = f64::NAN;
            }
        }
        true
    }
}

impl<P: ParCurve + ?Sized> FunctionWithDerivative for ImpParFunction<'_, P> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        if self.imp.conic_type() == crate::pconic::ConicType::Line {
            match self.par.d1(x) {
                Ok((_, tan)) => *d = self.imp.grad_distance(&Pnt2d::default()).dot(&tan),
                Err(e) => {
                    self.err.get_or_insert(e);
                    *d = f64::NAN;
                }
            }
            return true;
        }
        let r = self.par.value(x).and_then(|p| Ok((p, self.par.d1(x)?)));
        match r {
            Ok((p, (_, tan))) => *d = self.imp.grad_distance(&p).dot(&tan),
            Err(e) => {
                self.err.get_or_insert(e);
                *d = f64::NAN;
            }
        }
        true
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        self.value(x, f);
        self.derivative(x, d);
        true
    }
}

/// IntImpParGen_Intersector (IntCurve_IntImpConicParConic and Geom2dInt_TheIntersectorOfTheIntConicCurveOfGInter).
#[derive(Clone, Debug, Default)]
pub struct ImpParIntersector {
    pub(crate) base: Intersection,
}

impl std::ops::Deref for ImpParIntersector {
    type Target = Intersection;
    fn deref(&self) -> &Intersection {
        &self.base
    }
}

impl ImpParIntersector {
    pub fn new() -> Self {
        Self::default()
    }

    fn find_u<P: ParCurve + ?Sized>(parameter: f64, par: &P, imp: &IConicTool) -> Result<(f64, Pnt2d)> {
        let point = par.value(parameter)?;
        Ok((imp.find_parameter(&point)?, point))
    }

    #[allow(clippy::too_many_arguments)]
    fn find_v<P: ParCurve + ?Sized>(
        parameter: f64,
        imp: &IConicTool,
        par: &P,
        par_domain: &Domain,
        v0: f64,
        v1: f64,
        tolerance: f64,
    ) -> Result<f64> {
        let point = imp.value(parameter);
        if par_domain.is_closed() {
            let v = par.find_parameter(&point, tolerance)?;
            Ok(normalize_on_domain(v, par_domain))
        } else {
            let (vv0, vv1) = if v1 < v0 { (v1, v0) } else { (v0, v1) };
            let mut x = par.find_parameter_in(&point, vv0, vv1, tolerance)?;
            if x > vv1 {
                x = vv1;
            } else if x < vv0 {
                x = vv0;
            }
            Ok(x)
        }
    }

    /// And_Domaine_Objet1_Intersections: clips the null intervals (as pairs of parameters on both curves) to the
    /// implicit curve's domain. Returns the number of results.
    #[allow(clippy::too_many_arguments)]
    fn and_domaine_objet1_intersections<P: ParCurve + ?Sized>(
        imp: &IConicTool,
        par: &P,
        imp_domain: &Domain,
        par_domain: &Domain,
        nb_bornes: usize,
        inter2: &[f64],
        inter1: &[f64],
        res1: &mut Vec<f64>,
        res2: &mut Vec<f64>,
        eps_nul: f64,
    ) -> Result<()> {
        let mut i = 1;
        while i <= nb_bornes {
            let mut param1 = inter1[i - 1];
            let mut param2 = inter1[i];
            let mut indice_1 = i;
            let mut indice_2 = i + 1;
            if param1 > param2 {
                std::mem::swap(&mut param1, &mut param2);
                indice_1 = i + 1;
                indice_2 = i;
            }
            let pt1 = imp.value(param1);
            let pt2 = imp.value(param2);
            let mut on1 = true;
            let mut on2 = true;
            if imp_domain.has_first_point()
                && param1 < imp_domain.fp()
                && pt1.distance(imp_domain.fpt()) > imp_domain.ft()
            {
                on1 = false;
            }
            if on1
                && imp_domain.has_last_point()
                && param1 > imp_domain.lp()
                && pt1.distance(imp_domain.lpt()) > imp_domain.lt()
            {
                on1 = false;
            }
            if imp_domain.has_first_point()
                && param2 < imp_domain.fp()
                && pt2.distance(imp_domain.fpt()) > imp_domain.ft()
            {
                on2 = false;
            }
            if on2
                && imp_domain.has_last_point()
                && param2 > imp_domain.lp()
                && pt2.distance(imp_domain.lpt()) > imp_domain.lt()
            {
                on2 = false;
            }
            let v_i1 = inter2[indice_1 - 1];
            let v_i2 = inter2[indice_2 - 1];
            if on1 {
                res1.push(inter1[indice_1 - 1]);
                res2.push(v_i1);
                if on2 {
                    res1.push(inter1[indice_2 - 1]);
                    res2.push(v_i2);
                } else {
                    let t = imp_domain.last_parameter()?;
                    res1.push(t);
                    res2.push(Self::find_v(t, imp, par, par_domain, v_i1, v_i2, eps_nul)?);
                }
            } else if on2 {
                let t = imp_domain.first_parameter()?;
                res1.push(t);
                res2.push(Self::find_v(t, imp, par, par_domain, v_i1, v_i2, eps_nul)?);
                res1.push(inter1[indice_2 - 1]);
                res2.push(v_i2);
            } else if param1 < imp_domain.first_parameter()? && param2 > imp_domain.last_parameter()? {
                let t = imp_domain.fp();
                res1.push(t);
                res2.push(Self::find_v(t, imp, par, par_domain, v_i1, v_i2, eps_nul)?);
                let t = imp_domain.lp();
                res1.push(t);
                res2.push(Self::find_v(t, imp, par, par_domain, v_i1, v_i2, eps_nul)?);
            }
            i += 2;
        }
        Ok(())
    }

    /// Perform(ImpTool, ImpDomain, ParCurve, ParDomain, TolConf, Tol)
    pub fn perform<P: ParCurve + ?Sized>(
        &mut self,
        imp: &IConicTool,
        imp_domain: &Domain,
        par: &P,
        par_domain: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        let mut trans1 = Transition::default();
        let mut trans2 = Transition::default();
        let mut tan1;
        let mut tan2;
        let mut norm1;
        let mut norm2 = Vec2d::new(0.0, 0.0);
        let (mut head_on_imp, mut head_on_par, mut end_on_imp, mut end_on_par) = (false, false, false, false);
        let rev = self.base.reverse;
        self.base.reset_fields();
        if !(par_domain.has_first_point() && par_domain.has_last_point()) {
            return Err(Error::Construction("Domaine sur courbe incorrect"));
        }
        let (pf, pl) = (par_domain.fp(), par_domain.lp());
        let nb_echantillons = par.nb_samples(pf, pl)?;
        let mut eps_x = par.eps_x();
        if eps_x > 1.0e-10 {
            eps_x = 1.0e-10;
        }
        let eps_nul = if tol_conf <= 1.0e-10 { 1.0e-10 } else { tol_conf };
        let eps_dist = if tol <= 1.0e-10 { 1.0e-10 } else { tol };
        if (pl - pf) < 100.0 * eps_x {
            eps_x = (pl - pf) * 0.01;
        }
        let sample2 = FunctionSample::new(pf, pl, nb_echantillons);
        let mut func = ImpParFunction::new(imp, par);
        let sol = FunctionAllRoots::new(&mut func, &sample2, eps_x, eps_dist, eps_nul);
        if let Some(e) = func.err {
            return Err(e);
        }
        if !sol.is_done() {
            self.base.done = false;
            return Ok(());
        }
        let mut nb_segments_solution = sol.nb_intervals();
        let nb_points_solution = sol.nb_points();
        for i in 1..=nb_points_solution {
            let param2 = sol.get_point(i);
            let (mut param1, pt) = Self::find_u(param2, par, imp)?;
            if imp_domain.is_closed() {
                param1 = normalize_on_domain(param1, imp_domain);
            }
            let mut on = true;
            if imp_domain.has_first_point() && param1 < imp_domain.fp() && pt.distance(imp_domain.fpt()) > imp_domain.ft()
            {
                on = false;
            }
            if on && imp_domain.has_last_point() && param1 > imp_domain.lp() && pt.distance(imp_domain.lpt()) > imp_domain.lt()
            {
                on = false;
            }
            if on {
                let pt1;
                (pt1, tan1, norm1) = imp.d2(param1);
                let pt2;
                (pt2, tan2) = par.d2(param2, &mut norm2)?;
                let pos1 = determine_position(imp_domain, &pt1, param1);
                let pos2 = determine_position(par_domain, &pt2, param2);
                if pos1 == Position::End {
                    end_on_imp = true;
                } else if pos1 == Position::Head {
                    head_on_imp = true;
                }
                if pos2 == Position::End {
                    end_on_par = true;
                } else if pos2 == Position::Head {
                    head_on_par = true;
                }
                determine_transition(pos1, &mut tan1, &norm1, &mut trans1, pos2, &mut tan2, &norm2, &mut trans2);
                self.base.insert(IntersectionPoint::new(pt1, param1, param2, trans1, trans2, rev));
            }
        }
        if nb_segments_solution > 0 {
            let cap = 2 + 8 * nb_segments_solution;
            let mut inter2_and_domaine2 = vec![0.0f64; cap];
            let mut inter1 = vec![0.0f64; cap];
            let mut nb_segments_crees = 0usize;
            let mut j2 = 1usize;
            for j in 1..=nb_segments_solution {
                let (param2_inf, param2_sup) = sol.get_interval(j);
                let (mut param1_inf, _) = Self::find_u(param2_inf, par, imp)?;
                let (mut param1_sup, _) = Self::find_u(param2_sup, par, imp)?;
                if imp_domain.is_closed() {
                    let (param1_origine, param1_fin) = imp_domain.equivalent_parameters();
                    let periode = param1_fin - param1_origine;
                    while param1_inf < param1_origine {
                        param1_inf += periode;
                    }
                    while param1_sup < param1_origine {
                        param1_sup += periode;
                    }
                    let mut n2 = Vec2d::new(0.0, 0.0);
                    let (_, mut t2) = par.d2(param2_inf, &mut n2)?;
                    let (_, mut t1, n1) = imp.d2(param1_inf);
                    if t1.magnitude() <= RESOLUTION {
                        t1 = n1;
                    }
                    if t2.magnitude() <= RESOLUTION {
                        t2 = n2;
                    }
                    if t1.dot(&t2) >= 0.0 {
                        if param1_inf >= param1_sup {
                            param1_sup += periode;
                        }
                    } else if param1_inf <= param1_sup {
                        param1_inf += periode;
                    }
                    let lp = imp_domain.lp();
                    if lp > (if param1_inf > param1_sup { param1_sup + periode } else { param1_inf + periode }) {
                        inter2_and_domaine2[j2 - 1] = param2_inf;
                        inter1[j2 - 1] = param1_inf + periode;
                        inter2_and_domaine2[j2] = param2_sup;
                        inter1[j2] = param1_sup + periode;
                        j2 += 2;
                        nb_segments_crees += 1;
                    }
                    let fp = imp_domain.fp();
                    if fp < (if param1_inf < param1_sup { param1_sup - periode } else { param1_inf - periode }) {
                        inter2_and_domaine2[j2 - 1] = param2_inf;
                        inter1[j2 - 1] = param1_inf - periode;
                        inter2_and_domaine2[j2] = param2_sup;
                        inter1[j2] = param1_sup - periode;
                        j2 += 2;
                        nb_segments_crees += 1;
                    }
                }
                inter2_and_domaine2[j2 - 1] = param2_inf;
                inter1[j2 - 1] = param1_inf;
                inter2_and_domaine2[j2] = param2_sup;
                inter1[j2] = param1_sup;
                j2 += 2;
            }
            nb_segments_solution += nb_segments_crees;
            let nb_resultats = nb_segments_solution * 2;
            let mut resultat1 = Vec::with_capacity(nb_resultats);
            let mut resultat2 = Vec::with_capacity(nb_resultats);
            Self::and_domaine_objet1_intersections(
                imp,
                par,
                imp_domain,
                par_domain,
                nb_resultats,
                &inter2_and_domaine2,
                &inter1,
                &mut resultat1,
                &mut resultat2,
                eps_nul,
            )?;
            let dist_mini = eps_nul;
            let mut k = 0;
            while k + 1 < resultat1.len() {
                let mut only_one_point = false;
                let mut p1_on1 = resultat1[k];
                let mut p1_on2 = resultat2[k];
                let mut p2_on1 = resultat1[k + 1];
                let mut p2_on2 = resultat2[k + 1];
                let mut pt1_on1 = imp.value(p1_on1);
                let pt2_on1 = imp.value(p2_on1);
                let pt1_on2 = par.value(p1_on2)?;
                let pt2_on2 = par.value(p2_on2)?;
                if !imp_domain.is_closed()
                    && pt1_on1.distance(&pt2_on1) <= dist_mini
                    && pt1_on2.distance(&pt2_on2) <= dist_mini
                {
                    only_one_point = true;
                }
                p1_on1 = normalize_on_domain(p1_on1, imp_domain);
                p1_on2 = normalize_on_domain(p1_on2, par_domain);
                (pt1_on1, tan1, norm1) = imp.d2(p1_on1);
                let pt1_on2;
                (pt1_on2, tan2) = par.d2(p1_on2, &mut norm2)?;
                let mut pos1 = determine_position(imp_domain, &pt1_on1, p1_on1);
                let mut pos2 = determine_position(par_domain, &pt1_on2, p1_on2);
                if pos1 == Position::End {
                    end_on_imp = true;
                } else if pos1 == Position::Head {
                    head_on_imp = true;
                }
                if pos2 == Position::End {
                    end_on_par = true;
                } else if pos2 == Position::Head {
                    head_on_par = true;
                }
                determine_transition(pos1, &mut tan1, &norm1, &mut trans1, pos2, &mut tan2, &norm2, &mut trans2);
                if pos1 != Position::Middle && pos2 != Position::Middle {
                    let m = 0.5 * (pt1_on1.x() + pt1_on2.x());
                    pt1_on1.set_x(m);
                    let m = 0.5 * (pt1_on1.y() + pt1_on2.y());
                    pt1_on1.set_y(m);
                }
                let new_p1 = IntersectionPoint::new(pt1_on1, p1_on1, p1_on2, trans1, trans2, rev);
                if !only_one_point {
                    p2_on1 = normalize_on_domain(p2_on1, imp_domain);
                    p2_on2 = normalize_on_domain(p2_on2, par_domain);
                    let mut pt2_on1;
                    (pt2_on1, tan1, norm1) = imp.d2(p2_on1);
                    let pt2_on2;
                    (pt2_on2, tan2) = par.d2(p2_on2, &mut norm2)?;
                    pos1 = determine_position(imp_domain, &pt2_on1, p2_on1);
                    pos2 = determine_position(par_domain, &pt2_on2, p2_on2);
                    if pos1 == Position::End {
                        end_on_imp = true;
                    } else if pos1 == Position::Head {
                        head_on_imp = true;
                    }
                    if pos2 == Position::End {
                        end_on_par = true;
                    } else if pos2 == Position::Head {
                        head_on_par = true;
                    }
                    determine_transition(pos1, &mut tan1, &norm1, &mut trans1, pos2, &mut tan2, &norm2, &mut trans2);
                    if pos1 != Position::Middle && pos2 != Position::Middle {
                        let m = 0.5 * (pt2_on1.x() + pt2_on2.x());
                        pt2_on1.set_x(m);
                        let m = 0.5 * (pt2_on1.y() + pt2_on2.y());
                        pt2_on1.set_y(m);
                    }
                    let new_p2 = IntersectionPoint::new(pt2_on1, p2_on1, p2_on2, trans1, trans2, rev);
                    let segopposite = tan1.dot(&tan2) < 0.0;
                    self.base.append_segment(IntersectionSegment::new(new_p1, new_p2, segopposite, rev));
                } else {
                    self.base.insert(new_p1);
                }
                k += 2;
            }
        }
        // End points of the two domains that coincide and were not found above.
        let ends = [
            (!head_on_imp, true),  // imp first point
            (!end_on_imp, false), // imp last point
        ];
        for (todo, imp_first) in ends {
            let has = if imp_first { imp_domain.has_first_point() } else { imp_domain.has_last_point() };
            if !(todo && has) {
                continue;
            }
            let (ipt, ipar, itol, ipos) = if imp_first {
                (*imp_domain.fpt(), imp_domain.fp(), imp_domain.ft(), Position::Head)
            } else {
                (*imp_domain.lpt(), imp_domain.lp(), imp_domain.lt(), Position::End)
            };
            for par_first in [true, false] {
                let todo_par = if par_first { !head_on_par } else { !end_on_par };
                if !todo_par {
                    continue;
                }
                let (ppt, ppar, ptol, ppos) = if par_first {
                    (*par_domain.fpt(), par_domain.fp(), par_domain.ft(), Position::Head)
                } else {
                    (*par_domain.lpt(), par_domain.lp(), par_domain.lt(), Position::End)
                };
                if ipt.distance(&ppt) <= itol.max(ptol) {
                    let (_, mut t1, n1) = imp.d2(ipar);
                    let (_, mut t2) = par.d2(ppar, &mut norm2)?;
                    determine_transition(ipos, &mut t1, &n1, &mut trans1, ppos, &mut t2, &norm2, &mut trans2);
                    self.base.insert(IntersectionPoint::new(ipt, ipar, ppar, trans1, trans2, rev));
                }
            }
        }
        self.base.done = true;
        Ok(())
    }
}
