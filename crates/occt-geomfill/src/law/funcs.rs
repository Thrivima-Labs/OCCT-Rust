//! Port of `Law_Constant.cxx`, `Law_Linear.cxx`, `Law_BSpFunc.cxx`,
//! `Law_S.cxx`, `Law_Interpol.cxx`, and `Law_Composite.cxx`.

use occt_bspl::bsplclib;
use occt_geom::Shape;
use occt_gp::elclib::in_period;
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::Pnt2d;

use crate::law::bspline::{LawBSpline, LawBSplineKnotSplitting};
use crate::law::interpolate::LawInterpolate;
use crate::law::{LawFunc, LawFunction};
use crate::{Error, Result};

const POS_TOL: f64 = p_confusion() / 2.0;

// ---------------------------------------------------------------------------
// Law_Constant
// ---------------------------------------------------------------------------

/// Port of `Law_Constant`.
#[derive(Clone, Copy, Debug, Default)]
pub struct LawConstant {
    radius: f64,
    first: f64,
    last: f64,
}

impl LawConstant {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set(&mut self, radius: f64, pfirst: f64, plast: f64) {
        self.radius = radius;
        self.first = pfirst;
        self.last = plast;
    }

    pub fn with_values(radius: f64, pfirst: f64, plast: f64) -> Self {
        Self {
            radius,
            first: pfirst,
            last: plast,
        }
    }
}

impl LawFunction for LawConstant {
    fn continuity(&self) -> Result<Shape> {
        Ok(Shape::CN)
    }

    fn nb_intervals(&self, _s: Shape) -> Result<i32> {
        Ok(1)
    }

    fn intervals(&self, t: &mut [f64], _s: Shape) -> Result<()> {
        let len = t.len();
        t[0] = self.first;
        t[len - 1] = self.last;
        Ok(())
    }

    fn value(&mut self, _x: f64) -> Result<f64> {
        Ok(self.radius)
    }

    fn d1(&mut self, _x: f64) -> Result<(f64, f64)> {
        Ok((self.radius, 0.0))
    }

    fn d2(&mut self, _x: f64) -> Result<(f64, f64, f64)> {
        Ok((self.radius, 0.0, 0.0))
    }

    fn trim(&self, pfirst: f64, plast: f64, _tol: f64) -> Result<LawFunc> {
        Ok(LawFunc::Constant(LawConstant::with_values(
            self.radius, pfirst, plast,
        )))
    }

    fn bounds(&mut self) -> Result<(f64, f64)> {
        Ok((self.first, self.last))
    }
}

// ---------------------------------------------------------------------------
// Law_Linear
// ---------------------------------------------------------------------------

/// Port of `Law_Linear`.
#[derive(Clone, Copy, Debug, Default)]
pub struct LawLinear {
    valdeb: f64,
    valfin: f64,
    pdeb: f64,
    pfin: f64,
}

impl LawLinear {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set(&mut self, pdeb: f64, valdeb: f64, pfin: f64, valfin: f64) {
        self.pdeb = pdeb;
        self.pfin = pfin;
        self.valdeb = valdeb;
        self.valfin = valfin;
    }

    pub fn with_values(pdeb: f64, valdeb: f64, pfin: f64, valfin: f64) -> Self {
        Self {
            pdeb,
            pfin,
            valdeb,
            valfin,
        }
    }

    pub fn eval_value(&self, x: f64) -> f64 {
        ((x - self.pdeb) * self.valfin + (self.pfin - x) * self.valdeb) / (self.pfin - self.pdeb)
    }
}

impl LawFunction for LawLinear {
    fn continuity(&self) -> Result<Shape> {
        Ok(Shape::CN)
    }

    fn nb_intervals(&self, _s: Shape) -> Result<i32> {
        Ok(1)
    }

    fn intervals(&self, t: &mut [f64], _s: Shape) -> Result<()> {
        let len = t.len();
        t[0] = self.pdeb;
        t[len - 1] = self.pfin;
        Ok(())
    }

    fn value(&mut self, x: f64) -> Result<f64> {
        Ok(self.eval_value(x))
    }

    fn d1(&mut self, x: f64) -> Result<(f64, f64)> {
        let f = self.eval_value(x);
        let d = (self.valfin - self.valdeb) / (self.pfin - self.pdeb);
        Ok((f, d))
    }

    fn d2(&mut self, x: f64) -> Result<(f64, f64, f64)> {
        let f = self.eval_value(x);
        let d = (self.valfin - self.valdeb) / (self.pfin - self.pdeb);
        Ok((f, d, 0.0))
    }

    fn trim(&self, pfirst: f64, plast: f64, _tol: f64) -> Result<LawFunc> {
        let vdeb = self.eval_value(pfirst);
        let vfin = self.eval_value(plast);
        Ok(LawFunc::Linear(LawLinear::with_values(
            pfirst, vdeb, plast, vfin,
        )))
    }

    fn bounds(&mut self) -> Result<(f64, f64)> {
        Ok((self.pdeb, self.pfin))
    }
}

// ---------------------------------------------------------------------------
// Law_BSpFunc
// ---------------------------------------------------------------------------

/// Port of `Law_BSpFunc`.
#[derive(Clone, Debug, Default)]
pub struct LawBSpFunc {
    curv: Option<LawBSpline>,
    first: f64,
    last: f64,
}

impl LawBSpFunc {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_bspline(c: LawBSpline, first: f64, last: f64) -> Self {
        Self {
            curv: Some(c),
            first,
            last,
        }
    }

    pub fn curve(&self) -> Option<&LawBSpline> {
        self.curv.as_ref()
    }

    pub fn set_curve(&mut self, c: LawBSpline) {
        self.first = c.first_parameter();
        self.last = c.last_parameter();
        self.curv = Some(c);
    }

    fn locate_edge(&self, curv: &LawBSpline, x: f64) -> (i32, i32) {
        let mut ideb = 0;
        let mut ifin = 0;
        if x == self.first {
            let (i1, i2) = curv.locate_u(self.first, POS_TOL, false);
            ideb = i1;
            ifin = i2;
            if ideb < 1 {
                ideb = 1;
            }
            if ideb >= ifin {
                ifin = ideb + 1;
            }
        }
        if x == self.last {
            let (i1, i2) = curv.locate_u(self.last, POS_TOL, false);
            ideb = i1;
            ifin = i2;
            if ifin > curv.nb_knots() {
                ifin = curv.nb_knots();
            }
            if ideb >= ifin {
                ideb = ifin - 1;
            }
        }
        (ideb, ifin)
    }

    fn cont_order(curv: &LawBSpline, s: Shape) -> Result<i32> {
        match s {
            Shape::G1 | Shape::G2 => Err(Error::Domain("Law_BSpFunc: G1/G2 not supported")),
            Shape::C0 => Ok(0),
            Shape::C1 => Ok(1),
            Shape::C2 => Ok(2),
            Shape::C3 => Ok(3),
            Shape::CN => Ok(curv.degree()),
        }
    }
}

impl LawFunction for LawBSpFunc {
    fn continuity(&self) -> Result<Shape> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        Ok(curv.continuity())
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        let mut my_nb_intervals = 1;
        if s > curv.continuity() {
            let cont = Self::cont_order(curv, s)?;
            if cont > 0 {
                let conv = LawBSplineKnotSplitting::new(curv, cont)?;
                let inter = conv.splitting();
                let nb_int = inter.len() - 1;
                let nb = curv.nb_knots();
                let tk = curv.knots();
                let tm = curv.multiplicities();
                let (mut index1, new_first) = bsplclib::locate_parameter(
                    curv.degree(),
                    tk,
                    Some(tm),
                    self.first,
                    curv.is_periodic(),
                    0,
                );
                let (mut index2, new_last) = bsplclib::locate_parameter(
                    curv.degree(),
                    tk,
                    Some(tm),
                    self.last,
                    curv.is_periodic(),
                    0,
                );
                if (new_first - tk[index1 as usize]).abs() < p_confusion() && index1 < nb {
                    index1 += 1;
                }
                if new_last - tk[(index2 - 1) as usize] > p_confusion() && index2 < nb {
                    index2 += 1;
                }
                my_nb_intervals = 1;
                for &sp in &inter[..nb_int] {
                    if sp > index1 && sp < index2 {
                        my_nb_intervals += 1;
                    }
                }
            }
        }
        Ok(my_nb_intervals)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        let mut my_nb_intervals = 1usize;
        if s > curv.continuity() {
            let cont = Self::cont_order(curv, s)?;
            if cont > 0 {
                let conv = LawBSplineKnotSplitting::new(curv, cont)?;
                let mut inter = conv.splitting().to_vec();
                let nb_int = inter.len() - 1;
                let tk = curv.knots();
                let tm = curv.multiplicities();
                let nb = curv.nb_knots();
                let (mut index1, new_first) = bsplclib::locate_parameter(
                    curv.degree(),
                    tk,
                    Some(tm),
                    self.first,
                    curv.is_periodic(),
                    0,
                );
                let (mut index2, new_last) = bsplclib::locate_parameter(
                    curv.degree(),
                    tk,
                    Some(tm),
                    self.last,
                    curv.is_periodic(),
                    0,
                );
                if (new_first - tk[index1 as usize]).abs() < p_confusion() && index1 < nb {
                    index1 += 1;
                }
                if new_last - tk[(index2 - 1) as usize] > p_confusion() && index2 < nb {
                    index2 += 1;
                }
                inter[0] = index1;
                my_nb_intervals = 1;
                for i in 0..nb_int {
                    if inter[i] > index1 && inter[i] < index2 {
                        my_nb_intervals += 1;
                        inter[my_nb_intervals - 1] = inter[i];
                    }
                }
                inter[my_nb_intervals] = index2;
                for i in 0..=my_nb_intervals {
                    t[i] = tk[(inter[i] - 1) as usize];
                }
            }
        }
        t[0] = self.first;
        t[my_nb_intervals] = self.last;
        Ok(())
    }

    fn value(&mut self, x: f64) -> Result<f64> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        if x == self.first || x == self.last {
            let (ideb, ifin) = self.locate_edge(curv, x);
            curv.local_value(x, ideb, ifin)
        } else {
            Ok(curv.value(x))
        }
    }

    fn d1(&mut self, x: f64) -> Result<(f64, f64)> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        if x == self.first || x == self.last {
            let (ideb, ifin) = self.locate_edge(curv, x);
            curv.local_d1(x, ideb, ifin)
        } else {
            Ok(curv.d1(x))
        }
    }

    fn d2(&mut self, x: f64) -> Result<(f64, f64, f64)> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        if x == self.first || x == self.last {
            let (ideb, ifin) = self.locate_edge(curv, x);
            curv.local_d2(x, ideb, ifin)
        } else {
            Ok(curv.d2(x))
        }
    }

    fn trim(&self, pfirst: f64, plast: f64, _tol: f64) -> Result<LawFunc> {
        let curv = self.curv.as_ref().ok_or(Error::NullObject("Law_BSpFunc"))?;
        Ok(LawFunc::BSpFunc(LawBSpFunc::from_bspline(
            curv.clone(),
            pfirst,
            plast,
        )))
    }

    fn bounds(&mut self) -> Result<(f64, f64)> {
        Ok((self.first, self.last))
    }
}

// ---------------------------------------------------------------------------
// Law_S (inherits Law_BSpFunc)
// ---------------------------------------------------------------------------

/// Port of `Law_S`.
pub struct LawS;

impl LawS {
    pub fn build(pdeb: f64, valdeb: f64, pfin: f64, valfin: f64) -> Result<LawBSpFunc> {
        Self::build_with_slopes(pdeb, valdeb, 0.0, pfin, valfin, 0.0)
    }

    pub fn build_with_slopes(
        pdeb: f64,
        valdeb: f64,
        ddeb: f64,
        pfin: f64,
        valfin: f64,
        dfin: f64,
    ) -> Result<LawBSpFunc> {
        let coe = (pfin - pdeb) / 3.0;
        let poles = [valdeb, valdeb + coe * ddeb, valfin - coe * dfin, valfin];
        let knots = [pdeb, pfin];
        let mults = [4, 4];
        let bs = LawBSpline::new(&poles, &knots, &mults, 3, false)?;
        let mut f = LawBSpFunc::new();
        f.set_curve(bs);
        Ok(f)
    }
}

// ---------------------------------------------------------------------------
// Law_Interpol (inherits Law_BSpFunc)
// ---------------------------------------------------------------------------

/// Port of `Law_Interpol`.
pub struct LawInterpol;

impl LawInterpol {
    pub fn build(par_and_rad: &[Pnt2d], periodic: bool) -> Result<LawBSpFunc> {
        let nbp = par_and_rad.len();
        let mut par = Vec::with_capacity(nbp);
        let rad_len = if periodic { nbp - 1 } else { nbp };
        let mut rad = Vec::with_capacity(rad_len);
        for (i, p) in par_and_rad.iter().enumerate() {
            par.push(p.x());
            if !periodic || i + 1 != nbp {
                rad.push(p.y());
            }
        }
        let mut inter = LawInterpolate::with_parameters(&rad, &par, periodic, confusion())?;
        inter.perform()?;
        let mut f = LawBSpFunc::new();
        f.set_curve(inter.into_curve()?);
        Ok(f)
    }

    pub fn build_in_relative(
        par_and_rad: &[Pnt2d],
        ud: f64,
        uf: f64,
        periodic: bool,
    ) -> Result<LawBSpFunc> {
        let nbp = par_and_rad.len();
        let wd = par_and_rad[0].x();
        let wf = par_and_rad[nbp - 1].x();
        let mut par = Vec::with_capacity(nbp);
        let rad_len = if periodic { nbp - 1 } else { nbp };
        let mut rad = Vec::with_capacity(rad_len);
        for (i, p) in par_and_rad.iter().enumerate() {
            let x = p.x();
            par.push((uf * (x - wd) + ud * (wf - x)) / (wf - wd));
            if !periodic || i + 1 != nbp {
                rad.push(p.y());
            }
        }
        let mut inter = LawInterpolate::with_parameters(&rad, &par, periodic, confusion())?;
        inter.perform()?;
        let mut f = LawBSpFunc::new();
        f.set_curve(inter.into_curve()?);
        Ok(f)
    }

    pub fn build_with_slopes(
        par_and_rad: &[Pnt2d],
        dd: f64,
        df: f64,
        periodic: bool,
    ) -> Result<LawBSpFunc> {
        let nbp = par_and_rad.len();
        let mut par = Vec::with_capacity(nbp);
        let rad_len = if periodic { nbp - 1 } else { nbp };
        let mut rad = Vec::with_capacity(rad_len);
        for (i, p) in par_and_rad.iter().enumerate() {
            par.push(p.x());
            if !periodic || i + 1 != nbp {
                rad.push(p.y());
            }
        }
        let mut inter = LawInterpolate::with_parameters(&rad, &par, periodic, confusion())?;
        inter.load_end_tangents(dd, df);
        inter.perform()?;
        let mut f = LawBSpFunc::new();
        f.set_curve(inter.into_curve()?);
        Ok(f)
    }

    pub fn build_in_relative_with_slopes(
        par_and_rad: &[Pnt2d],
        ud: f64,
        uf: f64,
        dd: f64,
        df: f64,
        periodic: bool,
    ) -> Result<LawBSpFunc> {
        let nbp = par_and_rad.len();
        let wd = par_and_rad[0].x();
        let wf = par_and_rad[nbp - 1].x();
        let mut par = Vec::with_capacity(nbp);
        let rad_len = if periodic { nbp - 1 } else { nbp };
        let mut rad = Vec::with_capacity(rad_len);
        for (i, p) in par_and_rad.iter().enumerate() {
            let x = p.x();
            par.push((uf * (x - wd) + ud * (wf - x)) / (wf - wd));
            if !periodic || i + 1 != nbp {
                rad.push(p.y());
            }
        }
        let mut inter = LawInterpolate::with_parameters(&rad, &par, periodic, confusion())?;
        inter.load_end_tangents(dd, df);
        inter.perform()?;
        let mut f = LawBSpFunc::new();
        f.set_curve(inter.into_curve()?);
        Ok(f)
    }
}

// ---------------------------------------------------------------------------
// Law_Composite
// ---------------------------------------------------------------------------

/// Port of `Law_Composite`.
#[derive(Clone, Debug)]
pub struct LawComposite {
    first: f64,
    last: f64,
    curfunc: Option<usize>,
    funclist: Vec<LawFunc>,
    periodic: bool,
    t_first: f64,
    t_last: f64,
    p_tol: f64,
}

impl Default for LawComposite {
    fn default() -> Self {
        Self::new()
    }
}

impl LawComposite {
    pub fn new() -> Self {
        Self {
            first: -1.0e100,
            last: 1.0e100,
            curfunc: None,
            funclist: Vec::new(),
            periodic: false,
            t_first: -1.0e100,
            t_last: 1.0e100,
            p_tol: 0.0,
        }
    }

    pub fn with_bounds(first: f64, last: f64, tol: f64) -> Self {
        Self {
            first: -1.0e100,
            last: 1.0e100,
            curfunc: None,
            funclist: Vec::new(),
            periodic: false,
            t_first: first,
            t_last: last,
            p_tol: tol,
        }
    }

    pub fn laws(&self) -> &[LawFunc] {
        &self.funclist
    }

    pub fn laws_mut(&mut self) -> &mut Vec<LawFunc> {
        &mut self.funclist
    }

    pub fn is_periodic(&self) -> bool {
        self.periodic
    }

    pub fn set_periodic(&mut self) {
        self.periodic = true;
    }

    fn prepare(&mut self, w: &mut f64) -> Result<usize> {
        if self.funclist.is_empty() {
            return Err(Error::NullObject("Law_Composite: empty funclist"));
        }
        let eps = if *w - self.t_first < self.t_last - *w {
            self.p_tol
        } else {
            -self.p_tol
        };
        let cur_idx = match self.curfunc {
            Some(i) => i,
            None => {
                let last_idx = self.funclist.len() - 1;
                let (_, l) = self.funclist[last_idx].bounds()?;
                self.last = l;
                let (f, _) = self.funclist[0].bounds()?;
                self.first = f;
                self.curfunc = Some(0);
                0
            }
        };
        let mut wtest = *w + eps;
        if self.periodic {
            wtest = in_period(wtest, self.first, self.last);
            *w = wtest - eps;
        }
        let (f, l) = self.funclist[cur_idx].bounds()?;
        if f <= wtest && wtest <= l {
            return Ok(cur_idx);
        }
        if *w <= self.first {
            self.curfunc = Some(0);
            Ok(0)
        } else if *w >= self.last {
            let last_idx = self.funclist.len() - 1;
            self.curfunc = Some(last_idx);
            Ok(last_idx)
        } else {
            let last_idx = self.funclist.len() - 1;
            for i in 0..self.funclist.len() {
                let (f, l) = self.funclist[i].bounds()?;
                if f <= wtest && wtest <= l {
                    self.curfunc = Some(i);
                    return Ok(i);
                }
            }
            self.curfunc = Some(last_idx);
            Ok(last_idx)
        }
    }

    pub fn change_elementary_law(&mut self, w: f64) -> Result<&mut LawFunc> {
        let mut ww = w;
        let idx = self.prepare(&mut ww)?;
        Ok(&mut self.funclist[idx])
    }
}

impl LawFunction for LawComposite {
    fn continuity(&self) -> Result<Shape> {
        Err(Error::NotImplemented("Law_Composite::Continuity()"))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let mut n = 0;
        for f in &self.funclist {
            n += f.nb_intervals(s)?;
        }
        Ok(n)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        if self.funclist.is_empty() {
            return Err(Error::NullObject("Law_Composite::Intervals"));
        }
        let mut first_fn = self.funclist[0].clone();
        let (b0, b1) = first_fn.bounds()?;
        t[0] = b0;
        t[1] = b1;
        let mut iglob = 1usize;
        for func in &self.funclist {
            let nb_index = (func.nb_intervals(s)? + 1) as usize;
            let mut loc_t = vec![0.0; nb_index];
            func.intervals(&mut loc_t, s)?;
            for iloc in 1..nb_index {
                t[iglob] = loc_t[iloc];
                iglob += 1;
            }
        }
        Ok(())
    }

    fn value(&mut self, x: f64) -> Result<f64> {
        let mut w = x;
        let idx = self.prepare(&mut w)?;
        self.funclist[idx].value(w)
    }

    fn d1(&mut self, x: f64) -> Result<(f64, f64)> {
        let mut w = x;
        let idx = self.prepare(&mut w)?;
        self.funclist[idx].d1(w)
    }

    fn d2(&mut self, x: f64) -> Result<(f64, f64, f64)> {
        let mut w = x;
        let idx = self.prepare(&mut w)?;
        self.funclist[idx].d2(w)
    }

    fn trim(&self, pfirst: f64, plast: f64, tol: f64) -> Result<LawFunc> {
        let mut l = LawComposite::with_bounds(pfirst, plast, tol);
        l.funclist = self.funclist.clone();
        Ok(LawFunc::Composite(l))
    }

    fn bounds(&mut self) -> Result<(f64, f64)> {
        Ok((self.first, self.last))
    }
}
