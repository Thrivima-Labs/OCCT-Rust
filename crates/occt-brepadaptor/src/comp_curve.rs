//! BRepAdaptor_CompCurve: the edges of a wire as one curve.
//!
//! Port of BRepAdaptor_CompCurve.cxx (TKBRep). The knots are 0, 1, 2, ... (one unit per edge); the arc-length
//! parametrisation (IsbyAC, GCPnts_AbscissaPoint::Length) is not ported and returns NotImplemented.

use crate::brep::BRepAdaptorCurve;
use crate::error::{Error, Result};
use crate::wire_explorer::WireExplorer;
use occt_geom::{BSplineCurve, BezierCurve, CurveD1, CurveD2, CurveD3, CurveType, Shape};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::{Edge, Orientation, Wire};

/// BRepAdaptor_CompCurve.
#[derive(Clone, Debug, Default)]
pub struct CompCurve {
    wire: Wire,
    t_first: f64,
    t_last: f64,
    p_tol: f64,
    curves: Vec<BRepAdaptorCurve>,
    knots: Vec<f64>,
    cur_index: i32,
    forward: bool,
    is_by_ac: bool,
}

impl CompCurve {
    /// BRepAdaptor_CompCurve(W, IsAC = false).
    pub fn new(w: &Wire, is_ac: bool) -> Result<CompCurve> {
        let mut c = CompCurve { cur_index: -1, ..Default::default() };
        c.initialize(w, is_ac)?;
        Ok(c)
    }
    /// BRepAdaptor_CompCurve(W, IsAC, First, Last, Tol).
    pub fn with_bounds(w: &Wire, is_ac: bool, first: f64, last: f64, tol: f64) -> Result<CompCurve> {
        let mut c = CompCurve { cur_index: -1, ..Default::default() };
        c.initialize_with_bounds(w, is_ac, first, last, tol)?;
        Ok(c)
    }

    /// Initialize(W, AC).
    pub fn initialize(&mut self, w: &Wire, ac: bool) -> Result<()> {
        self.wire = w.clone();
        self.p_tol = 0.0;
        self.is_by_ac = ac;
        let mut nb_edge = 0;
        let mut wexp = WireExplorer::new(w)?;
        while wexp.more() {
            if !bt::degenerated(wexp.current()) {
                nb_edge += 1;
            }
            wexp.next()?;
        }
        if nb_edge == 0 {
            return Ok(());
        }
        if ac {
            return Err(Error::NotImplemented("BRepAdaptor_CompCurve: arc-length parametrisation (GCPnts)"));
        }
        self.cur_index = (nb_edge + 1) / 2;
        self.curves = Vec::with_capacity(nb_edge as usize);
        self.knots = vec![0.0; nb_edge as usize + 1];
        let mut ii = 0;
        let mut wexp = WireExplorer::new(w)?;
        while wexp.more() {
            let e = wexp.current().clone();
            if !bt::degenerated(&e) {
                ii += 1;
                self.curves.push(BRepAdaptorCurve::new(&e)?);
                self.knots[ii] = ii as f64;
            }
            wexp.next()?;
        }
        self.forward = true;
        if nb_edge > 2 || (nb_edge == 2 && !self.wire.closed()) {
            let e1 = self.curves[0].edge().clone();
            let e2 = self.curves[1].edge().clone();
            let or = e1.orientation();
            let vi = top_exp::common_vertex(&e1, &e2);
            let vl = top_exp::last_vertex(&e1, false);
            let same = match &vi {
                Some(v) => v.is_same(vl.as_shape()),
                None => vl.is_null(),
            };
            if same {
                if or == Orientation::Reversed {
                    self.forward = false;
                }
            } else if or != Orientation::Reversed {
                self.forward = false;
            }
        }
        self.t_first = 0.;
        self.t_last = self.knots[self.knots.len() - 1];
        Ok(())
    }

    /// Initialize(W, AC, First, Last, Tol): the end edges are trimmed to the range.
    pub fn initialize_with_bounds(&mut self, w: &Wire, ac: bool, first: f64, last: f64, tol: f64) -> Result<()> {
        self.initialize(w, ac)?;
        self.t_first = first;
        self.t_last = last;
        self.p_tol = tol;
        let (mut f, mut l) = (self.t_first, self.t_last);
        let mut i1 = self.cur_index;
        let mut i2 = self.cur_index;
        self.prepare(&mut f, &mut i1)?;
        self.prepare(&mut l, &mut i2)?;
        self.cur_index = (i1 + i2) / 2;
        if i1 == i2 {
            let c = &self.curves[i1 as usize - 1];
            let hc = if l > f { c.trim(f, l, self.p_tol)? } else { c.trim(l, f, self.p_tol)? };
            self.curves[i1 as usize - 1] = hc;
        } else {
            let c1 = &self.curves[i1 as usize - 1];
            let k = c1.last_parameter();
            let hc = if k > f { c1.trim(f, k, self.p_tol)? } else { c1.trim(k, f, self.p_tol)? };
            self.curves[i1 as usize - 1] = hc;
            let c2 = &self.curves[i2 as usize - 1];
            let k = c2.first_parameter();
            let hc = if k <= l { c2.trim(k, l, self.p_tol)? } else { c2.trim(l, k, self.p_tol)? };
            self.curves[i2 as usize - 1] = hc;
        }
        Ok(())
    }

    pub fn wire(&self) -> &Wire {
        &self.wire
    }
    /// Edge(U, E, UonE).
    pub fn edge(&self, u: f64) -> Result<(Edge, f64)> {
        let mut index = self.cur_index;
        let mut uon_e = u;
        self.prepare(&mut uon_e, &mut index)?;
        Ok((self.curves[index as usize - 1].edge().clone(), uon_e))
    }
    pub fn first_parameter(&self) -> f64 {
        self.t_first
    }
    pub fn last_parameter(&self) -> f64 {
        self.t_last
    }
    pub fn continuity(&self) -> Result<Shape> {
        if self.curves.len() > 1 {
            return Ok(Shape::C0);
        }
        self.c1()?.continuity()
    }
    fn c1(&self) -> Result<&BRepAdaptorCurve> {
        self.curves.first().ok_or(Error::NullObject("BRepAdaptor_CompCurve: empty wire"))
    }
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let mut n = 0;
        for c in &self.curves {
            n += c.nb_intervals(s)?;
        }
        Ok(n)
    }
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        let mut t = Vec::new();
        let ti = self.c1()?.intervals(s)?;
        let (f, delta) = self.inv_prepare(1)?;
        let big_f = self.knots[0];
        if delta < 0. {
            for jj in (1..=ti.len()).rev() {
                t.push(big_f + (ti[jj - 1] - f) * delta);
            }
        } else {
            for v in &ti {
                t.push(big_f + (v - f) * delta);
            }
        }
        for ii in 2..=self.curves.len() {
            let ti = self.curves[ii - 1].intervals(s)?;
            let (f, delta) = self.inv_prepare(ii as i32)?;
            let big_f = self.knots[ii - 1];
            if delta < 0. {
                for jj in (1..ti.len()).rev() {
                    t.push(big_f + (ti[jj - 1] - f) * delta);
                }
            } else {
                for jj in 2..=ti.len() {
                    t.push(big_f + (ti[jj - 1] - f) * delta);
                }
            }
        }
        Ok(t)
    }
    /// Trim: a new compound curve on the wire with the range.
    pub fn trim(&self, first: f64, last: f64, tol: f64) -> Result<CompCurve> {
        CompCurve::with_bounds(&self.wire, self.is_by_ac, first, last, tol)
    }
    pub fn is_closed(&self) -> Result<bool> {
        Ok(self.wire.closed())
    }
    pub fn is_periodic(&self) -> Result<bool> {
        Ok(false)
    }
    pub fn period(&self) -> Result<f64> {
        Ok(self.t_last - self.t_first)
    }
    pub fn d0(&self, u: f64) -> Result<Pnt> {
        let (mut u, mut index) = (u, self.cur_index);
        self.prepare(&mut u, &mut index)?;
        self.curves[index as usize - 1].d0(u)
    }
    pub fn d1(&self, u: f64) -> Result<CurveD1> {
        let (mut u, mut index) = (u, self.cur_index);
        let d = self.prepare(&mut u, &mut index)?;
        let mut r = self.curves[index as usize - 1].d1(u)?;
        r.d1.multiply(d);
        Ok(r)
    }
    pub fn d2(&self, u: f64) -> Result<CurveD2> {
        let (mut u, mut index) = (u, self.cur_index);
        let d = self.prepare(&mut u, &mut index)?;
        let mut r = self.curves[index as usize - 1].d2(u)?;
        r.d1.multiply(d);
        r.d2.multiply(d * d);
        Ok(r)
    }
    pub fn d3(&self, u: f64) -> Result<CurveD3> {
        let (mut u, mut index) = (u, self.cur_index);
        let d = self.prepare(&mut u, &mut index)?;
        let mut r = self.curves[index as usize - 1].d3(u)?;
        r.d1.multiply(d);
        r.d2.multiply(d * d);
        r.d3.multiply(d * d * d);
        Ok(r)
    }
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        let (mut u, mut index) = (u, self.cur_index);
        let d = self.prepare(&mut u, &mut index)?;
        Ok(self.curves[index as usize - 1].dn(u, n)? * d.powf(n as f64))
    }
    pub fn resolution(&self, r3d: f64) -> Result<f64> {
        let mut res = 1.0e200;
        for c in &self.curves {
            let r = c.resolution(r3d)?;
            if r < res {
                res = r;
            }
        }
        Ok(res)
    }
    pub fn get_type(&self) -> CurveType {
        CurveType::OtherCurve
    }
    pub fn line(&self) -> Result<Lin> {
        self.c1()?.line()
    }
    pub fn circle(&self) -> Result<Circ> {
        self.c1()?.circle()
    }
    pub fn ellipse(&self) -> Result<Elips> {
        self.c1()?.ellipse()
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        self.c1()?.hyperbola()
    }
    pub fn parabola(&self) -> Result<Parab> {
        self.c1()?.parabola()
    }
    pub fn degree(&self) -> Result<i32> {
        self.c1()?.degree()
    }
    pub fn is_rational(&self) -> Result<bool> {
        self.c1()?.is_rational()
    }
    pub fn nb_poles(&self) -> Result<i32> {
        self.c1()?.nb_poles()
    }
    pub fn nb_knots(&self) -> Result<i32> {
        self.c1()?.nb_knots()
    }
    pub fn bezier(&self) -> Result<BezierCurve> {
        self.c1()?.bezier()
    }
    pub fn bspline(&self) -> Result<BSplineCurve> {
        self.c1()?.bspline()
    }

    /// Prepare(W, Delta, CurIndex): the edge and the parameter on it; returns Delta.
    fn prepare(&self, w: &mut f64, cur: &mut i32) -> Result<f64> {
        if self.curves.is_empty() {
            return Err(Error::NullObject("BRepAdaptor_CompCurve: empty wire"));
        }
        let knot = |i: i32| self.knots[i as usize - 1];
        let eps = if *w - self.t_first < self.t_last - *w { self.p_tol } else { -self.p_tol };
        let wtest = *w + eps;
        let mut trouve = false;
        if knot(*cur) > wtest {
            let mut ii = *cur - 1;
            while ii > 0 && !trouve {
                if knot(ii) <= wtest {
                    *cur = ii;
                    trouve = true;
                }
                ii -= 1;
            }
            if !trouve {
                *cur = 1;
            }
        } else if knot(*cur + 1) <= wtest {
            let mut ii = *cur + 1;
            let n = self.curves.len() as i32;
            while ii <= n && !trouve {
                if knot(ii + 1) > wtest {
                    *cur = ii;
                    trouve = true;
                }
                ii += 1;
            }
            if !trouve {
                *cur = n;
            }
        }
        let e = self.curves[*cur as usize - 1].edge();
        let or = e.orientation();
        let reverse = (self.forward && or == Orientation::Reversed) || (!self.forward && or != Orientation::Reversed);
        let (f, l) = bt::range(e);
        let mut delta = knot(*cur + 1) - knot(*cur);
        if delta > self.p_tol * 1.0e-9 {
            delta = (l - f) / delta;
        }
        if reverse {
            delta *= -1.;
            *w = l + (*w - knot(*cur)) * delta;
        } else {
            *w = f + (*w - knot(*cur)) * delta;
        }
        Ok(delta)
    }

    /// InvPrepare(index, First, Delta).
    fn inv_prepare(&self, index: i32) -> Result<(f64, f64)> {
        let e = self.curves[index as usize - 1].edge();
        let or = e.orientation();
        let reverse = (self.forward && or == Orientation::Reversed) || (!self.forward && or != Orientation::Reversed);
        let (f, l) = bt::range(e);
        let mut delta = self.knots[index as usize] - self.knots[index as usize - 1];
        if l - f > self.p_tol * 1.0e-9 {
            delta /= l - f;
        }
        if reverse {
            delta *= -1.;
            Ok((l, delta))
        } else {
            Ok((f, delta))
        }
    }
}
