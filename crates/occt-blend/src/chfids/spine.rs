// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiDS/`:
//! `ChFiDS_Spine.{hxx,lxx,cxx}`, `ChFiDS_FilSpine.{hxx,cxx}`, and `ChFiDS_ChamfSpine.{hxx,cxx}`.

use std::sync::Arc;

use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder2::gcpnts::{AbscissaPoint, GcCurve, PolyFacts};
use occt_geom::{CurveType, GeomCurve, Shape as GeomAbsShape};
use occt_geomfill::law::{LawComposite, LawConstant, LawFunc, LawS};
use occt_gp::{elclib, Circ, Dir, Lin, Pnt, Vec3, XY};
use occt_topo::{top_exp, Edge, Orientation, Vertex};

use crate::chfids::{
    ChFiDSElSpine, ChamfMethod, ChamfMode, ErrorStatus, State, TypeOfConcavity,
};
use crate::error::{Error, Result};

/// Private wrapper implementing `GcCurve` for `BRepAdaptorCurve`.
struct BRepCurveRef<'a>(&'a BRepAdaptorCurve);

impl GcCurve for BRepCurveRef<'_> {
    const IS_3D: bool = true;
    fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.nb_intervals(s)?)
    }
    fn intervals(&self, s: GeomAbsShape) -> occt_brepbuilder2::Result<Vec<f64>> {
        Ok(self.0.intervals(s)?)
    }
    fn resolution(&self, r: f64) -> occt_brepbuilder2::Result<f64> {
        Ok(self.0.resolution(r)?)
    }
    fn is_periodic(&self) -> occt_brepbuilder2::Result<bool> {
        Ok(self.0.is_periodic()?)
    }
    fn is_rational(&self) -> occt_brepbuilder2::Result<bool> {
        Ok(self.0.is_rational()?)
    }
    fn degree(&self) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.degree()?)
    }
    fn nb_poles(&self) -> occt_brepbuilder2::Result<i32> {
        Ok(self.0.nb_poles()?)
    }
    fn circle_radius(&self) -> occt_brepbuilder2::Result<f64> {
        Ok(self.0.circle()?.radius())
    }
    fn d0(&self, u: f64) -> occt_brepbuilder2::Result<Pnt> {
        Ok(self.0.d0(u)?)
    }
    fn d1(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3)> {
        let r = self.0.d1(u)?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3, Vec3)> {
        let r = self.0.d2(u)?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.dn(u, n)?)
    }
    fn bezier_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bezier()?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: 0.0,
        })
    }
    fn bspline_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bspline()?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: b.knots()[0],
        })
    }
    fn bezier_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.bezier()?.dn(u, n)?)
    }
    fn bspline_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        Ok(self.0.bspline()?.dn(u, n)?)
    }
}

/// Port of `ChFiDS_Spine`.
#[derive(Clone)]
pub struct ChFiDSSpine {
    my_curve: Option<BRepAdaptorCurve>,
    spine: Vec<Edge>,
    abscissa: Vec<f64>,
    elspines: Vec<Arc<ChFiDSElSpine>>,
    offset_elspines: Vec<Arc<ChFiDSElSpine>>,
    pub splitdone: bool,
    pub my_mode: ChamfMode,
    indexofcurve: usize,
    my_type_of_concavity: TypeOfConcavity,
    first_state: State,
    last_state: State,
    tolesp: f64,
    firstparam: f64,
    lastparam: f64,
    firstprolon: bool,
    lastprolon: bool,
    firstistgt: bool,
    lastistgt: bool,
    firsttgtpar: f64,
    lasttgtpar: f64,
    hasfirsttgt: bool,
    haslasttgt: bool,
    firstori: Pnt,
    lastori: Pnt,
    firsttgt: Vec3,
    lasttgt: Vec3,
    valref: f64,
    hasref: bool,
    errorstate: ErrorStatus,
}

impl Default for ChFiDSSpine {
    fn default() -> Self {
        Self::with_tol(occt_gp::precision::confusion())
    }
}

impl ChFiDSSpine {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_tol(tol: f64) -> Self {
        Self {
            my_curve: None,
            spine: Vec::new(),
            abscissa: Vec::new(),
            elspines: Vec::new(),
            offset_elspines: Vec::new(),
            splitdone: false,
            my_mode: ChamfMode::ClassicChamfer,
            indexofcurve: 0,
            my_type_of_concavity: TypeOfConcavity::Other,
            first_state: State::OnSame,
            last_state: State::OnSame,
            tolesp: tol,
            firstparam: 0.0,
            lastparam: 0.0,
            firstprolon: false,
            lastprolon: false,
            firstistgt: false,
            lastistgt: false,
            firsttgtpar: 0.0,
            lasttgtpar: 0.0,
            hasfirsttgt: false,
            haslasttgt: false,
            firstori: Pnt::default(),
            lastori: Pnt::default(),
            firsttgt: Vec3::default(),
            lasttgt: Vec3::default(),
            valref: 0.0,
            hasref: false,
            errorstate: ErrorStatus::Ok,
        }
    }

    pub fn set_edges(&mut self, e: Edge) {
        self.spine.push(e);
    }

    pub fn put_in_first(&mut self, e: Edge) {
        self.spine.insert(0, e);
    }

    pub fn nb_edges(&self) -> usize {
        self.spine.len()
    }

    pub fn edges(&self, i: usize) -> &Edge {
        &self.spine[i - 1]
    }

    pub fn set_first_status(&mut self, s: State) {
        self.first_state = s;
    }

    pub fn set_last_status(&mut self, s: State) {
        self.last_state = s;
    }

    pub fn first_status(&self) -> State {
        self.first_state
    }

    pub fn last_status(&self) -> State {
        self.last_state
    }

    pub fn set_type_of_concavity(&mut self, t: TypeOfConcavity) {
        self.my_type_of_concavity = t;
    }

    pub fn type_of_concavity(&self) -> TypeOfConcavity {
        self.my_type_of_concavity
    }

    pub fn mode(&self) -> ChamfMode {
        self.my_mode
    }

    pub fn append_el_spine(&mut self, els: Arc<ChFiDSElSpine>) {
        self.elspines.push(els);
    }

    pub fn append_offset_el_spine(&mut self, els: Arc<ChFiDSElSpine>) {
        self.offset_elspines.push(els);
    }

    pub fn el_spine_by_param(&self, w: f64) -> Option<Arc<ChFiDSElSpine>> {
        if self.elspines.len() == 1 {
            return Some(self.elspines[0].clone());
        }
        for cur in &self.elspines {
            if cur.first_parameter() <= w && w <= cur.last_parameter() {
                return Some(cur.clone());
            }
        }
        None
    }

    pub fn el_spine_by_index(&self, ie: usize) -> Option<Arc<ChFiDSElSpine>> {
        let mut wmil = 0.5 * (self.first_parameter_of(ie) + self.last_parameter_of(ie));
        if self.is_periodic() {
            wmil = elclib::in_period(wmil, self.first_parameter(), self.last_parameter());
        }
        self.el_spine_by_param(wmil)
    }

    pub fn el_spine_by_edge(&self, e: &Edge) -> Option<Arc<ChFiDSElSpine>> {
        let idx = self.index_of_edge(e);
        if idx == 0 {
            return None;
        }
        self.el_spine_by_index(idx)
    }

    pub fn change_el_spines(&mut self) -> &mut Vec<Arc<ChFiDSElSpine>> {
        &mut self.elspines
    }

    pub fn change_offset_el_spines(&mut self) -> &mut Vec<Arc<ChFiDSElSpine>> {
        &mut self.offset_elspines
    }

    pub fn set_split_done(&mut self, b: bool) {
        self.splitdone = b;
    }

    pub fn split_done(&self) -> bool {
        self.splitdone
    }

    pub fn reset(&mut self, all_data: bool) {
        self.splitdone = false;
        self.elspines.clear();
        self.hasfirsttgt = false;
        self.haslasttgt = false;
        self.firstprolon = false;
        self.lastprolon = false;
        if all_data {
            self.firstprolon = false;
            self.lastprolon = false;
        }
    }

    pub fn first_parameter(&self) -> f64 {
        if self.firstprolon {
            self.firstparam
        } else {
            0.0
        }
    }

    pub fn last_parameter(&self) -> f64 {
        if self.lastprolon {
            self.lastparam
        } else {
            self.abscissa.last().copied().unwrap_or(0.0)
        }
    }

    pub fn set_first_parameter(&mut self, par: f64) {
        self.firstprolon = true;
        self.firstparam = par;
    }

    pub fn set_last_parameter(&mut self, par: f64) {
        self.lastprolon = true;
        self.lastparam = par;
    }

    pub fn first_parameter_of(&self, index_spine: usize) -> f64 {
        if index_spine == 1 {
            0.0
        } else {
            self.abscissa[index_spine - 2]
        }
    }

    pub fn last_parameter_of(&self, index_spine: usize) -> f64 {
        self.abscissa[index_spine - 1]
    }

    pub fn length(&self, index_spine: usize) -> f64 {
        if index_spine == 1 {
            self.abscissa[0]
        } else {
            self.abscissa[index_spine - 1] - self.abscissa[index_spine - 2]
        }
    }

    pub fn is_periodic(&self) -> bool {
        self.first_state == State::Closed
    }

    pub fn is_closed(&self) -> bool {
        self.first_vertex().is_same(&self.last_vertex())
    }

    pub fn first_vertex(&self) -> Vertex {
        let e = &self.spine[0];
        if e.orientation() == Orientation::Forward {
            top_exp::first_vertex(e, false)
        } else {
            top_exp::last_vertex(e, false)
        }
    }

    pub fn last_vertex(&self) -> Vertex {
        let e = self.spine.last().unwrap();
        if e.orientation() == Orientation::Forward {
            top_exp::last_vertex(e, false)
        } else {
            top_exp::first_vertex(e, false)
        }
    }

    pub fn absc_vertex(&self, v: &Vertex) -> f64 {
        for (idx0, e) in self.spine.iter().enumerate() {
            let i = idx0 + 1;
            let (d, f) = top_exp::vertices(e, false);
            if d.is_same(v) && e.orientation() == Orientation::Forward {
                return self.first_parameter_of(i);
            }
            if d.is_same(v) && e.orientation() == Orientation::Reversed {
                return self.last_parameter_of(i);
            }
            if f.is_same(v) && e.orientation() == Orientation::Forward {
                return self.last_parameter_of(i);
            }
            if f.is_same(v) && e.orientation() == Orientation::Reversed {
                return self.first_parameter_of(i);
            }
        }
        -1.0
    }

    pub fn period(&self) -> Result<f64> {
        if !self.is_periodic() {
            return Err(Error::DomainError("Non-periodic Spine"));
        }
        Ok(self.abscissa.last().copied().unwrap_or(0.0))
    }

    pub fn resolution(&self, r3d: f64) -> f64 {
        r3d
    }

    pub fn set_first_tgt(&mut self, w: f64) -> Result<()> {
        if self.is_periodic() {
            return Err(Error::DomainError(
                "No extension by tangent on periodic contours",
            ));
        }
        self.firstistgt = true;
        self.firsttgtpar = w;
        let (p, v) = self.d1(w)?;
        self.firstori = p;
        self.firsttgt = v;
        self.hasfirsttgt = true;
        Ok(())
    }

    pub fn set_last_tgt(&mut self, w: f64) -> Result<()> {
        if self.is_periodic() {
            return Err(Error::DomainError(
                "No extension by tangent on periodic contours",
            ));
        }
        self.lastistgt = true;
        self.lasttgtpar = w;
        let (p, v) = self.d1(w)?;
        self.lastori = p;
        self.lasttgt = v;
        self.haslasttgt = true;
        Ok(())
    }

    pub fn has_first_tgt(&self) -> bool {
        self.hasfirsttgt
    }

    pub fn has_last_tgt(&self) -> bool {
        self.haslasttgt
    }

    pub fn set_reference_param(&mut self, w: f64) {
        self.hasref = true;
        self.valref = w;
    }

    pub fn set_reference_index(&mut self, i: usize) {
        self.hasref = true;
        if i == 1 {
            self.valref = self.abscissa[0] * 0.5;
        } else {
            self.valref = (self.abscissa[i - 1] + self.abscissa[i - 2]) * 0.5;
        }
    }

    pub fn unset_reference(&mut self) {
        self.hasref = false;
    }

    pub fn index(&self, w: f64, forward: bool) -> usize {
        let len = self.abscissa.len();
        let last = self.abscissa[len - 1];
        let t = self.tolesp.max(occt_gp::precision::confusion());
        let mut par = w;
        if self.is_periodic() && par.abs() >= t && (par - last).abs() >= t {
            par = elclib::in_period(par, 0.0, last);
        }
        let mut f = 0.0;
        let mut l = 0.0;
        let mut ind = 1;
        for i in 1..=len {
            ind = i;
            f = l;
            l = self.abscissa[i - 1];
            if par < l || i == len {
                break;
            }
        }
        if forward && ind < len && (par - l).abs() < t {
            ind += 1;
        } else if !forward && ind > 1 && (par - f).abs() < t {
            ind -= 1;
        } else if forward && self.is_periodic() && ind == len && (par - l).abs() < t {
            ind = 1;
        } else if !forward && self.is_periodic() && ind == 1 && (par - f).abs() < t {
            ind = len;
        }
        ind
    }

    pub fn index_of_edge(&self, e: &Edge) -> usize {
        for (i, sp_e) in self.spine.iter().enumerate() {
            if e.is_same(sp_e) {
                return i + 1;
            }
        }
        0
    }

    pub fn load(&mut self) -> Result<()> {
        let len = self.spine.len();
        self.abscissa = Vec::with_capacity(len);
        let mut a1 = 0.0;
        for e in &self.spine {
            let c = BRepAdaptorCurve::new(e)?;
            let l = AbscissaPoint::length_all(&BRepCurveRef(&c), None)?;
            a1 += l;
            self.abscissa.push(a1);
        }
        self.indexofcurve = 1;
        self.my_curve = Some(BRepAdaptorCurve::new(&self.spine[0])?);

        let umin = self.first_parameter();
        let umax = self.last_parameter();
        let new_tolesp = 5.0e-5 * (umax - umin);
        if self.tolesp > new_tolesp {
            self.tolesp = new_tolesp;
        }
        Ok(())
    }

    pub fn set_current(&mut self, index: usize) -> Result<()> {
        if index != self.indexofcurve {
            self.indexofcurve = index;
            self.my_curve = Some(BRepAdaptorCurve::new(&self.spine[index - 1])?);
        }
        Ok(())
    }

    pub fn current_elementary_spine(&mut self, index: usize) -> Result<&BRepAdaptorCurve> {
        self.set_current(index)?;
        Ok(self.my_curve.as_ref().unwrap())
    }

    pub fn absc_u(&mut self, u: f64) -> Result<f64> {
        let idx = self.indexofcurve;
        self.absc_u_on(u, idx)
    }

    pub fn absc_u_on(&mut self, u: f64, i: usize) -> Result<f64> {
        self.set_current(i)?;
        let c = self.my_curve.as_ref().unwrap();
        let mut l = self.first_parameter_of(i);
        if self.spine[i - 1].orientation() == Orientation::Reversed {
            l += AbscissaPoint::length(&BRepCurveRef(c), u, c.last_parameter(), None)?;
        } else {
            l += AbscissaPoint::length(&BRepCurveRef(c), c.first_parameter(), u, None)?;
        }
        Ok(l)
    }

    pub fn parameter(&mut self, abs_c: f64, oriented: bool) -> Result<f64> {
        let len = self.abscissa.len();
        let mut idx = 1;
        while idx < len {
            if abs_c < self.abscissa[idx - 1] {
                break;
            }
            idx += 1;
        }
        self.parameter_on(idx, abs_c, oriented)
    }

    pub fn parameter_on(&mut self, index: usize, abs_c: f64, oriented: bool) -> Result<f64> {
        self.set_current(index)?;
        let c = self.my_curve.as_ref().unwrap();
        let or = self.spine[index - 1].orientation();
        let l = if or == Orientation::Reversed {
            self.abscissa[index - 1] - abs_c
        } else if index == 1 {
            abs_c
        } else {
            abs_c - self.abscissa[index - 2]
        };
        let t = l / self.length(index);
        let uapp = (1.0 - t) * c.first_parameter() + t * c.last_parameter();
        let gcp = AbscissaPoint::with_guess(&BRepCurveRef(c), l, c.first_parameter(), uapp)?;
        let mut u = gcp.parameter()?;
        if or == Orientation::Reversed && oriented {
            u = (c.last_parameter() + c.first_parameter()) - u;
        }
        Ok(u)
    }

    pub fn prepare(&self, l: &mut f64) -> i32 {
        let tol = self.tolesp.max(occt_gp::precision::confusion());
        let len = self.abscissa.len();
        let last = self.abscissa[len - 1];
        if self.is_periodic() && l.abs() >= tol && (*l - last).abs() >= tol {
            *l = elclib::in_period(*l, 0.0, last);
        }
        let mut ind: i32;
        if self.hasfirsttgt && *l <= self.firsttgtpar {
            if self.hasref && self.valref >= *l && (*l - self.firsttgtpar).abs() <= tol {
                ind = self.index(*l, true) as i32;
            } else {
                ind = -1;
                *l -= self.firsttgtpar;
            }
        } else if *l <= 0.0 {
            ind = 1;
        } else if self.haslasttgt && *l >= self.lasttgtpar {
            if self.hasref && self.valref <= *l && (*l - self.lasttgtpar).abs() <= tol {
                ind = self.index(*l, true) as i32;
            } else {
                ind = (len + 1) as i32;
                *l -= self.lasttgtpar;
            }
        } else if *l >= last {
            ind = len as i32;
        } else {
            ind = 1;
            while (ind as usize) < len {
                if *l < self.abscissa[ind as usize - 1] {
                    break;
                }
                ind += 1;
            }
            if self.hasref {
                if *l >= self.valref && ind != 1 {
                    if (*l - self.abscissa[ind as usize - 2]).abs() <= occt_gp::precision::confusion()
                    {
                        ind -= 1;
                    }
                } else if *l <= self.valref && (ind as usize) != len
                    && (*l - self.abscissa[ind as usize - 1]).abs()
                        <= occt_gp::precision::confusion()
                {
                    ind += 1;
                }
            }
        }
        if ind >= 1 && (ind as usize) <= len {
            let ui = ind as usize;
            if self.spine[ui - 1].orientation() == Orientation::Reversed {
                *l = self.abscissa[ui - 1] - *l;
            } else if ui != 1 {
                *l -= self.abscissa[ui - 2];
            }
        }
        ind
    }

    pub fn value(&mut self, abs_c: f64) -> Result<Pnt> {
        let mut l = abs_c;
        let index = self.prepare(&mut l);
        if index == -1 {
            return Ok(Pnt::from_xyz(
                self.firstori.xyz().added(self.firsttgt.xyz().multiplied(l)),
            ));
        } else if index == (self.abscissa.len() + 1) as i32 {
            return Ok(Pnt::from_xyz(
                self.lastori.xyz().added(self.lasttgt.xyz().multiplied(l)),
            ));
        }
        let ui = index as usize;
        self.set_current(ui)?;
        let c = self.my_curve.as_ref().unwrap();
        let t = l / self.length(ui);
        let uapp = (1.0 - t) * c.first_parameter() + t * c.last_parameter();
        let gcp = AbscissaPoint::with_guess(&BRepCurveRef(c), l, c.first_parameter(), uapp)?;
        Ok(c.d0(gcp.parameter()?)?)
    }

    pub fn d0(&mut self, abs_c: f64) -> Result<Pnt> {
        self.value(abs_c)
    }

    pub fn d1(&mut self, abs_c: f64) -> Result<(Pnt, Vec3)> {
        let mut l = abs_c;
        let index = self.prepare(&mut l);
        if index == -1 {
            let p = Pnt::from_xyz(
                self.firstori.xyz().added(self.firsttgt.xyz().multiplied(l)),
            );
            return Ok((p, self.firsttgt));
        } else if index == (self.abscissa.len() + 1) as i32 {
            let p = Pnt::from_xyz(
                self.lastori.xyz().added(self.lasttgt.xyz().multiplied(l)),
            );
            return Ok((p, self.lasttgt));
        }
        let ui = index as usize;
        self.set_current(ui)?;
        let c = self.my_curve.as_ref().unwrap();
        let t = l / self.length(ui);
        let uapp = (1.0 - t) * c.first_parameter() + t * c.last_parameter();
        let gcp = AbscissaPoint::with_guess(&BRepCurveRef(c), l, c.first_parameter(), uapp)?;
        let occt_geom::CurveD1 { p, d1: mut v1 } = c.d1(gcp.parameter()?)?;
        let mut d1 = 1.0 / v1.magnitude();
        if self.spine[ui - 1].orientation() == Orientation::Reversed {
            d1 = -d1;
        }
        v1.multiply(d1);
        Ok((p, v1))
    }

    pub fn d2(&mut self, abs_c: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let mut l = abs_c;
        let index = self.prepare(&mut l);
        if index == -1 {
            let p = Pnt::from_xyz(
                self.firstori.xyz().added(self.firsttgt.xyz().multiplied(l)),
            );
            return Ok((p, self.firsttgt, Vec3::default()));
        } else if index == (self.abscissa.len() + 1) as i32 {
            let p = Pnt::from_xyz(
                self.lastori.xyz().added(self.lasttgt.xyz().multiplied(l)),
            );
            return Ok((p, self.lasttgt, Vec3::default()));
        }
        let ui = index as usize;
        self.set_current(ui)?;
        let c = self.my_curve.as_ref().unwrap();
        let t = l / self.length(ui);
        let uapp = (1.0 - t) * c.first_parameter() + t * c.last_parameter();
        let gcp = AbscissaPoint::with_guess(&BRepCurveRef(c), l, c.first_parameter(), uapp)?;
        let occt_geom::CurveD2 { p, d1: mut v1, d2: mut v2 } = c.d2(gcp.parameter()?)?;
        let n1_sq = v1.square_magnitude();
        let d2 = -(v1.dot(&v2)) * (1.0 / n1_sq) * (1.0 / n1_sq);
        v2.multiply(1.0 / n1_sq);
        let n1 = n1_sq.sqrt();
        v2 = v2.added(&v1.multiplied(d2));
        let mut d1 = 1.0 / n1;
        if self.spine[ui - 1].orientation() == Orientation::Reversed {
            d1 = -d1;
        }
        v1.multiply(d1);
        Ok((p, v1, v2))
    }

    pub fn curve_type(&self) -> CurveType {
        self.my_curve.as_ref().unwrap().get_type()
    }

    pub fn line(&self) -> Result<Lin> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("Spine curve unset"))?;
        let mut ll = c.line()?;
        if self.spine[self.indexofcurve - 1].orientation() == Orientation::Reversed {
            ll.reverse();
            ll.set_location(c.d0(c.last_parameter())?);
        } else {
            ll.set_location(c.d0(c.first_parameter())?);
        }
        Ok(ll)
    }

    pub fn circle(&self) -> Result<Circ> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("Spine curve unset"))?;
        let circ = c.circle()?;
        let ac = circ.position();
        let (dc, zz) = if self.spine[self.indexofcurve - 1].orientation() == Orientation::Reversed {
            let pt = c.d0(c.last_parameter())?;
            (
                Dir::from_vec(Vec3::from_points(ac.location(), &pt))?,
                ac.direction().reversed(),
            )
        } else {
            let pt = c.d0(c.first_parameter())?;
            (
                Dir::from_vec(Vec3::from_points(ac.location(), &pt))?,
                *ac.direction(),
            )
        };
        let a = occt_gp::Ax2::new(*ac.location(), zz, dc)?;
        Ok(Circ::new(a, circ.radius())?)
    }

    pub fn set_error_status(&mut self, state: ErrorStatus) {
        self.errorstate = state;
    }

    pub fn error_status(&self) -> ErrorStatus {
        self.errorstate
    }
}

/// Port of `ChFiDS_FilSpine`.
#[derive(Clone, Default)]
pub struct ChFiDSFilSpine {
    pub spine: ChFiDSSpine,
    parandrad: Vec<XY>,
    laws: Vec<LawComposite>,
}

impl ChFiDSFilSpine {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_tol(tol: f64) -> Self {
        Self {
            spine: ChFiDSSpine::with_tol(tol),
            parandrad: Vec::new(),
            laws: Vec::new(),
        }
    }

    pub fn reset(&mut self, all_data: bool) {
        self.spine.reset(all_data);
        self.laws.clear();
        if all_data {
            self.parandrad.clear();
        } else if !self.parandrad.is_empty() {
            let spinedeb = self.spine.first_parameter();
            let spinefin = self.spine.last_parameter();
            let mut first = self.parandrad[0];
            let mut last = *self.parandrad.last().unwrap();
            if (spinedeb - first.x()).abs() > occt_gp::gp::resolution() {
                first.set_x(spinedeb);
                self.parandrad.insert(0, first);
            }
            if (spinefin - last.x()).abs() > occt_gp::gp::resolution() {
                last.set_x(spinefin);
                self.parandrad.push(last);
            }
            if self.spine.is_periodic() {
                let r0 = self.parandrad[0].y();
                self.parandrad.last_mut().unwrap().set_y(r0);
            }
        }
    }

    pub fn set_radius_const(&mut self, radius: f64) {
        self.parandrad.clear();
        let fp = self.spine.first_parameter();
        let lp = self.spine.last_parameter();
        self.set_radius_xy(XY::new(fp, radius), 0);
        self.set_radius_xy(XY::new(lp, radius), 0);
    }

    pub fn set_radius_on_edge(&mut self, radius: f64, e: &Edge) {
        self.spine.splitdone = false;
        let ie = self.spine.index_of_edge(e);
        self.set_radius_xy(XY::new(0.0, radius), ie);
        self.set_radius_xy(XY::new(1.0, radius), ie);
    }

    pub fn unset_radius_on_edge(&mut self, e: &Edge) {
        self.spine.splitdone = false;
        let ie = self.spine.index_of_edge(e);
        let uf = self.spine.first_parameter_of(ie);
        let ul = self.spine.last_parameter_of(ie);
        let mut ifirst = None;
        let mut ilast = None;
        for (i, pr) in self.parandrad.iter().enumerate() {
            if (pr.x() - uf).abs() <= occt_gp::gp::resolution() {
                ifirst = Some(i);
            }
            if (pr.x() - ul).abs() <= occt_gp::gp::resolution() {
                ilast = Some(i);
            }
        }
        if let (Some(a), Some(b)) = (ifirst, ilast) {
            if a <= b {
                self.parandrad.drain(a..=b);
            }
        }
    }

    pub fn set_radius_on_vertex(&mut self, radius: f64, v: &Vertex) {
        let npar = self.spine.absc_vertex(v);
        self.set_radius_xy(XY::new(npar, radius), 0);
    }

    pub fn unset_radius_on_vertex(&mut self, v: &Vertex) {
        let npar = self.spine.absc_vertex(v);
        if let Some(pos) = self.parandrad.iter().position(|pr| pr.x() == npar) {
            self.parandrad.remove(pos);
        }
    }

    pub fn set_radius_xy(&mut self, u_and_r: XY, i_in_c: usize) {
        let w = if i_in_c == 0 {
            u_and_r.x()
        } else {
            let uf = self.spine.first_parameter_of(i_in_c);
            let ul = self.spine.last_parameter_of(i_in_c);
            uf + u_and_r.x() * (ul - uf)
        };
        let pr = XY::new(w, u_and_r.y());
        let mut updated = false;
        for item in &mut self.parandrad {
            if item.x() == w {
                item.set_y(u_and_r.y());
                if !self.spine.splitdone {
                    return;
                }
                updated = true;
                break;
            } else if item.x() > w {
                updated = true;
                break;
            }
        }
        if !updated || self.parandrad.iter().all(|it| it.x() != w) {
            if let Some(pos) = self.parandrad.iter().position(|it| it.x() > w) {
                self.parandrad.insert(pos, pr);
            } else {
                self.parandrad.push(pr);
            }
        }
    }

    pub fn is_constant(&self) -> bool {
        if self.parandrad.is_empty() {
            return false;
        }
        let r0 = self.parandrad[0].y();
        self.parandrad
            .iter()
            .skip(1)
            .all(|pr| (r0 - pr.y()).abs() <= occt_gp::precision::confusion())
    }

    pub fn is_constant_on_edge(&self, ie: usize) -> bool {
        let uf = self.spine.first_parameter_of(ie);
        let ul = self.spine.last_parameter_of(ie);
        let mut start_rad = 0.0;
        let mut start_idx = 0;
        for i in 0..self.parandrad.len().saturating_sub(1) {
            let par = self.parandrad[i].x();
            let rad = self.parandrad[i].y();
            let nextpar = self.parandrad[i + 1].x();
            if (uf - par).abs() <= occt_gp::gp::resolution()
                || (par < uf && uf < nextpar && nextpar - uf > occt_gp::gp::resolution())
            {
                start_rad = rad;
                start_idx = i;
                break;
            }
        }
        for pr in self.parandrad.iter().skip(start_idx + 1) {
            if (pr.y() - start_rad).abs() > occt_gp::precision::confusion() {
                return false;
            }
            if (ul - pr.x()).abs() <= occt_gp::gp::resolution() || pr.x() > ul {
                return true;
            }
        }
        true
    }

    pub fn radius(&self) -> Result<f64> {
        if !self.is_constant() {
            return Err(Error::DomainError("Spine is not constant"));
        }
        Ok(self.parandrad[0].y())
    }

    pub fn radius_on_index(&self, ie: usize) -> Result<f64> {
        let uf = self.spine.first_parameter_of(ie);
        let ul = self.spine.last_parameter_of(ie);
        let mut start_rad = 0.0;
        let mut start_idx = 0;
        for i in 0..self.parandrad.len().saturating_sub(1) {
            let par = self.parandrad[i].x();
            let rad = self.parandrad[i].y();
            let nextpar = self.parandrad[i + 1].x();
            if (uf - par).abs() <= occt_gp::gp::resolution()
                || (par < uf && uf < nextpar && nextpar - uf > occt_gp::gp::resolution())
            {
                start_rad = rad;
                start_idx = i;
                break;
            }
        }
        for pr in self.parandrad.iter().skip(start_idx + 1) {
            if (pr.y() - start_rad).abs() > occt_gp::precision::confusion() {
                return Err(Error::DomainError("Edge is not constant"));
            }
            if (ul - pr.x()).abs() <= occt_gp::gp::resolution() || pr.x() > ul {
                return Ok(start_rad);
            }
        }
        Ok(start_rad)
    }

    pub fn radius_on_edge(&self, e: &Edge) -> Result<f64> {
        self.radius_on_index(self.spine.index_of_edge(e))
    }

    /// Build a piecewise `LawComposite` from `parandrad` over `[els.first_parameter(), els.last_parameter()]`.
    pub fn compute_law(&self, els: &ChFiDSElSpine) -> Result<LawComposite> {
        let mut comp = LawComposite::with_bounds(
            els.first_parameter(),
            els.last_parameter(),
            occt_gp::precision::confusion(),
        );
        if self.parandrad.is_empty() {
            return Ok(comp);
        }
        let udeb = els.first_parameter();
        let ufin = els.last_parameter();
        let mut funcs: Vec<LawFunc> = Vec::new();
        for w in self.parandrad.windows(2) {
            let (p0, r0) = (w[0].x(), w[0].y());
            let (p1, r1) = (w[1].x(), w[1].y());
            if p1 <= udeb || p0 >= ufin {
                continue;
            }
            let a = p0.max(udeb);
            let b = p1.min(ufin);
            if (r0 - r1).abs() <= occt_gp::precision::confusion() {
                funcs.push(LawFunc::from_constant(LawConstant::with_values(r0, a, b)));
            } else {
                funcs.push(LawFunc::from_bspfunc(LawS::build(a, r0, b, r1)?));
            }
        }
        for f in funcs {
            comp.laws_mut().push(f);
        }
        Ok(comp)
    }

    pub fn max_rad_from_seq_and_laws(&self) -> f64 {
        let mut max_r = 0.0_f64;
        for pr in &self.parandrad {
            max_r = max_r.max(pr.y());
        }
        max_r
    }

    pub fn append_el_spine(&mut self, els: Arc<ChFiDSElSpine>) -> Result<()> {
        let law = self.compute_law(&els)?;
        self.spine.append_el_spine(els);
        self.laws.push(law);
        Ok(())
    }

    pub fn laws(&self) -> &[LawComposite] {
        &self.laws
    }

    pub fn current_elementary_spine(&mut self, index: usize) -> Result<&BRepAdaptorCurve> {
        self.spine.current_elementary_spine(index)
    }

    pub fn line(&self) -> Result<Lin> {
        self.spine.line()
    }

    pub fn circle(&self) -> Result<Circ> {
        self.spine.circle()
    }
}

/// Port of `ChFiDS_ChamfSpine`.
#[derive(Clone)]
pub struct ChFiDSChamfSpine {
    pub spine: ChFiDSSpine,
    d1: f64,
    d2: f64,
    angle: f64,
    m_chamf: ChamfMethod,
}

impl Default for ChFiDSChamfSpine {
    fn default() -> Self {
        Self::new()
    }
}

impl ChFiDSChamfSpine {
    pub fn new() -> Self {
        let mut spine = ChFiDSSpine::new();
        spine.my_mode = ChamfMode::ClassicChamfer;
        Self {
            spine,
            d1: 0.0,
            d2: 0.0,
            angle: 0.0,
            m_chamf: ChamfMethod::Sym,
        }
    }

    pub fn with_tol(tol: f64) -> Self {
        let mut spine = ChFiDSSpine::with_tol(tol);
        spine.my_mode = ChamfMode::ClassicChamfer;
        Self {
            spine,
            d1: 0.0,
            d2: 0.0,
            angle: 0.0,
            m_chamf: ChamfMethod::Sym,
        }
    }

    pub fn get_dist(&self) -> Result<f64> {
        if self.m_chamf != ChamfMethod::Sym {
            return Err(Error::DomainError("Chamfer is not symmetric"));
        }
        Ok(self.d1)
    }

    pub fn set_dist(&mut self, dis: f64) {
        self.m_chamf = ChamfMethod::Sym;
        self.d1 = dis;
    }

    pub fn dists(&self) -> Result<(f64, f64)> {
        if self.m_chamf != ChamfMethod::TwoDist {
            return Err(Error::DomainError("Chamfer is not a Two Dists Chamfer"));
        }
        Ok((self.d1, self.d2))
    }

    pub fn set_dists(&mut self, dis1: f64, dis2: f64) {
        self.m_chamf = ChamfMethod::TwoDist;
        self.d1 = dis1;
        self.d2 = dis2;
    }

    pub fn get_dist_angle(&self) -> Result<(f64, f64)> {
        if self.m_chamf != ChamfMethod::DistAngle {
            return Err(Error::DomainError("Chamfer is not a Two Dists Chamfer"));
        }
        Ok((self.d1, self.angle))
    }

    pub fn set_dist_angle(&mut self, dis: f64, angle: f64) {
        self.m_chamf = ChamfMethod::DistAngle;
        self.d1 = dis;
        self.angle = angle;
    }

    pub fn set_mode(&mut self, mode: ChamfMode) {
        self.spine.my_mode = mode;
    }

    pub fn is_chamfer(&self) -> ChamfMethod {
        self.m_chamf
    }

    pub fn mode(&self) -> ChamfMode {
        self.spine.my_mode
    }

    pub fn current_elementary_spine(&mut self, index: usize) -> Result<&BRepAdaptorCurve> {
        self.spine.current_elementary_spine(index)
    }

    pub fn line(&self) -> Result<Lin> {
        self.spine.line()
    }

    pub fn circle(&self) -> Result<Circ> {
        self.spine.circle()
    }
}
