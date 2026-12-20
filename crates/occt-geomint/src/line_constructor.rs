//! Port of GeomInt_LineConstructor.hxx, .lxx, .cxx.

use crate::error::{Error, Result};
use crate::geom_int::{adjust_periodic, ParameterAndOrientation};
use crate::line_tool;
use occt_geom::SurfaceType;
use occt_gp::{elclib, precision, Pln, Pnt, Pnt2d};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::gline::GLine;
use occt_intss::intpatch::line::{IType, Line};
use occt_intss::intpatch::point::Point;
use occt_intss::intpatch::wline::WLType;
use occt_intss::intsurf::quadric::Quadric;
use occt_intss::intsurf::TypeTrans;
use occt_topo::top_abs::{Orientation, State};
use std::collections::HashSet;
use std::f64::consts::PI;

const TWO_PI: f64 = PI + PI;

#[derive(Clone, Debug)]
struct GeomIntVertex {
    vertex: Point,
}

impl GeomIntVertex {
    fn from_point(other: &Point) -> Self {
        let mut vertex = other.clone();
        let new_param = elclib::in_period(other.parameter_on_line(), 0.0, TWO_PI);
        vertex.set_parameter(new_param);
        GeomIntVertex { vertex }
    }
    fn empty() -> Self {
        GeomIntVertex { vertex: Point::new() }
    }
    fn set_parameter(&mut self, p: f64) {
        self.vertex.set_parameter(p);
    }
    fn param(&self) -> f64 {
        self.vertex.parameter_on_line()
    }
}

fn parameters_one(hs: &Surface, ptref: &Pnt) -> Result<(f64, f64)> {
    let mut quad = Quadric::from_plane(&Pln::default());
    match hs.get_type()? {
        SurfaceType::Plane => quad.set_plane(&hs.plane()?),
        SurfaceType::Cylinder => quad.set_cylinder(&hs.cylinder()?),
        SurfaceType::Cone => quad.set_cone(&hs.cone()?),
        SurfaceType::Sphere => quad.set_sphere(&hs.sphere()?),
        SurfaceType::Torus => quad.set_torus(&hs.torus()?),
        _ => return Err(Error::Construction("GeomInt_LineConstructor::Parameters")),
    }
    Ok(quad.parameters(ptref))
}

fn parameters_two(hs1: &Surface, hs2: &Surface, ptref: &Pnt) -> Result<(f64, f64, f64, f64)> {
    let (u1, v1) = parameters_one(hs1, ptref)?;
    let (u2, v2) = parameters_one(hs2, ptref)?;
    Ok((u1, v1, u2, v2))
}

fn gline_point(typl: IType, gline: &GLine, t: f64) -> Result<Pnt> {
    match typl {
        IType::Lin => Ok(elclib::line_value(t, gline.line()?.position())),
        IType::Circle => {
            let c = gline.circle()?;
            Ok(elclib::circle_value(t, c.position(), c.radius()))
        }
        IType::Ellipse => {
            let e = gline.ellipse()?;
            Ok(elclib::ellipse_value(t, e.position(), e.major_radius(), e.minor_radius()))
        }
        IType::Hyperbola => {
            let h = gline.hyperbola()?;
            Ok(elclib::hyperbola_value(t, h.position(), h.major_radius(), h.minor_radius()))
        }
        IType::Parabola => {
            let p = gline.parabola()?;
            Ok(elclib::parabola_value(t, p.position(), p.focal()))
        }
        _ => Err(Error::Construction("GeomInt_LineConstructor::GLinePoint")),
    }
}

fn adjust_periodic_both(hs1: &Surface, hs2: &Surface, u1: &mut f64, v1: &mut f64, u2: &mut f64, v2: &mut f64) -> Result<()> {
    let flags = |s: &Surface| -> Result<(bool, bool)> {
        Ok(match s.get_type()? {
            SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => (true, false),
            SurfaceType::Torus => (true, true),
            _ => (false, false),
        })
    };
    let eps = precision::p_confusion();
    let (u1p, v1p) = flags(hs1)?;
    let (u2p, v2p) = flags(hs2)?;
    if u1p {
        let (_, np, _) = adjust_periodic(*u1, hs1.first_u_parameter(), hs1.last_u_parameter(), TWO_PI, eps);
        *u1 = np;
    }
    if v1p {
        let (_, np, _) = adjust_periodic(*v1, hs1.first_v_parameter(), hs1.last_v_parameter(), TWO_PI, eps);
        *v1 = np;
    }
    if u2p {
        let (_, np, _) = adjust_periodic(*u2, hs2.first_u_parameter(), hs2.last_u_parameter(), TWO_PI, eps);
        *u2 = np;
    }
    if v2p {
        let (_, np, _) = adjust_periodic(*v2, hs2.first_v_parameter(), hs2.last_v_parameter(), TWO_PI, eps);
        *v2 = np;
    }
    Ok(())
}

fn reject_micro_circle(gline: &GLine, typl: IType, tol3d: f64) -> Result<bool> {
    if typl == IType::Circle {
        Ok(gline.circle()?.radius() < tol3d)
    } else if typl == IType::Ellipse {
        Ok(gline.ellipse()?.major_radius() < tol3d)
    } else {
        Ok(false)
    }
}

fn reject_duplicates(vtx: &mut [GeomIntVertex]) {
    let tol_pc = 1000.0 * precision::p_confusion();
    let n = vtx.len();
    if n < 2 {
        return;
    }
    for i in 0..n - 2 {
        let prmi = vtx[i].param();
        if prmi == f64::MAX {
            continue;
        }
        for vj in vtx.iter_mut().take(n - 1).skip(i + 1) {
            let prmj = vj.param();
            if prmj - prmi < tol_pc {
                vj.set_parameter(f64::MAX);
            } else {
                break;
            }
        }
    }
    let max_prm = vtx[n - 1].param();
    let mut i = n - 2;
    while i > 0 {
        let prmi = vtx[i].param();
        if prmi != f64::MAX {
            if max_prm - prmi < tol_pc {
                vtx[i].set_parameter(f64::MAX);
            } else {
                break;
            }
        }
        i -= 1;
    }
}

/// GeomInt_LineConstructor
#[derive(Default)]
pub struct LineConstructor {
    done: bool,
    seqp: Vec<f64>,
}

impl LineConstructor {
    pub fn new() -> Self {
        LineConstructor { done: false, seqp: Vec::new() }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn nb_parts(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("GeomInt_LineConstructor::NbParts"));
        }
        Ok(self.seqp.len() / 2)
    }

    /// Part(I, WFirst, WLast), 1-based `i`.
    pub fn part(&self, i: usize) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomInt_LineConstructor::Part"));
        }
        if i == 0 || 2 * i > self.seqp.len() {
            return Err(Error::OutOfRange("GeomInt_LineConstructor::Part"));
        }
        Ok((self.seqp[2 * i - 2], self.seqp[2 * i - 1]))
    }

    /// Perform(L) using the loaded domains and surfaces.
    pub fn perform(
        &mut self,
        l: &Line,
        dom1: &TopolTool<'_>,
        dom2: &TopolTool<'_>,
        hs1: &Surface,
        hs2: &Surface,
    ) -> Result<()> {
        let tol = precision::p_confusion() * 35.0;
        let typl = l.base().arc_type();

        if typl == IType::Analytic {
            let aline = l.as_aline().ok_or(Error::Construction("GeomInt_LineConstructor::Perform"))?;
            self.seqp.clear();
            let nbvtx = line_tool::nb_vertex(l);
            for i in 1..nbvtx {
                let firstp = line_tool::vertex(l, i).parameter_on_line();
                let lastp = line_tool::vertex(l, i + 1).parameter_on_line();
                if firstp != lastp {
                    let pmid = (firstp + lastp) * 0.5;
                    let pmid_pt = aline.value(pmid)?;
                    let (mut u1, mut v1, mut u2, mut v2) = parameters_two(hs1, hs2, &pmid_pt)?;
                    adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                    let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                    if in1 != State::Out {
                        let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                        if in2 != State::Out {
                            self.seqp.push(firstp);
                            self.seqp.push(lastp);
                        }
                    }
                }
            }
            self.done = true;
            return Ok(());
        } else if typl == IType::Walking {
            let wline = l.as_wline().ok_or(Error::Construction("GeomInt_LineConstructor::Perform"))?;
            self.seqp.clear();
            let nbvtx = line_tool::nb_vertex(l);
            for i in 1..nbvtx {
                let firstp = line_tool::vertex(l, i).parameter_on_line();
                let lastp = line_tool::vertex(l, i + 1).parameter_on_line();
                if firstp != lastp {
                    if lastp != firstp + 1.0 {
                        let pmid = ((firstp + lastp) / 2.0) as i32;
                        let (mut u1, mut v1, mut u2, mut v2) = wline.point(pmid).parameters();
                        adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                        let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                        if in1 != State::Out {
                            let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                            if in2 != State::Out {
                                self.seqp.push(firstp);
                                self.seqp.push(lastp);
                            }
                        }
                    } else if wline.get_creating_way() == WLType::ImpPrm {
                        let (mut u1, mut v1, mut u2, mut v2) = wline.point(firstp as i32).parameters();
                        adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                        let (mut u21, mut v21, mut u22, mut v22) = wline.point(lastp as i32).parameters();
                        adjust_periodic_both(hs1, hs2, &mut u21, &mut v21, &mut u22, &mut v22)?;
                        u1 = 0.5 * (u1 + u21);
                        v1 = 0.5 * (v1 + v21);
                        u2 = 0.5 * (u2 + u22);
                        v2 = 0.5 * (v2 + v22);
                        let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                        if in1 != State::Out {
                            let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                            if in2 != State::Out {
                                self.seqp.push(firstp);
                                self.seqp.push(lastp);
                            }
                        }
                    } else {
                        let (mut u1, mut v1, mut u2, mut v2) = wline.point(firstp as i32).parameters();
                        adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                        let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                        if in1 != State::Out {
                            let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                            if in2 != State::Out {
                                let (mut u1, mut v1, mut u2, mut v2) = wline.point(lastp as i32).parameters();
                                adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                                let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                                if in1 != State::Out {
                                    let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                                    if in2 != State::Out {
                                        self.seqp.push(firstp);
                                        self.seqp.push(lastp);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let nb_parts = self.seqp.len() / 2;
            if nb_parts > 1 {
                let st1 = hs1.get_type()?;
                let st2 = hs2.get_type()?;
                let is_sw = |t: SurfaceType| matches!(t, SurfaceType::SurfaceOfExtrusion | SurfaceType::SurfaceOfRevolution);
                let b_cond = (st1 == SurfaceType::Plane && is_sw(st2)) || (st2 == SurfaceType::Plane && is_sw(st1));
                if b_cond {
                    let mut map: HashSet<i32> = HashSet::new();
                    let mut seq_tmp: Vec<f64> = Vec::new();
                    for &lastp in &self.seqp {
                        let idx = lastp as i32;
                        if map.insert(idx) {
                            seq_tmp.push(lastp);
                        } else {
                            seq_tmp.pop();
                        }
                    }
                    self.seqp.clear();
                    let nb = seq_tmp.len() / 2;
                    for i in 0..nb {
                        self.seqp.push(seq_tmp[2 * i]);
                        self.seqp.push(seq_tmp[2 * i + 1]);
                    }
                }
            }
            self.done = true;
            return Ok(());
        } else if typl != IType::Restriction {
            self.seqp.clear();
            let gline = l.as_gline().ok_or(Error::Construction("GeomInt_LineConstructor::Perform"))?;
            if typl == IType::Circle || typl == IType::Ellipse {
                self.treat_circle(l, gline, typl, tol, dom1, dom2, hs1, hs2)?;
                self.done = true;
                return Ok(());
            }
            let nbvtx = line_tool::nb_vertex(l);
            let mut intrvtested = false;
            for i in 1..nbvtx {
                let firstp = line_tool::vertex(l, i).parameter_on_line();
                let lastp = line_tool::vertex(l, i + 1).parameter_on_line();
                if (firstp - lastp).abs() > precision::p_confusion() {
                    intrvtested = true;
                    let pmid = (firstp + lastp) * 0.5;
                    let pmid_pt = gline_point(typl, gline, pmid)?;
                    let (mut u1, mut v1, mut u2, mut v2) = parameters_two(hs1, hs2, &pmid_pt)?;
                    adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
                    let in1 = dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                    if in1 != State::Out {
                        let in2 = dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                        if in2 != State::Out {
                            self.seqp.push(firstp);
                            self.seqp.push(lastp);
                        }
                    }
                }
            }
            if !intrvtested {
                self.seqp.push(line_tool::first_parameter(l)?);
                self.seqp.push(line_tool::last_parameter(l)?);
            }
            self.done = true;
            return Ok(());
        }

        // Restriction line
        self.done = false;
        self.seqp.clear();
        let nbvtx = line_tool::nb_vertex(l);
        if nbvtx == 0 {
            self.seqp.push(line_tool::first_parameter(l)?);
            self.seqp.push(line_tool::last_parameter(l)?);
            self.done = true;
            return Ok(());
        }

        let mut seqpss: Vec<ParameterAndOrientation> = Vec::new();
        for i in 1..=nbvtx {
            let vtx = line_tool::vertex(l, i);
            let prm = vtx.parameter_on_line();
            let or1 = if vtx.is_on_dom_s1() {
                match vtx.transition_line_arc1()?.transition_type() {
                    TypeTrans::In => Orientation::Forward,
                    TypeTrans::Out => Orientation::Reversed,
                    TypeTrans::Touch | TypeTrans::Undecided => Orientation::Internal,
                }
            } else {
                Orientation::Internal
            };
            let or2 = if vtx.is_on_dom_s2() {
                match vtx.transition_line_arc2()?.transition_type() {
                    TypeTrans::In => Orientation::Forward,
                    TypeTrans::Out => Orientation::Reversed,
                    TypeTrans::Touch | TypeTrans::Undecided => Orientation::Internal,
                }
            } else {
                Orientation::Internal
            };
            let mut inserted = false;
            for j in 0..seqpss.len() {
                if (prm - seqpss[j].parameter()).abs() <= tol {
                    if or1 != Orientation::Internal {
                        if seqpss[j].orientation1() != Orientation::Internal {
                            if or1 != seqpss[j].orientation1() {
                                seqpss[j].set_orientation1(Orientation::Internal);
                            }
                        } else {
                            seqpss[j].set_orientation1(or1);
                        }
                    }
                    if or2 != Orientation::Internal {
                        if seqpss[j].orientation2() != Orientation::Internal {
                            if or2 != seqpss[j].orientation2() {
                                seqpss[j].set_orientation2(Orientation::Internal);
                            }
                        } else {
                            seqpss[j].set_orientation2(or2);
                        }
                    }
                    inserted = true;
                    break;
                }
                if prm < seqpss[j].parameter() - tol {
                    seqpss.insert(j, ParameterAndOrientation::new(prm, or1, or2));
                    inserted = true;
                    break;
                }
            }
            if !inserted {
                seqpss.push(ParameterAndOrientation::new(prm, or1, or2));
            }
        }

        let mut trim = false;
        let mut dans_s1 = false;
        let mut dans_s2 = false;
        let nbvtx = seqpss.len();
        let mut found1 = false;
        for s in &seqpss {
            let or1 = s.orientation1();
            if or1 != Orientation::Internal {
                trim = true;
                dans_s1 = or1 != Orientation::Forward;
                found1 = true;
                break;
            }
        }
        if !found1 {
            for i in 1..=line_tool::nb_vertex(l) {
                let v = line_tool::vertex(l, i);
                if !v.is_on_dom_s1() {
                    let (u, vv) = v.parameters_on_s1();
                    if dom1.classify(&Pnt2d::new(u, vv), tol, false) == State::Out {
                        self.done = true;
                        return Ok(());
                    }
                    break;
                }
            }
            dans_s1 = true;
        }
        let mut found2 = false;
        for s in &seqpss {
            let or2 = s.orientation2();
            if or2 != Orientation::Internal {
                trim = true;
                dans_s2 = or2 != Orientation::Forward;
                found2 = true;
                break;
            }
        }
        if !found2 {
            for i in 1..=line_tool::nb_vertex(l) {
                let v = line_tool::vertex(l, i);
                if !v.is_on_dom_s2() {
                    let (u, vv) = v.parameters_on_s2();
                    if dom2.classify(&Pnt2d::new(u, vv), tol, false) == State::Out {
                        self.done = true;
                        return Ok(());
                    }
                    break;
                }
            }
            dans_s2 = true;
        }

        let thefirst = line_tool::first_parameter(l)?;
        let thelast = line_tool::last_parameter(l)?;
        if !trim {
            self.seqp.push(thefirst);
            self.seqp.push(thelast);
            self.done = true;
            return Ok(());
        }

        let mut firstp = thefirst;
        for s in seqpss.iter().take(nbvtx) {
            let or1 = s.orientation1();
            let or2 = s.orientation2();
            if dans_s1 && dans_s2 {
                if or1 == Orientation::Reversed {
                    dans_s1 = false;
                }
                if or2 == Orientation::Reversed {
                    dans_s2 = false;
                }
                if !dans_s1 || !dans_s2 {
                    let lastp = s.parameter();
                    let stofirst = if firstp > thefirst { firstp } else { thefirst };
                    let stolast = if lastp < thelast { lastp } else { thelast };
                    if stolast > stofirst {
                        self.seqp.push(stofirst);
                        self.seqp.push(stolast);
                    }
                    if lastp > thelast {
                        break;
                    }
                }
            } else {
                if dans_s1 {
                    if or1 == Orientation::Reversed {
                        dans_s1 = false;
                    }
                } else if or1 == Orientation::Forward {
                    dans_s1 = true;
                }
                if dans_s2 {
                    if or2 == Orientation::Reversed {
                        dans_s2 = false;
                    }
                } else if or2 == Orientation::Forward {
                    dans_s2 = true;
                }
                if dans_s1 && dans_s2 {
                    firstp = s.parameter();
                }
            }
        }
        if dans_s1 && dans_s2 {
            let lastp = thelast;
            let fp = if firstp > thefirst { firstp } else { thefirst };
            if lastp > fp {
                self.seqp.push(fp);
                self.seqp.push(lastp);
            }
        }
        self.done = true;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn treat_circle(
        &mut self,
        _l: &Line,
        gline: &GLine,
        typl: IType,
        tol: f64,
        dom1: &TopolTool<'_>,
        dom2: &TopolTool<'_>,
        hs1: &Surface,
        hs2: &Surface,
    ) -> Result<()> {
        if reject_micro_circle(gline, typl, tol)? {
            return Ok(());
        }
        let nb_vtx = gline.nb_vertex() as usize;
        let mut vtx_arr: Vec<GeomIntVertex> = Vec::with_capacity(nb_vtx + 1);
        for i in 1..=nb_vtx as i32 {
            vtx_arr.push(GeomIntVertex::from_point(gline.vertex(i)));
        }
        vtx_arr.sort_by(|a, b| a.param().partial_cmp(&b.param()).unwrap_or(std::cmp::Ordering::Equal));
        let min_prm = if vtx_arr.is_empty() { 0.0 } else { vtx_arr[0].param() } + TWO_PI;
        let mut last_vtx = GeomIntVertex::empty();
        last_vtx.set_parameter(min_prm);
        vtx_arr.push(last_vtx);

        reject_duplicates(&mut vtx_arr);
        vtx_arr.sort_by(|a, b| a.param().partial_cmp(&b.param()).unwrap_or(std::cmp::Ordering::Equal));

        for i in 0..vtx_arr.len() - 1 {
            let t1 = vtx_arr[i].param();
            let t2 = vtx_arr[i + 1].param();
            if t2 == f64::MAX {
                break;
            }
            let tmid = (t1 + t2) * 0.5;
            let pmid = gline_point(typl, gline, tmid)?;
            let (mut u1, mut v1, mut u2, mut v2) = parameters_two(hs1, hs2, &pmid)?;
            adjust_periodic_both(hs1, hs2, &mut u1, &mut v1, &mut u2, &mut v2)?;
            if dom1.classify(&Pnt2d::new(u1, v1), tol, false) != State::Out
                && dom2.classify(&Pnt2d::new(u2, v2), tol, false) != State::Out
            {
                self.seqp.push(t1);
                self.seqp.push(t2);
            }
        }
        Ok(())
    }
}
