//! Port of `IntTools_FClass2d.{hxx,cxx}` (OCCT 8.0.2).

use std::cell::RefCell;

use occt_brepadaptor::{
    BRepAdaptorCurve, BRepAdaptorCurve2d, BRepAdaptorSurface, Curve2dAdaptor, CurveAdaptor,
    WireExplorer,
};
use occt_brepbuilder2::gcpnts::deflection::QuasiUniformDeflection;
use occt_classify::brep_class::{FaceClassifier, FaceExplorer};
use occt_classify::fclass2d::{CSLibClass2d, Class2dResult};
use occt_geom::{CurveType, Geom2dAdaptorCurve, Shape as GeomShape, SurfaceType};
use occt_geomint::geom_int::adjust_periodic;
use occt_gp::{elclib, precision, Dir2d, Lin2d, Pnt, Pnt2d, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Explorer, Face, Orientation, ShapeEnum, State, Wire};

use crate::error::Result;
use crate::helpers::{cmax, cmin};

/// Port of `IntTools_FClass2d`: classifies 2D points against a face's wire boundaries.
pub struct FClass2d {
    tab_class: Vec<CSLibClass2d>,
    tab_orien: Vec<i32>,
    tol_uv: f64,
    face: Option<Face>,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
    my_is_hole: bool,
    /// Made the first time a point needs the exact classifier; boxed, since most faces never
    /// need it and a context keeps one of these per face (it is most of the size).
    my_f_explorer: RefCell<Option<Box<FaceExplorer>>>,
}

impl Default for FClass2d {
    fn default() -> Self {
        Self::empty()
    }
}

impl FClass2d {
    pub fn empty() -> Self {
        Self {
            tab_class: Vec::new(),
            tab_orien: Vec::new(),
            tol_uv: 0.0,
            face: None,
            u1: 0.0,
            v1: 0.0,
            u2: 0.0,
            v2: 0.0,
            u_min: 0.0,
            u_max: 0.0,
            v_min: 0.0,
            v_max: 0.0,
            my_is_hole: true,
            my_f_explorer: RefCell::new(None),
        }
    }

    pub fn new(face: &Face, tol_uv: f64) -> Result<Self> {
        let mut s = Self::empty();
        s.init(face, tol_uv)?;
        Ok(s)
    }

    #[inline]
    pub fn is_hole(&self) -> bool {
        self.my_is_hole
    }

    #[inline]
    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.u_min, self.u_max, self.v_min, self.v_max)
    }

    pub fn init(&mut self, a_face: &Face, tol_uv: f64) -> Result<()> {
        let pr_cf = precision::confusion();
        let pr_cf2 = pr_cf * pr_cf;
        self.my_is_hole = true;
        self.tol_uv = tol_uv;
        self.tab_class.clear();
        self.tab_orien.clear();
        *self.my_f_explorer.borrow_mut() = None;

        let mut face = a_face.clone();
        face.set_orientation(Orientation::Forward);
        self.face = Some(face.clone());

        let surf = BRepAdaptorSurface::new(a_face, false)?.to_surface();
        self.u_min = f64::MAX;
        self.v_min = f64::MAX;
        self.u_max = -f64::MAX;
        self.v_max = -f64::MAX;
        let mut bad_wire = 0i32;

        let mut exp_f = Explorer::find(face.as_shape(), ShapeEnum::Wire);
        while exp_f.more() {
            let w = Wire::from_shape_unchecked(exp_f.current().clone());
            let mut firstpoint = 1usize;
            let mut fleche_u = 0.0_f64;
            let mut fleche_v = 0.0_f64;
            let mut wire_is_not_empty = false;
            let mut ancien_init = false;
            let mut ancien_pnt3d = Pnt::new(0.0, 0.0, 0.0);
            let mut seq_pnt2d: Vec<Pnt2d> = Vec::new();

            let mut nb_edges = 0i32;
            let mut exp_e = Explorer::find(w.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                nb_edges += 1;
                exp_e.next();
            }

            let mut wexp = WireExplorer::with_face(&w, &face)?;
            while wexp.more() {
                nb_edges -= 1;
                let edge = wexp.current().clone();
                let or = edge.orientation();
                if or != Orientation::Forward && or != Orientation::Reversed {
                    wexp.next()?;
                    continue;
                }
                let (c2d_opt, pfbid, plbid, _) = bt::curve_on_surface(&edge, &face);
                if c2d_opt.is_none() {
                    return Ok(());
                }
                let c2d_adapt = BRepAdaptorCurve2d::new(&edge, &face)?;
                let mut degenerated = bt::degenerated(&edge) || bt::is_closed_on_face(&edge, &face);
                let (va, vb) = top_exp::vertices(&edge, false);
                if va.is_null() || vb.is_null() {
                    degenerated = true;
                }
                let mut c3d_opt: Option<CurveAdaptor> = None;
                if !degenerated {
                    let c3d = CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::on_face(&edge, &face)?));
                    let p3da = c3d.value(0.5 * (pfbid + plbid))?;
                    let du = plbid - pfbid;
                    const NBSTEPS: i32 = 10;
                    let prec2 = 0.25 * pr_cf * pr_cf;
                    degenerated = true;
                    for i in 0..=NBSTEPS {
                        let u = pfbid + (i as f64) * du / (NBSTEPS as f64);
                        let p3db = c3d.value(u)?;
                        if p3da.square_distance(&p3db) > prec2 {
                            degenerated = false;
                            break;
                        }
                    }
                    c3d_opt = Some(c3d);
                }

                let mut nbs = nb_samples_2d(c2d_adapt.adaptor());
                if nbs > 2 {
                    nbs *= 4;
                }
                let mut du = (plbid - pfbid) / ((nbs - 1) as f64);
                let (mut u, u_first, u_last) = if or == Orientation::Forward {
                    (pfbid, pfbid, plbid)
                } else {
                    du = -du;
                    (plbid, plbid, pfbid)
                };

                let mut prms = Vec::with_capacity((nbs + 1) as usize);
                if nbs == 2 {
                    let coef = 0.0025;
                    prms.push(u_first);
                    prms.push(u_first + coef * (u_last - u_first));
                    prms.push(u_last);
                } else {
                    prms.push(u_first);
                    for ix in 2..nbs {
                        prms.push(u + ((ix - 1) as f64) * du);
                    }
                    prms.push(u_last);
                }

                let avant = seq_pnt2d.len();
                for ix in firstpoint..=prms.len() {
                    u = prms[ix - 1];
                    let p2d = c2d_adapt.adaptor().value(u)?;
                    if p2d.x() < self.u_min {
                        self.u_min = p2d.x();
                    }
                    if p2d.x() > self.u_max {
                        self.u_max = p2d.x();
                    }
                    if p2d.y() < self.v_min {
                        self.v_min = p2d.y();
                    }
                    if p2d.y() > self.v_max {
                        self.v_max = p2d.y();
                    }
                    let mut dst_x = f64::MAX;
                    let mut p3d = Pnt::default();
                    if !degenerated {
                        if let Some(ref c3d) = c3d_opt {
                            p3d = c3d.value(u)?;
                            if !seq_pnt2d.is_empty() && ancien_init {
                                dst_x = p3d.square_distance(&ancien_pnt3d);
                            }
                        }
                    }
                    let mut is_real = true;
                    if dst_x < pr_cf2 && ix > 1 {
                        if let Some(ref c3d) = c3d_opt {
                            let mid_p3d = c3d.value(0.5 * (u + prms[ix - 2]))?;
                            if p3d.square_distance(&mid_p3d) < pr_cf2 {
                                is_real = false;
                            }
                        }
                    }
                    if is_real {
                        if !degenerated {
                            ancien_pnt3d = p3d;
                            ancien_init = true;
                        }
                        seq_pnt2d.push(p2d);
                    }
                    let ii = seq_pnt2d.len();
                    if ii > avant + 4 {
                        let a = seq_pnt2d[ii - 3];
                        let b = seq_pnt2d[ii - 2];
                        let c = seq_pnt2d[ii - 1];
                        let v = Vec2d::from_points(&a, &c);
                        if let Ok(d) = Dir2d::from_vec(&v) {
                            let lin = Lin2d::new(a, d);
                            let ul = elclib::parameter_lin2d(&lin, &b);
                            let pp = elclib::value_lin2d(ul, &lin);
                            let d_u = (pp.x() - b.x()).abs();
                            let d_v = (pp.y() - b.y()).abs();
                            if d_u > fleche_u {
                                fleche_u = d_u;
                            }
                            if d_v > fleche_v {
                                fleche_v = d_v;
                            }
                        }
                    }
                }
                if bad_wire != 0 {
                    wexp.next()?;
                    continue;
                }
                if firstpoint == 1 {
                    firstpoint = 2;
                }
                wire_is_not_empty = true;
                wexp.next()?;
            }

            if nb_edges != 0 {
                let p_class = [Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, 0.0)];
                self.tab_class.push(CSLibClass2d::new(
                    &p_class, fleche_u, fleche_v, self.u_min, self.v_min, self.u_max, self.v_max,
                ));
                bad_wire = 1;
                self.tab_orien.push(-1);
            } else if wire_is_not_empty {
                if seq_pnt2d.len() > 3 {
                    let (mut area, mut perim) = polygon_properties(&seq_pnt2d);
                    let mut exp_thick = cmax(2.0 * area.abs() / perim, 1.0e-7);
                    let mut defl = cmax(fleche_u, fleche_v);
                    let mut discr_defl = cmin(defl * 0.1, exp_thick * 10.0);
                    let mut is_changed = false;
                    while defl > exp_thick && discr_defl > 1.0e-7 {
                        firstpoint = 1;
                        is_changed = true;
                        seq_pnt2d.clear();
                        fleche_u = 0.0;
                        fleche_v = 0.0;
                        let mut wexp2 = WireExplorer::with_face(&w, &face)?;
                        while wexp2.more() {
                            let edge = wexp2.current().clone();
                            let or = edge.orientation();
                            if or == Orientation::Forward || or == Orientation::Reversed {
                                let (pf, pl) = bt::range_on_face(&edge, &face);
                                if (pl - pf).abs() < 1.0e-9 {
                                    wexp2.next()?;
                                    continue;
                                }
                                let c2d_ad = BRepAdaptorCurve2d::new(&edge, &face)?;
                                let ca2d = Curve2dAdaptor::Geom(c2d_ad.adaptor().clone());
                                let discr = QuasiUniformDeflection::new_all(&ca2d, discr_defl, GeomShape::C1)?;
                                if !discr.is_done() {
                                    break;
                                }
                                let nbp = discr.nb_points()?;
                                let (mut i, i_step, i_end) = if or == Orientation::Reversed {
                                    (nbp, -1, 0)
                                } else {
                                    (1, 1, nbp + 1)
                                };
                                if firstpoint == 2 {
                                    i += i_step;
                                }
                                while i != i_end {
                                    let p = c2d_ad.adaptor().value(discr.parameter(i)?)?;
                                    seq_pnt2d.push(p);
                                    i += i_step;
                                }
                                if nbp > 2 {
                                    let ii = seq_pnt2d.len();
                                    if ii >= 3 {
                                        let a = seq_pnt2d[ii - 3];
                                        let b = seq_pnt2d[ii - 2];
                                        let c = seq_pnt2d[ii - 1];
                                        let v = Vec2d::from_points(&a, &c);
                                        if let Ok(d) = Dir2d::from_vec(&v) {
                                            let lin = Lin2d::new(a, d);
                                            let ul = elclib::parameter_lin2d(&lin, &b);
                                            let pp = elclib::value_lin2d(ul, &lin);
                                            fleche_u = cmax(fleche_u, (pp.x() - b.x()).abs());
                                            fleche_v = cmax(fleche_v, (pp.y() - b.y()).abs());
                                        }
                                    }
                                }
                                firstpoint = 2;
                            }
                            wexp2.next()?;
                        }
                        exp_thick = cmax(2.0 * area.abs() / perim, 1.0e-7);
                        defl = cmax(fleche_u, fleche_v);
                        discr_defl = cmin(discr_defl * 0.1, exp_thick * 10.0);
                    }
                    if is_changed {
                        let (a2, p2) = polygon_properties(&seq_pnt2d);
                        area = a2;
                        perim = p2;
                    }
                    let _ = perim;
                    if fleche_u < tol_uv {
                        fleche_u = tol_uv;
                    }
                    if fleche_v < tol_uv {
                        fleche_v = tol_uv;
                    }
                    self.tab_class.push(CSLibClass2d::new(
                        &seq_pnt2d, fleche_u, fleche_v, self.u_min, self.v_min, self.u_max, self.v_max,
                    ));
                    if area.abs() < precision::square_confusion() {
                        bad_wire = 1;
                        self.tab_orien.push(-1);
                    } else if area > 0.0 {
                        self.my_is_hole = false;
                        self.tab_orien.push(1);
                    } else {
                        self.my_is_hole = true;
                        self.tab_orien.push(0);
                    }
                } else {
                    bad_wire = 1;
                    self.tab_orien.push(-1);
                    self.tab_class.push(CSLibClass2d::new(
                        &[], fleche_u, fleche_v, self.u_min, self.v_min, self.u_max, self.v_max,
                    ));
                }
            }
            exp_f.next();
        }

        if !self.tab_class.is_empty() {
            if bad_wire != 0 {
                self.tab_orien[0] = -1;
            }
            let st = surf.get_type()?;
            if matches!(
                st,
                SurfaceType::Cone
                    | SurfaceType::Cylinder
                    | SurfaceType::Torus
                    | SurfaceType::Sphere
                    | SurfaceType::SurfaceOfRevolution
            ) {
                let mut uuu = std::f64::consts::PI + std::f64::consts::PI - (self.u_max - self.u_min);
                if uuu < 0.0 {
                    uuu = 0.0;
                }
                self.u1 = self.u_min - uuu * 0.5;
                self.u2 = self.u1 + std::f64::consts::PI + std::f64::consts::PI;
            } else {
                self.u1 = 0.0;
                self.u2 = 0.0;
            }
            if st == SurfaceType::Torus {
                let mut uuu = std::f64::consts::PI + std::f64::consts::PI - (self.v_max - self.v_min);
                if uuu < 0.0 {
                    uuu = 0.0;
                }
                self.v1 = self.v_min - uuu * 0.5;
                self.v2 = self.v1 + std::f64::consts::PI + std::f64::consts::PI;
            } else {
                self.v1 = 0.0;
                self.v2 = 0.0;
            }
        }
        Ok(())
    }

    pub fn perform_infinite_point(&self) -> Result<State> {
        if self.u_max == -f64::MAX
            || self.v_max == -f64::MAX
            || self.u_min == f64::MAX
            || self.v_min == f64::MAX
        {
            return Ok(State::In);
        }
        let p = Pnt2d::new(
            self.u_min - (self.u_max - self.u_min),
            self.v_min - (self.v_max - self.v_min),
        );
        self.perform_recadre(&p, false)
    }

    pub fn perform(&self, puv: &Pnt2d) -> Result<State> {
        self.perform_recadre(puv, true)
    }

    pub fn perform_recadre(&self, puv: &Pnt2d, recadre_on_periodic: bool) -> Result<State> {
        let nb = self.tab_class.len();
        if nb == 0 {
            return Ok(State::In);
        }
        let face = self.face.as_ref().unwrap();
        let mut u = puv.x();
        let mut v = puv.y();
        let mut uu = u;
        let mut vv = v;

        let surf = BRepAdaptorSurface::new(face, false)?.to_surface();
        let is_u_per = surf.is_u_periodic()?;
        let is_v_per = surf.is_v_periodic()?;
        let u_period = if is_u_per { surf.u_period()? } else { 0.0 };
        let v_period = if is_v_per { surf.v_period()? } else { 0.0 };

        let mut u_recadre = false;
        let mut v_recadre = false;
        if recadre_on_periodic {
            if is_u_per {
                uu = adjust_periodic(uu, self.u_min, self.u_max, u_period, precision::p_confusion()).1;
            }
            if is_v_per {
                vv = adjust_periodic(vv, self.v_min, self.v_max, v_period, precision::p_confusion()).1;
            }
        }

        loop {
            let mut dedans = 1i32;
            let p = Pnt2d::new(u, v);
            let mut use_classifier = self.tab_orien[0] == -1;
            let mut a_status = State::Unknown;
            if !use_classifier {
                for n in 0..nb {
                    let cur = self.tab_class[n].si_dans(&p);
                    let to = self.tab_orien[n];
                    if cur == Class2dResult::Inside {
                        if to == 0 {
                            dedans = -1;
                            break;
                        }
                    } else if cur == Class2dResult::Outside {
                        if to == 1 {
                            dedans = -1;
                            break;
                        }
                    } else {
                        dedans = 0;
                        break;
                    }
                }
                if dedans == 0 {
                    use_classifier = true;
                } else {
                    a_status = if dedans == 1 { State::In } else { State::Out };
                }
            }
            if use_classifier {
                let u_res = surf.u_resolution(self.tol_uv)?;
                let v_res = surf.v_resolution(self.tol_uv)?;
                let b_u_in = u >= self.u_min && u <= self.u_max;
                let b_v_in = v >= self.v_min && v <= self.v_max;
                let fc_tol = if b_u_in == b_v_in {
                    cmin(u_res, v_res)
                } else if !b_u_in {
                    u_res
                } else {
                    v_res
                };
                let mut fexp_guard = self.my_f_explorer.borrow_mut();
                if fexp_guard.is_none() {
                    *fexp_guard = Some(Box::new(FaceExplorer::new(face)));
                }
                let fexp = fexp_guard.as_mut().unwrap();
                let mut clf = FaceClassifier::new();
                clf.perform_explorer(fexp, &p, fc_tol)?;
                a_status = clf.state();
            }

            if !recadre_on_periodic || (!is_u_per && !is_v_per) {
                return Ok(a_status);
            }
            if a_status == State::In || a_status == State::On {
                return Ok(a_status);
            }
            if !u_recadre {
                u = uu;
                u_recadre = true;
            } else if is_u_per {
                u += u_period;
            }
            if u > self.u_max || !is_u_per {
                if !v_recadre {
                    v = vv;
                    v_recadre = true;
                } else if is_v_per {
                    v += v_period;
                }
                u = uu;
                if v > self.v_max || !is_v_per {
                    return Ok(a_status);
                }
            }
        }
    }

    pub fn test_on_restriction(&self, puv: &Pnt2d, tol: f64) -> Result<State> {
        self.test_on_restriction_recadre(puv, tol, true)
    }

    pub fn test_on_restriction_recadre(
        &self,
        puv: &Pnt2d,
        tol: f64,
        recadre_on_periodic: bool,
    ) -> Result<State> {
        let nb = self.tab_class.len();
        if nb == 0 {
            return Ok(State::In);
        }
        let face = self.face.as_ref().unwrap();
        let mut u = puv.x();
        let mut v = puv.y();
        let mut uu = u;
        let mut vv = v;

        let surf = BRepAdaptorSurface::new(face, false)?.to_surface();
        let is_u_per = surf.is_u_periodic()?;
        let is_v_per = surf.is_v_periodic()?;
        let u_period = if is_u_per { surf.u_period()? } else { 0.0 };
        let v_period = if is_v_per { surf.v_period()? } else { 0.0 };

        let mut u_recadre = false;
        let mut v_recadre = false;
        if recadre_on_periodic {
            if is_u_per {
                uu = adjust_periodic(uu, self.u_min, self.u_max, u_period, precision::p_confusion()).1;
            }
            if is_v_per {
                vv = adjust_periodic(vv, self.v_min, self.v_max, v_period, precision::p_confusion()).1;
            }
        }

        loop {
            let mut dedans = 1i32;
            let p = Pnt2d::new(u, v);
            let a_status = if self.tab_orien[0] != -1 {
                for n in 0..nb {
                    let cur = self.tab_class[n].si_dans_on_mode(&p, tol);
                    let to = self.tab_orien[n];
                    if cur == Class2dResult::Inside {
                        if to == 0 {
                            dedans = -1;
                            break;
                        }
                    } else if cur == Class2dResult::Outside {
                        if to == 1 {
                            dedans = -1;
                            break;
                        }
                    } else {
                        dedans = 0;
                        break;
                    }
                }
                match dedans {
                    0 => State::On,
                    1 => State::In,
                    -1 => State::Out,
                    _ => State::Unknown,
                }
            } else {
                let mut fexp_guard = self.my_f_explorer.borrow_mut();
                if fexp_guard.is_none() {
                    *fexp_guard = Some(Box::new(FaceExplorer::new(face)));
                }
                let fexp = fexp_guard.as_mut().unwrap();
                let mut clf = FaceClassifier::new();
                clf.perform_explorer(fexp, &p, tol)?;
                clf.state()
            };

            if !recadre_on_periodic || (!is_u_per && !is_v_per) {
                return Ok(a_status);
            }
            if a_status == State::In || a_status == State::On {
                return Ok(a_status);
            }
            if !u_recadre {
                u = uu;
                u_recadre = true;
            } else if is_u_per {
                u += u_period;
            }
            if u > self.u_max || !is_u_per {
                if !v_recadre {
                    v = vv;
                    v_recadre = true;
                } else if is_v_per {
                    v += v_period;
                }
                u = uu;
                if v > self.v_max || !is_v_per {
                    return Ok(a_status);
                }
            }
        }
    }
}

/// Port of `Geom2dInt_Geom2dCurveTool::NbSamples`.
fn nb_samples_2d(c: &Geom2dAdaptorCurve) -> i32 {
    match c.get_type() {
        CurveType::Line => 2,
        CurveType::Circle | CurveType::Ellipse => 20,
        CurveType::Hyperbola | CurveType::Parabola => 10,
        CurveType::BezierCurve => {
            if let Some(bz) = c.bezier() {
                3 + bz.nb_poles()
            } else {
                10
            }
        }
        CurveType::BSplineCurve => {
            if let Some(bs) = c.bspline() {
                let n = bs.nb_knots() * bs.degree();
                n.max(4)
            } else {
                20
            }
        }
        _ => 20,
    }
}

/// Port of `Poly::PolygonProperties` (signed area and perimeter of a 2D polygon).
fn polygon_properties(pnts: &[Pnt2d]) -> (f64, f64) {
    let n = pnts.len();
    if n < 3 {
        return (0.0, 0.0);
    }
    let mut area = 0.0;
    let mut perim = 0.0;
    let p0 = pnts[0];
    for i in 1..(n - 1) {
        let a = pnts[i];
        let b = pnts[i + 1];
        let v1x = a.x() - p0.x();
        let v1y = a.y() - p0.y();
        let v2x = b.x() - p0.x();
        let v2y = b.y() - p0.y();
        area += v1x * v2y - v1y * v2x;
    }
    area *= 0.5;
    for i in 0..n {
        let a = pnts[i];
        let b = pnts[(i + 1) % n];
        perim += a.distance(&b);
    }
    (area, perim)
}
