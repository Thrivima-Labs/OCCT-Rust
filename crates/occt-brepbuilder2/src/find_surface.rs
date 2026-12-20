//! BRepLib_FindSurface (TKTopAlgo/BRepLib/BRepLib_FindSurface.cxx), BRepLib_MakeFace(W, OnlyPlane)
//! (BRepLib_MakeFace.cxx) and BRepBuilderAPI_FindPlane (BRepBuilderAPI_FindPlane.cxx).

use crate::error::{Error, Result};
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor, WireExplorer};
use occt_brepbuilder::{FaceError, MakeFace};
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, GeomAdaptorSurface, GeomCurve, HSurface, Plane, Surface};
use occt_gp::{gp, precision as prec, Dir, Pnt, Vec3, XYZ};
use occt_math::linalg::Jacobi;
use occt_math::poly::epsilon;
use occt_math::{Matrix, Vector};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::State;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Wire};
use std::sync::Arc;

/// Controle: the largest distance of the points to the plane.
fn controle(points: &[Pnt], plane: &Plane) -> f64 {
    let (a, b, c, d) = plane.coefficients();
    let mut dmax: f64 = 0.;
    for p in points {
        let xyz = p.xyz();
        let dist = (a * xyz.x() + b * xyz.y() + c * xyz.z() + d).abs();
        if dist > dmax {
            dmax = dist;
        }
    }
    dmax
}

/// Is2DConnected: the end of edge 1 and the start of edge 2 meet in UV within the vertex tolerance.
fn is_2d_connected(e1: &Edge, e2: &Edge, s: &HSurface, l: &Location) -> Result<bool> {
    let (c, f, la, _) = bt::curve_on_surface_sl(e1, Some(s), l);
    let c = c.ok_or(Error::NullObject("Is2DConnected"))?;
    let p1 = c.value(if e1.orientation() == Orientation::Forward { la } else { f })?;
    let (c, f, la, _) = bt::curve_on_surface_sl(e2, Some(s), l);
    let c = c.ok_or(Error::NullObject("Is2DConnected"))?;
    let p2 = c.value(if e2.orientation() == Orientation::Forward { f } else { la })?;
    let a = GeomAdaptorSurface::new(s)?;
    let v = top_exp::first_vertex(e2, true);
    let tol3d = bt::tolerance_vertex(&v);
    let tol2d = a.u_resolution(tol3d) + a.v_resolution(tol3d);
    let dist2 = p1.square_distance(&p2);
    Ok(dist2 < tol2d * tol2d)
}

fn is_2d_closed_inner(s: &Shape, surf: &HSurface, l: &Location) -> Result<bool> {
    let ex = Explorer::find(s, ShapeEnum::Wire);
    if !ex.more() {
        return Ok(false);
    }
    let w = Wire::from_shape_unchecked(ex.current().clone());
    let tmp = MakeFace::surface(surf, prec::p_confusion())?;
    let tmp = tmp.face_result()?.clone();
    let mut we = WireExplorer::with_face(&w, &tmp)?;
    if !we.more() {
        return Ok(false);
    }
    let first = we.current().clone();
    let mut last = first.clone();
    let mut prev = first.clone();
    we.next()?;
    while we.more() {
        last = we.current().clone();
        if !is_2d_connected(&prev, &last, surf, l)? {
            return Ok(false);
        }
        prev = last.clone();
        we.next()?;
    }
    let v1 = top_exp::first_vertex(&first, true);
    let v2 = top_exp::last_vertex(&last, true);
    Ok(v1.as_shape().is_same(v2.as_shape()) && is_2d_connected(&last, &first, surf, l)?)
}

fn is_gap(e: &Error) -> bool {
    let s = format!("{e:?}");
    s.contains("NotImplemented") || s.contains("not ported")
}

/// Is2DClosed (an exception inside means false).
fn is_2d_closed(s: &Shape, surf: &HSurface, l: &Location) -> Result<bool> {
    match is_2d_closed_inner(s, surf, l) {
        Ok(b) => Ok(b),
        Err(e) if is_gap(&e) => Err(e),
        Err(_) => Ok(false),
    }
}

fn fill_params(knots: &[f64], degree: i32, par_min: f64, par_max: f64, params: &mut Vec<f64>) {
    let mut prev = par_min;
    params.push(prev);
    let nbp = degree.max(1);
    let mut i = 1;
    while i < knots.len() && knots[i - 1] < par_max - prec::p_confusion() {
        if knots[i] < par_min + prec::p_confusion() {
            i += 1;
            continue;
        }
        let step = (knots[i] - knots[i - 1]) / nbp as f64;
        for k in 1..=nbp {
            let par = knots[i - 1] + k as f64 * step;
            if par > par_max - prec::p_confusion() {
                break;
            }
            if par > prev + prec::p_confusion() {
                params.push(par);
                prev = par;
            }
        }
        i += 1;
    }
    params.push(par_max);
}

fn fill_points(c: &BRepAdaptorCurve, params: &[f64], points: &mut Vec<Pnt>, weights: &mut Vec<f64>) -> Result<()> {
    let ca = CurveAdaptor::BRep(Box::new(c.clone()));
    let mut dprev = 0.;
    let mut pprev = ca.value(params[0])?;
    let mut pnext = Pnt::new(0., 0., 0.);
    for ip in 1..=params.len() {
        let dnext = if ip < params.len() {
            pnext = ca.value(params[ip])?;
            pprev.distance(&pnext)
        } else {
            0.0
        };
        points.push(pprev);
        weights.push(dprev + dnext);
        dprev = dnext;
        pprev = pnext;
    }
    Ok(())
}

/// BRepLib_FindSurface: an existing surface shared by every edge (through their pcurves), else the plane of
/// least weighted squared deviation through points sampled on the edges, accepted when the deviation reached is
/// within the tolerance (5 times it when Tol < 0).
#[derive(Clone, Debug)]
pub struct FindSurface {
    surface: Option<HSurface>,
    tolerance: f64,
    tol_reached: f64,
    existed: bool,
    location: Location,
}

impl FindSurface {
    pub fn new(s: &Shape, tol: f64, only_plane: bool, only_closed: bool) -> Result<FindSurface> {
        let mut fs = FindSurface { surface: None, tolerance: tol, tol_reached: 0., existed: false, location: Location::default() };
        fs.init(s, tol, only_plane, only_closed)?;
        Ok(fs)
    }
    pub fn found(&self) -> bool {
        self.surface.is_some()
    }
    pub fn surface(&self) -> Option<&HSurface> {
        self.surface.as_ref()
    }
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
    pub fn tolerance_reached(&self) -> f64 {
        self.tol_reached
    }
    pub fn existed(&self) -> bool {
        self.existed
    }
    pub fn location(&self) -> &Location {
        &self.location
    }

    fn init(&mut self, s: &Shape, tol: f64, only_plane: bool, only_closed: bool) -> Result<()> {
        let mut ex = Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            let t = bt::tolerance_edge(&Edge::from_shape_unchecked(ex.current().clone()));
            if t > self.tolerance {
                self.tolerance = t;
            }
            ex.next();
        }
        let ex = Explorer::find(s, ShapeEnum::Edge);
        if !ex.more() {
            return Ok(());
        }
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let mut i = 0;
        loop {
            i += 1;
            let (surf, loc) = match bt::curve_on_surface_index(&e, i) {
                Some((_, Some(s), l, _, _)) => (s, l),
                _ => {
                    self.surface = None;
                    self.location = Location::default();
                    break;
                }
            };
            self.location = loc;
            let mut cur: Option<HSurface> = Some(surf);
            let mut ex = Explorer::find(s, ShapeEnum::Edge);
            while ex.more() {
                if !e.as_shape().is_same(ex.current()) {
                    let oe = Edge::from_shape_unchecked(ex.current().clone());
                    let mut j = 0;
                    let mut ss: Option<HSurface>;
                    loop {
                        j += 1;
                        match bt::curve_on_surface_index(&oe, j) {
                            Some((_, Some(s2), l2, _, _)) => {
                                ss = Some(s2.clone());
                                if Arc::ptr_eq(&s2, cur.as_ref().expect("surface")) && l2.is_equal(&self.location) {
                                    break;
                                }
                                ss = None;
                            }
                            _ => {
                                ss = None;
                                break;
                            }
                        }
                        let _ = &ss;
                    }
                    if ss.is_none() {
                        cur = None;
                        break;
                    }
                }
                ex.next();
            }
            if only_plane {
                if let Some(c) = cur.take() {
                    let b = match c.as_ref() {
                        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
                        _ => c,
                    };
                    cur = if matches!(b.as_ref(), Surface::Plane(_)) { Some(b) } else { None };
                }
            }
            if let Some(c) = &cur {
                if !only_closed || is_2d_closed(s, c, &self.location)? {
                    self.surface = cur;
                    break;
                }
            }
        }
        if self.surface.is_some() {
            self.existed = true;
            return Ok(());
        }
        // No existing surface: the plane of least weighted squared deviation.
        let mut points: Vec<Pnt> = Vec::new();
        let mut weights: Vec<f64> = Vec::new();
        let mut ex = Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            let c = BRepAdaptorCurve::new(&Edge::from_shape_unchecked(ex.current().clone()))?;
            ex.next();
            let ca = CurveAdaptor::BRep(Box::new(c.clone()));
            let uf = ca.first_parameter();
            let ul = ca.last_parameter();
            if (uf - ul).abs() < f64::MIN_POSITIVE {
                continue;
            }
            let mut nbp = 0;
            let mut params = Vec::new();
            match ca.get_type() {
                CurveType::BezierCurve => {
                    let gc = ca.bezier()?;
                    fill_params(&[gc.first_parameter(), gc.last_parameter()], gc.degree(), uf, ul, &mut params);
                }
                CurveType::BSplineCurve => {
                    let gc = ca.bspline()?;
                    fill_params(gc.knots(), gc.degree(), uf, ul, &mut params);
                }
                CurveType::Line => {
                    params.push(uf);
                    params.push(ul);
                }
                t => {
                    if matches!(t, CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola) {
                        nbp = 4;
                    }
                    if nbp == 0 {
                        nbp = 15 + ca.nb_intervals(occt_geom::Shape::C3)?;
                    }
                    fill_params(&[uf, ul], nbp - 1, uf, ul, &mut params);
                }
            }
            fill_points(&c, &params, &mut points, &mut weights)?;
        }
        if points.len() < 3 {
            return Ok(());
        }
        self.location = Location::default();
        let mut mat = Matrix::new(1, 3, 1, 3);
        mat.init(0.);
        let mut vec = Vector::new(1, 3);
        vec.init(0.);
        let mut max_w = 0.;
        let mut bary = XYZ::new(0., 0., 0.);
        let mut sum_w = 0.;
        for (p, &w) in points.iter().zip(&weights) {
            bary += p.xyz() * w;
            sum_w += w;
            if w > max_w {
                max_w = w;
            }
        }
        bary.divide(sum_w);
        for (p, &w0) in points.iter().zip(&weights) {
            let p = p.xyz() - bary;
            let w = w0 / max_w;
            mat[(1, 1)] += w * p.x() * p.x();
            mat[(1, 2)] += w * p.x() * p.y();
            mat[(1, 3)] += w * p.x() * p.z();
            mat[(2, 2)] += w * p.y() * p.y();
            mat[(2, 3)] += w * p.y() * p.z();
            mat[(3, 3)] += w * p.z() * p.z();
        }
        mat[(2, 1)] = mat[(1, 2)];
        mat[(3, 1)] = mat[(1, 3)];
        mat[(3, 2)] = mat[(2, 3)];
        let eig = Jacobi::new(&mat)?;
        let mut solved = eig.is_done();
        let mut isol = 0;
        if solved {
            let vals = eig.values()?.clone();
            let mut emin = prec::REAL_LAST;
            let mut emax = -emin;
            for i in 1..=3 {
                let e = vals[i].abs();
                if emin > e {
                    emin = e;
                    isol = i;
                }
                if emax < e {
                    emax = e;
                }
            }
            if isol == 0 {
                solved = false;
            } else {
                let eps = epsilon(emax);
                if emin <= eps {
                    vec = eig.vector(isol)?;
                } else {
                    let mut ind = [0, 0];
                    for i in 1..=3 {
                        if i == isol {
                            continue;
                        }
                        if ind[0] == 0 {
                            ind[0] = i;
                            continue;
                        }
                        if ind[1] == 0 {
                            ind[1] = i;
                            continue;
                        }
                    }
                    let v1 = eig.vector(ind[0])?;
                    let v2 = eig.vector(ind[1])?;
                    let a1 = Vec3(XYZ::new(v1[1], v1[2], v1[3]));
                    let a2 = Vec3(XYZ::new(v2[1], v2[2], v2[3]));
                    let n = a1.crossed(&a2);
                    vec[1] = n.x();
                    vec[2] = n.y();
                    vec[3] = n.z();
                }
                if vec.norm2() < gp::resolution() {
                    solved = false;
                }
            }
        }
        if !solved {
            return Ok(());
        }
        let max_v = vec[1].abs().max(vec[2].abs().max(vec[3].abs()));
        let eps = epsilon(max_v);
        for i in 1..=3 {
            if vec[i].abs() <= eps {
                vec[i] = 0.;
            }
        }
        let n = Dir::from_xyz(XYZ::new(vec[1], vec[2], vec[3]))?;
        let plane = Plane::from_pnt_dir(Pnt(bary), n);
        self.tol_reached = controle(&points, &plane);
        const WEAKNESS: f64 = 5.0;
        if self.tol_reached <= self.tolerance || (tol < 0. && self.tol_reached < self.tolerance * WEAKNESS) {
            let mut surf: HSurface = Arc::new(Surface::Plane(plane));
            if s.shape_type() == ShapeEnum::Wire && s.closed() {
                let w = Wire::from_shape_unchecked(s.clone());
                let tmp = MakeFace::surface(&surf, prec::confusion())?.face_result()?.clone();
                Builder.add(tmp.as_shape(), w.as_shape())?;
                let fc = FClass2d::new(&tmp, 0.)?;
                if fc.perform_infinite_point()? == State::In {
                    let pos = plane.position();
                    let norm = pos.direction().reversed();
                    surf = Arc::new(Surface::Plane(Plane::from_pnt_dir(*pos.location(), norm)));
                }
            }
            self.surface = Some(surf);
        }
        Ok(())
    }
}

/// BRepLib_MakeFace(W, OnlyPlane): the face on the surface FindSurface finds through the wire (Tol -1, only
/// closed), with UpdateTolerances, SameParameter(forced) and CheckInside; NotPlanar when none is found.
pub fn make_face_wire(w: &Wire, only_plane: bool) -> Result<(FaceError, Option<Face>)> {
    let fs = FindSurface::new(w.as_shape(), -1., only_plane, true)?;
    let Some(surf) = fs.surface() else { return Ok((FaceError::NotPlanar, None)) };
    let tol = (1.2 * fs.tolerance_reached()).max(fs.tolerance());
    let b = Builder;
    let mut face = b.make_face_loc(Some(surf.clone()), fs.location(), tol);
    let aw: Wire = if only_plane {
        let nw = b.make_wire();
        let mut wf = w.as_shape().clone();
        wf.set_orientation(Orientation::Forward);
        let mut has_degenerated = false;
        for c in TIter::of(&wf) {
            if bt::degenerated(&Edge::from_shape_unchecked(c.clone())) {
                has_degenerated = true;
            } else {
                b.add(nw.as_shape(), &c)?;
            }
        }
        if has_degenerated {
            let mut s = nw.as_shape().clone();
            s.set_orientation(w.orientation());
            s.set_closed(w.as_shape().closed());
            Wire::from_shape_unchecked(s)
        } else {
            w.clone()
        }
    } else {
        w.clone()
    };
    b.add(face.as_shape(), aw.as_shape())?;
    b.natural_restriction(&face, false)?;
    occt_brepbuilder::brep_lib::update_tolerances(face.as_shape(), false)?;
    crate::brep_lib::same_parameter_shape(face.as_shape(), tol, true)?;
    if bt::is_closed(aw.as_shape()) {
        let fc = FClass2d::new(&face, 0.)?;
        if fc.perform_infinite_point()? == State::In {
            let s = face.empty_copied();
            for c in TIter::of(face.as_shape()) {
                b.add(s.as_shape(), &c.reversed())?;
            }
            face = s;
        }
    }
    Ok((FaceError::FaceDone, Some(face)))
}

/// BRepBuilderAPI_FindPlane(S, Tol): the plane of the first conic among the edges' 3D curves, else of three
/// spread points sampled on them, kept when every sampled point lies within the tolerance (the largest of Tol
/// and the edge tolerances) of it.
pub fn find_plane(s: &Shape, tol: f64) -> Result<Option<Plane>> {
    let mut tolerance = tol;
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let t = bt::tolerance_edge(&Edge::from_shape_unchecked(ex.current().clone()));
        if t > tolerance {
            tolerance = t;
        }
        ex.next();
    }
    let tol2 = tolerance * tolerance;
    let mut found = false;
    let mut p: Option<Plane> = None;
    let mut points: Vec<Pnt> = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        let (c3d, loc, first, last) = bt::curve(&e);
        let Some(c3d) = c3d else { continue };
        let c = c3d.transformed(loc.transformation())?;
        let nb: i32 = match &c {
            occt_geom::Curve::Line(_) => 3,
            occt_geom::Curve::Circle(_) | occt_geom::Curve::Ellipse(_) | occt_geom::Curve::Parabola(_) | occt_geom::Curve::Hyperbola(_) => {
                if !found {
                    found = true;
                    let pos = match &c {
                        occt_geom::Curve::Circle(k) => *k.position(),
                        occt_geom::Curve::Ellipse(k) => *k.position(),
                        occt_geom::Curve::Parabola(k) => *k.position(),
                        occt_geom::Curve::Hyperbola(k) => *k.position(),
                        _ => unreachable!(),
                    };
                    p = Some(Plane::new(occt_gp::Ax3::from_ax2(&pos)));
                }
                4
            }
            occt_geom::Curve::Bezier(b) => b.nb_poles(),
            occt_geom::Curve::BSpline(b) => b.nb_poles(),
            _ => 10,
        };
        for i in 1..=nb {
            let u = if i == 1 {
                first
            } else if i == nb {
                last
            } else {
                first + (last - first) / (nb - 1) as f64 * (i - 1) as f64
            };
            points.push(c.value(u)?);
        }
    }
    if !found && points.len() > 2 {
        let mut dis_max = 0.0;
        let p0 = points[0];
        let mut p1 = Pnt::new(0., 0., 0.);
        for q in &points[1..] {
            let d = p0.square_distance(q);
            if d > dis_max {
                dis_max = d;
                p1 = *q;
            }
        }
        if dis_max > tol2 {
            let v1 = Vec3::from_points(&p0, &p1);
            let mut pro_max = 0.0;
            let mut p2 = p0;
            for q in &points[1..] {
                let v3 = v1.crossed(&Vec3::from_points(&p0, q));
                let pro = v3.square_magnitude();
                if pro > pro_max {
                    pro_max = pro;
                    p2 = *q;
                }
            }
            if p0.square_distance(&p2) > tol2 {
                let d1 = Dir::from_vec(v1)?;
                let d2 = Dir::from_vec(Vec3::from_points(&p0, &p2))?;
                if !d1.is_parallel(&d2, prec::angular()) {
                    p = Some(Plane::new(occt_gp::Ax3::new(p0, d1.crossed(&d2)?, d1)?));
                    found = true;
                }
            }
        }
    }
    if found {
        let pln = p.as_ref().expect("plane").pln();
        if points.iter().any(|q| pln.square_distance(q) > tol2) {
            found = false;
        }
    }
    Ok(if found { p } else { None })
}
