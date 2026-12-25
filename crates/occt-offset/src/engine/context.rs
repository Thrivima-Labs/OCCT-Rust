//! The parts of `BRepOffset_Tool` (OCCT 8.0.2) that extend the offset faces to the caps
//! (`MakeThickSolid`'s closing faces) before they are cut against them: `ExtentFace` with its
//! static helpers (`BuildNeighbour`, `SelectEdge`, `ExtentEdge`, `ProjectVertexOnEdge`,
//! `TryParameter`), `TryProject` (with `IsOnSurface`) and the 2D intersection `Inter2d`.
//!
//! Not ported (refused with `NotImplemented`): the extension of a free-form edge to the border of
//! its face (`ExtentEdge` past `GeomLib::ExtendCurveToPoint`).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;

use occt_bop::ShapeKey;
use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepbuilder2::brep_lib::curves::build_curve3d;
use occt_geom::adaptor2d::Geom2dAdaptorCurve;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, GeomCurve, GeomSurface, Surface};
use occt_gp::{elslib, precision, Pnt, Pnt2d};
use occt_int2d::ginter::GInter;
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

use super::extent::{en_large_face, map_vertex_edges};
use super::inter3d::explore;
use super::tool::{self, reverse_ori, Side};
use crate::error::{Error, Result};

/// `NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>`: keyed by `IsSame`,
/// `Bind` replacing the value of a bound key; iterated in the order the keys were first bound.
#[derive(Default, Clone)]
pub struct ShapeMap {
    keys: Vec<Shape>,
    map: HashMap<ShapeKey, Shape>,
}

impl ShapeMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Bind`.
    pub fn bind(&mut self, k: &Shape, v: Shape) {
        let key = ShapeKey(k.clone());
        if !self.map.contains_key(&key) {
            self.keys.push(k.clone());
        }
        self.map.insert(key, v);
    }

    /// `UnBind`.
    pub fn unbind(&mut self, k: &Shape) {
        if self.map.remove(&ShapeKey(k.clone())).is_some() {
            self.keys.retain(|x| !x.is_same(k));
        }
    }

    /// `IsBound`.
    pub fn is_bound(&self, k: &Shape) -> bool {
        self.map.contains_key(&ShapeKey(k.clone()))
    }

    /// `Find` / `Seek`.
    pub fn get(&self, k: &Shape) -> Option<&Shape> {
        self.map.get(&ShapeKey(k.clone()))
    }

    /// `operator()`: a key that is not bound is `Standard_NoSuchObject`.
    fn at(&self, k: &Shape) -> Result<Shape> {
        self.get(k)
            .cloned()
            .ok_or(Error::Construction("NCollection_DataMap::Find"))
    }

    /// The (key, value) pairs.
    pub fn iter(&self) -> impl Iterator<Item = (&Shape, &Shape)> {
        self.keys
            .iter()
            .filter_map(|k| self.map.get(&ShapeKey(k.clone())).map(|v| (k, v)))
    }
}

/// `IsOnSurface` of `BRepOffset_Tool.cxx`: five points of the curve (stepping from its first
/// parameter by `(f - l) / 4`, as OCCT does) lie on the elementary surface within `tol_conf`.
/// Returns whether they do and the last distance measured.
fn is_on_surface(
    c: &dyn Fn(f64) -> Result<Pnt>,
    f: f64,
    l: f64,
    s: &Surface,
    tol_conf: f64,
) -> Result<(bool, f64)> {
    let n = 5;
    let du = (f - l) / (n - 1) as f64;
    let mut tol_reached = 0.0;
    let mut b = s;
    while let Surface::RectangularTrimmed(t) = b {
        b = t.basis_surface();
    }
    for i in 0..n {
        let p = c(f + i as f64 * du)?;
        let q = match b {
            Surface::Plane(pl) => {
                let ax = pl.position();
                let (u, v) = elslib::plane_parameters(ax, &p);
                elslib::plane_value(u, v, ax)
            }
            Surface::Cylinder(cy) => {
                let ax = cy.position();
                let r = cy.radius();
                let (u, v) = elslib::cylinder_parameters(ax, r, &p);
                elslib::cylinder_value(u, v, ax, r)
            }
            Surface::Cone(co) => {
                let ax = co.position();
                let (r, a) = (co.ref_radius(), co.semi_angle());
                let (u, v) = elslib::cone_parameters(ax, r, a, &p);
                elslib::cone_value(u, v, ax, r, a)
            }
            Surface::Sphere(sp) => {
                let ax = sp.position();
                let r = sp.radius();
                let (u, v) = elslib::sphere_parameters(ax, r, &p);
                elslib::sphere_value(u, v, ax, r)
            }
            Surface::Torus(to) => {
                let ax = to.position();
                let (r1, r2) = (to.major_radius(), to.minor_radius());
                let (u, v) = elslib::torus_parameters(ax, r1, r2, &p);
                elslib::torus_value(u, v, ax, r1, r2)
            }
            _ => return Ok((false, tol_reached)),
        };
        tol_reached = p.distance(&q);
        if tol_reached > tol_conf {
            return Ok((false, tol_reached));
        }
    }
    Ok((true, tol_reached))
}

/// `BRepOffset_Tool::TryProject`: the edges of `edges` that lie on the surface of `f1` get a pcurve
/// there and are returned oriented in `f1` and in `f2` (as `OrientSection`, both reversed when the
/// offset goes outwards). The flag is false when one of them does not lie on it.
pub(crate) fn try_project(
    f1: &Face,
    f2: &Face,
    edges: &[Shape],
    side: Side,
    tol_conf: f64,
) -> Result<(bool, Vec<Shape>, Vec<Shape>)> {
    let mut l1 = Vec::new();
    let mut l2 = Vec::new();
    let mut ok = true;
    let bouchon = bt::surface_transformed(f1)?
        .ok_or(Error::Construction("TryProject: face without surface"))?;
    let bb = Builder;
    for es in edges {
        let cur_e = Edge::from_shape_unchecked(es.clone());
        let (mut c, mut loc, mut f, mut l) = bt::curve(&cur_e);
        if c.is_none() {
            let _ = build_curve3d(&cur_e, bt::tolerance_edge(&cur_e), Continuity::C1, 14, 0);
            (c, loc, f, l) = bt::curve(&cur_e);
            if c.is_none() {
                // no 3d curve, can be degenerated, need to skip
                continue;
            }
        }
        let c = c.expect("checked above");
        let trsf = (!loc.is_identity()).then(|| loc.transformation());
        let value = |u: f64| -> Result<Pnt> {
            let p = c.value(u)?;
            Ok(match &trsf {
                Some(t) => p.transformed(t),
                None => p,
            })
        };
        let (is_ok, tol_reached) = is_on_surface(&value, f, l, &bouchon, tol_conf)?;
        if is_ok {
            bb.update_edge_tol(&cur_e, tol_reached)?;
            tool::build_pcurves(&cur_e, f1)?;
            let (mut o1, mut o2) = tool::orient_section(&cur_e, f1, f2)?;
            if side == Side::Out {
                o1 = reverse_ori(o1);
                o2 = reverse_ori(o2);
            }
            l1.push(es.oriented(o1));
            l2.push(es.oriented(o2));
        } else {
            ok = false;
        }
    }
    Ok((ok, l1, l2))
}

/// `BRepOffset_Tool::BuildNeighbour`: for each edge of the wire, its neighbour at its first
/// (`NOnV1`) and at its last (`NOnV2`) vertex, walking the wire on the face.
fn build_neighbour(w: &Shape, f: &Face) -> Result<(ShapeMap, ShapeMap)> {
    let mut on_v1 = ShapeMap::new();
    let mut on_v2 = ShapeMap::new();
    let wf = Wire::from_shape_unchecked(w.oriented(Orientation::Forward));
    let ff = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
    let mut wexp = occt_brepadaptor::wire_explorer::WireExplorer::with_face(&wf, &ff)?;
    if !wexp.more() {
        return Ok((on_v1, on_v2));
    }
    let first_e = wexp.current().as_shape().clone();
    let mut cur_e = first_e.clone();
    let mut prec_e = first_e.clone();
    let (mut v1, mut v2) = top_exp::vertices(wexp.current(), false);
    let (fv1, fv2) = (v1.clone(), v2.clone());
    let (mut vp1, mut vp2) = (v1.clone(), v2.clone());
    wexp.next()?;
    while wexp.more() {
        cur_e = wexp.current().as_shape().clone();
        (v1, v2) = top_exp::vertices(wexp.current(), false);
        if v1.is_same(vp1.as_shape()) {
            on_v1.bind(&prec_e, cur_e.clone());
            on_v1.bind(&cur_e, prec_e.clone());
        }
        if v1.is_same(vp2.as_shape()) {
            on_v2.bind(&prec_e, cur_e.clone());
            on_v1.bind(&cur_e, prec_e.clone());
        }
        if v2.is_same(vp1.as_shape()) {
            on_v1.bind(&prec_e, cur_e.clone());
            on_v2.bind(&cur_e, prec_e.clone());
        }
        if v2.is_same(vp2.as_shape()) {
            on_v2.bind(&prec_e, cur_e.clone());
            on_v2.bind(&cur_e, prec_e.clone());
        }
        prec_e = cur_e.clone();
        vp1 = v1.clone();
        vp2 = v2.clone();
        wexp.next()?;
    }
    if v1.is_same(fv1.as_shape()) {
        on_v1.bind(&first_e, cur_e.clone());
        on_v1.bind(&cur_e, first_e.clone());
    }
    if v1.is_same(fv2.as_shape()) {
        on_v2.bind(&first_e, cur_e.clone());
        on_v1.bind(&cur_e, first_e.clone());
    }
    if v2.is_same(fv1.as_shape()) {
        on_v1.bind(&first_e, cur_e.clone());
        on_v2.bind(&cur_e, first_e.clone());
    }
    if v2.is_same(fv2.as_shape()) {
        on_v2.bind(&first_e, cur_e.clone());
        on_v2.bind(&cur_e, first_e.clone());
    }
    Ok((on_v1, on_v2))
}

/// `SelectEdge` of `BRepOffset_Tool.cxx`: of several sections (a periodic face crossed at its
/// seam) the one whose ends are nearest the ends of `e`.
fn select_edge(e: &Edge, lint: &[Shape]) -> Result<Shape> {
    let (fst, lst) = bt::range(e);
    let ad1 = BRepAdaptorCurve::new(e)?;
    let p_first = ad1.d0(fst)?;
    let p_last = ad1.d0(lst)?;
    let mut du = 1.0e100;
    let mut ge = Shape::default();
    for ei in lint {
        let eie = Edge::from_shape_unchecked(ei.clone());
        let (fst, lst) = bt::range(&eie);
        let ad2 = BRepAdaptorCurve::new(&eie)?;
        let tmp = ad2.d0(fst)?.distance(&p_first) + ad2.d0(lst)?.distance(&p_last);
        if tmp <= du {
            du = tmp;
            ge = ei.clone();
        }
    }
    Ok(ge)
}

/// `ExtentEdge` of `BRepOffset_Tool.cxx`: an analytic edge is copied without its vertices (its
/// curve already runs past the face).
fn extent_edge(e: &Edge) -> Result<Shape> {
    let ce = BRepAdaptorCurve::new(e)?;
    match ce.get_type() {
        CurveType::Line
        | CurveType::Circle
        | CurveType::Ellipse
        | CurveType::Hyperbola
        | CurveType::Parabola => Ok(e.as_shape().empty_copied()),
        _ => Err(Error::NotImplemented(
            "BRepOffset_Tool::ExtentEdge: a free-form edge (GeomLib::ExtendCurveToPoint)",
        )),
    }
}

/// The parameter on `e` of the point of its 3D curve nearest `p` (`Extrema_ExtPC` on
/// `BRepAdaptor_Curve(E)`), when there is one.
fn project_on_edge(p: &Pnt, e: &Edge) -> Option<f64> {
    let (c, loc, f, l) = bt::curve(e);
    let c = c?;
    let q = if loc.is_identity() {
        *p
    } else {
        p.transformed(&loc.transformation().inverted().ok()?)
    };
    let proj = occt_extrema::ProjectPointOnCurve::with_range(&q, &c, f, l).ok()?;
    if proj.nb_points() == 0 {
        return None;
    }
    proj.lower_distance_parameter().ok()
}

/// `ProjectVertexOnEdge` of `BRepOffset_Tool.cxx`: the vertex is put on `e` at its end (the first
/// for a FORWARD vertex, the last for a REVERSED one) when it is there, at its projection otherwise.
fn project_vertex_on_edge(v: &Shape, e: &Edge, tol_conf: f64) -> Result<bool> {
    let vv = Vertex::from_shape_unchecked(v.clone());
    let p = bt::pnt(&vv);
    let c = BRepAdaptorCurve::new(e)?;
    let f = c.first_parameter();
    let l = c.last_parameter();
    let mut u = 0.0;
    let mut found = false;
    if v.orientation() == Orientation::Forward && f.abs() < precision::infinite() {
        let pf = c.d0(f)?;
        if pf.is_equal(&p, tol_conf) {
            u = f;
            found = true;
        }
    }
    if v.orientation() == Orientation::Reversed && !found && l.abs() < precision::infinite() {
        let pl = c.d0(l)?;
        if pl.is_equal(&p, tol_conf) {
            u = l;
            found = true;
        }
    }
    if !found {
        if let Some(t) = project_on_edge(&p, e) {
            u = t;
            found = true;
        }
    }
    if found {
        let ee = Edge::from_shape_unchecked(e.as_shape().oriented(Orientation::Forward));
        let vi = Vertex::from_shape_unchecked(v.oriented(Orientation::Internal));
        Builder.update_vertex_on_edge(&vi, u, &ee, bt::tolerance_edge(e))?;
    }
    Ok(found)
}

/// `TryParameter` of `BRepOffset_Tool.cxx`: the vertex at an end of the old edge `oe` takes the
/// same parameter on the new edge `ne` when that parameter lies inside `ne` at the same point.
fn try_parameter(oe: &Edge, v: &Shape, ne: &Edge, tol_conf: f64) -> Result<bool> {
    let oc = BRepAdaptorCurve::new(oe)?;
    let nc = BRepAdaptorCurve::new(ne)?;
    let (of, ol) = (oc.first_parameter(), oc.last_parameter());
    let (nf, nl) = (nc.first_parameter(), nc.last_parameter());
    let mut u = 0.0;
    let p = bt::pnt(&Vertex::from_shape_unchecked(v.clone()));
    let mut ok = false;
    if p.distance(&oc.d0(of)?) < tol_conf
        && of > nf
        && of < nl
        && p.distance(&nc.d0(of)?) < tol_conf
    {
        ok = true;
        u = of;
    }
    if p.distance(&oc.d0(ol)?) < tol_conf
        && ol > nf
        && ol < nl
        && p.distance(&nc.d0(ol)?) < tol_conf
    {
        ok = true;
        u = ol;
    }
    if ok {
        let vi = Vertex::from_shape_unchecked(v.oriented(Orientation::Internal));
        Builder.update_vertex_on_edge(&vi, u, ne, bt::tolerance_edge(ne))?;
    }
    Ok(ok)
}

/// Ends of one pcurve of `e` on `f` (the first or, for a seam, the second).
fn pcurve(e: &Edge, f: &Face, second: bool) -> Result<(occt_geom::geom2d::HCurve2d, f64, f64)> {
    let es = if second {
        Edge::from_shape_unchecked(e.as_shape().reversed())
    } else {
        e.clone()
    };
    let (c, a, b, _) = bt::curve_on_surface(&es, f);
    let c = c.ok_or(Error::Construction("BRepOffset_Tool::Inter2d: no pcurve"))?;
    Ok((c, a, b))
}

/// The parameter of the point of `ac` nearest `p` when it is within the confusion
/// (`Extrema_ExtPC2d`, the least of its extrema).
fn nearest_within_confusion(p: &Pnt2d, ac: &Geom2dAdaptorCurve) -> Option<f64> {
    let extr = occt_extrema2::ext_pc2d::ExtPC2d::new(p, ac, 1.0e-10).ok()?;
    if !extr.is_done() {
        return None;
    }
    let nb = extr.nb_ext().ok()?;
    if nb <= 0 {
        return None;
    }
    let mut imin = 1;
    let mut dmin = extr.square_distance(1).ok()?;
    for ind in 2..=nb {
        let d = extr.square_distance(ind).ok()?;
        if d < dmin {
            dmin = d;
            imin = ind;
        }
    }
    if dmin <= precision::square_confusion() {
        extr.point(imin).ok().map(|pt| pt.parameter())
    } else {
        None
    }
}

/// `BRepOffset_Tool::Inter2d`: where the edges `e1` and `e2` meet on `f` (an end of one on the
/// other first, their intersection otherwise), a vertex on both; of several, those nearest the
/// two ends of `e1`.
fn inter2d(f: &Face, e1: &Edge, e2: &Edge, tol_conf: f64) -> Result<Vec<Shape>> {
    let bb = Builder;
    let mut lv: Vec<Shape> = Vec::new();
    // the pcurves are not necessarily up to date when the edge was extended
    tool::build_pcurves(e1, f)?;
    tool::build_pcurves(e2, f)?;
    let nb_pc1 = if bt::is_closed_on_face(e1, f) { 2 } else { 1 };
    let nb_pc2 = if bt::is_closed_on_face(e2, f) { 2 } else { 1 };
    let s = bt::surface_transformed(f)?.ok_or(Error::Construction(
        "BRepOffset_Tool::Inter2d: face without surface",
    ))?;
    let e1f = Edge::from_shape_unchecked(e1.as_shape().oriented(Orientation::Forward));
    let e2f = Edge::from_shape_unchecked(e2.as_shape().oriented(Orientation::Forward));
    let mut ya_sol = false;
    let mut itry = 0;
    while !ya_sol && itry < 2 {
        for i in 1..=nb_pc1 {
            let (c1, mut a1, mut b1) = pcurve(e1, f, i == 2)?;
            for j in 1..=nb_pc2 {
                let (c2, mut a2, mut b2) = pcurve(e2, f, j == 2)?;
                let (mut u1, mut u2) = (0.0, 0.0);
                let mut p2d = Pnt2d::new(0.0, 0.0);
                let mut current_find = false;
                if itry == 1 {
                    a1 = c1.first_parameter();
                    b1 = c1.last_parameter();
                    a2 = c2.first_parameter();
                    b2 = c2.last_parameter();
                }
                let ac1 = Geom2dAdaptorCurve::with_bounds(&c1, a1, b1)?;
                let ac2 = Geom2dAdaptorCurve::with_bounds(&c2, a2, b2)?;
                let fl1 = [a1, b1];
                let fl2 = [a2, b2];
                if itry == 0 {
                    let p1 = [c1.value(a1)?, c1.value(b1)?];
                    let p2 = [c2.value(a2)?, c2.value(b2)?];
                    for i1 in 0..2 {
                        for i2 in 0..2 {
                            if fl1[i1].abs() < precision::infinite()
                                && fl2[i2].abs() < precision::infinite()
                                && p1[i1].is_equal(&p2[i2], tol_conf)
                            {
                                ya_sol = true;
                                current_find = true;
                                u1 = fl1[i1];
                                u2 = fl2[i2];
                                p2d = c1.value(u1)?;
                            }
                        }
                    }
                    if !ya_sol {
                        for i1 in 0..2 {
                            if let Some(t) = nearest_within_confusion(&p1[i1], &ac2) {
                                ya_sol = true;
                                current_find = true;
                                p2d = p1[i1];
                                u1 = fl1[i1];
                                u2 = t;
                                break;
                            }
                        }
                    }
                    if !ya_sol {
                        for i2 in 0..2 {
                            if let Some(t) = nearest_within_confusion(&p2[i2], &ac1) {
                                ya_sol = true;
                                current_find = true;
                                p2d = p2[i2];
                                u2 = fl2[i2];
                                u1 = t;
                                break;
                            }
                        }
                    }
                }
                if !ya_sol {
                    let mut inter = GInter::new();
                    inter.perform(&ac1, &ac2, tol_conf, tol_conf)?;
                    if !inter.is_empty()? && inter.nb_points()? > 0 {
                        let ip = &inter.points()[0];
                        ya_sol = true;
                        current_find = true;
                        u1 = ip.param_on_first();
                        u2 = ip.param_on_second();
                        p2d = *ip.value();
                    } else if !inter.is_empty()? && inter.nb_segments()? > 0 {
                        ya_sol = true;
                        current_find = true;
                        let seg = &inter.segments()[0];
                        let ip1 = seg.first_point()?;
                        let ip2 = seg.last_point()?;
                        u1 = 0.5 * (ip1.param_on_first() + ip2.param_on_first());
                        u2 = 0.5 * (ip1.param_on_second() + ip2.param_on_second());
                        let q1 = c1.value(u1)?;
                        let q2 = c2.value(u2)?;
                        p2d = Pnt2d::new(0.5 * (q1.x() + q2.x()), 0.5 * (q1.y() + q2.y()));
                    }
                }
                if current_find {
                    let p = s.value(p2d.x(), p2d.y())?;
                    let v = bb.make_vertex(&p, precision::confusion());
                    let vi =
                        Vertex::from_shape_unchecked(v.as_shape().oriented(Orientation::Internal));
                    bb.update_vertex_on_edge(&vi, u1, &e1f, tol_conf)?;
                    bb.update_vertex_on_edge(&vi, u2, &e2f, tol_conf)?;
                    lv.push(vi.as_shape().clone());
                }
            }
        }
        itry += 1;
    }
    if lv.len() > 1 {
        // only the vertices nearest the start and the end are kept
        let mut vf = Shape::default();
        let mut vl = Shape::default();
        let mut umin = precision::infinite();
        let mut umax = -precision::infinite();
        for cv in &lv {
            let u = bt::parameter(&Vertex::from_shape_unchecked(cv.clone()), &e1f)?;
            if u < umin {
                vf = cv.clone();
                umin = u;
            }
            if u > umax {
                vl = cv.clone();
                umax = u;
            }
        }
        lv = vec![vf, vl];
    }
    Ok(lv)
}

/// `BRepOffset_Tool::ExtentFace`: the face `f` on its extended surface, each edge of `to_build`
/// (an edge of `f` mapped to the cap it must reach) replaced by the section of the extended face
/// with the extended cap, its neighbours extended to it, and the vertices rebuilt where the new
/// edges meet. `const_shapes` maps the edges and vertices already rebuilt (shared with the faces
/// extended before) to their new shapes and takes those of `f`. `Side` is the side of the
/// sections, as in `Inter3D`.
pub(crate) fn extent_face(
    f: &Face,
    const_shapes: &mut ShapeMap,
    to_build: &mut ShapeMap,
    side: Side,
    tol_conf: f64,
) -> Result<Face> {
    let bb = Builder;
    let mut build = ShapeMap::new();

    let (ef, surface_change) = en_large_face(f, true, false, (true, true, true))?;
    let nf =
        Face::from_shape_unchecked(ef.as_shape().empty_copied().oriented(Orientation::Forward));

    if surface_change {
        // the pcurves are updated on the base surface
        let ff = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
        let mut emap = occt_topo::top_tools::IndexedMapOfShape::new();
        top_exp::map_shapes(ff.as_shape(), ShapeEnum::Edge, &mut emap);
        for i in 1..=emap.extent() {
            let ce = Edge::from_shape_unchecked(emap.find_key(i).oriented(Orientation::Forward));
            let (c2, mut a, mut b, _) = bt::curve_on_surface(&ce, &ff);
            let Some(c2) = c2 else { continue };
            let mut ecs: Option<Edge> = None;
            if let Some(x) = const_shapes.get(ce.as_shape()) {
                let x = Edge::from_shape_unchecked(x.clone());
                (a, b) = bt::range(&x);
                ecs = Some(x);
            }
            let tol = bt::tolerance_edge(&ce);
            if bt::is_closed_on_face(&ce, &ff) {
                let cer = Edge::from_shape_unchecked(ce.as_shape().reversed());
                let (c2r, ar, br, _) = bt::curve_on_surface(&cer, &ff);
                (a, b) = (ar, br);
                bb.update_edge_pcurves_face(&ce, Some(c2.clone()), c2r.clone(), &ef, tol)?;
                if let Some(x) = &ecs {
                    bb.update_edge_pcurves_face(x, Some(c2.clone()), c2r, &ef, tol)?;
                }
            } else {
                bb.update_edge_pcurve_face(&ce, Some(c2.clone()), &ef, tol)?;
                if let Some(x) = &ecs {
                    bb.update_edge_pcurve_face(x, Some(c2), &ef, tol)?;
                }
            }
            bb.range(&ce, a, b, false)?;
            if let Some(x) = &ecs {
                bb.range(x, a, b, false)?;
            }
        }
    }

    for w in explore(
        &f.as_shape().oriented(Orientation::Forward),
        ShapeEnum::Wire,
    ) {
        let mve = map_vertex_edges(&w);
        let mve_len = |v: &Shape| -> usize {
            mve.iter()
                .find(|(k, _)| k.is_same(v))
                .map_or(0, |(_, l)| l.len())
        };
        let (on_v1, on_v2) = build_neighbour(&w, f)?;
        let wedges = explore(&w.oriented(Orientation::Forward), ShapeEnum::Edge);

        // construction of the edges
        for es in &wedges {
            if const_shapes.is_bound(es) {
                to_build.unbind(es);
            }
            if let Some(cap) = to_build.get(es).cloned() {
                let (ok, _l_on_cap, lint1) = try_project(
                    &Face::from_shape_unchecked(cap),
                    &ef,
                    std::slice::from_ref(es),
                    side,
                    tol_conf,
                )?;
                if ok && !lint1.is_empty() {
                    to_build.unbind(es);
                }
            }
        }
        for es in &wedges {
            if const_shapes.is_bound(es) {
                to_build.unbind(es);
            }
            let Some(cap) = to_build.get(es).cloned() else {
                continue;
            };
            let e = Edge::from_shape_unchecked(es.clone());
            let (stop_face, _) = en_large_face(
                &Face::from_shape_unchecked(cap),
                false,
                false,
                (true, true, true),
            )?;
            let (mut lint1, _) = tool::inter3d(&ef, &stop_face, side, Some(&e))?;
            // no intersection: a chosen (non-offset) planar face and the offset of its neighbour,
            // a cylinder whose radius the offset makes smaller, may not meet
            if lint1.is_empty() {
                continue;
            }
            if lint1.len() > 1 {
                // the intersection is in several edges (crossing a seam)
                lint1 = vec![select_edge(&e, &lint1)?];
            }
            let ne_s = lint1[0].clone();
            let ne = Edge::from_shape_unchecked(ne_s.clone());
            bb.update_edge_tol(&ne, bt::tolerance_edge(&ne) * 10.0)?;
            if ne_s.orientation() == es.orientation() {
                build.bind(es, ne_s.oriented(Orientation::Forward));
            } else {
                build.bind(es, ne_s.oriented(Orientation::Reversed));
            }
            for nb in [&on_v1, &on_v2] {
                let e_on_v = nb.at(es)?;
                if !to_build.is_bound(&e_on_v)
                    && !const_shapes.is_bound(&e_on_v)
                    && !build.is_bound(&e_on_v)
                {
                    let ext = extent_edge(&Edge::from_shape_unchecked(e_on_v.clone()))?;
                    build.bind(&e_on_v, ext.oriented(Orientation::Forward));
                }
            }
        }

        // construction of the vertices
        for es in &wedges {
            let e = Edge::from_shape_unchecked(es.clone());
            let (v1, v2) = top_exp::vertices(&e, false);
            let Some(be_s) = build.get(es).cloned() else {
                continue;
            };
            let be = Edge::from_shape_unchecked(be_s.clone());
            for (vk, nb, first) in [(&v1, &on_v1, true), (&v2, &on_v2, false)] {
                let ne_on_v = nb.at(es)?;
                let v: Shape;
                if build.is_bound(&ne_on_v)
                    && (to_build.is_bound(es) || to_build.is_bound(&ne_on_v))
                {
                    if es.is_same(&ne_on_v) {
                        v = if first {
                            top_exp::first_vertex(&be, false).as_shape().clone()
                        } else {
                            top_exp::last_vertex(&be, false).as_shape().clone()
                        };
                    } else if !build.is_bound(vk.as_shape()) {
                        // intersection
                        let other = Edge::from_shape_unchecked(build.at(&ne_on_v)?);
                        let lv = inter2d(&ef, &be, &other, precision::confusion())?;
                        if lv.is_empty() {
                            // OCCT leaves the face here, unfinished
                            return Ok(nf);
                        }
                        let take_first = (be_s.orientation() == Orientation::Forward) == first;
                        v = if take_first {
                            lv[0].clone()
                        } else {
                            lv[lv.len() - 1].clone()
                        };
                    } else {
                        let mut vv = build.at(vk.as_shape())?;
                        if mve_len(vk.as_shape()) > 2 {
                            let fwd = (be_s.orientation() != Orientation::Reversed) == first;
                            vv = vv.oriented(if fwd {
                                Orientation::Forward
                            } else {
                                Orientation::Reversed
                            });
                            project_vertex_on_edge(&vv, &be, tol_conf)?;
                        }
                        v = vv;
                    }
                } else {
                    // projection
                    let mut vv = const_shapes
                        .get(vk.as_shape())
                        .cloned()
                        .unwrap_or_else(|| vk.as_shape().clone());
                    let fwd = (be_s.orientation() != Orientation::Reversed) == first;
                    vv = vv.oriented(if fwd {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    });
                    if !try_parameter(&e, &vv, &be, tol_conf)? {
                        project_vertex_on_edge(&vv, &be, tol_conf)?;
                    }
                    v = vv;
                }
                const_shapes.bind(vk.as_shape(), v.clone());
                build.bind(vk.as_shape(), v);
            }
        }

        // reconstruction
        let nw = bb.make_wire();
        let eps = precision::confusion();
        for es in &wedges {
            let e = Edge::from_shape_unchecked(es.clone());
            let (v1, v2) = top_exp::vertices(&e, false);
            let ne_out: Shape;
            if let Some(ne0) = build.get(es).cloned() {
                let ne0e = Edge::from_shape_unchecked(ne0.clone());
                let (f0, l0) = bt::range(&ne0e);
                let or = ne0.orientation();
                // copy to remove the vertices already on the new edge
                let nv1 = const_shapes.at(v1.as_shape())?;
                let nv2 = const_shapes.at(v2.as_shape())?;
                let mut u1 = bt::parameter(
                    &Vertex::from_shape_unchecked(nv1.oriented(Orientation::Internal)),
                    &Edge::from_shape_unchecked(ne0.oriented(Orientation::Internal)),
                )?;
                let mut u2 = bt::parameter(
                    &Vertex::from_shape_unchecked(nv2.oriented(Orientation::Internal)),
                    &Edge::from_shape_unchecked(ne0.oriented(Orientation::Forward)),
                )?;
                let ne = ne0.empty_copied().oriented(Orientation::Forward);
                let nee = Edge::from_shape_unchecked(ne.clone());
                let add_range = |va: &Shape, vb: &Shape, ua: f64, ub: f64| -> Result<()> {
                    bb.add(&ne, &va.oriented(Orientation::Forward))?;
                    bb.add(&ne, &vb.oriented(Orientation::Reversed))?;
                    bb.range(&nee, ua, ub, false)?;
                    Ok(())
                };
                if nv1.is_same(&nv2) {
                    // closed edge
                    if or == Orientation::Forward {
                        u1 = f0;
                        u2 = l0;
                    } else {
                        u1 = l0;
                        u2 = f0;
                    }
                    if or == Orientation::Forward {
                        if u1 > u2 {
                            if (u1 - l0).abs() < eps {
                                u1 = f0;
                            }
                            if (u2 - f0).abs() < eps {
                                u2 = l0;
                            }
                        }
                        add_range(&nv1, &nv2, u1, u2)?;
                        const_shapes.bind(es, ne.clone());
                        ne_out = ne.oriented(es.orientation());
                    } else {
                        if u2 > u1 {
                            if (u2 - l0).abs() < eps {
                                u2 = f0;
                            }
                            if (u1 - f0).abs() < eps {
                                u1 = l0;
                            }
                        }
                        add_range(&nv2, &nv1, u2, u1)?;
                        const_shapes.bind(es, ne.oriented(Orientation::Reversed));
                        ne_out = ne.oriented(es.orientation().reverse());
                    }
                } else if or == Orientation::Forward {
                    if u1 > u2 {
                        add_range(&nv2, &nv1, u2, u1)?;
                    } else {
                        add_range(&nv1, &nv2, u1, u2)?;
                    }
                    const_shapes.bind(es, ne.clone());
                    ne_out = ne.oriented(es.orientation());
                } else if u2 > u1 {
                    add_range(&nv1, &nv2, u1, u2)?;
                    const_shapes.bind(es, ne.clone());
                    ne_out = ne.oriented(es.orientation());
                } else {
                    add_range(&nv2, &nv1, u2, u1)?;
                    const_shapes.bind(es, ne.oriented(Orientation::Reversed));
                    ne_out = ne.oriented(es.orientation().reverse());
                }
                build.unbind(es);
            } else if let Some(ne) = const_shapes.get(es).cloned() {
                tool::build_pcurves(&Edge::from_shape_unchecked(ne.clone()), &nf)?;
                ne_out = if ne.orientation() == Orientation::Reversed {
                    ne.oriented(es.orientation().reverse())
                } else {
                    ne.oriented(es.orientation())
                };
            } else {
                ne_out = es.clone();
                const_shapes.bind(es, es.oriented(Orientation::Forward));
            }
            bb.add(nw.as_shape(), &ne_out)?;
        }
        bb.add(nf.as_shape(), &nw.as_shape().oriented(w.orientation()))?;
    }
    let nf = Face::from_shape_unchecked(nf.as_shape().oriented(f.orientation()));
    occt_brepbuilder::tools::update(nf.as_shape());
    Ok(nf)
}
