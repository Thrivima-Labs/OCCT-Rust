//! Port of `BRepOffset_Analyse.hxx` / `BRepOffset_Analyse.cxx`, plus the
//! `ChFi3d::DefineConnectType` and `ChFi3d::IsTangentFaces` concavity helpers
//! from `TKFillet/ChFi3d/ChFi3d.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_bop::tools as bop_tools;
use occt_bop::{IndexedDataMap, ShapeKey};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, SurfaceType};
use occt_gp::{precision, Vec3};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{
    top_exp, Builder, Compound, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::enums::TypeOfConcavity;
use crate::interval::{Interval, ListOfInterval};
use crate::shape_maps::{oriented_clone, reversed_clone, DataMapOfShapeListOfInterval};

/// Equivalent to `BRepTools::OriEdgeInFace`.
pub(crate) fn ori_edge_in_face(edge: &Edge, face: &Face) -> Orientation {
    let fwd = oriented_clone(face.as_shape(), Orientation::Forward);
    let mut exp = Explorer::find(&fwd, ShapeEnum::Edge);
    while exp.more() {
        if exp.current().is_same(edge.as_shape()) {
            return exp.current().orientation();
        }
        exp.next();
    }
    edge.orientation()
}

/// Port of `ChFi3d::DefineConnectType`.
pub fn define_connect_type(edge: &Edge, f1: &Face, f2: &Face, sin_tol: f64) -> TypeOfConcavity {
    let (Some(c1), f1_u, l1_u, _) = bt::curve_on_surface(edge, f1) else {
        return TypeOfConcavity::Other;
    };
    let (Some(c2), _, _, _) = bt::curve_on_surface(edge, f2) else {
        return TypeOfConcavity::Other;
    };
    let Ok(Some(surf1)) = bt::surface_transformed(f1) else {
        return TypeOfConcavity::Other;
    };
    let Ok(Some(surf2)) = bt::surface_transformed(f2) else {
        return TypeOfConcavity::Other;
    };
    let Ok(s1) = GeomAdaptorSurface::new(&surf1) else {
        return TypeOfConcavity::Other;
    };
    let Ok(s2) = GeomAdaptorSurface::new(&surf2) else {
        return TypeOfConcavity::Other;
    };

    let (c3d_opt, cf, cl) = bt::curve_transformed(edge).unwrap_or((None, 0.0, 0.0));
    let (f, l) = if c3d_opt.is_some() { (cf, cl) } else { (f1_u, l1_u) };
    let mut par_on_c = 0.5 * (f + l);
    let gp_res = occt_gp::gp::resolution();

    let mut t1 = if let Some(ref c3d) = c3d_opt {
        let Ok(ca) = GeomAdaptorCurve::with_bounds(c3d, f, l) else {
            return TypeOfConcavity::Other;
        };
        let mut d = ca.dn(par_on_c, 1).unwrap_or_default();
        if d.square_magnitude() <= gp_res {
            par_on_c = f + 0.3090169943749474 * (l - f); // golden ratio intermediate point
            d = ca.dn(par_on_c, 1).unwrap_or_default();
        }
        d
    } else {
        // Fallback: compute edge tangent from pcurve on surface 1.
        let Ok(p1) = c1.d1(par_on_c) else {
            return TypeOfConcavity::Other;
        };
        let Ok(s1d) = s1.d1(p1.p.x(), p1.p.y()) else {
            return TypeOfConcavity::Other;
        };
        s1d.d1u.multiplied(p1.d1.x()).added(&s1d.d1v.multiplied(p1.d1.y()))
    };

    if t1.square_magnitude() > gp_res {
        let _ = t1.normalize();
    }
    if ori_edge_in_face(edge, f1) == Orientation::Reversed {
        t1.reverse();
    }
    if f1.orientation() == Orientation::Reversed {
        t1.reverse();
    }

    let Ok(p1) = c1.value(par_on_c) else {
        return TypeOfConcavity::Other;
    };
    let Ok(d1) = s1.d1(p1.x(), p1.y()) else {
        return TypeOfConcavity::Other;
    };
    let mut dn1 = d1.d1u.crossed(&d1.d1v);
    if f1.orientation() == Orientation::Reversed {
        dn1.reverse();
    }

    let Ok(p2) = c2.value(par_on_c) else {
        return TypeOfConcavity::Other;
    };
    let Ok(d2) = s2.d1(p2.x(), p2.y()) else {
        return TypeOfConcavity::Other;
    };
    let mut dn2 = d2.d1u.crossed(&d2.d1v);
    if f2.orientation() == Orientation::Reversed {
        dn2.reverse();
    }

    if dn1.square_magnitude() <= gp_res || dn2.square_magnitude() <= gp_res {
        return TypeOfConcavity::Other;
    }
    let _ = dn1.normalize();
    let _ = dn2.normalize();

    let mut pro_vec = dn1.crossed(&dn2);
    let norm_pro = pro_vec.magnitude();
    if norm_pro < sin_tol {
        if dn1.dot(&dn2) > 0.0 {
            TypeOfConcavity::Tangential
        } else {
            TypeOfConcavity::Convex
        }
    } else {
        if norm_pro > gp_res {
            pro_vec.divide(norm_pro);
        }
        if t1.dot(&pro_vec) > 0.0 {
            TypeOfConcavity::Convex
        } else {
            TypeOfConcavity::Concave
        }
    }
}

/// Port of `ChFi3d::IsTangentFaces` (G1 order check).
pub fn is_tangent_faces(edge: &Edge, f1: &Face, f2: &Face) -> bool {
    if !matches!(bt::continuity_faces(edge, f1, f2), Continuity::C0) {
        return true;
    }
    let (Some(c1), first, last, _) = bt::curve_on_surface(edge, f1) else {
        return false;
    };
    let e2 = if f1.is_same(f2.as_shape()) {
        match Edge::try_from(reversed_clone(edge.as_shape())) {
            Ok(e) => e,
            Err(_) => return false,
        }
    } else {
        edge.clone()
    };
    let (Some(c2), _, _, _) = bt::curve_on_surface(&e2, f2) else {
        return false;
    };
    let Ok(Some(surf1)) = bt::surface_transformed(f1) else {
        return false;
    };
    let Ok(Some(surf2)) = bt::surface_transformed(f2) else {
        return false;
    };
    let (Ok(s1), Ok(s2)) = (GeomAdaptorSurface::new(&surf1), GeomAdaptorSurface::new(&surf2))
    else {
        return false;
    };

    let tol_c0 = (0.001f64).max(1.5 * bt::tolerance_edge(edge));
    let ang_tol = 0.01f64;
    let nb_samples = 23;
    let delta = (last - first) / ((nb_samples - 1) as f64);
    let mut nb_valid = 0usize;
    let gp_res = occt_gp::gp::resolution();

    for i in 0..nb_samples {
        let u = if i + 1 == nb_samples {
            last
        } else {
            first + (i as f64) * delta
        };
        let (Ok(p1), Ok(p2)) = (c1.value(u), c2.value(u)) else {
            continue;
        };
        let (Ok(d1), Ok(d2)) = (s1.d1(p1.x(), p1.y()), s2.d1(p2.x(), p2.y())) else {
            continue;
        };
        if d1.p.distance(&d2.p) > tol_c0 {
            return false;
        }
        let mut n1 = d1.d1u.crossed(&d1.d1v);
        let mut n2 = d2.d1u.crossed(&d2.d1v);
        if n1.square_magnitude() <= gp_res || n2.square_magnitude() <= gp_res {
            continue;
        }
        let _ = n1.normalize();
        let _ = n2.normalize();
        nb_valid += 1;
        let sin_ang = n1.crossed(&n2).magnitude();
        if sin_ang > occt_libm::sin(ang_tol) || n1.dot(&n2) < 0.0 {
            return false;
        }
    }

    nb_valid >= nb_samples / 2
}

/// Checks for mixed concavity along an edge between spline surfaces.
fn check_mixed_continuity(edge: &Edge, f1: &Face, f2: &Face, ang_tol: f64) -> bool {
    if !matches!(bt::continuity_faces(edge, f1, f2), Continuity::C0) {
        return false;
    }
    let (Some(c1), first, last, _) = bt::curve_on_surface(edge, f1) else {
        return false;
    };
    let e2 = if f1.is_same(f2.as_shape()) {
        match Edge::try_from(reversed_clone(edge.as_shape())) {
            Ok(e) => e,
            Err(_) => return false,
        }
    } else {
        edge.clone()
    };
    let (Some(c2), _, _, _) = bt::curve_on_surface(&e2, f2) else {
        return false;
    };
    let Ok(Some(surf1)) = bt::surface_transformed(f1) else {
        return false;
    };
    let Ok(Some(surf2)) = bt::surface_transformed(f2) else {
        return false;
    };
    let (Ok(s1), Ok(s2)) = (GeomAdaptorSurface::new(&surf1), GeomAdaptorSurface::new(&surf2))
    else {
        return false;
    };

    let nb_samples = 23;
    let delta = (last - first) / ((nb_samples - 1) as f64);
    let mut has_convex = false;
    let mut has_concave = false;
    let mut nb_valid = 0usize;
    let gp_res = occt_gp::gp::resolution();

    for i in 0..nb_samples {
        let u = if i + 1 == nb_samples {
            last
        } else {
            first + (i as f64) * delta
        };
        let (Ok(p1), Ok(p2)) = (c1.value(u), c2.value(u)) else {
            continue;
        };
        let (Ok(d1), Ok(d2)) = (s1.d1(p1.x(), p1.y()), s2.d1(p2.x(), p2.y())) else {
            continue;
        };
        let mut n1 = d1.d1u.crossed(&d1.d1v);
        let mut n2 = d2.d1u.crossed(&d2.d1v);
        if n1.square_magnitude() <= gp_res || n2.square_magnitude() <= gp_res {
            continue;
        }
        let _ = n1.normalize();
        let _ = n2.normalize();
        nb_valid += 1;
        if let Ok(ang) = n1.angle(&n2) {
            if ang > ang_tol {
                let half_pi = std::f64::consts::FRAC_PI_2;
                let dist = d1.p.distance(&d2.p);
                has_convex = has_convex || dist > half_pi + ang_tol;
                has_concave = has_concave || dist < half_pi - ang_tol;
            }
        }
    }

    nb_valid >= nb_samples / 2 && has_convex && has_concave
}

fn edge_analyse(edge: &Edge, f1: &Face, f2: &Face, sin_tol: f64, li: &mut ListOfInterval) {
    let (f, l) = bt::range_on_face(edge, f1);
    let mut inter = Interval::new(f, l, TypeOfConcavity::Other);

    let t1 = bt::surface(f1)
        .0
        .and_then(|s| GeomAdaptorSurface::new(&s).ok())
        .map(|a| a.get_type());
    let t2 = bt::surface(f2)
        .0
        .and_then(|s| GeomAdaptorSurface::new(&s).ok())
        .map(|a| a.get_type());

    let is_two_planes = t1 == Some(SurfaceType::Plane) && t2 == Some(SurfaceType::Plane);
    let connect_type = if is_two_planes {
        if !matches!(bt::continuity_faces(edge, f1, f2), Continuity::C0) {
            TypeOfConcavity::Tangential
        } else {
            define_connect_type(edge, f1, f2, sin_tol)
        }
    } else {
        let is_two_splines = matches!(
            t1,
            Some(SurfaceType::BSplineSurface | SurfaceType::BezierSurface)
        ) && matches!(
            t2,
            Some(SurfaceType::BSplineSurface | SurfaceType::BezierSurface)
        );
        let is_mixed = is_two_splines && check_mixed_continuity(edge, f1, f2, 0.1);
        if is_mixed {
            TypeOfConcavity::Mixed
        } else if is_tangent_faces(edge, f1, f2) {
            TypeOfConcavity::Tangential
        } else {
            define_connect_type(edge, f1, f2, sin_tol)
        }
    };

    inter.set_type(connect_type);
    li.push(inter);
}

fn build_ancestors(shape: &Shape, ma: &mut IndexedDataMap<ShapeKey, Vec<Shape>>) {
    ma.clear();
    map_unique_ancestors(shape, ShapeEnum::Vertex, ShapeEnum::Edge, ma);
    map_unique_ancestors(shape, ShapeEnum::Edge, ShapeEnum::Face, ma);
}

fn map_unique_ancestors(
    shape: &Shape,
    ts: ShapeEnum,
    ta: ShapeEnum,
    out: &mut IndexedDataMap<ShapeKey, Vec<Shape>>,
) {
    let mut exp_a = Explorer::find(shape, ta);
    while exp_a.more() {
        let anc = exp_a.current().clone();
        let mut exp_s = Explorer::find(&anc, ts);
        while exp_s.more() {
            let k = ShapeKey(exp_s.current().clone());
            let list = out.entry_or_default(k);
            if !list.iter().any(|x| x.is_same(&anc)) {
                list.push(anc.clone());
            }
            exp_s.next();
        }
        exp_a.next();
    }
}

/// Port of `BRepOffset_Analyse`.
#[derive(Debug, Clone, Default)]
pub struct Analyse {
    shape: Shape,
    angle: f64,
    offset: f64,
    face_offset_map: HashMap<ShapeKey, f64>,
    done: bool,
    map_edge_type: DataMapOfShapeListOfInterval,
    ancestors: IndexedDataMap<ShapeKey, Vec<Shape>>,
    replacement: HashMap<ShapeKey, HashMap<ShapeKey, Shape>>,
    descendants: HashMap<ShapeKey, Vec<Shape>>,
    new_faces: Vec<Shape>,
    generated: HashMap<ShapeKey, Shape>,
}

impl Analyse {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_shape(shape: &Shape, angle: f64) -> Self {
        let mut a = Self::new();
        a.perform(shape, angle);
        a
    }

    pub fn clear(&mut self) {
        self.done = false;
        self.shape = Shape::default();
        self.map_edge_type.clear();
        self.ancestors.clear();
        self.face_offset_map.clear();
        self.replacement.clear();
        self.descendants.clear();
        self.new_faces.clear();
        self.generated.clear();
    }

    pub fn set_offset_value(&mut self, offset: f64) {
        self.offset = offset;
    }

    pub fn set_face_offset_map(&mut self, map: HashMap<ShapeKey, f64>) {
        self.face_offset_map = map;
    }

    pub fn perform(&mut self, shape: &Shape, angle: f64) {
        self.shape = shape.clone();
        self.new_faces.clear();
        self.generated.clear();
        self.replacement.clear();
        self.descendants.clear();
        self.map_edge_type.clear();

        self.angle = angle;
        let sin_tol = occt_libm::sin(angle).abs();

        build_ancestors(shape, &mut self.ancestors);

        let fwd_shape = oriented_clone(shape, Orientation::Forward);
        let mut exp = Explorer::find(&fwd_shape, ShapeEnum::Edge);
        while exp.more() {
            if let Ok(edge) = Edge::try_from(exp.current().clone()) {
                let ek = ShapeKey(edge.as_shape().clone());
                if !self.map_edge_type.contains_key(&ek) {
                    let mut li = ListOfInterval::new();
                    let anc = self
                        .ancestors
                        .get(&ek)
                        .map(Vec::as_slice)
                        .unwrap_or(&[]);
                    if anc.len() == 2 {
                        if let (Ok(f1), Ok(f2)) = (
                            Face::try_from(anc[0].clone()),
                            Face::try_from(anc[1].clone()),
                        ) {
                            edge_analyse(&edge, &f1, &f2, sin_tol, &mut li);
                        }
                    } else if anc.len() == 1 {
                        if let Ok(f) = Face::try_from(anc[0].clone()) {
                            let (u1, u2) = bt::range_on_face(&edge, &f);
                            let ty = if !bt::is_closed_on_face(&edge, &f) {
                                TypeOfConcavity::FreeBound
                            } else {
                                TypeOfConcavity::Other
                            };
                            li.push(Interval::new(u1, u2, ty));
                        }
                    }
                    self.map_edge_type.insert(ek, li);
                }
            }
            exp.next();
        }

        self.done = true;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn edge_type(&self, edge: &Edge) -> &[Interval] {
        self.map_edge_type
            .get(&ShapeKey(edge.as_shape().clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn edges_of_vertex(&self, v: &Vertex, ty: TypeOfConcavity) -> Vec<Shape> {
        let mut out = Vec::new();
        for es in self.ancestors_of(v.as_shape()) {
            if let Ok(e) = Edge::try_from(es.clone()) {
                let intervals = self.edge_type(&e);
                if !intervals.is_empty() {
                    let (v1, v2) = top_exp::vertices(&e, false);
                    if !v1.is_null() && v1.is_same(v.as_shape()) && intervals.last().unwrap().kind() == ty
                    {
                        out.push(es.clone());
                    }
                    if !v2.is_null() && v2.is_same(v.as_shape()) && intervals.first().unwrap().kind() == ty
                    {
                        out.push(es.clone());
                    }
                }
            }
        }
        out
    }

    pub fn edges_of_face(&self, f: &Face, ty: TypeOfConcavity) -> Vec<Shape> {
        let mut out = Vec::new();
        let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            if let Ok(e) = Edge::try_from(exp.current().clone()) {
                for inter in self.edge_type(&e) {
                    if inter.kind() == ty {
                        out.push(exp.current().clone());
                    }
                }
            }
            exp.next();
        }
        out
    }

    pub fn tangent_edges(&self, edge: &Edge, vertex: &Vertex) -> Vec<Shape> {
        let mut out = Vec::new();
        let Ok(u_ref) = bt::parameter(vertex, edge) else {
            return out;
        };
        let Ok((Some(c_ref), f_ref, l_ref)) = bt::curve_transformed(edge) else {
            return out;
        };
        let Ok(ca_ref) = GeomAdaptorCurve::with_bounds(&c_ref, f_ref, l_ref) else {
            return out;
        };
        let Ok(mut v_ref) = ca_ref.dn(u_ref, 1) else {
            return out;
        };
        correct_orientation_of_tangent(&mut v_ref, vertex, edge);
        let gp_res = occt_gp::gp::resolution();
        if v_ref.square_magnitude() < gp_res {
            return out;
        }
        for es in self.ancestors_of(vertex.as_shape()) {
            if es.is_same(edge.as_shape()) {
                continue;
            }
            if let Ok(cur_e) = Edge::try_from(es.clone()) {
                let Ok(u) = bt::parameter(vertex, &cur_e) else {
                    continue;
                };
                let Ok((Some(c), f, l)) = bt::curve_transformed(&cur_e) else {
                    continue;
                };
                let Ok(ca) = GeomAdaptorCurve::with_bounds(&c, f, l) else {
                    continue;
                };
                let Ok(mut v) = ca.dn(u, 1) else {
                    continue;
                };
                correct_orientation_of_tangent(&mut v, vertex, &cur_e);
                if v.square_magnitude() < gp_res {
                    continue;
                }
                if v.is_opposite(&v_ref, self.angle).unwrap_or(false) {
                    out.push(es.clone());
                }
            }
        }
        out
    }

    pub fn has_ancestor(&self, s: &Shape) -> bool {
        self.ancestors.contains_key(&ShapeKey(s.clone()))
    }

    pub fn ancestors_of(&self, s: &Shape) -> &[Shape] {
        self.ancestors
            .get(&ShapeKey(s.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn explode(&self, ty: TypeOfConcavity) -> Vec<Compound> {
        let mut list = Vec::new();
        let mut visited = HashSet::new();
        let bb = Builder;
        let mut exp = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp.more() {
            let fk = ShapeKey(exp.current().clone());
            if visited.insert(fk) {
                if let Ok(face) = Face::try_from(exp.current().clone()) {
                    let co = bb.make_compound();
                    let _ = bb.add(co.as_shape(), face.as_shape());
                    self.add_faces(&face, &co, &mut visited, ty);
                    list.push(co);
                }
            }
            exp.next();
        }
        list
    }

    pub fn explode_two(&self, t1: TypeOfConcavity, t2: TypeOfConcavity) -> Vec<Compound> {
        let mut list = Vec::new();
        let mut visited = HashSet::new();
        let bb = Builder;
        let mut exp = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp.more() {
            let fk = ShapeKey(exp.current().clone());
            if visited.insert(fk) {
                if let Ok(face) = Face::try_from(exp.current().clone()) {
                    let co = bb.make_compound();
                    let _ = bb.add(co.as_shape(), face.as_shape());
                    self.add_faces_two(&face, &co, &mut visited, t1, t2);
                    list.push(co);
                }
            }
            exp.next();
        }
        list
    }

    pub fn add_faces(
        &self,
        face: &Face,
        co: &Compound,
        visited: &mut HashSet<ShapeKey>,
        ty: TypeOfConcavity,
    ) {
        let bb = Builder;
        let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            if let Ok(e) = Edge::try_from(exp.current().clone()) {
                let intervals = self.edge_type(&e);
                if intervals.iter().any(|i| i.kind() == ty) {
                    for fs in self.ancestors_of(e.as_shape()) {
                        let fk = ShapeKey(fs.clone());
                        if visited.insert(fk) {
                            let _ = bb.add(co.as_shape(), fs);
                            if let Ok(nf) = Face::try_from(fs.clone()) {
                                self.add_faces(&nf, co, visited, ty);
                            }
                        }
                    }
                }
            }
            exp.next();
        }
    }

    pub fn add_faces_two(
        &self,
        face: &Face,
        co: &Compound,
        visited: &mut HashSet<ShapeKey>,
        t1: TypeOfConcavity,
        t2: TypeOfConcavity,
    ) {
        let bb = Builder;
        let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            if let Ok(e) = Edge::try_from(exp.current().clone()) {
                let intervals = self.edge_type(&e);
                if intervals.iter().any(|i| i.kind() == t1 || i.kind() == t2) {
                    for fs in self.ancestors_of(e.as_shape()) {
                        let fk = ShapeKey(fs.clone());
                        if visited.insert(fk) {
                            let _ = bb.add(co.as_shape(), fs);
                            if let Ok(nf) = Face::try_from(fs.clone()) {
                                self.add_faces_two(&nf, co, visited, t1, t2);
                            }
                        }
                    }
                }
            }
            exp.next();
        }
    }

    pub fn new_faces(&self) -> &[Shape] {
        &self.new_faces
    }

    pub fn generated(&self, s: &Shape) -> Option<&Shape> {
        self.generated.get(&ShapeKey(s.clone()))
    }

    pub fn has_generated(&self, s: &Shape) -> bool {
        self.generated.contains_key(&ShapeKey(s.clone()))
    }

    pub fn edge_replacement(&self, f: &Face, e: &Edge) -> Shape {
        if let Some(map) = self.replacement.get(&ShapeKey(f.as_shape().clone())) {
            if let Some(rep) = map.get(&ShapeKey(e.as_shape().clone())) {
                return rep.clone();
            }
        }
        e.as_shape().clone()
    }

    pub fn descendants(&mut self, s: &Shape, update: bool) -> &[Shape] {
        if self.descendants.is_empty() || update {
            self.descendants.clear();
            for idx in 0..self.ancestors.len() {
                let (ss_key, la) = self.ancestors.get_index(idx).unwrap();
                for sa in la {
                    let list = self.descendants.entry(ShapeKey(sa.clone())).or_default();
                    if !list.iter().any(|x| x.is_same(&ss_key.0)) {
                        list.push(ss_key.0.clone());
                    }
                }
            }
        }
        self.descendants
            .get(&ShapeKey(s.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }
}

fn correct_orientation_of_tangent(tang_vec: &mut Vec3, vertex: &Vertex, edge: &Edge) {
    let v_last = top_exp::last_vertex(edge, false);
    if !v_last.is_null() && vertex.is_same(v_last.as_shape()) {
        tang_vec.reverse();
    }
}

/// Convenience helper: compute outward face normal at the midpoint of an edge using `occt-bop`.
#[allow(dead_code)]
pub(crate) fn normal_to_face_on_edge(
    edge: &Edge,
    face: &Face,
) -> Option<occt_gp::Dir> {
    let Ok(Some(surf)) = bt::surface_transformed(face) else {
        return None;
    };
    let (Some(c2d), f, l, _) = bt::curve_on_surface(edge, face) else {
        return None;
    };
    let u = 0.5 * (f + l);
    let p2d = c2d.value(u).ok()?;
    let ga = GeomAdaptorSurface::new(&surf).ok()?;
    let d1 = ga.d1(p2d.x(), p2d.y()).ok()?;
    let mut n = d1.d1u.crossed(&d1.d1v);
    if n.square_magnitude() <= precision::confusion() * precision::confusion() {
        return None;
    }
    if face.orientation() == Orientation::Reversed {
        n.reverse();
    }
    occt_gp::Dir::from_vec(n).ok()
}

/// Convenience helper: check if a list of shapes forms connected blocks via `occt-bop`.
#[allow(dead_code)]
pub(crate) fn make_connexity_blocks_shapes(
    shapes: &Shape,
    ta: ShapeEnum,
    te: ShapeEnum,
) -> Vec<Vec<Shape>> {
    let (blocks, _) = bop_tools::make_connexity_blocks_raw(shapes, ta, te);
    blocks
}

#[allow(dead_code)]
fn _keep_arc_used(_: Arc<()>) {}
