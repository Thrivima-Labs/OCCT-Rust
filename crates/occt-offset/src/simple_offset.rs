//! Port of `BRepOffset_SimpleOffset.hxx` / `BRepOffset_SimpleOffset.cxx`.
//!
//! Topology-preserving simple offset modification without surface intersection.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bop::{IndexedDataMap, ShapeKey};
use occt_brepadaptor::curve::CurveAdaptor;
use occt_brepadaptor::curve_on_surface::CurveOnSurface;
use occt_brepadaptor::surface::SurfaceAdaptor;
use occt_brepbuilder::MakeEdge;
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_brepbuilder2::modifier::{Modification, NewSurface};
use occt_check::validate_edge::ValidateEdge;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, HCurve, HSurface};
use occt_gp::{Pnt, XYZ};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Vertex};

use crate::brep_offset;

#[derive(Clone)]
struct NewFaceData {
    offset_s: HSurface,
    loc: Location,
    tol: f64,
    rev_wires: bool,
    rev_face: bool,
}

#[derive(Clone)]
struct NewEdgeData {
    offset_c: Option<HCurve>,
    loc: Location,
    tol: f64,
}

#[derive(Clone)]
struct NewVertexData {
    pnt: Pnt,
    tol: f64,
}

/// Port of `BRepOffset_SimpleOffset`.
pub struct SimpleOffset {
    face_info: HashMap<ShapeKey, NewFaceData>,
    edge_info: HashMap<ShapeKey, NewEdgeData>,
    vertex_info: HashMap<ShapeKey, NewVertexData>,
    offset_value: f64,
    tolerance: f64,
}

impl SimpleOffset {
    pub fn new(input_shape: &Shape, offset_value: f64, tolerance: f64) -> Self {
        let mut s = Self {
            face_info: HashMap::new(),
            edge_info: HashMap::new(),
            vertex_info: HashMap::new(),
            offset_value,
            tolerance,
        };
        s.fill_offset_data(input_shape);
        s
    }

    fn fill_offset_data(&mut self, shape: &Shape) {
        self.face_info.clear();
        self.edge_info.clear();
        self.vertex_info.clear();

        let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(face) = Face::try_from(exp_f.current().clone()) {
                self.fill_face_data(&face);
            }
            exp_f.next();
        }

        let mut edge_face_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        map_shapes_and_ancestors(shape, ShapeEnum::Edge, ShapeEnum::Face, &mut edge_face_map);
        for idx in 0..edge_face_map.len() {
            let (ek, faces) = edge_face_map.get_index(idx).unwrap();
            if let Ok(edge) = Edge::try_from(ek.0.clone()) {
                self.fill_edge_data(&edge, faces);
            }
        }

        let mut vertex_edge_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        map_shapes_and_ancestors(
            shape,
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
            &mut vertex_edge_map,
        );
        for idx in 0..vertex_edge_map.len() {
            let (vk, edges) = vertex_edge_map.get_index(idx).unwrap();
            if let Ok(vertex) = Vertex::try_from(vk.0.clone()) {
                self.fill_vertex_data(&vertex, edges);
            }
        }
    }

    fn fill_face_data(&mut self, face: &Face) {
        let (Some(surf), _loc) = bt::surface(face) else {
            return;
        };
        let surf = brep_offset::collapse_singularities(&surf, face, self.tolerance);
        let mult = if face.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let Ok((offset_s, _status)) =
            brep_offset::surface(&surf, mult * self.offset_value, true)
        else {
            return;
        };
        let nfd = NewFaceData {
            offset_s,
            loc: Location::default(),
            tol: bt::tolerance_face(face),
            rev_wires: false,
            rev_face: false,
        };
        self.face_info.insert(ShapeKey(face.as_shape().clone()), nfd);
    }

    fn fill_edge_data(&mut self, edge: &Edge, faces: &[Shape]) {
        if faces.is_empty() {
            return;
        }
        let Ok(first_face) = Face::try_from(faces[0].clone()) else {
            return;
        };
        let Some(nfd) = self.face_info.get(&ShapeKey(first_face.as_shape().clone())) else {
            return;
        };
        let offset_surf = Arc::clone(&nfd.offset_s);

        let (c2d_opt, f, l, _) = bt::curve_on_surface(edge, &first_face);
        let Some(c2d) = c2d_opt else {
            return;
        };

        let Ok(me) = MakeEdge::pcurve_params(&c2d, &offset_surf, f, l) else {
            return;
        };
        let Ok(new_edge) = me.edge() else {
            return;
        };

        let tol = max_vertex_tolerance(edge.as_shape());
        let _ = build_curves3d(new_edge.as_shape(), tol, Continuity::C1, 14, 16);

        let (offset_c, loc, _, _) = bt::curve(new_edge);
        let mut edge_tol = 0.0f64;

        if let Some(ref c3d) = offset_c {
            for fshape in faces {
                let Ok(cur_face) = Face::try_from(fshape.clone()) else {
                    continue;
                };
                let Some(cur_nfd) = self.face_info.get(&ShapeKey(cur_face.as_shape().clone()))
                else {
                    continue;
                };
                let (c2d_cur_opt, cf, cl, _) = bt::curve_on_surface(edge, &cur_face);
                let Some(c2d_cur) = c2d_cur_opt else {
                    continue;
                };
                let Ok(c2d_ad) = Geom2dAdaptorCurve::with_bounds(&c2d_cur, cf, cl) else {
                    continue;
                };
                let Ok(ga_surf) = GeomAdaptorSurface::new(&cur_nfd.offset_s) else {
                    continue;
                };
                let Ok(cos) =
                    CurveOnSurface::new(c2d_ad.into(), SurfaceAdaptor::Geom(ga_surf))
                else {
                    continue;
                };
                let Ok(c3d_ad) = GeomAdaptorCurve::with_bounds(c3d, cf, cl) else {
                    continue;
                };
                let c3d_wrap = CurveAdaptor::Geom(c3d_ad);
                let mut ve = ValidateEdge::new(&c3d_wrap, &cos, true);
                if ve.process().is_ok() && ve.is_done() {
                    edge_tol = edge_tol.max(ve.get_max_distance());
                }
            }
        }

        let ned = NewEdgeData {
            offset_c,
            loc,
            tol: bt::tolerance_edge(new_edge).max(edge_tol),
        };
        self.edge_info.insert(ShapeKey(edge.as_shape().clone()), ned);
    }

    fn fill_vertex_data(&mut self, vertex: &Vertex, edges: &[Shape]) {
        if edges.is_empty() {
            return;
        }
        let curr_pnt = bt::pnt(vertex);
        let mut offset_pnts: Vec<Pnt> = Vec::new();
        let mut max_edge_tol = 0.0f64;

        for eshape in edges {
            let Ok(edge) = Edge::try_from(eshape.clone()) else {
                continue;
            };
            let Some(ned) = self.edge_info.get(&ShapeKey(edge.as_shape().clone())) else {
                continue;
            };
            let (c3d_opt, _l, f, l) = bt::curve(&edge);
            let Some(c3d) = c3d_opt else {
                continue;
            };
            let (Ok(pnt_f), Ok(pnt_l)) = (c3d.value(f), c3d.value(l)) else {
                continue;
            };
            let sq_f = pnt_f.square_distance(&curr_pnt);
            let sq_l = pnt_l.square_distance(&curr_pnt);
            let (min_par, max_par) = if sq_l < sq_f { (l, f) } else { (f, l) };

            if let Some(ref off_c) = ned.offset_c {
                if let Ok(off_p) = off_c.value(min_par) {
                    offset_pnts.push(off_p);
                }
                let (v1, v2) = top_exp::vertices(&edge, false);
                if !v1.is_null() && !v2.is_null() && v1.is_same(&v2) {
                    if let Ok(off_p_last) = off_c.value(max_par) {
                        offset_pnts.push(off_p_last);
                    }
                }
            }
            max_edge_tol = max_edge_tol.max(ned.tol);
        }

        if offset_pnts.is_empty() {
            return;
        }

        let mut sum = XYZ::default();
        for p in &offset_pnts {
            sum += p.xyz();
        }
        let center = Pnt::from_xyz(sum.divided(offset_pnts.len() as f64));

        let mut sq_max_dist = 0.0f64;
        for p in &offset_pnts {
            let d2 = center.square_distance(p);
            if d2 > sq_max_dist {
                sq_max_dist = d2;
            }
        }

        let res_tol = max_edge_tol.max(sq_max_dist.sqrt());
        let mult_coeff = 1.001;
        self.vertex_info.insert(
            ShapeKey(vertex.as_shape().clone()),
            NewVertexData {
                pnt: center,
                tol: res_tol * mult_coeff,
            },
        );
    }
}

impl Modification for SimpleOffset {
    fn new_surface(&self, f: &Face) -> occt_brepbuilder2::Result<Option<NewSurface>> {
        let Some(nfd) = self.face_info.get(&ShapeKey(f.as_shape().clone())) else {
            return Ok(None);
        };
        Ok(Some(NewSurface {
            surface: Some(Arc::clone(&nfd.offset_s)),
            loc: nfd.loc.clone(),
            tol: nfd.tol,
            rev_wires: nfd.rev_wires,
            rev_face: nfd.rev_face,
        }))
    }

    fn new_curve(
        &self,
        e: &Edge,
    ) -> occt_brepbuilder2::Result<Option<(Option<HCurve>, Location, f64)>> {
        let Some(ned) = self.edge_info.get(&ShapeKey(e.as_shape().clone())) else {
            return Ok(None);
        };
        Ok(Some((ned.offset_c.clone(), ned.loc.clone(), ned.tol)))
    }

    fn new_point(&self, v: &Vertex) -> occt_brepbuilder2::Result<Option<(Pnt, f64)>> {
        let Some(nvd) = self.vertex_info.get(&ShapeKey(v.as_shape().clone())) else {
            return Ok(None);
        };
        Ok(Some((nvd.pnt, nvd.tol)))
    }

    fn new_curve2d(
        &self,
        e: &Edge,
        f: &Face,
        _new_e: &Edge,
        _new_f: Option<&Face>,
    ) -> occt_brepbuilder2::Result<Option<(Option<occt_geom::geom2d::HCurve2d>, f64)>> {
        let (c2d, _, _, _) = bt::curve_on_surface(e, f);
        let mut tol = bt::tolerance_edge(e);
        if let Some(ned) = self.edge_info.get(&ShapeKey(e.as_shape().clone())) {
            tol = ned.tol;
        }
        Ok(Some((c2d, tol)))
    }

    fn new_parameter(&self, v: &Vertex, e: &Edge) -> occt_brepbuilder2::Result<Option<(f64, f64)>> {
        let p = bt::parameter(v, e).unwrap_or(0.0);
        let mut tol = bt::tolerance_vertex(v);
        if let Some(nvd) = self.vertex_info.get(&ShapeKey(v.as_shape().clone())) {
            tol = nvd.tol;
        }
        Ok(Some((p, tol)))
    }

    fn continuity(
        &self,
        e: &Edge,
        f1: &Face,
        f2: &Face,
        _new_e: &Edge,
        _new_f1: &Face,
        _new_f2: &Face,
    ) -> occt_brepbuilder2::Result<Continuity> {
        Ok(bt::continuity_faces(e, f1, f2))
    }
}

/// Helper equivalent to `TopExp::MapShapesAndAncestors`.
pub(crate) fn map_shapes_and_ancestors(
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
            out.entry_or_default(k).push(anc.clone());
            exp_s.next();
        }
        exp_a.next();
    }
}

/// Helper equivalent to `BRep_Tool::MaxTolerance(shape, TopAbs_VERTEX)`.
pub(crate) fn max_vertex_tolerance(shape: &Shape) -> f64 {
    let mut max_tol = 0.0f64;
    let mut exp = Explorer::find(shape, ShapeEnum::Vertex);
    while exp.more() {
        if let Ok(v) = Vertex::try_from(exp.current().clone()) {
            max_tol = max_tol.max(bt::tolerance_vertex(&v));
        }
        exp.next();
    }
    max_tol
}
