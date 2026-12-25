//! Port of `BRepOffset_MakeSimpleOffset.hxx` / `BRepOffset_MakeSimpleOffset.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{IndexedDataMap, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_brepbuilder2::modifier::Modifier;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_geom::adaptor::CurveType;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, Line2d};
use occt_geom::{
    ConicalSurface, Curve, CylindricalSurface, Geom2dAdaptorCurve, GeomAdaptorSurface, GeomSurface, HSurface, Surface,
    TrimmedCurve,
};
use occt_geomfill::profiler::GeomFillGenerator;
use occt_gp::{precision, Ax3, Dir, Dir2d, Pnt, Pnt2d, Vec3};
use occt_sewing::Quilt;
use occt_shapeanalysis::shape_analysis::FreeBounds;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{
    top_exp, Builder, Compound, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum,
    Shell, Solid, Vertex, Wire,
};

use crate::error::SimpleOffsetStatus;
use crate::shape_maps::oriented_clone;
use crate::simple_offset::{map_shapes_and_ancestors, max_vertex_tolerance, SimpleOffset};

/// Port of `BRepOffset_MakeSimpleOffset`.
pub struct MakeSimpleOffset {
    input_shape: Shape,
    offset_value: f64,
    tolerance: f64,
    is_build_solid: bool,
    max_angle: f64,
    error: SimpleOffsetStatus,
    is_done: bool,
    map_ve: HashMap<ShapeKey, Edge>,
    builder: Option<Modifier>,
    reshape: ShapeBuildReShape,
    res_shape: Shape,
}

impl Default for MakeSimpleOffset {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeSimpleOffset {
    pub fn new() -> Self {
        Self {
            input_shape: Shape::default(),
            offset_value: 0.0,
            tolerance: precision::confusion(),
            is_build_solid: false,
            max_angle: 0.0,
            error: SimpleOffsetStatus::Ok,
            is_done: false,
            map_ve: HashMap::new(),
            builder: None,
            reshape: ShapeBuildReShape::new(),
            res_shape: Shape::default(),
        }
    }

    pub fn from_shape_offset(input_shape: &Shape, offset_value: f64) -> Self {
        let mut s = Self::new();
        s.initialize(input_shape, offset_value);
        s
    }

    pub fn initialize(&mut self, input_shape: &Shape, offset_value: f64) {
        self.input_shape = input_shape.clone();
        self.offset_value = offset_value;
        self.clear();
    }

    pub fn clear(&mut self) {
        self.is_done = false;
        self.error = SimpleOffsetStatus::Ok;
        self.max_angle = 0.0;
        self.map_ve.clear();
        self.reshape.clear();
        self.builder = None;
        self.res_shape = Shape::default();
    }

    pub fn get_error(&self) -> SimpleOffsetStatus {
        self.error
    }

    pub fn get_error_message(&self) -> &'static str {
        self.error.message()
    }

    pub fn get_build_solid_flag(&self) -> bool {
        self.is_build_solid
    }

    pub fn set_build_solid_flag(&mut self, flag: bool) {
        self.is_build_solid = flag;
    }

    pub fn get_offset_value(&self) -> f64 {
        self.offset_value
    }

    pub fn set_offset_value(&mut self, v: f64) {
        self.offset_value = v;
    }

    pub fn get_tolerance(&self) -> f64 {
        self.tolerance
    }

    pub fn set_tolerance(&mut self, v: f64) {
        self.tolerance = v;
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn get_result_shape(&self) -> &Shape {
        &self.res_shape
    }

    pub fn get_safe_offset(&mut self, expected_tol: f64) -> f64 {
        if self.input_shape.is_null() {
            return 0.0;
        }
        if self.max_angle == 0.0 {
            self.compute_max_angle();
        }
        let max_tol = max_vertex_tolerance(&self.input_shape);
        if self.max_angle == 0.0 {
            return f64::INFINITY;
        }
        ((expected_tol - max_tol) / (2.0 * self.max_angle)).max(0.0)
    }

    pub fn perform(&mut self) {
        self.clear();
        if self.input_shape.is_null() {
            self.error = SimpleOffsetStatus::NullInputShape;
            return;
        }
        if self.max_angle == 0.0 {
            self.compute_max_angle();
        }
        let mut modifier = Modifier::new(&self.input_shape);
        let mapper = SimpleOffset::new(&self.input_shape, self.offset_value, self.tolerance);
        if modifier.perform(&mapper).is_err() || !modifier.is_done() {
            self.error = SimpleOffsetStatus::ErrorOffsetComputation;
            return;
        }
        let Ok(res) = modifier.modified_shape(&self.input_shape) else {
            self.error = SimpleOffsetStatus::ErrorOffsetComputation;
            return;
        };
        self.res_shape = res.clone();

        // Preserve degenerated flag on degenerated edges.
        let mut exp_e = Explorer::find(&self.input_shape, ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(curr_edge) = Edge::try_from(exp_e.current().clone()) {
                if bt::degenerated(&curr_edge) {
                    if let Ok(mod_s) = modifier.modified_shape(curr_edge.as_shape()) {
                        if let Ok(mod_e) = Edge::try_from(mod_s.clone()) {
                            let bb = Builder;
                            let _ = bb.degenerated(&mod_e, true);
                        }
                    }
                }
            }
            exp_e.next();
        }

        self.builder = Some(modifier);

        if self.is_build_solid && !self.build_missing_walls() {
            return;
        }

        self.is_done = true;
    }

    fn compute_max_angle(&mut self) {
        let mut res_angle = 0.0f64;
        compute_max_angle_on_shape(&self.input_shape, &mut res_angle);
        self.max_angle = res_angle;
    }

    fn build_missing_walls(&mut self) -> bool {
        let bb = Builder;
        let new_faces = bb.make_compound();
        // ShapeAnalysis_FreeBounds aFB(myInputShape): the shared-edge constructor with its defaults
        // (splitclosed = false, splitopen = true, checkinternaledges = false), not the sewing one.
        let fb = FreeBounds::from_shape_shared(&self.input_shape, false, true, false);
        let free_wires = fb.get_closed_wires();
        let free_wires_empty = !Explorer::find(free_wires.as_shape(), ShapeEnum::Edge).more();

        let mut exp_cw = Explorer::find(free_wires.as_shape(), ShapeEnum::Wire);
        while exp_cw.more() {
            if let Ok(cur_wire) = Wire::try_from(exp_cw.current().clone()) {
                let mut exp_we = Explorer::find(cur_wire.as_shape(), ShapeEnum::Edge);
                while exp_we.more() {
                    if let Ok(cur_edge) = Edge::try_from(exp_we.current().clone()) {
                        match self.build_wall_face(&cur_edge) {
                            Some(new_face) => {
                                let _ = bb.add(new_faces.as_shape(), new_face.as_shape());
                            }
                            None => {
                                self.error = SimpleOffsetStatus::ErrorWallFaceComputation;
                                return false;
                            }
                        }
                    }
                    exp_we.next();
                }
            }
            exp_cw.next();
        }

        // Update edges from wall faces.
        let mut sfe = ShapeFixEdge::new();
        sfe.set_context(Some(self.reshape.clone()));
        let mut exp_ce = Explorer::find(new_faces.as_shape(), ShapeEnum::Edge);
        while exp_ce.more() {
            if let Ok(curr_edge) = Edge::try_from(exp_ce.current().clone()) {
                sfe.fix_same_parameter(&curr_edge, precision::confusion());
            }
            exp_ce.next();
        }
        if let Some(ctx) = sfe.context() {
            self.reshape = ctx.clone();
        }

        // Combine old faces, offset faces, and wall faces.
        let res_compound: Compound = bb.make_compound();
        let mut exp_sf = Explorer::find(&self.input_shape, ShapeEnum::Face);
        while exp_sf.more() {
            let _ = bb.add(res_compound.as_shape(), exp_sf.current());
            exp_sf.next();
        }
        let mut exp_rf = Explorer::find(&self.res_shape, ShapeEnum::Face);
        while exp_rf.more() {
            let _ = bb.add(res_compound.as_shape(), exp_rf.current());
            exp_rf.next();
        }
        let mut exp_cf = Explorer::find(new_faces.as_shape(), ShapeEnum::Face);
        while exp_cf.more() {
            let _ = bb.add(res_compound.as_shape(), exp_cf.current());
            exp_cf.next();
        }

        let applied = self
            .reshape
            .apply(res_compound.as_shape(), ShapeEnum::Shape);

        let mut quilt = Quilt::new();
        if quilt.add(&applied).is_err() {
            self.error = SimpleOffsetStatus::ErrorInvalidNbShells;
            return false;
        }
        let Ok(shells) = quilt.shells() else {
            self.error = SimpleOffsetStatus::ErrorInvalidNbShells;
            return false;
        };

        if free_wires_empty {
            if let Some(solid) = closed_shells_solid(&shells) {
                self.res_shape = solid;
                return true;
            }
        }

        let mut res_shell: Option<Shell> = None;
        let mut exp_sh = Explorer::find(&shells, ShapeEnum::Shell);
        while exp_sh.more() {
            if res_shell.is_some() {
                self.error = SimpleOffsetStatus::ErrorInvalidNbShells;
                return false;
            }
            res_shell = Shell::try_from(exp_sh.current().clone()).ok();
            exp_sh.next();
        }
        let Some(shell) = res_shell else {
            self.error = SimpleOffsetStatus::ErrorNonClosedShell;
            return false;
        };
        if !bt::is_closed(shell.as_shape()) {
            self.error = SimpleOffsetStatus::ErrorNonClosedShell;
            return false;
        }

        let res_solid: Solid = bb.make_solid();
        let _ = bb.add(res_solid.as_shape(), shell.as_shape());
        self.res_shape = res_solid.as_shape().clone();
        true
    }

    fn build_wall_face(&mut self, orig_edge: &Edge) -> Option<Face> {
        let modifier = self.builder.as_ref()?;
        let new_edge_shape = modifier.modified_shape(orig_edge.as_shape()).ok()?;
        let new_edge = Edge::try_from(oriented_clone(new_edge_shape, Orientation::Reversed)).ok()?;
        let (new_v1, new_v2) = top_exp::vertices(&new_edge, false);

        let orig_copy =
            Edge::try_from(oriented_clone(orig_edge.as_shape(), Orientation::Forward)).ok()?;
        let (v1, v2) = top_exp::vertices(&orig_copy, false);

        let fwd_v1 = Vertex::try_from(oriented_clone(v1.as_shape(), Orientation::Forward)).ok()?;
        let fwd_v2 = Vertex::try_from(oriented_clone(v2.as_shape(), Orientation::Forward)).ok()?;

        let k2 = ShapeKey(fwd_v2.as_shape().clone());
        let wall1 = if let Some(existing) = self.map_ve.get(&k2) {
            existing.clone()
        } else {
            let v2_f =
                Vertex::try_from(oriented_clone(v2.as_shape(), Orientation::Forward)).ok()?;
            let nv2_r =
                Vertex::try_from(oriented_clone(new_v2.as_shape(), Orientation::Reversed)).ok()?;
            let me = MakeEdge::from_vertices(&v2_f, &nv2_r).ok()?;
            let e = me.edge().ok()?.clone();
            self.map_ve.insert(k2, e.clone());
            e
        };

        let k1 = ShapeKey(fwd_v1.as_shape().clone());
        let wall2 = if let Some(existing) = self.map_ve.get(&k1) {
            Edge::try_from(oriented_clone(existing.as_shape(), Orientation::Reversed)).ok()?
        } else {
            let v1_f =
                Vertex::try_from(oriented_clone(v1.as_shape(), Orientation::Forward)).ok()?;
            let nv1_r =
                Vertex::try_from(oriented_clone(new_v1.as_shape(), Orientation::Reversed)).ok()?;
            let me = MakeEdge::from_vertices(&v1_f, &nv1_r).ok()?;
            let e = me.edge().ok()?.clone();
            self.map_ve.insert(k1, e.clone());
            Edge::try_from(oriented_clone(e.as_shape(), Orientation::Reversed)).ok()?
        };

        let bb = Builder;
        let wire = bb.make_wire();
        let _ = bb.add(wire.as_shape(), orig_copy.as_shape());
        let _ = bb.add(wire.as_shape(), wall1.as_shape());
        let _ = bb.add(wire.as_shape(), new_edge.as_shape());
        let _ = bb.add(wire.as_shape(), wall2.as_shape());

        let _ = build_curves3d(wire.as_shape(), precision::confusion(), Continuity::C1, 14, 16);

        if let Ok((_, Some(face))) =
            occt_brepbuilder2::find_surface::make_face_wire(&wire, true)
        {
            return Some(face);
        }

        if let Some(face) = coaxial_circle_wall(&orig_copy, &new_edge, &wall1, &wall2, &wire) {
            return Some(face);
        }

        // Fallback: ruled surface via GeomFill_Generator.
        let (ec, fpar, lpar) = bt::curve_transformed(orig_edge).ok()?;
        let (oc, fpar_oe, lpar_oe) = bt::curve_transformed(&new_edge).ok()?;
        let (ec, oc) = (ec?, oc?);
        let tr_e = Arc::new(Curve::Trimmed(
            TrimmedCurve::with_defaults(ec, fpar, lpar).ok()?,
        ));
        let tr_o = Arc::new(Curve::Trimmed(
            TrimmedCurve::with_defaults(oc, fpar_oe, lpar_oe).ok()?,
        ));

        let mut gen = GeomFillGenerator::new();
        gen.add_curve(&tr_e).ok()?;
        gen.add_curve(&tr_o).ok()?;
        gen.perform(precision::p_confusion()).ok()?;
        let bs = gen.surface()?.clone();
        let surf = Arc::new(Surface::BSpline(bs));
        let (uf, ul, vf, vl) = surf.bounds();
        let loc = Location::default();
        let tol = precision::confusion();

        let edge_line2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, vf), Dir2d::DX)));
        let _ = bb.update_edge_pcurve(orig_edge, Some(edge_line2d), Some(&surf), &loc, tol);

        let oe_line2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, vl), Dir2d::DX)));
        let _ = bb.update_edge_pcurve(&new_edge, Some(oe_line2d), Some(&surf), &loc, tol);

        let line2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(ul, 0.0), Dir2d::DY)));
        let line2d2 = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uf, 0.0), Dir2d::DY)));

        if wall1.is_same(wall2.as_shape()) {
            let _ = bb.update_edge_pcurves(
                &wall1,
                Some(line2d),
                Some(line2d2),
                Some(&surf),
                &loc,
                tol,
            );
            if let Ok(iso) = surf.u_iso(uf) {
                let _ = bb.update_edge_curve(&wall1, Some(Arc::new(iso)), &loc, tol);
            }
            let _ = bb.range(&wall1, vf, vl, false);
        } else {
            let _ = bb.same_parameter(&wall1, false);
            let _ = bb.same_range(&wall1, false);
            let _ = bb.same_parameter(&wall2, false);
            let _ = bb.same_range(&wall2, false);
            let _ = bb.update_edge_pcurve(&wall1, Some(line2d), Some(&surf), &loc, tol);
            let _ = bb.range_on_surface(&wall1, Some(&surf), &loc, vf, vl);
            let _ = bb.update_edge_pcurve(&wall2, Some(line2d2), Some(&surf), &loc, tol);
            let _ = bb.range_on_surface(&wall2, Some(&surf), &loc, vf, vl);
            if let Ok(iso1) = surf.u_iso(ul) {
                let _ = bb.update_edge_curve(&wall1, Some(Arc::new(iso1)), &loc, tol);
            }
            let _ = bb.range(&wall1, vf, vl, true);
            if let Ok(iso2) = surf.u_iso(uf) {
                let _ = bb.update_edge_curve(&wall2, Some(Arc::new(iso2)), &loc, tol);
            }
            let _ = bb.range(&wall2, vf, vl, true);
        }

        MakeFace::surface_wire(&surf, &wire, true)
            .ok()?
            .face_result()
            .ok()
            .cloned()
    }

    pub fn generated(&mut self, shape: &Shape) -> Shape {
        let Some(ref builder) = self.builder else {
            return Shape::default();
        };
        let Ok(res) = builder.modified_shape(shape) else {
            return Shape::default();
        };
        if res.is_null() {
            return res.clone();
        }
        self.reshape.apply(res, ShapeEnum::Shape)
    }

    pub fn modified(&mut self, shape: &Shape) -> Shape {
        match self.reshape.base_mut().status(shape, false) {
            Ok((st, res)) if st != 0 => res,
            _ => Shape::default(),
        }
    }
}

fn tgtfaces(edge: &Edge, f1: &Face, f2: &Face, couture: bool, res_angle: &mut f64) {
    let (Some(c2d_1), f1_u, l1_u, _) = bt::curve_on_surface(edge, f1) else {
        return;
    };
    let (Some(_), _, _, _) = bt::curve_on_surface(edge, f2) else {
        return;
    };
    let (Some(s1), _) = bt::surface(f1) else {
        return;
    };
    let Ok(hs1) = GeomAdaptorSurface::new(&s1) else {
        return;
    };
    let hs2 = if couture {
        hs1.clone()
    } else {
        let (Some(s2), _) = bt::surface(f2) else {
            return;
        };
        match GeomAdaptorSurface::new(&s2) {
            Ok(s) => s,
            Err(_) => return,
        }
    };

    let Ok(e2) = Edge::try_from(oriented_clone(
        edge.as_shape(),
        if couture {
            Orientation::Reversed
        } else {
            Orientation::Forward
        },
    )) else {
        return;
    };
    let (Some(c2d_2), _, _, _) = bt::curve_on_surface(&e2, f2) else {
        return;
    };

    let Ok(c2d1) = Geom2dAdaptorCurve::with_bounds(&c2d_1, f1_u, l1_u) else {
        return;
    };
    let Ok(c2d2) = Geom2dAdaptorCurve::with_bounds(&c2d_2, f1_u, l1_u) else {
        return;
    };

    let rev1 = f1.orientation() == Orientation::Reversed;
    let rev2 = f2.orientation() == Orientation::Reversed;
    let (mut f, mut l) = bt::range(edge);
    let eps = (l - f) / 100.0;
    f += eps;
    l -= eps;

    const NB_PNT: usize = 23;
    for i in 0..=NB_PNT {
        let u = f + (l - f) * (i as f64) / (NB_PNT as f64);
        let p1 = match c2d1.value(u) {
            Ok(p) => p,
            Err(_) => continue,
        };
        let d1r = match hs1.d1(p1.x(), p1.y()) {
            Ok(r) => r,
            Err(_) => continue,
        };
        let mut d1: Vec3 = d1r.d1u.crossed(&d1r.d1v);
        let n1 = d1.magnitude();
        if n1 > 1e-12 {
            d1.divide(n1);
        } else {
            continue;
        }
        if rev1 {
            d1.reverse();
        }

        let p2 = match c2d2.value(u) {
            Ok(p) => p,
            Err(_) => continue,
        };
        let d2r = match hs2.d1(p2.x(), p2.y()) {
            Ok(r) => r,
            Err(_) => continue,
        };
        let mut d2: Vec3 = d2r.d1u.crossed(&d2r.d1v);
        let n2 = d2.magnitude();
        if n2 > 1e-12 {
            d2.divide(n2);
        } else {
            continue;
        }
        if rev2 {
            d2.reverse();
        }

        if let Ok(ang) = d1.angle(&d2) {
            *res_angle = res_angle.max(ang);
        }
    }
}

fn compute_max_angle_on_shape(shape: &Shape, res_angle: &mut f64) {
    let mut map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
    map_shapes_and_ancestors(shape, ShapeEnum::Edge, ShapeEnum::Face, &mut map);

    for idx in 0..map.len() {
        let (ek, faces) = map.get_index(idx).unwrap();
        let Ok(e) = Edge::try_from(ek.0.clone()) else {
            continue;
        };
        let mut f1: Option<Face> = None;
        let mut f2: Option<Face> = None;
        let mut found = false;
        let mut couture = false;

        for fs in faces {
            let Ok(f) = Face::try_from(fs.clone()) else {
                continue;
            };
            match &f1 {
                None => f1 = Some(f),
                Some(first) => {
                    if !first.is_same(f.as_shape()) {
                        f2 = Some(f);
                        found = true;
                        break;
                    }
                }
            }
        }

        if !found {
            if let Some(ref first) = f1 {
                let ori_e = e.orientation();
                let mut ex = Explorer::find(first.as_shape(), ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(cur_e) = Edge::try_from(ex.current().clone()) {
                        if e.is_same(cur_e.as_shape()) && ori_e != cur_e.orientation() {
                            found = true;
                            couture = true;
                            f2 = Some(first.clone());
                            break;
                        }
                    }
                    ex.next();
                }
            }
        }

        if found {
            if let (Some(ff1), Some(ff2)) = (f1, f2) {
                if matches!(bt::continuity_faces(&e, &ff1, &ff2), Continuity::C0) {
                    tgtfaces(&e, &ff1, &ff2, couture, res_angle);
                }
            }
        }
    }
}

/// The circle through an edge, its centre, unit normal and radius, when the edge lies on one (to the edge's
/// tolerance, at least Precision::Confusion, over 17 samples).
fn edge_circle(e: &Edge) -> Option<(Pnt, Vec3, f64)> {
    let c = BRepAdaptorCurve::new(e).ok()?;
    let (f, l) = (c.first_parameter(), c.last_parameter());
    let at = |k: f64| c.d0(f + (l - f) * k).ok();
    let (a, b, d) = (at(0.0)?, at(1.0 / 3.0)?, at(2.0 / 3.0)?);
    let (ab, ad) = (Vec3::from_points(&a, &b), Vec3::from_points(&a, &d));
    let n = ab.crossed(&ad);
    let nn = n.square_magnitude();
    if nn <= 1e-24 * ab.square_magnitude() * ad.square_magnitude() {
        return None;
    }
    // the circumcentre of a, b, d: a + (|ad|^2 (n x ab) + |ab|^2 (ad x n)) / (2 |n|^2)
    let w = n.crossed(&ab).multiplied(ad.square_magnitude()).added(&ad.crossed(&n).multiplied(ab.square_magnitude()));
    let centre = a.translated(&w.multiplied(0.5 / nn));
    let r = centre.distance(&a);
    let tol = bt::tolerance_edge(e).max(precision::confusion());
    for k in 0..=16 {
        if (centre.distance(&at(f64::from(k) / 16.0)?) - r).abs() > tol {
            return None;
        }
    }
    Some((centre, n.normalized().ok()?, r))
}

/// A pcurve running from (u0, v) to (u1, v) linearly in the parameter over [first, last].
fn iso_v_pcurve(u0: f64, u1: f64, v: f64, first: f64, last: f64) -> Option<Arc<Curve2d>> {
    let bs = BSplineCurve2d::new(vec![Pnt2d::new(u0, v), Pnt2d::new(u1, v)], vec![first, last], vec![2, 2], 1, false).ok()?;
    Some(Arc::new(Curve2d::BSpline(bs)))
}

/// The wall between an edge and its offset that are arcs of coaxial circles, on the exact cylinder or cone
/// through them, as BRepOffset_MakeOffset::MakeMissingWalls builds it. Not in OCCT's MakeSimpleOffset, which
/// rules a B-spline there (see docs/STATUS.md, "Deliberate departures"). `wire` is `edge`, `wall1` (from the
/// edge's last vertex), `offset` and `wall2`, as oriented in it; `wall1` and `wall2` are one edge when the
/// arcs are whole circles. None where the arcs are not coaxial circles, lie in one plane (that wall is found
/// as a plane before) or are too small for the tolerance.
fn coaxial_circle_wall(edge: &Edge, offset: &Edge, wall1: &Edge, wall2: &Edge, wire: &Wire) -> Option<Face> {
    let tol = precision::confusion();
    let ce = BRepAdaptorCurve::new(edge).ok()?;
    let (c1, n1, r1) = if ce.get_type() == CurveType::Circle {
        let c = ce.circle().ok()?;
        (*c.location(), Vec3::from_dir(c.axis().direction()), c.radius())
    } else {
        edge_circle(edge)?
    };
    let (f, l) = (ce.first_parameter(), ce.last_parameter());
    let (p0, pq, p1) = (ce.d0(f).ok()?, ce.d0(0.75 * f + 0.25 * l).ok()?, ce.d0(l).ok()?);
    // a right-handed frame at the edge's centre, x to its start, z turning it positively (told by its first
    // quarter, at most a quarter turn): u = 0 at its start, growing along it
    let turn = Vec3::from_points(&c1, &p0).crossed(&Vec3::from_points(&c1, &pq)).dot(&n1);
    let z = if turn < 0.0 { n1.reversed() } else { n1 };
    let ax3 = Ax3::new(c1, Dir::from_vec(z).ok()?, Dir::from_vec(Vec3::from_points(&c1, &p0)).ok()?).ok()?;
    // the offset circle through the offset of the edge's start (the end of `wall2`), whose vertices are exact
    // where a circle fitted to the offset curve is not
    let cw2 = BRepAdaptorCurve::new(wall2).ok()?;
    // (a wall's curve runs from the edge to the offset whichever way the wire uses it)
    let q0 = cw2.d0(cw2.last_parameter()).ok()?;
    let d0 = Vec3::from_points(&c1, &q0);
    let h = d0.dot(&z);
    let r2 = d0.added(&z.multiplied(-h)).magnitude();
    if r1.min(r2) <= 1e3 * tol || h.abs() <= tol {
        return None;
    }
    let (xd, yd) = (Vec3::from_dir(ax3.x_direction()), Vec3::from_dir(ax3.y_direction()));
    let angle = |p: &Pnt| {
        let d = Vec3::from_points(&c1, p);
        d.dot(&yd).atan2(d.dot(&xd)).rem_euclid(2.0 * PI)
    };
    // v from the edge (0) to its offset (v2, of the sign of h)
    let (surf, v2) = if (r1 - r2).abs() <= tol {
        (Surface::Cylinder(CylindricalSurface::new(ax3, r1).ok()?), h)
    } else {
        let a = ((r2 - r1) / h).atan();
        (Surface::Cone(ConicalSurface::new(ax3, a, r1).ok()?), (r2 - r1).hypot(h).copysign(h))
    };
    let surf: HSurface = Arc::new(surf);
    let closed = wall1.is_same(wall2.as_shape());
    // the arc's sweep: 2 pi for a whole circle
    let ue = if closed { 2.0 * PI } else { angle(&p1) };
    if ue <= tol {
        return None;
    }
    let co = BRepAdaptorCurve::new(offset).ok()?;
    let (fo, lo) = (co.first_parameter(), co.last_parameter());
    let tol_o = tol.max(bt::tolerance_edge(offset));
    let start = surf.value(0.0, v2).ok()?;
    // the offset's parameter runs the same way as the edge's, or against it: told by where its first quarter
    // ends, since a whole circle starts and ends in one place
    let quarter = angle(&co.d0(0.75 * fo + 0.25 * lo).ok()?);
    let forward = (quarter - 0.25 * ue).abs() < (quarter - 0.75 * ue).abs();
    if co.d0(if forward { fo } else { lo }).ok()?.distance(&start) > tol_o {
        return None;
    }
    // the offset on that circle
    for k in 0..=8 {
        let d = Vec3::from_points(&c1, &co.d0(fo + (lo - fo) * f64::from(k) / 8.0).ok()?);
        let hz = d.dot(&z);
        if (hz - h).abs() > tol_o || (d.added(&z.multiplied(-hz)).magnitude() - r2).abs() > tol_o {
            return None;
        }
    }
    // each wall a generatrix from (u, 0) to (u, v2), its parameter running over its length from the edge
    let sv = v2.signum();
    let mut lines = Vec::with_capacity(2);
    for (w, u) in [(wall1, ue), (wall2, 0.0)] {
        let cw = BRepAdaptorCurve::new(w).ok()?;
        let (a, b) = (cw.first_parameter(), cw.last_parameter());
        let (pa, pb) = (cw.d0(a).ok()?, cw.d0(b).ok()?);
        if pa.distance(&surf.value(u, 0.0).ok()?) > tol
            || pb.distance(&surf.value(u, v2).ok()?) > tol_o
            || (b - a - v2.abs()).abs() > tol_o
        {
            return None;
        }
        lines.push(Some(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(u, -a * sv), Dir2d::new(0.0, sv).ok()?)))));
    }
    let bb = Builder;
    let loc = Location::default();
    let _ = bb.update_edge_pcurve(edge, iso_v_pcurve(0.0, ue, 0.0, f, l), Some(&surf), &loc, tol);
    let pc = if forward { iso_v_pcurve(0.0, ue, v2, fo, lo) } else { iso_v_pcurve(ue, 0.0, v2, fo, lo) };
    let _ = bb.update_edge_pcurve(offset, pc, Some(&surf), &loc, tol);
    // Linear in the edges' parameters, as their pcurves on the faces they bound are: the edges stay
    // same-parameter (an edge marked otherwise would have FixSameParameter re-approximate its pcurves on those
    // faces too, and an exact line on a sphere become a B-spline off it by 1e-9).
    let (at_end, at_start) = (lines[0].take(), lines[1].take());
    // The wire runs anticlockwise in (u, v) where v2 > 0; where v2 < 0 it is reversed, and the seam of a
    // whole circle is then used forward at u = 0 (as MakeMissingWalls rebuilds it for a cone turned the other
    // way).
    let wire = if v2 > 0.0 {
        wire.clone()
    } else {
        let w = bb.make_wire();
        let mut edges = Vec::new();
        let mut it = occt_topo::topods::Iterator::of(wire.as_shape());
        while it.more() {
            edges.push(it.value().reversed());
            it.next();
        }
        for e in edges.iter().rev() {
            bb.add(w.as_shape(), e).ok()?;
        }
        w
    };
    if closed {
        let (pf, pr) = if v2 > 0.0 { (at_end, at_start) } else { (at_start, at_end) };
        let _ = bb.update_edge_pcurves(wall1, pf, pr, Some(&surf), &loc, tol);
    } else {
        let _ = bb.update_edge_pcurve(wall1, at_end, Some(&surf), &loc, tol);
        let _ = bb.update_edge_pcurve(wall2, at_start, Some(&surf), &loc, tol);
    }
    MakeFace::surface_wire(&surf, &wire, true).ok()?.face_result().ok().cloned()
}

/// A closed shell and its offset, two closed shells with no wall between them, as the solid between them: the
/// one enclosing more volume its outer boundary, the other its cavity. Not in OCCT, whose MakeSimpleOffset
/// refuses a closed shell (`ErrorInvalidNbShells`); see docs/STATUS.md, "Deliberate departures".
fn closed_shells_solid(shells: &Shape) -> Option<Shape> {
    let bb = Builder;
    let mut found: Vec<(Shell, f64)> = Vec::new();
    let mut ex = Explorer::find(shells, ShapeEnum::Shell);
    while ex.more() {
        let sh = Shell::try_from(ex.current().clone()).ok()?;
        if !bt::is_closed(sh.as_shape()) {
            return None;
        }
        // the shell turned to enclose a positive volume
        let solid = bb.make_solid();
        bb.add(solid.as_shape(), sh.as_shape()).ok()?;
        let v = occt_gprop::volume_properties(solid.as_shape(), false, false).ok()?.mass();
        let sh = if v < 0.0 { Shell::try_from(sh.as_shape().reversed()).ok()? } else { sh };
        found.push((sh, v.abs()));
        ex.next();
    }
    if found.len() != 2 {
        return None;
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1));
    // the smaller inside the larger: a vertex of it in the larger's solid
    let outer = bb.make_solid();
    bb.add(outer.as_shape(), found[0].0.as_shape()).ok()?;
    let vx = Explorer::find(found[1].0.as_shape(), ShapeEnum::Vertex);
    if !vx.more() {
        return None;
    }
    let p = bt::pnt(&Vertex::try_from(vx.current().clone()).ok()?);
    let mut clf = occt_classify::brep_class3d::SolidClassifier::new(outer.as_shape()).ok()?;
    clf.perform(&p, precision::confusion()).ok()?;
    if clf.state() != occt_topo::State::In {
        return None;
    }
    let solid = bb.make_solid();
    bb.add(solid.as_shape(), found[0].0.as_shape()).ok()?;
    bb.add(solid.as_shape(), &found[1].0.as_shape().reversed()).ok()?;
    Some(solid.as_shape().clone())
}

