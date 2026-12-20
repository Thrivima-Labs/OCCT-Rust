//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_BuilderFace.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_bnd::{brep_bnd_lib, BndBox, BndBox2d};
use occt_bopds::boptools::box_tree::{BoxTree, BvhBox3};
use occt_geom::geom2d::GeomCurve2d;
use occt_inttools::Context;
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Builder as BRepBuilder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, State};

use crate::bopalgo::builder_area::BuilderAreaState;
use crate::bopalgo::wire_edge_set::WireEdgeSet;
use crate::bopalgo::wire_splitter::WireSplitter;
use crate::error::{BopAlertKind, BopReport};
use crate::shape_ext::{
    edge_vertices, map_shapes_and_ancestors, map_shapes_type, IndexedDataMap, IndexedSet,
    OrientedShapeKey, ShapeExt, ShapeKey,
};

/// Reconstructs planar/curved faces from a set of split edges (`BOPAlgo_BuilderFace`).
pub struct BuilderFace {
    base: BuilderAreaState,
    face: Face,
    orientation: Orientation,
}

impl Default for BuilderFace {
    fn default() -> Self {
        Self::new()
    }
}

impl BuilderFace {
    pub fn new() -> Self {
        Self {
            base: BuilderAreaState::new(),
            face: Face::default(),
            orientation: Orientation::External,
        }
    }

    pub fn set_face(&mut self, face: &Face) {
        self.orientation = face.as_shape().orientation();
        self.face = face
            .as_shape()
            .oriented_shape(Orientation::Forward)
            .as_face()
            .unwrap();
    }

    pub fn orientation(&self) -> Orientation {
        self.orientation
    }

    pub fn face(&self) -> &Face {
        &self.face
    }

    pub fn set_shapes(&mut self, shapes: Vec<Shape>) {
        self.base.shapes = shapes;
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.base.run_parallel = flag;
    }

    pub fn set_avoid_internal_shapes(&mut self, avoid: bool) {
        self.base.avoid_internal_shapes = avoid;
    }

    pub fn set_context(&mut self, ctx: Context) {
        self.base.context = Some(ctx);
    }

    pub fn take_context(&mut self) -> Option<Context> {
        self.base.context.take()
    }

    pub fn loops(&self) -> &[Shape] {
        &self.base.loops
    }

    pub fn areas(&self) -> &[Shape] {
        &self.base.areas
    }

    pub fn report(&self) -> &BopReport {
        &self.base.report
    }

    pub fn has_errors(&self) -> bool {
        self.base.report.has_errors()
    }

    fn check_data(&mut self) {
        if self.face.as_shape().is_null() {
            self.base.report.add_error(BopAlertKind::NullInputShapes);
            return;
        }
        if self.base.context.is_none() {
            self.base.context = Some(Context::new());
        }
    }

    pub fn perform(&mut self) {
        self.base.report.clear();
        self.check_data();
        if self.has_errors() {
            return;
        }
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t0 = std::time::Instant::now();
        self.perform_shapes_to_avoid();
        let t1 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.perform_loops();
        let t2 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.perform_areas();
        let t3 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.perform_internal_shapes();
        let t4 = std::time::Instant::now();
        if prof && (t4 - t0).as_secs_f64() * 1e3 >= 0.15 {
            eprintln!(
                "      [BF n={}] avoid={:.3}ms loops={:.3}ms areas={:.3}ms int={:.3}ms",
                self.base.shapes.len(),
                (t1 - t0).as_secs_f64() * 1e3,
                (t2 - t1).as_secs_f64() * 1e3,
                (t3 - t2).as_secs_f64() * 1e3,
                (t4 - t3).as_secs_f64() * 1e3
            );
        }
    }

    fn perform_shapes_to_avoid(&mut self) {
        self.base.shapes_to_avoid.clear();
        let mut mve: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();

        let max_iters = self.base.shapes.len() + 1;
        for _ in 0..max_iters {
            let mut found = false;
            mve.clear();
            for e in &self.base.shapes {
                if !self.base.shapes_to_avoid.contains(&ShapeKey(e.clone())) {
                    map_shapes_and_ancestors(e, ShapeEnum::Vertex, ShapeEnum::Edge, &mut mve);
                }
            }
            for i in 0..mve.len() {
                let (vk, le) = mve.get_index(i).unwrap();
                if le.is_empty() {
                    continue;
                }
                let Some(e1) = le[0].as_edge() else {
                    continue;
                };
                if le.len() == 1 {
                    if brep_tool::degenerated(&e1) || vk.0.orientation() == Orientation::Internal {
                        continue;
                    }
                    found = true;
                    self.base.shapes_to_avoid.add(ShapeKey(le[0].clone()));
                } else if le.len() == 2 && le[1].is_same(&le[0]) {
                    let (v1, v2) = edge_vertices(&e1, false);
                    if let (Some(a), Some(b)) = (v1, v2) {
                        if a.as_shape().is_same(b.as_shape()) {
                            continue;
                        }
                    }
                    found = true;
                    self.base.shapes_to_avoid.add(ShapeKey(le[0].clone()));
                    self.base.shapes_to_avoid.add(ShapeKey(le[1].clone()));
                }
            }
            if !found {
                break;
            }
        }
    }

    fn perform_loops(&mut self) {
        self.base.loops.clear();
        let mut wes = WireEdgeSet::new();
        wes.set_face(self.face.clone());
        for e in &self.base.shapes {
            if !self.base.shapes_to_avoid.contains(&ShapeKey(e.clone())) {
                wes.add_start_element(e.clone());
            }
        }

        let mut wsp = WireSplitter::new();
        wsp.set_run_parallel(self.base.run_parallel);
        if let Some(ctx) = self.base.context.take() {
            wsp.set_context(ctx);
        }
        wsp.perform(&mut wes);
        self.base.context = wsp.take_context();
        if wsp.has_errors() {
            return;
        }

        for w in wes.shapes() {
            self.base.loops.push(w.clone());
        }

        // Post treatment: collect unprocessed edges into shapes_to_avoid.
        let mut mep: HashSet<OrientedShapeKey> = HashSet::new();
        for w in &self.base.loops {
            for e in w.children(true, true) {
                mep.insert(OrientedShapeKey(e));
            }
        }
        for k in self.base.shapes_to_avoid.iter() {
            mep.insert(OrientedShapeKey(k.0.clone()));
        }
        for e in &self.base.shapes {
            if !mep.contains(&OrientedShapeKey(e.clone())) {
                self.base.shapes_to_avoid.add(ShapeKey(e.clone()));
            }
        }

        // 2. Internal wires
        self.base.loops_internal.clear();
        let bb = BRepBuilder;
        let mut ve_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        let nb_ea = self.base.shapes_to_avoid.len();
        for i in 0..nb_ea {
            let ee = &self.base.shapes_to_avoid.get(i).0;
            map_shapes_and_ancestors(ee, ShapeEnum::Vertex, ShapeEnum::Edge, &mut ve_map);
        }

        let mut added: HashSet<OrientedShapeKey> = HashSet::new();
        let mut flag = true;
        for i in 0..nb_ea {
            if !flag {
                break;
            }
            let ee = self.base.shapes_to_avoid.get(i).0.clone();
            if !added.insert(OrientedShapeKey(ee.clone())) {
                continue;
            }
            let w = bb.make_wire().into_shape();
            let _ = bb.add(&w, &ee);
            let mut queue = vec![ee];
            let mut qi = 0;
            while qi < queue.len() && flag {
                let e = queue[qi].clone();
                qi += 1;
                for v in e.children(true, false) {
                    if !flag {
                        break;
                    }
                    if let Some(le) = ve_map.get(&ShapeKey(v)) {
                        for ex in le {
                            if added.insert(OrientedShapeKey(ex.clone())) {
                                let _ = bb.add(&w, ex);
                                queue.push(ex.clone());
                                if added.len() == nb_ea {
                                    flag = false;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            let w_mut = w;
            w_mut.set_closed(brep_tool::is_closed(&w_mut));
            self.base.loops_internal.push(w_mut);
        }
    }

    fn perform_areas(&mut self) {
        self.base.areas.clear();
        let bb = BRepBuilder;
        let (surf_opt, loc) = brep_tool::surface(&self.face);
        let tol = brep_tool::tolerance_face(&self.face);
        let ctx = self.base.context.as_mut().unwrap();

        if self.base.loops.is_empty() {
            if ctx.is_infinite_face(&self.face).unwrap_or(false) {
                let f = bb.make_face_empty();
                if let Some(s) = surf_opt {
                    let _ = bb.update_face(&f, Some(s), &loc, tol);
                }
                if brep_tool::natural_restriction(&self.face) {
                    let _ = bb.natural_restriction(&f, true);
                }
                self.base.areas.push(f.into_shape());
            }
            return;
        }

        let is_plane = surf_opt
            .as_ref()
            .is_some_and(|s| matches!(s.as_ref(), occt_geom::Surface::Plane(_)));

        let mut new_faces: Vec<Face> = Vec::new();
        let mut hole_faces: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut mhe: IndexedSet<ShapeKey> = IndexedSet::new();

        for wire in &self.base.loops {
            let f = bb.make_face_empty();
            if let Some(ref s) = surf_opt {
                let _ = bb.update_face(&f, Some(s.clone()), &loc, tol);
            }
            let _ = bb.add(f.as_shape(), wire);

            let mut is_growth = is_growth_wire(wire, &mhe);
            if !is_growth {
                if is_plane {
                    if let Some(g) = fast_planar_wire_is_growth(wire, &f) {
                        is_growth = g;
                    } else {
                        is_growth = match ctx.fclass2d(&f) {
                            Ok(fc) => !fc.is_hole(),
                            Err(_) => true,
                        };
                    }
                } else {
                    is_growth = match ctx.fclass2d(&f) {
                        Ok(fc) => !fc.is_hole(),
                        Err(_) => true,
                    };
                }
            }
            if is_growth {
                new_faces.push(f);
            } else {
                hole_faces.add(ShapeKey(f.into_shape()));
                map_shapes_type(wire, ShapeEnum::Edge, &mut mhe);
            }
        }

        if hole_faces.is_empty() {
            for f in new_faces {
                self.base.areas.push(f.into_shape());
            }
            return;
        }

        // Build 2D BVH (embedded in z=0..0 of BoxTree).
        let mut tree = BoxTree::with_capacity(hole_faces.len());
        for i in 0..hole_faces.len() {
            if let Some(hf) = hole_faces.get(i).0.as_face() {
                let mut b2 = BndBox2d::new();
                add_uv_bounds(&hf, &mut b2);
                if let Some(bvh) = b2_to_bvh3(&b2) {
                    tree.add(i as i32, bvh);
                }
            }
        }
        tree.build();

        // Map each hole to its innermost enclosing growth face.
        let mut hole_face_map: IndexedDataMap<ShapeKey, Face> = IndexedDataMap::new();
        let mut indices = Vec::new();
        let mut face_edges_cache: HashSet<ShapeKey> = HashSet::new();
        for face in &new_faces {
            let mut b2 = BndBox2d::new();
            add_uv_bounds(face, &mut b2);
            indices.clear();
            if let Some(bvh) = b2_to_bvh3(&b2) {
                tree.select_box(&bvh, &mut indices);
            } else {
                continue;
            }
            if indices.is_empty() {
                continue;
            }
            face_edges_cache.clear();
            let mut exp_fe = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while exp_fe.more() {
                face_edges_cache.insert(ShapeKey(exp_fe.current().clone()));
                exp_fe.next();
            }
            for &k in &indices {
                let hole_s = &hole_faces.get(k as usize).0;
                if !is_inside_face_with_edges(hole_s, face, &face_edges_cache, ctx) {
                    continue;
                }
                let hk = ShapeKey(hole_s.clone());
                if let Some(prev) = hole_face_map.get(&hk).cloned() {
                    if is_inside_face(face.as_shape(), &prev, ctx) {
                        *hole_face_map.get_mut(&hk).unwrap() = face.clone();
                    }
                } else {
                    hole_face_map.add(hk, face.clone());
                }
            }
        }

        let mut face_holes_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        for i in 0..hole_face_map.len() {
            let (hk, face) = hole_face_map.get_index(i).unwrap();
            face_holes_map
                .entry_or_default(ShapeKey(face.as_shape().clone()))
                .push(hk.0.clone());
        }

        // Unused holes on open faces.
        if hole_faces.len() != hole_face_map.len() {
            let mut bf = BndBox::new();
            let _ = brep_bnd_lib::add(self.face.as_shape(), &mut bf, false);
            if bf.is_open()
            {
                let f = bb.make_face_empty();
                if let Some(ref s) = surf_opt {
                    let _ = bb.update_face(&f, Some(s.clone()), &loc, tol);
                }
                let mut unused = Vec::new();
                for i in 0..hole_faces.len() {
                    let hs = &hole_faces.get(i).0;
                    if !hole_face_map.contains_key(&ShapeKey(hs.clone())) {
                        unused.push(hs.clone());
                    }
                }
                face_holes_map.add(ShapeKey(f.as_shape().clone()), unused);
                new_faces.push(f);
            }
        }

        for f in new_faces {
            if let Some(holes) = face_holes_map.get(&ShapeKey(f.as_shape().clone())) {
                for fh in holes {
                    if let Some(w) = fh.children(true, true).into_iter().next() {
                        let _ = bb.add(f.as_shape(), &w);
                    }
                }
            }
            self.base.areas.push(f.into_shape());
        }
    }

    fn perform_internal_shapes(&mut self) {
        if self.base.avoid_internal_shapes || self.base.loops_internal.is_empty() {
            return;
        }
        let bb = BRepBuilder;
        let mut edges_map: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut tree = BoxTree::new();

        for w in &self.base.loops_internal {
            for es in w.children(true, true) {
                let ek = ShapeKey(es.clone());
                if !edges_map.contains(&ek) {
                    let idx = edges_map.add(ek);
                    if let Some(e) = es.as_edge() {
                        let mut b2 = BndBox2d::new();
                        add_edge_uv_bounds(&self.face, &e, &mut b2);
                        if let Some(bvh) = b2_to_bvh3(&b2) {
                            tree.add(idx as i32, bvh);
                        }
                    }
                }
            }
        }
        tree.build();

        let ctx = self.base.context.as_mut().unwrap();
        let mut me_done: HashSet<usize> = HashSet::new();
        let mut indices = Vec::new();

        for fs in &self.base.areas {
            let Some(f) = fs.as_face() else {
                continue;
            };
            let mut b2 = BndBox2d::new();
            add_uv_bounds(&f, &mut b2);
            indices.clear();
            if let Some(bvh) = b2_to_bvh3(&b2) {
                tree.select_box(&bvh, &mut indices);
            }
            if indices.is_empty() {
                continue;
            }
            let mut face_edges_cache: HashSet<ShapeKey> = HashSet::new();
            let mut exp_fe = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while exp_fe.more() {
                face_edges_cache.insert(ShapeKey(exp_fe.current().clone()));
                exp_fe.next();
            }
            let mut edges_inside: IndexedSet<ShapeKey> = IndexedSet::new();
            for &ne in &indices {
                let idx = ne as usize;
                if me_done.contains(&idx) {
                    continue;
                }
                let es = &edges_map.get(idx).0;
                if is_inside_face_with_edges(es, &f, &face_edges_cache, ctx) {
                    edges_inside.add(ShapeKey(es.clone()));
                    me_done.insert(idx);
                }
            }
            if edges_inside.is_empty() {
                continue;
            }
            let lsi = make_internal_wires(&edges_inside);
            for wi in &lsi {
                let _ = bb.add(fs, wi);
            }
            if me_done.len() == edges_map.len() {
                return;
            }
        }

        let mut unused: IndexedSet<ShapeKey> = IndexedSet::new();
        for i in 0..edges_map.len() {
            if !me_done.contains(&i) {
                unused.add(edges_map.get(i).clone());
            }
        }
        if !unused.is_empty() {
            let lsi = make_internal_wires(&unused);
            let w_shape = bb.make_compound().into_shape();
            let _ = bb.add(&w_shape, self.face.as_shape());
            if lsi.len() == 1 {
                let _ = bb.add(&w_shape, &lsi[0]);
            } else {
                let ce = bb.make_compound().into_shape();
                for wi in &lsi {
                    let _ = bb.add(&ce, wi);
                }
                let _ = bb.add(&w_shape, &ce);
            }
            self.base
                .report
                .add_warning_with_shape(BopAlertKind::FaceBuilderUnusedEdges, w_shape);
        }
    }
}

fn b2_to_bvh3(b: &BndBox2d) -> Option<BvhBox3> {
    if b.is_void() {
        return None;
    }
    let (xmin, ymin, xmax, ymax) = b.get().ok()?;
    Some(BvhBox3::from_minmax([xmin, ymin, 0.0], [xmax, ymax, 0.0]))
}

fn add_uv_bounds(face: &Face, b: &mut BndBox2d) {
    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Some(e) = exp.current().as_edge() {
            add_edge_uv_bounds(face, &e, b);
        }
        exp.next();
    }
}

fn add_edge_uv_bounds(face: &Face, edge: &Edge, b: &mut BndBox2d) {
    let (Some(c2d), t1, t2, _) = brep_tool::curve_on_surface(edge, face) else {
        return;
    };
    if matches!(c2d.as_ref(), occt_geom::geom2d::Curve2d::Line(_)) {
        if let Ok(p) = c2d.value(t1) {
            b.add_pnt(&p);
        }
        if let Ok(p) = c2d.value(t2) {
            b.add_pnt(&p);
        }
        return;
    }
    let n = 8;
    for i in 0..=n {
        let t = t1 + (t2 - t1) * (i as f64) / (n as f64);
        if let Ok(p) = c2d.value(t) {
            b.add_pnt(&p);
        }
    }
}

fn make_internal_wires(me: &IndexedSet<ShapeKey>) -> Vec<Shape> {
    let bb = BRepBuilder;
    let mut mve: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
    for ek in me.iter() {
        map_shapes_and_ancestors(&ek.0, ShapeEnum::Vertex, ShapeEnum::Edge, &mut mve);
    }
    let mut added: HashSet<ShapeKey> = HashSet::new();
    let mut wires: Vec<Shape> = Vec::new();
    for ek in me.iter() {
        if !added.insert(ek.clone()) {
            continue;
        }
        let w = bb.make_wire().into_shape();
        let ee = ek.0.oriented_shape(Orientation::Internal);
        let _ = bb.add(&w, &ee);
        let mut queue = vec![ee];
        let mut qi = 0;
        while qi < queue.len() {
            let e = queue[qi].clone();
            qi += 1;
            let mut exp = Explorer::find(&e, ShapeEnum::Vertex);
            while exp.more() {
                let v = exp.current();
                if let Some(le) = mve.get(&ShapeKey(v.clone())) {
                    for el in le {
                        if added.insert(ShapeKey(el.clone())) {
                            let el_i = el.oriented_shape(Orientation::Internal);
                            let _ = bb.add(&w, &el_i);
                            queue.push(el_i);
                        }
                    }
                }
                exp.next();
            }
        }
        let w_mut = w;
        w_mut.set_closed(brep_tool::is_closed(&w_mut));
        wires.push(w_mut);
    }
    wires
}

fn is_inside_face(wire_or_edge: &Shape, f: &Face, ctx: &mut Context) -> bool {
    let mut face_edges: HashSet<ShapeKey> = HashSet::new();
    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        face_edges.insert(ShapeKey(exp.current().clone()));
        exp.next();
    }
    is_inside_face_with_edges(wire_or_edge, f, &face_edges, ctx)
}

fn is_inside_face_with_edges(
    wire_or_edge: &Shape,
    f: &Face,
    face_edges: &HashSet<ShapeKey>,
    ctx: &mut Context,
) -> bool {
    let Ok(fclass) = ctx.fclass2d(f) else {
        return false;
    };

    let mut exp = Explorer::find(wire_or_edge, ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current();
        if let Some(e) = es.as_edge() {
            if brep_tool::degenerated(&e) {
                exp.next();
                continue;
            }
            if face_edges.contains(&ShapeKey(es.clone())) {
                return false;
            }
            let (Some(c2d), t1, t2, _) = brep_tool::curve_on_surface(&e, f) else {
                exp.next();
                continue;
            };
            if let Ok(p2d) = c2d.value((t1 + t2) / 2.0) {
                return matches!(fclass.perform(&p2d), Ok(State::In));
            }
            return false;
        }
        exp.next();
    }
    false
}

/// Exact analytical signed-area check for simple closed planar wires (full circle or
/// line-only polygon), avoiding full `FClass2d` discretization on every hole wire.
/// Returns `None` to fall back to `ctx.fclass2d` for curved/degenerate/ambiguous wires.
fn fast_planar_wire_is_growth(wire: &Shape, face: &Face) -> Option<bool> {
    use occt_geom::geom2d::Curve2d;

    let mut edges: Vec<Edge> = Vec::new();
    let mut exp = Explorer::find(wire, ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current();
        let ori = es.orientation();
        if ori == Orientation::Forward || ori == Orientation::Reversed {
            if let Some(e) = es.as_edge() {
                if brep_tool::degenerated(&e) {
                    return None;
                }
                edges.push(e);
            }
        }
        exp.next();
    }
    if edges.is_empty() {
        return None;
    }

    // Single-edge full circle (the common case for cylindrical holes/bosses on planar faces).
    if edges.len() == 1 {
        let e = &edges[0];
        let (Some(c2d), t1, t2, _) = brep_tool::curve_on_surface(e, face) else {
            return None;
        };
        let base_c = match c2d.as_ref() {
            Curve2d::Circle(c) => Some(c),
            Curve2d::Trimmed(tc) => match tc.basis_curve().as_ref() {
                Curve2d::Circle(c) => Some(c),
                _ => None,
            },
            _ => None,
        };
        if let Some(circ) = base_c {
            let span = t2 - t1;
            if span.abs() >= std::f64::consts::TAU - 1.0e-5 && circ.radius() > 1.0e-6 {
                let pos = circ.position();
                let xd = pos.x_direction();
                let yd = pos.y_direction();
                let sense_ccw = (xd.x() * yd.y() - xd.y() * yd.x()) > 0.0;
                let fwd = e.as_shape().orientation() == Orientation::Forward;
                let param_inc = span > 0.0;
                let ccw = sense_ccw ^ !fwd ^ !param_inc;
                return Some(ccw);
            }
        }
        return None;
    }

    // Multi-edge all-line closed polygon: exact Green's theorem signed area.
    if edges.len() >= 3 {
        let mut area2 = 0.0_f64;
        for e in &edges {
            let (Some(c2d), t1, t2, _) = brep_tool::curve_on_surface(e, face) else {
                return None;
            };
            let is_line = match c2d.as_ref() {
                Curve2d::Line(_) => true,
                Curve2d::Trimmed(tc) => matches!(tc.basis_curve().as_ref(), Curve2d::Line(_)),
                _ => false,
            };
            if !is_line {
                return None;
            }
            let (ta, tb) = if e.as_shape().orientation() == Orientation::Reversed {
                (t2, t1)
            } else {
                (t1, t2)
            };
            let pa = c2d.value(ta).ok()?;
            let pb = c2d.value(tb).ok()?;
            area2 += pa.x() * pb.y() - pb.x() * pa.y();
        }
        if area2.abs() > 1.0e-6 {
            return Some(area2 > 0.0);
        }
    }

    None
}

fn is_growth_wire(wire: &Shape, mhe: &IndexedSet<ShapeKey>) -> bool {
    if mhe.is_empty() {
        return false;
    }
    for e in wire.children(true, true) {
        if mhe.contains(&ShapeKey(e)) {
            return true;
        }
    }
    false
}
