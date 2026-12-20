// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_EdgeConnect.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_EdgeConnect.{hxx,cxx}`: rebuild shared vertices among connected edges.

use std::collections::HashMap;

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface};
use occt_gp::{precision, Pnt, XYZ};
use occt_topo::brep::CurveRepresentation;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Builder, Edge, Orientation, Shape, ShapeEnum, Vertex, Wire};

fn shape_key(s: &Shape) -> (usize, usize) {
    // Matches TopTools_ShapeMapHasher (TShape identity + Location).
    let ts = s.tshape_addr();
    // Location hashing is structural; for pointer identity check we store Vec fallback per TShape if needed.
    (ts, s.location().hash_code() as usize)
}

#[derive(Clone)]
struct ListEntry {
    vertex: Vertex,
    edge: Edge,
}

/// `ShapeFix_EdgeConnect`.
#[derive(Clone, Default)]
pub struct ShapeFixEdgeConnect {
    vertices: HashMap<(usize, usize), Vertex>,
    lists: HashMap<(usize, usize), Vec<ListEntry>>,
    order: Vec<(usize, usize)>,
}

impl ShapeFixEdgeConnect {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_EdgeConnect::Add(aFirst, aSecond)`.
    pub fn add_edges(&mut self, first: &Edge, second: &Edge) {
        let v1 = top_exp::last_vertex(first, true);
        let v2 = top_exp::first_vertex(second, true);
        let k1 = shape_key(v1.as_shape());
        let k2 = shape_key(v2.as_shape());

        if let Some(first_shared) = self.vertices.get(&k1).cloned() {
            let kf = shape_key(first_shared.as_shape());
            if let Some(second_shared) = self.vertices.get(&k2).cloned() {
                let ks = shape_key(second_shared.as_shape());
                if !first_shared.as_shape().is_same(second_shared.as_shape()) {
                    if let Some(second_list) = self.lists.remove(&ks) {
                        for item in &second_list {
                            let kv = shape_key(item.vertex.as_shape());
                            self.vertices.insert(kv, first_shared.clone());
                        }
                        if let Some(first_list) = self.lists.get_mut(&kf) {
                            first_list.extend(second_list);
                        }
                    }
                }
            } else {
                self.vertices.insert(k2, first_shared.clone());
                if let Some(first_list) = self.lists.get_mut(&kf) {
                    first_list.push(ListEntry {
                        vertex: v2,
                        edge: second.clone(),
                    });
                }
            }
        } else if let Some(second_shared) = self.vertices.get(&k2).cloned() {
            let ks = shape_key(second_shared.as_shape());
            self.vertices.insert(k1, second_shared.clone());
            if let Some(second_list) = self.lists.get_mut(&ks) {
                second_list.push(ListEntry {
                    vertex: v1,
                    edge: first.clone(),
                });
            }
        } else {
            self.vertices.insert(k1, v1.clone());
            self.vertices.insert(k2, v1.clone());
            let list = vec![
                ListEntry {
                    vertex: v1.clone(),
                    edge: first.clone(),
                },
                ListEntry {
                    vertex: v2,
                    edge: second.clone(),
                },
            ];
            self.lists.insert(k1, list);
            self.order.push(k1);
        }
    }

    /// `ShapeFix_EdgeConnect::Add(aShape)`.
    pub fn add_shape(&mut self, shape: &Shape) {
        let mut expw = Explorer::find(shape, ShapeEnum::Wire);
        while expw.more() {
            if let Ok(wire) = Wire::try_from(expw.current().clone()) {
                let mut expe = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
                if expe.more() {
                    if let Ok(mut edge) = Edge::try_from(expe.current().clone()) {
                        let first = edge.clone();
                        expe.next();
                        while expe.more() {
                            if let Ok(next) = Edge::try_from(expe.current().clone()) {
                                self.add_edges(&edge, &next);
                                edge = next;
                            }
                            expe.next();
                        }
                        if wire.as_shape().closed() {
                            self.add_edges(&edge, &first);
                        }
                    }
                }
            }
            expw.next();
        }
    }

    /// `ShapeFix_EdgeConnect::Build()`.
    pub fn build(&mut self) {
        let builder = Builder;
        let keys: Vec<(usize, usize)> = self
            .order
            .iter()
            .copied()
            .filter(|k| self.lists.contains_key(k))
            .collect();

        for key in keys {
            let Some(list) = self.lists.get(&key) else {
                continue;
            };
            let Some(shared_vertex) = list.first().map(|e| e.vertex.clone()) else {
                continue;
            };

            let mut positions: Vec<XYZ> = Vec::new();
            for entry in list {
                let mut e_fwd = entry.edge.clone();
                e_fwd.set_orientation(Orientation::Forward);
                let (v_start, v_end) = top_exp::vertices(&e_fwd, false);
                let use_start = entry.vertex.as_shape().is_same(v_start.as_shape());
                let use_end = entry.vertex.as_shape().is_same(v_end.as_shape());

                if let Some(ts) = e_fwd.as_shape().tshape() {
                    if let Some(te) = ts.edge_data() {
                        for cr in &te.curves {
                            let Some(g) = cr.gcurve() else {
                                continue;
                            };
                            let (f, l) = (g.first, g.last);
                            let loc = &g.location;
                            let eval_param = |p: f64| -> Option<Pnt> {
                                match cr {
                                    CurveRepresentation::Curve3D {
                                        curve: Some(c), ..
                                    } => {
                                        let pt = c.value(p).ok()?;
                                        if loc.is_identity() {
                                            Some(pt)
                                        } else {
                                            Some(pt.transformed(loc.transformation()))
                                        }
                                    }
                                    CurveRepresentation::CurveOnSurface {
                                        pcurve: pc,
                                        surface: Some(s),
                                        ..
                                    } => {
                                        let uv = pc.value(p).ok()?;
                                        let pt = s.value(uv.x(), uv.y()).ok()?;
                                        if loc.is_identity() {
                                            Some(pt)
                                        } else {
                                            Some(pt.transformed(loc.transformation()))
                                        }
                                    }
                                    CurveRepresentation::CurveOnClosedSurface {
                                        pcurve: pc,
                                        surface: Some(s),
                                        ..
                                    } => {
                                        let uv = pc.value(p).ok()?;
                                        let pt = s.value(uv.x(), uv.y()).ok()?;
                                        if loc.is_identity() {
                                            Some(pt)
                                        } else {
                                            Some(pt.transformed(loc.transformation()))
                                        }
                                    }
                                    _ => None,
                                }
                            };
                            if use_start {
                                if let Some(pt) = eval_param(f) {
                                    positions.push(pt.xyz());
                                }
                            }
                            if use_end {
                                if let Some(pt) = eval_param(l) {
                                    positions.push(pt.xyz());
                                }
                            }
                        }
                    }
                }
            }

            let nb_pos = positions.len();
            let mut pos = XYZ::new(0.0, 0.0, 0.0);
            let mut lbound = XYZ::new(0.0, 0.0, 0.0);
            let mut rbound = XYZ::new(0.0, 0.0, 0.0);
            for (i, &p) in positions.iter().enumerate() {
                pos = p;
                if i == 0 {
                    lbound = p;
                    rbound = p;
                }
                let vx = p.x();
                if vx < lbound.x() {
                    lbound.set_x(vx);
                } else if vx > rbound.x() {
                    rbound.set_x(vx);
                }
                let vy = p.y();
                if vy < lbound.y() {
                    lbound.set_y(vy);
                } else if vy > rbound.y() {
                    rbound.set_y(vy);
                }
                let vz = p.z();
                if vz < lbound.z() {
                    lbound.set_z(vz);
                } else if vz > rbound.z() {
                    rbound.set_z(vz);
                }
            }
            if nb_pos > 1 {
                pos = lbound.added(rbound).divided(2.0);
            }

            let mut max_dev = 0.0;
            for p in &positions {
                let dev = pos.subtracted(*p).modulus();
                if dev > max_dev {
                    max_dev = dev;
                }
            }
            max_dev *= 1.0001;
            if max_dev < precision::confusion() {
                max_dev = precision::confusion();
            }

            let _ = builder.update_vertex(&shared_vertex, &Pnt::from_xyz(pos), max_dev);

            for entry in list {
                let mut e_fwd = entry.edge.clone();
                e_fwd.set_orientation(Orientation::Forward);
                let (v_start, v_end) = top_exp::vertices(&e_fwd, false);
                let use_start = entry.vertex.as_shape().is_same(v_start.as_shape());
                let use_end = entry.vertex.as_shape().is_same(v_end.as_shape());

                let old_vertex = if use_start { v_start } else { v_end };
                let mut new_vertex = shared_vertex.clone();
                new_vertex.set_orientation(if use_start {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                });

                if !old_vertex.as_shape().is_same(new_vertex.as_shape()) {
                    let free_flag = e_fwd.as_shape().free();
                    e_fwd.as_shape().set_free(true);
                    let _ = builder.remove(e_fwd.as_shape(), old_vertex.as_shape());
                    let _ = builder.add(e_fwd.as_shape(), new_vertex.as_shape());
                    if use_start && use_end {
                        let mut old_rev = old_vertex.clone();
                        old_rev.set_orientation(Orientation::Reversed);
                        let mut new_rev = new_vertex.clone();
                        new_rev.set_orientation(Orientation::Reversed);
                        let _ = builder.remove(e_fwd.as_shape(), old_rev.as_shape());
                        let _ = builder.add(e_fwd.as_shape(), new_rev.as_shape());
                    }
                    e_fwd.as_shape().set_free(free_flag);
                }
            }
        }

        self.clear();
    }

    /// `ShapeFix_EdgeConnect::Clear()`.
    pub fn clear(&mut self) {
        self.vertices.clear();
        self.lists.clear();
        self.order.clear();
    }
}
