//! Port of `ShapeAnalysis_FreeBounds.{hxx,lxx,cxx}` and `ShapeAnalysis_BoxBndTree.{hxx,cxx}`.
//!
//! Note: the non-shared `ShapeAnalysis_FreeBounds(shape, toler, ...)` constructor requires
//! `BRepBuilderAPI_Sewing` (`occt-sewing`), which is not a dependency of this crate; it returns
//! `Error::NotImplemented`. The shared-mode constructor and all static utilities
//! (`connect_edges_to_wires`, `connect_wires_to_wires`, `split_wires`, `dispatch_wires`) are
//! fully ported.

use std::collections::HashSet;

use occt_bnd::BndBox;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Compound, Shape, Vertex, Wire};
use occt_topo::{Builder, IndexedDataMapOfShape, Orientation, ShapeEnum};

use crate::shape_analysis::edge::ShapeAnalysisEdge;
use crate::shape_analysis::find_bounds;
use crate::shape_analysis::shell::ShapeAnalysisShell;
use crate::shape_analysis::wire::ShapeAnalysisWire;
use crate::shape_build::{ShapeBuildEdge, ShapeBuildVertex};
use crate::shape_extend::{decode_status, encode_status, Status, WireData};
use crate::{Error, Result};

/// `ShapeAnalysis_FreeBounds`.
#[derive(Clone, Debug, Default)]
pub struct FreeBounds {
    wires: Compound,
    edges: Compound,
    tolerance: f64,
    shared: bool,
    split_closed: bool,
    split_open: bool,
}

fn seq_from_compound(comp: &Compound) -> Vec<Shape> {
    let mut seq = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(comp.as_shape(), true, true);
    while it.more() {
        seq.push(it.value().clone());
        it.next();
    }
    seq
}

fn compound_from_seq(seq: &[Shape]) -> Compound {
    let b = Builder;
    let c = b.make_compound();
    for s in seq {
        let _ = b.add(c.as_shape(), s);
    }
    c
}

impl FreeBounds {
    pub fn new() -> Self {
        Self::default()
    }

    /// Non-shared tolerance-based free bounds constructor (requires `occt-sewing`).
    pub fn from_shape_toler(
        _shape: &Shape,
        _toler: f64,
        _split_closed: bool,
        _split_open: bool,
    ) -> Result<Self> {
        Err(Error::NotImplemented(
            "ShapeAnalysis_FreeBounds(shape, toler) requires occt-sewing (BRepBuilderAPI_Sewing)",
        ))
    }

    /// Shared-mode `ShapeAnalysis_FreeBounds(shape, splitclosed, splitopen, checkinternaledges)`.
    pub fn from_shape_shared(
        shape: &Shape,
        split_closed: bool,
        split_open: bool,
        check_internal_edges: bool,
    ) -> Self {
        let b = Builder;
        let tmp_shell = b.make_shell();
        let mut exp_face = Explorer::find(shape, ShapeEnum::Face);
        while exp_face.more() {
            let _ = b.add(tmp_shell.as_shape(), exp_face.current());
            exp_face.next();
        }
        let mut sas = ShapeAnalysisShell::new();
        sas.check_oriented_shells(tmp_shell.as_shape(), true, check_internal_edges);

        let mut fb = Self {
            wires: Compound::default(),
            edges: Compound::default(),
            tolerance: 0.0,
            shared: true,
            split_closed,
            split_open,
        };
        if sas.has_free_edges() {
            let mut edges = sas.free_edges_list();
            let wires = Self::connect_edges_to_wires(&mut edges, precision::confusion(), true);
            let mut closed = Compound::default();
            let mut open = Compound::default();
            Self::dispatch_wires(&wires, &mut closed, &mut open);
            fb.wires = closed;
            fb.edges = open;
            fb.split_own_wires();
        }
        fb
    }

    pub fn get_closed_wires(&self) -> &Compound {
        &self.wires
    }

    pub fn get_open_wires(&self) -> &Compound {
        &self.edges
    }

    pub fn connect_edges_to_wires(edges: &mut [Shape], toler: f64, shared: bool) -> Vec<Shape> {
        let b = Builder;
        let mut iwires = Vec::new();
        let mut edge_indices = Vec::new();
        for (idx, e) in edges.iter().enumerate() {
            let ori = e.orientation();
            if ori == Orientation::Internal || ori == Orientation::External {
                continue;
            }
            let w = b.make_wire();
            let _ = b.add(w.as_shape(), e);
            iwires.push(w.as_shape().clone());
            edge_indices.push(idx);
        }
        let mut map = IndexedDataMapOfShape::new();
        let owires = Self::connect_wires_to_wires_map(&mut iwires, toler, shared, &mut map);
        for (i, w) in iwires.iter().enumerate() {
            if w.orientation() == Orientation::Reversed {
                edges[edge_indices[i]].reverse();
            }
        }
        owires
    }

    pub fn connect_wires_to_wires(iwires: &mut [Shape], toler: f64, shared: bool) -> Vec<Shape> {
        let mut map = IndexedDataMapOfShape::new();
        Self::connect_wires_to_wires_map(iwires, toler, shared, &mut map)
    }

    pub fn connect_wires_to_wires_map(
        iwires: &mut [Shape],
        toler: f64,
        shared: bool,
        vertices: &mut IndexedDataMapOfShape<Shape>,
    ) -> Vec<Shape> {
        let mut owires = Vec::new();
        if iwires.is_empty() {
            return owires;
        }
        let tolerance = toler.max(precision::confusion());
        let mut used: HashSet<usize> = HashSet::new();
        let mut arrwires: Vec<Shape> = iwires.to_vec();

        let mut sewd: Option<WireData> = None;
        for (i, ws) in arrwires.iter().enumerate() {
            let w = Wire::try_from(ws.clone()).expect("wire");
            let (awd, _) = WireData::from_wire(&w, true, true);
            if awd.nb_edges() > 0 {
                if sewd.is_none() {
                    sewd = Some(awd);
                    used.insert(i);
                }
            } else {
                if awd.nb_non_manifold_edges() > 0 {
                    owires.push(awd.wire().as_shape().clone());
                }
                used.insert(i);
            }
        }
        let Some(mut sewd) = sewd else { return owires };

        // Precompute endpoint boxes for remaining wires.
        let mut wire_boxes: Vec<(usize, BndBox, Vertex, Vertex)> = Vec::new();
        for (i, ws) in arrwires.iter().enumerate() {
            if used.contains(&i) {
                continue;
            }
            let (v1, v2) = find_bounds(ws);
            let mut a_box = BndBox::new();
            a_box.set(&bt::pnt(&v1));
            a_box.add_pnt(&bt::pnt(&v2));
            a_box.set_gap(tolerance);
            wire_boxes.push((i, a_box, v1, v2));
        }

        let sae = ShapeAnalysisEdge::new();
        let mut done = false;
        while !done {
            let vf = sae.first_vertex(&sewd.edge(1));
            let vl = sae.last_vertex(&sewd.edge(sewd.nb_edges()));
            let pf = bt::pnt(&vf);
            let pl = bt::pnt(&vl);
            let mut fv_box = BndBox::new();
            fv_box.set(&pf);
            fv_box.set_gap(tolerance);
            let mut lv_box = BndBox::new();
            lv_box.set(&pl);
            lv_box.set_gap(tolerance);

            // Selection matching `ShapeAnalysis_BoxBndTreeSelector`.
            let mut sel_status = 0i32;
            let mut sel_idx: Option<usize> = None;
            let mut min_3d = precision::REAL_LAST;
            let mut arr_last: Option<usize> = None;
            let mut arr_first: Option<usize> = None;

            for &(obj, ref bnd, ref v1, ref v2) in &wire_boxes {
                if used.contains(&obj) {
                    continue;
                }
                if fv_box.is_out(bnd) && lv_box.is_out(bnd) {
                    continue;
                }
                if shared {
                    if vl.as_shape().is_same(v1.as_shape()) {
                        sel_status = encode_status(Status::Done1);
                        sel_idx = Some(obj);
                        break;
                    } else if vl.as_shape().is_same(v2.as_shape()) {
                        sel_status = encode_status(Status::Done2);
                        sel_idx = Some(obj);
                        break;
                    } else if vf.as_shape().is_same(v2.as_shape()) {
                        sel_status = encode_status(Status::Done3);
                        sel_idx = Some(obj);
                    } else if vf.as_shape().is_same(v1.as_shape()) {
                        sel_status = encode_status(Status::Done4);
                        sel_idx = Some(obj);
                    } else {
                        sel_status = encode_status(Status::Fail2);
                    }
                } else {
                    let p1 = bt::pnt(v1);
                    let p2 = bt::pnt(v2);
                    let tailhead = p1.distance(&pl);
                    let tailtail = p2.distance(&pl);
                    let headhead = p1.distance(&pf);
                    let headtail = p2.distance(&pf);
                    let (mut dm1, res1) = if tailhead > tailtail { (tailtail, 1) } else { (tailhead, 0) };
                    let (dm2, res2) = if headtail > headhead { (headhead, 1) } else { (headtail, 0) };
                    let m3d = dm1.min(dm2);
                    if m3d > min_3d {
                        continue;
                    }
                    let is_last = dm1 <= dm2;
                    if is_last {
                        arr_last = Some(obj);
                        if m3d - min_3d > precision::REAL_SMALL {
                            arr_first = None;
                        }
                    } else {
                        arr_first = Some(obj);
                        if m3d - min_3d > precision::REAL_SMALL {
                            arr_last = None;
                        }
                    }
                    min_3d = m3d;
                    if m3d > tolerance {
                        sel_status = encode_status(Status::Fail2);
                        continue;
                    }
                    let an_obj = arr_last.or(arr_first).unwrap();
                    sel_idx = Some(an_obj);
                    let mut result = res1;
                    if dm1 > dm2 {
                        dm1 = dm2;
                        result = res2 + 2;
                    }
                    let _ = dm1;
                    if an_obj == obj {
                        sel_status = encode_status(match result {
                            0 => Status::Done1,
                            1 => Status::Done2,
                            2 => Status::Done3,
                            _ => Status::Done4,
                        });
                    }
                    if m3d == 0.0 && is_last {
                        break;
                    }
                }
            }

            if let (Some(lwire), true) = (sel_idx, !decode_status(sel_status, Status::Fail)) {
                let tail = decode_status(sel_status, Status::Done1) || decode_status(sel_status, Status::Done2);
                let direct = decode_status(sel_status, Status::Done1) || decode_status(sel_status, Status::Done3);
                used.insert(lwire);
                if !direct {
                    arrwires[lwire].reverse();
                }
                let (curwd, _) = WireData::from_wire(&arrwires[lwire].clone().try_into().ok().unwrap(), true, true);
                if curwd.nb_edges() > 0 {
                    sewd.add_wire_data(&curwd, if tail { 0 } else { 1 });
                }
            } else {
                let mut saw = ShapeAnalysisWire::new();
                saw.load(sewd.clone());
                saw.set_precision(tolerance);
                let nb = saw.nb_edges();
                for i in 1..=nb {
                    if saw.check_connected_edge(i, tolerance) {
                        let n2 = i;
                        let n1 = if n2 > 1 { n2 - 1 } else { nb };
                        let e1 = sewd.edge(n1);
                        let e2 = sewd.edge(n2);
                        let vprev = sae.last_vertex(&e1);
                        let vfol = sae.first_vertex(&e2);
                        let v = if saw.last_check_status(Status::Done1) {
                            vprev.clone()
                        } else {
                            ShapeBuildVertex.combine_vertex(&vprev, &vfol, 1.0)
                        };
                        vertices.add(vprev.as_shape(), v.as_shape().clone());
                        vertices.add(vfol.as_shape(), v.as_shape().clone());
                        let null = Shape::default();
                        if nb < 2 {
                            sewd.set(&ShapeBuildEdge.copy_replace_vertices(&e2, v.as_shape(), v.as_shape()), n2);
                        } else {
                            sewd.set(&ShapeBuildEdge.copy_replace_vertices(&e2, v.as_shape(), &null), n2);
                            if !saw.last_check_status(Status::Done1) {
                                sewd.set(&ShapeBuildEdge.copy_replace_vertices(&e1, &null, v.as_shape()), n1);
                            }
                        }
                    }
                }
                let wire = sewd.wire();
                saw.load(sewd.clone());
                if !saw.check_connected_edge(1, tolerance) && saw.last_check_status(Status::Ok) {
                    wire.set_closed(true);
                }
                owires.push(wire.as_shape().clone());
                sewd.clear();

                let mut found_next = false;
                for (i, ws) in arrwires.iter().enumerate() {
                    if !used.contains(&i) {
                        sewd.add_wire(&ws.clone().try_into().ok().unwrap(), 0);
                        used.insert(i);
                        if sewd.nb_edges() > 0 {
                            found_next = true;
                            break;
                        }
                        sewd.clear();
                    }
                }
                if !found_next {
                    done = true;
                }
            }
        }

        for (i, w) in arrwires.into_iter().enumerate() {
            iwires[i] = w;
        }
        owires
    }

    pub fn split_wires(wires: &[Shape], toler: f64, shared: bool) -> (Vec<Shape>, Vec<Shape>) {
        let mut closed = Vec::new();
        let mut open = Vec::new();
        for ws in wires {
            if let Ok(w) = ws.clone().try_into() {
                let (c, o) = split_wire(&w, toler, shared);
                closed.extend(c);
                open.extend(o);
            }
        }
        (closed, open)
    }

    pub fn dispatch_wires(wires: &[Shape], closed: &mut Compound, open: &mut Compound) {
        let b = Builder;
        if closed.as_shape().is_null() {
            *closed = b.make_compound();
        }
        if open.as_shape().is_null() {
            *open = b.make_compound();
        }
        for w in wires {
            if w.closed() {
                let _ = b.add(closed.as_shape(), w);
            } else {
                let _ = b.add(open.as_shape(), w);
            }
        }
    }

    fn split_own_wires(&mut self) {
        if !self.split_closed && !self.split_open {
            return;
        }
        let closedwires = seq_from_compound(&self.wires);
        let openwires = seq_from_compound(&self.edges);
        let (cw1, ow1) = if self.split_closed {
            Self::split_wires(&closedwires, self.tolerance, self.shared)
        } else {
            (closedwires, Vec::new())
        };
        let (cw2, ow2) = if self.split_open {
            Self::split_wires(&openwires, self.tolerance, self.shared)
        } else {
            (Vec::new(), openwires)
        };
        let mut all_closed = cw1;
        all_closed.extend(cw2);
        let mut all_open = ow1;
        all_open.extend(ow2);
        self.wires = compound_from_seq(&all_closed);
        self.edges = compound_from_seq(&all_open);
    }
}

fn split_wire(wire: &Wire, toler: f64, shared: bool) -> (Vec<Shape>, Vec<Shape>) {
    let mut closed = Vec::new();
    let tolerance = toler.max(precision::confusion());
    let b = Builder;
    let sae = ShapeAnalysisEdge::new();
    let (sewd, _) = WireData::from_wire(wire, true, true);
    let nbedges = sewd.nb_edges() as usize;
    let mut ces: Vec<usize> = Vec::new();
    let mut statuses = vec![0i32; nbedges];

    for i in 1..=nbedges {
        if statuses[i - 1] == 0 {
            ces.push(i);
            statuses[i - 1] = 1;
            let mut search_backward = true;
            loop {
                if search_backward {
                    search_backward = false;
                    let edge = sewd.edge(*ces.last().unwrap() as i32);
                    let lvertex = sae.last_vertex(&edge);
                    let lpoint = bt::pnt(&lvertex);
                    let mut found_idx = None;
                    for j in (0..ces.len()).rev() {
                        let fv = sae.first_vertex(&sewd.edge(ces[j] as i32));
                        let fp = bt::pnt(&fv);
                        if (shared && lvertex.as_shape().is_same(fv.as_shape()))
                            || (!shared && lpoint.is_equal(&fp, tolerance))
                        {
                            found_idx = Some(j);
                            break;
                        }
                    }
                    if let Some(j) = found_idx {
                        let wire1 = b.make_wire();
                        for &eidx in &ces[j..] {
                            let _ = b.add(wire1.as_shape(), sewd.edge(eidx as i32).as_shape());
                            statuses[eidx - 1] = 2;
                        }
                        wire1.set_closed(true);
                        closed.push(wire1.as_shape().clone());
                        ces.truncate(j);
                        if ces.is_empty() {
                            break;
                        }
                    }
                }

                let edge = sewd.edge(*ces.last().unwrap() as i32);
                let lvertex = sae.last_vertex(&edge);
                let lpoint = bt::pnt(&lvertex);
                let mut found_j = None;
                for j in 1..=nbedges {
                    if statuses[j - 1] == 0 {
                        let fv = sae.first_vertex(&sewd.edge(j as i32));
                        let fp = bt::pnt(&fv);
                        if (shared && lvertex.as_shape().is_same(fv.as_shape()))
                            || (!shared && lpoint.is_equal(&fp, tolerance))
                        {
                            found_j = Some(j);
                            break;
                        }
                    }
                }
                if let Some(j) = found_j {
                    ces.push(j);
                    statuses[j - 1] = 1;
                    search_backward = true;
                    continue;
                }
                let last = ces.pop().unwrap();
                statuses[last - 1] = 3;
                if ces.is_empty() {
                    break;
                }
            }
        }
    }

    let mut edges: Vec<Shape> = (1..=nbedges)
        .filter(|&i| statuses[i - 1] != 2)
        .map(|i| sewd.edge(i as i32).as_shape().clone())
        .collect();
    let open = FreeBounds::connect_edges_to_wires(&mut edges, toler, shared);
    (closed, open)
}
