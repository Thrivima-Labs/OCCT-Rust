// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_WireVertex.{hxx,cxx}
// and helper ShapeAnalysis/ShapeAnalysis_WireVertex.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_WireVertex.{hxx,cxx}` and a private port of `ShapeAnalysis_WireVertex.{hxx,cxx}`
//! (not yet present in `occt-shapeanalysis`).

use occt_geom::GeomCurve;
use occt_gp::{precision, Pnt, XYZ};
use occt_shapeanalysis::shape_analysis::{ShapeAnalysisCurve, ShapeAnalysisEdge};
use occt_shapeanalysis::shape_extend::WireData;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::{Builder, Edge, Orientation, Vertex, Wire};

/// Private port of `ShapeAnalysis_WireVertex.{hxx,cxx}` (belongs in `occt-shapeanalysis`).
#[derive(Clone)]
pub struct WireVertexAnalyzer {
    wire: WireData,
    stat: Vec<i32>,
    pos: Vec<XYZ>,
    u_pre: Vec<f64>,
    u_fol: Vec<f64>,
    preci: f64,
    done: bool,
}

impl Default for WireVertexAnalyzer {
    fn default() -> Self {
        Self {
            wire: WireData::new(),
            stat: Vec::new(),
            pos: Vec::new(),
            u_pre: Vec::new(),
            u_fol: Vec::new(),
            preci: precision::confusion(),
            done: false,
        }
    }
}

impl WireVertexAnalyzer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init_wire(&mut self, wire: &Wire, preci: f64) {
        let (wd, _) = WireData::from_wire(wire, true, true);
        self.init_wire_data(&wd, preci);
    }

    pub fn init_wire_data(&mut self, sbwd: &WireData, _preci: f64) {
        let nb = sbwd.nb_edges();
        if nb == 0 {
            return;
        }
        let n = nb as usize;
        self.done = false;
        self.wire = sbwd.clone();
        self.stat = vec![0; n];
        self.pos = vec![XYZ::new(0.0, 0.0, 0.0); n];
        self.u_pre = vec![0.0; n];
        self.u_fol = vec![0.0; n];
    }

    pub fn load_wire(&mut self, wire: &Wire) {
        self.init_wire(wire, self.preci);
    }

    pub fn load_wire_data(&mut self, sbwd: &WireData) {
        self.init_wire_data(sbwd, self.preci);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.preci = preci;
        self.done = false;
    }

    pub fn precision(&self) -> f64 {
        self.preci
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn wire_data(&self) -> &WireData {
        &self.wire
    }

    pub fn wire_data_mut(&mut self) -> &mut WireData {
        &mut self.wire
    }

    pub fn nb_edges(&self) -> i32 {
        self.wire.nb_edges()
    }

    pub fn status(&self, num: i32) -> i32 {
        self.stat[(num - 1) as usize]
    }

    pub fn position(&self, num: i32) -> XYZ {
        self.pos[(num - 1) as usize]
    }

    pub fn u_previous(&self, num: i32) -> f64 {
        self.u_pre[(num - 1) as usize]
    }

    pub fn u_following(&self, num: i32) -> f64 {
        self.u_fol[(num - 1) as usize]
    }

    pub fn data(&self, num: i32) -> (i32, XYZ, f64, f64) {
        let idx = (num - 1) as usize;
        (self.stat[idx], self.pos[idx], self.u_pre[idx], self.u_fol[idx])
    }

    pub fn set_same_vertex(&mut self, num: i32) {
        self.stat[(num - 1) as usize] = 0;
    }

    pub fn set_same_coords(&mut self, num: i32) {
        self.stat[(num - 1) as usize] = 1;
    }

    pub fn set_close(&mut self, num: i32) {
        self.stat[(num - 1) as usize] = 2;
    }

    pub fn set_end(&mut self, num: i32, pos: XYZ, ufol: f64) {
        let idx = (num - 1) as usize;
        self.stat[idx] = 3;
        self.pos[idx] = pos;
        self.u_fol[idx] = ufol;
    }

    /// Faithful quirk from `ShapeAnalysis_WireVertex.cxx:208`: writes `u_fol` instead of `u_pre`.
    pub fn set_start(&mut self, num: i32, pos: XYZ, upre: f64) {
        let idx = (num - 1) as usize;
        self.stat[idx] = 4;
        self.pos[idx] = pos;
        self.u_fol[idx] = upre;
    }

    pub fn set_inters(&mut self, num: i32, pos: XYZ, upre: f64, ufol: f64) {
        let idx = (num - 1) as usize;
        self.stat[idx] = 5;
        self.pos[idx] = pos;
        self.u_pre[idx] = upre;
        self.u_fol[idx] = ufol;
    }

    pub fn set_disjoined(&mut self, num: i32) {
        self.stat[(num - 1) as usize] = -1;
    }

    /// `ShapeAnalysis_WireVertex::Analyze`.
    pub fn analyze(&mut self) {
        if self.stat.is_empty() {
            return;
        }
        self.done = true;
        let nb = self.stat.len() as i32;
        let ea = ShapeAnalysisEdge::new();
        let sac = ShapeAnalysisCurve::new();

        for i in 1..=nb {
            let mut stat = -1;
            let j = if i == nb { 1 } else { i + 1 };
            let e1 = self.wire.edge(i);
            let e2 = self.wire.edge(j);
            let v1 = ea.last_vertex(&e1);
            let v2 = ea.first_vertex(&e2);
            let pv1 = bt::pnt(&v1);
            let pv2 = bt::pnt(&v2);
            let tol1 = bt::tolerance_vertex(&v1);
            let tol2 = bt::tolerance_vertex(&v2);
            let (Some(c1), cf, upre) = ea.curve3d(&e1, true) else {
                self.stat[(i - 1) as usize] = -1;
                continue;
            };
            let (Some(c2), ufol, cl) = ea.curve3d(&e2, true) else {
                self.stat[(i - 1) as usize] = -1;
                continue;
            };
            let (Ok(p1), Ok(p2)) = (c1.value(upre), c2.value(ufol)) else {
                self.stat[(i - 1) as usize] = -1;
                continue;
            };

            let d1 = pv1.distance(&p1);
            let d2 = pv2.distance(&p2);
            let dd = pv1.distance(&pv2);
            if d1 <= tol1 && d2 <= tol2 && dd <= (tol1 + tol2) {
                stat = 1;
            } else if d1 <= self.preci && d2 <= self.preci && dd <= self.preci {
                stat = 2;
            }
            self.stat[(i - 1) as usize] = -1;
            if stat > 0 && v1.as_shape().is_equal(v2.as_shape()) {
                stat = 0;
            }
            if stat >= 0 {
                self.stat[(i - 1) as usize] = stat;
                continue;
            }

            let (dj1, pj1, u1) =
                sac.project_range(&c1, &p2, self.preci, (cf + upre) / 2.0, upre, false);
            let (dj2, pj2, u2) =
                sac.project_range(&c2, &p1, self.preci, ufol, (ufol + cl) / 2.0, false);
            if dj1 <= self.preci {
                self.set_start(i, pj1.xyz(), u1);
            } else if dj2 <= self.preci {
                self.set_end(i, pj2.xyz(), u2);
            }
        }
    }

    pub fn next_status(&self, stat: i32, num: i32) -> i32 {
        let nb = self.stat.len() as i32;
        for i in (num + 1)..=nb {
            if self.stat[(i - 1) as usize] == stat {
                return i;
            }
        }
        0
    }

    pub fn next_criter(&self, crit: i32, num: i32) -> i32 {
        let nb = self.stat.len() as i32;
        for i in (num + 1)..=nb {
            let s = self.stat[(i - 1) as usize];
            if (crit == -1 && s < 0)
                || (crit == 0 && s == 0)
                || (crit == 1 && s > 0)
                || (crit == 2 && (0..=2).contains(&s))
                || (crit == 3 && (s == 1 || s == 2))
                || (crit == 4 && s > 2)
            {
                return i;
            }
        }
        0
    }
}

/// `ShapeFix_WireVertex`.
#[derive(Clone, Default)]
pub struct ShapeFixWireVertex {
    analyzer: WireVertexAnalyzer,
}

impl ShapeFixWireVertex {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_WireVertex::Init(wire, preci)`.
    pub fn init_wire(&mut self, wire: &Wire, preci: f64) {
        let (sbwd, _) = WireData::from_wire(wire, true, true);
        self.init_wire_data(&sbwd, preci);
    }

    /// `ShapeFix_WireVertex::Init(sbwd, preci)`.
    pub fn init_wire_data(&mut self, sbwd: &WireData, preci: f64) {
        self.analyzer.load_wire_data(sbwd);
        self.analyzer.set_precision(preci);
        self.analyzer.analyze();
    }

    /// `ShapeFix_WireVertex::Init(sawv)`.
    pub fn init_analyzer(&mut self, sawv: WireVertexAnalyzer) {
        self.analyzer = sawv;
    }

    pub fn analyzer(&self) -> &WireVertexAnalyzer {
        &self.analyzer
    }

    pub fn wire_data(&self) -> &WireData {
        self.analyzer.wire_data()
    }

    pub fn wire(&self) -> Wire {
        self.analyzer.wire_data().wire()
    }

    /// `ShapeFix_WireVertex::FixSame`.
    pub fn fix_same(&mut self) -> i32 {
        if !self.analyzer.is_done() {
            return 0;
        }
        let mut nbfix = 0;
        let b = Builder;
        let nb = self.analyzer.wire_data().nb_edges();
        let sae = ShapeAnalysisEdge::new();
        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i);
            if stat != 1 && stat != 2 {
                continue;
            }
            let e1 = self.analyzer.wire_data().edge(i);
            let e2 = self.analyzer.wire_data().edge(j);
            let mut v1 = sae.last_vertex(&e1);
            let v2 = sae.first_vertex(&e2);
            if v1.as_shape().is_equal(v2.as_shape()) {
                self.analyzer.set_same_vertex(i);
                continue;
            }
            if stat == 2 {
                let (_, _, cl) = sae.curve3d(&e1, true);
                let _ = b.update_vertex_on_edge(&v1, cl, &e1, self.analyzer.precision());
                let (_, cf, _) = sae.curve3d(&e2, true);
                let _ = b.update_vertex_on_edge(&v1, cf, &e2, self.analyzer.precision());
            }
            v1.set_orientation(e2.as_shape().orientation());
            let _ = b.add(e2.as_shape(), v1.as_shape());
            let mut v1_rev = v1.clone();
            v1_rev.set_orientation(e1.as_shape().orientation().reverse());
            let _ = b.add(e1.as_shape(), v1_rev.as_shape());
            self.analyzer.set_same_vertex(i);
            nbfix += 1;
        }
        nbfix
    }

    /// `ShapeFix_WireVertex::Fix`.
    pub fn fix(&mut self) -> i32 {
        if !self.analyzer.is_done() {
            return 0;
        }
        let nb = self.analyzer.wire_data().nb_edges();
        let mut nbfix = 0;
        for i in 1..=nb {
            if self.analyzer.status(i) > 0 {
                nbfix += 1;
            }
        }
        if nbfix == 0 {
            return 0;
        }

        let n = nb as usize;
        let mut vi: Vec<Vertex> = vec![Vertex::default(); n];
        let mut vj: Vec<Vertex> = vec![Vertex::default(); n];
        let mut ef: Vec<Edge> = vec![Edge::default(); n];
        let mut ui: Vec<f64> = vec![0.0; n];
        let mut uj: Vec<f64> = vec![0.0; n];
        let sae = ShapeAnalysisEdge::new();

        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i);
            let ei = self.analyzer.wire_data().edge(i);
            let ej = self.analyzer.wire_data().edge(j);
            vi[(i - 1) as usize] = sae.last_vertex(&ei);
            vj[(j - 1) as usize] = sae.first_vertex(&ej);
            ef[(i - 1) as usize] = ei.clone();

            let mut upre = self.analyzer.u_previous(i);
            let mut ufol = self.analyzer.u_following(j);
            if stat < 4 {
                let (_, _, cl) = sae.curve3d(&ei, true);
                upre = cl;
            }
            if stat < 3 || stat == 4 {
                let (_, cf, _) = sae.curve3d(&ej, true);
                ufol = cf;
            }
            ui[(i - 1) as usize] = upre;
            uj[(j - 1) as usize] = ufol;
        }

        let b = Builder;
        for i in 1..=nb {
            let mut e1 = ef[(i - 1) as usize].clone();
            e1.set_orientation(Orientation::Forward);
            let (va, vb) = top_exp::vertices(&e1, false);
            e1.as_shape().set_free(true);
            let _ = b.remove(e1.as_shape(), va.as_shape());
            let _ = b.remove(e1.as_shape(), vb.as_shape());
        }

        let prec = self.analyzer.precision();
        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i);
            let mut v1 = vi[(i - 1) as usize].clone();
            let _v2 = &vj[(j - 1) as usize];
            let e1 = ef[(i - 1) as usize].clone();
            let e2 = ef[(j - 1) as usize].clone();
            let upre = ui[(i - 1) as usize];
            let ufol = uj[(j - 1) as usize];

            if stat > 2 {
                let _ = b.update_vertex(&v1, &Pnt::from_xyz(self.analyzer.position(i)), prec);
            }
            if stat > 0 {
                let _ = b.update_vertex_on_edge(&v1, upre, &e1, prec);
                let _ = b.update_vertex_on_edge(&v1, ufol, &e2, prec);
                v1.set_orientation(Orientation::Forward);
            }
            e2.as_shape().set_free(true);
            let _ = b.add(e2.as_shape(), v1.as_shape());
            let mut v1_rev = v1;
            v1_rev.set_orientation(Orientation::Reversed);
            e1.as_shape().set_free(true);
            let _ = b.add(e1.as_shape(), v1_rev.as_shape());
            self.analyzer.set_same_vertex(i);
        }

        for i in 1..=nb {
            self.analyzer
                .wire_data_mut()
                .set(&ef[(i - 1) as usize], i);
        }
        nbfix
    }
}
