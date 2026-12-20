//! Port of `HLRBRep_EdgeInterferenceTool.{hxx,lxx,cxx}`, `HLRBRep_VertexList.{hxx,cxx}`,
//! `HLRBRep_EdgeIList.{hxx,cxx}`, `HLRBRep_EdgeBuilder.{hxx,cxx}`,
//! and `TopCnx_EdgeFaceTransition.{hxx,cxx}`.

use crate::hlralgo::{Interference, InterferenceList, Intersection};
use occt_classify::top_trans::CurveTransition;
use occt_gp::{Dir, Dir2d};
use occt_topo::top_abs::{Orientation, State};

/// `TopCnx_EdgeFaceTransition`.
#[derive(Clone, Debug, Default)]
pub struct EdgeFaceTransition {
    trans: CurveTransition,
    first: bool,
    nb_bound: i32,
}

impl EdgeFaceTransition {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn reset(&mut self, tgt: &Dir, norm: &Dir, curv: f64) {
        self.trans.reset_full(*tgt, *norm, curv);
        self.first = true;
        self.nb_bound = 0;
    }

    pub fn add_interference(
        &mut self,
        tola: f64,
        tgt: &Dir,
        norm: &Dir,
        curv: f64,
        or: Orientation,
        tr: Orientation,
        btr: Orientation,
    ) {
        self.trans.compare(tola, tgt, norm, curv, tr, or);
        let _ = btr;
        self.nb_bound += 1;
        self.first = false;
    }

    pub fn transition(&self) -> Orientation {
        let bef = self.trans.state_before();
        let aft = self.trans.state_after();
        match (bef, aft) {
            (State::In, State::In) => Orientation::Internal,
            (State::In, State::Out) => Orientation::Reversed,
            (State::Out, State::In) => Orientation::Forward,
            _ => Orientation::External,
        }
    }

    pub fn boundary_transition(&self) -> Orientation {
        self.transition()
    }
}

/// Callback trait giving `EdgeInterferenceTool` access to edge bounds and 2D local geometry.
pub trait InterferenceGeom {
    fn edge_bounds(&self) -> ((f64, f32, usize), (f64, f32, usize));
    fn local_le_geometry_2d(&self, param: f64) -> (Dir2d, Dir2d, f64);
    fn local_fe_geometry_2d(&self, fe: i32, param: f64) -> (Dir2d, Dir2d, f64);
}

/// `HLRBRep_EdgeInterferenceTool`.
#[derive(Clone, Debug)]
pub struct EdgeInterferenceTool {
    inter: [Intersection; 2],
    cur: usize,
}

impl Default for EdgeInterferenceTool {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeInterferenceTool {
    pub fn new() -> Self {
        Self {
            inter: [Intersection::default(), Intersection::default()],
            cur: 0,
        }
    }

    pub fn load_edge(&mut self, geom: &impl InterferenceGeom) {
        let ((p1, t1, v1), (p2, t2, v2)) = geom.edge_bounds();
        self.inter[0].parameter = p1;
        self.inter[0].tolerance = t1;
        self.inter[0].index = v1 as i32;
        self.inter[1].parameter = p2;
        self.inter[1].tolerance = t2;
        self.inter[1].index = v2 as i32;
    }

    #[inline] pub fn init_vertices(&mut self) { self.cur = 0; }
    #[inline] pub fn more_vertices(&self) -> bool { self.cur < 2 }
    #[inline] pub fn next_vertex(&mut self) { self.cur += 1; }
    #[inline] pub fn current_vertex(&self) -> &Intersection { &self.inter[self.cur] }
    #[inline] pub fn current_orientation(&self) -> Orientation {
        if self.cur == 0 { Orientation::Forward } else { Orientation::Reversed }
    }
    #[inline] pub fn is_periodic(&self) -> bool { false }

    pub fn edge_geometry(&self, geom: &impl InterferenceGeom, param: f64) -> (Dir, Dir, f64) {
        let (tg, nm, cr) = geom.local_le_geometry_2d(param);
        (
            Dir::from_xyz(occt_gp::XYZ::new(tg.x(), tg.y(), 0.0))
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(1.0, 0.0, 0.0))),
            Dir::from_xyz(occt_gp::XYZ::new(nm.x(), nm.y(), 0.0))
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 1.0, 0.0))),
            cr,
        )
    }

    pub fn same_interferences(&self, i1: &Interference, i2: &Interference) -> bool {
        let ind1 = i1.intersection.index;
        let ind2 = i2.intersection.index;
        ind1 != 0 && ind2 != 0 && ind1 == ind2
    }

    pub fn same_vertex_and_interference(&self, i: &Interference) -> bool {
        if i.intersection.index == self.inter[self.cur].index {
            return true;
        }
        i.intersection.orientation == self.current_orientation()
    }

    pub fn interference_boundary_geometry(
        &self,
        geom: &impl InterferenceGeom,
        i: &Interference,
    ) -> (Dir, Dir, f64) {
        let (fe, param) = i.boundary.value_2d();
        let (tg, nm, cr) = geom.local_fe_geometry_2d(fe, param);
        (
            Dir::from_xyz(occt_gp::XYZ::new(tg.x(), tg.y(), 0.0))
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(1.0, 0.0, 0.0))),
            Dir::from_xyz(occt_gp::XYZ::new(nm.x(), nm.y(), 0.0))
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 1.0, 0.0))),
            cr,
        )
    }

    #[inline]
    pub fn parameter_of_interference(&self, i: &Interference) -> f64 {
        i.intersection.parameter
    }
}

/// `HLRBRep_EdgeIList`.
pub struct EdgeIList;

impl EdgeIList {
    pub fn add_interference(il: &mut InterferenceList, i: Interference, t: &EdgeInterferenceTool) {
        let p = t.parameter_of_interference(&i);
        if let Some(pos) = il.iter().position(|e| p < t.parameter_of_interference(e)) {
            il.insert(pos, i);
        } else {
            il.push(i);
        }
    }

    pub fn process_complex(
        il: &mut InterferenceList,
        t: &EdgeInterferenceTool,
        geom: &impl InterferenceGeom,
    ) {
        let tol_ang = 0.0001;
        let mut trans_tool = EdgeFaceTransition::new();
        let mut i1 = 0usize;
        while i1 < il.len() {
            if i1 + 1 < il.len() && t.same_interferences(&il[i1], &il[i1 + 1]) {
                let (tgt_e, norm_e, curv_e) =
                    t.edge_geometry(geom, t.parameter_of_interference(&il[i1]));
                trans_tool.reset(&tgt_e, &norm_e, curv_e);
                let (tgt_i, norm_i, curv_i) = t.interference_boundary_geometry(geom, &il[i1]);
                trans_tool.add_interference(
                    tol_ang,
                    &tgt_i,
                    &norm_i,
                    curv_i,
                    il[i1].orientation,
                    il[i1].transition,
                    il[i1].boundary_transition,
                );
                let mut i2 = i1 + 1;
                while i2 < il.len() && t.same_interferences(&il[i1], &il[i2]) {
                    let (tgt_i2, norm_i2, curv_i2) =
                        t.interference_boundary_geometry(geom, &il[i2]);
                    trans_tool.add_interference(
                        tol_ang,
                        &tgt_i2,
                        &norm_i2,
                        curv_i2,
                        il[i2].orientation,
                        il[i2].transition,
                        il[i2].boundary_transition,
                    );
                    il.remove(i2);
                }
                il[i1].transition = trans_tool.transition();
                il[i1].boundary_transition = trans_tool.boundary_transition();
                let _ = &mut i2;
            }
            i1 += 1;
        }
    }
}

/// `HLRBRep_VertexList` — merges vertices of an edge with its sorted interference list.
#[derive(Clone, Debug)]
pub struct VertexList {
    entries: Vec<(bool, Intersection)>, // (is_boundary_vertex, intersection)
    cur: usize,
}

impl VertexList {
    pub fn new(il: &InterferenceList, t: &mut EdgeInterferenceTool) -> Self {
        let mut entries = Vec::with_capacity(il.len() + 2);
        t.init_vertices();
        let mut ii = 0usize;
        while t.more_vertices() && ii < il.len() {
            let v = *t.current_vertex();
            let inf = &il[ii];
            if t.same_vertex_and_interference(inf) {
                entries.push((true, v));
                t.next_vertex();
                ii += 1;
            } else if v.parameter < inf.intersection.parameter {
                entries.push((true, v));
                t.next_vertex();
            } else {
                entries.push((false, inf.intersection));
                ii += 1;
            }
        }
        while t.more_vertices() {
            entries.push((true, *t.current_vertex()));
            t.next_vertex();
        }
        while ii < il.len() {
            entries.push((false, il[ii].intersection));
            ii += 1;
        }
        Self { entries, cur: 0 }
    }

    #[inline] pub fn more(&self) -> bool { self.cur < self.entries.len() }
    #[inline] pub fn next(&mut self) { self.cur += 1; }
    #[inline] pub fn is_boundary(&self) -> bool { self.entries[self.cur].0 }
    #[inline] pub fn value(&self) -> &Intersection { &self.entries[self.cur].1 }
}

/// `HLRBRep_EdgeBuilder` — builds IN / ON / OUT intervals along an edge from its sorted interferences.
#[derive(Clone, Debug)]
pub struct EdgeBuilder {
    pub state_intervals: Vec<(State, f64, f32, f64, f32)>,
}

impl EdgeBuilder {
    /// Compute state intervals `(state, p_start, tol_start, p_end, tol_end)` along `[p_sta, p_end]`.
    pub fn build(
        p_sta: f64,
        tol_sta: f32,
        p_end: f64,
        tol_end: f32,
        il: &InterferenceList,
        initial_state: State,
    ) -> Self {
        let mut intervals = Vec::new();
        let mut cur_state = initial_state;
        let mut cur_p = p_sta;
        let mut cur_t = tol_sta;

        for inf in il {
            let p = inf.intersection.parameter.clamp(p_sta, p_end);
            let t = inf.intersection.tolerance;
            if p > cur_p + (cur_t as f64) * 0.5 {
                intervals.push((cur_state, cur_p, cur_t, p, t));
            }
            cur_state = match inf.transition {
                Orientation::Forward => State::In,
                Orientation::Reversed => State::Out,
                Orientation::Internal => cur_state,
                Orientation::External => cur_state,
            };
            cur_p = p;
            cur_t = t;
        }
        if p_end > cur_p + (cur_t as f64) * 0.5 {
            intervals.push((cur_state, cur_p, cur_t, p_end, tol_end));
        }
        Self { state_intervals: intervals }
    }

    /// Iterate intervals matching `state` (e.g. `State::In` for hidden parts).
    pub fn intervals_with_state(&self, state: State) -> impl Iterator<Item = (f64, f32, f64, f32)> + '_ {
        self.state_intervals
            .iter()
            .filter(move |(s, ..)| *s == state)
            .map(|&(_, p1, t1, p2, t2)| (p1, t1, p2, t2))
    }
}
