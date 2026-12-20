//! Port of `HLRAlgo_Coincidence.hxx`, `HLRAlgo_Intersection.{hxx,lxx,cxx}`,
//! `HLRAlgo_Interference.hxx`, `HLRAlgo_Interference_0.cxx`.

use occt_topo::top_abs::{Orientation, State};

/// `HLRAlgo_Coincidence`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coincidence {
    my_fe: i32,
    my_param: f64,
    my_st_bef: State,
    my_st_aft: State,
}

impl Default for Coincidence {
    fn default() -> Self {
        Self {
            my_fe: 0,
            my_param: 0.0,
            my_st_bef: State::In,
            my_st_aft: State::In,
        }
    }
}

impl Coincidence {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn set_2d(&mut self, fe: i32, param: f64) {
        self.my_fe = fe;
        self.my_param = param;
    }

    #[inline]
    pub fn set_state_3d(&mut self, st_bef: State, st_aft: State) {
        self.my_st_bef = st_bef;
        self.my_st_aft = st_aft;
    }

    #[inline]
    pub fn value_2d(&self) -> (i32, f64) {
        (self.my_fe, self.my_param)
    }

    #[inline]
    pub fn state_3d(&self) -> (State, State) {
        (self.my_st_bef, self.my_st_aft)
    }
}

/// `HLRAlgo_Intersection`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Intersection {
    pub orientation: Orientation,
    pub seg_index: i32,
    pub index: i32,
    pub level: i32,
    pub parameter: f64,
    pub tolerance: f32,
    pub state: State,
}

impl Default for Intersection {
    fn default() -> Self {
        Self {
            orientation: Orientation::Forward,
            seg_index: 0,
            index: 0,
            level: 0,
            parameter: 0.0,
            tolerance: 0.0,
            state: State::On,
        }
    }
}

impl Intersection {
    pub fn new(
        orientation: Orientation,
        level: i32,
        seg_index: i32,
        index: i32,
        parameter: f64,
        tolerance: f32,
        state: State,
    ) -> Self {
        Self {
            orientation,
            seg_index,
            index,
            level,
            parameter,
            tolerance,
            state,
        }
    }
}

/// `HLRAlgo_Interference`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interference {
    pub intersection: Intersection,
    pub boundary: Coincidence,
    pub orientation: Orientation,
    pub transition: Orientation,
    pub boundary_transition: Orientation,
}

impl Default for Interference {
    fn default() -> Self {
        Self {
            intersection: Intersection::default(),
            boundary: Coincidence::default(),
            orientation: Orientation::Forward,
            transition: Orientation::Forward,
            boundary_transition: Orientation::Forward,
        }
    }
}

impl Interference {
    pub fn new(
        intersection: Intersection,
        boundary: Coincidence,
        orientation: Orientation,
        transition: Orientation,
        boundary_transition: Orientation,
    ) -> Self {
        Self {
            intersection,
            boundary,
            orientation,
            transition,
            boundary_transition,
        }
    }
}

/// `HLRAlgo_InterferenceList`.
pub type InterferenceList = Vec<Interference>;
