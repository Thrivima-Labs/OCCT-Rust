//! Port of `IntTools_Root.{hxx,cxx}` (OCCT 8.0.2).

use occt_topo::State;

/// Describes a root of a 1-variable function for Edge/Edge and Edge/Surface algorithms.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Root {
    my_root: f64,
    my_type: i32,
    my_layer_height: f64,
    my_state_before: State,
    my_state_after: State,
    my_t1: f64,
    my_t2: f64,
    my_f1: f64,
    my_f2: f64,
}

impl Default for Root {
    fn default() -> Self {
        Self::empty()
    }
}

impl Root {
    pub fn empty() -> Self {
        Self {
            my_root: 0.0,
            my_type: -1,
            my_layer_height: 0.0,
            my_state_before: State::Unknown,
            my_state_after: State::Unknown,
            my_t1: 0.0,
            my_t2: 0.0,
            my_f1: 0.0,
            my_f2: 0.0,
        }
    }

    pub fn new(root: f64, root_type: i32) -> Self {
        Self {
            my_root: root,
            my_type: root_type,
            my_layer_height: 0.0,
            my_state_before: State::Unknown,
            my_state_after: State::Unknown,
            my_t1: 0.0,
            my_t2: 0.0,
            my_f1: 0.0,
            my_f2: 0.0,
        }
    }

    #[inline]
    pub fn set_root(&mut self, root: f64) {
        self.my_root = root;
    }

    #[inline]
    pub fn set_type(&mut self, root_type: i32) {
        self.my_type = root_type;
    }

    #[inline]
    pub fn set_state_before(&mut self, state: State) {
        self.my_state_before = state;
    }

    #[inline]
    pub fn set_state_after(&mut self, state: State) {
        self.my_state_after = state;
    }

    #[inline]
    pub fn set_layer_height(&mut self, h: f64) {
        self.my_layer_height = h;
    }

    #[inline]
    pub fn set_interval(&mut self, t1: f64, t2: f64, f1: f64, f2: f64) {
        self.my_t1 = t1;
        self.my_t2 = t2;
        self.my_f1 = f1;
        self.my_f2 = f2;
    }

    #[inline]
    pub fn root(&self) -> f64 {
        self.my_root
    }

    #[inline]
    pub fn root_type(&self) -> i32 {
        self.my_type
    }

    #[inline]
    pub fn state_before(&self) -> State {
        self.my_state_before
    }

    #[inline]
    pub fn state_after(&self) -> State {
        self.my_state_after
    }

    #[inline]
    pub fn layer_height(&self) -> f64 {
        self.my_layer_height
    }

    #[inline]
    pub fn interval(&self) -> (f64, f64, f64, f64) {
        (self.my_t1, self.my_t2, self.my_f1, self.my_f2)
    }

    pub fn is_valid(&self) -> bool {
        matches!(
            (self.my_state_before, self.my_state_after),
            (State::Out, State::In)
                | (State::Out, State::On)
                | (State::On, State::Out)
                | (State::In, State::Out)
        )
    }
}
