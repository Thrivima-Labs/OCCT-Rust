//! Port of `IntTools_PntOnFace.{hxx,cxx}` and `IntTools_PntOn2Faces.{hxx,cxx}` (OCCT 8.0.2).

use occt_gp::Pnt;
use occt_topo::Face;

/// Contains a face, a 3D point, corresponding UV parameters and a validity flag.
#[derive(Debug, Clone)]
pub struct PntOnFace {
    my_is_valid: bool,
    my_pnt: Pnt,
    my_u: f64,
    my_v: f64,
    my_face: Option<Face>,
}

impl Default for PntOnFace {
    fn default() -> Self {
        Self::new()
    }
}

impl PntOnFace {
    pub fn new() -> Self {
        Self {
            my_is_valid: false,
            my_pnt: Pnt::default(),
            my_u: 99.0,
            my_v: 99.0,
            my_face: None,
        }
    }

    pub fn init(&mut self, f: Face, p: Pnt, u: f64, v: f64) {
        self.my_face = Some(f);
        self.my_pnt = p;
        self.my_u = u;
        self.my_v = v;
    }

    #[inline]
    pub fn set_face(&mut self, f: Face) {
        self.my_face = Some(f);
    }

    #[inline]
    pub fn set_pnt(&mut self, p: Pnt) {
        self.my_pnt = p;
    }

    #[inline]
    pub fn set_parameters(&mut self, u: f64, v: f64) {
        self.my_u = u;
        self.my_v = v;
    }

    #[inline]
    pub fn set_valid(&mut self, flag: bool) {
        self.my_is_valid = flag;
    }

    #[inline]
    pub fn valid(&self) -> bool {
        self.my_is_valid
    }

    #[inline]
    pub fn is_valid(&self) -> bool {
        self.my_is_valid
    }

    #[inline]
    pub fn face(&self) -> Option<&Face> {
        self.my_face.as_ref()
    }

    #[inline]
    pub fn pnt(&self) -> &Pnt {
        &self.my_pnt
    }

    #[inline]
    pub fn parameters(&self) -> (f64, f64) {
        (self.my_u, self.my_v)
    }
}

/// Contains two `PntOnFace` values and a validity flag.
#[derive(Debug, Clone, Default)]
pub struct PntOn2Faces {
    my_is_valid: bool,
    my_pnt1: PntOnFace,
    my_pnt2: PntOnFace,
}

impl PntOn2Faces {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn new(p1: PntOnFace, p2: PntOnFace) -> Self {
        Self { my_is_valid: false, my_pnt1: p1, my_pnt2: p2 }
    }

    #[inline]
    pub fn set_p1(&mut self, p1: PntOnFace) {
        self.my_pnt1 = p1;
    }

    #[inline]
    pub fn set_p2(&mut self, p2: PntOnFace) {
        self.my_pnt2 = p2;
    }

    #[inline]
    pub fn set_valid(&mut self, flag: bool) {
        self.my_is_valid = flag;
    }

    #[inline]
    pub fn p1(&self) -> &PntOnFace {
        &self.my_pnt1
    }

    #[inline]
    pub fn p2(&self) -> &PntOnFace {
        &self.my_pnt2
    }

    #[inline]
    pub fn is_valid(&self) -> bool {
        self.my_is_valid
    }
}
