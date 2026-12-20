//! Port of `IntTools_CommonPrt.{hxx,cxx}` (OCCT 8.0.2).

use occt_gp::Pnt;
use occt_topo::{Edge, ShapeEnum};

use crate::range::Range;

/// Describes a common part between two edges in 3D space.
#[derive(Debug)]
pub struct CommonPrt {
    my_edge1: Option<Edge>,
    my_edge2: Option<Edge>,
    my_type: ShapeEnum,
    my_range1: Range,
    my_vert_par1: f64,
    my_vert_par2: f64,
    my_ranges2: Vec<Range>,
    my_all_null_flag: bool,
    my_pnt1: Pnt,
    my_pnt2: Pnt,
}

impl Default for CommonPrt {
    fn default() -> Self {
        Self::new()
    }
}

impl Clone for CommonPrt {
    /// Faithful copy of `IntTools_CommonPrt(const IntTools_CommonPrt& Other)`:
    /// note that OCCT initializes `myAllNullFlag` to `false` in the copy constructor.
    fn clone(&self) -> Self {
        Self {
            my_edge1: self.my_edge1.clone(),
            my_edge2: self.my_edge2.clone(),
            my_type: self.my_type,
            my_range1: self.my_range1,
            my_vert_par1: self.my_vert_par1,
            my_vert_par2: self.my_vert_par2,
            my_ranges2: self.my_ranges2.clone(),
            my_all_null_flag: false,
            my_pnt1: self.my_pnt1,
            my_pnt2: self.my_pnt2,
        }
    }
}

impl CommonPrt {
    pub fn new() -> Self {
        Self {
            my_edge1: None,
            my_edge2: None,
            my_type: ShapeEnum::Shape,
            my_range1: Range::empty(),
            my_vert_par1: 0.0,
            my_vert_par2: 0.0,
            my_ranges2: Vec::new(),
            my_all_null_flag: false,
            my_pnt1: Pnt::new(0.0, 0.0, 0.0),
            my_pnt2: Pnt::new(0.0, 0.0, 0.0),
        }
    }

    /// Faithful port of `IntTools_CommonPrt::Assign` (appends `other.my_ranges2` without clearing).
    pub fn assign(&mut self, other: &CommonPrt) {
        self.my_edge1 = other.my_edge1.clone();
        self.my_edge2 = other.my_edge2.clone();
        self.my_type = other.my_type;
        self.my_range1 = other.my_range1;
        self.my_vert_par1 = other.my_vert_par1;
        self.my_vert_par2 = other.my_vert_par2;
        self.my_pnt1 = other.my_pnt1;
        self.my_pnt2 = other.my_pnt2;
        self.my_ranges2.extend_from_slice(&other.my_ranges2);
        self.my_all_null_flag = other.my_all_null_flag;
    }

    /// Faithful clone preserving `my_all_null_flag` (for Rust code needing a true copy).
    pub fn clone_full(&self) -> Self {
        Self {
            my_edge1: self.my_edge1.clone(),
            my_edge2: self.my_edge2.clone(),
            my_type: self.my_type,
            my_range1: self.my_range1,
            my_vert_par1: self.my_vert_par1,
            my_vert_par2: self.my_vert_par2,
            my_ranges2: self.my_ranges2.clone(),
            my_all_null_flag: self.my_all_null_flag,
            my_pnt1: self.my_pnt1,
            my_pnt2: self.my_pnt2,
        }
    }

    #[inline]
    pub fn set_edge1(&mut self, e: Edge) {
        self.my_edge1 = Some(e);
    }

    #[inline]
    pub fn set_edge2(&mut self, e: Edge) {
        self.my_edge2 = Some(e);
    }

    #[inline]
    pub fn set_type(&mut self, t: ShapeEnum) {
        self.my_type = t;
    }

    #[inline]
    pub fn set_range1(&mut self, r: Range) {
        self.my_range1 = r;
    }

    #[inline]
    pub fn set_range1_bounds(&mut self, tf: f64, tl: f64) {
        self.my_range1.set_first(tf);
        self.my_range1.set_last(tl);
    }

    #[inline]
    pub fn append_range2(&mut self, r: Range) {
        self.my_ranges2.push(r);
    }

    #[inline]
    pub fn append_range2_bounds(&mut self, tf: f64, tl: f64) {
        self.my_ranges2.push(Range::new(tf, tl));
    }

    #[inline]
    pub fn set_vertex_parameter1(&mut self, t: f64) {
        self.my_vert_par1 = t;
    }

    #[inline]
    pub fn set_vertex_parameter2(&mut self, t: f64) {
        self.my_vert_par2 = t;
    }

    #[inline]
    pub fn edge1(&self) -> Option<&Edge> {
        self.my_edge1.as_ref()
    }

    #[inline]
    pub fn edge2(&self) -> Option<&Edge> {
        self.my_edge2.as_ref()
    }

    #[inline]
    pub fn shape_type(&self) -> ShapeEnum {
        self.my_type
    }

    #[inline]
    pub fn range1(&self) -> &Range {
        &self.my_range1
    }

    #[inline]
    pub fn range1_bounds(&self) -> (f64, f64) {
        (self.my_range1.first(), self.my_range1.last())
    }

    #[inline]
    pub fn ranges2(&self) -> &[Range] {
        &self.my_ranges2
    }

    #[inline]
    pub fn ranges2_mut(&mut self) -> &mut Vec<Range> {
        &mut self.my_ranges2
    }

    #[inline]
    pub fn vertex_parameter1(&self) -> f64 {
        self.my_vert_par1
    }

    #[inline]
    pub fn vertex_parameter2(&self) -> f64 {
        self.my_vert_par2
    }

    pub fn copy_to(&self, cp: &mut CommonPrt) {
        cp.my_edge1 = self.my_edge1.clone();
        cp.my_edge2 = self.my_edge2.clone();
        cp.my_type = self.my_type;
        cp.my_range1 = self.my_range1;
        cp.my_vert_par1 = self.my_vert_par1;
        cp.my_vert_par2 = self.my_vert_par2;
        cp.my_ranges2.extend_from_slice(&self.my_ranges2);
    }

    #[inline]
    pub fn set_all_null_flag(&mut self, flag: bool) {
        self.my_all_null_flag = flag;
    }

    #[inline]
    pub fn all_null_flag(&self) -> bool {
        self.my_all_null_flag
    }

    #[inline]
    pub fn set_bounding_points(&mut self, p1: Pnt, p2: Pnt) {
        self.my_pnt1 = p1;
        self.my_pnt2 = p2;
    }

    #[inline]
    pub fn bounding_points(&self) -> (Pnt, Pnt) {
        (self.my_pnt1, self.my_pnt2)
    }
}
