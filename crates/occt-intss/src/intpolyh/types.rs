//! Port of IntPolyh_Point, IntPolyh_Edge, IntPolyh_Couple, IntPolyh_StartPoint, IntPolyh_SectionLine,
//! IntPolyh_PointNormal and the IntPolyh_Array template (IntPolyh_Array.hxx and the ArrayOf* typedefs).

use crate::adaptor::Surface;
use crate::Result;
use occt_gp::precision;

/// IntPolyh_Array: a dynamic array whose storage outlives its item count. OCCT's `Init(N)` writes a
/// default element at index N (growing the storage when needed) and keeps every other stored element, so
/// re-filling an array reuses the stale elements of the previous fill; `IncrementNbItems` grows the storage by
/// `increment` when the count reaches it. The port keeps those semantics exactly (they change results when a
/// triangulation is rebuilt on the enlarged zone).
#[derive(Clone, Debug)]
pub struct PolyArray<T> {
    items: Vec<T>,
    nb_allocated: i32,
    nb_items: i32,
    increment: i32,
}

impl<T: Clone + Default> Default for PolyArray<T> {
    fn default() -> Self {
        PolyArray::new()
    }
}

impl<T: Clone + Default> PolyArray<T> {
    /// IntPolyh_Array(256)
    pub fn new() -> Self {
        PolyArray { items: Vec::new(), nb_allocated: 0, nb_items: 0, increment: 256 }
    }
    /// Init(N): NCollection_DynamicArray::SetValue(N, T()).
    pub fn init(&mut self, n: i32) {
        let n_us = n.max(0) as usize;
        if n_us < self.items.len() {
            self.items[n_us] = T::default();
        } else {
            self.items.resize(n_us + 1, T::default());
        }
        self.nb_allocated = n;
    }
    /// IncrementNbItems
    pub fn increment_nb_items(&mut self) {
        self.nb_items += 1;
        if self.nb_items >= self.nb_allocated {
            let n = self.nb_allocated + self.increment;
            self.init(n);
        }
    }
    /// GetN
    pub fn get_n(&self) -> i32 {
        self.nb_allocated
    }
    /// NbItems
    #[inline]
    pub fn nb_items(&self) -> i32 {
        self.nb_items
    }
    /// SetNbItems
    pub fn set_nb_items(&mut self, n: i32) {
        self.nb_items = n;
    }
    /// The stored elements (more than `nb_items` when the storage is larger).
    pub fn stored(&self) -> &[T] {
        &self.items
    }
}

impl<T> std::ops::Index<i32> for PolyArray<T> {
    type Output = T;
    #[inline]
    fn index(&self, i: i32) -> &T {
        &self.items[i as usize]
    }
}
impl<T> std::ops::IndexMut<i32> for PolyArray<T> {
    #[inline]
    fn index_mut(&mut self, i: i32) -> &mut T {
        &mut self.items[i as usize]
    }
}

/// IntPolyh_Point: a mesh node (3D point with its surface parameters).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub u: f64,
    pub v: f64,
    /// PartOfCommon: 0 inside the common box, else the out-codes.
    pub poc: i32,
    pub degenerated: bool,
}

impl Default for Point {
    fn default() -> Self {
        Point { x: 0.0, y: 0.0, z: 0.0, u: 0.0, v: 0.0, poc: 1, degenerated: false }
    }
}

impl Point {
    pub fn new(x: f64, y: f64, z: f64, u: f64, v: f64) -> Point {
        Point { x, y, z, u, v, poc: 1, degenerated: false }
    }
    /// Set(x, y, z, u, v, II = 1); the degenerated flag is kept.
    #[inline]
    pub fn set(&mut self, x: f64, y: f64, z: f64, u: f64, v: f64) {
        self.x = x;
        self.y = y;
        self.z = z;
        self.u = u;
        self.v = v;
        self.poc = 1;
    }
    /// Middle: the surface point at the middle of the parameters of two points.
    pub fn middle(&mut self, s: &Surface, p1: &Point, p2: &Point) -> Result<()> {
        self.u = (p1.u + p2.u) * 0.5;
        self.v = (p1.v + p2.v) * 0.5;
        let p = s.value(self.u, self.v)?;
        self.x = p.x();
        self.y = p.y();
        self.z = p.z();
        Ok(())
    }
    #[inline]
    pub fn add(&self, p: &Point) -> Point {
        Point { x: self.x + p.x, y: self.y + p.y, z: self.z + p.z, u: self.u + p.u, v: self.v + p.v, ..Point::default() }
    }
    #[inline]
    pub fn sub(&self, p: &Point) -> Point {
        Point { x: self.x - p.x, y: self.y - p.y, z: self.z - p.z, u: self.u - p.u, v: self.v - p.v, ..Point::default() }
    }
    /// Divide: the zero point when |rr| <= Precision::Computational().
    #[inline]
    pub fn divide(&self, rr: f64) -> Point {
        if rr.abs() > precision::computational() {
            Point { x: self.x / rr, y: self.y / rr, z: self.z / rr, u: self.u / rr, v: self.v / rr, ..Point::default() }
        } else {
            Point::default()
        }
    }
    #[inline]
    pub fn mul(&self, rr: f64) -> Point {
        Point { x: self.x * rr, y: self.y * rr, z: self.z * rr, u: self.u * rr, v: self.v * rr, ..Point::default() }
    }
    #[inline]
    pub fn square_modulus(&self) -> f64 {
        self.x * self.x + self.y * self.y + self.z * self.z
    }
    #[inline]
    pub fn square_distance(&self, p: &Point) -> f64 {
        (self.x - p.x) * (self.x - p.x) + (self.y - p.y) * (self.y - p.y) + (self.z - p.z) * (self.z - p.z)
    }
    #[inline]
    pub fn dot(&self, b: &Point) -> f64 {
        self.x * b.x + self.y * b.y + self.z * b.z
    }
    /// Cross: sets x, y, z to a ^ b (u, v and the flags are kept).
    #[inline]
    pub fn cross(&mut self, a: &Point, b: &Point) {
        self.x = a.y * b.z - a.z * b.y;
        self.y = a.z * b.x - a.x * b.z;
        self.z = a.x * b.y - a.y * b.x;
    }
}

/// IntPolyh_Edge
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge {
    pub point1: i32,
    pub point2: i32,
    pub triangle1: i32,
    pub triangle2: i32,
}

impl Default for Edge {
    fn default() -> Self {
        Edge { point1: -1, point2: -1, triangle1: -1, triangle2: -1 }
    }
}

/// IntPolyh_Couple: a pair of interfering triangles with the cosine of the angle between their normals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Couple {
    pub index1: i32,
    pub index2: i32,
    pub analyzed: bool,
    pub angle: f64,
}

impl Default for Couple {
    fn default() -> Self {
        Couple { index1: -1, index2: -1, analyzed: false, angle: -2.0 }
    }
}

impl Couple {
    pub fn new(t1: i32, t2: i32, angle: f64) -> Couple {
        Couple { index1: t1, index2: t2, analyzed: false, angle }
    }
    /// IsEqual: the same pair in either order.
    pub fn is_equal(&self, o: &Couple) -> bool {
        (self.index1 == o.index1 && self.index2 == o.index2) || (self.index1 == o.index2 && self.index2 == o.index1)
    }
}

/// IntPolyh_StartPoint
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StartPoint {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub u1: f64,
    pub v1: f64,
    pub u2: f64,
    pub v2: f64,
    pub lambda1: f64,
    pub lambda2: f64,
    pub angle: f64,
    pub t1: i32,
    pub e1: i32,
    pub t2: i32,
    pub e2: i32,
    pub chain_list: i32,
}

impl Default for StartPoint {
    fn default() -> Self {
        StartPoint {
            x: 0.0,
            y: 0.0,
            z: 0.0,
            u1: 0.0,
            v1: 0.0,
            u2: 0.0,
            v2: 0.0,
            lambda1: -1.0,
            lambda2: -1.0,
            angle: -2.0,
            t1: -1,
            e1: -2,
            t2: -1,
            e2: -2,
            chain_list: -1,
        }
    }
}

const MY_CONFUSION_PRECISION: f64 = 10.0e-12;

impl StartPoint {
    #[inline]
    pub fn set_xyz(&mut self, x: f64, y: f64, z: f64) {
        self.x = x;
        self.y = y;
        self.z = z;
    }
    #[inline]
    pub fn set_uv1(&mut self, u: f64, v: f64) {
        self.u1 = u;
        self.v1 = v;
    }
    #[inline]
    pub fn set_uv2(&mut self, u: f64, v: f64) {
        self.u2 = u;
        self.v2 = v;
    }
    #[inline]
    pub fn set_couple_value(&mut self, t1: i32, t2: i32) {
        self.t1 = t1;
        self.t2 = t2;
    }
    /// GetEdgePoints: the points of the start point's edge in `tri` (first, second, last) and the surface (1, 2)
    /// whose edge it is, 0 when none.
    pub fn get_edge_points(&self, tri: &super::Triangle) -> (i32, Option<(i32, i32, i32)>) {
        let pick = |e: i32| match e {
            1 => Some((tri.points[0], tri.points[1], tri.points[2])),
            2 => Some((tri.points[1], tri.points[2], tri.points[0])),
            3 => Some((tri.points[2], tri.points[0], tri.points[1])),
            _ => None,
        };
        if self.e1 != -1 {
            (1, pick(self.e1))
        } else if self.e2 != -1 {
            (2, pick(self.e2))
        } else {
            (0, None)
        }
    }
    /// CheckSameSP: 1 when `sp` is the same start point. (OCCT also prints both points when e1 == e2 == -2.)
    pub fn check_same_sp(&self, sp: &StartPoint) -> i32 {
        let mut test = 0;
        if ((self.e1 >= -1) && (self.e1 == sp.e1)) || ((self.e2 >= -1) && (self.e2 == sp.e2)) {
            if ((self.lambda1 > -MY_CONFUSION_PRECISION) && ((self.lambda1 - sp.lambda1).abs() < MY_CONFUSION_PRECISION))
                || ((self.lambda2 > -MY_CONFUSION_PRECISION)
                    && ((self.lambda2 - sp.lambda2).abs() < MY_CONFUSION_PRECISION))
            {
                test = 1;
            }
        }
        if (test == 0) && ((self.e1 == -1) || (self.e2 == -1)) {
            if ((sp.u1 - self.u1).abs() < MY_CONFUSION_PRECISION) && ((sp.v1 - self.v1).abs() < MY_CONFUSION_PRECISION) {
                test = 1;
            }
        }
        test
    }
}

/// IntPolyh_SectionLine: a sequence of start points. OCCT keeps one default point at the end (Init appends it,
/// each point is written over it and a new one appended); `NbStartPoints` is the length minus one.
#[derive(Clone, Debug, Default)]
pub struct SectionLine {
    seq: Vec<StartPoint>,
}

impl SectionLine {
    /// Init: appends the trailing point when the sequence is empty.
    pub fn init(&mut self) {
        if self.seq.is_empty() {
            self.increment_nb_start_points();
        }
    }
    /// GetN: the length of the sequence (trailing point included).
    pub fn get_n(&self) -> i32 {
        self.seq.len() as i32
    }
    /// NbStartPoints
    pub fn nb_start_points(&self) -> i32 {
        self.seq.len() as i32 - 1
    }
    /// IncrementNbStartPoints: appends a default point.
    pub fn increment_nb_start_points(&mut self) {
        self.seq.push(StartPoint::default());
    }
    /// Prepend
    pub fn prepend(&mut self, sp: StartPoint) {
        self.seq.insert(0, sp);
    }
    /// Value(i), 0-based.
    pub fn value(&self, i: i32) -> &StartPoint {
        &self.seq[i as usize]
    }
    /// ChangeValue(i), 0-based.
    pub fn change_value(&mut self, i: i32) -> &mut StartPoint {
        &mut self.seq[i as usize]
    }
    /// The start points (without the trailing one).
    pub fn points(&self) -> &[StartPoint] {
        &self.seq[..self.seq.len().saturating_sub(1)]
    }
}

/// IntPolyh_PointNormal
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PointNormal {
    pub point: occt_gp::Pnt,
    pub normal: occt_gp::Vec3,
}

pub type ArrayOfPoints = PolyArray<Point>;
pub type ArrayOfEdges = PolyArray<Edge>;
pub type ArrayOfTriangles = PolyArray<super::Triangle>;
pub type ArrayOfSectionLines = PolyArray<SectionLine>;
pub type ArrayOfTangentZones = PolyArray<StartPoint>;
pub type ArrayOfPointNormal = PolyArray<PointNormal>;
