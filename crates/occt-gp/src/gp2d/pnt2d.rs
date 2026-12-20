//! gp_Pnt2d (ported from gp_Pnt2d.hxx, gp_Pnt2d.cxx).

use super::ax2d::Ax2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use super::xy::XY;
use crate::error::Result;
use crate::trsf::TrsfForm;

/// gp_Pnt2d
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pnt2d(pub XY);

impl Pnt2d {
    #[inline]
    pub const fn new(x: f64, y: f64) -> Pnt2d {
        Pnt2d(XY::new(x, y))
    }
    #[inline]
    pub const fn from_xy(c: XY) -> Pnt2d {
        Pnt2d(c)
    }
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        self.0.set_coord_index(index, xi)
    }
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64) {
        self.0.set_coord(x, y);
    }
    #[inline]
    pub fn set_x(&mut self, x: f64) {
        self.0.x = x;
    }
    #[inline]
    pub fn set_y(&mut self, y: f64) {
        self.0.y = y;
    }
    #[inline]
    pub fn set_xy(&mut self, c: XY) {
        self.0 = c;
    }
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        self.0.coord_index(index)
    }
    #[inline]
    pub fn coord(&self) -> (f64, f64) {
        self.0.coord()
    }
    #[inline]
    pub fn x(&self) -> f64 {
        self.0.x
    }
    #[inline]
    pub fn y(&self) -> f64 {
        self.0.y
    }
    #[inline]
    pub fn xy(&self) -> XY {
        self.0
    }
    #[inline]
    pub fn change_coord(&mut self) -> &mut XY {
        &mut self.0
    }
    /// gp_Pnt2d::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &Pnt2d, tol: f64) -> bool {
        self.distance(o) <= tol
    }
    /// gp_Pnt2d::Distance
    #[inline]
    pub fn distance(&self, o: &Pnt2d) -> f64 {
        let x = self.0.x - o.0.x;
        let y = self.0.y - o.0.y;
        (x * x + y * y).sqrt()
    }
    /// gp_Pnt2d::SquareDistance
    #[inline]
    pub fn square_distance(&self, o: &Pnt2d) -> f64 {
        let x = self.0.x - o.0.x;
        let y = self.0.y - o.0.y;
        x * x + y * y
    }
    /// gp_Pnt2d::Mirror(gp_Pnt2d)
    #[inline]
    pub fn mirror(&mut self, p: &Pnt2d) {
        self.0.reverse();
        let mut xy = p.0;
        xy.multiply(2.0);
        self.0 += xy;
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt2d) -> Pnt2d {
        let mut r = *self;
        r.mirror(p);
        r
    }
    /// gp_Pnt2d::Mirror(gp_Ax2d)
    #[inline]
    pub fn mirror_ax2d(&mut self, a: &Ax2d) {
        let mut t = Trsf2d::new();
        t.set_mirror_ax2d(a);
        t.transforms(&mut self.0);
    }
    #[inline]
    pub fn mirrored_ax2d(&self, a: &Ax2d) -> Pnt2d {
        let mut r = *self;
        r.mirror_ax2d(a);
        r
    }
    /// gp_Pnt2d::Rotate
    #[inline]
    pub fn rotate(&mut self, p: &Pnt2d, ang: f64) {
        let mut t = Trsf2d::new();
        t.set_rotation(p, ang);
        t.transforms(&mut self.0);
    }
    #[inline]
    pub fn rotated(&self, p: &Pnt2d, ang: f64) -> Pnt2d {
        let mut r = *self;
        r.rotate(p, ang);
        r
    }
    /// gp_Pnt2d::Scale
    #[inline]
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        let mut xy = p.0;
        xy.multiply(1.0 - s);
        self.0.multiply(s);
        self.0 += xy;
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Pnt2d {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    /// gp_Pnt2d::Transform
    #[inline]
    pub fn transform(&mut self, t: &Trsf2d) {
        match t.form() {
            TrsfForm::Identity => {}
            TrsfForm::Translation => self.0 += *t.translation_part(),
            TrsfForm::Scale => {
                self.0.multiply(t.scale_factor());
                self.0 += *t.translation_part();
            }
            TrsfForm::PntMirror => {
                self.0.reverse();
                self.0 += *t.translation_part();
            }
            _ => t.transforms(&mut self.0),
        }
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Pnt2d {
        let mut r = *self;
        r.transform(t);
        r
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec2d) {
        self.0 += v.0;
    }
    #[inline]
    pub fn translated(&self, v: &Vec2d) -> Pnt2d {
        let mut r = *self;
        r.0 += v.0;
        r
    }
    /// gp_Pnt2d::Translate(P1, P2)
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) {
        self.0 += p2.0;
        self.0.subtract(p1.0);
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt2d, p2: &Pnt2d) -> Pnt2d {
        let mut r = *self;
        r.translate_2p(p1, p2);
        r
    }
}
