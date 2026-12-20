//! gp_Pnt methods (ported from gp_Pnt.hxx, gp_Pnt.cxx). The type is defined in xyz.rs.

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::error::Result;
use crate::trsf::{Trsf, TrsfForm};
use crate::xyz::{Pnt, Vec3, XYZ};

impl Pnt {
    /// gp_Pnt(gp_XYZ)
    #[inline]
    pub const fn from_xyz(c: XYZ) -> Pnt {
        Pnt(c)
    }
    /// gp_Pnt::SetCoord(Index, Xi), 1-based.
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        self.0.set_coord_index(index, xi)
    }
    /// gp_Pnt::SetCoord(X, Y, Z)
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64, z: f64) {
        self.0.set_coord(x, y, z);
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
    pub fn set_z(&mut self, z: f64) {
        self.0.z = z;
    }
    #[inline]
    pub fn set_xyz(&mut self, c: XYZ) {
        self.0 = c;
    }
    /// gp_Pnt::Coord(Index), 1-based.
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        self.0.coord_index(index)
    }
    #[inline]
    pub fn coord(&self) -> (f64, f64, f64) {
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
    pub fn z(&self) -> f64 {
        self.0.z
    }
    /// gp_Pnt::ChangeCoord
    #[inline]
    pub fn change_coord(&mut self) -> &mut XYZ {
        &mut self.0
    }
    /// gp_Pnt::BaryCenter
    #[inline]
    pub fn bary_center(&mut self, alpha: f64, p: &Pnt, beta: f64) {
        let c = self.0;
        self.0.set_linear_form_a2(alpha, c, beta, p.0);
        self.0.divide(alpha + beta);
    }
    /// gp_Pnt::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &Pnt, lin_tol: f64) -> bool {
        self.distance(o) <= lin_tol
    }
    /// gp_Pnt::Distance
    #[inline]
    pub fn distance(&self, o: &Pnt) -> f64 {
        self.square_distance(o).sqrt()
    }
    /// gp_Pnt::SquareDistance
    #[inline]
    pub fn square_distance(&self, o: &Pnt) -> f64 {
        let dx = self.0.x - o.0.x;
        let dy = self.0.y - o.0.y;
        let dz = self.0.z - o.0.z;
        dx * dx + dy * dy + dz * dz
    }
    /// gp_Pnt::Mirror(gp_Pnt)
    #[inline]
    pub fn mirror(&mut self, p: &Pnt) {
        self.0.reverse();
        let mut xyz = p.0;
        xyz.multiply(2.0);
        self.0 += xyz;
    }
    /// gp_Pnt::Mirrored(gp_Pnt)
    #[inline]
    pub fn mirrored(&self, p: &Pnt) -> Pnt {
        let mut r = *self;
        r.mirror(p);
        r
    }
    /// gp_Pnt::Mirror(gp_Ax1)
    #[inline]
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        let t = Trsf::mirror_ax1(a1);
        t.transforms(&mut self.0);
    }
    /// gp_Pnt::Mirrored(gp_Ax1)
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Pnt {
        let mut r = *self;
        r.mirror_ax1(a1);
        r
    }
    /// gp_Pnt::Mirror(gp_Ax2)
    #[inline]
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        let t = Trsf::mirror_ax2(a2);
        t.transforms(&mut self.0);
    }
    /// gp_Pnt::Mirrored(gp_Ax2)
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Pnt {
        let mut r = *self;
        r.mirror_ax2(a2);
        r
    }
    /// gp_Pnt::Rotate
    #[inline]
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        let t = Trsf::rotation(a1, ang);
        t.transforms(&mut self.0);
    }
    /// gp_Pnt::Rotated
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Pnt {
        let mut r = *self;
        r.rotate(a1, ang);
        r
    }
    /// gp_Pnt::Scale
    #[inline]
    pub fn scale(&mut self, p: &Pnt, s: f64) {
        let mut xyz = p.0;
        xyz.multiply(1.0 - s);
        self.0.multiply(s);
        self.0 += xyz;
    }
    /// gp_Pnt::Scaled
    #[inline]
    pub fn scaled(&self, p: &Pnt, s: f64) -> Pnt {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    /// gp_Pnt::Transform
    #[inline]
    pub fn transform(&mut self, t: &Trsf) {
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
    /// gp_Pnt::Transformed
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Pnt {
        let mut r = *self;
        r.transform(t);
        r
    }
    /// gp_Pnt::Translate(gp_Vec)
    #[inline]
    pub fn translate(&mut self, v: &Vec3) {
        self.0 += v.0;
    }
    /// gp_Pnt::Translated(gp_Vec)
    #[inline]
    pub fn translated(&self, v: &Vec3) -> Pnt {
        let mut r = *self;
        r.0 += v.0;
        r
    }
    /// gp_Pnt::Translate(P1, P2)
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.0 += p2.0;
        self.0.subtract(p1.0);
    }
    /// gp_Pnt::Translated(P1, P2)
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt, p2: &Pnt) -> Pnt {
        let mut r = *self;
        r.translate_2p(p1, p2);
        r
    }
}
