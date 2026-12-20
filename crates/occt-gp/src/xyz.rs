//! gp_XYZ, plus the type definitions of gp_Pnt, gp_Vec, gp_Dir (ported from gp_XYZ.hxx/.cxx, gp_Pnt.hxx,
//! gp_Vec.hxx, gp_Dir.hxx). The methods of Pnt, Vec3 and Dir live in pnt.rs, vec.rs and dir.rs.

use crate::error::{Error, Result};
use crate::mat::Mat;
use crate::precision::REAL_SMALL as RESOLUTION;

/// gp_XYZ: three coordinates.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct XYZ {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl XYZ {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    /// gp_XYZ::SetCoord(X, Y, Z)
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64, z: f64) {
        self.x = x;
        self.y = y;
        self.z = z;
    }
    /// gp_XYZ::SetCoord(Index, Xi), 1-based.
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        match index {
            1 => self.x = xi,
            2 => self.y = xi,
            3 => self.z = xi,
            _ => return Err(Error::OutOfRange("gp_XYZ::SetCoord")),
        }
        Ok(())
    }
    /// gp_XYZ::Coord(Index), 1-based.
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        match index {
            1 => Ok(self.x),
            2 => Ok(self.y),
            3 => Ok(self.z),
            _ => Err(Error::OutOfRange("gp_XYZ::Coord")),
        }
    }
    /// gp_XYZ::Coord(X, Y, Z)
    #[inline]
    pub fn coord(&self) -> (f64, f64, f64) {
        (self.x, self.y, self.z)
    }
    #[inline]
    pub fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    pub fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    #[inline]
    pub fn set_z(&mut self, z: f64) {
        self.z = z;
    }
    #[inline]
    pub fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    pub fn y(&self) -> f64 {
        self.y
    }
    #[inline]
    pub fn z(&self) -> f64 {
        self.z
    }
    /// gp_XYZ::Modulus
    #[inline]
    pub fn modulus(self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }
    /// gp_XYZ::SquareModulus
    #[inline]
    pub fn square_modulus(self) -> f64 {
        self.x * self.x + self.y * self.y + self.z * self.z
    }
    /// gp_XYZ::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &XYZ, tolerance: f64) -> bool {
        (self.x - o.x).abs() < tolerance && (self.y - o.y).abs() < tolerance && (self.z - o.z).abs() < tolerance
    }
    /// gp_XYZ::Added
    #[inline]
    pub fn added(self, o: XYZ) -> XYZ {
        XYZ::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
    /// gp_XYZ::Cross
    #[inline]
    pub fn cross(&mut self, r: XYZ) {
        let xr = self.y * r.z - self.z * r.y;
        let yr = self.z * r.x - self.x * r.z;
        self.z = self.x * r.y - self.y * r.x;
        self.x = xr;
        self.y = yr;
    }
    /// gp_XYZ::Crossed
    #[inline]
    pub fn crossed(self, o: XYZ) -> XYZ {
        XYZ::new(self.y * o.z - self.z * o.y, self.z * o.x - self.x * o.z, self.x * o.y - self.y * o.x)
    }
    /// gp_XYZ::CrossMagnitude
    #[inline]
    pub fn cross_magnitude(self, r: XYZ) -> f64 {
        self.cross_square_magnitude(r).sqrt()
    }
    /// gp_XYZ::CrossSquareMagnitude
    #[inline]
    pub fn cross_square_magnitude(self, r: XYZ) -> f64 {
        let xr = self.y * r.z - self.z * r.y;
        let yr = self.z * r.x - self.x * r.z;
        let zr = self.x * r.y - self.y * r.x;
        xr * xr + yr * yr + zr * zr
    }
    /// gp_XYZ::CrossCross: self ^ (c1 ^ c2)
    #[inline]
    pub fn cross_cross(&mut self, c1: XYZ, c2: XYZ) {
        let cx = c1.y * c2.z - c1.z * c2.y;
        let cy = c1.z * c2.x - c1.x * c2.z;
        let cz = c1.x * c2.y - c1.y * c2.x;
        let xr = self.y * cz - self.z * cy;
        let yr = self.z * cx - self.x * cz;
        self.z = self.x * cy - self.y * cx;
        self.x = xr;
        self.y = yr;
    }
    /// gp_XYZ::CrossCrossed
    #[inline]
    pub fn cross_crossed(self, c1: XYZ, c2: XYZ) -> XYZ {
        let mut r = self;
        r.cross_cross(c1, c2);
        r
    }
    /// gp_XYZ::Divide
    #[inline]
    pub fn divide(&mut self, s: f64) {
        self.x /= s;
        self.y /= s;
        self.z /= s;
    }
    /// gp_XYZ::Divided
    #[inline]
    pub fn divided(self, s: f64) -> XYZ {
        XYZ::new(self.x / s, self.y / s, self.z / s)
    }
    /// gp_XYZ::Dot
    #[inline]
    pub fn dot(self, o: XYZ) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// gp_XYZ::DotCross: self . (c1 ^ c2)
    #[inline]
    pub fn dot_cross(self, c1: XYZ, c2: XYZ) -> f64 {
        let xr = c1.y * c2.z - c1.z * c2.y;
        let yr = c1.z * c2.x - c1.x * c2.z;
        let zr = c1.x * c2.y - c1.y * c2.x;
        self.x * xr + self.y * yr + self.z * zr
    }
    /// gp_XYZ::Multiply(Scalar)
    #[inline]
    pub fn multiply(&mut self, s: f64) {
        self.x *= s;
        self.y *= s;
        self.z *= s;
    }
    /// gp_XYZ::Multiply(gp_XYZ): coordinate by coordinate.
    #[inline]
    pub fn multiply_xyz(&mut self, o: XYZ) {
        self.x *= o.x;
        self.y *= o.y;
        self.z *= o.z;
    }
    /// gp_XYZ::Multiply(gp_Mat): self = M * self.
    #[inline]
    pub fn multiply_mat(&mut self, m: &Mat) {
        let (x, y, z) = (self.x, self.y, self.z);
        let a = &m.m;
        self.x = a[0][0] * x + a[0][1] * y + a[0][2] * z;
        self.y = a[1][0] * x + a[1][1] * y + a[1][2] * z;
        self.z = a[2][0] * x + a[2][1] * y + a[2][2] * z;
    }
    /// gp_XYZ::Multiplied (scalar)
    #[inline]
    pub fn multiplied(self, s: f64) -> XYZ {
        XYZ::new(self.x * s, self.y * s, self.z * s)
    }
    /// gp_XYZ::Multiplied(gp_XYZ)
    #[inline]
    pub fn multiplied_xyz(self, o: XYZ) -> XYZ {
        XYZ::new(self.x * o.x, self.y * o.y, self.z * o.z)
    }
    /// gp_XYZ::Multiplied(gp_Mat): M * self.
    #[inline]
    pub fn multiplied_mat(self, m: &Mat) -> XYZ {
        let mut r = self;
        r.multiply_mat(m);
        r
    }
    /// gp_XYZ::Normalize; Err when the modulus is <= gp::Resolution().
    #[inline]
    pub fn normalize(&mut self) -> Result<()> {
        let d = self.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction("gp_XYZ::Normalize() - vector has zero norm"));
        }
        self.x /= d;
        self.y /= d;
        self.z /= d;
        Ok(())
    }
    /// gp_XYZ::Normalized
    #[inline]
    pub fn normalized(self) -> Result<XYZ> {
        let d = self.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction("gp_XYZ::Normalized() - vector has zero norm"));
        }
        Ok(XYZ::new(self.x / d, self.y / d, self.z / d))
    }
    /// gp_XYZ::Reverse
    #[inline]
    pub fn reverse(&mut self) {
        self.x = -self.x;
        self.y = -self.y;
        self.z = -self.z;
    }
    /// gp_XYZ::Reversed
    #[inline]
    pub fn reversed(self) -> XYZ {
        XYZ::new(-self.x, -self.y, -self.z)
    }
    /// gp_XYZ::Subtract
    #[inline]
    pub fn subtract(&mut self, o: XYZ) {
        self.x -= o.x;
        self.y -= o.y;
        self.z -= o.z;
    }
    /// gp_XYZ::Subtracted
    #[inline]
    pub fn subtracted(self, o: XYZ) -> XYZ {
        XYZ::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
    /// gp_XYZ::SetLinearForm(A1, XYZ1, A2, XYZ2, A3, XYZ3, XYZ4)
    #[inline]
    #[allow(clippy::too_many_arguments)] // OCCT's signature
    pub fn set_linear_form_a3_xyz4(&mut self, a1: f64, v1: XYZ, a2: f64, v2: XYZ, a3: f64, v3: XYZ, v4: XYZ) {
        self.x = a1 * v1.x + a2 * v2.x + a3 * v3.x + v4.x;
        self.y = a1 * v1.y + a2 * v2.y + a3 * v3.y + v4.y;
        self.z = a1 * v1.z + a2 * v2.z + a3 * v3.z + v4.z;
    }
    /// gp_XYZ::SetLinearForm(A1, XYZ1, A2, XYZ2, A3, XYZ3)
    #[inline]
    pub fn set_linear_form_a3(&mut self, a1: f64, v1: XYZ, a2: f64, v2: XYZ, a3: f64, v3: XYZ) {
        self.x = a1 * v1.x + a2 * v2.x + a3 * v3.x;
        self.y = a1 * v1.y + a2 * v2.y + a3 * v3.y;
        self.z = a1 * v1.z + a2 * v2.z + a3 * v3.z;
    }
    /// gp_XYZ::SetLinearForm(A1, XYZ1, A2, XYZ2, XYZ3)
    #[inline]
    pub fn set_linear_form_a2_xyz3(&mut self, a1: f64, v1: XYZ, a2: f64, v2: XYZ, v3: XYZ) {
        self.x = a1 * v1.x + a2 * v2.x + v3.x;
        self.y = a1 * v1.y + a2 * v2.y + v3.y;
        self.z = a1 * v1.z + a2 * v2.z + v3.z;
    }
    /// gp_XYZ::SetLinearForm(A1, XYZ1, A2, XYZ2)
    #[inline]
    pub fn set_linear_form_a2(&mut self, a1: f64, v1: XYZ, a2: f64, v2: XYZ) {
        self.x = a1 * v1.x + a2 * v2.x;
        self.y = a1 * v1.y + a2 * v2.y;
        self.z = a1 * v1.z + a2 * v2.z;
    }
    /// gp_XYZ::SetLinearForm(A1, XYZ1, XYZ2)
    #[inline]
    pub fn set_linear_form_a1_xyz2(&mut self, a1: f64, v1: XYZ, v2: XYZ) {
        self.x = a1 * v1.x + v2.x;
        self.y = a1 * v1.y + v2.y;
        self.z = a1 * v1.z + v2.z;
    }
    /// gp_XYZ::SetLinearForm(XYZ1, XYZ2)
    #[inline]
    pub fn set_linear_form(&mut self, v1: XYZ, v2: XYZ) {
        self.x = v1.x + v2.x;
        self.y = v1.y + v2.y;
        self.z = v1.z + v2.z;
    }
    /// The coordinates as an array.
    #[inline]
    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}

impl std::ops::Add for XYZ {
    type Output = XYZ;
    #[inline]
    fn add(self, o: XYZ) -> XYZ {
        self.added(o)
    }
}
impl std::ops::Sub for XYZ {
    type Output = XYZ;
    #[inline]
    fn sub(self, o: XYZ) -> XYZ {
        self.subtracted(o)
    }
}
impl std::ops::Mul<f64> for XYZ {
    type Output = XYZ;
    #[inline]
    fn mul(self, s: f64) -> XYZ {
        self.multiplied(s)
    }
}
impl std::ops::Mul<XYZ> for f64 {
    type Output = XYZ;
    #[inline]
    fn mul(self, v: XYZ) -> XYZ {
        v.multiplied(self)
    }
}
impl std::ops::Neg for XYZ {
    type Output = XYZ;
    #[inline]
    fn neg(self) -> XYZ {
        self.reversed()
    }
}
/// gp_XYZ::Add (`+=`).
impl std::ops::AddAssign for XYZ {
    #[inline]
    fn add_assign(&mut self, o: XYZ) {
        self.x += o.x;
        self.y += o.y;
        self.z += o.z;
    }
}
impl std::ops::SubAssign for XYZ {
    #[inline]
    fn sub_assign(&mut self, o: XYZ) {
        self.subtract(o)
    }
}

/// gp_Pnt: a point.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pnt(pub XYZ);

/// gp_Vec: a vector.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec3(pub XYZ);

/// gp_Dir: a unit vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dir(pub(crate) XYZ);

impl Pnt {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Pnt(XYZ::new(x, y, z))
    }
    pub fn xyz(self) -> XYZ {
        self.0
    }
}

impl Vec3 {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Vec3(XYZ::new(x, y, z))
    }
    pub fn xyz(self) -> XYZ {
        self.0
    }
}

impl Dir {
    pub fn xyz(self) -> XYZ {
        self.0
    }
}
