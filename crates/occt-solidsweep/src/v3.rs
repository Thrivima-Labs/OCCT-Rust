//! Small fixed-size vector helpers used by the numerical parts (no allocation, no Result).

pub type V3 = [f64; 3];
pub type V2 = [f64; 2];

#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
#[inline]
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 {
        mul(a, 1.0 / n)
    } else {
        a
    }
}
#[inline]
pub fn add2(a: V2, b: V2) -> V2 {
    [a[0] + b[0], a[1] + b[1]]
}
#[inline]
pub fn sub2(a: V2, b: V2) -> V2 {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
pub fn mul2(a: V2, s: f64) -> V2 {
    [a[0] * s, a[1] * s]
}
#[inline]
pub fn dot2(a: V2, b: V2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
#[inline]
pub fn cross2(a: V2, b: V2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
#[inline]
pub fn norm2(a: V2) -> f64 {
    dot2(a, a).sqrt()
}
#[inline]
pub fn dist2(a: V2, b: V2) -> f64 {
    norm2(sub2(a, b))
}
#[inline]
pub fn lerp2(a: V2, b: V2, t: f64) -> V2 {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

/// A unit vector square to `a` (any one).
pub fn perpendicular(a: V3) -> V3 {
    let a = unit(a);
    let pick = if a[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else if a[1].abs() < 0.6 {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    unit(sub(pick, mul(a, dot(pick, a))))
}

pub fn from_pnt(p: &occt_gp::Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}
pub fn from_vec(v: &occt_gp::Vec3) -> V3 {
    [v.x(), v.y(), v.z()]
}
pub fn from_dir(d: &occt_gp::Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}
pub fn pnt(a: V3) -> occt_gp::Pnt {
    occt_gp::Pnt::new(a[0], a[1], a[2])
}
pub fn vec(a: V3) -> occt_gp::Vec3 {
    occt_gp::Vec3::new(a[0], a[1], a[2])
}
