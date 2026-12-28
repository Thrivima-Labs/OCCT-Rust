//! Plain 3-vectors for the Gauss-map arithmetic, converted to `occt_gp` types only at the edges.

use occt_gp::{Dir, Pnt};

pub(super) type V3 = [f64; 3];

pub(super) fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(super) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(super) fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(super) fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

pub(super) fn dist(a: V3, b: V3) -> f64 {
    norm(sub(a, b))
}

pub(super) fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    (n > 1e-300).then(|| scale(a, 1.0 / n))
}

/// `a` turned by `t` about the unit axis `d`, for `a ⊥ d`.
pub(super) fn turn(a: V3, d: V3, t: f64) -> V3 {
    add(scale(a, occt_libm::cos(t)), scale(cross(d, a), occt_libm::sin(t)))
}

/// The angle in `[0, 2π)` from `a` to `b` counterclockwise about `d` (both `⊥ d`).
pub(super) fn angle_about(a: V3, b: V3, d: V3) -> f64 {
    let t = dot(d, cross(a, b)).atan2(dot(a, b));
    if t < 0.0 {
        t + std::f64::consts::TAU
    } else {
        t
    }
}

/// Any unit vector orthogonal to the unit vector `n`.
pub(super) fn any_ortho(n: V3) -> V3 {
    let k = if n[0].abs() <= n[1].abs() && n[0].abs() <= n[2].abs() {
        [1.0, 0.0, 0.0]
    } else if n[1].abs() <= n[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    unit(cross(n, k)).unwrap_or([1.0, 0.0, 0.0])
}

pub(super) fn of_pnt(p: &Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}

pub(super) fn of_dir(d: &Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}

pub(super) fn pnt(a: V3) -> Pnt {
    Pnt::new(a[0], a[1], a[2])
}

pub(super) fn dir(a: V3) -> Option<Dir> {
    Dir::new(a[0], a[1], a[2]).ok()
}
