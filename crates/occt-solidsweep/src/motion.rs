//! Rigid motions a tool can be swept along.
//!
//! The three motions here are one-parameter subgroups of the rigid motions: a slide (pure
//! translation), a turn about a fixed axis and a screw (a turn with a proportional slide along the
//! same axis). For all three the velocity field is the same at every instant and is carried into
//! itself by the motion, so the curve along which a moving face touches what it sweeps (its
//! *characteristic*, where the face normal is square to the velocity) is fixed on the tool. That is
//! what makes their envelopes exact: the characteristic swept by the motion is an extrusion, a
//! revolution or a helicoid.
//!
//! Each motion also has *orbit coordinates*: a projection `π(x) = q` onto a plane that is constant
//! along every orbit (line, circle or helix), and an orbit parameter `s(x)` that the motion at
//! time `t` advances by exactly `t`. The tool's *shadow* `D = π(tool)` then settles the swept solid
//! everywhere the motion carries the tool wholly past.

use crate::error::{Result, SweepError};
use crate::v3::*;
use occt_gp::{Ax1, Trsf, Vec3};
use std::f64::consts::PI;

/// A rigid motion, parameterized by `t`. At `t = 0` the tool is where it was built.
#[derive(Clone, Debug)]
pub enum Motion {
    /// Translation: at time `t` the tool is moved by `t · direction`.
    Slide { direction: Vec3 },
    /// Turn about `axis`, right-handed; `t` is the angle in radians.
    Turn { axis: Ax1 },
    /// Screw about `axis`: turned by `t` radians (right-handed about the axis direction) and moved
    /// `lead · t / 2π` along it. A negative lead makes a left-handed screw.
    Screw { axis: Ax1, lead: f64 },
}

impl Motion {
    /// A slide along `direction` (its length is the distance moved per unit of `t`).
    pub fn slide(direction: Vec3) -> Motion {
        Motion::Slide { direction }
    }
    /// A turn about `axis` (angles in radians).
    pub fn turn(axis: Ax1) -> Motion {
        Motion::Turn { axis }
    }
    /// A screw about `axis` that rises `lead` per whole turn (angles in radians).
    pub fn screw(axis: Ax1, lead: f64) -> Motion {
        if lead == 0.0 {
            Motion::Turn { axis }
        } else {
            Motion::Screw { axis, lead }
        }
    }

    /// The placement at time `t`.
    pub fn trsf(&self, t: f64) -> Trsf {
        let mut tr = Trsf::new();
        match self {
            Motion::Slide { direction } => tr.set_translation(&direction.multiplied(t)),
            Motion::Turn { axis } => tr.set_rotation(axis, t),
            Motion::Screw { axis, lead } => {
                let mut rot = Trsf::new();
                rot.set_rotation(axis, t);
                let d = Vec3::from_dir(axis.direction()).multiplied(lead * t / (2.0 * PI));
                tr.set_translation(&d);
                tr = tr.multiplied(&rot);
            }
        }
        tr
    }

    pub(crate) fn frame(&self) -> Result<Frame> {
        match self {
            Motion::Slide { direction } => {
                let d = from_vec(direction);
                let n = norm(d);
                if !(n.is_finite() && n > 1e-12) {
                    return Err(SweepError::BadMotion("the slide has no direction".into()));
                }
                let dh = mul(d, 1.0 / n);
                let e1 = perpendicular(dh);
                let e2 = cross(dh, e1);
                Ok(Frame::Linear {
                    e1,
                    e2,
                    d,
                    inv_d2: 1.0 / (n * n),
                })
            }
            Motion::Turn { axis } => Ok(Frame::axial(axis, 0.0)),
            Motion::Screw { axis, lead } => {
                if !lead.is_finite() {
                    return Err(SweepError::BadMotion(
                        "the screw's lead is not finite".into(),
                    ));
                }
                Ok(Frame::axial(axis, lead / (2.0 * PI)))
            }
        }
    }
}

impl From<occt_motion::Steady> for Motion {
    fn from(s: occt_motion::Steady) -> Motion {
        match s {
            occt_motion::Steady::Slide { direction } => Motion::Slide { direction },
            occt_motion::Steady::Turn { axis } => Motion::Turn { axis },
            occt_motion::Steady::Screw { axis, lead } => Motion::Screw { axis, lead },
        }
    }
}

impl From<&Motion> for occt_motion::Steady {
    fn from(m: &Motion) -> occt_motion::Steady {
        match *m {
            Motion::Slide { direction } => occt_motion::Steady::Slide { direction },
            Motion::Turn { axis } => occt_motion::Steady::Turn { axis },
            Motion::Screw { axis, lead } => occt_motion::Steady::Screw { axis, lead },
        }
    }
}

/// A steady motion is a rigid motion like any other (and says that it is steady).
impl occt_motion::RigidMotion for Motion {
    fn pose(&self, t: f64) -> occt_motion::Pose {
        occt_motion::Steady::from(self).pose_at(t)
    }
    fn twist(&self, _t: f64) -> occt_motion::Twist {
        occt_motion::Steady::from(self).twist_const()
    }
    fn twist_d1(&self, _t: f64) -> occt_motion::Twist {
        occt_motion::Twist::default()
    }
    fn steady(&self) -> Option<occt_motion::SteadyForm> {
        occt_motion::RigidMotion::steady(&occt_motion::Steady::from(self))
    }
    fn speed_bound(&self, y: [f64; 3], t0: f64, t1: f64) -> Option<f64> {
        occt_motion::RigidMotion::speed_bound(&occt_motion::Steady::from(self), y, t0, t1)
    }
}

/// The steady orbit frame of the instantaneous twist `(w, v)` (body coordinates): the motion
/// that keeps that twist for ever, whose characteristic curves are the general motion's at that
/// instant (`n̂ · V = 0` does not depend on the twist's size).
pub(crate) fn frame_of_twist(w: V3, v: V3, scale: f64) -> Result<Frame> {
    let (nw, nv) = (norm(w), norm(v));
    if !(nw.is_finite() && nv.is_finite()) || nw * scale + nv <= 1e-300 {
        return Err(SweepError::BadMotion(
            "the motion stands still at some instant".into(),
        ));
    }
    // a turn so slow that no point of the tool turns measurably: a slide
    if nw * scale <= 1e-13 * nv {
        let d = mul(v, 1.0 / nv);
        let e1 = perpendicular(d);
        return Ok(Frame::Linear {
            e1,
            e2: cross(d, e1),
            d,
            inv_d2: 1.0,
        });
    }
    let a = mul(w, 1.0 / nw);
    // ω × x + v = ω × (x − o) + k ω, o = ω × v / |ω|², k = ω · v / |ω|²
    let o = mul(cross(w, v), 1.0 / (nw * nw));
    let k = dot(w, v) / (nw * nw);
    let e1 = perpendicular(a);
    Ok(Frame::Axial {
        o,
        e1,
        e2: cross(a, e1),
        a,
        k,
    })
}

/// Orbit coordinates of a motion (see the module docs).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Frame {
    /// Slide: `q = (x·e1, x·e2)`, `s = x·d / |d|²`.
    Linear { e1: V3, e2: V3, d: V3, inv_d2: f64 },
    /// Turn (`k = 0`) or screw: `q = (r, z − kθ)`, `s = θ` (unwrapped near a reference angle).
    Axial {
        o: V3,
        e1: V3,
        e2: V3,
        a: V3,
        k: f64,
    },
    /// Screw in global helical coordinates: `s = z / k` (height along the axis over the rise per
    /// radian) and `q = R(−s)·(x, y)`, the point where the helix through `x` crosses the plane
    /// `z = 0` through `o`. The screw is then an exact slide in `s`: every helix is one `q`, the
    /// volume element is `|k| dq ds`, and nothing is singular on the axis (`q = 0` is the axis
    /// itself, a line the screw slides along). Used where the axis passes through the tool.
    Helical {
        o: V3,
        e1: V3,
        e2: V3,
        a: V3,
        k: f64,
    },
}

impl Frame {
    /// Global helical coordinates for the screw about `axis` rising `k` per radian (`k ≠ 0`).
    pub fn helical(axis: &Ax1, k: f64) -> Frame {
        let a = from_dir(axis.direction());
        let e1 = perpendicular(a);
        let e2 = cross(a, e1);
        Frame::Helical {
            o: from_pnt(axis.location()),
            e1,
            e2,
            a,
            k,
        }
    }

    pub(crate) fn axial(axis: &Ax1, k: f64) -> Frame {
        let a = from_dir(axis.direction());
        let e1 = perpendicular(a);
        let e2 = cross(a, e1);
        Frame::Axial {
            o: from_pnt(axis.location()),
            e1,
            e2,
            a,
            k,
        }
    }

    /// Velocity of the motion at `x` (the same at every instant).
    #[inline]
    pub fn velocity(&self, x: V3) -> V3 {
        match *self {
            Frame::Linear { d, .. } => d,
            Frame::Axial { o, a, k, .. } | Frame::Helical { o, a, k, .. } => {
                add(cross(a, sub(x, o)), mul(a, k))
            }
        }
    }

    /// Derivative of the velocity field along `w`.
    #[inline]
    pub fn dvelocity(&self, w: V3) -> V3 {
        match *self {
            Frame::Linear { .. } => [0.0; 3],
            Frame::Axial { a, .. } | Frame::Helical { a, .. } => cross(a, w),
        }
    }

    /// `(q, s)` of `x`; for axial frames `s` is the angle unwrapped into `(sref − π, sref + π]`.
    #[inline]
    pub fn project(&self, x: V3, sref: f64) -> (V2, f64) {
        match *self {
            Frame::Linear { e1, e2, d, inv_d2 } => ([dot(x, e1), dot(x, e2)], dot(x, d) * inv_d2),
            Frame::Axial { o, e1, e2, a, k } => {
                let p = sub(x, o);
                let (px, py, pz) = (dot(p, e1), dot(p, e2), dot(p, a));
                let r = px.hypot(py);
                let mut th = py.atan2(px);
                th += 2.0 * PI * ((sref - th) / (2.0 * PI)).round();
                ([r, pz - k * th], th)
            }
            Frame::Helical { o, e1, e2, a, k } => {
                let p = sub(x, o);
                let (px, py, pz) = (dot(p, e1), dot(p, e2), dot(p, a));
                let s = pz / k;
                let (sn, c) = occt_libm::sin_cos(s);
                ([px * c + py * sn, -px * sn + py * c], s)
            }
        }
    }

    /// Jacobian of `q` at `x` (rows: dq0/dx, dq1/dx), for the unwrapped branch.
    #[inline]
    pub fn dproject(&self, x: V3) -> [V3; 2] {
        match *self {
            Frame::Linear { e1, e2, .. } => [e1, e2],
            Frame::Axial { o, e1, e2, a, k } => {
                let p = sub(x, o);
                let (px, py) = (dot(p, e1), dot(p, e2));
                let r2 = px * px + py * py;
                let r = r2.sqrt().max(1e-300);
                let dr = add(mul(e1, px / r), mul(e2, py / r));
                let dth = add(mul(e1, -py / r2.max(1e-300)), mul(e2, px / r2.max(1e-300)));
                [dr, sub(a, mul(dth, k))]
            }
            Frame::Helical { o, e1, e2, a, k } => {
                let p = sub(x, o);
                let (px, py, pz) = (dot(p, e1), dot(p, e2), dot(p, a));
                let (sn, c) = occt_libm::sin_cos(pz / k);
                let (q0, q1) = (px * c + py * sn, -px * sn + py * c);
                [
                    add(add(mul(e1, c), mul(e2, sn)), mul(a, q1 / k)),
                    add(add(mul(e1, -sn), mul(e2, c)), mul(a, -q0 / k)),
                ]
            }
        }
    }

    /// The point with orbit coordinates `(q, s)`.
    #[inline]
    pub fn lift(&self, q: V2, s: f64) -> V3 {
        match *self {
            Frame::Linear { e1, e2, d, .. } => add(add(mul(e1, q[0]), mul(e2, q[1])), mul(d, s)),
            Frame::Axial { o, e1, e2, a, k } => {
                let (c, sn) = (occt_libm::cos(s), occt_libm::sin(s));
                add(
                    o,
                    add(
                        add(mul(e1, q[0] * c), mul(e2, q[0] * sn)),
                        mul(a, q[1] + k * s),
                    ),
                )
            }
            Frame::Helical { o, e1, e2, a, k } => {
                let (sn, c) = occt_libm::sin_cos(s);
                add(
                    o,
                    add(
                        add(mul(e1, q[0] * c - q[1] * sn), mul(e2, q[0] * sn + q[1] * c)),
                        mul(a, k * s),
                    ),
                )
            }
        }
    }

    pub fn is_axial(&self) -> bool {
        matches!(self, Frame::Axial { .. })
    }
}
