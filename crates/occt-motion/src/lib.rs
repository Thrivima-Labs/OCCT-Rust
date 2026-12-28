//! Rigid motions driven by one parameter, shared by the solid-sweep crates.
//!
//! A motion places a body at every value of its parameter `t`: the body point `x` (in the body's
//! own coordinates, where the tool is drawn) is at `pose(t)·x = R(t)·x + c(t)` in the world.
//!
//! - [`RigidMotion`] is the trait the sweeps take. It gives the pose and the spatial *twist*
//!   `(ω, v₀)`: the world point `y` carried by the body moves at `ω × y + v₀`. From those it derives
//!   point velocities and accelerations, the inverse placement, and (where the motion can) a bound
//!   on point speeds over a range of `t`, which is what a certified search in `t` needs.
//! - [`Steady`] is a motion of constant twist: a slide, a turn or a screw. Such a motion has orbit
//!   coordinates and exact envelope surfaces, so the sweeps send it to their steady routes.
//!   [`RigidMotion::steady`] says when a motion is one, as a [`SteadyForm`] (the steady motion,
//!   the rate and the time offset at which it runs).
//! - [`Composed`] runs several steady steps at once, each at its own rate (a ball turned about an
//!   axis while its axis slides, a planet carrier).
//! - [`VariableScrew`] turns the body about an axis while it rises by any polynomial of the turn
//!   (a screw whose lead grows along the thread).
//! - [`PathMotion`] carries the body along a curve, either without turning it
//!   ([`PathOrientation::Fixed`]) or turning with the curve ([`PathOrientation::Follow`]: the
//!   body's x axis is the curve's tangent and its z axis is as near a given "up" as the tangent
//!   allows). The body is drawn in the frame at the curve's start.
//!
//! - [`RigidMotion::breaks`] names the instants where a motion is not smooth (a path's joints:
//!   knots where its B-spline is less than C²; a Bézier counts as a B-spline of one span), and
//!   [`RigidMotion::stops`] those where it is smooth but stops turning for an instant (with the
//!   following frame, the zeros of `c′ × c″` at an inflection, found on each knot span by sign
//!   changes and touching minima of its components and kept where all of it vanishes: a sweep
//!   cuts there only for a tool with a face the bare slide keeps within itself),
//!   [`RigidMotion::piece`] gives the motion between
//!   two of them with its ends evaluated from inside, and [`RigidMotion::steady_on`] says when a
//!   range's poses are those of a steady motion run once ([`SteadyPiece`]): a path's straight
//!   stretch is a slide, its arc with the frame following about the arc's axis a turn, recognised
//!   exactly (the distance from the line or circle is a polynomial on each span, zero at `2p + 1`
//!   points) whatever the parameterization.
//!
//! Composition order: [`Composed`] applies its steps in order, the first step innermost, so
//! `pose(t) = M_n(r_n t) ∘ … ∘ M_1(r_1 t)`.
//!
//! What is steady (and only that): one steady step; slides only; turns about one and the same axis
//! with slides along that axis (a screw). Turns about *parallel but distinct* axes are not steady,
//! whatever their rates: two such turns whose rates sum to zero compose to a translation whose
//! vector goes round a circle, `(I − R(θ))(a − b)`, a curvilinear translation of changing twist.

use occt_geom::{Curve, GeomCurve, HCurve};
use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use std::f64::consts::PI;

/// A vector of three reals (world or body coordinates).
pub type V3 = [f64; 3];

#[inline]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[inline]
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn of_pnt(p: &Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}
fn of_vec(v: &Vec3) -> V3 {
    [v.x(), v.y(), v.z()]
}
fn of_dir(d: &Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}

/// A rigid placement `x ↦ R·x + c` (`r` row-major, orthonormal, determinant +1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pose {
    pub r: [[f64; 3]; 3],
    pub c: V3,
}

impl Pose {
    /// The placement that moves nothing.
    pub fn identity() -> Pose {
        Pose::translation([0.0; 3])
    }

    /// The identity.
    pub const IDENTITY: Pose = Pose {
        r: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        c: [0.0; 3],
    };

    /// `R·x + c`.
    #[inline]
    pub fn apply(&self, x: V3) -> V3 {
        add(self.rotate(x), self.c)
    }

    /// `R·x`.
    #[inline]
    pub fn rotate(&self, x: V3) -> V3 {
        [dot(self.r[0], x), dot(self.r[1], x), dot(self.r[2], x)]
    }

    /// `Rᵀ·y`.
    #[inline]
    pub fn rotate_back(&self, y: V3) -> V3 {
        let r = &self.r;
        [
            r[0][0] * y[0] + r[1][0] * y[1] + r[2][0] * y[2],
            r[0][1] * y[0] + r[1][1] * y[1] + r[2][1] * y[2],
            r[0][2] * y[0] + r[1][2] * y[1] + r[2][2] * y[2],
        ]
    }

    /// `Rᵀ·(y − c)`: the body point at the world point `y`.
    #[inline]
    pub fn apply_inverse(&self, y: V3) -> V3 {
        self.rotate_back(sub(y, self.c))
    }

    /// `self ∘ other` (other first).
    pub fn then_after(&self, other: &Pose) -> Pose {
        let mut r = [[0.0; 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = (0..3).map(|k| self.r[i][k] * other.r[k][j]).sum();
            }
        }
        Pose {
            r,
            c: self.apply(other.c),
        }
    }

    /// The inverse placement.
    pub fn inverse(&self) -> Pose {
        let mut r = [[0.0; 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = self.r[j][i];
            }
        }
        let c = mul(self.rotate_back(self.c), -1.0);
        Pose { r, c }
    }

    /// Rotation by `angle` (right-handed) about the line through `o` along the unit `a`.
    pub fn rotation(o: V3, a: V3, angle: f64) -> Pose {
        let (s, c) = occt_libm::sin_cos(angle);
        let t = 1.0 - c;
        let [x, y, z] = a;
        let r = [
            [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
            [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
            [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
        ];
        let p = Pose { r, c: [0.0; 3] };
        Pose {
            r,
            c: sub(o, p.rotate(o)),
        }
    }

    /// Translation by `d`.
    pub fn translation(d: V3) -> Pose {
        Pose {
            c: d,
            ..Pose::IDENTITY
        }
    }

    /// The same placement as a `gp_Trsf`.
    pub fn trsf(&self) -> Trsf {
        let mut tr = Trsf::new();
        let r = &self.r;
        // the rows are orthonormal, so the determinant is 1 and this cannot fail
        let _ = tr.set_values(
            r[0][0], r[0][1], r[0][2], self.c[0], r[1][0], r[1][1], r[1][2], self.c[1], r[2][0],
            r[2][1], r[2][2], self.c[2],
        );
        tr
    }
}

/// The spatial twist of a motion at one instant: the world point `y` carried by the body moves at
/// `w × y + v`.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Twist {
    pub w: V3,
    pub v: V3,
}

impl Twist {
    /// The velocity's part along `axis` of points on it (a screw's rise per unit `t`).
    pub fn v_along(&self, axis: &Ax1) -> f64 {
        dot(
            self.velocity(of_pnt(axis.location())),
            of_dir(axis.direction()),
        )
    }

    /// Velocity of the carried world point `y`.
    #[inline]
    pub fn velocity(&self, y: V3) -> V3 {
        add(cross(self.w, y), self.v)
    }

    /// The twist seen in the body's frame at placement `p`: the body point `x` moves (in body
    /// coordinates, rotated back) at `w_b × x + v_b`.
    pub fn in_body(&self, p: &Pose) -> Twist {
        Twist {
            w: p.rotate_back(self.w),
            v: p.rotate_back(add(cross(self.w, p.c), self.v)),
        }
    }

    fn scaled(&self, s: f64) -> Twist {
        Twist {
            w: mul(self.w, s),
            v: mul(self.v, s),
        }
    }
}

/// A motion of constant twist (the same as `occt_solidsweep::Motion`): at `t` the body is
/// slid by `t·direction`, turned `t` radians about `axis`, or screwed (turned `t` radians and moved
/// `lead·t/2π` along the axis).
#[derive(Clone, Copy, Debug)]
pub enum Steady {
    Slide { direction: Vec3 },
    Turn { axis: Ax1 },
    Screw { axis: Ax1, lead: f64 },
}

impl Steady {
    /// The placement at `t`.
    pub fn pose_at(&self, t: f64) -> Pose {
        match self {
            Steady::Slide { direction } => Pose::translation(mul(of_vec(direction), t)),
            Steady::Turn { axis } => {
                Pose::rotation(of_pnt(axis.location()), of_dir(axis.direction()), t)
            }
            Steady::Screw { axis, lead } => {
                let a = of_dir(axis.direction());
                let rot = Pose::rotation(of_pnt(axis.location()), a, t);
                Pose::translation(mul(a, lead * t / (2.0 * PI))).then_after(&rot)
            }
        }
    }

    /// The (constant) twist.
    pub fn twist_const(&self) -> Twist {
        match self {
            Steady::Slide { direction } => Twist {
                w: [0.0; 3],
                v: of_vec(direction),
            },
            Steady::Turn { axis } => axial_twist(axis, 0.0),
            Steady::Screw { axis, lead } => axial_twist(axis, lead / (2.0 * PI)),
        }
    }

    /// The axis and the rise per radian of a turn or a screw.
    fn axis_rise(&self) -> Option<(V3, V3, f64)> {
        match self {
            Steady::Slide { .. } => None,
            Steady::Turn { axis } => Some((of_pnt(axis.location()), of_dir(axis.direction()), 0.0)),
            Steady::Screw { axis, lead } => Some((
                of_pnt(axis.location()),
                of_dir(axis.direction()),
                lead / (2.0 * PI),
            )),
        }
    }
}

fn axial_twist(axis: &Ax1, k: f64) -> Twist {
    let o = of_pnt(axis.location());
    let a = of_dir(axis.direction());
    // ω × (y − o) + k ω
    Twist {
        w: a,
        v: add(mul(cross(a, o), -1.0), mul(a, k)),
    }
}

/// How a motion is a steady one: `pose(t) = motion.pose_at(rate · (t − offset))`.
#[derive(Clone, Copy, Debug)]
pub struct SteadyForm {
    pub motion: Steady,
    pub rate: f64,
    pub offset: f64,
}

impl SteadyForm {
    /// The steady motion's parameter range for the range `[t0, t1]` of this one (in increasing
    /// order: a sweep does not depend on the direction it is run in).
    pub fn range(&self, t0: f64, t1: f64) -> (f64, f64) {
        let (a, b) = (
            self.rate * (t0 - self.offset),
            self.rate * (t1 - self.offset),
        );
        (a.min(b), a.max(b))
    }
}

/// How the poses of a range of a motion are those of a steady motion: `pose(t) =
/// motion.pose_at(s(t)) ∘ base` with `s(t)` running once (monotonically) over `[a, b]`, `a < b`.
/// The tool placed by `base` and swept by `motion` over `[a, b]` sweeps what the range does.
#[derive(Clone, Copy, Debug)]
pub struct SteadyPiece {
    pub motion: Steady,
    pub a: f64,
    pub b: f64,
    pub base: Pose,
}

/// A line every pose of a motion turns about and slides along (see
/// [`RigidMotion::fixed_axis`]).
#[derive(Clone, Copy, Debug)]
pub struct FixedAxis {
    pub axis: Ax1,
    /// Whether the motion slides along the axis while it runs; when not, it only turns about it.
    pub slides: bool,
}

/// A plane fixed in the body that holds the motion's instantaneous axis at every instant of a
/// range (see [`RigidMotion::axis_plane`]), in the body's own coordinates.
#[derive(Clone, Copy, Debug)]
pub struct AxisPlane {
    pub point: Pnt,
    pub normal: Dir,
}

/// A rigid motion driven by one parameter: the body point `x` is at `pose(t)·x` in the world.
pub trait RigidMotion {
    /// The placement at `t`.
    fn pose(&self, t: f64) -> Pose;

    /// The spatial twist at `t` (world coordinates).
    fn twist(&self, t: f64) -> Twist;

    /// d/dt of the twist. The default takes it from [`RigidMotion::twist`] by central differences
    /// with Richardson's correction (error `O(h⁴)`); motions with a closed form override it.
    fn twist_d1(&self, t: f64) -> Twist {
        let h = 1e-3 * (1.0 + t.abs());
        let d = |h: f64| {
            let (a, b) = (self.twist(t + h), self.twist(t - h));
            Twist {
                w: mul(sub(a.w, b.w), 0.5 / h),
                v: mul(sub(a.v, b.v), 0.5 / h),
            }
        };
        let (d1, d2) = (d(h), d(0.5 * h));
        Twist {
            w: sub(mul(d2.w, 4.0 / 3.0), mul(d1.w, 1.0 / 3.0)),
            v: sub(mul(d2.v, 4.0 / 3.0), mul(d1.v, 1.0 / 3.0)),
        }
    }

    /// The steady motion this is, if it is one (see [`SteadyForm`]). Only motions whose twist is
    /// constant are: a slide, a turn about one axis, a screw.
    fn steady(&self) -> Option<SteadyForm> {
        None
    }

    /// The instants inside `(t0, t1)`, in order, where the motion is not smooth: its twist or the
    /// twist's rate jumps (the joints of a path made of a line and an arc). A sweep runs each
    /// smooth piece on its own ([`RigidMotion::piece`]). The default: none.
    fn breaks(&self, t0: f64, t1: f64) -> Vec<f64> {
        let _ = (t0, t1);
        Vec::new()
    }

    /// The instants inside `(t0, t1)`, in order, where the motion is smooth but stops turning for
    /// an instant (`ω = 0`: an inflection of a path under a following frame). A face of a tool
    /// that the bare slide there keeps within itself (a flat side along the path) changes from
    /// trailing to leading there, so a sweep of such a tool runs each side on its own
    /// ([`RigidMotion::piece`]); other tools need no cut. The default: none.
    fn stops(&self, t0: f64, t1: f64) -> Vec<f64> {
        let _ = (t0, t1);
        Vec::new()
    }

    /// The motion over `[a, b]` alone, a smooth piece between breaks: the same poses, its twist
    /// and its rates at `a` and `b` taken from inside the piece. `None` (the default) when the
    /// motion has no breaks to cut at.
    fn piece(&self, a: f64, b: f64) -> Option<Box<dyn RigidMotion + '_>> {
        let _ = (a, b);
        None
    }

    /// The poses over `[t0, t1]` are exactly those of a steady motion over a range, each reached
    /// once (see [`SteadyPiece`]): a path's straight stretch, or its arc with the frame turning
    /// about the arc's axis, whatever the curve's parameterization. A sweep depends only on the
    /// poses passed through, so the steady routes serve. The default comes from
    /// [`RigidMotion::steady`].
    fn steady_on(&self, t0: f64, t1: f64) -> Option<SteadyPiece> {
        self.steady().map(|f| {
            let (a, b) = f.range(t0, t1);
            SteadyPiece {
                motion: f.motion,
                a,
                b,
                base: Pose::identity(),
            }
        })
    }

    /// The line, fixed in the world and in the body, that every pose turns about and slides
    /// along, when there is one: known from the motion's form, not from samples. Every surface
    /// of revolution about it is carried within itself by a motion that only turns, and every
    /// cylinder about it by any. `None` (the default) when the motion has no such line or does
    /// not know it.
    fn fixed_axis(&self) -> Option<FixedAxis> {
        None
    }

    /// A plane, fixed in the body, that holds the instantaneous axis of the motion at every
    /// instant of `[t0, t1]`, with no slide along that axis: every body point on the plane moves
    /// square to it, always. A surface of revolution whose axis lies in the plane then keeps its
    /// meridian there in its contact set throughout (its normals there lie in the plane). Known
    /// from the motion's form, not from samples: a path in a plane square to `up` under the
    /// frame that follows it turns about `up` through the centre of curvature, a line square to
    /// the tangent, so the body plane through the path's start square to its tangent holds it.
    /// `None` (the default) when the motion has no such plane or does not know it.
    fn axis_plane(&self, t0: f64, t1: f64) -> Option<AxisPlane> {
        let _ = (t0, t1);
        None
    }

    /// Velocity at `t` of the carried world point `y`.
    fn point_d1(&self, y: V3, t: f64) -> V3 {
        self.twist(t).velocity(y)
    }

    /// Acceleration at `t` of the carried world point `y`: `ω̇ × y + v̇₀ + ω × (ω × y + v₀)`.
    fn point_d2(&self, y: V3, t: f64) -> V3 {
        let tw = self.twist(t);
        let dt = self.twist_d1(t);
        add(dt.velocity(y), cross(tw.w, tw.velocity(y)))
    }

    /// The body point at the world point `y` at `t`.
    fn inverse_point(&self, y: V3, t: f64) -> V3 {
        self.pose(t).apply_inverse(y)
    }

    /// A bound on `|ω(t) × y + v₀(t)|` over `t ∈ [t0, t1]`: the speed of whatever body point is at
    /// the world point `y`, which is also the speed of `inverse_point(y, t)` in body coordinates.
    /// With it a search in `t` of a point classifier is certified: a point at distance `d` from
    /// the body at `t` stays out of it for `|Δt| < d / bound`. `None` when the motion has no such
    /// bound (the default).
    fn speed_bound(&self, y: V3, t0: f64, t1: f64) -> Option<f64> {
        let _ = (y, t0, t1);
        None
    }
}

impl RigidMotion for Steady {
    fn pose(&self, t: f64) -> Pose {
        self.pose_at(t)
    }
    fn twist(&self, _t: f64) -> Twist {
        self.twist_const()
    }
    fn twist_d1(&self, _t: f64) -> Twist {
        Twist::default()
    }
    fn steady(&self) -> Option<SteadyForm> {
        Some(SteadyForm {
            motion: *self,
            rate: 1.0,
            offset: 0.0,
        })
    }
    fn fixed_axis(&self) -> Option<FixedAxis> {
        match *self {
            Steady::Slide { .. } => None,
            Steady::Turn { axis } => Some(FixedAxis {
                axis,
                slides: false,
            }),
            Steady::Screw { axis, lead } => Some(FixedAxis {
                axis,
                slides: lead != 0.0,
            }),
        }
    }

    fn speed_bound(&self, y: V3, _t0: f64, _t1: f64) -> Option<f64> {
        // the twist is constant and its field is constant along the orbit through y in size
        Some(norm(self.twist_const().velocity(y)))
    }
}

/// Steady steps run at once, each at its own rate: `pose(t) = M_n(r_n t) ∘ … ∘ M_1(r_1 t)`
/// (the first step innermost: the body is first moved by step 1, then that by step 2, …).
#[derive(Clone, Debug, Default)]
pub struct Composed {
    pub steps: Vec<(Steady, f64)>,
}

impl Composed {
    /// No steps (the identity).
    pub fn new() -> Composed {
        Composed { steps: Vec::new() }
    }

    /// Adds a step, applied after the ones before it.
    pub fn then(mut self, step: Steady, rate: f64) -> Composed {
        self.steps.push((step, rate));
        self
    }
}

impl RigidMotion for Composed {
    fn pose(&self, t: f64) -> Pose {
        let mut p = Pose::IDENTITY;
        for (s, r) in &self.steps {
            p = s.pose_at(r * t).then_after(&p);
        }
        p
    }

    fn twist(&self, t: f64) -> Twist {
        // M = B ∘ A: ω = ω_B + R_B ω_A, v = v_B + R_B v_A − (R_B ω_A) × c_B
        let mut tw = Twist::default();
        for (s, r) in &self.steps {
            let b = s.pose_at(r * t);
            let tb = s.twist_const().scaled(*r);
            let wa = b.rotate(tw.w);
            tw = Twist {
                w: add(tb.w, wa),
                v: sub(add(tb.v, b.rotate(tw.v)), cross(wa, b.c)),
            };
        }
        tw
    }

    fn steady(&self) -> Option<SteadyForm> {
        let tol = 1e-12;
        let mut slide = [0.0; 3];
        let mut turn: Option<(V3, V3, f64)> = None; // (o, a, total rate)
        let mut rise = 0.0; // along the axis, per unit t
        for (s, r) in &self.steps {
            match s.axis_rise() {
                None => slide = add(slide, mul(s.twist_const().v, *r)),
                Some((o, a, k)) => {
                    rise += k * r;
                    match &mut turn {
                        None => turn = Some((o, a, *r)),
                        Some((o0, a0, rate)) => {
                            // the same line, either way along it
                            let same_dir = dot(*a0, a);
                            let off = cross(sub(o, *o0), *a0);
                            if (same_dir.abs() - 1.0).abs() > tol
                                || norm(off) > tol * (1.0 + norm(o))
                            {
                                return None;
                            }
                            *rate += r * same_dir.signum();
                            if same_dir < 0.0 {
                                rise -= 2.0 * k * r;
                            }
                        }
                    }
                }
            }
        }
        match turn {
            None => Some(SteadyForm {
                motion: Steady::Slide {
                    direction: Vec3::new(slide[0], slide[1], slide[2]),
                },
                rate: 1.0,
                offset: 0.0,
            }),
            Some((o, a, rate)) => {
                // slides must run along the axis
                let along = dot(slide, a);
                if norm(sub(slide, mul(a, along))) > tol * (1.0 + norm(slide)) {
                    return None;
                }
                let total = rise + along;
                if rate.abs() <= tol {
                    // the turns cancel: a slide along the axis (or nothing)
                    return Some(SteadyForm {
                        motion: Steady::Slide {
                            direction: Vec3::new(a[0] * total, a[1] * total, a[2] * total),
                        },
                        rate: 1.0,
                        offset: 0.0,
                    });
                }
                let axis = Ax1::new(Pnt::new(o[0], o[1], o[2]), Dir::new(a[0], a[1], a[2]).ok()?);
                let lead = 2.0 * PI * total / rate;
                Some(SteadyForm {
                    motion: if lead.abs() <= tol {
                        Steady::Turn { axis }
                    } else {
                        Steady::Screw { axis, lead }
                    },
                    rate,
                    offset: 0.0,
                })
            }
        }
    }

    fn speed_bound(&self, y: V3, t0: f64, t1: f64) -> Option<f64> {
        // v_M(y) = Σ_k R_{>k} · v_k(z_k), z_k = (M_n ∘ … ∘ M_{k+1})⁻¹ y the point step k moves;
        // |v_k(z)| ≤ |r_k| (dist(z, axis_k) + |rise_k|) (or |r_k||d_k| for a slide), and
        // |z_k − q| = |y − M_{>k}(q)| ≤ |y − q| + (how far M_{>k} moves q), bounded step by step.
        let tmax = t0.abs().max(t1.abs());
        let n = self.steps.len();
        let mut total = 0.0;
        for k in 0..n {
            let (s, r) = &self.steps[k];
            match s.axis_rise() {
                None => total += r.abs() * norm(s.twist_const().v),
                Some((o, a, rise)) => {
                    // q: the foot of y on the axis; how far the later steps can move q
                    let q = add(o, mul(a, dot(sub(y, o), a)));
                    let mut disp = 0.0;
                    for (sj, rj) in &self.steps[k + 1..] {
                        let ang = (rj * tmax).abs();
                        disp += match sj.axis_rise() {
                            None => ang * norm(sj.twist_const().v),
                            Some((oj, aj, kj)) => {
                                // a turn by `ang` moves a point at distance d from its axis by
                                // a chord: at most min(ang, 2)·d
                                let d = norm(cross(sub(q, oj), aj)) + disp;
                                ang.min(2.0) * d + ang * kj.abs()
                            }
                        };
                    }
                    // dist(z_k, axis) ≤ |z_k − q| = |y − M_{>k}(q)| ≤ |y − q| + disp
                    let dist = norm(sub(y, q)) + disp;
                    total += r.abs() * (dist + rise.abs());
                }
            }
        }
        Some(total)
    }
}

/// A screw whose rise is any polynomial of the turn: at `t` the body is turned `t` radians about
/// `axis` (right-handed) and then moved `rise(t) = Σ rise[i]·tⁱ` along it. `rise = [0, k]` is the
/// steady screw of lead `2πk`; a quadratic term makes the lead grow steadily along the thread
/// (a variable-pitch screw), the lead at `t` being `2π·rise′(t)`.
#[derive(Clone, Debug)]
pub struct VariableScrew {
    pub axis: Ax1,
    pub rise: Vec<f64>,
}

impl VariableScrew {
    /// The screw about `axis` whose rise is `rise[0] + rise[1]·t + rise[2]·t² + …`.
    pub fn new(axis: Ax1, rise: Vec<f64>) -> VariableScrew {
        VariableScrew { axis, rise }
    }

    /// The `d`-th derivative of the rise at `t`: `Σ_{i≥d} rise[i]·i!/(i−d)!·t^{i−d}`, by Horner.
    fn rise_d(&self, t: f64, d: usize) -> f64 {
        let mut v = 0.0;
        for i in (d..self.rise.len()).rev() {
            let f: f64 = (i + 1 - d..=i).map(|j| j as f64).product();
            v = v * t + f * self.rise[i];
        }
        v
    }

    fn degree(&self) -> usize {
        self.rise.iter().rposition(|c| *c != 0.0).unwrap_or(0)
    }
}

impl RigidMotion for VariableScrew {
    fn pose(&self, t: f64) -> Pose {
        let a = of_dir(self.axis.direction());
        let rot = Pose::rotation(of_pnt(self.axis.location()), a, t);
        Pose::translation(mul(a, self.rise_d(t, 0))).then_after(&rot)
    }

    fn twist(&self, t: f64) -> Twist {
        axial_twist(&self.axis, self.rise_d(t, 1))
    }

    fn twist_d1(&self, t: f64) -> Twist {
        Twist {
            w: [0.0; 3],
            v: mul(of_dir(self.axis.direction()), self.rise_d(t, 2)),
        }
    }

    fn steady(&self) -> Option<SteadyForm> {
        if self.degree() > 1 {
            return None;
        }
        let k = self.rise.get(1).copied().unwrap_or(0.0);
        // a constant rise is a placement of the body before a steady motion, which `steady`
        // cannot express; `steady_on` can
        if self.rise.first().copied().unwrap_or(0.0) != 0.0 {
            return None;
        }
        let axis = self.axis;
        Some(SteadyForm {
            motion: if k == 0.0 {
                Steady::Turn { axis }
            } else {
                Steady::Screw {
                    axis,
                    lead: 2.0 * PI * k,
                }
            },
            rate: 1.0,
            offset: 0.0,
        })
    }

    fn fixed_axis(&self) -> Option<FixedAxis> {
        Some(FixedAxis {
            axis: self.axis,
            slides: self.rise.iter().skip(1).any(|c| *c != 0.0),
        })
    }

    fn steady_on(&self, t0: f64, t1: f64) -> Option<SteadyPiece> {
        if self.degree() > 1 {
            return None;
        }
        let k = self.rise.get(1).copied().unwrap_or(0.0);
        let axis = self.axis;
        let a = of_dir(axis.direction());
        Some(SteadyPiece {
            motion: if k == 0.0 {
                Steady::Turn { axis }
            } else {
                Steady::Screw {
                    axis,
                    lead: 2.0 * PI * k,
                }
            },
            a: t0.min(t1),
            b: t0.max(t1),
            base: Pose::translation(mul(a, self.rise.first().copied().unwrap_or(0.0))),
        })
    }

    fn speed_bound(&self, y: V3, t0: f64, t1: f64) -> Option<f64> {
        // |ω × (y − o) + rise′ a| ≤ dist(y, axis) + max |rise′|; rise′ is bounded on [t0, t1] by
        // the sum of its terms' bounds
        let (o, a) = (of_pnt(self.axis.location()), of_dir(self.axis.direction()));
        let dist = norm(cross(sub(y, o), a));
        let m = t0.abs().max(t1.abs());
        let mut bound = 0.0;
        for (i, c) in self.rise.iter().enumerate().skip(1) {
            bound += i as f64 * c.abs() * m.powi(i as i32 - 1);
        }
        Some(dist + bound)
    }
}

/// How a body carried along a path is turned.
#[derive(Clone, Copy, Debug)]
pub enum PathOrientation {
    /// Not at all: the body is only translated, its point at the curve's start kept on the curve.
    Fixed,
    /// With the curve: the body's frame has its x axis along the curve's tangent and its z axis
    /// as near `up` as the tangent allows (`up` made square to the tangent), y = z × x. For a
    /// plane curve with `up` its plane's normal this is the frame that turns with the curve in its
    /// plane; it is undefined where the tangent runs along `up`.
    Follow { up: Dir },
}

/// A body carried along a curve, `t` being the curve's own parameter: the body is drawn in the
/// frame at `start` (its point there on the curve), and at `t` it is in the frame at `t`.
#[derive(Clone, Debug)]
pub struct PathMotion {
    pub curve: HCurve,
    pub start: f64,
    pub orientation: PathOrientation,
}

/// Frame of the path at `t`: origin, the rotation's columns, and their derivatives.
struct PathFrame {
    c: V3,
    dc: V3,
    e: [V3; 3],
    de: [V3; 3],
}

impl PathMotion {
    /// The motion along `curve` from its first parameter.
    pub fn new(curve: HCurve, orientation: PathOrientation) -> PathMotion {
        let start = curve.first_parameter();
        PathMotion {
            curve,
            start,
            orientation,
        }
    }

    fn frame(&self, t: f64) -> PathFrame {
        let (c, dc, ddc) = match self.curve.d2(t) {
            Ok(d) => (of_pnt(&d.p), of_vec(&d.d1), of_vec(&d.d2)),
            Err(_) => ([f64::NAN; 3], [f64::NAN; 3], [f64::NAN; 3]),
        };
        match self.orientation {
            PathOrientation::Fixed => PathFrame {
                c,
                dc,
                e: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                de: [[0.0; 3]; 3],
            },
            PathOrientation::Follow { up } => {
                let up = of_dir(&up);
                let sp = norm(dc);
                let x = mul(dc, 1.0 / sp);
                let dx = mul(sub(ddc, mul(x, dot(ddc, x))), 1.0 / sp);
                let w = sub(up, mul(x, dot(up, x)));
                let dw = mul(add(mul(x, dot(up, dx)), mul(dx, dot(up, x))), -1.0);
                let wn = norm(w);
                let z = mul(w, 1.0 / wn);
                let dz = mul(sub(dw, mul(z, dot(dw, z))), 1.0 / wn);
                let y = cross(z, x);
                let dy = add(cross(dz, x), cross(z, dx));
                PathFrame {
                    c,
                    dc,
                    e: [x, y, z],
                    de: [dx, dy, dz],
                }
            }
        }
    }

    fn frame_pose(f: &PathFrame) -> Pose {
        let [x, y, z] = f.e;
        Pose {
            r: [[x[0], y[0], z[0]], [x[1], y[1], z[1]], [x[2], y[2], z[2]]],
            c: f.c,
        }
    }

    /// The curve's own form when it is a line or a circle (its parameterization unchanged).
    fn basis(&self) -> Option<Curve> {
        let mut c: &Curve = &self.curve;
        loop {
            match c {
                Curve::Trimmed(tc) => {
                    let b: &Curve = tc.basis_curve();
                    // a trimmed curve keeps its basis' parameter unless reversed
                    let t = 0.5 * (self.curve.first_parameter() + self.curve.last_parameter());
                    let same = match (self.curve.d0(t), b.d0(t)) {
                        (Ok(p), Ok(q)) => {
                            p.distance(&q)
                                <= 1e-12 * (1.0 + of_pnt(&p).iter().map(|v| v.abs()).sum::<f64>())
                        }
                        _ => false,
                    };
                    if !same {
                        return None;
                    }
                    c = b;
                }
                Curve::Line(_) | Curve::Circle(_) => return Some(c.clone()),
                _ => return None,
            }
        }
    }
}

impl RigidMotion for PathMotion {
    fn pose(&self, t: f64) -> Pose {
        let f0 = Self::frame_pose(&self.frame(self.start));
        let f = Self::frame_pose(&self.frame(t));
        f.then_after(&f0.inverse())
    }

    fn twist(&self, t: f64) -> Twist {
        let f = self.frame(t);
        // ω = ½ Σ eᵢ × ėᵢ for an orthonormal frame (the start frame is constant); v₀ = ċ − ω × c
        let w = mul(
            add(
                add(cross(f.e[0], f.de[0]), cross(f.e[1], f.de[1])),
                cross(f.e[2], f.de[2]),
            ),
            0.5,
        );
        Twist {
            w,
            v: sub(f.dc, cross(w, f.c)),
        }
    }

    fn steady(&self) -> Option<SteadyForm> {
        match (self.basis()?, self.orientation) {
            (Curve::Line(l), _) => {
                let d = of_dir(l.position().direction());
                Some(SteadyForm {
                    motion: Steady::Slide {
                        direction: Vec3::new(d[0], d[1], d[2]),
                    },
                    rate: 1.0,
                    offset: self.start,
                })
            }
            (Curve::Circle(c), PathOrientation::Follow { up }) => {
                let circ = c.circ();
                let a = of_dir(circ.axis().direction());
                let u = of_dir(&up);
                // the frame turns rigidly with the circle only when up is its axis
                if (dot(a, u).abs() - 1.0).abs() > 1e-12 {
                    return None;
                }
                Some(SteadyForm {
                    motion: Steady::Turn { axis: *circ.axis() },
                    rate: 1.0,
                    offset: self.start,
                })
            }
            _ => None,
        }
    }

    fn breaks(&self, t0: f64, t1: f64) -> Vec<f64> {
        let Some(b) = self.bspline() else {
            return Vec::new();
        };
        // a knot where the curve is less than C²: its tangent, or its curvature (which turns a
        // following frame), may jump there
        let p = b.degree();
        b.knots()
            .iter()
            .zip(b.multiplicities())
            .filter(|(k, m)| **k > t0 && **k < t1 && p - **m < 2)
            .map(|(k, _)| *k)
            .collect()
    }

    fn stops(&self, t0: f64, t1: f64) -> Vec<f64> {
        // only a following frame turns
        let PathOrientation::Follow { .. } = self.orientation else {
            return Vec::new();
        };
        let Some(b) = self.bspline() else {
            return Vec::new();
        };
        let joints = self.breaks(t0, t1);
        let mut out = self.frame_stops(&b, t0, t1);
        // a stop at a joint is that joint
        out.retain(|x| {
            !joints
                .iter()
                .any(|k| (x - k).abs() <= 1e-12 * (1.0 + x.abs()))
        });
        out
    }

    fn piece(&self, a: f64, b: f64) -> Option<Box<dyn RigidMotion + '_>> {
        let mut seg = self.bspline()?.into_owned();
        seg.segment(a, b, 0.0).ok()?;
        Some(Box::new(PathPiece {
            inner: PathMotion {
                curve: std::sync::Arc::new(Curve::BSpline(seg)),
                start: a,
                orientation: self.orientation,
            },
            base: self.pose(a),
        }))
    }

    fn steady_on(&self, t0: f64, t1: f64) -> Option<SteadyPiece> {
        if let Some(f) = self.steady() {
            let (a, b) = f.range(t0, t1);
            return Some(SteadyPiece {
                motion: f.motion,
                a,
                b,
                base: Pose::identity(),
            });
        }
        self.steady_stretch(t0, t1, Pose::identity())
    }

    fn axis_plane(&self, t0: f64, t1: f64) -> Option<AxisPlane> {
        let _ = (t0, t1);
        let PathOrientation::Follow { up } = self.orientation else {
            return None;
        };
        if !self.in_plane_square_to(of_dir(&up)) {
            return None;
        }
        // the body is drawn in the frame at `start`: the plane through the curve's point there,
        // square to its tangent
        let d = self.curve.d1(self.start).ok()?;
        let n = Dir::new(d.d1.x(), d.d1.y(), d.d1.z()).ok()?;
        Some(AxisPlane {
            point: d.p,
            normal: n,
        })
    }
}

impl PathMotion {
    /// Whether the curve lies in a plane square to `u`, from its definition: a line square to
    /// `u`, a circle about `u`, a B-spline or Bézier whose poles all have one height along `u`
    /// (the curve lies in its poles' hull, weights or not), to `1e-12` of the poles' extent plus
    /// the rounding of the heights themselves (a few ulps of the poles' distance from the
    /// origin, so that a path far from it is judged by its own size).
    fn in_plane_square_to(&self, u: V3) -> bool {
        let mut c: &Curve = &self.curve;
        loop {
            match c {
                Curve::Trimmed(tc) => c = tc.basis_curve(),
                Curve::Line(l) => {
                    return dot(of_dir(l.position().direction()), u).abs() <= 1e-12;
                }
                Curve::Circle(ci) => {
                    return (dot(of_dir(ci.circ().axis().direction()), u).abs() - 1.0).abs()
                        <= 1e-12;
                }
                Curve::BSpline(_) | Curve::Bezier(_) => {
                    let poles: Vec<V3> = match c {
                        Curve::BSpline(b) => b.poles().iter().map(of_pnt).collect(),
                        Curve::Bezier(b) => b.poles().iter().map(of_pnt).collect(),
                        _ => unreachable!(),
                    };
                    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                    let mut far = 0.0f64;
                    for p in &poles {
                        for k in 0..3 {
                            lo[k] = lo[k].min(p[k]);
                            hi[k] = hi[k].max(p[k]);
                        }
                        far = far.max(norm(*p));
                    }
                    let extent = norm(sub(hi, lo));
                    if extent.is_nan() || extent <= 0.0 {
                        return false;
                    }
                    let tol = 1e-12 * extent + 8.0 * f64::EPSILON * far;
                    let h0 = dot(poles[0], u);
                    return poles.iter().all(|p| (dot(*p, u) - h0).abs() <= tol);
                }
                _ => return false,
            }
        }
    }

    /// The curve as a B-spline in its own parameter, if it is one (or a trim of one that keeps its
    /// parameter).
    fn bspline(&self) -> Option<std::borrow::Cow<'_, occt_geom::BSplineCurve>> {
        let mut c: &Curve = &self.curve;
        loop {
            match c {
                Curve::Trimmed(tc) => {
                    let b: &Curve = tc.basis_curve();
                    let t = 0.5 * (self.curve.first_parameter() + self.curve.last_parameter());
                    let same = match (self.curve.d0(t), b.d0(t)) {
                        (Ok(p), Ok(q)) => {
                            p.distance(&q)
                                <= 1e-12 * (1.0 + of_pnt(&p).iter().map(|v| v.abs()).sum::<f64>())
                        }
                        _ => false,
                    };
                    if !same {
                        return None;
                    }
                    c = b;
                }
                Curve::BSpline(b) => return Some(std::borrow::Cow::Borrowed(b)),
                // a Bézier is the B-spline of one span over [0, 1], the same curve
                Curve::Bezier(bz) => {
                    let p = bz.degree();
                    let poles = bz.poles().to_vec();
                    let knots = vec![0.0, 1.0];
                    let mults = vec![p + 1, p + 1];
                    let b = match bz.weights_opt() {
                        Some(w) => occt_geom::BSplineCurve::new_rational(
                            poles,
                            w.to_vec(),
                            knots,
                            mults,
                            p,
                            false,
                            true,
                        ),
                        None => occt_geom::BSplineCurve::new(poles, knots, mults, p, false),
                    };
                    return b.ok().map(std::borrow::Cow::Owned);
                }
                _ => return None,
            }
        }
    }

    /// The instants in `(t0, t1)` where a following frame stops turning for an instant: the
    /// zeros of `c′ × c″` (an inflection of a plane curve), isolated on each knot span. Each
    /// component is a polynomial there (degree `2p − 3` for a polynomial curve), sampled at
    /// `8(2p + 1)` points: its sign changes are bisected and its small local minima (a zero it
    /// touches) refined by golden section, and an instant is kept where the whole vector is zero
    /// to `1e-9` of its size on the span. A span that does not turn (straight, to rounding) has
    /// none.
    fn frame_stops(&self, b: &occt_geom::BSplineCurve, t0: f64, t1: f64) -> Vec<f64> {
        let h = |t: f64| -> V3 {
            match self.curve.d2(t) {
                Ok(d) => cross(of_vec(&d.d1), of_vec(&d.d2)),
                Err(_) => [f64::NAN; 3],
            }
        };
        let p = b.degree() as usize;
        let n = 8 * (2 * p + 1) * if b.is_rational() { 3 } else { 1 };
        let mut cuts: Vec<f64> = b
            .knots()
            .iter()
            .copied()
            .filter(|k| *k > t0 && *k < t1)
            .collect();
        cuts.insert(0, t0);
        cuts.push(t1);
        let mut out: Vec<f64> = Vec::new();
        let mut largest = 0.0f64;
        for w in cuts.windows(2) {
            let (u, v) = (w[0], w[1]);
            if v - u <= 1e-12 * (1.0 + u.abs()) {
                continue;
            }
            // the ends just inside: at a knot where the curve is less than C² the derivatives
            // there are the next span's
            let inset = 1e-9 * (v - u);
            let ts: Vec<f64> = (0..=n)
                .map(|i| (u + (v - u) * i as f64 / n as f64).clamp(u + inset, v - inset))
                .collect();
            let hs: Vec<V3> = ts.iter().map(|&t| h(t)).collect();
            let size = hs.iter().map(|x| norm(*x)).fold(0.0, f64::max);
            // how far the frame turns over the span, roughly: κ |c′| (v − u), κ = |h| / |c′|³; a
            // straight span (rounding apart) never turns, so it has no instant where it stops
            let turn = ts
                .iter()
                .zip(&hs)
                .map(|(&t, x)| match self.curve.d1(t) {
                    Ok(d) => norm(*x) / dot(of_vec(&d.d1), of_vec(&d.d1)) * (v - u),
                    Err(_) => f64::NAN,
                })
                .fold(0.0, f64::max);
            if size.is_nan() || turn.is_nan() || turn <= 1e-10 {
                continue;
            }
            let tol = 1e-9 * size;
            largest = largest.max(size);
            let mut cands: Vec<f64> = Vec::new();
            for i in 0..3 {
                let g = |t: f64| h(t)[i];
                if hs.iter().all(|x| x[i].abs() <= 1e-12 * size) {
                    continue;
                }
                for j in 0..n {
                    let (ga, gb) = (hs[j][i], hs[j + 1][i]);
                    if ga == 0.0 {
                        cands.push(ts[j]);
                    } else if ga * gb < 0.0 {
                        let (mut a, mut c, mut fa) = (ts[j], ts[j + 1], ga);
                        for _ in 0..200 {
                            let m = 0.5 * (a + c);
                            if m <= a || m >= c {
                                break;
                            }
                            let fm = g(m);
                            if fa * fm <= 0.0 {
                                c = m;
                            } else {
                                a = m;
                                fa = fm;
                            }
                        }
                        cands.push(0.5 * (a + c));
                    } else if j > 0 && hs[j][i].abs() < hs[j - 1][i].abs() && ga.abs() <= gb.abs() {
                        // a local minimum of |g|: a zero it touches without crossing
                        let (mut a, mut c) = (ts[j - 1], ts[j + 1]);
                        let r = 0.5 * (5f64.sqrt() - 1.0);
                        for _ in 0..120 {
                            let (x1, x2) = (c - r * (c - a), a + r * (c - a));
                            if g(x1).abs() < g(x2).abs() {
                                c = x2;
                            } else {
                                a = x1;
                            }
                        }
                        cands.push(0.5 * (a + c));
                    }
                }
            }
            for t in cands {
                let inside = t > u + 1e-9 * (v - u) && t < v - 1e-9 * (v - u);
                let near_t = |x: f64| (x - t).abs() <= 1e-9 * (v - u);
                if inside && norm(h(t)) <= tol && !out.iter().any(|x| near_t(*x)) {
                    out.push(t);
                }
            }
        }
        // a stop at a knot itself, where the spans meet (sampled only just inside them)
        for &k in &cuts[1..cuts.len() - 1] {
            if largest > 0.0 && norm(h(k)) <= 1e-9 * largest && !out.contains(&k) {
                out.push(k);
            }
        }
        out.sort_by(f64::total_cmp);
        out
    }

    /// The range `[t0, t1]` as a steady motion when the curve is straight there (any frame: a
    /// slide), or a circular arc whose axis is the following frame's `up` (a turn), with the
    /// curve running once along it. `pre` is the pose the motion's own poses are composed with.
    ///
    /// Exact up to rounding: on each span the curve is rational of degree `p`, so its distance
    /// from a line (`|(P − w c₀) × d|`, degree `p`) or a circle (`|P − w C|² − r² w²` and
    /// `(P − w C)·n`, degree `2p`) is a polynomial over the span, which vanishes if it does at
    /// `2p + 1` points; the curve runs once along the line (round the arc) when its poles do,
    /// as a B-spline crosses a plane no more often than its control polygon does.
    fn steady_stretch(&self, t0: f64, t1: f64, pre: Pose) -> Option<SteadyPiece> {
        let mut seg = self.bspline()?.into_owned();
        if t0 > seg.first_parameter() || t1 < seg.last_parameter() {
            seg.segment(t0, t1, 0.0).ok()?;
        }
        let poles: Vec<V3> = seg.poles().iter().map(of_pnt).collect();
        let p = seg.degree() as usize;
        let at = |t: f64| self.curve.d0(t).ok().map(|q| of_pnt(&q));
        let (c0, c1) = (at(t0)?, at(t1)?);
        let mut size = norm(sub(c1, c0));
        for q in &poles {
            size = size.max(norm(sub(*q, c0)));
        }
        if size <= 0.0 || !size.is_finite() {
            return None;
        }
        let tol = 1e-12 * size;
        // 2p + 1 points over every span
        let knots = seg.knots().to_vec();
        let mut samples: Vec<V3> = Vec::new();
        for w in knots.windows(2) {
            for k in 0..=2 * p {
                samples.push(at(w[0] + (w[1] - w[0]) * k as f64 / (2 * p) as f64)?);
            }
        }
        // pose(t) = S(s(t)) ∘ pose(t0) ∘ pre
        let base = self.pose(t0).then_after(&pre);
        let chord = sub(c1, c0);
        if norm(chord) > tol {
            let d = mul(chord, 1.0 / norm(chord));
            if samples.iter().all(|q| norm(cross(sub(*q, c0), d)) <= tol) {
                // straight: once along it when the poles' projections run one way
                let proj: Vec<f64> = poles.iter().map(|q| dot(sub(*q, c0), d)).collect();
                if proj.windows(2).all(|w| w[1] >= w[0]) && proj[proj.len() - 1] > proj[0] {
                    return Some(SteadyPiece {
                        motion: Steady::Slide {
                            direction: Vec3::new(d[0], d[1], d[2]),
                        },
                        a: 0.0,
                        b: dot(chord, d),
                        base,
                    });
                }
                return None;
            }
        }
        // a circle through the start, the middle and the end, turning about the frame's up
        let PathOrientation::Follow { up } = self.orientation else {
            return None;
        };
        let cm = at(0.5 * (t0 + t1))?;
        let (u, v) = (sub(cm, c0), sub(c1, c0));
        let nrm = cross(u, v);
        let nn = norm(nrm);
        if nn <= tol * size {
            return None;
        }
        let n = mul(nrm, 1.0 / nn);
        if (dot(n, of_dir(&up)).abs() - 1.0).abs() > 1e-12 {
            return None;
        }
        // circumcentre: c0 + (|u|² v × n... ) by the standard formula
        let uu = dot(u, u);
        let vv = dot(v, v);
        let ctr = add(
            c0,
            mul(
                add(mul(cross(v, nrm), uu), mul(cross(nrm, u), vv)),
                1.0 / (2.0 * nn * nn),
            ),
        );
        let r = norm(sub(c0, ctr));
        if samples
            .iter()
            .any(|q| (norm(sub(*q, ctr)) - r).abs() > tol || dot(sub(*q, ctr), n).abs() > tol)
        {
            return None;
        }
        // the poles' angles about the axis (n, the sense from the start to the middle) run one
        // way, less than a half turn: then so does the curve
        let e1 = mul(sub(c0, ctr), 1.0 / r);
        let e2 = cross(n, e1);
        let ang = |q: V3| {
            let x = sub(q, ctr);
            dot(x, e2).atan2(dot(x, e1))
        };
        let angles: Vec<f64> = poles.iter().map(|q| ang(*q)).collect();
        let total = ang(c1).rem_euclid(2.0 * PI);
        if !(angles.windows(2).all(|w| w[1] >= w[0]) && angles[0].abs() <= 1e-12 && total < PI) {
            // longer arcs: halve
            if t1 - t0 <= 1e-9 * (1.0 + t0.abs()) {
                return None;
            }
            let tm = 0.5 * (t0 + t1);
            let a = self.steady_stretch(t0, tm, pre)?;
            let b = self.steady_stretch(tm, t1, pre)?;
            let same_axis = |x: &Steady, y: &Steady| match (x, y) {
                (Steady::Turn { axis: p }, Steady::Turn { axis: q }) => {
                    let (dp, dq) = (of_dir(p.direction()), of_dir(q.direction()));
                    norm(sub(dp, dq)) <= 1e-12
                        && norm(sub(of_pnt(p.location()), of_pnt(q.location()))) <= tol
                }
                _ => false,
            };
            if !same_axis(&a.motion, &b.motion) {
                return None;
            }
            return Some(SteadyPiece {
                motion: a.motion,
                a: 0.0,
                b: a.b + b.b,
                base,
            });
        }
        if total <= 0.0 {
            return None;
        }
        Some(SteadyPiece {
            motion: Steady::Turn {
                axis: Ax1::new(
                    Pnt::new(ctr[0], ctr[1], ctr[2]),
                    Dir::new(n[0], n[1], n[2]).ok()?,
                ),
            },
            a: 0.0,
            b: total,
            base,
        })
    }
}

/// A smooth piece of a [`PathMotion`]: the curve cut to the piece (so its ends are evaluated from
/// inside), the poses composed with the whole motion's pose at the piece's start.
struct PathPiece {
    inner: PathMotion,
    base: Pose,
}

impl RigidMotion for PathPiece {
    fn pose(&self, t: f64) -> Pose {
        self.inner.pose(t).then_after(&self.base)
    }
    fn twist(&self, t: f64) -> Twist {
        // composing with a fixed placement on the right leaves the spatial twist as it is
        self.inner.twist(t)
    }
    fn twist_d1(&self, t: f64) -> Twist {
        self.inner.twist_d1(t)
    }
    fn steady_on(&self, t0: f64, t1: f64) -> Option<SteadyPiece> {
        self.inner.steady_stretch(t0, t1, self.base)
    }
    fn axis_plane(&self, t0: f64, t1: f64) -> Option<AxisPlane> {
        // the inner motion's body is the world at the piece's start, `base` of the whole body
        let ap = self.inner.axis_plane(t0, t1)?;
        let inv = self.base.inverse();
        let q = inv.apply(of_pnt(&ap.point));
        let n = inv.rotate(of_dir(&ap.normal));
        Some(AxisPlane {
            point: Pnt::new(q[0], q[1], q[2]),
            normal: Dir::new(n[0], n[1], n[2]).ok()?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_geom::BezierCurve;
    use std::sync::Arc;

    fn close(a: V3, b: V3, tol: f64) -> bool {
        norm(sub(a, b)) <= tol
    }

    /// Velocity by differencing the pose, against the twist.
    fn check_twist(m: &dyn RigidMotion, ts: &[f64]) {
        let x = [0.7, -1.3, 2.1];
        for &t in ts {
            let h = 1e-5;
            let y = m.pose(t).apply(x);
            let v = mul(sub(m.pose(t + h).apply(x), m.pose(t - h).apply(x)), 0.5 / h);
            assert!(
                close(v, m.point_d1(y, t), 1e-7 * (1.0 + norm(v))),
                "t {t}: {v:?} vs {:?}",
                m.point_d1(y, t)
            );
            let a = mul(
                add(
                    sub(m.pose(t + 1e-3).apply(x), mul(y, 2.0)),
                    m.pose(t - 1e-3).apply(x),
                ),
                1e6,
            );
            assert!(
                close(a, m.point_d2(y, t), 1e-4 * (1.0 + norm(a))),
                "t {t}: {a:?} vs {:?}",
                m.point_d2(y, t)
            );
            assert!(close(m.inverse_point(y, t), x, 1e-12));
        }
    }

    /// The S under the following frame: body points on the plane through the start square to
    /// the tangent move square to it at every instant; a curve lifted off its plane, or the
    /// fixed frame, has no such plane.
    #[test]
    fn path_in_a_plane_square_to_up_has_its_axis_plane() {
        let pts = |lift: f64| -> HCurve {
            let poles = [
                (0.0, 0.0, 0.0),
                (10.0, 0.0, 0.0),
                (20.0, 20.0, lift),
                (30.0, 20.0, 0.0),
            ]
            .iter()
            .map(|&(x, y, z)| Pnt::new(x, y, z))
            .collect();
            Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()))
        };
        let up = Dir::new(0.0, 0.0, 1.0).unwrap();
        let m = PathMotion::new(pts(0.0), PathOrientation::Follow { up });
        let ap = m.axis_plane(0.0, 1.0).expect("a plane");
        let (q, n) = (of_pnt(&ap.point), of_dir(&ap.normal));
        assert!(close(q, [0.0; 3], 1e-15) && close(n, [1.0, 0.0, 0.0], 1e-15));
        for k in 0..=40 {
            let t = k as f64 / 40.0;
            let (pose, tw) = (m.pose(t), m.twist(t));
            let nt = pose.rotate(n);
            assert!(dot(tw.w, nt).abs() <= 1e-12 * (1.0 + norm(tw.w)), "t {t}");
            for p in [[0.0, 3.0, 1.0], [0.0, -2.0, -4.0], [0.0, 0.0, 7.0]] {
                let v = tw.velocity(pose.apply(add(q, p)));
                assert!(
                    norm(cross(v, nt)) <= 1e-11 * (1.0 + norm(v)),
                    "t {t}: {v:?}"
                );
            }
        }
        assert!(PathMotion::new(pts(1.0), PathOrientation::Follow { up })
            .axis_plane(0.0, 1.0)
            .is_none());
        // the same S moved far off and turned out of the axes' planes, with its up turned too
        let mut tr = Trsf::new();
        tr.set_rotation(
            &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 2.0, 3.0).unwrap()),
            0.7,
        );
        let mut sh = Trsf::new();
        sh.set_translation(&Vec3::new(4.0e4, -2.5e4, 1.3e4));
        let tr = sh.multiplied(&tr);
        let moved = |lift: f64| -> HCurve {
            let poles = [
                (0.0, 0.0, 0.0),
                (10.0, 0.0, 0.0),
                (20.0, 20.0, lift),
                (30.0, 20.0, 0.0),
            ]
            .iter()
            .map(|&(x, y, z)| Pnt::new(x, y, z).transformed(&tr))
            .collect();
            Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()))
        };
        let up2 = up.transformed(&tr);
        let m2 = PathMotion::new(moved(0.0), PathOrientation::Follow { up: up2 });
        let ap2 = m2.axis_plane(0.0, 1.0).expect("a plane for the moved S");
        let (q2, n2) = (of_pnt(&ap2.point), of_dir(&ap2.normal));
        let x2 = of_dir(&Dir::new(1.0, 0.0, 0.0).unwrap().transformed(&tr));
        // the poles far off carry ulps of 4e4: the tangent is good to about 1e-12
        assert!(close(n2, x2, 1e-11));
        for k in 0..=40 {
            let t = k as f64 / 40.0;
            let (pose, tw) = (m2.pose(t), m2.twist(t));
            let nt = pose.rotate(n2);
            assert!(
                dot(tw.w, nt).abs() <= 1e-10 * (1.0 + norm(tw.w)),
                "moved, t {t}"
            );
            for p in [[0.0, 3.0, 1.0], [0.0, -2.0, -4.0]] {
                // a point of the plane: q2 plus a vector square to its normal
                let d = sub(p, mul(n2, dot(p, n2)));
                let v = tw.velocity(pose.apply(add(q2, d)));
                assert!(
                    norm(cross(v, nt)) <= 1e-9 * (1.0 + norm(v)),
                    "moved, t {t}: {v:?}"
                );
            }
        }
        assert!(
            PathMotion::new(moved(1e-6), PathOrientation::Follow { up: up2 })
                .axis_plane(0.0, 1.0)
                .is_none()
        );
        assert!(PathMotion::new(pts(0.0), PathOrientation::Fixed)
            .axis_plane(0.0, 1.0)
            .is_none());
    }

    #[test]
    fn composed_turn_and_slide_twist_matches_its_poses() {
        let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let m = Composed::new().then(Steady::Turn { axis: z }, PI).then(
            Steady::Slide {
                direction: Vec3::new(25.0, 0.0, 0.0),
            },
            1.0,
        );
        check_twist(&m, &[0.0, 0.3, 0.77, 1.0]);
        assert!(
            m.steady().is_none(),
            "a turn with a slide across its axis rolls"
        );
        // the ball's centre runs the trochoid (5 cos πt + 25t, 5 sin πt, 0)
        let t = 0.5;
        let c = m.pose(t).apply([5.0, 0.0, 0.0]);
        assert!(close(
            c,
            [5.0 * occt_libm::cos(PI * t) + 25.0 * t, 5.0 * occt_libm::sin(PI * t), 0.0],
            1e-12
        ));
        let b = m.speed_bound([3.0, 1.0, 0.0], 0.0, 1.0).unwrap();
        for k in 0..=20 {
            let t = k as f64 / 20.0;
            assert!(norm(m.point_d1([3.0, 1.0, 0.0], t)) <= b + 1e-9);
        }
    }

    #[test]
    fn composed_steady_forms() {
        let o = Pnt::new(1.0, 2.0, 0.0);
        let z = Ax1::new(o, Dir::new(0.0, 0.0, 1.0).unwrap());
        let up = Steady::Slide {
            direction: Vec3::new(0.0, 0.0, 3.0),
        };
        let screw = Composed::new()
            .then(Steady::Turn { axis: z }, 2.0)
            .then(up, 1.0);
        let f = screw
            .steady()
            .expect("a turn and a slide along its axis is a screw");
        for &t in &[0.0, 0.4, 1.3] {
            let a = screw.pose(t).apply([3.0, -1.0, 0.5]);
            let b = f
                .motion
                .pose_at(f.rate * (t - f.offset))
                .apply([3.0, -1.0, 0.5]);
            assert!(close(a, b, 1e-12), "{a:?} {b:?}");
        }
        // turns about parallel, distinct axes whose rates cancel: a circular translation
        let z2 = Ax1::new(Pnt::new(4.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let circ = Composed::new()
            .then(Steady::Turn { axis: z }, 1.0)
            .then(Steady::Turn { axis: z2 }, -1.0);
        assert!(circ.steady().is_none());
        check_twist(&circ, &[0.2, 1.1]);
        // the same axis, rates cancelling: nothing moves
        let still = Composed::new()
            .then(Steady::Turn { axis: z }, 1.0)
            .then(Steady::Turn { axis: z }, -1.0);
        let f = still.steady().unwrap();
        assert!(matches!(f.motion, Steady::Slide { direction } if direction.magnitude() < 1e-12));
    }

    #[test]
    fn path_follow_frame_twist_and_steady_forms() {
        let poles: Vec<Pnt> = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
        let up = Dir::new(0.0, 0.0, 1.0).unwrap();
        let m = PathMotion::new(curve.clone(), PathOrientation::Follow { up });
        assert!(close(
            m.pose(0.0).apply([1.0, 2.0, 3.0]),
            [1.0, 2.0, 3.0],
            1e-14
        ));
        check_twist(&m, &[0.1, 0.5, 0.9]);
        // the body's x axis is the tangent
        let d = curve.d1(0.6).unwrap();
        let x = m.pose(0.6).rotate([1.0, 0.0, 0.0]);
        let tg = of_vec(&d.d1);
        assert!(close(x, mul(tg, 1.0 / norm(tg)), 1e-12));
        assert!(m.steady().is_none());
        let fixed = PathMotion::new(curve, PathOrientation::Fixed);
        check_twist(&fixed, &[0.3]);
        // a circle followed with up along its axis is a turn about it
        let ax2 = occt_gp::Ax2::new(
            Pnt::new(1.0, 1.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let cc: HCurve = Arc::new(Curve::Circle(occt_geom::Circle::new(ax2, 4.0).unwrap()));
        let m = PathMotion::new(cc, PathOrientation::Follow { up });
        let f = m
            .steady()
            .expect("a circle followed about its axis is a turn");
        for &t in &[0.3, 2.0] {
            let a = m.pose(t).apply([0.5, 0.2, 0.1]);
            let b = f
                .motion
                .pose_at(f.rate * (t - f.offset))
                .apply([0.5, 0.2, 0.1]);
            assert!(close(a, b, 1e-12), "{a:?} {b:?}");
        }
    }

    #[test]
    fn pose_trsf_agrees() {
        let p = Pose::rotation([1.0, 2.0, 3.0], [0.0, 0.6, 0.8], 0.7)
            .then_after(&Pose::translation([1.0, -1.0, 0.5]));
        let tr = p.trsf();
        let (mut x, mut y, mut z) = (0.3, 0.4, -0.9);
        tr.transforms_coords(&mut x, &mut y, &mut z);
        assert!(close([x, y, z], p.apply([0.3, 0.4, -0.9]), 1e-14));
        assert!(close(
            p.inverse().apply(p.apply([5.0, 6.0, 7.0])),
            [5.0, 6.0, 7.0],
            1e-13
        ));
    }

    /// A line 10 long along x and the quarter circle of radius 5 turning left from its end, as
    /// one rational quadratic B-spline (a C¹-less joint at t = 1, the arc's speed not the line's).
    fn line_and_arc() -> HCurve {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let poles = vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(5.0, 0.0, 0.0),
            Pnt::new(10.0, 0.0, 0.0),
            Pnt::new(15.0, 0.0, 0.0),
            Pnt::new(15.0, 5.0, 0.0),
        ];
        let c = occt_geom::BSplineCurve::new_rational(
            poles,
            vec![1.0, 1.0, 1.0, h, 1.0],
            vec![0.0, 1.0, 2.0],
            vec![3, 2, 3],
            2,
            false,
            true,
        )
        .unwrap();
        Arc::new(Curve::BSpline(c))
    }

    fn same_pose(a: &Pose, b: &Pose, tol: f64) -> bool {
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
        .iter()
        .all(|x| close(a.apply(*x), b.apply(*x), tol))
    }

    #[test]
    fn a_path_breaks_at_its_joints_and_its_pieces_keep_its_poses() {
        let up = Dir::new(0.0, 0.0, 1.0).unwrap();
        for o in [PathOrientation::Fixed, PathOrientation::Follow { up }] {
            let m = PathMotion::new(line_and_arc(), o);
            assert_eq!(m.breaks(0.0, 2.0), vec![1.0]);
            assert!(m.breaks(0.0, 1.0).is_empty() && m.breaks(1.2, 2.0).is_empty());
            let (pa, pb) = (m.piece(0.0, 1.0).unwrap(), m.piece(1.0, 2.0).unwrap());
            for k in 0..=10 {
                let t = k as f64 / 10.0;
                assert!(same_pose(&pa.pose(t), &m.pose(t), 1e-12), "{o:?} {t}");
                assert!(
                    same_pose(&pb.pose(1.0 + t), &m.pose(1.0 + t), 1e-12),
                    "{o:?} {t}"
                );
            }
            // at the joint each piece moves as it does inside: the line at 10 per unit, the arc
            // at 5√2 (and turning, for a following frame)
            let (va, vb) = (pa.twist(1.0), pb.twist(1.0));
            let y = m.pose(1.0).apply([0.0; 3]);
            assert!(close(va.velocity(y), [10.0, 0.0, 0.0], 1e-12));
            let s = 5.0 * 2f64.sqrt();
            assert!(
                close(vb.velocity(y), [s, 0.0, 0.0], 1e-9),
                "{:?}",
                vb.velocity(y)
            );
            match o {
                PathOrientation::Fixed => assert!(norm(vb.w) == 0.0),
                PathOrientation::Follow { .. } => {
                    assert!(close(vb.w, [0.0, 0.0, s / 5.0], 1e-9), "{:?}", vb.w)
                }
            }
        }
    }

    #[test]
    fn a_straight_stretch_is_a_slide_and_an_arc_followed_is_a_turn() {
        let up = Dir::new(0.0, 0.0, 1.0).unwrap();
        for o in [PathOrientation::Fixed, PathOrientation::Follow { up }] {
            let m = PathMotion::new(line_and_arc(), o);
            let line = m.piece(0.0, 1.0).unwrap().steady_on(0.0, 1.0).unwrap();
            assert!(matches!(line.motion, Steady::Slide { .. }));
            assert!((line.a, line.b) == (0.0, 10.0));
            for k in 0..=8 {
                let t = k as f64 / 8.0;
                let s = m.pose(t).apply([0.0; 3])[0];
                let p = line.motion.pose_at(s).then_after(&line.base);
                assert!(same_pose(&p, &m.pose(t), 1e-12), "{o:?} {t}");
            }
            let arc = m.piece(1.0, 2.0).unwrap().steady_on(1.0, 2.0);
            match o {
                // a body carried round an arc without turning has no constant twist
                PathOrientation::Fixed => assert!(arc.is_none()),
                PathOrientation::Follow { .. } => {
                    let arc = arc.unwrap();
                    let Steady::Turn { axis } = arc.motion else {
                        panic!("{:?}", arc.motion)
                    };
                    assert!(close(of_pnt(axis.location()), [10.0, 5.0, 0.0], 1e-12));
                    assert!(close(of_dir(axis.direction()), [0.0, 0.0, 1.0], 1e-12));
                    assert!(arc.a == 0.0 && (arc.b - PI / 2.0).abs() <= 1e-12);
                    for k in 0..=8 {
                        let t = 1.0 + k as f64 / 8.0;
                        let c = m.pose(t).apply([0.0; 3]);
                        let th = (c[0] - 10.0).atan2(5.0 - c[1]);
                        let p = arc.motion.pose_at(th).then_after(&arc.base);
                        assert!(same_pose(&p, &m.pose(t), 1e-12), "{t}");
                    }
                }
            }
            // the whole path is neither
            assert!(m.steady_on(0.0, 2.0).is_none());
        }
    }

    #[test]
    fn a_straight_path_that_runs_back_is_not_a_slide() {
        // poles along x out to 10 and back to 6: the curve turns back, so its poses are not
        // those of a slide run once
        let c = occt_geom::BSplineCurve::new(
            vec![
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(10.0, 0.0, 0.0),
                Pnt::new(6.0, 0.0, 0.0),
            ],
            vec![0.0, 1.0],
            vec![3, 3],
            2,
            false,
        )
        .unwrap();
        let m = PathMotion::new(Arc::new(Curve::BSpline(c)), PathOrientation::Fixed);
        assert!(m.steady_on(0.0, 1.0).is_none());
        assert!(
            m.steady_on(0.0, 0.4).is_some(),
            "the first part runs one way"
        );
    }

    #[test]
    fn a_screw_whose_lead_grows_has_the_twist_of_its_poses() {
        let axis = Ax1::new(Pnt::new(1.0, -2.0, 0.5), Dir::new(0.0, 0.6, 0.8).unwrap());
        let tp = 2.0 * PI;
        let m = VariableScrew::new(axis, vec![0.25, 6.0 / tp, 0.3 / (tp * tp)]);
        check_twist(&m, &[-1.3, 0.0, 2.0, 7.5]);
        // the lead at t is 2π rise′(t): 6 at the start, growing by 0.6 a turn
        assert!((tp * m.twist(0.0).v_along(&axis) - 6.0).abs() < 1e-12);
        assert!((tp * m.twist(tp).v_along(&axis) - 6.6).abs() < 1e-12);
        assert!(m.steady().is_none() && m.steady_on(0.0, 1.0).is_none());
        // the speed bound holds along the range
        let y = [3.0, 1.0, -2.0];
        let b = m.speed_bound(y, -1.0, 8.0).unwrap();
        for k in 0..=90 {
            let t = -1.0 + 9.0 * k as f64 / 90.0;
            assert!(norm(m.point_d1(y, t)) <= b);
        }
    }

    #[test]
    fn a_screw_whose_rise_is_linear_is_steady() {
        let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let m = VariableScrew::new(axis, vec![0.0, 2.0]);
        let f = m.steady().expect("steady");
        assert!(matches!(f.motion, Steady::Screw { lead, .. } if (lead - 4.0 * PI).abs() < 1e-12));
        // a constant rise places the body before the screw
        let m = VariableScrew::new(axis, vec![3.0, 2.0]);
        assert!(m.steady().is_none());
        let p = m.steady_on(0.5, 1.5).expect("steady on a range");
        let x = [1.0, 2.0, 3.0];
        for t in [0.5, 1.0, 1.5] {
            let q = p.motion.pose_at(t).then_after(&p.base).apply(x);
            assert!(close(q, m.pose(t).apply(x), 1e-12));
        }
    }

    #[test]
    fn screws_and_turns_know_their_fixed_axis() {
        let axis = Ax1::new(Pnt::new(1.0, 2.0, 0.0), Dir::DZ);
        let grow = VariableScrew::new(axis, vec![0.0, 1.0, 0.05]);
        let fa = grow.fixed_axis().unwrap();
        assert!(fa.slides);
        // every pose keeps the axis: its points stay on it
        for t in [-1.0, 0.3, 7.0] {
            let p = grow.pose(t).apply([1.0, 2.0, 3.0]);
            assert!((p[0] - 1.0).abs() < 1e-12 && (p[1] - 2.0).abs() < 1e-12);
        }
        let still = VariableScrew::new(axis, vec![2.0]);
        assert!(!still.fixed_axis().unwrap().slides);
        assert!(!Steady::Turn { axis }.fixed_axis().unwrap().slides);
        assert!(Steady::Slide {
            direction: Vec3::new(1.0, 0.0, 0.0)
        }
        .fixed_axis()
        .is_none());
    }

    #[test]
    fn a_following_frame_stops_where_its_path_inflects() {
        // the S of brep-bench's key-carried-along-a-spline: symmetric, inflecting at its middle
        let poles = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let c: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
        let up = Dir::new(0.0, 0.0, 1.0).unwrap();
        let m = PathMotion::new(c.clone(), PathOrientation::Follow { up });
        assert!(m.breaks(0.0, 1.0).is_empty());
        let b = m.stops(0.0, 1.0);
        assert_eq!(b.len(), 1);
        assert!((b[0] - 0.5).abs() < 1e-12, "{b:?}");
        // the frame stops turning there, and its pieces keep the poses
        assert!(norm(m.twist(b[0]).w) < 1e-9);
        let p = m.piece(0.0, 0.5).expect("a piece");
        let x = [0.3, -0.7, 1.1];
        for t in [0.0, 0.2, 0.5] {
            assert!(close(p.pose(t).apply(x), m.pose(t).apply(x), 1e-9));
        }
        // a fixed frame never turns: no stop
        assert!(PathMotion::new(c, PathOrientation::Fixed)
            .stops(0.0, 1.0)
            .is_empty());
    }
}
