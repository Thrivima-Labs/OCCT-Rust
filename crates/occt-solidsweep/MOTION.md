# Proposal: a `RigidMotion` trait for general motions

Status: the trait is built, in the crate `occt-motion` (see its docs); the general route is being
written in this crate. a5 reviewed this note; its correction (parallel turns are not a slide) and its
two additions (point kinematics and a speed bound on the trait) are folded in below.

## Where the two crates stand

- **`occt-solidsweep`** handles *steady* motions: a slide, a turn or a screw. Each one is a single
  constant twist, so its paths form a fixed congruence. Orbit coordinates `(q, s)` turn the motion
  into a shift of `s` and give exact surfaces: a prism, a revolution or a helicoid. It takes any
  B-rep tool, and every route certifies its result.

  The routes are:
  - *through*: the steady sweep of the shadow;
  - *envelope*: one interval per path, certified by `vol(T) + L·measure`;
  - *layered*: paths that meet the tool several times, certified by the flux of the kept sheets and
    by the exact path intersections.

  A screw whose axis runs through the tool goes into global helical coordinates.
- **`occt-envelope`** handles *general* motions, `CompoundMotion`: turns about skew lines and
  slides, composed and all driven by one `t`. It sweeps only recognised tools: polygon prisms under
  planar motions, and ring tori under any compound motion.

  For each tool it builds a closed-form raw envelope, finds its self-crossings by SSI, trims with
  an exact membership oracle (`min_t dist(M(t)⁻¹x, spine) ≤ r` for tori), and fits the result to
  1e-10. The motion layer only needs `apply_d1` / `apply_d2` and the inverse.

## The trait (as built in `occt-motion`)

```rust
pub struct Pose { pub r: [[f64; 3]; 3], pub c: [f64; 3] }   // x ↦ R·x + c, .trsf() for gp_Trsf
pub struct Twist { pub w: [f64; 3], pub v: [f64; 3] }       // carried world point y moves at w × y + v
pub enum Steady { Slide { direction: Vec3 }, Turn { axis: Ax1 }, Screw { axis: Ax1, lead: f64 } }
pub struct SteadyForm { pub motion: Steady, pub rate: f64, pub offset: f64 }
// pose(t) = motion.pose_at(rate · (t − offset))

pub trait RigidMotion {
    fn pose(&self, t: f64) -> Pose;
    fn twist(&self, t: f64) -> Twist;
    fn twist_d1(&self, t: f64) -> Twist { /* Richardson central differences */ }
    fn steady(&self) -> Option<SteadyForm> { None }
    fn point_d1(&self, y: [f64; 3], t: f64) -> [f64; 3] { /* ω × y + v₀ */ }
    fn point_d2(&self, y: [f64; 3], t: f64) -> [f64; 3] { /* ω̇ × y + v̇₀ + ω × (ω × y + v₀) */ }
    fn inverse_point(&self, y: [f64; 3], t: f64) -> [f64; 3] { /* pose(t)⁻¹ · y */ }
    /// sup over t in [t0, t1] of |ω × y + v₀|: certifies a classifier search in t
    fn speed_bound(&self, y: [f64; 3], t0: f64, t1: f64) -> Option<f64> { None }
}
```

Implemented by `Steady`, `Composed` (steady steps at their own rates, first step innermost) and
`PathMotion` (a curve with `PathOrientation::Fixed` or `Follow { up }`).

- `Motion` (this crate's enum) implements it, and `steady()` returns `Some(*self)`. The public API
  stays as it is: `sweep_solid` / `sweep_within` / `sweep_cut` with `&Motion`, which is what the
  `motion_sweep` MCP tool serialises.
- `CompoundMotion` implements it too, with `pose` = `apply`, and the twist taken from `apply_d1`
  at two points plus the identity. Its `steady()` recognises the reducible cases, and only these:
  - one step;
  - slides only;
  - turns about one and the same axis, with slides along that axis (a screw, or a turn).

  Each of these then takes the exact steady routes. Turns about *parallel but distinct* axes are
  not steady, whatever their rates: two whose rates sum to zero compose to a translation whose
  vector goes round a circle, `(I − R(θ))(a − b)`, a curvilinear translation of changing twist
  (an earlier draft of this note wrongly called it a slide).
- There is one new entry point, `sweep_solid_general(tool, &dyn RigidMotion, t0, t1)` (and the
  `_within` / `_cut` forms). It tries `steady()` first, then the general route.

## The general route (to be designed together with a5)

A general motion has no global orbit coordinates. The pieces map across as follows:

| Steady routes (here) | General route |
|---|---|
| characteristic curves `n̂·V = 0`, one set | `n̂·v(t, x) = 0` per `t`: a sheet `(curve parameter, t)` per tool face, traced by `contact.rs` at each `t` and joined by continuation in `t` (the raw envelope; a5 has it in closed form for tori) |
| exact prism / revolution / helicoid walls | B-spline sheets fitted to 1e-10 (a5's `fit` / `assemble`) |
| path intersections `Orbits` (orbit lines, helices) | membership `∃t: M(t)⁻¹x ∈ T`: a 1-D search in `t` of the classifier on the pulled-back point. This is exact for any B-rep and replaces a5's torus-only oracle |
| arrangement in the shadow plane | SSI of the raw sheets with each other and with the end poses (a5's `ssi`) |
| flux certificate `Σ ±∫(s + C)\|n·V\| dA` | `∫∫ (n·v)₊ dA dt` counts multiply covered space, so it is only an upper bound. Certify instead with the B-rep volume against the oracle (stratified points near every face, stepped a hair each way), as a5's trim does, plus closed forms |

My proposal is one shared core with a5:
- the trait in a small `occt-motion` crate (or in `occt-solidsweep`, re-exported);
- a5's raw-sheet, SSI, trim and assemble pipeline, generalised from tori to B-rep tool faces, with
  its sheets traced by this crate's `contact.rs`;
- this crate's classifier-based membership oracle.

The steady routes stay as fast paths behind `steady()`: they are faster and exact, and they cover
every case in the current bench.

## Decisions (coordinator, with a5)

1. The trait lives in the small shared crate `occt-motion` (math and geometry only).
2. Membership: closed-form per-tool tests where they exist; otherwise the B-rep classifier with a
   search in `t`, trusted only when certified by `speed_bound`; the exact orbit test is the fast path
   whenever the motion is steady.
3. `sweep_solid_general(tool, &dyn RigidMotion, t0, t1)` is public now. It takes `steady()` first
   and sends every other motion to the general route.

## The general route as built (round 4, `src/general.rs`)

The route is built in this crate. A shared core with a5 can be factored out at integration.
- **Sheets.** At each instant the body twist is a screw. Its characteristic curves are traced by
  `contact.rs`, then chained across seams and poles (a seam lying on the curve at that instant is
  a part of its chain).
- **Sources.** Open chains, closed chains cut in two halves, and the silhouette ranges of sharp
  edges. They are matched across `t` by end keys; a change of arrangement is refused.
- **Fit.** A tensor-product cubic in (arc length, `t`), with the error measured along the envelope
  normal, bisected and doubled until it is within 1e-7 × size.
- **Certificates.** The volume against the sheets' flux, which counts a region passed twice
  twice, as the sewn shell's volume does, so it checks the fit and orientations only. Also: no
  sheet turns over, and carried interior tool points must classify inside the result. That last
  check refuses a sweep passing over its own earlier part.
- **Still to do:** the certified point grid (classifier plus a `speed_bound`-stepped search in
  `t`, with a certified bound for `PathMotion`); saddles under a time-varying twist; faces sliding
  in themselves at an instant; trimming self-crossing sheets (folds, loops). Those last three are
  where a5's SSI and trim pipeline fits.
