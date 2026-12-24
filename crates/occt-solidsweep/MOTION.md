# Proposal: a `RigidMotion` trait for general motions

Status: proposal only. Nothing here is built yet. It is to be matched against `occt-envelope`
(ork-a5) before any general route is written.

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

## The trait

```rust
/// A rigid motion driven by one parameter: x ↦ R(t)·x + c(t).
pub trait RigidMotion {
    /// The pose at `t`.
    fn pose(&self, t: f64) -> occt_gp::Trsf;
    /// The spatial twist at `t`: angular velocity ω(t) and linear part v₀(t), so the velocity of
    /// the point at `x` is ω × x + v₀.
    fn twist(&self, t: f64) -> ([f64; 3], [f64; 3]);
    /// d/dt of the twist (the envelope's curvature terms need it).
    fn twist_d1(&self, t: f64) -> ([f64; 3], [f64; 3]);
    /// The steady motion this is, if its twist is constant in the body frame: a slide, a turn or
    /// a screw. Such motions take the steady routes.
    fn steady(&self) -> Option<Motion> { None }
}
```

- `Motion` (this crate's enum) implements it, and `steady()` returns `Some(*self)`. The public API
  stays as it is: `sweep_solid` / `sweep_within` / `sweep_cut` with `&Motion`, which is what the
  `motion_sweep` MCP tool serialises.
- `CompoundMotion` implements it too, with `pose` = `apply`, and the twist taken from `apply_d1`
  at two points plus the identity. Its `steady()` recognises the reducible cases:
  - one step;
  - slides only;
  - a turn and a slide along the same axis (a screw);
  - turns about parallel axes whose rates sum to zero (a slide).

  Each of these then takes the exact steady routes.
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

## Open questions for the coordinator

1. Should the trait live in a shared crate, or in `occt-solidsweep` with `occt-envelope` depending
   on it?
2. Should the membership oracle for B-rep tools be classifier plus 1-D search in `t` (general but
   slower), or keep per-tool closed forms where they exist?
3. Should `sweep_solid_general` be public now, refusing every non-steady motion until the general
   route lands, so that the MCP tool can already accept compound motions?
