//! # occt-solidsweep: the solid a moving tool fills
//!
//! OCCT sweeps faces and wires but has no sweep of a *solid*: the region a tool occupies at some
//! instant of a rigid motion. This crate adds one for the motions that are one-parameter subgroups
//! of the rigid motions: slides, turns and screws ([`Motion`]).
//!
//! ## Design
//!
//! For these motions the velocity field `V` is the same at every instant, so each face of the tool
//! touches what it sweeps along a fixed *characteristic curve* (`n · V = 0`, see `contact`), and
//! every orbit of the motion (a line, circle or helix) projects to one point `q = π(x)` of a plane
//! of *orbit coordinates* (see `motion`).
//!
//! 1. **Shadow.** `D = π(tool)` is the set of orbits that meet the tool. Its boundary lies on the
//!    projections of the characteristic curves and of the tool's edges; these are put into a planar
//!    arrangement with every crossing solved by Newton on the exact curves, and an arc is kept when
//!    the orbit test (does the orbit through a point just off the arc meet the tool?) differs on its
//!    two sides (`shadow`).
//! 2. **Profile.** Each kept arc is fitted by an interpolating B-spline through points evaluated to
//!    machine precision on the exact curve, refined until every exact midpoint lies within
//!    `FIT_TOL × size` of the fit, and made into a planar face (`profile`).
//! 3. **Sweep of the profile.** Along the orbits the profile sweeps an exact prism (slide), an
//!    exact revolution (turn), or a helicoid whose rotation is a degree-9 B-spline interpolant with
//!    a measured error near 1e-15 per unit radius (screw).
//!
//! Where the motion carries the tool wholly through a workpiece (before it at the start along
//! every orbit, after it at the end), the swept solid inside the workpiece *is* the swept profile,
//! whatever the tool's shape: folds of the envelope, a tool that is not convex along the orbits,
//! the gaps it leaves between its parts are all settled by the shadow. A whole turn sweeps the
//! solid of revolution of the shadow outright.
//!
//! 4. **Envelope (any other slide, turn or screw; see `envelope`).** Each face of the tool is split
//!    along its characteristic curves (`BOPAlgo_BuilderFace` on fitted edges: cubic splines in
//!    Richardson-corrected arc length, clamped to the exact end tangents, every midpoint within
//!    1e-7 × size of the exact curve). Pieces that trail the motion (`n̂ · V < 0`) stay at the
//!    start, pieces that lead go to the end, and every characteristic curve and every sharp edge
//!    between a trailing and a leading piece is carried between them as an exact extrusion,
//!    revolution or helicoid (quarter-turn faces, rotation interpolant error ≤ 1e-13). The sewn
//!    solid is **certified**: its volume must equal `vol(tool) + (t1 − t0) ∫_D J dq` (`J = |d|` for
//!    a slide, `r` for a turn or screw; the shadow's measure, integrated exactly on its fitted
//!    cubics) to 1e-6. That holds exactly when every orbit meets the tool in one interval and the
//!    envelope does not fold through itself, so a tool that is not orbit-convex is refused, never
//!    returned wrong. For slides, pieces hidden behind other parts of the tool are found first by
//!    lines along the slide (`occlusion`) and refused with that reason.
//!
//! Faces whose boundary runs into a pole along one meridian and out along another with no
//! degenerate edge (the corner balls `MakeOffsetShape` makes) get one first (`tool::healed`).
//!
//! ## What is reliable and what is refused
//!
//! Built: any motion that carries the tool through the workpiece (slides, turns, screws, any
//! tool); whole turns of any tool; stopped or free slides, turns and screws of tools that every
//! orbit meets in one interval (convex tools under slides, tools clear of a turn's axis that no
//! circle about it crosses twice). Refused with a reason ([`SweepError`]): orbits that meet the
//! tool twice (concave seams, rings leaning past their fold, a slide shorter than a gap), stopped
//! turns and screws whose axis passes through the tool, faces that slide within themselves (a
//! plane along a slide, a surface of revolution about a turn) in a stopped sweep, screws that
//! carry the tool round onto its own path, and general paths (not one-parameter subgroups).
//!
//! ## Accuracy and speed (release build, closed forms in `tests/closed_forms.rs`)
//!
//! | sweep | relative volume error |
//! |---|---:|
//! | ball turned a whole turn (torus) | 3.7e-10 |
//! | ball slid (capsule) | 1.7e-9 |
//! | ball turned partway | 2.1e-11 |
//! | ball screwed three turns (Pappus) | 4.8e-10 |
//! | rounded block slid aslant (Steiner) | 9.4e-11 |
//! | ball pushed aslant through a plate | 1.4e-11 |
//! | ball screwed through a rod (groove) | 3.2e-10 |
//!
//! Sweep times measured in the tests: capsule 34 ms, rounded block (26 faces) 0.11 s; on
//! brep-bench, cuts take 0.06–1 s and the coil spring (a sweep of a sweep) 2.5 s.
//!
//! ## API
//!
//! - [`sweep_solid`]`(tool, motion, t0, t1)`: the swept solid.
//! - [`sweep_within`]`(workpiece, tool, motion, t0, t1)`: a solid equal to the sweep inside the
//!   workpiece (the through route when it applies, else the envelope).
//! - [`sweep_cut`]`(workpiece, tool, motion, t0, t1)`: the workpiece less the sweep.
//!
//! [`Motion`] is plain data: `Slide { direction }`, `Turn { axis }`, `Screw { axis, lead }`;
//! `t` is the slide's fraction of `direction`, or the angle in radians for turns and screws.

mod api;
mod contact;
mod envelope;
pub mod error;
pub mod motion;
mod occlusion;
mod profile;
mod shadow;
mod tool;
mod v3;

pub use api::{sweep_cut, sweep_solid, sweep_within};
pub use error::{Result, SweepError};
pub use motion::Motion;
pub use profile::FIT_TOL;
