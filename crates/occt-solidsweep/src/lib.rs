//! # occt-solidsweep: the solid a moving tool fills
//!
//! OCCT sweeps faces and wires but has no sweep of a *solid*: the region a tool occupies at some
//! instant of a rigid motion. This crate adds one for the motions that are one-parameter subgroups
//! of the rigid motions — slides, turns and screws ([`Motion`]).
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
//! solid of revolution of the shadow outright. Anything else is refused with a reason
//! ([`SweepError`]), never approximated silently.
//!
//! ## API
//!
//! - [`sweep_solid`]`(tool, motion, t0, t1)`: the swept solid (whole turns).
//! - [`sweep_within`]`(workpiece, tool, motion, t0, t1)`: a solid equal to the sweep inside the
//!   workpiece.
//! - [`sweep_cut`]`(workpiece, tool, motion, t0, t1)`: the workpiece less the sweep.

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
