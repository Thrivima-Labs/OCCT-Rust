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
//!
//!    Degenerate outlines are part of the design, not exceptions to it:
//!    - *Saddles of `g` on its zero level* (a torus slid square to its axis: its meridians and its
//!      top and bottom circles all touch the motion, crossing at four points) become nodes of the
//!      curve network, found by Newton on `∇g = 0` in the marching-squares cell where two branches
//!      cross; every characteristic curve is then a smooth branch ending at them.
//!    - *Smooth edges in the contact set* (a cylinder's seam on its silhouette) are candidates
//!      themselves; curves traced beside them are cut where they run along them, and end where the
//!      derivative of `g` across the edge changes sign.
//!    - *Arcs lying on one another* (the two halves of a circle seen edge-on cover one segment)
//!      are one arc; ends of candidates lying on others split them.
//!    - *Side probes* stay closer to the arc than any other candidate comes (thin parts of the
//!      shadow, a circle a hair off edge-on, are not stepped across), and a probe point no seed's
//!      Newton reaches (it may be covered only where the shadow folds over) is settled exactly:
//!      the orbit (a line, or a circle or helix as a degree-9 B-spline) met with every face, a
//!      closed orbit that meets none classified.
//!    - *Under a slide, tool edges project exactly*: the B-spline form of the edge's curve (exact
//!      for lines, conics, B-splines) maps pole by pole, weights kept, so an ellipse of
//!      half-width 1e-7 needs no fit.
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
//! 5. **Layered (orbits that meet the tool more than once; see `layered`).** Taken only when the
//!    envelope's certificate fails and the orbit test finds a path with more than one interval;
//!    the single-interval envelope stays the fast path. In orbit coordinates the motion shifts
//!    `s`, the path through `q` meets the tool in `[aᵢ, bᵢ]`, and the sweep is
//!    `⋃ [aᵢ + t0, bᵢ + t1]`, intervals whose gap is at most `L = t1 − t0` merging into groups.
//!    - The *full arrangement* of every edge's and characteristic curve's shadow (smooth edges and
//!      seams too; cusps of contours split exactly where the contour's tangent runs along the
//!      path; shadows that touch tangentially, or cross twice within a sliver thinner than the
//!      vertex tolerance, meet at one point, however far along the touch Newton's crossings
//!      scatter) is probed on both sides of every arc by exact path intersection (`orbits`; a
//!      path passing a hair beside a contour crosses its face twice a hair apart, which sampled
//!      intersection misses, so that pair is solved from the contour's nearest point). The
//!      crossings are matched across the arc (dynamic programming: matched, or a consecutive
//!      pair folding in), and the groups compared.
//!    - A crossing that is a group start (end) on one side only is *cast*: the curve where its
//!      face meets the paths over the arc, followed by pseudo-arclength continuation
//!      (`sheetcurve`) with the arc's point unknown in its own smooth terms (an edge's parameter,
//!      or a contour's point on its face with `n̂·V = 0` as an equation, never the contour's
//!      polyline parameter), which stays regular where the sheet folds into its neighbour at a
//!      vertex, and ends exactly on a fold point, or on the contour's own point at a cusp.
//!      The trailing (leading) pieces are split along the casts and kept at `t0` (`t1`) where
//!      three steep interior probes find a group start (end).
//!    - Over each arc the two sides' sets differ by spans, each a *wall*: the exact orbit surface
//!      over one bounding curve (a contour when there is one), trimmed by the other, whose pcurve
//!      is solved point by point (the base point on the same path, and the span), fitted in the
//!      other curve's own length. A wall over a loop (an arc whose ends are one point, where a
//!      contour crosses itself) is built in two halves, so the stretch where its two sides share
//!      a path is an edge between two faces.
//!    - Certified twice: the B-rep volume against the flux `Σ ±∫ (s + t + C) n·V dA` of the kept
//!      sheets (Green's theorem on their pcurves, panels per knot span), to 1e-6; and a 17 × 17
//!      grid of exact paths whose crossings with the result must be the exact groups. A gap equal
//!      to `L` inside a piece is refused. A cut by a layered sweep is checked too: points just
//!      inside the tool, carried along, must be gone from the cut wherever they are inside the
//!      workpiece.
//!
//! **Global helical coordinates.** A screw whose axis runs through the tool (axial coordinates
//! are singular on the axis) is swept in `q = R(−s)(x, y)`, `s = z/k` about the axis: an exact
//! slide in `s` with Jacobian `|k|` and nothing singular on the axis, which is the orbit `q = 0`.
//! Paths are helices, met with the faces as degree-9 B-spline interpolants in quarter turns. A
//! turn has no such chart and is still refused when its axis runs through the tool.
//!
//! Faces whose boundary runs into a pole along one meridian and out along another with no
//! degenerate edge (the corner balls `MakeOffsetShape` makes) get one first (`tool::healed`).
//!
//! ## What is reliable and what is refused
//!
//! Built:
//! - Any motion that carries the tool through the workpiece. This covers slides, turns and
//!   screws, and any tool, including outlines with saddles, seams on the silhouette, overlapping
//!   arcs, and circles seen almost edge-on.
//! - Whole turns of any tool.
//! - Stopped or free slides, turns and screws of tools that every orbit meets in one interval.
//! - Stopped or free slides, turns and screws whose paths meet the tool several times, layered:
//!   - a ring slid in its own plane past its hole;
//!   - a ring pushed in past its fold (cusped outline);
//!   - a tube slid across past its bore;
//!   - an annular sector screwed into itself (faces sliding within themselves become walls);
//!   - a ball on a leaning stem swung partway (a concave seam beside the outlines).
//! - Screws whose axis passes through the tool (helical coordinates): a ball on the axis, balls
//!   screwed round helices tighter than themselves, upright or tilted.
//!
//! The through test compares exact extents of tool and workpiece along the slide, so a tool of
//! any size relative to the workpiece is handled.
//!
//! Refused with a reason ([`SweepError`]):
//! - Layered sweeps whose sewn shell does not close, or whose certificates disagree (every such
//!   case is refused, never returned).
//! - A gap equal to the motion's length across a piece of a sheet.
//! - Stopped turns whose axis passes through the tool.
//! - General paths (not one-parameter subgroups; see `MOTION.md` for the proposed trait).
//! - Cuts whose Boolean leaves a face that does not close, or keeps a point the tool passes
//!   through.
//!
//! ## Next
//!
//! *General motions*: a `RigidMotion` trait shared with `occt-envelope`, with these steady routes
//! as fast paths behind `steady()`. The proposal is in `MOTION.md`, and nothing is built until it
//! is matched with that crate. *Many slides of one upright tool* (CAM): a height-field lower
//! envelope, now in another worktree's scope.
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
//! | torus slid square to its axis through a plate (saddles, doubled sides) | 4.6e-11 |
//! | capsule with seams on its outline through a plate | 6.3e-10 |
//! | drum 1e-5° off edge-on through a plate | 3.0e-10 |
//! | ring slid in its plane past its hole (layered; volume, area) | 2.0e-8, 2.5e-8 |
//! | tube slid across past its bore (layered, flat ends as walls) | 7.6e-10 |
//! | ring pushed in past its fold, cut (against two kernels, 2e-9 apart) | 2.2e-9 |
//! | ball on a screw's axis (helical coordinates; capsule) | 9.6e-8 |
//! | ball screwed round a tight helix, upright and tilted (against two kernels) | 1.0e-8, 1.9e-9 |
//! | ball on a leaning stem swung partway, cut (against two kernels) | 8.1e-9 |
//!
//! Sweep times measured in the tests: capsule 34 ms, rounded block (26 faces) 0.11 s, ring in its
//! plane (layered, 14 faces) 0.1 s, tube 0.09 s, ball on a screw's axis 0.17 s; on brep-bench,
//! cuts take 0.03–1 s (two beads slid through a rod 0.05 s; the ring past its fold 0.4 s, the
//! annular sector screwed into itself 1.9 s, the stem swung partway 2.1 s; tight helices 3.3 s) and the coil spring (a sweep of a sweep) 2.5 s.
//!
//! ## API
//!
//! - [`sweep_solid`]`(tool, motion, t0, t1)`: the swept solid.
//! - [`sweep_within`]`(workpiece, tool, motion, t0, t1)`: a solid equal to the sweep inside the
//!   workpiece (the through route when it applies, else the envelope, else the layered sweep).
//! - [`sweep_cut`]`(workpiece, tool, motion, t0, t1)`: the workpiece less the sweep.
//!
//! [`Motion`] is plain data: `Slide { direction }`, `Turn { axis }`, `Screw { axis, lead }`;
//! `t` is the slide's fraction of `direction`, or the angle in radians for turns and screws.

mod api;
mod contact;
mod envelope;
pub mod error;
mod layered;
pub mod motion;
mod occlusion;
mod orbits;
mod profile;
mod shadow;
mod sheetcurve;
mod tool;
mod v3;

pub use api::{sweep_cut, sweep_solid, sweep_within};
pub use error::{Result, SweepError};
pub use motion::Motion;
pub use profile::FIT_TOL;
