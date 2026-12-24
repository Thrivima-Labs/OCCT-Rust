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
//! Faces whose boundary runs into a pole along one meridian and out along another with no
//! degenerate edge (the corner balls `MakeOffsetShape` makes) get one first (`tool::healed`).
//!
//! ## What is reliable and what is refused
//!
//! Built: any motion that carries the tool through the workpiece (slides, turns, screws, any
//! tool, including outlines with saddles, seams on the silhouette, overlapping arcs and circles
//! seen almost edge-on); whole turns of any tool; stopped or free slides, turns and screws of
//! tools that every orbit meets in one interval (convex tools under slides, tools clear of a
//! turn's axis that no circle about it crosses twice). The through test compares exact extents
//! of tool and workpiece along the slide, so a tool of any size relative to the workpiece is
//! handled. Refused with a reason ([`SweepError`]): stopped sweeps whose orbits meet the tool
//! twice (concave seams, rings leaning past their fold, a ring slid in its own plane, a slide
//! shorter than a gap), stopped turns and screws whose axis passes through the tool, faces that
//! slide within themselves in a stopped sweep, screws that carry the tool round onto its own
//! path, general paths (not one-parameter subgroups), and cuts whose Boolean leaves a face
//! that does not close (an outline sliver near the Boolean tolerance: a drum 1.5e-6° off
//! edge-on is swept exactly, and `sweep_cut` checks every loop of the cut and refuses it).
//!
//! ## Next: sweeps whose orbits meet the tool more than once (design, not built)
//!
//! *Layered sweep.* In translation coordinates (orbit coordinates `(q, s)` for a slide; for a
//! screw the global helical coordinates `q = R(−z/k)(x, y)`, `s = z/k`, in which the screw is an
//! exact slide of Jacobian `|k|` with nothing singular on the axis; for a turn `(r, z)` with `s`
//! the angle, periodic) the orbit through `q` meets the tool in intervals `[aᵢ(q), bᵢ(q)]`, and
//! the sweep over `[t0, t1]` is `⋃ [aᵢ + t0, bᵢ + t1]`: neighbours merge where the gap
//! `aᵢ₊₁ − bᵢ ≤ t1 − t0` (for a turn, the last and first merge across the period). The full
//! arrangement of the shadow's candidates (all arcs, not only the outer boundary), plus the
//! *gap curves* `aᵢ₊₁ − bᵢ = t1 − t0` traced as zero sets on pairs of sheets like characteristic
//! curves, cuts `D` into cells of constant interval structure, each read off by one exact orbit
//! intersection (the machinery of the side test). Over a cell the boundary is the sheets
//! `aᵢ + t0` that start a group and `bⱼ + t1` that end one: the tool face hit there, cut by the
//! cell's arcs lifted onto it (orbit–face intersection, fitted with a measured bound), moved to
//! `t0` or `t1`; walls rise over arcs where the number of groups changes. Certificate:
//! `V = Σ_cells ∫ Σ_groups (end − start) J dq` against the B-rep volume. Adjacency comes from the
//! arrangement, so no tangent surfaces are ever intersected: the general fuse of the raw envelope
//! pieces, tried first, fails exactly there (walls are tangent to the pieces they join along
//! every characteristic curve, so a fit error `ε` makes false crossings `√ε` away, and crossing
//! curves reach a wall's base at cusps and T-junctions). This covers rings pushed past their
//! fold, a ball on a leaning stem swung partway, a ring slid in its own plane, a sector screwed
//! into itself, and screws whose axis passes through the tool (tight helices).
//!
//! *General motions* (paths along splines, following frames, rolling) have no fixed velocity
//! field; they belong to a shared core with `occt-envelope`: a `Motion` trait (pose and velocity
//! at `t`, exact for one-parameter subgroups, compound motions and paths), point membership by
//! meeting the tool with the point's path in the tool's frame, characteristic curves per
//! instant, its patch/raw-shell/SSI/trim/assemble pipeline, and the volume certificate. This
//! crate's steady routes stay as fast paths when the velocity field is constant; canal tools
//! (balls, tori) under any motion use the exact Minkowski route `spine sweep ⊕ ball`.
//!
//! *Many slides of one upright tool* (three-axis CAM): the plate less the union is
//! `plate ∩ {z ≤ H(x, y)}`, `H` the lower envelope of the moves' swept tool bottoms (each an exact
//! oblique half-cylinder and two quarter balls); a planar arrangement of the pairwise curves
//! `hᵢ = hⱼ` with spatial hashing (each move meets O(1) neighbours), cells labelled by the lowest
//! move and lifted onto its surface, certified by `∫∫ (H − z_bottom) dA`. O(n log n) in the moves,
//! against an n-way fuse.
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
//!
//! Sweep times measured in the tests: capsule 34 ms, rounded block (26 faces) 0.11 s; on
//! brep-bench, cuts take 0.03–1 s (two beads slid through a rod 0.05 s) and the coil spring (a
//! sweep of a sweep) 2.5 s.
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
