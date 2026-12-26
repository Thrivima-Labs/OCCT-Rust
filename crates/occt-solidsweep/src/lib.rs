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
//!      pair folding in), and the groups compared. *Meet curves* are arcs too: where the start
//!      place's trailing face meets the end place's leading face (a gap equal to `L`), three
//!      equations `S_a(u_a, v_a) = M(S_b(u_b, v_b))` in four unknowns followed by continuation
//!      and solved exactly at any point (`meet`); over one there is no wall, and the casts are
//!      its own points.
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
//!      grid of exact paths whose crossings with the result must be the exact groups (met in
//!      three fixed runs, so the work and the answer do not depend on the cores). A meet curve
//!      that is a closed loop, or that touches no arc, is refused. A cut by a layered sweep is checked too: points just
//!      inside the tool, carried along, must be gone from the cut wherever they are inside the
//!      workpiece.
//!
//! **Global helical coordinates.** A screw whose axis runs through the tool (axial coordinates
//! are singular on the axis) is swept in `q = R(−s)(x, y)`, `s = z/k` about the axis: an exact
//! slide in `s` with Jacobian `|k|` and nothing singular on the axis, which is the orbit `q = 0`.
//! Paths are helices, met with the faces as degree-9 B-spline interpolants in quarter turns. A
//! turn has no such chart and is still refused when its axis runs through the tool. A screw that
//! sweeps more than one branch of axial angles (its range plus the tool's angular extent reaches
//! a whole turn) is swept in this chart too, where its turns are the layers of one path and
//! unite; in axial coordinates they would overlap unseen. A turn past a whole turn of its own
//! extent is refused.
//!
//! **The gate.** Every result is checked before it is returned (`valid`): a solid, every shell
//! closed, and the B-rep check of `occt-check` (`BRepCheck_Analyzer` with geometric controls:
//! vertices, edges, wires, faces, shells with their orientation, solids). The certificates
//! measure the solid; a solid whose parts overlap one another measures right too, the overlap
//! counted twice, and only the check sees it. A failure, or a check that cannot be completed,
//! is a refusal. Before the gate, every edge's tolerance is raised to the deviation between its
//! 3D curve and its pcurves, measured densely (`tolerance`: every knot span of both curves, the
//! largest sample refined); `BRepCheck`'s 23 samples miss the peaks between fitted curves, and a
//! tolerance below the true gap makes Booleans downstream fragile (a drum a hair off edge-on,
//! whose shadow ends in slivers 5e-8 wide, failed the gate without it). It costs 1–5% of a call (0.8–8 ms on the a2 repros).
//! `OCCT_SWEEP_TIMING=1` prints the time of each stage.
//!
//! **The volume certificate's integral** (`volume`). On a face made of the motion's paths (an orbit
//! sheet, a wall, a face the motion keeps in itself) the velocity is tangent, so the flux of `x/3`
//! through it equals that of `x/3 − τV` for any `τ`, which with `V·∇τ = 1` is a curl: Stokes turns
//! the face into a line integral round its boundary (taken on the face, through its pcurves), by
//! adaptive Gauss–Kronrod. The other faces go to gprop at 1e-9. On the routes' solids it agrees with
//! gprop to 1e-15–1e-12 (1e-10 on a screw) and takes 11–31 ms where gprop took 180–540 ms.
//!
//! An envelope whose coarse volume (Gauss–Kronrod to 1e-4, a few milliseconds) is already ten
//! times its error estimate off the certificate's value is refused without the fine integral
//! (hundreds of milliseconds): the screen can only refuse a route early, never pass a solid.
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
//! - Screws carried through the workpiece whose turns overlap (the shadow taller than the lead: a
//!   thread so fine its grooves meet): the *comb*, one period of the shadow's copies `P + m·lead`
//!   (a planar Boolean) swept along the screw, its period's two sides joined turn to turn and
//!   bounding it only over the first and last turns; certified by `vol = (b − a) ∫ r dA` over the
//!   period (brep-bench's fine thread, 6.5e-9 against its closed form, 4.0 s).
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
//! - General motions the general route does not sweep yet (see below).
//! - Cuts whose Boolean leaves a face that does not close, or keeps a point the tool passes
//!   through.
//! - Any result that fails the gate (for example a Boolean cut whose shell no orientation of
//!   its faces agrees with).
//!
//! ## General motions (`general`)
//!
//! [`sweep_solid_general`]`(tool, &dyn RigidMotion, t0, t1)` and [`sweep_cut_general`] take any
//! motion of the shared [`RigidMotion`] trait (crate `occt-motion`: [`Composed`] steady steps,
//! [`PathMotion`] along a curve with a fixed or curve-following orientation, and [`Motion`]
//! itself, and [`VariableScrew`], a screw whose rise is any polynomial of the turn: a lead that
//! grows along the thread).
//! A motion that is steady over the range (`steady_on`: its `steady()` form, or a path's straight
//! stretch or arc, followed about its axis, run once whatever the curve's parameterization) goes to
//! the steady routes above. A motion with breaks (`breaks`: a path of a line and an arc as one
//! B-spline, its speed or curvature jumping at the joint) is swept piece by piece, each smooth
//! piece by its own route; so is one that stops turning for an instant (`stops`: an inflection
//! under the following frame) when the tool has a face the bare slide there keeps within itself
//! (a flat side along the path), and not otherwise ([`general_cuts`] names the cuts). Where the pieces' envelopes run on through a joint (the characteristic
//! curves of the two instants the same: a round mill along a path whose pieces meet tangent), the
//! caps there are dropped, the planar regions in the planes of the tool's flat faces at the
//! joints are made again from the edges left free, and the rest is sewn: no Boolean. Otherwise
//! the pieces are united by a Boolean fuse. Either way the union is certified against
//! `vol(tool) + Σ (vol(piece) − vol(tool))` to `1e-6` (reached only when no point is passed
//! through in two pieces); should that fail, the whole range goes to the general route. That
//! certificate assumes consecutive pieces share exactly the tool at their joint: a correct union
//! whose pieces overlap more (an arc swinging back over the end of the slide before it) is
//! refused there and costs the general route's time, or a refusal. A certificate on the union's
//! own volume, against an independent measure of it (the exact path-grid membership at sample
//! points), would accept those; it is not built yet. Any other motion goes to the general route:
//!
//! 1. At each instant the body twist `(ω, v)` is that of a screw. The characteristic curves of that
//!    screw are traced exactly, as above, at that instant. They are joined into chains across the
//!    face's seams and poles. A seam that is itself a characteristic curve at that instant is a part
//!    of its chain, solved exactly beside the seam.
//! 2. *Sheets* are the chains, split where needed:
//!    - open chains as they are;
//!    - closed chains in two halves, cut where they reach furthest along their top principal axis;
//!    - the silhouette ranges of sharp edges, where the two faces' `g` signs differ.
//!
//!    They are matched across instants by their end keys (edge, vertex or cut). A change of
//!    arrangement is refused.
//! 3. Each sheet is sampled by exact arc length and interpolated as a tensor-product cubic: rows in
//!    arc length, then columns in `t` through the node instants. The arc-length table follows the
//!    traced curve's vertices, so it is well conditioned however short a span is. The error is
//!    measured along the envelope normal, at the odd samples of node rows and at every sample of the
//!    midpoint rows. Intervals are bisected and samples doubled until every sheet is within
//!    `1e-7 × size`.
//! 4. The caps (the tool's trailing part at `t0` and its leading part at `t1`) and the sheets are
//!    sewn, with the planar regions swept by flat faces the motion keeps in their own planes
//!    throughout (bounded by the edges the caps and sheets leave free in those planes; the flux
//!    then uses a potential square to them). A face lying along the motion at an end only is
//!    classed as it is just inside the range. The result is returned only when all of these hold:
//!    - the volume equals `vol(tool) + ∫ F dt` to `1e-6`, where `F` is the flux of the sheets'
//!      sections, by Gauss–Legendre and Simpson;
//!    - no sheet turns over: the sheet's normal against the envelope normal keeps its sign;
//!    - the point classifier finds every carried interior point of the tool inside the result. This
//!      check catches a motion that passes over its own earlier part, which the volume identity
//!      cannot see.
//!
//! Closed forms (`tests/general_motion.rs`):
//!
//! | sweep | volume | area |
//! |---|---:|---:|
//! | ball turned half a turn while slid (tube round a trochoid) | 4.3e-9 | 5.2e-10 |
//! | ball carried along a cubic Bézier, frame following it (tube) | 3.7e-8 | 1.7e-8 |
//! | box carried round a quarter circle without turning | 2.5e-10 | |
//! | cylinder carried round it (a characteristic line on its seam at the end) | 1.2e-8 | |
//! | ball along a line and an arc (one B-spline), fixed / following | 2.3e-8 / 1.1e-8 | |
//! | box along the line and the arc, fixed (in pieces: slide, general) | 8e-10 | |
//! | brep-bench's bull-nose along a line, an arc and a line, as one following path (joined) | 7.8e-12 (cut) | |
//! | ball screwed one and a half turns at a lead growing 0.6 a turn ([`VariableScrew`]: tube) | 1.3e-8 | |
//!
//! | half ring (cut through its axis) round an arc, three proportions, both halves (closed-form swing) | < 1e-7 | |
//!
//! A half ring's cut circle is a characteristic curve of the torus face only (`g ≡ 0` on that side,
//! the flat cut leading or trailing whole): a face takes an edge as its own contact edge when `g`
//! vanishes along it on that face, whatever the other side does, and reads roots and lead/trail
//! there from `g`'s derivative into the face.
//!
//! Cells of one tool (closed solids sharing faces, as a ring's two halves share its cut discs)
//! sweep together over one set of time nodes (refined wherever any cell's sheets need it), so
//! that the sheet an edge two cells share sweeps is one face in both cells' solids, with its
//! edges (the saddle trajectories, the cut circles' arcs at the ends) one edge in both. The cells'
//! other faces are sewn in one manifold pass (they close up by themselves, into the boundary of
//! the cells' union before trimming), and each shared sheet is then made a face on that pass's
//! edges, its parameter curves fitted to them. Each cell's solid is certified on its own. One cell
//! takes the same code with the same nodes as before (its build is unchanged to the bit).
//!
//! A ball whose path comes back over itself is refused, as it must be. Times: 0.6–1.3 s for these;
//! on brep-bench, ball-turned-while-slid takes 0.9–1.4 s and the bull-nose mill along a spline (cut)
//! 1.8–3.3 s.
//!
//! Refused by the general route for now (each with its reason):
//! - characteristic curves crossing inside a face (saddles: the ring standing across a spline);
//! - faces sliding within themselves at some instant other than an end, unless they do so
//!   throughout in planes square to one direction (a bar trimmed by a cylinder about a variable
//!   screw's axis, as brep-bench's square-thread-at-a-growing-lead trims it, has such a cylinder:
//!   its swept region winds round that cylinder several turns and is not built yet; the untrimmed
//!   bar is refused because circles about the axis meet it twice);
//! - envelopes that fold back through themselves (a path bending tighter than the tool), detected
//!   and not trimmed;
//! - changes of arrangement during the motion.
//!
//! The certified point grid is not built yet: the classifier plus a search in `t` stepped by
//! `RigidMotion::speed_bound` (certified for [`Composed`]). `PathMotion` still needs a certified
//! speed bound before it can be used.
//!
//! ## Next
//!
//! *Many slides of one upright tool* (CAM): a height-field lower envelope, now in another
//! worktree's scope.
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
//! | ring slid in its plane short of its hole's width (layered, meet curves) | 1.6e-8 |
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
//! - [`sweep_solid_general`] and [`sweep_cut_general`]: the same for any [`RigidMotion`], with
//!   the steady routes behind `steady()` and the general route otherwise; [`general_cuts`]: the
//!   instants they cut the motion at.
//!
//! [`Motion`] is plain data: `Slide { direction }`, `Turn { axis }`, `Screw { axis, lead }`;
//! `t` is the slide's fraction of `direction`, or the angle in radians for turns and screws.

mod api;
mod ball_path;
mod band;
mod exact;
mod contact;
mod envelope;
pub mod error;
mod fold;
mod general;
mod inert;
mod layered;
mod meet;
pub mod motion;
mod occlusion;
mod orbits;
mod profile;
mod shadow;
mod slice;
mod sheetcurve;
mod timing;
mod tolerance;
mod tool;
mod union;
mod v3;
mod valid;
mod volume;

pub use api::{
    general_cuts, sweep_cut, sweep_cut_general, sweep_solid, sweep_solid_general, sweep_within,
};
pub use error::{Result, SweepError};
pub use motion::Motion;
pub use occt_motion::{
    Composed, PathMotion, PathOrientation, Pose, RigidMotion, Steady, SteadyForm, Twist,
    VariableScrew,
};
pub use profile::FIT_TOL;
