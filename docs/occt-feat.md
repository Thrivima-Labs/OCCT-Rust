# occt-feat: form features (BRepFeat_MakePrism, MakeRevol, MakePipe)

Port of OCCT 8.0.2 `src/ModelingAlgorithms/TKFeat/{BRepFeat,LocOpe}` as far as three features need it:
BRepFeat_MakePrism with every Perform (by a length, up to a face, from a face to a face, through all, to the end
of the shape, up to a height), BRepFeat_MakeRevol with every Perform (by an angle, up to a face, from a face to a
face, a full turn, up to a face within an angle), BRepFeat_MakePipe (plain, up to a face, from a face to a face),
the BRepFeat_Form machinery they end with (GlobalPerform with its periodic-curve selection, and the history), and
the BRepFeat / LocOpe helpers below. BRepFeat_Builder, a BOPAlgo_BOP subclass, is in occt-bop (`FeatBuilder`). There is
no `unsafe`. OCCT exceptions become `Err(occt_feat::Error)`.

The point of a feature over a plain Boolean: "up to this face" is a property of the model, not a length guessed
long enough. The prism is built along the direction, trimmed by the From / Until faces (their untrimmed surfaces
when they are not faces of the basis shape), and only the parts of it between From and Until are kept, chosen by
where the profile's sampled lines meet the basis.

## OCCT files → Rust modules

| OCCT | Rust |
|---|---|
| BRepFeat_MakePrism.{hxx,cxx} (Init, Add, Perform ×6, Curves, BarycCurve, static HeightMax / SensOfPrism / MajMap / TestCurve) | `make_prism.rs` (`MakePrism`) |
| BRepFeat_Form.{hxx,lxx,cxx} (GlobalPerform Boolean way, Modified / Generated / IsDeleted / FirstShape / LastShape, TransformShapeFU, UpdateDescendants, CurrentStatusError) | `form.rs` (`Form`, `StatusError`, `PerfSelection`) |
| BRepFeat.cxx (ParametricBarycenter, ParametricMinMax, FaceUntil, Tool) | `brepfeat.rs` |
| BRepFeat_MakeRevol.{hxx,cxx} (Init, Add, Perform ×5, PerformThruAll, PerformUntilAngle, Curves, BarycCurve) | `make_revol.rs` (`MakeRevol`) |
| BRepFeat_MakePipe.{hxx,cxx}, LocOpe_Pipe.{hxx,cxx} | `pipe.rs` (`MakePipe`, `Pipe`) |
| LocOpe.cxx (SampleEdges), LocOpe_PntFace, LocOpe_CSIntersector (curves), LocOpe_BuildShape, LocOpe_Prism, LocOpe_Revol | `locope.rs` |
| BRepFeat_Builder.{hxx,cxx} | occt-bop `bopalgo/feat_builder.rs` |
| IntCurvesFace_Intersector with UseBToler = true | occt-classify `CurvesFaceIntersector::with_tolerance` (lines; circles on planes, cylinders, cones, spheres), occt-extrema2 `curves_face::CurvesFaceIntersector::with_tolerance` (B-spline pipe lines) |

## Faithful quirks

- **Two status fields.** BRepFeat_MakePrism declares its own `myStatusError`, shadowing BRepFeat_Form's. The
  statuses MakePrism sets (IncTypes, NoIntersectU, NullToolU, ...) land in its own field, and
  `CurrentStatusError()` reads Form's: NotInitialized until GlobalPerform runs, then OK or what GlobalPerform set.
  `current_status_error()` gives Form's, `prism_status()` MakePrism's.
- **ParametricBarycenter** counts the curve's vertices in its divisor without adding their parameters.
- **The Until map in GlobalPerform** tests `myMap.IsEmpty()` where `mySUntil`'s map is meant; the port does the
  same.
- **Perform(Length)'s gluing search** (ToFuse, IsInside) only fills a map whose use OCCT commented out; not ported
  because it cannot change a result.
- **PerformUntilHeight** with a null Until runs Perform(Length) and then throws; with a zero length runs
  Perform(Until) and then throws (from BRepSweep_Prism). The port returns the same errors after the same work.
  MakeRevol's PerformUntilAngle does the same with a null Until or a zero angle.
- **MakeRevol's Perform(Until)** turns 357° (a full turn only when Until is the sketch face) and takes the
  half-space way when Until is a plane, cylinder or cone; PerformUntilAngle takes it the other way round, as OCCT.
- **MakePipe's Perform()** never glues (myGluedF stays empty): it fuses or cuts, and Mode 2 (the feature alone)
  still fuses.
- **MakePipe's Perform(Until) / Perform(From, Until)** throw Standard_DomainError ("No such curve") when a pipe line
  has a straight edge: LocOpe_Pipe::Curves hands GeomConvert the edge's unbounded Geom_Line. Along an arc OCCT's
  BRepFill_Pipe::PipeLine gives a null wire and BarycCurve reads an empty sequence (a crash in OCCT); the port
  returns `Err` there.

## Departures

- **LocOpe_Pipe keeps every plane face.** The faces one profile edge sweeps along several spine edges are merged
  when they lie on one plane. When the last group is a single face OCCT leaves it in its map and drops it (a rib
  along an L-shaped spine: one side face per leg is lost, the pipe is open and the feature's Boolean is empty);
  the port keeps it.
- **LocOpe_Pipe orients the faces it merges in FaceRef's frame.** OCCT takes a face FORWARD whenever its outward
  normal agrees with FaceRef's (always, for faces on one side of one plane) and tests `Plref.Direct()` where
  `Pl.Direct()` is meant, so a face lying in the pipe the other way round from FaceRef brings its edges reversed
  and the merged wire is wrong (a negative area). The port takes it the way that matches FaceRef: as FaceRef
  relative to the pipe, flipped if their outward normals differ.
- **LocOpe_Pipe's plane faces are visited in spine order**, OCCT's in hash-map order (by TShape address, so not
  reproducible run to run); a merged face can start its wire at another edge.
- **MakeRevol's CheckValidity failure** (a profile edge crossing the axis) is an `Err` from BRepPrimAPI_MakeRevol
  where OCCT leaves a null shape.
- **CSIntersector on non-analytic faces.** OCCT passes the sampled lines as curve adaptors; the port uses the
  intersector's line path. On the analytic surfaces (plane, cylinder, cone, sphere, torus) both run the same
  analytic code. On other surfaces OCCT seeds from a polygon of the curve and the port from the polyhedron's box
  along the line; both refine the same roots. No golden has such a face.

## Not ported

- PerformFromEnd (through the shape from the far end to a face): no caller yet.
- GlobalPerform's gluing way (theOpe == 1, LocOpe_Gluer): no OCCT 8.0.2 prism reaches it.
- LocOpe_Revol's Perform with a rotation of the profile first (angledec): BRepFeat_MakeRevol keeps its call
  commented out.
- BRepFeat_MakeDPrism, MakeLinearForm, MakeRevolutionForm, RibSlot, Gluer, SplitShape.

## Tests and agreement

`oracle/feat_prism.cpp` → `goldens/feat_prism.json`, `tests/feat_prism.rs`. 30 cases: a post up to a gabled
ceiling (both slopes or one, five positions, one past the ridge where OCCT answers status 6 = NoParts), a post up to
the inside of a dome (three radii), a pad down to a cylinder (two heights), a vent cut aslant into a sealed void
(from outside up to the void, and from the block's top to the void, two leans), a C bracket (hole up to the arm's
underside, post from the lower arm's face to the upper one, through all, to the end), boxes (length boss and hole,
up to an unbounded plane, from plane to plane, up to a height), and a prism alone (mode 2).

Each case compares done, both statuses, solid/shell/face/edge/vertex counts, FirstShape/LastShape counts, validity
(BRepCheck_Analyzer): **exact on all 30**. Volume and area: **relative difference 0** on all 30. Shape (shapediff of
the .brep, 29 cases with a shape; the 30th is OCCT's NoParts refusal, matched): 3 Identical, 6 Equivalent, 20 differ only by vertex/edge tolerances of 2e-7 where OCCT has 1e-7, the
Boolean follow-up already listed for occt-bop/occt-bopds (max face distance 0 on all 20). The test fails on any
other difference.

`oracle/feat_revol.cpp` → `goldens/feat_revol.json`, `tests/feat_revol.rs`: 15 cases (a rib turned up to stops at
three angles, up to balls, up to two stops, from stop to stop with planes and with balls, by an angle fused / cut /
alone, a full turn, up to a stop within an angle). All exact in the counts and validity, worst relative volume
1.8e-16; shapes Equivalent or differing in the same Boolean tolerances only.

`oracle/feat_pipe.cpp` → `goldens/feat_pipe.json`, `tests/feat_pipe.rs`: 8 cases (a rib along a line, fused and
alone; a groove and a round boss along an arc; a rib along an L with a rounded corner; up to a wall and from wall
to wall along a line, where OCCT throws). The four plain cases are Equivalent to OCCT with volume and area equal;
the three throwing cases throw the same Standard_DomainError; the L, empty in OCCT, is checked against its exact
volume and area (both to 1e-9) and BRepCheck.

## Speed

The 30 cases, input building and .brep writing included: OCCT's oracle 0.22 s; the port's release test 0.20 s,
which also parses the golden and runs shapediff on every case. In brep-bench the five switched feature cases take
5–20 ms each, 1.3–2x the over-long-solid Booleans they replace (the feature does the classification work that
choosing a length by hand skipped).
