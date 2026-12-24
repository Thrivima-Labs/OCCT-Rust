# occt-feat: form features (BRepFeat_MakePrism)

Port of OCCT 8.0.2 `src/ModelingAlgorithms/TKFeat/{BRepFeat,LocOpe}` as far as the prism feature needs it:
BRepFeat_MakePrism with every Perform (by a length, up to a face, from a face to a face, through all, to the end
of the shape, up to a height), the BRepFeat_Form machinery it ends with (GlobalPerform and the history), and the
BRepFeat / LocOpe helpers below. BRepFeat_Builder, a BOPAlgo_BOP subclass, is in occt-bop (`FeatBuilder`). There is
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
| LocOpe.cxx (SampleEdges), LocOpe_PntFace, LocOpe_CSIntersector (curves), LocOpe_BuildShape, LocOpe_Prism | `locope.rs` |
| BRepFeat_Builder.{hxx,cxx} | occt-bop `bopalgo/feat_builder.rs` |
| IntCurvesFace_Intersector with UseBToler = true | occt-classify `CurvesFaceIntersector::with_tolerance` |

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

## Departures

- **CSIntersector on non-analytic faces.** OCCT passes the sampled lines as curve adaptors; the port uses the
  intersector's line path. On the analytic surfaces (plane, cylinder, cone, sphere, torus) both run the same
  analytic code. On other surfaces OCCT seeds from a polygon of the curve and the port from the polyhedron's box
  along the line; both refine the same roots. No golden has such a face.

## Not ported

- PerformFromEnd (through the shape from the far end to a face): no caller yet.
- GlobalPerform's gluing way (theOpe == 1, LocOpe_Gluer): no OCCT 8.0.2 prism reaches it.
- The selection steps for periodic curves (BRepFeat_MakeRevol's circles); BRepFeat_MakeRevol, MakeDPrism,
  MakePipe, MakeLinearForm, RibSlot, Gluer, SplitShape.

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

## Speed

The 30 cases, input building and .brep writing included: OCCT's oracle 0.22 s; the port's release test 0.20 s,
which also parses the golden and runs shapediff on every case. In brep-bench the five switched feature cases take
5–20 ms each, 1.3–2x the over-long-solid Booleans they replace (the feature does the classification work that
choosing a length by hand skipped).
