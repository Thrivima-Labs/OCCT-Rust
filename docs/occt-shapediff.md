# occt-shapediff: compare two B-rep shapes and say how they differ

`crates/occt-shapediff` compares two shapes, typically OCCT's result and the port's, and reports whether they are
**IDENTICAL** (every number bit-identical), **EQUIVALENT** (every number within a tolerance, default 1e-7) or
**DIFFERENT**, with the first and the largest differences. It is a library (`compare(&a, &b, &opts) -> Report`) and
a CLI (`shapediff a.brep b.brep [--json]`). It also carries `brep_write::write`, a port of `BRepTools::Write`
(format 3) that reproduces OCCT's text byte for byte, so a port result can be saved and diffed like an OCCT one.

Headline results: the 183 port-built primitives of the occt-prim goldens, written by the port, give **the same
`.brep` text as OCCT** (143 byte-identical, 40 differing only in the sign of a zero) and are **IDENTICAL** to the
OCCT-written shapes; on 96 OCCT-built pairs (oracle `oracle/shapediff.cpp`) every verdict is the expected one and
**4,332 measures equal OCCT's at 0 ulps**; a 312-face pair compares in about 0.1 s (0.18 s when every sample must
be projected).

## What it checks

Sub-shapes are paired by **geometry, not by index**, so a shape whose sub-shapes come in another order, or with
other TShape addresses, can still be IDENTICAL:

1. **Faces** by a signature: surface kind plus the bounding box and centroid of samples taken inside the face and
   on its boundary (global coordinates). Pairs are taken greedily by cost (Chebyshev distance of the signatures;
   another surface kind costs one shape size). A pair costing more than `match_radius` (default 0.25) of the shape's
   diagonal is not made.
2. **Edges** by start, end and middle point (either direction), plus a small penalty when their faces are not
   paired with each other. **Vertices** by point, then by their edges.
3. **Containers** (wires, shells, solids, compsolids, compounds) by the Jaccard overlap of the paired faces (else
   edges, else vertices) under them; what is left is paired top-down from the roots, children by type in order.

Then, for every pair:

| category | what |
|---|---|
| structure | counts per type, distinct TShapes per type (sharing), sub-shapes only in A or only in B (with "coincides with" when an unmatched one sits on a matched one: sharing differs), roots, each container's children as a multiset of (paired child, orientation) |
| orientation | a child stored with another orientation (a reversed face in a shell, an edge in a wire) |
| flags | orientable, closed, infinite, convex; edge same_parameter, same_range, degenerated; regularities above C0; face natural restriction |
| type | curve / surface / pcurve kind, including wrappers (`TrimmedCurve(BSplineCurve)`) |
| geometry | 3D curve and surface parameters in global coordinates (location applied): axes, radii, poles, weights, knots, multiplicities, degrees, periodic flags, trims, offsets, basis curves; each number in ulps and absolute |
| pcurve | every pcurve per (edge, orientation in the face): parameters and range |
| range | edge range (first and last parameters) |
| tolerance | vertex, edge and face tolerances |
| vertex | vertex points (global) |
| hausdorff | sampled two-way distance per face pair and per edge pair (below) |
| measure | volume, centre of mass and matrix of inertia (`occt_gprop::volume_properties`), area and its centre (`surface_properties`), edge length (`linear_properties`), bounding box (`occt_bnd::brep_bnd_lib::add`) |

A located shape and a shape with the same geometry baked in compare as equal geometry: all geometry is compared
after applying the sub-shape's cumulative location.

**Verdict.** Any structural, orientation, flag or type difference, or any number beyond the tolerance, is
DIFFERENT. Numbers that differ but stay within the tolerance give EQUIVALENT. Otherwise IDENTICAL. The tolerance is
absolute for parameters, points, ranges, tolerances and distances; for masses it is relative
(`tol * max(1, |a|, |b|)`), for centres and boxes scaled by the shape's diagonal, for the inertia matrix by its
largest entry. Four things are only **notes** and never change the verdict:

- children in another order (`order_differs` counts the containers);
- the Free / Modified / Checked flags (they record history, not shape);
- C0 regularities present on one side only (`BRep_Tool::Continuity` answers C0 for both; `BRepBuilderAPI_Copy`
  drops them);
- whole-shape measures that differ only by rounding when every sub-shape and every number is bit-identical (sums
  taken in another order after a reordering).

A centre of mass or inertia whose mass is almost 0 (`|mass| <= tol * size^3`, or `^2` for area) is ill-conditioned
(OCCT divides by that mass); it is compared and listed but never counts beyond the tolerance.

### Hausdorff distances

Per matched pair, the two-way maximum over samples of the distance to the other side:

- **Edges**: `edge_samples + 1` points (default 17, ends included) on each edge, taken from the 3D curve, or from
  pcurve plus surface for edges without one. The distance from a point to the other edge: nearest sample, then
  Newton on `(C(t) - P) . C'(t)` inside the two neighbouring intervals, clamped to the range. Own code: occt-extrema's
  curve projection is not used because Newton from a dense seed is exact enough here and handles every curve kind.
- **Faces**: points inside the face (centres of a `face_samples` x `face_samples` UV grid kept when inside the
  boundary: even-odd test against the pcurves sampled at twice the edge density, periods handled) plus the boundary
  samples. The distance from a point to the other face is the minimum of: the distance to its boundary edges; on
  planes, cylinders, cones, spheres and tori, `occt_extrema::ExtPS` (OCCT's extrema) restricted to the face's UV box
  and accepted when the foot is inside the face; on other surfaces, a damped Newton / Gauss-Newton descent of
  `|S(u,v) - P|^2` from the three nearest of a seed grid, with projected steps at the box bounds and wrapping in
  periodic directions, accepted when the foot is inside the face.
- When the two sample sets are bit-identical (the usual case for IDENTICAL shapes) the distance is 0 without
  projecting (`Options::exact_shortcut`; turn it off to exercise the projections).

The distance is a sampled estimate: a difference narrower than the sample spacing can be missed. The parameter
comparison catches any change of the geometry itself; the distance says how far it moves the shape.

## Use from a test

```rust
use occt_shapediff::{compare, Options, Verdict};

let a = occt_topo::brep_tools::read(occt_text)?.shape;      // OCCT's result, from the golden
let r = compare(&a, &port_shape, &Options::default());
assert_eq!(r.verdict, Verdict::Identical, "{}", r.text());  // the text says what differs, first and largest
```

To compare the port's in-memory shape with OCCT's text byte for byte, write it first:
`occt_shapediff::brep_write::write(&shape) == occt_text`. OCCT's text rounds vertex points, ranges, tolerances and
locations to 15 digits, so the port's in-memory shape is usually only EQUIVALENT to OCCT's *read-back* shape; the
written texts are what must be identical. `compare_texts(a, b, &opts)` reads both texts and compares.

To save a shape that must read back bit for bit (a dump of a failing case, which must fail the same way), use
`brep_write::write_exact`: the same format with every number to 17 significant figures (`%.17g`, exact for a
correctly rounding reader) and vertex tolerances as they are. This departs from OCCT's writer on purpose: through
OCCT's 15 figures 2π reads back 4 ulps long, and a sweep's tool dumped that way once failed where the original did
not (tests/exact_roundtrip.rs).

`Report` fields worth asserting on: `verdict`, `differences` (each with `category`, `location` such as
`"face 3 / face 3"`, `what`, `a`, `b`, `abs`, `ulps`, `beyond`), `unmatched_a/b`, `structure_equal`,
`order_differs`, `numbers` (compared, bit-identical, max ulps, max abs), `max_face_distance`, `max_edge_distance`,
`face_distances`, `edge_distances`, `measures_a/b`, `notes`. Helpers: `first(n)`, `largest(n)`, `of(category)`,
`text()`, `json(max_differences)`. Sub-shape labels use `TopExp::MapShapes` numbering, 1-based per type, so
`face 3` is the third face `TopExp_Explorer` meets.

Options: `tolerance` (1e-7), `edge_samples` (16), `face_samples` (8), `match_radius` (0.25), `measures`,
`hausdorff`, `exact_shortcut` (all on).

## CLI

```
cargo run --release -p occt-shapediff --bin shapediff -- a.brep b.brep [--json] [--tol T]
    [--edge-samples N] [--face-samples N] [--max-diffs N] [--no-measures] [--no-hausdorff]
```

Exit status 0 IDENTICAL, 1 EQUIVALENT, 2 DIFFERENT, 3 usage or read error. The text output:

```
shapediff: DIFFERENT  (tolerance 1e-7)
  structure: solid 1; shell 1; face 6/5 (5 matched); wire 6/5 (5 matched); edge 12; vertex 8; NOT isomorphic
  only in A: face 2, wire 2
  numbers: 349 compared, 331 bit-identical, ...
  hausdorff: faces max 0.000e0 (5 pairs), edges max 0.000e0 (12 pairs)
  volume: 6.00000000000000273e3 / 4.80000000000000273e3
  25 differences (25 beyond tolerance); first: ...  largest: ...
```

`--json` prints the same as one object: `verdict`, `counts`, `unmatched_a/b`, `numbers`, `hausdorff`, `measures`,
`first`, `largest`, `differences` (up to `--max-diffs`), `notes`, `elapsed_ms`. Non-finite numbers are strings.

## Ported files

| OCCT 8.0.2 | Rust |
|---|---|
| BRepTools::Write, BRepTools_ShapeSet (write side), TopTools_ShapeSet::Add/Write, TopTools_LocationSet::Add/Write, GeomTools_CurveSet / Curve2dSet / SurfaceSet (compact write) | `brep_write.rs` |
| C++ `ostream << double` with `precision(n)` (= `%.ng`) | `fmt.rs` |

The rest (matching, comparison, sampling, report) is new code on top of occt-topo, occt-geom, occt-gprop, occt-bnd
and occt-extrema.

## Tests and results

| test | what | result |
|---|---|---|
| `tests/prim_roundtrip.rs` | 183 occt-prim golden shapes rebuilt by the port and written with `brep_write` | text equal to OCCT's: 143 byte-identical, 40 equal up to the sign of zeros (occt-prim computes a few direction components as +0 where OCCT has -0); compare of the two texts: **183 IDENTICAL**; OCCT's read-back vs the port's in-memory shape: 7 IDENTICAL, 171 EQUIVALENT (largest difference outside the measures 5.5e-12, the 15-digit rounding of the text), 5 DIFFERENT only by the bounding box of a degenerate sphere face whose box jumps with a last-digit change |
| `tests/oracle_pairs.rs` | 96 pairs written by OCCT (`oracle/shapediff.cpp`, `goldens/shapediff.json`) on box, cylinder, cone, sphere, torus, filleted box (26 faces), box cut by a cylinder, revolved B-spline profile, loft: identical; every child list reversed; one vertex moved by 1e-12, 1e-9, 1e-6; one surface parameter (plane offset, radius, cone ref radius, torus minor radius, or a translation for B-spline / swept surfaces) changed by 1e-12, 1e-9, 1e-6; a face missing; a face reversed; a box 1e-3 taller; benchmark pairs | **all 96 verdicts as expected** (IDENTICAL, IDENTICAL, EQUIVALENT / EQUIVALENT / DIFFERENT, DIFFERENT, DIFFERENT, DIFFERENT); the vertex and radius differences carry exactly the before / after values OCCT wrote; a missing face is reported as that face (and its wire) only in A; a reversed face as that child's orientation; the taller box as a vertex move of 1e-3 x 0.94 and a face distance of 1e-3; a 1e-9 translation as edge and face distances of sqrt(3) x 1e-9; **4,332 measures (volume, centre, inertia, area, centre, length, box) equal to OCCT's at 0 ulps** (box on 146 of 192 sides: elsewhere BRepBndLib is not ported for the surface kind) |
| `tests/cli.rs` | binary exit status, text and JSON | pass |
| unit tests | `%.Ng` formatting | pass |

`cargo clippy -p occt-shapediff --all-targets`: 0 warnings.

## Benchmarks

`cargo run --release -p occt-shapediff --example bench` (median of 7, one core):

| pair | faces | default | every sample projected | no measures |
|---|---:|---:|---:|---:|
| 12 filleted boxes, identical | 312 | 106 ms | 167 ms | 34 ms |
| same, children reversed | 312 | 103 ms | 162 ms | 34 ms |
| same, moved 1e-9 | 312 | 183 ms | 186 ms | 109 ms |
| 60 revolved B-spline profiles, identical | 120 | 62 ms | 137 ms | 11 ms |
| same, moved 1e-9 | 120 | 152 ms | 151 ms | 100 ms |

Reading a 312-face `.brep` takes about 1.3 ms. The measures (occt-gprop's volume integration in particular) are
most of the time on identical shapes; projections onto B-spline faces on moved ones.

## Limits

- Polygons and triangulations are neither written by `brep_write` (it writes `Polygon3D 0`, `Triangulations 0`) nor
  compared. Point representations on vertices (points on curves / surfaces) are written but not compared.
- The bounding box is computed only when occt-bnd's `BRepBndLib` supports every face and edge (elementary
  surfaces and curves); otherwise it is listed as "measure not computed" and left out.
- Matching is greedy on geometric signatures. Two sub-shapes with the same kind and the same sample box (a face
  split into coincident twins, a duplicated edge) can be paired either way; the result is still reported, but the
  pair it names may be the other twin. Shapes far apart (more than `match_radius` of the diagonal) are not paired:
  they show as only-in-A / only-in-B.
- Hausdorff distances are sampled (see above): a local bump narrower than the sample spacing can be missed; raise
  `face_samples` / `edge_samples`.
- With `exact_shortcut` off, an identical pair is EQUIVALENT, not IDENTICAL: projections carry rounding of order
  1e-15 x size.
- The writer handles every curve and surface kind occt-geom has; `brep_write` writes format 3 only, without
  triangles or normals.

## Follow-ups

- `brep_write` belongs in occt-topo next to the reader (`brep_tools::write`), with the reader's tests extended to
  round trips.
- occt-prim: some direction components come out +0 where OCCT has -0 (40 shapes): equal values, different text.
- Compare vertex point representations and polygons / triangulations when a crate needs them.

## Comparing whole shapes

For a porting guide: when a crate builds shapes (primitives, sweeps, booleans, fillets), test the result as a
whole as well as value by value:

1. In the oracle, write OCCT's result with `BRepTools::Write(shape, os, false, false, TopTools_FormatVersion_VERSION_3)`
   into the golden.
2. In the test, write the port's shape with `occt_shapediff::brep_write::write(&shape)` and assert it equals
   OCCT's text; if it does not, `compare_texts(&occt_text, &port_text, &Options::default())` and print
   `r.text()`: it names the first and the largest differences (sub-shape, field, both values, ulps), so a
   wrong orientation, a missing face or a parameter off by a few ulps shows at once.
3. For shapes whose construction order legitimately differs, assert `r.verdict == Verdict::Identical` instead of
   text equality (children order is a note, not a difference). For results expected only within a tolerance,
   assert `Equivalent` with the tolerance in `Options` and check `r.max_face_distance`.
4. From a shell: `shapediff occt.brep port.brep` (exit 0 / 1 / 2).
