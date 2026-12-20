# occt-intana: IntAna and IntAna2d (analytic intersections)

Port of OCCT 8.0.2 `src/ModelingData/TKGeomBase/{IntAna,IntAna2d}`: the closed-form intersections that
surface/surface intersection and the Boolean operations start from. It depends on occt-gp and occt-math only.
There is no `unsafe`. OCCT exceptions become `Err(occt_intana::Error)` (`NotDone`, `Domain`, `OutOfRange`, `Gp`).

The OCCT library we compare against is built with `No_Exception`. That removes the `Raise_if` checks and keeps only
explicit `throw`s, and the port follows that build:

- Geometry built inside the algorithms is never checked. `util.rs` holds the unchecked forms of `gp_Dir`, `gp_Ax2`,
  `gp_Ax3`, `Crossed` and normalisation, so degenerate input gives OCCT's NaN, not an error.
- The accessors return `Err` exactly where OCCT throws.

## OCCT files → Rust modules

| OCCT | Rust |
|---|---|
| IntAna_QuadQuadGeo.hxx/.lxx/.cxx, IntAna_ResultType.hxx | `quad_quad_geo.rs`: `QuadQuadGeo`, `ResultType`, plus the file-local AxeOperator, RefineDir, gce_MakePln (3 points), ProjLib line projection and EstimDist |
| IntAna_IntConicQuad.* | `int_conic_quad.rs`: `IntConicQuad` (line, circle, ellipse, parabola or hyperbola against a quadric; each against a plane) |
| IntAna_Int3Pln.* | `int3pln.rs`: `Int3Pln` (math_Gauss from occt-math) |
| IntAna_IntLinTorus.* | `int_lin_torus.rs`: `IntLinTorus` (math_DirectPolynomialRoots) |
| IntAna_Quadric.* | `quadric.rs`: `Quadric` (coefficients, special points, NewCoefficients) |
| IntAna_IntQuadQuad.* | `int_quad_quad.rs`: `IntQuadQuad` (cylinder or cone against a quadric, with MyTrigonometricFunction and the curve linking) |
| IntAna_Curve.* | `curve.rs`: `Curve` (Value, D1u, FindParameter, domain and open flags) |
| IntAna2d_AnaIntersection.hxx/.lxx/.cxx, _1 … _8.cxx | `ana2d/mod.rs`: `AnaIntersection` (lin/lin, circ/circ, lin/circ, and lin, circ, elips, parab or hypr against a `Conic`) |
| IntAna2d_Conic.* | `ana2d/conic.rs`: `Conic` |
| IntAna2d_IntPoint.* | `ana2d/int_point.rs`: `IntPoint` |
| IntAna2d_Outils.* | `ana2d/outils.rs`: MyDirectPolynomialRoots (quartic, quadratic), Points_Confondus, Traitement_Points_Confondus, Coord_Ancien_Repere |

Each module's header comment names its OCCT files. The code keeps OCCT's operation order throughout, because the
golden comparison needs it.

Several places reproduce OCCT down to the binary it compiles to:

- **sincos versus sin/cos.** glibc's `sincos` and its separate `sin`/`cos` differ by 1 ulp at some angles. OCCT's
  compiled code calls `sincos` in some places and a lone `sin` in others, so the port does the same:
  - `occt_gp::sin_cos` in QuadQuadGeo Pln/Cone, Cone/Cone (gamma), `Curve::InternalUVValue`, IntQuadQuad's
    trigonometric roots, and the 2D circle and ellipse parameters.
  - A lone `sin` in Pln/Cyl, Cyl/Cyl, `Quadric(Cone)` and `Curve::InternalValue`.
  - The goldens include angles where the two differ, so a swap fails the tests. Two swaps were tried: a lone
    sin/cos in `Curve::InternalUVValue` breaks at least the four cone IntQuadQuad ops and cyl_cone, and a lone sin/cos in
    QuadQuadGeo Pln/Cone breaks pln_cone and cone_cone.
- **`std::min`/`std::max`.** Their NaN behaviour is kept with `std_min`/`std_max`.
- **FindParameter.** `Curve::FindParameter` sorts only its first four values.
- **Curve storage.** IntQuadQuad keeps its curves in a `Vec`, which can grow past OCCT's fixed 12.
- **Curve linking.** InternalSetNextAndPrevious keeps OCCT's `(c2 < NbCurves) && (c2 != c1)` loop.

### Not ported

- The `IntAna_ListOfCurve` collection. A `Vec<Curve>` and plain iteration replace it.
- `IntAna_Curve::SetConeQuadValues`/`SetCylinderQuadValues` keep their 25-coefficient form. OCCT's protected
  layout is exposed only for tests, through `coefficients()` and `flags()`.
- QuadQuadGeo's protected fields have no direct accessors. `state()` gives them for comparisons.
- Nothing else in the two packages is left out: all 15 QuadQuadGeo pairs and every constructor and `Perform` of
  the other classes are ported.

## Tests and agreement

Four C++ oracles (`oracle/intana_*.cpp`, `oracle/intana2d.cpp`) link OCCT 8.0.2 and build with
`-O2 -ffp-contract=off`. Their cases come from splitmix64 and are weighted toward hard cases:

- Equal radii, internal and external tangency, coaxial and parallel axes.
- Axes through an apex or a pole, and cone pairs that share a generatrix.
- Near-parallel lines and planes (1e-16 … 1e-8 rad), and identical curves.
- The sincos-sensitive angles.

The oracles record IsDone, every guarded accessor (thrown or value), counts, and all solution data:

- Points, directions and radii.
- The full protected state of QuadQuadGeo.
- For IntQuadQuad: each curve's domain and open flags, `Value` at 5–15 parameters, `D1u`, `FindParameter` and the
  next/previous links.

The Rust tests (`tests/*.rs`) replay these through `occt_testkit` with a budget of **0 ulps on every op**.

| golden | cases | ops | values compared | bit-identical | worst |
|---|---:|---:|---:|---:|---:|
| intana_qqg (QuadQuadGeo, all 15 pairs) | 6,800 | 15 | 385,759 | 100% | 0 ulps |
| intana_icq (IntConicQuad ×10, Int3Pln, IntLinTorus, Quadric) | 7,800 | 13 | 122,153 | 100% | 0 ulps |
| intana_qq (IntQuadQuad + Curve, cyl/cone × pln/cyl/cone/sph) | 2,080 | 8 | 300,241 | 100% | 0 ulps |
| intana2d (AnaIntersection ×8, Conic) | 7,200 | 9 | 114,517 | 100% | 0 ulps |
| **total** | **23,880** | **45** | **922,670** | **100%** | **0 ulps** |

Coverage of result kinds:

- **QuadQuadGeo:** Same, Empty, Point, Line ×1/×2, Circle ×1–4, PointAndCircle, Ellipse, Parabola, Hyperbola,
  NoGeometricSolution and not-done, plus 32 common-generatrix cone pairs.
- **IntConicQuad:** 0–4 points, in-quadric and parallel cases.
- **IntLinTorus:** 0/2/4 points and not-done.
- **IntQuadQuad:** 0–12 curves, identical elements, and not-done.
- **2D:** identical, parallel, and 0–4 points.

The test run that brought up the IntQuadQuad goldens found one real bug: the cylinder branch tested
`theta3 - theta2 < 5e-8` after `AddSpecialPoints` had already widened `theta2`. OCCT tests it before. That is fixed.

Re-generate: `make -C oracle bin/<name> && oracle/bin/<name> > goldens/<name>.json`, then
`cargo test --release -p occt-intana`.

## Benchmarks

Run `cargo run -p occt-intana --release --example bench` and `oracle/bin/intana_bench`. The setup:

- Both sides use the same 256 inputs per op: splitmix64 with seed 0x1a7abe. Even i are in general position; odd i
  are coaxial on one shared axis, so the closed-form branches run.
- Times are ns per call, release, single thread, best of 5 runs.
- The 24 checksums printed by Rust and C++ are identical.
- Machine: AMD Ryzen 7 7840HS. OCCT is the oracle build (-O2).

"Rust" is the workspace release profile (codegen-units 4, no LTO). "Rust LTO" adds `CARGO_PROFILE_RELEASE_LTO=fat
CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1`.

| op | OCCT | Rust | Rust LTO |
|---|---:|---:|---:|
| QQG pln_pln | 24.1 | 42.5 | 22.1 |
| QQG pln_cyl | 52.9 | 81.4 | 45.9 |
| QQG pln_sph | 17.8 | 28.1 | 17.1 |
| QQG pln_cone | 70.3 | 99.0 | 71.6 |
| QQG cyl_cyl | 41.5 | 38.2 | 28.3 |
| QQG cyl_sph | 40.6 | 38.7 | 25.4 |
| QQG cyl_cone | 46.3 | 39.9 | 30.6 |
| QQG sph_sph | 13.9 | 20.1 | 10.5 |
| QQG sph_cone | 62.1 | 67.1 | 53.0 |
| QQG cone_cone | 78.2 | 95.8 | 82.1 |
| QQG pln_tor | 24.5 | 41.0 | 19.0 |
| QQG cyl_tor | 22.0 | 36.5 | 13.4 |
| QQG cone_tor | 67.0 | 76.8 | 55.9 |
| QQG sph_tor | 14.8 | 29.9 | 20.0 |
| QQG tor_tor | 30.8 | 52.1 | 28.9 |
| IntConicQuad lin/cyl | 67.2 | 56.0 | 25.4 |
| IntConicQuad lin/pln | 13.0 | 21.7 | 10.5 |
| IntConicQuad circ/sph | 269.6 | 211.9 | 166.4 |
| IntConicQuad circ/pln | 91.6 | 119.3 | 80.4 |
| IntConicQuad elips/cone | 430.8 | 385.3 | 329.8 |
| IntQuadQuad cyl/cyl | 330.1 | 410.0 | 339.6 |
| IntQuadQuad cyl/sph | 372.2 | 426.8 | 345.2 |
| IntQuadQuad cone/cone | 1269.7 | 1297.6 | 1280.5 |
| IntQuadQuad cone/sph | 840.7 | 828.9 | 735.0 |

**Reading:**

- The default build is slower than OCCT on the cheap QuadQuadGeo pairs (10–40 ns). Those calls are mostly occt-gp
  accessors (`Pln::coefficients`, `location`, `Dir` arithmetic) that OCCT inlines from its `.lxx` headers. Rust
  does not inline them across crates without LTO.
- With fat LTO, Rust is at or below OCCT on 19 of 24 ops. Of the other five, pln_cone, cone_cone, iqq_cyl_cyl
  and iqq_cone_cone are within 5%, and sph_tor is 5 ns slower.
- The heavy ops (IntConicQuad on conics and quadrics, IntQuadQuad) are close to OCCT without LTO too.

## Gaps

- **Conic accessors are checked.** `QuadQuadGeo::circle/ellipse/parabola/hyperbola` build gp conics through
  occt-gp's checked constructors (`?` → `Error::Gp`). OCCT's No_Exception
  build accepts a negative or zero radius there silently. No golden case reaches that path (every QQG conic in
  6,800 cases matched), but a degenerate input would give `Err` in Rust and a conic with a negative radius in OCCT.
- **2D constructors.** `AnaIntersection::try_perform_circ_circ` returns `Result` because occt-gp's `Vec2d::angle`
  is checked (OCCT's is unchecked under No_Exception). The plain `perform_circ_circ`/`circ_circ` ignore the
  error, as OCCT would.
- **Cargo.lock.** Building the new crate modifies Cargo.lock. Other agents share the file, so I did not commit it.

## Follow-ups (for the owners of the finished crates)

- **occt-gp:** add unchecked constructors for Circ/Elips/Hypr/Parab (3D) and an unchecked `Vec2d::angle`. Without
  them the No_Exception behaviour above can't be matched without duplicating the gp types here. `util.rs` already
  carries private unchecked `Dir`/`Ax2`/`Ax3`/`Crossed` helpers that could move into occt-gp.
- **occt-gp:** mark the small accessors and the `XYZ`/`Dir` arithmetic `#[inline]`. Alternatively, enable thin/fat
  LTO in the workspace release profile. Either should close most of the cheap-op gap in the benchmark.
- **Workspace:** commit Cargo.lock with the new crate.
