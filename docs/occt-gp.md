# occt-gp: OCCT 8.0.2 TKMath/gp, Precision, ElCLib, ElSLib in Rust

Status: the scope is ported. All 443,658 golden values are **bit-identical** to OCCT 8.0.2 (worst 0 ulps, no
non-zero budget). The 3D core, curves, surfaces, GTrsf and Quaternion are by the crate owner; the 2D family and
ElCLib/ElSLib by two helper agents working in the same crate.

```sh
make -C oracle bin/gp bin/gp_shapes bin/gp_quat bin/gp2d bin/gp_elclib bin/gp_elslib   # then oracle/bin/<name> > goldens/<name>.json
cargo test --release -p occt-gp                                                    # compares with the goldens
make -C oracle bin/gp_bench && oracle/bin/gp_bench                                 # OCCT timings
cargo run --release -p occt-gp --example bench                                     # Rust timings, same inputs and checksums
```

## Ported files

| OCCT 8.0.2 (src/FoundationClasses/TKMath) | Rust module |
|---|---|
| Precision/Precision.hxx | `precision` |
| gp/gp.hxx, gp.cxx | `gp` (Resolution, Origin, DX…, OX…, XOY…; 2D constants in `gp2d`) |
| gp_XYZ | `xyz::XYZ` |
| gp_Pnt, gp_Vec, gp_Dir | `xyz::{Pnt, Vec3, Dir}` (structs, seed signatures kept), methods in `pnt`, `vec`, `dir` |
| gp_Mat | `mat::Mat` |
| gp_Ax1, gp_Ax2, gp_Ax3 | `ax1`, `ax2`, `ax3` |
| gp_Trsf, gp_TrsfForm | `trsf::{Trsf, TrsfForm}` (all forms; the quaternion overloads are in `quaternion`) |
| gp_GTrsf | `gtrsf::GTrsf` |
| gp_Quaternion, gp_EulerSequence, gp_QuaternionSLerp, gp_QuaternionNLerp, gp_TrsfNLerp | `quaternion` |
| gp_Lin, gp_Pln | `lin::Lin`, `pln::Pln` |
| gp_Circ, gp_Elips, gp_Hypr, gp_Parab | `circ`, `elips`, `hypr`, `parab` |
| gp_Cylinder, gp_Cone, gp_Sphere, gp_Torus | `cylinder`, `cone`, `sphere`, `torus` |
| gp_XY, gp_Pnt2d, gp_Vec2d, gp_Dir2d, gp_Mat2d, gp_Ax2d, gp_Ax22d, gp_Trsf2d, gp_GTrsf2d, gp_Lin2d, gp_Circ2d, gp_Elips2d, gp_Hypr2d, gp_Parab2d | `gp2d::*` |
| ElCLib | `elclib` |
| ElSLib | `elslib` |

Naming: OCCT method names in snake_case; a mutating method keeps the OCCT name (`mirror`), the copying form takes
`-ed` (`mirrored`); overloads get a suffix (`mirror_ax1`, `mirror_ax2`, `translate_2p`, `distance_lin`,
`set_rotation_quat`). The shared moves (Mirror/Rotate/Scale/Transform/Translate on the curves and surfaces) come from
one macro, `impl_moves!`, that follows each class's own order (position first, then `|length * s|`).

Types are `Copy`, hot methods `#[inline]`; no `unsafe`. `cargo clippy
--all-targets` reports 0 warnings.

## Exceptions and the release build

OCCT 8.0.2's library is built with `-DNo_Exception`, so every `Standard_*_Raise_if` in a `.cxx` file is compiled
out; checks in inline header code stay (they compile into the oracle). The port returns `Err` under the same
conditions as a checked OCCT build, in every case:

- The oracle records `"e":1` only where release OCCT really throws (inline checks and explicit `throw`, such as
  `gp_GTrsf::Trsf()` or `gp_GTrsf::SetForm()`); the tests require the port to fail on exactly those cases. 1,099 such
  cases agree (table below).
- Where OCCT has no checking path at all, the port has none either: `Mat::invert` (gp_Mat.cxx defines
  `No_Standard_ConstructionError`) never fails, with `Mat::try_inverted` as the checked form; `GTrsf::invert` of a
  singular `Other` matrix likewise.
- Release OCCT returns NaN where the port returns `Err`: `gp_Quaternion(axis, angle)` / `SetVectorAndAngle` with a
  null axis (tested: the test maps the `Err` to OCCT's NaN result) and `gp_Pln(A, B, C, D)` with A = B = C = 0
  (not in the goldens).

## `sincos`

GCC compiles `sin(x)` and `cos(x)` of one argument to a single glibc `sincos` call, and glibc's `sincos` differs from
its `sin`/`cos` by 1 ulp on about 0.13% of arguments. The OCCT binary does this in `gp_Mat::SetRotation` (so every
rotation: Trsf, Rotate/Rotated on all classes), `gp_Quaternion::SetVectorAndAngle`, `SetEulerAngles` (3 calls), the
inline `gp_Mat2d::SetRotation` (in callers' code) and almost every ElCLib/ElSLib function (checked in the
disassembly). LLVM may or may not merge Rust's `sin`/`cos` the same way after inlining. So the port calls `occt_libm::sin_cos`
wherever OCCT calls `sincos`, and `occt_libm::sin`/`cos` where it calls them alone. `gp_common.hxx` now feeds angles on which the two differ (and their doubles, for half-angle
code): with plain `sin`/`cos` in `set_rotation_normalized` the gp goldens fail by up to 2046 ulps (ax1_rotated), and
in `set_euler_angles` the quaternion goldens by 32 ulps. glibc itself picks its code by processor and version: on
glibc 2.43 with an FMA processor these values came out differently and 98 tests failed. `occt-libm` therefore computes
them in Rust, with the bits the goldens have: `sin` and `cos` as glibc's FMA variants, `sincos`, `sinh`, `cosh` and
`tanh` as its variants without FMA (`crates/occt-libm/tests/bits.rs`).

## Faithful quirks

Kept on purpose, so results match:

- `gp_Dir::Mirror(gp_Ax1)` reads `C = XYZ.Y()` where `Z()` is meant (`dir.rs`, `mirror_ax1`).
- `gp_Lin::Translated(P1, P2)` goes through `gp_Vec(P1, P2)` while `Translate(P1, P2)` does `+= P2; -= P1`;
  other classes use the same path for both.
- `gp_Hypr::SetLocation` rebuilds the frame through `gp_Ax2(P, Dir, XDir)`.
- `gp_GTrsf::Power(N)` for N < -1 on an `Other` transformation computes the |N|-th power, not the inverse power.
- `gp_GTrsf::SetAffinity(gp_Ax2)` computes the translation before adding the identity to the matrix.
- 2D (details in the gp2d module docs): matrix squaring in Power overwrites an entry before reading it
  (`Mat2d::square_aliased`); both `gp_Hypr2d` asymptotes follow the Y direction; `gp_Elips2d::Transform` takes the
  absolute scale before, `Transformed` after; `gp_Vec2d::Angle` and `gp_GTrsf2d::Trsf2d` throw even in release.
- ElCLib/ElSLib: Rust's `asinh` is not glibc's, so fdlibm's is ported for `HyperbolaParameter`; `IsOdd(n)` is
  `n % 2 == 1`, so `HyperbolaDN` with negative odd N gives the zero vector; `HyperbolaD3` returns V3 = V1;
  `TorusVIso` goes through `gp_Ax3(Pos.Ax2())`.

## Tests and agreement

`crates/occt-gp/tests/*.rs` read `goldens/gp*.json` through occt-testkit and compare every output value with
`Agreement` (ULP distance) with budget 0, and require errors to agree case for case.

| golden (oracle) | test | cases | values | bit-identical | worst | errors agreed |
|---|---|---|---|---|---|---|
| gp.json (gp.cpp): XYZ, Mat, Pnt, Vec, Dir, Ax1/2/3, Trsf | gp_core.rs | 7,453 | 82,823 | 82,823 | 0 ulps | 121 |
| gp_shapes.json (gp_shapes.cpp): Lin, Pln, conics, quadrics | shapes.rs | 2,280 | 94,014 | 94,014 | 0 ulps | 108 |
| gp_quat.json (gp_quat.cpp): GTrsf, Quaternion, Euler, lerps, Trsf quaternion forms | quat.rs | 5,760 | 46,488 | 46,488 | 0 ulps | 56 |
| gp2d.json (gp2d.cpp): all 14 2D classes | gp2d.rs | 7,929 | 74,937 | 74,937 | 0 ulps | 562 |
| gp_elclib.json (gp_elclib.cpp): ElCLib 3D + 2D, To3d, all overloads | elclib.rs | 16,976 | 63,044 | 63,044 | 0 ulps | 204 |
| gp_elslib.json (gp_elslib.cpp): ElSLib values, D0–D3, DN, parameters, iso curves, overloads | elslib.rs | 15,680 | 82,352 | 82,352 | 0 ulps | 48 |
| **total** | 6 tests | **56,078** | **443,658** | **443,658** | **0 ulps** | **1,099** |

Inputs mix magnitudes (±1e6, ±1e-6, ±100), standard and near-axis directions, special angles (0, ±π, 2π, π/2,
1e-13…), left-handed Ax3, every gp_TrsfForm (including compound with scale and displacements) and the degenerate
inputs that make OCCT throw.

One finding on the way: serde_json's default float parser is not correctly rounded, so some golden inputs were read
1 ulp off and outputs differed by up to 1e18 ulps. With the `float_roundtrip` feature (now in occt-testkit too) every
value matched.

## Benchmarks

Same inputs on both sides (splitmix64, seed 0xbe7c, 1024 inputs, 2000 passes, best of 5); the checksums of all 18
rows are equal, so both sides compute the same bits. OCCT is the release library (-O3) called from the oracle
(-O2); Rust is `--release`. Machine: this workstation, single thread, best of 3 process runs.

| op | OCCT ns/op | Rust ns/op | Rust/OCCT |
|---|---|---|---|
| Trsf multiply (compound × compound) | 10.21 | 11.70 | 1.15 |
| Trsf apply to a point (`Pnt::transformed`) | 3.37 | 2.65 | 0.79 |
| Ax3 transform | 25.23 | 25.14 | 1.00 |
| ElSLib plane value | 2.71 | 2.64 | 0.97 |
| ElSLib cylinder value | 13.62 | 12.18 | 0.89 |
| ElSLib cone value | 23.22 | 21.03 | 0.91 |
| ElSLib sphere value | 22.72 | 20.41 | 0.90 |
| ElSLib torus value | 23.37 | 21.59 | 0.92 |
| ElSLib plane D1 | 3.77 | 2.60 | 0.69 |
| ElSLib cylinder D1 | 15.30 | 12.76 | 0.83 |
| ElSLib cone D1 | 24.87 | 21.98 | 0.88 |
| ElSLib sphere D1 | 24.72 | 22.09 | 0.89 |
| ElSLib torus D1 | 26.59 | 23.52 | 0.88 |
| ElCLib line parameter | 2.69 | 2.71 | 1.01 |
| ElCLib circle parameter | 20.13 | 19.12 | 0.95 |
| ElCLib ellipse parameter | 22.95 | 22.65 | 0.99 |
| ElCLib hyperbola parameter | 8.83 | 9.03 | 1.02 |
| ElCLib parabola parameter | 2.66 | 2.64 | 0.99 |

Rust is equal or faster on 17 of 18 (sin/cos dominate the surface rows; the gain is the call into the shared library
that Rust inlines away). Trsf multiply is 15% (1.5 ns) slower: same branch chain as OCCT's, not tuned yet.
The cone semi-angle is read from memory on both sides: as a literal, LLVM folded `cos`/`tan` at compile time and the
Rust cone rows looked 2x faster, which would not be a fair comparison.

## Not ported

- `DumpJson` / `InitFromJson` on every class, `gp_GTrsf::GetMat4/SetMat4` and `gp_Trsf::GetMat4/SetMat4`
  (NCollection_Mat4), `gp_Vec2f`/`gp_Vec3f` (NCollection_Vec* typedefs), `gp_VectorWithNullMagnitude` as a separate
  type (it is `Error::VectorWithNullMagnitude`).
- Nothing else in the scope: every public method of the listed classes, ElCLib and ElSLib is ported.

## Gaps and follow-ups

- Degenerate inputs where release OCCT produces NaN/inf rather than throwing are only partly in the goldens
  (quaternion null axis yes, `gp_Pln(A,B,C,D)` all-zero no).
- `Trsf::multiply` is 15% slower than OCCT's; the dispatch could become a match on (form, form).
- The goldens are generated with one seed per oracle; a randomised soak (many seeds) was not run.
- 2D: `Lin2d::from_coefficients` (A²+B² ≈ 0), `Trsf2d::invert` (zero scale) and `Trsf2d::set_values` (null
  determinant) return `Err` where release OCCT gives inf/NaN; those inputs are not in the goldens.
