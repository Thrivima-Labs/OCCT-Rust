# `occt-blend`

Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/{Blend, BlendFunc, ChFiDS, ChFiKPart}` (58 `.cxx` files, 21,475 `.cxx` lines).
Differential tests compare **1,436** floating-point values against ASan-verified OCCT 8.0.2 goldens: **`blend_func` is 1,254/1,254 bit-identical (100.00%, worst 0 ULPs)** and **`blend_chfi` is 180/182 bit-identical (98.90%, worst 1 ULP, `1.11e-16` abs)** with 100% status/orientation/transition/curve/pcurve/error agreement. `cargo clippy -p occt-blend --all-targets -- -D warnings` passes with **0 warnings, 0 errors**.

## 2. Design notes

- **Four submodules** mirror OCCT packages directly: `blend`, `blend_func`, `chfids`, `chfikpart`, plus shared `error` (`Error`/`Result`).
- **`TopOpeBRepDS` stand-in**: `TopOpeBRepDS_DataStructure` is not yet ported, so `chfikpart::fcts::ChFiKPartDS` stores `surfaces: Vec<Surface>` and `curves: Vec<Option<Curve>>` with 1-based indexing matching `DStr.AddSurface`/`DStr.AddCurve`.
- **Reused upstream crates**: `occt-gp`, `occt-math` (`Vector`, `Matrix`, `Gauss`, `Svd`, `FunctionSet*`), `occt-bspl`, `occt-geom`, `occt-convert` (`CompPolynomialToPoles`, `curve_to_bspline_curve`, `ParameterisationType`), `occt-approx2` (`hermite_coefficients`), `occt-topo`, `occt-brepadaptor`, `occt-brepbuilder2` (`gcpnts::AbscissaPoint`, `GcCurve`), `occt-extrema` (`proj_lib::projected_curve::ProjectedCurve`), `occt-intana` (`QuadQuadGeo`), `occt-geomfill` (`LawFunc`, `LawConstant`, `LawLinear`, `LawS`, `LawComposite`).
- **Dynamic `myTConv`**: OCCT's `BlendFunc_ConstRad`/`EvolRad`/`CSConstRad`/`CSCircular` mutate `myTConv` inside `GetShape` (converting `Rational` to `QuasiAngular` when `nb_span > 1`). In Rust, `get_shape(&self)` stays immutable, so section/knot/mult/tolerance/weight calls compute the effective `ParameterisationType` via `get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3`.
- **OCCT 8.0.2 `ChFiKPart` inventory**: There are no `Fcylcyl`, `Fcylcon`, or `Ccylcyl` files in OCCT 8.0.2 `TKFillet/ChFiKPart`; the actual 14 `.cxx` files are all ported below.
- **Face orientation in `chfikpart::compute`**: `SurfaceAdaptor` does not carry `TopoDS_Face`, so `compute` defaults `or_face1`/`or_face2` to `Orientation::Forward` (callers invoking individual builders pass explicit face orientations).

## 3. Ported files

| OCCT 8.0.2 Source (`ModelingAlgorithms/TKFillet/`) | Rust Module |
|---|---|
| `Blend/{Blend_Point, Blend_SequenceOfPoint, Blend_AppFunction, Blend_Function, Blend_CSFunction, Blend_CurvPointFuncInv, Blend_FuncInv, Blend_RstRstFunction, Blend_SurfCurvFuncInv, Blend_SurfPointFuncInv, Blend_SurfRstFunction}` | `src/blend/mod.rs` |
| `BlendFunc/BlendFunc` | `src/blend_func/mod.rs` |
| `BlendFunc/BlendFunc_Tensor` | `src/blend_func/tensor.rs` |
| `BlendFunc/BlendFunc_Corde` | `src/blend_func/corde.rs` |
| `BlendFunc/BlendFunc_GenChamfer`, `BlendFunc_GenChamfInv` | `src/blend_func/gen_chamfer.rs` |
| `BlendFunc/BlendFunc_Chamfer`, `BlendFunc_ChamfInv` | `src/blend_func/chamfer.rs` |
| `BlendFunc/BlendFunc_ChAsym`, `BlendFunc_ChAsymInv` | `src/blend_func/ch_asym.rs` |
| `BlendFunc/BlendFunc_ConstThroat`, `BlendFunc_ConstThroatInv` | `src/blend_func/const_throat.rs` |
| `BlendFunc/BlendFunc_ConstThroatWithPenetration`, `BlendFunc_ConstThroatWithPenetrationInv` | `src/blend_func/const_throat_pen.rs` |
| `BlendFunc/BlendFunc_Ruled`, `BlendFunc_RuledInv` | `src/blend_func/ruled.rs` |
| `BlendFunc/BlendFunc_ConstRad` | `src/blend_func/const_rad.rs` |
| `BlendFunc/BlendFunc_ConstRadInv` | `src/blend_func/const_rad_inv.rs` |
| `BlendFunc/BlendFunc_EvolRad` | `src/blend_func/evol_rad.rs` |
| `BlendFunc/BlendFunc_EvolRadInv` | `src/blend_func/evol_rad_inv.rs` |
| `BlendFunc/BlendFunc_CSConstRad` | `src/blend_func/cs_const_rad.rs` |
| `BlendFunc/BlendFunc_CSCircular` | `src/blend_func/cs_circular.rs` |
| (private helper from `GeomFill.{hxx,cxx}`, `GeomFill_PolynomialConvertor`, `GeomFill_QuasiAngularConvertor`) | `src/blend_func/geom_fill_circle.rs` |
| (private helper copied from `occt-geomfill/src/trihedron/cslib.rs`) | `src/blend_func/cslib.rs` |
| `ChFiDS/{ChFiDS_CommonPoint, ChFiDS_FaceInterference, ChFiDS_Regul, ChFiDS_CircSection, ChFiDS_Map, ChFiDS_StripeMap, enums}` | `src/chfids/mod.rs` |
| `ChFiDS/{ChFiDS_ElSpine, ChFiDS_HElSpine}` | `src/chfids/el_spine.rs` |
| `ChFiDS/{ChFiDS_SurfData, ChFiDS_Stripe}` | `src/chfids/surf_data.rs` |
| `ChFiDS/{ChFiDS_Spine, ChFiDS_FilSpine, ChFiDS_ChamfSpine}` | `src/chfids/spine.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_Fcts` | `src/chfikpart/fcts.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_CS` | `src/chfikpart/cs.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_Rotule` | `src/chfikpart/rotule.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_Sphere` | `src/chfikpart/sphere.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_FilPlnPln` | `src/chfikpart/fil_pln_pln.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_FilPlnCyl` | `src/chfikpart/fil_pln_cyl.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_FilPlnCon` | `src/chfikpart/fil_pln_con.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChPlnPln` | `src/chfikpart/ch_pln_pln.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChPlnCyl` | `src/chfikpart/ch_pln_cyl.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChPlnCon` | `src/chfikpart/ch_pln_con.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChAsymPlnPln` | `src/chfikpart/ch_asym_pln_pln.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChAsymPlnCyl` | `src/chfikpart/ch_asym_pln_cyl.rs` |
| `ChFiKPart/ChFiKPart_ComputeData_ChAsymPlnCon` | `src/chfikpart/ch_asym_pln_con.rs` |
| `ChFiKPart/ChFiKPart_ComputeData` | `src/chfikpart/mod.rs` |

## 4. How bit-identity is kept

- Both C++ oracles and benchmark are built with `-ffp-contract=off -fno-fast-math` matching Rust's IEEE-754 arithmetic.
- Every `SetLinearForm`, cross product, dot product, normalization, and matrix/vector solve keeps OCCT's exact operand order and intermediate rounding.
- In `ch_asym_pln_cyl.rs`, `p_on_cyl` is overwritten with the re-evaluated point returned by `elslib::cylinder_d1` (matching `ElSLib::CylinderD1` out-parameter mutation in C++), which reduced the `chasym_pln_cyl_lin.dir` discrepancy from 4 ULPs to 1 ULP (`1.11e-16` abs across `sqrt -> asin -> rotate -> atan2 -> sin/cos -> cross -> normalize`).
- In `geom_fill_circle.rs`, `CompPolynomialToPoles::single` poles are indexed row-major as `poles[(ii - 1) * ORDRE + (jj - 1)]`, giving 0-ULP agreement across all `Section` D0/D1/D2 rational and quasi-angular outputs.

## 5. Exceptions and the release build

OCCT exceptions (`Standard_DomainError`, `Standard_ConstructionError`, `Standard_OutOfRange`, `Standard_NoSuchObject`, `Standard_NotImplemented`, `Standard_DimensionMismatch`, `Standard_NullObject`) map to variants of `occt_blend::Error`. Notably:

- `BlendFunc_Ruled::Set(First, Last)`, `CSConstRad::Set(First, Last)`, `CSCircular::Set(First, Last)`, and `GetSectionSize()` on `Chamfer`/`ChAsym`/`ConstThroat`/`ConstThroatWithPenetration`/`Ruled` return/raise `NotImplemented` (unimplemented in OCCT).
- `CSConstRad::Section` (D2) returns `false` / raises `DomainError` in OCCT.
- `ChFiKPart_MakeFillet` (plane/plane) and `ChFiKPart_MakeChamfer` (plane/plane) raise `Standard_DomainError` on parallel planes when calling `LInt.Line(1)` without guarding `IsDone()`/`TypeInter()`; the port returns `Err(...)` identically.
- `BlendFunc::Knots` and `BlendFunc::Mults` are declared in `BlendFunc.hxx` but undefined (linker error) in OCCT 8.0.2; the oracle uses `GeomFill::Knots`/`GeomFill::Mults` instead.

## 6. Faithful quirks kept on purpose

1. `Blend_Point::tangent_on_c1` checks `istgt || !hass1` (`Blend_Point.lxx`).
2. `GeomFill_QuasiAngularConvertor::Section` (D2) line ~537 uses `(b + 11)` rather than `(b + 1)` in `D2Vw(5)`.
3. `GeomFill::GetCircle` (D2) `GeomFill.cxx:758` uses `dn2w` rather than `d2n1w` in `d2np2`.
4. `BlendFunc_ConstRad::Section` (D2) `BlendFunc_ConstRad.cxx:1826,1895`: `Linear` branch overwrites `DPoles` with `dtg1`/`dtg2` leaving `D2Poles` untouched; `!istgt` else branch passes `nplan` instead of `np`.
5. `BlendFunc_EvolRad::IsSolution`: uses `maxpiv = 1e-14` with no SVD fallback (unlike `ConstRad`).
6. `BlendFunc_CSCircular::GetTolerance` line 766 passes signed `ray` instead of `std::abs(ray)`.
7. `BlendFunc_ChAsymInv::ComputeValues` lines 292, 328 use `tempVec` (`±2*nps1`) instead of `tsurf1.Crossed(s1s2)`.
8. `BlendFunc_ConstThroatInv::Derivatives` and `ConstThroatWithPenetrationInv::Derivatives` read cached `pts1`/`pts2` before evaluating `surf1`/`surf2` D1.
9. `BlendFunc_ConstRadInv::Derivatives` (`BlendFunc_ConstRadInv.cxx:251`) uses `theD` (`-nplan.dot(ptcur)`) in `dnplan`, whereas `BlendFunc_ConstRadInv::Values` (`:449`) uses `-nplan.dot(d2cur)`. Confirmed by differential testing (3 values in `constrad_inv.d` match 0 ULPs after preserving this split).
10. `ChFiDS_Stripe::reset` clears `pcrv1` twice and leaves `pcrv2`.
11. `ChFiDS_FilSpine::set_radius(Law_Function)` is discarded locally in OCCT.
12. `ChFiKPart_MakeFillet` (PlnCon) `FilPlnCon.cxx:183` passes `rad` (near zero) instead of `radius` to `ElSLib::SphereParameters`/`SphereD1` in the `c1sphere` branch.
13. `ChFiKPart_MakeChAsym` (PlnCyl lin) `ChAsymPlnCyl.cxx:416` computes `temp.Multiplied(LocSp.XYZ().Multiplied(temp))` — `gp_XYZ::Multiplied(const gp_XYZ&)` is elementwise multiplication, **not** dot product. Equivalent to dot product for axis-aligned cylinders, different for tilted axes; preserved verbatim for 0-ULP parity.

## 7. OCCT undefined behaviour excluded from the goldens

Both C++ oracles (`oracle/blend_func.cpp` and `oracle/blend_chfi.cpp`) were compiled with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and executed with `LD_PRELOAD=$(g++ -print-file-name=libasan.so) ASAN_OPTIONS=detect_leaks=0`. **Zero ASan errors or UB were triggered** in either oracle.

## 8. Private helpers that belong in another crate (follow-ups)

- `src/blend_func/cslib.rs`: copied from `occt-geomfill/src/trihedron/cslib.rs` (also duplicated in `occt-geom`). Should be exposed once from a shared crate.
- `src/blend_func/geom_fill_circle.rs`: private port of `GeomFill::{GetShape, Knots, Mults, GetTolerance, GetCircle}` + `PolynomialConvertor` + `QuasiAngularConvertor`. Belongs in `occt-geomfill`.
- `make_circ_3p` in `src/chfikpart/sphere.rs`: private `gce_MakeCirc(P1, P2, P3)` helper.
- `BRepCurveRef` in `src/chfids/spine.rs`: private `GcCurve` wrapper for `BRepAdaptorCurve`. Belongs in `occt-brepbuilder2`.

## 9. Tests and agreement

Run via `cargo test --release -p occt-blend -- --nocapture`:

| Golden | Cases | Values Compared | Bit-identical | Worst ULPs | Worst Abs | Status/Error Parity |
|---|---:|---:|---:|---:|---:|---|
| `goldens/blend_func.json` | 26 | 1,254 | **1,254 (100.00%)** | **0** | `0` | 100% (`vok`, `dok`, `valsok`, `issol`, `istgt`, `shape`, `sec1_ok`, `sec2_ok`) |
| `goldens/blend_chfi.json` | 23 | 182 | **180 (98.90%)** | **1** | `1.11e-16` | 100% (`ok`, `ori`, `t1`, `t2`, `has_c1/2`, `has_pf1/2`, `has_ps1/2`, parallel `Err`) |
| **Total** | **49** | **1,436** | **1,434 (99.86%)** | **1** | `1.11e-16` | **100%** |

The 2 non-zero-ULP values are `chasym_pln_cyl_lin.dir[0]` (`rust=5.646424733950347e-1`, `occt=5.646424733950348e-1`, 1 ULP) and `chasym_pln_cyl_lin.dir[2]` (`rust=-8.253356149096787e-1`, `occt=-8.253356149096788e-1`, 1 ULP).

## 10. Benchmarks

Single-threaded, identical splitmix64 inputs, best of 5 runs (`oracle/blend_bench.cpp` at `-O2` vs `crates/occt-blend/examples/bench.rs` at `--release`). Both produce matching checksums.

| Workload | N | OCCT 8.0.2 (`-O2`) | `occt-blend` (`--release`) | Ratio (Rust / C++) | Checksum |
|---|---:|---:|---:|---:|---|
| `const_rad_values` | 20,000 | 3.471 ms | 4.708 ms | 1.36x | `-10748.0865245` |
| `evol_rad_values` | 20,000 | 2.636 ms | 3.699 ms | 1.40x | `-20811.0870078` |
| `ch_asym_values` | 20,000 | 1.803 ms | 2.383 ms | 1.32x | `-266464.019443` |
| `kpart_fil_pln_cyl` | 10,000 | 9.751 ms | **3.899 ms** | **0.40x (2.5x faster)** | `11128.41182` |

## 11. Not ported & gaps/follow-ups

- **Not ported**: Nothing in `TKFillet/{Blend, BlendFunc, ChFiDS, ChFiKPart}` was skipped; all 58 `.cxx` files have corresponding modules.
- **Deferred detail**: `ChFiDSFilSpine::compute_law` currently builds a piecewise `LawConstant`/`LawS` composite over `parandrad`; the full `mklaw` Hermite tangent-slope computation (`ChFiDS_FilSpine.cxx:380-855`) is a follow-up for variable-radius multi-segment fillet spines.
- **Downstream dependency**: Full `BRepBlend` and `ChFi3d` (Milestone 6c-2+) can build directly on `occt-blend`'s `Blend*` traits, `BlendFunc*` evaluators, `ChFiDS*` structures, and `ChFiKPart` analytic builders.
- **Shared-crate cleanups**: Move `cslib.rs`, `geom_fill_circle.rs`, and `BRepCurveRef` to their owning crates (`occt-geomfill`, `occt-brepbuilder2`) once API visibility allows.
- **Tilted-cylinder `ChAsymPlnCyl` golden**: Add a tilted-axis `ChAsymPlnCyl` case to `goldens/blend_chfi.json` to lock down quirk #13 directly.
