# Plan, rules and status

## Goal
Port OCCT 8.0.2 to Rust layer by layer, bottom up, each layer proven equivalent to OCCT before the next builds on
it, and measured against it for speed. OCCT's modelling stack is ~1.6 M lines (TKernel 128k, TKMath 167k, TKG2d/TKG3d
112k, TKGeomBase 186k, TKGeomAlgo 222k, TKBRep 130k, TKTopAlgo 86k, TKBO+TKBool 231k, TKFillet 98k, TKOffset 48k,
TKShHealing 91k, TKPrim 14k). The first milestone is a verified vertical slice:

| Phase | Crate | OCCT source | Depends on |
|---|---|---|---|
| 1 | occt-gp | TKMath/gp, Precision, ElCLib, ElSLib | - |
| 1 | occt-bspl | TKMath/PLib, BSplCLib, BSplSLib | occt-gp |
| 1 | occt-math | TKMath/math (vectors, matrices, Gauss, LU/SVD, roots, minimisation, Gauss-Legendre) | - |
| 2 | occt-geom | TKG3d/Geom, TKG2d/Geom2d, GeomAdaptor basics | gp, bspl |
| 2 | occt-topo | TKBRep: TopAbs, TopLoc, TopoDS, BRep, TopExp, BRep_Tool | gp, geom |
| 3 | occt-prim + occt-gprop | TKPrim BRepPrim(API) box/cylinder/cone/sphere/torus/prism/revol; GProp/BRepGProp | all above |
| 3 | occt-extrema (+ GeomAdaptor_Surface, Geom2dAdaptor, CurveOnPlane) | ProjLib, GeomProjLib, Extrema, GeomAPI_Project* | gp, math, geom, topo |
| 3 | occt-intana | IntAna, IntAna2d (analytic intersections) | gp, math, geom |
| 3 | occt-int2d | IntRes2d, IntCurve, Geom2dInt, Geom2dAPI_InterCurveCurve | gp, math, geom |
| 3 | occt-convert, occt-bnd | Convert, GeomConvert, Geom2dConvert; Bnd, BndLib, BRepBndLib | gp, bspl, geom, topo |
| later | surface/surface intersection (IntPatch, IntWalk), BOP, fillets, offsets, healing, meshing, HLR, STEP | | |

## How equivalence is proven
- `oracle/<name>.cpp` links the real OCCT 8.0.2 (`make -C oracle`) and prints deterministic cases (inputs and OCCT's
  outputs) as JSON into `goldens/<name>.json`. Doubles are printed `%.17g`, so they parse back to the exact bits.
- `crates/<crate>/tests/*.rs` load them with `occt-testkit` and compare with `Agreement` (ULP distance).
- Target: **0 ulps** (bit-identical). The oracle is built with `-ffp-contract=off` (no FMA), like Rust's default
  arithmetic, so the same operations in the same order give the same bits. Any case above 0 ulps must be explained in
  the crate's doc (e.g. libm differences in sin/cos/atan2) and get the smallest budget that holds.
- Also topology-level checks for shapes (counts, orientation, validity) once those exist; see the validation table
  in the conversation's plan: validity, topology, geometry (volume/area/bbox/inertia), surface Hausdorff, tolerances,
  history, failures.
- Edge cases from OCCT's own behaviour count: degenerate inputs, exceptions (Standard_ConstructionError etc. become
  `Result` errors with the same conditions), and Precision tolerances.

## How speed is measured
- `crates/<crate>/examples/bench.rs` and `oracle/<name>_bench.cpp` time the same operations on the same inputs (same
  case generator, `Rng` in oracle.hxx is splitmix64; port it to Rust for the bench). Report ns/op for both, release
  builds, single thread, best of 5. Record results in the crate's doc.

## Rules for every contributor (agents included)
1. **Own your paths.** Work only in your crate `crates/<crate>/`, `oracle/<name>*.cpp`, `goldens/<name>*.json` and
   `docs/<crate>.md`. Never edit another contributor's crate. The seed types in occt-gp belong to its owner; others use
   them and, if they need a missing method meanwhile, write a private helper in their own crate and note it.
2. **Port faithfully.** Read the OCCT source in `~/Documents/occt-rs-ref/occt-8.0.2/src` and keep its algorithm and
   operation order (that is what makes bits match). Put the OCCT files a module comes from in its header comment. Keep
   OCCT's names recognisable (`gp_Ax2::XDirection` → `Ax2::x_direction`).
3. **Efficient Rust.** Plain `Copy` value types for small geometry, no heap allocation in hot paths, `#[inline]` on
   small methods, slices instead of OCCT's NCollection arrays (keep OCCT's 1-based indexing only where an API needs it,
   and say so). No `unsafe` unless a benchmark shows it matters; then document why it is sound.
4. **Errors**: OCCT exceptions become `Result<_, Error>` (thiserror not required; a plain enum is fine) raised under
   exactly OCCT's conditions.
5. **Tests**: every ported function is covered by golden cases (random plus edge cases). `cargo test --release` must
   pass. `cargo clippy` clean is a plus.
6. **Commit often** to this local repo: `git add <your paths> && git commit -m "<crate>: ..."` (retry if
   `index.lock` is busy: others commit too). Never push. Never touch `~/Documents/graphicad` or anything outside this
   repo, `~/Documents/occt-rs-ref` (read only) and the shared build dir.
7. **Disk**: `/` and `/home` are nearly full. Check `df -h / /home` before big builds; stop and report if `/` has less
   than 3 GB free. Builds share one target dir (.cargo/config.toml); concurrent cargo runs wait for its lock, that is
   normal.
8. **Report** at the end in `docs/<crate>.md`: what is ported (OCCT file → Rust module), what is not, test counts,
   agreement (compared / bit-identical / worst ulps and why), benchmarks (Rust vs OCCT ns/op), known gaps.

## Status
See [STATUS.md](STATUS.md) (kept up to date there). Next work: [ROADMAP.md](ROADMAP.md).
