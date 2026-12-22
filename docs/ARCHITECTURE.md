# Architecture

How the port is organised and the design decisions every new crate must follow. The per-crate reports
(`docs/occt-<crate>.md`) hold the full reasoning; this page is the summary you need to stay consistent.

## Crate graph

Each crate ports one OCCT layer and depends only on crates below it. Arrows point to dependencies.

```
                      occt-testkit (dev-dependency of every crate: goldens + ULP comparison)

occt-gp  ◄── occt-bspl ◄──┐
  ▲  ▲                    │
  │  └──── occt-math      │
  │           ▲           │
  └──────── occt-geom ◄───┘          (Geom, Geom2d, GeomAdaptor_*, Geom2dAdaptor)
               ▲
            occt-topo                (TopAbs, TopLoc, TopoDS, TopExp, TopTools, BRep_*, BRepTools text reader)
               ▲
   ┌───────────┼──────────────┬──────────────┬──────────────┬─────────────┐
occt-prim   occt-gprop   occt-extrema    occt-convert    occt-bnd     occt-intana, occt-int2d
(BRepPrim,  (GProp,      (ProjLib,       (Convert,       (Bnd, BndLib,  (IntAna, IntAna2d;
 BRepSweep)  BRepGProp)   Extrema)        GeomConvert)    BRepBndLib)    IntRes2d, IntCurve, Geom2dInt)
```

OCCT layer → crate: TKMath/gp + Precision + ElCLib/ElSLib → occt-gp; TKMath/math → occt-math; TKMath/PLib,
BSplCLib, BSplSLib → occt-bspl; TKG3d + TKG2d → occt-geom; TKBRep → occt-topo; TKPrim → occt-prim; and so on (STATUS.md
has the full table). New crates follow OCCT's toolkit/package boundaries so the mapping stays obvious.

## Decisions every crate follows

### Values and arithmetic
- Small geometry (`XYZ`, `Pnt`, `Vec3`, `Dir`, `Ax*`, `Trsf`, `Mat`) is plain `Copy` data. No heap in hot paths.
- Arithmetic is done in **OCCT's operation order**, operand order included (`a * b` vs `b * a`, `x * (1/y)` vs
  `x / y`). With the oracle built `-ffp-contract=off` and no FMA on either side, this gives bit-identical results.
- libm: `occt-libm` computes sin, cos, sincos, sinh, cosh and tanh in Rust with the bits of the glibc variants the
  goldens were made with, so they do not depend on the machine. Where OCCT's binary calls `sincos`, the port calls
  `occt_libm::sin_cos`. exp, pow, ln, tan and the inverse functions still come from the system. The only `unsafe` in
  the project calls the FMA build of sin and cos after checking that the processor has it. Where Rust's libm differs from glibc's (e.g. `asinh`), the port uses an exact fdlibm port.
  `long double` comparisons are emulated exactly (two-sum). See the porting guide.

### Errors
- An OCCT exception becomes `Err(Error)` under exactly OCCT's conditions, with the exception kind as the variant
  (`Construction`, `OutOfRange`, `UndefinedDerivative`, ...). Each crate has its own `Error` enum.
- Release OCCT is built with `-DNo_Exception`: `*_Raise_if` checks in `.cxx` files are compiled out, checks in headers
  stay. The port keeps a check where it guards memory safety or OCCT would return NaN/garbage, and documents the
  difference. The goldens record OCCT's real throws (`"e":1`).
- Where OCCT has no checking path, the port has none either (e.g. `Mat::invert`), with a `try_` form beside it.

### Geometry: trait + closed enum + `Arc` (occt-geom)
- Each abstract OCCT class is a trait (`GeomCurve`, `GeomSurface`, `GeomCurve2d`) implemented by every concrete type,
  plus a closed `enum` (`Curve`, `Surface`, `Curve2d`) with one variant per concrete class that implements the same
  trait by `match`. Specialised code uses the concrete type (static dispatch, inlined); general code and topology use
  the enum.
- `Handle(Geom_*)` is `Arc<...>` (`HCurve`, `HSurface`, `HCurve2d`). Wrappers (trimmed, offset, extrusion,
  revolution) hold their basis as `Arc`. Mutation is copy-on-write (`Arc::make_mut`).
- Geometry is immutable once shared and `Send + Sync`. Caches live in adaptors (`GeomAdaptor_*`), which are `Send`
  but not `Sync`, matching OCCT's one-thread-per-adaptor rule.
- Why not `Arc<dyn Trait>`: enum dispatch inlines elementary evaluators (a line D0 is three multiply-adds) and turns
  OCCT's `DynamicType()` checks into exhaustive `match` arms. OCCT's geometry classes form a closed set.
- Adding a geometry kind means adding a variant; the compiler then flags every `match` to update.

### Topology: `Arc` handles, OCCT's identity semantics (occt-topo)
- A shape is `Option<Arc<TShape>> + Location + Orientation`, exactly like `TopoDS_Shape`.
- Identity is the `Arc` pointer: `is_partner` (same TShape), `is_same` (+ location), `is_equal` (+ orientation).
  Shape maps hash pointer + location. Map indices are insertion order, as in OCCT.
- `TShape` keeps flags in an atomic and children in `RwLock<Arc<Vec<Shape>>>`; iterators take a snapshot.
- `Location` is OCCT's shared list of (datum, power) items, with each node caching its cumulative `Trsf`.
- Not an arena, on purpose: OCCT's semantics hang on handle identity and sharing; OCCT 8 itself adds an index-based
  graph (`BRepGraph`) as a separate layer built from TopoDS. If an algorithm needs flat, cache-friendly traversal,
  add such a graph layer on top, as OCCT 8 does; do not change TopoDS.

### Arrays and indexing
- OCCT's NCollection arrays (often 1-based, arbitrary bounds) become slices. Keep OCCT's indexing only where an API
  exposes it (occt-math's `Vector`/`Matrix` support arbitrary lower bounds because callers rely on them), and say so
  in a comment.
- Temporary arrays (`NCollection_LocalArray`) become stack buffers in size tiers; large tiers live in an
  `#[inline(never)]` frame so small cases don't pay for stack probing.

### Callbacks
- OCCT's virtual "function" classes (`math_Function`, `math_FunctionSetWithDerivatives`, ...) are Rust traits.
  Methods OCCT subclasses override inside solvers become closure hooks (`Bfgs::perform_with`).

### Naming
- Keep OCCT names recognisable: `gp_Ax2::XDirection` → `Ax2::x_direction`, `BSplCLib::D1` → `bsplclib::d1`,
  `GeomAdaptor_Curve` → `GeomAdaptorCurve`. Module headers list the OCCT files ported.

## How equivalence is proven

```
oracle/<name>.cpp ──(links OCCT 8.0.2)──► goldens/<name>.json ──► crates/<crate>/tests/*.rs ──► Agreement (ULPs)
```

- Oracles generate deterministic inputs (`Rng` = splitmix64 in `oracle/oracle.hxx`), call OCCT, and print inputs and
  outputs as JSON with `%.17g` doubles (exact round-trip; the test kit enables serde_json `float_roundtrip`).
- Tests rebuild the same objects with the port, compare every value with `occt_testkit::Agreement`, and assert the
  worst ULP distance is within the budget (0 by default). Discrete results (counts, orientations, transitions, error
  cases, even iteration/call counts for solvers) are compared exactly.
- Whole shapes are exchanged through OCCT's `.brep` text format (`occt_topo::brep_tools::read`), so shape-level
  results can be compared structurally.

## How speed is measured

- `crates/<crate>/examples/bench.rs` and `oracle/<name>_bench.cpp` run the same operations on the same splitmix64
  inputs, single-threaded, release builds, best of 5, and print ns/op and a checksum. Equal checksums prove both
  sides computed the same thing. The machine is often shared, so treat differences under ~5–10% as noise and repeat.
