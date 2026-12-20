# Porting guide: how to port an OCCT package so it matches bit for bit

The playbook that produced the finished crates (4.84 million values bit-identical with OCCT 8.0.2 across gp, math,
B-splines, geometry and topology), with every trap found on the way. Follow it step by step.

## 1. Scope the package

- Find it: `find ~/Documents/occt-rs-ref/occt-8.0.2/src -type d -name <Package>`. List its classes and `.cxx/.hxx/
  .lxx/.gxx/.pxx` files and their sizes.
- Find who calls it (`grep -rl <Package>_ src/`) to rank functions by use. Port what the next layers need first.
- `.gxx` files are generic templates instantiated per type by `.pxx`/`.cxx` wrappers (e.g. IntCurve, Extrema):
  port the template once as a Rust generic or macro, and instantiate it for the same types OCCT does.
- Read the headers' inline code (`.hxx`/`.lxx`): a lot of real logic lives there, and inline code keeps its
  exception checks in release builds (see §4).

## 2. Create the crate

- `crates/occt-<name>/Cargo.toml` and `src/lib.rs` **in one commit**: a member without a lib target breaks the whole
  workspace for everyone.
- Cargo.toml: `version/edition/license/publish.workspace = true`; path dependencies on finished crates;
  `[dev-dependencies] occt-testkit = { path = "../occt-testkit" }` and `serde_json`.
- Module header: the OCCT files it ports, e.g. `//! Port of BSplCLib.cxx, BSplCLib_2.cxx, BSplCLib_CurveComputation.gxx`.

## 3. Port faithfully

- **Same operations in the same order.** Translate expressions literally, including operand order and where OCCT
  accumulates. Don't simplify `a*b - c*d`, don't hoist divisions into multiplications by a reciprocal unless OCCT
  does, don't reorder sums. This is what makes 0 ulps possible.
- **Same branches and tolerances.** Keep OCCT's thresholds (`Precision::Confusion()`, `gp::Resolution()`,
  `RealSmall()`, magic constants), its tie-breaking and its iteration limits.
- **Iterative code** (solvers, extrema, intersections): reproduce every step and stopping test. occt-math compares the
  number of function calls per entry point with OCCT's; do the same for your solvers. That proves the same path,
  not just the same end point.
- **Unrolled special cases** (`Dimension == 3` branches) that compute the same as the general loop can be ported once
  generically, with a macro to instantiate fixed sizes so the compiler unrolls them. Check the operation order is the
  same in both.
- **Quirks and bugs that change results are kept** and documented ("Faithful quirks" in your doc). Examples kept so
  far: `gp_Dir::Mirror(gp_Ax1)` reads Y where Z is meant; `gp_GTrsf::Power(N)` for N < -1; `math_Vector::Invert`'s
  midpoint with a non-1 lower bound; BRep_Builder update rules. Fixing them would break equivalence; a fixed variant
  can be added beside the faithful one, clearly named.
- **Uninitialised or out-of-bounds behaviour in OCCT** cannot be reproduced: choose a sane behaviour, keep those
  inputs out of the goldens, and list them ("OCCT undefined behaviour excluded"). Find them with AddressSanitizer
  (§6).
- Keep names recognisable (ARCHITECTURE.md, Naming).

## 4. Exceptions

- OCCT 8.0.2's release library is built with `-DNo_Exception`: `Standard_*_Raise_if` in `.cxx` files is compiled out;
  checks in headers (inline) and explicit `throw` remain. So release OCCT sometimes returns NaN or garbage where a
  checked build would throw.
- The port returns `Err` under the checked-build conditions (safer), and the doc lists where release OCCT gives NaN.
- In oracles, wrap calls in `try { ... } catch (Standard_Failure&) { "e":1 }`. Where release OCCT would silently
  produce garbage on a check the port keeps, make the oracle test the condition and record `"e":1` explicitly, so
  both sides agree on which cases fail.

## 5. libm and floating point: the traps

| Trap | What happens | Fix |
|---|---|---|
| glibc `sincos` | GCC merges `sin(x)` + `cos(x)` of one argument into glibc `sincos`, which differs from `sin`/`cos` by 1 ulp on ~0.13% of arguments | Call `occt_gp::sin_cos` exactly where OCCT's binary does (check with `objdump -d` on the OCCT library), plain `sin`/`cos` elsewhere. Make the oracle feed angles where the two disagree |
| Rust libm ≠ glibc | e.g. `asinh`, `remainder` differ | Port fdlibm's exact algorithm (occt-gp has `asinh`; occt-geom has `util::remainder`) |
| `long double` | Some OCCT code compares in x87 80-bit (`Geom_BSplineCurve::IsG1`) | Emulate exactly (two-sum comparison, see occt-geom) |
| FMA contraction | C++ may fuse `a*b+c` | The oracle builds with `-ffp-contract=off`; OCCT's libraries were built for baseline x86-64 (no FMA). Never use `mul_add` unless OCCT does |
| JSON parsing | serde_json parses some `%.17g` doubles 1 ulp off without `float_roundtrip` | occt-testkit enables it; don't parse goldens another way |
| `Epsilon(x)`, `nextafter` | Used as tolerances | Reproduce exactly (occt-bspl has `epsilon`, `nextafter_up/down`) |
| Uninitialised buffers | OCCT's `NCollection_LocalArray` is uninitialised; Rust's must be written | Zero only what is needed (occt-bspl clears 32 doubles for small tiers), keep it out of the hot path |

Bit-identity is tied to glibc 2.35's libm, shared by the oracle and the Rust tests on this machine. On another
machine, regenerate the goldens first.

## 6. Write the oracle

- `oracle/<prefix>.cpp` (several files per crate are fine: `<prefix>_<topic>.cpp`), shared helpers in
  `oracle/<prefix>_common.hxx`. Include `oracle.hxx` for `Rng`, `num`, `arr`, `Out`.
- `make -C oracle bin/<name>` builds one; `oracle/bin/<name> > goldens/<name>.json` writes its golden.
  `make -C oracle goldens` rebuilds all (skips `*_bench`).
- **Cases:** a fixed seed, thousands of random cases per function, plus targeted edge cases: zero/near-zero vectors,
  angles at 0, π, 2π and where `sincos` differs, parameters at knots, bounds and seams, periodic wrap, tangency,
  coincidence, coaxial/parallel configurations, values exactly at tolerance thresholds, huge and tiny magnitudes,
  degenerate radii/apexes/poles.
- **Record everything observable:** every output value, discrete results (counts, types, orientations, transitions,
  IsDone flags), throws (`"e":1`), and for solvers the number of calls. Print inputs too, so the test needs no
  generator of its own.
- **Keep goldens small enough to load quickly** (aim for under ~10 MB per file; split by topic). goldens/ is in git.
- **Check OCCT for undefined behaviour:** build the oracle with `-fsanitize=address -g` (pass `CXXFLAGS` to make) and
  run it. Any case ASan flags stays out of the goldens and goes in your doc's exclusions list.

## 7. Write the tests

```rust
use occt_testkit::{golden, f, fa, Agreement};

#[test]
fn circle_d1() {
    let mut agr = Agreement::default();
    for c in golden("geom_curve") {
        if c["op"] != "circle_d1" { continue; }
        let circ = /* build from c["in"] */;
        let r = circ.d1(f(&c["u"]));
        match (r, c.get("e")) {
            (Err(_), Some(_)) => continue,              // both fail: agreed
            (Ok(_), Some(_)) | (Err(_), None) => panic!("error disagreement: {c}"),
            (Ok(v), None) => agr.check_all("d1", &v.flat(), &fa::<6>(&c["out"])),
        }
    }
    agr.assert_within("circle_d1", 0);
}
```

- One `Agreement` per operation, summarised with `--nocapture`. Assert the smallest budget that holds; 0 unless the doc
  explains why not (e.g. a libm function that cannot be matched).
- Count agreed error cases and print them too. Assert something was compared (`Agreement` fails on zero).
- Run tests in release (`cargo test --release`): goldens are large.

## 8. Benchmark

- `oracle/<prefix>_bench.cpp` and `crates/<crate>/examples/bench.rs` run the same operations on the same splitmix64
  inputs (port `Rng` to Rust), single thread, best of 5, and print `name ns/op checksum`.
- Equal checksums prove both computed the same. Record a table (Rust ns, OCCT ns, ratio) in your doc, and note
  machine load: others' builds add noise; rerun when numbers look off. `perf` is disabled on this machine; use timing
  and inspection.
- Speed tips that worked: enum dispatch, `#[inline]` on small methods, stack buffers, no `Vec` in hot loops, slices +
  `zip` for long rows, `split_at_mut` instead of index arithmetic, LTO for cross-crate inlining (`elslib` D2 went from
  0.8x to 1.2x OCCT with LTO).

## 9. Document and hand over

`docs/occt-<crate>.md`, with these sections:

1. Title and one-paragraph summary with the headline numbers.
2. Design notes (if you made a structural decision).
3. **Ported files**: OCCT file → Rust module table.
4. **How bit-identity is kept** (libm calls, order quirks).
5. **Exceptions and the release build** (where `Err` vs OCCT's NaN).
6. **Faithful quirks** kept on purpose.
7. **OCCT undefined behaviour excluded from the goldens** (ASan findings) and what the port does there.
8. **Private helpers** that belong in another crate (follow-ups).
9. **Tests and agreement**: table per golden (cases, values, bit-identical, worst ulps, errors agreed).
10. **Benchmarks**: table with ratio and notes.
11. **Not ported** and **Gaps and follow-ups** (for your crate and others).

Commit, then update [STATUS.md](STATUS.md) with your crate's row (or leave it to the coordinator, who verifies first).

## 10. Coordination traps already hit

- A crate directory without `src/lib.rs` breaks the workspace for everyone: create both at once.
- Builds from a worktree or mirror in the shared target dir make other crates' tests read the copy's goldens. Don't.
  Use a private `CARGO_TARGET_DIR` if you need isolation, and delete it after.
- `git add -A` sweeps up other agents' files: add your own paths only. Retry when `index.lock` is busy.
- Concurrent cargo runs wait on the build-dir lock: that is normal, not a hang.
- Shared files (`Cargo.lock`, `docs/PLAN.md`, `.cargo/config.toml`, `oracle/Makefile`, `oracle/oracle.hxx`,
  `occt-testkit`) belong to the coordinator. Leave `Cargo.lock` changes for the coordinator to commit, or commit only
  its lines for your crate.
- Network drops can kill an agent mid-task: commit often, so a resumed agent continues from git.

## 11. Comparing whole shapes (from occt-shapediff)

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
