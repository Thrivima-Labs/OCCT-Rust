# occt-rs

A pure-Rust port of **Open CASCADE Technology (OCCT) 8.0.2**, built for exact B-Rep geometric agreement with OCCT, Rust memory safety, low memory footprint, and competitive or faster performance.

## License

`occt-rs` is licensed under the **GNU Lesser General Public License v2.1 only with the Open CASCADE Technology Public License Exception v1.0** (`LGPL-2.1-only WITH OCCT-exception-1.0`), matching Open CASCADE Technology itself. See [LICENSE-LGPL-2.1.txt](LICENSE-LGPL-2.1.txt), [OCCT_LGPL_EXCEPTION.txt](OCCT_LGPL_EXCEPTION.txt), and [NOTICE](NOTICE).

## Workspace Overview (38 Crates)

- **Foundations & Geometry:** `occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-convert`, `occt-bnd`, `occt-gprop`
- **Solvers & Intersections:** `occt-approx`, `occt-approx2`, `occt-extrema`, `occt-extrema2`, `occt-intana`, `occt-int2d`, `occt-intss`, `occt-inttools`, `occt-geomint`, `occt-projapprox`, `occt-geomfill`
- **Topology & Modeling:** `occt-topo`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-prim` (`MakeBox`, `MakeWedge`, `MakeOneAxis`, `MakePrism`, `MakeRevol`), `occt-brepfill` (`ThruSections`), `occt-offset` (`MakeOffsetShape`, `MakeThickSolid`)
- **Booleans & Topology Operations:** `occt-bopds`, `occt-bop` (`Fuse`, `Cut`, `Common` with single-pass multi-tool batching and exact `modified`/`generated`/`is_deleted` history), `occt-classify`, `occt-blend`, `occt-fillet` (`MakeFillet`, `MakeChamfer` including general analytical solid builder)
- **Healing, Analysis, Meshing & HLR:** `occt-check`, `occt-sewing`, `occt-shapeanalysis`, `occt-shapefix`, `occt-shapeupgrade` (`UnifySameDomain`), `occt-mesh` (`IncrementalMesh`), `occt-hlr`, `occt-shapediff`
- **Verification & Isolated Sidecar:** `occt-shadow` — 17-part OCCT 8.0.2 differential regression suite + standalone out-of-process HTTP sidecar (`--serve`, `/health`, `/metrics`, `/shadow/rebuild`, `/worker/rebuild` with per-request watchdog and two-level LRU cache)

## Quick Start

```sh
# Run the full workspace test suite (differential tests against OCCT 8.0.2 goldens)
cargo test --release

# Run the 17-part CAD differential suite
cargo run --release -p occt-shadow -- --suite

# Start the standalone HTTP sidecar
cargo run --release -p occt-shadow -- --serve 0.0.0.0:8090
```

## Documentation

- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — Crate dependency graph and core design decisions
- [docs/STATUS.md](docs/STATUS.md) — Porting progress and crate-level verification status
- [docs/ROADMAP.md](docs/ROADMAP.md) — Milestones and remaining packages
- `docs/occt-<crate>.md` — Per-crate porting reports, OCCT quirks, and benchmarks
