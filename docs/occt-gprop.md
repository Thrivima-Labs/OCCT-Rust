# occt-gprop: GProp_GProps and BRepGProp (linear, surface and volume properties)

`crates/occt-gprop` ports the global-properties layer of OCCT 8.0.2: `GProp_GProps` / `GProp_PrincipalProps`
and `BRepGProp` (TKTopAlgo/BRepGProp) — the mass, centre of mass, matrix of inertia, principal properties,
static moments and moment / radius of gyration about an axis of a shape's edges, faces or volume. Every result is
checked against OCCT 8.0.2 itself (`oracle/gprop.cpp`, `goldens/gprop.json`): **201,130 values, all bit-identical
(0 ulps)**.

## OCCT files → Rust modules

| OCCT 8.0.2 | Rust |
|---|---|
| GProp_GProps, GProp_PrincipalProps | `gprops.rs` (`GProps`, `PrincipalProps`; `add(item, density)`) |
| BRepGProp.cxx (LinearProperties, SurfaceProperties, VolumeProperties, VolumePropertiesGK, roughBaryCenter, volumePropertiesFaces, shared-solid cache + GPropTransformer, OnlyClosed shells) | `brep_gprop.rs` |
| BRepGProp_Gauss (fixed and adaptive, natural / domain, Sinert / Vinert by point or plane) | `gauss.rs` |
| BRepGProp_Sinert, BRepGProp_Vinert | `inert.rs` |
| BRepGProp_VinertGK, BRepGProp_TFunction, BRepGProp_UFunction | `vinert_gk.rs` |
| — (not a port: volume, or area, centre and inertia in one Gauss–Kronrod pass) | `vinert_full.rs` (`volume_properties_full`, `surface_properties_full`) |
| BRepGProp_Cinert, BRepGProp_EdgeTool | `cinert.rs` |
| BRepGProp_Face | `face.rs` (`GFace`) |
| BRepGProp_Domain | `domain.rs` |
| BRepAdaptor_Curve (+ the Adaptor3d_CurveOnSurface subset degenerated edges need) | `curve_adaptor.rs` (private) |
| GeomAdaptor_Surface (load, EvalD0/EvalD1, BSpline span selection and caches, extrusion/revolution utils), Geom2dAdaptor_Curve | `adaptor.rs` (private) |
| Bnd_Box2d, BndLib_Add2dCurve, GeomBndLib_Curve2d, BRepTools::UVBounds/AddUVBounds | `bnd2d.rs` (private) |

Public API: `linear_properties`, `surface_properties`, `surface_properties_eps`, `volume_properties`,
`volume_properties_eps`, `volume_properties_gk`, `volume_properties_gk_plane`, `volume_properties_full`,
`surface_properties_full`,
`GProps`, `PrincipalProps`;
`face::GFace`, `domain::Domain`, `inert::{Sinert, Vinert, VRef}` and `vinert_gk::VinertGK` for per-face work.
Errors: `Error::{Domain, NotDone, Construction, NullObject, NotImplemented, Gp,
Geom, Bspl}` (Display + std::error::Error).

## Tests and agreement

`tests/gprop.rs` reads each shape from the `.brep` text OCCT wrote (`occt_topo::brep_tools::read`) and, for each,
compares the 33-number record [mass, centre, matrix of inertia, principal moments, radii, axes, static moments,
moment and radius of gyration about (1,2,3)+(0.3,-0.5,0.8)] of:

| key | what | values | 0-ulp |
|---|---|---:|---:|
| lin, lin_skip | LinearProperties (SkipShared off/on) | 2 × 6,369 | all |
| surf, surf_skip | SurfaceProperties | 2 × 6,369 | all |
| surf_eps (+err) | SurfaceProperties, Eps 0.01 and 1e-5 | 12,738 + 386 | all |
| vol, vol_closed, vol_skip | VolumeProperties (default, OnlyClosed, SkipShared) | 3 × 6,369 | all |
| vol_eps (+err) | VolumeProperties Eps 0.01, 1e-5, and 1e-4 with OnlyClosed+SkipShared | 19,107 + 579 | all |
| gk (+err) | VolumePropertiesGK: 4 settings of Eps / IsUseSpan / CGFlag / IFlag, with and without a plane | 25,476 + 772 | all |
| face.pt / .pln / .pt_eps / .pln_eps (+err) | BRepGProp_Vinert per face (first ≤ 6), point or plane reference, fixed and adaptive | 4 × 22,440 + 2 × 680 | all |
| added | GProps(P).Add(vol, 2.5).Add(surf, 0.75) | 6,369 | all |
| **total** | | **201,130** | **201,130 (100%)** |

216 golden shapes (seed `0x6770726f70`, 12 per kind: boxes, located boxes, cylinders (whole, part, reversed),
cones, spheres, tori (whole and part), prisms (planar and curved profiles), revolutions, lofts, B-spline faces
(trimmed and natural), Bezier faces, compounds with shared solids, loose shells): **193 compared, 23 not**:

- 20 cannot be read yet by `occt_topo::brep_tools::read` (pcurves that are 2D B-splines: all 12 `loft`, 6
  `prism_curved2_`, 2 `revol2_`). They pass in OCCT and the code paths they need are the B-spline ones already
  exercised by the B-spline faces; they will be compared as soon as the reader takes 2D B-splines.
- 3 (`prism_raw3/7/11`) are planar faces without stored pcurves; they need `BRep_Tool::CurveOnPlane`.

Run: `cargo test -p occt-gprop --release --test gprop -- --nocapture` (about 27 s). Regenerate:
`make -C oracle bin/gprop && oracle/bin/gprop > goldens/gprop.json` (about 40 s, 5.4 MB).

## Full mass properties in one pass (`volume_properties_full`)

OCCT's `VolumePropertiesGK` with the centre and inertia flags integrates each of the ten values on its own and
stops each loop on an error relative to that value. The first moments and products of inertia cancel across a
face, so those loops run to their limit. The `gk` column below shows it: 1.2 s for a revolved shape, 68 ms for a
sphere. On B-spline faces with a C0 V knot, OCCT's rule also converges on wrong values.
`volume_properties_full(shape, eps, skip_shared)` takes all ten values from the same nodes, measures each error
against its own scale, and splits the outer integral at the knot crossings. See docs/STATUS.md, "Deliberate
departures"; `tests/full_props.rs` checks it on every readable golden shape.

Measured on the readable golden shapes plus two swept bodies, against adaptive Gauss at 1e-12:
- the fixed-order `volume_properties` (OCCT's default `VolumeProperties`) is fast, but it does not control its
  error. A screw-swept body's volume is off by 5.5e-5 of itself (37 ms); `volume_properties_full` gets 4.4e-11
  in 99 ms. A capsule-slotted block: 1.1e-9 in 1.3 ms against 5.3e-11 in 37 ms.
- across the 215 shapes, fixed 60 ms in total against full 215 ms.

Its cost follows the tolerance and the integrand's smoothness, not the knot count: both integrals are split
only at knots of continuity C2 or less, every face may spend its share of the body's error, and B-spline
surfaces are evaluated on their own spans. On brep-bench's `swept/tumbling-torus-full-turn` (44 degree-7
faces, up to 569 × 277 knots) the volume took 53 s and takes 1.2 s at 1e-9 (0.55 s at 1e-7); the fixed rule,
0.5 s, is 9e-6 off there. `surface_properties_full` is the same integration for a shell's area, centre and
inertia: 1.4 s on that body, where `surface_properties_eps` (OCCT's per-value loop) took 35 s.

## Different from OCCT

- `VolumeMemo` integrates a face with a spline between its knots, to 1e-9 of its share. The fixed Gauss orders of
  `BRepGProp::VolumeProperties` were off by up to 2e-3 on a wall that is only once differentiable, more than a small
  round takes away (`crates/occt-bop/tests/sections_across_knots.rs`). It costs up to a few seconds on densely knotted
  faces.
- `volume_properties_full` closes the gaps between the pcurves of a face's boundary at its vertices. Green's theorem
  holds for a closed boundary only, and a gap within the vertex's tolerance counts with the face's whole width.

## Benchmarks

`examples/bench.rs` and `oracle/gprop_bench.cpp` time the same shapes (the golden's, read from their `.brep`
text; the kinds Rust cannot read or compute yet are left out on both sides) with the same workloads, best of 5,
**µs per shape, Rust / OCCT (ratio)**. Both print the same checksum (sum of masses) on every row.

- lin = LinearProperties; surf / vol = fixed Gauss orders; surf_eps / vol_eps = Eps 1e-5 (adaptive);
  gk = VolumePropertiesGK, Eps 1e-6, centre and inertia.

| kind | lin | surf | surf_eps | vol | vol_eps | gk |
|---|---:|---:|---:|---:|---:|---:|
| box | 3.7 / 3.6 (1.01x) | 63.5 / 74.4 (0.85x) | 471.4 / 988.8 (0.48x) | 58.3 / 50.8 (1.15x) | 472.6 / 957.5 (0.49x) | 441.4 / 416.7 (1.06x) |
| cylinder | 2.3 / 2.6 (0.88x) | 73.7 / 92.3 (0.80x) | 287.9 / 548.1 (0.53x) | 77.8 / 72.6 (1.07x) | 289.4 / 529.4 (0.55x) | 701.1 / 693.9 (1.01x) |
| cylinder_part | 4.0 / 4.3 (0.94x) | 104.7 / 125.4 (0.83x) | 297.4 / 688.9 (0.43x) | 106.5 / 95.9 (1.11x) | 295.3 / 687.1 (0.43x) | 371.1 / 361.2 (1.03x) |
| cone | 2.1 / 2.5 (0.85x) | 82.2 / 113.9 (0.72x) | 249.9 / 465.2 (0.54x) | 86.7 / 74.2 (1.17x) | 241.0 / 454.2 (0.53x) | 598.8 / 621.9 (0.96x) |
| sphere | 2.6 / 3.3 (0.81x) | 69.0 / 100.5 (0.69x) | 75.2 / 167.1 (0.45x) | 65.1 / 59.5 (1.09x) | 76.4 / 157.9 (0.48x) | 67,949 / 80,844 (0.84x) |
| sphere_part | 5.2 / 5.9 (0.89x) | 122.8 / 159.5 (0.77x) | 416.1 / 767.2 (0.54x) | 138.1 / 117.8 (1.17x) | 419.2 / 753.1 (0.56x) | 1895.6 / 1963.1 (0.97x) |
| torus | 1.8 / 2.1 (0.86x) | 73.5 / 97.8 (0.75x) | 109.5 / 202.7 (0.54x) | 69.0 / 61.2 (1.13x) | 111.0 / 188.3 (0.59x) | 15,335 / 17,044 (0.90x) |
| torus_part | 2.8 / 3.1 (0.91x) | 86.5 / 112.9 (0.77x) | 342.4 / 586.1 (0.58x) | 92.3 / 78.8 (1.17x) | 344.7 / 580.9 (0.59x) | 8675.1 / 9235.1 (0.94x) |
| prism | 4.5 / 4.4 (1.03x) | 77.9 / 91.1 (0.86x) | 397.0 / 961.9 (0.41x) | 71.8 / 64.9 (1.11x) | 396.8 / 945.9 (0.42x) | 379.3 / 371.8 (1.02x) |
| revol0_ | 5.4 / 5.7 (0.94x) | 221.1 / 280.8 (0.79x) | 346.7 / 757.8 (0.46x) | 218.4 / 193.8 (1.13x) | 347.4 / 731.2 (0.48x) | 1,194,506 / 1,499,831 (0.80x) |
| prism_curved1_ | 5.2 / 5.1 (1.02x) | 124.9 / 168.6 (0.74x) | 336.4 / 788.6 (0.43x) | 128.0 / 135.5 (0.94x) | 336.6 / 772.1 (0.44x) | 891.4 / 1165.8 (0.76x) |
| bsurf_face | 4.0 / 4.8 (0.82x) | 248.9 / 251.5 (0.99x) | 1076.9 / 1181.8 (0.91x) | 101.6 / 99.7 (1.02x) | 1343.3 / 1356.8 (0.99x) | 141,514 / 133,070 (1.06x) |
| bsurf_natural | 0.0 / 0.1 (0.66x) | 20.2 / 20.2 (1.00x) | 135.2 / 219.8 (0.61x) | 19.4 / 17.6 (1.10x) | 135.6 / 211.3 (0.64x) | 137,527 / 128,428 (1.07x) |
| bezier_face | 1.5 / 1.7 (0.87x) | 19.7 / 21.0 (0.94x) | 39.2 / 123.0 (0.32x) | 18.6 / 15.8 (1.18x) | 39.0 / 121.0 (0.32x) | 2403.3 / 2238.2 (1.07x) |
| box_located | 4.4 / 4.1 (1.06x) | 72.0 / 91.4 (0.79x) | 463.4 / 957.6 (0.48x) | 66.3 / 72.5 (0.91x) | 463.0 / 990.7 (0.47x) | 486.2 / 565.5 (0.86x) |
| cylinder_reversed | 2.2 / 2.5 (0.88x) | 70.9 / 89.3 (0.79x) | 275.7 / 549.5 (0.50x) | 74.7 / 73.5 (1.02x) | 280.0 / 529.8 (0.53x) | 715.6 / 733.8 (0.98x) |
| compound_shared | 9.9 / 10.2 (0.97x) | 332.6 / 442.4 (0.75x) | 856.4 / 1653.0 (0.52x) | 86.9 / 77.8 (1.12x) | 232.1 / 476.0 (0.49x) | 34,203 / 38,941 (0.88x) |
| shells | 5.9 / 6.2 (0.94x) | 127.2 / 161.4 (0.79x) | 479.4 / 967.4 (0.50x) | 119.5 / 101.6 (1.18x) | 480.4 / 957.8 (0.50x) | 8560.2 / 9202.2 (0.93x) |
| cone_part | 3.8 / 4.1 (0.93x) | 112.0 / 144.8 (0.77x) | 279.3 / 651.1 (0.43x) | 113.6 / 95.4 (1.19x) | 278.3 / 650.9 (0.43x) | 411.4 / 398.7 (1.03x) |
| revol1_ | 6.4 / 6.9 (0.92x) | 228.0 / 287.0 (0.79x) | 491.4 / 902.9 (0.54x) | 229.0 / 205.2 (1.12x) | 491.2 / 868.8 (0.57x) | 264,512 / 324,872 (0.81x) |

Geometric means of Rust/OCCT: lin 0.91x, surf 0.81x, surf_eps 0.50x, vol 1.10x, vol_eps 0.51x, gk 0.94x.
The adaptive paths are about twice as fast because the port keeps the per-call work vectors and Gauss tables in
plain `Vec`s instead of OCCT's `math_Vector` / `NCollection_Array1` allocations inside the loop; the fixed volume
path is about 10% slower (the surface adaptor dispatch on every point evaluation; not tuned). Run on the same
machine back to back:

    cargo run -p occt-gprop --release --example bench
    make -C oracle bin/gprop_bench && oracle/bin/gprop_bench

## Not ported (gaps)

- **Triangulation paths**: `UseTriangulation = true`, BRepGProp_MeshCinert / MeshProps, faces with only a
  triangulation, edges with only polygons. With the B-Rep read without meshes OCCT skips those edges/faces, and so
  does the port (identical results); asking for the mesh path is not offered.
- **VolumePropertiesGK with OnlyClosed = true** (needs BRepCheck_Shell): `Error::NotImplemented`.
- **Planar faces without stored pcurves** (`BRep_Tool::CurveOnPlane`): `GFace::load_edge` fails for those edges.
- In the private `Adaptor3d_CurveOnSurface` subset (only used for edges with no 3D curve — degenerated edges):
  curves on B-spline/Bezier surfaces whose parameter line is not constant (needs math_FunctionRoots interval
  splitting) and evaluation within PConfusion/10 of the ends on B-spline/extrusion/revolution surfaces
  (`FirstLast` branch) return `NotImplemented`. None of the golden shapes reaches them.
- `BndLib_Add2dCurve` (in `bnd2d.rs`) covers lines (finite), circles, ellipses, B-splines, Bezier curves and
  trimmed curves of those; parabola/hyperbola/offset pcurves → `NotImplemented`.
- `GeomAdaptor_Surface` subset (in `adaptor.rs`): plane, cylinder, cone, sphere, torus, Bezier, B-spline,
  extrusion, revolution, rectangular trim; offset surfaces → `NotImplemented`.

## Follow-ups (for the owners of the finished crates)

1. **occt-topo**: `brep_tools::read` of 2D B-spline / Bezier / parabola pcurves (20 golden shapes waiting), and
   `BRep_Tool::CurveOnPlane` (3 shapes). Once there, `face.rs::load_edge` should call it.
2. **occt-geom**: a committed `GeomAdaptor_Surface`, `Geom2dAdaptor_Curve`, `Adaptor3d_CurveOnSurface`; then
   `adaptor.rs` and `curve_adaptor.rs` here can be replaced (they are written to OCCT's semantics, including
   exact-equality bound snapping and BSpline `LocalD1` at trim spans, so the swap should be bit-neutral).
3. **occt-bnd** (or occt-geom): `Bnd_Box2d` + `BndLib_Add2dCurve` + `BRepTools::UVBounds`, then drop `bnd2d.rs`.
4. **occt-math**: `math_FunctionRoots` would let the curve-on-surface interval split be finished.
