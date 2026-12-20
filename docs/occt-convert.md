# occt-convert: Convert, GeomConvert and Geom2dConvert

`crates/occt-convert` ports OCCT 8.0.2's exact B-spline conversions: TKMath/Convert (conics in every
parametrisation, elementary surfaces, composite Bezier curves, composite polynomials, polynomial grids) and the
Geom-level tools of TKGeomBase/GeomConvert and Geom2dConvert (curve and surface to B-spline, splitting, knot
splitting, B-spline to Bezier pieces, composite curves, composite Bezier surfaces). Every result is checked
against OCCT 8.0.2 itself: **914,906 values, all bit-identical (0 ulps)**, and every OCCT exception matched by an
`Err`.

## OCCT files → Rust modules

| OCCT 8.0.2 | Rust |
|---|---|
| Convert_ConicToBSplineCurve (BuildCosAndSin both forms, every Convert_ParameterisationType: TgtThetaOver2, _1.._4, QuasiAngular, RationalC1, Polynomial), Convert_PolynomialCosAndSin, Convert_CosAndSinEvalFunction, Circle/Ellipse/Hyperbola/Parabola converters | `conic.rs` (`ConicToBSplineCurve::{circle, circle_arc, ellipse, ellipse_arc, hyperbola, parabola}`, `build_cos_and_sin`, `build_cos_and_sin_range`, `build_polynomial_cos_and_sin`) |
| Convert_ElementarySurfaceToBSplineSurface, Cylinder/Cone/Sphere/Torus converters (every constructor) | `elementary.rs` (`ElementarySurfaceToBSplineSurface::{cylinder, cylinder_periodic, cone, cone_periodic, sphere, sphere_trim, sphere_full, torus, torus_trim, torus_full}`) |
| Convert_CompBezierCurvesToBSplineCurve, Convert_CompBezierCurves2dToBSplineCurve2d (the shared template) | `comp_bezier.rs` (`CompBezierCurvesToBSplineCurve<P>`, aliases `…3d`, `CompBezierCurves2dToBSplineCurve2d`) |
| Convert_CompPolynomialToPoles (3 constructors) | `comp_polynomial.rs` |
| Convert_GridPolynomialToPoles (2 constructors; BSplSLib::Interpolate non-rational, private) | `grid_polynomial.rs` |
| GeomConvert.cxx: BSplineCurveBuilder, SplitBSplineCurve (index, parameter), CurveToBSplineCurve | `geom_convert.rs` (`curve_to_bspline_curve`, `split_bspline_curve_knots`, `split_bspline_curve_params`) |
| GeomConvert_1.cxx: SplitBSplineSurface (4 forms), SurfaceToBSplineSurface | `geom_convert.rs` (`split_bspline_surface_{knots, knots_dir, params, params_dir}`, `surface_to_bspline_surface`) |
| GeomConvert_CompCurveToBSplineCurve, GeomConvert_BSplineCurveKnotSplitting, GeomConvert_BSplineSurfaceKnotSplitting, GeomConvert_BSplineCurveToBezierCurve, GeomConvert_BSplineSurfaceToBezierSurface | `geom_convert.rs` |
| GeomConvert_CompBezierSurfacesToBSplineSurface (3 constructors) | `comp_bezier_surfaces.rs` |
| Geom2dConvert.cxx (BSplineCurveBuilder with the mirror of indirect frames, SplitBSplineCurve, CurveToBSplineCurve), Geom2dConvert_CompCurveToBSplineCurve, _BSplineCurveKnotSplitting, _BSplineCurveToBezierCurve | `geom2d_convert.rs` |

Handles become owned values: converters return new `BSplineCurve` / `BSplineSurface` / `BSplineCurve2d` and never
modify their inputs (OCCT raises the degree of the patches passed to CompBezierSurfacesToBSplineSurface in
place; here they are cloned). Arrays are 0-based `Vec`s, surface poles row-major (`nb_v` per U row) like
occt-geom; indexed accessors keep OCCT's 1-based indices.

## libm and constant folding

GCC merges `sin(x)` and `cos(x)` of one argument into glibc `sincos`, which can differ from separate calls in the
last bit. Each Convert function's calls were read from `libTKMath.so` with objdump (e.g. BuildCosAndSin(range):
1 cos, 4 sincos, 2 tan; Sphere(P1,P2,bool): 3 cos, 9 sincos, 1 sin; Torus 5-arg: 4 cos, 10 sincos) and the port
calls `occt_gp::sin_cos` exactly where OCCT's binary calls `sincos`, and lone `sin`/`cos` (`trig.rs`, through
`black_box` so LLVM does not merge them) elsewhere. Constants GCC folds at compile time (`cos(M_PI/3)` in the
periodic forms) come out the same through glibc, as the goldens confirm.

## Behaviour notes (kept as OCCT does them)

- `*_Raise_if` checks are compiled out of release OCCT. Convert keeps them as `Err` (the oracles pre-check the same
  conditions and record them as errors). GeomConvert reaches the elementary converters with ranges a rounding
  error over 2π, where release OCCT simply proceeds; it therefore calls crate-private `*_with(..., checked: false)`
  variants that skip the domain checks but still refuse spans that would overflow OCCT's fixed pole arrays
  (undefined behaviour in OCCT: e.g. `Convert_SphereToBSplineSurface(S, P1, P2, UTrim=false)` with a V range over
  two spans writes past its 7×5 array; that case is excluded from the goldens and returns `Err`).
- GeomConvert_BSplineSurfaceKnotSplitting's V branch stores into the U array when the surface is already smooth
  enough in V; `bspline_surface_knot_splitting` returns the U splits replaced and the V splits `None`.
- `split_bspline_surface_params_dir` with `u_split = false` reverses (or not) in U, checking U periodicity — as
  OCCT does.
- CompBezierSurfacesToBSplineSurface(Beziers, Tolerance, RemoveKnots) tests `multU` in its V loop (so V knots are
  only reduced when the U pass stopped early); where OCCT would loop forever (RemoveVKnot with a negative
  multiplicity succeeds) the port returns `Err(Failure)`.
- Geom2dConvert_CompCurveToBSplineCurve differs from the 3D tool (end poles, squared distances, ratio always
  applied, junction knot removed down to 0) and is ported separately.

## Tests and agreement

`tests/convert.rs` (goldens/convert.json, oracle/convert.cpp, seed 0xc0c0, 9.4 MB), `tests/convert_geom.rs`
(goldens/convert_geom.json from oracle/convert_geom.cpp, seed 0xc0c1, 7.8 MB; goldens/convert_geom_surf.json from
oracle/convert_geom_surf.cpp, seed 0xc0c2, 9.9 MB; the geometry encodings are in oracle/convert_geom.hxx). Each
case is compared value by value with `occt_testkit::Agreement` at 0 ulps; error cases must be errors in both.

| key | what | cases (errors) | values | 0-ulp |
|---|---|---:|---:|---:|
| conic | 4 conics × whole/arc × 8 parametrisations, random frames | 4,000 (604) | 82,437 | all |
| elem | cylinder/cone/sphere/torus, every constructor, direct and indirect frames | 1,500 (128) | 134,174 | all |
| compbez3, compbez2 | composite Bezier curves | 1,600 | 88,268 | all |
| comppoly | CompPolynomialToPoles, 3 constructors | 1,000 (13) | 25,681 | all |
| grid | GridPolynomialToPoles, 2 constructors | 250 | 27,552 | all |
| c2b, c2b2 | CurveToBSplineCurve 3D/2D: lines, conics, Bezier, B-spline (periodic), trimmed or not, 8 parametrisations | 4,000 (331) | 97,570 | all |
| split, split2 | SplitBSplineCurve by knots and by parameters | 1,600 (553) | 30,583 | all |
| ksplit, ksplit2 | B-spline curve knot splitting | 1,000 (7) | 3,199 | all |
| tobez, tobez2 | BSplineCurveToBezierCurve, both constructors | 1,200 (89) | 47,513 | all |
| comp, comp2 | CompCurveToBSplineCurve chains (appended, prepended, reversed, missing) | 800 | 87,730 | all |
| s2b | SurfaceToBSplineSurface: plane, cylinder, cone, sphere, torus, Bezier, B-spline, revolution, extrusion, trimmed or not | 1,400 | 208,822 (s2b, ssplit, sksplit, stobez) | all |
| ssplit | SplitBSplineSurface, 4 forms | 800 (298) | ″ | all |
| sksplit | B-spline surface knot splitting | 300 (1) | ″ | all |
| stobez | BSplineSurfaceToBezierSurface, both constructors | 250 (33) | ″ | all |
| compbs | CompBezierSurfacesToBSplineSurface, 3 constructors, smooth and random patches | 500 (77) | 81,377 | all |
| **total** | | **20,200 (2,134)** | **914,906** | **914,906 (100%)** |

Run: `cargo test -p occt-convert --release` (under 1 s). Regenerate: `make -C oracle bin/convert bin/convert_geom
bin/convert_geom_surf` then `oracle/bin/<name> > goldens/<name>.json` (touch the .cpp after editing a header:
the Makefile only tracks oracle.hxx).

## Benchmarks

`cargo run --release -p occt-convert --example bench` vs `oracle/bin/convert_bench` (same inputs, splitmix64 seed
0xc0b5, best of 5, ns/op; checksums identical on every line):

| op | OCCT | Rust | Rust/OCCT |
|---|---:|---:|---:|
| circle_arc_tgt (Convert_CircleToBSplineCurve) | 184 | 215 | 1.17 |
| circle_arc_polynomial | 3,360 | 3,950 | 1.18 |
| ellipse_arc_quasiangular | 958 | 1,270 | 1.32 |
| hyperbola_arc | 146 | 124 | 0.85 |
| sphere_patch | 361 | 340 | 0.94 |
| torus_full | 378 | 495 | 1.31 |
| comp_bezier_curves (4 cubics) | 667 | 358 | 0.54 |
| curve_to_bspline_circle (GeomConvert) | 678 | 395 | 0.58 |
| surface_to_bspline_cyl (GeomConvert) | 827 | 499 | 0.60 |
| split_bspline_curve | 779 | 770 | 0.99 |
| bspline_to_bezier (20 knots) | 2,061 | 2,343 | 1.14 |
| comp_curve_3 (3 B-splines) | 3,635 | 2,082 | 0.57 |

The quasi-angular, RationalC1 and polynomial forms spend most of their time in `occt_bspl::bsplclib::interpolate`
/ `interpolate_poles` and `trimming_poles` (occt-bspl), and `bspline_to_bezier` in occt-geom's
`increase_multiplicity`; torus_full in the 49 `Pnt::transform` calls.

## Not ported

- GeomConvert::ConcatG1, ConcatC1 (both), C0BSplineToC1BSplineCurve, C0BSplineToArrayOfC1BSplineCurve (both), and
  the Geom2dConvert equivalents: they need BSplCLib::FunctionMultiply, FunctionReparameterise, MergeBSplineKnots
  and Reparametrize (not in occt-bspl), GeomLProp::Continuity and the private Hermit class.
- Approximations: GeomConvert_ApproxCurve / ApproxSurface / Geom2dConvert_ApproxCurve / ApproxArcsSegments
  (AdvApprox). CurveToBSplineCurve of offset curves and SurfaceToBSplineSurface of surfaces OCCT approximates
  (offset surfaces without an equivalent elementary surface, other kinds) return `Error::NotImplemented`.
- GeomConvert_FuncConeLSDist, _FuncCylinderLSDist, _FuncSphereLSDist, GeomConvert_SurfToAnaSurf,
  GeomConvert_CurveToAnaCurve, GeomConvert_Units (analytic recognition; need math minimisers and GeomLib).
- Convert_GridPolynomialToPoles with rational data does not exist in OCCT either (BSplSLib::Interpolate is the
  non-rational one, ported privately).

## Follow-ups for other crates

- occt-bspl: `function_multiply`, `function_reparameterise`, `merge_bspline_knots`, `reparametrize` (BSplCLib) and
  `BSplSLib::Interpolate` (ported privately here in `grid_polynomial.rs`; could move); `interpolate` is the
  hot spot of the slower Convert benchmarks.
- occt-geom: a `GeomLProp::Continuity(C1, C2, u1, u2, …)` port, then ConcatG1/ConcatC1 can land here.
- occt-gp: `XYZ: MulAssign<f64>` would read better than `multiply` in ports (comp_bezier_surfaces.rs).
