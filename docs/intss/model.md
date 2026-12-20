# IntPatch data model: points, lines, polygons, special points, ALine to WLine

The data that every IntPatch algorithm produces and consumes: the intersection point (IntPatch_Point), the four
kinds of intersection line (geometric, analytic, restriction, walking), the 2D polygons that IntPatch_RstInt
intersects, the seam/pole/apex handling of walking lines (IntPatch_SpecialPoints) and the sampling of analytic
lines into walking lines (IntPatch_ALineToWLine). This file also documents the shared test infrastructure
(`oracle/intss_common.hxx`, `crates/occt-intss/tests/common/mod.rs`) that the other intss topics use.

## Ported files and Rust modules

| OCCT | Rust (`crates/occt-intss/src/intpatch/`) |
|---|---|
| IntPatch_Point | `point.rs`: `Point`, `same_arc`, `same_vertex` |
| IntPatch_IType, IntPatch_Line, IntPatch_PointLine (incl. CurvatureRadiusOfIntersLine) | `line.rs`: `IType`, `LineTrans`, `LineBase`, `Line`, `curvature_radius_of_inters_line` |
| IntPatch_GLine | `gline.rs`: `GLine` |
| IntPatch_ALine | `aline.rs`: `ALine` |
| IntPatch_RLine | `rline.rs`: `RLine` |
| IntPatch_WLine | `wline.rs`: `WLine`, `WLType`, `same_vtx_rst` |
| Intf_Polygon2d, IntPatch_Polygo, IntPatch_PolyLine, IntPatch_PolyArc | `poly.rs`: traits `Polygon2d`, `Polygo`; `PolyLine<'a>`, `PolyArc` |
| IntPatch_SpecPntType, IntPatch_SpecialPoints | `special_points.rs`: `SpecPntType` and free functions |
| IntPatch_ALineToWLine | `aline_to_wline.rs`: `ALineToWLine<'a>` |

## Public API

```rust
// Lines: OCCT's Handle(IntPatch_Line) tree as an enum; Deref to LineBase (type, tangency, transitions, isos).
pub enum Line { G(GLine), A(ALine), R(RLine), W(WLine) }
impl Line {
    fn nb_vertex(&self) -> i32; fn vertex(&self, i: i32) -> &Point; fn vertex_mut(&mut self, i: i32) -> &mut Point;
    fn first_point(&self) -> Result<&Point>; fn last_point(&self) -> Result<&Point>;
    fn compute_vertex_parameters(&mut self, tol: f64) -> Result<()>;
    fn nb_pnts(&self) -> i32; fn point(&self, i: i32) -> &PntOn2S;          // point lines
    fn as_gline / as_aline / as_rline / as_wline (+ _mut) -> Option<..>;
}
LineTrans::{Trans(TypeTrans, TypeTrans), Situ(Situation, Situation), Undecided} // the three IntPatch_Line constructors
GLine::from_lin / from_circ / from_elips / from_parab / from_hypr(&conic, tang, LineTrans) -> Result<GLine>
ALine::new(&occt_intana::Curve, tang, LineTrans); .value(t)?, .d1(t)? -> (Pnt, Option<Vec3>), .find_parameter(&p)?
RLine::new(tang, LineTrans); .add(LineOn2S), .set_arc_on_s1(Option<HCurve2d>), .add_vertex(&p, prepend)
WLine::new(LineOn2S, tang, LineTrans); .add_vertex(&p, prepend), .set_period(..), .set_creating_way_info(WLType),
    .set_arc_on_s1/2, .enable_purging, .insert_vertex_before, .remove_vertex(i)?, .is_out_box(&mut self, ..)
Point::new(); set_value_tol(&p, tol, tangent), set_parameters(u1, v1, u2, v2), set_parameter(t),
    set_vertex(first, Option<Arc<HVertex>>), set_arc(first, Option<HCurve2d>, prm, tline, tarc), set_pnt_on_2s;
    checked accessors (vertex_on_s1, arc_on_s1, transition_on_s1, parameter_on_arc1, ...) -> Result (Domain)
curvature_radius_of_inters_line(&Surface, &Surface, &PntOn2S) -> Result<f64>

// Polygons (IntPatch_RstInt): PolyLine borrows the line it follows.
PolyLine::new() / with_deflection(d); .set_wline(on_first, &'a WLine)? / .set_rline(on_first, &'a RLine)?; .reset_error()
PolyArc::new(&HCurve2d, nb_sample, pfirst, plast, &BndBox2d other_box) -> Result<PolyArc>; .parameter(i), .set_offset(x, y)
trait Polygon2d { bounding, closed, deflection_over_estimation, nb_segments, segment(i) -> (Pnt2d, Pnt2d) }
trait Polygo: Polygon2d { error, nb_points, point(i) }

// Special points (results are Option: None where OCCT returns false).
add_cross_uv_iso_point(q, p, &ref_pt, tol, reversed) -> Result<Option<PntOn2S>>
add_point_on_u_or_v_iso(q, p, &ref_pt, is_u, iso, &toler, &init, &inf, &sup, reversed) -> Result<Option<PntOn2S>>
add_singular_pole(q, p, &pt_iso, &mut vertex, reversed, req_ref_check) -> Result<Option<PntOn2S>>
continue_after_special_point(q, p, &ref_pt, SpecPntType, tol2d, &mut new_point, reversed) -> Result<bool>
adjust_point_and_vertex(&ref_pt, &[f64; 4], &mut new_point, Option<&mut Point>)
process_sphere / process_cone / get_tangent_to_int_line_for_cone   // OCCT's protected statics, public here

// ALine -> WLine
ALineToWLine::new(&s1, &s2, nb_points /* 200 */)?; set_tol3d / set_tol_transition / set_tol_open_domain;
    .make_wline(&mut ALine, &mut Vec<Line>)?; .make_wline_range(&mut ALine, f, l, &mut Vec<Line>)?
```

## Design notes

- Handle polymorphism becomes `enum Line`; the common IntPatch_Line data is `LineBase`, reached by Deref from every
  line type (`deref_base!`). Handle identity of arcs and domain vertices is `Arc::ptr_eq` (`same_arc`,
  `same_vertex`, null equal to null). Null handles are `Option`s.
- NCollection_Sequence becomes `Vec` with 1-based accessors. LineOn2S is owned by its RLine/WLine (OCCT shares it
  by handle; nothing in IntPatch relies on the sharing).
- `PolyLine` borrows the `WLine`/`RLine` (OCCT keeps a handle). `Polygo` is a trait because IntPatch_RstInt and
  Intf_InterferencePolygon2d work on either polygon.
- `make_wline` takes `&mut ALine`: OCCT unifies the vertex tolerances through `ChangeVertex` on a const handle.
- The `for(; !isLast; aParameter += aStep)` loop of MakeWLine, whose `continue`s still step, is a labelled block
  inside a `while` (`break 'body` = continue, `break 'steps` = break).

## How bit-identity is kept

Faithful operation order everywhere, `-ffp-contract=off` oracles, the same constructors fed the same raw inputs
(axes are printed as their raw `gp_Ax3(P, N, Vx)` arguments and rebuilt with the same constructors). The goldens
hold recipes (surfaces, line, vertices, edit script) that the Rust tests replay call by call.

## Exceptions vs release OCCT

- Accessors with an inline `throw` (Point::VertexOnS1 ..., LineBase::SituationS1 unless Touch, GLine::Line() on a
  circle, ...) return `Err(Domain)`; RLine::NbPnts/Point without a polygon `Err(Domain)`; Remove/RemoveVertex out
  of range `Err(OutOfRange)` (explicit throws in OCCT, agreed in the goldens).
- AddSingularPole on a non-sphere/cone: `Err(TypeMismatch)` (explicit throw, 78 cases agreed).
- PolyArc::new: `Err(Construction)` for infinite bounds, NbSample <= 1 or a void box (OCCT throws; 417 agreed).
- WLine::ComputeVertexParameters: `Err(OutOfRange)` where release OCCT reads out of bounds (a vertex parameter
  beyond the line's points, an empty line). PolyLine::set_wline with fewer than 2 points: `Err(OutOfRange)`.
- Release OCCT has no null check in gp_Dir2d(gp_Vec2d) (CorrectEndPoint) and gp_Vec2d::Normalize (ProcessSphere):
  the port divides by the (possibly zero) magnitude as OCCT does.
- Errors of surfaces/curves evaluations propagate with `?` (OCCT would throw).

## Faithful quirks

- GLine::Replace appends and ignores the index. GLine::ComputeVertexParameters tests IsVertexOnS1 in the S2 filter.
- ALine::ComputeVertexParameters: the dead else branch of the periodic block is left out (it tests the opposite of
  its own condition); end-vertex removal decrements indl only.
- RLine: ParamInf/ParamSup are never set (SetParamOnS1/S2 are declared, not defined); exact parameter equality.
- WLine::ComputeVertexParameters: the `encoreunefois` reset with the stale nbvtx, Tol updated only in the S1 filter,
  the `j != 1` test where `j != i` is meant.
- PolyLine::Point pushes the WLine end points out by 1e-7 of their last segment.
- MakeWLine: an unchecked vertex behind the current parameter (unsorted vertices, or a range starting after a
  vertex) makes it step at its 1e-5 floor to the end (hundreds of thousands of points); the generator avoids it.

## OCCT UB excluded from the goldens

- InsertVertexBefore with an index < 1 (NCollection_Sequence::InsertBefore out of range): generator uses k >= 1.
- FirstPoint/LastPoint/Vertex with indices out of range: the oracle catches the header check (compiled without
  No_Exception) and records -1; the port's `first_last_indices` gives the raw indices.
- Vertex parameters beyond NbPnts in WLine::ComputeVertexParameters: kept below npts - duplicates.

## Private helpers that belong elsewhere

- `special_points.rs` has a private Extrema_GenLocateExtPS (normal criterion, FuncPSNorm) copied from
  occt-extrema2, which occt-intss does not depend on (walk has another copy in `intwalk/pwalking_extrema.rs`).
  Follow-up: add `occt-extrema2` to occt-intss's dependencies and use `GenLocateExtPS` from there.
- IsPointOnSurface uses occt-extrema's `ExtPS`, which takes a `GeomAdaptorSurface`: a `Transformed` adaptor
  (BRepAdaptor) gives `Err(NotImplemented)` there, as do surfaces of extrusion/revolution (no Extrema_ExtPExtS /
  ExtPRevS port).

## Shared test infrastructure

`oracle/intss_common.hxx` (namespace `iss`):

- `Surf {geom, adaptor, tool, json, kind}`; builders `plane, cylinder, cone, sphere, torus(AxIn, ...)`,
  `bspline(r, bnd)`, `bezier(r, bnd)`, `randomSurf(r, kind 0..6, trimmed)`; `AxIn` (raw gp_Ax3 inputs + YReverse),
  `randomAx(r, spread)`.
- Surface JSON: `{"k":"pln"|"cyl"|"con"|"sph"|"tor","ax":[p3,n3,x3,ind],"r","ang","r2"}`,
  `{"k":"bsp","nu","nv","ud","vd","up","p","w"?,"uk","um","vk","vm"}`, `{"k":"bez","nu","nv","p","w"?}`, optional
  `"b":[u1,u2,v1,v2]` (trimmed adaptor, tolerances 0).
- `iss::line(L, tool1, tool2)`: `{"type","tg","t1","t2","s1","s2","iso"}` + GLine `"geom"` (`"r"`), ALine
  `"first"/"last"` `[param, included]`, RLine `"a1","a2","pr1","pr2","pts"?`, WLine
  `"per","a1","a2","way","purge","pts"` (7 numbers per point: x, y, z, u1, v1, u2, v2), then `"fi","li"` (1-based
  first/last vertex, 0 none, -1 out of range) and `"vtx"`.
- `iss::point(P, tool1, tool2)`: `{"p":[x,y,z,u1,v1,u2,v2],"par","tol","tg","mu","s1","s2"}`, each side
  `{"on","vx","arc","pa","tl","ta","hv"}`; a transition is `[type, tangent, situation, opposite]`; arcs are 0-based
  indices in the tool's order (-1 null, -2 not one of the tool's arcs).

`crates/occt-intss/tests/common/mod.rs` (mirrors it): `surface(&Value) -> SurfaceAdaptor`, `geom_surface`, `ax3`,
`pnt`, `arc(&TopolTool, k)`, `transition`, `situation`, `type_trans`, `line_on_2s(&[f64])`; dumps `point_json`,
`line_json` (same format); `compare_json(port, occt, path, &mut Agreement, &mut bad)` (exact; discrete keys must
be equal, numbers go to the Agreement), `compare_line(l, occt, t1, t2, agr)`; tolerance mode for where bit-identity
breaks: `compare_line_tol(l, occt) -> TolReport {same_counts, max_vertex_dist, max_point_dist, max_param_diff}`.

## Tests and agreement

| golden (oracle) | cases | values compared | bit-identical | worst ulps | errors agreed |
|---|---|---|---|---|---|
| intss_model: Point | 300 | 9,950 | 100% | 0 | |
| intss_model: GLine (+ edit scripts, ComputeVertexParameters) | 900 | 42,600 | 100% | 0 | 0 |
| intss_model: ALine (+ scripts) | 500 | 28,827 | 100% | 0 | 0 |
| intss_model: ALine Value/D1/FindParameter | 500 | 24,307 | 100% | 0 | 500 (out of domain) |
| intss_model: CurvatureRadiusOfIntersLine | 300 | 1,800 | 100% | 0 | |
| intss_model_pl: RLine (+ scripts) | 600 | 51,526 | 100% | 0 | 40 |
| intss_model_pl: WLine (+ scripts, 3,600 box queries equal) | 900 | 109,182 | 100% | 0 | 59 |
| intss_model_poly: PolyLine | 1,500 | 53,096 | 100% | 0 | |
| intss_model_poly: PolyArc (+ SetOffset) | 2,000 | 185,868 | 100% | 0 | 417 |
| intss_model_sp: SpecialPoints (adjust 600, tancone 600, psph 500, pcone 500, cross 600, uviso 600, pole 800, cont 600) | 4,800 | 27,650 | 100% | 0 | 78 |
| intss_model_a2w: ALineToWLine (1,519 walking lines, 932,389 points, sampled) | 600 | 477,570 | 100% | 0 | 0 |

The ALineToWLine cases pass through 43 poles/apices, 1,918 seam vertices, 825 continuations after special points,
50 jumps and 39 end corrections. `oracle/intss_model_asan.sh`: all five oracle runs ASan clean, outputs equal to
the goldens.

## Not ported

- IntPatch_WLine/RLine Dump; IntPatch_ALineToWLine's debug output.
- The torus branch of IsPoleOrSeam (AddCrossUVIsoPoint) is ported and tested directly but not reached by the
  ALineToWLine golden (IntAna_IntQuadQuad has no torus).

## Follow-ups

- Depend on occt-extrema2 and drop the private Extrema_GenLocateExtPS copy (see above).
- ExtPS on Transformed/extrusion/revolution adaptors for IsPointOnSurface.
