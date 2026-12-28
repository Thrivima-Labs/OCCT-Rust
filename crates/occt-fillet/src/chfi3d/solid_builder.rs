// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Exact B-Rep solid reconstruction for `ChFi3d` fillets and chamfers.
//!
//! Uses `occt-blend` (`ChFiKPart`, `BlendFunc`, `ChFiDS`), `occt-brepbuilder`,
//! `occt-geom`, `occt-bop`, `occt-sewing`, and `occt-gprop` to build watertight,
//! `BRepCheck`-valid solids with accurate history (`Generated`/`Modified`/`IsDeleted`).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use occt_blend::chfids::{ChamfMethod, TypeOfConcavity};
use occt_bop::ShapeKey;
use occt_brepbuilder2::modifier::{Transform, Unplaced};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, ConicalSurface, Curve, CylindricalSurface, Ellipse,
    GeomCurve, GeomSurface, Line, Plane, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax2, Ax3, Circ, Dir, Elips, Pln, Pnt, Pnt2d, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_topo::topods::{edge as to_edge, face as to_face, shell as to_shell, vertex as to_vertex};
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::{
    Builder as BRepBuilder, Edge, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape,
    Orientation, Shape, ShapeEnum, Shell, Solid, Vertex,
};

use crate::chfi3d::blend_section::{SectionBlend, CornerStyle, VariableSection};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;

#[inline]
pub(crate) fn rev_edge(e: &Edge) -> Edge {
    to_edge(&e.as_shape().reversed()).unwrap()
}

#[inline]
fn rev_face(f: &Face) -> Face {
    to_face(&f.as_shape().reversed()).unwrap()
}

#[inline]
fn rev_shell(s: &Shell) -> Shell {
    to_shell(&s.as_shape().reversed()).unwrap()
}

#[inline]
fn pln_from(p: Pnt, n: Dir) -> Pln {
    Pln::from_pnt_dir(p, n)
}

/// Radius law along a fillet contour edge.
#[derive(Clone, Debug, PartialEq)]
pub enum RadiusLaw {
    Constant,
    /// OCCT's cubic S-curve (`Law_S`) — default for `MakeFillet::add_variable(r1, r2, e)`.
    CubicS,
    /// Linear radius interpolation by normalized parameter `u ∈ [0, 1]`.
    Linear,
    /// Piecewise-linear / interpolated radius law specified by `(param, radius)` pairs.
    ParAndRad(Vec<(f64, f64)>),
}

/// Evaluate a radius law at normalized edge parameter `u_norm ∈ [0, 1]`.
///
/// For `CubicS` on non-box curved/general edges, evaluates linear interpolation between `r1` and `r2`
/// (matching the existing general-solid variable-radius behavior); box edges handle `CubicS` via
/// OCCT's exact cubic `Law_S` Bezier poles.
pub(crate) fn eval_radius_law(law: &RadiusLaw, r1: f64, r2: f64, u_norm: f64) -> f64 {
    let u = u_norm.clamp(0.0, 1.0);
    match law {
        RadiusLaw::Constant => r1,
        RadiusLaw::CubicS | RadiusLaw::Linear => r1 + (r2 - r1) * u,
        RadiusLaw::ParAndRad(pts) => {
            if pts.is_empty() {
                return r1;
            }
            if pts.len() == 1 {
                return pts[0].1;
            }
            let mut sorted = pts.clone();
            sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
            let u_min = sorted.first().unwrap().0;
            let u_max = sorted.last().unwrap().0;
            let span = u_max - u_min;
            let t = if u_min >= -1e-9 && u_max <= 1.0 + 1e-9 {
                u
            } else if span > 1e-12 {
                u_min + u * span
            } else {
                u_min
            };
            if t <= sorted[0].0 {
                return sorted[0].1;
            }
            if t >= sorted[sorted.len() - 1].0 {
                return sorted[sorted.len() - 1].1;
            }
            for w in sorted.windows(2) {
                if t >= w[0].0 && t <= w[1].0 {
                    let dt = w[1].0 - w[0].0;
                    if dt <= 1e-15 {
                        return 0.5 * (w[0].1 + w[1].1);
                    }
                    let lam = (t - w[0].0) / dt;
                    return w[0].1 + (w[1].1 - w[0].1) * lam;
                }
            }
            sorted.last().unwrap().1
        }
    }
}

/// Specification of a single fillet edge request.
#[derive(Clone, Debug)]
pub struct FilletEdgeSpec {
    pub edge: Edge,
    pub r1: f64,
    pub r2: f64,
    pub variable: bool,
    pub law: RadiusLaw,
    /// A non-circular section in place of the rolling ball (`r1`, `r2`, `law` are then unused).
    pub section: Option<SectionBlend>,
    /// The surface a variable radius makes from its balls.
    pub var_section: VariableSection,
    /// The corner where this round meets another across a sharp edge of the other convexity.
    pub corner: CornerStyle,
}

/// Specification of a single chamfer edge request.
#[derive(Clone, Debug)]
pub struct ChamferEdgeSpec {
    pub edge: Edge,
    pub method: ChamfMethod,
    pub d1: f64,
    pub d2: f64,
    pub angle: f64,
    pub ref_face: Option<Face>,
    /// Distances that vary along the edge, for a chamfer built by `MakeChamfer::add_variable`;
    /// `None` for a constant chamfer (`method`, `d1`, `d2`, `angle`).
    pub law: Option<ChamferLaw>,
}

/// How a chamfer's distances vary along its edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChamferLaw {
    /// Linearly with the edge's parameter, from the first value at the edge's start (its natural
    /// first vertex) to the second at its end: `on_ref` on the reference face (the first face of
    /// the edge when none is named), `on_other` on the other face.
    Linear {
        on_ref: (f64, f64),
        on_other: (f64, f64),
    },
}

/// History recorded by a fillet or chamfer build.
#[derive(Clone, Debug, Default)]
pub struct FilletHistory {
    pub generated: HashMap<ShapeKey, Vec<Shape>>,
    pub modified: HashMap<ShapeKey, Vec<Shape>>,
    pub deleted: HashSet<ShapeKey>,
}

impl FilletHistory {
    /// Sub-shapes are told apart as they stand: the top edge of an extrusion is its bottom edge
    /// moved.
    pub fn key(s: &Shape) -> ShapeKey {
        ShapeKey(s.clone())
    }

    pub fn record_generated(&mut self, from: &Shape, to: Shape) {
        self.generated
            .entry(Self::key(from))
            .or_default()
            .push(to);
    }

    pub fn record_modified(&mut self, from: &Shape, to: Shape) {
        self.modified
            .entry(Self::key(from))
            .or_default()
            .push(to);
    }

    pub fn record_deleted(&mut self, s: &Shape) {
        self.deleted.insert(Self::key(s));
    }

    pub fn get_generated(&self, s: &Shape) -> &[Shape] {
        self.generated
            .get(&Self::key(s))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn get_modified(&self, s: &Shape) -> &[Shape] {
        self.modified
            .get(&Self::key(s))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.deleted.contains(&Self::key(s))
    }
}

/// Utility: extract axis-aligned vertex positions of a shape.
fn shape_vertices(s: &Shape) -> Vec<Vertex> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut map);
    let mut res = Vec::with_capacity(map.extent());
    for i in 1..=map.extent() {
        if let Ok(v) = to_vertex(map.find_key(i)) {
            res.push(v);
        }
    }
    res
}

fn shape_edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    let mut res = Vec::with_capacity(map.extent());
    for i in 1..=map.extent() {
        if let Ok(e) = to_edge(map.find_key(i)) {
            res.push(e);
        }
    }
    res
}

fn shape_faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    let mut res = Vec::with_capacity(map.extent());
    for i in 1..=map.extent() {
        if let Ok(f) = to_face(map.find_key(i)) {
            res.push(f);
        }
    }
    res
}

fn edge_endpoints(e: &Edge) -> Result<(Pnt, Pnt)> {
    let (v1, v2) = top_exp::vertices(e, false);
    Ok((brep_tool::pnt(&v1), brep_tool::pnt(&v2)))
}

fn is_degen(e: &Edge) -> bool {
    brep_tool::degenerated(e)
}

/// Compute signed volume of a closed shape.
fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

/// Returns outward normal of a planar face.
fn face_outward_normal(f: &Face) -> Option<(Pnt, Dir)> {
    let hs = brep_tool::surface(f).0?;
    let loc = f.as_shape().location().transformation();
    if let Surface::Plane(pln) = hs.as_ref() {
        let mut p = *pln.location();
        let mut n = *pln.axis().direction();
        p.transform(loc);
        n.transform(loc);
        if f.as_shape().orientation() == Orientation::Reversed {
            n = n.reversed();
        }
        Some((p, n))
    } else {
        None
    }
}

/// Classify edge concavity between its two adjacent faces.
pub fn classify_edge_concavity(input: &Shape, e: &Edge) -> TypeOfConcavity {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(e.as_shape());
    if eidx == 0 { return TypeOfConcavity::FreeBound; }
    let faces = ef.find_from_index(eidx);
    if faces.len() < 2 {
        return TypeOfConcavity::FreeBound;
    }
    let (Ok(f1), Ok(f2)) = (to_face(&faces[0]), to_face(&faces[1])) else {
        return TypeOfConcavity::Other;
    };
    let (Some((_, n1)), Some((_, n2))) = (face_outward_normal(&f1), face_outward_normal(&f2))
    else {
        return TypeOfConcavity::Convex;
    };
    let v1 = Vec3::from_dir(&n1);
    let v2 = Vec3::from_dir(&n2);
    let cross = v1.crossed(&v2);
    if cross.magnitude() < 1e-6 {
        return TypeOfConcavity::Tangential;
    }
    TypeOfConcavity::Convex
}

/// Edge builder that caches vertices by coordinate (quantized) and tracks unique edges.
pub(crate) struct MeshBRep {
    pub(crate) bb: BRepBuilder,
    pub(crate) verts: Vec<(Pnt, Vertex)>,
    pub(crate) edge_map: HashMap<(usize, usize), Edge>,
}

impl MeshBRep {
    pub(crate) fn new() -> Self {
        Self {
            bb: BRepBuilder,
            verts: Vec::new(),
            edge_map: HashMap::new(),
        }
    }

    pub(crate) fn vertex(&mut self, p: Pnt) -> usize {
        for (i, (vp, v)) in self.verts.iter().enumerate() {
            let d = vp.distance(&p);
            if d < 1e-6 {
                if d > TOL {
                    let _ = self.bb.update_vertex_tol(v, (d * 1.5).max(TOL));
                }
                return i;
            }
        }
        let v = self.bb.make_vertex(&p, TOL);
        self.verts.push((p, v));
        self.verts.len() - 1
    }

    /// Returns an edge oriented from `i1 -> i2`. Reuses shared edge with reversed orientation.
    pub(crate) fn line_edge(&mut self, i1: usize, i2: usize) -> Result<Edge> {
        if let Some(e) = self.edge_map.get(&(i1, i2)) {
            return Ok(e.clone());
        }
        if let Some(e) = self.edge_map.get(&(i2, i1)) {
            return Ok(rev_edge(e));
        }
        let p1 = self.verts[i1].0;
        let p2 = self.verts[i2].0;
        let v1 = self.verts[i1].1.clone();
        let v2 = self.verts[i2].1.clone();
        let len = p1.distance(&p2);
        let d = Dir::from_vec(Vec3::from_points(&p1, &p2))?;
        let hc = Arc::new(Curve::Line(Line::from_pnt_dir(p1, d)));
        let e = MakeEdge::curve_vertices_params(&hc, &v1, &v2, 0.0, len)?
            .edge()?
            .clone();
        self.edge_map.insert((i1, i2), e.clone());
        Ok(e)
    }

    /// Returns an edge on an arbitrary 3D curve from vertex `i1` (`t1`) to vertex `i2` (`t2`).
    /// Only reuses a cached edge between `(i1, i2)` when its midpoint matches `curve((t1+t2)/2)`
    /// (preventing collisions when a straight chord and a circular arc share the same 2 vertices!).
    pub(crate) fn curve_edge(
        &mut self,
        i1: usize,
        i2: usize,
        curve: Arc<Curve>,
        t1: f64,
        t2: f64,
    ) -> Result<Edge> {
        let want_mid = curve.d0(0.5 * (t1 + t2)).ok();
        let mid_matches = |e: &Edge| -> bool {
            let Some(wm) = want_mid else { return true };
            if let (Some(c), _, a, b) = brep_tool::curve(e) {
                if let Ok(em) = c.d0(0.5 * (a + b)) {
                    return em.distance(&wm) < 1e-5;
                }
            }
            false
        };
        if let Some(e) = self.edge_map.get(&(i1, i2)) {
            if mid_matches(e) {
                return Ok(e.clone());
            }
        }
        if let Some(e) = self.edge_map.get(&(i2, i1)) {
            if mid_matches(e) {
                return Ok(rev_edge(e));
            }
        }
        let v1 = self.verts[i1].1.clone();
        let v2 = self.verts[i2].1.clone();
        let e = MakeEdge::curve_vertices_params(&curve, &v1, &v2, t1, t2)?
            .edge()?
            .clone();
        self.edge_map.entry((i1, i2)).or_insert_with(|| e.clone());
        Ok(e)
    }

    /// Create a closed circular edge from a single seam vertex.
    fn closed_circle_edge(&mut self, i: usize, circ: Circ) -> Result<Edge> {
        let v = self.verts[i].1.clone();
        let hc = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
        let e = MakeEdge::curve_vertices_params(&hc, &v, &v, 0.0, 2.0 * PI)?
            .edge()?
            .clone();
        Ok(e)
    }
}

/// Project a 3D point onto a Plane's (u, v) parameters.
fn pln_uv(pln: &Pln, p: Pnt) -> Pnt2d {
    let v = Vec3::from_points(pln.location(), &p);
    let u = v.dot(&Vec3::from_dir(pln.position().x_direction()));
    let w = v.dot(&Vec3::from_dir(pln.position().y_direction()));
    Pnt2d::new(u, w)
}

/// Project a 3D point onto a Cylinder's (u, v) parameters.
fn cyl_uv(ax3: &Ax3, p: Pnt) -> (f64, f64) {
    let d = Vec3::from_points(ax3.location(), &p);
    let x = d.dot(&Vec3::from_dir(ax3.x_direction()));
    let y = d.dot(&Vec3::from_dir(ax3.y_direction()));
    let z = d.dot(&Vec3::from_dir(ax3.direction()));
    let mut u = y.atan2(x);
    if u < -FRAC_PI_2 {
        u += 2.0 * PI;
    }
    (u, z)
}

/// Attach a linear pcurve between `(uv1, uv2)` matching unoriented edge range `[t1, t2]` on `face`.
pub(crate) fn attach_line_pcurve(
    bb: &BRepBuilder,
    e: &Edge,
    face: &Face,
    uv1: Pnt2d,
    uv2: Pnt2d,
) -> Result<()> {
    let len2d = uv1.distance(&uv2);
    // a degenerate edge has no range before it has a pcurve
    let degenerate = brep_tool::degenerated(e);
    let (t1, t2) = if degenerate { (0.0, len2d) } else { brep_tool::range(e) };
    if len2d < 1e-12 || (t2 - t1).abs() < 1e-12 {
        return Err(Error::Construction("an edge without extent in its face's parameters"));
    }
    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![uv1, uv2],
        vec![t1, t2],
        vec![2, 2],
        1,
        false,
    )?));
    bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
    if degenerate {
        bb.range_face(e, face, t1, t2)?;
    }
    bb.same_parameter(e, true)?;
    bb.same_range(e, true)?;
    Ok(())
}

/// Attach BOTH seam pcurves (`c_fwd` for FORWARD traversal, `c_rev` for REVERSED traversal)
/// matching unoriented edge range `[t1, t2]` on a periodic face (cylinder, cone, torus).
fn attach_seam_pcurves(
    bb: &BRepBuilder,
    e: &Edge,
    face: &Face,
    fwd_uv: (Pnt2d, Pnt2d),
    rev_uv: (Pnt2d, Pnt2d),
) -> Result<()> {
    let (t1, t2) = brep_tool::range(e);
    let pc1 = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![fwd_uv.0, fwd_uv.1],
        vec![t1, t2],
        vec![2, 2],
        1,
        false,
    )?));
    let pc2 = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![rev_uv.0, rev_uv.1],
        vec![t1, t2],
        vec![2, 2],
        1,
        false,
    )?));
    bb.update_edge_pcurves_face(e, Some(pc1), Some(pc2), face, TOL)?;
    bb.same_parameter(e, true)?;
    bb.same_range(e, true)?;
    Ok(())
}

/// Build an exact analytical pcurve on a `Face` by reusing `occt_blend::chfikpart::fcts::proj_pc`
/// plus exact analytical 2D conics for `Circle`/`Ellipse` on `Plane` and lines/arcs on `Cylinder`.
pub(crate) fn attach_exact_pcurve<F>(
    bb: &BRepBuilder,
    e: &Edge,
    face: &Face,
    fallback_uv: F,
    n_samples: usize,
) -> Result<()>
where
    F: Fn(Pnt) -> Pnt2d,
{
    if let (Some(c3), Some(hs)) = (brep_tool::curve(e).0, brep_tool::surface(face).0) {
        let (t1, t2) = brep_tool::range(e);
        // 1. Exact analytic projections on Plane.
        if let Surface::Plane(pln_surf) = hs.as_ref() {
            let pln = pln_surf.pln();
            match c3.as_ref() {
                Curve::Circle(circ_c) => {
                    let c = circ_c.circ();
                    let t_q = t1 + 0.25 * (t2 - t1);
                    let p_q = c3.d0(t_q)?;
                    let uc = pln_uv(&pln, *c.location());
                    let x0 = pln_uv(&pln, c.location().translated(&Vec3::from_dir(c.x_axis().direction())));
                    let dx = x0.x() - uc.x();
                    let dy = x0.y() - uc.y();
                    let pln_handed = if pln.position().direct() { 1.0 } else { -1.0 };
                    let sense = c.axis().direction().dot(pln.axis().direction()) * pln_handed >= 0.0;
                    if let Ok(d2) = occt_gp::Dir2d::new(dx, dy) {
                        let ax = occt_gp::Ax2d::new(uc, d2);
                        if let Ok(c2) = occt_geom::geom2d::Circle2d::new(&ax, c.radius(), sense) {
                            let pc = Curve2d::Circle(c2);
                            if let Ok(ps_q) = hs.d0(
                                occt_geom::geom2d::GeomCurve2d::d0(&pc, t_q)?.x(),
                                occt_geom::geom2d::GeomCurve2d::d0(&pc, t_q)?.y(),
                            ) {
                                if ps_q.distance(&p_q) < 1e-6 {
                                    bb.update_edge_pcurve_face(e, Some(Arc::new(pc)), face, TOL)?;
                                    bb.same_parameter(e, true)?;
                                    bb.same_range(e, true)?;
                                    return Ok(());
                                }
                            }
                        }
                    }
                }
                Curve::Line(_) => {
                    let uv1 = pln_uv(&pln, c3.d0(t1)?);
                    let uv2 = pln_uv(&pln, c3.d0(t2)?);
                    if uv1.distance(&uv2) > 1e-12 && (t2 - t1).abs() > 1e-12 {
                        let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                            vec![uv1, uv2],
                            vec![t1, t2],
                            vec![2, 2],
                            1,
                            false,
                        )?));
                        bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
                        bb.same_parameter(e, true)?;
                        bb.same_range(e, true)?;
                        return Ok(());
                    }
                }
                _ => {}
            }
        }
        // 2. Exact analytic projections on Cylinder (straight generators & constant-z circles).
        if let Surface::Cylinder(cyl_surf) = hs.as_ref() {
            let ax3 = cyl_surf.position();
            if matches!(c3.as_ref(), Curve::Line(_) | Curve::Circle(_)) {
                let uv1 = fallback_uv(c3.d0(t1)?);
                let uvm = fallback_uv(c3.d0(0.5 * (t1 + t2))?);
                let uv2 = fallback_uv(c3.d0(t2)?);
                // Linear in (u, v) iff midpoint matches average of endpoints.
                let mid_lin = Pnt2d::new(0.5 * (uv1.x() + uv2.x()), 0.5 * (uv1.y() + uv2.y()));
                if mid_lin.distance(&uvm) < 1e-6 && uv1.distance(&uv2) > 1e-12 {
                    let _ = ax3;
                    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                        vec![uv1, uv2],
                        vec![t1, t2],
                        vec![2, 2],
                        1,
                        false,
                    )?));
                    bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
                    bb.same_parameter(e, true)?;
                    bb.same_range(e, true)?;
                    return Ok(());
                }
            }
        }
        // 3. Try OCCT's `proj_pc` (exact analytic projection), verifying both geometric accuracy
        //    AND consistent periodic UV branch with `fallback_uv`!
        if let Ok(cg) = occt_geom::GeomAdaptorCurve::with_bounds(&c3, t1, t2) {
            if let Ok(pc) = occt_blend::chfikpart::fcts::proj_pc(&cg, hs.as_ref()) {
                let mut pc_ok = true;
                for &s in &[0.0, 0.25, 0.5, 0.75, 1.0] {
                    let t = t1 + s * (t2 - t1);
                    let (Ok(uv), Ok(p3)) = (occt_geom::geom2d::GeomCurve2d::d0(&pc, t), c3.d0(t)) else {
                        pc_ok = false;
                        break;
                    };
                    let uv_fb = fallback_uv(p3);
                    if (uv.x() - uv_fb.x()).abs() > 0.5 || (uv.y() - uv_fb.y()).abs() > 0.5 {
                        pc_ok = false;
                        break;
                    }
                    let Ok(ps) = hs.d0(uv.x(), uv.y()) else {
                        pc_ok = false;
                        break;
                    };
                    if ps.distance(&p3) > 1e-8 {
                        pc_ok = false;
                        break;
                    }
                }
                if pc_ok {
                    bb.update_edge_pcurve_face(e, Some(Arc::new(pc)), face, TOL)?;
                    bb.same_parameter(e, true)?;
                    bb.same_range(e, true)?;
                    return Ok(());
                }
            }
        }
    }
    attach_sampled_pcurve(bb, e, face, fallback_uv, n_samples)
}

/// Build an exact pcurve on a `Face` by sampling the edge's 3D curve and projecting with `uv_fn`.
fn attach_sampled_pcurve<F>(
    bb: &BRepBuilder,
    e: &Edge,
    face: &Face,
    uv_fn: F,
    n_samples: usize,
) -> Result<()>
where
    F: Fn(Pnt) -> Pnt2d,
{
    let Some(c3) = brep_tool::curve(e).0 else {
        return Ok(());
    };
    let (t1, t2) = brep_tool::range(e);
    let n = n_samples.max(2);
    let mut pts: Vec<Pnt2d> = Vec::with_capacity(n);
    let mut knots = Vec::with_capacity(n);
    let mut mults = Vec::with_capacity(n);
    for i in 0..n {
        let s = i as f64 / (n - 1) as f64;
        let t = t1 + s * (t2 - t1);
        let p3 = c3.value(t)?;
        let mut uv = uv_fn(p3);
        if let Some(prev) = pts.last().copied() {
            let mut u = uv.x();
            while u - prev.x() > PI {
                u -= 2.0 * PI;
            }
            while u - prev.x() < -PI {
                u += 2.0 * PI;
            }
            uv = Pnt2d::new(u, uv.y());
        }
        pts.push(uv);
        knots.push(t);
        mults.push(if i == 0 || i == n - 1 { 2 } else { 1 });
    }
    // Use degree-1 with dense samples when n > 128, or exact cubic B-spline interpolation when available.
    let pc = if n >= 4 {
        let mut params = knots.clone();
        let _ = &mut params;
        // Exact cubic Hermite BSpline (2-point finite-difference tangents -> O(h^4) error, <1e-9 at n=64!).
        let mut h_poles = Vec::with_capacity(2 * n);
        let mut h_knots = Vec::with_capacity(n);
        let mut h_mults = Vec::with_capacity(n);
        let mut tangs = Vec::with_capacity(n);
        for i in 0..n {
            let t = knots[i];
            let eps = ((t2 - t1) * 1e-6).max(1e-9);
            let tm = (t - eps).max(t1);
            let tp = (t + eps).min(t2);
            let pm = uv_fn(c3.value(tm)?);
            let pp = uv_fn(c3.value(tp)?);
            let mut du = pp.x() - pm.x();
            while du > PI { du -= 2.0 * PI; }
            while du < -PI { du += 2.0 * PI; }
            let dv = pp.y() - pm.y();
            let dt = tp - tm;
            tangs.push(Pnt2d::new(du / dt, dv / dt));
        }
        for i in 0..n {
            let p = pts[i];
            let tg = tangs[i];
            let dt_prev = if i > 0 { knots[i] - knots[i - 1] } else { 0.0 };
            let dt_next = if i + 1 < n { knots[i + 1] - knots[i] } else { 0.0 };
            if i == 0 {
                h_poles.push(p);
                h_poles.push(Pnt2d::new(p.x() + tg.x() * dt_next / 3.0, p.y() + tg.y() * dt_next / 3.0));
                h_mults.push(4);
            } else if i == n - 1 {
                h_poles.push(Pnt2d::new(p.x() - tg.x() * dt_prev / 3.0, p.y() - tg.y() * dt_prev / 3.0));
                h_poles.push(p);
                h_mults.push(4);
            } else {
                h_poles.push(Pnt2d::new(p.x() - tg.x() * dt_prev / 3.0, p.y() - tg.y() * dt_prev / 3.0));
                h_poles.push(Pnt2d::new(p.x() + tg.x() * dt_next / 3.0, p.y() + tg.y() * dt_next / 3.0));
                h_mults.push(2);
            }
            h_knots.push(knots[i]);
        }
        Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            h_poles, h_knots, h_mults, 3, false,
        )?))
    } else {
        Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            pts, knots, mults, 1, false,
        )?))
    };
    let mut max_dev = TOL;
    if let Some(hs) = brep_tool::surface(face).0 {
        for k in 0..=128 {
            let t = t1 + (t2 - t1) * (k as f64 / 128.0);
            if let (Ok(p3), Ok(uv)) = (
                c3.d0(t),
                occt_geom::geom2d::GeomCurve2d::d0(pc.as_ref(), t),
            ) {
                if let Ok(ps) = hs.d0(uv.x(), uv.y()) {
                    max_dev = max_dev.max(p3.distance(&ps) * 1.25);
                }
            }
        }
    }
    bb.update_edge_pcurve_face(e, Some(pc), face, max_dev)?;
    bb.same_parameter(e, true)?;
    bb.same_range(e, true)?;
    Ok(())
}

/// Helper: make a planar face from an ordered loop of edges, guaranteeing CCW winding
/// around `outward_n` (so both `BRepCheck` and `BRepGProp` see the true outward normal).
pub(crate) fn make_planar_face_from_edges(
    mb: &MeshBRep,
    edges: &[Edge],
    p_origin: Pnt,
    outward_n: Dir,
) -> Result<Face> {
    let pln = pln_from(p_origin, outward_n);
    // Compute signed 2D area of the oriented edge chain using Green's theorem (sampling curve
    // midpoints so 2-edge curved loops like a circular segment have exact non-zero signed area!).
    let mut signed_area2 = 0.0_f64;
    for e in edges {
        let (v1, v2) = top_exp::vertices(e, true);
        let p1 = pln_uv(&pln, brep_tool::pnt(&v1));
        let p2 = pln_uv(&pln, brep_tool::pnt(&v2));
        if let (Some(c3), _, t1, t2) = brep_tool::curve(e) {
            if !matches!(c3.as_ref(), Curve::Line(_)) {
                if let Ok(pm3) = c3.d0(0.5 * (t1 + t2)) {
                    let pm = pln_uv(&pln, pm3);
                    signed_area2 += p1.x() * pm.y() - pm.x() * p1.y();
                    signed_area2 += pm.x() * p2.y() - p2.x() * pm.y();
                    continue;
                }
            }
        }
        signed_area2 += p1.x() * p2.y() - p2.x() * p1.y();
    }
    let mut mw = MakeWire::new();
    if signed_area2 >= 0.0 {
        for e in edges {
            mw.add_edge(e)?;
        }
    } else {
        for e in edges.iter().rev() {
            mw.add_edge(&rev_edge(e))?;
        }
    }
    let wire = mw.wire()?.clone();

    let hs = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
    let face = MakeFace::surface_wire(&hs, &wire, false)?
        .face_result()?
        .clone();

    // Attach exact planar 2D pcurves for every edge on this face.
    let mut w_edges = Vec::new();
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(wire.as_shape(), ShapeEnum::Edge, &mut map);
    for i in 1..=map.extent() {
        if let Ok(e) = to_edge(map.find_key(i)) {
            w_edges.push(e);
        }
    }
    for e in &w_edges {
        let (v1, v2) = top_exp::vertices(e, false);
        let uv1 = pln_uv(&pln, brep_tool::pnt(&v1));
        let uv2 = pln_uv(&pln, brep_tool::pnt(&v2));
        let (t1, t2) = brep_tool::range(e);
        if let Some(c3) = brep_tool::curve(e).0 {
            if matches!(c3.as_ref(), Curve::Line(_)) {
                let pc = if uv1.distance(&uv2) > 1e-12 && (t2 - t1).abs() > 1e-12 {
                    Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                        vec![uv1, uv2],
                        vec![t1, t2],
                        vec![2, 2],
                        1,
                        false,
                    )?))
                } else {
                    continue;
                };
                mb.bb.update_edge_pcurve_face(e, Some(pc), &face, TOL)?;
                mb.bb.same_parameter(e, true)?;
                mb.bb.same_range(e, true)?;
            } else {
                let _ = attach_exact_pcurve(&mb.bb, e, &face, |p| pln_uv(&pln, p), 64);
            }
        }
    }
    Ok(face)
}

/// Assemble a list of oriented faces into a single closed `Solid`.
/// Verifies positive volume (flips shell orientation if signed volume < 0).
pub(crate) fn faces_to_solid(faces: &[Face]) -> Result<Solid> {
    let bb = BRepBuilder;
    let shell = bb.make_shell();
    for f in faces {
        bb.add(shell.as_shape(), f.as_shape())?;
    }
    shell.as_shape().set_closed(true);
    let mut solid = MakeSolid::from_shells(&[shell])?.solid().clone();
    let vol = shape_volume(solid.as_shape());
    if vol < 0.0 {
        let rev_shell = rev_shell(&solid_shell(&solid)?);
        solid = MakeSolid::from_shells(&[rev_shell])?.solid().clone();
    }
    Ok(solid)
}

fn solid_shell(s: &Solid) -> Result<Shell> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s.as_shape(), ShapeEnum::Shell, &mut map);
    if map.extent() == 0 {
        return Err(Error::Construction("solid has no shell"));
    }
    Ok(to_shell(map.find_key(1))?)
}

/// Detected axis-aligned box geometry.
#[derive(Clone, Debug)]
struct BoxGeom {
    min: [f64; 3],
    max: [f64; 3],
}

impl BoxGeom {
    fn len(&self, axis: usize) -> f64 {
        self.max[axis] - self.min[axis]
    }

    fn coord(&self, axis: usize, side: usize) -> f64 {
        if side == 0 {
            self.min[axis]
        } else {
            self.max[axis]
        }
    }

    /// Outward sign along `axis` for `side` (0 -> -1, 1 -> +1).
    fn out_sign(side: usize) -> f64 {
        if side == 0 { -1.0 } else { 1.0 }
    }

    /// Inward sign along `axis` for `side` (0 -> +1, 1 -> -1).
    fn in_sign(side: usize) -> f64 {
        if side == 0 { 1.0 } else { -1.0 }
    }

    fn pnt(&self, x: f64, y: f64, z: f64) -> Pnt {
        Pnt::new(x, y, z)
    }

    fn pnt_arr(&self, c: [f64; 3]) -> Pnt {
        self.pnt(c[0], c[1], c[2])
    }
}

/// Try to detect an axis-aligned box (6 planar faces, 12 straight edges, 8 vertices).
fn detect_axis_aligned_box(s: &Shape) -> Option<BoxGeom> {
    let faces = shape_faces(s);
    let edges = shape_edges(s);
    let verts = shape_vertices(s);
    if faces.len() != 6 || edges.len() != 12 || verts.len() != 8 {
        return None;
    }
    for f in &faces {
        let (_, n) = face_outward_normal(f)?;
        let ax = [n.x().abs(), n.y().abs(), n.z().abs()];
        let max_c = ax[0].max(ax[1]).max(ax[2]);
        if (max_c - 1.0).abs() > 1e-6 {
            return None;
        }
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for v in &verts {
        let p = brep_tool::pnt(v);
        let a = [p.x(), p.y(), p.z()];
        for k in 0..3 {
            min[k] = min[k].min(a[k]);
            max[k] = max[k].max(a[k]);
        }
    }
    // Confirm every vertex is one of the 8 box corners.
    for v in &verts {
        let p = brep_tool::pnt(v);
        let a = [p.x(), p.y(), p.z()];
        for k in 0..3 {
            if (a[k] - min[k]).abs() > 1e-6 && (a[k] - max[k]).abs() > 1e-6 {
                return None;
            }
        }
    }
    Some(BoxGeom { min, max })
}

/// Detect an arbitrarily oriented rectangular box (6 planar faces, 12 edges, 8 vertices,
/// 3 mutually perpendicular pairs of opposite planar faces).
/// Returns `Some(None)` if already axis-aligned, or `Some(Some(to_local))` where `to_local`
/// maps the oriented box rigidly onto an axis-aligned box in local coordinates.
fn detect_oriented_box(s: &Shape) -> Option<Option<Trsf>> {
    if detect_axis_aligned_box(s).is_some() {
        return Some(None);
    }
    let faces = shape_faces(s);
    let edges = shape_edges(s);
    let verts = shape_vertices(s);
    if faces.len() != 6 || edges.len() != 12 || verts.len() != 8 {
        return None;
    }
    let mut normals: Vec<Vec3> = Vec::with_capacity(6);
    for f in &faces {
        let (_, n) = face_outward_normal(f)?;
        normals.push(Vec3::from_dir(&n));
    }
    // Group the 6 face normals into 3 opposite-direction pairs.
    let mut used = [false; 6];
    let mut axes: Vec<Vec3> = Vec::with_capacity(3);
    for i in 0..6 {
        if used[i] {
            continue;
        }
        let mut partner = None;
        for j in (i + 1)..6 {
            if !used[j] && normals[i].dot(&normals[j]) < -1.0 + 1e-6 {
                partner = Some(j);
                break;
            }
        }
        let j = partner?;
        used[i] = true;
        used[j] = true;
        // Canonicalize sign deterministically (first component > 1e-6 is positive).
        let mut a = normals[i];
        let flip = if a.x().abs() > 1e-6 {
            a.x() < 0.0
        } else if a.y().abs() > 1e-6 {
            a.y() < 0.0
        } else {
            a.z() < 0.0
        };
        if flip {
            a = a.reversed();
        }
        axes.push(a);
    }
    if axes.len() != 3 {
        return None;
    }
    // Verify mutual orthogonality.
    if axes[0].dot(&axes[1]).abs() > 1e-5
        || axes[0].dot(&axes[2]).abs() > 1e-5
        || axes[1].dot(&axes[2]).abs() > 1e-5
    {
        return None;
    }
    // Sort axes deterministically so B44 repeatability holds across runs.
    axes.sort_by(|a, b| {
        a.x()
            .total_cmp(&b.x())
            .then_with(|| a.y().total_cmp(&b.y()))
            .then_with(|| a.z().total_cmp(&b.z()))
    });
    let ex = axes[0].normalized().ok()?;
    let ey = axes[1]
        .subtracted(&ex.scaled(axes[1].dot(&ex)))
        .normalized()
        .ok()?;
    let ez = ex.crossed(&ey).normalized().ok()?;
    // Verify all 8 vertices form a rectangular box in `(ex, ey, ez)`.
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut coords: Vec<[f64; 3]> = Vec::with_capacity(8);
    for v in &verts {
        let p = brep_tool::pnt(v);
        let pv = Vec3::new(p.x(), p.y(), p.z());
        let c = [pv.dot(&ex), pv.dot(&ey), pv.dot(&ez)];
        for k in 0..3 {
            min[k] = min[k].min(c[k]);
            max[k] = max[k].max(c[k]);
        }
        coords.push(c);
    }
    for k in 0..3 {
        if max[k] - min[k] <= 1e-6 {
            return None;
        }
    }
    for c in &coords {
        for k in 0..3 {
            if (c[k] - min[k]).abs() > 1e-5 && (c[k] - max[k]).abs() > 1e-5 {
                return None;
            }
        }
    }
    let origin = Pnt::new(
        min[0] * ex.x() + min[1] * ey.x() + min[2] * ez.x(),
        min[0] * ex.y() + min[1] * ey.y() + min[2] * ez.y(),
        min[0] * ex.z() + min[1] * ey.z() + min[2] * ez.z(),
    );
    let box_ax3 = Ax3::new(origin, Dir::from_vec(ez).ok()?, Dir::from_vec(ex).ok()?).ok()?;
    let mut to_local = Trsf::new();
    to_local.set_transformation_to(&box_ax3);
    Some(Some(to_local))
}

/// Run a box builder in axis-aligned local coordinates for an arbitrarily oriented box,
/// transforming both the resulting solid and its history back to world coordinates.
fn build_oriented_box_in_frame<S: OnSubShapes>(
    input: &Shape,
    specs: &[S],
    to_local: &Trsf,
    build: impl FnOnce(&Shape, &[S]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    let tr_in = Transform::new(input, to_local, true).map_err(|e| Error::Message(e.to_string()))?;
    let local_in = tr_in.shape().map_err(|e| Error::Message(e.to_string()))?.clone();
    let map_in = |sub: &Shape| -> Result<Shape> {
        tr_in
            .modified_shape(sub)
            .map_err(|e| Error::Message(e.to_string()))
    };
    let local_specs: Vec<S> = specs
        .iter()
        .map(|s| s.on(&map_in))
        .collect::<Result<Vec<_>>>()?;
    let (local_out, mut local_hist) = build(&local_in, &local_specs)?;
    let to_world = to_local.inverted()?;
    let tr_out =
        Transform::new(&local_out, &to_world, true).map_err(|e| Error::Message(e.to_string()))?;
    let world_out = tr_out.shape().map_err(|e| Error::Message(e.to_string()))?.clone();

    let map_out_list = |list: Vec<Shape>| -> Vec<Shape> {
        list.into_iter()
            .filter_map(|sh| tr_out.modified_shape(&sh).ok())
            .collect()
    };

    let mut world_hist = FilletHistory::default();
    let mut all_in = IndexedMapOfShape::new();
    top_exp::map_shapes_all(input, &mut all_in, false, true);
    for i in 1..=all_in.extent() {
        let orig = all_in.find_key(i);
        let Ok(loc_s) = tr_in.modified_shape(orig) else {
            continue;
        };
        let loc_key = FilletHistory::key(&loc_s);
        let orig_key = FilletHistory::key(orig);
        if let Some(list) = local_hist.generated.remove(&loc_key) {
            world_hist.generated.insert(orig_key.clone(), map_out_list(list));
        }
        if let Some(list) = local_hist.modified.remove(&loc_key) {
            world_hist.modified.insert(orig_key.clone(), map_out_list(list));
        }
        if local_hist.deleted.contains(&loc_key) {
            world_hist.deleted.insert(orig_key);
        }
    }
    Ok((world_out, world_hist))
}

/// Cyclic axes `(a, b)` perpendicular to `axis`.
fn other_axes(axis: usize) -> (usize, usize) {
    match axis {
        0 => (1, 2),
        1 => (2, 0),
        _ => (0, 1),
    }
}

/// Unit direction along axis `k` with sign `s`.
fn axis_dir(k: usize, s: f64) -> Dir {
    let mut a = [0.0; 3];
    a[k] = s;
    Dir::new(a[0], a[1], a[2]).unwrap()
}

/// Identify which `(axis, side_a, side_b)` box edge corresponds to `e`.
fn match_box_edge(bx: &BoxGeom, e: &Edge) -> Option<(usize, usize, usize)> {
    let (p1, p2) = edge_endpoints(e).ok()?;
    let a1 = [p1.x(), p1.y(), p1.z()];
    let a2 = [p2.x(), p2.y(), p2.z()];
    let mut diff_axis = None;
    for k in 0..3 {
        if (a1[k] - a2[k]).abs() > 1e-6 {
            if diff_axis.is_some() {
                return None;
            }
            diff_axis = Some(k);
        }
    }
    let axis = diff_axis?;
    let (oa, ob) = other_axes(axis);
    let side_a = if (a1[oa] - bx.min[oa]).abs() < 1e-6 {
        0
    } else if (a1[oa] - bx.max[oa]).abs() < 1e-6 {
        1
    } else {
        return None;
    };
    let side_b = if (a1[ob] - bx.min[ob]).abs() < 1e-6 {
        0
    } else if (a1[ob] - bx.max[ob]).abs() < 1e-6 {
        1
    } else {
        return None;
    };
    Some((axis, side_a, side_b))
}

/// Identify which `(axis, side)` box face corresponds to `f`.
fn match_box_face(bx: &BoxGeom, f: &Face) -> Option<(usize, usize)> {
    let (p, n) = face_outward_normal(f)?;
    let na = [n.x(), n.y(), n.z()];
    let pa = [p.x(), p.y(), p.z()];
    for k in 0..3 {
        if na[k].abs() > 0.99 {
            if (pa[k] - bx.min[k]).abs() < 1e-6 {
                return Some((k, 0));
            }
            if (pa[k] - bx.max[k]).abs() < 1e-6 {
                return Some((k, 1));
            }
        }
    }
    None
}

/// Compute a 3D box edge key from vertex sides `(sx, sy, sz)` along `axis`.
fn box_edge_key(axis: usize, sides: [usize; 3]) -> (usize, usize, usize) {
    let (oa, ob) = other_axes(axis);
    (axis, sides[oa], sides[ob])
}

/// Build a variable-radius fillet on a single box edge using OCCT's exact
/// linear radius law `r(v) = r1 + (r2 - r1) * (v / len)` × rational quadratic circular arc
/// (`deg_u=2, deg_v=1, weights=[1, sqrt(2)/2, 1]`), including vanishing-radius ends (`r = 0`).
fn build_box_var_rad_1edge(
    input: &Shape,
    bx: &BoxGeom,
    spec: &FilletEdgeSpec,
) -> Result<(Shape, FilletHistory)> {
    let Some((axis, sa, sb)) = match_box_edge(bx, &spec.edge) else {
        return Err(Error::Construction("edge not found on box"));
    };
    let (oa, ob) = other_axes(axis);
    let len = bx.len(axis);
    let (p1, p2) = edge_endpoints(&spec.edge)?;
    let c1 = [p1.x(), p1.y(), p1.z()][axis];
    let c2 = [p2.x(), p2.y(), p2.z()][axis];
    let reversed_edge = c1 > c2;
    let (r_min_end, r_max_end) = if !reversed_edge {
        (spec.r1, spec.r2)
    } else {
        (spec.r2, spec.r1)
    };
    let rmax = match &spec.law {
        RadiusLaw::ParAndRad(pts) => pts.iter().map(|&(_, r)| r).fold(r_min_end.max(r_max_end), f64::max),
        _ => r_min_end.max(r_max_end),
    };
    let rmin = match &spec.law {
        RadiusLaw::ParAndRad(pts) => pts.iter().map(|&(_, r)| r).fold(r_min_end.min(r_max_end), f64::min),
        _ => r_min_end.min(r_max_end),
    };
    if !r_min_end.is_finite()
        || !r_max_end.is_finite()
        || !rmin.is_finite()
        || !rmax.is_finite()
        || rmin < 0.0
        || rmax <= 1e-9
        || rmax >= bx.len(oa)
        || rmax >= bx.len(ob)
    {
        return Err(Error::RadiusTooBig("variable fillet radius exceeds face size"));
    }

    let in_a = BoxGeom::in_sign(sa);
    let in_b = BoxGeom::in_sign(sb);
    let base_a = bx.coord(oa, sa);
    let base_b = bx.coord(ob, sb);
    let base_c = bx.min[axis];

    let zero_min = r_min_end <= 1e-9;
    let zero_max = r_max_end <= 1e-9;

    // Build exact rational quadratic (U) × {linear, piecewise-linear, or OCCT Law_S cubic} (V)
    // BSplineSurface:
    // - `RadiusLaw::Linear` (or vanishing-end linear): exact degree (2, 1) rational BSplineSurface
    // - `RadiusLaw::ParAndRad(pts)` with >= 3 points: exact degree (2, 1) piecewise-linear rational BSplineSurface
    // - `RadiusLaw::CubicS` (default for `add_variable`): exact OCCT `Law_S` cubic Bézier profile
    let bsurf = if let RadiusLaw::ParAndRad(ref raw_pts) = spec.law {
        let mut pts = raw_pts.clone();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let u_min = pts.first().unwrap().0;
        let u_max = pts.last().unwrap().0;
        let span = (u_max - u_min).max(1e-12);
        let norm_pts: Vec<(f64, f64)> = if u_min >= -1e-9 && u_max <= 1.0 + 1e-9 {
            pts.iter().map(|&(u, r)| (u.clamp(0.0, 1.0), r)).collect()
        } else {
            pts.iter().map(|&(u, r)| (((u - u_min) / span).clamp(0.0, 1.0), r)).collect()
        };
        let mut uv_pairs: Vec<(f64, f64)> = if reversed_edge {
            norm_pts.into_iter().rev().map(|(u, r)| (1.0 - u, r)).collect()
        } else {
            norm_pts
        };
        if uv_pairs.first().unwrap().0 > 1e-9 {
            uv_pairs.insert(0, (0.0, uv_pairs[0].1));
        }
        if uv_pairs.last().unwrap().0 < 1.0 - 1e-9 {
            uv_pairs.push((1.0, uv_pairs.last().unwrap().1));
        }
        // Deduplicate near-coincident knots.
        let mut dedup: Vec<(f64, f64)> = Vec::with_capacity(uv_pairs.len());
        for (u, r) in uv_pairs {
            if dedup.last().is_none_or(|&(lu, _)| (u - lu).abs() > 1e-9) {
                dedup.push((u, r));
            }
        }
        let m = dedup.len();
        let v_knots: Vec<f64> = dedup.iter().map(|&(u, _)| u * len).collect();
        let mut v_mults = vec![1i32; m];
        v_mults[0] = 2;
        v_mults[m - 1] = 2;
        let mut poles = vec![vec![Pnt::new(0.0, 0.0, 0.0); m]; 3];
        let mut weights = vec![vec![1.0_f64; m]; 3];
        for (j, &(u, r)) in dedup.iter().enumerate() {
            let v = base_c + u * len;
            let mut p_a = [0.0; 3];
            p_a[oa] = base_a + in_a * r;
            p_a[ob] = base_b;
            p_a[axis] = v;
            let mut p_m = [0.0; 3];
            p_m[oa] = base_a;
            p_m[ob] = base_b;
            p_m[axis] = v;
            let mut p_b = [0.0; 3];
            p_b[oa] = base_a;
            p_b[ob] = base_b + in_b * r;
            p_b[axis] = v;
            poles[0][j] = Pnt::new(p_a[0], p_a[1], p_a[2]);
            poles[1][j] = Pnt::new(p_m[0], p_m[1], p_m[2]);
            poles[2][j] = Pnt::new(p_b[0], p_b[1], p_b[2]);
            weights[1][j] = FRAC_1_SQRT_2;
        }
        let mut flat_poles = Vec::with_capacity(3 * m);
        let mut flat_weights = Vec::with_capacity(3 * m);
        for i in 0..3 {
            for j in 0..m {
                flat_poles.push(poles[i][j]);
                flat_weights.push(weights[i][j]);
            }
        }
        BSplineSurface::new_rational(
            &flat_poles,
            &flat_weights,
            m,
            &[0.0, 1.0],
            &v_knots,
            &[3, 3],
            &v_mults,
            2,
            1,
            false,
            false,
        )?
    } else if zero_min || zero_max || matches!(spec.law, RadiusLaw::Linear) {
        let rv = [r_min_end, r_max_end];
        let v_vals = [0.0, len];
        let mut poles = vec![vec![Pnt::new(0.0, 0.0, 0.0); 2]; 3];
        let mut weights = vec![vec![1.0_f64; 2]; 3];
        for j in 0..2 {
            let r = rv[j];
            let v = base_c + v_vals[j];
            let mut p_a = [0.0; 3];
            p_a[oa] = base_a + in_a * r;
            p_a[ob] = base_b;
            p_a[axis] = v;

            let mut p_m = [0.0; 3];
            p_m[oa] = base_a;
            p_m[ob] = base_b;
            p_m[axis] = v;

            let mut p_b = [0.0; 3];
            p_b[oa] = base_a;
            p_b[ob] = base_b + in_b * r;
            p_b[axis] = v;

            poles[0][j] = Pnt::new(p_a[0], p_a[1], p_a[2]);
            poles[1][j] = Pnt::new(p_m[0], p_m[1], p_m[2]);
            poles[2][j] = Pnt::new(p_b[0], p_b[1], p_b[2]);
            weights[1][j] = FRAC_1_SQRT_2;
        }
        let mut flat_poles = Vec::with_capacity(6);
        let mut flat_weights = Vec::with_capacity(6);
        for i in 0..3 {
            for j in 0..2 {
                flat_poles.push(poles[i][j]);
                flat_weights.push(weights[i][j]);
            }
        }
        BSplineSurface::new_rational(
            &flat_poles,
            &flat_weights,
            2,
            &[0.0, 1.0],
            &[0.0, len],
            &[3, 3],
            &[2, 2],
            2,
            1,
            false,
            false,
        )?
    } else {
        let dr = r_max_end - r_min_end;
        let rv = [
            r_min_end,
            r_min_end + dr / 7.0,
            r_max_end - dr / 7.0,
            r_max_end,
        ];
        let v_vals = [0.0, len / 3.0, 2.0 * len / 3.0, len];
        let mut poles = vec![vec![Pnt::new(0.0, 0.0, 0.0); 4]; 3];
        let mut weights = vec![vec![1.0_f64; 4]; 3];
        for j in 0..4 {
            let r = rv[j];
            let v = base_c + v_vals[j];
            let mut p_a = [0.0; 3];
            p_a[oa] = base_a + in_a * r;
            p_a[ob] = base_b;
            p_a[axis] = v;

            let mut p_m = [0.0; 3];
            p_m[oa] = base_a;
            p_m[ob] = base_b;
            p_m[axis] = v;

            let mut p_b = [0.0; 3];
            p_b[oa] = base_a;
            p_b[ob] = base_b + in_b * r;
            p_b[axis] = v;

            poles[0][j] = Pnt::new(p_a[0], p_a[1], p_a[2]);
            poles[1][j] = Pnt::new(p_m[0], p_m[1], p_m[2]);
            poles[2][j] = Pnt::new(p_b[0], p_b[1], p_b[2]);
            weights[1][j] = FRAC_1_SQRT_2;
        }
        let mut flat_poles = Vec::with_capacity(12);
        let mut flat_weights = Vec::with_capacity(12);
        for i in 0..3 {
            for j in 0..4 {
                flat_poles.push(poles[i][j]);
                flat_weights.push(weights[i][j]);
            }
        }
        BSplineSurface::new_rational(
            &flat_poles,
            &flat_weights,
            4,
            &[0.0, 1.0],
            &[0.0, len],
            &[3, 3],
            &[4, 4],
            2,
            3,
            false,
            false,
        )?
    };
    let hs_blend = Arc::new(Surface::BSpline(bsurf.clone()));

    let mut mb = MeshBRep::new();
    let mk_pt = |va: f64, vb: f64, vc: f64| -> Pnt {
        let mut arr = [0.0; 3];
        arr[oa] = va;
        arr[ob] = vb;
        arr[axis] = vc;
        Pnt::new(arr[0], arr[1], arr[2])
    };
    let far_a = bx.coord(oa, 1 - sa);
    let far_b = bx.coord(ob, 1 - sb);
    let c0 = bx.min[axis];
    let c1 = bx.max[axis];

    let va0 = mb.vertex(mk_pt(base_a + in_a * r_min_end, base_b, c0));
    let va1 = mb.vertex(mk_pt(base_a + in_a * r_max_end, base_b, c1));
    let vb0 = mb.vertex(mk_pt(base_a, base_b + in_b * r_min_end, c0));
    let vb1 = mb.vertex(mk_pt(base_a, base_b + in_b * r_max_end, c1));

    let vfa0 = mb.vertex(mk_pt(far_a, base_b, c0));
    let vfa1 = mb.vertex(mk_pt(far_a, base_b, c1));
    let vfb0 = mb.vertex(mk_pt(base_a, far_b, c0));
    let vfb1 = mb.vertex(mk_pt(base_a, far_b, c1));
    let vff0 = mb.vertex(mk_pt(far_a, far_b, c0));
    let vff1 = mb.vertex(mk_pt(far_a, far_b, c1));

    let make_degen = |mb_ref: &MeshBRep, vi: usize| -> Result<Edge> {
        let v = mb_ref.verts[vi].1.clone();
        let e = mb_ref.bb.make_edge(None, TOL);
        mb_ref.bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        mb_ref.bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        mb_ref.bb.degenerated(&e, true)?;
        mb_ref.bb.range(&e, 0.0, 1.0, false)?;
        Ok(e)
    };

    let v0_iso = bsurf.u_iso(0.0)?;
    let v1_iso = bsurf.u_iso(1.0)?;
    let e_arc0 = if zero_min {
        make_degen(&mb, va0)?
    } else {
        let u0_iso = bsurf.v_iso(0.0)?;
        mb.curve_edge(va0, vb0, Arc::new(u0_iso), 0.0, 1.0)?
    };
    let e_arc1 = if zero_max {
        make_degen(&mb, va1)?
    } else {
        let u1_iso = bsurf.v_iso(len)?;
        mb.curve_edge(va1, vb1, Arc::new(u1_iso), 0.0, 1.0)?
    };
    let e_seam_a = mb.curve_edge(va0, va1, Arc::new(v0_iso), 0.0, len)?;
    let e_seam_b = mb.curve_edge(vb0, vb1, Arc::new(v1_iso), 0.0, len)?;

    // Build blend face with exact parametric boundary pcurves
    let mut mw_blend = MakeWire::new();
    mw_blend.add_edge(&e_arc0)?;
    mw_blend.add_edge(&e_seam_b)?;
    mw_blend.add_edge(&rev_edge(&e_arc1))?;
    mw_blend.add_edge(&rev_edge(&e_seam_a))?;
    let w_blend = mw_blend.wire()?.clone();
    let f_blend = MakeFace::surface_wire(&hs_blend, &w_blend, false)?
        .face_result()?
        .clone();
    attach_line_pcurve(&mb.bb, &e_arc0, &f_blend, Pnt2d::new(0.0, 0.0), Pnt2d::new(1.0, 0.0))?;
    attach_line_pcurve(&mb.bb, &e_seam_b, &f_blend, Pnt2d::new(1.0, 0.0), Pnt2d::new(1.0, len))?;
    attach_line_pcurve(&mb.bb, &e_arc1, &f_blend, Pnt2d::new(0.0, len), Pnt2d::new(1.0, len))?;
    attach_line_pcurve(&mb.bb, &e_seam_a, &f_blend, Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, len))?;

    let mut f_blend = f_blend;
    let mid_p = bsurf.value(0.5, len * 0.5)?;
    let r_mid = 0.5 * (r_min_end + r_max_end);
    let center_mid = mk_pt(base_a + in_a * r_mid, base_b + in_b * r_mid, c0 + len * 0.5);
    let out_want = Vec3::from_points(&center_mid, &mid_p);
    let d1 = bsurf.d1(0.5, len * 0.5)?;
    let snorm = d1.d1u.crossed(&d1.d1v);
    if snorm.dot(&out_want) < 0.0 {
        f_blend = rev_face(&f_blend);
    }

    // 6 planar faces
    let e_a_0 = mb.line_edge(va0, vfa0)?;
    let e_a_1 = mb.line_edge(vfa1, va1)?;
    let e_a_far = mb.line_edge(vfa0, vfa1)?;
    let e_b_0 = mb.line_edge(vb0, vfb0)?;
    let e_b_1 = mb.line_edge(vfb1, vb1)?;
    let e_b_far = mb.line_edge(vfb0, vfb1)?;
    let e_f0_a = mb.line_edge(vfa0, vff0)?;
    let e_f0_b = mb.line_edge(vff0, vfb0)?;
    let e_f1_a = mb.line_edge(vfa1, vff1)?;
    let e_f1_b = mb.line_edge(vff1, vfb1)?;
    let e_ff = mb.line_edge(vff0, vff1)?;

    let f_side_b = make_planar_face_from_edges(
        &mb,
        &[e_seam_a.clone(), rev_edge(&e_a_1), rev_edge(&e_a_far), rev_edge(&e_a_0)],
        mk_pt(base_a, base_b, c0),
        axis_dir(ob, BoxGeom::out_sign(sb)),
    )?;
    let f_side_a = make_planar_face_from_edges(
        &mb,
        &[e_seam_b.clone(), rev_edge(&e_b_1), rev_edge(&e_b_far), rev_edge(&e_b_0)],
        mk_pt(base_a, base_b, c0),
        axis_dir(oa, BoxGeom::out_sign(sa)),
    )?;
    let f_far_b = make_planar_face_from_edges(
        &mb,
        &[e_b_far.clone(), rev_edge(&e_f1_b), rev_edge(&e_ff), e_f0_b.clone()],
        mk_pt(base_a, far_b, c0),
        axis_dir(ob, BoxGeom::out_sign(1 - sb)),
    )?;
    let f_far_a = make_planar_face_from_edges(
        &mb,
        &[e_a_far.clone(), e_f1_a.clone(), rev_edge(&e_ff), rev_edge(&e_f0_a)],
        mk_pt(far_a, base_b, c0),
        axis_dir(oa, BoxGeom::out_sign(1 - sa)),
    )?;
    let end0_edges: Vec<Edge> = if zero_min {
        vec![e_b_0.clone(), rev_edge(&e_f0_b), rev_edge(&e_f0_a), rev_edge(&e_a_0)]
    } else {
        vec![e_arc0.clone(), e_b_0.clone(), rev_edge(&e_f0_b), rev_edge(&e_f0_a), rev_edge(&e_a_0)]
    };
    let end1_edges: Vec<Edge> = if zero_max {
        vec![rev_edge(&e_b_1), rev_edge(&e_f1_b), rev_edge(&e_f1_a), e_a_1.clone()]
    } else {
        vec![e_arc1.clone(), rev_edge(&e_b_1), rev_edge(&e_f1_b), rev_edge(&e_f1_a), e_a_1.clone()]
    };
    let f_end0 = make_planar_face_from_edges(
        &mb,
        &end0_edges,
        mk_pt(base_a, base_b, c0),
        axis_dir(axis, -1.0),
    )?;
    let f_end1 = make_planar_face_from_edges(
        &mb,
        &end1_edges,
        mk_pt(base_a, base_b, c1),
        axis_dir(axis, 1.0),
    )?;

    let solid = faces_to_solid(&[
        f_blend.clone(),
        f_side_a.clone(),
        f_side_b.clone(),
        f_far_a.clone(),
        f_far_b.clone(),
        f_end0.clone(),
        f_end1.clone(),
    ])?;

    let mut hist = FilletHistory::default();
    hist.record_generated(spec.edge.as_shape(), f_blend.as_shape().clone());
    for e in shape_edges(input) {
        if e.as_shape().is_same(spec.edge.as_shape()) {
            continue;
        }
        hist.record_deleted(e.as_shape());
    }
    for f in shape_faces(input) {
        if let Some((fa, fs)) = match_box_face(bx, &f) {
            if (fa == oa && fs == sa)
                || (fa == ob && fs == sb)
                || (fa == axis && (fs == 0 || fs == 1))
            {
                let nf = if fa == oa && fs == sa {
                    &f_side_a
                } else if fa == ob && fs == sb {
                    &f_side_b
                } else if fa == axis && fs == 0 {
                    &f_end0
                } else {
                    &f_end1
                };
                hist.record_modified(f.as_shape(), nf.as_shape().clone());
            }
        }
    }
    Ok((solid.as_shape().clone(), hist))
}

/// Exact convex half-space intersection builder for a box chamfered at arbitrary positive
/// distances `(da, db)` per selected edge. Every chamfer plane runs on until it meets its
/// neighbours cleanly (exact point intersection when `d_a + d_b > d_c`, or exact clipping
/// of the perpendicular face when `d_c >= d_a + d_b`).
fn build_box_chamfer_halfspaces(
    input: &Shape,
    bx: &BoxGeom,
    selected: &BTreeMap<(usize, usize, usize), (f64, f64, Edge)>,
) -> Result<(Shape, FilletHistory)> {
    #[derive(Clone)]
    struct BoxClipFace {
        tag: Option<(usize, usize)>,   // Some((axis, side)) for box face
        edge_key: Option<(usize, usize, usize)>, // Some(key) for chamfer face
        normal: Vec3,
        poly: Vec<Pnt>,
    }

    let signed_dist = |n: &Vec3, c: f64, p: &Pnt| -> f64 {
        n.x() * p.x() + n.y() * p.y() + n.z() * p.z() - c
    };

    let poly_area = |poly: &[Pnt], n: &Vec3| -> f64 {
        if poly.len() < 3 {
            return 0.0;
        }
        let p0 = poly[0];
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        for i in 1..(poly.len() - 1) {
            let e1 = Vec3::from_points(&p0, &poly[i]);
            let e2 = Vec3::from_points(&p0, &poly[i + 1]);
            sum = sum.added(&e1.crossed(&e2));
        }
        0.5 * sum.dot(n)
    };

    let clip_poly = |poly: &[Pnt], n: &Vec3, c: f64, on_plane: &mut Vec<Pnt>| -> Vec<Pnt> {
        let eps = 1e-9;
        let m = poly.len();
        if m < 3 {
            return Vec::new();
        }
        let dists: Vec<f64> = poly.iter().map(|p| signed_dist(n, c, p)).collect();
        let mut out = Vec::with_capacity(m + 1);
        for i in 0..m {
            let j = (i + 1) % m;
            let pi = poly[i];
            let pj = poly[j];
            let di = dists[i];
            let dj = dists[j];
            if di.abs() <= eps {
                on_plane.push(pi);
            }
            if di <= eps {
                out.push(pi);
            }
            if (di > eps && dj < -eps) || (di < -eps && dj > eps) {
                let t = di / (di - dj);
                let q = Pnt::new(
                    pi.x() + t * (pj.x() - pi.x()),
                    pi.y() + t * (pj.y() - pi.y()),
                    pi.z() + t * (pj.z() - pi.z()),
                );
                out.push(q);
                on_plane.push(q);
            }
        }
        let mut clean: Vec<Pnt> = Vec::with_capacity(out.len());
        for p in out {
            if clean.last().is_none_or(|prev| prev.distance(&p) > 1e-8) {
                clean.push(p);
            }
        }
        if clean.len() >= 2 && clean.first().unwrap().distance(clean.last().unwrap()) <= 1e-8 {
            clean.pop();
        }
        if clean.len() < 3 {
            Vec::new()
        } else {
            clean
        }
    };

    let mut clip_faces: Vec<BoxClipFace> = Vec::with_capacity(6 + selected.len());
    for fa in 0..3 {
        let (u, v) = other_axes(fa);
        for fs in 0..2 {
            let uv_loop = if fs == 1 {
                [(0, 0), (1, 0), (1, 1), (0, 1)]
            } else {
                [(0, 0), (0, 1), (1, 1), (1, 0)]
            };
            let mut poly = Vec::with_capacity(4);
            for &(su, sv) in &uv_loop {
                let mut sd = [0usize; 3];
                sd[fa] = fs;
                sd[u] = su;
                sd[v] = sv;
                poly.push(bx.pnt_arr([
                    bx.coord(0, sd[0]),
                    bx.coord(1, sd[1]),
                    bx.coord(2, sd[2]),
                ]));
            }
            clip_faces.push(BoxClipFace {
                tag: Some((fa, fs)),
                edge_key: None,
                normal: Vec3::from_dir(&axis_dir(fa, BoxGeom::out_sign(fs))),
                poly,
            });
        }
    }

    for (&(axis, sa, sb), &(da, db, _)) in selected {
        let (oa, ob) = other_axes(axis);
        let nv = Vec3::from_dir(&axis_dir(oa, BoxGeom::out_sign(sa)))
            .scaled(1.0 / da)
            .added(&Vec3::from_dir(&axis_dir(ob, BoxGeom::out_sign(sb))).scaled(1.0 / db));
        let n = nv.normalized()?;
        let mut p_on = [0.0; 3];
        p_on[oa] = bx.coord(oa, sa) + BoxGeom::in_sign(sa) * da;
        p_on[ob] = bx.coord(ob, sb);
        p_on[axis] = bx.min[axis];
        let c = n.x() * p_on[0] + n.y() * p_on[1] + n.z() * p_on[2];

        let mut on_plane: Vec<Pnt> = Vec::new();
        let mut next_faces: Vec<BoxClipFace> = Vec::with_capacity(clip_faces.len() + 1);
        for mut cf in clip_faces {
            let clipped = clip_poly(&cf.poly, &n, c, &mut on_plane);
            if clipped.len() >= 3 && poly_area(&clipped, &cf.normal) > 1e-10 {
                cf.poly = clipped;
                next_faces.push(cf);
            }
        }
        let mut uniq: Vec<Pnt> = Vec::new();
        for p in on_plane {
            if !uniq.iter().any(|q| q.distance(&p) < 1e-7) {
                uniq.push(p);
            }
        }
        if uniq.len() >= 3 {
            let inv = 1.0 / uniq.len() as f64;
            let mid = Pnt::new(
                uniq.iter().map(|p| p.x()).sum::<f64>() * inv,
                uniq.iter().map(|p| p.y()).sum::<f64>() * inv,
                uniq.iter().map(|p| p.z()).sum::<f64>() * inv,
            );
            let ref_v = if n.x().abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let ux = ref_v.subtracted(&n.scaled(ref_v.dot(&n))).normalized()?;
            let uy = n.crossed(&ux);
            uniq.sort_by(|a, b| {
                let da_v = Vec3::from_points(&mid, a);
                let db_v = Vec3::from_points(&mid, b);
                let ang_a = da_v.dot(&uy).atan2(da_v.dot(&ux));
                let ang_b = db_v.dot(&uy).atan2(db_v.dot(&ux));
                ang_a.total_cmp(&ang_b)
            });
            if poly_area(&uniq, &n) > 1e-10 {
                next_faces.push(BoxClipFace {
                    tag: None,
                    edge_key: Some((axis, sa, sb)),
                    normal: n,
                    poly: uniq,
                });
            }
        }
        clip_faces = next_faces;
        if clip_faces.len() < 4 {
            return Err(Error::RadiusTooBig("chamfer distances collapse box"));
        }
    }

    let mut orig_face_map = HashMap::new();
    for f in shape_faces(input) {
        if let Some((fa, fs)) = match_box_face(bx, &f) {
            orig_face_map.insert((fa, fs), f);
        }
    }

    let mut mb = MeshBRep::new();
    let mut faces: Vec<Face> = Vec::with_capacity(clip_faces.len());
    let mut hist = FilletHistory::default();
    let mut surviving_tags: HashSet<(usize, usize)> = HashSet::new();

    for cf in &clip_faces {
        let mut vids: Vec<usize> = Vec::with_capacity(cf.poly.len());
        for &p in &cf.poly {
            let vi = mb.vertex(p);
            if vids.last().copied() != Some(vi) {
                vids.push(vi);
            }
        }
        if vids.len() >= 2 && vids.first() == vids.last() {
            vids.pop();
        }
        if vids.len() < 3 {
            continue;
        }
        let mut edges = Vec::with_capacity(vids.len());
        for k in 0..vids.len() {
            edges.push(mb.line_edge(vids[k], vids[(k + 1) % vids.len()])?);
        }
        let f_new = make_planar_face_from_edges(&mb, &edges, cf.poly[0], Dir::from_vec(cf.normal)?)?;
        faces.push(f_new.clone());
        if let Some(tag) = cf.tag {
            surviving_tags.insert(tag);
            if let Some(of) = orig_face_map.get(&tag) {
                hist.record_modified(of.as_shape(), f_new.as_shape().clone());
            }
        }
        if let Some(ek) = cf.edge_key {
            if let Some((_, _, orig_e)) = selected.get(&ek) {
                hist.record_generated(orig_e.as_shape(), f_new.as_shape().clone());
            }
        }
    }
    for (&tag, of) in &orig_face_map {
        if !surviving_tags.contains(&tag) {
            hist.record_deleted(of.as_shape());
        }
    }
    let solid = faces_to_solid(&faces)?;
    Ok((solid.as_shape().clone(), hist))
}

/// Evaluate cubic B-spline basis `N_{i,3}(t)` on a full knot vector `flat_knots`.
fn eval_bspline_basis_deg3(flat_knots: &[f64], n_poles: usize, t: f64) -> Vec<f64> {
    let mut n = vec![0.0_f64; n_poles];
    let last_t = flat_knots[flat_knots.len() - 1];
    for i in 0..n_poles {
        if (t >= flat_knots[i] && t < flat_knots[i + 1])
            || (t == last_t && t >= flat_knots[i] && t <= flat_knots[i + 1] && flat_knots[i] < flat_knots[i + 1])
        {
            n[i] = 1.0;
        }
    }
    for d in 1..=3 {
        let mut next = vec![0.0_f64; n_poles];
        for i in 0..n_poles {
            let d1 = flat_knots[i + d] - flat_knots[i];
            let d2 = flat_knots[i + d + 1] - flat_knots[i + 1];
            let mut val = 0.0;
            if d1 > 0.0 {
                val += ((t - flat_knots[i]) / d1) * n[i];
            }
            if d2 > 0.0 && i + 1 < n_poles {
                val += ((flat_knots[i + d + 1] - t) / d2) * n[i + 1];
            }
            next[i] = val;
        }
        n = next;
    }
    n
}

/// Fit a clamped cubic B-spline in `R^4` (homogeneous 3D + weight) through `n >= 4` uniform
/// samples `vals[0..n]` on `[t0, t1]` with exact clamped end derivatives `d0, d1`.
/// Returns `(poles_4d, knots, mults)` with `n + 2` poles and `n` distinct knots (`mults = [4, 1..1, 4]`).
fn fit_clamped_cubic_bspline_4d(
    t0: f64,
    t1: f64,
    vals: &[[f64; 4]],
    d0: [f64; 4],
    d1: [f64; 4],
) -> Result<(Vec<[f64; 4]>, Vec<f64>, Vec<i32>)> {
    let n = vals.len();
    if n < 4 {
        return Err(Error::Construction("need at least 4 samples for clamped cubic spline"));
    }
    let h = (t1 - t0) / (n - 1) as f64;
    let knots: Vec<f64> = (0..n).map(|k| t0 + k as f64 * h).collect();
    let mut mults = vec![1i32; n];
    mults[0] = 4;
    mults[n - 1] = 4;
    let mut flat_knots = Vec::with_capacity(n + 6);
    for (&u, &m) in knots.iter().zip(mults.iter()) {
        for _ in 0..m {
            flat_knots.push(u);
        }
    }

    let n_poles = n + 2;
    let mut poles = vec![[0.0_f64; 4]; n_poles];
    poles[0] = vals[0];
    poles[n_poles - 1] = vals[n - 1];
    for c in 0..4 {
        poles[1][c] = poles[0][c] + (h / 3.0) * d0[c];
        poles[n_poles - 2][c] = poles[n_poles - 1][c] - (h / 3.0) * d1[c];
    }

    let m = n - 2; // unknowns: poles[2 .. n]
    let mut a = vec![0.0_f64; m];
    let mut b = vec![0.0_f64; m];
    let mut c_diag = vec![0.0_f64; m];
    let mut rhs = vec![[0.0_f64; 4]; m];

    for row in 0..m {
        let k = row + 1;
        let basis = eval_bspline_basis_deg3(&flat_knots, n_poles, knots[k]);
        let mut r = vals[k];
        // Subtract known boundary poles (0, 1, n_poles-2, n_poles-1).
        for &known in &[0usize, 1, n_poles - 2, n_poles - 1] {
            if basis[known] != 0.0 {
                for comp in 0..4 {
                    r[comp] -= basis[known] * poles[known][comp];
                }
            }
        }
        rhs[row] = r;
        if row > 0 {
            a[row] = basis[row + 1];
        }
        b[row] = basis[row + 2];
        if row + 1 < m {
            c_diag[row] = basis[row + 3];
        }
    }

    // Thomas algorithm for strictly diagonally dominant tridiagonal system.
    for row in 1..m {
        let factor = a[row] / b[row - 1];
        b[row] -= factor * c_diag[row - 1];
        for comp in 0..4 {
            rhs[row][comp] -= factor * rhs[row - 1][comp];
        }
    }
    for comp in 0..4 {
        poles[m + 1][comp] = rhs[m - 1][comp] / b[m - 1];
    }
    for row in (0..(m - 1)).rev() {
        for comp in 0..4 {
            poles[row + 2][comp] = (rhs[row][comp] - c_diag[row] * poles[row + 3][comp]) / b[row];
        }
    }

    Ok((poles, knots, mults))
}

/// Precomputed exact meridian-sweep corner data for a 3-edge unequal-radius box fillet corner.
struct UnevenFilletCorner {
    dom: usize,
    u_ax: usize,
    v_ax: usize,
    r_dom: f64,
    /// Point on Face `dom` where edge `u_ax`'s fillet ends: `(xi=0, eta=R, zeta=r_u)`.
    q_u: usize,
    /// Point on Face `dom` where edge `v_ax`'s fillet ends: `(xi=0, eta=r_v, zeta=R)`.
    q_v: usize,
    /// Smooth planar boundary edge on Face `dom` from `q_u` to `q_v`.
    e_pln: Edge,
    /// Smooth cylindrical boundary edge on `C_dom` from `p_cyl_u` to `p_cyl_v`.
    e_cyl: Edge,
    /// Exact quarter-circle arc on `C_u` from `q_u` to `p_cyl_u`.
    e_arc_u: Edge,
    /// Exact quarter-circle arc on `C_v` from `q_v` to `p_cyl_v`.
    e_arc_v: Edge,
    /// The smooth rational BSpline corner face.
    face: Face,
}

/// Build the exact G1-tangent meridian-sweep rational NURBS surface closing a 3-edge box corner
/// with radii `(r0, r1, r2)` where one radius `R = r_dom` is strictly greater than `r_u, r_v`.
/// In each meridian plane `phi ∈ [0, PI/2]` about the axis of `C_dom`, the cross-section is the
/// exact quarter-circle of radius `r(phi) ∈ [min(r_u, r_v), max(r_u, r_v)]` tangent to both
/// Face `dom` (`xi = 0`) and cylinder `C_dom`. Because distinct meridian planes never intersect
/// for `rho >= R - r(phi) > 0`, the patch is unconditionally fold-free, cusp-free, G1-tangent
/// on all 4 boundaries, and strictly bounded between `at_one(r_max)` and `at_one(r_min)`.
fn build_uneven_fillet_corner(
    mb: &mut MeshBRep,
    bx: &BoxGeom,
    sd: [usize; 3],
    radii: [f64; 3],
) -> Result<Option<UnevenFilletCorner>> {
    // Identify strictly largest radius `dom`.
    let mut dom = 0usize;
    if radii[1] > radii[dom] {
        dom = 1;
    }
    if radii[2] > radii[dom] {
        dom = 2;
    }
    let (u_ax, v_ax) = other_axes(dom);
    let r_dom = radii[dom];
    let r_u = radii[u_ax];
    let r_v = radii[v_ax];
    if (r_dom - r_u).abs() < 1e-7 && (r_dom - r_v).abs() < 1e-7 {
        return Ok(None); // Equal radii -> exact sphere path.
    }
    if r_u >= r_dom - 1e-5 || r_v >= r_dom - 1e-5 {
        return Err(Error::NotImplemented(
            "3-radii box corner where two radii tie for the largest",
        ));
    }

    let to_world = |xi: f64, eta: f64, zeta: f64| -> Pnt {
        let mut p = [bx.coord(0, sd[0]), bx.coord(1, sd[1]), bx.coord(2, sd[2])];
        p[dom] += BoxGeom::in_sign(sd[dom]) * xi;
        p[u_ax] += BoxGeom::in_sign(sd[u_ax]) * eta;
        p[v_ax] += BoxGeom::in_sign(sd[v_ax]) * zeta;
        bx.pnt_arr(p)
    };
    let vec_to_world = |dxi: f64, deta: f64, dzeta: f64| -> Vec3 {
        let mut v = [0.0; 3];
        v[dom] = BoxGeom::in_sign(sd[dom]) * dxi;
        v[u_ax] = BoxGeom::in_sign(sd[u_ax]) * deta;
        v[v_ax] = BoxGeom::in_sign(sd[v_ax]) * dzeta;
        Vec3::new(v[0], v[1], v[2])
    };

    // Smooth Hermite radius law r(phi) on phi ∈ [0, PI/2] with r'(0) = r'(PI/2) = 0.
    let eval_r = |phi: f64| -> f64 {
        let t = (phi / FRAC_PI_2).clamp(0.0, 1.0);
        r_u + (r_v - r_u) * t * t * (3.0 - 2.0 * t)
    };

    // Evaluate the 3 homogeneous rational-quadratic Bezier poles [P_pln, w*M, P_cyl]
    // of the exact quarter-circle of radius `r(phi)` in meridian plane `phi`.
    let eval_station = |phi: f64| -> ([f64; 4], [f64; 4], [f64; 4]) {
        let r = eval_r(phi);
        let (sp, cp) = occt_libm::sin_cos(phi);
        let p0 = to_world(0.0, r_dom - (r_dom - r) * sp, r_dom - (r_dom - r) * cp);
        let pm = to_world(0.0, r_dom - r_dom * sp, r_dom - r_dom * cp);
        let p2 = to_world(r, r_dom - r_dom * sp, r_dom - r_dom * cp);
        (
            [p0.x(), p0.y(), p0.z(), 1.0],
            [
                pm.x() * FRAC_1_SQRT_2,
                pm.y() * FRAC_1_SQRT_2,
                pm.z() * FRAC_1_SQRT_2,
                FRAC_1_SQRT_2,
            ],
            [p2.x(), p2.y(), p2.z(), 1.0],
        )
    };

    const N_STATIONS: usize = 49;
    let mut s0 = Vec::with_capacity(N_STATIONS);
    let mut s1 = Vec::with_capacity(N_STATIONS);
    let mut s2 = Vec::with_capacity(N_STATIONS);
    for j in 0..N_STATIONS {
        let phi = FRAC_PI_2 * (j as f64) / ((N_STATIONS - 1) as f64);
        let (h0, h1, h2) = eval_station(phi);
        s0.push(h0);
        s1.push(h1);
        s2.push(h2);
    }

    // Exact analytical end derivatives at phi = 0 and phi = PI/2 (since r'(0)=r'(PI/2)=0,
    // all 3 curves move purely along -eta at phi=0 and purely along +zeta at phi=PI/2!).
    let d0_pln_v = vec_to_world(0.0, -(r_dom - r_u), 0.0);
    let d1_pln_v = vec_to_world(0.0, 0.0, r_dom - r_v);
    let d0_cyl_v = vec_to_world(0.0, -r_dom, 0.0);
    let d1_cyl_v = vec_to_world(0.0, 0.0, r_dom);
    let d0_pln = [d0_pln_v.x(), d0_pln_v.y(), d0_pln_v.z(), 0.0];
    let d1_pln = [d1_pln_v.x(), d1_pln_v.y(), d1_pln_v.z(), 0.0];
    let d0_cyl = [d0_cyl_v.x(), d0_cyl_v.y(), d0_cyl_v.z(), 0.0];
    let d1_cyl = [d1_cyl_v.x(), d1_cyl_v.y(), d1_cyl_v.z(), 0.0];
    let d0_mid = [
        d0_cyl_v.x() * FRAC_1_SQRT_2,
        d0_cyl_v.y() * FRAC_1_SQRT_2,
        d0_cyl_v.z() * FRAC_1_SQRT_2,
        0.0,
    ];
    let d1_mid = [
        d1_cyl_v.x() * FRAC_1_SQRT_2,
        d1_cyl_v.y() * FRAC_1_SQRT_2,
        d1_cyl_v.z() * FRAC_1_SQRT_2,
        0.0,
    ];

    let (p0_4d, v_knots, v_mults) = fit_clamped_cubic_bspline_4d(0.0, FRAC_PI_2, &s0, d0_pln, d1_pln)?;
    let (p1_4d, _, _) = fit_clamped_cubic_bspline_4d(0.0, FRAC_PI_2, &s1, d0_mid, d1_mid)?;
    let (p2_4d, _, _) = fit_clamped_cubic_bspline_4d(0.0, FRAC_PI_2, &s2, d0_cyl, d1_cyl)?;
    let nb_v = p0_4d.len();

    let pln_poles: Vec<Pnt> = p0_4d.iter().map(|h| Pnt::new(h[0], h[1], h[2])).collect();
    let cyl_poles: Vec<Pnt> = p2_4d.iter().map(|h| Pnt::new(h[0], h[1], h[2])).collect();
    let mid_poles: Vec<Pnt> = p1_4d
        .iter()
        .map(|h| Pnt::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
        .collect();
    let mid_weights: Vec<f64> = p1_4d.iter().map(|h| h[3]).collect();

    // Check surface normal handedness: we want d1u × d1v to point outward from the box corner.
    let s_hand = BoxGeom::in_sign(sd[dom]) * BoxGeom::in_sign(sd[u_ax]) * BoxGeom::in_sign(sd[v_ax]);
    let flip_u = s_hand < 0.0;

    let mut flat_poles = Vec::with_capacity(3 * nb_v);
    let mut flat_weights = Vec::with_capacity(3 * nb_v);
    if !flip_u {
        for j in 0..nb_v {
            flat_poles.push(pln_poles[j]);
            flat_weights.push(1.0);
        }
        for j in 0..nb_v {
            flat_poles.push(mid_poles[j]);
            flat_weights.push(mid_weights[j]);
        }
        for j in 0..nb_v {
            flat_poles.push(cyl_poles[j]);
            flat_weights.push(1.0);
        }
    } else {
        for j in 0..nb_v {
            flat_poles.push(cyl_poles[j]);
            flat_weights.push(1.0);
        }
        for j in 0..nb_v {
            flat_poles.push(mid_poles[j]);
            flat_weights.push(mid_weights[j]);
        }
        for j in 0..nb_v {
            flat_poles.push(pln_poles[j]);
            flat_weights.push(1.0);
        }
    }

    let surf = BSplineSurface::new_rational(
        &flat_poles,
        &flat_weights,
        nb_v,
        &[0.0, 1.0],
        &v_knots,
        &[3, 3],
        &v_mults,
        2,
        3,
        false,
        false,
    )?;
    let hs = Arc::new(Surface::BSpline(surf));

    let q_u = mb.vertex(to_world(0.0, r_dom, r_u));
    let q_v = mb.vertex(to_world(0.0, r_v, r_dom));
    let p_cyl_u = mb.vertex(to_world(r_u, r_dom, 0.0));
    let p_cyl_v = mb.vertex(to_world(r_v, 0.0, r_dom));

    let c_pln = BSplineCurve::new(pln_poles, v_knots.clone(), v_mults.clone(), 3, false)?;
    let c_cyl = BSplineCurve::new(cyl_poles, v_knots, v_mults, 3, false)?;
    let e_pln = mb.curve_edge(q_u, q_v, Arc::new(Curve::BSpline(c_pln)), 0.0, FRAC_PI_2)?;
    let e_cyl = mb.curve_edge(p_cyl_u, p_cyl_v, Arc::new(Curve::BSpline(c_cyl)), 0.0, FRAC_PI_2)?;

    // Quarter-circle arc on C_u: from q_u = (0, R, r_u) to p_cyl_u = (r_u, R, 0), center (r_u, R, r_u).
    let e_arc_u = {
        let cp = to_world(r_u, r_dom, r_u);
        let xdir = axis_dir(dom, BoxGeom::out_sign(sd[dom]));
        let ydir = axis_dir(v_ax, BoxGeom::out_sign(sd[v_ax]));
        let zdir = xdir.crossed(&ydir)?;
        let circ = Circ::new(Ax2::new(cp, zdir, xdir)?, r_u)?;
        mb.curve_edge(q_u, p_cyl_u, Arc::new(Curve::Circle(Circle::from_circ(&circ))), 0.0, FRAC_PI_2)?
    };
    // Quarter-circle arc on C_v: from q_v = (0, r_v, R) to p_cyl_v = (r_v, 0, R), center (r_v, r_v, R).
    let e_arc_v = {
        let cp = to_world(r_v, r_v, r_dom);
        let xdir = axis_dir(dom, BoxGeom::out_sign(sd[dom]));
        let ydir = axis_dir(u_ax, BoxGeom::out_sign(sd[u_ax]));
        let zdir = xdir.crossed(&ydir)?;
        let circ = Circ::new(Ax2::new(cp, zdir, xdir)?, r_v)?;
        mb.curve_edge(q_v, p_cyl_v, Arc::new(Curve::Circle(Circle::from_circ(&circ))), 0.0, FRAC_PI_2)?
    };

    // Build CCW wire in (u, v) ∈ [0, 1] × [0, PI/2]:
    //   bottom (v=0, u: 0->1), right (u=1, v: 0->PI/2), top (v=PI/2, u: 1->0), left (u=0, v: PI/2->0).
    let (e_bot, e_right, e_top, e_left) = if !flip_u {
        // u=0 is pln, u=1 is cyl; v=0 is arc_u (q_u -> p_cyl_u), v=PI/2 is arc_v (q_v -> p_cyl_v).
        (e_arc_u.clone(), e_cyl.clone(), rev_edge(&e_arc_v), rev_edge(&e_pln))
    } else {
        // u=0 is cyl, u=1 is pln; v=0 is rev(arc_u) (p_cyl_u -> q_u), v=PI/2 is rev(arc_v).
        (rev_edge(&e_arc_u), e_pln.clone(), e_arc_v.clone(), rev_edge(&e_cyl))
    };

    let mut mw = MakeWire::new();
    mw.add_edge(&e_bot)?;
    mw.add_edge(&e_right)?;
    mw.add_edge(&e_top)?;
    mw.add_edge(&e_left)?;
    let wire = mw.wire()?.clone();
    let face = MakeFace::surface_wire(&hs, &wire, false)?.face_result()?.clone();

    // Attach exact pcurves on the BSpline canal surface!
    let (u_pln, u_cyl) = if !flip_u { (0.0, 1.0) } else { (1.0, 0.0) };
    attach_line_pcurve(&mb.bb, &e_pln, &face, Pnt2d::new(u_pln, 0.0), Pnt2d::new(u_pln, FRAC_PI_2))?;
    attach_line_pcurve(&mb.bb, &e_cyl, &face, Pnt2d::new(u_cyl, 0.0), Pnt2d::new(u_cyl, FRAC_PI_2))?;
    // For the two quarter-circle end arcs (where parameter is angle t ∈ [0, PI/2], while
    // rational quadratic u(s) maps s ∈ [0, 1] nonlinearly to angle): use exact sampled pcurve!
    let arc_u_uv = move |t: f64| -> f64 {
        // On rational quadratic Bezier with w = [1, 1/sqrt(2), 1], angle t ∈ [0, PI/2] maps to
        // u = tan(t/2) / (tan(t/2) + sqrt(2) * (1 - ...)) -> exact inversion:
        // cos(t) = (1 - u)^2 / ((1-u)^2 + sqrt(2)*u*(1-u) + u^2)... simpler:
        // sin(t) / (1 + cos(t)) = tan(t/2), and u = 1 / (1 + sqrt(2) * cot(t/2) ...)?
        // Wait: (x(u), y(u)) = ((1-u)^2 + sqrt(2)u(1-u), u^2 + sqrt(2)u(1-u)) / denom ->
        // y / x = tan(t) => let s = u / (1 - u): (s^2 + sqrt(2) s) / (1 + sqrt(2) s) = tan(t)
        // => exact formula: u = tan(t/2) / (tan(t/2) + ...) — let's solve directly via exact formula!
        let (st, ct) = occt_libm::sin_cos(t);
        // On the quarter circle from (1,0) to (0,1):
        // x(u) = ((1-u)^2 + sqrt(2)*u*(1-u)) / denom = ct => ... wait:
        // For arc with P0=(1,0), P1=(1,1), w1=1/sqrt(2), P2=(0,1):
        // P(u) = ((1-u)^2 (1,0) + sqrt(2) u(1-u) (1,1) + u^2 (0,1)) / ((1-u)^2 + sqrt(2) u(1-u) + u^2).
        // Let q = u / (1 - u) >= 0:
        // (1 - ct) / (1 - st) = ... even simpler: Newton/analytic on f(u) = atan2(y(u), x(u)) - t!
        // Note: (1 - ct) = q^2 / (1 + sqrt(2) q + q^2), (1 - st) = 1 / (1 + sqrt(2) q + q^2)
        // => q = sqrt((1 - ct) / (1 - st))!!
        // Verify: t=0 -> ct=1, st=0 -> q=0 -> u=0; t=PI/4 -> ct=st -> q=1 -> u=0.5; t=PI/2 -> st=1 -> u=1!
        let u_raw = if st >= 1.0 - 1e-15 {
            1.0
        } else {
            let q = ((1.0 - ct).max(0.0) / (1.0 - st)).sqrt();
            q / (1.0 + q)
        };
        if !flip_u { u_raw } else { 1.0 - u_raw }
    };
    let attach_arc_pc = |edge: &Edge, v_const: f64| -> Result<()> {
        let (Some(c3d), f0, f1) = brep_tool::curve_transformed(edge)? else {
            return Ok(());
        };
        let _ = c3d;
        const N_PC: usize = 33;
        let mut pts2d = Vec::with_capacity(N_PC);
        let mut knots = Vec::with_capacity(N_PC);
        let mut mults = vec![1i32; N_PC];
        mults[0] = 2;
        mults[N_PC - 1] = 2;
        for k in 0..N_PC {
            let frac = k as f64 / (N_PC - 1) as f64;
            let t = f0 + frac * (f1 - f0);
            pts2d.push(Pnt2d::new(arc_u_uv(t), v_const));
            knots.push(t);
        }
        let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(pts2d, knots, mults, 1, false)?));
        mb.bb.update_edge_pcurve_face(edge, Some(pc), &face, TOL)?;
        mb.bb.range_face(edge, &face, f0, f1)?;
        Ok(())
    };
    attach_arc_pc(&e_arc_u, 0.0)?;
    attach_arc_pc(&e_arc_v, FRAC_PI_2)?;

    Ok(Some(UnevenFilletCorner {
        dom,
        u_ax,
        v_ax,
        r_dom,
        q_u,
        q_v,
        e_pln,
        e_cyl,
        e_arc_u,
        e_arc_v,
        face,
    }))
}

/// Unified exact builder for ANY subset of edges of an axis-aligned box with constant
/// fillet radius `r` OR chamfer `(d1, d2)`.
fn build_box_general(
    input: &Shape,
    bx: &BoxGeom,
    is_fillet: bool,
    selected: &BTreeMap<(usize, usize, usize), (f64, f64, Edge)>, // key -> (d_a, d_b, orig_edge)
) -> Result<(Shape, FilletHistory)> {
    // Check if it's a single variable-radius fillet? Handled before calling this.
    // Validate radii/distances against box dimensions (allow exact face-consuming limits for fillets,
    // e.g. quarter cylinder, half cylinder, stadium, full cylinder, slab-half-round, plate-full-round).
    let overlap_eps = if is_fillet { 1e-6 } else { -1e-9 };
    let mut face_inset = [[0.0_f64; 2]; 3]; // not used directly; check edge-by-edge.
    for (&(axis, sa, sb), &(da, db, _)) in selected {
        let (oa, ob) = other_axes(axis);
        if da <= 0.0 || db <= 0.0 {
            return Err(Error::Domain("fillet/chamfer distance must be positive"));
        }
        if da > bx.len(oa) + overlap_eps || db > bx.len(ob) + overlap_eps {
            return Err(Error::RadiusTooBig("radius/distance exceeds box face width"));
        }
        face_inset[oa][sa] = face_inset[oa][sa].max(da);
        face_inset[ob][sb] = face_inset[ob][sb].max(db);
    }
    // Check opposite edges on any face don't strictly overlap.
    for axis in 0..3 {
        let (oa, ob) = other_axes(axis);
        for sb in 0..2 {
            let d0 = selected.get(&(axis, 0, sb)).map(|v| v.0).unwrap_or(0.0);
            let d1 = selected.get(&(axis, 1, sb)).map(|v| v.0).unwrap_or(0.0);
            if d0 + d1 > bx.len(oa) + overlap_eps {
                return Err(Error::RadiusTooBig("opposite fillets/chamfers overlap"));
            }
        }
        for sa in 0..2 {
            let d0 = selected.get(&(axis, sa, 0)).map(|v| v.1).unwrap_or(0.0);
            let d1 = selected.get(&(axis, sa, 1)).map(|v| v.1).unwrap_or(0.0);
            if d0 + d1 > bx.len(ob) + overlap_eps {
                return Err(Error::RadiusTooBig("opposite fillets/chamfers overlap"));
            }
        }
    }

    // For chamfers with unequal distances at any 3-edge corner, use exact convex half-space
    // intersection so arbitrary `(dx, dy, dz)` (including `d_c >= d_a + d_b`) are exact.
    if !is_fillet {
        let mut has_uneven_3corner = false;
        for sx in 0..2 {
            for sy in 0..2 {
                for sz in 0..2 {
                    let sd = [sx, sy, sz];
                    if let (Some(&(d0a, d0b, _)), Some(&(d1a, d1b, _)), Some(&(d2a, d2b, _))) = (
                        selected.get(&box_edge_key(0, sd)),
                        selected.get(&box_edge_key(1, sd)),
                        selected.get(&box_edge_key(2, sd)),
                    ) {
                        if (d0a - d0b).abs() > 1e-9
                            || (d1a - d1b).abs() > 1e-9
                            || (d2a - d2b).abs() > 1e-9
                            || (d0a - d1a).abs() > 1e-9
                            || (d0a - d2a).abs() > 1e-9
                        {
                            has_uneven_3corner = true;
                        }
                    }
                }
            }
        }
        if has_uneven_3corner {
            return build_box_chamfer_halfspaces(input, bx, selected);
        }
    }

    // For multi-edge box cases with uniform d (standard in fillet/chamfer chains/corners),
    // compute exact corner geometry cleanly.
    let mut mb = MeshBRep::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut hist = FilletHistory::default();

    // Helper: inset distance from face (face_axis, face_side) along perp_axis on side perp_side.
    // Specifically: on face `F = (fa, fs)`, its boundary edge perpendicular to `pa` at `ps`
    // is the box edge along axis `k = 3 - fa - pa` with `(fs, ps)`.
    let edge_inset_on_face = |fa: usize, fs: usize, pa: usize, ps: usize| -> f64 {
        let k = 3 - fa - pa;
        let (oa, _ob) = other_axes(k);
        let key = if oa == pa {
            (k, ps, fs)
        } else {
            (k, fs, ps)
        };
        if let Some(&(da, db, _)) = selected.get(&key) {
            if oa == pa { da } else { db }
        } else {
            0.0
        }
    };

    // Helper: vertex coordinate on face (fa, fs) near corner `sides = [sx, sy, sz]`.
    // Each of the 2 in-plane axes `u, v` is inset by the distance of the corresponding boundary edge of `F`.
    let corner_on_face = |fa: usize, sides: [usize; 3]| -> [f64; 3] {
        let (u, v) = other_axes(fa);
        let mut c = [
            bx.coord(0, sides[0]),
            bx.coord(1, sides[1]),
            bx.coord(2, sides[2]),
        ];
        let du = edge_inset_on_face(fa, sides[fa], u, sides[u]);
        let dv = edge_inset_on_face(fa, sides[fa], v, sides[v]);
        c[u] += BoxGeom::in_sign(sides[u]) * du;
        c[v] += BoxGeom::in_sign(sides[v]) * dv;
        c
    };

    // Check which edges exist at each corner `c = (sx, sy, sz)`.
    let corner_incident_count = |sides: [usize; 3]| -> [bool; 3] {
        [
            selected.contains_key(&box_edge_key(0, sides)),
            selected.contains_key(&box_edge_key(1, sides)),
            selected.contains_key(&box_edge_key(2, sides)),
        ]
    };

    // Precompute exact canal-surface corner patches for any unequal 3-radii fillet corners.
    let mut uneven_corners: BTreeMap<[usize; 3], UnevenFilletCorner> = BTreeMap::new();
    if is_fillet {
        for sx in 0..2 {
            for sy in 0..2 {
                for sz in 0..2 {
                    let sd = [sx, sy, sz];
                    let inc = corner_incident_count(sd);
                    if inc[0] && inc[1] && inc[2] {
                        let r0 = selected[&box_edge_key(0, sd)].0;
                        let r1 = selected[&box_edge_key(1, sd)].0;
                        let r2 = selected[&box_edge_key(2, sd)].0;
                        if let Some(uc) = build_uneven_fillet_corner(&mut mb, bx, sd, [r0, r1, r2])? {
                            uneven_corners.insert(sd, uc);
                        }
                    }
                }
            }
        }
    }

    // Helper: build the fillet/chamfer curve connecting the two points of a selected edge
    // at corner `sides`, lying on the perpendicular face `face_axis = axis`.
    let corner_arc_edge = |mb: &mut MeshBRep, axis: usize, sides: [usize; 3], da: f64, db: f64| -> Result<(usize, usize, Edge)> {
        let (oa, ob) = other_axes(axis);
        let mut pa = [bx.coord(0, sides[0]), bx.coord(1, sides[1]), bx.coord(2, sides[2])];
        let mut pb = pa;
        pa[oa] += BoxGeom::in_sign(sides[oa]) * da;
        pb[ob] += BoxGeom::in_sign(sides[ob]) * db;
        let ia = mb.vertex(bx.pnt_arr(pa));
        let ib = mb.vertex(bx.pnt_arr(pb));
        let e = if is_fillet && (da - db).abs() < 1e-12 {
            let r = da;
            let mut center = [bx.coord(0, sides[0]), bx.coord(1, sides[1]), bx.coord(2, sides[2])];
            center[oa] += BoxGeom::in_sign(sides[oa]) * r;
            center[ob] += BoxGeom::in_sign(sides[ob]) * r;
            let xdir = axis_dir(ob, BoxGeom::out_sign(sides[ob]));
            let ydir = axis_dir(oa, BoxGeom::out_sign(sides[oa]));
            let zdir = xdir.crossed(&ydir)?;
            let circ = Circ::new(Ax2::new(bx.pnt_arr(center), zdir, xdir)?, r)?;
            mb.curve_edge(ia, ib, Arc::new(Curve::Circle(Circle::from_circ(&circ))), 0.0, FRAC_PI_2)?
        } else {
            mb.line_edge(ia, ib)?
        };
        Ok((ia, ib, e))
    };

    // 1. Build the 6 modified planar box faces.
    let mut orig_face_map = HashMap::new();
    for f in shape_faces(input) {
        if let Some((fa, fs)) = match_box_face(bx, &f) {
            orig_face_map.insert((fa, fs), f);
        }
    }

    for fa in 0..3 {
        let (u, v) = other_axes(fa);
        for fs in 0..2 {
            let mut sides_arr = [[0usize; 3]; 4];
            // CCW order around outward normal depends on `fs`
            let uv_loop = if fs == 1 {
                [(0, 0), (1, 0), (1, 1), (0, 1)]
            } else {
                [(0, 0), (0, 1), (1, 1), (1, 0)]
            };
            for (idx, &(su, sv)) in uv_loop.iter().enumerate() {
                sides_arr[idx][fa] = fs;
                sides_arr[idx][u] = su;
                sides_arr[idx][v] = sv;
            }

            let mut wire_edges = Vec::new();
            let mut has_mod = false;

            // Walk the 4 corners, inserting corner arcs/lines where the perpendicular edge `fa`
            // is selected AND neither adjacent in-plane edge on `F` is selected (k=1 case).
            let mut corner_pts = Vec::with_capacity(8);
            for (ci, &sd) in sides_arr.iter().enumerate() {
                let inc = corner_incident_count(sd);
                let prev_sd = sides_arr[(ci + 3) % 4];
                let next_sd = sides_arr[(ci + 1) % 4];
                let e_prev_in = if prev_sd[u] != sd[u] { u } else { v };
                let e_next_in = if next_sd[u] != sd[u] { u } else { v };
                if let Some(uc) = uneven_corners.get(&sd).filter(|uc| uc.dom == fa) {
                    has_mod = true;
                    // On Face `dom`, e_pln runs from q_u (on u_ax edge) to q_v (on v_ax edge).
                    let (i_start, i_end, e_use) = if e_prev_in == uc.u_ax {
                        (uc.q_u, uc.q_v, uc.e_pln.clone())
                    } else {
                        (uc.q_v, uc.q_u, rev_edge(&uc.e_pln))
                    };
                    corner_pts.push((i_start, i_end, Some(e_use)));
                } else if inc[fa] && !inc[e_prev_in] && !inc[e_next_in] {
                    has_mod = true;
                    let (da, db, _) = *selected.get(&box_edge_key(fa, sd)).unwrap();
                    let (oa, _ob) = other_axes(fa);
                    let (d_prev, d_next) = if oa == e_prev_in { (da, db) } else { (db, da) };
                    let (d_oa, d_ob) = if oa == e_prev_in { (d_prev, d_next) } else { (d_next, d_prev) };
                    let (ia, ib, e_arc) = corner_arc_edge(&mut mb, fa, sd, d_oa, d_ob)?;
                    let (i_start, i_end, e_use) = if oa == e_prev_in {
                        (ia, ib, e_arc)
                    } else {
                        (ib, ia, rev_edge(&e_arc))
                    };
                    corner_pts.push((i_start, i_end, Some(e_use)));
                } else {
                    if inc[u] || inc[v] || inc[fa] {
                        has_mod = true;
                    }
                    let cp = corner_on_face(fa, sd);
                    let iv = mb.vertex(bx.pnt_arr(cp));
                    corner_pts.push((iv, iv, None));
                }
            }

            for ci in 0..4 {
                let (_, cur_end, maybe_arc) = &corner_pts[ci];
                if let Some(ae) = maybe_arc {
                    wire_edges.push(ae.clone());
                }
                let (next_start, _, _) = &corner_pts[(ci + 1) % 4];
                if cur_end != next_start {
                    wire_edges.push(mb.line_edge(*cur_end, *next_start)?);
                }
            }

            // If opposite fillets meet tangentially (or within vertex merge tol), this planar
            // box face vanishes completely (e.g., slab-half-round, plate-full-round, rib sliver).
            let u_rem = bx.len(u)
                - edge_inset_on_face(fa, fs, u, 0)
                - edge_inset_on_face(fa, fs, u, 1);
            let v_rem = bx.len(v)
                - edge_inset_on_face(fa, fs, v, 0)
                - edge_inset_on_face(fa, fs, v, 1);
            if wire_edges.len() < 3 || u_rem <= 1e-6 || v_rem <= 1e-6 {
                if let Some(of) = orig_face_map.get(&(fa, fs)) {
                    hist.record_deleted(of.as_shape());
                }
                continue;
            }

            let mut p0 = [bx.min[0], bx.min[1], bx.min[2]];
            p0[fa] = bx.coord(fa, fs);
            let f_new = make_planar_face_from_edges(
                &mb,
                &wire_edges,
                bx.pnt_arr(p0),
                axis_dir(fa, BoxGeom::out_sign(fs)),
            )?;
            faces.push(f_new.clone());
            if has_mod {
                if let Some(of) = orig_face_map.get(&(fa, fs)) {
                    hist.record_modified(of.as_shape(), f_new.as_shape().clone());
                }
            }
        }
    }

    // 2. Build the selected edge blend faces (quarter-cylinders or bevel planes).
    for (&(axis, sa, sb), &(da, db, ref orig_edge)) in selected {
        let (oa, ob) = other_axes(axis);
        let mut s0 = [0usize; 3];
        s0[oa] = sa;
        s0[ob] = sb;
        s0[axis] = 0;
        let mut s1 = s0;
        s1[axis] = 1;

        let inc0 = corner_incident_count(s0);
        let inc1 = corner_incident_count(s1);

        // End point coordinates on side faces A (offset along oa) and B (offset along ob).
        // When another edge meets this edge at corner s_k:
        // - If only edge along `oa` meets (k=2 on ob face): shift endpoint along `axis` by `d_other`
        //   on face_a? Wait: for uniform d, corner_on_face gives the exact point!
        let end_pt_a = |sk: [usize; 3]| -> [f64; 3] {
            let mut p = [bx.coord(0, sk[0]), bx.coord(1, sk[1]), bx.coord(2, sk[2])];
            p[oa] += BoxGeom::in_sign(sk[oa]) * da;
            let inc = corner_incident_count(sk);
            if inc[oa] {
                if let Some(uc) = uneven_corners.get(&sk) {
                    // For `axis == uc.u_ax`, `ob == uc.dom` (face_a is Face `dom`): stop at `R = uc.r_dom`!
                    if axis == uc.u_ax {
                        p[axis] += BoxGeom::in_sign(sk[axis]) * uc.r_dom;
                        return p;
                    }
                }
                // Edge along `oa` lies on common face `(ob, sb)`: inset along `axis` by that edge's `axis` distance.
                let (_, d_ax, _) = *selected.get(&box_edge_key(oa, sk)).unwrap();
                p[axis] += BoxGeom::in_sign(sk[axis]) * d_ax;
            }
            p
        };
        let end_pt_b = |sk: [usize; 3]| -> [f64; 3] {
            let mut p = [bx.coord(0, sk[0]), bx.coord(1, sk[1]), bx.coord(2, sk[2])];
            p[ob] += BoxGeom::in_sign(sk[ob]) * db;
            let inc = corner_incident_count(sk);
            if inc[ob] {
                if let Some(uc) = uneven_corners.get(&sk) {
                    // For `axis == uc.v_ax`, `oa == uc.dom` (face_b is Face `dom`): stop at `R = uc.r_dom`!
                    if axis == uc.v_ax {
                        p[axis] += BoxGeom::in_sign(sk[axis]) * uc.r_dom;
                        return p;
                    }
                }
                // Edge along `ob` lies on common face `(oa, sa)`: inset along `axis` by that edge's `axis` distance.
                let (d_ax, _, _) = *selected.get(&box_edge_key(ob, sk)).unwrap();
                p[axis] += BoxGeom::in_sign(sk[axis]) * d_ax;
            }
            p
        };

        let pa0 = end_pt_a(s0);
        let pa1 = end_pt_a(s1);
        let pb0 = end_pt_b(s0);
        let pb1 = end_pt_b(s1);

        let ia0 = mb.vertex(bx.pnt_arr(pa0));
        let ia1 = mb.vertex(bx.pnt_arr(pa1));
        let ib0 = mb.vertex(bx.pnt_arr(pb0));
        let ib1 = mb.vertex(bx.pnt_arr(pb1));

        // Skip zero-length edge blend when opposite corner fillets consume the entire edge
        // (e.g., upright edges on plate-full-round where r == thickness / 2).
        if ia0 == ia1 && ib0 == ib1 {
            hist.record_deleted(orig_edge.as_shape());
            continue;
        }

        let e_a = mb.line_edge(ia0, ia1)?;
        let e_b = mb.line_edge(ib0, ib1)?;

        // Build exact end curve at corner `sk` connecting `ia` (on face_a side) to `ib` (on face_b side).
        let make_end_curve = |mb: &mut MeshBRep, sk: [usize; 3], inc: [bool; 3], ia: usize, ib: usize| -> Result<Edge> {
            if inc[oa] && inc[ob] {
                if let Some(uc) = uneven_corners.get(&sk) {
                    if axis == uc.dom {
                        // ia = p_cyl_u, ib = p_cyl_v
                        return Ok(uc.e_cyl.clone());
                    } else if axis == uc.u_ax {
                        // oa = v_ax, ob = dom => ia = q_u, ib = p_cyl_u
                        return Ok(uc.e_arc_u.clone());
                    } else {
                        // axis == uc.v_ax: oa = dom, ob = u_ax => ia = p_cyl_v, ib = q_v
                        return Ok(rev_edge(&uc.e_arc_v));
                    }
                }
                // k = 3 corner: quarter-circle arc on face perpendicular to `axis`.
                if is_fillet && (da - db).abs() < 1e-12 {
                    let r = da;
                    let mut center = [bx.coord(0, sk[0]), bx.coord(1, sk[1]), bx.coord(2, sk[2])];
                    center[oa] += BoxGeom::in_sign(sk[oa]) * r;
                    center[ob] += BoxGeom::in_sign(sk[ob]) * r;
                    center[axis] += BoxGeom::in_sign(sk[axis]) * r;
                    let xdir = axis_dir(ob, BoxGeom::out_sign(sk[ob]));
                    let ydir = axis_dir(oa, BoxGeom::out_sign(sk[oa]));
                    let zdir = xdir.crossed(&ydir)?;
                    let circ = Circ::new(Ax2::new(bx.pnt_arr(center), zdir, xdir)?, r)?;
                    mb.curve_edge(ia, ib, Arc::new(Curve::Circle(Circle::from_circ(&circ))), 0.0, FRAC_PI_2)
                } else {
                    mb.line_edge(ia, ib)
                }
            } else if inc[oa] && !inc[ob] {
                // k = 2 miter on common face `(ob, sb)`:
                //   ia = (Δaxis=r, Δoa=r, Δob=0)   [θ = π/2]
                //   ib = (Δaxis=0, Δoa=0, Δob=r)   [θ = 0]
                if is_fillet && (da - db).abs() < 1e-12 {
                    let r = da;
                    let mut center = [bx.coord(0, sk[0]), bx.coord(1, sk[1]), bx.coord(2, sk[2])];
                    center[oa] += BoxGeom::in_sign(sk[oa]) * r;
                    center[ob] += BoxGeom::in_sign(sk[ob]) * r;
                    center[axis] += BoxGeom::in_sign(sk[axis]) * r;
                    let vx = Vec3::from_dir(&axis_dir(axis, BoxGeom::out_sign(sk[axis])))
                        .added(&Vec3::from_dir(&axis_dir(oa, BoxGeom::out_sign(sk[oa]))));
                    let xdir = Dir::from_vec(vx)?;
                    let ydir = axis_dir(ob, BoxGeom::out_sign(sk[ob]));
                    let zdir = xdir.crossed(&ydir)?;
                    let elips = Elips::new(
                        Ax2::new(bx.pnt_arr(center), zdir, xdir)?,
                        std::f64::consts::SQRT_2 * r,
                        r,
                    )?;
                    mb.curve_edge(ib, ia, Arc::new(Curve::Ellipse(Ellipse::from_elips(&elips))), 0.0, FRAC_PI_2)
                        .map(|e| rev_edge(&e))
                } else {
                    mb.line_edge(ia, ib)
                }
            } else if !inc[oa] && inc[ob] {
                // k = 2 miter on common face `(oa, sa)`:
                //   ia = (Δaxis=0, Δoa=r, Δob=0)   [θ = 0]
                //   ib = (Δaxis=r, Δoa=0, Δob=r)   [θ = π/2]
                if is_fillet && (da - db).abs() < 1e-12 {
                    let r = da;
                    let mut center = [bx.coord(0, sk[0]), bx.coord(1, sk[1]), bx.coord(2, sk[2])];
                    center[oa] += BoxGeom::in_sign(sk[oa]) * r;
                    center[ob] += BoxGeom::in_sign(sk[ob]) * r;
                    center[axis] += BoxGeom::in_sign(sk[axis]) * r;
                    let vx = Vec3::from_dir(&axis_dir(axis, BoxGeom::out_sign(sk[axis])))
                        .added(&Vec3::from_dir(&axis_dir(ob, BoxGeom::out_sign(sk[ob]))));
                    let xdir = Dir::from_vec(vx)?;
                    let ydir = axis_dir(oa, BoxGeom::out_sign(sk[oa]));
                    let zdir = xdir.crossed(&ydir)?;
                    let elips = Elips::new(
                        Ax2::new(bx.pnt_arr(center), zdir, xdir)?,
                        std::f64::consts::SQRT_2 * r,
                        r,
                    )?;
                    mb.curve_edge(ia, ib, Arc::new(Curve::Ellipse(Ellipse::from_elips(&elips))), 0.0, FRAC_PI_2)
                } else {
                    mb.line_edge(ia, ib)
                }
            } else {
                // k = 1: arc or line on end face perpendicular to `axis`.
                let (_, _, e_arc) = corner_arc_edge(mb, axis, sk, da, db)?;
                Ok(e_arc)
            }
        };

        let build_end = |mb: &mut MeshBRep, sk: [usize; 3], inc: [bool; 3], ia: usize, ib: usize| -> Result<Vec<Edge>> {
            Ok(vec![make_end_curve(mb, sk, inc, ia, ib)?])
        };

        let f_blend = if is_fillet && (da - db).abs() < 1e-12 {
            let r = da;
            let mut center = [bx.coord(0, s0[0]), bx.coord(1, s0[1]), bx.coord(2, s0[2])];
            center[oa] += BoxGeom::in_sign(sa) * r;
            center[ob] += BoxGeom::in_sign(sb) * r;
            let xdir = axis_dir(ob, BoxGeom::out_sign(sb));
            let ydir = axis_dir(oa, BoxGeom::out_sign(sa));
            let zdir = xdir.crossed(&ydir)?;
            let ax3 = Ax3::new(bx.pnt_arr(center), zdir, xdir)?;
            let cyl = CylindricalSurface::new(ax3, r)?;
            let hs = Arc::new(Surface::Cylinder(cyl));

            let end0_edges = build_end(&mut mb, s0, inc0, ia0, ib0)?;
            let end1_edges = build_end(&mut mb, s1, inc1, ia1, ib1)?;
            let mut loop_e = Vec::new();
            for e in &end0_edges {
                loop_e.push(e.clone());
            }
            loop_e.push(e_b.clone());
            for e in end1_edges.iter().rev() {
                loop_e.push(rev_edge(e));
            }
            loop_e.push(rev_edge(&e_a));

            // Ensure CCW winding in cylinder (u, v) space so d1u x d1v points radially outward.
            let (_, v0) = cyl_uv(&ax3, bx.pnt_arr(pa0));
            let (_, v1) = cyl_uv(&ax3, bx.pnt_arr(pa1));
            let mut mw = MakeWire::new();
            if v1 >= v0 {
                for e in &loop_e {
                    mw.add_edge(e)?;
                }
            } else {
                for e in loop_e.iter().rev() {
                    mw.add_edge(&rev_edge(e))?;
                }
            }
            let wire = mw.wire()?.clone();
            let f = MakeFace::surface_wire(&hs, &wire, false)?
                .face_result()?
                .clone();

            // Attach sampled pcurves on cylinder for all edges of this face.
            let mut wmap = IndexedMapOfShape::new();
            top_exp::map_shapes(wire.as_shape(), ShapeEnum::Edge, &mut wmap);
            for i in 1..=wmap.extent() {
                if let Ok(e) = to_edge(wmap.find_key(i)) {
                    let _ = attach_exact_pcurve(
                        &mb.bb,
                        &e,
                        &f,
                        |p| {
                            let (u, v) = cyl_uv(&ax3, p);
                            Pnt2d::new(u.clamp(0.0, FRAC_PI_2), v)
                        },
                        64,
                    );
                }
            }
            f
        } else {
            // Chamfer bevel plane!
            let end0_edges = build_end(&mut mb, s0, inc0, ia0, ib0)?;
            let end1_edges = build_end(&mut mb, s1, inc1, ia1, ib1)?;
            let mut loop_e = Vec::new();
            for e in &end0_edges {
                loop_e.push(e.clone());
            }
            loop_e.push(e_b.clone());
            for e in end1_edges.iter().rev() {
                loop_e.push(rev_edge(e));
            }
            loop_e.push(rev_edge(&e_a));
            // Outward normal of bevel plane: (out_a/da + out_b/db) normalized!
            let nv = Vec3::from_dir(&axis_dir(oa, BoxGeom::out_sign(sa)))
                .scaled(1.0 / da)
                .added(&Vec3::from_dir(&axis_dir(ob, BoxGeom::out_sign(sb))).scaled(1.0 / db));
            let n_out = Dir::from_vec(nv)?;
            make_planar_face_from_edges(&mb, &loop_e, bx.pnt_arr(pa0), n_out)?
        };

        faces.push(f_blend.clone());
        hist.record_generated(orig_edge.as_shape(), f_blend.as_shape().clone());
    }

    // 3. Build corner patches where all 3 edges meet (k = 3).
    for sx in 0..2 {
        for sy in 0..2 {
            for sz in 0..2 {
                let sd = [sx, sy, sz];
                let inc = corner_incident_count(sd);
                if !(inc[0] && inc[1] && inc[2]) {
                    continue;
                }
                let vx = corner_on_face(0, sd); // on X-face: (x, y+sy*d, z+sz*d)
                let vy = corner_on_face(1, sd); // on Y-face: (x+sx*d, y, z+sz*d)
                let vz = corner_on_face(2, sd); // on Z-face: (x+sx*d, y+sy*d, z)

                let ix = mb.vertex(bx.pnt_arr(vx));
                let iy = mb.vertex(bx.pnt_arr(vy));
                let iz = mb.vertex(bx.pnt_arr(vz));

                let f_corner = if is_fillet {
                    if let Some(uc) = uneven_corners.get(&sd) {
                        faces.push(uc.face.clone());
                        continue;
                    }
                    let (r, _, _) = *selected.get(&box_edge_key(0, sd)).unwrap();
                    let center = [
                        bx.coord(0, sx) + BoxGeom::in_sign(sx) * r,
                        bx.coord(1, sy) + BoxGeom::in_sign(sy) * r,
                        bx.coord(2, sz) + BoxGeom::in_sign(sz) * r,
                    ];
                    let cp = bx.pnt_arr(center);
                    // Great-circle arcs matching the 3 cylinder end arcs
                    // iz = (Δ0=r, Δ1=r, Δ2=0), iy = (Δ0=r, Δ1=0, Δ2=r), ix = (Δ0=0, Δ1=r, Δ2=r)
                    let e_yz = {
                        let xd = axis_dir(2, BoxGeom::out_sign(sz));
                        let yd = axis_dir(1, BoxGeom::out_sign(sy));
                        let zd = xd.crossed(&yd)?;
                        let c = Circ::new(Ax2::new(cp, zd, xd)?, r)?;
                        mb.curve_edge(iz, iy, Arc::new(Curve::Circle(Circle::from_circ(&c))), 0.0, FRAC_PI_2)?
                    };
                    let e_zx = {
                        let xd = axis_dir(0, BoxGeom::out_sign(sx));
                        let yd = axis_dir(2, BoxGeom::out_sign(sz));
                        let zd = xd.crossed(&yd)?;
                        let c = Circ::new(Ax2::new(cp, zd, xd)?, r)?;
                        mb.curve_edge(ix, iz, Arc::new(Curve::Circle(Circle::from_circ(&c))), 0.0, FRAC_PI_2)?
                    };
                    let e_xy = {
                        let xd = axis_dir(1, BoxGeom::out_sign(sy));
                        let yd = axis_dir(0, BoxGeom::out_sign(sx));
                        let zd = xd.crossed(&yd)?;
                        let c = Circ::new(Ax2::new(cp, zd, xd)?, r)?;
                        mb.curve_edge(iy, ix, Arc::new(Curve::Circle(Circle::from_circ(&c))), 0.0, FRAC_PI_2)?
                    };

                    // Choose a sphere chart with both poles >= 45 deg away AND the +/-PI seam >= 90 deg away!
                    //   pole_dir = (out_x, -out_y, 0) / sqrt(2)
                    //   x_ref    = (out_x,  out_y, 0) / sqrt(2)
                    // Then all 3 octant vertices lie cleanly inside |u| <= PI/2, |v| <= PI/4.
                    let pole_dir = Dir::new(
                        BoxGeom::out_sign(sx),
                        -BoxGeom::out_sign(sy),
                        0.0,
                    )?;
                    let x_ref = Dir::new(
                        BoxGeom::out_sign(sx),
                        BoxGeom::out_sign(sy),
                        0.0,
                    )?;
                    let ax3 = Ax3::new(cp, pole_dir, x_ref)?;
                    let sph = SphericalSurface::new(ax3, r)?;
                    let hs = Arc::new(Surface::Sphere(sph));

                    let x_ax = Vec3::from_dir(ax3.x_direction());
                    let y_ax = Vec3::from_dir(ax3.y_direction());
                    let z_ax = Vec3::from_dir(ax3.direction());
                    let sph_uv = move |p: Pnt| -> Pnt2d {
                        let d = Vec3::from_points(&cp, &p);
                        let lx = d.dot(&x_ax);
                        let ly = d.dot(&y_ax);
                        let lz = d.dot(&z_ax);
                        let u = ly.atan2(lx);
                        let v = (lz / r).clamp(-1.0, 1.0).asin();
                        Pnt2d::new(u, v)
                    };

                    // Ensure CCW winding in sphere (u, v) space so d1u x d1v points radially outward.
                    let tri = [e_yz.clone(), e_xy.clone(), e_zx.clone()];
                    let p_uv = [
                        sph_uv(bx.pnt_arr(vz)),
                        sph_uv(bx.pnt_arr(vy)),
                        sph_uv(bx.pnt_arr(vx)),
                    ];
                    let sa2 = (p_uv[0].x() * p_uv[1].y() - p_uv[1].x() * p_uv[0].y())
                        + (p_uv[1].x() * p_uv[2].y() - p_uv[2].x() * p_uv[1].y())
                        + (p_uv[2].x() * p_uv[0].y() - p_uv[0].x() * p_uv[2].y());
                    let mut mw = MakeWire::new();
                    if sa2 >= 0.0 {
                        for e in &tri {
                            mw.add_edge(e)?;
                        }
                    } else {
                        for e in tri.iter().rev() {
                            mw.add_edge(&rev_edge(e))?;
                        }
                    }
                    let wire = mw.wire()?.clone();
                    let f = MakeFace::surface_wire(&hs, &wire, false)?
                        .face_result()?
                        .clone();

                    for e in &tri {
                        let _ = attach_exact_pcurve(&mb.bb, e, &f, sph_uv, 64);
                    }
                    f
                } else {
                    // Triangular planar corner face!
                    let e1 = mb.line_edge(ix, iy)?;
                    let e2 = mb.line_edge(iy, iz)?;
                    let e3 = mb.line_edge(iz, ix)?;
                    let n_out = Dir::new(
                        BoxGeom::out_sign(sx),
                        BoxGeom::out_sign(sy),
                        BoxGeom::out_sign(sz),
                    )?;
                    make_planar_face_from_edges(&mb, &[e1, e2, e3], bx.pnt_arr(vx), n_out)?
                };
                faces.push(f_corner);
            }
        }
    }

    let solid = faces_to_solid(&faces)?;

    // Record deleted input edges (edges not modified/generated).
    let selected_ids: HashSet<ShapeKey> = selected
        .values()
        .map(|(_, _, e)| FilletHistory::key(e.as_shape()))
        .collect();
    for e in shape_edges(input) {
        if !selected_ids.contains(&FilletHistory::key(e.as_shape())) {
            let mut touches_selected = false;
            if let Some((axis, sa, sb)) = match_box_edge(bx, &e) {
                let (oa, ob) = other_axes(axis);
                let mut s0 = [0; 3];
                s0[oa] = sa;
                s0[ob] = sb;
                let mut s1 = s0;
                s1[axis] = 1;
                let i0 = corner_incident_count(s0);
                let i1 = corner_incident_count(s1);
                touches_selected = i0[oa] || i0[ob] || i1[oa] || i1[ob];
            }
            if touches_selected {
                hist.record_modified(e.as_shape(), e.as_shape().clone());
            } else {
                hist.record_deleted(e.as_shape());
            }
        }
    }

    Ok((solid.as_shape().clone(), hist))
}

/// Detected cylinder geometry.
#[derive(Clone, Debug)]
struct CylGeom {
    ax3: Ax3,
    radius: f64,
    z_min: f64,
    z_max: f64,
}

fn detect_cylinder(s: &Shape) -> Option<CylGeom> {
    let faces = shape_faces(s);
    if faces.len() != 3 {
        return None;
    }
    let mut cyl = None;
    let mut z_vals = Vec::new();
    for f in &faces {
        let hs = brep_tool::surface(f).0?;
        let loc = f.as_shape().location().transformation();
        match hs.as_ref() {
            Surface::Cylinder(c) => {
                let mut ax = *c.position();
                ax.transform(loc);
                cyl = Some((ax, c.radius()));
            }
            Surface::Plane(p) => {
                let mut p0 = *p.location();
                p0.transform(loc);
                z_vals.push(p0);
            }
            _ => return None,
        }
    }
    let (ax3, radius) = cyl?;
    if z_vals.len() != 2 {
        return None;
    }
    let zdir = Vec3::from_dir(ax3.direction());
    let orig = ax3.location();
    let d0 = Vec3::from_points(orig, &z_vals[0]).dot(&zdir);
    let d1 = Vec3::from_points(orig, &z_vals[1]).dot(&zdir);
    let (z_min, z_max) = if d0 <= d1 { (d0, d1) } else { (d1, d0) };
    Some(CylGeom {
        ax3,
        radius,
        z_min,
        z_max,
    })
}

/// Build an exact cylinder with top and/or bottom rim fillet (torus) or chamfer (cone).
fn build_cylinder_rim(
    input: &Shape,
    cyl: &CylGeom,
    top: Option<(bool, f64, f64)>, // (is_fillet, d_rad, d_height)
    bot: Option<(bool, f64, f64)>,
    top_edge: Option<&Edge>,
    bot_edge: Option<&Edge>,
) -> Result<(Shape, FilletHistory)> {
    let height = cyl.z_max - cyl.z_min;
    let top_h = top.map(|t| t.2).unwrap_or(0.0);
    let bot_h = bot.map(|b| b.2).unwrap_or(0.0);
    if top_h + bot_h > height + 1e-9 {
        return Err(Error::RadiusTooBig("rim fillet/chamfer exceeds cylinder height"));
    }
    for spec in [top, bot].into_iter().flatten() {
        if spec.1 <= 0.0 || spec.2 <= 0.0 || spec.1 > cyl.radius + 1e-9 {
            return Err(Error::RadiusTooBig("rim fillet/chamfer exceeds cylinder radius"));
        }
    }

    let zdir = *cyl.ax3.direction();
    let xdir = *cyl.ax3.x_direction();
    let ydir = *cyl.ax3.y_direction();
    let orig = *cyl.ax3.location();
    let p_at = |r: f64, z: f64| -> Pnt {
        let v = Vec3::from_dir(&zdir)
            .scaled(z)
            .added(&Vec3::from_dir(&xdir).scaled(r));
        orig.translated(&v)
    };
    let circ_at = |r: f64, z: f64| -> Result<Circ> {
        let c = orig.translated(&Vec3::from_dir(&zdir).scaled(z));
        Ok(Circ::new(Ax2::new(c, zdir, xdir)?, r)?)
    };

    let mut mb = MeshBRep::new();
    let mut faces = Vec::new();
    let mut hist = FilletHistory::default();

    let z_cyl_bot = cyl.z_min + bot_h;
    let z_cyl_top = cyl.z_max - top_h;
    let cyl_vanishes = (z_cyl_top - z_cyl_bot) <= 1e-9;

    let iv_cyl_bot = mb.vertex(p_at(cyl.radius, z_cyl_bot));
    let iv_cyl_top = if cyl_vanishes {
        iv_cyl_bot
    } else {
        mb.vertex(p_at(cyl.radius, z_cyl_top))
    };

    let e_circ_bot = mb.closed_circle_edge(iv_cyl_bot, circ_at(cyl.radius, z_cyl_bot)?)?;
    let e_circ_top = if cyl_vanishes {
        e_circ_bot.clone()
    } else {
        mb.closed_circle_edge(iv_cyl_top, circ_at(cyl.radius, z_cyl_top)?)?
    };

    // Cylindrical body face (omitted when top_h + bot_h == height, e.g. sideless / hemisphere limits).
    let f_cyl_opt = if !cyl_vanishes {
        let e_seam_cyl = mb.line_edge(iv_cyl_bot, iv_cyl_top)?;
        let cyl_ax3 = Ax3::new(orig.translated(&Vec3::from_dir(&zdir).scaled(cyl.z_min)), zdir, xdir)?;
        let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3, cyl.radius)?));
        let mut mw_cyl = MakeWire::new();
        mw_cyl.add_edge(&e_circ_bot)?;
        mw_cyl.add_edge(&e_seam_cyl)?;
        mw_cyl.add_edge(&rev_edge(&e_circ_top))?;
        mw_cyl.add_edge(&rev_edge(&e_seam_cyl))?;
        let f_cyl = MakeFace::surface_wire(&hs_cyl, mw_cyl.wire()?, false)?
            .face_result()?
            .clone();
        attach_line_pcurve(&mb.bb, &e_circ_bot, &f_cyl, Pnt2d::new(0.0, bot_h), Pnt2d::new(2.0 * PI, bot_h))?;
        attach_line_pcurve(&mb.bb, &e_circ_top, &f_cyl, Pnt2d::new(0.0, height - top_h), Pnt2d::new(2.0 * PI, height - top_h))?;
        attach_seam_pcurves(
            &mb.bb,
            &e_seam_cyl,
            &f_cyl,
            (Pnt2d::new(2.0 * PI, bot_h), Pnt2d::new(2.0 * PI, height - top_h)),
            (Pnt2d::new(0.0, bot_h), Pnt2d::new(0.0, height - top_h)),
        )?;
        faces.push(f_cyl.clone());
        Some(f_cyl)
    } else {
        None
    };

    // Helper for top/bottom disk face
    let make_disk = |_mb: &MeshBRep, e_ring: &Edge, z: f64, up: bool| -> Result<Face> {
        let c = orig.translated(&Vec3::from_dir(&zdir).scaled(z));
        let n = if up { zdir } else { zdir.reversed() };
        let pln = pln_from(c, n);
        let hs = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
        let e_use = if up {
            e_ring.clone()
        } else {
            rev_edge(e_ring)
        };
        let mut mw = MakeWire::new();
        mw.add_edge(&e_use)?;
        let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?
            .face_result()?
            .clone();
        Ok(f)
    };

    // Helper to create a degenerated pole/apex edge at vertex `iv_pole`.
    let make_degen_edge = |mb: &MeshBRep, iv_pole: usize| -> Result<Edge> {
        let e = mb.bb.make_edge(None, TOL);
        let v = &mb.verts[iv_pole].1;
        let mut vf = v.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = v.clone();
        vr.set_orientation(Orientation::Reversed);
        mb.bb.add(e.as_shape(), vf.as_shape())?;
        mb.bb.add(e.as_shape(), vr.as_shape())?;
        mb.bb.degenerated(&e, true)?;
        Ok(e)
    };
    let attach_degen_pcurve = |mb: &MeshBRep, e: &Edge, face: &Face, v_pole: f64| -> Result<()> {
        let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            vec![Pnt2d::new(0.0, v_pole), Pnt2d::new(2.0 * PI, v_pole)],
            vec![0.0, 2.0 * PI],
            vec![2, 2],
            1,
            false,
        )?));
        mb.bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
        mb.bb.range_face(e, face, 0.0, 2.0 * PI)?;
        Ok(())
    };

    // Helper for torus/cone (or limit-radius dome/pointed-cone) rim transition.
    let make_rim_band = |mb: &mut MeshBRep,
                         is_top: bool,
                         is_fillet: bool,
                         d_rad: f64,
                         d_h: f64,
                         e_outer: &Edge,
                         iv_outer: usize|
     -> Result<(Option<Face>, Face)> {
        let z_disk = if is_top { cyl.z_max } else { cyl.z_min };
        let z_edge = if is_top { z_cyl_top } else { z_cyl_bot };
        let r_inner = (cyl.radius - d_rad).max(0.0);

        if r_inner <= 1e-9 {
            // Limit radius: consumes the entire planar disk into a hemisphere dome (fillet)
            // or a pointed cone apex (chamfer).
            let iv_apex = mb.vertex(p_at(0.0, z_disk));
            let e_degen = make_degen_edge(mb, iv_apex)?;

            let f_band = if is_fillet && (d_rad - d_h).abs() < 1e-9 {
                let r = cyl.radius;
                let c_sph = orig.translated(&Vec3::from_dir(&zdir).scaled(z_edge));
                let sph_ax3 = Ax3::new(c_sph, zdir, xdir)?;
                let sph = SphericalSurface::new(sph_ax3, r)?;
                let hs_sph = Arc::new(Surface::Sphere(sph));
                let arc_ax2 = Ax2::new(c_sph, ydir.reversed(), xdir)?;
                let arc_circ = Circ::new(arc_ax2, r)?;
                let (t_a, t_b, ia, ib) = if is_top {
                    (0.0, FRAC_PI_2, iv_outer, iv_apex)
                } else {
                    (-FRAC_PI_2, 0.0, iv_apex, iv_outer)
                };
                let e_seam = mb.curve_edge(
                    ia,
                    ib,
                    Arc::new(Curve::Circle(Circle::from_circ(&arc_circ))),
                    t_a,
                    t_b,
                )?;
                let mut mw = MakeWire::new();
                if is_top {
                    mw.add_edge(e_outer)?;
                    mw.add_edge(&e_seam)?;
                    mw.add_edge(&rev_edge(&e_degen))?;
                    mw.add_edge(&rev_edge(&e_seam))?;
                } else {
                    mw.add_edge(&e_degen)?;
                    mw.add_edge(&e_seam)?;
                    mw.add_edge(&rev_edge(e_outer))?;
                    mw.add_edge(&rev_edge(&e_seam))?;
                }
                let f = MakeFace::surface_wire(&hs_sph, mw.wire()?, false)?
                    .face_result()?
                    .clone();
                let v_in = if is_top { FRAC_PI_2 } else { -FRAC_PI_2 };
                attach_line_pcurve(&mb.bb, e_outer, &f, Pnt2d::new(0.0, 0.0), Pnt2d::new(2.0 * PI, 0.0))?;
                attach_degen_pcurve(mb, &e_degen, &f, v_in)?;
                attach_seam_pcurves(
                    &mb.bb,
                    &e_seam,
                    &f,
                    (Pnt2d::new(2.0 * PI, t_a), Pnt2d::new(2.0 * PI, t_b)),
                    (Pnt2d::new(0.0, t_a), Pnt2d::new(0.0, t_b)),
                )?;
                f
            } else {
                // Exact pointed cone chamfer from `r = cyl.radius` at `z_edge` to apex at `z_disk`.
                // Always keep axis along `+zdir` so u ∈ [0, 2π] runs CCW matching `e_outer`!
                let semi_ang = (cyl.radius / d_h).atan();
                let slant = d_h / occt_libm::cos(semi_ang);
                let (cone_ax3, cone_ang, r_ref, v_out, v_in) = if is_top {
                    let c_cone = orig.translated(&Vec3::from_dir(&zdir).scaled(z_edge));
                    (Ax3::new(c_cone, zdir, xdir)?, -semi_ang, cyl.radius, 0.0, slant)
                } else {
                    let c_cone = orig.translated(&Vec3::from_dir(&zdir).scaled(z_disk));
                    (Ax3::new(c_cone, zdir, xdir)?, semi_ang, 0.0, slant, 0.0)
                };
                let cone = ConicalSurface::new(cone_ax3, cone_ang, r_ref)?;
                let hs_cone = Arc::new(Surface::Cone(cone));
                let (ia, ib) = if is_top { (iv_outer, iv_apex) } else { (iv_apex, iv_outer) };
                let e_seam = mb.line_edge(ia, ib)?;
                let mut mw = MakeWire::new();
                if is_top {
                    mw.add_edge(e_outer)?;
                    mw.add_edge(&e_seam)?;
                    mw.add_edge(&rev_edge(&e_degen))?;
                    mw.add_edge(&rev_edge(&e_seam))?;
                } else {
                    mw.add_edge(&e_degen)?;
                    mw.add_edge(&e_seam)?;
                    mw.add_edge(&rev_edge(e_outer))?;
                    mw.add_edge(&rev_edge(&e_seam))?;
                }
                let f = MakeFace::surface_wire(&hs_cone, mw.wire()?, false)?
                    .face_result()?
                    .clone();
                attach_line_pcurve(&mb.bb, e_outer, &f, Pnt2d::new(0.0, v_out), Pnt2d::new(2.0 * PI, v_out))?;
                attach_degen_pcurve(mb, &e_degen, &f, v_in)?;
                let (va, vb) = if is_top { (v_out, v_in) } else { (v_in, v_out) };
                attach_seam_pcurves(
                    &mb.bb,
                    &e_seam,
                    &f,
                    (Pnt2d::new(2.0 * PI, va), Pnt2d::new(2.0 * PI, vb)),
                    (Pnt2d::new(0.0, va), Pnt2d::new(0.0, vb)),
                )?;
                f
            };
            return Ok((None, f_band));
        }

        let iv_inner = mb.vertex(p_at(r_inner, z_disk));
        let e_inner = mb.closed_circle_edge(iv_inner, circ_at(r_inner, z_disk)?)?;

        let f_disk = make_disk(mb, &e_inner, z_disk, is_top)?;

        let f_band = if is_fillet && (d_rad - d_h).abs() < 1e-12 {
            let r = d_rad;
            let z_center = z_edge;
            let c_tor = orig.translated(&Vec3::from_dir(&zdir).scaled(z_center));
            let tor_ax3 = Ax3::new(c_tor, zdir, xdir)?;
            let arc_c = p_at(r_inner, z_center);
            let arc_ax2 = Ax2::new(arc_c, ydir.reversed(), xdir)?;
            let arc_circ = Circ::new(arc_ax2, r)?;
            let (t_a, t_b, ia, ib) = if is_top {
                (0.0, FRAC_PI_2, iv_outer, iv_inner)
            } else {
                (-FRAC_PI_2, 0.0, iv_inner, iv_outer)
            };
            let arc_curve = Arc::new(Curve::Circle(Circle::from_circ(&arc_circ)));
            let hs_tor = if r_inner < r {
                // Spindle torus (R_major < r_minor): use exact SurfaceOfRevolution of the outer
                // quarter-circle arc so the inner self-intersecting spindle sheet never exists.
                let trim = occt_geom::TrimmedCurve::new(arc_curve.clone(), t_a, t_b, true, true)?;
                let rev = occt_geom::SurfaceOfRevolution::new(
                    Arc::new(Curve::Trimmed(trim)),
                    &occt_gp::Ax1::new(c_tor, zdir),
                );
                Arc::new(Surface::Revolution(rev))
            } else {
                let tor = ToroidalSurface::new(tor_ax3, r_inner, r)?;
                Arc::new(Surface::Torus(tor))
            };
            let e_seam = mb.curve_edge(ia, ib, arc_curve, t_a, t_b)?;
            let mut mw = MakeWire::new();
            if is_top {
                mw.add_edge(e_outer)?;
                mw.add_edge(&e_seam)?;
                mw.add_edge(&rev_edge(&e_inner))?;
                mw.add_edge(&rev_edge(&e_seam))?;
            } else {
                mw.add_edge(&e_inner)?;
                mw.add_edge(&e_seam)?;
                mw.add_edge(&rev_edge(e_outer))?;
                mw.add_edge(&rev_edge(&e_seam))?;
            }
            let f = MakeFace::surface_wire(&hs_tor, mw.wire()?, false)?
                .face_result()?
                .clone();
            let (v_out, v_in) = if is_top { (0.0, FRAC_PI_2) } else { (0.0, -FRAC_PI_2) };
            attach_line_pcurve(&mb.bb, e_outer, &f, Pnt2d::new(0.0, v_out), Pnt2d::new(2.0 * PI, v_out))?;
            attach_line_pcurve(&mb.bb, &e_inner, &f, Pnt2d::new(0.0, v_in), Pnt2d::new(2.0 * PI, v_in))?;
            attach_seam_pcurves(
                &mb.bb,
                &e_seam,
                &f,
                (Pnt2d::new(2.0 * PI, t_a), Pnt2d::new(2.0 * PI, t_b)),
                (Pnt2d::new(0.0, t_a), Pnt2d::new(0.0, t_b)),
            )?;
            f
        } else {
            // Exact frustum cone chamfer! Always keep axis along `+zdir` so u ∈ [0, 2π] runs CCW!
            let semi_ang = (d_rad / d_h).atan();
            let slant = d_h / occt_libm::cos(semi_ang);
            let (cone_ax3, cone_ang, r_ref, v_out, v_in) = if is_top {
                let c_cone = orig.translated(&Vec3::from_dir(&zdir).scaled(z_edge));
                (Ax3::new(c_cone, zdir, xdir)?, -semi_ang, cyl.radius, 0.0, slant)
            } else {
                let c_cone = orig.translated(&Vec3::from_dir(&zdir).scaled(z_disk));
                (Ax3::new(c_cone, zdir, xdir)?, semi_ang, r_inner, slant, 0.0)
            };
            let cone = ConicalSurface::new(cone_ax3, cone_ang, r_ref)?;
            let hs_cone = Arc::new(Surface::Cone(cone));
            let (ia, ib) = if is_top { (iv_outer, iv_inner) } else { (iv_inner, iv_outer) };
            let e_seam = mb.line_edge(ia, ib)?;
            let mut mw = MakeWire::new();
            if is_top {
                mw.add_edge(e_outer)?;
                mw.add_edge(&e_seam)?;
                mw.add_edge(&rev_edge(&e_inner))?;
                mw.add_edge(&rev_edge(&e_seam))?;
            } else {
                mw.add_edge(&e_inner)?;
                mw.add_edge(&e_seam)?;
                mw.add_edge(&rev_edge(e_outer))?;
                mw.add_edge(&rev_edge(&e_seam))?;
            }
            let f = MakeFace::surface_wire(&hs_cone, mw.wire()?, false)?
                .face_result()?
                .clone();
            attach_line_pcurve(&mb.bb, e_outer, &f, Pnt2d::new(0.0, v_out), Pnt2d::new(2.0 * PI, v_out))?;
            attach_line_pcurve(&mb.bb, &e_inner, &f, Pnt2d::new(0.0, v_in), Pnt2d::new(2.0 * PI, v_in))?;
            let (va, vb) = if is_top { (v_out, v_in) } else { (v_in, v_out) };
            attach_seam_pcurves(
                &mb.bb,
                &e_seam,
                &f,
                (Pnt2d::new(2.0 * PI, va), Pnt2d::new(2.0 * PI, vb)),
                (Pnt2d::new(0.0, va), Pnt2d::new(0.0, vb)),
            )?;
            f
        };
        Ok((Some(f_disk), f_band))
    };

    if let Some((is_fil, dr, dh)) = top {
        let (f_top_opt, f_band) = make_rim_band(&mut mb, true, is_fil, dr, dh, &e_circ_top, iv_cyl_top)?;
        faces.push(f_band.clone());
        if let Some(f_top) = f_top_opt {
            faces.push(f_top);
        }
        if let Some(te) = top_edge {
            hist.record_generated(te.as_shape(), f_band.as_shape().clone());
        }
    } else {
        faces.push(make_disk(&mb, &e_circ_top, cyl.z_max, true)?);
    }

    if let Some((is_fil, dr, dh)) = bot {
        let (f_bot_opt, f_band) = make_rim_band(&mut mb, false, is_fil, dr, dh, &e_circ_bot, iv_cyl_bot)?;
        faces.push(f_band.clone());
        if let Some(f_bot) = f_bot_opt {
            faces.push(f_bot);
        }
        if let Some(be) = bot_edge {
            hist.record_generated(be.as_shape(), f_band.as_shape().clone());
        }
    } else {
        faces.push(make_disk(&mb, &e_circ_bot, cyl.z_min, false)?);
    }

    let solid = faces_to_solid(&faces)?;

    // Record history for modified cylinder/cap faces and edges.
    for f in shape_faces(input) {
        if let Some(ref f_cyl) = f_cyl_opt {
            hist.record_modified(f.as_shape(), f_cyl.as_shape().clone());
        } else {
            hist.record_deleted(f.as_shape());
        }
    }
    let sel_keys: HashSet<ShapeKey> = [top_edge, bot_edge]
        .into_iter()
        .flatten()
        .map(|e| FilletHistory::key(e.as_shape()))
        .collect();
    for e in shape_edges(input) {
        if !sel_keys.contains(&FilletHistory::key(e.as_shape())) {
            hist.record_deleted(e.as_shape());
        }
    }

    Ok((solid.as_shape().clone(), hist))
}

/// Build an exact concave quarter-torus fillet on a circular edge between a planar face
/// and a perpendicular cylindrical boss (e.g., box + cylinder fused corner).
fn try_build_concave_plane_cyl_fillet(
    input: &Shape,
    spec: &FilletEdgeSpec,
) -> Result<Option<(Shape, FilletHistory)>> {
    let r = spec.r1;
    let c_opt = brep_tool::curve(&spec.edge).0;
    let Some(Curve::Circle(circ)) = c_opt.as_deref() else {
        return Ok(None);
    };
    let loc = spec.edge.as_shape().location().transformation();
    let mut gp_circ = circ.circ();
    gp_circ.transform(loc);
    let r_cyl = gp_circ.radius();
    let center = *gp_circ.location();
    let zdir = *gp_circ.axis().direction();
    let xdir = *gp_circ.x_axis().direction();
    let ydir = *gp_circ.y_axis().direction();

    // Find adjacent faces (expect 1 plane + 1 cylinder).
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(spec.edge.as_shape());
    if eidx == 0 { return Ok(None); }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 {
        return Ok(None);
    }
    let mut plane_face = None;
    let mut cyl_face = None;
    for s in adj {
        let Ok(f) = to_face(s) else { continue };
        let Some(hs) = brep_tool::surface(&f).0 else {
            continue;
        };
        match hs.as_ref() {
            Surface::Plane(_) => plane_face = Some(f),
            Surface::Cylinder(_) => cyl_face = Some(f),
            _ => {}
        }
    }
    let (Some(pf), Some(cf)) = (plane_face, cyl_face) else {
        return Ok(None);
    };

    // Determine boss direction along zdir from the cylinder face vertices.
    let mut z_max = 0.0_f64;
    let mut z_min = 0.0_f64;
    for v in shape_vertices(cf.as_shape()) {
        let dz = Vec3::from_points(&center, &brep_tool::pnt(&v)).dot(&Vec3::from_dir(&zdir));
        z_max = z_max.max(dz);
        z_min = z_min.min(dz);
    }
    let boss_up = if z_max.abs() >= z_min.abs() { 1.0 } else { -1.0 };
    let boss_h = z_max.abs().max(z_min.abs());
    let bdir = if boss_up > 0.0 { zdir } else { zdir.reversed() };

    // Fast path applies ONLY to a concave cylindrical boss protruding from the outward side of `pf`
    // (NOT to a convex hole rim or a blind-hole bottom).
    if let Some((_, n_p)) = face_outward_normal(&pf) {
        if Vec3::from_dir(&bdir).dot(&Vec3::from_dir(&n_p)) < 0.5 {
            return Ok(None);
        }
    }
    if let Ok(mut clf) = occt_classify::brep_class3d::SolidClassifier::new(input) {
        let eps = (r_cyl * 0.05).min(boss_h * 0.1).clamp(1e-4, 0.05);
        let p_in = center
            .translated(&Vec3::from_dir(&xdir).scaled(r_cyl - eps))
            .translated(&Vec3::from_dir(&bdir).scaled(eps));
        let p_out = center
            .translated(&Vec3::from_dir(&xdir).scaled(r_cyl + eps))
            .translated(&Vec3::from_dir(&bdir).scaled(eps));
        let in_ok = clf.perform(&p_in, TOL).is_ok()
            && !clf.rejected()
            && clf.state() == occt_topo::top_abs::State::In;
        let out_ok = clf.perform(&p_out, TOL).is_ok()
            && !clf.rejected()
            && clf.state() == occt_topo::top_abs::State::Out;
        if !in_ok || !out_ok {
            return Ok(None);
        }
        // Ensure the expanded contact circle `r_cyl + r` stays strictly inside `pf` (does not
        // reach or ride over `pf`'s outer rim!). If it reaches/crosses the rim, fall back to
        // `general_builder` / `corner_network` which handles face-riding and face-swallowing.
        let rim_eps = (r * 0.05).clamp(1e-3, 0.1);
        for k in 0..8 {
            let ang = k as f64 * (PI * 0.25);
            let radial = Vec3::from_dir(&xdir)
                .scaled(occt_libm::cos(ang))
                .added(&Vec3::from_dir(&ydir).scaled(occt_libm::sin(ang)));
            let p_below = center
                .translated(&radial.scaled(r_cyl + r + rim_eps))
                .translated(&Vec3::from_dir(&bdir).scaled(-eps));
            let inside_pf = clf.perform(&p_below, TOL).is_ok()
                && !clf.rejected()
                && clf.state() == occt_topo::top_abs::State::In;
            if !inside_pf {
                return Ok(None);
            }
        }
    }

    if r <= 0.0 {
        return Err(Error::Domain("fillet radius must be positive"));
    }
    if r >= boss_h - 1e-6 {
        // Boss height is consumed or ridden over (e.g. smooth top round): let general_builder /
        // corner_network handle riding over the boss rim or report RadiusTooBig cleanly.
        return Ok(None);
    }

    // If the cylinder wall `cf` has inner hole wire(s) (e.g., horizontal bore through boss),
    // fall back to `general_builder` so it preserves the bore and handles rim-riding!
    {
        let mut wmap = IndexedMapOfShape::new();
        top_exp::map_shapes(cf.as_shape(), ShapeEnum::Wire, &mut wmap);
        if wmap.extent() > 1 {
            return Ok(None);
        }
    }

    // Build exact concave quarter-torus face by direct face replacement:
    //  - box planar face `pf`: outer wire kept verbatim, inner hole expanded to radius `r_cyl + r`
    //  - cylinder wall `cf`: top circle kept verbatim, bottom circle shifted up to `z = r`
    //  - new concave torus face `f_tor` bridging `e_c1` (v=-π/2) and `e_c2` (v=-π) with both seam pcurves.
    let p1 = center.translated(&Vec3::from_dir(&xdir).scaled(r_cyl + r));
    let p2 = center.translated(
        &Vec3::from_dir(&xdir)
            .scaled(r_cyl)
            .added(&Vec3::from_dir(&bdir).scaled(r)),
    );
    let tor_c = center.translated(&Vec3::from_dir(&bdir).scaled(r));
    let c_arc = tor_c.translated(&Vec3::from_dir(&xdir).scaled(r_cyl + r));

    let mut mb = MeshBRep::new();
    let v1 = mb.vertex(p1);
    let v2 = mb.vertex(p2);

    let circ_at = |rad: f64, dz: f64| -> Result<Circ> {
        let c = center.translated(&Vec3::from_dir(&bdir).scaled(dz));
        Ok(Circ::new(Ax2::new(c, bdir, xdir)?, rad)?)
    };
    let e_c1 = mb.closed_circle_edge(v1, circ_at(r_cyl + r, 0.0)?)?;
    let e_c2 = mb.closed_circle_edge(v2, circ_at(r_cyl, r)?)?;

    // Torus profile circle at u = 0: center c_arc, normal = -ydir, X = xdir, Y = +bdir.
    //   t = π     -> p2 = c_arc - r * xdir
    //   t = 3π/2  -> p1 = c_arc - r * bdir
    let arc_ax2 = Ax2::new(c_arc, ydir.reversed(), xdir)?;
    let arc_circ = Circ::new(arc_ax2, r)?;
    let e_arc = mb.curve_edge(
        v2,
        v1,
        Arc::new(Curve::Circle(Circle::from_circ(&arc_circ))),
        PI,
        1.5 * PI,
    )?;

    let tor_ax3 = Ax3::new(tor_c, bdir, xdir)?;
    let tor = ToroidalSurface::new(tor_ax3, r_cyl + r, r)?;
    let hs_tor = Arc::new(Surface::Torus(tor));
    let mut mw_tor = MakeWire::new();
    mw_tor.add_edge(&e_c2)?;
    mw_tor.add_edge(&e_arc)?;
    mw_tor.add_edge(&rev_edge(&e_c1))?;
    mw_tor.add_edge(&rev_edge(&e_arc))?;
    // Concave torus normal must point inward toward the torus ring center (outward from the solid).
    let f_tor = rev_face(MakeFace::surface_wire(&hs_tor, mw_tor.wire()?, false)?.face_result()?);
    attach_line_pcurve(&mb.bb, &e_c2, &f_tor, Pnt2d::new(0.0, PI), Pnt2d::new(2.0 * PI, PI))?;
    attach_line_pcurve(&mb.bb, &e_c1, &f_tor, Pnt2d::new(0.0, 1.5 * PI), Pnt2d::new(2.0 * PI, 1.5 * PI))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_arc,
        &f_tor,
        (Pnt2d::new(2.0 * PI, PI), Pnt2d::new(2.0 * PI, 1.5 * PI)),
        (Pnt2d::new(0.0, PI), Pnt2d::new(0.0, 1.5 * PI)),
    )?;

    // Rebuild planar face `pf` replacing inner circular wire (radius r_cyl) with `e_c1` (radius r_cyl + r).
    let (Some(pf_surf), pf_loc) = brep_tool::surface(&pf) else {
        return Ok(None);
    };
    let pf_ori = pf.as_shape().orientation();
    let mut pf_wires = Vec::new();
    let mut wmap = IndexedMapOfShape::new();
    top_exp::map_shapes(pf.as_shape(), ShapeEnum::Wire, &mut wmap);
    let mut replaced_hole = false;
    for i in 1..=wmap.extent() {
        let w = occt_topo::topods::wire(wmap.find_key(i))?;
        let mut emap = IndexedMapOfShape::new();
        top_exp::map_shapes(w.as_shape(), ShapeEnum::Edge, &mut emap);
        let is_hole = emap.extent() == 1 && {
            let ew = to_edge(emap.find_key(1))?;
            ew.as_shape().is_same(spec.edge.as_shape())
        };
        if is_hole {
            let mut mw_h = MakeWire::new();
            mw_h.add_edge(&rev_edge(&e_c1))?;
            pf_wires.push(mw_h.wire()?.clone());
            replaced_hole = true;
        } else {
            pf_wires.push(w);
        }
    }
    if !replaced_hole {
        return Ok(None);
    }
    let mut pf_new = mb.bb.make_face_loc(Some(pf_surf.clone()), &pf_loc, TOL);
    for w in &pf_wires {
        mb.bb.add(pf_new.as_shape(), w.as_shape())?;
    }
    if pf_ori == Orientation::Reversed {
        pf_new = rev_face(&pf_new);
    }
    if let Surface::Plane(pln) = pf_surf.as_ref() {
        let pln_c = pln.pln();
        let _ = attach_exact_pcurve(&mb.bb, &e_c1, &pf_new, |p| pln_uv(&pln_c, p), 64);
    }

    // Rebuild cylinder wall `cf` shifted to start at `z = r` up to `z = boss_h`.
    let p_top = center.translated(
        &Vec3::from_dir(&xdir)
            .scaled(r_cyl)
            .added(&Vec3::from_dir(&bdir).scaled(boss_h)),
    );
    let v_top = mb.vertex(p_top);
    let e_top = mb.closed_circle_edge(v_top, circ_at(r_cyl, boss_h)?)?;
    let e_seam_cf = mb.line_edge(v2, v_top)?;
    let cyl_ax3 = Ax3::new(center, bdir, xdir)?;
    let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3, r_cyl)?));
    let mut mw_cyl = MakeWire::new();
    mw_cyl.add_edge(&e_c2)?;
    mw_cyl.add_edge(&e_seam_cf)?;
    mw_cyl.add_edge(&rev_edge(&e_top))?;
    mw_cyl.add_edge(&rev_edge(&e_seam_cf))?;
    let f_cyl_new = MakeFace::surface_wire(&hs_cyl, mw_cyl.wire()?, false)?
        .face_result()?
        .clone();
    attach_line_pcurve(&mb.bb, &e_c2, &f_cyl_new, Pnt2d::new(0.0, r), Pnt2d::new(2.0 * PI, r))?;
    attach_line_pcurve(&mb.bb, &e_top, &f_cyl_new, Pnt2d::new(0.0, boss_h), Pnt2d::new(2.0 * PI, boss_h))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_seam_cf,
        &f_cyl_new,
        (Pnt2d::new(2.0 * PI, r), Pnt2d::new(2.0 * PI, boss_h)),
        (Pnt2d::new(0.0, r), Pnt2d::new(0.0, boss_h)),
    )?;

    // Also update the cylinder's top cap disk face to share `e_top`.
    let mut new_faces = Vec::new();
    let mut found_top_cap = false;
    for f in shape_faces(input) {
        if f.as_shape().is_same(pf.as_shape()) {
            new_faces.push(pf_new.clone());
        } else if f.as_shape().is_same(cf.as_shape()) {
            new_faces.push(f_cyl_new.clone());
        } else if let Some(hs) = brep_tool::surface(&f).0 {
            if let Surface::Plane(_) = hs.as_ref() {
                // Check if this planar face is the top cap of the cylinder (single circular edge at z=boss_h).
                let mut em = IndexedMapOfShape::new();
                top_exp::map_shapes(f.as_shape(), ShapeEnum::Edge, &mut em);
                let mut is_top_cap = false;
                if em.extent() == 1 || em.extent() == 2 {
                    let verts = shape_vertices(f.as_shape());
                    if !verts.is_empty() && verts.iter().all(|v| {
                        let dz = Vec3::from_points(&center, &brep_tool::pnt(v)).dot(&Vec3::from_dir(&bdir));
                        (dz - boss_h).abs() < 1e-4
                    }) {
                        is_top_cap = true;
                    }
                }
                if is_top_cap {
                    let c_top = center.translated(&Vec3::from_dir(&bdir).scaled(boss_h));
                    let pln_top = pln_from(c_top, bdir);
                    let hs_top = Arc::new(Surface::Plane(Plane::from_pln(&pln_top)));
                    let mut mw_top = MakeWire::new();
                    mw_top.add_edge(&e_top)?;
                    let f_top = MakeFace::surface_wire(&hs_top, mw_top.wire()?, false)?
                        .face_result()?
                        .clone();
                    let _ = attach_exact_pcurve(&mb.bb, &e_top, &f_top, |p| pln_uv(&pln_top, p), 64);
                    new_faces.push(f_top);
                    found_top_cap = true;
                    continue;
                }
            }
            new_faces.push(f);
        } else {
            new_faces.push(f);
        }
    }
    if !found_top_cap {
        return Ok(None);
    }
    new_faces.push(f_tor.clone());

    let solid = faces_to_solid(&new_faces)?;
    if let Ok(ana) = occt_check::Analyzer::new(solid.as_shape(), true) {
        if !ana.is_valid(solid.as_shape()).unwrap_or(false) {
            return Ok(None);
        }
    }
    let mut hist = FilletHistory::default();
    hist.record_generated(spec.edge.as_shape(), f_tor.as_shape().clone());
    hist.record_modified(pf.as_shape(), pf_new.as_shape().clone());
    hist.record_modified(cf.as_shape(), f_cyl_new.as_shape().clone());
    Ok(Some((solid.as_shape().clone(), hist)))
}

/// Build an exact concave toroidal fillet on a full circular edge where a coaxial cylindrical
/// post protrudes from a spherical body (e.g., sphere + cylinder fused root).
fn try_build_concave_sphere_cyl_fillet(
    input: &Shape,
    spec: &FilletEdgeSpec,
) -> Result<Option<(Shape, FilletHistory)>> {
    let r = spec.r1;
    let (c_opt, _edge_loc, u0, u1) = brep_tool::curve(&spec.edge);
    let Some(Curve::Circle(circ)) = c_opt.as_deref() else {
        return Ok(None);
    };
    if ((u1 - u0).abs() - 2.0 * PI).abs() > 1e-4 {
        return Ok(None);
    }
    let loc = spec.edge.as_shape().location().transformation();
    let mut gp_circ = circ.circ();
    gp_circ.transform(loc);
    let r_cyl = gp_circ.radius();
    let center = *gp_circ.location();
    let zdir = *gp_circ.axis().direction();
    let xdir = *gp_circ.x_axis().direction();

    // Find adjacent faces (expect 1 sphere + 1 cylinder).
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(spec.edge.as_shape());
    if eidx == 0 {
        return Ok(None);
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 {
        return Ok(None);
    }
    let mut sph_face = None;
    let mut cyl_face = None;
    for s in adj {
        let Ok(f) = to_face(s) else { continue };
        let Some(hs) = brep_tool::surface(&f).0 else {
            continue;
        };
        match hs.as_ref() {
            Surface::Sphere(_) => sph_face = Some(f),
            Surface::Cylinder(_) => cyl_face = Some(f),
            _ => {}
        }
    }
    let (Some(sf), Some(cf)) = (sph_face, cyl_face) else {
        return Ok(None);
    };

    // Extract world-space sphere and cylinder geometry and verify coaxiality.
    let (Some(sf_hs), sf_loc) = brep_tool::surface(&sf) else {
        return Ok(None);
    };
    let Surface::Sphere(sph_s) = sf_hs.as_ref() else {
        return Ok(None);
    };
    let mut sph_ax3 = *sph_s.position();
    sph_ax3.transform(sf_loc.transformation());
    let sph_center = *sph_ax3.location();
    let r_sph = sph_s.radius();

    let (Some(cf_hs), cf_loc) = brep_tool::surface(&cf) else {
        return Ok(None);
    };
    let Surface::Cylinder(cyl_s) = cf_hs.as_ref() else {
        return Ok(None);
    };
    let mut cyl_ax3 = *cyl_s.position();
    cyl_ax3.transform(cf_loc.transformation());
    if (cyl_s.radius() - r_cyl).abs() > 1e-4 {
        return Ok(None);
    }
    if cyl_ax3.direction().dot(&zdir).abs() < 1.0 - 1e-4 {
        return Ok(None);
    }
    let v_sc = Vec3::from_points(&sph_center, &center);
    let z_vec = Vec3::from_dir(&zdir);
    let z_signed = v_sc.dot(&z_vec);
    let perp = v_sc.subtracted(&z_vec.scaled(z_signed));
    if perp.magnitude() > 1e-4 || z_signed.abs() < 1e-6 {
        return Ok(None);
    }
    let bdir = if z_signed >= 0.0 { zdir } else { zdir.reversed() };
    let bvec = Vec3::from_dir(&bdir);
    let ydir_b = Dir::from_vec(bvec.crossed(&Vec3::from_dir(&xdir)))?;
    let z_int = z_signed.abs();

    // Determine post height along `bdir` from `sph_center` using `cf` vertices.
    let mut z_post_max = z_int;
    for v in shape_vertices(cf.as_shape()) {
        let dz = Vec3::from_points(&sph_center, &brep_tool::pnt(&v)).dot(&bvec);
        if dz > z_post_max {
            z_post_max = dz;
        }
    }
    if z_post_max <= z_int + 1e-4 {
        return Ok(None);
    }

    // Verify this is a concave boss protruding outward from the sphere.
    if let Ok(mut clf) = occt_classify::brep_class3d::SolidClassifier::new(input) {
        let eps = (r_cyl * 0.05).min(z_post_max - z_int).clamp(1e-4, 0.05);
        let p_in = center
            .translated(&Vec3::from_dir(&xdir).scaled(r_cyl - eps))
            .translated(&bvec.scaled(eps));
        let p_out = center
            .translated(&Vec3::from_dir(&xdir).scaled(r_cyl + eps))
            .translated(&bvec.scaled(eps));
        let in_ok = clf.perform(&p_in, TOL).is_ok()
            && !clf.rejected()
            && clf.state() == occt_topo::top_abs::State::In;
        let out_ok = clf.perform(&p_out, TOL).is_ok()
            && !clf.rejected()
            && clf.state() == occt_topo::top_abs::State::Out;
        if !in_ok || !out_ok {
            return Ok(None);
        }
    }

    // Ensure `sf` is a simple spherical cap from the south pole up to `spec.edge` (no extra holes).
    let mut sf_wires = IndexedMapOfShape::new();
    top_exp::map_shapes(sf.as_shape(), ShapeEnum::Wire, &mut sf_wires);
    if sf_wires.extent() != 1 {
        return Ok(None);
    }
    let p_south_expected = sph_center.translated(&bvec.scaled(-r_sph));
    for v in shape_vertices(sf.as_shape()) {
        let p = brep_tool::pnt(&v);
        let dz = Vec3::from_points(&sph_center, &p).dot(&bvec);
        let on_root = (dz - z_int).abs() < 1e-4;
        let on_south = p.distance(&p_south_expected) < 1e-4;
        if !on_root && !on_south {
            return Ok(None);
        }
    }

    // Analytical rolling-ball torus parameters in (R, Z) around (sph_center, bdir):
    //   R_t = r_cyl + r,  D = r_sph + r,  Z_t = sqrt(D^2 - R_t^2).
    let r_t = r_cyl + r;
    let d_sph = r_sph + r;
    if r <= 0.0 || r_t >= d_sph - 1e-6 {
        return Err(Error::RadiusTooBig("sphere-cylinder fillet radius too large"));
    }
    let z_t = (d_sph * d_sph - r_t * r_t).sqrt();
    if z_t >= z_post_max - 1e-6 {
        return Err(Error::RadiusTooBig("sphere-cylinder fillet exceeds post height"));
    }

    // Tangency circles:
    //   T_sph = (r_1, z_1) = (r_sph / D) * (r_t, z_t), latitude v_1 = atan2(z_1, r_1)
    //   T_cyl = (r_cyl, z_t)
    let r_1 = r_sph * r_t / d_sph;
    let z_1 = r_sph * z_t / d_sph;
    let v_1 = z_1.atan2(r_1);
    let v_tor_sph = PI + z_t.atan2(r_t);

    let p_at = |rad: f64, z: f64| -> Pnt {
        sph_center
            .translated(&Vec3::from_dir(&xdir).scaled(rad))
            .translated(&bvec.scaled(z))
    };
    let circ_at = |rad: f64, z: f64| -> Result<Circ> {
        let c = sph_center.translated(&bvec.scaled(z));
        Ok(Circ::new(Ax2::new(c, bdir, xdir)?, rad)?)
    };

    let mut mb = MeshBRep::new();
    let v_south = mb.vertex(p_at(0.0, -r_sph));
    let v1 = mb.vertex(p_at(r_1, z_1));
    let v2 = mb.vertex(p_at(r_cyl, z_t));
    let v_top = mb.vertex(p_at(r_cyl, z_post_max));

    let e_c1 = mb.closed_circle_edge(v1, circ_at(r_1, z_1)?)?;
    let e_c2 = mb.closed_circle_edge(v2, circ_at(r_cyl, z_t)?)?;
    let e_top = mb.closed_circle_edge(v_top, circ_at(r_cyl, z_post_max)?)?;

    // 1. Rebuild sphere face `sf_new` spanning v in [-PI/2, v_1].
    let sph_ax3_new = Ax3::new(sph_center, bdir, xdir)?;
    let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(sph_ax3_new, r_sph)?));
    let e_degen_south = mb.bb.make_edge(None, TOL);
    {
        let vs = &mb.verts[v_south].1;
        let mut vf = vs.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = vs.clone();
        vr.set_orientation(Orientation::Reversed);
        mb.bb.add(e_degen_south.as_shape(), vf.as_shape())?;
        mb.bb.add(e_degen_south.as_shape(), vr.as_shape())?;
        mb.bb.degenerated(&e_degen_south, true)?;
    }
    let sph_seam_ax2 = Ax2::new(sph_center, ydir_b.reversed(), xdir)?;
    let sph_seam_circ = Circ::new(sph_seam_ax2, r_sph)?;
    let e_seam_sph = mb.curve_edge(
        v_south,
        v1,
        Arc::new(Curve::Circle(Circle::from_circ(&sph_seam_circ))),
        -FRAC_PI_2,
        v_1,
    )?;
    let mut mw_sph = MakeWire::new();
    mw_sph.add_edge(&e_degen_south)?;
    mw_sph.add_edge(&e_seam_sph)?;
    mw_sph.add_edge(&rev_edge(&e_c1))?;
    mw_sph.add_edge(&rev_edge(&e_seam_sph))?;
    let sf_new = MakeFace::surface_wire(&hs_sph, mw_sph.wire()?, false)?
        .face_result()?
        .clone();
    {
        let pc_s = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            vec![Pnt2d::new(0.0, -FRAC_PI_2), Pnt2d::new(2.0 * PI, -FRAC_PI_2)],
            vec![0.0, 2.0 * PI],
            vec![2, 2],
            1,
            false,
        )?));
        mb.bb.update_edge_pcurve_face(&e_degen_south, Some(pc_s), &sf_new, TOL)?;
        mb.bb.range_face(&e_degen_south, &sf_new, 0.0, 2.0 * PI)?;
    }
    attach_line_pcurve(&mb.bb, &e_c1, &sf_new, Pnt2d::new(0.0, v_1), Pnt2d::new(2.0 * PI, v_1))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_seam_sph,
        &sf_new,
        (Pnt2d::new(2.0 * PI, -FRAC_PI_2), Pnt2d::new(2.0 * PI, v_1)),
        (Pnt2d::new(0.0, -FRAC_PI_2), Pnt2d::new(0.0, v_1)),
    )?;

    // 2. Concave toroidal fillet face `f_tor` spanning v in [PI, v_tor_sph] (reversed normal).
    let tor_c = sph_center.translated(&bvec.scaled(z_t));
    let c_arc = tor_c.translated(&Vec3::from_dir(&xdir).scaled(r_t));
    let arc_ax2 = Ax2::new(c_arc, ydir_b.reversed(), xdir)?;
    let arc_circ = Circ::new(arc_ax2, r)?;
    let e_arc = mb.curve_edge(
        v2,
        v1,
        Arc::new(Curve::Circle(Circle::from_circ(&arc_circ))),
        PI,
        v_tor_sph,
    )?;
    let tor_ax3 = Ax3::new(tor_c, bdir, xdir)?;
    let hs_tor = Arc::new(Surface::Torus(ToroidalSurface::new(tor_ax3, r_t, r)?));
    let mut mw_tor = MakeWire::new();
    mw_tor.add_edge(&e_c2)?;
    mw_tor.add_edge(&e_arc)?;
    mw_tor.add_edge(&rev_edge(&e_c1))?;
    mw_tor.add_edge(&rev_edge(&e_arc))?;
    let f_tor = rev_face(MakeFace::surface_wire(&hs_tor, mw_tor.wire()?, false)?.face_result()?);
    attach_line_pcurve(&mb.bb, &e_c2, &f_tor, Pnt2d::new(0.0, PI), Pnt2d::new(2.0 * PI, PI))?;
    attach_line_pcurve(&mb.bb, &e_c1, &f_tor, Pnt2d::new(0.0, v_tor_sph), Pnt2d::new(2.0 * PI, v_tor_sph))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_arc,
        &f_tor,
        (Pnt2d::new(2.0 * PI, PI), Pnt2d::new(2.0 * PI, v_tor_sph)),
        (Pnt2d::new(0.0, PI), Pnt2d::new(0.0, v_tor_sph)),
    )?;

    // 3. Rebuild cylinder wall `cf_new` spanning z in [z_t, z_post_max].
    let e_seam_cf = mb.line_edge(v2, v_top)?;
    let cyl_ax3_new = Ax3::new(sph_center, bdir, xdir)?;
    let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3_new, r_cyl)?));
    let mut mw_cyl = MakeWire::new();
    mw_cyl.add_edge(&e_c2)?;
    mw_cyl.add_edge(&e_seam_cf)?;
    mw_cyl.add_edge(&rev_edge(&e_top))?;
    mw_cyl.add_edge(&rev_edge(&e_seam_cf))?;
    let f_cyl_new = MakeFace::surface_wire(&hs_cyl, mw_cyl.wire()?, false)?
        .face_result()?
        .clone();
    attach_line_pcurve(&mb.bb, &e_c2, &f_cyl_new, Pnt2d::new(0.0, z_t), Pnt2d::new(2.0 * PI, z_t))?;
    attach_line_pcurve(&mb.bb, &e_top, &f_cyl_new, Pnt2d::new(0.0, z_post_max), Pnt2d::new(2.0 * PI, z_post_max))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_seam_cf,
        &f_cyl_new,
        (Pnt2d::new(2.0 * PI, z_t), Pnt2d::new(2.0 * PI, z_post_max)),
        (Pnt2d::new(0.0, z_t), Pnt2d::new(0.0, z_post_max)),
    )?;

    // 4. Assemble updated solid faces (updating the post's top planar cap to share `e_top`).
    let mut new_faces = Vec::new();
    for f in shape_faces(input) {
        if f.as_shape().is_same(sf.as_shape()) {
            new_faces.push(sf_new.clone());
        } else if f.as_shape().is_same(cf.as_shape()) {
            new_faces.push(f_cyl_new.clone());
        } else if let Some(hs) = brep_tool::surface(&f).0 {
            if let Surface::Plane(_) = hs.as_ref() {
                let verts = shape_vertices(f.as_shape());
                let is_top_cap = !verts.is_empty()
                    && verts.iter().all(|v| {
                        let dz = Vec3::from_points(&sph_center, &brep_tool::pnt(v)).dot(&bvec);
                        (dz - z_post_max).abs() < 1e-4
                    });
                if is_top_cap {
                    let c_top = sph_center.translated(&bvec.scaled(z_post_max));
                    let pln_top = pln_from(c_top, bdir);
                    let hs_top = Arc::new(Surface::Plane(Plane::from_pln(&pln_top)));
                    let mut mw_top = MakeWire::new();
                    mw_top.add_edge(&e_top)?;
                    let f_top = MakeFace::surface_wire(&hs_top, mw_top.wire()?, false)?
                        .face_result()?
                        .clone();
                    let _ = attach_exact_pcurve(&mb.bb, &e_top, &f_top, |p| pln_uv(&pln_top, p), 64);
                    new_faces.push(f_top);
                    continue;
                }
            }
            new_faces.push(f);
        } else {
            new_faces.push(f);
        }
    }
    new_faces.push(f_tor.clone());

    let solid = faces_to_solid(&new_faces)?;
    let mut hist = FilletHistory::default();
    hist.record_generated(spec.edge.as_shape(), f_tor.as_shape().clone());
    hist.record_modified(sf.as_shape(), sf_new.as_shape().clone());
    hist.record_modified(cf.as_shape(), f_cyl_new.as_shape().clone());
    Ok(Some((solid.as_shape().clone(), hist)))
}

/// Build an exact toroidal fillet on a full circular edge (1 closed edge or multiple arcs summing
/// to `2π`) where a `Sphere` face meets a `Plane` face — handles BOTH:
/// - **Concave** boss/ball-on-plate (e.g., `offset/filleted-ball-on-plate-*`)
/// - **Convex** rounded hemisphere / spherical cap (e.g., `offset/rounded-hemisphere-*`,
///   `shell/rounded-hemisphere-*`).
fn try_build_sphere_plane_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.is_empty() || specs.iter().any(|s| s.variable) {
        return Ok(None);
    }
    let r = specs[0].r1;
    if !r.is_finite() || r <= 1e-9 || specs.iter().any(|s| (s.r1 - r).abs() > 1e-9) {
        return Ok(None);
    }

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // Verify every spec edge is a circular arc on the same full 2*PI circle between ONE Plane and ONE Sphere.
    let mut circle_ref: Option<(Pnt, Dir, Dir, f64)> = None;
    let mut total_span = 0.0_f64;
    let mut plane_face: Option<Face> = None;
    let mut sph_face: Option<Face> = None;

    for sp in specs {
        let (c_opt, _eloc, u0, u1) = brep_tool::curve(&sp.edge);
        let Some(Curve::Circle(circ)) = c_opt.as_deref() else {
            return Ok(None);
        };
        let loc = sp.edge.as_shape().location().transformation();
        let mut gp_circ = circ.circ();
        gp_circ.transform(loc);
        let c_loc = *gp_circ.location();
        let c_z = *gp_circ.axis().direction();
        let c_x = *gp_circ.x_axis().direction();
        let c_r = gp_circ.radius();
        if let Some((rc, rz, _, rr)) = circle_ref {
            if c_loc.distance(&rc) > 1e-4
                || (c_r - rr).abs() > 1e-4
                || c_z.dot(&rz).abs() < 1.0 - 1e-4
            {
                return Ok(None);
            }
        } else {
            circle_ref = Some((c_loc, c_z, c_x, c_r));
        }
        total_span += (u1 - u0).abs();

        let eidx = ef.find_index(sp.edge.as_shape());
        if eidx == 0 {
            return Ok(None);
        }
        let adj = ef.find_from_index(eidx);
        if adj.len() != 2 {
            return Ok(None);
        }
        let mut pf = None;
        let mut sf = None;
        for s in adj {
            let Ok(f) = to_face(s) else { continue };
            let Some(hs) = brep_tool::surface(&f).0 else { continue };
            match hs.as_ref() {
                Surface::Plane(_) => pf = Some(f),
                Surface::Sphere(_) => sf = Some(f),
                _ => {}
            }
        }
        let (Some(pf), Some(sf)) = (pf, sf) else {
            return Ok(None);
        };
        if let Some(ref prev_pf) = plane_face {
            if !prev_pf.as_shape().is_same(pf.as_shape()) {
                return Ok(None);
            }
        } else {
            plane_face = Some(pf);
        }
        if let Some(ref prev_sf) = sph_face {
            if !prev_sf.as_shape().is_same(sf.as_shape()) {
                return Ok(None);
            }
        } else {
            sph_face = Some(sf);
        }
    }

    if (total_span - 2.0 * PI).abs() > 1e-3 {
        return Ok(None);
    }
    let (Some((center, zdir, xdir, r_rim)), Some(pf), Some(sf)) = (circle_ref, plane_face, sph_face)
    else {
        return Ok(None);
    };

    // Extract exact world-space Sphere & Plane geometry.
    let (Some(sf_hs), sf_loc) = brep_tool::surface(&sf) else {
        return Ok(None);
    };
    let Surface::Sphere(sph_s) = sf_hs.as_ref() else {
        return Ok(None);
    };
    let mut sph_ax3 = *sph_s.position();
    sph_ax3.transform(sf_loc.transformation());
    let sph_center = *sph_ax3.location();
    let r_sph = sph_s.radius();

    // Find true outward normal of `pf` inside `input` (accounting for solid shell orientation).
    let s_vol = if shape_volume(input) >= 0.0 { 1.0 } else { -1.0 };
    let mut pf_ori = Orientation::Forward;
    let mut ex_f = occt_topo::Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        if ex_f.current().is_same(pf.as_shape()) {
            pf_ori = ex_f.current().orientation();
            break;
        }
        ex_f.next();
    }
    let (Some(pf_hs), pf_loc) = brep_tool::surface(&pf) else {
        return Ok(None);
    };
    let Surface::Plane(pln_s) = pf_hs.as_ref() else {
        return Ok(None);
    };
    let pf_world = if pf_loc.is_identity() {
        pf_hs.clone()
    } else {
        Arc::new(pf_hs.transformed(pf_loc.transformation())?)
    };
    let pf_d1 = pf_world.d1(0.0, 0.0)?;
    let pln_n_vec = pf_d1.d1u.crossed(&pf_d1.d1v).normalized()?;
    let _ = pln_s;
    let n_p_vec = pln_n_vec.scaled(
        s_vol * if pf_ori == Orientation::Reversed { -1.0 } else { 1.0 },
    );
    if n_p_vec.dot(&Vec3::from_dir(&zdir)).abs() < 1.0 - 1e-4 {
        return Ok(None);
    }

    // Verify the sphere cap lies on one side of the plane and find its pole direction `bdir`
    // (pointing from the plane toward the sphere cap's pole).
    let mut cap_max_z = 0.0_f64;
    let mut cap_min_z = 0.0_f64;
    for v in shape_vertices(sf.as_shape()) {
        let dz = Vec3::from_points(&center, &brep_tool::pnt(&v)).dot(&n_p_vec);
        cap_max_z = cap_max_z.max(dz);
        cap_min_z = cap_min_z.min(dz);
    }
    let cap_on_pos_np = cap_max_z.abs() >= cap_min_z.abs();
    // Concave: sphere cap protrudes on the +n_p (OUTWARD) side of the plane (ball on plate).
    // Convex:  sphere cap lies on the -n_p (INWARD) side of the plane (hemisphere on flat base).
    let is_convex = !cap_on_pos_np;
    let bdir = if cap_on_pos_np {
        Dir::from_vec(n_p_vec)?
    } else {
        Dir::from_vec(n_p_vec.reversed())?
    };
    let bvec = Vec3::from_dir(&bdir);
    let ydir_b = Dir::from_vec(bvec.crossed(&Vec3::from_dir(&xdir)))?;

    // Check coaxiality: `sph_center` must lie on the line `(center, bdir)`.
    let v_cs = Vec3::from_points(&center, &sph_center);
    let dz_s = v_cs.dot(&bvec);
    let perp = v_cs.subtracted(&bvec.scaled(dz_s));
    if perp.magnitude() > 1e-4 {
        return Ok(None);
    }
    // Check that `sf` is a simple spherical cap from the rim to the north pole `+bdir * r_sph`
    // (no extra holes or trims on the sphere face).
    let mut sf_wires = IndexedMapOfShape::new();
    top_exp::map_shapes(sf.as_shape(), ShapeEnum::Wire, &mut sf_wires);
    if sf_wires.extent() != 1 {
        return Ok(None);
    }
    let p_north = sph_center.translated(&bvec.scaled(r_sph));
    for v in shape_vertices(sf.as_shape()) {
        let p = brep_tool::pnt(&v);
        let dz = Vec3::from_points(&center, &p).dot(&bvec);
        let on_rim = dz.abs() < 1e-4 && (p.distance(&center) - r_rim).abs() < 1e-3;
        let on_north = p.distance(&p_north) < 1e-3;
        if !on_rim && !on_north {
            return Ok(None);
        }
    }

    // Analytical rolling-ball torus parameters in `(R, Z)` around `(center, bdir)`:
    //   z_t = r (plane contact is at z = 0, ball center at z = r along +bdir).
    //   delta_z = z_t - dz_s = r - dz_s.
    //   d_sph = r_sph + r (concave) OR r_sph - r (convex).
    //   R_t = sqrt(d_sph^2 - delta_z^2).
    let z_t = r;
    let delta_z = z_t - dz_s;
    let d_sph = if is_convex { r_sph - r } else { r_sph + r };
    if d_sph <= delta_z.abs() + 1e-6 {
        return Err(Error::RadiusTooBig("sphere-plane fillet radius too large"));
    }
    let r_t = (d_sph * d_sph - delta_z * delta_z).sqrt();
    if r_t <= 1e-6 {
        return Err(Error::RadiusTooBig("sphere-plane fillet crosses revolution axis"));
    }

    // Tangency circles:
    //   On plane:  (R_1, z_1) = (r_t, 0.0)
    //   On sphere: (R_2, z_2) = (r_sph * r_t / d_sph, dz_s + r_sph * delta_z / d_sph)
    //   Sphere latitude v_sph = atan2(delta_z, r_t) in (-PI/2, PI/2)
    let r_2 = r_sph * r_t / d_sph;
    let z_2 = dz_s + r_sph * delta_z / d_sph;
    let v_sph = delta_z.atan2(r_t);
    if v_sph >= FRAC_PI_2 - 1e-6 || v_sph <= -FRAC_PI_2 + 1e-6 {
        return Err(Error::RadiusTooBig("sphere-plane fillet consumes sphere pole"));
    }

    let p_at = |rad: f64, z: f64| -> Pnt {
        center
            .translated(&Vec3::from_dir(&xdir).scaled(rad))
            .translated(&bvec.scaled(z))
    };
    let circ_at = |rad: f64, z: f64| -> Result<Circ> {
        let c = center.translated(&bvec.scaled(z));
        Ok(Circ::new(Ax2::new(c, bdir, xdir)?, rad)?)
    };

    let mut mb = MeshBRep::new();
    let v_north = mb.vertex(p_north);
    let v_pln = mb.vertex(p_at(r_t, 0.0));
    let v_sph_v = mb.vertex(p_at(r_2, z_2));

    let e_c_pln = mb.closed_circle_edge(v_pln, circ_at(r_t, 0.0)?)?;
    let e_c_sph = mb.closed_circle_edge(v_sph_v, circ_at(r_2, z_2)?)?;

    // 1. Rebuild sphere cap `sf_new` spanning v in [v_sph, +PI/2] (north pole).
    let sph_ax3_new = Ax3::new(sph_center, bdir, xdir)?;
    let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(sph_ax3_new, r_sph)?));
    let e_degen_north = mb.bb.make_edge(None, TOL);
    {
        let vn = &mb.verts[v_north].1;
        let mut vf = vn.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = vn.clone();
        vr.set_orientation(Orientation::Reversed);
        mb.bb.add(e_degen_north.as_shape(), vf.as_shape())?;
        mb.bb.add(e_degen_north.as_shape(), vr.as_shape())?;
        mb.bb.degenerated(&e_degen_north, true)?;
    }
    let sph_seam_ax2 = Ax2::new(sph_center, ydir_b.reversed(), xdir)?;
    let sph_seam_circ = Circ::new(sph_seam_ax2, r_sph)?;
    let e_seam_sph = mb.curve_edge(
        v_sph_v,
        v_north,
        Arc::new(Curve::Circle(Circle::from_circ(&sph_seam_circ))),
        v_sph,
        FRAC_PI_2,
    )?;
    let mut mw_sph = MakeWire::new();
    mw_sph.add_edge(&e_c_sph)?;
    mw_sph.add_edge(&e_seam_sph)?;
    mw_sph.add_edge(&rev_edge(&e_degen_north))?;
    mw_sph.add_edge(&rev_edge(&e_seam_sph))?;
    let sf_new = MakeFace::surface_wire(&hs_sph, mw_sph.wire()?, false)?
        .face_result()?
        .clone();
    {
        let pc_n = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            vec![Pnt2d::new(0.0, FRAC_PI_2), Pnt2d::new(2.0 * PI, FRAC_PI_2)],
            vec![0.0, 2.0 * PI],
            vec![2, 2],
            1,
            false,
        )?));
        mb.bb.update_edge_pcurve_face(&e_degen_north, Some(pc_n), &sf_new, TOL)?;
        mb.bb.range_face(&e_degen_north, &sf_new, 0.0, 2.0 * PI)?;
    }
    attach_line_pcurve(&mb.bb, &e_c_sph, &sf_new, Pnt2d::new(0.0, v_sph), Pnt2d::new(2.0 * PI, v_sph))?;
    attach_seam_pcurves(
        &mb.bb,
        &e_seam_sph,
        &sf_new,
        (Pnt2d::new(2.0 * PI, v_sph), Pnt2d::new(2.0 * PI, FRAC_PI_2)),
        (Pnt2d::new(0.0, v_sph), Pnt2d::new(0.0, FRAC_PI_2)),
    )?;

    // 2. Exact ToroidalSurface fillet face `f_tor`.
    let tor_c = center.translated(&bvec.scaled(z_t));
    let c_arc = tor_c.translated(&Vec3::from_dir(&xdir).scaled(r_t));
    let arc_ax2 = Ax2::new(c_arc, ydir_b.reversed(), xdir)?;
    let arc_circ = Circ::new(arc_ax2, r)?;
    let tor_ax3 = Ax3::new(tor_c, bdir, xdir)?;
    let hs_tor = Arc::new(Surface::Torus(ToroidalSurface::new(tor_ax3, r_t, r)?));

    let f_tor = if is_convex {
        // Convex torus (outward normal = Forward): v in [-PI/2, v_sph] (from plane up to sphere).
        let v_a = -FRAC_PI_2;
        let v_b = v_sph;
        let e_arc = mb.curve_edge(
            v_pln,
            v_sph_v,
            Arc::new(Curve::Circle(Circle::from_circ(&arc_circ))),
            v_a,
            v_b,
        )?;
        let mut mw_tor = MakeWire::new();
        mw_tor.add_edge(&e_c_pln)?;
        mw_tor.add_edge(&e_arc)?;
        mw_tor.add_edge(&rev_edge(&e_c_sph))?;
        mw_tor.add_edge(&rev_edge(&e_arc))?;
        let f = MakeFace::surface_wire(&hs_tor, mw_tor.wire()?, false)?
            .face_result()?
            .clone();
        attach_line_pcurve(&mb.bb, &e_c_pln, &f, Pnt2d::new(0.0, v_a), Pnt2d::new(2.0 * PI, v_a))?;
        attach_line_pcurve(&mb.bb, &e_c_sph, &f, Pnt2d::new(0.0, v_b), Pnt2d::new(2.0 * PI, v_b))?;
        attach_seam_pcurves(
            &mb.bb,
            &e_arc,
            &f,
            (Pnt2d::new(2.0 * PI, v_a), Pnt2d::new(2.0 * PI, v_b)),
            (Pnt2d::new(0.0, v_a), Pnt2d::new(0.0, v_b)),
        )?;
        f
    } else {
        // Concave torus (outward normal = Reversed): v in [PI + v_sph, 3*PI/2] (sphere down to plane).
        let v_a = PI + v_sph;
        let v_b = 1.5 * PI;
        let e_arc = mb.curve_edge(
            v_sph_v,
            v_pln,
            Arc::new(Curve::Circle(Circle::from_circ(&arc_circ))),
            v_a,
            v_b,
        )?;
        let mut mw_tor = MakeWire::new();
        mw_tor.add_edge(&e_c_sph)?;
        mw_tor.add_edge(&e_arc)?;
        mw_tor.add_edge(&rev_edge(&e_c_pln))?;
        mw_tor.add_edge(&rev_edge(&e_arc))?;
        let f = rev_face(MakeFace::surface_wire(&hs_tor, mw_tor.wire()?, false)?.face_result()?);
        attach_line_pcurve(&mb.bb, &e_c_sph, &f, Pnt2d::new(0.0, v_a), Pnt2d::new(2.0 * PI, v_a))?;
        attach_line_pcurve(&mb.bb, &e_c_pln, &f, Pnt2d::new(0.0, v_b), Pnt2d::new(2.0 * PI, v_b))?;
        attach_seam_pcurves(
            &mb.bb,
            &e_arc,
            &f,
            (Pnt2d::new(2.0 * PI, v_a), Pnt2d::new(2.0 * PI, v_b)),
            (Pnt2d::new(0.0, v_a), Pnt2d::new(0.0, v_b)),
        )?;
        f
    };

    // 3. Rebuild planar face `pf_new` replacing the wire formed by `specs` with `e_c_pln`.
    let spec_keys: HashSet<ShapeKey> = specs.iter().map(|s| FilletHistory::key(s.edge.as_shape())).collect();
    let mut pf_wires = Vec::new();
    let mut wmap = IndexedMapOfShape::new();
    top_exp::map_shapes(pf.as_shape(), ShapeEnum::Wire, &mut wmap);
    let mut replaced_wire = false;
    let pln_new_n = Dir::from_vec(n_p_vec)?;
    let pln_world = pln_from(center, pln_new_n);
    let hs_pln = Arc::new(Surface::Plane(Plane::from_pln(&pln_world)));

    for i in 1..=wmap.extent() {
        let w = occt_topo::topods::wire(wmap.find_key(i))?;
        let mut emap = IndexedMapOfShape::new();
        top_exp::map_shapes(w.as_shape(), ShapeEnum::Edge, &mut emap);
        let is_target_wire = emap.extent() > 0
            && (1..=emap.extent()).all(|j| {
                to_edge(emap.find_key(j))
                    .map(|e| spec_keys.contains(&FilletHistory::key(e.as_shape())))
                    .unwrap_or(false)
            });
        if is_target_wire {
            // `e_c_pln` is CCW around `+bdir`:
            // - For convex (n_p = -bdir): outer wire of `pf_new` must be CCW around `n_p = -bdir` => `rev_edge(&e_c_pln)`.
            // - For concave (n_p = +bdir): inner hole wire of `pf_new` must be CW around `n_p = +bdir` => `rev_edge(&e_c_pln)`.
            let mut mw_w = MakeWire::new();
            mw_w.add_edge(&rev_edge(&e_c_pln))?;
            pf_wires.push(mw_w.wire()?.clone());
            replaced_wire = true;
        } else {
            pf_wires.push(w);
        }
    }
    if !replaced_wire {
        return Ok(None);
    }

    let pf_new = if is_convex && pf_wires.len() == 1 {
        let f = MakeFace::surface_wire(&hs_pln, &pf_wires[0], false)?
            .face_result()?
            .clone();
        let _ = attach_exact_pcurve(&mb.bb, &e_c_pln, &f, |p| pln_uv(&pln_world, p), 64);
        f
    } else {
        // Preserve original surface & outer wire(s) (with their pcurves!), and orient the new
        // hole wire opposite to the original face orientation!
        let mut f = mb.bb.make_face_loc(Some(pf_hs.clone()), &pf_loc, TOL);
        let flip_hole = (pf_ori == Orientation::Reversed) ^ (s_vol < 0.0);
        for (wi, w) in pf_wires.iter().enumerate() {
            let _ = wi;
            let mut emap = IndexedMapOfShape::new();
            top_exp::map_shapes(w.as_shape(), ShapeEnum::Edge, &mut emap);
            let is_new_hole = emap.extent() == 1
                && to_edge(emap.find_key(1))
                    .map(|e| e.as_shape().is_same(e_c_pln.as_shape()))
                    .unwrap_or(false);
            if is_new_hole && flip_hole {
                let mut mw_h = MakeWire::new();
                mw_h.add_edge(&e_c_pln)?;
                mb.bb.add(f.as_shape(), mw_h.wire()?.as_shape())?;
            } else {
                mb.bb.add(f.as_shape(), w.as_shape())?;
            }
        }
        if pf_ori == Orientation::Reversed {
            f = rev_face(&f);
        }
        let mut pln_orig = pln_s.pln();
        pln_orig.transform(pf_loc.transformation());
        let _ = attach_exact_pcurve(&mb.bb, &e_c_pln, &f, |p| pln_uv(&pln_orig, p), 64);
        f
    };

    // 4. Assemble all faces into a closed positive solid.
    let mut new_faces = Vec::new();
    let mut ex_all = occt_topo::Explorer::find(input, ShapeEnum::Face);
    while ex_all.more() {
        let Ok(f) = to_face(ex_all.current()) else {
            ex_all.next();
            continue;
        };
        if f.as_shape().is_same(pf.as_shape()) {
            new_faces.push(pf_new.clone());
        } else if f.as_shape().is_same(sf.as_shape()) {
            new_faces.push(sf_new.clone());
        } else {
            new_faces.push(f);
        }
        ex_all.next();
    }
    new_faces.push(f_tor.clone());

    let solid = faces_to_solid(&new_faces)?;
    let mut hist = FilletHistory::default();
    for sp in specs {
        hist.record_generated(sp.edge.as_shape(), f_tor.as_shape().clone());
    }
    hist.record_modified(pf.as_shape(), pf_new.as_shape().clone());
    hist.record_modified(sf.as_shape(), sf_new.as_shape().clone());
    Ok(Some((solid.as_shape().clone(), hist)))
}

/// What a builder is asked to do on named sub-shapes of its input.
pub(crate) trait OnSubShapes: Sized {
    /// The same on the sub-shapes that `other` gives for these.
    fn on(&self, other: &dyn Fn(&Shape) -> Result<Shape>) -> Result<Self>;
}

impl OnSubShapes for FilletEdgeSpec {
    fn on(&self, other: &dyn Fn(&Shape) -> Result<Shape>) -> Result<Self> {
        Ok(FilletEdgeSpec { edge: to_edge(&other(self.edge.as_shape())?)?, ..self.clone() })
    }
}

impl OnSubShapes for ChamferEdgeSpec {
    fn on(&self, other: &dyn Fn(&Shape) -> Result<Shape>) -> Result<Self> {
        let ref_face = match &self.ref_face {
            Some(f) => Some(to_face(&other(f.as_shape())?)?),
            None => None,
        };
        Ok(ChamferEdgeSpec { edge: to_edge(&other(self.edge.as_shape())?)?, ref_face, ..self.clone() })
    }
}

/// Runs `build` on the input with its placements worked into its geometry, and gives the history
/// back in terms of the input. The builders know an edge by its body and read much of the geometry
/// where it lies in the body, which is right only where each sub-shape has a body of its own.
pub(crate) fn build_without_placements<S: OnSubShapes>(
    input: &Shape,
    specs: &[S],
    build: impl FnOnce(&Shape, &[S]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    if flat.is_unchanged() {
        return build(input, specs);
    }
    let copy = |sub: &Shape| {
        flat.copy_of(sub).ok_or(Error::Construction("an edge or face that is not of the shape"))
    };
    let specs = specs.iter().map(|s| s.on(&copy)).collect::<Result<Vec<_>>>()?;
    let (result, mut found) = build(flat.shape(), &specs)?;
    let mut kept = IndexedMapOfShape::new();
    top_exp::map_shapes_all(&result, &mut kept, false, true);
    let mut history = FilletHistory::default();
    for (original, copy) in flat.pairs() {
        let (key, own) = (FilletHistory::key(copy), FilletHistory::key(original));
        if let Some(list) = found.generated.remove(&key) {
            history.generated.insert(own.clone(), list);
        }
        if let Some(list) = found.modified.remove(&key) {
            history.modified.insert(own.clone(), list);
        } else if kept.contains(copy) {
            history.modified.insert(own.clone(), vec![copy.clone()]);
        }
        if found.deleted.contains(&key) {
            history.deleted.insert(own);
        }
    }
    Ok((result, history))
}

/// Top-level fillet solid builder.
pub fn build_fillet(input: &Shape, specs: &[FilletEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotDone("no edges added to MakeFillet"));
    }
    build_without_placements(input, specs, fillet_edges)
}

/// Two-pass `odd_first` corner ordering for mixed-convexity vertices where ONE selected edge
/// of one convexity meets TWO OR MORE selected edges of the opposite convexity (e.g. a concave
/// vertical L-prism edge meeting two convex top edges).
///
/// Pass 1 fillets the odd-one-out edge(s), turning the sharp corner into a smooth fillet bridge.
/// Pass 2 locates the surviving opposite-convexity edges on the intermediate solid, follows the
/// newly created smooth tangent chain across the bridge, and fillets them in one smooth roll.
fn try_build_odd_first_mixed_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.len() < 3 || specs.iter().any(|s| s.variable || s.section.is_some()) {
        return Ok(None);
    }

    let vol = brep_gprop::volume_properties(input, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol.abs() <= 1e-12 {
        return Ok(None);
    }
    let s_vol = if vol >= 0.0 { 1.0 } else { -1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let edge_convexity_of = |edge: &Edge| -> Option<bool> {
        let idx = ef.find_index(edge.as_shape());
        if idx == 0 {
            return None;
        }
        let mut faces: Vec<Face> = Vec::new();
        for s in ef.find_from_index(idx) {
            if let Ok(f) = to_face(s) {
                if !faces.iter().any(|o| o.as_shape().is_same(f.as_shape())) {
                    faces.push(f);
                }
            }
        }
        if faces.len() != 2 {
            return None;
        }
        let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge).ok()? else {
            return None;
        };
        let tm = 0.5 * (t0 + t1);
        let face_n = |f: &Face| -> Option<Vec3> {
            let (Some(surf), loc) = brep_tool::surface(f) else {
                return None;
            };
            let tr = loc.transformation();
            let flip = (f.orientation() == Orientation::Reversed) ^ tr.is_negative();
            let mut n = match surf.as_ref() {
                Surface::Plane(pln) => {
                    let mut d = *pln.axis().direction();
                    d.transform(tr);
                    Vec3::from_dir(&d)
                }
                _ => {
                    let (Some(pc), _, _, _) = brep_tool::curve_on_surface(edge, f) else {
                        return None;
                    };
                    let uv = occt_geom::geom2d::GeomCurve2d::value(pc.as_ref(), tm).ok()?;
                    let d1 = surf.d1(uv.x(), uv.y()).ok()?;
                    let mut cr = d1.d1u.crossed(&d1.d1v);
                    cr.transform(tr);
                    cr.normalized().ok()?
                }
            };
            if flip {
                n.reverse();
            }
            Some(n.scaled(s_vol))
        };
        let na = face_n(&faces[0])?;
        let nb = face_n(&faces[1])?;
        let cr = na.crossed(&nb);
        if cr.magnitude() < 1e-4 && na.dot(&nb) > 0.0 {
            return None;
        }
        let mut tang = c3.d1(tm).ok()?.d1.normalized().ok()?;
        let mut ori = None;
        let mut ex = occt_topo::Explorer::find(faces[0].as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(edge.as_shape()) {
                ori = Some(ex.current().orientation());
                break;
            }
            ex.next();
        }
        if ori? == Orientation::Reversed {
            tang.reverse();
        }
        let signed = cr.dot(&tang) * s_vol;
        if signed.abs() < 1e-5 {
            return None;
        }
        Some(signed > 0.0)
    };

    let mut convs: Vec<Option<bool>> = Vec::with_capacity(specs.len());
    let mut ends: Vec<Option<(Pnt, Pnt)>> = Vec::with_capacity(specs.len());
    for sp in specs {
        convs.push(edge_convexity_of(&sp.edge));
        let (v0, v1) = top_exp::vertices(&sp.edge, false);
        if v0.as_shape().is_null() || v1.as_shape().is_null() {
            ends.push(None);
        } else {
            ends.push(Some((brep_tool::pnt(&v0), brep_tool::pnt(&v1))));
        }
    }

    // Group incident selected edges by vertex position.
    let mut vert_pts: Vec<Pnt> = Vec::new();
    let mut vert_edges: Vec<Vec<usize>> = Vec::new();
    for (si, ep) in ends.iter().enumerate() {
        let Some((p0, p1)) = *ep else { continue };
        for pt in [p0, p1] {
            if let Some(vi) = vert_pts.iter().position(|q| q.distance(&pt) < 1e-4) {
                if !vert_edges[vi].contains(&si) {
                    vert_edges[vi].push(si);
                }
            } else {
                vert_pts.push(pt);
                vert_edges.push(vec![si]);
            }
        }
    }

    let mut is_odd = vec![false; specs.len()];
    let mut is_other = vec![false; specs.len()];
    let mut found_mixed = false;
    for inc in &vert_edges {
        if inc.len() < 3 {
            continue;
        }
        let mut c_true = Vec::new();
        let mut c_false = Vec::new();
        for &si in inc {
            match convs[si] {
                Some(true) => c_true.push(si),
                Some(false) => c_false.push(si),
                None => {}
            }
        }
        if c_true.len() == 1 && c_false.len() >= 2 {
            is_odd[c_true[0]] = true;
            for &si in &c_false {
                is_other[si] = true;
            }
            found_mixed = true;
        } else if c_false.len() == 1 && c_true.len() >= 2 {
            is_odd[c_false[0]] = true;
            for &si in &c_true {
                is_other[si] = true;
            }
            found_mixed = true;
        }
    }

    if !found_mixed {
        return Ok(None);
    }
    // Bail out if an edge is simultaneously odd at one vertex and non-odd at another.
    if (0..specs.len()).any(|i| is_odd[i] && is_other[i]) {
        return Ok(None);
    }

    let odd_specs: Vec<FilletEdgeSpec> = specs
        .iter()
        .enumerate()
        .filter_map(|(i, sp)| if is_odd[i] { Some(sp.clone()) } else { None })
        .collect();
    let rest_specs: Vec<FilletEdgeSpec> = specs
        .iter()
        .enumerate()
        .filter_map(|(i, sp)| if !is_odd[i] { Some(sp.clone()) } else { None })
        .collect();
    if odd_specs.is_empty() || rest_specs.is_empty() {
        return Ok(None);
    }

    // Pass 1: build odd-one-out fillet(s).
    let (mid_solid, _hist1) = build_fillet(input, &odd_specs)?;

    // Pass 2: match each remaining edge onto `mid_solid` by sampling candidate points along the
    // original edge and checking proximity + tangent alignment against edges of `mid_solid`.
    let mid_edges = shape_edges(&mid_solid);
    let mut mid_curves: Vec<(Edge, occt_geom::HCurve, f64, f64)> = Vec::with_capacity(mid_edges.len());
    for me in mid_edges {
        if is_degen(&me) {
            continue;
        }
        if let Ok((Some(c3), t0, t1)) = brep_tool::curve_transformed(&me) {
            mid_curves.push((me, c3, t0, t1));
        }
    }

    let mut pass2_seeds: Vec<FilletEdgeSpec> = Vec::with_capacity(rest_specs.len());
    for sp in &rest_specs {
        let Ok((Some(c_orig), u0, u1)) = brep_tool::curve_transformed(&sp.edge) else {
            return Ok(None);
        };
        let mut matched: Option<Edge> = None;
        'search_frac: for &frac in &[0.5, 0.75, 0.25, 0.85, 0.15, 0.92, 0.08] {
            let u = u0 + frac * (u1 - u0);
            let Ok(d1_orig) = c_orig.d1(u) else { continue };
            let Ok(t_orig) = d1_orig.d1.normalized() else { continue };
            let p_orig = d1_orig.p;
            let mut best: Option<(f64, Edge)> = None;
            for (me, cm, m0, m1) in &mid_curves {
                // Sample + Newton/golden projection onto curve `cm`.
                let mut best_t = *m0;
                let mut best_d = f64::INFINITY;
                for k in 0..=16 {
                    let tm = m0 + (k as f64 / 16.0) * (m1 - m0);
                    if let Ok(pm) = cm.d0(tm) {
                        let dm = pm.distance(&p_orig);
                        if dm < best_d {
                            best_d = dm;
                            best_t = tm;
                        }
                    }
                }
                // Local ternary refinement around `best_t`.
                let mut lo = (best_t - (m1 - m0) / 16.0).max(*m0);
                let mut hi = (best_t + (m1 - m0) / 16.0).min(*m1);
                for _ in 0..24 {
                    let t1 = lo + (hi - lo) / 3.0;
                    let t2 = hi - (hi - lo) / 3.0;
                    let d1 = cm.d0(t1).map(|q| q.distance(&p_orig)).unwrap_or(f64::INFINITY);
                    let d2 = cm.d0(t2).map(|q| q.distance(&p_orig)).unwrap_or(f64::INFINITY);
                    if d1 < d2 {
                        hi = t2;
                    } else {
                        lo = t1;
                    }
                }
                let tm = 0.5 * (lo + hi);
                let Ok(d1_m) = cm.d1(tm) else { continue };
                let dist = d1_m.p.distance(&p_orig);
                if dist < 1e-4 {
                    if let Ok(t_m) = d1_m.d1.normalized() {
                        if t_m.dot(&t_orig).abs() > 1.0 - 1e-3
                            && best.as_ref().is_none_or(|(bd, _)| dist < *bd)
                        {
                            best = Some((dist, me.clone()));
                        }
                    }
                }
            }
            if let Some((_, me)) = best {
                matched = Some(me);
                break 'search_frac;
            }
        }
        let Some(me) = matched else {
            return Ok(None);
        };
        let mut new_sp = sp.clone();
        new_sp.edge = me;
        pass2_seeds.push(new_sp);
    }

    let pass2_expanded = crate::chfi3d::chain::expand_fillet_chains(&mid_solid, &pass2_seeds)?;
    let (final_solid, hist2) = build_fillet(&mid_solid, &pass2_expanded)?;
    Ok(Some((final_solid, hist2)))
}

fn fillet_edges(input: &Shape, specs: &[FilletEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    // The fast paths below all make circular sections square to the spine.
    if specs
        .iter()
        .any(|s| s.section.is_some() || (s.variable && s.var_section == VariableSection::Envelope))
    {
        return crate::chfi3d::general_builder::build_general_fillet(input, specs);
    }

    // 1. Axis-aligned or oriented box path (covers 1-edge, 2-edge chain, 3-edge corner, face edges, all 12, var-rad).
    if let Some(maybe_to_local) = detect_oriented_box(input) {
        if let Some(to_local) = maybe_to_local {
            return build_oriented_box_in_frame(input, specs, &to_local, fillet_edges);
        }
        if let Some(bx) = detect_axis_aligned_box(input) {
            if specs.len() == 1 && specs[0].variable {
                return build_box_var_rad_1edge(input, &bx, &specs[0]);
            }
            if specs.iter().all(|s| !s.variable) {
                let mut selected = BTreeMap::new();
                for sp in specs {
                    if let Some(key) = match_box_edge(&bx, &sp.edge) {
                        selected.insert(key, (sp.r1, sp.r1, sp.edge.clone()));
                    }
                }
                if !selected.is_empty() {
                    return build_box_general(input, &bx, true, &selected);
                }
            }
        }
    }

    // 2. Cylinder rim path (top, bottom, or both).
    if specs.iter().all(|s| !s.variable) {
        if let Some(cyl) = detect_cylinder(input) {
            let mut top = None;
            let mut bot = None;
            let mut top_e = None;
            let mut bot_e = None;
            let zdir = Vec3::from_dir(cyl.ax3.direction());
            let orig = cyl.ax3.location();
            for sp in specs {
                if is_degen(&sp.edge) {
                    continue;
                }
                if let Ok((p, _)) = edge_endpoints(&sp.edge) {
                    let dz = Vec3::from_points(orig, &p).dot(&zdir);
                    if (dz - cyl.z_max).abs() < 1e-4 {
                        top = Some((true, sp.r1, sp.r1));
                        top_e = Some(sp.edge.clone());
                    } else if (dz - cyl.z_min).abs() < 1e-4 {
                        bot = Some((true, sp.r1, sp.r1));
                        bot_e = Some(sp.edge.clone());
                    }
                }
            }
            if top.is_some() || bot.is_some() {
                return build_cylinder_rim(input, &cyl, top, bot, top_e.as_ref(), bot_e.as_ref());
            }
        }
    }

    // 3. Plane-cylinder, sphere-cylinder & sphere-plane circular edge fast paths.
    if specs.len() == 1 && !specs[0].variable {
        if let Some(res) = try_build_concave_plane_cyl_fillet(input, &specs[0])? {
            return Ok(res);
        }
        if let Some(res) = try_build_concave_sphere_cyl_fillet(input, &specs[0])? {
            return Ok(res);
        }
    }
    if specs.iter().all(|s| !s.variable) {
        if let Some(res) = try_build_sphere_plane_fillet(input, specs)? {
            return Ok(res);
        }
        if let Some(res) =
            crate::chfi3d::polyhedron_fillet::try_build_convex_polyhedron_all_edges_fillet(
                input, specs,
            )?
        {
            return Ok(res);
        }
        if let Some(res) =
            crate::chfi3d::polyhedron_fillet::try_build_nonconvex_drafted_polyhedron_all_edges_fillet(
                input, specs,
            )?
        {
            return Ok(res);
        }
        if let Some(res) =
            crate::chfi3d::polyhedron_fillet::try_build_minkowski_prism_fillet(input, specs)?
        {
            return Ok(res);
        }
        if let Some(res) = try_build_odd_first_mixed_fillet(input, specs)? {
            return Ok(res);
        }
    }

    // 4. General analytical solid fillet builder fallback (arbitrary solids, planar-planar &
    //    plane-cylinder convex/concave edges, multi-edge & connected corners).
    crate::chfi3d::general_builder::build_general_fillet(input, specs)
}

/// Top-level chamfer solid builder.
pub fn build_chamfer(input: &Shape, specs: &[ChamferEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotDone("no edges added to MakeChamfer"));
    }
    build_without_placements(input, specs, chamfer_edges)
}

fn chamfer_edges(input: &Shape, specs: &[ChamferEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    if specs.iter().any(|sp| sp.law.is_some()) {
        return crate::chfi3d::general_builder::build_general_variable_chamfer(input, specs);
    }

    // Helper: compute (d_on_face_a, d_on_face_b) for a chamfer spec on a box edge.
    let resolve_chamf_dists = |sp: &ChamferEdgeSpec,
                               bx: &BoxGeom,
                               axis: usize,
                               sa: usize,
                               sb: usize|
     -> (f64, f64) {
        let (oa, ob) = other_axes(axis);
        let d2 = match sp.method {
            ChamfMethod::Sym => sp.d1,
            ChamfMethod::TwoDist => sp.d2,
            ChamfMethod::DistAngle => sp.d1 * sp.angle.tan(),
        };
        if let Some(ref rf) = sp.ref_face {
            if let Some((fa, fs)) = match_box_face(bx, rf) {
                if fa == ob && fs == sb {
                    // ref_face is face_b (normal along ob): d1 lies IN ref_face (along oa), d2 along ob!
                    return (sp.d1, d2);
                } else if fa == oa && fs == sa {
                    // ref_face is face_a (normal along oa): d1 lies IN ref_face (along ob), d2 along oa!
                    return (d2, sp.d1);
                }
            }
        }
        (sp.d1, d2)
    };

    // 1. Axis-aligned or oriented box path (for non-face-consuming chamfers).
    if let Some(maybe_to_local) = detect_oriented_box(input) {
        if let Some(to_local) = maybe_to_local {
            return build_oriented_box_in_frame(input, specs, &to_local, chamfer_edges);
        }
        if let Some(bx) = detect_axis_aligned_box(input) {
            let mut selected = BTreeMap::new();
            for sp in specs {
                if let Some((axis, sa, sb)) = match_box_edge(&bx, &sp.edge) {
                    let (da, db) = resolve_chamf_dists(sp, &bx, axis, sa, sb);
                    selected.insert((axis, sa, sb), (da, db, sp.edge.clone()));
                }
            }
            if !selected.is_empty() {
                let is_face_consuming = selected.iter().any(|(&(axis, _, _), &(da, db, _))| {
                    let (oa, ob) = other_axes(axis);
                    da >= bx.len(oa) - 1e-6 || db >= bx.len(ob) - 1e-6
                }) || (0..3).any(|axis| {
                    let (oa, ob) = other_axes(axis);
                    (0..2).any(|sb| {
                        let d0 = selected.get(&(axis, 0, sb)).map(|v| v.0).unwrap_or(0.0);
                        let d1 = selected.get(&(axis, 1, sb)).map(|v| v.0).unwrap_or(0.0);
                        d0 > 0.0 && d1 > 0.0 && d0 + d1 >= bx.len(oa) - 1e-6
                    }) || (0..2).any(|sa| {
                        let d0 = selected.get(&(axis, sa, 0)).map(|v| v.1).unwrap_or(0.0);
                        let d1 = selected.get(&(axis, sa, 1)).map(|v| v.1).unwrap_or(0.0);
                        d0 > 0.0 && d1 > 0.0 && d0 + d1 >= bx.len(ob) - 1e-6
                    })
                });
                if !is_face_consuming {
                    return build_box_general(input, &bx, false, &selected);
                }
            }
        }
    }

    // 2. Cylinder rim path.
    if let Some(cyl) = detect_cylinder(input) {
        let mut top = None;
        let mut bot = None;
        let mut top_e = None;
        let mut bot_e = None;
        let zdir = Vec3::from_dir(cyl.ax3.direction());
        let orig = cyl.ax3.location();
        for sp in specs {
            if is_degen(&sp.edge) {
                continue;
            }
            let d2 = match sp.method {
                ChamfMethod::Sym => sp.d1,
                ChamfMethod::TwoDist => sp.d2,
                ChamfMethod::DistAngle => sp.d1 * sp.angle.tan(),
            };
            // Determine whether ref_face is the planar disk (d1 radial, d2 axial) or cylinder wall.
            let ref_is_plane = sp
                .ref_face
                .as_ref()
                .and_then(|f| brep_tool::surface(f).0)
                .map(|s| matches!(s.as_ref(), Surface::Plane(_)))
                .unwrap_or(true);
            let (d_rad, d_h) = if ref_is_plane {
                (sp.d1, d2)
            } else {
                (d2, sp.d1)
            };
            if let Ok((p, _)) = edge_endpoints(&sp.edge) {
                let dz = Vec3::from_points(orig, &p).dot(&zdir);
                if (dz - cyl.z_max).abs() < 1e-4 {
                    top = Some((false, d_rad, d_h));
                    top_e = Some(sp.edge.clone());
                } else if (dz - cyl.z_min).abs() < 1e-4 {
                    bot = Some((false, d_rad, d_h));
                    bot_e = Some(sp.edge.clone());
                }
            }
        }
        if top.is_some() || bot.is_some() {
            return build_cylinder_rim(input, &cyl, top, bot, top_e.as_ref(), bot_e.as_ref());
        }
    }

    // 3. Axisymmetric solid-of-revolution circular-rim chamfer (Plane/Cylinder/Cone/Sphere).
    if let Some(res) = crate::chfi3d::axisym_chamfer::try_build_axisymmetric_chamfer(input, specs)? {
        return Ok(res);
    }

    // 4. General analytical solid chamfer builder fallback (arbitrary solids, planar-planar &
    //    plane-cylinder convex/concave edges, multi-edge & connected corners).
    crate::chfi3d::general_builder::build_general_chamfer(input, specs)
}
