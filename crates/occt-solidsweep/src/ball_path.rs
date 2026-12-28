//! Exact swept solid of an upright ball-end mill carried rigidly along a planar monotone polyline
//! of straight slides (`PathMotion` with fixed orientation, or any `RigidMotion` whose `breaks`
//! split it into consecutive pure slides in one plane containing the mill's axis).
//!
//! Within a workpiece whose top lies below the mill's shank everywhere along the path, the swept
//! solid is bounded by exact elementary surfaces only (planes, circular cylinders, spheres):
//! - each segment sweeps a lower half-cylinder of radius `R`;
//! - convex corners (turning toward the shank) are closed by exact spherical lunes between the
//!   adjacent cylinders' great circles;
//! - concave corners (turning away from the shank) trim the adjacent cylinders along their exact
//!   angle-bisector half-ellipse;
//! - the two side walls are flat polygons, the two ends are a spherical lune below a vertical
//!   half-cylinder, and the top cap (above the workpiece and within the shank at every point) is a
//!   flat stadium face.
//!
//! Every built solid is certified against its closed-form volume and passes the crate's tolerance
//! and B-rep validity gate before it is returned. Anything outside this exact class (non-ball
//! tools, non-planar or non-monotone paths, crossing concave miters, shanks too short to clear the
//! workpiece) returns `None` so the caller takes the general route.

use crate::error::{cons, Result, SweepError};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_bnd::brep_bnd_lib;
use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, Curve, CylindricalSurface, Ellipse, HCurve, HSurface, Plane, SphericalSurface, Surface,
    SurfaceType,
};
use occt_gp::{Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt2d};
use occt_motion::{RigidMotion, Steady};
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

/// A ball-end mill recognized from its B-rep faces: lower hemisphere of radius `radius` centered at
/// `center`, coaxial shank cylinder of height `shank_height` along `axis`, and flat top cap.
struct BallMill {
    center: V3,
    axis: V3,
    radius: f64,
    shank_height: f64,
}

fn dir(v: V3) -> Result<Dir> {
    Dir::new(v[0], v[1], v[2]).map_err(cons("direction"))
}

fn recognize_ball_mill(tool: &Shape) -> Option<BallMill> {
    let mut faces = Vec::new();
    let mut ex = Explorer::find(tool, ShapeEnum::Face);
    while ex.more() {
        faces.push(Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    if faces.len() != 3 {
        return None;
    }

    let mut sph = None;
    let mut cyl = None;
    let mut pln = None;
    for f in &faces {
        let sa = BRepAdaptorSurface::new(f, false).ok()?;
        match sa.get_type() {
            SurfaceType::Sphere => sph = Some(sa.sphere().ok()?),
            SurfaceType::Cylinder => cyl = Some(sa.cylinder().ok()?),
            SurfaceType::Plane => pln = Some(sa.plane().ok()?),
            _ => return None,
        }
    }
    let (sph, cyl, pln) = (sph?, cyl?, pln?);

    let r = sph.radius();
    if r <= 0.0 || (cyl.radius() - r).abs() > 1e-9 * r {
        return None;
    }
    let center = from_pnt(sph.location());
    let cyl_loc = from_pnt(cyl.location());
    let mut axis = unit(from_dir(cyl.axis().direction()));
    // Sphere center must lie on the cylinder axis.
    let dc = sub(center, cyl_loc);
    let perp = sub(dc, mul(axis, dot(dc, axis)));
    if norm(perp) > 1e-9 * r {
        return None;
    }

    // Plane must be perpendicular to the cylinder axis and stand above the sphere center.
    let pln_n = unit(from_dir(pln.axis().direction()));
    if (dot(pln_n, axis).abs() - 1.0).abs() > 1e-11 {
        return None;
    }
    let pln_p = from_pnt(pln.location());
    let mut h = dot(sub(pln_p, center), axis);
    if h < 0.0 {
        axis = mul(axis, -1.0);
        h = -h;
    }
    if h <= 1e-6 * r {
        return None;
    }

    // Verify bounding extent along axis and exact solid volume against the analytic mill.
    let mut bx = BndBox::new();
    brep_bnd_lib::add(tool, &mut bx, false).ok()?;
    let (x0, y0, z0, x1, y1, z1) = bx.get().ok()?;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &x in &[x0, x1] {
        for &y in &[y0, y1] {
            for &z in &[z0, z1] {
                let s = dot(sub([x, y, z], center), axis);
                lo = lo.min(s);
                hi = hi.max(s);
            }
        }
    }
    if lo > -r + 1e-4 * r || hi < h - 1e-4 * r {
        return None;
    }
    // Check volume matches hemisphere + cylinder to 1e-7.
    let expect_vol = (2.0 / 3.0) * PI * r * r * r + PI * r * r * h;
    let got_vol = occt_gprop::volume_properties_eps(tool, 1e-9, false, false)
        .ok()?
        .0
        .mass()
        .abs();
    if (got_vol - expect_vol).abs() > 1e-7 * expect_vol {
        return None;
    }

    Some(BallMill {
        center,
        axis,
        radius: r,
        shank_height: h,
    })
}

fn is_identity_rotation(rot: &[[f64; 3]; 3]) -> bool {
    for (i, row) in rot.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            let target = if i == j { 1.0 } else { 0.0 };
            if (val - target).abs() > 1e-11 {
                return false;
            }
        }
    }
    true
}

/// Extract the polyline vertices (tool displacements) if `motion` over `[t0, t1]` is a sequence
/// of two or more pure slides.
fn extract_slide_displacements(motion: &dyn RigidMotion, t0: f64, t1: f64) -> Option<Vec<V3>> {
    let breaks = motion.breaks(t0, t1);
    if breaks.is_empty() {
        return None;
    }
    let mut ts = Vec::with_capacity(breaks.len() + 2);
    ts.push(t0);
    ts.extend(breaks);
    ts.push(t1);

    let mut disps = Vec::with_capacity(ts.len());
    for (idx, w) in ts.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let sp = motion.steady_on(a, b)?;
        let Steady::Slide { direction } = sp.motion else {
            return None;
        };
        let pa = motion.pose(a);
        let pb = motion.pose(b);
        if !is_identity_rotation(&pa.r) || !is_identity_rotation(&pb.r) {
            return None;
        }
        let d_pose = sub(pb.c, pa.c);
        let d_slide = mul(
            [direction.x(), direction.y(), direction.z()],
            sp.b - sp.a,
        );
        let scale = norm(d_pose).max(1.0);
        if norm(sub(d_pose, d_slide)) > 1e-10 * scale {
            return None;
        }
        if idx == 0 {
            disps.push(pa.c);
        }
        disps.push(pb.c);
    }
    Some(disps)
}

/// Interpolate the 2D pcurve `(u(α), v(α)) = (α - 3π/2, v0 + amp * cos(α))` on the segment
/// cylinder for `α ∈ [3π/2, 5π/2]`, clamped to its exact end tangents `(1, ±amp)`.
fn miter_pcurve(v0: f64, amp: f64) -> Result<HCurve2d> {
    const N: usize = 33;
    let a0 = 3.0 * FRAC_PI_2;
    let mut pts: Vec<[f64; 2]> = Vec::with_capacity(N);
    let mut params: Vec<f64> = Vec::with_capacity(N);
    for i in 0..N {
        let s = (i as f64) / ((N - 1) as f64);
        let alpha = a0 + PI * s;
        pts.push([PI * s, v0 + amp * occt_libm::cos(alpha)]);
        params.push(s);
    }
    let mut it = Interpolator::<2>::with_parameters(&pts, &params, false, 1e-14)
        .map_err(cons("miter pcurve"))?;
    it.load_ends([PI, PI * amp], [PI, -PI * amp], false)
        .map_err(cons("miter pcurve ends"))?;
    it.perform().map_err(cons("miter pcurve"))?;
    let r = it
        .result()
        .ok_or_else(|| SweepError::Construction("miter pcurve: no result".into()))?;
    let c2 = BSplineCurve2d::new(
        r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
        r.knots.iter().map(|&k| a0 + PI * k).collect(),
        r.mults.clone(),
        r.degree,
        false,
    )
    .map_err(cons("miter pcurve bspline"))?;
    Ok(Arc::new(Curve2d::BSpline(c2)))
}

/// Build an exact half-circle edge from `+R v_hat` through `+R w` to `-R v_hat` (center `c`,
/// radius `r`, axis normal `-t_dir`, X-dir `v_hat`, parameter `0..PI`).
fn half_circle_edge(c: V3, axis_n: V3, x_dir: V3, r: f64) -> Result<Edge> {
    let ax = Ax2::new(pnt(c), dir(axis_n)?, dir(x_dir)?).map_err(cons("half-circle ax2"))?;
    let circ: HCurve = Arc::new(Curve::Circle(
        Circle::new(ax, r).map_err(cons("half-circle"))?,
    ));
    Ok(MakeEdge::curve_params(&circ, 0.0, PI)
        .map_err(cons("half-circle edge"))?
        .edge()
        .map_err(cons("half-circle edge"))?
        .clone())
}

/// Build an exact concave miter half-ellipse edge from `+R v_hat` (`α = 3π/2`) through
/// `+(R / cos δ) w_mid` (`α = 2π`) to `-R v_hat` (`α = 5π/2`).
fn miter_ellipse_edge(c: V3, t_mid: V3, w_mid: V3, r: f64, delta: f64) -> Result<Edge> {
    let major = r / occt_libm::cos(delta);
    let minor = r;
    // Ax2 with Z = -t_mid, X = w_mid => Y = (-t_mid) × w_mid = -v_hat:
    // E(3π/2) = c + R v_hat, E(2π) = c + major * w_mid, E(5π/2) = c - R v_hat.
    let ax = Ax2::new(pnt(c), dir(mul(t_mid, -1.0))?, dir(w_mid)?)
        .map_err(cons("miter ellipse ax2"))?;
    let el: HCurve = Arc::new(Curve::Ellipse(
        Ellipse::new(ax, major, minor).map_err(cons("miter ellipse"))?,
    ));
    Ok(MakeEdge::curve_params(&el, 3.0 * FRAC_PI_2, 5.0 * FRAC_PI_2)
        .map_err(cons("miter ellipse edge"))?
        .edge()
        .map_err(cons("miter ellipse edge"))?
        .clone())
}

fn line_edge(a: V3, b: V3) -> Result<Edge> {
    Ok(MakeEdge::from_points(&pnt(a), &pnt(b))
        .map_err(cons("line edge"))?
        .edge()
        .map_err(cons("line edge"))?
        .clone())
}

/// Build one bottom half-cylinder face for segment `k` (`C_k -> C_{k+1}`), trimmed at its left
/// and right ends by either a great half-circle (convex/end) or a concave miter half-ellipse.
#[allow(clippy::too_many_arguments)]
fn build_segment_cylinder(
    c_start: V3,
    c_end: V3,
    t_k: V3,
    v_hat: V3,
    r: f64,
    len: f64,
    left_miter: Option<(V3, V3, f64)>,
    right_miter: Option<(V3, V3, f64)>,
) -> Result<Shape> {
    // Ax3(C_start, -t_k, v_hat): Y = (-t_k) × v_hat = +w_k (downward).
    // S(u, v) = C_start + R (cos u v_hat + sin u w_k) - v t_k, u in [0, PI], v in [-len, 0].
    let ax3 = Ax3::new(pnt(c_start), dir(mul(t_k, -1.0))?, dir(v_hat)?)
        .map_err(cons("segment cyl ax3"))?;
    let cyl_surf: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(ax3, r).map_err(cons("segment cyl"))?,
    ));

    let v_pos_0 = add(c_start, mul(v_hat, r));
    let v_neg_0 = sub(c_start, mul(v_hat, r));
    let v_pos_1 = add(c_end, mul(v_hat, r));
    let v_neg_1 = sub(c_end, mul(v_hat, r));

    let b = Builder;
    let loc = occt_topo::Location::default();

    // Right curve (at v ≈ -len, u: 0 -> PI, from V_pos_1 to V_neg_1)
    let e_right = match right_miter {
        None => {
            let e = half_circle_edge(c_end, mul(t_k, -1.0), v_hat, r)?;
            let c2: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
                Pnt2d::new(0.0, -len),
                Dir2d::new(1.0, 0.0).map_err(cons("dir2d"))?,
            ))));
            b.update_edge_pcurve(&e, Some(c2), Some(&cyl_surf), &loc, 1e-9)
                .map_err(cons("pcurve"))?;
            e
        }
        Some((t_mid, w_mid, delta)) => {
            let e = miter_ellipse_edge(c_end, t_mid, w_mid, r, delta)?;
            let c2 = miter_pcurve(-len, r * delta.tan())?;
            b.update_edge_pcurve(&e, Some(c2), Some(&cyl_surf), &loc, 1e-9)
                .map_err(cons("pcurve"))?;
            e
        }
    };

    // -v_hat side edge (at u = PI, v: -len -> 0, from V_neg_1 to V_neg_0)
    let e_neg = line_edge(v_neg_1, v_neg_0)?;
    let c2_neg: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
        Pnt2d::new(PI, -len),
        Dir2d::new(0.0, 1.0).map_err(cons("dir2d"))?,
    ))));
    b.update_edge_pcurve(&e_neg, Some(c2_neg), Some(&cyl_surf), &loc, 1e-9)
        .map_err(cons("pcurve"))?;

    // Left curve (at v ≈ 0, u: 0 -> PI, reversed in wire for u: PI -> 0, V_neg_0 -> V_pos_0)
    let e_left = match left_miter {
        None => {
            let e = half_circle_edge(c_start, mul(t_k, -1.0), v_hat, r)?;
            let c2: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
                Pnt2d::new(0.0, 0.0),
                Dir2d::new(1.0, 0.0).map_err(cons("dir2d"))?,
            ))));
            b.update_edge_pcurve(&e, Some(c2), Some(&cyl_surf), &loc, 1e-9)
                .map_err(cons("pcurve"))?;
            e
        }
        Some((t_mid, w_mid, delta)) => {
            let e = miter_ellipse_edge(c_start, t_mid, w_mid, r, delta)?;
            let c2 = miter_pcurve(0.0, -r * delta.tan())?;
            b.update_edge_pcurve(&e, Some(c2), Some(&cyl_surf), &loc, 1e-9)
                .map_err(cons("pcurve"))?;
            e
        }
    };

    // +v_hat side edge (at u = 0, v: 0 -> -len, from V_pos_0 to V_pos_1)
    let e_pos = line_edge(v_pos_0, v_pos_1)?;
    let c2_pos: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
        Pnt2d::new(0.0, 0.0),
        Dir2d::new(0.0, -1.0).map_err(cons("dir2d"))?,
    ))));
    b.update_edge_pcurve(&e_pos, Some(c2_pos), Some(&cyl_surf), &loc, 1e-9)
        .map_err(cons("pcurve"))?;

    // CCW wire in (u, v): e_right (0->PI, -len), e_neg (PI, -len->0), e_left.reversed (PI->0, 0), e_pos (0, 0->-len)
    let e_left_rev = Edge::from_shape_unchecked(e_left.as_shape().oriented(Orientation::Reversed));
    let wire = MakeWire::from_edges(&[e_right, e_neg, e_left_rev, e_pos])
        .map_err(cons("segment cyl wire"))?
        .wire()
        .map_err(cons("segment cyl wire"))?
        .clone();
    let face = MakeFace::surface_wire(&cyl_surf, &wire, true)
        .map_err(cons("segment cyl face"))?
        .face_result()
        .map_err(cons("segment cyl face"))?
        .clone();
    Ok(face.into_shape())
}

/// Build an exact spherical lune centered at `c`, radius `r`, with axis `-v_hat`, X-dir `-u_hat`
/// (so `u = 0` is `-u_hat`, `u = π/2 + θ` is `w(θ)`, `u = π` is `+u_hat`), over `u ∈ [u_a, u_b]`.
fn build_spherical_lune(
    c: V3,
    u_hat: V3,
    v_hat: V3,
    r: f64,
    u_a: f64,
    u_b: f64,
) -> Result<Shape> {
    let ax3 = Ax3::new(pnt(c), dir(mul(v_hat, -1.0))?, dir(mul(u_hat, -1.0))?)
        .map_err(cons("lune ax3"))?;
    let sph: HSurface = Arc::new(Surface::Sphere(
        SphericalSurface::new(ax3, r).map_err(cons("lune sphere"))?,
    ));
    let face = MakeFace::surface_bounds(&sph, u_a, u_b, -FRAC_PI_2, FRAC_PI_2, 1e-9)
        .map_err(cons("lune face"))?
        .face_result()
        .map_err(cons("lune face"))?
        .clone();
    Ok(face.into_shape())
}

/// Build a planar side wall polygon on the plane through `pts[0]` with outward normal `normal`.
fn build_planar_polygon(pts: &[V3], normal: V3, x_dir: V3) -> Result<Shape> {
    let ax3 = Ax3::new(pnt(pts[0]), dir(normal)?, dir(x_dir)?).map_err(cons("side plane ax3"))?;
    let surf: HSurface = Arc::new(Surface::Plane(Plane::new(ax3)));
    let mut edges = Vec::with_capacity(pts.len());
    for k in 0..pts.len() {
        edges.push(line_edge(pts[k], pts[(k + 1) % pts.len()])?);
    }
    let wire = MakeWire::from_edges(&edges)
        .map_err(cons("side wall wire"))?
        .wire()
        .map_err(cons("side wall wire"))?
        .clone();
    let face = MakeFace::surface_wire(&surf, &wire, true)
        .map_err(cons("side wall face"))?
        .face_result()
        .map_err(cons("side wall face"))?
        .clone();
    Ok(face.into_shape())
}

/// Build the flat stadium top cap at `z_top` (normal `+axis`), from `c0_top` to `cn_top`.
fn build_top_stadium(
    c0_top: V3,
    cn_top: V3,
    u_hat: V3,
    v_hat: V3,
    axis: V3,
    r: f64,
) -> Result<Shape> {
    let ax3 = Ax3::new(pnt(c0_top), dir(axis)?, dir(u_hat)?).map_err(cons("top plane ax3"))?;
    let surf: HSurface = Arc::new(Surface::Plane(Plane::new(ax3)));

    let t_pos_0 = add(c0_top, mul(v_hat, r));
    let t_neg_0 = sub(c0_top, mul(v_hat, r));
    let t_pos_n = add(cn_top, mul(v_hat, r));
    let t_neg_n = sub(cn_top, mul(v_hat, r));

    // CCW around +axis:
    // 1. T_neg_0 -> T_neg_n (along +u_hat on -v_hat side)
    // 2. half-circle at cn_top from T_neg_n through +u_hat to T_pos_n (axis +axis, X = -v_hat => Y = +u_hat)
    // 3. T_pos_n -> T_pos_0 (along -u_hat on +v_hat side)
    // 4. half-circle at c0_top from T_pos_0 through -u_hat to T_neg_0 (axis +axis, X = +v_hat => Y = -u_hat)
    let e1 = line_edge(t_neg_0, t_neg_n)?;
    let e2 = half_circle_edge(cn_top, axis, mul(v_hat, -1.0), r)?;
    let e3 = line_edge(t_pos_n, t_pos_0)?;
    let e4 = half_circle_edge(c0_top, axis, v_hat, r)?;
    let wire = MakeWire::from_edges(&[e1, e2, e3, e4])
        .map_err(cons("top stadium wire"))?
        .wire()
        .map_err(cons("top stadium wire"))?
        .clone();
    let face = MakeFace::surface_wire(&surf, &wire, true)
        .map_err(cons("top stadium face"))?
        .face_result()
        .map_err(cons("top stadium face"))?
        .clone();
    Ok(face.into_shape())
}

/// If `tool` is an upright ball-end mill and `motion` over `[t0, t1]` is a planar monotone
/// polyline of straight slides whose shank clears `workpiece` everywhere, build the exact solid
/// swept inside `workpiece` in closed form (elementary planes, cylinders, spheres), certified
/// against its exact closed-form volume. Returns `None` if this route does not apply.
pub(crate) fn try_sweep_within(
    workpiece: &Shape,
    tool: &Shape,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Option<Result<Shape>> {
    let disps = extract_slide_displacements(motion, t0, t1)?;
    let mill = recognize_ball_mill(tool)?;
    let r = mill.radius;
    let axis = mill.axis;

    // Ball centers along the path, with duplicate points removed.
    let mut raw_centers: Vec<V3> = Vec::with_capacity(disps.len());
    for d in disps {
        let c = add(mill.center, d);
        if raw_centers.last().is_none_or(|p| norm(sub(c, *p)) > 1e-12 * r) {
            raw_centers.push(c);
        }
    }
    if raw_centers.len() < 2 {
        return None;
    }

    // Horizontal pass direction u_hat and plane normal v_hat = axis × u_hat.
    let d0 = sub(raw_centers[1], raw_centers[0]);
    let h0 = sub(d0, mul(axis, dot(d0, axis)));
    if norm(h0) <= 1e-9 * norm(d0) {
        return None;
    }
    let u_hat = unit(h0);
    let v_hat = unit(cross(axis, u_hat));

    // Verify planarity and strict monotonicity along u_hat, and merge collinear segments.
    let v0 = dot(raw_centers[0], v_hat);
    let mut centers: Vec<V3> = Vec::with_capacity(raw_centers.len());
    centers.push(raw_centers[0]);
    for &c in &raw_centers[1..] {
        if (dot(c, v_hat) - v0).abs() > 1e-9 * (r + norm(sub(c, raw_centers[0]))) {
            return None;
        }
        let prev = *centers.last().unwrap();
        let seg = sub(c, prev);
        if dot(seg, u_hat) <= 1e-6 * r {
            return None;
        }
        if centers.len() >= 2 {
            let prev_seg = sub(prev, centers[centers.len() - 2]);
            let t_prev = unit(prev_seg);
            let t_cur = unit(seg);
            if norm(cross(t_prev, t_cur)) <= 1e-12 && dot(t_prev, t_cur) > 0.0 {
                *centers.last_mut().unwrap() = c;
                continue;
            }
        }
        centers.push(c);
    }

    let n = centers.len() - 1;
    if n == 0 {
        return None;
    }

    // Segment directions, angles θ_k ∈ (-π/2, π/2), lengths, and concave miter checks.
    let mut thetas = Vec::with_capacity(n);
    let mut lens = Vec::with_capacity(n);
    let mut tangents = Vec::with_capacity(n);
    for k in 0..n {
        let d = sub(centers[k + 1], centers[k]);
        let len = norm(d);
        let t = mul(d, 1.0 / len);
        let theta = dot(d, axis).atan2(dot(d, u_hat));
        if theta.abs() >= FRAC_PI_2 - 1e-6 {
            return None;
        }
        thetas.push(theta);
        lens.push(len);
        tangents.push(t);
    }

    // Concave corner trim distances along each segment.
    let mut left_trims = vec![0.0; n];
    let mut right_trims = vec![0.0; n];
    let mut miters: Vec<Option<(V3, V3, f64)>> = vec![None; n + 1];
    for k in 1..n {
        if thetas[k] < thetas[k - 1] - 1e-12 {
            let delta = 0.5 * (thetas[k - 1] - thetas[k]);
            let trim = r * delta.tan();
            right_trims[k - 1] = trim;
            left_trims[k] = trim;
            let theta_mid = 0.5 * (thetas[k - 1] + thetas[k]);
            let t_mid = add(mul(u_hat, occt_libm::cos(theta_mid)), mul(axis, occt_libm::sin(theta_mid)));
            let w_mid = sub(mul(u_hat, occt_libm::sin(theta_mid)), mul(axis, occt_libm::cos(theta_mid)));
            miters[k] = Some((t_mid, w_mid, delta));
        }
    }
    for k in 0..n {
        if left_trims[k] + right_trims[k] >= lens[k] - 1e-4 * r {
            return None;
        }
    }

    // Check that a single flat top plane at z_top clears the workpiece and stays inside the shank.
    let mut bx = BndBox::new();
    brep_bnd_lib::add(workpiece, &mut bx, false).ok()?;
    let (x0, y0, z0, x1, y1, z1) = bx.get().ok()?;
    let mut z_wp_max = f64::NEG_INFINITY;
    for &x in &[x0, x1] {
        for &y in &[y0, y1] {
            for &z in &[z0, z1] {
                z_wp_max = z_wp_max.max(dot([x, y, z], axis));
            }
        }
    }
    let z_c_min = centers.iter().map(|c| dot(*c, axis)).fold(f64::INFINITY, f64::min);
    let z_c_max = centers
        .iter()
        .map(|c| dot(*c, axis))
        .fold(f64::NEG_INFINITY, f64::max);
    let z_top = z_wp_max.max(z_c_max) + 0.5 * r;
    if z_top > z_c_min + mill.shank_height - 1e-6 * r {
        return None;
    }

    Some(build_and_certify(
        &centers,
        &thetas,
        &lens,
        &tangents,
        &miters,
        u_hat,
        v_hat,
        axis,
        r,
        z_top,
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_and_certify(
    centers: &[V3],
    thetas: &[f64],
    lens: &[f64],
    tangents: &[V3],
    miters: &[Option<(V3, V3, f64)>],
    u_hat: V3,
    v_hat: V3,
    axis: V3,
    r: f64,
    z_top: f64,
) -> Result<Shape> {
    let n = thetas.len();
    let mut faces: Vec<Shape> = Vec::with_capacity(2 * n + 7);
    let mut exact_vol = 0.0;

    // 1. Segment bottom half-cylinders.
    for k in 0..n {
        faces.push(build_segment_cylinder(
            centers[k],
            centers[k + 1],
            tangents[k],
            v_hat,
            r,
            lens[k],
            miters[k],
            miters[k + 1],
        )?);
        exact_vol += 0.5 * PI * r * r * lens[k];
    }

    // 2. Start spherical lune [0, π/2 + θ_0], end spherical lune [π/2 + θ_{n-1}, π],
    //    and convex corner spherical lunes [π/2 + θ_{k-1}, π/2 + θ_k].
    let u_start = FRAC_PI_2 + thetas[0];
    faces.push(build_spherical_lune(centers[0], u_hat, v_hat, r, 0.0, u_start)?);
    exact_vol += (2.0 / 3.0) * r * r * r * u_start;

    let u_end = FRAC_PI_2 + thetas[n - 1];
    faces.push(build_spherical_lune(centers[n], u_hat, v_hat, r, u_end, PI)?);
    exact_vol += (2.0 / 3.0) * r * r * r * (PI - u_end);

    for k in 1..n {
        if thetas[k] > thetas[k - 1] + 1e-12 {
            let ua = FRAC_PI_2 + thetas[k - 1];
            let ub = FRAC_PI_2 + thetas[k];
            faces.push(build_spherical_lune(centers[k], u_hat, v_hat, r, ua, ub)?);
            exact_vol += (2.0 / 3.0) * r * r * r * (ub - ua);
        } else if let Some((_, _, delta)) = miters[k] {
            // Two adjacent half-cylinders each trimmed by (2/3) R^3 tan(delta).
            exact_vol -= (4.0 / 3.0) * r * r * r * delta.tan();
        }
    }

    // 3. Start and end vertical shank half-cylinders up to z_top.
    let h0 = z_top - dot(centers[0], axis);
    let ax_cyl0 = Ax3::new(pnt(centers[0]), dir(axis)?, dir(v_hat)?).map_err(cons("start cyl"))?;
    let cyl0: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(ax_cyl0, r).map_err(cons("start cyl"))?,
    ));
    faces.push(
        MakeFace::surface_bounds(&cyl0, 0.0, PI, 0.0, h0, 1e-9)
            .map_err(cons("start cyl face"))?
            .face_result()
            .map_err(cons("start cyl face"))?
            .as_shape()
            .clone(),
    );
    exact_vol += 0.5 * PI * r * r * h0;

    let hn = z_top - dot(centers[n], axis);
    let ax_cyln =
        Ax3::new(pnt(centers[n]), dir(axis)?, dir(mul(v_hat, -1.0))?).map_err(cons("end cyl"))?;
    let cyln: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(ax_cyln, r).map_err(cons("end cyl"))?,
    ));
    faces.push(
        MakeFace::surface_bounds(&cyln, 0.0, PI, 0.0, hn, 1e-9)
            .map_err(cons("end cyl face"))?
            .face_result()
            .map_err(cons("end cyl face"))?
            .as_shape()
            .clone(),
    );
    exact_vol += 0.5 * PI * r * r * hn;

    // 4. Two planar vertical side walls at v = v0 ± R.
    let c0_top = add(centers[0], mul(axis, h0));
    let cn_top = add(centers[n], mul(axis, hn));

    let mut pos_pts = Vec::with_capacity(n + 3);
    for &c in centers {
        pos_pts.push(add(c, mul(v_hat, r)));
    }
    pos_pts.push(add(cn_top, mul(v_hat, r)));
    pos_pts.push(add(c0_top, mul(v_hat, r)));
    // Reverse so wire is CCW around +v_hat (since u_hat × axis = -v_hat).
    pos_pts.reverse();
    faces.push(build_planar_polygon(&pos_pts, v_hat, mul(u_hat, -1.0))?);

    let mut neg_pts = Vec::with_capacity(n + 3);
    for &c in centers {
        neg_pts.push(sub(c, mul(v_hat, r)));
    }
    neg_pts.push(sub(cn_top, mul(v_hat, r)));
    neg_pts.push(sub(c0_top, mul(v_hat, r)));
    faces.push(build_planar_polygon(&neg_pts, mul(v_hat, -1.0), u_hat)?);

    // Volume of the vertical slab of width 2R between centers[0..=n] and z_top.
    for k in 0..n {
        let du = dot(sub(centers[k + 1], centers[k]), u_hat);
        let h_avg = z_top - 0.5 * (dot(centers[k], axis) + dot(centers[k + 1], axis));
        exact_vol += 2.0 * r * du * h_avg;
    }

    // 5. Flat stadium top cap at z_top.
    faces.push(build_top_stadium(c0_top, cn_top, u_hat, v_hat, axis, r)?);

    // 6. Sew, certify volume, enforce honest edge tolerances, and pass the B-rep gate.
    let scale = r + norm(sub(centers[n], centers[0]));
    let solid = crate::envelope::sew_solid(&faces, 1e-9 * scale, scale)?;
    let got_vol = occt_gprop::volume_properties_eps(&solid, 1e-9, false, false)
        .map_err(cons("ball_path volume"))?
        .0
        .mass();
    if got_vol.is_nan() || (got_vol - exact_vol).abs() > 1e-6 * exact_vol {
        return Err(SweepError::Envelope(format!(
            "ball-path sweep volume {got_vol:.9} disagrees with closed form {exact_vol:.9}"
        )));
    }
    crate::tolerance::honest(&solid)?;
    crate::valid::check(&solid, "the swept solid")?;
    Ok(solid)
}
