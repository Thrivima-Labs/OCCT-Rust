//! The volume of a swept solid, for its certificate, with the faces made of the motion's paths
//! integrated along their boundaries.
//!
//! The volume is the flux of `F = x / 3` through the boundary, face by face. On a face made of
//! paths of the motion (an orbit sheet, a wall, a plane the motion keeps) the velocity `V` is
//! tangent, `V · n ≡ 0`, so for any `τ` the flux of `F − τ V` is the same; with `V · ∇τ = 1` that
//! field has no divergence, it is the curl of some `A`, and by Stokes the face's flux is
//! `∮ A · dl` round its boundary. Per motion (`p = x − o`, `o` on the axis; `z = p · a`,
//! `p⊥ = p − z a`):
//! - slide along `d̂`, `τ = p · d̂`: `A = (p · d̂ / 3) (p × d̂)`;
//! - turn about `a`, `τ = φ` (the angle about the axis): `A = (φ |p⊥|² / 2) a + (z / 6) (a × p)`,
//!   with `φ` continuous on the face: carried along each boundary loop edge to edge, which must
//!   not wind round the axis (the loop's starting branch adds `2πk ∮ |p⊥|²/2 a · dl`, the flux
//!   of `−2πk V`, which vanishes on a face of paths);
//! - screw `V = a × p + k a`, `τ = z / k`: `A = (z / 3) (p × a) − (z² / 2k) p⊥`.
//!
//! The boundary is taken on the face (each edge's pcurve on the face's surface), as the surface
//! integral sees it, and integrated by adaptive Gauss–Kronrod (15 points) over each knot span.
//! The other faces are integrated by `occt_gprop` about its own reference point `P`; the faces
//! of paths are moved to it by their vector area `∫ n dA = ½ ∮ p × dl`.
//!
//! The paths' sheets are B-spline surfaces (degree 9 along the path, fitted to the circle or
//! helix to rounding), so `V · n` vanishes on them only to rounding: a face is taken as one of
//! paths where `|n̂ · V̂|` stays below `PATH_COS` at every sample over every knot span, and the
//! flux it then leaves out is below `PATH_COS · max |τ V| · area`, far below the certificate's
//! tolerance. Everything else (the tool's own faces, flat caps, anything unsure) goes to gprop.
//! On the routes' solids nearly all of gprop's time was spent on the sheets (420 of 422 ms on a
//! square bar swung partway, 0.6 ms for the rest).

use crate::error::{cons, Result};
use crate::motion::Frame;
use crate::v3::*;
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_geom::Shape as Continuity;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, Face, Orientation, Shape, ShapeEnum, Wire};
use std::f64::consts::PI;

/// The largest `|n̂ · V̂|` over a face of paths: rounding, a thousand times over.
const PATH_COS: f64 = 1e-12;

/// The volume of `solid`, to gprop's relative accuracy `eps` on the faces it integrates and
/// better than `eps` of the solid's box on the faces of paths.
pub(crate) fn volume(solid: &Shape, fr: &Frame, eps: f64) -> Result<f64> {
    volume_of(solid, std::slice::from_ref(fr), eps)
}

/// [`volume`] for a solid whose faces of paths may belong to any of several motions (the pieces
/// of a path sewn together): each face is integrated along its boundary with the first frame
/// whose paths it is made of.
pub(crate) fn volume_of(solid: &Shape, frs: &[Frame], eps: f64) -> Result<f64> {
    let debug = std::env::var_os("OCCT_SWEEP_DEBUG").is_some();
    let mut bx = occt_bnd::bnd_box::BndBox::new();
    occt_bnd::brep_bnd_lib::add(solid, &mut bx, false).map_err(cons("volume box"))?;
    let (x0, y0, z0, x1, y1, z1) = bx.get().map_err(cons("volume box"))?;
    let size = norm(sub([x1, y1, z1], [x0, y0, z0])).max(1e-300);
    let tol = eps * 1e-3 * size * size * size;
    let mid = [0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)];
    let origins: Vec<V3> = frs
        .iter()
        .map(|fr| match *fr {
            Frame::Linear { .. } => mid,
            Frame::Axial { o, .. } | Frame::Helical { o, .. } => o,
        })
        .collect();
    let builder = occt_topo::topods::Builder;
    let rest = builder.make_compound().into_shape();
    let mut n_rest = 0usize;
    // per frame: the flux of the faces of its paths about its origin, and their vector area
    let mut flux = vec![0.0; frs.len()];
    let mut area = vec![[0.0; 3]; frs.len()];
    let mut ex = Explorer::find(solid, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        let mut done = false;
        for (k, fr) in frs.iter().enumerate() {
            if !of_paths(&f, fr, size) {
                continue;
            }
            if let Some((fl, ar)) = boundary_flux(&f, fr, origins[k], size, tol) {
                flux[k] += fl;
                area[k] = add(area[k], ar);
                done = true;
            }
            break;
        }
        if !done {
            builder.add(&rest, f.as_shape()).map_err(cons("volume"))?;
            n_rest += 1;
        }
    }
    let (rest_volume, p) = if n_rest > 0 {
        let v = occt_gprop::volume_properties_eps(&rest, eps, false, false)
            .map_err(cons("volume"))?
            .0
            .mass();
        (
            v,
            from_pnt(&occt_gprop::brep_gprop::rough_bary_center(&rest)),
        )
    } else {
        (0.0, mid)
    };
    // ∫ (x − P)/3 · n over the faces of paths = their flux about `o` + (o − P)/3 · ∫ n dA
    let mut v = rest_volume;
    for k in 0..frs.len() {
        v += flux[k] + dot(sub(origins[k], p), area[k]) / 3.0;
    }
    if debug {
        eprintln!(
            "volume: {v} ({n_rest} faces by gprop, {rest_volume}; faces of paths {:?})",
            flux
        );
    }
    Ok(v)
}

/// Whether the motion slides face `f` within itself: `|n̂ · V̂| ≤ PATH_COS` at every sample of
/// every knot span (four by four in each, at least eight spans each way).
fn of_paths(f: &Face, fr: &Frame, size: f64) -> bool {
    let Ok(sa) = BRepAdaptorSurface::new(f, true) else {
        return false;
    };
    let ad = sa.transformed();
    let cuts = |a: f64, b: f64, iv: Option<Vec<f64>>| -> Vec<f64> {
        let mut c: Vec<f64> = iv
            .unwrap_or_default()
            .into_iter()
            .filter(|&t| t > a && t < b)
            .collect();
        c.push(a);
        c.push(b);
        for i in 1..8 {
            c.push(a + (b - a) * i as f64 / 8.0);
        }
        c.sort_by(f64::total_cmp);
        c.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (b - a).abs());
        let mut s = Vec::new();
        for w in c.windows(2) {
            for k in 0..4 {
                s.push(w[0] + (w[1] - w[0]) * (k as f64 + 0.5) / 4.0);
            }
        }
        s
    };
    let (u0, u1, v0, v1) = (
        ad.first_u_parameter(),
        ad.last_u_parameter(),
        ad.first_v_parameter(),
        ad.last_v_parameter(),
    );
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) {
        return false;
    }
    let us = cuts(u0, u1, ad.u_intervals(Continuity::CN).ok());
    let vs = cuts(v0, v1, ad.v_intervals(Continuity::CN).ok());
    for &u in &us {
        for &v in &vs {
            let Ok(d) = ad.d1(u, v) else {
                return false;
            };
            let n = cross(from_vec(&d.d1u), from_vec(&d.d1v));
            let x = from_pnt(&d.p);
            let vel = fr.velocity(x);
            let (nn, vn) = (norm(n), norm(vel));
            // a face reaching the axis (or anything not a number) is left to gprop; at a
            // singular point of the surface there is nothing to decide
            if vn.is_nan() || vn <= 1e-9 * size {
                return false;
            }
            if nn.is_nan() || nn <= 0.0 {
                continue;
            }
            if dot(n, vel).abs() > PATH_COS * nn * vn {
                return false;
            }
        }
    }
    true
}

/// Gauss–Kronrod 15-point nodes (positive half, the centre last) and weights; Gauss 7 weights at
/// the odd nodes.
const XGK: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_4,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_5,
    0.0,
];
const WGK: [f64; 8] = [
    0.022_935_322_010_529_22,
    0.063_092_092_629_978_55,
    0.104_790_010_322_250_2,
    0.140_653_259_715_525_9,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_4,
    0.204_432_940_075_298_9,
    0.209_482_141_084_727_8,
];
const WG: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_7,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

/// What is integrated along the boundary at one point: `A · ẋ` (with `φ` as given) and `½ p × ẋ`.
type Integrand = [f64; 4];

struct Edgewise<'a> {
    fr: &'a Frame,
    o: V3,
    c: BRepAdaptorCurve,
}

impl Edgewise<'_> {
    /// Point, tangent (per unit parameter) and the angle about the axis on the branch nearest
    /// `near`.
    fn eval(&self, t: f64, near: f64) -> Option<(V3, V3, f64)> {
        let d = self.c.d1(t).ok()?;
        let x = from_pnt(&d.p);
        let xd = from_vec(&d.d1);
        let phi = match *self.fr {
            Frame::Axial { o, e1, e2, .. } => {
                let p = sub(x, o);
                let raw = dot(p, e2).atan2(dot(p, e1));
                raw + 2.0 * PI * ((near - raw) / (2.0 * PI)).round()
            }
            _ => 0.0,
        };
        Some((x, xd, phi))
    }

    fn integrand(&self, x: V3, xd: V3, phi: f64) -> Integrand {
        let p = sub(x, self.o);
        let half = mul(cross(p, xd), 0.5);
        let a_dot = match *self.fr {
            Frame::Linear { d, .. } => {
                let dh = unit(d);
                dot(mul(cross(p, dh), dot(p, dh) / 3.0), xd)
            }
            Frame::Axial { a, k, .. } | Frame::Helical { a, k, .. } if k != 0.0 => {
                let z = dot(p, a);
                let perp = sub(p, mul(a, z));
                let av = sub(mul(cross(p, a), z / 3.0), mul(perp, z * z / (2.0 * k)));
                dot(av, xd)
            }
            Frame::Axial { a, .. } | Frame::Helical { a, .. } => {
                let z = dot(p, a);
                let perp = sub(p, mul(a, z));
                0.5 * phi * dot(perp, perp) * dot(a, xd) + dot(mul(cross(a, p), z / 6.0), xd)
            }
        };
        [a_dot, half[0], half[1], half[2]]
    }

    /// GK15 over `[l, h]` with the angle at its ends `pl`, `ph` (within half a turn of each
    /// other): the Kronrod sum and its difference from the Gauss one.
    fn gk(&self, l: f64, h: f64, pl: f64, ph: f64) -> Option<(Integrand, Integrand)> {
        let (c, r) = (0.5 * (l + h), 0.5 * (h - l));
        let mut k = [0.0; 4];
        let mut g = [0.0; 4];
        for i in 0..8 {
            let xs: &[f64] = if i == 7 { &[0.0] } else { &[-XGK[i], XGK[i]] };
            for &xi in xs {
                let t = c + r * xi;
                let near = pl + (ph - pl) * 0.5 * (1.0 + xi);
                let (x, xd, phi) = self.eval(t, near)?;
                let f = self.integrand(x, xd, phi);
                for m in 0..4 {
                    k[m] += WGK[i] * f[m] * r;
                    if i % 2 == 1 {
                        g[m] += WG[i / 2] * f[m] * r;
                    }
                }
            }
        }
        let mut e = [0.0; 4];
        for m in 0..4 {
            e[m] = k[m] - g[m];
        }
        Some((k, e))
    }
}

/// The face's flux of `x / 3` about `o` and its vector area, from its boundary; `None` where it
/// cannot be had so (an edge with no curve on the face, a loop winding round the axis, no
/// convergence): the face then goes to gprop.
fn boundary_flux(f: &Face, fr: &Frame, o: V3, size: f64, tol: f64) -> Option<(f64, V3)> {
    let turn = matches!(*fr, Frame::Axial { k, .. } | Frame::Helical { k, .. } if k == 0.0);
    let mut flux = 0.0;
    let mut area = [0.0; 3];
    let mut wex = Explorer::find(f.as_shape(), ShapeEnum::Wire);
    while wex.more() {
        let w = Wire::from_shape_unchecked(wex.current().clone());
        wex.next();
        // the loop's edges in order, each in its sense round the face
        let mut edges: Vec<Edge> = Vec::new();
        let mut it = occt_brepadaptor::WireExplorer::with_face(&w, f).ok()?;
        while it.more() {
            edges.push(it.current().clone());
            it.next().ok()?;
        }
        // the angle carried along the loop, edge to edge
        let mut carried: Option<f64> = None;
        let mut first: Option<f64> = None;
        let mut last_point: Option<V3> = None;
        let mut first_point: Option<V3> = None;
        for e in &edges {
            if bt::degenerated(e) {
                continue;
            }
            // in the loop's sense: a reversed edge is integrated from its curve's end back
            let sense = match e.orientation() {
                Orientation::Forward => 1.0,
                Orientation::Reversed => -1.0,
                _ => continue,
            };
            let c = BRepAdaptorCurve::on_face(e, f).ok()?;
            let (t0, t1) = (c.first_parameter(), c.last_parameter());
            let mut cuts: Vec<f64> = c
                .intervals(Continuity::CN)
                .ok()
                .unwrap_or_default()
                .into_iter()
                .filter(|&t| t > t0 && t < t1)
                .collect();
            cuts.push(t0);
            cuts.push(t1);
            for i in 1..4 {
                cuts.push(t0 + (t1 - t0) * i as f64 / 4.0);
            }
            cuts.sort_by(f64::total_cmp);
            cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (t1 - t0).abs());
            if sense < 0.0 {
                cuts.reverse();
            }
            let ew = Edgewise { fr, o, c };
            // start where the loop has got to
            let (xs, _, phis) = ew.eval(cuts[0], carried.unwrap_or(0.0))?;
            if let Some(lp) = last_point {
                if norm(sub(lp, xs)) > 1e-6 * size {
                    return None;
                }
            }
            if first_point.is_none() {
                first_point = Some(xs);
                first = Some(phis);
            }
            let mut phi = phis;
            let mut sum = [0.0; 4];
            for wnd in cuts.windows(2) {
                let r = piece(&ew, wnd[0], wnd[1], phi, size, tol, 0, &mut sum)?;
                phi = r;
            }
            let (xe, _, _) = ew.eval(*cuts.last()?, phi)?;
            last_point = Some(xe);
            carried = Some(phi);
            flux += sum[0];
            area = add(area, [sum[1], sum[2], sum[3]]);
        }
        if let (Some(a), Some(b), Some(fp), Some(lp)) = (first, carried, first_point, last_point) {
            if norm(sub(fp, lp)) > 1e-6 * size {
                return None;
            }
            // a loop winding round a turn's axis has no continuous angle on the face
            if turn && (b - a).abs() > 1e-6 {
                return None;
            }
        }
    }
    Some((flux, area))
}

/// Adaptive GK15 over `[l, h]` (either way round), the angle at `l` being `pl`; adds into `sum`
/// and returns the angle at `h`.
#[allow(clippy::too_many_arguments)]
fn piece(
    ew: &Edgewise,
    l: f64,
    h: f64,
    pl: f64,
    size: f64,
    tol: f64,
    depth: usize,
    sum: &mut Integrand,
) -> Option<f64> {
    let (_, _, ph) = ew.eval(h, pl)?;
    // within a sixth of a turn, so that every node's branch is the one interpolated
    if (ph - pl).abs() > PI / 3.0 && depth < 40 {
        let m = 0.5 * (l + h);
        let pm = piece(ew, l, m, pl, size, tol, depth + 1, sum)?;
        return piece(ew, m, h, pm, size, tol, depth + 1, sum);
    }
    let (k, e) = ew.gk(l, h, pl, ph)?;
    // the error weighted by what each part becomes: the flux as it is, the vector area moved by
    // up to the box's size
    let err = e[0].abs() + (e[1].abs() + e[2].abs() + e[3].abs()) * size;
    let span = (h - l).abs();
    if err > tol && depth < 40 && span > 0.0 {
        let m = 0.5 * (l + h);
        let pm = piece(ew, l, m, pl, size, tol, depth + 1, sum)?;
        return piece(ew, m, h, pm, size, tol, depth + 1, sum);
    }
    if !k.iter().all(|x| x.is_finite()) {
        return None;
    }
    for m in 0..4 {
        sum[m] += k[m];
    }
    Some(ph)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::motion::Motion;
    use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};
    use occt_prim::api::{MakeBox, MakeOneAxis};

    /// The volume and how many faces went to gprop.
    fn split(s: &Shape, m: &Motion) -> (f64, usize) {
        let fr = m.frame().unwrap();
        let mut n = 0;
        let mut ex = Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            if !of_paths(&f, &fr, 10.0) || boundary_flux(&f, &fr, [0.0; 3], 10.0, 1e-15).is_none() {
                n += 1;
            }
            ex.next();
        }
        (volume(s, &fr, 1e-9).unwrap(), n)
    }

    fn close(v: f64, exact: f64, what: &str) {
        assert!(
            (v - exact).abs() <= 1e-12 * exact,
            "{what}: {v} against {exact}"
        );
    }

    #[test]
    fn a_cylinder_under_its_own_turn_and_screw() {
        let cyl = MakeOneAxis::cylinder(2.0, 3.0)
            .solid()
            .unwrap()
            .into_shape();
        let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
        let exact = PI * 4.0 * 3.0;
        // the side (a seam, its loop not winding round the axis) along its boundary; the discs,
        // whose loops wind round it, by gprop
        let (v, n) = split(&cyl, &Motion::turn(axis));
        close(v, exact, "turned");
        assert_eq!(n, 2);
        let (v, n) = split(&cyl, &Motion::screw(axis, 0.7));
        close(v, exact, "screwed");
        assert_eq!(n, 2);
    }

    #[test]
    fn a_sector_of_a_cylinder_under_its_turn() {
        let at = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -1.0), Dir::DZ);
        let s = MakeOneAxis::cylinder_axes_angle(at, 2.5, 2.0, 120f64.to_radians())
            .unwrap()
            .solid()
            .unwrap()
            .into_shape();
        let (v, n) = split(
            &s,
            &Motion::turn(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)),
        );
        close(v, PI * 6.25 * 2.0 / 3.0, "sector");
        assert!(n < 5, "the trimmed side goes along its boundary");
    }

    #[test]
    fn a_box_and_a_lying_cylinder_under_a_slide() {
        let b = MakeBox::from_corners(&Pnt::new(-1.0, 0.5, 2.0), &Pnt::new(3.0, 2.5, 5.0))
            .solid()
            .unwrap()
            .into_shape();
        let (v, n) = split(&b, &Motion::slide(Vec3::new(0.0, 0.0, 2.0)));
        close(v, 4.0 * 2.0 * 3.0, "box");
        assert_eq!(n, 2);
        let at = Ax2::from_pnt_dir(Pnt::new(1.0, -2.0, 0.5), Dir::DX);
        let c = MakeOneAxis::cylinder_axes(at, 0.75, 4.0)
            .solid()
            .unwrap()
            .into_shape();
        let (v, n) = split(&c, &Motion::slide(Vec3::new(-3.0, 0.0, 0.0)));
        close(v, PI * 0.5625 * 4.0, "lying cylinder");
        assert_eq!(n, 2);
    }
}
