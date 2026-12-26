//! Height-field bicubic B-spline slab primitive (`MakeSlab`).
//!
//! Over the rectangle `0 ≤ u ≤ sx`, `0 ≤ v ≤ sy` in a right-handed `Ax2` frame, the solid runs
//! from the planar base `w = 0` up to the bicubic B-spline height field `w = f(u / sx, v / sy)`
//! defined by clamped knot vectors `knots_u`, `knots_v` over `[0, 1]` and positive control heights
//! `heights[i][j]`.
//!
//! Placing the top surface poles at the Greville abscissae `(g_u[i] * sx, g_v[j] * sy, heights[i][j])`
//! makes `(u, v) ↦ (u * sx, v * sy, f(u, v))` exact by Marsden's identity. The bottom and four side
//! faces are exact planes sharing vertices and edges with exact 3D curves and 2D pcurves.

use crate::builder::PrimBuilder;
use crate::error::{Error, Result};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d};
use occt_geom::{BSplineCurve, BSplineSurface, Curve, Surface};
use occt_gp::{precision, Ax2, Ax3, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3};
use occt_topo::{Builder, Edge, Face, Shell, Solid};
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();
const DEGREE: usize = 3;

/// Compress a non-decreasing flat knot vector into `(knots, mults)` while checking clamping over `[0, 1]`.
fn validate_clamped_cubic_knots(flat: &[f64]) -> Result<(Vec<f64>, Vec<i32>)> {
    if flat.len() < 2 * (DEGREE + 1) {
        return Err(Error::Domain("MakeSlab: knot vector too short for clamped cubic"));
    }
    if flat.iter().any(|k| !k.is_finite()) {
        return Err(Error::Domain("MakeSlab: non-finite knot value"));
    }
    for w in flat.windows(2) {
        if w[1] < w[0] {
            return Err(Error::Domain("MakeSlab: knot vector is not non-decreasing"));
        }
    }
    let k0 = flat[0];
    let k1 = flat[flat.len() - 1];
    if (k0 - 0.0).abs() > 1e-12 || (k1 - 1.0).abs() > 1e-12 {
        return Err(Error::Domain("MakeSlab: knot vector must span [0, 1]"));
    }
    let mut knots: Vec<f64> = Vec::new();
    let mut mults: Vec<i32> = Vec::new();
    for &k in flat {
        if let Some(&prev) = knots.last() {
            if (k - prev).abs() <= 1e-14 {
                *mults.last_mut().unwrap() += 1;
                continue;
            }
        }
        knots.push(k);
        mults.push(1);
    }
    if knots.len() < 2 {
        return Err(Error::Domain("MakeSlab: knot vector has fewer than two distinct knots"));
    }
    if *mults.first().unwrap() != (DEGREE + 1) as i32 || *mults.last().unwrap() != (DEGREE + 1) as i32 {
        return Err(Error::Domain("MakeSlab: knot vector must be clamped with multiplicity 4 at ends"));
    }
    for &m in &mults[1..mults.len() - 1] {
        if m > DEGREE as i32 {
            return Err(Error::Domain("MakeSlab: interior knot multiplicity exceeds cubic degree"));
        }
    }
    Ok((knots, mults))
}

/// Greville abscissae for a flat clamped knot vector of degree `DEGREE`.
fn greville_abscissae(flat: &[f64]) -> Vec<f64> {
    let n = flat.len() - DEGREE - 1;
    (0..n)
        .map(|i| (flat[i + 1] + flat[i + 2] + flat[i + 3]) / (DEGREE as f64))
        .collect()
}

/// Native builder for a bicubic B-spline height-field slab solid.
#[derive(Clone, Debug)]
pub struct MakeSlab {
    axes: Ax2,
    sx: f64,
    sy: f64,
    knots_u: Vec<f64>,
    knots_v: Vec<f64>,
    heights: Vec<Vec<f64>>,
}

impl MakeSlab {
    /// Construct a slab in `axes` over `[0, sx] × [0, sy]` with clamped cubic knots `knots_u`,
    /// `knots_v` and positive control height grid `heights[i][j]`.
    pub fn from_axes(
        axes: Ax2,
        sx: f64,
        sy: f64,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
        heights: Vec<Vec<f64>>,
    ) -> Result<Self> {
        if !(sx.is_finite() && sy.is_finite() && sx > CONFUSION && sy > CONFUSION) {
            return Err(Error::Domain("MakeSlab: slab size must be positive"));
        }
        let _ = validate_clamped_cubic_knots(&knots_u)?;
        let _ = validate_clamped_cubic_knots(&knots_v)?;
        let nu = knots_u.len() - DEGREE - 1;
        let nv = knots_v.len() - DEGREE - 1;
        if heights.len() != nu || heights.iter().any(|row| row.len() != nv) {
            return Err(Error::Domain("MakeSlab: heights grid dimensions do not match knot vectors"));
        }
        for row in &heights {
            for &h in row {
                if !h.is_finite() || h <= CONFUSION {
                    return Err(Error::Domain("MakeSlab: every control height must be positive"));
                }
            }
        }
        Ok(Self {
            axes,
            sx,
            sy,
            knots_u,
            knots_v,
            heights,
        })
    }

    /// Build the closed shell of the slab.
    pub fn shell(&self) -> Result<Shell> {
        let (uk, um) = validate_clamped_cubic_knots(&self.knots_u)?;
        let (vk, vm) = validate_clamped_cubic_knots(&self.knots_v)?;
        let gu = greville_abscissae(&self.knots_u);
        let gv = greville_abscissae(&self.knots_v);
        let nu = gu.len();
        let nv = gv.len();
        let sx = self.sx;
        let sy = self.sy;

        let o = self.axes.location();
        let xd = self.axes.x_direction();
        let yd = self.axes.y_direction();
        let zd = self.axes.direction();
        let xv = Vec3::from_dir(xd);
        let yv = Vec3::from_dir(yd);
        let zv = Vec3::from_dir(zd);

        let pt = |lx: f64, ly: f64, lz: f64| -> Pnt {
            Pnt::new(
                o.x() + lx * xv.x() + ly * yv.x() + lz * zv.x(),
                o.y() + lx * xv.y() + ly * yv.y() + lz * zv.y(),
                o.z() + lx * xv.z() + ly * yv.z() + lz * zv.z(),
            )
        };

        let h_sw = self.heights[0][0];
        let h_se = self.heights[nu - 1][0];
        let h_ne = self.heights[nu - 1][nv - 1];
        let h_nw = self.heights[0][nv - 1];

        let pb = PrimBuilder::default();
        let b = pb.builder();

        // 8 corner vertices
        let v_b_sw = pb.make_vertex(&pt(0.0, 0.0, 0.0));
        let v_b_se = pb.make_vertex(&pt(sx, 0.0, 0.0));
        let v_b_ne = pb.make_vertex(&pt(sx, sy, 0.0));
        let v_b_nw = pb.make_vertex(&pt(0.0, sy, 0.0));
        let v_t_sw = pb.make_vertex(&pt(0.0, 0.0, h_sw));
        let v_t_se = pb.make_vertex(&pt(sx, 0.0, h_se));
        let v_t_ne = pb.make_vertex(&pt(sx, sy, h_ne));
        let v_t_nw = pb.make_vertex(&pt(0.0, sy, h_nw));

        // Top B-spline surface (poles row-major: u outer, v inner), normal points +Z (outward).
        let mut top_poles = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                top_poles.push(pt(gu[i] * sx, gv[j] * sy, self.heights[i][j]));
            }
        }
        let top_bspl = BSplineSurface::new(
            &top_poles,
            nv,
            &uk,
            &vk,
            &um,
            &vm,
            DEGREE as i32,
            DEGREE as i32,
            false,
            false,
        )?;
        let f_top: Face = b.make_face(Some(Arc::new(Surface::BSpline(top_bspl))), CONFUSION);

        // 5 planar faces, each with outward normal:
        // Bottom: Ax3(pt(0,0,0), -Z, +X) -> y_dir = -Y, plane UV = (lx, -ly)
        let f_bot = pb.make_face(&Pln::new(Ax3::new(pt(0.0, 0.0, 0.0), zd.reversed(), *xd)?));
        // South (y=0): Ax3(pt(0,0,0), -Y, +X) -> y_dir = +Z, plane UV = (lx, lz)
        let f_south = pb.make_face(&Pln::new(Ax3::new(pt(0.0, 0.0, 0.0), yd.reversed(), *xd)?));
        // East (x=sx): Ax3(pt(sx,0,0), +X, +Y) -> y_dir = +Z, plane UV = (ly, lz)
        let f_east = pb.make_face(&Pln::new(Ax3::new(pt(sx, 0.0, 0.0), *xd, *yd)?));
        // North (y=sy): Ax3(pt(sx,sy,0), +Y, -X) -> y_dir = +Z, plane UV = (sx - lx, lz)
        let f_north = pb.make_face(&Pln::new(Ax3::new(pt(sx, sy, 0.0), *yd, xd.reversed())?));
        // West (x=0): Ax3(pt(0,sy,0), -X, -Y) -> y_dir = +Z, plane UV = (sy - ly, lz)
        let f_west = pb.make_face(&Pln::new(Ax3::new(pt(0.0, sy, 0.0), xd.reversed(), yd.reversed())?));

        // Helper for straight edges between two vertices along a unit direction `d` of length `len`.
        let make_line_edge = |p0: Pnt, d: Dir, v0: &occt_topo::Vertex, v1: &occt_topo::Vertex, len: f64| -> Result<Edge> {
            let e = pb.make_edge_lin(&Lin::from_pnt_dir(p0, d));
            pb.add_edge_vertex(&e, v0, 0.0, true)?;
            pb.add_edge_vertex(&e, v1, len, false)?;
            b.range(&e, 0.0, len, false)?;
            Ok(e)
        };

        // 4 bottom edges
        let e_bot_s = make_line_edge(pt(0.0, 0.0, 0.0), *xd, &v_b_sw, &v_b_se, sx)?;
        let e_bot_e = make_line_edge(pt(sx, 0.0, 0.0), *yd, &v_b_se, &v_b_ne, sy)?;
        let e_bot_n = make_line_edge(pt(sx, sy, 0.0), xd.reversed(), &v_b_ne, &v_b_nw, sx)?;
        let e_bot_w = make_line_edge(pt(0.0, sy, 0.0), yd.reversed(), &v_b_nw, &v_b_sw, sy)?;

        // 4 vertical edges
        let e_v_sw = make_line_edge(pt(0.0, 0.0, 0.0), *zd, &v_b_sw, &v_t_sw, h_sw)?;
        let e_v_se = make_line_edge(pt(sx, 0.0, 0.0), *zd, &v_b_se, &v_t_se, h_se)?;
        let e_v_ne = make_line_edge(pt(sx, sy, 0.0), *zd, &v_b_ne, &v_t_ne, h_ne)?;
        let e_v_nw = make_line_edge(pt(0.0, sy, 0.0), *zd, &v_b_nw, &v_t_nw, h_nw)?;

        // 4 top B-spline edges
        let make_bspl_edge = |poles: Vec<Pnt>,
                              knots: &[f64],
                              mults: &[i32],
                              v0: &occt_topo::Vertex,
                              v1: &occt_topo::Vertex|
         -> Result<Edge> {
            let c = BSplineCurve::new(poles, knots.to_vec(), mults.to_vec(), DEGREE as i32, false)?;
            let e = b.make_edge(Some(Arc::new(Curve::BSpline(c))), CONFUSION);
            pb.add_edge_vertex(&e, v0, 0.0, true)?;
            pb.add_edge_vertex(&e, v1, 1.0, false)?;
            b.range(&e, 0.0, 1.0, false)?;
            Ok(e)
        };

        let poles_top_s: Vec<Pnt> = (0..nu).map(|i| pt(gu[i] * sx, 0.0, self.heights[i][0])).collect();
        let poles_top_e: Vec<Pnt> = (0..nv).map(|j| pt(sx, gv[j] * sy, self.heights[nu - 1][j])).collect();
        let poles_top_n: Vec<Pnt> = (0..nu).map(|i| pt(gu[i] * sx, sy, self.heights[i][nv - 1])).collect();
        let poles_top_w: Vec<Pnt> = (0..nv).map(|j| pt(0.0, gv[j] * sy, self.heights[0][j])).collect();

        let e_top_s = make_bspl_edge(poles_top_s, &uk, &um, &v_t_sw, &v_t_se)?;
        let e_top_e = make_bspl_edge(poles_top_e, &vk, &vm, &v_t_se, &v_t_ne)?;
        let e_top_n = make_bspl_edge(poles_top_n, &uk, &um, &v_t_nw, &v_t_ne)?;
        let e_top_w = make_bspl_edge(poles_top_w, &vk, &vm, &v_t_sw, &v_t_nw)?;

        // PCurves on bottom edges
        pb.set_pcurve_lin(&e_bot_s, &f_south, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        pb.set_pcurve_lin(&e_bot_s, &f_bot, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        pb.set_pcurve_lin(&e_bot_e, &f_east, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        pb.set_pcurve_lin(&e_bot_e, &f_bot, &Lin2d::new(Pnt2d::new(sx, 0.0), Dir2d::new(0.0, -1.0)?));
        pb.set_pcurve_lin(&e_bot_n, &f_north, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        pb.set_pcurve_lin(&e_bot_n, &f_bot, &Lin2d::new(Pnt2d::new(sx, -sy), Dir2d::new(-1.0, 0.0)?));
        pb.set_pcurve_lin(&e_bot_w, &f_west, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        pb.set_pcurve_lin(&e_bot_w, &f_bot, &Lin2d::new(Pnt2d::new(0.0, -sy), Dir2d::DY));

        // PCurves on vertical edges
        pb.set_pcurve_lin(&e_v_sw, &f_west, &Lin2d::new(Pnt2d::new(sy, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_sw, &f_south, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_se, &f_south, &Lin2d::new(Pnt2d::new(sx, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_se, &f_east, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_ne, &f_east, &Lin2d::new(Pnt2d::new(sy, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_ne, &f_north, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_nw, &f_north, &Lin2d::new(Pnt2d::new(sx, 0.0), Dir2d::DY));
        pb.set_pcurve_lin(&e_v_nw, &f_west, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY));

        // PCurves on top edges (Line2d on f_top, exact BSplineCurve2d on each side plane)
        let set_pcurve_bspl = |e: &Edge, f: &Face, poles2d: Vec<Pnt2d>, knots: &[f64], mults: &[i32]| -> Result<()> {
            let c2d = BSplineCurve2d::new(poles2d, knots.to_vec(), mults.to_vec(), DEGREE as i32, false)?;
            b.update_edge_pcurve_face(e, Some(Arc::new(Curve2d::BSpline(c2d))), f, CONFUSION)?;
            Ok(())
        };

        pb.set_pcurve_lin(&e_top_s, &f_top, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX));
        set_pcurve_bspl(
            &e_top_s,
            &f_south,
            (0..nu).map(|i| Pnt2d::new(gu[i] * sx, self.heights[i][0])).collect(),
            &uk,
            &um,
        )?;

        pb.set_pcurve_lin(&e_top_e, &f_top, &Lin2d::new(Pnt2d::new(1.0, 0.0), Dir2d::DY));
        set_pcurve_bspl(
            &e_top_e,
            &f_east,
            (0..nv).map(|j| Pnt2d::new(gv[j] * sy, self.heights[nu - 1][j])).collect(),
            &vk,
            &vm,
        )?;

        pb.set_pcurve_lin(&e_top_n, &f_top, &Lin2d::new(Pnt2d::new(0.0, 1.0), Dir2d::DX));
        set_pcurve_bspl(
            &e_top_n,
            &f_north,
            (0..nu)
                .map(|i| Pnt2d::new(sx - gu[i] * sx, self.heights[i][nv - 1]))
                .collect(),
            &uk,
            &um,
        )?;

        pb.set_pcurve_lin(&e_top_w, &f_top, &Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY));
        set_pcurve_bspl(
            &e_top_w,
            &f_west,
            (0..nv)
                .map(|j| Pnt2d::new(sy - gv[j] * sy, self.heights[0][j]))
                .collect(),
            &vk,
            &vm,
        )?;

        // Ensure ranges on all 12 edges cover both 3D curves and pcurves.
        b.range(&e_bot_s, 0.0, sx, false)?;
        b.range(&e_bot_e, 0.0, sy, false)?;
        b.range(&e_bot_n, 0.0, sx, false)?;
        b.range(&e_bot_w, 0.0, sy, false)?;
        b.range(&e_v_sw, 0.0, h_sw, false)?;
        b.range(&e_v_se, 0.0, h_se, false)?;
        b.range(&e_v_ne, 0.0, h_ne, false)?;
        b.range(&e_v_nw, 0.0, h_nw, false)?;
        b.range(&e_top_s, 0.0, 1.0, false)?;
        b.range(&e_top_e, 0.0, 1.0, false)?;
        b.range(&e_top_n, 0.0, 1.0, false)?;
        b.range(&e_top_w, 0.0, 1.0, false)?;

        // Helper to assemble a 4-edge wire and attach to a face.
        let attach_wire = |f: &Face, edges: [(&Edge, bool); 4]| {
            let w = pb.make_wire();
            for (e, direct) in edges {
                pb.add_wire_edge(&w, e, direct);
            }
            pb.complete_wire(&w);
            pb.add_face_wire(f, &w);
            pb.complete_face(f);
        };

        attach_wire(&f_bot, [(&e_bot_s, false), (&e_bot_w, false), (&e_bot_n, false), (&e_bot_e, false)]);
        attach_wire(&f_south, [(&e_bot_s, true), (&e_v_se, true), (&e_top_s, false), (&e_v_sw, false)]);
        attach_wire(&f_east, [(&e_bot_e, true), (&e_v_ne, true), (&e_top_e, false), (&e_v_se, false)]);
        attach_wire(&f_north, [(&e_bot_n, true), (&e_v_nw, true), (&e_top_n, true), (&e_v_ne, false)]);
        attach_wire(&f_west, [(&e_bot_w, true), (&e_v_sw, true), (&e_top_w, true), (&e_v_nw, false)]);
        attach_wire(&f_top, [(&e_top_s, true), (&e_top_e, true), (&e_top_n, false), (&e_top_w, false)]);

        let shell = pb.make_shell();
        pb.add_shell_face(&shell, &f_bot);
        pb.add_shell_face(&shell, &f_south);
        pb.add_shell_face(&shell, &f_east);
        pb.add_shell_face(&shell, &f_north);
        pb.add_shell_face(&shell, &f_west);
        pb.add_shell_face(&shell, &f_top);
        pb.complete_shell(&shell);

        Ok(shell)
    }

    /// Build the closed solid of the slab.
    pub fn solid(&self) -> Result<Solid> {
        let shell = self.shell()?;
        let b = Builder;
        let s = b.make_solid();
        b.add(&s, &shell)?;
        Ok(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_check::Analyzer;
    use occt_gp::gp;
    use occt_gprop::brep_gprop;

    #[test]
    fn planar_slab_volume_area_and_validity() {
        // z = 5 + x/10 + y/20 over [0, 20] x [0, 20]
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let heights: Vec<Vec<f64>> = (0..4)
            .map(|i| (0..4).map(|j| 5.0 + (2 * i + j) as f64 / 3.0).collect())
            .collect();
        let slab = MakeSlab::from_axes(gp::XOY, 20.0, 20.0, knots.clone(), knots, heights).unwrap();
        let solid = slab.solid().unwrap();
        let an = Analyzer::new(solid.as_shape(), false).unwrap();
        assert!(an.is_valid_shape().unwrap(), "slab failed BRepCheck_Analyzer");

        let (vp, _) = brep_gprop::volume_properties_full(solid.as_shape(), 1e-9, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_full(solid.as_shape(), 1e-9, false).unwrap();
        assert!((vp.mass() - 2600.0).abs() < 1e-6, "volume = {}", vp.mass());
        let expected_area = 400.0 + 400.0 * 1.0125_f64.sqrt() + 120.0 + 140.0 + 110.0 + 150.0;
        assert!((sp.mass() - expected_area).abs() < 1e-6, "area = {}, expected = {}", sp.mass(), expected_area);
    }

    #[test]
    fn rejects_non_positive_heights() {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let mut heights = vec![vec![5.0; 4]; 4];
        heights[0][0] = -0.1;
        assert!(MakeSlab::from_axes(gp::XOY, 10.0, 10.0, knots.clone(), knots.clone(), heights.clone()).is_err());
        heights[0][0] = 0.0;
        assert!(MakeSlab::from_axes(gp::XOY, 10.0, 10.0, knots.clone(), knots, heights).is_err());
    }
}
