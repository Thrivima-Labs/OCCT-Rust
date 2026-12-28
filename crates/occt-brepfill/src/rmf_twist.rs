//! Exact Rotation-Minimizing Frame (Bishop frame) with linear arc-length twist.
//!
//! Integrates the Bishop parallel-transport ODE `dN/du = -(N · T'(u)) T(u)` via 4th-order
//! Runge-Kutta and arc length `s(u) = ∫ |C'(t)| dt` via 4-point Gauss-Legendre quadrature,
//! then rotates `(N_rmf, B_rmf)` right-handedly about the unit tangent `T(u)` by
//! `φ(u) = twist * s(u) / L`.

use occt_geom::{GeomAdaptorCurve, Shape};
use occt_geomfill::trihedron::{PipeError, TrihedronD0, TrihedronD1, TrihedronD2, TrihedronLaw};
use occt_geomfill::Result as GFResult;
use occt_gp::Vec3;
use std::f64::consts::PI;

/// 4-point Gauss-Legendre nodes and weights on `[0, 1]`.
const GL4: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_92),
    (0.330_009_478_207_571_87, 0.326_072_577_431_273_1),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_1),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_92),
];

/// Sample stored in the precomputed RMF + arc-length lookup table.
#[derive(Clone, Copy, Debug)]
struct FrameNode {
    u: f64,
    s: f64,
    n_rmf: Vec3,
}

/// Rotation-minimizing trihedron law with optional uniform twist per unit arc length.
#[derive(Clone)]
pub struct RmfTwistTrihedron {
    twist: f64,
    curve: Option<GeomAdaptorCurve>,
    first: f64,
    last: f64,
    total_length: f64,
    table: Vec<FrameNode>,
    status: PipeError,
}

impl RmfTwistTrihedron {
    pub fn new(twist: f64) -> Self {
        Self {
            twist,
            curve: None,
            first: 0.0,
            last: 1.0,
            total_length: 0.0,
            table: Vec::new(),
            status: PipeError::PipeOk,
        }
    }

    /// Evaluate `(T, T', speed)` at parameter `u`.
    fn tangent_and_deriv(c: &GeomAdaptorCurve, u: f64) -> GFResult<(Vec3, Vec3, f64)> {
        let d2 = c.d2(u)?;
        let speed = d2.d1.magnitude();
        if speed <= 1e-15 {
            return Ok((Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 0.0), 0.0));
        }
        let inv_s = 1.0 / speed;
        let t = d2.d1.multiplied(inv_s);
        let d2_proj = d2.d2.subtracted(&t.multiplied(d2.d2.dot(&t)));
        let dt = d2_proj.multiplied(inv_s);
        Ok((t, dt, speed))
    }

    /// 4-point Gauss-Legendre arc length on `[a, b]`.
    fn arc_length_gl4(c: &GeomAdaptorCurve, a: f64, b: f64) -> GFResult<f64> {
        let h = b - a;
        if h.abs() <= 1e-15 {
            return Ok(0.0);
        }
        let mut sum = 0.0;
        for &(xi, w) in &GL4 {
            let r = c.d1(a + xi * h)?;
            sum += w * r.d1.magnitude();
        }
        Ok(h * sum)
    }

    /// One RK4 step of `dN/du = -(N · T'(u)) T(u)` from `(u0, n0)` to `u1`, re-orthogonalized.
    fn rk4_step(c: &GeomAdaptorCurve, u0: f64, u1: f64, n0: Vec3) -> GFResult<Vec3> {
        let h = u1 - u0;
        if h.abs() <= 1e-15 {
            return Ok(n0);
        }
        let rhs = |u: f64, n: Vec3| -> GFResult<Vec3> {
            let (t, dt, _) = Self::tangent_and_deriv(c, u)?;
            Ok(t.multiplied(-n.dot(&dt)))
        };
        let k1 = rhs(u0, n0)?;
        let k2 = rhs(u0 + 0.5 * h, n0.added(&k1.multiplied(0.5 * h)))?;
        let k3 = rhs(u0 + 0.5 * h, n0.added(&k2.multiplied(0.5 * h)))?;
        let k4 = rhs(u1, n0.added(&k3.multiplied(h)))?;
        let n_raw = n0.added(
            &k1.added(&k2.multiplied(2.0))
                .added(&k3.multiplied(2.0))
                .added(&k4)
                .multiplied(h / 6.0),
        );
        let (t1, _, _) = Self::tangent_and_deriv(c, u1)?;
        let n_orth = n_raw.subtracted(&t1.multiplied(n_raw.dot(&t1)));
        let mag = n_orth.magnitude();
        if mag > 1e-15 {
            Ok(n_orth.multiplied(1.0 / mag))
        } else {
            Ok(n0)
        }
    }

    /// Build the RMF + arc-length table over `[first, last]`.
    fn build_table(&mut self) -> GFResult<bool> {
        let Some(ref c) = self.curve else {
            return Ok(false);
        };
        let u0 = c.first_parameter();
        let u1 = c.last_parameter();
        self.first = u0;
        self.last = u1;

        let (t0, _, speed0) = Self::tangent_and_deriv(c, u0)?;
        if speed0 <= 1e-15 {
            self.status = PipeError::PipeNotOk;
            return Ok(false);
        }
        let hint = if t0.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let n_raw = hint.subtracted(&t0.multiplied(hint.dot(&t0)));
        let mut n = n_raw.multiplied(1.0 / n_raw.magnitude());

        let n_spans = c.nb_intervals(Shape::C2).unwrap_or(1).max(1) as usize;
        let steps = (n_spans * 32).clamp(256, 2048);
        let mut table = Vec::with_capacity(steps + 1);
        let mut s_acc = 0.0;
        table.push(FrameNode { u: u0, s: 0.0, n_rmf: n });
        let du = (u1 - u0) / steps as f64;
        for k in 0..steps {
            let ua = u0 + k as f64 * du;
            let ub = if k + 1 == steps { u1 } else { u0 + (k + 1) as f64 * du };
            s_acc += Self::arc_length_gl4(c, ua, ub)?;
            n = Self::rk4_step(c, ua, ub, n)?;
            table.push(FrameNode { u: ub, s: s_acc, n_rmf: n });
        }
        self.total_length = s_acc;
        self.table = table;
        self.status = PipeError::PipeOk;
        Ok(true)
    }

    /// Evaluate `(T, T', speed, N, B)` at parameter `param`.
    fn eval_frame(&self, param: f64) -> GFResult<Option<(Vec3, Vec3, f64, Vec3, Vec3)>> {
        let Some(ref c) = self.curve else {
            return Ok(None);
        };
        if self.table.is_empty() {
            return Ok(None);
        }
        let u_clamped = param.clamp(self.table[0].u, self.table.last().unwrap().u);
        let idx = match self
            .table
            .binary_search_by(|node| node.u.total_cmp(&u_clamped))
        {
            Ok(i) => i.min(self.table.len() - 1),
            Err(i) => i.saturating_sub(1).min(self.table.len() - 1),
        };
        let base = self.table[idx];
        let (t, dt, speed) = Self::tangent_and_deriv(c, u_clamped)?;
        let n_rmf = Self::rk4_step(c, base.u, u_clamped, base.n_rmf)?;
        let b_rmf = t.crossed(&n_rmf);
        let s = base.s + Self::arc_length_gl4(c, base.u, u_clamped)?;
        let phi = if self.total_length > 1e-15 && self.twist != 0.0 {
            self.twist * (s / self.total_length)
        } else {
            0.0
        };
        let (sp, cp) = occt_libm::sin_cos(phi);
        let n = n_rmf.multiplied(cp).added(&b_rmf.multiplied(sp));
        let b = b_rmf.multiplied(cp).subtracted(&n_rmf.multiplied(sp));
        Ok(Some((t, dt, speed, n, b)))
    }

    fn twist_subdivisions(&self) -> usize {
        if self.twist.abs() <= PI {
            1
        } else {
            // Degree-8..11 B-spline approximation represents a half-turn (π) well within 1e-9.
            (self.twist.abs() / PI).ceil() as usize
        }
    }

    fn merged_intervals(&self, s: Shape) -> GFResult<Vec<f64>> {
        let Some(ref c) = self.curve else {
            return Ok(vec![self.first, self.last]);
        };
        let mut knots = c.intervals(s).unwrap_or_else(|_| vec![self.first, self.last]);
        if knots.len() < 2 {
            knots = vec![self.first, self.last];
        }
        let n_twist = self.twist_subdivisions();
        if n_twist > 1 {
            let u0 = knots[0];
            let u1 = *knots.last().unwrap();
            let tol = 1e-9 * (u1 - u0).abs().max(1.0);
            let mut merged = Vec::with_capacity(knots.len() + n_twist);
            merged.extend_from_slice(&knots);
            for k in 1..n_twist {
                let uk = u0 + (u1 - u0) * (k as f64 / n_twist as f64);
                merged.push(uk);
            }
            merged.sort_by(|a, b| a.total_cmp(b));
            let mut dedup: Vec<f64> = Vec::with_capacity(merged.len());
            for v in merged {
                if dedup.last().is_none_or(|&prev| v - prev > tol) {
                    dedup.push(v);
                }
            }
            if let Some(last) = dedup.last_mut() {
                *last = u1;
            }
            return Ok(dedup);
        }
        Ok(knots)
    }
}

impl TrihedronLaw for RmfTwistTrihedron {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> GFResult<bool> {
        self.curve = Some(c.clone());
        self.build_table()
    }

    fn copy_box(&self) -> GFResult<Box<dyn TrihedronLaw>> {
        Ok(Box::new(self.clone()))
    }

    fn error_status(&self) -> PipeError {
        self.status
    }

    fn d0(&mut self, param: f64) -> GFResult<Option<TrihedronD0>> {
        let Some((t, _, _, n, b)) = self.eval_frame(param)? else {
            return Ok(None);
        };
        Ok(Some(TrihedronD0 {
            tangent: t,
            normal: n,
            binormal: b,
        }))
    }

    fn d1(&mut self, param: f64) -> GFResult<Option<TrihedronD1>> {
        let Some((t, dt, speed, n, b)) = self.eval_frame(param)? else {
            return Ok(None);
        };
        let dphi = if self.total_length > 1e-15 && self.twist != 0.0 {
            (self.twist / self.total_length) * speed
        } else {
            0.0
        };
        // Exact analytical derivatives:
        // dN/du = -(N · T') T + φ' B
        // dB/du = -(B · T') T - φ' N
        let dn = t.multiplied(-n.dot(&dt)).added(&b.multiplied(dphi));
        let db = t.multiplied(-b.dot(&dt)).subtracted(&n.multiplied(dphi));
        Ok(Some(TrihedronD1 {
            tangent: t,
            dtangent: dt,
            normal: n,
            dnormal: dn,
            binormal: b,
            dbinormal: db,
        }))
    }

    fn d2(&mut self, param: f64) -> GFResult<Option<TrihedronD2>> {
        let Some(ref c) = self.curve else {
            return Ok(None);
        };
        let Some((t, dt, speed, n, b)) = self.eval_frame(param)? else {
            return Ok(None);
        };
        let (d2t, dspeed) = if speed > 1e-15 {
            let r3 = c.d3(param)?;
            let v1 = r3.d2.dot(&t);
            let v2 = r3.d3.dot(&t) + r3.d2.dot(&dt);
            let d2t = r3
                .d3
                .subtracted(&dt.multiplied(2.0 * v1))
                .subtracted(&t.multiplied(v2))
                .multiplied(1.0 / speed);
            (d2t, v1)
        } else {
            (Vec3::new(0.0, 0.0, 0.0), 0.0)
        };
        let (dphi, d2phi) = if self.total_length > 1e-15 && self.twist != 0.0 {
            let k = self.twist / self.total_length;
            (k * speed, k * dspeed)
        } else {
            (0.0, 0.0)
        };
        let ndt = n.dot(&dt);
        let bdt = b.dot(&dt);
        let dn = t.multiplied(-ndt).added(&b.multiplied(dphi));
        let db = t.multiplied(-bdt).subtracted(&n.multiplied(dphi));
        let d2n = t
            .multiplied(-(dn.dot(&dt) + n.dot(&d2t)))
            .subtracted(&dt.multiplied(ndt))
            .added(&b.multiplied(d2phi))
            .added(&db.multiplied(dphi));
        let d2b = t
            .multiplied(-(db.dot(&dt) + b.dot(&d2t)))
            .subtracted(&dt.multiplied(bdt))
            .subtracted(&n.multiplied(d2phi))
            .subtracted(&dn.multiplied(dphi));
        Ok(Some(TrihedronD2 {
            tangent: t,
            dtangent: dt,
            d2tangent: d2t,
            normal: n,
            dnormal: dn,
            d2normal: d2n,
            binormal: b,
            dbinormal: db,
            d2binormal: d2b,
        }))
    }

    fn nb_intervals(&self, s: Shape) -> GFResult<i32> {
        let ks = self.merged_intervals(s)?;
        Ok((ks.len().saturating_sub(1)).max(1) as i32)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> GFResult<()> {
        let ks = self.merged_intervals(s)?;
        let n = t.len().min(ks.len());
        t[..n].copy_from_slice(&ks[..n]);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> GFResult<()> {
        self.first = first;
        self.last = last;
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        (self.first, self.last)
    }

    fn get_average_law(&mut self) -> GFResult<TrihedronD0> {
        let mid = 0.5 * (self.first + self.last);
        if let Some(d0) = self.d0(mid)? {
            return Ok(d0);
        }
        Ok(TrihedronD0 {
            tangent: Vec3::new(0.0, 0.0, 1.0),
            normal: Vec3::new(1.0, 0.0, 0.0),
            binormal: Vec3::new(0.0, 1.0, 0.0),
        })
    }

    fn is_constant(&self) -> bool {
        false
    }

    fn is_only_by_3d_curve(&self) -> bool {
        true
    }
}
