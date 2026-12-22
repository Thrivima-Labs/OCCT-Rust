// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_*RangeSplitter.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of all `BRepMesh_*RangeSplitter` classes:
//! Default, Cylinder, Cone, Sphere, Torus, NURBS, BoundaryParams, Extrusion, Undefined.

use std::collections::BTreeSet;

use occt_brepadaptor::BRepAdaptorSurface;
use occt_brepbuilder2::gcpnts::TangentialDeflection;
use occt_geom::{CurveType, GeomCurve, GeomSurface, HSurface, Shape as GeomAbsShape, SurfaceType};
use occt_gp::{gp, precision, Pnt, Pnt2d};
use occt_topo::brep::tool as bt;

use crate::cslib::norm_estim;
use crate::data::{EdgeData, FaceData, Parameters};
use crate::geom_tool::square_deflection_of_segment;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitterKind {
    Default,
    Cylinder,
    Cone,
    Sphere,
    Torus,
    Nurbs,
    BoundaryParams,
    Extrusion,
    Undefined,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct OrderedF64(u64);

impl OrderedF64 {
    fn new(v: f64) -> Self {
        let bits = if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() };
        OrderedF64(bits)
    }
}

/// Ordered-unique set of reals matching OCCT's `IMeshData::IMapOfReal`.
#[derive(Clone, Debug, Default)]
pub struct RealMap {
    values: Vec<f64>,
    seen: BTreeSet<OrderedF64>,
}

impl RealMap {
    pub fn clear(&mut self) {
        self.values.clear();
        self.seen.clear();
    }

    pub fn add(&mut self, v: f64) -> bool {
        if self.seen.insert(OrderedF64::new(v)) {
            self.values.push(v);
            true
        } else {
            false
        }
    }

    pub fn len(&self) -> usize {
        self.values.len()
    }

    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

/// Unified range splitter matching the C++ inheritance hierarchy.
#[derive(Clone)]
pub struct RangeSplitter {
    pub kind: SplitterKind,
    pub surface: BRepAdaptorSurface,
    pub face_deflection: f64,
    pub face_tolerance: f64,
    pub range_u: (f64, f64),
    pub range_v: (f64, f64),
    pub delta: (f64, f64),
    pub tolerance: (f64, f64),
    pub is_valid: bool,
    // Cylinder-specific
    cyl_du: f64,
    // UVParamRangeSplitter-specific (Torus, NURBS, BoundaryParams, Extrusion, Undefined)
    pub u_params: RealMap,
    pub v_params: RealMap,
}

impl RangeSplitter {
    pub fn new(kind: SplitterKind, face: &FaceData, params: &Parameters) -> Option<Self> {
        let surface = face.surface.clone()?;
        let face_tol = bt::tolerance_face(&face.face);
        let mut s = RangeSplitter {
            kind,
            surface,
            face_deflection: face.deflection,
            face_tolerance: face_tol,
            range_u: (1.0e100, -1.0e100),
            range_v: (1.0e100, -1.0e100),
            delta: (1.0, 1.0),
            tolerance: (precision::confusion(), precision::confusion()),
            is_valid: true,
            cyl_du: 0.0,
            u_params: RealMap::default(),
            v_params: RealMap::default(),
        };
        if kind == SplitterKind::Cylinder {
            if let Ok(cyl) = s.surface.cylinder() {
                s.cyl_du = TangentialDeflection::arc_angular_step(
                    cyl.radius(),
                    s.face_deflection,
                    params.angle,
                    params.min_size,
                );
            }
        }
        Some(s)
    }

    pub fn add_point(&mut self, p: &Pnt2d) {
        self.range_u.0 = p.x().min(self.range_u.0);
        self.range_u.1 = p.x().max(self.range_u.1);
        self.range_v.0 = p.y().min(self.range_v.0);
        self.range_v.1 = p.y().max(self.range_v.1);
        if matches!(self.kind, SplitterKind::Torus | SplitterKind::BoundaryParams) {
            self.u_params.add(p.x());
            self.v_params.add(p.y());
        }
    }

    pub fn adjust_range(&mut self) {
        Self::update_range(
            self.surface.first_u_parameter(),
            self.surface.last_u_parameter(),
            self.surface.is_u_periodic(),
            &mut self.range_u.0,
            &mut self.range_u.1,
        );
        if self.range_u.1 < self.range_u.0 {
            self.is_valid = false;
            return;
        }
        Self::update_range(
            self.surface.first_v_parameter(),
            self.surface.last_v_parameter(),
            self.surface.is_v_periodic(),
            &mut self.range_v.0,
            &mut self.range_v.1,
        );
        if self.range_v.1 < self.range_v.0 {
            self.is_valid = false;
            return;
        }
        let len_u = self.compute_length_u();
        let len_v = self.compute_length_v();
        self.is_valid = len_u > precision::p_confusion() && len_v > precision::p_confusion();
        if self.is_valid {
            self.compute_tolerance();
            if self.kind == SplitterKind::Cylinder {
                let rv = self.range_v;
                self.delta.0 = self.cyl_du / len_v.max(rv.1 - rv.0);
                self.delta.1 = 1.0;
            } else {
                self.compute_delta(len_u, len_v);
            }
        }
        if matches!(
            self.kind,
            SplitterKind::Nurbs
                | SplitterKind::BoundaryParams
                | SplitterKind::Extrusion
                | SplitterKind::Undefined
        ) && self.surface.get_type() == SurfaceType::BezierSurface
        {
            self.is_valid = self.range_u.0 >= -0.5
                && self.range_u.1 <= 1.5
                && self.range_v.0 >= -0.5
                && self.range_v.1 <= 1.5;
        }
    }

    fn update_range(geom_first: f64, geom_last: f64, is_periodic: bool, df: &mut f64, dl: &mut f64) {
        if *df < geom_first || *dl > geom_last {
            if is_periodic {
                if (*dl - *df) > (geom_last - geom_first) {
                    *dl = *df + (geom_last - geom_first);
                }
            } else if *df < geom_last && *dl > geom_first {
                if geom_first > *df {
                    *df = geom_first;
                }
                if geom_last < *dl {
                    *dl = geom_last;
                }
            }
        }
    }

    fn compute_tolerance(&mut self) {
        let diff_u = self.range_u.1 - self.range_u.0;
        let diff_v = self.range_v.1 - self.range_v.0;
        let res_u = self.surface.u_resolution(self.face_tolerance) * 1.1;
        let res_v = self.surface.v_resolution(self.face_tolerance) * 1.1;
        let defl_uv: f64 = 1.0e-5;
        self.tolerance.0 = defl_uv.min(res_u).max(1.0e-7 * diff_u);
        self.tolerance.1 = defl_uv.min(res_v).max(1.0e-7 * diff_v);
    }

    fn compute_delta(&mut self, len_u: f64, len_v: f64) {
        let diff_u = self.range_u.1 - self.range_u.0;
        let diff_v = self.range_v.1 - self.range_v.0;
        self.delta.0 = diff_u / if len_u < self.tolerance.0 { 1.0 } else { len_u };
        self.delta.1 = diff_v / if len_v < self.tolerance.1 { 1.0 } else { len_v };
    }

    fn compute_length_u(&self) -> f64 {
        let mut longu = 0.0;
        let du = 0.05 * (self.range_u.1 - self.range_u.0);
        let vave = 0.5 * (self.range_v.1 + self.range_v.0);
        let z = || Pnt::new(0.0, 0.0, 0.0);
        let mut p11 = self.surface.d0(self.range_u.0, self.range_v.0).unwrap_or_else(|_| z());
        let mut p21 = self.surface.d0(self.range_u.0, vave).unwrap_or_else(|_| z());
        let mut p31 = self.surface.d0(self.range_u.0, self.range_v.1).unwrap_or_else(|_| z());
        let mut ucur = self.range_u.0 + du;
        for _ in 1..=20 {
            let p12 = self.surface.d0(ucur, self.range_v.0).unwrap_or_else(|_| z());
            let p22 = self.surface.d0(ucur, vave).unwrap_or_else(|_| z());
            let p32 = self.surface.d0(ucur, self.range_v.1).unwrap_or_else(|_| z());
            longu += p11.distance(&p12) + p21.distance(&p22) + p31.distance(&p32);
            p11 = p12;
            p21 = p22;
            p31 = p32;
            ucur += du;
        }
        longu / 3.0
    }

    fn compute_length_v(&self) -> f64 {
        let mut longv = 0.0;
        let dv = 0.05 * (self.range_v.1 - self.range_v.0);
        let uave = 0.5 * (self.range_u.1 + self.range_u.0);
        let z = || Pnt::new(0.0, 0.0, 0.0);
        let mut p11 = self.surface.d0(self.range_u.0, self.range_v.0).unwrap_or_else(|_| z());
        let mut p21 = self.surface.d0(uave, self.range_v.0).unwrap_or_else(|_| z());
        let mut p31 = self.surface.d0(self.range_u.1, self.range_v.0).unwrap_or_else(|_| z());
        let mut vcur = self.range_v.0 + dv;
        for _ in 1..=20 {
            let p12 = self.surface.d0(self.range_u.0, vcur).unwrap_or_else(|_| z());
            let p22 = self.surface.d0(uave, vcur).unwrap_or_else(|_| z());
            let p32 = self.surface.d0(self.range_u.1, vcur).unwrap_or_else(|_| z());
            longv += p11.distance(&p12) + p21.distance(&p22) + p31.distance(&p32);
            p11 = p12;
            p21 = p22;
            p31 = p32;
            vcur += dv;
        }
        longv / 3.0
    }

    pub fn scale(&self, p: &Pnt2d, to_face_basis: bool) -> Pnt2d {
        if to_face_basis {
            Pnt2d::new(
                (p.x() - self.range_u.0) / self.delta.0,
                (p.y() - self.range_v.0) / self.delta.1,
            )
        } else {
            Pnt2d::new(
                p.x() * self.delta.0 + self.range_u.0,
                p.y() * self.delta.1 + self.range_v.0,
            )
        }
    }

    pub fn point(&self, uv: &Pnt2d) -> Pnt {
        self.surface.d0(uv.x(), uv.y()).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0))
    }

    /// `BRepMesh_ConeRangeSplitter::GetSplitSteps`.
    pub fn cone_split_steps(&self, params: &Parameters) -> ((f64, f64), (i32, i32)) {
        let cone = match self.surface.cone() {
            Ok(c) => c,
            Err(_) => return ((1.0, 1.0), (0, 0)),
        };
        let ref_r = cone.ref_radius();
        let s_ang = cone.semi_angle();
        let radius = (ref_r + self.range_v.0 * occt_libm::sin(s_ang))
            .abs()
            .max((ref_r + self.range_v.1 * occt_libm::sin(s_ang)).abs());
        let mut du = TangentialDeflection::arc_angular_step(
            radius,
            self.face_deflection,
            params.angle,
            params.min_size,
        );
        let diff_u = self.range_u.1 - self.range_u.0;
        let diff_v = self.range_v.1 - self.range_v.0;
        let scale = du * radius;
        let ratio = 1.0_f64.max((diff_v / scale).ln());
        let nb_u = (diff_u / du) as i32;
        let mut nb_v = (diff_v / scale / ratio) as i32;
        if (nb_u.max(1) as i64) * (nb_v.max(1) as i64) > 20_000 {
            nb_v = nb_v.min((20_000 / nb_u.max(1)).max(1));
        }
        du = diff_u / (nb_u + 1) as f64;
        let dv = diff_v / (nb_v + ratio as i32) as f64;
        ((du, dv), (nb_u, nb_v))
    }

    pub fn generate_surface_nodes(
        &mut self,
        face: &FaceData,
        face_idx: usize,
        edges: &[EdgeData],
        params: &Parameters,
    ) -> Vec<Pnt2d> {
        match self.kind {
            SplitterKind::Default => Vec::new(),
            SplitterKind::Cylinder => self.gen_cylinder_nodes(),
            SplitterKind::Cone => self.gen_cone_nodes(params),
            SplitterKind::Sphere => self.gen_sphere_nodes(params),
            SplitterKind::Torus => self.gen_torus_nodes(params),
            SplitterKind::Nurbs
            | SplitterKind::BoundaryParams
            | SplitterKind::Extrusion
            | SplitterKind::Undefined => self.gen_nurbs_nodes(face, face_idx, edges, params),
        }
    }

    fn gen_cylinder_nodes(&self) -> Vec<Pnt2d> {
        let Ok(cyl) = self.surface.cylinder() else {
            return Vec::new();
        };
        let radius = cyl.radius();
        let mut nb_u = 0i32;
        let nb_v = 0i32;
        let su = self.range_u.1 - self.range_u.0;
        let sv = self.range_v.1 - self.range_v.0;
        if su * radius > self.face_deflection {
            nb_u = (su / self.cyl_du) as i32;
        }
        let du = su / (nb_u + 1) as f64;
        let dv = sv / (nb_v + 1) as f64;
        let max_v = self.range_v.1 - dv * 0.5;
        let max_u = self.range_u.1 - du * 0.5;
        let mut nodes = Vec::new();
        let mut pas_v = self.range_v.0 + dv;
        while pas_v < max_v {
            let mut pas_u = self.range_u.0 + du;
            while pas_u < max_u {
                nodes.push(Pnt2d::new(pas_u, pas_v));
                pas_u += du;
            }
            pas_v += dv;
        }
        nodes
    }

    fn gen_cone_nodes(&self, params: &Parameters) -> Vec<Pnt2d> {
        let ((du, dv), _) = self.cone_split_steps(params);
        let max_v = self.range_v.1 - dv * 0.5;
        let max_u = self.range_u.1 - du * 0.5;
        let mut nodes = Vec::new();
        let mut pas_v = self.range_v.0 + dv;
        while pas_v < max_v {
            let mut pas_u = self.range_u.0 + du;
            while pas_u < max_u {
                nodes.push(Pnt2d::new(pas_u, pas_v));
                pas_u += du;
            }
            pas_v += dv;
        }
        nodes
    }

    fn gen_sphere_nodes(&self, params: &Parameters) -> Vec<Pnt2d> {
        let Ok(sph) = self.surface.sphere() else {
            return Vec::new();
        };
        let arc_step = TangentialDeflection::arc_angular_step(
            sph.radius(),
            self.face_deflection,
            params.angle,
            params.min_size,
        );
        let step = 0.7 * arc_step;
        let diff_u = (self.range_u.1 - self.range_u.0).abs();
        let diff_v = (self.range_v.1 - self.range_v.0).abs();

        // For huge multi-meter spheres at fine chord tolerance (e.g. R=10m, tol=0.01mm),
        // the uniform 0.7*arc_step UV grid would generate millions of points and cluster near
        // poles. Use exact `arc_step` (which already meets `face_deflection`) with cos(v)-scaled
        // longitude spacing and an upper bound so accuracy and speed both hold.
        if step > 0.0 && (diff_u / step) * (diff_v / step) > 100_000.0 {
            const MAX_LARGE_SPHERE_NODES: f64 = 550_000.0;
            let mut dv_step = arc_step;
            // Average cos(v) over [range_v.0, range_v.1]: (sin(v1) - sin(v0)) / diff_v.
            let avg_cos = if diff_v > 1e-9 {
                ((self.range_v.1.sin() - self.range_v.0.sin()).abs() / diff_v).clamp(0.1, 1.0)
            } else {
                self.range_v.0.cos().abs().clamp(0.1, 1.0)
            };
            let est_nodes = (diff_u * diff_v * avg_cos) / (dv_step * dv_step);
            if est_nodes > MAX_LARGE_SPHERE_NODES {
                dv_step = (diff_u * diff_v * avg_cos / MAX_LARGE_SPHERE_NODES).sqrt();
            }
            let nb_v = ((diff_v / dv_step) as i32).max(1);
            let dv = diff_v / (nb_v + 1) as f64;
            let v_max = self.range_v.1 - precision::p_confusion();
            let u_max = self.range_u.1 - precision::p_confusion();
            let mut shift = false;
            let mut nodes = Vec::new();
            let mut pas_v = self.range_v.0 + dv;
            while pas_v < v_max {
                let cos_v = pas_v.cos().abs().max(0.05);
                let du_target = (dv_step / cos_v).min(diff_u * 0.25);
                let nb_u = ((diff_u / du_target) as i32).max(1);
                let du = diff_u / (nb_u + 1) as f64;
                shift = !shift;
                let d = if shift { 0.5 * du } else { 0.0 };
                let mut pas_u = self.range_u.0 + d;
                while pas_u < u_max {
                    nodes.push(Pnt2d::new(pas_u, pas_v));
                    pas_u += du;
                }
                pas_v += dv;
            }
            return nodes;
        }

        let compute_step = |range: (f64, f64), s: f64| -> (f64, f64) {
            let diff = range.1 - range.0;
            let step_out = diff / ((diff / s) as i32 + 1) as f64;
            (step_out, range.1 - precision::p_confusion())
        };
        let so_v = compute_step(self.range_v, step);
        let so_u = compute_step(self.range_u, step);
        let half_du = so_u.0 * 0.5;
        let mut shift = false;
        let mut nodes = Vec::new();
        let mut pas_v = self.range_v.0 + so_v.0;
        while pas_v < so_v.1 {
            shift = !shift;
            let d = if shift { half_du } else { 0.0 };
            let mut pas_u = self.range_u.0 + d;
            while pas_u < so_u.1 {
                nodes.push(Pnt2d::new(pas_u, pas_v));
                pas_u += so_u.0;
            }
            pas_v += so_v.0;
        }
        nodes
    }

    fn gen_torus_nodes(&self, params: &Parameters) -> Vec<Pnt2d> {
        let Ok(tor) = self.surface.torus() else {
            return Vec::new();
        };
        let r = tor.minor_radius();
        let big_r = tor.major_radius();
        let diff_u = self.range_u.1 - self.range_u.0;
        let diff_v = self.range_v.1 - self.range_v.0;

        let old_dv = TangentialDeflection::arc_angular_step(
            r,
            self.face_deflection,
            params.angle,
            params.min_size,
        );
        // Faithful OCCT: `Dv = 0.9 * oldDv; Dv = oldDv;`
        let mut dv = old_dv;
        let nb_v = ((diff_v / dv) as i32).max(2);
        dv = diff_v / (nb_v + 1) as f64;

        // Deliberate divergence from OCCT 8.0.2 (same as Thrivima's OCCT patch
        // V7_9_3-torus-mesh.patch): the U circles of this face are no larger than
        // the largest |R + r cos v| over its V range. A narrow patch at the axis of
        // a spindle torus (radii 323 m, patch 0.03 mm) otherwise got ~16 million U
        // steps. A face whose V range includes v = 0 keeps R + r and R as before.
        let two_pi = 2.0 * std::f64::consts::PI;
        let (c0, c1) = (occt_libm::cos(self.range_v.0), occt_libm::cos(self.range_v.1));
        let mut cos_min = c0.min(c1);
        let mut cos_max = c0.max(c1);
        if two_pi * (self.range_v.0 / two_pi).ceil() <= self.range_v.1 {
            cos_max = 1.0;
        }
        if two_pi * ((self.range_v.0 - std::f64::consts::PI) / two_pi).ceil()
            + std::f64::consts::PI
            <= self.range_v.1
        {
            cos_min = -1.0;
        }
        let rho = (big_r + r * cos_min).abs().max((big_r + r * cos_max).abs());

        let ru = (big_r + r).min(rho);
        let mut du = if ru > 1.0e-16 {
            let mut du0 = TangentialDeflection::arc_angular_step(
                ru,
                self.face_deflection,
                params.angle,
                params.min_size,
            );
            let aa = (du0 * du0 + old_dv * old_dv).sqrt();
            if aa < gp::resolution() {
                return Vec::new();
            }
            du0 *= old_dv.min(du0) / aa;
            du0
        } else {
            dv
        };
        let mut nb_u = ((diff_u / du) as i32).max(2);
        nb_u = nb_u.max((nb_v as f64 * diff_u * big_r.min(rho) / (diff_v * r) / 5.0) as i32);
        du = diff_u / (nb_u + 1) as f64;

        let param_u = if big_r < r {
            (0..=nb_u).map(|i| self.range_u.0 + i as f64 * du).collect()
        } else {
            Self::fill_torus_params(&self.u_params, self.range_u, nb_u, 0.5)
        };
        let param_v = Self::fill_torus_params(&self.v_params, self.range_v, nb_v, 2.0 / 3.0);

        let new_u = (self.range_u.0 + du * 0.1, self.range_u.1 - du * 0.1);
        let new_v = (self.range_v.0 + dv * 0.1, self.range_v.1 - dv * 0.1);
        let mut nodes = Vec::new();
        for &pas_u in &param_u {
            if pas_u >= new_u.0 && pas_u < new_u.1 {
                for &pas_v in &param_v {
                    if pas_v >= new_v.0 && pas_v < new_v.1 {
                        nodes.push(Pnt2d::new(pas_u, pas_v));
                    }
                }
            }
        }
        nodes
    }

    fn fill_torus_params(
        params: &RealMap,
        range: (f64, f64),
        steps_nb: i32,
        scale: f64,
    ) -> Vec<f64> {
        let mut arr = params.values().to_vec();
        let len = arr.len();
        if len == 0 {
            return Vec::new();
        }
        let diff = (range.1 - range.0).abs();
        let mut step = Self::calc_average_duv(&mut arr);
        step = step.max(diff / steps_nb as f64 / 2.0);
        let mut std_step = diff / len as f64;
        if step > std_step {
            std_step = step;
        }
        std_step *= scale;

        let mut out = Vec::new();
        for &pp in &arr {
            if out.iter().all(|&x: &f64| (x - pp).abs() > std_step) {
                out.push(pp);
            }
        }
        out
    }

    fn calc_average_duv(p: &mut [f64]) -> f64 {
        let len = p.len();
        let mut n = 0usize;
        let mut result = 0.0;
        for i in 0..len {
            for j in (i + 1)..len {
                if p[i] > p[j] {
                    p.swap(i, j);
                }
            }
            if i != 0 {
                let d = (p[i] - p[i - 1]).abs();
                if d > 1.0e-7 {
                    result += d;
                    n += 1;
                }
            }
        }
        if n > 0 { result / n as f64 } else { -1.0 }
    }

    fn get_undefined_interval_nb(&self, is_u: bool, continuity: GeomAbsShape) -> i32 {
        match self.kind {
            SplitterKind::Undefined => 1,
            SplitterKind::Extrusion => {
                if let Ok(curve) = self.surface.surface().basis_curve() {
                    let mut n = curve.nb_intervals(continuity).unwrap_or(1);
                    if n == 1 {
                        let ct = curve.get_type();
                        if ct == CurveType::BezierCurve || ct == CurveType::BSplineCurve {
                            n = curve.nb_poles().unwrap_or(2) - 1;
                        }
                    }
                    n
                } else {
                    1
                }
            }
            _ => {
                let gs = self.surface.surface();
                let np = if is_u {
                    gs.nb_u_poles().unwrap_or(2)
                } else {
                    gs.nb_v_poles().unwrap_or(2)
                };
                np - 1
            }
        }
    }

    fn get_undefined_intervals(&self, is_u: bool, continuity: GeomAbsShape, range: (f64, f64)) -> Vec<f64> {
        let mut nb = if is_u {
            self.surface.nb_u_intervals(continuity).unwrap_or(1)
        } else {
            self.surface.nb_v_intervals(continuity).unwrap_or(1)
        };
        if nb == 1 {
            nb = self.get_undefined_interval_nb(is_u, continuity);
            if nb > 1 {
                let diff = (range.1 - range.0) / nb as f64;
                return (1..nb).map(|i| range.0 + i as f64 * diff).collect();
            }
        }
        if is_u {
            self.surface.u_intervals(continuity).unwrap_or_default()
        } else {
            self.surface.v_intervals(continuity).unwrap_or_default()
        }
    }

    fn init_nurbs_parameters(&mut self, face: &FaceData, face_idx: usize, edges: &[EdgeData]) -> bool {
        if self.kind == SplitterKind::BoundaryParams {
            return true;
        }
        let cont = GeomAbsShape::CN;
        let iu = self.get_undefined_intervals(true, cont, self.range_u);
        let iv = self.get_undefined_intervals(false, cont, self.range_v);

        let split = if let Some(hs) = self.surface.geom_surface() {
            Self::to_split_intervals(hs, &iu, &iv)
        } else {
            false
        };

        if !Self::init_params_from_intervals(&iu, self.range_u, split, &mut self.u_params) {
            return false;
        }
        if !Self::init_params_from_intervals(&iv, self.range_v, split, &mut self.v_params) {
            return false;
        }
        // grabParamsOfEdges(Edge_Internal, Param_U | Param_V)
        for w in &face.wires {
            for &(ei, _) in &w.edges {
                let de = &edges[ei];
                for pc in &de.pcurves {
                    if pc.face_idx == face_idx && pc.is_internal() {
                        for p in &pc.points {
                            self.u_params.add(p.x());
                            self.v_params.add(p.y());
                        }
                    }
                }
            }
        }
        true
    }

    fn to_split_intervals(surf: &HSurface, iu: &[f64], iv: &[f64]) -> bool {
        for &u in iu {
            if precision::is_infinite(u) {
                continue;
            }
            for &v in iv {
                if precision::is_infinite(v) {
                    continue;
                }
                let (res, _) = norm_estim(surf, &Pnt2d::new(u, v), precision::confusion());
                if res != 0 {
                    return true;
                }
            }
        }
        false
    }

    fn init_params_from_intervals(
        intervals: &[f64],
        range: (f64, f64),
        split: bool,
        params: &mut RealMap,
    ) -> bool {
        let mut added = false;
        for i in 0..intervals.len() {
            let start = intervals[i];
            if start >= range.0 && start <= range.1 {
                params.add(start);
                added = true;
            }
            if split && i + 1 < intervals.len() {
                let mid = (start + intervals[i + 1]) / 2.0;
                if mid >= range.0 && mid <= range.1 {
                    params.add(mid);
                    added = true;
                }
            }
        }
        added
    }

    fn compute_grain_and_filter(
        &self,
        source: &RealMap,
        tol2d: f64,
        range_diff: f64,
        delta: f64,
        params: &Parameters,
    ) -> Vec<f64> {
        let mut min_diff = precision::p_confusion();
        if delta < 1.0 {
            min_diff /= delta;
        }
        let min_size_2d = self
            .surface
            .u_resolution(params.min_size)
            .max(self.surface.v_resolution(params.min_size));
        min_diff = min_size_2d.max(min_diff);

        let diff_max_lim = 0.1 * range_diff;
        let diff_min_lim = (0.005 * range_diff).max(2.0 * tol2d);
        let diff = min_size_2d.max(diff_max_lim.min(diff_min_lim));

        Self::filter_parameters(source, min_diff, diff)
    }

    fn filter_parameters(source: &RealMap, min_dist: f64, filter_dist: f64) -> Vec<f64> {
        let mut arr = source.values().to_vec();
        if arr.is_empty() {
            return Vec::new();
        }
        arr.sort_by(|a, b| a.total_cmp(b));

        // mandatory pre-filtering using min_dist
        let mut param_len = 1usize;
        for j in 1..arr.len() {
            if (arr[j] - arr[param_len - 1]) > min_dist {
                if param_len < j {
                    arr[param_len] = arr[j];
                }
                param_len += 1;
            }
        }
        if param_len == 1 {
            return vec![arr[0], arr[0]];
        }

        let mut res = Vec::new();
        let mut last_added = arr[0];
        let mut last_cand = last_added;
        let mut cand_def = false;
        res.push(last_added);

        let mut j = 1usize;
        while j + 1 < param_len {
            let val = arr[j];
            if val - last_added > filter_dist {
                if cand_def {
                    last_added = last_cand;
                    cand_def = false;
                    // re-evaluate j
                } else {
                    last_added = val;
                    j += 1;
                }
                res.push(last_added);
                continue;
            }
            last_cand = val;
            cand_def = true;
            j += 1;
        }
        res.push(arr[param_len - 1]);
        res
    }

    #[allow(clippy::too_many_arguments)]
    fn analytical_filter(
        surf: &HSurface,
        is_iso_u: bool,
        face_defl: f64,
        params: &[f64],
        control_params: &mut Vec<f64>,
        params_forbidden: &mut BTreeSet<OrderedF64>,
        ctrl_forbidden: &mut BTreeSet<OrderedF64>,
        mesh_params: &Parameters,
    ) -> BTreeSet<OrderedF64> {
        let mut to_remove = BTreeSet::new();
        if params.is_empty() || control_params.is_empty() {
            return to_remove;
        }
        let (start_idx, end_idx) = if is_iso_u {
            (0usize, params.len())
        } else if params.len() >= 2 {
            (1usize, params.len() - 1)
        } else {
            return to_remove;
        };

        let sq_max_defl = face_defl * face_defl;
        let sq_min_size = mesh_params.min_size * mesh_params.min_size;

        for &curr_param in &params[start_idx..end_idx] {
            let iso = if is_iso_u {
                surf.u_iso(curr_param)
            } else {
                surf.v_iso(curr_param)
            };
            let Ok(iso_curve) = iso else { continue };

            let mut prev_p = control_params[0];
            let Ok(d1_prev) = iso_curve.d1(prev_p) else {
                continue;
            };
            let (mut prev_pnt, mut prev_vec) = (d1_prev.p, d1_prev.d1);

            let mut j = 1usize;
            while j < control_params.len() {
                let mut curr_p = control_params[j];
                let Ok(d1_curr) = iso_curve.d1(curr_p) else {
                    j += 1;
                    continue;
                };
                let (mut curr_pnt, mut curr_vec) = (d1_curr.p, d1_curr.d1);
                let mid_p = 0.5 * (prev_p + curr_p);
                let mid_pnt = iso_curve.d0(mid_p).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0));
                let sq_dist = square_deflection_of_segment(&prev_pnt, &curr_pnt, &mid_pnt);

                let angle = if prev_vec.square_magnitude() > precision::square_confusion()
                    && curr_vec.square_magnitude() > precision::square_confusion()
                {
                    prev_vec.angle(&curr_vec).unwrap_or(0.0)
                } else {
                    0.0
                };

                if (sq_dist > sq_max_defl || angle > mesh_params.angle_interior)
                    && sq_dist > sq_min_size
                    && control_params.len() < 400
                {
                    control_params.insert(j, mid_p);
                    continue;
                }

                let mut move_steps = 1usize;
                if (sq_dist < sq_max_defl || angle < mesh_params.angle_interior)
                    && control_params.len() > 3
                    && j + 1 < control_params.len()
                {
                    let tmp_p = control_params[j + 1];
                    if let Ok(d1_tmp) = iso_curve.d1(tmp_p) {
                        let (tmp_pnt, tmp_vec) = (d1_tmp.p, d1_tmp.d1);
                        let tmp_mid_p = 0.5 * (prev_p + tmp_p);
                        let tmp_mid_pnt = iso_curve.d0(tmp_mid_p).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0));
                        let tmp_sq_dist =
                            square_deflection_of_segment(&prev_pnt, &tmp_pnt, &tmp_mid_pnt);
                        if tmp_sq_dist < sq_max_defl {
                            let ok_ang = prev_vec.square_magnitude() < gp::resolution()
                                || tmp_vec.square_magnitude() < gp::resolution()
                                || prev_vec.angle(&tmp_vec).unwrap_or(0.0)
                                    < mesh_params.angle_interior;
                            if ok_ang {
                                to_remove.insert(OrderedF64::new(curr_p));
                                curr_p = tmp_p;
                                curr_pnt = tmp_pnt;
                                curr_vec = tmp_vec;
                                move_steps += 1;
                            } else {
                                params_forbidden.insert(OrderedF64::new(curr_param));
                                ctrl_forbidden.insert(OrderedF64::new(curr_p));
                            }
                        }
                    }
                }
                prev_p = curr_p;
                prev_pnt = curr_pnt;
                prev_vec = curr_vec;
                j += move_steps;
            }
        }
        to_remove
    }

    fn gen_nurbs_nodes(
        &mut self,
        face: &FaceData,
        face_idx: usize,
        edges: &[EdgeData],
        params: &Parameters,
    ) -> Vec<Pnt2d> {
        if !self.init_nurbs_parameters(face, face_idx, edges) {
            return Vec::new();
        }
        let Some(surf) = self.surface.geom_surface().cloned() else {
            return Vec::new();
        };
        let mut params_u = self.compute_grain_and_filter(
            &self.u_params,
            self.surface.u_resolution(self.face_deflection),
            self.range_u.1 - self.range_u.0,
            self.delta.0,
            params,
        );
        let mut params_v = self.compute_grain_and_filter(
            &self.v_params,
            self.surface.v_resolution(self.face_deflection),
            self.range_v.1 - self.range_v.0,
            self.delta.1,
            params,
        );
        let mut fixed_u = BTreeSet::new();
        let mut fixed_v = BTreeSet::new();

        let mut remove_u = Self::analytical_filter(
            &surf,
            false,
            self.face_deflection,
            &params_v,
            &mut params_u,
            &mut fixed_v,
            &mut fixed_u,
            params,
        );
        let mut remove_v = Self::analytical_filter(
            &surf,
            true,
            self.face_deflection,
            &params_u,
            &mut params_v,
            &mut fixed_u,
            &mut fixed_v,
            params,
        );
        for k in &fixed_u {
            remove_u.remove(k);
        }
        for k in &fixed_v {
            remove_v.remove(k);
        }

        let mut nodes = Vec::new();
        for &u in &params_u {
            if remove_u.contains(&OrderedF64::new(u)) {
                continue;
            }
            for &v in &params_v {
                if remove_v.contains(&OrderedF64::new(v)) {
                    continue;
                }
                nodes.push(Pnt2d::new(u, v));
            }
        }
        nodes
    }
}
