//! Port of:
//! - `ShapeUpgrade_SplitSurface.{hxx,cxx}`
//! - `ShapeUpgrade_SplitSurfaceAngle.{hxx,cxx}`
//! - `ShapeUpgrade_SplitSurfaceArea.{hxx,lxx,cxx}`
//! - `ShapeUpgrade_SplitSurfaceContinuity.{hxx,cxx}`

use std::sync::Arc;

use occt_geom::{
    GeomAdaptorSurface, GeomSurface, HSurface, OffsetSurface, RectangularTrimmedSurface,
    Shape as GeomAbsShape, Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution,
};
use occt_gp::precision;
use occt_shapeanalysis::shape_extend::{
    decode_status, encode_status, CompositeSurface, Parametrisation, Status,
};

use crate::split_curve::{continuity_rank, SplitCurve3d};

/// Mode of `SplitSurface` specialization (replaces OCCT subclassing).
#[derive(Clone, Debug)]
pub enum SplitSurfaceKind {
    Plain,
    Angle {
        max_angle: f64,
    },
    Area {
        nb_parts: i32,
        u_nb_split: i32,
        v_nb_split: i32,
        splitting_into_squares: bool,
    },
    Continuity {
        criterion: GeomAbsShape,
        tolerance: f64,
        cont: i32,
    },
}

/// Port of `ShapeUpgrade_SplitSurface` and its subclasses.
#[derive(Clone, Debug)]
pub struct SplitSurface {
    pub u_split_values: Vec<f64>,
    pub v_split_values: Vec<f64>,
    pub nb_resulting_row: usize,
    pub nb_resulting_col: usize,
    pub surface: Option<HSurface>,
    pub status: i32,
    pub res_surfaces: CompositeSurface,
    pub area: f64,
    pub u_size: f64,
    pub v_size: f64,
    pub kind: SplitSurfaceKind,
}

impl Default for SplitSurface {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurface {
    pub fn new() -> Self {
        Self {
            u_split_values: Vec::new(),
            v_split_values: Vec::new(),
            nb_resulting_row: 0,
            nb_resulting_col: 0,
            surface: None,
            status: 0,
            res_surfaces: CompositeSurface::new(),
            area: 0.0,
            u_size: 0.0,
            v_size: 0.0,
            kind: SplitSurfaceKind::Plain,
        }
    }

    pub fn new_angle(max_angle: f64) -> Self {
        let mut s = Self::new();
        s.kind = SplitSurfaceKind::Angle { max_angle };
        s
    }

    pub fn new_area() -> Self {
        let mut s = Self::new();
        s.kind = SplitSurfaceKind::Area {
            nb_parts: 1,
            u_nb_split: -1,
            v_nb_split: -1,
            splitting_into_squares: false,
        };
        s
    }

    pub fn new_continuity() -> Self {
        let mut s = Self::new();
        s.kind = SplitSurfaceKind::Continuity {
            criterion: GeomAbsShape::C1,
            tolerance: precision::confusion(),
            cont: 1,
        };
        s
    }

    pub fn init_full(&mut self, s: HSurface) {
        self.status = encode_status(Status::Ok);
        let (u1, u2, v1, v2) = s.bounds();
        self.surface = Some(s);
        self.res_surfaces = CompositeSurface::new();
        self.nb_resulting_row = 1;
        self.nb_resulting_col = 1;
        self.u_split_values = vec![u1, u2];
        self.v_split_values = vec![v1, v2];
    }

    pub fn init(
        &mut self,
        s: HSurface,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        the_area: f64,
    ) {
        self.status = encode_status(Status::Ok);
        self.res_surfaces = CompositeSurface::new();
        self.nb_resulting_row = 1;
        self.nb_resulting_col = 1;
        self.area = the_area;

        let (mut u1, mut u2, mut v1, mut v2) = s.bounds();
        let prec = precision::p_confusion();
        if s.is_u_periodic() && u_last - u_first <= u2 - u1 + prec {
            u1 = u_first;
            u2 = u1 + s.u_period().unwrap_or(0.0);
        }
        if s.is_v_periodic() && v_last - v_first <= v2 - v1 + prec {
            v1 = v_first;
            v2 = v1 + s.v_period().unwrap_or(0.0);
        }

        let (mut uf, mut ul) = if u_first > u2 - prec || u_last < u1 - prec {
            (u1, u2)
        } else {
            (u1.max(u_first), u2.min(u_last))
        };
        let (mut vf, mut vl) = if v_first > v2 - prec || v_last < v1 - prec {
            (v1, v2)
        } else {
            (v1.max(v_first), v2.min(v_last))
        };

        if self.area != 0.0 {
            let u_mid = (uf + ul) / 2.0;
            let v_mid = (vf + vl) / 2.0;
            // Compute approximate iso lengths via sampling / BRepGProp
            let _ = (u_mid, v_mid);
            if let Ok(_tr) = RectangularTrimmedSurface::new(s.clone(), uf, ul, vf, vl, true, true) {
                if let Ok(gas) = GeomAdaptorSurface::new(&s) {
                    let u_res = gas.u_resolution(1.0);
                    let v_res = gas.v_resolution(1.0);
                    if u_res > 0.0 {
                        self.u_size = (ul - uf).abs() / u_res;
                    }
                    if v_res > 0.0 {
                        self.v_size = (vl - vf).abs() / v_res;
                    }
                }
            }
        }

        if ul - uf < prec {
            let p2 = prec / 2.0;
            uf -= p2;
            ul += p2;
        }
        if vl - vf < prec {
            let p2 = prec / 2.0;
            vf -= p2;
            vl += p2;
        }

        self.surface = Some(s);
        self.u_split_values = vec![uf, ul];
        self.v_split_values = vec![vf, vl];
    }

    pub fn set_u_split_values(&mut self, values: &[f64]) {
        if values.is_empty() || self.u_split_values.is_empty() {
            return;
        }
        insert_split_values(&mut self.u_split_values, values);
    }

    pub fn set_v_split_values(&mut self, values: &[f64]) {
        if values.is_empty() || self.v_split_values.is_empty() {
            return;
        }
        insert_split_values(&mut self.v_split_values, values);
    }

    pub fn u_split_values(&self) -> &[f64] {
        &self.u_split_values
    }

    pub fn v_split_values(&self) -> &[f64] {
        &self.v_split_values
    }

    pub fn status(&self, status: Status) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_flags(&self) -> i32 {
        self.status
    }

    pub fn res_surfaces(&self) -> &CompositeSurface {
        &self.res_surfaces
    }

    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        let cont = match criterion {
            GeomAbsShape::C2 => 2,
            GeomAbsShape::C3 => 3,
            GeomAbsShape::CN => 4,
            _ => 1,
        };
        if let SplitSurfaceKind::Continuity {
            criterion: c,
            cont: co,
            ..
        } = &mut self.kind
        {
            *c = criterion;
            *co = cont;
        } else {
            self.kind = SplitSurfaceKind::Continuity {
                criterion,
                tolerance: precision::confusion(),
                cont,
            };
        }
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        if let SplitSurfaceKind::Continuity { tolerance, .. } = &mut self.kind {
            *tolerance = tol;
        }
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute(segment);
        self.build(segment);
    }

    pub fn compute(&mut self, segment: bool) {
        let kind = self.kind.clone();
        match kind {
            SplitSurfaceKind::Plain => {
                self.status = encode_status(Status::Ok);
            }
            SplitSurfaceKind::Angle { max_angle } => self.compute_angle(max_angle),
            SplitSurfaceKind::Area {
                nb_parts,
                u_nb_split,
                v_nb_split,
                splitting_into_squares,
            } => self.compute_area(nb_parts, u_nb_split, v_nb_split, splitting_into_squares),
            SplitSurfaceKind::Continuity {
                criterion,
                tolerance,
                cont,
            } => self.compute_continuity(segment, criterion, tolerance, cont),
        }
    }

    fn compute_angle(&mut self, max_angle: f64) {
        let Some(surf) = self.surface.as_ref() else {
            return;
        };
        let mut u1 = 0.0;
        let mut u2 = 0.0;
        let mut is_rect = false;
        let s: &Surface = match surf.as_ref() {
            Surface::RectangularTrimmed(rts) => {
                is_rect = true;
                let (a, b, _, _) = Surface::RectangularTrimmed(rts.clone()).bounds();
                u1 = a;
                u2 = b;
                rts.basis_surface()
            }
            Surface::Offset(ofs) => ofs.basis_surface(),
            other => other,
        };

        if matches!(
            s,
            Surface::Revolution(_)
                | Surface::Cone(_)
                | Surface::Torus(_)
                | Surface::Cylinder(_)
                | Surface::Sphere(_)
        ) {
            let u_first = self.u_split_values[0];
            let u_last = *self.u_split_values.last().unwrap();
            let u_length = u_last - u_first;
            let nb_segments = ((u_length - precision::angular()) / max_angle) as i32 + 1;
            let nb_segments = nb_segments.max(1);
            if nb_segments == 1 && (!is_rect || !(u_length < max_angle) || !((u2 - u1) < max_angle)) {
                self.status = encode_status(Status::Done2);
            }
            let seg_angle = u_length / nb_segments as f64;
            let mut curr_angle = seg_angle + u_first;
            let mut split_values = Vec::with_capacity((nb_segments - 1) as usize);
            for _ in 1..nb_segments {
                split_values.push(curr_angle);
                curr_angle += seg_angle;
            }
            self.set_u_split_values(&split_values);
        }
    }

    fn compute_area(
        &mut self,
        nb_parts: i32,
        mut u_nb_split: i32,
        mut v_nb_split: i32,
        splitting_into_squares: bool,
    ) {
        if nb_parts <= 1 {
            return;
        }
        let Some(surf) = self.surface.clone() else {
            return;
        };
        let u0 = self.u_split_values[0];
        let u1 = self.u_split_values[1];
        let v0 = self.v_split_values[0];
        let v1 = self.v_split_values[1];
        let ads = match GeomAdaptorSurface::with_bounds(&surf, u0, u1, v0, v1, 0.0, 0.0) {
            Ok(a) => a,
            Err(_) => return,
        };
        let mut koef_u = ads.u_resolution(1.0);
        let mut koef_v = ads.v_resolution(1.0);
        if koef_u == 0.0 {
            koef_u = 1.0;
        }
        if koef_v == 0.0 {
            koef_v = 1.0;
        }
        let u_size = (u1 - u0).abs() / koef_u;
        let v_size = (v1 - v0).abs() / koef_v;
        let mut nb_uv = u_size / v_size;
        let is_u_first = nb_uv > 1.0;
        let u_is_primary = nb_uv >= 1.0;
        if nb_uv < 1.0 {
            nb_uv = 1.0 / nb_uv;
        }

        let fixed_uv = u_nb_split > 0 && v_nb_split > 0;
        let (nb_split_f, mut nb_split_s) = if splitting_into_squares && nb_parts > 0 {
            if !fixed_uv {
                let sq = (self.area / nb_parts as f64).sqrt();
                u_nb_split = (self.u_size / sq) as i32;
                v_nb_split = (self.v_size / sq) as i32;
                if u_nb_split == 0 {
                    u_nb_split = 1;
                }
                if v_nb_split == 0 {
                    v_nb_split = 1;
                }
            }
            if is_u_first {
                (u_nb_split, v_nb_split)
            } else {
                (v_nb_split, u_nb_split)
            }
        } else {
            let f = if nb_uv >= nb_parts as f64 {
                nb_parts
            } else {
                ((nb_parts as f64) * nb_uv.ceil()).sqrt().ceil() as i32
            };
            let s = if nb_uv >= nb_parts as f64 {
                0
            } else {
                ((nb_parts as f64) / (f as f64)).ceil() as i32
            };
            (f, s)
        };
        if nb_split_s == 1 && !fixed_uv {
            nb_split_s += 1;
        }
        if nb_split_f == 0 {
            return;
        }
        if let SplitSurfaceKind::Area {
            u_nb_split: us,
            v_nb_split: vs,
            ..
        } = &mut self.kind
        {
            *us = u_nb_split;
            *vs = v_nb_split;
        }

        let (first_split, second_split) = if u_is_primary {
            (&mut self.u_split_values, &mut self.v_split_values)
        } else {
            (&mut self.v_split_values, &mut self.u_split_values)
        };

        let step = (first_split[1] - first_split[0]) / nb_split_f as f64;
        let mut prev = first_split[0];
        for i in 1..nb_split_f {
            let next = prev + step;
            first_split.insert(i as usize, next);
            prev = next;
        }
        if nb_split_s > 0 {
            let step = (second_split[1] - second_split[0]) / nb_split_s as f64;
            let mut prev = second_split[0];
            for i in 1..nb_split_s {
                let next = prev + step;
                second_split.insert(i as usize, next);
                prev = next;
            }
        }
    }

    fn compute_continuity(
        &mut self,
        segment: bool,
        criterion: GeomAbsShape,
        tolerance: f64,
        cont_order: i32,
    ) {
        let Some(surf_arc) = self.surface.clone() else {
            return;
        };
        if !segment {
            let (uf, ul, vf, vl) = surf_arc.bounds();
            if !precision::is_infinite(uf) {
                self.u_split_values[0] = uf;
            }
            if !precision::is_infinite(ul) {
                let n = self.u_split_values.len();
                self.u_split_values[n - 1] = ul;
            }
            if !precision::is_infinite(vf) {
                self.v_split_values[0] = vf;
            }
            if !precision::is_infinite(vl) {
                let n = self.v_split_values.len();
                self.v_split_values[n - 1] = vl;
            }
        }

        let mut u_first = self.u_split_values[0];
        let mut u_last = *self.u_split_values.last().unwrap();
        let mut v_first = self.v_split_values[0];
        let mut v_last = *self.v_split_values.last().unwrap();
        let prec = precision::confusion();

        if continuity_rank(surf_arc.continuity()) < continuity_rank(criterion) {
            self.status = encode_status(Status::Done2);
        }
        if self.u_split_values.len() > 2 || self.v_split_values.len() > 2 {
            self.status = encode_status(Status::Done1);
        }

        match surf_arc.as_ref() {
            Surface::Revolution(rev) => {
                if continuity_rank(surf_arc.continuity()) >= continuity_rank(criterion)
                    && self.u_split_values.len() == 2
                    && self.v_split_values.len() == 2
                {
                    return;
                }
                let mut spc = SplitCurve3d::new_continuity();
                spc.init(rev.basis_curve().clone(), v_first, v_last);
                spc.set_criterion(criterion);
                spc.set_tolerance(tolerance);
                spc.set_split_values(&self.v_split_values);
                spc.compute();
                let spc_status = spc.base.status;
                self.v_split_values = spc.base.split_values;
                for st in [Status::Done1, Status::Done2, Status::Done3] {
                    if occt_shapeanalysis::shape_extend::decode_status(spc_status, st) {
                        self.status |= encode_status(st);
                    }
                }
                return;
            }
            Surface::LinearExtrusion(ext) => {
                if continuity_rank(surf_arc.continuity()) >= continuity_rank(criterion)
                    && self.u_split_values.len() == 2
                    && self.v_split_values.len() == 2
                {
                    return;
                }
                let mut spc = SplitCurve3d::new_continuity();
                spc.init(ext.basis_curve().clone(), u_first, u_last);
                spc.set_criterion(criterion);
                spc.set_tolerance(tolerance);
                spc.set_split_values(&self.u_split_values);
                spc.compute();
                let spc_status = spc.base.status;
                self.u_split_values = spc.base.split_values;
                for st in [Status::Done1, Status::Done2, Status::Done3] {
                    if occt_shapeanalysis::shape_extend::decode_status(spc_status, st) {
                        self.status |= encode_status(st);
                    }
                }
                if occt_shapeanalysis::shape_extend::decode_status(spc_status, Status::Done3) {
                    if let Some(new_c) = spc.curve {
                        let new_ext = SurfaceOfLinearExtrusion::new(
                            new_c,
                            *ext.direction(),
                        );
                        self.surface = Some(Arc::new(Surface::LinearExtrusion(new_ext)));
                    }
                }
                return;
            }
            Surface::RectangularTrimmed(rts) => {
                if continuity_rank(surf_arc.continuity()) >= continuity_rank(criterion)
                    && self.u_split_values.len() == 2
                    && self.v_split_values.len() == 2
                {
                    return;
                }
                let (u1, u2, v1, v2) = surf_arc.bounds();
                let mut sps = SplitSurface::new_continuity();
                sps.init(
                    rts.basis_surface().clone(),
                    u1.max(u_first),
                    u2.min(u_last),
                    v1.max(v_first),
                    v2.min(v_last),
                    0.0,
                );
                sps.set_u_split_values(&self.u_split_values);
                sps.set_v_split_values(&self.v_split_values);
                sps.set_tolerance(tolerance);
                sps.set_criterion(criterion);
                sps.compute(true);
                self.u_split_values = sps.u_split_values;
                self.v_split_values = sps.v_split_values;
                self.status |= sps.status;
                return;
            }
            Surface::Offset(ofs) => {
                let bas_crit = match criterion {
                    GeomAbsShape::C2 => GeomAbsShape::C3,
                    GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
                    _ => GeomAbsShape::C2,
                };
                if continuity_rank(ofs.basis_surface().continuity()) >= continuity_rank(bas_crit)
                    && self.u_split_values.len() == 2
                    && self.v_split_values.len() == 2
                {
                    return;
                }
                let mut sps = SplitSurface::new_continuity();
                sps.init(
                    ofs.basis_surface().clone(),
                    u_first,
                    u_last,
                    v_first,
                    v_last,
                    0.0,
                );
                sps.set_u_split_values(&self.u_split_values);
                sps.set_v_split_values(&self.v_split_values);
                sps.set_tolerance(tolerance);
                sps.set_criterion(bas_crit);
                sps.compute(true);
                self.u_split_values = sps.u_split_values;
                self.v_split_values = sps.v_split_values;
                self.status |= sps.status;
                return;
            }
            _ => {}
        }

        let mut bs = match surf_arc.as_ref() {
            Surface::BSpline(b) => b.clone(),
            _ => return,
        };
        if continuity_rank(surf_arc.continuity()) >= continuity_rank(criterion) {
            return;
        }

        let u_deg = bs.u_degree();
        let v_deg = bs.v_degree();
        let nb_u_knots = bs.nb_u_knots();
        let nb_v_knots = bs.nb_v_knots();
        let u_first_ind = bs.first_u_knot_index() + 1;
        let mut u_last_ind = bs.last_u_knot_index() - 1;
        let v_first_ind = bs.first_v_knot_index() + 1;
        let mut v_last_ind = bs.last_v_knot_index() - 1;

        if nb_u_knots > 2 {
            let mut iknot = u_first_ind;
            let mut j = 1_usize;
            while j < self.u_split_values.len() {
                u_last = self.u_split_values[j];
                while iknot <= u_last_ind {
                    let valknot = match bs.u_knot(iknot) {
                        Ok(k) => k,
                        Err(_) => break,
                    };
                    if valknot <= u_first + prec {
                        iknot += 1;
                        continue;
                    }
                    if valknot >= u_last - prec {
                        break;
                    }
                    let mut cont = u_deg - bs.u_multiplicity(iknot).unwrap_or(0);
                    if cont < cont_order {
                        let new_mult = u_deg - cont_order;
                        let mut corrected = if new_mult >= 0 {
                            bs.remove_u_knot(iknot, new_mult, tolerance).unwrap_or(false)
                        } else {
                            false
                        };
                        if corrected && new_mult > 0 {
                            cont = u_deg - bs.u_multiplicity(iknot).unwrap_or(u_deg);
                            corrected = cont >= cont_order;
                        }
                        if corrected {
                            if new_mult == 0 {
                                iknot -= 1;
                                u_last_ind -= 1;
                            }
                            self.status |= encode_status(Status::Done3);
                        } else {
                            let u = bs.u_knot(iknot).unwrap_or(valknot);
                            self.u_split_values.insert(j, u);
                            j += 1;
                            self.nb_resulting_row += 1;
                        }
                    }
                    iknot += 1;
                }
                u_first = u_last;
                j += 1;
            }
        }

        if nb_v_knots > 2 {
            let mut iknot = v_first_ind;
            let mut j1 = 1_usize;
            while j1 < self.v_split_values.len() {
                v_last = self.v_split_values[j1];
                while iknot <= v_last_ind {
                    let valknot = match bs.v_knot(iknot) {
                        Ok(k) => k,
                        Err(_) => break,
                    };
                    if valknot <= v_first + prec {
                        iknot += 1;
                        continue;
                    }
                    if valknot >= v_last - prec {
                        break;
                    }
                    let mut cont = v_deg - bs.v_multiplicity(iknot).unwrap_or(0);
                    if cont < cont_order {
                        let new_mult = v_deg - cont_order;
                        let mut corrected = if new_mult >= 0 {
                            bs.remove_v_knot(iknot, new_mult, tolerance).unwrap_or(false)
                        } else {
                            false
                        };
                        if corrected && new_mult > 0 {
                            cont = v_deg - bs.v_multiplicity(iknot).unwrap_or(v_deg);
                            corrected = cont >= cont_order;
                        }
                        if corrected {
                            if new_mult == 0 {
                                iknot -= 1;
                                v_last_ind -= 1;
                            }
                            self.status |= encode_status(Status::Done3);
                        } else {
                            let v = bs.v_knot(iknot).unwrap_or(valknot);
                            self.v_split_values.insert(j1, v);
                            j1 += 1;
                            self.nb_resulting_col += 1;
                        }
                    }
                    iknot += 1;
                }
                v_first = v_last;
                j1 += 1;
            }
        }

        if self.status(Status::Done3) {
            self.surface = Some(Arc::new(Surface::BSpline(bs)));
        }
        if self.u_split_values.len() > 2 || self.v_split_values.len() > 2 {
            self.status |= encode_status(Status::Done1);
        }
    }

    pub fn build(&mut self, segment: bool) {
        let Some(surf_arc) = self.surface.clone() else {
            return;
        };
        let prec = precision::p_confusion();
        let u_first = self.u_split_values[0];
        let u_last = *self.u_split_values.last().unwrap();
        let v_first = self.v_split_values[0];
        let v_last = *self.v_split_values.last().unwrap();

        if self.u_split_values.len() > 2 || self.v_split_values.len() > 2 {
            self.status = encode_status(Status::Done1);
        }

        match surf_arc.as_ref() {
            Surface::Revolution(rev) => {
                let mut spc = SplitCurve3d::new();
                spc.init(rev.basis_curve().clone(), v_first, v_last);
                spc.set_split_values(&self.v_split_values);
                spc.build(segment);
                let nc_total = spc.get_curves().len();
                self.nb_resulting_col = nc_total;
                let mut grid: Vec<Vec<HSurface>> = Vec::new();
                if self.u_split_values.len() > 2 {
                    self.nb_resulting_row = self.u_split_values.len() - 1;
                    grid.resize_with(self.nb_resulting_row, Vec::new);
                    for nc in 0..nc_total {
                        let new_rev = SurfaceOfRevolution::new(
                            spc.get_curves()[nc].clone(),
                            &rev.axis(),
                        );
                        let new_rev_s = Arc::new(Surface::Revolution(new_rev));
                        let (_, _, v1p, v2p) = new_rev_s.bounds();
                        for nc1 in 0..self.nb_resulting_row {
                            let s = RectangularTrimmedSurface::new(
                                new_rev_s.clone(),
                                self.u_split_values[nc1],
                                self.u_split_values[nc1 + 1],
                                v1p,
                                v2p,
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or_else(|_| new_rev_s.clone());
                            grid[nc1].push(s);
                        }
                    }
                } else {
                    self.nb_resulting_row = 1;
                    let mut row = Vec::with_capacity(nc_total);
                    for nc in 0..nc_total {
                        let new_rev = SurfaceOfRevolution::new(
                            spc.get_curves()[nc].clone(),
                            &rev.axis(),
                        );
                        let new_rev_s = Arc::new(Surface::Revolution(new_rev));
                        let (u1, u2, v1, v2) = new_rev_s.bounds();
                        let s = if u_first == u1 && u_last == u2 {
                            new_rev_s
                        } else {
                            RectangularTrimmedSurface::new(
                                new_rev_s.clone(),
                                u_first,
                                u_last,
                                v1,
                                v2,
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or(new_rev_s)
                        };
                        row.push(s);
                    }
                    grid.push(row);
                }
                let _ = self.res_surfaces.init_param(
                    grid,
                    Parametrisation::Natural,
                );
                self.res_surfaces.set_u_first_value(self.u_split_values[0]);
                self.res_surfaces.set_v_first_value(self.v_split_values[0]);
                for st in [Status::Done1, Status::Done2, Status::Done3] {
                    if spc.status(st) {
                        self.status |= encode_status(st);
                    }
                }
                return;
            }
            Surface::LinearExtrusion(ext) => {
                let mut spc = SplitCurve3d::new();
                spc.init(ext.basis_curve().clone(), u_first, u_last);
                spc.set_split_values(&self.u_split_values);
                spc.build(segment);
                self.nb_resulting_row = spc.get_curves().len();
                let mut grid: Vec<Vec<HSurface>> = Vec::with_capacity(self.nb_resulting_row);
                if self.v_split_values.len() > 2 {
                    self.nb_resulting_col = self.v_split_values.len() - 1;
                    for nc1 in 0..self.nb_resulting_row {
                        let new_ext = SurfaceOfLinearExtrusion::new(
                            spc.get_curves()[nc1].clone(),
                            *ext.direction(),
                        );
                        let new_ext_s = Arc::new(Surface::LinearExtrusion(new_ext));
                        let (u1p, u2p, _, _) = new_ext_s.bounds();
                        let mut row = Vec::with_capacity(self.nb_resulting_col);
                        for nc2 in 0..self.nb_resulting_col {
                            let s = RectangularTrimmedSurface::new(
                                new_ext_s.clone(),
                                u1p,
                                u2p,
                                self.v_split_values[nc2],
                                self.v_split_values[nc2 + 1],
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or_else(|_| new_ext_s.clone());
                            row.push(s);
                        }
                        grid.push(row);
                    }
                } else {
                    self.nb_resulting_col = 1;
                    for nc1 in 0..self.nb_resulting_row {
                        let new_ext = SurfaceOfLinearExtrusion::new(
                            spc.get_curves()[nc1].clone(),
                            *ext.direction(),
                        );
                        let new_ext_s = Arc::new(Surface::LinearExtrusion(new_ext));
                        let (u1, u2, v1, v2) = new_ext_s.bounds();
                        let s = if v_first == v1 && v_last == v2 {
                            new_ext_s
                        } else {
                            RectangularTrimmedSurface::new(
                                new_ext_s.clone(),
                                u1.max(u_first),
                                u2.min(u_last),
                                v1.max(v_first),
                                v2.min(v_last),
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or(new_ext_s)
                        };
                        grid.push(vec![s]);
                    }
                }
                let _ = self.res_surfaces.init_param(
                    grid,
                    Parametrisation::Natural,
                );
                self.res_surfaces.set_u_first_value(self.u_split_values[0]);
                self.res_surfaces.set_v_first_value(self.v_split_values[0]);
                for st in [Status::Done1, Status::Done2, Status::Done3] {
                    if spc.status(st) {
                        self.status |= encode_status(st);
                    }
                }
                return;
            }
            Surface::RectangularTrimmed(rts) => {
                let mut sps = SplitSurface::new();
                sps.init(rts.basis_surface().clone(), u_first, u_last, v_first, v_last, 0.0);
                sps.set_u_split_values(&self.u_split_values);
                sps.set_v_split_values(&self.v_split_values);
                sps.status = self.status;
                sps.build(segment);
                self.status |= sps.status;
                self.res_surfaces = sps.res_surfaces;
                self.nb_resulting_row = sps.nb_resulting_row;
                self.nb_resulting_col = sps.nb_resulting_col;
                return;
            }
            Surface::Offset(ofs) => {
                let mut sps = SplitSurface::new();
                sps.init(ofs.basis_surface().clone(), u_first, u_last, v_first, v_last, 0.0);
                sps.set_u_split_values(&self.u_split_values);
                sps.set_v_split_values(&self.v_split_values);
                sps.status = self.status;
                sps.build(segment);
                let nu = sps.res_surfaces.nb_u_patches();
                let nv = sps.res_surfaces.nb_v_patches();
                let mut grid = Vec::with_capacity(nu);
                for i in 1..=nu {
                    let mut row = Vec::with_capacity(nv);
                    for j in 1..=nv {
                        let p = sps.res_surfaces.patch(i, j);
                        let s = OffsetSurface::new(p.clone(), ofs.offset(), true)
                            .map(|o| Arc::new(Surface::Offset(o)))
                            .unwrap_or_else(|_| p.clone());
                        row.push(s);
                    }
                    grid.push(row);
                }
                let _ = self.res_surfaces.init_param(
                    grid,
                    Parametrisation::Natural,
                );
                self.res_surfaces.set_u_first_value(self.u_split_values[0]);
                self.res_surfaces.set_v_first_value(self.v_split_values[0]);
                self.status |= sps.status;
                self.nb_resulting_row = nu;
                self.nb_resulting_col = nv;
                return;
            }
            _ => {}
        }

        self.nb_resulting_row = self.u_split_values.len().saturating_sub(1);
        self.nb_resulting_col = self.v_split_values.len().saturating_sub(1);
        if self.nb_resulting_row == 0 || self.nb_resulting_col == 0 {
            return;
        }

        if self.nb_resulting_row == 1 && self.nb_resulting_col == 1 {
            let (u1, u2, v1, v2) = surf_arc.bounds();
            let mut filled = true;
            if (u1 - u_first).abs() < prec
                && (u2 - u_last).abs() < prec
                && (v1 - v_first).abs() < prec
                && (v2 - v_last).abs() < prec
            {
                let _ = self.res_surfaces.init_param(
                    vec![vec![surf_arc.clone()]],
                    Parametrisation::Natural,
                );
            } else if !segment
                || !matches!(surf_arc.as_ref(), Surface::BSpline(_))
                || !self.status(Status::Done2)
            {
                let s = RectangularTrimmedSurface::new(
                    surf_arc.clone(),
                    u_first,
                    u_last,
                    v_first,
                    v_last,
                    true,
                    true,
                )
                .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                .unwrap_or_else(|_| surf_arc.clone());
                let _ = self.res_surfaces.init_param(
                    vec![vec![s]],
                    Parametrisation::Natural,
                );
            } else {
                filled = false;
            }
            if filled {
                self.res_surfaces.set_u_first_value(self.u_split_values[0]);
                self.res_surfaces.set_v_first_value(self.v_split_values[0]);
                return;
            }
        }

        if let Surface::BSpline(bs) = surf_arc.as_ref() {
            let u_first_ind = bs.first_u_knot_index();
            let u_last_ind = bs.last_u_knot_index();
            let mut j = u_first_ind;
            for ii in 0..self.u_split_values.len() {
                let spval = self.u_split_values[ii];
                while j <= u_last_ind {
                    let kj = bs.u_knot(j).unwrap_or(spval);
                    if spval > kj + prec {
                        j += 1;
                        continue;
                    }
                    if spval < kj - prec {
                        break;
                    }
                    self.u_split_values[ii] = kj;
                    j += 1;
                }
                if j >= u_last_ind {
                    break;
                }
            }
            let v_first_ind = bs.first_v_knot_index();
            let v_last_ind = bs.last_v_knot_index();
            let mut j = v_first_ind;
            for ii in 0..self.v_split_values.len() {
                let spval = self.v_split_values[ii];
                while j <= v_last_ind {
                    let kj = bs.v_knot(j).unwrap_or(spval);
                    if spval > kj + prec {
                        j += 1;
                        continue;
                    }
                    if spval < kj - prec {
                        break;
                    }
                    self.v_split_values[ii] = kj;
                    j += 1;
                }
                if j >= v_last_ind {
                    break;
                }
            }
        }

        let mut grid = Vec::with_capacity(self.nb_resulting_row);
        for irow in 0..self.nb_resulting_row {
            let u1 = self.u_split_values[irow];
            let u2 = self.u_split_values[irow + 1];
            let mut row = Vec::with_capacity(self.nb_resulting_col);
            for icol in 0..self.nb_resulting_col {
                let v1 = self.v_split_values[icol];
                let v2 = self.v_split_values[icol + 1];
                let patch = match surf_arc.as_ref() {
                    Surface::BSpline(bs) => {
                        let mut c = bs.clone();
                        if c.segment(u1, u2, v1, v2, prec, prec).is_ok() {
                            self.status |= encode_status(Status::Done3);
                            Arc::new(Surface::BSpline(c))
                        } else {
                            RectangularTrimmedSurface::new(
                                surf_arc.clone(),
                                u1,
                                u2,
                                v1,
                                v2,
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or_else(|_| surf_arc.clone())
                        }
                    }
                    Surface::Bezier(bz) => {
                        let mut c = bz.clone();
                        if c.segment(u1, u2, v1, v2).is_ok() {
                            self.status |= encode_status(Status::Done3);
                            Arc::new(Surface::Bezier(c))
                        } else {
                            RectangularTrimmedSurface::new(
                                surf_arc.clone(),
                                u1,
                                u2,
                                v1,
                                v2,
                                true,
                                true,
                            )
                            .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                            .unwrap_or_else(|_| surf_arc.clone())
                        }
                    }
                    _ => RectangularTrimmedSurface::new(
                        surf_arc.clone(),
                        u1,
                        u2,
                        v1,
                        v2,
                        true,
                        true,
                    )
                    .map(|r| Arc::new(Surface::RectangularTrimmed(r)))
                    .unwrap_or_else(|_| surf_arc.clone()),
                };
                row.push(patch);
            }
            grid.push(row);
        }

        let _ = self
            .res_surfaces
            .init_joints(grid, &self.u_split_values, &self.v_split_values);
    }
}

fn insert_split_values(target: &mut Vec<f64>, values: &[f64]) {
    let prec = precision::p_confusion();
    let mut first = target[0];
    let mut i = 0_usize;
    let len = values.len();
    let mut k = 1_usize;
    while k < target.len() {
        let last = target[k];
        while i < len {
            let v = values[i];
            if (first + prec) >= v {
                i += 1;
                continue;
            }
            if (last - prec) <= v {
                break;
            }
            target.insert(k, v);
            k += 1;
            i += 1;
        }
        first = last;
        k += 1;
    }
}

/// Port of `ShapeUpgrade_SplitSurfaceAngle`.
#[derive(Clone, Debug)]
pub struct SplitSurfaceAngle(pub SplitSurface);

impl SplitSurfaceAngle {
    pub fn new(max_angle: f64) -> Self {
        Self(SplitSurface::new_angle(max_angle))
    }
    pub fn set_max_angle(&mut self, max_angle: f64) {
        self.0.kind = SplitSurfaceKind::Angle { max_angle };
    }
    pub fn max_angle(&self) -> f64 {
        match self.0.kind {
            SplitSurfaceKind::Angle { max_angle } => max_angle,
            _ => 0.0,
        }
    }
}

/// Port of `ShapeUpgrade_SplitSurfaceArea`.
#[derive(Clone, Debug)]
pub struct SplitSurfaceArea(pub SplitSurface);

impl Default for SplitSurfaceArea {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurfaceArea {
    pub fn new() -> Self {
        Self(SplitSurface::new_area())
    }
    pub fn set_nb_parts(&mut self, nb_parts: i32) {
        if let SplitSurfaceKind::Area { nb_parts: n, .. } = &mut self.0.kind {
            *n = nb_parts;
        }
    }
    pub fn nb_parts(&self) -> i32 {
        match self.0.kind {
            SplitSurfaceKind::Area { nb_parts, .. } => nb_parts,
            _ => 0,
        }
    }
    pub fn set_splitting_into_squares(&mut self, v: bool) {
        if let SplitSurfaceKind::Area {
            splitting_into_squares,
            ..
        } = &mut self.0.kind
        {
            *splitting_into_squares = v;
        }
    }
    pub fn set_numbers_uv_splits(&mut self, u: i32, v: i32) {
        if let SplitSurfaceKind::Area {
            u_nb_split,
            v_nb_split,
            ..
        } = &mut self.0.kind
        {
            *u_nb_split = u;
            *v_nb_split = v;
        }
    }
}

/// Port of `ShapeUpgrade_SplitSurfaceContinuity`.
#[derive(Clone, Debug)]
pub struct SplitSurfaceContinuity(pub SplitSurface);

impl Default for SplitSurfaceContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurfaceContinuity {
    pub fn new() -> Self {
        Self(SplitSurface::new_continuity())
    }
    pub fn set_criterion(&mut self, c: GeomAbsShape) {
        self.0.set_criterion(c);
    }
    pub fn set_tolerance(&mut self, tol: f64) {
        self.0.set_tolerance(tol);
    }
}
