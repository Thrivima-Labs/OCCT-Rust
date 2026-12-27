// Copyright (c) 1993-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_Circle.hxx,
//  BRepMesh_CircleInspector.hxx, BRepMesh_CircleTool.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_Circle`, `BRepMesh_CircleInspector`, and `BRepMesh_CircleTool`.

use occt_gp::{gp, precision, XY};
use occt_sewing::cell_filter::{Action, CellFilter, Inspector};

/// `BRepMesh_Circle`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Circle {
    location: XY,
    radius: f64,
}

impl Circle {
    pub fn new(location: XY, radius: f64) -> Self {
        Circle { location, radius }
    }

    #[inline]
    pub fn location(&self) -> &XY {
        &self.location
    }

    #[inline]
    pub fn radius(&self) -> f64 {
        self.radius
    }

    #[inline]
    pub fn set_radius(&mut self, r: f64) {
        self.radius = r;
    }
}

/// `BRepMesh_CircleInspector`.
#[derive(Clone, Debug)]
pub struct CircleInspector {
    sq_tolerance: f64,
    res_indices: Vec<usize>,
    circles: Vec<Circle>,
    point: XY,
}

impl CircleInspector {
    pub fn new(tolerance: f64, reserved_size: usize) -> Self {
        CircleInspector {
            sq_tolerance: tolerance * tolerance,
            res_indices: Vec::new(),
            circles: Vec::with_capacity(reserved_size),
            point: XY::new(0.0, 0.0),
        }
    }

    /// Bind circle at 1-based `index` (matching OCCT's `VectorOfCircle` indexed by triangle id).
    pub fn bind(&mut self, index: usize, circle: Circle) {
        if index >= self.circles.len() {
            self.circles.resize(index + 1, Circle::new(XY::new(0.0, 0.0), -1.0));
        }
        self.circles[index] = circle;
    }

    pub fn circle_mut(&mut self, index: usize) -> Option<&mut Circle> {
        self.circles.get_mut(index)
    }

    pub fn set_point(&mut self, point: XY) {
        self.res_indices.clear();
        self.point = point;
    }

    pub fn shot_circles(&self) -> &[usize] {
        &self.res_indices
    }

    pub fn shot_circles_mut(&mut self) -> &mut Vec<usize> {
        &mut self.res_indices
    }
}

impl Inspector for CircleInspector {
    const DIMENSION: usize = 2;
    type Target = usize;
    type Point = XY;

    fn coord(i: usize, p: &Self::Point) -> f64 {
        if i == 0 { p.x() } else { p.y() }
    }

    fn inspect(&mut self, &target_index: &Self::Target) -> Action {
        let Some(circle) = self.circles.get(target_index) else {
            return Action::Purge;
        };
        let radius = circle.radius();
        if radius < 0.0 {
            return Action::Purge;
        }
        let loc = circle.location();
        let dx = self.point.x() - loc.x();
        let dy = self.point.y() - loc.y();
        // Faithful OCCT formula (BRepMesh_CircleInspector.hxx:112).
        if (dx * dx + dy * dy) - (radius * radius) <= self.sq_tolerance {
            self.res_indices.push(target_index);
        }
        Action::Keep
    }

    fn is_equal(a: &Self::Target, b: &Self::Target) -> bool {
        a == b
    }
}

/// `BRepMesh_CircleTool`.
pub struct CircleTool {
    cell_filter: CellFilter<CircleInspector>,
    selector: CircleInspector,
    face_min: XY,
    face_max: XY,
    cell_size: (f64, f64),
    /// Circles whose clamped bounding box spans many cells (e.g. super-triangle faces):
    /// kept in a single compact list rather than flooding every grid cell.
    huge_circles: Vec<usize>,
}

impl CircleTool {
    pub fn new(reserved_size: usize) -> Self {
        let tol = precision::p_confusion();
        CircleTool {
            cell_filter: CellFilter::new(10.0),
            selector: CircleInspector::new(tol, reserved_size.max(64)),
            face_min: XY::new(0.0, 0.0),
            face_max: XY::new(0.0, 0.0),
            cell_size: (10.0, 10.0),
            huge_circles: Vec::new(),
        }
    }

    pub fn set_min_max_size(&mut self, min_p: XY, max_p: XY) {
        self.face_min = min_p;
        self.face_max = max_p;
    }

    pub fn set_cell_size(&mut self, size_u: f64, size_v: f64) {
        self.cell_size = (size_u, size_v);
        self.cell_filter.reset_sizes(&[size_u, size_v]);
        self.huge_circles.clear();
    }

    /// `BRepMesh_CircleTool::MakeCircle`.
    pub fn make_circle(p1: &XY, p2: &XY, p3: &XY) -> Option<(XY, f64)> {
        let prec = precision::p_confusion();
        let sq_prec = prec * prec;

        let first_edge = p2.subtracted(*p1);
        let second_edge = p3.subtracted(*p1);
        let sq_mod2 = first_edge.square_modulus();
        let sq_mod3 = second_edge.square_modulus();
        if p3.subtracted(*p2).square_modulus() < sq_prec || sq_mod3 < sq_prec || sq_mod2 < sq_prec {
            return None;
        }

        let d = 2.0 * first_edge.crossed(second_edge);
        if d.abs() < gp::resolution() {
            return None;
        }

        let inv_d = 1.0 / d;
        let loc = XY::new(
            p1.x() + (sq_mod2 * second_edge.y() - sq_mod3 * first_edge.y()) * inv_d,
            p1.y() + (first_edge.x() * sq_mod3 - second_edge.x() * sq_mod2) * inv_d,
        );

        let r_sq = p1
            .subtracted(loc)
            .square_modulus()
            .max(p2.subtracted(loc).square_modulus())
            .max(p3.subtracted(loc).square_modulus());
        let radius = r_sq.sqrt() + 2.0 * f64::EPSILON;

        Some((loc, radius))
    }

    fn insert_circle_box(&mut self, index: usize, loc: XY, radius: f64) {
        let max_x = (loc.x() + radius).min(self.face_max.x());
        let min_x = (loc.x() - radius).max(self.face_min.x());
        let max_y = (loc.y() + radius).min(self.face_max.y());
        let min_y = (loc.y() - radius).max(self.face_min.y());
        let (cu, cv) = self.cell_size;
        let span_x = if cu > 0.0 { ((max_x - min_x) / cu).ceil().max(1.0) } else { 1.0 };
        let span_y = if cv > 0.0 { ((max_y - min_y) / cv).ceil().max(1.0) } else { 1.0 };
        if span_x * span_y > 64.0 {
            self.huge_circles.push(index);
        } else {
            let min_p = XY::new(min_x, min_y);
            let max_p = XY::new(max_x, max_y);
            self.cell_filter.add_box(index, &min_p, &max_p);
        }
    }

    fn bind_raw(&mut self, index: usize, loc: XY, radius: f64) {
        let circle = Circle::new(loc, radius);
        self.selector.bind(index, circle);
        self.insert_circle_box(index, loc, radius);
    }

    pub fn bind_triangle(&mut self, index: usize, p1: &XY, p2: &XY, p3: &XY) -> bool {
        let Some((loc, radius)) = Self::make_circle(p1, p2, p3) else {
            return false;
        };
        self.bind_raw(index, loc, radius);
        true
    }

    pub fn delete(&mut self, index: usize) {
        if let Some(c) = self.selector.circle_mut(index) {
            if c.radius() > 0.0 {
                c.set_radius(-1.0);
            }
        }
    }

    /// Re-bucket all live circumcircles into a finer `(cells_u, cells_v)` grid when node count
    /// outgrows the initial boundary-only cell estimate (keeps `select` O(1) on huge faces).
    pub fn regrid(&mut self, cells_u: i32, cells_v: i32) {
        let dx = self.face_max.x() - self.face_min.x();
        let dy = self.face_max.y() - self.face_min.y();
        if dx <= 0.0 || dy <= 0.0 || cells_u < 2 || cells_v < 2 {
            return;
        }
        let su = dx / cells_u as f64;
        let sv = dy / cells_v as f64;
        self.cell_size = (su, sv);
        self.cell_filter.reset_sizes(&[su, sv]);
        self.huge_circles.clear();
        let circles: Vec<(usize, XY, f64)> = self
            .selector
            .circles
            .iter()
            .enumerate()
            .filter_map(|(idx, c)| {
                let r = c.radius();
                (r > 0.0).then_some((idx, *c.location(), r))
            })
            .collect();
        for (idx, loc, r) in circles {
            self.insert_circle_box(idx, loc, r);
        }
    }

    pub fn select(&mut self, point: &XY) -> Vec<usize> {
        self.selector.set_point(*point);
        self.cell_filter.inspect(point, &mut self.selector);
        if !self.huge_circles.is_empty() {
            let sel = &mut self.selector;
            self.huge_circles.retain(|&idx| sel.inspect(&idx) == Action::Keep);
        }
        self.selector.shot_circles().to_vec()
    }
}
