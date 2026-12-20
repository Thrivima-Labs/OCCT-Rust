//! NCollection_CellFilter (TKernel/NCollection/NCollection_CellFilter.hxx) and BRepBuilderAPI_VertexInspector
//! (TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_VertexInspector.hxx, Inspect in BRepBuilderAPI_Sewing.cxx).
//!
//! Space is cut into cells of a given size; a target is added to the cell of its point (or to every cell of a box).
//! Inspect walks the cells of a box, the last dimension outermost, and each cell's targets latest-added first (OCCT
//! prepends to a singly linked list). The cells live in a hash map that is only looked up, so its order never shows.

use std::collections::HashMap;

use occt_gp::XYZ;

/// NCollection_CellFilter_Action
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Keep,
    Purge,
}

/// The Inspector template argument of NCollection_CellFilter.
pub trait Inspector {
    const DIMENSION: usize;
    type Target: Clone;
    type Point;
    fn coord(i: usize, p: &Self::Point) -> f64;
    fn inspect(&mut self, target: &Self::Target) -> Action;
    fn is_equal(a: &Self::Target, b: &Self::Target) -> bool;
}

/// NCollection_CellFilter<Inspector>
pub struct CellFilter<I: Inspector> {
    cell_size: Vec<f64>,
    /// Each cell's targets in insertion order (OCCT's list is the reverse).
    cells: HashMap<Vec<i32>, Vec<I::Target>>,
}

impl<I: Inspector> CellFilter<I> {
    /// NCollection_CellFilter(theCellSize): the same size in every dimension.
    pub fn new(cell_size: f64) -> Self {
        CellFilter { cell_size: vec![cell_size; I::DIMENSION], cells: HashMap::new() }
    }
    /// NCollection_CellFilter(theDim, theCellSize)
    pub fn with_dim(dim: usize, cell_size: f64) -> Self {
        CellFilter { cell_size: vec![cell_size; dim], cells: HashMap::new() }
    }
    /// Reset(theCellSize)
    pub fn reset(&mut self, cell_size: f64) {
        for c in self.cell_size.iter_mut() {
            *c = cell_size;
        }
        self.cells.clear();
    }
    /// Reset(theCellSize array)
    pub fn reset_sizes(&mut self, sizes: &[f64]) {
        self.cell_size = sizes.to_vec();
        self.cells.clear();
    }

    /// Cell(thePnt, theCellSize): the coordinate over the cell size, truncated to int (wrapped by fmod beyond the
    /// int range).
    fn cell(&self, p: &I::Point) -> Vec<i32> {
        (0..self.cell_size.len())
            .map(|i| {
                let v = I::coord(i, p) / self.cell_size[i];
                let w = if v > (i32::MAX - 1) as f64 {
                    v % (i32::MAX as f64)
                } else if v < (i32::MIN + 1) as f64 {
                    v % (i32::MIN as f64)
                } else {
                    v
                };
                w as i32
            })
            .collect()
    }

    /// Add(theTarget, thePnt)
    pub fn add(&mut self, target: I::Target, p: &I::Point) {
        let c = self.cell(p);
        self.cells.entry(c).or_default().push(target);
    }
    /// Add(theTarget, thePntMin, thePntMax): to every cell of the box.
    pub fn add_box(&mut self, target: I::Target, pmin: &I::Point, pmax: &I::Point) {
        let cmin = self.cell(pmin);
        let cmax = self.cell(pmax);
        let mut idx = cmin.clone();
        self.iterate(cmin.len() - 1, &mut idx, &cmin, &cmax, &mut |s: &mut Self, ix: &[i32]| {
            s.cells.entry(ix.to_vec()).or_default().push(target.clone());
        });
    }
    /// Remove(theTarget, thePnt)
    pub fn remove(&mut self, target: &I::Target, p: &I::Point) {
        let c = self.cell(p);
        self.remove_in(&c, target);
    }
    /// Remove(theTarget, thePntMin, thePntMax)
    pub fn remove_box(&mut self, target: &I::Target, pmin: &I::Point, pmax: &I::Point) {
        let cmin = self.cell(pmin);
        let cmax = self.cell(pmax);
        let mut idx = cmin.clone();
        self.iterate(cmin.len() - 1, &mut idx, &cmin, &cmax, &mut |s: &mut Self, ix: &[i32]| s.remove_in(ix, target));
    }
    fn remove_in(&mut self, c: &[i32], target: &I::Target) {
        if let Some(v) = self.cells.get_mut(c) {
            v.retain(|t| !I::is_equal(t, target));
            if v.is_empty() {
                self.cells.remove(c);
            }
        }
    }

    /// Inspect(thePnt, theInspector): the targets of the point's cell.
    pub fn inspect(&mut self, p: &I::Point, ins: &mut I) {
        let c = self.cell(p);
        self.inspect_cell(&c, ins);
    }
    /// Inspect(thePntMin, thePntMax, theInspector): the targets of every cell of the box.
    pub fn inspect_box(&mut self, pmin: &I::Point, pmax: &I::Point, ins: &mut I) {
        let cmin = self.cell(pmin);
        let cmax = self.cell(pmax);
        let mut idx = cmin.clone();
        self.iterate(cmin.len() - 1, &mut idx, &cmin, &cmax, &mut |s: &mut Self, ix: &[i32]| s.inspect_cell(ix, ins));
    }
    fn inspect_cell(&mut self, c: &[i32], ins: &mut I) {
        let Some(v) = self.cells.get_mut(c) else { return };
        // Latest added first; a purged target leaves the list.
        let mut i = v.len();
        while i > 0 {
            i -= 1;
            if ins.inspect(&v[i]) == Action::Purge {
                v.remove(i);
            }
        }
        if v.is_empty() {
            self.cells.remove(c);
        }
    }

    /// iterateAdd / iterateRemove / iterateInspect: dimension `idim` outermost, recursing down to dimension 0.
    fn iterate(&mut self, idim: usize, idx: &mut Vec<i32>, cmin: &[i32], cmax: &[i32], f: &mut dyn FnMut(&mut Self, &[i32])) {
        let (start, end) = (cmin[idim], cmax[idim]);
        let mut i = start;
        while i <= end {
            idx[idim] = i;
            if idim > 0 {
                self.iterate(idim - 1, idx, cmin, cmax, f);
            } else {
                f(self, idx);
            }
            if i == i32::MAX {
                break;
            }
            i += 1;
        }
    }
}

/// BRepBuilderAPI_VertexInspector: collects the indices (1-based) of the points within the tolerance of the
/// current point, per coordinate (a box test, not a sphere).
#[derive(Clone, Debug, Default)]
pub struct VertexInspector {
    /// The squared tolerance.
    tol: f64,
    points: Vec<XYZ>,
    res_ind: Vec<i32>,
    current: XYZ,
}

impl VertexInspector {
    pub fn new(tol: f64) -> Self {
        VertexInspector { tol: tol * tol, points: Vec::new(), res_ind: Vec::new(), current: XYZ::new(0., 0., 0.) }
    }
    /// Add(thePnt)
    pub fn add(&mut self, p: XYZ) {
        self.points.push(p);
    }
    /// ClearResList
    pub fn clear_res_list(&mut self) {
        self.res_ind.clear();
    }
    /// SetCurrent
    pub fn set_current(&mut self, p: XYZ) {
        self.current = p;
    }
    /// ResInd
    pub fn res_ind(&self) -> &[i32] {
        &self.res_ind
    }
    /// Shift(thePnt, theTol): every coordinate moved by the tolerance.
    pub fn shift(p: &XYZ, tol: f64) -> XYZ {
        XYZ::new(p.x() + tol, p.y() + tol, p.z() + tol)
    }
}

impl Inspector for VertexInspector {
    const DIMENSION: usize = 3;
    type Target = i32;
    type Point = XYZ;
    fn coord(i: usize, p: &XYZ) -> f64 {
        match i {
            0 => p.x(),
            1 => p.y(),
            _ => p.z(),
        }
    }
    fn inspect(&mut self, target: &i32) -> Action {
        let p = self.points[(*target - 1) as usize];
        let dx = self.current.x() - p.x();
        let dy = self.current.y() - p.y();
        let dz = self.current.z() - p.z();
        if dx * dx <= self.tol && dy * dy <= self.tol && dz * dz <= self.tol {
            self.res_ind.push(*target);
        }
        Action::Keep
    }
    fn is_equal(a: &i32, b: &i32) -> bool {
        a == b
    }
}
