//! NCollection_CellFilter (TKernel/NCollection/NCollection_CellFilter.hxx) and BRepBuilderAPI_VertexInspector
//! (TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_VertexInspector.hxx, Inspect in BRepBuilderAPI_Sewing.cxx).
//!
//! Space is cut into cells of a given size; a target is added to the cell of its point (or to every cell of a box).
//! Inspect walks the cells of a box, the last dimension outermost, and each cell's targets latest-added first (OCCT
//! prepends to a singly linked list). The cells live in a hash map that is only looked up, so its order never shows.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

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

/// The most dimensions a filter can have. OCCT uses 2 and 3.
const MAX_DIMENSION: usize = 4;

/// The index of a cell; the dimensions that the filter does not have stay 0.
type Cell = [i32; MAX_DIMENSION];

/// Mixes the few integers of a [`Cell`]. The keys come from the geometry, so the protection of std's default hasher
/// against chosen keys is not needed, and nothing depends on the order of the table.
#[derive(Default)]
struct CellHasher(u64);

impl Hasher for CellHasher {
    fn write(&mut self, bytes: &[u8]) {
        for part in bytes.chunks(8) {
            let mut word = [0; 8];
            word[..part.len()].copy_from_slice(part);
            self.0 = (self.0.rotate_left(5) ^ u64::from_ne_bytes(word)).wrapping_mul(0x517c_c1b7_2722_0a95);
        }
    }
    fn finish(&self) -> u64 {
        // The table picks a slot by the low bits, the product mixes the high ones best.
        self.0 ^ (self.0 >> 32)
    }
}

/// NCollection_CellFilter<Inspector>
pub struct CellFilter<I: Inspector> {
    cell_size: Vec<f64>,
    /// Each cell's targets in insertion order (OCCT's list is the reverse).
    cells: HashMap<Cell, Vec<I::Target>, BuildHasherDefault<CellHasher>>,
}

impl<I: Inspector> CellFilter<I> {
    /// NCollection_CellFilter(theCellSize): the same size in every dimension.
    pub fn new(cell_size: f64) -> Self {
        CellFilter { cell_size: vec![cell_size; I::DIMENSION], cells: HashMap::default() }
    }
    /// NCollection_CellFilter(theDim, theCellSize)
    pub fn with_dim(dim: usize, cell_size: f64) -> Self {
        assert!((1..=MAX_DIMENSION).contains(&dim), "a cell filter has 1 to {MAX_DIMENSION} dimensions");
        CellFilter { cell_size: vec![cell_size; dim], cells: HashMap::default() }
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
        assert!((1..=MAX_DIMENSION).contains(&sizes.len()), "a cell filter has 1 to {MAX_DIMENSION} dimensions");
        self.cell_size = sizes.to_vec();
        self.cells.clear();
    }

    /// Cell(thePnt, theCellSize): the coordinate over the cell size, truncated to int (wrapped by fmod beyond the
    /// int range).
    fn cell(&self, p: &I::Point) -> Cell {
        let mut cell = [0; MAX_DIMENSION];
        for (i, c) in cell.iter_mut().enumerate().take(self.cell_size.len()) {
            *c = {
                let v = I::coord(i, p) / self.cell_size[i];
                let w = if v > (i32::MAX - 1) as f64 {
                    v % (i32::MAX as f64)
                } else if v < (i32::MIN + 1) as f64 {
                    v % (i32::MIN as f64)
                } else {
                    v
                };
                w as i32
            };
        }
        cell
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
        self.iterate(self.cell_size.len() - 1, cmin, &cmin, &cmax, &mut |s: &mut Self, ix: &Cell| {
            s.cells.entry(*ix).or_default().push(target.clone());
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
        self.iterate(self.cell_size.len() - 1, cmin, &cmin, &cmax, &mut |s: &mut Self, ix: &Cell| s.remove_in(ix, target));
    }
    fn remove_in(&mut self, c: &Cell, target: &I::Target) {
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
        self.iterate(self.cell_size.len() - 1, cmin, &cmin, &cmax, &mut |s: &mut Self, ix: &Cell| s.inspect_cell(ix, ins));
    }
    fn inspect_cell(&mut self, c: &Cell, ins: &mut I) {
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
    fn iterate(&mut self, idim: usize, mut idx: Cell, cmin: &Cell, cmax: &Cell, f: &mut impl FnMut(&mut Self, &Cell)) {
        let (start, end) = (cmin[idim], cmax[idim]);
        let mut i = start;
        while i <= end {
            idx[idim] = i;
            if idim > 0 {
                self.iterate(idim - 1, idx, cmin, cmax, f);
            } else {
                f(self, &idx);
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
