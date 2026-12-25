//! occt-shapediff: compare two B-rep shapes (typically OCCT's result and the port's) and say precisely how they
//! differ.
//!
//! - Structure: sub-shape counts per type, the shape graph up to isomorphism (sub-shapes are paired by geometry,
//!   not by index: faces by surface kind and sampled extent, then edges and vertices, with the incidence of the
//!   already paired faces/edges breaking ties; wires, shells, solids and compounds by the paired faces they hold),
//!   children and their orientations, the orientable/closed/infinite/convex flags, sharing (distinct TShapes).
//! - Geometry of every matched pair: curve/surface kind and parameters in global coordinates, pcurves and their
//!   ranges, edge ranges and flags, tolerances, vertex points; each number in ulps and absolute.
//! - Global measures: volume, centre of mass and inertia, area, length (occt-gprop) and the bounding box
//!   (occt-bnd), exactly as OCCT computes them.
//! - Distances: a sampled two-way Hausdorff distance per matched face and per matched edge.
//! - A verdict: IDENTICAL (bit-identical), EQUIVALENT (within the tolerance), DIFFERENT (with the first and the
//!   largest differences).
//!
//! ```no_run
//! let a = occt_topo::brep_tools::read(&std::fs::read_to_string("occt.brep").unwrap()).unwrap().shape;
//! let b = occt_topo::brep_tools::read(&std::fs::read_to_string("port.brep").unwrap()).unwrap().shape;
//! let r = occt_shapediff::compare(&a, &b, &occt_shapediff::Options::default());
//! assert_eq!(r.verdict, occt_shapediff::Verdict::Identical, "{}", r.text());
//! ```
//!
//! [`brep_write::write`] writes a shape as OCCT's `BRepTools::Write` does, so a port result can be saved and
//! compared with the CLI (`shapediff a.brep b.brep [--json]`). OCCT rounds the topology's numbers (vertex points,
//! edge ranges, tolerances, locations) to 15 figures; [`brep_write::write_exact`] writes the same format with
//! every number to 17, so the shape reads back bit for bit: use it for a dump that must fail as the original
//! does. See docs/occt-shapediff.md.

pub mod brep_write;
pub mod compare;
pub mod fmt;
pub mod geo;
pub mod graph;
pub mod params;
pub mod report;

pub use compare::{compare, compare_named, measures, Options};
pub use report::{Category, Difference, Distance, Measures, NumStats, Report, TypeCount, Verdict};

use occt_topo::Shape;

/// Read a `.brep` text.
pub fn read_text(text: &str) -> Result<Shape, String> {
    occt_topo::brep_tools::read(text).map(|r| r.shape).map_err(|e| e.to_string())
}

/// Read a `.brep` file.
pub fn read_file(path: &std::path::Path) -> Result<Shape, String> {
    let t = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_text(&t).map_err(|e| format!("{}: {e}", path.display()))
}

/// Compare two `.brep` texts.
pub fn compare_texts(a: &str, b: &str, opts: &Options) -> Result<Report, String> {
    Ok(compare(&read_text(a)?, &read_text(b)?, opts))
}

/// Compare two `.brep` files.
pub fn compare_files(a: &std::path::Path, b: &std::path::Path, opts: &Options) -> Result<Report, String> {
    let (sa, sb) = (read_file(a)?, read_file(b)?);
    Ok(compare_named(&sa, &sb, &a.display().to_string(), &b.display().to_string(), opts))
}
