//! The result of a comparison: verdict, counts, differences, measures, distances; as text and as JSON.

use serde_json::{json, Value};
use std::fmt::Write as _;

/// The verdict, from strictest to loosest.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Verdict {
    /// Same structure, every compared number bit-identical.
    Identical,
    /// Same structure, every difference within the tolerance.
    Equivalent,
    /// A structural difference or a number beyond the tolerance.
    Different,
}

impl Verdict {
    pub fn name(&self) -> &'static str {
        match self {
            Verdict::Identical => "IDENTICAL",
            Verdict::Equivalent => "EQUIVALENT",
            Verdict::Different => "DIFFERENT",
        }
    }
}

/// What a difference is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    /// Counts, unmatched sub-shapes, children, sharing.
    Structure,
    /// Orientation of a sub-shape in its parent, or of the root.
    Orientation,
    /// TShape flags (orientable, closed, infinite, convex), edge flags, natural restriction, regularities.
    Flags,
    /// Curve or surface kind, degrees, counts, multiplicities.
    Type,
    /// A real parameter of a 3D curve or a surface (global coordinates).
    Geometry,
    /// A pcurve parameter or a pcurve range.
    PCurve,
    /// An edge's parameter range.
    Range,
    /// A vertex, edge or face tolerance.
    Tolerance,
    /// A vertex point.
    Vertex,
    /// A sampled two-way Hausdorff distance between matched faces or edges.
    Hausdorff,
    /// Volume, area, length, centre, inertia or bounding box.
    Measure,
}

impl Category {
    pub fn name(&self) -> &'static str {
        match self {
            Category::Structure => "structure",
            Category::Orientation => "orientation",
            Category::Flags => "flags",
            Category::Type => "type",
            Category::Geometry => "geometry",
            Category::PCurve => "pcurve",
            Category::Range => "range",
            Category::Tolerance => "tolerance",
            Category::Vertex => "vertex",
            Category::Hausdorff => "hausdorff",
            Category::Measure => "measure",
        }
    }
}

/// One difference.
#[derive(Clone, Debug)]
pub struct Difference {
    pub category: Category,
    /// Where: "face 3 / face 5" (A's sub-shape, B's), TopExp::MapShapes numbering per type.
    pub location: String,
    /// What: "Geom_CylindricalSurface radius", "child edge 4 orientation", ...
    pub what: String,
    /// The two numbers, when the difference is numeric.
    pub a: Option<f64>,
    pub b: Option<f64>,
    /// |a - b| (infinite for a structural difference).
    pub abs: f64,
    /// Distance in ulps (u64::MAX when not numeric).
    pub ulps: u64,
    /// Beyond the tolerance (always true for a structural difference).
    pub beyond: bool,
}

impl Difference {
    pub fn line(&self) -> String {
        let mut s = format!("[{}] {}: {}", self.category.name(), self.location, self.what);
        if let (Some(a), Some(b)) = (self.a, self.b) {
            let _ = write!(s, ": {a:e} vs {b:e} (abs {:.3e}", self.abs);
            if self.ulps != u64::MAX {
                let _ = write!(s, ", {} ulps", self.ulps);
            }
            s.push(')');
        }
        if !self.beyond {
            s.push_str(" [within tolerance]");
        }
        s
    }
    fn json(&self) -> Value {
        json!({
            "category": self.category.name(),
            "location": self.location,
            "what": self.what,
            "a": self.a.map(num),
            "b": self.b.map(num),
            "abs": num(self.abs),
            "ulps": if self.ulps == u64::MAX { Value::Null } else { json!(self.ulps) },
            "beyond_tolerance": self.beyond,
        })
    }
}

/// A JSON number, or a string for non-finite values (the goldens' convention).
fn num(x: f64) -> Value {
    if x.is_finite() {
        json!(x)
    } else if x.is_nan() {
        json!("nan")
    } else if x > 0.0 {
        json!("inf")
    } else {
        json!("-inf")
    }
}

/// Sub-shape counts of one type.
#[derive(Clone, Debug, Default)]
pub struct TypeCount {
    pub kind: &'static str,
    /// Distinct sub-shapes (IsSame) in A and B.
    pub a: usize,
    pub b: usize,
    /// Distinct TShapes (sharing across locations counted once).
    pub tshapes_a: usize,
    pub tshapes_b: usize,
    /// Matched pairs.
    pub matched: usize,
}

/// Summary of the numbers compared bit for bit.
#[derive(Clone, Debug, Default)]
pub struct NumStats {
    pub compared: u64,
    pub identical: u64,
    pub max_ulps: u64,
    pub max_abs: f64,
}

/// The sampled two-way Hausdorff distance of a matched pair.
#[derive(Clone, Debug)]
pub struct Distance {
    pub a: String,
    pub b: String,
    pub distance: f64,
}

/// Global measures of one shape (occt-gprop, occt-bnd), as OCCT computes them.
#[derive(Clone, Debug, Default)]
pub struct Measures {
    /// BRepGProp::VolumeProperties(S, G): mass, centre of mass, matrix of inertia (row-major).
    pub volume: Option<(f64, [f64; 3], [f64; 9])>,
    /// BRepGProp::SurfaceProperties(S, G): area and centre.
    pub area: Option<(f64, [f64; 3])>,
    /// BRepGProp::LinearProperties(S, G): length.
    pub length: Option<f64>,
    /// BRepBndLib::Add(S, B, false): xmin, ymin, zmin, xmax, ymax, zmax (gap included), or None if void.
    pub bbox: Option<[f64; 6]>,
    pub errors: Vec<String>,
}

impl Measures {
    fn json(&self) -> Value {
        json!({
            "volume": self.volume.map(|v| v.0).map(num),
            "volume_centre": self.volume.map(|v| v.1.map(num).to_vec()),
            "inertia": self.volume.map(|v| v.2.map(num).to_vec()),
            "area": self.area.map(|v| v.0).map(num),
            "area_centre": self.area.map(|v| v.1.map(num).to_vec()),
            "length": self.length.map(num),
            "bbox": self.bbox.map(|b| b.map(num).to_vec()),
            "errors": self.errors,
        })
    }
}

/// Everything a comparison found.
#[derive(Clone, Debug)]
pub struct Report {
    pub verdict: Verdict,
    pub tolerance: f64,
    /// Names given to the two shapes (file names for the CLI).
    pub name_a: String,
    pub name_b: String,
    pub counts: Vec<TypeCount>,
    /// Sub-shapes of A with no partner in B, and of B with none in A ("face 3").
    pub unmatched_a: Vec<String>,
    pub unmatched_b: Vec<String>,
    /// Same structure: every sub-shape matched, children, orientations, flags and sharing equal.
    pub structure_equal: bool,
    /// Children lists equal as multisets but in another order (not a difference).
    pub order_differs: usize,
    /// Numbers compared one to one (parameters, ranges, tolerances, points, pcurves, measures).
    pub numbers: NumStats,
    pub face_distances: Vec<Distance>,
    pub edge_distances: Vec<Distance>,
    pub max_face_distance: f64,
    pub max_edge_distance: f64,
    pub measures_a: Measures,
    pub measures_b: Measures,
    /// Every difference, in a deterministic order (structure, then per matched pair in A's order, then measures).
    pub differences: Vec<Difference>,
    pub notes: Vec<String>,
    pub elapsed_ms: f64,
}

impl Report {
    pub fn is_identical(&self) -> bool {
        self.verdict == Verdict::Identical
    }
    /// At most `n` differences beyond the tolerance (or, if none, any), in report order.
    pub fn first(&self, n: usize) -> Vec<&Difference> {
        let beyond: Vec<&Difference> = self.differences.iter().filter(|d| d.beyond).take(n).collect();
        if !beyond.is_empty() {
            return beyond;
        }
        self.differences.iter().take(n).collect()
    }
    /// The `n` largest differences (structural ones first).
    pub fn largest(&self, n: usize) -> Vec<&Difference> {
        let mut v: Vec<&Difference> = self.differences.iter().collect();
        v.sort_by(|x, y| y.abs.partial_cmp(&x.abs).unwrap_or(std::cmp::Ordering::Equal));
        v.truncate(n);
        v
    }
    /// Differences of one category.
    pub fn of(&self, c: Category) -> Vec<&Difference> {
        self.differences.iter().filter(|d| d.category == c).collect()
    }

    /// A short human-readable summary.
    pub fn text(&self) -> String {
        let mut s = String::new();
        let _ = writeln!(s, "shapediff: {}  (tolerance {:e})", self.verdict.name(), self.tolerance);
        let _ = writeln!(s, "  A: {}\n  B: {}", self.name_a, self.name_b);
        let mut line = String::from("  structure:");
        for c in &self.counts {
            if c.a == 0 && c.b == 0 {
                continue;
            }
            let _ = write!(line, " {} {}", c.kind, c.a);
            if c.b != c.a || c.matched != c.a {
                let _ = write!(line, "/{} ({} matched)", c.b, c.matched);
            }
            line.push(';');
        }
        let _ = writeln!(s, "{line} {}", if self.structure_equal { "isomorphic" } else { "NOT isomorphic" });
        if self.order_differs > 0 {
            let _ = writeln!(s, "  note: {} children lists in a different order", self.order_differs);
        }
        if !self.unmatched_a.is_empty() {
            let _ = writeln!(s, "  only in A: {}", list(&self.unmatched_a));
        }
        if !self.unmatched_b.is_empty() {
            let _ = writeln!(s, "  only in B: {}", list(&self.unmatched_b));
        }
        let n = &self.numbers;
        let _ = writeln!(
            s,
            "  numbers: {} compared, {} bit-identical, max {} ulps, max abs {:.3e}",
            n.compared,
            n.identical,
            if n.max_ulps == u64::MAX { "inf".to_string() } else { n.max_ulps.to_string() },
            n.max_abs
        );
        let _ = writeln!(
            s,
            "  hausdorff: faces max {:.3e} ({} pairs), edges max {:.3e} ({} pairs)",
            self.max_face_distance,
            self.face_distances.len(),
            self.max_edge_distance,
            self.edge_distances.len()
        );
        let (ma, mb) = (&self.measures_a, &self.measures_b);
        if let (Some(a), Some(b)) = (ma.volume, mb.volume) {
            let _ = writeln!(s, "  volume: {:.17e} / {:.17e}", a.0, b.0);
        }
        if let (Some(a), Some(b)) = (ma.area, mb.area) {
            let _ = writeln!(s, "  area:   {:.17e} / {:.17e}", a.0, b.0);
        }
        for e in ma.errors.iter().chain(mb.errors.iter()) {
            let _ = writeln!(s, "  measure not computed: {e}");
        }
        for nt in &self.notes {
            let _ = writeln!(s, "  note: {nt}");
        }
        if !self.differences.is_empty() {
            let nb = self.differences.iter().filter(|d| d.beyond).count();
            let _ = writeln!(s, "  {} differences ({} beyond tolerance); first:", self.differences.len(), nb);
            for d in self.first(5) {
                let _ = writeln!(s, "    {}", d.line());
            }
            let _ = writeln!(s, "  largest:");
            for d in self.largest(5) {
                let _ = writeln!(s, "    {}", d.line());
            }
        }
        let _ = writeln!(s, "  time: {:.1} ms", self.elapsed_ms);
        s
    }

    /// The report as JSON (every difference up to `max_differences`; non-finite numbers as strings).
    pub fn json(&self, max_differences: usize) -> Value {
        json!({
            "verdict": self.verdict.name(),
            "tolerance": self.tolerance,
            "a": self.name_a,
            "b": self.name_b,
            "structure_equal": self.structure_equal,
            "order_differs": self.order_differs,
            "counts": self.counts.iter().map(|c| json!({
                "type": c.kind, "a": c.a, "b": c.b, "tshapes_a": c.tshapes_a, "tshapes_b": c.tshapes_b, "matched": c.matched
            })).collect::<Vec<_>>(),
            "unmatched_a": self.unmatched_a,
            "unmatched_b": self.unmatched_b,
            "numbers": {
                "compared": self.numbers.compared,
                "identical": self.numbers.identical,
                "max_ulps": if self.numbers.max_ulps == u64::MAX { Value::Null } else { json!(self.numbers.max_ulps) },
                "max_abs": num(self.numbers.max_abs),
            },
            "hausdorff": {
                "max_face": num(self.max_face_distance),
                "max_edge": num(self.max_edge_distance),
                "faces": self.face_distances.iter().filter(|d| d.distance != 0.0)
                    .map(|d| json!({"a": d.a, "b": d.b, "distance": num(d.distance)})).collect::<Vec<_>>(),
                "edges": self.edge_distances.iter().filter(|d| d.distance != 0.0)
                    .map(|d| json!({"a": d.a, "b": d.b, "distance": num(d.distance)})).collect::<Vec<_>>(),
                "pairs_compared": [self.face_distances.len(), self.edge_distances.len()],
            },
            "measures": { "a": self.measures_a.json(), "b": self.measures_b.json() },
            "n_differences": self.differences.len(),
            "n_beyond_tolerance": self.differences.iter().filter(|d| d.beyond).count(),
            "first": self.first(10).iter().map(|d| d.json()).collect::<Vec<_>>(),
            "largest": self.largest(10).iter().map(|d| d.json()).collect::<Vec<_>>(),
            "differences": self.differences.iter().take(max_differences).map(|d| d.json()).collect::<Vec<_>>(),
            "notes": self.notes,
            "elapsed_ms": self.elapsed_ms,
        })
    }
}

fn list(v: &[String]) -> String {
    if v.len() <= 12 {
        v.join(", ")
    } else {
        format!("{}, ... ({} in all)", v[..12].join(", "), v.len())
    }
}
