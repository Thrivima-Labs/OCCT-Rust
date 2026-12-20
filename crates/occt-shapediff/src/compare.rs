//! The comparison: graphs, matching by geometry, isomorphism checks, numbers, distances, measures, verdict.

use crate::geo::{self, dist, Density, EdgeGeo, FaceGeo, VertexGeo, P3};
use crate::graph::{orientation_name, type_name, type_slot, Graph, TYPES};
use crate::params::{abs_diff, ulps, Params};
use crate::report::{Category, Difference, Distance, Measures, NumStats, Report, TypeCount, Verdict};
use occt_topo::{Orientation, Shape, ShapeEnum};
use std::collections::{HashMap, HashSet};

/// How to compare.
#[derive(Clone, Debug)]
pub struct Options {
    /// Absolute tolerance for coordinates, lengths, parameters and distances; relative (to max(1, |a|, |b|))
    /// for the global measures. Default 1e-7.
    pub tolerance: f64,
    /// Sample intervals per edge (default 16).
    pub edge_samples: usize,
    /// Grid cells per face direction (default 8, i.e. up to 64 interior samples).
    pub face_samples: usize,
    /// Two sub-shapes are paired only if their signatures are within this fraction of the overall size
    /// (default 0.25).
    pub match_radius: f64,
    /// Compute volume, area, length, centre, inertia and bounding box (default true).
    pub measures: bool,
    /// Compute the sampled Hausdorff distances (default true).
    pub hausdorff: bool,
    /// Report a distance of exactly 0 without projecting when two sample sets are bit-identical (default true;
    /// turn off to time or test the projections).
    pub exact_shortcut: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { tolerance: 1e-7, edge_samples: 16, face_samples: 8, match_radius: 0.25, measures: true, hausdorff: true, exact_shortcut: true }
    }
}

/// A geometric signature: three points compared with the Chebyshev distance (`swap`: the first two may be
/// exchanged, for edges whose direction may differ).
#[derive(Clone, Copy)]
struct Sig {
    pts: [P3; 3],
    swap: bool,
    kind: u64,
}

fn cheb(a: P3, b: P3) -> f64 {
    (a[0] - b[0]).abs().max((a[1] - b[1]).abs()).max((a[2] - b[2]).abs())
}

impl Sig {
    fn cost(&self, o: &Sig) -> f64 {
        let d = cheb(self.pts[0], o.pts[0]).max(cheb(self.pts[1], o.pts[1])).max(cheb(self.pts[2], o.pts[2]));
        if self.swap {
            let s = cheb(self.pts[0], o.pts[1]).max(cheb(self.pts[1], o.pts[0])).max(cheb(self.pts[2], o.pts[2]));
            d.min(s)
        } else {
            d
        }
    }
}

fn kind_hash(s: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

fn bbox_sig(pts: impl Iterator<Item = P3>, kind: u64) -> Option<Sig> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut c = [0.0; 3];
    let mut n = 0usize;
    for p in pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
            c[k] += p[k];
        }
        n += 1;
    }
    if n == 0 {
        return None;
    }
    Some(Sig { pts: [lo, hi, c.map(|x| x / n as f64)], swap: false, kind })
}

/// One side of the comparison.
struct Side {
    g: Graph,
    v: Vec<Option<VertexGeo>>,
    e: Vec<Option<EdgeGeo>>,
    f: Vec<Option<FaceGeo>>,
    sig: Vec<Option<Sig>>,
}

impl Side {
    fn new(s: &Shape, d: Density) -> Side {
        let g = Graph::new(s);
        let n = g.nodes.len();
        let mut side = Side { v: (0..n).map(|_| None).collect(), e: (0..n).map(|_| None).collect(), f: (0..n).map(|_| None).collect(), sig: vec![None; n], g };
        for &i in side.g.of(ShapeEnum::Vertex) {
            let vg = geo::vertex_geo(&side.g.nodes[i].shape);
            side.sig[i] = Some(Sig { pts: [vg.point; 3], swap: false, kind: 0 });
            side.v[i] = Some(vg);
        }
        for &i in side.g.of(ShapeEnum::Edge) {
            let eg = geo::edge_geo(&side.g.nodes[i].shape, d);
            let kind = kind_hash(eg.params.as_ref().map_or(if eg.degenerated { "degenerated" } else { "none" }, |p| &p.kind));
            if let (Some(a), Some(b)) = (eg.samples.first(), eg.samples.last()) {
                let m = eg.samples[eg.samples.len() / 2].1;
                side.sig[i] = Some(Sig { pts: [a.1, b.1, m], swap: true, kind });
            }
            side.e[i] = Some(eg);
        }
        let faces: Vec<usize> = side.g.of(ShapeEnum::Face).to_vec();
        for i in faces {
            let fg = {
                let g = &side.g;
                geo::face_geo(&g.nodes[i].shape, d, &|s: &Shape| g.find(s))
            };
            let kind = kind_hash(fg.params.as_ref().map_or("none", |p| &p.kind));
            let pts = fg.interior.iter().copied().chain(
                fg.edges.iter().flat_map(|&e| side.e[e].as_ref().map(|x| x.samples.iter().map(|s| s.1)).into_iter().flatten()),
            );
            side.sig[i] = bbox_sig(pts, kind);
            side.f[i] = Some(fg);
        }
        side
    }

    fn face_samples(&self, i: usize) -> Vec<P3> {
        let f = self.f[i].as_ref().unwrap();
        let mut v = f.interior.clone();
        for &e in &f.edges {
            if let Some(eg) = &self.e[e] {
                v.extend(eg.samples.iter().map(|s| s.1));
            }
        }
        v
    }
}

/// Accumulates numbers and differences.
struct Acc {
    tol: f64,
    stats: NumStats,
    diffs: Vec<Difference>,
}

impl Acc {
    fn structural(&mut self, cat: Category, loc: String, what: String) {
        self.diffs.push(Difference { category: cat, location: loc, what, a: None, b: None, abs: f64::INFINITY, ulps: u64::MAX, beyond: true });
    }
    /// A number whose tolerance is `tol * s` (s = infinity: never beyond).
    fn num_scaled(&mut self, cat: Category, loc: &dyn Fn() -> String, what: &dyn Fn() -> String, a: f64, b: f64, s: f64) {
        self.stats.compared += 1;
        let u = ulps(a, b);
        if u == 0 {
            self.stats.identical += 1;
            return;
        }
        let d = abs_diff(a, b);
        self.stats.max_ulps = self.stats.max_ulps.max(u);
        self.stats.max_abs = self.stats.max_abs.max(d);
        let beyond = s.is_finite() && (d.is_nan() || d > self.tol * s);
        self.diffs.push(Difference { category: cat, location: loc(), what: what(), a: Some(a), b: Some(b), abs: d, ulps: u, beyond });
    }
    fn num(&mut self, cat: Category, loc: &dyn Fn() -> String, what: &dyn Fn() -> String, a: f64, b: f64) {
        self.num_scaled(cat, loc, what, a, b, 1.0)
    }
    fn params(&mut self, cat: Category, loc: &dyn Fn() -> String, prefix: &str, a: &Params, b: &Params) {
        if a.kind != b.kind {
            self.structural(Category::Type, loc(), format!("{prefix}kind {} vs {}", a.kind, b.kind));
            return;
        }
        if a.ints.len() != b.ints.len() || a.reals.len() != b.reals.len() {
            self.structural(Category::Type, loc(), format!("{prefix}{}: different number of parameters", a.kind));
            return;
        }
        for (x, y) in a.ints.iter().zip(&b.ints) {
            if x.1 != y.1 {
                self.structural(Category::Type, loc(), format!("{prefix}{} {}: {} vs {}", a.kind, x.0, x.1, y.1));
                return;
            }
        }
        for (x, y) in a.reals.iter().zip(&b.reals) {
            self.num(cat, loc, &|| format!("{prefix}{} {}", a.kind, x.0), x.1, y.1);
        }
    }
}

/// Greedy assignment of the cheapest pairs: `pairs` are (cost, a, b).
fn greedy(mut pairs: Vec<(f64, usize, usize)>, ma: &mut [Option<usize>], mb: &mut [Option<usize>]) {
    pairs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    for (_, a, b) in pairs {
        if ma[a].is_none() && mb[b].is_none() {
            ma[a] = Some(b);
            mb[b] = Some(a);
        }
    }
}

/// Compare two shapes. `a` is usually OCCT's result and `b` the port's.
pub fn compare(a: &Shape, b: &Shape, opts: &Options) -> Report {
    compare_named(a, b, "A", "B", opts)
}

/// [`compare`] with names for the report.
pub fn compare_named(a: &Shape, b: &Shape, name_a: &str, name_b: &str, opts: &Options) -> Report {
    let t0 = std::time::Instant::now();
    let d = Density { edge: opts.edge_samples, face: opts.face_samples };
    let sa = Side::new(a, d);
    let sb = Side::new(b, d);
    let (na, nb) = (sa.g.nodes.len(), sb.g.nodes.len());
    let mut ma: Vec<Option<usize>> = vec![None; na];
    let mut mb: Vec<Option<usize>> = vec![None; nb];

    // Overall size, for the matching radius and the incidence penalty.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for s in sa.sig.iter().chain(sb.sig.iter()).flatten() {
        for p in &s.pts {
            for k in 0..3 {
                if p[k].is_finite() {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
    }
    let mut scale = if lo[0].is_finite() { dist(lo, hi) } else { 0.0 };
    if scale.is_nan() || scale <= 0.0 || !scale.is_finite() {
        scale = 1.0;
    }
    let radius = opts.match_radius * scale;
    let penalty = 1e-3 * scale;

    // Faces, then edges and vertices (with the incidence of the already matched parents as a penalty).
    for (t, up) in [(ShapeEnum::Face, None), (ShapeEnum::Edge, Some(ShapeEnum::Face)), (ShapeEnum::Vertex, Some(ShapeEnum::Edge))] {
        let la = sa.g.of(t);
        let lb = sb.g.of(t);
        let anc = |s: &Side, i: usize| -> Vec<usize> {
            let mut v = Vec::new();
            if let Some(u) = up {
                s.g.ancestors(i, u, &mut v);
            }
            v
        };
        let anc_b: Vec<Vec<usize>> = lb.iter().map(|&j| anc(&sb, j)).collect();
        let mut pairs = Vec::new();
        for &i in la {
            let Some(si) = sa.sig[i] else { continue };
            let ai: Vec<Option<usize>> = anc(&sa, i).iter().map(|&x| ma[x]).collect();
            for (jj, &j) in lb.iter().enumerate() {
                let Some(sj) = sb.sig[j] else { continue };
                if cheb(si.pts[2], sj.pts[2]) > radius {
                    continue;
                }
                let mut c = si.cost(&sj);
                if c > radius {
                    continue;
                }
                if si.kind != sj.kind {
                    c += scale;
                }
                if up.is_some() {
                    let bj = &anc_b[jj];
                    let hit = ai.iter().filter(|x| x.is_some_and(|x| bj.contains(&x))).count();
                    let mism = (ai.len() - hit) + (bj.len() - hit);
                    c += mism as f64 * penalty;
                }
                pairs.push((c, i, j));
            }
        }
        greedy(pairs, &mut ma, &mut mb);
    }

    // Containers: by the overlap of the leaves (faces, else edges, else vertices) under them.
    for t in [ShapeEnum::Wire, ShapeEnum::Shell, ShapeEnum::Solid, ShapeEnum::CompSolid, ShapeEnum::Compound] {
        let leaves = |s: &Side, i: usize| -> Vec<usize> {
            for lt in [ShapeEnum::Face, ShapeEnum::Edge, ShapeEnum::Vertex] {
                let mut v = Vec::new();
                s.g.descendants(i, lt, &mut v);
                if !v.is_empty() {
                    return v;
                }
            }
            Vec::new()
        };
        let lb = sb.g.of(t);
        let mut inv: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut size_b: HashMap<usize, usize> = HashMap::new();
        for &j in lb {
            let l = leaves(&sb, j);
            size_b.insert(j, l.len());
            for x in l {
                inv.entry(x).or_default().push(j);
            }
        }
        let mut pairs = Vec::new();
        for &i in sa.g.of(t) {
            let l = leaves(&sa, i);
            let mut hits: HashMap<usize, usize> = HashMap::new();
            for x in &l {
                if let Some(y) = ma[*x] {
                    if let Some(v) = inv.get(&y) {
                        for &j in v {
                            *hits.entry(j).or_default() += 1;
                        }
                    }
                }
            }
            for (j, h) in hits {
                let jac = h as f64 / (l.len() + size_b[&j] - h) as f64;
                pairs.push((1.0 - jac, i, j));
            }
            if l.is_empty() {
                // Empty containers pair with empty containers.
                for &j in lb {
                    if size_b[&j] == 0 {
                        pairs.push((1.0, i, j));
                    }
                }
            }
        }
        greedy(pairs, &mut ma, &mut mb);
    }
    // Containers left over (no leaf in common, or none at all): paired top-down, the roots first, then the
    // unmatched children of a matched pair by type, in order.
    let is_container = |k: ShapeEnum| {
        matches!(k, ShapeEnum::Wire | ShapeEnum::Shell | ShapeEnum::Solid | ShapeEnum::CompSolid | ShapeEnum::Compound)
    };
    if let (Some(ra), Some(rb)) = (sa.g.root, sb.g.root) {
        if ma[ra].is_none() && mb[rb].is_none() && sa.g.nodes[ra].kind == sb.g.nodes[rb].kind {
            ma[ra] = Some(rb);
            mb[rb] = Some(ra);
        }
    }
    {
        let mut stack: Vec<usize> = sa.g.root.into_iter().collect();
        let mut seen = HashSet::new();
        while let Some(i) = stack.pop() {
            if !seen.insert(i) {
                continue;
            }
            let Some(j) = ma[i] else { continue };
            for &(x, _) in &sa.g.nodes[i].children {
                let kx = sa.g.nodes[x].kind;
                if is_container(kx) && ma[x].is_none() {
                    let free = sb.g.nodes[j].children.iter().map(|c| c.0).find(|&y| mb[y].is_none() && sb.g.nodes[y].kind == kx);
                    if let Some(y) = free {
                        ma[x] = Some(y);
                        mb[y] = Some(x);
                    }
                }
                if is_container(kx) {
                    stack.push(x);
                }
            }
        }
    }

    let mut acc = Acc { tol: opts.tolerance, stats: NumStats::default(), diffs: Vec::new() };
    let mut notes = Vec::new();
    let pair_loc = |i: usize, j: usize| format!("{} / {}", sa.g.label(i), sb.g.label(j));

    // Counts and sharing.
    let mut counts = Vec::new();
    for (k, &t) in TYPES.iter().enumerate() {
        let c = TypeCount {
            kind: type_name(t),
            a: sa.g.by_type[k].len(),
            b: sb.g.by_type[k].len(),
            tshapes_a: sa.g.tshapes[k],
            tshapes_b: sb.g.tshapes[k],
            matched: sa.g.by_type[k].iter().filter(|&&i| ma[i].is_some()).count(),
        };
        if c.a != c.b {
            acc.structural(Category::Structure, type_name(t).into(), format!("{} {}s vs {}", c.a, type_name(t), c.b));
        }
        if c.tshapes_a != c.tshapes_b {
            acc.structural(
                Category::Structure,
                type_name(t).into(),
                format!("{} distinct {} TShapes vs {} (sharing differs)", c.tshapes_a, type_name(t), c.tshapes_b),
            );
        }
        counts.push(c);
    }

    // Unmatched sub-shapes.
    let unmatched = |s: &Side, m: &[Option<usize>], other: &Side, om: &[Option<usize>]| -> Vec<(usize, String)> {
        let mut v = Vec::new();
        for t in TYPES {
            for &i in s.g.of(t) {
                if m[i].is_none() {
                    let mut label = s.g.label(i);
                    // A twin of a matched sub-shape: the sharing differs.
                    if let Some(si) = s.sig[i] {
                        for &j in other.g.of(t) {
                            if let (Some(sj), Some(k)) = (other.sig[j], om[j]) {
                                if si.cost(&sj) == 0.0 && k != i {
                                    label = format!("{label} (coincides with {}'s {})", "the other shape", other.g.label(j));
                                    break;
                                }
                            }
                        }
                    }
                    v.push((i, label));
                }
            }
        }
        v
    };
    let ua = unmatched(&sa, &ma, &sb, &mb);
    let ub = unmatched(&sb, &mb, &sa, &ma);
    for (_, l) in &ua {
        acc.structural(Category::Structure, l.clone(), "only in A".into());
    }
    for (_, l) in &ub {
        acc.structural(Category::Structure, l.clone(), "only in B".into());
    }

    // Root.
    match (sa.g.root, sb.g.root) {
        (Some(ra), Some(rb)) => {
            let (x, y) = (&sa.g.nodes[ra], &sb.g.nodes[rb]);
            if x.kind != y.kind {
                acc.structural(Category::Structure, "root".into(), format!("{} vs {}", type_name(x.kind), type_name(y.kind)));
            } else if ma[ra] != Some(rb) {
                acc.structural(Category::Structure, "root".into(), "the roots do not correspond".into());
            }
            if x.shape.orientation() != y.shape.orientation() {
                acc.structural(
                    Category::Orientation,
                    "root".into(),
                    format!("{} vs {}", orientation_name(x.shape.orientation()), orientation_name(y.shape.orientation())),
                );
            }
        }
        (None, None) => {}
        _ => acc.structural(Category::Structure, "root".into(), "one shape is null".into()),
    }

    // Children, orientations and flags of every matched pair.
    let mut order_differs = 0;
    let mut minor_flags = 0;
    for t in TYPES {
        for &i in sa.g.of(t) {
            let Some(j) = ma[i] else { continue };
            let (x, y) = (&sa.g.nodes[i], &sb.g.nodes[j]);
            if x.kind != y.kind {
                acc.structural(Category::Structure, pair_loc(i, j), "different types".into());
                continue;
            }
            let ka: Vec<(Option<usize>, Orientation)> = x.children.iter().map(|&(c, o)| (ma[c], o)).collect();
            let kb: Vec<(Option<usize>, Orientation)> = y.children.iter().map(|&(c, o)| (Some(c), o)).collect();
            if ka != kb {
                let mut ms: HashMap<(Option<usize>, u8), i64> = HashMap::new();
                for k in &ka {
                    *ms.entry((k.0, k.1 as u8)).or_default() += 1;
                }
                for k in &kb {
                    *ms.entry((k.0, k.1 as u8)).or_default() -= 1;
                }
                if ms.values().all(|&v| v == 0) {
                    order_differs += 1;
                } else {
                    // Report per child: orientation changes, then extra / missing occurrences.
                    let mut seen = HashSet::new();
                    for &(cb, ob) in &kb {
                        let cb = cb.unwrap();
                        if !seen.insert(cb) {
                            continue;
                        }
                        let in_a: Vec<Orientation> = ka.iter().filter(|k| k.0 == Some(cb)).map(|k| k.1).collect();
                        let in_b: Vec<Orientation> = kb.iter().filter(|k| k.0 == Some(cb)).map(|k| k.1).collect();
                        let ca = sb.g.nodes[cb].kind;
                        let _ = ca;
                        let child = match mb[cb] {
                            Some(c) => format!("{} / {}", sa.g.label(c), sb.g.label(cb)),
                            None => format!("{} of B", sb.g.label(cb)),
                        };
                        if in_a.is_empty() {
                            acc.structural(Category::Structure, pair_loc(i, j), format!("child {child} only in B"));
                        } else if in_a.len() == in_b.len() {
                            let mut sa_ = in_a.clone();
                            let mut sb_ = in_b.clone();
                            sa_.sort_by_key(|o| *o as u8);
                            sb_.sort_by_key(|o| *o as u8);
                            if sa_ != sb_ {
                                acc.structural(
                                    Category::Orientation,
                                    pair_loc(i, j),
                                    format!(
                                        "child {child}: {} vs {}",
                                        in_a.iter().map(|o| orientation_name(*o)).collect::<Vec<_>>().join("+"),
                                        in_b.iter().map(|o| orientation_name(*o)).collect::<Vec<_>>().join("+")
                                    ),
                                );
                            }
                        } else {
                            acc.structural(
                                Category::Structure,
                                pair_loc(i, j),
                                format!("child {child} appears {} times vs {}", in_a.len(), in_b.len()),
                            );
                        }
                        let _ = ob;
                    }
                    for &(ca, _) in &ka {
                        match ca {
                            None => {}
                            Some(cb) if !kb.iter().any(|k| k.0 == Some(cb)) => {
                                acc.structural(
                                    Category::Structure,
                                    pair_loc(i, j),
                                    format!("child {} / {} only in A", sa.g.label(mb[cb].unwrap_or(0)), sb.g.label(cb)),
                                );
                            }
                            _ => {}
                        }
                    }
                    let missing = ka.iter().filter(|k| k.0.is_none()).count();
                    if missing > 0 {
                        acc.structural(Category::Structure, pair_loc(i, j), format!("{missing} children of A have no match"));
                    }
                }
            }
            let (fa, fb) = (&x.shape, &y.shape);
            for (name, p, q) in [
                ("orientable", fa.orientable(), fb.orientable()),
                ("closed", fa.closed(), fb.closed()),
                ("infinite", fa.infinite(), fb.infinite()),
                ("convex", fa.convex(), fb.convex()),
            ] {
                if p != q {
                    acc.structural(Category::Flags, pair_loc(i, j), format!("{name} flag {p} vs {q}"));
                }
            }
            if fa.free() != fb.free() || fa.modified() != fb.modified() || fa.checked() != fb.checked() {
                minor_flags += 1;
            }
        }
    }
    if minor_flags > 0 {
        notes.push(format!("{minor_flags} matched pairs differ in the Free/Modified/Checked flags (not compared)"));
    }

    // Geometry of matched vertices, edges and faces.
    let mut c0_only = 0;
    for &i in sa.g.of(ShapeEnum::Vertex) {
        let Some(j) = ma[i] else { continue };
        let (x, y) = (sa.v[i].as_ref().unwrap(), sb.v[j].as_ref().unwrap());
        let loc = || pair_loc(i, j);
        for (k, c) in ["x", "y", "z"].iter().enumerate() {
            acc.num(Category::Vertex, &loc, &|| format!("point {c}"), x.point[k], y.point[k]);
        }
        acc.num(Category::Tolerance, &loc, &|| "tolerance".into(), x.tol, y.tol);
    }
    let mut edge_distances = Vec::new();
    let mut max_edge = 0f64;
    for &i in sa.g.of(ShapeEnum::Edge) {
        let Some(j) = ma[i] else { continue };
        let (x, y) = (sa.e[i].as_ref().unwrap(), sb.e[j].as_ref().unwrap());
        let loc = || pair_loc(i, j);
        for (name, p, q) in [
            ("same_parameter", x.same_parameter, y.same_parameter),
            ("same_range", x.same_range, y.same_range),
            ("degenerated", x.degenerated, y.degenerated),
        ] {
            if p != q {
                acc.structural(Category::Flags, loc(), format!("{name} {p} vs {q}"));
            }
        }
        if x.regularities != y.regularities {
            // A C0 regularity says no more than its absence (BRep_Tool::Continuity answers C0 for both), and
            // BRepBuilderAPI_Copy drops them: such pairs are noted, not counted.
            let above_c0 = |r: &[i32]| r.iter().copied().filter(|&c| c > 0).collect::<Vec<_>>();
            if above_c0(&x.regularities) != above_c0(&y.regularities) {
                acc.structural(Category::Flags, loc(), format!("regularities {:?} vs {:?}", x.regularities, y.regularities));
            } else {
                c0_only += 1;
            }
        }
        match (&x.params, &y.params) {
            (Some(p), Some(q)) => acc.params(Category::Geometry, &loc, "3D curve ", p, q),
            (None, None) => {}
            (p, _) => acc.structural(
                Category::Type,
                loc(),
                format!("3D curve {} vs {}", if p.is_some() { "present" } else { "absent" }, if p.is_some() { "absent" } else { "present" }),
            ),
        }
        acc.num(Category::Range, &loc, &|| "first".into(), x.range.0, y.range.0);
        acc.num(Category::Range, &loc, &|| "last".into(), x.range.1, y.range.1);
        acc.num(Category::Tolerance, &loc, &|| "tolerance".into(), x.tol, y.tol);
        if opts.hausdorff {
            let h = edge_hausdorff(x, y, opts.exact_shortcut);
            max_edge = max_edge.max(h);
            edge_distances.push(Distance { a: sa.g.label(i), b: sb.g.label(j), distance: h });
            if h != 0.0 {
                acc.diffs.push(Difference {
                    category: Category::Hausdorff,
                    location: loc(),
                    what: "edge distance".into(),
                    a: None,
                    b: None,
                    abs: h,
                    ulps: u64::MAX,
                    beyond: h.is_nan() || h > opts.tolerance,
                });
            }
        }
    }
    let mut face_distances = Vec::new();
    let mut max_face = 0f64;
    for &i in sa.g.of(ShapeEnum::Face) {
        let Some(j) = ma[i] else { continue };
        let (x, y) = (sa.f[i].as_ref().unwrap(), sb.f[j].as_ref().unwrap());
        let loc = || pair_loc(i, j);
        if x.natural != y.natural {
            acc.structural(Category::Flags, loc(), format!("natural restriction {} vs {}", x.natural, y.natural));
        }
        match (&x.params, &y.params) {
            (Some(p), Some(q)) => acc.params(Category::Geometry, &loc, "surface ", p, q),
            (None, None) => {}
            _ => acc.structural(Category::Type, loc(), "surface present on one side only".into()),
        }
        acc.num(Category::Tolerance, &loc, &|| "tolerance".into(), x.tol, y.tol);
        // Pcurves of matched edges, occurrence by occurrence (edge and orientation).
        let mut used = vec![false; y.pcurves.len()];
        for pa in &x.pcurves {
            let Some(eb) = ma[pa.edge] else { continue };
            let k = y.pcurves.iter().enumerate().position(|(k, pb)| !used[k] && pb.edge == eb && pb.orientation == pa.orientation);
            let Some(k) = k else { continue };
            used[k] = true;
            let pb = &y.pcurves[k];
            let ploc = || format!("{} on {}", pair_loc(pa.edge, eb), pair_loc(i, j));
            match (&pa.params, &pb.params) {
                (Some(p), Some(q)) => acc.params(Category::PCurve, &ploc, "pcurve ", p, q),
                (None, None) => {}
                _ => acc.structural(Category::Type, ploc(), "pcurve present on one side only".into()),
            }
            acc.num(Category::PCurve, &ploc, &|| "pcurve first".into(), pa.range.0, pb.range.0);
            acc.num(Category::PCurve, &ploc, &|| "pcurve last".into(), pa.range.1, pb.range.1);
        }
        if opts.hausdorff {
            let h = face_hausdorff(&sa, i, &sb, j, opts.exact_shortcut);
            max_face = max_face.max(h);
            face_distances.push(Distance { a: sa.g.label(i), b: sb.g.label(j), distance: h });
            if h != 0.0 {
                acc.diffs.push(Difference {
                    category: Category::Hausdorff,
                    location: loc(),
                    what: "face distance".into(),
                    a: None,
                    b: None,
                    abs: h,
                    ulps: u64::MAX,
                    beyond: h.is_nan() || h > opts.tolerance,
                });
            }
        }
    }

    if c0_only > 0 {
        notes.push(format!("{c0_only} matched edges differ only by C0 regularities (not compared)"));
    }

    // Global measures.
    let (measures_a, measures_b) = if opts.measures { (measures(a), measures(b)) } else { Default::default() };
    if opts.measures {
        compare_measures(&mut acc, &measures_a, &measures_b, scale, &mut notes);
    }

    let structure_equal = !acc.diffs.iter().any(|d| {
        matches!(d.category, Category::Structure | Category::Orientation | Category::Flags | Category::Type)
    });
    let verdict = if acc.diffs.iter().any(|d| d.beyond) {
        Verdict::Different
    } else if acc.diffs.iter().any(|d| d.category != Category::Measure) {
        Verdict::Equivalent
    } else if !acc.diffs.is_empty() {
        // Every sub-shape and number is bit-identical: the whole-shape measures can then only differ by the
        // rounding of sums taken in another order (children reordered). That is not a difference in the shapes.
        let max = acc.diffs.iter().map(|d| d.abs).fold(0.0, f64::max);
        notes.push(format!(
            "measures differ by rounding only (at most {max:.3e}): the same sub-shapes summed in another order"
        ));
        Verdict::Identical
    } else {
        Verdict::Identical
    };
    let _ = type_slot;
    Report {
        verdict,
        tolerance: opts.tolerance,
        name_a: name_a.into(),
        name_b: name_b.into(),
        counts,
        unmatched_a: ua.into_iter().map(|x| x.1).collect(),
        unmatched_b: ub.into_iter().map(|x| x.1).collect(),
        structure_equal,
        order_differs,
        numbers: acc.stats,
        face_distances,
        edge_distances,
        max_face_distance: max_face,
        max_edge_distance: max_edge,
        measures_a,
        measures_b,
        differences: acc.diffs,
        notes,
        elapsed_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

fn same_point_set(a: &[P3], b: &[P3]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let key = |p: &P3| p.map(|x| x.to_bits());
    let mut x: Vec<[u64; 3]> = a.iter().map(key).collect();
    let mut y: Vec<[u64; 3]> = b.iter().map(key).collect();
    x.sort_unstable();
    y.sort_unstable();
    x == y
}

/// Sampled two-way Hausdorff distance of two edges (0 exactly when the samples coincide bit for bit).
fn edge_hausdorff(x: &EdgeGeo, y: &EdgeGeo, shortcut: bool) -> f64 {
    let pa: Vec<P3> = x.samples.iter().map(|s| s.1).collect();
    let pb: Vec<P3> = y.samples.iter().map(|s| s.1).collect();
    if shortcut && same_point_set(&pa, &pb) {
        return 0.0;
    }
    let ab = pa.iter().map(|&p| geo::dist_point_edge(p, y)).fold(0.0, f64::max);
    let ba = pb.iter().map(|&p| geo::dist_point_edge(p, x)).fold(0.0, f64::max);
    ab.max(ba)
}

/// Sampled two-way Hausdorff distance of two faces.
fn face_hausdorff(sa: &Side, i: usize, sb: &Side, j: usize, shortcut: bool) -> f64 {
    let pa = sa.face_samples(i);
    let pb = sb.face_samples(j);
    if shortcut && same_point_set(&pa, &pb) {
        return 0.0;
    }
    let (fa, fb) = (sa.f[i].as_ref().unwrap(), sb.f[j].as_ref().unwrap());
    let ea: Vec<&EdgeGeo> = fa.edges.iter().filter_map(|&e| sa.e[e].as_ref()).collect();
    let eb: Vec<&EdgeGeo> = fb.edges.iter().filter_map(|&e| sb.e[e].as_ref()).collect();
    let ab = pa.iter().map(|&p| geo::dist_point_face(p, fb, &eb)).fold(0.0, f64::max);
    let ba = pb.iter().map(|&p| geo::dist_point_face(p, fa, &ea)).fold(0.0, f64::max);
    ab.max(ba)
}

/// Volume, area and length properties and the bounding box, computed as OCCT does.
pub fn measures(s: &Shape) -> Measures {
    let mut m = Measures::default();
    match occt_gprop::volume_properties(s, false, false) {
        Ok(g) => {
            let c = g.centre_of_mass();
            let i = g.matrix_of_inertia();
            let mut v = [0.0; 9];
            for r in 0..3 {
                for k in 0..3 {
                    v[r * 3 + k] = i.value(r as i32 + 1, k as i32 + 1).unwrap();
                }
            }
            m.volume = Some((g.mass(), [c.x(), c.y(), c.z()], v));
        }
        Err(e) => m.errors.push(format!("volume: {e}")),
    }
    match occt_gprop::surface_properties(s, false) {
        Ok(g) => {
            let c = g.centre_of_mass();
            m.area = Some((g.mass(), [c.x(), c.y(), c.z()]));
        }
        Err(e) => m.errors.push(format!("area: {e}")),
    }
    match occt_gprop::linear_properties(s, false) {
        Ok(g) => m.length = Some(g.mass()),
        Err(e) => m.errors.push(format!("length: {e}")),
    }
    let mut b = occt_bnd::BndBox::default();
    match occt_bnd::brep_bnd_lib::add(s, &mut b, false) {
        Ok(()) => {
            if let Ok(x) = b.get() {
                m.bbox = Some([x.0, x.1, x.2, x.3, x.4, x.5]);
            }
        }
        Err(e) => m.errors.push(format!("bounding box: {e}")),
    }
    m
}

/// The tolerance is relative: |a - b| <= tol * s, with s = max(1, |a|, |b|) for masses, the shape's size for
/// centres and bounding boxes, and the largest entry for the inertia matrix. A centre or inertia whose mass is
/// below tol * size^k on both sides (k = 3 for volume, 2 for area) is ill-conditioned (OCCT divides by a mass of
/// almost 0): it is still compared in ulps, but never counts beyond the tolerance.
fn compare_measures(acc: &mut Acc, a: &Measures, b: &Measures, size: f64, notes: &mut Vec<String>) {
    let loc = || "shape".to_string();
    let num = |acc: &mut Acc, what: &str, x: f64, y: f64, s: f64| {
        acc.num_scaled(Category::Measure, &loc, &|| what.to_string(), x, y, s);
    };
    let rel = |x: f64, y: f64| 1f64.max(x.abs()).max(y.abs());
    let size = size.max(1.0);
    if let (Some(x), Some(y)) = (a.volume, b.volume) {
        num(acc, "volume", x.0, y.0, rel(x.0, y.0));
        let ill = x.0.abs().max(y.0.abs()) <= acc.tol * size.powi(3);
        if ill {
            notes.push("volume is almost 0: its centre and inertia are ill-conditioned (compared, never beyond tolerance)".into());
        }
        let s = if ill { f64::INFINITY } else { size };
        for k in 0..3 {
            num(acc, ["volume centre x", "volume centre y", "volume centre z"][k], x.1[k], y.1[k], s);
        }
        let imax = x.2.iter().chain(y.2.iter()).fold(1f64, |m, v| m.max(v.abs()));
        for k in 0..9 {
            let names = ["Ixx", "Ixy", "Ixz", "Iyx", "Iyy", "Iyz", "Izx", "Izy", "Izz"];
            num(acc, &format!("inertia {}", names[k]), x.2[k], y.2[k], if ill { f64::INFINITY } else { imax });
        }
    }
    if let (Some(x), Some(y)) = (a.area, b.area) {
        num(acc, "area", x.0, y.0, rel(x.0, y.0));
        let ill = x.0.abs().max(y.0.abs()) <= acc.tol * size.powi(2);
        for k in 0..3 {
            num(acc, ["area centre x", "area centre y", "area centre z"][k], x.1[k], y.1[k], if ill { f64::INFINITY } else { size });
        }
    }
    if let (Some(x), Some(y)) = (a.length, b.length) {
        num(acc, "edge length", x, y, rel(x, y));
    }
    match (a.bbox, b.bbox) {
        (Some(x), Some(y)) => {
            for k in 0..6 {
                num(acc, ["bbox xmin", "bbox ymin", "bbox zmin", "bbox xmax", "bbox ymax", "bbox zmax"][k], x[k], y[k], size);
            }
        }
        (None, None) => {}
        _ => acc.structural(Category::Measure, "shape".into(), "bounding box void on one side only".into()),
    }
    if a.volume.is_some() != b.volume.is_some() || a.area.is_some() != b.area.is_some() {
        acc.structural(Category::Measure, "shape".into(), "a measure could be computed on one side only".into());
    }
}
