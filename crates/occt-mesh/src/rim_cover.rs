// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A face's triangles held to its rim. Not in OCCT (docs/STATUS.md, "Triangles that close").
//!
//! The Delaunay mesh of a face is made in its parameters and can miss part of it: an ear beside an arc, points of the
//! rim that fall together within the parameter tolerance, all of a face narrower than that tolerance, or all of one
//! whose rim crosses itself as chords. The neighbours have the rim's points whatever happens here, so a face that does
//! not end on exactly its rim leaves the shell open. After a face is meshed its triangles are therefore compared with
//! the rim, segment by segment, and what is missing is filled; where nothing usable was made, the face is triangulated
//! from its rim alone and refined to the surface. The triangles then end on the rim whatever the parameters are like.

use std::collections::{BinaryHeap, HashMap};

use occt_gp::{Pnt, Pnt2d};
use occt_topo::top_abs::Orientation;

use crate::data::{EdgeData, FaceData, Triangulation};
use crate::tidy::{key, merge_flat_triangles, Key};

/// Nodes added at most to a face triangulated from its rim.
const MOST_ADDED: usize = 20_000;

/// A point of a wire: in space, on the face, and which point of which pcurve it is.
struct RimPoint {
    p: Pnt,
    uv: Pnt2d,
    edge: usize,
    pcurve: usize,
    index: usize,
}

/// The wires of the face as their edges were cut, each a closed loop (the last point of an edge is the first of the
/// next, and is taken there). None where an edge has no points to go by, or a wire is open.
fn rim_of(face: &FaceData, edges: &[EdgeData], face_idx: usize) -> Option<Vec<Vec<RimPoint>>> {
    let mut loops = Vec::with_capacity(face.wires.len());
    for w in &face.wires {
        let mut l: Vec<RimPoint> = Vec::new();
        let mut end: Option<Key> = None;
        for &(ei, ori) in &w.edges {
            if ori == Orientation::Internal {
                continue;
            }
            let e = &edges[ei];
            let pcurve = e.find_pcurve_index(face_idx, ori)?;
            let uv = &e.pcurves[pcurve].points;
            let n = e.curve.points.len();
            if n < 2 || uv.len() != n {
                return None;
            }
            let (first, last) = if ori == Orientation::Reversed { (n - 1, 0) } else { (0, n - 1) };
            if end.is_some_and(|k| k != key(&e.curve.points[first])) {
                return None;
            }
            end = Some(key(&e.curve.points[last]));
            for i in 0..n - 1 {
                let index = if ori == Orientation::Reversed { n - 1 - i } else { i };
                l.push(RimPoint { p: e.curve.points[index], uv: uv[index], edge: ei, pcurve, index });
            }
        }
        if l.first().is_some_and(|r| end != Some(key(&r.p))) {
            return None;
        }
        if l.len() >= 2 {
            loops.push(l);
        }
    }
    (!loops.is_empty()).then_some(loops)
}

/// The face's parameters stretched to about the lengths they have in space.
fn metric(face: &FaceData, uv: &[Pnt2d]) -> [f64; 2] {
    let n = uv.len().max(1) as f64;
    let (u, v) = uv.iter().fold((0.0, 0.0), |s, p| (s.0 + p.x() / n, s.1 + p.y() / n));
    let d = face.surface.as_ref().and_then(|s| s.d1(u, v).ok());
    let one = |l: f64| if l.is_finite() && l > 1e-300 { l } else { 1.0 };
    d.map_or([1.0, 1.0], |d| [one(d.d1u.magnitude()), one(d.d1v.magnitude())])
}

fn cross(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

fn area(poly: &[usize], at: &[[f64; 2]]) -> f64 {
    let o = at[poly[0]];
    (1..poly.len().saturating_sub(1)).map(|i| 0.5 * cross(o, at[poly[i]], at[poly[i + 1]])).sum()
}

/// Whether the open segments `ab` and `cd` cross.
fn cross_over(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    cross(a, b, c) * cross(a, b, d) < 0.0 && cross(c, d, a) * cross(c, d, b) < 0.0
}

/// The polygon with its holes joined to it, each by a bridge there and back between near corners that see each other
/// (near ones that do not, where the loops cross).
fn bridged(mut outer: Vec<usize>, mut holes: Vec<Vec<usize>>, at: &[[f64; 2]]) -> Vec<usize> {
    let right = |h: &[usize]| h.iter().map(|&n| at[n][0]).fold(f64::NEG_INFINITY, f64::max);
    holes.sort_by(|a, b| right(a).total_cmp(&right(b)));
    while let Some(h) = holes.pop() {
        let mut near: Vec<(f64, usize, usize)> = Vec::new();
        for (i, &o) in outer.iter().enumerate() {
            let best = (0..h.len()).map(|j| (dist2(at[o], at[h[j]]), j)).min_by(|a, b| a.0.total_cmp(&b.0));
            if let Some((d, j)) = best {
                near.push((d, i, j));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let free = |i: usize, j: usize| {
            let (a, b) = (at[outer[i]], at[h[j]]);
            [&outer, &h].into_iter().chain(&holes).all(|l| {
                (0..l.len()).all(|k| !cross_over(a, b, at[l[k]], at[l[(k + 1) % l.len()]]))
            })
        };
        let &(_, i, j) = near.iter().take(64).find(|c| free(c.1, c.2)).unwrap_or(&near[0]);
        let mut next = outer[..=i].to_vec();
        next.extend((0..=h.len()).map(|k| h[(j + k) % h.len()]));
        next.extend_from_slice(&outer[i..]);
        outer = next;
    }
    outer
}

/// Triangles whose sides, taken together, are the polygon's: `n - 2` of them, whatever the corners' places. Ears are
/// taken best shaped first among those that hold no other corner; where the polygon crosses itself or has no width
/// and no ear is left, the least bad one.
fn ears(poly: &[usize], at: &[[f64; 2]]) -> Vec<[usize; 3]> {
    #[derive(PartialEq)]
    struct Ear(f64, usize, u32);
    impl Eq for Ear {}
    impl PartialOrd for Ear {
        fn partial_cmp(&self, o: &Ear) -> Option<std::cmp::Ordering> {
            Some(self.cmp(o))
        }
    }
    impl Ord for Ear {
        fn cmp(&self, o: &Ear) -> std::cmp::Ordering {
            self.0.total_cmp(&o.0).then(o.1.cmp(&self.1))
        }
    }
    let n = poly.len();
    let (mut prev, mut next): (Vec<usize>, Vec<usize>) = ((0..n).map(|i| (i + n - 1) % n).collect(), (0..n).map(|i| (i + 1) % n).collect());
    let mut age = vec![0u32; n];
    let mut alive = vec![true; n];
    let pos = |i: usize| at[poly[i]];
    // 1 for an equilateral triangle, 0 for a flat one, negative for one turned over
    let shape = |a: usize, b: usize, c: usize| {
        let (p, q, r) = (pos(a), pos(b), pos(c));
        let s = dist2(p, q) + dist2(q, r) + dist2(r, p);
        if s > 0.0 { 2.0 * 3f64.sqrt() * cross(p, q, r) / s } else { 0.0 }
    };
    let mut heap: BinaryHeap<Ear> = (0..n).map(|i| Ear(shape(prev[i], i, next[i]), i, 0)).collect();
    let mut blocked: BinaryHeap<Ear> = BinaryHeap::new();
    let mut out = Vec::with_capacity(n.saturating_sub(2));
    let mut left = n;
    // whether an ear was taken since those held back were last looked at
    let mut moved = false;
    while left > 3 {
        let i = match heap.pop() {
            Some(Ear(_, i, a)) if !alive[i] || a != age[i] => continue,
            Some(e) if e.0 > 0.0 => {
                let (a, i, c) = (prev[e.1], e.1, next[e.1]);
                let (p, q, r) = (pos(a), pos(i), pos(c));
                let mut k = next[c];
                let mut holds = false;
                while k != a {
                    let x = pos(k);
                    if x != p && x != q && x != r && cross(p, q, x) >= 0.0 && cross(q, r, x) >= 0.0 && cross(r, p, x) >= 0.0 {
                        holds = true;
                        break;
                    }
                    k = next[k];
                }
                if holds {
                    blocked.push(e);
                    continue;
                }
                i
            }
            other => {
                heap.extend(other);
                heap.append(&mut blocked);
                if std::mem::take(&mut moved) {
                    continue;
                }
                // no ear is free: the best of what there is
                loop {
                    match heap.pop() {
                        Some(Ear(_, i, a)) if alive[i] && a == age[i] => break i,
                        Some(_) => {}
                        None => return out,
                    }
                }
            }
        };
        let (a, c) = (prev[i], next[i]);
        out.push([poly[a], poly[i], poly[c]]);
        alive[i] = false;
        next[a] = c;
        prev[c] = a;
        left -= 1;
        for k in [a, c] {
            age[k] += 1;
            heap.push(Ear(shape(prev[k], k, next[k]), k, age[k]));
        }
        moved = true;
    }
    if left == 3 {
        if let Some(i) = (0..n).find(|&i| alive[i]) {
            out.push([poly[i], poly[next[i]], poly[next[next[i]]]]);
        }
    }
    out
}

/// A face's nodes and triangles while they are put right, nodes counted from 1.
struct Work {
    nodes: Vec<Pnt>,
    uv: Vec<Pnt2d>,
    triangles: Vec<[usize; 3]>,
}

impl Work {
    fn add(&mut self, p: Pnt, uv: Pnt2d) -> usize {
        self.nodes.push(p);
        self.uv.push(uv);
        self.nodes.len()
    }

    /// The rim's segments its triangles do not end on, and with them the triangles' ends that are not on the rim, turned
    /// round: closed loops, each to be filled. `rim` are the wires as nodes.
    fn gaps(&self, rim: &[Vec<usize>]) -> Vec<Vec<usize>> {
        let mut ids: HashMap<Key, usize> = HashMap::with_capacity(self.nodes.len());
        let same: Vec<usize> = std::iter::once(0)
            .chain(self.nodes.iter().enumerate().map(|(i, p)| *ids.entry(key(p)).or_insert(i + 1)))
            .collect();
        // by the segment's ends, the lower first: how often it is wanted that way round, less how often back
        let mut want: HashMap<(usize, usize), (i32, usize, usize)> = HashMap::with_capacity(2 * self.triangles.len());
        let mut count = |a: usize, b: usize, by: i32| {
            let (x, y) = (same[a], same[b]);
            if x < y {
                want.entry((x, y)).or_insert((0, a, b)).0 += by;
            } else if y < x {
                want.entry((y, x)).or_insert((0, b, a)).0 -= by;
            }
        };
        for l in rim {
            for i in 0..l.len() {
                count(l[i], l[(i + 1) % l.len()], 1);
            }
        }
        for t in &self.triangles {
            for i in 0..3 {
                count(t[i], t[(i + 1) % 3], -1);
            }
        }
        let mut open: Vec<(usize, usize)> = Vec::new();
        for (n, a, b) in want.into_values() {
            let s = if n > 0 { (a, b) } else { (b, a) };
            open.extend(std::iter::repeat_n(s, n.unsigned_abs() as usize));
        }
        open.sort_unstable();
        let mut from: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        for &(a, b) in open.iter().rev() {
            from.entry(same[a]).or_default().push((a, b));
        }
        let mut loops = Vec::new();
        for (a, _) in open {
            // from here on until a point comes again: what lies between is a loop
            let mut path: Vec<usize> = Vec::new();
            let mut here = same[a];
            while let Some((p, q)) = from.get_mut(&here).and_then(Vec::pop) {
                path.push(p);
                here = same[q];
                if let Some(k) = path.iter().position(|&n| same[n] == here) {
                    loops.push(path.split_off(k));
                    if path.is_empty() {
                        break;
                    }
                }
            }
        }
        loops
    }

    /// Puts nodes on the surface where the triangles' inner sides are farther than `deflection` from it.
    fn refine(&mut self, face: &FaceData, rim: &[Vec<usize>], deflection: f64) {
        let Some(surf) = face.surface.as_ref() else { return };
        let most = self.nodes.len() + MOST_ADDED;
        let fixed: std::collections::HashSet<(usize, usize)> =
            rim.iter().flat_map(|l| (0..l.len()).map(|i| (l[i].min(l[(i + 1) % l.len()]), l[i].max(l[(i + 1) % l.len()])))).collect();
        let mut at: HashMap<(usize, usize), usize> = HashMap::new();
        for (i, t) in self.triangles.iter().enumerate() {
            for k in 0..3 {
                at.insert((t[k], t[(k + 1) % 3]), i);
            }
        }
        let mut todo: Vec<(usize, usize)> = at.keys().copied().filter(|&(a, b)| a < b).collect();
        todo.sort_unstable();
        todo.reverse();
        while let Some((a, b)) = todo.pop() {
            if self.nodes.len() >= most || fixed.contains(&(a.min(b), a.max(b))) {
                continue;
            }
            let (Some(&i), Some(&j)) = (at.get(&(a, b)), at.get(&(b, a))) else { continue };
            let (ua, ub) = (self.uv[a - 1], self.uv[b - 1]);
            let uv = Pnt2d::new(0.5 * (ua.x() + ub.x()), 0.5 * (ua.y() + ub.y()));
            let Ok(p) = surf.d0(uv.x(), uv.y()) else { continue };
            let (pa, pb) = (self.nodes[a - 1], self.nodes[b - 1]);
            let mid = Pnt::new(0.5 * (pa.x() + pb.x()), 0.5 * (pa.y() + pb.y()), 0.5 * (pa.z() + pb.z()));
            if p.distance(&mid) <= deflection || p.distance(&pa) <= deflection || p.distance(&pb) <= deflection {
                continue;
            }
            let n = self.add(p, uv);
            for (t, x, y) in [(i, a, b), (j, b, a)] {
                let old = self.triangles[t];
                let Some(c) = old.into_iter().find(|&c| c != a && c != b) else { continue };
                let new = self.triangles.len();
                self.triangles[t] = [x, n, c];
                self.triangles.push([n, y, c]);
                for (k, s) in [(t, [x, n, c]), (new, [n, y, c])] {
                    for q in 0..3 {
                        at.insert((s[q], s[(q + 1) % 3]), k);
                    }
                }
                todo.extend([(x, n), (n, c), (c, x), (y, c)]);
            }
            at.remove(&(a, b));
            at.remove(&(b, a));
        }
    }
}

/// Holds the triangles of `face` to its rim. The nodes of its pcurves are returned where they are not those the mesher
/// gave: per edge and pcurve, a node for each of its points.
pub(crate) fn cover_rim(face: &mut FaceData, edges: &[EdgeData], face_idx: usize) -> Option<Vec<(usize, usize, Vec<usize>)>> {
    let rim = rim_of(face, edges, face_idx)?;
    let made = face.triangulation.take();
    let had = made.as_ref().map(|t| t.nodes.len());
    let mut work = made.map_or(Work { nodes: Vec::new(), uv: Vec::new(), triangles: Vec::new() }, |t| Work {
        nodes: t.nodes,
        uv: t.uv_nodes,
        triangles: t.triangles,
    });
    // the rim's nodes: those there are at its points, and new ones where two of them were taken for one
    let mut found: HashMap<Key, Vec<usize>> = HashMap::new();
    for (i, p) in work.nodes.iter().enumerate() {
        found.entry(key(p)).or_default().push(i + 1);
    }
    let mut wires: Vec<Vec<usize>> = Vec::with_capacity(rim.len());
    for l in &rim {
        let mut w = Vec::with_capacity(l.len());
        for r in l {
            let near = found.entry(key(&r.p)).or_default();
            let at = near.iter().copied().find(|&n| work.uv[n - 1].distance(&r.uv) <= 1e-9 * (1.0 + r.uv.x().abs() + r.uv.y().abs()));
            w.push(at.unwrap_or_else(|| {
                let n = work.add(r.p, r.uv);
                near.push(n);
                n
            }));
        }
        wires.push(w);
    }
    let loops = work.gaps(&wires);
    if loops.is_empty() {
        // (a rim point may have got a second node at other parameters: nothing uses it)
        if let Some(n) = had {
            work.nodes.truncate(n);
            work.uv.truncate(n);
            face.triangulation = Some(Triangulation {
                nodes: work.nodes,
                uv_nodes: work.uv,
                triangles: work.triangles,
                deflection: face.deflection,
            });
        }
        return None;
    }
    let m = metric(face, &work.uv);
    let plane = |uv: &[Pnt2d]| -> Vec<[f64; 2]> { std::iter::once([0.0; 2]).chain(uv.iter().map(|p| [p.x() * m[0], p.y() * m[1]])).collect() };
    let at = plane(&work.uv);
    let (mut missing, mut over) = (0.0, 0.0);
    for l in &loops {
        let a = area(l, &at);
        *(if a >= 0.0 { &mut missing } else { &mut over }) += a.abs();
    }
    let whole: f64 = wires.iter().map(|w| area(w, &at)).sum::<f64>().abs();
    if work.triangles.is_empty() || over > 1e-2 * whole || missing > 0.5 * whole {
        // the face over again, from its rim alone
        work.triangles.clear();
        let mut order: Vec<Vec<usize>> = wires.clone();
        order.sort_by(|a, b| area(b, &at).total_cmp(&area(a, &at)));
        let outer = order.remove(0);
        work.triangles = ears(&bridged(outer, order, &at), &at);
        let deflection = face.deflection;
        work.refine(face, &wires, deflection);
    } else {
        let mirrored: Vec<[f64; 2]> = at.iter().map(|p| [-p[0], p[1]]).collect();
        for l in &loops {
            // a loop the other way round covers what lies over the rim a second time, turned over
            work.triangles.extend(ears(l, if area(l, &at) >= 0.0 { &at } else { &mirrored }));
        }
    }
    work.triangles.retain(|t| t[0] != t[1] && t[1] != t[2] && t[2] != t[0]);
    merge_flat_triangles(&work.nodes, &mut work.triangles);
    let mut on_pcurves: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (l, w) in rim.iter().zip(&wires) {
        for (k, r) in l.iter().enumerate() {
            let n = edges[r.edge].curve.points.len();
            let nodes = on_pcurves.entry((r.edge, r.pcurve)).or_insert_with(|| vec![0; n]);
            nodes[r.index] = w[k];
            // the edge's far end is the next edge's first point
            if r.index == 1 || r.index + 2 == n {
                let far = if r.index == 1 { 0 } else { n - 1 };
                if nodes[far] == 0 {
                    nodes[far] = w[(k + 1) % w.len()];
                }
            }
        }
    }
    face.triangulation = Some(Triangulation { nodes: work.nodes, uv_nodes: work.uv, triangles: work.triangles, deflection: face.deflection });
    let mut out: Vec<_> = on_pcurves.into_iter().map(|((e, p), n)| (e, p, n)).collect();
    out.sort_unstable_by_key(|x| (x.0, x.1));
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    use occt_gp::{Ax2, Dir};
    use occt_prim::api::MakeOneAxis;

    use crate::incremental_mesh::MeshContext;
    use crate::data::{ModelData, Parameters};

    fn meshed(r: f64, h: f64) -> ModelData {
        let ax = Ax2::from_pnt_dir(Pnt::new(1.0, 2.0, 3.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let shape = MakeOneAxis::cylinder_axes(ax, r, h).solid().unwrap().into_shape();
        let mut p = Parameters { deflection: 1e-2, angle: 0.3, ..Parameters::default() };
        p.init();
        let mut c = MeshContext::new(shape, p);
        assert!(c.build_model() && c.discretize_edges() && c.heal_model() && c.pre_process_model() && c.discretize_faces());
        c.model.take().unwrap()
    }

    /// The rim's segments the triangles do not end on, and the triangles' area.
    fn left_open(m: &ModelData, f: usize) -> (usize, f64) {
        let t = m.faces[f].triangulation.as_ref().unwrap();
        let mut n: HashMap<(Key, Key), i32> = HashMap::new();
        let mut area = 0.0;
        for q in &t.triangles {
            let p = q.map(|i| t.nodes[i - 1]);
            area += 0.5 * p[1].xyz().subtracted(p[0].xyz()).crossed(p[2].xyz().subtracted(p[0].xyz())).modulus();
            for i in 0..3 {
                *n.entry((key(&p[i]), key(&p[(i + 1) % 3]))).or_default() += 1;
                *n.entry((key(&p[(i + 1) % 3]), key(&p[i]))).or_default() -= 1;
            }
        }
        for w in rim_of(&m.faces[f], &m.edges, f).unwrap() {
            for i in 0..w.len() {
                let (a, b) = (key(&w[i].p), key(&w[(i + 1) % w.len()].p));
                *n.entry((a, b)).or_default() -= 1;
                *n.entry((b, a)).or_default() += 1;
            }
        }
        (n.values().filter(|&&k| k != 0).count(), area)
    }

    #[test]
    fn a_face_that_ends_on_its_rim_is_left_alone() {
        let mut m = meshed(2.0, 5.0);
        for f in 0..m.faces.len() {
            let before = m.faces[f].triangulation.as_ref().unwrap().triangles.clone();
            assert!(cover_rim(&mut m.faces[f], &m.edges, f).is_none());
            assert_eq!(m.faces[f].triangulation.as_ref().unwrap().triangles, before);
        }
    }

    #[test]
    fn a_missing_part_is_filled() {
        let mut m = meshed(2.0, 5.0);
        for f in 0..m.faces.len() {
            let (_, whole) = left_open(&m, f);
            for gone in [vec![0], vec![1, 2], vec![0, 3, 5]] {
                let made = m.faces[f].triangulation.clone();
                let mut i = 0;
                m.faces[f].triangulation.as_mut().unwrap().triangles.retain(|_| {
                    i += 1;
                    !gone.contains(&(i - 1))
                });
                assert!(left_open(&m, f).0 > 0);
                assert!(cover_rim(&mut m.faces[f], &m.edges, f).is_some());
                let (open, area) = left_open(&m, f);
                assert_eq!(open, 0, "face {f} without {gone:?}");
                assert!((area / whole - 1.0).abs() < 1e-2, "face {f} without {gone:?}: {area} of {whole}");
                m.faces[f].triangulation = made;
            }
        }
    }

    #[test]
    fn a_face_without_triangles_is_made_from_its_rim() {
        let mut m = meshed(2.0, 5.0);
        let exact = [2.0 * PI * 2.0 * 5.0, PI * 4.0, PI * 4.0];
        for f in 0..m.faces.len() {
            m.faces[f].triangulation = None;
            assert!(cover_rim(&mut m.faces[f], &m.edges, f).is_some());
            let (open, area) = left_open(&m, f);
            assert_eq!(open, 0, "face {f}");
            assert!(exact.iter().any(|a| (area / a - 1.0).abs() < 2e-2), "face {f}: {area}");
            // near its surface all over
            let (t, s) = (m.faces[f].triangulation.clone().unwrap(), m.faces[f].surface.clone().unwrap());
            for q in &t.triangles {
                let (mut u, mut v, mut c) = (0.0, 0.0, [0.0; 3]);
                for &i in q {
                    u += t.uv_nodes[i - 1].x() / 3.0;
                    v += t.uv_nodes[i - 1].y() / 3.0;
                    let p = t.nodes[i - 1];
                    c = [c[0] + p.x() / 3.0, c[1] + p.y() / 3.0, c[2] + p.z() / 3.0];
                }
                let off = s.d0(u, v).unwrap().distance(&Pnt::new(c[0], c[1], c[2]));
                assert!(off < 3e-2, "face {f}: {off} from its surface");
            }
        }
    }

    /// A square ring: its hole is bridged to its outside, and the ears between them cover it exactly.
    #[test]
    fn a_polygon_with_holes_is_covered_exactly() {
        let square = |c: [f64; 2], h: f64| [[-h, -h], [h, -h], [h, h], [-h, h]].map(|q| [q[0] + c[0], q[1] + c[1]]);
        let mut at = vec![[0.0; 2]];
        at.extend(square([0.0, 0.0], 5.0));
        for c in [[-2.0, -2.0], [2.0, 2.0], [2.5, -1.0]] {
            at.extend(square(c, 0.7).into_iter().rev());
        }
        let l = |k: usize| (4 * k + 1..4 * k + 5).collect::<Vec<_>>();
        let t = ears(&bridged(l(0), vec![l(1), l(2), l(3)], &at), &at);
        let areas: Vec<f64> = t.iter().map(|t| 0.5 * cross(at[t[0]], at[t[1]], at[t[2]])).collect();
        assert!(areas.iter().all(|&a| a > -1e-12), "{areas:?}");
        assert!((areas.iter().sum::<f64>() - (100.0 - 3.0 * 1.96)).abs() < 1e-9);
    }
}
