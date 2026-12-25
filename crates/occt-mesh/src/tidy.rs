// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Repairs to the triangles of a shape that the triangulation of each face in its own parameters cannot see. Not in
//! OCCT (docs/STATUS.md, "Triangles that close").

use std::collections::{HashMap, HashSet};

use occt_gp::{Pnt, Pnt2d};

use crate::data::ModelData;

/// A corner nearer than this to the opposite side, as a part of its length, is on it: about what a coordinate written
/// in single precision keeps.
const ON_SIDE: f64 = 1e-7;

pub(crate) type Key = [u64; 3];

/// A point by its bits, the two zeros as one.
pub(crate) fn key(p: &Pnt) -> Key {
    [p.x(), p.y(), p.z()].map(|c| (c + 0.0).to_bits())
}

/// The corner (0, 1 or 2) of a triangle that lies on the side between the other two, strictly between them.
fn corner_on_side(p: [&Pnt; 3]) -> Option<usize> {
    let side = |i: usize| p[(i + 1) % 3].square_distance(p[(i + 2) % 3]);
    let m = (0..3).max_by(|&i, &j| side(i).total_cmp(&side(j)))?;
    let (a, b) = (p[(m + 1) % 3], p[(m + 2) % 3]);
    let along = b.xyz().subtracted(a.xyz());
    let to = p[m].xyz().subtracted(a.xyz());
    let len2 = along.square_modulus();
    let t = to.dot(along) / len2;
    let off2 = to.crossed(along).square_modulus() / len2;
    (len2 > 0.0 && t > 0.0 && t < 1.0 && off2 <= ON_SIDE * ON_SIDE * len2).then_some(m)
}

/// Merges each triangle whose three corners are on one line into its neighbour across the long side.
///
/// At a pole the parameters of a face spread one point over a whole side, so three points of a ruling with the pole
/// (the apex of a cone) are a real triangle there and nothing in space. Left as it is it has no normal, and dropped it
/// leaves the long side of its neighbour against the two short ones. The corner on the long side is given to the
/// neighbour instead, which it cuts in two: as many triangles, none of them flat, and no edge of the face's boundary
/// changed.
pub fn merge_flat_triangles(nodes: &[Pnt], triangles: &mut [[usize; 3]]) {
    let at = |n: usize| &nodes[n - 1];
    let flat = |t: &[usize; 3]| corner_on_side([at(t[0]), at(t[1]), at(t[2])]);
    let mut todo: Vec<usize> = (0..triangles.len()).rev().filter(|&i| flat(&triangles[i]).is_some()).collect();
    if todo.is_empty() {
        return;
    }
    // the triangle on the left of each side, by its ends in space (the nodes of a pole are one point); a side with
    // more than one is left out
    let mut left: HashMap<(Key, Key), Option<usize>> = HashMap::with_capacity(3 * triangles.len());
    let sides = |t: &[usize; 3]| [0, 1, 2].map(|i| (key(at(t[i])), key(at(t[(i + 1) % 3]))));
    let collapsed = |t: &[usize; 3]| sides(t).iter().any(|(a, b)| a == b);
    for (i, t) in triangles.iter().enumerate() {
        if !collapsed(t) {
            for s in sides(t) {
                left.entry(s).and_modify(|e| *e = None).or_insert(Some(i));
            }
        }
    }
    // each step takes a corner off a longest side for good, but let nothing depend on that
    let mut steps = 16 * todo.len() + 64;
    while let Some(i) = todo.pop() {
        let t = triangles[i];
        let Some(m) = flat(&t) else { continue };
        if steps == 0 {
            return;
        }
        steps -= 1;
        let (nm, na, nb) = (t[m], t[(m + 1) % 3], t[(m + 2) % 3]);
        let long = (key(at(na)), key(at(nb)));
        let Some(&Some(j)) = left.get(&(long.1, long.0)) else { continue };
        let u = triangles[j];
        let Some(q) = (0..3).find(|&q| key(at(u[(q + 1) % 3])) == long.1 && key(at(u[(q + 2) % 3])) == long.0) else {
            continue;
        };
        // the neighbour's own nodes for the ends: at a pole they have its parameters
        let (nq, ub, ua) = (u[q], u[(q + 1) % 3], u[(q + 2) % 3]);
        let (kq, km) = (key(at(nq)), key(at(nm)));
        if i == j || kq == km || left.contains_key(&(kq, km)) || left.contains_key(&(km, kq)) {
            continue;
        }
        for s in sides(&t).into_iter().chain(sides(&u)) {
            left.remove(&s);
        }
        // round the two together: m, a, q, b
        triangles[i] = [nm, ua, nq];
        triangles[j] = [nm, nq, ub];
        for k in [i, j] {
            for s in sides(&triangles[k]) {
                left.insert(s, Some(k));
            }
            if flat(&triangles[k]).is_some() {
                todo.push(k);
            }
        }
    }
}

/// Cuts a chord that two faces both have across the same two points of their shared boundary.
///
/// A side in space, by its ends, the lower first.
type Side = (Key, Key);

/// Two nodes in the order of [`Side`], and how many triangles run each way along them.
type Pair = ((usize, usize), [u32; 2]);

/// A side two triangles of a face share, as nodes in the order of [`Side`]: one pair, or two where it runs to a pole
/// and each triangle has its own node there.
struct Chord {
    face: usize,
    nodes: Vec<(usize, usize)>,
}

/// Parts the sides that lie on each other.
///
/// Where two faces run close to one another beside an edge (tangent sheets, a thin sliver) each may join the same two
/// points of it inside itself, and a face with a pole may join a point to it more than once, through different nodes
/// of the pole. The sides are then one segment in space, with four triangles or more on it, and the shell is not a
/// surface along it. All but one get a node of their own; all of them do where the segment is one of an edge.
pub fn part_shared_chords(model: &mut ModelData) {
    // the new sides could in turn lie on others
    for _ in 0..4 {
        if !part_once(model) {
            return;
        }
    }
}

fn part_once(model: &mut ModelData) -> bool {
    let mut rim: Vec<HashSet<Key>> = vec![HashSet::new(); model.faces.len()];
    let mut segments: HashSet<Side> = HashSet::new();
    for e in &model.edges {
        let at: Vec<Key> = e.curve.points.iter().map(key).collect();
        for pc in &e.pcurves {
            rim[pc.face_idx].extend(&at);
        }
        if !e.pcurves.is_empty() {
            segments.extend(at.windows(2).map(|w| (w[0].min(w[1]), w[0].max(w[1]))));
        }
    }
    let mut chords: HashMap<Side, Vec<Chord>> = HashMap::new();
    for (fi, f) in model.faces.iter().enumerate() {
        let Some(tri) = &f.triangulation else { continue };
        let at: Vec<Key> = tri.nodes.iter().map(key).collect();
        // only sides between two points of the rim can lie on another face's, and only those from a point with
        // several nodes on another of this face
        let mut nodes_at: HashMap<Key, u32> = HashMap::with_capacity(at.len());
        for k in &at {
            *nodes_at.entry(*k).or_default() += 1;
        }
        let kind: Vec<(bool, bool)> = at.iter().map(|k| (rim[fi].contains(k), nodes_at[k] > 1)).collect();
        // per side the pairs of nodes it has, and how often a triangle runs each way along them
        let mut inside: HashMap<Side, Vec<Pair>> = HashMap::new();
        for t in &tri.triangles {
            // (one with two corners at a pole is nothing in space, and is not written)
            if (0..3).any(|i| at[t[i] - 1] == at[t[(i + 1) % 3] - 1]) {
                continue;
            }
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                let (ka, kb) = (kind[a - 1], kind[b - 1]);
                if !(ka.0 && kb.0 || ka.1 || kb.1) {
                    continue;
                }
                let back = at[b - 1] < at[a - 1];
                let (a, b) = if back { (b, a) } else { (a, b) };
                let pairs = inside.entry((at[a - 1], at[b - 1])).or_default();
                match pairs.iter_mut().find(|p| p.0 == (a, b)) {
                    Some(p) => p.1[usize::from(back)] += 1,
                    None => pairs.push(((a, b), if back { [0, 1] } else { [1, 0] })),
                }
            }
        }
        for (side, pairs) in inside {
            // (more triangles on one side than on the other: the rim is among them)
            let (on, back) = pairs.iter().fold((0, 0), |n, p| (n.0 + p.1[0], n.1 + p.1[1]));
            if on != back {
                continue;
            }
            let of = chords.entry(side).or_default();
            let mut halves: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
            for (pair, n) in pairs {
                match n {
                    [1, 1] => of.push(Chord { face: fi, nodes: vec![pair] }),
                    [1, 0] => halves[0].push(pair),
                    [0, 1] => halves[1].push(pair),
                    _ => {}
                }
            }
            // (halves on a segment of an edge are the face's own rim: a seam)
            if segments.contains(&side) {
                continue;
            }
            let [h0, h1] = halves;
            of.extend(h0.into_iter().zip(h1).map(|(p, q)| Chord { face: fi, nodes: vec![p, q] }));
        }
    }
    let mut cuts: Vec<Vec<(Side, Chord, f64)>> = (0..model.faces.len()).map(|_| Vec::new()).collect();
    let mut any = false;
    for (side, of) in chords {
        let kept = usize::from(!segments.contains(&side));
        // the parts are uneven, and differ from one to the next: the new nodes may not meet each other either
        for (k, chord) in of.into_iter().skip(kept).enumerate() {
            any = true;
            cuts[chord.face].push((side, chord, 0.5 / (k + 1) as f64));
        }
    }
    for (f, mut cuts) in model.faces.iter_mut().zip(cuts) {
        let (Some(tri), Some(surf)) = (f.triangulation.as_mut(), f.surface.as_ref()) else { continue };
        if cuts.is_empty() {
            continue;
        }
        cuts.sort_unstable_by(|a, b| (a.0, &a.1.nodes).cmp(&(b.0, &b.1.nodes)));
        let mut left: HashMap<(usize, usize), usize> = HashMap::with_capacity(3 * tri.triangles.len());
        for (i, t) in tri.triangles.iter().enumerate() {
            left.extend((0..3).map(|k| ((t[k], t[(k + 1) % 3]), i)));
        }
        for (_, chord, part) in cuts {
            // one place for both pairs, at each pair's own parameters
            let mut place: Option<Pnt> = None;
            for (a, b) in chord.nodes {
                let (ua, ub) = (tri.uv_nodes[a - 1], tri.uv_nodes[b - 1]);
                let uv = Pnt2d::new(ua.x() + part * (ub.x() - ua.x()), ua.y() + part * (ub.y() - ua.y()));
                let Some(p) = place.or_else(|| surf.d0(uv.x(), uv.y()).ok()) else { break };
                place = Some(p);
                tri.nodes.push(p);
                tri.uv_nodes.push(uv);
                let n = tri.nodes.len();
                for (x, y) in [(a, b), (b, a)] {
                    let Some(i) = left.remove(&(x, y)) else { continue };
                    let Some(z) = tri.triangles[i].into_iter().find(|&z| z != x && z != y) else { continue };
                    tri.triangles[i] = [x, n, z];
                    tri.triangles.push([n, y, z]);
                    let j = tri.triangles.len() - 1;
                    left.extend([((x, n), i), ((n, z), i), ((n, y), j), ((y, z), j), ((z, n), j)]);
                }
            }
        }
    }
    any
}

#[cfg(test)]
mod tests {
    use super::*;

    use occt_prim::api::MakeOneAxis;

    use crate::data::{Parameters, Triangulation};
    use crate::incremental_mesh::MeshContext;

    /// Round a pole a face may be folded: two nodes there, each joined to the same two points on a ray.
    #[test]
    fn a_face_folded_at_its_pole_is_parted() {
        let shape = MakeOneAxis::sphere(1.0).solid().unwrap().into_shape();
        let mut p = Parameters { deflection: 0.1, angle: 0.5, ..Parameters::default() };
        p.init();
        let mut c = MeshContext::new(shape, p);
        assert!(c.build_model() && c.discretize_edges() && c.heal_model() && c.pre_process_model());
        let mut m = c.model.take().unwrap();
        let f = &mut m.faces[0];
        let s = f.surface.clone().unwrap();
        let top = std::f64::consts::FRAC_PI_2;
        let uv: Vec<Pnt2d> = [(0.5, top), (1.5, top), (1.0, 1.3), (1.0, 1.1), (0.5, 1.1), (1.5, 1.1)]
            .map(|(u, v)| Pnt2d::new(u, v))
            .to_vec();
        let mut nodes: Vec<Pnt> = uv.iter().map(|q| s.d0(q.x(), q.y()).unwrap()).collect();
        nodes[1] = nodes[0];
        // the pole's first node with 3 and 4, its second with 4 and 3, and the outer triangle of each
        let triangles = vec![[1, 4, 3], [2, 3, 4], [1, 5, 4], [2, 4, 6]];
        f.triangulation = Some(Triangulation { nodes, uv_nodes: uv, triangles, deflection: 0.1 });
        let count = |m: &ModelData| {
            let t = m.faces[0].triangulation.as_ref().unwrap();
            let mut n: HashMap<(Key, Key), i32> = HashMap::new();
            for q in &t.triangles {
                for i in 0..3 {
                    *n.entry((key(&t.nodes[q[i] - 1]), key(&t.nodes[q[(i + 1) % 3] - 1]))).or_default() += 1;
                }
            }
            let open: Vec<_> = n.keys().filter(|&&(a, b)| n[&(a, b)] > n.get(&(b, a)).copied().unwrap_or(0)).copied().collect();
            (n.values().copied().max().unwrap(), open.into_iter().collect::<HashSet<_>>())
        };
        let (most, rim) = count(&m);
        assert_eq!(most, 2);
        part_shared_chords(&mut m);
        let (most, after) = count(&m);
        assert_eq!(most, 1);
        assert_eq!(rim, after);
    }
}
