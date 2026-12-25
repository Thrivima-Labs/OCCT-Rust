// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Repairs to the triangles of a shape that the triangulation of each face in its own parameters cannot see. Not in
//! OCCT (docs/STATUS.md, "Triangles that close").

use std::collections::{HashMap, HashSet};

use occt_gp::{Pnt, Pnt2d};

use crate::data::ModelData;

/// A corner nearer than this to the opposite side, as a part of its length, is on it: about what a coordinate written
/// in single precision keeps.
const ON_SIDE: f64 = 1e-7;

type Key = [u64; 3];

/// A side inside a face: the face, and its two nodes.
type Chord = (usize, usize, usize);

/// A point by its bits, the two zeros as one.
fn key(p: &Pnt) -> Key {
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
/// Where two faces run close to one another beside an edge (tangent sheets, a thin sliver) each may join the same two
/// points of it inside itself. The two sides are then one segment in space, with four triangles on it, and the shell
/// is not a surface along it. All but one of the faces get a node of their own there.
pub fn part_shared_chords(model: &mut ModelData) {
    let mut chords: HashMap<(Key, Key), Vec<Chord>> = HashMap::new();
    let mut rim: Vec<HashSet<usize>> = vec![HashSet::new(); model.faces.len()];
    for e in &model.edges {
        for pc in &e.pcurves {
            rim[pc.face_idx].extend(pc.indices.iter().filter(|&&n| n > 0));
        }
    }
    for (fi, f) in model.faces.iter().enumerate() {
        let Some(tri) = &f.triangulation else { continue };
        let on_rim = &rim[fi];
        let mut inside: HashMap<(usize, usize), u8> = HashMap::new();
        for t in &tri.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                if on_rim.contains(&a) && on_rim.contains(&b) {
                    *inside.entry((a.min(b), a.max(b))).or_default() += 1;
                }
            }
        }
        let mut found: Vec<_> = inside.into_iter().filter(|&(_, n)| n == 2).map(|(s, _)| s).collect();
        found.sort_unstable();
        for (a, b) in found {
            let (ka, kb) = (key(&tri.nodes[a - 1]), key(&tri.nodes[b - 1]));
            if ka != kb {
                chords.entry((ka.min(kb), ka.max(kb))).or_default().push((fi, a, b));
            }
        }
    }
    let mut cuts: Vec<(Chord, f64)> = Vec::new();
    for list in chords.into_values() {
        // the parts are uneven, and differ from face to face: the new nodes may not meet each other either
        for (k, &(fi, a, b)) in list.iter().enumerate().skip(1) {
            cuts.push(((fi, a, b), 0.5 / k as f64));
        }
    }
    cuts.sort_unstable_by_key(|c| c.0);
    for ((fi, a, b), part) in cuts {
        let f = &mut model.faces[fi];
        let (Some(tri), Some(surf)) = (f.triangulation.as_mut(), f.surface.as_ref()) else { continue };
        let (ua, ub) = (tri.uv_nodes[a - 1], tri.uv_nodes[b - 1]);
        let uv = Pnt2d::new(ua.x() + part * (ub.x() - ua.x()), ua.y() + part * (ub.y() - ua.y()));
        let Ok(p) = surf.d0(uv.x(), uv.y()) else { continue };
        tri.nodes.push(p);
        tri.uv_nodes.push(uv);
        let n = tri.nodes.len();
        for i in 0..tri.triangles.len() {
            let t = tri.triangles[i];
            if let (Some(ia), Some(ib)) = (t.iter().position(|&x| x == a), t.iter().position(|&x| x == b)) {
                tri.triangles[i][ib] = n;
                let mut other = t;
                other[ia] = n;
                tri.triangles.push(other);
            }
        }
    }
}
