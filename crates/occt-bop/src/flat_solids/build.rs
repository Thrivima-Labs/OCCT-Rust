//! Turns the exact faces into a shape.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::Arc;

use occt_check::Analyzer;
use occt_geom::{Curve, GeomSurface, Line};
use occt_gp::{Dir, Pnt, Vec3};
use occt_topo::{Builder, Edge, Explorer, Orientation, Shape, ShapeEnum, Vertex};

use super::exact::{cross, dot, Point};
use super::sheet::Cell;
use super::{Body, Ground};
use crate::bopalgo::BuilderSolid;
use crate::history::History;
use crate::shape_ext::{map_all_shapes, ShapeExt, ShapeKey};
use crate::tools;

/// The tolerance of what is built.
const TOLERANCE: f64 = 1e-7;
/// Corners closer than this become one.
const SHORT: f64 = 2.5e-7;
/// How often what counts as too close may be doubled, where corners that grew touch others.
const WIDER: u32 = 3;

/// A corner of the result.
struct Knot {
    place: [f64; 3],
    tolerance: f64,
    /// The points that became this corner.
    names: Vec<Point>,
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    dot(&d, &d).sqrt()
}

/// A face of the result: a cell, or what is left of one, as loops of corner numbers. The outer loop
/// comes first.
struct Patch {
    cell: usize,
    loops: Vec<Vec<usize>>,
}

struct Net {
    knots: Vec<Knot>,
    patches: Vec<Patch>,
}

impl Net {
    fn new(ground: &Ground, cells: &[Cell], short: f64) -> Self {
        // The corners where an edge just goes on are left out.
        let mut beside: BTreeMap<Point, BTreeSet<([u32; 2], Point)>> = BTreeMap::new();
        for cell in cells {
            for corners in &cell.loops {
                for (i, a) in corners.iter().enumerate() {
                    let b = &corners[(i + 1) % corners.len()];
                    let line = [cell.plane.min(a.line), cell.plane.max(a.line)];
                    beside.entry(a.at).or_default().insert((line, b.at));
                    beside.entry(b.at).or_default().insert((line, a.at));
                }
            }
        }
        beside.retain(|_, edges| {
            let mut lines = edges.iter().map(|e| e.0);
            let first = lines.next();
            edges.len() != 2 || lines.next() != first
        });
        let names: Vec<Point> = beside.keys().copied().collect();
        let places: Vec<[f64; 3]> = names.iter().map(|&p| ground.planes.place(p)).collect();
        let number = |p: Point| names.binary_search(&p).ok();

        let numbers = |cell: &Cell| cell.loops.iter().map(|l| l.iter().filter_map(|c| number(c.at)).collect()).collect();
        let patches = cells.iter().enumerate().map(|(i, cell)| Patch { cell: i, loops: numbers(cell) });
        let mut patches: Vec<Patch> = patches.collect();

        // The ends of an edge too short to be one become one corner.
        let mut group: Vec<usize> = (0..names.len()).collect();
        for l in patches.iter().flat_map(|p| &p.loops) {
            for (i, &a) in l.iter().enumerate() {
                let b = l[(i + 1) % l.len()];
                if group[a] != group[b] && distance(&places[a], &places[b]) < short {
                    let (from, to) = (group[a].max(group[b]), group[a].min(group[b]));
                    group.iter_mut().filter(|g| **g == from).for_each(|g| *g = to);
                }
            }
        }
        let mut knots: Vec<Knot> = Vec::new();
        let mut at = vec![0; names.len()];
        for g in 0..names.len() {
            let own: Vec<usize> = (0..names.len()).filter(|&i| group[i] == g).collect();
            if own.is_empty() {
                continue;
            }
            let place = [0, 1, 2].map(|k| own.iter().map(|&i| places[i][k]).sum::<f64>() / own.len() as f64);
            let off = own.iter().map(|&i| distance(&places[i], &place)).fold(0.0, f64::max);
            own.iter().for_each(|&i| at[i] = knots.len());
            knots.push(Knot { place, tolerance: TOLERANCE + off, names: own.iter().map(|&i| names[i]).collect() });
        }
        for corners in patches.iter_mut().flat_map(|p| &mut p.loops) {
            *corners = without_spikes(corners.iter().map(|&i| at[i]));
        }
        let mut net = Self { knots, patches };
        net.tidy();
        net
    }

    /// Takes out the loops and faces that have nothing left.
    fn tidy(&mut self) {
        self.patches.retain_mut(|p| {
            let whole = p.loops[0].len() > 2;
            p.loops.retain(|l| l.len() > 2);
            whole
        });
    }

    /// Bends the edges that pass closer than `short` to a corner through that corner. A strip
    /// thinner than that then has nothing between its two sides, and is gone.
    fn close_strips(&mut self, ground: &Ground, cells: &[Cell], short: f64) -> Option<()> {
        let mut edges: BTreeSet<[usize; 2]> = BTreeSet::new();
        for l in self.patches.iter().flat_map(|p| &p.loops) {
            edges.extend(l.iter().enumerate().map(|(i, &a)| {
                let b = l[(i + 1) % l.len()];
                [a.min(b), a.max(b)]
            }));
        }
        let mut through: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
        for &[a, b] in &edges {
            let (p, q) = (self.knots[a].place, self.knots[b].place);
            let along = [0, 1, 2].map(|k| q[k] - p[k]);
            let length = dot(&along, &along);
            let mut met: Vec<(f64, usize, f64)> = Vec::new();
            for (c, knot) in self.knots.iter().enumerate().filter(|&(c, _)| c != a && c != b) {
                let t = dot(&along, &[0, 1, 2].map(|k| knot.place[k] - p[k])) / length;
                let off = distance(&knot.place, &[0, 1, 2].map(|k| p[k] + t * along[k]));
                if t > 0.0 && t < 1.0 && off < short {
                    met.push((t, c, off));
                }
            }
            met.sort_by(|x, y| x.0.total_cmp(&y.0));
            for &(_, c, off) in &met {
                self.knots[c].tolerance = self.knots[c].tolerance.max(TOLERANCE + off);
            }
            if !met.is_empty() {
                through.insert([a, b], met.iter().map(|m| m.1).collect());
            }
        }
        for l in self.patches.iter_mut().flat_map(|p| &mut p.loops) {
            let mut bent = Vec::new();
            for (i, &a) in l.iter().enumerate() {
                let b = l[(i + 1) % l.len()];
                bent.push(a);
                match through.get(&[a.min(b), a.max(b)]) {
                    Some(met) if a < b => bent.extend(met.iter()),
                    Some(met) => bent.extend(met.iter().rev()),
                    None => {}
                }
            }
            *l = without_spikes(bent.into_iter());
        }
        self.tidy();
        self.part(ground, cells)?;
        self.drop_doubles();
        // The bent faces are not quite flat any more.
        for p in &self.patches {
            let plane = ground.planes.at(cells[p.cell].plane);
            for &i in p.loops.iter().flatten() {
                let off = plane.distance(&self.knots[i].place).abs();
                self.knots[i].tolerance = self.knots[i].tolerance.max(TOLERANCE + off);
            }
        }
        Some(())
    }

    /// A loop that comes back to a corner is two loops. Each that runs around something is a face.
    fn part(&mut self, ground: &Ground, cells: &[Cell]) -> Option<()> {
        for patch in std::mem::take(&mut self.patches) {
            let normal = ground.planes.at(cells[patch.cell].plane).n;
            let (mut outer, mut holes) = (Vec::new(), Vec::new());
            for l in self.traced(&patch.loops, &normal).iter().flat_map(|l| simple_loops(l)) {
                if self.area(&l, &normal) > 0.0 { outer.push(vec![l]) } else { holes.push(l) }
            }
            for hole in holes {
                let around = outer.iter().position(|o| self.inside(&hole, &o[0], &normal));
                outer[around?].push(hole);
            }
            self.patches.extend(outer.into_iter().map(|loops| Patch { cell: patch.cell, loops }));
        }
        Some(())
    }

    /// The loops around what is on the left of all steps of some loops that may touch each other.
    fn traced(&self, loops: &[Vec<usize>], normal: &[f64; 3]) -> Vec<Vec<usize>> {
        let mut steps: BTreeSet<[usize; 2]> = BTreeSet::new();
        for l in loops {
            for (i, &a) in l.iter().enumerate() {
                let b = l[(i + 1) % l.len()];
                if !steps.remove(&[b, a]) {
                    steps.insert([a, b]);
                }
            }
        }
        let mut out = Vec::new();
        while let Some(first) = steps.pop_first() {
            let mut l = vec![first[0]];
            let mut step = first;
            while step[1] != first[0] {
                l.push(step[1]);
                let from = |i: usize| [0, 1, 2].map(|k| self.knots[i].place[k] - self.knots[step[1]].place[k]);
                let back = from(step[0]);
                // How far to the right of the way back a step goes: 0 to 4, a quarter turn each.
                let turn = |i: usize| {
                    let to = from(i);
                    let (x, y) = (dot(&back, &to), -dot(normal, &cross(&back, &to)));
                    let part = y / (x.abs() + y.abs());
                    if x < 0.0 { 2.0 - part } else if y < 0.0 { 4.0 + part } else { part }
                };
                let ways = steps.range([step[1], 0]..=[step[1], usize::MAX]);
                let Some(&next) = ways.min_by(|p, q| turn(p[1]).total_cmp(&turn(q[1]))) else {
                    break;
                };
                steps.remove(&next);
                step = next;
            }
            out.push(l);
        }
        out
    }

    /// Twice the area inside a loop, seen against the normal.
    fn area(&self, l: &[usize], normal: &[f64; 3]) -> f64 {
        let from = |i: usize| [0, 1, 2].map(|k| self.knots[i].place[k] - self.knots[l[0]].place[k]);
        l.windows(2).map(|w| dot(normal, &cross(&from(w[0]), &from(w[1])))).sum()
    }

    /// Whether a loop lies inside another one that it does not cross.
    fn inside(&self, l: &[usize], around: &[usize], normal: &[f64; 3]) -> bool {
        let Some(&at) = l.iter().find(|i| !around.contains(i)) else {
            return false;
        };
        // Seen along the axis the normal is nearest to, a ray from the point leaves it once more
        // than it comes back.
        let flat = (0..3).max_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs())).unwrap_or(2);
        let (u, v) = ((flat + 1) % 3, (flat + 2) % 3);
        let p = self.knots[at].place;
        let crossed = around.iter().enumerate().filter(|&(i, &a)| {
            let (a, b) = (self.knots[a].place, self.knots[around[(i + 1) % around.len()]].place);
            (a[v] > p[v]) != (b[v] > p[v]) && p[u] < a[u] + (p[v] - a[v]) / (b[v] - a[v]) * (b[u] - a[u])
        });
        crossed.count() % 2 == 1
    }

    /// Two faces with the same corners that look at each other have nothing between them.
    fn drop_doubles(&mut self) {
        let corners = |p: &Patch| (p.loops.len() == 1).then(|| p.loops[0].iter().copied().collect::<BTreeSet<_>>());
        let sets: Vec<_> = self.patches.iter().map(corners).collect();
        let double = |i: usize| sets[i].is_some() && (0..sets.len()).any(|j| j != i && sets[j] == sets[i]);
        let drop: Vec<bool> = (0..sets.len()).map(double).collect();
        let mut i = 0;
        self.patches.retain(|_| {
            i += 1;
            !drop[i - 1]
        });
    }
}

/// Cuts a loop where it comes back to a corner it has been at.
fn simple_loops(l: &[usize]) -> Vec<Vec<usize>> {
    let (mut out, mut open) = (Vec::new(), Vec::new());
    for &c in l {
        if let Some(i) = open.iter().position(|&o| o == c) {
            out.push(open.split_off(i));
        }
        open.push(c);
    }
    out.push(open);
    out.retain(|l: &Vec<usize>| l.len() > 2);
    out
}

/// A loop without steps from a corner to itself and without ways there and straight back.
fn without_spikes(corners: impl Iterator<Item = usize>) -> Vec<usize> {
    let mut out: Vec<usize> = Vec::new();
    for c in corners {
        if out.last() == Some(&c) {
            continue;
        }
        if out.len() > 1 && out[out.len() - 2] == c {
            out.pop();
            continue;
        }
        out.push(c);
    }
    while out.len() > 1 {
        if out[0] == out[out.len() - 1] {
            out.pop();
        } else if out[1] == out[out.len() - 1] {
            out.remove(0);
        } else if out[0] == out[out.len() - 2] {
            out.pop();
        } else {
            break;
        }
    }
    out
}

/// The edges of the result, made when they are first asked for.
struct Edges {
    vertices: Vec<Vertex>,
    made: BTreeMap<[usize; 2], Edge>,
}

impl Edges {
    /// The edge from one corner to another, turned that way.
    fn between(&mut self, knots: &[Knot], a: usize, b: usize) -> Option<Shape> {
        let (lo, hi) = (a.min(b), a.max(b));
        let edge = match self.made.get(&[lo, hi]) {
            Some(e) => e.clone(),
            None => {
                let [p, q] = [lo, hi].map(|i| Pnt::new(knots[i].place[0], knots[i].place[1], knots[i].place[2]));
                let along = Vec3::from_points(&p, &q);
                let line = Line::from_pnt_dir(p, Dir::from_vec(along).ok()?);
                let tolerance = knots[lo].tolerance.max(knots[hi].tolerance);
                let edge = Builder.make_edge(Some(Arc::new(Curve::Line(line))), tolerance);
                let ends = [(lo, Orientation::Forward), (hi, Orientation::Reversed)];
                for (i, orientation) in ends {
                    Builder.add(&edge, &self.vertices[i].oriented_shape(orientation)).ok()?;
                    Builder.update_vertex_tol(&self.vertices[i], tolerance).ok()?;
                }
                Builder.range(&edge, 0.0, along.magnitude(), false).ok()?;
                self.made.insert([lo, hi], edge.clone());
                edge
            }
        };
        Some(edge.oriented_shape(if a < b { Orientation::Forward } else { Orientation::Reversed }))
    }
}

pub(super) fn build(ground: &Ground, bodies: &[Body; 2], cells: &[Cell]) -> Option<(Shape, History)> {
    let found = shape_of(ground, bodies, cells, &Net::new(ground, cells, SHORT));
    found.or_else(|| {
        (0..WIDER).find_map(|i| {
            let short = SHORT * f64::from(1 << i);
            let mut net = Net::new(ground, cells, short);
            net.close_strips(ground, cells, short)?;
            shape_of(ground, bodies, cells, &net)
        })
    })
}

fn shape_of(ground: &Ground, bodies: &[Body; 2], cells: &[Cell], net: &Net) -> Option<(Shape, History)> {
    let vertices = net.knots.iter().map(|k| {
        Builder.make_vertex(&Pnt::new(k.place[0], k.place[1], k.place[2]), k.tolerance)
    });
    let mut edges = Edges { vertices: vertices.collect(), made: BTreeMap::new() };
    let mut uses: BTreeMap<[usize; 2], [usize; 2]> = BTreeMap::new();
    let mut faces: Vec<(usize, Shape)> = Vec::new();
    let mut lines: BTreeMap<[usize; 2], BTreeSet<u32>> = BTreeMap::new();
    for patch in &net.patches {
        let cell = &cells[patch.cell];
        let surface = &ground.surfaces[cell.plane as usize];
        let at = surface.d1(0.0, 0.0).ok()?;
        let n = at.d1u.crossed(&at.d1v);
        let along = dot(&[n.x(), n.y(), n.z()], &ground.planes.at(cell.plane).n) > 0.0;
        let face = Builder.make_face(Some(surface.clone()), TOLERANCE);
        for corners in &patch.loops {
            let wire = Builder.make_wire();
            for (j, &a) in corners.iter().enumerate() {
                let b = corners[(j + 1) % corners.len()];
                let key = [a.min(b), a.max(b)];
                uses.entry(key).or_default()[usize::from((a < b) == cell.up)] += 1;
                lines.entry(key).or_default().insert(cell.plane);
                let (a, b) = if along { (a, b) } else { (b, a) };
                Builder.add(&wire, &edges.between(&net.knots, a, b)?).ok()?;
            }
            wire.set_closed(true);
            Builder.add(&face, &wire).ok()?;
        }
        let out = if cell.up == along { Orientation::Forward } else { Orientation::Reversed };
        faces.push((patch.cell, face.oriented_shape(out)));
    }
    if uses.values().any(|[a, b]| a != b) {
        return None;
    }

    let result = tools::make_container(ShapeEnum::Compound);
    if !faces.is_empty() {
        let mut solids = BuilderSolid::new();
        solids.set_shapes(faces.iter().map(|(_, f)| f.clone()).collect());
        solids.set_avoid_internal_shapes(true);
        solids.perform();
        if solids.has_errors() || solids.areas().is_empty() {
            return None;
        }
        for s in solids.areas() {
            Builder.add(&result, s).ok()?;
        }
        if !Analyzer::new(&result, true).ok()?.is_valid_shape().ok()? {
            return None;
        }
    }
    // Pieces of no thickness are not among the solids.
    let mut there = HashSet::new();
    map_all_shapes(&result, &mut there);
    faces.retain(|(_, f)| there.contains(&ShapeKey(f.clone())));
    edges.made.retain(|_, e| there.contains(&ShapeKey(e.as_shape().clone())));
    let history = history(ground, bodies, cells, net, &edges, &faces, &lines, &result);
    Some((result, history))
}

/// What became of the faces, edges, corners and solids.
#[allow(clippy::too_many_arguments)]
fn history(
    ground: &Ground,
    bodies: &[Body; 2],
    cells: &[Cell],
    net: &Net,
    edges: &Edges,
    faces: &[(usize, Shape)],
    lines: &BTreeMap<[usize; 2], BTreeSet<u32>>,
    result: &Shape,
) -> History {
    let mut out = History::new();
    let forward = |s: &Shape| s.oriented_shape(Orientation::Forward);
    let used: BTreeSet<usize> = edges.made.keys().flatten().copied().collect();
    for (i, body) in bodies.iter().enumerate() {
        let mut kept = BTreeSet::new();
        for (c, face) in faces {
            if let Some(j) = cells[*c].origins[i] {
                out.add_modified(&body.faces[j].shape, &forward(face));
                kept.insert(j);
            }
        }
        for (_, face) in body.faces.iter().enumerate().filter(|(j, _)| !kept.contains(j)) {
            out.remove(&face.shape);
        }
        for e in &body.edges {
            let [p, q] = e.ends.map(|p| ground.planes.place(p));
            let mut kept = false;
            for (ends, edge) in &edges.made {
                let on = ends.iter().all(|&k| {
                    let knot = &net.knots[k];
                    let (a, b) = (distance(&knot.place, &p), distance(&knot.place, &q));
                    let on_line = knot.names.iter().any(|n| e.planes.iter().all(|x| n.contains(x)));
                    on_line && a + b <= distance(&p, &q) + 2.0 * SHORT
                });
                if on {
                    out.add_modified(&e.shape, &edge.oriented_shape(Orientation::Forward));
                    kept = true;
                }
            }
            if !kept {
                out.remove(&e.shape);
            }
        }
        for (name, vertex) in &body.corners {
            match net.knots.iter().position(|k| k.names.contains(name)).filter(|k| used.contains(k)) {
                Some(k) => out.add_modified(vertex, &edges.vertices[k].oriented_shape(Orientation::Forward)),
                None => out.remove(vertex),
            }
        }
    }
    // The new edges come from a face of each solid.
    for (ends, planes) in lines.iter().filter(|(ends, _)| edges.made.contains_key(*ends)) {
        let old = |body: &Body| body.edges.iter().any(|e| e.planes.iter().all(|p| planes.contains(p)));
        if bodies.iter().any(old) {
            continue;
        }
        for body in bodies {
            for face in body.faces.iter().filter(|f| planes.contains(&f.plane)) {
                out.add_generated(&face.shape, &edges.made[ends].oriented_shape(Orientation::Forward));
            }
        }
    }
    for (body, i) in bodies.iter().zip(0..) {
        let mut kept = false;
        let mut solids = Explorer::find(result, ShapeEnum::Solid);
        while solids.more() {
            let solid = solids.current();
            let own = |(c, face): &(usize, Shape)| cells[*c].origins[i].is_some() && holds(solid, face);
            if faces.iter().any(own) {
                out.add_modified(&body.solid, solid);
                kept = true;
            }
            solids.next();
        }
        if !kept {
            out.remove(&body.solid);
        }
    }
    out
}

fn holds(solid: &Shape, face: &Shape) -> bool {
    let mut faces = Explorer::find(solid, ShapeEnum::Face);
    while faces.more() {
        if faces.current().is_same(face) {
            return true;
        }
        faces.next();
    }
    false
}
