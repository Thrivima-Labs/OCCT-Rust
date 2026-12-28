//! One plane, cut up by the faces of both solids.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use super::exact::{cross, dot, point, Plane, Planes, Point};
use super::{Body, FlatFace};

/// For each solid, whether there is matter above and below the plane, or whether that changes.
type Matter = [[bool; 2]; 2];

fn change(a: &mut Matter, b: &Matter) {
    for (x, y) in a.iter_mut().flatten().zip(b.iter().flatten()) {
        *x ^= y;
    }
}

/// A straight piece on the plane, on the line it shares with the plane `line`. `from` comes first.
#[derive(Clone, Copy)]
struct Piece {
    line: u32,
    from: Point,
    to: Point,
    /// What changes from one side of it to the other.
    matter: Matter,
}

/// A piece walked in one direction.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Step {
    piece: usize,
    forward: bool,
}

impl Step {
    fn back(self) -> Self {
        Self { forward: !self.forward, ..self }
    }
}

/// A corner of a loop, and the plane that the piece from there to the next corner shares.
#[derive(Clone, Copy)]
pub(super) struct Corner {
    pub at: Point,
    pub line: u32,
}

/// A face of the result.
pub(super) struct Cell {
    pub plane: u32,
    /// Its matter is behind the plane.
    pub up: bool,
    /// The faces of the first and the second solid it is a part of.
    pub origins: [Option<usize>; 2],
    /// The outer loop and the holes, with the cell on the left, looking against the normal.
    pub loops: Vec<Vec<Corner>>,
}

/// The pieces of a plane that are faces of the result.
pub(super) fn cells(
    planes: &mut Planes,
    plane: u32,
    bodies: &[Body; 2],
    held: fn(bool, bool) -> bool,
) -> Option<Vec<Cell>> {
    let mut lines: BTreeMap<u32, Vec<Piece>> = BTreeMap::new();
    for (i, body) in bodies.iter().enumerate() {
        for face in body.faces.iter().filter(|f| f.plane != plane) {
            for above in [true, false] {
                for (from, to) in touched(planes, plane, face, above)? {
                    let mut matter = Matter::default();
                    matter[i][usize::from(!above)] = true;
                    lines.entry(face.plane).or_default().push(Piece { line: face.plane, from, to, matter });
                }
            }
        }
    }
    let mut sheet = Sheet { planes, plane, pieces: Vec::new(), around: BTreeMap::new(), seed: 1 };
    sheet.cut(&lines)?;
    sheet.cells(bodies, held)
}

/// Where a face of another plane touches this plane from above or from below.
fn touched(planes: &Planes, plane: u32, face: &FlatFace, above: bool) -> Option<Vec<(Point, Point)>> {
    let want = if above { 1 } else { -1 };
    let mut at = Vec::new();
    for side in &face.sides {
        let (a, b) = (side_of(planes, side.from, plane)?, side_of(planes, side.to, plane)?);
        if (a == want) == (b == want) {
            continue;
        }
        at.push(match (a, b) {
            (0, _) => side.from,
            (_, 0) => side.to,
            _ => point(plane, face.plane, side.other),
        });
    }
    at.sort_by(|&p, &q| planes.order(plane, face.plane, p, q));
    let (pairs, rest) = at.as_chunks::<2>();
    rest.is_empty().then(|| pairs.iter().filter(|[p, q]| p != q).map(|&[p, q]| (p, q)).collect())
}

/// Which side of a plane a point is on; `None` where four planes meet in it.
fn side_of(planes: &Planes, p: Point, plane: u32) -> Option<i32> {
    let side = planes.side(p, plane);
    (side != 0 || p.contains(&plane)).then_some(side)
}

struct Sheet<'a> {
    planes: &'a mut Planes,
    plane: u32,
    pieces: Vec<Piece>,
    /// The steps that leave a point.
    around: BTreeMap<Point, Vec<Step>>,
    seed: u64,
}

/// What a loop has on its left.
#[derive(Clone, Copy, PartialEq)]
struct Left {
    up: bool,
    origins: [Option<usize>; 2],
}

impl Sheet<'_> {
    /// Cuts the pieces where they cross and joins those that lie on each other.
    fn cut(&mut self, lines: &BTreeMap<u32, Vec<Piece>>) -> Option<()> {
        for (&line, own) in lines {
            let mut at: Vec<Point> = own.iter().flat_map(|p| [p.from, p.to]).collect();
            for (&other, crossing) in lines.iter().filter(|(&o, _)| o != line) {
                let spans = |list: &[Piece], plane: u32| -> Option<bool> {
                    for p in list {
                        let (a, b) = (side_of(self.planes, p.from, plane)?, side_of(self.planes, p.to, plane)?);
                        if a * b <= 0 {
                            return Some(true);
                        }
                    }
                    Some(false)
                };
                if spans(own, other)? && spans(crossing, line)? {
                    at.push(point(self.plane, line, other));
                }
            }
            at.sort_by(|&p, &q| self.planes.order(self.plane, line, p, q));
            at.dedup();
            let place = |p: Point| at.binary_search_by(|&q| self.planes.order(self.plane, line, q, p)).ok();
            let mut matter = vec![Matter::default(); at.len()];
            for p in own {
                for m in &mut matter[place(p.from)?..place(p.to)?] {
                    change(m, &p.matter);
                }
            }
            for (ends, matter) in at.windows(2).zip(matter) {
                if matter != Matter::default() {
                    self.pieces.push(Piece { line, from: ends[0], to: ends[1], matter });
                }
            }
        }
        for (piece, p) in self.pieces.iter().enumerate() {
            self.around.entry(p.from).or_default().push(Step { piece, forward: true });
            self.around.entry(p.to).or_default().push(Step { piece, forward: false });
        }
        Some(())
    }

    fn start(&self, s: Step) -> Point {
        let p = &self.pieces[s.piece];
        if s.forward { p.from } else { p.to }
    }

    /// Where among the four directions of the two lines that meet at its start a step goes,
    /// counted to the left.
    fn quarter(&self, s: Step) -> usize {
        let line = self.pieces[s.piece].line;
        let at = self.start(s);
        let mut lines = at.into_iter().filter(|&x| x != self.plane);
        let (first, second) = (lines.next().unwrap_or(line), lines.next().unwrap_or(line));
        // The line runs along the cross product of the two normals, the smaller number's first.
        let along = s.forward == (self.plane < line);
        let base = if line == first {
            0
        } else if self.planes.turn(self.plane, first, second) > 0 {
            1
        } else {
            3
        };
        if along { base } else { (base + 2) % 4 }
    }

    /// The step after this one around what is on its left, among those that are used.
    fn next(&self, s: Step, used: &[bool]) -> Step {
        let back = s.back();
        let from = self.quarter(back);
        self.around[&self.start(back)]
            .iter()
            .copied()
            .filter(|o| used[o.piece] && *o != back)
            .min_by_key(|&o| (from + 4 - self.quarter(o)) % 4)
            .unwrap_or(back)
    }

    fn loops(&self, used: &[bool]) -> Vec<Vec<Step>> {
        let mut seen = vec![[false; 2]; self.pieces.len()];
        let mut out = Vec::new();
        for piece in (0..self.pieces.len()).filter(|&i| used[i]) {
            for forward in [true, false] {
                let first = Step { piece, forward };
                let mut s = first;
                let mut steps = Vec::new();
                while !std::mem::replace(&mut seen[s.piece][usize::from(s.forward)], true) {
                    steps.push(s);
                    s = self.next(s, used);
                }
                if !steps.is_empty() {
                    out.push(steps);
                }
            }
        }
        out
    }

    /// Looks to the left from the middle of a step, along a line through no corner, and gives what
    /// `seen` makes of it. `seen` gets a way to ask whether a straight piece is crossed there.
    fn look_left<T>(&mut self, s: Step, seen: impl Fn(&dyn Fn(Point, Point, u32) -> Option<bool>) -> Option<T>) -> Option<T> {
        let (from, to) = (self.start(s), self.start(s.back()));
        let (p, q) = (self.planes.place(from), self.planes.place(to));
        let line = self.pieces[s.piece].line;
        let along = [0, 1, 2].map(|k| q[k] - p[k]);
        let length = dot(&along, &along).sqrt();
        if length == 0.0 {
            return None;
        }
        for _ in 0..8 {
            let n = along.map(|x| x / length + 0.4 * self.random());
            let middle = [0, 1, 2].map(|k| 0.5 * (p[k] + q[k]));
            let across = self.planes.0.len() as u32;
            self.planes.0.push(Plane { n, d: dot(&n, &middle) });
            let planes = &*self.planes;
            // The planes' normals point along the step, so their cross product points to its left.
            let found = (planes.side(from, across) < 0 && planes.side(to, across) > 0).then(|| {
                let turned = planes.turn(self.plane, across, line);
                seen(&|a, b, other| {
                    let (x, y) = (planes.side(a, across), planes.side(b, across));
                    if x * y == 0 {
                        return None;
                    }
                    if x == y || other == line {
                        return Some(false);
                    }
                    let side = planes.side(point(self.plane, other, across), line);
                    (side != 0).then_some(side * turned > 0)
                })
            });
            self.planes.0.pop();
            if let Some(Some(found)) = found {
                return Some(found);
            }
        }
        None
    }

    /// A number between -1 and 1.
    fn random(&mut self) -> f64 {
        self.seed = self.seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.seed >> 32) as f64 / f64::from(1u32 << 31) - 1.0
    }

    /// What is on the left of a step: nothing of the result, or a face of it.
    fn left_of(&mut self, s: Step, bodies: &[Body; 2], held: fn(bool, bool) -> bool) -> Option<Option<Left>> {
        let pieces = self.pieces.clone();
        let matter = self.look_left(s, |crossed| {
            let mut matter = Matter::default();
            for p in &pieces {
                if crossed(p.from, p.to, p.line)? {
                    change(&mut matter, &p.matter);
                }
            }
            Some(matter)
        })?;
        let [above, below] = [0, 1].map(|k| held(matter[0][k], matter[1][k]));
        if above == below {
            return Some(None);
        }
        let mut origins = [None; 2];
        let plane = self.plane;
        for (i, body) in bodies.iter().enumerate() {
            let [above, below] = matter[i];
            if above == below {
                continue;
            }
            for (j, face) in body.faces.iter().enumerate().filter(|(_, f)| f.plane == plane) {
                let inside = self.look_left(s, |crossed| {
                    let mut inside = false;
                    for e in &face.sides {
                        inside ^= crossed(e.from, e.to, e.other)?;
                    }
                    Some(inside)
                })?;
                if inside {
                    // A solid turned inside out, or one that crosses itself.
                    if origins[i].is_some() || face.up != below {
                        return None;
                    }
                    origins[i] = Some(j);
                }
            }
            origins[i]?;
        }
        Some(Some(Left { up: below, origins }))
    }

    fn cells(&mut self, bodies: &[Body; 2], held: fn(bool, bool) -> bool) -> Option<Vec<Cell>> {
        let mut left = vec![[None; 2]; self.pieces.len()];
        for steps in self.loops(&vec![true; self.pieces.len()]) {
            let found = self.left_of(steps[0], bodies, held)?;
            for s in steps {
                left[s.piece][usize::from(s.forward)] = found;
            }
        }
        // A piece with the same face on both sides, or none, is no edge of the result.
        let used: Vec<bool> = left.iter().map(|[a, b]| a != b).collect();
        let mut outer: Vec<(f64, Vec<Step>, Cell)> = Vec::new();
        let mut holes = Vec::new();
        for steps in self.loops(&used) {
            let s = steps[0];
            let Some(Left { up, origins }) = left[s.piece][usize::from(s.forward)] else {
                continue;
            };
            let area = self.area(&steps);
            if area > 0.0 {
                let loops = vec![self.corners(&steps)];
                outer.push((area, steps, Cell { plane: self.plane, up, origins, loops }));
            } else if area < 0.0 {
                holes.push(steps);
            } else {
                return None;
            }
        }
        outer.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
        for hole in holes {
            let mut around = None;
            for (i, (_, steps, _)) in outer.iter().enumerate() {
                let pieces: Vec<Piece> = steps.iter().map(|s| self.pieces[s.piece]).collect();
                let inside = self.look_left(hole[0], |crossed| {
                    let mut inside = false;
                    for p in &pieces {
                        inside ^= crossed(p.from, p.to, p.line)?;
                    }
                    Some(inside)
                })?;
                if inside {
                    around = Some(i);
                    break;
                }
            }
            let corners = self.corners(&hole);
            outer[around?].2.loops.push(corners);
        }
        Some(outer.into_iter().map(|(_, _, cell)| cell).collect())
    }

    fn corners(&self, steps: &[Step]) -> Vec<Corner> {
        steps.iter().map(|&s| Corner { at: self.start(s), line: self.pieces[s.piece].line }).collect()
    }

    /// Twice the area inside a loop, less than zero for one that runs to the right.
    fn area(&self, steps: &[Step]) -> f64 {
        let places: Vec<[f64; 3]> = steps.iter().map(|&s| self.planes.place(self.start(s))).collect();
        let from = |p: &[f64; 3]| [0, 1, 2].map(|k| p[k] - places[0][k]);
        let n = &self.planes.at(self.plane).n;
        places.windows(2).map(|w| dot(n, &cross(&from(&w[0]), &from(&w[1])))).sum()
    }
}
