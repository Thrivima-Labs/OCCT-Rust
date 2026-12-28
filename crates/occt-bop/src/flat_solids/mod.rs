//! Booleans of two solids with flat faces that lie a hair apart, worked out exactly.
//!
//! OCCT finds what two shapes share with tolerances: a point counts as on a face within 1e-7. Two
//! faces turned against each other by a millionth cross in a line, but they are that close along
//! a tenth of a millimetre to both sides of it, and there each question "does it touch?" can be
//! answered yes or no. The answers then don't fit together, and a face, or the whole solid, is lost.
//!
//! Here faces closer than [`SAME`] all over become one plane first. After that nothing is measured
//! any more: points are named by their three planes, and every question is answered without
//! rounding ([`exact`]). Each plane is cut up by all the faces that cross it ([`sheet`]), and the
//! pieces with matter of the result on one side only are its faces ([`build`]).
//!
//! It is only used where faces really lie a hair apart, for solids whose corners all have three
//! planes. For anything else [`solve`] gives `None` and the usual way does the work.

mod build;
mod exact;
mod sheet;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use occt_geom::{Curve, GeomSurface, HSurface, Surface};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Explorer, Orientation, Shape, ShapeEnum};

use crate::bopalgo::Operation;
use crate::history::History;
use crate::shape_ext::{ShapeExt, ShapeKey};
use exact::{cross, dot, point, Plane, Planes, Point};

/// Faces no further apart than this, all over, lie on one plane: the tolerances of both.
const SAME: f64 = 2e-7;
/// Faces that come closer than this, and turn against each other by less than [`TURNED`], are
/// a hair apart.
const HAIR: f64 = 1e-5;
const TURNED: f64 = 1e-3;
/// Faces this close are the same to the usual way too.
const EQUAL: f64 = 1e-11;
/// How far a corner may be from where its planes meet.
const CORNER: f64 = 1e-6;

/// An edge of a face: its ends, and the plane of the face on its other side.
#[derive(Clone, Copy)]
struct Side {
    from: Point,
    to: Point,
    other: u32,
}

struct FlatFace {
    plane: u32,
    /// Matter is behind the plane, so its normal points out.
    up: bool,
    sides: Vec<Side>,
    shape: Shape,
}

struct FlatEdge {
    planes: [u32; 2],
    ends: [Point; 2],
    shape: Shape,
}

/// One of the two solids.
struct Body {
    solid: Shape,
    faces: Vec<FlatFace>,
    edges: Vec<FlatEdge>,
    corners: Vec<(Point, Shape)>,
}

/// The planes and, for each, a surface of one of its faces.
struct Ground {
    planes: Planes,
    surfaces: Vec<HSurface>,
}

/// The result of a boolean of two solids, or `None` if this way is not for them.
pub(crate) fn solve(arguments: &[Shape], tools: &[Shape], operation: Operation) -> Option<(Shape, History)> {
    let ([a], [b]) = (arguments, tools) else {
        return None;
    };
    let held: fn(bool, bool) -> bool = match operation {
        Operation::Common => |a, b| a && b,
        Operation::Fuse => |a, b| a || b,
        Operation::Cut => |a, b| a && !b,
        Operation::Cut21 => |a, b| b && !a,
        _ => return None,
    };
    let raw = [RawBody::read(a)?, RawBody::read(b)?];
    if !raw[0].a_hair_from(&raw[1]) {
        return None;
    }
    let mut ground = Ground { planes: Planes::default(), surfaces: Vec::new() };
    let [a, b] = raw;
    let bodies = [a.place(&mut ground)?, b.place(&mut ground)?];
    let mut cells = Vec::new();
    for plane in 0..ground.planes.0.len() as u32 {
        cells.extend(sheet::cells(&mut ground.planes, plane, &bodies, held)?);
    }
    build::build(&ground, &bodies, &cells)
}

struct RawFace {
    plane: Plane,
    surface: HSurface,
    up: bool,
    /// Edges, with the numbers of their ends in the list of corners.
    edges: Vec<(ShapeKey, [usize; 2])>,
    shape: Shape,
}

struct RawBody {
    solid: Shape,
    faces: Vec<RawFace>,
    corners: Vec<([f64; 3], Shape)>,
}

impl RawBody {
    fn read(solid: &Shape) -> Option<Self> {
        if solid.shape_type() != ShapeEnum::Solid || solid.orientation() != Orientation::Forward {
            return None;
        }
        let mut corners: Vec<([f64; 3], Shape)> = Vec::new();
        let mut known: HashMap<ShapeKey, usize> = HashMap::new();
        let mut faces = Vec::new();
        for f in explore(solid, ShapeEnum::Face) {
            let face = f.as_face()?;
            let surface = brep_tool::surface_transformed(&face).ok()??;
            if !matches!(&*surface, Surface::Plane(_)) {
                return None;
            }
            let at = surface.d1(0.0, 0.0).ok()?;
            let n = at.d1u.crossed(&at.d1v);
            let size = n.magnitude();
            let n = [n.x() / size, n.y() / size, n.z() / size];
            let d = dot(&n, &[at.p.x(), at.p.y(), at.p.z()]);
            let up = match f.orientation() {
                Orientation::Forward => true,
                Orientation::Reversed => false,
                _ => return None,
            };
            let mut edges = Vec::new();
            for e in explore(&f, ShapeEnum::Edge) {
                let edge = e.as_edge()?;
                let (curve, _, _) = brep_tool::curve_transformed(&edge).ok()?;
                if !matches!(&*curve?, Curve::Line(_)) || brep_tool::tolerance_edge(&edge) > CORNER {
                    return None;
                }
                let mut ends = Vec::new();
                for v in explore(&e, ShapeEnum::Vertex) {
                    let vertex = v.as_vertex()?;
                    if brep_tool::tolerance_vertex(&vertex) > CORNER {
                        return None;
                    }
                    ends.push(*known.entry(ShapeKey(v.clone())).or_insert_with(|| {
                        let p = brep_tool::pnt(&vertex);
                        corners.push(([p.x(), p.y(), p.z()], v.clone()));
                        corners.len() - 1
                    }));
                }
                edges.push((ShapeKey(e), ends.try_into().ok()?));
            }
            faces.push(RawFace { plane: Plane { n, d }, surface, up, edges, shape: f });
        }
        Some(Self { solid: solid.clone(), faces, corners })
    }

    fn places<'a>(&'a self, face: &'a RawFace) -> impl Iterator<Item = &'a [f64; 3]> {
        face.edges.iter().flat_map(|(_, ends)| ends.iter().map(|&i| &self.corners[i].0))
    }

    /// Whether a face of one solid lies a hair from a face of the other.
    fn a_hair_from(&self, other: &Self) -> bool {
        self.faces.iter().any(|f| {
            other.faces.iter().any(|g| {
                let turned = cross(&f.plane.n, &g.plane.n);
                if dot(&turned, &turned) > TURNED * TURNED {
                    return false;
                }
                let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
                for p in other.places(g) {
                    let d = f.plane.distance(p);
                    (least, most) = (least.min(d), most.max(d));
                }
                let apart = least.abs().max(most.abs()) > EQUAL;
                apart && least < HAIR && most > -HAIR && self.beside(f, other, g)
            })
        })
    }

    /// Whether the boxes around two faces touch.
    fn beside(&self, f: &RawFace, other: &Self, g: &RawFace) -> bool {
        (0..3).all(|k| {
            let range = |body: &Self, face: &RawFace| {
                body.places(face).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p[k]), hi.max(p[k])))
            };
            let ((lo1, hi1), (lo2, hi2)) = (range(self, f), range(other, g));
            lo1 <= hi2 + HAIR && lo2 <= hi1 + HAIR
        })
    }

    /// Gives every plane its number, and names every corner by its planes.
    fn place(self, ground: &mut Ground) -> Option<Body> {
        let mut at = Vec::new();
        for f in &self.faces {
            let same = |q: &Plane| {
                let turned = cross(&f.plane.n, &q.n);
                dot(&turned, &turned) < TURNED * TURNED && self.places(f).all(|p| q.distance(p).abs() <= SAME)
            };
            let i = ground.planes.0.iter().position(same).unwrap_or_else(|| {
                ground.planes.0.push(f.plane);
                ground.surfaces.push(f.surface.clone());
                ground.planes.0.len() - 1
            });
            at.push(i as u32);
        }
        let mut around: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); self.corners.len()];
        let mut sides: BTreeMap<[usize; 2], Vec<(u32, &ShapeKey)>> = BTreeMap::new();
        for (f, &plane) in self.faces.iter().zip(&at) {
            for (e, ends) in &f.edges {
                around[ends[0]].insert(plane);
                around[ends[1]].insert(plane);
                sides.entry([ends[0].min(ends[1]), ends[0].max(ends[1])]).or_default().push((plane, e));
            }
        }
        let mut names = Vec::new();
        for (planes, (place, _)) in around.iter().zip(&self.corners) {
            let planes: Vec<u32> = planes.iter().copied().collect();
            let [a, b, c] = planes.try_into().ok()?;
            if ground.planes.turn(a, b, c) == 0 {
                return None;
            }
            let name = point(a, b, c);
            let met = ground.planes.place(name);
            if (0..3).any(|k| (met[k] - place[k]).abs() > CORNER) {
                return None;
            }
            names.push(name);
        }
        let mut edges = Vec::new();
        for (ends, beside) in &sides {
            let &[(p, e), (q, _)] = beside.as_slice() else {
                return None;
            };
            if p == q {
                return None;
            }
            edges.push(FlatEdge { planes: [p, q], ends: ends.map(|i| names[i]), shape: e.0.clone() });
        }
        let faces = self.faces.iter().zip(&at).map(|(f, &plane)| {
            let out = dot(&f.plane.n, &ground.planes.at(plane).n) > 0.0;
            let sides = f.edges.iter().map(|(_, ends)| {
                let beside = &sides[&[ends[0].min(ends[1]), ends[0].max(ends[1])]];
                let other = if beside[0].0 == plane { beside[1].0 } else { beside[0].0 };
                Side { from: names[ends[0]], to: names[ends[1]], other }
            });
            FlatFace { plane, up: f.up == out, sides: sides.collect(), shape: f.shape.clone() }
        });
        let faces = faces.collect();
        let corners = names.iter().zip(&self.corners).map(|(&name, (_, v))| (name, v.clone())).collect();
        Some(Body { solid: self.solid, faces, edges, corners })
    }
}

fn explore(s: &Shape, t: ShapeEnum) -> Vec<Shape> {
    let mut out = Vec::new();
    let mut e = Explorer::find(s, t);
    while e.more() {
        out.push(e.current().clone());
        e.next();
    }
    out
}
