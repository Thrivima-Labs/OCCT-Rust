//! Helpers shared by the BRepFeat tests: inputs built as the oracles build them, and the comparison of a
//! feature's result with an OCCT golden case.

#![allow(dead_code, clippy::mutable_key_type)]

use std::collections::HashSet;
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder::make_wire::MakeWire;
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_check::Analyzer;
use occt_geom::{HSurface, Plane, Surface};
use occt_gp::{Ax2, Circ, Dir, Pln, Pnt, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism as SweepPrism;
use occt_topo::{Builder, Explorer, Face, Shape, ShapeEnum};
use serde_json::Value;

pub fn d(x: f64, y: f64, z: f64) -> Dir {
    Dir::new(x, y, z).unwrap()
}

pub fn plane(o: Pnt, n: Dir) -> HSurface {
    Arc::new(Surface::Plane(Plane::from_pln(&Pln::from_pnt_dir(o, n))))
}

pub fn plane_face(o: Pnt, n: Dir, w: &occt_topo::Wire) -> Face {
    MakeFace::surface_wire(&plane(o, n), w, true).unwrap().face_result().unwrap().clone()
}

pub fn polygon(pts: &[Pnt], n: Dir) -> Face {
    let w = MakePolygon::from_points(pts, true).unwrap().wire().unwrap().clone();
    plane_face(pts[0], n, &w)
}

pub fn disk(c: Pnt, n: Dir, r: f64) -> Face {
    let circ = Circ::new(Ax2::from_pnt_dir(c, n), r).unwrap();
    let e = MakeEdge::curve(&MakeEdge::circle(&circ)).unwrap().edge().unwrap().clone();
    let w = MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone();
    plane_face(c, n, &w)
}

pub fn unbounded_plane(o: Pnt, n: Dir) -> Face {
    MakeFace::surface(&plane(o, n), occt_gp::precision::confusion()).unwrap().face_result().unwrap().clone()
}

pub fn faces(s: &Shape, keep: impl Fn(&Face) -> bool) -> Vec<Face> {
    let mut v = Vec::new();
    let mut e = Explorer::find(s, ShapeEnum::Face);
    while e.more() {
        let f = Face::from_shape_unchecked(e.current().clone());
        if keep(&f) {
            v.push(f);
        }
        e.next();
    }
    v
}

pub fn compound(fs: &[Face]) -> Shape {
    let b = Builder;
    let c = b.make_compound();
    for f in fs {
        b.add(c.as_shape(), f.as_shape()).unwrap();
    }
    c.into_shape()
}

pub fn surf(f: &Face) -> BRepAdaptorSurface {
    BRepAdaptorSurface::new(f, true).unwrap()
}

pub fn box_corners(a: Pnt, b: Pnt) -> Shape {
    MakeBox::from_corners(&a, &b).solid().unwrap().into_shape()
}

pub fn extrude(f: &Face, v: Vec3) -> Shape {
    SweepPrism::new(f.as_shape(), &v, false, true).unwrap().shape
}

pub fn count(s: &Shape, t: ShapeEnum) -> usize {
    if s.is_null() {
        return 0;
    }
    let mut seen = HashSet::new();
    let mut e = Explorer::find(s, t);
    while e.more() {
        seen.insert(ShapeKey(e.current().clone()));
        e.next();
    }
    seen.len()
}

pub fn int(c: &Value, k: &str) -> i64 {
    c[k].as_i64().unwrap_or_else(|| panic!("{k} in {}", c["name"]))
}

pub fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// What a feature gave: IsDone, CurrentStatusError, Shape, and the sizes of FirstShape / LastShape.
pub struct Outcome {
    pub done: bool,
    pub status: i64,
    pub shape: Shape,
    pub first: usize,
    pub last: usize,
}

/// The running tally of a golden file's comparison.
#[derive(Default)]
pub struct Tally {
    pub failures: Vec<String>,
    pub worst_vol: f64,
    pub worst_area: f64,
    pub tolerance_only: usize,
}

impl Tally {
    /// Compares one case: done, status, counts, first / last, validity exactly; volume and area to 1e-12
    /// relative; the shape by shapediff, where only the known Boolean tolerance differences may go beyond its
    /// equivalence.
    pub fn check(&mut self, c: &Value, o: &Outcome) {
        let name = c["name"].as_str().unwrap();
        assert!(c.get("e").is_none(), "{name}: OCCT threw");
        let r = if o.done { o.shape.clone() } else { Shape::default() };
        let mut got = vec![
            ("done", o.done as i64),
            ("status", o.status),
            ("solids", count(&r, ShapeEnum::Solid) as i64),
            ("shells", count(&r, ShapeEnum::Shell) as i64),
            ("faces", count(&r, ShapeEnum::Face) as i64),
            ("edges", count(&r, ShapeEnum::Edge) as i64),
            ("verts", count(&r, ShapeEnum::Vertex) as i64),
            ("first", if o.done { o.first as i64 } else { 0 }),
            ("last", if o.done { o.last as i64 } else { 0 }),
        ];
        let (mut vol, mut area) = (0.0, 0.0);
        if !r.is_null() {
            got.push(("valid", Analyzer::new(&r, true).unwrap().is_valid_shape().unwrap() as i64));
            vol = volume_properties(&r, false, false).unwrap().mass();
            area = surface_properties(&r, false).unwrap().mass();
        } else {
            got.push(("valid", 0));
        }
        for (k, v) in &got {
            if *v != int(c, k) {
                self.failures.push(format!("{name}: {k} {v}, OCCT {}", int(c, k)));
            }
        }
        let (rv, ra) = (rel(vol, c["vol"].as_f64().unwrap()), rel(area, c["area"].as_f64().unwrap()));
        self.worst_vol = self.worst_vol.max(rv);
        self.worst_area = self.worst_area.max(ra);
        if rv > 1e-12 || ra > 1e-12 {
            self.failures.push(format!("{name}: volume {vol} area {area}, OCCT {} {}", c["vol"], c["area"]));
        }
        let brep = c["brep"].as_str().unwrap();
        if !brep.is_empty() && !r.is_null() {
            let port = occt_shapediff::brep_write::write(&r);
            if let Ok(dir) = std::env::var("FEAT_DUMP") {
                std::fs::write(format!("{dir}/{name}.occt.brep"), brep).unwrap();
                std::fs::write(format!("{dir}/{name}.port.brep"), &port).unwrap();
            }
            let rep = occt_shapediff::compare_texts(brep, &port, &occt_shapediff::Options::default()).unwrap();
            println!("{name}: {:?} max face distance {:.3e}", rep.verdict, rep.max_face_distance);
            // The Boolean operations below the feature raise a few vertex and edge tolerances to 2e-7 where OCCT
            // keeps 1e-7 (docs/occt-bop.md, the occt-bopds tolerance follow-up): those, and the bounding box they
            // widen, are the only differences beyond shapediff's equivalence allowed.
            use occt_shapediff::Category as K;
            let other: Vec<_> = rep
                .differences
                .iter()
                .filter(|df| df.beyond && !(df.category == K::Tolerance || (df.category == K::Measure && df.what.starts_with("bbox"))))
                .collect();
            if !rep.unmatched_a.is_empty() || !rep.unmatched_b.is_empty() || !other.is_empty() {
                for df in other.iter().take(6) {
                    println!("  {df:?}");
                }
                self.failures.push(format!("{name}: shape differs from OCCT's beyond tolerances"));
            }
            if rep.verdict == occt_shapediff::Verdict::Different {
                self.tolerance_only += 1;
            }
        }
    }

    pub fn finish(self) {
        println!(
            "worst relative volume {:.3e}, area {:.3e}; {} differ in tolerances only",
            self.worst_vol, self.worst_area, self.tolerance_only
        );
        assert!(self.failures.is_empty(), "{} failures:\n{}", self.failures.len(), self.failures.join("\n"));
    }
}

/// A planar face whose vertices all have coordinate `k` (0 x, 1 y, 2 z) equal to `v`.
pub fn flat_at(f: &Face, k: usize, v: f64) -> bool {
    if surf(f).get_type() != occt_geom::SurfaceType::Plane {
        return false;
    }
    let mut e = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
    while e.more() {
        let p = occt_topo::brep::tool::pnt(&occt_topo::Vertex::from_shape_unchecked(e.current().clone()));
        let c = [p.x(), p.y(), p.z()];
        if (c[k] - v).abs() > 1e-9 {
            return false;
        }
        e.next();
    }
    true
}
