//! Sketch plane frames and 2D-sketch -> 3D B-Rep face/wire builder for GraphiCAD JSON.
//!
//! Supports `line`, `circle`, `arc` (both GraphiCAD native `start`/`end` and legacy
//! `p1`/`p2` + `ccw`), `ellipse`, `elliptical_arc`, and `spline` (both interpolated
//! via `occt-approx::GeomApiInterpolate` and control-polygon `BSplineCurve`), skips
//! construction entities, snaps small endpoint gaps (up to `2e-3` mm), and builds exact
//! region faces including holes (`outer-hole`, `#N` disambiguators) and implicit regions.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_approx::GeomApiInterpolate;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Circ, Dir, Elips, Pnt, Trsf, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Face, Location, Shape, Wire};
use serde_json::Value;
use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;
use std::sync::Arc;

/// Endpoint snapping tolerance matching `gc-sketch::regions::SNAP` (mm).
pub const SNAP: f64 = 2e-3;

/// Orthonormal plane frame matching `gc-features::sketch::Frame`.
#[derive(Clone, Copy, Debug)]
pub struct PlaneFrame {
    pub origin: [f64; 3],
    pub x: [f64; 3],
    pub y: [f64; 3],
    pub n: [f64; 3],
}

impl PlaneFrame {
    pub const TOP: Self = Self {
        origin: [0.0, 0.0, 0.0],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        n: [0.0, 0.0, 1.0],
    };
    pub const FRONT: Self = Self {
        origin: [0.0, 0.0, 0.0],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 0.0, 1.0],
        n: [0.0, -1.0, 0.0],
    };
    pub const RIGHT: Self = Self {
        origin: [0.0, 0.0, 0.0],
        x: [0.0, 1.0, 0.0],
        y: [0.0, 0.0, 1.0],
        n: [1.0, 0.0, 0.0],
    };

    pub fn principal(name: &str) -> Option<Self> {
        match name {
            "top" => Some(Self::TOP),
            "front" => Some(Self::FRONT),
            "right" => Some(Self::RIGHT),
            _ => None,
        }
    }

    /// Parse `ox,oy,oz;nx,ny,nz[;xx,xy,xz]` matching `gc-features::sketch::Frame::parse`.
    pub fn parse(spec: &str) -> Result<Self, String> {
        let bad = || format!("`frame:{spec}` is not origin;normal;x as three numbers each");
        let groups: Vec<[f64; 3]> = spec
            .split(';')
            .map(|g| {
                let v: Vec<f64> = g
                    .split(',')
                    .map(|n| n.trim().parse::<f64>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| bad())?;
                match v.as_slice() {
                    [a, b, c] if a.is_finite() && b.is_finite() && c.is_finite() => {
                        Ok([*a, *b, *c])
                    }
                    _ => Err(bad()),
                }
            })
            .collect::<Result<_, _>>()?;
        let (origin, n) = match groups.as_slice() {
            [o, n] | [o, n, _] => (*o, *n),
            _ => return Err(bad()),
        };
        let nl = len3(n);
        if nl < 1e-12 {
            return Err(format!("`frame:{spec}` has no normal"));
        }
        let n = scale3(n, 1.0 / nl);
        if let Some(x) = groups.get(2) {
            let d = dot3(*x, n);
            let x = sub3(*x, scale3(n, d));
            let xl = len3(x);
            if xl > 1e-9 {
                let x = scale3(x, 1.0 / xl);
                return Ok(Self {
                    origin,
                    x,
                    y: cross3(n, x),
                    n,
                });
            }
        }
        Ok(Self::from_normal(origin, n))
    }

    /// Frame of a plane through `origin` with normal `n` (stable x-axis matching GraphiCAD).
    pub fn from_normal(origin: [f64; 3], n: [f64; 3]) -> Self {
        let nl = len3(n).max(1e-300);
        let n = scale3(n, 1.0 / nl);
        let reference = if n[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let mut x = cross3(reference, n);
        if n[2].abs() >= 0.9 {
            x = cross3(n, cross3(reference, n));
        }
        let xl = len3(x).max(1e-300);
        let x = scale3(x, 1.0 / xl);
        let y = cross3(n, x);
        Self { origin, x, y, n }
    }

    /// Plain normal offset without rotation.
    pub fn offset(&self, d: f64) -> Self {
        Self {
            origin: add3(self.origin, scale3(self.n, d)),
            ..*self
        }
    }

    /// Rotate about local x axis by `rot_x_deg`, then offset along the turned normal
    /// (`gc-features` `plane_rule >= 2`).
    pub fn offset_angled(&self, d: f64, rot_x_deg: f64) -> Self {
        let (s, c) = occt_libm::sin_cos(rot_x_deg.to_radians());
        let y = add3(scale3(self.y, c), scale3(self.n, s));
        let n = sub3(scale3(self.n, c), scale3(self.y, s));
        let origin = add3(self.origin, scale3(n, d));
        Self {
            origin,
            x: self.x,
            y,
            n,
        }
    }

    /// Offset along the normal, then rotate about local x axis (`plane_rule < 2`).
    pub fn offset_then_turn(&self, d: f64, rot_x_deg: f64) -> Self {
        let origin = add3(self.origin, scale3(self.n, d));
        Self {
            origin,
            ..self.offset_angled(0.0, rot_x_deg)
        }
    }

    /// Through three non-collinear points.
    pub fn through_points(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Result<Self, String> {
        let n = cross3(sub3(b, a), sub3(c, a));
        if len3(n) < 1e-8 {
            return Err("the three points are colinear".into());
        }
        Ok(Self::from_normal(a, n))
    }

    /// Contains `point` and the line `(origin, dir)`.
    pub fn through_point_and_line(
        point: [f64; 3],
        origin: [f64; 3],
        dir: [f64; 3],
    ) -> Result<Self, String> {
        let n = cross3(dir, sub3(point, origin));
        if len3(n) < 1e-8 {
            return Err("the point lies on the line".into());
        }
        Ok(Self::from_normal(point, n))
    }

    /// Through `origin`, parallel to `other`.
    pub fn parallel_through(origin: [f64; 3], other: &Self) -> Self {
        Self::from_normal(origin, other.n)
    }

    /// Through `origin`, normal to `dir`.
    pub fn normal_to(origin: [f64; 3], dir: [f64; 3]) -> Result<Self, String> {
        if len3(dir) < 1e-8 {
            return Err("the axis has no direction".into());
        }
        Ok(Self::from_normal(origin, dir))
    }

    /// Contains the axis and sits at `angle_deg` from `reference`.
    pub fn angled(
        axis_origin: [f64; 3],
        axis_dir: [f64; 3],
        reference: &Self,
        angle_deg: f64,
        flip: bool,
    ) -> Result<Self, String> {
        let d = norm3(axis_dir);
        let mut n0 = sub3(reference.n, scale3(d, dot3(reference.n, d)));
        if len3(n0) < 1e-8 {
            return Err("the axis is perpendicular to the reference plane".into());
        }
        n0 = norm3(n0);
        let deg = if flip { angle_deg + 180.0 } else { angle_deg };
        Ok(Self::from_normal(axis_origin, rotate_vec3(n0, d, deg)))
    }

    /// Midway between two planes: halfway if parallel, else angle bisector.
    pub fn midway(a: &Self, b: &Self, flip: bool) -> Result<Self, String> {
        let n1 = a.n;
        let mut n2 = b.n;
        if dot3(n1, n2) < 0.0 {
            n2 = scale3(n2, -1.0);
        }
        let hinge = cross3(n1, n2);
        if len3(hinge) < 1e-8 {
            let delta = dot3(sub3(b.origin, a.origin), n1);
            return Ok(Self::from_normal(add3(a.origin, scale3(n1, delta * 0.5)), n1));
        }
        let n = if flip { sub3(n1, n2) } else { add3(n1, n2) };
        if len3(n) < 1e-8 {
            return Err("the planes are opposite".into());
        }
        let dir = cross3(n1, hinge);
        if len3(dir) < 1e-12 {
            return Err("could not find where the two planes meet".into());
        }
        let dir = norm3(dir);
        let denom = dot3(n2, dir);
        if denom.abs() < 1e-12 {
            return Err("could not find where the two planes meet".into());
        }
        let t = dot3(n2, sub3(b.origin, a.origin)) / denom;
        Ok(Self::from_normal(add3(a.origin, scale3(dir, t)), n))
    }

    pub fn to_world_arr(&self, p: [f64; 2]) -> [f64; 3] {
        [
            self.origin[0] + self.x[0] * p[0] + self.y[0] * p[1],
            self.origin[1] + self.x[1] * p[0] + self.y[1] * p[1],
            self.origin[2] + self.x[2] * p[0] + self.y[2] * p[1],
        ]
    }

    pub fn to_world(&self, p: [f64; 2]) -> Pnt {
        let w = self.to_world_arr(p);
        Pnt::new(w[0], w[1], w[2])
    }

    pub fn dir_to_world(&self, d: [f64; 2]) -> [f64; 3] {
        [
            self.x[0] * d[0] + self.y[0] * d[1],
            self.x[1] * d[0] + self.y[1] * d[1],
            self.x[2] * d[0] + self.y[2] * d[1],
        ]
    }

    pub fn to_plane(&self, w: [f64; 3]) -> [f64; 2] {
        let d = sub3(w, self.origin);
        [dot3(d, self.x), dot3(d, self.y)]
    }

    pub fn transformed(&self, t: &Trsf) -> Self {
        let p0 = Pnt::new(self.origin[0], self.origin[1], self.origin[2]).transformed(t);
        let px = Pnt::new(
            self.origin[0] + self.x[0],
            self.origin[1] + self.x[1],
            self.origin[2] + self.x[2],
        )
        .transformed(t);
        let pn = Pnt::new(
            self.origin[0] + self.n[0],
            self.origin[1] + self.n[1],
            self.origin[2] + self.n[2],
        )
        .transformed(t);
        let origin = [p0.x(), p0.y(), p0.z()];
        let mut n = norm3([pn.x() - p0.x(), pn.y() - p0.y(), pn.z() - p0.z()]);
        if t.is_negative() {
            // Preserve outward normal orientation under reflection.
            n = scale3(n, -1.0);
        }
        let x_raw = [px.x() - p0.x(), px.y() - p0.y(), px.z() - p0.z()];
        let x_proj = sub3(x_raw, scale3(n, dot3(x_raw, n)));
        if len3(x_proj) > 1e-9 {
            let x = norm3(x_proj);
            let y = cross3(n, x);
            Self { origin, x, y, n }
        } else {
            Self::from_normal(origin, n)
        }
    }

    pub fn normal_dir(&self) -> Result<Dir, String> {
        Dir::new(self.n[0], self.n[1], self.n[2]).map_err(|e| format!("bad normal: {e:?}"))
    }

    pub fn x_dir(&self) -> Result<Dir, String> {
        Dir::new(self.x[0], self.x[1], self.x[2]).map_err(|e| format!("bad x dir: {e:?}"))
    }

    pub fn ax2_at(&self, center: [f64; 2]) -> Result<Ax2, String> {
        let p = self.to_world(center);
        Ax2::new(p, self.normal_dir()?, self.x_dir()?).map_err(|e| format!("bad ax2: {e:?}"))
    }

    pub fn plane_surface(&self) -> Result<HSurface, String> {
        let ax3 = Ax3::from_ax2(&self.ax2_at([0.0, 0.0])?);
        Ok(Arc::new(Surface::Plane(Plane::new(ax3))))
    }
}

type EndpointPair = (Option<[f64; 2]>, Option<[f64; 2]>);
/// A planar region face paired with `(face_edge, sketch_entity_id)` tags.
pub type TaggedFace = (Face, Vec<(Edge, String)>);
/// Built 3D ellipse plus its 2D local major/minor frame and radii.
type BuiltEllipse = (Elips, f64, [f64; 2], [f64; 2], f64);

/// Pre-solved 2D boundary segment from `gc-sketch::regions::Seg`.
#[derive(Clone, Debug)]
pub enum SolvedSeg {
    Line {
        a: [f64; 2],
        b: [f64; 2],
        entity: String,
    },
    Arc {
        a: [f64; 2],
        b: [f64; 2],
        center: [f64; 2],
        r: f64,
        ccw: bool,
        entity: String,
    },
    Ellipse {
        a: [f64; 2],
        b: [f64; 2],
        center: [f64; 2],
        major: [f64; 2],
        ratio: f64,
        ccw: bool,
        entity: String,
    },
    Spline {
        a: [f64; 2],
        b: [f64; 2],
        degree: usize,
        poles: Vec<[f64; 2]>,
        knots: Vec<f64>,
        u0: f64,
        u1: f64,
        entity: String,
    },
}

impl SolvedSeg {
    pub fn entity(&self) -> &str {
        match self {
            SolvedSeg::Line { entity, .. }
            | SolvedSeg::Arc { entity, .. }
            | SolvedSeg::Ellipse { entity, .. }
            | SolvedSeg::Spline { entity, .. } => entity.as_str(),
        }
    }
}

/// Pre-solved closed 2D sketch region from `gc-sketch::regions::Region`.
#[derive(Clone, Debug)]
pub struct SolvedRegion {
    pub id: String,
    pub area: f64,
    pub outer: Vec<SolvedSeg>,
    pub holes: Vec<Vec<SolvedSeg>>,
}

fn parse_v2(v: &Value) -> Option<[f64; 2]> {
    let arr = v.as_array()?;
    if arr.len() < 2 {
        return None;
    }
    let x = arr[0].as_f64()?;
    let y = arr[1].as_f64()?;
    if x.is_finite() && y.is_finite() {
        Some([x, y])
    } else {
        None
    }
}

fn parse_solved_seg(v: &Value) -> Option<SolvedSeg> {
    let ty = v.get("type")?.as_str()?;
    let a = parse_v2(v.get("a")?)?;
    let b = parse_v2(v.get("b")?)?;
    let entity = v.get("entity")?.as_str()?.to_string();
    match ty {
        "line" => Some(SolvedSeg::Line { a, b, entity }),
        "arc" => Some(SolvedSeg::Arc {
            a,
            b,
            center: parse_v2(v.get("center")?)?,
            r: v.get("r")?.as_f64()?,
            ccw: v.get("ccw")?.as_bool()?,
            entity,
        }),
        "ellipse" => Some(SolvedSeg::Ellipse {
            a,
            b,
            center: parse_v2(v.get("center")?)?,
            major: parse_v2(v.get("major")?)?,
            ratio: v.get("ratio")?.as_f64()?,
            ccw: v.get("ccw")?.as_bool()?,
            entity,
        }),
        "spline" => {
            let degree = v.get("degree")?.as_u64()? as usize;
            let poles: Vec<[f64; 2]> = v
                .get("poles")?
                .as_array()?
                .iter()
                .map(parse_v2)
                .collect::<Option<_>>()?;
            let knots: Vec<f64> = v
                .get("knots")?
                .as_array()?
                .iter()
                .map(Value::as_f64)
                .collect::<Option<_>>()?;
            let u0 = v.get("u0")?.as_f64()?;
            let u1 = v.get("u1")?.as_f64()?;
            Some(SolvedSeg::Spline {
                a,
                b,
                degree,
                poles,
                knots,
                u0,
                u1,
                entity,
            })
        }
        _ => None,
    }
}

fn parse_solved_region(v: &Value) -> Option<SolvedRegion> {
    let id = v.get("id")?.as_str()?.to_string();
    let area = v.get("area").and_then(Value::as_f64).unwrap_or(0.0);
    let outer: Vec<SolvedSeg> = v
        .get("outer")?
        .as_array()?
        .iter()
        .map(parse_solved_seg)
        .collect::<Option<_>>()?;
    if outer.is_empty() {
        return None;
    }
    let holes: Vec<Vec<SolvedSeg>> = match v.get("holes").and_then(Value::as_array) {
        Some(arr) => arr
            .iter()
            .map(|h| {
                h.as_array()?
                    .iter()
                    .map(parse_solved_seg)
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?,
        None => Vec::new(),
    };
    Some(SolvedRegion {
        id,
        area,
        outer,
        holes,
    })
}

/// Evaluated sketch entities stored in the evaluator's feature table.
#[derive(Clone, Debug)]
pub struct SketchData {
    pub id: String,
    pub frame: PlaneFrame,
    pub points: HashMap<String, [f64; 2]>,
    pub point_order: Vec<String>,
    pub edges: HashMap<String, Edge>,
    pub edge_order: Vec<String>,
    pub edge_endpoints: HashMap<String, EndpointPair>,
    pub edge_bboxes: HashMap<String, [f64; 4]>,
    /// All lines (including construction lines) for `sline:<sk>:<eid>` axis resolution.
    pub line_endpoints: HashMap<String, ([f64; 2], [f64; 2])>,
    /// Point IDs that are circle centers (used by `hole` on `feature:<sketch>`).
    pub circle_centers: Vec<String>,
    /// Point IDs referenced by any non-construction entity.
    pub used_by_solid_entity: HashSet<String>,
    pub construction: HashSet<String>,
    /// Optional pre-solved closed regions supplied by `gc-sketch` via `solved_sketches`.
    pub solved_regions: Vec<SolvedRegion>,
}

impl SketchData {
    pub fn from_feature_json(
        id: &str,
        params: &serde_json::Map<String, Value>,
        frame: PlaneFrame,
    ) -> Result<Self, String> {
        Self::from_feature_json_with_solved(id, params, frame, None)
    }

    pub fn from_feature_json_with_solved(
        id: &str,
        params: &serde_json::Map<String, Value>,
        frame: PlaneFrame,
        solved: Option<&Value>,
    ) -> Result<Self, String> {
        let construction: HashSet<String> = params
            .get("construction")
            .and_then(|v| v.get("v"))
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .filter_map(|x| x.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();

        let empty_geom = serde_json::json!({});
        let geom = match params.get("geometry").and_then(|v| v.get("v")) {
            Some(g) => g,
            None if solved.is_some() => &empty_geom,
            None => return Err(format!("sketch `{id}` missing geometry.v")),
        };

        let mut points = HashMap::new();
        let mut point_order = Vec::new();
        if let Some(pts) = geom.get("points").and_then(|v| v.as_array()) {
            for p in pts {
                let Some(pid) = p.get("id").and_then(|v| v.as_str()) else {
                    continue;
                };
                let (Some(x), Some(y)) = (
                    p.get("x").and_then(|v| v.as_f64()),
                    p.get("y").and_then(|v| v.as_f64()),
                ) else {
                    continue;
                };
                points.insert(pid.to_string(), [x, y]);
                point_order.push(pid.to_string());
            }
        }

        // Override point coordinates with pre-solved 2D positions from `gc-sketch` when supplied,
        // so `spoint:` holes, sketch lines, and raw entity fallback all see exact solved coordinates.
        // Accepts both object maps (`{"p1": [x, y]}` or `{"p1": {"x": x, "y": y}}`) and arrays
        // (`[{"id": "p1", "x": x, "y": y}]`).
        let mut solved_regions = Vec::new();
        if let Some(sv) = solved {
            if let Some(spoints) = sv.get("points") {
                if let Some(obj) = spoints.as_object() {
                    for (pid, xy_v) in obj {
                        let xy = parse_v2(xy_v).or_else(|| {
                            let x = xy_v.get("x").and_then(Value::as_f64)?;
                            let y = xy_v.get("y").and_then(Value::as_f64)?;
                            (x.is_finite() && y.is_finite()).then_some([x, y])
                        });
                        if let Some(xy) = xy {
                            if !points.contains_key(pid) {
                                point_order.push(pid.clone());
                            }
                            points.insert(pid.clone(), xy);
                        }
                    }
                } else if let Some(arr) = spoints.as_array() {
                    for p in arr {
                        let Some(pid) = p.get("id").and_then(Value::as_str) else {
                            continue;
                        };
                        let (Some(x), Some(y)) = (
                            p.get("x").and_then(Value::as_f64),
                            p.get("y").and_then(Value::as_f64),
                        ) else {
                            continue;
                        };
                        if x.is_finite() && y.is_finite() {
                            if !points.contains_key(pid) {
                                point_order.push(pid.to_string());
                            }
                            points.insert(pid.to_string(), [x, y]);
                        }
                    }
                }
            }
            if let Some(sregs) = sv.get("regions").and_then(Value::as_array) {
                for rv in sregs {
                    if let Some(reg) = parse_solved_region(rv) {
                        solved_regions.push(reg);
                    }
                }
            }
        }

        let mut edges = HashMap::new();
        let mut edge_order = Vec::new();
        let mut edge_endpoints = HashMap::new();
        let mut edge_bboxes = HashMap::new();
        let mut line_endpoints = HashMap::new();
        let mut circle_centers = Vec::new();
        let mut used_by_solid_entity = HashSet::new();

        if let Some(ents) = geom.get("entities").and_then(|v| v.as_array()) {
            for e in ents {
                let Some(eid) = e.get("id").and_then(|v| v.as_str()) else {
                    continue;
                };
                let ty = e.get("type").and_then(|v| v.as_str()).unwrap_or("");

                // Record construction lines for axis lookups before skipping.
                if ty == "line" {
                    if let (Some(p1id), Some(p2id)) = (
                        e.get("p1").and_then(|v| v.as_str()),
                        e.get("p2").and_then(|v| v.as_str()),
                    ) {
                        if let (Some(&p1), Some(&p2)) = (points.get(p1id), points.get(p2id)) {
                            line_endpoints.insert(eid.to_string(), (p1, p2));
                        }
                    }
                }
                if ty == "circle" {
                    if let Some(cid) = e.get("center").and_then(|v| v.as_str()) {
                        circle_centers.push(cid.to_string());
                    }
                }

                if construction.contains(eid) {
                    continue;
                }

                match ty {
                    "line" => {
                        let (Some(p1id), Some(p2id)) = (
                            e.get("p1").and_then(|v| v.as_str()),
                            e.get("p2").and_then(|v| v.as_str()),
                        ) else {
                            return Err(format!("sketch `{id}` line `{eid}` missing endpoints"));
                        };
                        let p1 = *points
                            .get(p1id)
                            .ok_or_else(|| format!("sketch `{id}` unknown point `{p1id}`"))?;
                        let p2 = *points
                            .get(p2id)
                            .ok_or_else(|| format!("sketch `{id}` unknown point `{p2id}`"))?;
                        used_by_solid_entity.insert(p1id.to_string());
                        used_by_solid_entity.insert(p2id.to_string());
                        let dx = p2[0] - p1[0];
                        let dy = p2[1] - p1[1];
                        if dx.hypot(dy) < 1e-7 {
                            continue;
                        }
                        let w1 = frame.to_world(p1);
                        let w2 = frame.to_world(p2);
                        let me = MakeEdge::from_points(&w1, &w2)
                            .map_err(|err| format!("line `{eid}`: {err}"))?;
                        let edge = me
                            .edge()
                            .map_err(|err| format!("line `{eid}`: {err}"))?
                            .clone();
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        edge_endpoints.insert(eid.to_string(), (Some(p1), Some(p2)));
                        edge_bboxes.insert(
                            eid.to_string(),
                            [p1[0].min(p2[0]), p1[1].min(p2[1]), p1[0].max(p2[0]), p1[1].max(p2[1])],
                        );
                    }
                    "circle" => {
                        let Some(cid) = e.get("center").and_then(|v| v.as_str()) else {
                            return Err(format!("sketch `{id}` circle `{eid}` missing center"));
                        };
                        let r = e
                            .get("r")
                            .and_then(|v| v.as_f64())
                            .ok_or_else(|| format!("circle `{eid}` missing r"))?;
                        let c2 = *points
                            .get(cid)
                            .ok_or_else(|| format!("sketch `{id}` unknown point `{cid}`"))?;
                        let ax2 = frame.ax2_at(c2)?;
                        let circ =
                            Circ::new(ax2, r).map_err(|err| format!("circle `{eid}`: {err:?}"))?;
                        let hc = MakeEdge::circle(&circ);
                        let me =
                            MakeEdge::curve(&hc).map_err(|err| format!("circle `{eid}`: {err}"))?;
                        let edge = me
                            .edge()
                            .map_err(|err| format!("circle `{eid}`: {err}"))?
                            .clone();
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        edge_endpoints.insert(eid.to_string(), (None, None));
                        edge_bboxes.insert(
                            eid.to_string(),
                            [c2[0] - r, c2[1] - r, c2[0] + r, c2[1] + r],
                        );
                    }
                    "arc" => {
                        // Support both GraphiCAD native (`start`/`end`, always CCW) and legacy (`p1`/`p2` + optional `ccw`).
                        let cid = e
                            .get("center")
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| format!("sketch `{id}` arc `{eid}` missing center"))?;
                        let p1id = e
                            .get("start")
                            .or_else(|| e.get("p1"))
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| {
                                format!("sketch `{id}` arc `{eid}` missing start/p1")
                            })?;
                        let p2id = e
                            .get("end")
                            .or_else(|| e.get("p2"))
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| format!("sketch `{id}` arc `{eid}` missing end/p2"))?;
                        let c2 = *points
                            .get(cid)
                            .ok_or_else(|| format!("unknown point `{cid}`"))?;
                        let p1 = *points
                            .get(p1id)
                            .ok_or_else(|| format!("unknown point `{p1id}`"))?;
                        let p2 = *points
                            .get(p2id)
                            .ok_or_else(|| format!("unknown point `{p2id}`"))?;
                        used_by_solid_entity.insert(p1id.to_string());
                        used_by_solid_entity.insert(p2id.to_string());
                        let r1 = (p1[0] - c2[0]).hypot(p1[1] - c2[1]);
                        let r2 = (p2[0] - c2[0]).hypot(p2[1] - c2[1]);
                        let r = 0.5 * (r1 + r2);
                        if r < 1e-7 {
                            continue;
                        }
                        let a1 = (p1[1] - c2[1]).atan2(p1[0] - c2[0]);
                        let mut a2 = (p2[1] - c2[1]).atan2(p2[0] - c2[0]);
                        let ccw = e.get("ccw").and_then(|v| v.as_bool()).unwrap_or(true);
                        if ccw {
                            while a2 <= a1 + 1e-12 {
                                a2 += TAU;
                            }
                        } else {
                            while a2 >= a1 - 1e-12 {
                                a2 -= TAU;
                            }
                        }
                        let (u1, u2) = if ccw { (a1, a2) } else { (a2, a1) };
                        let ax2 = frame.ax2_at(c2)?;
                        let circ =
                            Circ::new(ax2, r).map_err(|err| format!("arc `{eid}`: {err:?}"))?;
                        let hc = MakeEdge::circle(&circ);
                        let me = MakeEdge::curve_params(&hc, u1, u2)
                            .map_err(|err| format!("arc `{eid}`: {err}"))?;
                        let mut edge = me
                            .edge()
                            .map_err(|err| format!("arc `{eid}`: {err}"))?
                            .clone();
                        if !ccw {
                            edge = edge.reversed();
                        }
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        let full = (p1[0] - p2[0]).hypot(p1[1] - p2[1]) < 1e-9;
                        if full {
                            edge_endpoints.insert(eid.to_string(), (None, None));
                        } else {
                            edge_endpoints.insert(eid.to_string(), (Some(p1), Some(p2)));
                        }
                        edge_bboxes.insert(
                            eid.to_string(),
                            [c2[0] - r, c2[1] - r, c2[0] + r, c2[1] + r],
                        );
                    }
                    "ellipse" => {
                        let cid = e
                            .get("center")
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| format!("sketch `{id}` ellipse `{eid}` missing center"))?;
                        let mid = e
                            .get("major")
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| format!("sketch `{id}` ellipse `{eid}` missing major"))?;
                        let ratio = e
                            .get("ratio")
                            .and_then(|v| v.as_f64())
                            .ok_or_else(|| format!("sketch `{id}` ellipse `{eid}` missing ratio"))?;
                        let c2 = *points
                            .get(cid)
                            .ok_or_else(|| format!("unknown point `{cid}`"))?;
                        let m2 = *points
                            .get(mid)
                            .ok_or_else(|| format!("unknown point `{mid}`"))?;
                        let (elips, maj_r, _ex, _ey, _min_r) =
                            build_gp_elips(&frame, c2, m2, ratio)
                                .map_err(|err| format!("ellipse `{eid}`: {err}"))?;
                        let hc = MakeEdge::ellipse(&elips);
                        let me = MakeEdge::curve(&hc)
                            .map_err(|err| format!("ellipse `{eid}`: {err}"))?;
                        let edge = me
                            .edge()
                            .map_err(|err| format!("ellipse `{eid}`: {err}"))?
                            .clone();
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        edge_endpoints.insert(eid.to_string(), (None, None));
                        edge_bboxes.insert(
                            eid.to_string(),
                            [c2[0] - maj_r, c2[1] - maj_r, c2[0] + maj_r, c2[1] + maj_r],
                        );
                    }
                    "elliptical_arc" => {
                        let cid = e
                            .get("center")
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| {
                                format!("sketch `{id}` elliptical_arc `{eid}` missing center")
                            })?;
                        let mid = e
                            .get("major")
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| {
                                format!("sketch `{id}` elliptical_arc `{eid}` missing major")
                            })?;
                        let ratio = e
                            .get("ratio")
                            .and_then(|v| v.as_f64())
                            .ok_or_else(|| {
                                format!("sketch `{id}` elliptical_arc `{eid}` missing ratio")
                            })?;
                        let p1id = e
                            .get("start")
                            .or_else(|| e.get("p1"))
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| {
                                format!("sketch `{id}` elliptical_arc `{eid}` missing start/p1")
                            })?;
                        let p2id = e
                            .get("end")
                            .or_else(|| e.get("p2"))
                            .and_then(|v| v.as_str())
                            .ok_or_else(|| {
                                format!("sketch `{id}` elliptical_arc `{eid}` missing end/p2")
                            })?;
                        let c2 = *points
                            .get(cid)
                            .ok_or_else(|| format!("unknown point `{cid}`"))?;
                        let m2 = *points
                            .get(mid)
                            .ok_or_else(|| format!("unknown point `{mid}`"))?;
                        let p1 = *points
                            .get(p1id)
                            .ok_or_else(|| format!("unknown point `{p1id}`"))?;
                        let p2 = *points
                            .get(p2id)
                            .ok_or_else(|| format!("unknown point `{p2id}`"))?;
                        used_by_solid_entity.insert(p1id.to_string());
                        used_by_solid_entity.insert(p2id.to_string());
                        let (elips, maj_r, ex, ey, min_r) =
                            build_gp_elips(&frame, c2, m2, ratio)
                                .map_err(|err| format!("elliptical_arc `{eid}`: {err}"))?;
                        let param_of = |q: [f64; 2]| -> f64 {
                            let d = [q[0] - c2[0], q[1] - c2[1]];
                            let u = (d[0] * ex[0] + d[1] * ex[1]) / maj_r.max(1e-12);
                            let v = (d[0] * ey[0] + d[1] * ey[1]) / min_r.max(1e-12);
                            v.atan2(u)
                        };
                        let t1 = param_of(p1);
                        let mut t2 = param_of(p2);
                        let ccw = e.get("ccw").and_then(|v| v.as_bool()).unwrap_or(true);
                        if ccw {
                            while t2 <= t1 + 1e-12 {
                                t2 += TAU;
                            }
                        } else {
                            while t2 >= t1 - 1e-12 {
                                t2 -= TAU;
                            }
                        }
                        let (u1, u2) = if ccw { (t1, t2) } else { (t2, t1) };
                        let hc = MakeEdge::ellipse(&elips);
                        let me = MakeEdge::curve_params(&hc, u1, u2)
                            .map_err(|err| format!("elliptical_arc `{eid}`: {err}"))?;
                        let mut edge = me
                            .edge()
                            .map_err(|err| format!("elliptical_arc `{eid}`: {err}"))?
                            .clone();
                        if !ccw {
                            edge = edge.reversed();
                        }
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        edge_endpoints.insert(eid.to_string(), (Some(p1), Some(p2)));
                        edge_bboxes.insert(
                            eid.to_string(),
                            [c2[0] - maj_r, c2[1] - maj_r, c2[0] + maj_r, c2[1] + maj_r],
                        );
                    }
                    "spline" => {
                        let Some(pids) = e.get("points").and_then(|v| v.as_array()) else {
                            return Err(format!("sketch `{id}` spline `{eid}` missing points"));
                        };
                        let mut pts3 = Vec::with_capacity(pids.len());
                        let mut pts2: Vec<[f64; 2]> = Vec::with_capacity(pids.len());
                        for pid_v in pids {
                            let Some(pid) = pid_v.as_str() else { continue };
                            let p2 = *points.get(pid).ok_or_else(|| {
                                format!("sketch `{id}` unknown spline point `{pid}`")
                            })?;
                            used_by_solid_entity.insert(pid.to_string());
                            if let Some(&prev) = pts2.last() {
                                if (p2[0] - prev[0]).hypot(p2[1] - prev[1]) < 1e-9 {
                                    continue;
                                }
                            }
                            pts2.push(p2);
                            pts3.push(frame.to_world(p2));
                        }
                        if pts3.len() < 2 {
                            return Err(format!(
                                "sketch `{id}` spline `{eid}` needs >= 2 distinct points"
                            ));
                        }
                        let interpolate = e
                            .get("interpolate")
                            .and_then(|v| v.as_bool())
                            .unwrap_or(false);
                        let degree = e
                            .get("degree")
                            .and_then(|v| v.as_u64())
                            .map(|d| d as usize)
                            .unwrap_or(3);
                        let edge = if pts3.len() == 2 {
                            let me = MakeEdge::from_points(&pts3[0], &pts3[1])
                                .map_err(|err| format!("spline `{eid}` 2pt: {err}"))?;
                            me.edge()
                                .map_err(|err| format!("spline `{eid}`: {err}"))?
                                .clone()
                        } else if interpolate {
                            let mut interp = GeomApiInterpolate::new(&pts3, false, 1e-6)
                                .map_err(|err| format!("spline `{eid}` init: {err:?}"))?;
                            interp
                                .perform()
                                .map_err(|err| format!("spline `{eid}` perform: {err:?}"))?;
                            let bsp = interp
                                .curve()
                                .map_err(|err| format!("spline `{eid}` curve: {err:?}"))?;
                            let hc: HCurve = Arc::new(Curve::BSpline(bsp));
                            let me = MakeEdge::curve(&hc)
                                .map_err(|err| format!("spline `{eid}` edge: {err}"))?;
                            me.edge()
                                .map_err(|err| format!("spline `{eid}`: {err}"))?
                                .clone()
                        } else {
                            // Control-polygon clamped uniform BSpline.
                            let n = pts3.len();
                            let deg = degree.min(n - 1).max(1);
                            let m = n - deg + 1;
                            let knots: Vec<f64> = if m <= 1 {
                                vec![0.0, 1.0]
                            } else {
                                (0..m).map(|i| i as f64 / (m - 1) as f64).collect()
                            };
                            let mut mults = vec![1i32; knots.len()];
                            mults[0] = (deg + 1) as i32;
                            *mults.last_mut().unwrap() = (deg + 1) as i32;
                            let bsp = BSplineCurve::new(pts3.clone(), knots, mults, deg as i32, false)
                                .map_err(|err| format!("spline `{eid}` bspline: {err:?}"))?;
                            let hc: HCurve = Arc::new(Curve::BSpline(bsp));
                            let me = MakeEdge::curve(&hc)
                                .map_err(|err| format!("spline `{eid}` edge: {err}"))?;
                            me.edge()
                                .map_err(|err| format!("spline `{eid}`: {err}"))?
                                .clone()
                        };
                        edges.insert(eid.to_string(), edge);
                        edge_order.push(eid.to_string());
                        let (first2, last2) = (pts2[0], *pts2.last().unwrap());
                        if (first2[0] - last2[0]).hypot(first2[1] - last2[1]) < SNAP {
                            edge_endpoints.insert(eid.to_string(), (None, None));
                        } else {
                            edge_endpoints.insert(eid.to_string(), (Some(first2), Some(last2)));
                        }
                        let mut bb = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                        for p in &pts2 {
                            bb[0] = bb[0].min(p[0]);
                            bb[1] = bb[1].min(p[1]);
                            bb[2] = bb[2].max(p[0]);
                            bb[3] = bb[3].max(p[1]);
                        }
                        edge_bboxes.insert(eid.to_string(), bb);
                    }
                    other => {
                        return Err(format!("sketch `{id}` unsupported entity type `{other}`"));
                    }
                }
            }
        }

        Ok(Self {
            id: id.to_string(),
            frame,
            points,
            point_order,
            edges,
            edge_order,
            edge_endpoints,
            edge_bboxes,
            line_endpoints,
            circle_centers,
            used_by_solid_entity,
            construction,
            solved_regions,
        })
    }

    /// World-space axis `(point, unit_dir)` of a sketch line (solid or construction).
    pub fn line_axis(&self, entity_id: &str) -> Option<([f64; 3], [f64; 3])> {
        let &(a, b) = self.line_endpoints.get(entity_id)?;
        let dir = self.frame.dir_to_world([b[0] - a[0], b[1] - a[1]]);
        if len3(dir) < 1e-12 {
            return None;
        }
        Some((self.frame.to_world_arr(a), norm3(dir)))
    }

    /// Candidate hole locations when a `hole` feature references a whole sketch (`feature:<sk>`).
    /// Prefers standalone points and circle centers; falls back to all points in the sketch.
    pub fn hole_points(&self) -> Vec<(String, [f64; 2])> {
        let mut out = Vec::new();
        let mut seen = HashSet::new();
        for pid in &self.point_order {
            let is_free = !self.used_by_solid_entity.contains(pid);
            let is_cc = self.circle_centers.contains(pid);
            if (is_free || is_cc) && seen.insert(pid.clone()) {
                if let Some(&xy) = self.points.get(pid) {
                    out.push((pid.clone(), xy));
                }
            }
        }
        if out.is_empty() {
            for pid in &self.point_order {
                if let Some(&xy) = self.points.get(pid) {
                    out.push((pid.clone(), xy));
                }
            }
        }
        out
    }

    /// Build a planar face from a list of edge IDs (as encoded in `region:<sk>:<e1+e2+...>`).
    pub fn build_region_face(&self, edge_ids: &[&str]) -> Result<Face, String> {
        self.build_region_face_on_frame(edge_ids, self.frame)
    }

    /// Build a planar face on a shifted frame (used for symmetric extrudes).
    pub fn build_region_face_on_frame(
        &self,
        edge_ids: &[&str],
        frame: PlaneFrame,
    ) -> Result<Face, String> {
        let spec = edge_ids.join("+");
        self.build_region_spec_on_frame(&spec, frame).map(|(f, _)| f)
    }

    /// Build a planar face from a full GraphiCAD region spec such as:
    /// - `l1+l2+l3+l4`
    /// - `od-id`
    /// - `l1+l2+l3+l4-c1+c2#2`
    ///
    /// Checks pre-solved `gc-sketch` regions first (by exact `id` match), falling back to raw
    /// entity parsing if no pre-solved region matches or if any pre-solved segment fails.
    ///
    /// Returns `(Face, Vec<(Edge, entity_id)>)` where the edge list carries the exact
    /// edges placed into the face so callers can name extruded side faces `{fid}.side.{eid}`.
    pub fn build_region_spec_on_frame(
        &self,
        region_spec: &str,
        frame: PlaneFrame,
    ) -> Result<TaggedFace, String> {
        if let Some(reg) = self.find_solved_region(region_spec) {
            if let Ok(tf) = self.build_solved_region_on_frame(reg, frame) {
                return Ok(tf);
            }
        }

        let (outer_ids, hole_ids) = parse_region_spec(region_spec);
        if outer_ids.is_empty() {
            return Err(format!(
                "sketch `{}` region `{region_spec}` has no outer edges",
                self.id
            ));
        }

        let shift_loc = compute_shift_location(&self.frame, &frame);
        let select_edges = |ids: &[&str]| -> Result<Vec<(Edge, String)>, String> {
            let mut out = Vec::new();
            for &eid in ids {
                if let Some(edge) = self.edges.get(eid) {
                    let e = if let Some(loc) = &shift_loc {
                        let s = edge.as_shape().moved(loc);
                        Edge::try_from(s)
                            .map_err(|_| format!("moved edge cast failed for `{eid}`"))?
                    } else {
                        edge.clone()
                    };
                    out.push((e, eid.to_string()));
                } else if !self.construction.contains(eid) {
                    return Err(format!("sketch `{}` missing region edge `{eid}`", self.id));
                }
            }
            Ok(out)
        };

        let outer_pairs = select_edges(&outer_ids)?;
        if outer_pairs.is_empty() {
            return Err(format!("sketch `{}` region has no edges", self.id));
        }
        let outer_edges: Vec<Edge> = outer_pairs.iter().map(|(e, _)| e.clone()).collect();
        let outer_wire = build_closed_wire(&outer_edges)?;
        let surf = frame.plane_surface()?;
        let mut mf = MakeFace::surface_wire(&surf, &outer_wire, true)
            .map_err(|e| format!("MakeFace on sketch `{}`: {e}", self.id))?;

        let mut tagged_edges = outer_pairs;

        if !hole_ids.is_empty() {
            let hole_loops = self.partition_edge_ids_into_loops(&hole_ids)?;
            for hloop in hole_loops {
                let hpairs = select_edges(&hloop)?;
                if hpairs.is_empty() {
                    continue;
                }
                let hedges: Vec<Edge> = hpairs.iter().map(|(e, _)| e.clone()).collect();
                let hwire = build_closed_wire(&hedges)?;
                let cw_hole = orient_hole_wire(&surf, &hwire)?;
                mf.add(&cw_hole)
                    .map_err(|e| format!("MakeFace add hole on sketch `{}`: {e}", self.id))?;
                tagged_edges.extend(hpairs);
            }
        }

        let face = mf
            .face_result()
            .map_err(|e| format!("MakeFace result on sketch `{}`: {e}", self.id))?
            .clone();

        let actual_tags = match_face_edge_tags(&face, tagged_edges);
        Ok((face, actual_tags))
    }

    /// Resolve a region spec against pre-solved `gc-sketch` regions, matching:
    /// 1. Exact `id` match
    /// 2. Normalized `(sorted outer, sorted hole, disambiguator)` match
    /// 3. Unique normalized `(sorted outer, sorted hole)` match
    /// 4. Unique closest Jaccard >= 0.6 entity-set match (matching `gc-features::sketch::closest_region`)
    fn find_solved_region(&self, region_spec: &str) -> Option<&SolvedRegion> {
        if self.solved_regions.is_empty() {
            return None;
        }
        if let Some(reg) = self.solved_regions.iter().find(|r| r.id == region_spec) {
            return Some(reg);
        }
        fn split_disambig(s: &str) -> (&str, Option<&str>) {
            match s.rsplit_once('#') {
                Some((base, suf)) if !suf.is_empty() && suf.chars().all(|c| c.is_ascii_digit()) => {
                    (base, Some(suf))
                }
                _ => (s, None),
            }
        }
        let norm_key = |spec: &str| -> (Vec<String>, Vec<String>) {
            let (o, h) = parse_region_spec(spec);
            let mut ov: Vec<String> = o.into_iter().map(str::to_string).collect();
            let mut hv: Vec<String> = h.into_iter().map(str::to_string).collect();
            ov.sort();
            hv.sort();
            (ov, hv)
        };
        let (_, want_dis) = split_disambig(region_spec);
        let want_key = norm_key(region_spec);
        if want_dis.is_some() {
            let exact_dis: Vec<&SolvedRegion> = self
                .solved_regions
                .iter()
                .filter(|r| {
                    let (_, rd) = split_disambig(&r.id);
                    rd == want_dis && norm_key(&r.id) == want_key
                })
                .collect();
            if exact_dis.len() == 1 {
                return Some(exact_dis[0]);
            }
        }
        let key_matches: Vec<&SolvedRegion> = self
            .solved_regions
            .iter()
            .filter(|r| norm_key(&r.id) == want_key)
            .collect();
        if key_matches.len() == 1 {
            return Some(key_matches[0]);
        }

        // Jaccard >= 0.6 fallback matching `gc-features::sketch::closest_region`.
        let entity_set = |spec: &str| -> HashSet<String> {
            let (o, h) = parse_region_spec(spec);
            o.into_iter().chain(h).map(str::to_string).collect()
        };
        let want_set = entity_set(region_spec);
        if want_set.is_empty() {
            return None;
        }
        let mut scored: Vec<(f64, &SolvedRegion)> = self
            .solved_regions
            .iter()
            .map(|r| {
                let rset = entity_set(&r.id);
                let common = want_set.intersection(&rset).count() as f64;
                let total = want_set.union(&rset).count() as f64;
                let score = if total > 0.0 { common / total } else { 0.0 };
                (score, r)
            })
            .collect();
        scored.sort_by(|a, b| b.0.total_cmp(&a.0));
        match scored.as_slice() {
            [(best, r), rest @ ..]
                if *best >= 0.6 && rest.first().is_none_or(|(next, _)| best - next > 1e-9) =>
            {
                Some(*r)
            }
            _ => None,
        }
    }

    /// Build a planar face directly from a pre-solved `SolvedRegion` (`outer` + `holes` segments).
    fn build_solved_region_on_frame(
        &self,
        reg: &SolvedRegion,
        frame: PlaneFrame,
    ) -> Result<TaggedFace, String> {
        // Keep 2-half-arc circle/ellipse loops split (matching `reg.holes` below):
        // downstream `occt-fillet`'s 3-face `build_cylinder_rim` fast path fails on
        // `MakePrism` single-edge circles and inverts top chamfers when cylinder axis
        // points `-dir`, whereas 4-face cylinders route cleanly through `general_builder`,
        // `extract_planar_circle` handles multi-arc circles for draft extrudes, and
        // `resolve_blend_edges` expands single-edge rim refs across coaxial split halves.
        let outer_pairs = build_solved_loop_edges(&reg.outer, &frame, false)?;
        if outer_pairs.is_empty() {
            return Err(format!(
                "sketch `{}` solved region `{}` has no valid outer edges",
                self.id, reg.id
            ));
        }

        let outer_edges: Vec<Edge> = outer_pairs.iter().map(|(e, _)| e.clone()).collect();
        let outer_wire = build_ordered_closed_wire(&outer_edges)?;
        let surf = frame.plane_surface()?;
        let mut mf = MakeFace::surface_wire(&surf, &outer_wire, true)
            .map_err(|e| format!("MakeFace on solved region `{}`: {e}", reg.id))?;

        let mut tagged_edges = outer_pairs;
        for hole_segs in &reg.holes {
            // Keep 2-half-arc hole loops split so downstream `occt-offset` prismatic shell
            // builders avoid single-edge periodic cylinder seams on inner cavities.
            let hpairs = build_solved_loop_edges(hole_segs, &frame, false)?;
            if hpairs.is_empty() {
                continue;
            }
            let hedges: Vec<Edge> = hpairs.iter().map(|(e, _)| e.clone()).collect();
            let hwire = build_ordered_closed_wire(&hedges)?;
            let cw_hole = orient_hole_wire(&surf, &hwire)?;
            mf.add(&cw_hole)
                .map_err(|e| format!("MakeFace add hole on solved region `{}`: {e}", reg.id))?;
            tagged_edges.extend(hpairs);
        }

        let face = mf
            .face_result()
            .map_err(|e| format!("MakeFace result on solved region `{}`: {e}", reg.id))?
            .clone();

        let actual_tags = match_face_edge_tags(&face, tagged_edges);
        Ok((face, actual_tags))
    }

    /// Build all closed region faces from the sketch's non-construction edges, automatically
    /// nesting inner loops as holes inside enclosing outer loops.
    ///
    /// Uses pre-solved `gc-sketch` regions directly when present (falling back to raw entity
    /// parsing if any region fails to build).
    pub fn build_all_regions_on_frame(
        &self,
        frame: PlaneFrame,
    ) -> Result<Vec<TaggedFace>, String> {
        if !self.solved_regions.is_empty() {
            let mut solved_faces = Vec::with_capacity(self.solved_regions.len());
            let mut all_ok = true;
            for reg in &self.solved_regions {
                match self.build_solved_region_on_frame(reg, frame) {
                    Ok(tf) => solved_faces.push(tf),
                    Err(_) => {
                        all_ok = false;
                        break;
                    }
                }
            }
            if all_ok && !solved_faces.is_empty() {
                return Ok(solved_faces);
            }
        }
        let all_ids: Vec<&str> = self.edge_order.iter().map(String::as_str).collect();
        if all_ids.is_empty() {
            return Err(format!("sketch `{}` has no non-construction edges", self.id));
        }
        let loops = self.partition_edge_ids_into_loops(&all_ids)?;
        if loops.is_empty() {
            return Err(format!("sketch `{}` has no closed loops", self.id));
        }
        if loops.len() == 1 {
            let spec = loops[0].join("+");
            return Ok(vec![self.build_region_spec_on_frame(&spec, frame)?]);
        }

        // Compute 2D bounding box and bbox area for each loop to detect nesting.
        let loop_bbs: Vec<[f64; 4]> = loops
            .iter()
            .map(|lp| {
                let mut bb = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                for &eid in lp {
                    if let Some(eb) = self.edge_bboxes.get(eid) {
                        bb[0] = bb[0].min(eb[0]);
                        bb[1] = bb[1].min(eb[1]);
                        bb[2] = bb[2].max(eb[2]);
                        bb[3] = bb[3].max(eb[3]);
                    }
                }
                bb
            })
            .collect();
        let bb_area = |b: [f64; 4]| (b[2] - b[0]).max(0.0) * (b[3] - b[1]).max(0.0);
        let contains = |outer: [f64; 4], inner: [f64; 4]| {
            outer[0] <= inner[0] - 1e-6
                && outer[1] <= inner[1] - 1e-6
                && outer[2] >= inner[2] + 1e-6
                && outer[3] >= inner[3] + 1e-6
        };

        // For each loop, find its smallest strictly enclosing parent loop.
        let mut parent: Vec<Option<usize>> = vec![None; loops.len()];
        for i in 0..loops.len() {
            let mut best: Option<(usize, f64)> = None;
            for j in 0..loops.len() {
                if i != j && contains(loop_bbs[j], loop_bbs[i]) {
                    let a = bb_area(loop_bbs[j]);
                    if best.is_none_or(|(_, ba)| a < ba) {
                        best = Some((j, a));
                    }
                }
            }
            parent[i] = best.map(|(j, _)| j);
        }

        // Group direct children (holes) under even-depth loops (outer boundaries).
        let depth = |mut i: usize| -> usize {
            let mut d = 0;
            while let Some(p) = parent[i] {
                d += 1;
                i = p;
                if d > loops.len() {
                    break;
                }
            }
            d
        };

        let mut results = Vec::new();
        for i in 0..loops.len() {
            if depth(i) % 2 != 0 {
                continue;
            }
            let mut spec = loops[i].join("+");
            let mut holes: Vec<&str> = Vec::new();
            for (j, &p) in parent.iter().enumerate() {
                if p == Some(i) {
                    holes.extend(loops[j].iter().copied());
                }
            }
            if !holes.is_empty() {
                spec.push('-');
                spec.push_str(&holes.join("+"));
            }
            results.push(self.build_region_spec_on_frame(&spec, frame)?);
        }
        Ok(results)
    }

    /// Fallback: build a face from all non-construction edges in the sketch.
    pub fn build_default_face(&self) -> Result<Face, String> {
        self.build_all_regions_on_frame(self.frame)?
            .into_iter()
            .next()
            .map(|(f, _)| f)
            .ok_or_else(|| format!("sketch `{}` has no closed regions", self.id))
    }

    /// Partition a set of edge IDs into connected closed loops (handling both
    /// self-closed curves like circles/ellipses and chains of lines/arcs/splines).
    fn partition_edge_ids_into_loops<'a>(&self, edge_ids: &[&'a str]) -> Result<Vec<Vec<&'a str>>, String> {
        let mut loops: Vec<Vec<&'a str>> = Vec::new();
        let mut open: Vec<(&'a str, [f64; 2], [f64; 2])> = Vec::new();

        for &eid in edge_ids {
            if !self.edges.contains_key(eid) {
                if self.construction.contains(eid) {
                    continue;
                }
                return Err(format!("sketch `{}` missing region edge `{eid}`", self.id));
            }
            match self.edge_endpoints.get(eid) {
                Some((Some(a), Some(b))) if dist2(*a, *b) >= SNAP => {
                    open.push((eid, *a, *b));
                }
                _ => {
                    // Self-closed edge (circle, ellipse, closed spline)
                    loops.push(vec![eid]);
                }
            }
        }

        while !open.is_empty() {
            let (first_id, start_pt, mut cur_end) = open.remove(0);
            let mut chain = vec![first_id];
            let mut cur_start = start_pt;
            loop {
                if chain.len() > 1 && dist2(cur_start, cur_end) <= SNAP {
                    break;
                }
                // Find closest unused edge connecting to cur_end (or cur_start).
                let mut best_end: Option<(usize, bool, f64)> = None;
                for (idx, &(_, a, b)) in open.iter().enumerate() {
                    let da = dist2(cur_end, a);
                    if da <= SNAP && best_end.is_none_or(|(_, _, bd)| da < bd) {
                        best_end = Some((idx, false, da));
                    }
                    let db = dist2(cur_end, b);
                    if db <= SNAP && best_end.is_none_or(|(_, _, bd)| db < bd) {
                        best_end = Some((idx, true, db));
                    }
                }
                if let Some((idx, rev, _)) = best_end {
                    let (eid, a, b) = open.remove(idx);
                    chain.push(eid);
                    cur_end = if rev { a } else { b };
                    continue;
                }
                // Try prepending to cur_start.
                let mut best_start: Option<(usize, bool, f64)> = None;
                for (idx, &(_, a, b)) in open.iter().enumerate() {
                    let db = dist2(cur_start, b);
                    if db <= SNAP && best_start.is_none_or(|(_, _, bd)| db < bd) {
                        best_start = Some((idx, false, db));
                    }
                    let da = dist2(cur_start, a);
                    if da <= SNAP && best_start.is_none_or(|(_, _, bd)| da < bd) {
                        best_start = Some((idx, true, da));
                    }
                }
                if let Some((idx, rev, _)) = best_start {
                    let (eid, a, b) = open.remove(idx);
                    chain.insert(0, eid);
                    cur_start = if rev { b } else { a };
                    continue;
                }
                break;
            }
            loops.push(chain);
        }

        Ok(loops)
    }
}

/// Parse a GraphiCAD region specification `outer1+outer2-hole1+hole2#2` into
/// `(outer_edge_ids, hole_edge_ids)`, stripping `#N` disambiguators.
pub fn parse_region_spec(spec: &str) -> (Vec<&str>, Vec<&str>) {
    fn collect_unique<'a>(raw: &'a str, seps: &[char]) -> Vec<&'a str> {
        let mut out = Vec::new();
        for tok in raw.split(seps) {
            let clean = tok.split('#').next().unwrap_or(tok).trim();
            if !clean.is_empty() && !out.contains(&clean) {
                out.push(clean);
            }
        }
        out
    }
    if let Some((outer_raw, holes_raw)) = spec.split_once('-') {
        (
            collect_unique(outer_raw, &['+']),
            collect_unique(holes_raw, &['+', '-']),
        )
    } else {
        (collect_unique(spec, &['+']), Vec::new())
    }
}

/// Convert a closed loop of pre-solved `SolvedSeg` segments into 3D edges on `frame`.
///
/// Matches `gc-features/src/regen.rs::region_face`: full circles and ellipses come out of
/// `gc-sketch` region detection as two half-segments of the same entity; merge them back into
/// a single clean closed curve so downstream extrudes, drafts, and shells get a single face.
fn build_solved_loop_edges(
    segs: &[SolvedSeg],
    frame: &PlaneFrame,
    merge_full_conics: bool,
) -> Result<Vec<(Edge, String)>, String> {
    if merge_full_conics && segs.len() == 2 && segs[0].entity() == segs[1].entity() {
        match (&segs[0], &segs[1]) {
            (
                SolvedSeg::Arc {
                    center: c0,
                    r: r0,
                    ccw: ccw0,
                    entity,
                    ..
                },
                SolvedSeg::Arc {
                    center: c1, r: r1, ..
                },
            ) if dist2(*c0, *c1) <= 1e-5 && (r0 - r1).abs() <= 1e-5 && *r0 >= 1e-7 => {
                let ax2 = frame.ax2_at(*c0)?;
                let circ = Circ::new(ax2, *r0)
                    .map_err(|err| format!("solved merged circle `{entity}`: {err:?}"))?;
                let hc = MakeEdge::circle(&circ);
                let me = MakeEdge::curve(&hc)
                    .map_err(|err| format!("solved merged circle `{entity}`: {err}"))?;
                let mut edge = me
                    .edge()
                    .map_err(|err| format!("solved merged circle `{entity}`: {err}"))?
                    .clone();
                if !*ccw0 {
                    edge = edge.reversed();
                }
                return Ok(vec![(edge, entity.clone())]);
            }
            (
                SolvedSeg::Ellipse {
                    center: c0,
                    major: m0,
                    ratio: rat0,
                    ccw: ccw0,
                    entity,
                    ..
                },
                SolvedSeg::Ellipse {
                    center: c1,
                    ratio: rat1,
                    ..
                },
            ) if dist2(*c0, *c1) <= 1e-5 && (rat0 - rat1).abs() <= 1e-5 => {
                let m2 = [c0[0] + m0[0], c0[1] + m0[1]];
                let (elips, _, _, _, _) = build_gp_elips(frame, *c0, m2, *rat0)
                    .map_err(|err| format!("solved merged ellipse `{entity}`: {err}"))?;
                let hc = MakeEdge::ellipse(&elips);
                let me = MakeEdge::curve(&hc)
                    .map_err(|err| format!("solved merged ellipse `{entity}`: {err}"))?;
                let mut edge = me
                    .edge()
                    .map_err(|err| format!("solved merged ellipse `{entity}`: {err}"))?
                    .clone();
                if !*ccw0 {
                    edge = edge.reversed();
                }
                return Ok(vec![(edge, entity.clone())]);
            }
            _ => {}
        }
    }
    let mut pairs = Vec::with_capacity(segs.len());
    for seg in segs {
        if let Some(pair) = build_solved_seg_edge(seg, frame)? {
            pairs.push(pair);
        }
    }
    Ok(pairs)
}

/// Build a closed `Wire` from edges already in sequential cyclic order (e.g. `gc-sketch`
/// half-edge walk output), falling back to unordered `build_closed_wire` if any consecutive
/// junction exceeds `SNAP`.
fn build_ordered_closed_wire(edges: &[Edge]) -> Result<Wire, String> {
    if edges.len() <= 1 {
        return build_closed_wire(edges);
    }
    let n = edges.len();
    let mut consecutive_ok = true;
    for i in 0..n {
        let (_, v_end) = top_exp::vertices(&edges[i], true);
        let (v_start, _) = top_exp::vertices(&edges[(i + 1) % n], true);
        if !v_end.is_same(&v_start) && bt::pnt(&v_end).distance(&bt::pnt(&v_start)) > SNAP {
            consecutive_ok = false;
            break;
        }
    }
    if !consecutive_ok {
        return build_closed_wire(edges);
    }

    let builder = Builder;
    for i in 0..n {
        let (_, v_end) = top_exp::vertices(&edges[i], true);
        let (v_start, _) = top_exp::vertices(&edges[(i + 1) % n], true);
        if !v_end.is_same(&v_start) {
            let d = bt::pnt(&v_end).distance(&bt::pnt(&v_start));
            let max_tol = bt::tolerance_vertex(&v_end).max(bt::tolerance_vertex(&v_start));
            if d >= max_tol && d <= SNAP {
                let needed = d * 1.1 + 1e-6;
                let _ = builder.update_vertex_tol(&v_end, needed);
                let _ = builder.update_vertex_tol(&v_start, needed);
            }
        }
    }
    let mut mw = MakeWire::new();
    for e in edges {
        if mw.add_edge(e).is_err() || !mw.is_done() {
            return build_closed_wire(edges);
        }
    }
    let w = mw
        .wire()
        .map_err(|e| format!("MakeWire ordered wire: {e}"))?
        .clone();
    if !bt::is_closed(w.as_shape()) {
        let (v_start, v_end) = top_exp::wire_vertices(&w);
        if v_start.is_same(&v_end) || bt::pnt(&v_start).distance(&bt::pnt(&v_end)) <= SNAP {
            w.as_shape().set_closed(true);
        }
    }
    Ok(w)
}

/// Convert a single pre-solved 2D `SolvedSeg` into a 3D `Edge` on `frame`, paired with its
/// originating sketch entity ID. Returns `Ok(None)` for degenerate zero-length segments.
fn build_solved_seg_edge(
    seg: &SolvedSeg,
    frame: &PlaneFrame,
) -> Result<Option<(Edge, String)>, String> {
    match seg {
        SolvedSeg::Line { a, b, entity } => {
            if dist2(*a, *b) < 1e-9 {
                return Ok(None);
            }
            let w1 = frame.to_world(*a);
            let w2 = frame.to_world(*b);
            let me = MakeEdge::from_points(&w1, &w2)
                .map_err(|err| format!("solved line `{entity}`: {err}"))?;
            let edge = me
                .edge()
                .map_err(|err| format!("solved line `{entity}`: {err}"))?
                .clone();
            Ok(Some((edge, entity.clone())))
        }
        SolvedSeg::Arc {
            a,
            b,
            center,
            r,
            ccw,
            entity,
        } => {
            if *r < 1e-7 || !r.is_finite() {
                return Err(format!("solved arc `{entity}` invalid radius {r}"));
            }
            let ax2 = frame.ax2_at(*center)?;
            let circ =
                Circ::new(ax2, *r).map_err(|err| format!("solved arc `{entity}`: {err:?}"))?;
            let hc = MakeEdge::circle(&circ);
            let mut edge = if dist2(*a, *b) < 1e-7 {
                // Full circle segment (`a == b`).
                let me = MakeEdge::curve(&hc)
                    .map_err(|err| format!("solved full arc `{entity}`: {err}"))?;
                me.edge()
                    .map_err(|err| format!("solved full arc `{entity}`: {err}"))?
                    .clone()
            } else {
                let a0 = (a[1] - center[1]).atan2(a[0] - center[0]);
                let mut a1 = (b[1] - center[1]).atan2(b[0] - center[0]);
                if *ccw {
                    while a1 <= a0 + 1e-12 {
                        a1 += TAU;
                    }
                } else {
                    while a1 >= a0 - 1e-12 {
                        a1 -= TAU;
                    }
                }
                let (u1, u2) = if *ccw { (a0, a1) } else { (a1, a0) };
                let me = MakeEdge::curve_params(&hc, u1, u2)
                    .map_err(|err| format!("solved arc `{entity}`: {err}"))?;
                me.edge()
                    .map_err(|err| format!("solved arc `{entity}`: {err}"))?
                    .clone()
            };
            if !*ccw {
                edge = edge.reversed();
            }
            Ok(Some((edge, entity.clone())))
        }
        SolvedSeg::Ellipse {
            a,
            b,
            center,
            major,
            ratio,
            ccw,
            entity,
        } => {
            let m2 = [center[0] + major[0], center[1] + major[1]];
            let (elips, maj_r, ex, ey, min_r) = build_gp_elips(frame, *center, m2, *ratio)
                .map_err(|err| format!("solved ellipse `{entity}`: {err}"))?;
            let hc = MakeEdge::ellipse(&elips);
            let mut edge = if dist2(*a, *b) < 1e-7 {
                // Full ellipse segment (`a == b`).
                let me = MakeEdge::curve(&hc)
                    .map_err(|err| format!("solved full ellipse `{entity}`: {err}"))?;
                me.edge()
                    .map_err(|err| format!("solved full ellipse `{entity}`: {err}"))?
                    .clone()
            } else {
                let param_of = |q: [f64; 2]| -> f64 {
                    let d = [q[0] - center[0], q[1] - center[1]];
                    let u = (d[0] * ex[0] + d[1] * ex[1]) / maj_r.max(1e-12);
                    let v = (d[0] * ey[0] + d[1] * ey[1]) / min_r.max(1e-12);
                    v.atan2(u)
                };
                let t0 = param_of(*a);
                let mut t1 = param_of(*b);
                if *ccw {
                    while t1 <= t0 + 1e-12 {
                        t1 += TAU;
                    }
                } else {
                    while t1 >= t0 - 1e-12 {
                        t1 -= TAU;
                    }
                }
                let (u1, u2) = if *ccw { (t0, t1) } else { (t1, t0) };
                let me = MakeEdge::curve_params(&hc, u1, u2)
                    .map_err(|err| format!("solved ellipse `{entity}`: {err}"))?;
                me.edge()
                    .map_err(|err| format!("solved ellipse `{entity}`: {err}"))?
                    .clone()
            };
            if !*ccw {
                edge = edge.reversed();
            }
            Ok(Some((edge, entity.clone())))
        }
        SolvedSeg::Spline {
            degree,
            poles,
            knots,
            u0,
            u1,
            entity,
            ..
        } => {
            if poles.len() < 2 {
                return Err(format!("solved spline `{entity}` needs >= 2 poles"));
            }
            let poles3: Vec<Pnt> = poles.iter().map(|&p| frame.to_world(p)).collect();
            // Convert flat clamped knot vector (`poles.len() + degree + 1`) to unique knots + multiplicities.
            let mut uknots: Vec<f64> = Vec::new();
            let mut mults: Vec<i32> = Vec::new();
            for &k in knots {
                if let Some(&last) = uknots.last() {
                    if (k - last).abs() <= 1e-12 {
                        *mults.last_mut().unwrap() += 1;
                        continue;
                    }
                }
                uknots.push(k);
                mults.push(1);
            }
            let bsp = BSplineCurve::new(poles3, uknots, mults, *degree as i32, false)
                .map_err(|err| format!("solved spline `{entity}` bspline: {err:?}"))?;
            let (raw_p0, raw_p1, rev) = if *u0 <= *u1 {
                (*u0, *u1, false)
            } else {
                (*u1, *u0, true)
            };
            let p0 = raw_p0.max(bsp.first_parameter());
            let p1 = raw_p1.min(bsp.last_parameter());
            if p1 <= p0 + 1e-12 {
                return Ok(None);
            }
            let hc: HCurve = Arc::new(Curve::BSpline(bsp));
            let me = MakeEdge::curve_params(&hc, p0, p1)
                .map_err(|err| format!("solved spline `{entity}` edge: {err}"))?;
            let mut edge = me
                .edge()
                .map_err(|err| format!("solved spline `{entity}`: {err}"))?
                .clone();
            if rev {
                edge = edge.reversed();
            }
            Ok(Some((edge, entity.clone())))
        }
    }
}

/// Map the actual `Edge` TShapes inside `face` (which `MakeWire`/`MakeFace` may have copied)
/// back to their sketch entity IDs so `MakePrism::generated()` / `MakeRevol::generated()`
/// finds every side face.
fn match_face_edge_tags(face: &Face, tagged_edges: Vec<(Edge, String)>) -> Vec<(Edge, String)> {
    let edge_mid = |e: &Edge| -> Pnt {
        if let Ok((Some(c), f, l)) = bt::curve_transformed(e) {
            if f.is_finite() && l.is_finite() {
                if let Ok(p) = c.d0(0.5 * (f + l)) {
                    return p;
                }
            }
        }
        let (v1, v2) = top_exp::vertices(e, false);
        let (p1, p2) = (bt::pnt(&v1), bt::pnt(&v2));
        Pnt::new(
            0.5 * (p1.x() + p2.x()),
            0.5 * (p1.y() + p2.y()),
            0.5 * (p1.z() + p2.z()),
        )
    };
    let tag_mids: Vec<(Edge, Pnt, String)> = tagged_edges
        .into_iter()
        .map(|(e, eid)| {
            let m = edge_mid(&e);
            (e, m, eid)
        })
        .collect();
    let mut fm = occt_topo::IndexedMapOfShape::new();
    top_exp::map_shapes(face.as_shape(), occt_topo::ShapeEnum::Edge, &mut fm);
    let mut actual_tags: Vec<(Edge, String)> = Vec::with_capacity(fm.extent());
    for i in 1..=fm.extent() {
        let fe = Edge::from_shape_unchecked(fm.find_key(i).clone());
        if let Some((_, _, eid)) = tag_mids.iter().find(|(oe, _, _)| fe.is_same(oe.as_shape())) {
            actual_tags.push((fe, eid.clone()));
            continue;
        }
        let m = edge_mid(&fe);
        if let Some((_, _, eid)) = tag_mids
            .iter()
            .min_by(|(_, ma, _), (_, mb, _)| m.distance(ma).total_cmp(&m.distance(mb)))
        {
            actual_tags.push((fe, eid.clone()));
        }
    }
    actual_tags
}

/// Build an OCCT `gp_Elips` from GraphiCAD `(center, major_point, ratio)`.
/// Handles `ratio > 1.0` cleanly by rotating the major axis by +90° in the sketch plane.
fn build_gp_elips(
    frame: &PlaneFrame,
    c2: [f64; 2],
    m2: [f64; 2],
    ratio: f64,
) -> Result<BuiltEllipse, String> {
    let a_vec = [m2[0] - c2[0], m2[1] - c2[1]];
    let r_a = a_vec[0].hypot(a_vec[1]);
    if r_a < 1e-7 {
        return Err("zero major radius".into());
    }
    let r_b = r_a * ratio.abs();
    if r_b < 1e-7 {
        return Err("zero minor radius".into());
    }
    let ux = [a_vec[0] / r_a, a_vec[1] / r_a];
    let uy = [-ux[1], ux[0]];
    let (maj_r, min_r, ex, ey) = if r_a >= r_b {
        (r_a, r_b, ux, uy)
    } else {
        // Minor is longer than major: swap so gp_Elips has major >= minor.
        (r_b, r_a, uy, [-ux[0], -ux[1]])
    };
    let ex_w = frame.dir_to_world(ex);
    let x_dir = Dir::new(ex_w[0], ex_w[1], ex_w[2]).map_err(|e| format!("bad ellipse x: {e:?}"))?;
    let ax2 = Ax2::new(frame.to_world(c2), frame.normal_dir()?, x_dir)
        .map_err(|e| format!("bad ellipse ax2: {e:?}"))?;
    let elips = Elips::new(ax2, maj_r, min_r).map_err(|e| format!("Elips::new: {e:?}"))?;
    Ok((elips, maj_r, ex, ey, min_r))
}

fn compute_shift_location(base: &PlaneFrame, target: &PlaneFrame) -> Option<Location> {
    let dx = target.origin[0] - base.origin[0];
    let dy = target.origin[1] - base.origin[1];
    let dz = target.origin[2] - base.origin[2];
    if dx.abs() > 1e-12 || dy.abs() > 1e-12 || dz.abs() > 1e-12 {
        let mut trsf = Trsf::new();
        trsf.set_translation(&Vec3::new(dx, dy, dz));
        Some(Location::new(&trsf))
    } else {
        None
    }
}

/// Orient a hole wire to be clockwise (opposite to the CCW outer wire) on planar `surf`.
fn orient_hole_wire(surf: &HSurface, wire: &Wire) -> Result<Wire, String> {
    let mf = MakeFace::surface_wire(surf, wire, true)
        .map_err(|e| format!("hole orientation probe failed: {e}"))?;
    let probe_face = mf
        .face_result()
        .map_err(|e| format!("hole orientation probe face: {e}"))?;
    // The single wire child of `probe_face` is guaranteed CCW (bounding the interior).
    // Reversing it yields a guaranteed CW hole wire.
    let exp = top_exp::Explorer::find(probe_face.as_shape(), occt_topo::ShapeEnum::Wire);
    if exp.more() {
        let ccw_wire = Wire::try_from(exp.current().clone())
            .map_err(|_| "hole wire cast failed".to_string())?;
        Ok(ccw_wire.reversed())
    } else {
        Ok(wire.reversed())
    }
}

/// Build a closed `Wire` from unordered / arbitrarily oriented edges, tolerating
/// small sketch-solver endpoint gaps up to `SNAP` (2e-3 mm).
pub fn build_closed_wire(edges: &[Edge]) -> Result<Wire, String> {
    if edges.is_empty() {
        return Err("build_closed_wire called with 0 edges".into());
    }
    if edges.len() == 1 {
        let mut mw = MakeWire::new();
        mw.add_edge(&edges[0])
            .map_err(|e| format!("MakeWire single edge: {e}"))?;
        return Ok(mw
            .wire()
            .map_err(|e| format!("MakeWire single wire: {e}"))?
            .clone());
    }

    // Order edges into a connected chain by matching 3D vertex endpoints within SNAP.
    let edge_pts = |e: &Edge| -> (Pnt, Pnt) {
        let (v1, v2) = top_exp::vertices(e, true);
        (bt::pnt(&v1), bt::pnt(&v2))
    };

    let mut remaining: Vec<Edge> = edges.to_vec();
    let first = remaining.remove(0);
    let (mut head_pt, mut tail_pt) = edge_pts(&first);
    let mut ordered = vec![first];

    while !remaining.is_empty() {
        // Try appending to tail_pt.
        let mut best_tail: Option<(usize, bool, f64)> = None;
        for (i, e) in remaining.iter().enumerate() {
            let (p1, p2) = edge_pts(e);
            let d1 = tail_pt.distance(&p1);
            if d1 <= SNAP && best_tail.is_none_or(|(_, _, bd)| d1 < bd) {
                best_tail = Some((i, false, d1));
            }
            let d2 = tail_pt.distance(&p2);
            if d2 <= SNAP && best_tail.is_none_or(|(_, _, bd)| d2 < bd) {
                best_tail = Some((i, true, d2));
            }
        }
        if let Some((idx, rev, _)) = best_tail {
            let mut e = remaining.remove(idx);
            if rev {
                e = e.reversed();
            }
            let (_, p2) = edge_pts(&e);
            tail_pt = p2;
            ordered.push(e);
            continue;
        }
        // Try prepending to head_pt.
        let mut best_head: Option<(usize, bool, f64)> = None;
        for (i, e) in remaining.iter().enumerate() {
            let (p1, p2) = edge_pts(e);
            let d2 = head_pt.distance(&p2);
            if d2 <= SNAP && best_head.is_none_or(|(_, _, bd)| d2 < bd) {
                best_head = Some((i, false, d2));
            }
            let d1 = head_pt.distance(&p1);
            if d1 <= SNAP && best_head.is_none_or(|(_, _, bd)| d1 < bd) {
                best_head = Some((i, true, d1));
            }
        }
        if let Some((idx, rev, _)) = best_head {
            let mut e = remaining.remove(idx);
            if rev {
                e = e.reversed();
            }
            let (p1, _) = edge_pts(&e);
            head_pt = p1;
            ordered.insert(0, e);
            continue;
        }
        // No edge within SNAP — append the rest and let MakeWire report if disconnected.
        ordered.extend(remaining);
        break;
    }

    // Bump vertex tolerances across small junction gaps (up to SNAP) so MakeWire merges them cleanly.
    let builder = Builder;
    let n = ordered.len();
    for i in 0..n {
        let (_, v_end) = top_exp::vertices(&ordered[i], true);
        let (v_start, _) = top_exp::vertices(&ordered[(i + 1) % n], true);
        if !v_end.is_same(&v_start) {
            let d = bt::pnt(&v_end).distance(&bt::pnt(&v_start));
            let max_tol = bt::tolerance_vertex(&v_end).max(bt::tolerance_vertex(&v_start));
            if d >= max_tol && d <= SNAP {
                let needed = d * 1.1 + 1e-6;
                let _ = builder.update_vertex_tol(&v_end, needed);
                let _ = builder.update_vertex_tol(&v_start, needed);
            }
        }
    }

    let mut mw = MakeWire::new();
    let mut pending = ordered;
    let first = pending.remove(0);
    mw.add_edge(&first)
        .map_err(|e| format!("MakeWire add first edge: {e}"))?;
    let mut passes = 0;
    while !pending.is_empty() && passes < edges.len() + 2 {
        passes += 1;
        let mut next_pending = Vec::new();
        let mut progressed = false;
        for e in pending {
            if mw.add_edge(&e).is_ok() && mw.is_done() {
                progressed = true;
            } else {
                let er = e.reversed();
                if mw.add_edge(&er).is_ok() && mw.is_done() {
                    progressed = true;
                } else {
                    next_pending.push(e);
                }
            }
        }
        pending = next_pending;
        if !progressed {
            break;
        }
    }
    if !pending.is_empty() {
        return Err(format!(
            "MakeWire left {} disconnected edge(s)",
            pending.len()
        ));
    }
    let w = mw.wire().map_err(|e| format!("MakeWire wire: {e}"))?.clone();
    // Ensure closed flag is set when endpoints match within SNAP so MakeFace::surface_wire
    // always runs `check_inside()` and never leaves a clockwise outer wire inverted.
    if !bt::is_closed(w.as_shape()) {
        let (v_start, v_end) = top_exp::wire_vertices(&w);
        if v_start.is_same(&v_end) || bt::pnt(&v_start).distance(&bt::pnt(&v_end)) <= SNAP {
            w.as_shape().set_closed(true);
        }
    }
    Ok(w)
}

/// Build an open or closed continuous `Wire` from unordered 3D edges (e.g. a `sweep`/`pipe` path),
/// starting at a degree-1 endpoint when open so edge traversal order is monotonic start-to-end.
pub fn build_path_wire(edges: &[Edge]) -> Result<Wire, String> {
    if edges.is_empty() {
        return Err("build_path_wire called with 0 edges".into());
    }
    if edges.len() == 1 {
        let mut mw = MakeWire::new();
        mw.add_edge(&edges[0])
            .map_err(|e| format!("MakeWire path single edge: {e}"))?;
        return Ok(mw
            .wire()
            .map_err(|e| format!("MakeWire path single wire: {e}"))?
            .clone());
    }

    let edge_pts = |e: &Edge| -> (Pnt, Pnt) {
        let (v1, v2) = top_exp::vertices(e, true);
        (bt::pnt(&v1), bt::pnt(&v2))
    };

    // Find an edge with a degree-1 (free) endpoint so open chains start at an actual end.
    let pts: Vec<(Pnt, Pnt)> = edges.iter().map(edge_pts).collect();
    let degree_at = |p: &Pnt| -> usize {
        pts.iter()
            .map(|(a, b)| usize::from(p.distance(a) <= SNAP) + usize::from(p.distance(b) <= SNAP))
            .sum()
    };
    let mut start_idx = 0usize;
    let mut start_rev = false;
    for (i, (a, b)) in pts.iter().enumerate() {
        if degree_at(a) == 1 {
            start_idx = i;
            start_rev = false;
            break;
        }
        if degree_at(b) == 1 {
            start_idx = i;
            start_rev = true;
            break;
        }
    }

    let mut remaining: Vec<Edge> = edges.to_vec();
    let mut first = remaining.remove(start_idx);
    if start_rev {
        first = first.reversed();
    }
    let (mut head_pt, mut tail_pt) = edge_pts(&first);
    let mut ordered = vec![first];

    while !remaining.is_empty() {
        let mut best_tail: Option<(usize, bool, f64)> = None;
        for (i, e) in remaining.iter().enumerate() {
            let (p1, p2) = edge_pts(e);
            let d1 = tail_pt.distance(&p1);
            if d1 <= SNAP && best_tail.is_none_or(|(_, _, bd)| d1 < bd) {
                best_tail = Some((i, false, d1));
            }
            let d2 = tail_pt.distance(&p2);
            if d2 <= SNAP && best_tail.is_none_or(|(_, _, bd)| d2 < bd) {
                best_tail = Some((i, true, d2));
            }
        }
        if let Some((idx, rev, _)) = best_tail {
            let mut e = remaining.remove(idx);
            if rev {
                e = e.reversed();
            }
            let (_, p2) = edge_pts(&e);
            tail_pt = p2;
            ordered.push(e);
            continue;
        }
        let mut best_head: Option<(usize, bool, f64)> = None;
        for (i, e) in remaining.iter().enumerate() {
            let (p1, p2) = edge_pts(e);
            let d2 = head_pt.distance(&p2);
            if d2 <= SNAP && best_head.is_none_or(|(_, _, bd)| d2 < bd) {
                best_head = Some((i, false, d2));
            }
            let d1 = head_pt.distance(&p1);
            if d1 <= SNAP && best_head.is_none_or(|(_, _, bd)| d1 < bd) {
                best_head = Some((i, true, d1));
            }
        }
        if let Some((idx, rev, _)) = best_head {
            let mut e = remaining.remove(idx);
            if rev {
                e = e.reversed();
            }
            let (p1, _) = edge_pts(&e);
            head_pt = p1;
            ordered.insert(0, e);
            continue;
        }
        return Err(format!(
            "path edges are disconnected ({} remaining)",
            remaining.len()
        ));
    }

    // Bump vertex tolerances across tiny gaps <= SNAP so MakeWire stitches them cleanly.
    let builder = Builder;
    for i in 0..ordered.len().saturating_sub(1) {
        let (_, v_end) = top_exp::vertices(&ordered[i], true);
        let (v_start, _) = top_exp::vertices(&ordered[i + 1], true);
        if !v_end.is_same(&v_start) {
            let d = bt::pnt(&v_end).distance(&bt::pnt(&v_start));
            let max_tol = bt::tolerance_vertex(&v_end).max(bt::tolerance_vertex(&v_start));
            if d >= max_tol && d <= SNAP {
                let needed = d * 1.1 + 1e-6;
                let _ = builder.update_vertex_tol(&v_end, needed);
                let _ = builder.update_vertex_tol(&v_start, needed);
            }
        }
    }

    let mut mw = MakeWire::new();
    for e in &ordered {
        if mw.add_edge(e).is_err() || !mw.is_done() {
            let er = e.reversed();
            mw.add_edge(&er)
                .map_err(|err| format!("MakeWire path add_edge: {err}"))?;
        }
    }
    Ok(mw
        .wire()
        .map_err(|e| format!("MakeWire path wire: {e}"))?
        .clone())
}

// ---------------------------------------------------------------- 2D planar wire offset & thin walls

/// Extract ordered edges of a closed wire in traversal order (respecting edge orientation).
fn wire_ordered_edges(wire: &Wire) -> Vec<Edge> {
    let mut raw = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(wire.as_shape(), true, true);
    while it.more() {
        if let Ok(e) = Edge::try_from(it.value().clone()) {
            raw.push(e);
        }
        it.next();
    }
    if raw.len() <= 1 {
        return raw;
    }
    // Ensure edges are chained tail-to-head.
    let edge_pts = |e: &Edge| -> (Pnt, Pnt) {
        let (v1, v2) = top_exp::vertices(e, true);
        (bt::pnt(&v1), bt::pnt(&v2))
    };
    let mut remaining = raw;
    let first = remaining.remove(0);
    let (_, mut tail) = edge_pts(&first);
    let mut ordered = vec![first];
    while !remaining.is_empty() {
        let mut best: Option<(usize, bool, f64)> = None;
        for (i, e) in remaining.iter().enumerate() {
            let (p1, p2) = edge_pts(e);
            let d1 = tail.distance(&p1);
            if best.is_none_or(|(_, _, bd)| d1 < bd) {
                best = Some((i, false, d1));
            }
            let d2 = tail.distance(&p2);
            if best.is_none_or(|(_, _, bd)| d2 < bd) {
                best = Some((i, true, d2));
            }
        }
        let Some((idx, rev, _)) = best else { break };
        let mut e = remaining.remove(idx);
        if rev {
            e = e.reversed();
        }
        tail = edge_pts(&e).1;
        ordered.push(e);
    }
    ordered
}

/// If `wire` consists of a full circle (either 1 closed circular edge or 2+ collinear concentric
/// circular arcs summing to `2π`) on `frame`, returns `Some((center_2d, radius))`.
pub fn extract_planar_circle(wire: &Wire, frame: &PlaneFrame) -> Option<([f64; 2], f64)> {
    let edges = wire_ordered_edges(wire);
    if edges.is_empty() {
        return None;
    }
    if edges.len() == 1 {
        let (Some(c), f, l) = bt::curve_transformed(&edges[0]).ok()? else {
            return None;
        };
        if (l - f).abs() < TAU - 1e-4 {
            return None;
        }
        if let Curve::Circle(circ) = c.as_ref() {
            let loc = circ.location();
            let c2 = frame.to_plane([loc.x(), loc.y(), loc.z()]);
            return Some((c2, circ.radius()));
        }
        return None;
    }
    let mut ref_c2: Option<[f64; 2]> = None;
    let mut ref_r = 0.0_f64;
    let mut total_ang = 0.0_f64;
    for e in &edges {
        let (Some(c), f, l) = bt::curve_transformed(e).ok()? else {
            return None;
        };
        let Curve::Circle(circ) = c.as_ref() else {
            return None;
        };
        let loc = circ.location();
        let c2 = frame.to_plane([loc.x(), loc.y(), loc.z()]);
        let r = circ.radius();
        if let Some(rc) = ref_c2 {
            if dist2(rc, c2) > 1e-4 || (r - ref_r).abs() > 1e-4 {
                return None;
            }
        } else {
            ref_c2 = Some(c2);
            ref_r = r;
        }
        total_ang += (l - f).abs();
    }
    if (total_ang - TAU).abs() < 1e-3 {
        ref_c2.map(|c2| (c2, ref_r))
    } else {
        None
    }
}

/// Build a single-edge full circle `Wire` centered at `c2` with radius `r` on `frame` (CCW).
pub fn build_circle_wire_on_frame(
    frame: &PlaneFrame,
    c2: [f64; 2],
    r: f64,
) -> Result<(Wire, Edge), String> {
    if r <= 1e-6 || !r.is_finite() {
        return Err(format!("invalid circle radius {r}"));
    }
    let ax2 = frame.ax2_at(c2)?;
    let circ = Circ::new(ax2, r).map_err(|e| format!("Circ::new: {e:?}"))?;
    let hc = MakeEdge::circle(&circ);
    let me = MakeEdge::curve(&hc).map_err(|e| format!("MakeEdge circle: {e}"))?;
    let edge = me.edge().map_err(|e| format!("circle edge: {e}"))?.clone();
    let wire = build_closed_wire(std::slice::from_ref(&edge))?;
    Ok((wire, edge))
}

fn signed_area_2d(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let p = pts[i];
        let q = pts[(i + 1) % n];
        a += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * a
}

fn seg2_cross(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn segments_intersect_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    let d1 = seg2_cross(c, d, a);
    let d2 = seg2_cross(c, d, b);
    let d3 = seg2_cross(a, b, c);
    let d4 = seg2_cross(a, b, d);
    ((d1 > 1e-9 && d2 < -1e-9) || (d1 < -1e-9 && d2 > 1e-9))
        && ((d3 > 1e-9 && d4 < -1e-9) || (d3 < -1e-9 && d4 > 1e-9))
}

/// Compute exact 2D miter offset of a closed CCW polygon `pts` by `delta`
/// (`delta > 0` outward, `delta < 0` inward). Rejects collapsed or self-intersecting results.
pub fn offset_polygon_2d(pts_in: &[[f64; 2]], delta: f64) -> Result<Vec<[f64; 2]>, String> {
    if pts_in.len() < 3 {
        return Err("polygon needs at least 3 vertices".into());
    }
    let mut pts: Vec<[f64; 2]> = pts_in.to_vec();
    let orig_ccw = signed_area_2d(&pts) >= 0.0;
    if !orig_ccw {
        pts.reverse();
    }
    let n = pts.len();
    if delta.abs() < 1e-12 {
        return Ok(pts);
    }

    // Offset line (q0, unit_t) for each CCW edge: outward normal is right-hand (t_y, -t_x).
    let mut lines: Vec<([f64; 2], [f64; 2], [f64; 2])> = Vec::with_capacity(n);
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        let l = dx.hypot(dy);
        if l < 1e-8 {
            return Err("degenerate zero-length polygon edge".into());
        }
        let t = [dx / l, dy / l];
        let n_out = [t[1], -t[0]];
        let q0 = [a[0] + delta * n_out[0], a[1] + delta * n_out[1]];
        lines.push((q0, t, n_out));
    }

    let mut out = Vec::with_capacity(n);
    let max_miter = 25.0 * delta.abs() + 1e-2;
    for i in 0..n {
        let (q_prev, t_prev, _) = lines[(i + n - 1) % n];
        let (q_cur, t_cur, n_cur) = lines[i];
        let det = t_prev[0] * t_cur[1] - t_prev[1] * t_cur[0];
        let v = if det.abs() < 1e-8 {
            [pts[i][0] + delta * n_cur[0], pts[i][1] + delta * n_cur[1]]
        } else {
            let rhs = [q_cur[0] - q_prev[0], q_cur[1] - q_prev[1]];
            let s = (rhs[0] * t_cur[1] - rhs[1] * t_cur[0]) / det;
            [q_prev[0] + s * t_prev[0], q_prev[1] + s * t_prev[1]]
        };
        if !v[0].is_finite() || !v[1].is_finite() || dist2(v, pts[i]) > max_miter {
            return Err("polygon offset miter spike / collapse".into());
        }
        out.push(v);
    }

    // Validate positive area, no edge reversal, and no non-adjacent self-intersections.
    if signed_area_2d(&out) <= 1e-6 {
        return Err("polygon offset collapsed to non-positive area".into());
    }
    for i in 0..n {
        let oa = pts[i];
        let ob = pts[(i + 1) % n];
        let na = out[i];
        let nb = out[(i + 1) % n];
        let od = [ob[0] - oa[0], ob[1] - oa[1]];
        let nd = [nb[0] - na[0], nb[1] - na[1]];
        if od[0] * nd[0] + od[1] * nd[1] <= 1e-7 {
            return Err("polygon offset inverted an edge".into());
        }
    }
    for i in 0..n {
        let a = out[i];
        let b = out[(i + 1) % n];
        for j in (i + 2)..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            if segments_intersect_2d(a, b, out[j], out[(j + 1) % n]) {
                return Err("polygon offset self-intersects".into());
            }
        }
    }

    Ok(out)
}

/// Build a closed polygonal `Wire` on `frame` from 2D vertices `pts` (in order).
pub fn build_polygon_wire_on_frame(
    frame: &PlaneFrame,
    pts: &[[f64; 2]],
) -> Result<(Wire, Vec<Edge>), String> {
    if pts.len() < 3 {
        return Err("polygon wire requires at least 3 vertices".into());
    }
    let mut edges = Vec::with_capacity(pts.len());
    for i in 0..pts.len() {
        let p1 = frame.to_world(pts[i]);
        let p2 = frame.to_world(pts[(i + 1) % pts.len()]);
        if p1.distance(&p2) < 1e-7 {
            return Err("degenerate edge in polygon wire".into());
        }
        let me = MakeEdge::from_points(&p1, &p2)
            .map_err(|e| format!("polygon edge {i}: {e}"))?;
        edges.push(
            me.edge()
                .map_err(|e| format!("polygon edge {i}: {e}"))?
                .clone(),
        );
    }
    let wire = build_closed_wire(&edges)?;
    Ok((wire, edges))
}

/// Offset a closed planar `wire` (currently supporting full circles, all-line polygons, and
/// tangent line+arc closed loops) from `src_frame` onto `dst_frame` by `delta`
/// (`delta > 0` outward, `delta < 0` inward). Always outputs a CCW wire on `dst_frame`.
pub fn offset_planar_wire(
    wire: &Wire,
    src_frame: &PlaneFrame,
    dst_frame: &PlaneFrame,
    delta: f64,
) -> Result<(Wire, Vec<Edge>), String> {
    // 1. Single full circle
    if let Some((c2, r)) = extract_planar_circle(wire, src_frame) {
        let r_new = r + delta;
        if r_new <= 1e-6 {
            return Err(format!("circle offset collapsed (r={r}, delta={delta})"));
        }
        let (w, e) = build_circle_wire_on_frame(dst_frame, c2, r_new)?;
        return Ok((w, vec![e]));
    }

    let edges = wire_ordered_edges(wire);
    if edges.is_empty() {
        return Err("empty wire cannot be offset".into());
    }

    // 2. Check if all edges are straight lines -> exact polygon miter offset.
    let mut all_lines = true;
    let mut poly_pts: Vec<[f64; 2]> = Vec::with_capacity(edges.len());
    for e in &edges {
        let Ok((Some(c), _, _)) = bt::curve_transformed(e) else {
            all_lines = false;
            break;
        };
        if !matches!(c.as_ref(), Curve::Line(_)) {
            all_lines = false;
            break;
        }
        let (v1, _) = top_exp::vertices(e, true);
        let p = bt::pnt(&v1);
        let p2 = src_frame.to_plane([p.x(), p.y(), p.z()]);
        if poly_pts.last().is_none_or(|&prev| dist2(prev, p2) > 1e-7) {
            poly_pts.push(p2);
        }
    }
    if all_lines && poly_pts.len() >= 3 {
        let off_pts = offset_polygon_2d(&poly_pts, delta)?;
        return build_polygon_wire_on_frame(dst_frame, &off_pts);
    }

    // 3. Tangent Line + Circular Arc closed loop (e.g. rounded rectangle / slot).
    #[derive(Clone, Debug)]
    enum Seg2 {
        Line { a: [f64; 2], b: [f64; 2] },
        Arc { c: [f64; 2], r: f64, a0: f64, a1: f64, ccw: bool },
    }
    let mut segs: Vec<Seg2> = Vec::with_capacity(edges.len());
    for e in &edges {
        let Ok((Some(c), f, l)) = bt::curve_transformed(e) else {
            return Err("unsupported curve in planar offset".into());
        };
        let rev = e.orientation() == occt_topo::Orientation::Reversed;
        let (t0, t1) = if rev { (l, f) } else { (f, l) };
        let p0 = c.d0(t0).map_err(|_| "curve d0 failed")?;
        let p1 = c.d0(t1).map_err(|_| "curve d0 failed")?;
        let a = src_frame.to_plane([p0.x(), p0.y(), p0.z()]);
        let b = src_frame.to_plane([p1.x(), p1.y(), p1.z()]);
        match c.as_ref() {
            Curve::Line(_) => segs.push(Seg2::Line { a, b }),
            Curve::Circle(circ) => {
                let loc = circ.location();
                let c2 = src_frame.to_plane([loc.x(), loc.y(), loc.z()]);
                let r = circ.radius();
                let ax_d = circ.axis().direction();
                let same_n = dot3([ax_d.x(), ax_d.y(), ax_d.z()], src_frame.n) >= 0.0;
                let ccw = same_n != rev;
                let a0 = (a[1] - c2[1]).atan2(a[0] - c2[0]);
                let mut a1 = (b[1] - c2[1]).atan2(b[0] - c2[0]);
                if ccw {
                    while a1 <= a0 + 1e-12 {
                        a1 += TAU;
                    }
                } else {
                    while a1 >= a0 - 1e-12 {
                        a1 -= TAU;
                    }
                }
                segs.push(Seg2::Arc { c: c2, r, a0, a1, ccw });
            }
            _ => return Err("unsupported curve type for 2D planar offset".into()),
        }
    }

    // Orient the loop CCW by sampling points around it.
    let mut sample_pts: Vec<[f64; 2]> = Vec::new();
    for s in &segs {
        match *s {
            Seg2::Line { a, .. } => sample_pts.push(a),
            Seg2::Arc { c, r, a0, a1, .. } => {
                for k in 0..8 {
                    let th = a0 + (a1 - a0) * (k as f64 / 8.0);
                    let (sin_th, cos_th) = occt_libm::sin_cos(th);
                    sample_pts.push([c[0] + r * cos_th, c[1] + r * sin_th]);
                }
            }
        }
    }
    if signed_area_2d(&sample_pts) < 0.0 {
        segs.reverse();
        for s in &mut segs {
            match s {
                Seg2::Line { a, b } => std::mem::swap(a, b),
                Seg2::Arc { a0, a1, ccw, .. } => {
                    std::mem::swap(a0, a1);
                    *ccw = !*ccw;
                }
            }
        }
    }

    let mut out_edges: Vec<Edge> = Vec::with_capacity(segs.len());
    for s in &segs {
        match *s {
            Seg2::Line { a, b } => {
                let dx = b[0] - a[0];
                let dy = b[1] - a[1];
                let l = dx.hypot(dy);
                if l < 1e-8 {
                    continue;
                }
                let n_out = [dy / l, -dx / l];
                let qa = [a[0] + delta * n_out[0], a[1] + delta * n_out[1]];
                let qb = [b[0] + delta * n_out[0], b[1] + delta * n_out[1]];
                let me = MakeEdge::from_points(&dst_frame.to_world(qa), &dst_frame.to_world(qb))
                    .map_err(|e| format!("offset line edge: {e}"))?;
                out_edges.push(me.edge().map_err(|e| format!("offset line: {e}"))?.clone());
            }
            Seg2::Arc { c, r, a0, a1, ccw } => {
                let r_new = if ccw { r + delta } else { r - delta };
                if r_new <= 1e-6 {
                    return Err("arc offset collapsed to non-positive radius".into());
                }
                let ax2 = dst_frame.ax2_at(c)?;
                let circ = Circ::new(ax2, r_new).map_err(|e| format!("offset arc circ: {e:?}"))?;
                let hc = MakeEdge::circle(&circ);
                let (u0, u1) = if ccw { (a0, a1) } else { (a1, a0) };
                let me = MakeEdge::curve_params(&hc, u0, u1)
                    .map_err(|e| format!("offset arc edge: {e}"))?;
                let mut e = me.edge().map_err(|e| format!("offset arc: {e}"))?.clone();
                if !ccw {
                    e = e.reversed();
                }
                out_edges.push(e);
            }
        }
    }
    let wire = build_closed_wire(&out_edges)?;
    Ok((wire, out_edges))
}

/// Build a thin-walled annular planar `Face` from a closed planar `face` on `frame`,
/// offsetting `side1` inward and `side2` outward (matching GraphiCAD's `thin_wall`).
pub fn build_thin_wall_face(
    face: &Face,
    edge_tags: &[(Edge, String)],
    frame: &PlaneFrame,
    side1: f64,
    side2: f64,
) -> Result<TaggedFace, String> {
    if side1 < 0.0 || side2 < 0.0 || side1 + side2 <= 1e-6 {
        return Err("thin wall thickness must be positive".into());
    }
    let outer_orig = occt_brepbuilder::tools::outer_wire(face)
        .map_err(|e| format!("thin wall outer_wire: {e}"))?;

    let (outer_wire, outer_edges) = if side2 > 1e-9 {
        offset_planar_wire(&outer_orig, frame, frame, side2)?
    } else {
        offset_planar_wire(&outer_orig, frame, frame, 0.0)?
    };
    let (inner_wire_ccw, inner_edges) = if side1 > 1e-9 {
        offset_planar_wire(&outer_orig, frame, frame, -side1)?
    } else {
        offset_planar_wire(&outer_orig, frame, frame, 0.0)?
    };

    let surf = frame.plane_surface()?;
    let mut mf = MakeFace::surface_wire(&surf, &outer_wire, true)
        .map_err(|e| format!("thin wall outer MakeFace: {e}"))?;
    let inner_cw = orient_hole_wire(&surf, &inner_wire_ccw)?;
    mf.add(&inner_cw)
        .map_err(|e| format!("thin wall inner MakeFace::add: {e}"))?;
    let wall_face = mf
        .face_result()
        .map_err(|e| format!("thin wall face result: {e}"))?
        .clone();

    // Tag outer and inner edges cleanly from nearest source edge tag.
    let orig_mids: Vec<([f64; 3], &str)> = edge_tags
        .iter()
        .map(|(e, tag)| {
            let (v1, v2) = top_exp::vertices(e, false);
            let (p1, p2) = (bt::pnt(&v1), bt::pnt(&v2));
            (
                [0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()), 0.5 * (p1.z() + p2.z())],
                tag.as_str(),
            )
        })
        .collect();
    let tag_for = |e: &Edge, is_offset: bool, fallback_idx: usize| -> String {
        let (v1, v2) = top_exp::vertices(e, false);
        let (p1, p2) = (bt::pnt(&v1), bt::pnt(&v2));
        let m = [0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()), 0.5 * (p1.z() + p2.z())];
        let base = orig_mids
            .iter()
            .min_by(|(a, _), (b, _)| len3(sub3(m, *a)).total_cmp(&len3(sub3(m, *b))))
            .map(|(_, t)| (*t).to_string())
            .unwrap_or_else(|| format!("e{fallback_idx}"));
        if is_offset {
            format!("{base}.thin")
        } else {
            base
        }
    };

    let mut tagged = Vec::with_capacity(outer_edges.len() + inner_edges.len());
    for (i, e) in outer_edges.into_iter().enumerate() {
        let tag = tag_for(&e, side2 > 1e-9, i);
        tagged.push((e, tag));
    }
    for (i, e) in inner_edges.into_iter().enumerate() {
        let tag = tag_for(&e, side1 > 1e-9, i);
        tagged.push((e, tag));
    }
    let actual_tags = match_face_edge_tags(&wall_face, tagged);
    Ok((wall_face, actual_tags))
}

/// Build a thin-walled strip `Face` from an open chain of straight sketch edges on `frame`,
/// offsetting `side1` to the left and `side2` to the right of the travel direction.
pub fn build_open_thin_wall_face(
    edges: &[(Edge, String)],
    frame: &PlaneFrame,
    side1: f64,
    side2: f64,
) -> Result<TaggedFace, String> {
    if edges.is_empty() {
        return Err("open thin wall has no edges".into());
    }
    let raw_edges: Vec<Edge> = edges.iter().map(|(e, _)| e.clone()).collect();
    let path_wire = build_path_wire(&raw_edges)?;
    let ordered = wire_ordered_edges(&path_wire);
    let mut pts: Vec<[f64; 2]> = Vec::with_capacity(ordered.len() + 1);
    for (i, e) in ordered.iter().enumerate() {
        let (v1, v2) = top_exp::vertices(e, true);
        if i == 0 {
            let p1 = bt::pnt(&v1);
            pts.push(frame.to_plane([p1.x(), p1.y(), p1.z()]));
        }
        let p2 = bt::pnt(&v2);
        pts.push(frame.to_plane([p2.x(), p2.y(), p2.z()]));
    }
    if pts.len() < 2 {
        return Err("open thin wall needs at least 2 points".into());
    }

    let offset_polyline = |pts: &[[f64; 2]], d_right: f64| -> Result<Vec<[f64; 2]>, String> {
        let m = pts.len() - 1;
        let mut lines = Vec::with_capacity(m);
        for i in 0..m {
            let dx = pts[i + 1][0] - pts[i][0];
            let dy = pts[i + 1][1] - pts[i][1];
            let l = dx.hypot(dy);
            if l < 1e-8 {
                return Err("zero-length segment in open thin curve".into());
            }
            let t = [dx / l, dy / l];
            let n_r = [t[1], -t[0]];
            lines.push(([pts[i][0] + d_right * n_r[0], pts[i][1] + d_right * n_r[1]], t, n_r));
        }
        let mut out = Vec::with_capacity(pts.len());
        out.push(lines[0].0);
        for i in 1..m {
            let (q0, t0, _) = lines[i - 1];
            let (q1, t1, n1) = lines[i];
            let det = t0[0] * t1[1] - t0[1] * t1[0];
            let v = if det.abs() < 1e-8 {
                [pts[i][0] + d_right * n1[0], pts[i][1] + d_right * n1[1]]
            } else {
                let rhs = [q1[0] - q0[0], q1[1] - q0[1]];
                let s = (rhs[0] * t1[1] - rhs[1] * t1[0]) / det;
                [q0[0] + s * t0[0], q0[1] + s * t0[1]]
            };
            out.push(v);
        }
        let (_, _, n_last) = lines[m - 1];
        out.push([
            pts[m][0] + d_right * n_last[0],
            pts[m][1] + d_right * n_last[1],
        ]);
        Ok(out)
    };

    let right_pts = offset_polyline(&pts, side2)?;
    let mut left_pts = offset_polyline(&pts, -side1)?;
    left_pts.reverse();
    let mut loop_pts = right_pts;
    loop_pts.extend(left_pts);

    let (wire, poly_edges) = build_polygon_wire_on_frame(frame, &loop_pts)?;
    let surf = frame.plane_surface()?;
    let mf = MakeFace::surface_wire(&surf, &wire, true)
        .map_err(|e| format!("open thin wall MakeFace: {e}"))?;
    let face = mf
        .face_result()
        .map_err(|e| format!("open thin wall face: {e}"))?
        .clone();
    let base_tag = edges
        .first()
        .map(|(_, t)| t.clone())
        .unwrap_or_else(|| "thin".to_string());
    let tagged: Vec<(Edge, String)> = poly_edges
        .into_iter()
        .enumerate()
        .map(|(i, e)| (e, format!("{base_tag}.thin{i}")))
        .collect();
    let actual_tags = match_face_edge_tags(&face, tagged);
    Ok((face, actual_tags))
}

/// Convert a wire reference to a shape reference.
pub fn wire_shape(w: &Wire) -> &Shape {
    w.as_shape()
}

// ---------------------------------------------------------------- vector helpers

#[inline]
fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[inline]
pub(crate) fn len3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[inline]
pub(crate) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(crate) fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub(crate) fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub(crate) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub(crate) fn scale3(v: [f64; 3], s: f64) -> [f64; 3] {
    [v[0] * s, v[1] * s, v[2] * s]
}

#[inline]
pub(crate) fn norm3(v: [f64; 3]) -> [f64; 3] {
    let l = len3(v).max(1e-300);
    scale3(v, 1.0 / l)
}

pub(crate) fn rotate_vec3(v: [f64; 3], axis: [f64; 3], deg: f64) -> [f64; 3] {
    let k = norm3(axis);
    let (s, c) = occt_libm::sin_cos(deg.to_radians());
    add3(
        add3(scale3(v, c), scale3(cross3(k, v), s)),
        scale3(k, dot3(k, v) * (1.0 - c)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_gprop::surface_properties;
    use serde_json::json;

    #[test]
    fn parse_frame_and_plane_constructors() {
        let f = PlaneFrame::parse("1,2,3;0,0,2;1,0,0.5").unwrap();
        assert_eq!(f.origin, [1.0, 2.0, 3.0]);
        assert!((f.n[2] - 1.0).abs() < 1e-12);
        assert!((f.x[0] - 1.0).abs() < 1e-12 && f.x[2].abs() < 1e-12);
        assert!(PlaneFrame::parse("0,0,0;0,0,0").is_err());

        let mid = PlaneFrame::midway(&PlaneFrame::TOP, &PlaneFrame::TOP.offset(20.0), false).unwrap();
        assert!((mid.origin[2] - 10.0).abs() < 1e-9);

        let three = PlaneFrame::through_points([0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]).unwrap();
        assert!((three.n[2].abs() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn graphicad_start_end_arc_and_ellipse_and_splines() {
        let params: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [
                    {"id": "c", "x": 0.0, "y": 0.0},
                    {"id": "s", "x": 10.0, "y": 0.0},
                    {"id": "e", "x": -10.0, "y": 0.0}
                ],
                "entities": [
                    {"id": "a1", "type": "arc", "center": "c", "start": "s", "end": "e"},
                    {"id": "l1", "type": "line", "p1": "e", "p2": "s"}
                ]
            }}
        }))
        .unwrap();
        let sk = SketchData::from_feature_json("sk_arc", &params, PlaneFrame::TOP).unwrap();
        let (face, _) = sk.build_region_spec_on_frame("a1+l1", PlaneFrame::TOP).unwrap();
        let area = surface_properties(face.as_shape(), false).unwrap().mass();
        let expected = 0.5 * std::f64::consts::PI * 100.0;
        assert!((area - expected).abs() < 1e-4, "semicircle area {area} != {expected}");

        // Ellipse (including ratio > 1.0)
        let eparams: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [
                    {"id": "c", "x": 0.0, "y": 0.0},
                    {"id": "m", "x": 10.0, "y": 0.0}
                ],
                "entities": [
                    {"id": "el", "type": "ellipse", "center": "c", "major": "m", "ratio": 0.5}
                ]
            }}
        }))
        .unwrap();
        let esk = SketchData::from_feature_json("sk_el", &eparams, PlaneFrame::TOP).unwrap();
        let (eface, _) = esk.build_region_spec_on_frame("el", PlaneFrame::TOP).unwrap();
        let earea = surface_properties(eface.as_shape(), false).unwrap().mass();
        let eexpected = std::f64::consts::PI * 10.0 * 5.0;
        assert!((earea - eexpected).abs() < 1e-3, "ellipse area {earea} != {eexpected}");

        // Both interpolated & control-polygon splines + degenerate 2-pt spline
        let sparams: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [
                    {"id": "p0", "x": 0.0, "y": 0.0},
                    {"id": "p1", "x": 5.0, "y": 4.0},
                    {"id": "p2", "x": 10.0, "y": 0.0},
                    {"id": "p3", "x": 5.0, "y": -4.0}
                ],
                "entities": [
                    {"id": "sp_i", "type": "spline", "points": ["p0", "p1", "p2"], "interpolate": true},
                    {"id": "sp_c", "type": "spline", "points": ["p2", "p3", "p0"], "interpolate": false, "degree": 2},
                    {"id": "sp_2", "type": "spline", "points": ["p0", "p2"], "interpolate": false}
                ]
            }}
        }))
        .unwrap();
        let ssk = SketchData::from_feature_json("sk_sp", &sparams, PlaneFrame::TOP).unwrap();
        assert!(ssk.edges.contains_key("sp_i"));
        assert!(ssk.edges.contains_key("sp_c"));
        assert!(ssk.edges.contains_key("sp_2"));
        let (sface, _) = ssk.build_region_spec_on_frame("sp_i+sp_c", PlaneFrame::TOP).unwrap();
        let sarea = surface_properties(sface.as_shape(), false).unwrap().mass();
        assert!(sarea > 20.0, "spline loop area too small: {sarea}");
    }

    #[test]
    fn annular_region_with_hole_and_snapping_gap() {
        // Concentric circles od - id with #2 disambiguator
        let params: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                "entities": [
                    {"id": "od", "type": "circle", "center": "c", "r": 10.0},
                    {"id": "id", "type": "circle", "center": "c", "r": 5.0}
                ]
            }}
        }))
        .unwrap();
        let sk = SketchData::from_feature_json("sk_ring", &params, PlaneFrame::TOP).unwrap();
        let (face, _) = sk.build_region_spec_on_frame("od-id#2", PlaneFrame::TOP).unwrap();
        let area = surface_properties(face.as_shape(), false).unwrap().mass();
        let expected = std::f64::consts::PI * (100.0 - 25.0);
        assert!((area - expected).abs() < 1e-3, "annulus area {area} != {expected}");

        // Unordered, reversed rectangle with 1e-3 mm solver gap
        let gparams: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [
                    {"id": "p0", "x": 0.0, "y": 0.0},
                    {"id": "p1", "x": 10.0, "y": 0.0},
                    {"id": "p1b", "x": 10.001, "y": 0.0},
                    {"id": "p2", "x": 10.0, "y": 5.0},
                    {"id": "p3", "x": 0.0, "y": 5.0}
                ],
                "entities": [
                    {"id": "l3", "type": "line", "p1": "p3", "p2": "p2"},
                    {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                    {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"},
                    {"id": "l2", "type": "line", "p1": "p1b", "p2": "p2"}
                ]
            }}
        }))
        .unwrap();
        let gsk = SketchData::from_feature_json("sk_gap", &gparams, PlaneFrame::TOP).unwrap();
        let (gface, _) = gsk.build_region_spec_on_frame("l1+l2+l3+l4", PlaneFrame::TOP).unwrap();
        let garea = surface_properties(gface.as_shape(), false).unwrap().mass();
        assert!((garea - 50.0).abs() < 1e-2, "gapped rect area {garea}");
    }

    #[test]
    fn solved_regions_with_arc_ellipse_spline_hole_and_point_override() {
        // Raw geometry has stale/unsolved coordinates; `solved` overrides points & supplies
        // pre-solved loops covering line, arc (full circle hole), ellipse, and spline.
        let params: serde_json::Map<String, Value> = serde_json::from_value(json!({
            "geometry": {"t": "json", "v": {
                "points": [
                    {"id": "p0", "x": 999.0, "y": 999.0}
                ],
                "entities": []
            }}
        }))
        .unwrap();
        let solved = json!({
            "points": {
                "p0": [5.0, 7.5],
                "p_new": [12.0, -3.0]
            },
            "regions": [
                {
                    "id": "rect_with_circle_hole",
                    "area": 321.46,
                    "outer": [
                        {"type": "line", "a": [0.0, 0.0], "b": [20.0, 0.0], "entity": "l1"},
                        {"type": "line", "a": [20.0, 0.0], "b": [20.0, 20.0], "entity": "l2"},
                        {"type": "line", "a": [20.0, 20.0], "b": [0.0, 20.0], "entity": "l3"},
                        {"type": "line", "a": [0.0, 20.0], "b": [0.0, 0.0], "entity": "l4"}
                    ],
                    "holes": [[
                        {"type": "arc", "a": [15.0, 10.0], "b": [15.0, 10.0], "center": [10.0, 10.0], "r": 5.0, "ccw": false, "entity": "c1"}
                    ]]
                },
                {
                    "id": "ellipse_full",
                    "area": 157.08,
                    "outer": [
                        {"type": "ellipse", "a": [10.0, 0.0], "b": [10.0, 0.0], "center": [0.0, 0.0], "major": [10.0, 0.0], "ratio": 0.5, "ccw": true, "entity": "el1"}
                    ],
                    "holes": []
                },
                {
                    "id": "spline_lens",
                    "area": 20.0,
                    "outer": [
                        {
                            "type": "spline",
                            "a": [0.0, 0.0],
                            "b": [10.0, 0.0],
                            "degree": 2,
                            "poles": [[0.0, 0.0], [5.0, 6.0], [10.0, 0.0]],
                            "knots": [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                            "u0": 0.0,
                            "u1": 1.0,
                            "entity": "sp_top"
                        },
                        {
                            "type": "spline",
                            "a": [10.0, 0.0],
                            "b": [0.0, 0.0],
                            "degree": 2,
                            "poles": [[0.0, 0.0], [5.0, -6.0], [10.0, 0.0]],
                            "knots": [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                            "u0": 1.0,
                            "u1": 0.0,
                            "entity": "sp_bot"
                        }
                    ],
                    "holes": []
                }
            ]
        });

        let sk = SketchData::from_feature_json_with_solved(
            "sk_solved",
            &params,
            PlaneFrame::TOP,
            Some(&solved),
        )
        .unwrap();

        // Solved points override raw coordinates and insert new points.
        assert_eq!(sk.points.get("p0"), Some(&[5.0, 7.5]));
        assert_eq!(sk.points.get("p_new"), Some(&[12.0, -3.0]));

        // 1. Rectangle with circular hole
        let (f1, tags1) = sk
            .build_region_spec_on_frame("rect_with_circle_hole", PlaneFrame::TOP)
            .unwrap();
        let a1 = surface_properties(f1.as_shape(), false).unwrap().mass();
        let exp1 = 400.0 - std::f64::consts::PI * 25.0;
        assert!((a1 - exp1).abs() < 1e-2, "rect-hole area {a1} != {exp1}");
        assert!(tags1.iter().any(|(_, e)| e == "c1"));
        assert!(tags1.iter().any(|(_, e)| e == "l1"));

        // 2. Full ellipse
        let (f2, _) = sk
            .build_region_spec_on_frame("ellipse_full", PlaneFrame::TOP)
            .unwrap();
        let a2 = surface_properties(f2.as_shape(), false).unwrap().mass();
        let exp2 = std::f64::consts::PI * 10.0 * 5.0;
        assert!((a2 - exp2).abs() < 1e-2, "ellipse area {a2} != {exp2}");

        // 3. Spline lens with reversed second spline (u0=1.0 -> u1=0.0)
        // Area of quadratic Bezier y(x) = 4*(3)*t*(1-t) from 0..10 is 2/3 * 10 * 3 = 20 each half -> 40 total
        let (f3, tags3) = sk
            .build_region_spec_on_frame("spline_lens", PlaneFrame::TOP)
            .unwrap();
        let a3 = surface_properties(f3.as_shape(), false).unwrap().mass();
        assert!((a3 - 40.0).abs() < 1e-1, "spline lens area {a3} != 40");
        assert!(tags3.iter().any(|(_, e)| e == "sp_top"));
        assert!(tags3.iter().any(|(_, e)| e == "sp_bot"));
    }
}
