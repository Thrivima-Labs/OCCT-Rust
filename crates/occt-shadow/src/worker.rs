//! Live worker serving for PartStudio rebuilds (`POST /worker/rebuild`).
//!
//! Evaluates a PartStudio JSON via [`crate::eval::eval_studio_for_worker`] and,
//! when eligible, tessellates every valid B-Rep body via `occt-mesh`, computes
//! smooth analytical normals, edge polylines, face descriptors, mass properties,
//! bounding boxes, mesh quality stats, and deterministic content hashes in the
//! exact GraphiCAD PartStudio JSON schema consumed by `apps/web` and `gc-server`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use crate::eval::{
    compute_body_edges, eval_studio_for_worker_with_solved, shape_faces_ordered, WorkerBody,
};
use crate::metrics::TopoCounts;
use crate::sketch::{cross3, dot3, len3, norm3, scale3, PlaneFrame};
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
use occt_gp::{Pnt, Trsf};
use occt_gprop::{surface_properties, volume_properties};
use occt_mesh::{IncrementalMesh, MeshResult, Triangulation};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Edge, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex};
use serde_json::{json, Map, Value};
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
use std::time::Instant;

const SLIVER_ASPECT: f64 = 10.0;
const DEFAULT_STUDIO_CACHE_MB: usize = 128;
const DEFAULT_STUDIO_CACHE_MAX_ENTRIES: usize = 256;
const DEFAULT_BODY_CACHE_MB: usize = 128;
const DEFAULT_BODY_CACHE_MAX_ENTRIES: usize = 512;

#[inline]
fn round2(ms: f64) -> f64 {
    (ms * 100.0).round() / 100.0
}

#[inline]
fn round1(v: f64) -> f64 {
    (v * 10.0).round() / 10.0
}

fn frame_json(f: &PlaneFrame) -> Value {
    json!({
        "origin": f.origin,
        "x": f.x,
        "y": f.y,
        "n": f.n,
    })
}

/// Zero-dependency RFC 4648 standard Base64 encoder (with `=` padding).
pub(crate) fn base64_encode(input: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    let (chunks, rem) = input.as_chunks::<3>();
    for c in chunks {
        let n = ((c[0] as u32) << 16) | ((c[1] as u32) << 8) | (c[2] as u32);
        out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
        out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
        out.push(TABLE[((n >> 6) & 0x3f) as usize] as char);
        out.push(TABLE[(n & 0x3f) as usize] as char);
    }
    match rem {
        [a] => {
            let n = (*a as u32) << 16;
            out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
            out.push('=');
            out.push('=');
        }
        [a, b] => {
            let n = ((*a as u32) << 16) | ((*b as u32) << 8);
            out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 6) & 0x3f) as usize] as char);
            out.push('=');
        }
        _ => {}
    }
    out
}

/// Zero-dependency RFC 4648 standard Base64 decoder (ignores ASCII whitespace).
pub(crate) fn base64_decode(input: &str) -> Result<Vec<u8>, String> {
    let mut vals: Vec<u8> = Vec::with_capacity(input.len());
    let mut pad = 0usize;
    for b in input.bytes() {
        if b.is_ascii_whitespace() {
            continue;
        }
        if b == b'=' {
            pad += 1;
            if pad > 2 {
                return Err("invalid base64 padding".to_string());
            }
            vals.push(0);
            continue;
        }
        if pad > 0 {
            return Err("unexpected base64 data after padding".to_string());
        }
        let v = match b {
            b'A'..=b'Z' => b - b'A',
            b'a'..=b'z' => b - b'a' + 26,
            b'0'..=b'9' => b - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            _ => return Err(format!("invalid base64 byte 0x{b:02x}")),
        };
        vals.push(v);
    }
    if !vals.len().is_multiple_of(4) {
        return Err("invalid base64 length".to_string());
    }
    let mut out = Vec::with_capacity(vals.len() / 4 * 3);
    for chunk in vals.as_chunks::<4>().0 {
        let n = ((chunk[0] as u32) << 18)
            | ((chunk[1] as u32) << 12)
            | ((chunk[2] as u32) << 6)
            | (chunk[3] as u32);
        out.push(((n >> 16) & 0xff) as u8);
        out.push(((n >> 8) & 0xff) as u8);
        out.push((n & 0xff) as u8);
    }
    if pad > 0 {
        out.truncate(out.len().saturating_sub(pad));
    }
    Ok(out)
}

fn f32_slice_le_bytes(v: &[f32]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(v.len() * 4);
    for &x in v {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    bytes
}

fn u32_slice_le_bytes(v: &[u32]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(v.len() * 4);
    for &x in v {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    bytes
}

/// Deterministic 64-bit FNV-1a hasher (formatted as 16 lowercase hex chars).
struct Fnv1a64(u64);

impl Fnv1a64 {
    fn new() -> Self {
        Self(0xcbf29ce484222325)
    }

    fn update(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= b as u64;
            self.0 = self.0.wrapping_mul(0x100000001b3);
        }
    }

    fn finish_hex(self) -> String {
        format!("{:016x}", self.0)
    }
}

/// Deterministic 128-bit FNV-1a hasher for cache keys.
struct Fnv1a128(u128);

impl Fnv1a128 {
    fn new() -> Self {
        Self(0x6c62272e07bb014262b821756295c58d)
    }

    fn update(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= b as u128;
            self.0 = self.0.wrapping_mul(0x0000000001000000000000000000013b);
        }
    }

    fn update_u8(&mut self, v: u8) {
        self.update(&[v]);
    }

    fn update_u64(&mut self, v: u64) {
        self.update(&v.to_le_bytes());
    }

    fn update_i64(&mut self, v: i64) {
        self.update(&v.to_le_bytes());
    }

    fn update_str(&mut self, s: &str) {
        self.update_u64(s.len() as u64);
        self.update(s.as_bytes());
    }

    fn finish(self) -> u128 {
        self.0
    }
}

#[inline]
fn canonical_quality(quality: &str) -> &'static str {
    match quality {
        "draft" => "draft",
        "fine" => "fine",
        _ => "standard",
    }
}

#[inline]
fn quantize(v: f64, scale: f64) -> i64 {
    if !v.is_finite() {
        return i64::MIN;
    }
    let scaled = (v * scale).round();
    if scaled >= (i64::MAX as f64) {
        i64::MAX
    } else if scaled <= (i64::MIN as f64) {
        i64::MIN
    } else {
        scaled as i64
    }
}

fn hash_canonical_json(h: &mut Fnv1a128, v: &Value) {
    match v {
        Value::Null => h.update(b"N"),
        Value::Bool(b) => h.update(if *b { b"T" } else { b"F" }),
        Value::Number(n) => {
            h.update(b"#");
            let s = n.to_string();
            h.update_str(&s);
        }
        Value::String(s) => {
            h.update(b"S");
            h.update_str(s);
        }
        Value::Array(arr) => {
            h.update(b"[");
            h.update_u64(arr.len() as u64);
            for item in arr {
                hash_canonical_json(h, item);
            }
        }
        Value::Object(map) => {
            h.update(b"{");
            h.update_u64(map.len() as u64);
            // serde_json::Map uses BTreeMap by default, but sort defensively
            // in case `preserve_order` is ever enabled via workspace features.
            let mut entries: Vec<(&str, &Value)> =
                map.iter().map(|(k, val)| (k.as_str(), val)).collect();
            if !entries.windows(2).all(|w| w[0].0 <= w[1].0) {
                entries.sort_unstable_by(|a, b| a.0.cmp(b.0));
            }
            for (k, val) in entries {
                h.update_str(k);
                hash_canonical_json(h, val);
            }
        }
    }
}

/// Deterministic 128-bit cache key for `(canonical studio JSON, quality)`.
pub fn studio_cache_key(tab_kind: &Value, quality: &str) -> u128 {
    studio_cache_key_with_solved(tab_kind, quality, None)
}

/// Deterministic 128-bit cache key for `(canonical studio JSON, quality, optional solved_sketches)`.
pub fn studio_cache_key_with_solved(
    tab_kind: &Value,
    quality: &str,
    solved_sketches: Option<&Value>,
) -> u128 {
    let mut h = Fnv1a128::new();
    h.update_str(canonical_quality(quality));
    hash_canonical_json(&mut h, tab_kind);
    if let Some(solved) = solved_sketches {
        h.update(b"SOLVED");
        hash_canonical_json(&mut h, solved);
    }
    h.finish()
}

fn estimate_json_bytes(v: &Value) -> usize {
    let base = std::mem::size_of::<Value>();
    match v {
        Value::Null | Value::Bool(_) | Value::Number(_) => base,
        Value::String(s) => base + s.capacity().max(s.len()),
        Value::Array(arr) => {
            base + arr.capacity() * std::mem::size_of::<Value>()
                + arr.iter().map(estimate_json_bytes).sum::<usize>()
        }
        Value::Object(map) => {
            base + map
                .iter()
                .map(|(k, val)| 48 + k.capacity().max(k.len()) + estimate_json_bytes(val))
                .sum::<usize>()
        }
    }
}

struct LruEntry<V> {
    value: V,
    bytes: usize,
    last_used: u64,
}

/// Memory-bounded strict LRU cache keyed by 128-bit deterministic hash.
struct LruCache<V> {
    entries: HashMap<u128, LruEntry<V>>,
    total_bytes: usize,
    max_bytes: usize,
    max_entries: usize,
    clock: u64,
}

impl<V> LruCache<V> {
    fn new(max_bytes: usize, max_entries: usize) -> Self {
        Self {
            entries: HashMap::new(),
            total_bytes: 0,
            max_bytes,
            max_entries,
            clock: 0,
        }
    }

    fn get(&mut self, key: u128) -> Option<&V> {
        let entry = self.entries.get_mut(&key)?;
        self.clock = self.clock.wrapping_add(1);
        entry.last_used = self.clock;
        Some(&entry.value)
    }

    fn insert(&mut self, key: u128, value: V, bytes: usize) -> bool {
        if self.max_bytes == 0 || self.max_entries == 0 || bytes > self.max_bytes {
            if let Some(old) = self.entries.remove(&key) {
                self.total_bytes = self.total_bytes.saturating_sub(old.bytes);
            }
            return false;
        }
        if let Some(old) = self.entries.remove(&key) {
            self.total_bytes = self.total_bytes.saturating_sub(old.bytes);
        }
        while self.entries.len() >= self.max_entries
            || self.total_bytes.saturating_add(bytes) > self.max_bytes
        {
            let Some((&victim_key, _)) = self.entries.iter().min_by_key(|(_, e)| e.last_used)
            else {
                break;
            };
            if let Some(removed) = self.entries.remove(&victim_key) {
                self.total_bytes = self.total_bytes.saturating_sub(removed.bytes);
            }
        }
        self.clock = self.clock.wrapping_add(1);
        self.total_bytes = self.total_bytes.saturating_add(bytes);
        self.entries.insert(
            key,
            LruEntry {
                value,
                bytes,
                last_used: self.clock,
            },
        );
        true
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn total_bytes(&self) -> usize {
        self.total_bytes
    }
}

#[derive(Clone)]
struct CachedBody {
    json: Value,
    planar_faces: Vec<(String, Value)>,
    triangles: usize,
}

fn estimate_cached_body_bytes(cb: &CachedBody) -> usize {
    let mut total = std::mem::size_of::<CachedBody>() + estimate_json_bytes(&cb.json);
    total += cb.planar_faces.capacity() * std::mem::size_of::<(String, Value)>();
    for (k, v) in &cb.planar_faces {
        total += k.capacity().max(k.len()) + estimate_json_bytes(v);
    }
    total
}

fn configured_cache_bytes(env_var: &str, default_mb: usize) -> usize {
    let mb = std::env::var(env_var)
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .unwrap_or(default_mb);
    mb.saturating_mul(1024 * 1024)
}

/// Snapshot of Level 1 (studio) and Level 2 (per-body) cache counters and memory usage.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct WorkerCacheStats {
    pub studio_hits: u64,
    pub body_hits: u64,
    pub studio_entries: usize,
    pub studio_bytes: usize,
    pub body_entries: usize,
    pub body_bytes: usize,
}

impl WorkerCacheStats {
    pub fn total_entries(&self) -> usize {
        self.studio_entries + self.body_entries
    }

    pub fn total_bytes(&self) -> usize {
        self.studio_bytes + self.body_bytes
    }
}

/// Two-level memory-bounded LRU cache for live `/worker/rebuild` responses:
/// - Level 1 (`StudioCache`): whole-studio response cache keyed by `(canonical studio JSON, quality)`.
/// - Level 2 (`BodyMeshCache`): per-body tessellation + descriptor cache keyed by exact geometric B-Rep fingerprint.
pub struct WorkerCache {
    studio: Mutex<LruCache<Value>>,
    bodies: Mutex<LruCache<CachedBody>>,
    studio_hits: AtomicU64,
    body_hits: AtomicU64,
}

impl Default for WorkerCache {
    fn default() -> Self {
        Self::from_env()
    }
}

impl WorkerCache {
    /// Construct a cache sized from `OCCT_WORKER_CACHE_MB` (default 128 MiB, max 256 studios)
    /// and `OCCT_WORKER_BODY_CACHE_MB` (default 128 MiB, max 512 bodies).
    pub fn from_env() -> Self {
        Self::with_limits(
            configured_cache_bytes("OCCT_WORKER_CACHE_MB", DEFAULT_STUDIO_CACHE_MB),
            DEFAULT_STUDIO_CACHE_MAX_ENTRIES,
            configured_cache_bytes("OCCT_WORKER_BODY_CACHE_MB", DEFAULT_BODY_CACHE_MB),
            DEFAULT_BODY_CACHE_MAX_ENTRIES,
        )
    }

    /// Construct a cache with explicit byte and entry budgets (useful for tests).
    pub fn with_limits(
        studio_max_bytes: usize,
        studio_max_entries: usize,
        body_max_bytes: usize,
        body_max_entries: usize,
    ) -> Self {
        Self {
            studio: Mutex::new(LruCache::new(studio_max_bytes, studio_max_entries)),
            bodies: Mutex::new(LruCache::new(body_max_bytes, body_max_entries)),
            studio_hits: AtomicU64::new(0),
            body_hits: AtomicU64::new(0),
        }
    }

    /// Look up a cached Level 1 studio response by `(tab_kind, quality)`.
    pub fn get_studio(&self, tab_kind: &Value, quality: &str) -> Option<Value> {
        let t_start = Instant::now();
        let key = studio_cache_key(tab_kind, quality);
        self.get_studio_by_key(key, t_start)
    }

    /// Look up a cached Level 1 studio response by a precomputed key, stamping
    /// hit timings using `t_start` as the lookup start timestamp.
    pub fn get_studio_by_key(&self, key: u128, t_start: Instant) -> Option<Value> {
        let mut resp = {
            let mut l1 = self.studio.lock().unwrap_or_else(|p| p.into_inner());
            l1.get(key)?.clone()
        };
        let lookup_ms = round2(t_start.elapsed().as_secs_f64() * 1000.0);
        if let Some(timings) = resp
            .get_mut("result")
            .and_then(|r| r.get_mut("timings"))
            .and_then(Value::as_object_mut)
        {
            let bodies_sent = timings
                .get("bodies_sent")
                .and_then(Value::as_u64)
                .unwrap_or(0);
            timings.insert("cache".to_string(), json!("hit"));
            timings.insert("regen_ms".to_string(), json!(0.0));
            timings.insert("mesh_ms".to_string(), json!(0.0));
            timings.insert("mass_ms".to_string(), json!(0.0));
            timings.insert("output_ms".to_string(), json!(lookup_ms));
            timings.insert("total_ms".to_string(), json!(lookup_ms));
            timings.insert("bodies_reused".to_string(), json!(bodies_sent));
            timings.insert("bodies_unchanged".to_string(), json!(bodies_sent));
        } else if let Some(obj) = resp.as_object_mut() {
            obj.insert("cache".to_string(), json!("hit"));
            obj.insert("regen_ms".to_string(), json!(0.0));
        }
        self.studio_hits.fetch_add(1, Ordering::Relaxed);
        Some(resp)
    }

    pub(crate) fn put_studio_by_key(&self, key: u128, resp: Value) {
        let bytes = estimate_json_bytes(&resp);
        let mut l1 = self.studio.lock().unwrap_or_else(|p| p.into_inner());
        l1.insert(key, resp, bytes);
    }

    fn get_body(&self, key: u128) -> Option<CachedBody> {
        let cached = {
            let mut l2 = self.bodies.lock().unwrap_or_else(|p| p.into_inner());
            l2.get(key)?.clone()
        };
        self.body_hits.fetch_add(1, Ordering::Relaxed);
        Some(cached)
    }

    fn put_body(&self, key: u128, body: CachedBody) {
        let bytes = estimate_cached_body_bytes(&body);
        let mut l2 = self.bodies.lock().unwrap_or_else(|p| p.into_inner());
        l2.insert(key, body, bytes);
    }

    /// Snapshot current cache hit counts, entry counts, and estimated byte footprints.
    pub fn stats(&self) -> WorkerCacheStats {
        let (studio_entries, studio_bytes) = {
            let l1 = self.studio.lock().unwrap_or_else(|p| p.into_inner());
            (l1.len(), l1.total_bytes())
        };
        let (body_entries, body_bytes) = {
            let l2 = self.bodies.lock().unwrap_or_else(|p| p.into_inner());
            (l2.len(), l2.total_bytes())
        };
        WorkerCacheStats {
            studio_hits: self.studio_hits.load(Ordering::Relaxed),
            body_hits: self.body_hits.load(Ordering::Relaxed),
            studio_entries,
            studio_bytes,
            body_entries,
            body_bytes,
        }
    }
}

fn quality_params(quality: &str, diag: f64) -> (&'static str, f64, f64) {
    match quality {
        "draft" => ("draft", (diag * 0.002).clamp(0.05, 0.5), 0.3),
        "fine" => ("fine", (diag * 0.0003).clamp(0.01, 0.08), 0.08),
        _ => ("standard", (diag * 0.0008).clamp(0.02, 0.2), 0.12),
    }
}

fn compute_bbox(shape: &Shape) -> Option<([f64; 3], [f64; 3])> {
    let mut bb = BndBox::new();
    brep_bnd_lib::add(shape, &mut bb, false).ok()?;
    let (x0, y0, z0, x1, y1, z1) = bb.get().ok()?;
    if x0.is_finite()
        && y0.is_finite()
        && z0.is_finite()
        && x1.is_finite()
        && y1.is_finite()
        && z1.is_finite()
    {
        Some(([x0, y0, z0], [x1, y1, z1]))
    } else {
        None
    }
}

/// A solid's volume, centre of mass and inertia, at least as exact as Thrivima's OCCT path takes
/// the volume (gc-occt `solid_volume_props`: Gauss–Kronrod to 1e-9 on freeform bodies), so a body
/// reads the same from either kernel. The fixed-order Gauss rule is exact on planes, cylinders,
/// cones, spheres and tori and is kept for bodies made of those alone (it is the cheapest); a body
/// with any other face (a revolved arc, a swept B-spline: the fixed rule is ~1e-5 off there) takes
/// all ten values to 1e-9 in one Gauss–Kronrod pass (`volume_properties_full`), and so does a body
/// with an edge that is not a line or a conic. That pass costs about
/// what OCCT's rule takes for the volume alone, and is right where that rule misses a C0 knot.
pub(crate) fn body_volume_props(shape: &Shape) -> Option<occt_gprop::GProps> {
    const MASS_EPS: f64 = 1e-9;
    let mut freeform = false;
    let mut ex = occt_topo::Explorer::find(shape, ShapeEnum::Face);
    while ex.more() && !freeform {
        let face = Face::from_shape_unchecked(ex.current().clone());
        freeform = match bt::surface_transformed(&face).ok().flatten().as_deref() {
            Some(raw) => !matches!(
                unwrap_surface(raw),
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            ),
            None => true,
        };
        ex.next();
    }
    // An analytic face bounded by a free-form edge (where two cylinders meet, say) is not one the
    // fixed rule integrates exactly: its few points per edge miss the B-spline pcurve's spans
    // (5.8e-6 off on a post ended on a cylinder).
    let mut ex = occt_topo::Explorer::find(shape, ShapeEnum::Edge);
    while ex.more() && !freeform {
        let edge = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
        freeform = bt::curve(&edge).0.is_some_and(|c| {
            let mut c = c.as_ref();
            while let occt_geom::Curve::Trimmed(t) = c {
                c = t.basis_curve().as_ref();
            }
            !matches!(
                c,
                occt_geom::Curve::Line(_)
                    | occt_geom::Curve::Circle(_)
                    | occt_geom::Curve::Ellipse(_)
                    | occt_geom::Curve::Hyperbola(_)
                    | occt_geom::Curve::Parabola(_)
            )
        });
        ex.next();
    }
    if freeform {
        if let Ok((props, _)) = occt_gprop::volume_properties_full(shape, MASS_EPS, false) {
            return Some(props);
        }
    }
    volume_properties(shape, false, false).ok()
}
fn unwrap_surface(mut s: &Surface) -> &Surface {
    while let Surface::RectangularTrimmed(rt) = s {
        s = rt.basis_surface().as_ref();
    }
    s
}

struct InspectedFace {
    surf_kind_tag: u8,
    reversed: bool,
    surf_type: &'static str,
    is_curved_for_stats: bool,
    area: f64,
    centroid: [f64; 3],
    plane_normal: Option<[f64; 3]>,
    axis: Option<([f64; 3], [f64; 3])>,
    radius: Option<f64>,
    extra_param: [f64; 2],
    bbox: Option<([f64; 3], [f64; 3])>,
}

fn inspect_face_geom(face: &Face) -> InspectedFace {
    let face_bbox = compute_bbox(face.as_shape());
    let sp = surface_properties(face.as_shape(), false).ok();
    let area = sp.as_ref().map(|p| p.mass()).unwrap_or(0.0);
    let centroid = sp
        .as_ref()
        .map(|p| {
            let c = p.centre_of_mass();
            [c.x(), c.y(), c.z()]
        })
        .or_else(|| {
            face_bbox.map(|(mn, mx)| {
                [
                    0.5 * (mn[0] + mx[0]),
                    0.5 * (mn[1] + mx[1]),
                    0.5 * (mn[2] + mx[2]),
                ]
            })
        })
        .unwrap_or([0.0; 3]);

    let reversed = face.orientation() == Orientation::Reversed;
    let surf_opt = bt::surface_transformed(face).ok().flatten();

    let (surf_kind_tag, surf_type, is_curved_for_stats, plane_normal, axis, radius, extra_param) =
        match surf_opt.as_deref() {
            Some(raw) => match unwrap_surface(raw) {
                Surface::Plane(pl) => {
                    let pos = pl.position();
                    let loc = pos.location();
                    let xd = pos.x_direction();
                    let yd = pos.y_direction();
                    let mut n =
                        norm3(cross3([xd.x(), xd.y(), xd.z()], [yd.x(), yd.y(), yd.z()]));
                    if reversed {
                        n = scale3(n, -1.0);
                    }
                    let offset = dot3([loc.x(), loc.y(), loc.z()], n);
                    (1, "plane", false, Some(n), None, None, [offset, 0.0])
                }
                Surface::Cylinder(cyl) => {
                    let ax = cyl.axis();
                    let loc = ax.location();
                    let d = ax.direction();
                    let r = cyl.radius();
                    (
                        2,
                        "cylinder",
                        false,
                        None,
                        Some(([loc.x(), loc.y(), loc.z()], [d.x(), d.y(), d.z()])),
                        Some(r),
                        [r, 0.0],
                    )
                }
                Surface::Cone(cone) => {
                    let ax = cone.axis();
                    let loc = ax.location();
                    let d = ax.direction();
                    let r = cone.ref_radius();
                    (
                        3,
                        "cone",
                        false,
                        None,
                        Some(([loc.x(), loc.y(), loc.z()], [d.x(), d.y(), d.z()])),
                        Some(r),
                        [r, cone.semi_angle()],
                    )
                }
                Surface::Sphere(sph) => {
                    let pos = sph.position();
                    let loc = pos.location();
                    let d = pos.direction();
                    let r = sph.radius();
                    (
                        4,
                        "sphere",
                        true,
                        None,
                        Some(([loc.x(), loc.y(), loc.z()], [d.x(), d.y(), d.z()])),
                        Some(r),
                        [r, 0.0],
                    )
                }
                Surface::Torus(tor) => {
                    let ax = tor.axis();
                    let loc = ax.location();
                    let d = ax.direction();
                    let r_maj = tor.major_radius();
                    (
                        5,
                        "torus",
                        true,
                        None,
                        Some(([loc.x(), loc.y(), loc.z()], [d.x(), d.y(), d.z()])),
                        Some(r_maj),
                        [r_maj, tor.minor_radius()],
                    )
                }
                Surface::BSpline(_) | Surface::Bezier(_) => {
                    (6, "bspline", true, None, None, None, [0.0, 0.0])
                }
                _ => (7, "other", true, None, None, None, [0.0, 0.0]),
            },
            None => (7, "other", true, None, None, None, [0.0, 0.0]),
        };

    InspectedFace {
        surf_kind_tag,
        reversed,
        surf_type,
        is_curved_for_stats,
        area,
        centroid,
        plane_normal,
        axis,
        radius,
        extra_param,
        bbox: face_bbox,
    }
}

struct PreparedBody {
    key: u128,
    bbox: Option<([f64; 3], [f64; 3])>,
    is_solid: bool,
    faces: Vec<Face>,
    inspected_faces: Vec<InspectedFace>,
}

/// Compute a fast, collision-resistant 128-bit geometric fingerprint for a B-Rep body
/// without running tessellation or 3D volume/inertia integration.
fn prepare_body_fingerprint(body: &WorkerBody, quality: &str) -> PreparedBody {
    let counts = TopoCounts::from_shape(&body.shape);
    let is_solid = counts.solid > 0;
    let bbox = compute_bbox(&body.shape);
    let faces = shape_faces_ordered(&body.shape);
    let inspected_faces: Vec<InspectedFace> = faces.iter().map(inspect_face_geom).collect();

    let total_area: f64 = inspected_faces.iter().map(|f| f.area).sum();

    // Per-face exact geometric fingerprint tuple (quantized to 1e-5 mm), sorted
    // for order-independence while binding each face to its persistent name.
    type FaceFp<'a> = (
        u8,
        u8,
        [i64; 3],
        [i64; 6],
        [i64; 2],
        i64,
        [i64; 6],
        &'a str,
    );
    let mut face_fps: Vec<FaceFp<'_>> = Vec::with_capacity(inspected_faces.len());
    for (fi, inf) in inspected_faces.iter().enumerate() {
        let centroid_q = [
            quantize(inf.centroid[0], 1e5),
            quantize(inf.centroid[1], 1e5),
            quantize(inf.centroid[2], 1e5),
        ];
        let normal_or_axis_q = if let Some(n) = inf.plane_normal {
            [
                quantize(n[0], 1e5),
                quantize(n[1], 1e5),
                quantize(n[2], 1e5),
                0,
                0,
                0,
            ]
        } else if let Some((o, d)) = inf.axis {
            [
                quantize(o[0], 1e5),
                quantize(o[1], 1e5),
                quantize(o[2], 1e5),
                quantize(d[0], 1e5),
                quantize(d[1], 1e5),
                quantize(d[2], 1e5),
            ]
        } else {
            [0; 6]
        };
        let param_q = [
            quantize(inf.extra_param[0], 1e5),
            quantize(inf.extra_param[1], 1e5),
        ];
        let area_q = quantize(inf.area, 1e5);
        let fbbox_q = match inf.bbox {
            Some((mn, mx)) => [
                quantize(mn[0], 1e5),
                quantize(mn[1], 1e5),
                quantize(mn[2], 1e5),
                quantize(mx[0], 1e5),
                quantize(mx[1], 1e5),
                quantize(mx[2], 1e5),
            ],
            None => [0; 6],
        };
        let fname = body.face_names.get(fi).map(String::as_str).unwrap_or("");
        face_fps.push((
            inf.surf_kind_tag,
            u8::from(inf.reversed),
            centroid_q,
            normal_or_axis_q,
            param_q,
            area_q,
            fbbox_q,
            fname,
        ));
    }
    face_fps.sort_unstable();

    // Sorted vertex coordinates (quantized to 1e-5 mm) distinguish trimmed rotations
    // even when face centroids and areas coincide.
    let mut vm = IndexedMapOfShape::new();
    top_exp::map_shapes(&body.shape, ShapeEnum::Vertex, &mut vm);
    let mut vert_pts: Vec<[i64; 3]> = Vec::with_capacity(vm.extent());
    for i in 1..=vm.extent() {
        let v = Vertex::from_shape_unchecked(vm.find_key(i).clone());
        let p = bt::pnt(&v);
        vert_pts.push([
            quantize(p.x(), 1e5),
            quantize(p.y(), 1e5),
            quantize(p.z(), 1e5),
        ]);
    }
    vert_pts.sort_unstable();

    let mut h = Fnv1a128::new();
    h.update_str(&body.id);
    h.update_str(&body.name);
    h.update_str(canonical_quality(quality));
    h.update_u64(body.face_names.len() as u64);
    for fnm in &body.face_names {
        h.update_str(fnm);
    }
    h.update_u64(body.edge_names.len() as u64);
    for enm in &body.edge_names {
        h.update_str(enm);
    }
    h.update_u64(counts.solid as u64);
    h.update_u64(counts.shell as u64);
    h.update_u64(counts.face as u64);
    h.update_u64(counts.wire as u64);
    h.update_u64(counts.edge as u64);
    h.update_u64(counts.vertex as u64);
    match bbox {
        Some((mn, mx)) => {
            h.update_u8(1);
            for v in mn.into_iter().chain(mx) {
                h.update_i64(quantize(v, 1e6));
            }
        }
        None => h.update_u8(0),
    }
    h.update_i64(quantize(total_area, 1e6));
    h.update_u64(face_fps.len() as u64);
    for (tag, rev, cent, ax, param, area_q, fbbox, fname) in face_fps {
        h.update_u8(tag);
        h.update_u8(rev);
        for v in cent {
            h.update_i64(v);
        }
        for v in ax {
            h.update_i64(v);
        }
        for v in param {
            h.update_i64(v);
        }
        h.update_i64(area_q);
        for v in fbbox {
            h.update_i64(v);
        }
        h.update_str(fname);
    }
    h.update_u64(vert_pts.len() as u64);
    for vp in vert_pts {
        for v in vp {
            h.update_i64(v);
        }
    }

    PreparedBody {
        key: h.finish(),
        bbox,
        is_solid,
        faces,
        inspected_faces,
    }
}

/// Find the triangulation in `mesh_res` for `face`, plus any relative transform
/// needed if `face.location()` differs from the meshed face's `Location`.
fn find_face_triangulation<'a>(
    mesh_res: &'a MeshResult,
    face: &Face,
) -> Option<(&'a Triangulation, Option<Trsf>)> {
    let (fi, moved) = mesh_res.occurrence_of(face)?;
    Some((mesh_res.triangulation_of(fi)?, moved))
}

/// Extract a polyline for `edge`, preferring the exact triangulation vertices
/// from `mesh_res` and falling back to direct 3D curve sampling.
fn extract_edge_polyline(
    edge: &Edge,
    mesh_res: &MeshResult,
    edge_poly_index: &HashMap<(usize, u64), (usize, usize)>,
    edge_poly_by_tshape: &HashMap<usize, (usize, usize)>,
    ang_defl: f64,
) -> Vec<f32> {
    let key = (
        edge.as_shape().tshape_addr(),
        edge.location().hash_code(),
    );
    if let Some(&(fi, entry_idx)) = edge_poly_index
        .get(&key)
        .or_else(|| edge_poly_by_tshape.get(&key.0))
    {
        if let (Some((_, Some(tri))), Some((me, polys))) = (
            mesh_res.faces.get(fi),
            mesh_res
                .edge_polys_by_face
                .get(fi)
                .and_then(|v| v.get(entry_idx)),
        ) {
            if let Some(poly) = polys.first() {
                if poly.nodes.len() >= 2 {
                    // the nodes are where the meshed edge is, whatever the place of its face
                    let rel_trsf = if edge.location().is_equal(me.location()) {
                        None
                    } else {
                        let rel = edge.location().multiplied(&me.location().inverted());
                        if rel.is_identity() {
                            None
                        } else {
                            Some(*rel.transformation())
                        }
                    };
                    let mut pts = Vec::with_capacity(poly.nodes.len() * 3);
                    let mut ok = true;
                    for &ni in &poly.nodes {
                        if ni == 0 || ni > tri.nodes.len() {
                            ok = false;
                            break;
                        }
                        let mut p = tri.nodes[ni - 1];
                        if let Some(ref trsf) = rel_trsf {
                            p.transform(trsf);
                        }
                        pts.push(p.x() as f32);
                        pts.push(p.y() as f32);
                        pts.push(p.z() as f32);
                    }
                    if ok && pts.len() >= 6 {
                        return pts;
                    }
                }
            }
        }
    }

    // Check free edge polygons produced by IncrementalMesh.
    for (fe, poly3d) in &mesh_res.free_edge_polys {
        if fe.as_shape().tshape_addr() == edge.as_shape().tshape_addr()
            && poly3d.nodes.len() >= 2
        {
            let rel_trsf = if edge.location().is_equal(fe.location()) {
                None
            } else {
                let rel = edge.location().multiplied(&fe.location().inverted());
                if rel.is_identity() {
                    None
                } else {
                    Some(*rel.transformation())
                }
            };
            let mut pts = Vec::with_capacity(poly3d.nodes.len() * 3);
            for p in &poly3d.nodes {
                let mut q = *p;
                if let Some(ref trsf) = rel_trsf {
                    q.transform(trsf);
                }
                pts.push(q.x() as f32);
                pts.push(q.y() as f32);
                pts.push(q.z() as f32);
            }
            if pts.len() >= 6 {
                return pts;
            }
        }
    }

    // Fallback: sample the 3D curve analytically.
    if let Ok((Some(curve), f, l)) = bt::curve_transformed(edge) {
        if f.is_finite() && l.is_finite() && (l - f).abs() > 1e-12 {
            let steps: usize = match curve.as_ref() {
                Curve::Line(_) => 1,
                Curve::Circle(_) => {
                    let step = ang_defl.max(0.05);
                    ((l - f).abs() / step).ceil().clamp(8.0, 128.0) as usize
                }
                _ => 32,
            };
            let mut pts = Vec::with_capacity((steps + 1) * 3);
            for i in 0..=steps {
                let t = f + (l - f) * (i as f64 / steps as f64);
                if let Ok(p) = curve.d0(t) {
                    pts.push(p.x() as f32);
                    pts.push(p.y() as f32);
                    pts.push(p.z() as f32);
                }
            }
            if pts.len() >= 6 {
                return pts;
            }
        }
    }

    // Last resort: edge endpoints from its vertices.
    let (v1, v2) = top_exp::vertices(edge, false);
    let (p1, p2) = (bt::pnt(&v1), bt::pnt(&v2));
    vec![
        p1.x() as f32,
        p1.y() as f32,
        p1.z() as f32,
        p2.x() as f32,
        p2.y() as f32,
        p2.z() as f32,
    ]
}

fn triangle_aspect(a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f64 {
    let d = |p: [f32; 3], q: [f32; 3]| {
        [
            (q[0] - p[0]) as f64,
            (q[1] - p[1]) as f64,
            (q[2] - p[2]) as f64,
        ]
    };
    let (u, v, w) = (d(a, b), d(b, c), d(c, a));
    let l2 = |x: [f64; 3]| x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    let lmax2 = l2(u).max(l2(v)).max(l2(w));
    let x = cross3(u, w);
    let area2 = l2(x).sqrt();
    if area2 <= 0.0 {
        return f64::INFINITY;
    }
    lmax2 / area2 * (3.0_f64.sqrt() / 2.0)
}

fn mesh_quality_json(mut asp: Vec<f64>) -> Value {
    if asp.is_empty() {
        return json!({
            "triangles": 0,
            "sliver_pct": 0.0,
            "p95_aspect": 0.0,
        });
    }
    asp.sort_by(f64::total_cmp);
    let n = asp.len();
    let slivers = asp.iter().filter(|&&a| a > SLIVER_ASPECT).count();
    let p95 = asp[((n - 1) as f64 * 0.95).round() as usize];
    let p95_clean = if p95.is_finite() { round1(p95) } else { 0.0 };
    json!({
        "triangles": n,
        "sliver_pct": round1(100.0 * slivers as f64 / n as f64),
        "p95_aspect": p95_clean,
    })
}

struct BuiltBody {
    json: Value,
    planar_faces: Vec<(String, Value)>,
    triangles: usize,
    mesh_secs: f64,
    mass_secs: f64,
}

fn build_body(body: &WorkerBody, quality: &str) -> Result<BuiltBody, String> {
    let bbox = compute_bbox(&body.shape);
    let faces = shape_faces_ordered(&body.shape);
    let inspected_faces: Vec<InspectedFace> = faces.iter().map(inspect_face_geom).collect();
    let mut sm = IndexedMapOfShape::new();
    top_exp::map_shapes(&body.shape, ShapeEnum::Solid, &mut sm);
    let is_solid = sm.extent() > 0;
    build_body_prepared(body, quality, bbox, is_solid, &faces, &inspected_faces)
}

fn build_body_prepared(
    body: &WorkerBody,
    quality: &str,
    bbox: Option<([f64; 3], [f64; 3])>,
    is_solid: bool,
    faces: &[Face],
    inspected_faces: &[InspectedFace],
) -> Result<BuiltBody, String> {
    let diag = bbox
        .map(|(mn, mx)| {
            ((mx[0] - mn[0]).powi(2) + (mx[1] - mn[1]).powi(2) + (mx[2] - mn[2]).powi(2)).sqrt()
        })
        .unwrap_or(100.0)
        .max(1e-3);
    let (quality_name, lin_defl, ang_defl) = quality_params(quality, diag);

    // 1. Tessellate via occt-mesh.
    let t_mesh = Instant::now();
    let mesher = IncrementalMesh::new(&body.shape, lin_defl, false, ang_defl);
    let mesh_res = mesher.into_result();
    let mesh_secs = t_mesh.elapsed().as_secs_f64();

    let mut positions: Vec<f32> = Vec::new();
    let mut normals: Vec<f32> = Vec::new();
    let mut indices: Vec<u32> = Vec::new();
    let mut face_ranges: Vec<(u32, u32, u32)> = Vec::with_capacity(faces.len());
    let mut face_sample_normals: Vec<Option<[f64; 3]>> = Vec::with_capacity(faces.len());

    for (fi, face) in faces.iter().enumerate() {
        let start = indices.len() as u32;
        let mut sample_n: Option<[f64; 3]> = None;

        if let Some((tri, rel_trsf)) = find_face_triangulation(&mesh_res, face) {
            let n_nodes = tri.nodes.len();
            if n_nodes > 0 && !tri.triangles.is_empty() {
                let reversed = face.orientation() == Orientation::Reversed;
                let surf_opt = bt::surface_transformed(face).ok().flatten();
                let has_uv = tri.has_uv_nodes();

                let mut world_pts: Vec<[f64; 3]> = Vec::with_capacity(n_nodes);
                for p in &tri.nodes {
                    let mut q: Pnt = *p;
                    if let Some(ref trsf) = rel_trsf {
                        q.transform(trsf);
                    }
                    world_pts.push([q.x(), q.y(), q.z()]);
                }

                // Compute smooth analytical surface normals at each node UV;
                // mark degenerate vertices as None so they fall back to triangle normals.
                let mut vert_normals: Vec<Option<[f64; 3]>> = vec![None; n_nodes];
                if let Some(ref surf) = surf_opt {
                    if has_uv {
                        for (vi, uv) in tri.uv_nodes.iter().enumerate() {
                            if let Ok(d1) = surf.d1(uv.x(), uv.y()) {
                                let du = [d1.d1u.x(), d1.d1u.y(), d1.d1u.z()];
                                let dv = [d1.d1v.x(), d1.d1v.y(), d1.d1v.z()];
                                let mut n = cross3(du, dv);
                                let nl = len3(n);
                                if nl > 1e-12 && nl.is_finite() {
                                    n = scale3(n, 1.0 / nl);
                                    if reversed {
                                        n = scale3(n, -1.0);
                                    }
                                    vert_normals[vi] = Some(n);
                                }
                            }
                        }
                    }
                }

                let mut accum_normals: Vec<[f64; 3]> = vec![[0.0; 3]; n_nodes];
                let base_vert = (positions.len() / 3) as u32;

                for &[n1, n2, n3] in &tri.triangles {
                    if n1 == 0 || n2 == 0 || n3 == 0 || n1 > n_nodes || n2 > n_nodes || n3 > n_nodes
                    {
                        continue;
                    }
                    let (i0, i1, i2) = if reversed {
                        (n1 - 1, n3 - 1, n2 - 1)
                    } else {
                        (n1 - 1, n2 - 1, n3 - 1)
                    };
                    indices.push(base_vert + i0 as u32);
                    indices.push(base_vert + i1 as u32);
                    indices.push(base_vert + i2 as u32);

                    if vert_normals[i0].is_none()
                        || vert_normals[i1].is_none()
                        || vert_normals[i2].is_none()
                    {
                        let p0 = world_pts[i0];
                        let p1 = world_pts[i1];
                        let p2 = world_pts[i2];
                        let e1 = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                        let e2 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                        let fnrm = cross3(e1, e2);
                        for idx in [i0, i1, i2] {
                            accum_normals[idx][0] += fnrm[0];
                            accum_normals[idx][1] += fnrm[1];
                            accum_normals[idx][2] += fnrm[2];
                        }
                    }
                }

                for vi in 0..n_nodes {
                    let p = world_pts[vi];
                    positions.push(p[0] as f32);
                    positions.push(p[1] as f32);
                    positions.push(p[2] as f32);

                    let n = match vert_normals[vi] {
                        Some(n) => n,
                        None => {
                            let acc = accum_normals[vi];
                            let nl = len3(acc);
                            if nl > 1e-12 && nl.is_finite() {
                                scale3(acc, 1.0 / nl)
                            } else {
                                [0.0, 0.0, 1.0]
                            }
                        }
                    };
                    if sample_n.is_none() {
                        sample_n = Some(n);
                    }
                    normals.push(n[0] as f32);
                    normals.push(n[1] as f32);
                    normals.push(n[2] as f32);
                }
            }
        }

        let count = (indices.len() as u32) - start;
        face_ranges.push((fi as u32, start, count));
        face_sample_normals.push(sample_n);
    }

    if !faces.is_empty() && indices.is_empty() {
        return Err(format!("body `{}` tessellation produced 0 triangles", body.id));
    }

    // 2. Face descriptors + planar face frames.
    let mut faces_json: Vec<Value> = Vec::with_capacity(faces.len());
    let mut planar_faces: Vec<(String, Value)> = Vec::new();
    let mut curved_face_flags: Vec<bool> = Vec::with_capacity(faces.len());

    for (fi, desc) in inspected_faces.iter().enumerate() {
        let (_, start, count) = face_ranges[fi];
        let name = body
            .face_names
            .get(fi)
            .cloned()
            .unwrap_or_else(|| format!("{}.f{fi}", body.id));
        curved_face_flags.push(desc.is_curved_for_stats);
        let normal = desc.plane_normal.or(face_sample_normals[fi]);

        if desc.surf_type == "plane" {
            if let Some(n) = normal {
                planar_faces.push((
                    format!("face:{name}"),
                    frame_json(&PlaneFrame::from_normal(desc.centroid, n)),
                ));
            }
        }

        faces_json.push(json!({
            "ref": format!("face:{name}"),
            "start": start,
            "count": count,
            "type": desc.surf_type,
            "area": desc.area,
            "origin": desc.centroid,
            "normal": normal,
            "axis": desc.axis.map(|(o, d)| json!({ "origin": o, "dir": d })),
            "radius": desc.radius,
        }));
    }

    // 3. Body kind (solid vs surface).
    let body_kind = if is_solid { "solid" } else { "surface" };

    // 4. Edge polylines.
    let mut edge_poly_index: HashMap<(usize, u64), (usize, usize)> = HashMap::new();
    let mut edge_poly_by_tshape: HashMap<usize, (usize, usize)> = HashMap::new();
    for (fi, list) in mesh_res.edge_polys_by_face.iter().enumerate() {
        for (ei, (me, polys)) in list.iter().enumerate() {
            if polys.first().is_some_and(|p| p.nodes.len() >= 2) {
                let taddr = me.as_shape().tshape_addr();
                edge_poly_index
                    .entry((taddr, me.location().hash_code()))
                    .or_insert((fi, ei));
                edge_poly_by_tshape.entry(taddr).or_insert((fi, ei));
            }
        }
    }

    let body_edges = compute_body_edges(&body.shape, &body.face_names);
    let mut edges_json: Vec<Value> = Vec::with_capacity(body_edges.len());
    for (edge, ename, adj_faces) in &body_edges {
        if bt::degenerated(edge) {
            continue;
        }
        let pts = extract_edge_polyline(
            edge,
            &mesh_res,
            &edge_poly_index,
            &edge_poly_by_tshape,
            ang_defl,
        );
        if pts.len() < 6 {
            continue;
        }
        let mut ej = json!({
            "ref": format!("edge:{ename}"),
            "points": base64_encode(&f32_slice_le_bytes(&pts)),
        });
        if !is_solid && adj_faces.len() == 1 {
            ej["free"] = json!(true);
        }
        edges_json.push(ej);
    }

    // 5. Mass properties (volume, area, com, inertia).
    let t_mass = Instant::now();
    let sp = surface_properties(&body.shape, false).ok();
    let area = sp.as_ref().map(|p| p.mass()).unwrap_or(0.0);
    let vp = if is_solid {
        body_volume_props(&body.shape)
    } else {
        None
    };
    let mass_json = if let Some(vp) = vp {
        let vol = vp.mass();
        let com = vp.centre_of_mass();
        let mut mj = json!({
            "volume": vol,
            "area": area,
            "com": [com.x(), com.y(), com.z()],
        });
        if vol > 0.0 {
            let im = vp.matrix_of_inertia();
            let inertia = [
                im.m[0][0], im.m[0][1], im.m[0][2],
                im.m[1][0], im.m[1][1], im.m[1][2],
                im.m[2][0], im.m[2][1], im.m[2][2],
            ];
            mj["inertia"] = json!(inertia);
        }
        mj
    } else if let Some(sp) = sp {
        let com = sp.centre_of_mass();
        json!({
            "volume": 0.0,
            "area": area,
            "com": [com.x(), com.y(), com.z()],
        })
    } else {
        Value::Null
    };
    let mass_secs = t_mass.elapsed().as_secs_f64();

    // 6. Mesh quality stats (matching gc-features mesh_stats_json).
    let mut all_aspects: Vec<f64> = Vec::with_capacity(indices.len() / 3);
    let mut curved_aspects: Vec<f64> = Vec::new();
    let vert_pos = |idx: u32| -> [f32; 3] {
        let k = idx as usize * 3;
        [positions[k], positions[k + 1], positions[k + 2]]
    };
    for &(fi, start, count) in &face_ranges {
        let is_curved = curved_face_flags.get(fi as usize).copied().unwrap_or(false);
        let slice = &indices[start as usize..(start + count) as usize];
        for tri in slice.as_chunks::<3>().0 {
            let a = triangle_aspect(vert_pos(tri[0]), vert_pos(tri[1]), vert_pos(tri[2]));
            all_aspects.push(a);
            if is_curved {
                curved_aspects.push(a);
            }
        }
    }
    let mesh_stats = json!({
        "quality": quality_name,
        "linear_mm": lin_defl,
        "angular_rad": ang_defl,
        "all": mesh_quality_json(all_aspects),
        "curved": mesh_quality_json(curved_aspects),
    });

    // 7. Base64-encode buffers + deterministic content hash.
    let pos_bytes = f32_slice_le_bytes(&positions);
    let nrm_bytes = f32_slice_le_bytes(&normals);
    let idx_bytes = u32_slice_le_bytes(&indices);

    let mut hasher = Fnv1a64::new();
    hasher.update(body.id.as_bytes());
    hasher.update(b"\0");
    hasher.update(body.name.as_bytes());
    hasher.update(b"\0");
    hasher.update(&pos_bytes);
    hasher.update(&nrm_bytes);
    hasher.update(&idx_bytes);
    for fnm in &body.face_names {
        hasher.update(fnm.as_bytes());
        hasher.update(b"|");
    }
    for enm in &body.edge_names {
        hasher.update(enm.as_bytes());
        hasher.update(b"|");
    }
    let hash = hasher.finish_hex();

    let triangles = indices.len() / 3;
    let body_json = json!({
        "id": body.id,
        "name": body.name,
        "hash": hash,
        "kind": body_kind,
        "positions": base64_encode(&pos_bytes),
        "normals": base64_encode(&nrm_bytes),
        "indices": base64_encode(&idx_bytes),
        "faces": faces_json,
        "edges": edges_json,
        "mass": mass_json,
        "bbox": bbox.map(|(mn, mx)| json!({ "min": mn, "max": mx })),
        "sheet": Value::Null,
        "color": Value::Null,
        "mesh_stats": mesh_stats,
    });

    Ok(BuiltBody {
        json: body_json,
        planar_faces,
        triangles,
        mesh_secs,
        mass_secs,
    })
}

/// Evaluate a PartStudio JSON and produce the full worker rebuild response (uncached).
///
/// - When ineligible: returns `{ "eligible": false, "fallback_reason": ..., "regen_ms": ... }`
///   immediately without spending any time on meshing or mass properties.
/// - When eligible: returns `{ "eligible": true, "result": <PartStudio JSON> }` matching
///   GraphiCAD's `to_json_with` schema.
pub fn build_worker_response(tab_kind: &Value, quality: &str) -> Value {
    build_worker_response_with_solved(tab_kind, quality, None)
}

/// Evaluate a PartStudio JSON with optional pre-solved `solved_sketches` (uncached).
pub fn build_worker_response_with_solved(
    tab_kind: &Value,
    quality: &str,
    solved_sketches: Option<&Value>,
) -> Value {
    build_worker_response_inner(tab_kind, quality, solved_sketches, None, None)
}

/// Evaluate a PartStudio JSON with two-level LRU caching:
/// - Level 1: Whole-studio response cache (`StudioCache`).
/// - Level 2: Per-body tessellation & descriptor cache (`BodyMeshCache`).
pub fn build_worker_response_cached(tab_kind: &Value, quality: &str, cache: &WorkerCache) -> Value {
    let t_lookup = Instant::now();
    let studio_key = studio_cache_key(tab_kind, quality);
    if let Some(hit) = cache.get_studio_by_key(studio_key, t_lookup) {
        return hit;
    }
    build_worker_response_inner(tab_kind, quality, None, Some(cache), Some(studio_key))
}

/// Evaluate a PartStudio JSON using a precomputed Level 1 `studio_key` (avoids
/// re-hashing the studio JSON when the caller already checked Level 1).
pub fn build_worker_response_cached_with_key(
    tab_kind: &Value,
    quality: &str,
    studio_key: u128,
    cache: &WorkerCache,
) -> Value {
    build_worker_response_cached_with_key_and_solved(tab_kind, quality, None, studio_key, cache)
}

/// Evaluate a PartStudio JSON using a precomputed Level 1 `studio_key` and optional
/// pre-solved `solved_sketches` from `gc-sketch`.
pub fn build_worker_response_cached_with_key_and_solved(
    tab_kind: &Value,
    quality: &str,
    solved_sketches: Option<&Value>,
    studio_key: u128,
    cache: &WorkerCache,
) -> Value {
    let t_lookup = Instant::now();
    if let Some(hit) = cache.get_studio_by_key(studio_key, t_lookup) {
        return hit;
    }
    build_worker_response_inner(
        tab_kind,
        quality,
        solved_sketches,
        Some(cache),
        Some(studio_key),
    )
}

fn build_worker_response_inner(
    tab_kind: &Value,
    quality: &str,
    solved_sketches: Option<&Value>,
    cache: Option<&WorkerCache>,
    studio_key: Option<u128>,
) -> Value {
    let t_total = Instant::now();
    let eval_res = eval_studio_for_worker_with_solved(tab_kind, solved_sketches);
    if !eval_res.eligible {
        let resp = json!({
            "eligible": false,
            "fallback_reason": eval_res.fallback_reason.unwrap_or_else(|| "ineligible".to_string()),
            "regen_ms": round2(eval_res.regen_ms),
        });
        if let (Some(c), Some(key)) = (cache, studio_key) {
            c.put_studio_by_key(key, resp.clone());
        }
        return resp;
    }

    let t_output = Instant::now();
    let mut planes = Map::new();
    for (k, v) in &eval_res.planes {
        planes.insert(format!("feature:{k}"), frame_json(v));
    }
    let sketch_frames: Map<String, Value> = eval_res
        .sketch_frames
        .iter()
        .map(|(k, v)| (k.clone(), frame_json(v)))
        .collect();

    let mut bodies_json: Vec<Value> = Vec::with_capacity(eval_res.bodies.len());
    let mut mesh_secs = 0.0_f64;
    let mut mass_secs = 0.0_f64;
    let mut triangles_sent = 0_usize;
    let mut bodies_reused = 0_usize;

    for body in &eval_res.bodies {
        if let Some(c) = cache {
            let prepared = prepare_body_fingerprint(body, quality);
            if let Some(cached) = c.get_body(prepared.key) {
                for (k, v) in cached.planar_faces {
                    planes.insert(k, v);
                }
                triangles_sent += cached.triangles;
                bodies_json.push(cached.json);
                bodies_reused += 1;
                continue;
            }
            match build_body_prepared(
                body,
                quality,
                prepared.bbox,
                prepared.is_solid,
                &prepared.faces,
                &prepared.inspected_faces,
            ) {
                Ok(built) => {
                    c.put_body(
                        prepared.key,
                        CachedBody {
                            json: built.json.clone(),
                            planar_faces: built.planar_faces.clone(),
                            triangles: built.triangles,
                        },
                    );
                    for (k, v) in built.planar_faces {
                        planes.insert(k, v);
                    }
                    mesh_secs += built.mesh_secs;
                    mass_secs += built.mass_secs;
                    triangles_sent += built.triangles;
                    bodies_json.push(built.json);
                }
                Err(reason) => {
                    let resp = json!({
                        "eligible": false,
                        "fallback_reason": reason,
                        "regen_ms": round2(eval_res.regen_ms),
                    });
                    if let Some(key) = studio_key {
                        c.put_studio_by_key(key, resp.clone());
                    }
                    return resp;
                }
            }
        } else {
            match build_body(body, quality) {
                Ok(built) => {
                    for (k, v) in built.planar_faces {
                        planes.insert(k, v);
                    }
                    mesh_secs += built.mesh_secs;
                    mass_secs += built.mass_secs;
                    triangles_sent += built.triangles;
                    bodies_json.push(built.json);
                }
                Err(reason) => {
                    return json!({
                        "eligible": false,
                        "fallback_reason": reason,
                        "regen_ms": round2(eval_res.regen_ms),
                    });
                }
            }
        }
    }

    let output_ms = round2(t_output.elapsed().as_secs_f64() * 1000.0);
    let total_ms = round2(t_total.elapsed().as_secs_f64() * 1000.0);
    let regen_ms = round2(eval_res.regen_ms);
    let mesh_ms = round2(mesh_secs * 1000.0);
    let mass_ms = round2(mass_secs * 1000.0);
    let bodies_sent = bodies_json.len();

    let resp = json!({
        "eligible": true,
        "result": {
            "bodies": bodies_json,
            "curves": [],
            "members": [],
            "r6": {},
            "features": eval_res.features_status,
            "planes": planes,
            "sketch_frames": sketch_frames,
            "projections": {},
            "sketch_bounds": {},
            "holes": [],
            "threads": [],
            "thread_models": {},
            "thread_cache": {},
            "timings": {
                "total_ms": total_ms,
                "regen_ms": regen_ms,
                "output_ms": output_ms,
                "mesh_ms": mesh_ms,
                "mass_ms": mass_ms,
                "triangles_sent": triangles_sent,
                "bodies_sent": bodies_sent,
                "bodies_reused": bodies_reused,
                "bodies_unchanged": bodies_reused,
                "cache": "miss",
                "kernel": "occt-rs",
            },
        },
    });

    if let (Some(c), Some(key)) = (cache, studio_key) {
        c.put_studio_by_key(key, resp.clone());
    }

    resp
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base64_decode(s: &str) -> Vec<u8> {
        let val = |b: u8| -> u8 {
            match b {
                b'A'..=b'Z' => b - b'A',
                b'a'..=b'z' => b - b'a' + 26,
                b'0'..=b'9' => b - b'0' + 52,
                b'+' => 62,
                b'/' => 63,
                _ => panic!("invalid base64 char: {}", b as char),
            }
        };
        let bytes = s.as_bytes();
        assert_eq!(bytes.len() % 4, 0);
        let mut out = Vec::with_capacity(bytes.len() / 4 * 3);
        for chunk in bytes.as_chunks::<4>().0 {
            let a = val(chunk[0]) as u32;
            let b = val(chunk[1]) as u32;
            let pad1 = chunk[2] == b'=';
            let pad2 = chunk[3] == b'=';
            let c = if pad1 { 0 } else { val(chunk[2]) as u32 };
            let d = if pad2 { 0 } else { val(chunk[3]) as u32 };
            let n = (a << 18) | (b << 12) | (c << 6) | d;
            out.push(((n >> 16) & 0xff) as u8);
            if !pad1 {
                out.push(((n >> 8) & 0xff) as u8);
            }
            if !pad2 {
                out.push((n & 0xff) as u8);
            }
        }
        out
    }

    fn decode_f32s(s: &str) -> Vec<f32> {
        let bytes = base64_decode(s);
        assert_eq!(bytes.len() % 4, 0);
        bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| f32::from_le_bytes(*c))
            .collect()
    }

    fn decode_u32s(s: &str) -> Vec<u32> {
        let bytes = base64_decode(s);
        assert_eq!(bytes.len() % 4, 0);
        bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect()
    }

    #[test]
    fn base64_matches_rfc4648_vectors() {
        assert_eq!(base64_encode(b""), "");
        assert_eq!(base64_encode(b"f"), "Zg==");
        assert_eq!(base64_encode(b"fo"), "Zm8=");
        assert_eq!(base64_encode(b"foo"), "Zm9v");
        assert_eq!(base64_encode(b"foob"), "Zm9vYg==");
        assert_eq!(base64_encode(b"fooba"), "Zm9vYmE=");
        assert_eq!(base64_encode(b"foobar"), "Zm9vYmFy");
    }

    #[test]
    fn box_hole_and_revolve_studio_returns_valid_worker_payload() {
        let studio = json!({
            "type": "part_studio",
            "collections": {
                "parts": {
                    "ex1": { "name": "Plate" }
                }
            },
            "features": {
                "pl1": {
                    "id": "pl1",
                    "name": "Offset Plane",
                    "kind": "plane",
                    "order": "a0",
                    "params": {
                        "base": { "v": ["plane:top"] },
                        "method": { "v": "offset" },
                        "offset": { "v": "15" }
                    }
                },
                "sk1": {
                    "id": "sk1",
                    "name": "Box Sketch",
                    "kind": "sketch",
                    "order": "a1",
                    "params": {
                        "plane": { "v": ["plane:top"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "p1", "x": 0.0, "y": 0.0},
                                    {"id": "p2", "x": 20.0, "y": 0.0},
                                    {"id": "p3", "x": 20.0, "y": 20.0},
                                    {"id": "p4", "x": 0.0, "y": 20.0}
                                ],
                                "entities": [
                                    {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                    {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                    {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                    {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                ]
                            }
                        }
                    }
                },
                "ex1": {
                    "id": "ex1",
                    "name": "Extrude 1",
                    "kind": "extrude",
                    "order": "a2",
                    "params": {
                        "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                        "depth": { "v": "10" },
                        "operation": { "v": "new" }
                    }
                },
                "sk_hole": {
                    "id": "sk_hole",
                    "name": "Hole Center",
                    "kind": "sketch",
                    "order": "a3",
                    "params": {
                        "plane": { "v": ["face:ex1.end"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "hc", "x": 0.0, "y": 0.0}
                                ],
                                "entities": []
                            }
                        }
                    }
                },
                "h1": {
                    "id": "h1",
                    "name": "Through Hole",
                    "kind": "hole",
                    "order": "a4",
                    "params": {
                        "points": { "v": ["spoint:sk_hole:hc"] },
                        "diameter": { "v": "6" },
                        "end": { "v": "through_all" },
                        "style": { "v": "simple" }
                    }
                },
                "sk_rev": {
                    "id": "sk_rev",
                    "name": "Revolve Profile",
                    "kind": "sketch",
                    "order": "a5",
                    "params": {
                        "plane": { "v": ["plane:front"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "r1", "x": 35.0, "y": 0.0},
                                    {"id": "r2", "x": 40.0, "y": 0.0},
                                    {"id": "r3", "x": 40.0, "y": 10.0},
                                    {"id": "r4", "x": 35.0, "y": 10.0},
                                    {"id": "a1", "x": 30.0, "y": 0.0},
                                    {"id": "a2", "x": 30.0, "y": 10.0}
                                ],
                                "entities": [
                                    {"id": "re1", "type": "line", "p1": "r1", "p2": "r2"},
                                    {"id": "re2", "type": "line", "p1": "r2", "p2": "r3"},
                                    {"id": "re3", "type": "line", "p1": "r3", "p2": "r4"},
                                    {"id": "re4", "type": "line", "p1": "r4", "p2": "r1"},
                                    {"id": "ax", "type": "line", "p1": "a1", "p2": "a2", "construction": true}
                                ]
                            }
                        }
                    }
                },
                "rev1": {
                    "id": "rev1",
                    "name": "Ring",
                    "kind": "revolve",
                    "order": "a6",
                    "params": {
                        "profiles": { "v": ["region:sk_rev:re1+re2+re3+re4"] },
                        "axis": { "v": ["sline:sk_rev:ax"] },
                        "angle": { "v": "360 deg" },
                        "operation": { "v": "new" }
                    }
                },
                "sup1": {
                    "id": "sup1",
                    "name": "Suppressed Sheet Metal",
                    "kind": "sheet_metal",
                    "order": "a7",
                    "suppressed": true,
                    "params": {}
                }
            }
        });

        let resp = build_worker_response(&studio, "standard");
        assert_eq!(resp["eligible"], true, "unexpected response: {resp}");

        let res = &resp["result"];
        assert_eq!(res["timings"]["kernel"], "occt-rs");
        assert_eq!(res["timings"]["cache"], "miss");
        assert_eq!(res["timings"]["bodies_unchanged"], 0);
        assert_eq!(res["timings"]["bodies_sent"], 2);
        assert!(res["timings"]["triangles_sent"].as_u64().unwrap() > 20);

        // Suppressed feature must still be eligible and marked suppressed.
        assert_eq!(res["features"]["sup1"]["status"], "ok");
        assert_eq!(res["features"]["sup1"]["message"], "suppressed");
        assert_eq!(res["features"]["ex1"]["status"], "ok");

        // Datum plane + sketch frames + planar face frames in top-level maps.
        assert!(res["planes"]["feature:pl1"].is_object());
        assert!(res["planes"]["face:ex1.end"].is_object());
        assert!(res["sketch_frames"]["sk1"].is_object());
        assert!(res["sketch_frames"]["sk_rev"].is_object());

        let bodies = res["bodies"].as_array().unwrap();
        assert_eq!(bodies.len(), 2);

        // Body 1: 20x20x10 box minus r=3 through-hole -> volume = 4000 - pi*9*10 ≈ 3717.2567
        let plate = bodies.iter().find(|b| b["id"] == "ex1").unwrap();
        assert_eq!(plate["name"], "Plate");
        assert_eq!(plate["kind"], "solid");
        assert_eq!(plate["hash"].as_str().unwrap().len(), 16);

        let pos = decode_f32s(plate["positions"].as_str().unwrap());
        let nrm = decode_f32s(plate["normals"].as_str().unwrap());
        let idx = decode_u32s(plate["indices"].as_str().unwrap());
        assert!(!pos.is_empty());
        assert_eq!(pos.len(), nrm.len());
        assert_eq!(pos.len() % 3, 0);
        assert!(!idx.is_empty());
        assert_eq!(idx.len() % 3, 0);
        let max_v = (pos.len() / 3) as u32;
        assert!(idx.iter().all(|&i| i < max_v));

        // Verify normals are unit vectors.
        for n in nrm.as_chunks::<3>().0 {
            let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            assert!((l - 1.0).abs() < 1e-3, "non-unit normal: {n:?} (len={l})");
        }

        // Verify faces include face:ex1.end and face:ex1.start with outward normals.
        let faces = plate["faces"].as_array().unwrap();
        let end_face = faces.iter().find(|f| f["ref"] == "face:ex1.end").unwrap();
        let start_face = faces.iter().find(|f| f["ref"] == "face:ex1.start").unwrap();
        assert!((end_face["normal"][2].as_f64().unwrap() - 1.0).abs() < 1e-4);
        assert!((start_face["normal"][2].as_f64().unwrap() + 1.0).abs() < 1e-4);
        // Verify triangle normals on face:ex1.start match outward [0, 0, -1] (tests Reversed flip).
        let s_start = start_face["start"].as_u64().unwrap() as usize;
        let s_count = start_face["count"].as_u64().unwrap() as usize;
        assert!(s_count >= 3);
        let first_vi = idx[s_start] as usize;
        assert!(
            (nrm[first_vi * 3 + 2] + 1.0).abs() < 1e-3,
            "start face vertex normal z={}",
            nrm[first_vi * 3 + 2]
        );
        assert!(faces.iter().any(|f| f["type"] == "cylinder"));
        for f in faces {
            let start = f["start"].as_u64().unwrap() as usize;
            let count = f["count"].as_u64().unwrap() as usize;
            assert_eq!(count % 3, 0);
            assert!(start + count <= idx.len());
        }

        // Verify edges have `edge:` prefix and valid float polylines.
        let edges = plate["edges"].as_array().unwrap();
        assert!(!edges.is_empty());
        for e in edges {
            assert!(e["ref"].as_str().unwrap().starts_with("edge:"));
            let pts = decode_f32s(e["points"].as_str().unwrap());
            assert!(pts.len() >= 6 && pts.len().is_multiple_of(3));
        }

        let expected_plate_vol = 20.0 * 20.0 * 10.0 - std::f64::consts::PI * 3.0 * 3.0 * 10.0;
        let plate_vol = plate["mass"]["volume"].as_f64().unwrap();
        assert!(
            (plate_vol - expected_plate_vol).abs() / expected_plate_vol < 1e-4,
            "plate_vol={plate_vol}, expected={expected_plate_vol}"
        );
        assert_eq!(plate["mass"]["inertia"].as_array().unwrap().len(), 9);

        // Body 2: revolved ring (R_in=5, R_out=10, h=10) -> vol = pi*(100 - 25)*10 = 750*pi ≈ 2356.1945
        let ring = bodies.iter().find(|b| b["id"] == "rev1").unwrap();
        assert_eq!(ring["name"], "Part 2");
        let expected_ring_vol = std::f64::consts::PI * (10.0 * 10.0 - 5.0 * 5.0) * 10.0;
        let ring_vol = ring["mass"]["volume"].as_f64().unwrap();
        assert!(
            (ring_vol - expected_ring_vol).abs() / expected_ring_vol < 1e-4,
            "ring_vol={ring_vol}, expected={expected_ring_vol}"
        );
        let ring_idx = decode_u32s(ring["indices"].as_str().unwrap());
        assert!(ring_idx.len() >= 36);
    }

    #[test]
    fn unsupported_feature_returns_ineligible_fast() {
        let studio = json!({
            "type": "part_studio",
            "features": {
                "imp1": {
                    "id": "imp1",
                    "name": "STEP Import",
                    "kind": "import",
                    "order": "a",
                    "params": {}
                }
            }
        });
        let t0 = Instant::now();
        let resp = build_worker_response(&studio, "standard");
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

        assert_eq!(resp["eligible"], false);
        let reason = resp["fallback_reason"].as_str().unwrap();
        assert!(reason.contains("import"), "reason={reason}");
        assert!(resp.get("result").is_none());
        assert!(elapsed_ms < 50.0, "took too long: {elapsed_ms} ms");

        let sm_studio = json!({
            "type": "part_studio",
            "features": {
                "sm1": {
                    "id": "sm1",
                    "name": "Sheet Metal",
                    "kind": "sheet_metal",
                    "order": "a",
                    "params": {}
                }
            }
        });
        let sm_resp = build_worker_response(&sm_studio, "standard");
        assert_eq!(sm_resp["eligible"], false);
        assert!(sm_resp["fallback_reason"]
            .as_str()
            .unwrap()
            .contains("sheet_metal"));
    }

    #[test]
    fn translated_body_mesh_vertices_stay_inside_bbox() {
        let studio = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1",
                    "name": "Sketch 1",
                    "kind": "sketch",
                    "order": "a",
                    "params": {
                        "plane": { "v": ["plane:top"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "p1", "x": 0.0, "y": 0.0},
                                    {"id": "p2", "x": 10.0, "y": 0.0},
                                    {"id": "p3", "x": 10.0, "y": 10.0},
                                    {"id": "p4", "x": 0.0, "y": 10.0}
                                ],
                                "entities": [
                                    {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                    {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                    {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                    {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                ]
                            }
                        }
                    }
                },
                "ex1": {
                    "id": "ex1",
                    "name": "Box",
                    "kind": "extrude",
                    "order": "b",
                    "params": {
                        "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                        "depth": { "v": "10" },
                        "operation": { "v": "new" }
                    }
                },
                "tr1": {
                    "id": "tr1",
                    "name": "Move",
                    "kind": "transform",
                    "order": "c",
                    "params": {
                        "bodies": { "v": ["body:ex1"] },
                        "method": { "v": "translate" },
                        "dx": { "v": "100" },
                        "dy": { "v": "50" },
                        "dz": { "v": "25" }
                    }
                }
            }
        });

        let resp = build_worker_response(&studio, "draft");
        assert_eq!(resp["eligible"], true, "resp={resp}");
        let body = &resp["result"]["bodies"][0];
        let bmin = body["bbox"]["min"].as_array().unwrap();
        let bmax = body["bbox"]["max"].as_array().unwrap();
        let min = [
            bmin[0].as_f64().unwrap(),
            bmin[1].as_f64().unwrap(),
            bmin[2].as_f64().unwrap(),
        ];
        let max = [
            bmax[0].as_f64().unwrap(),
            bmax[1].as_f64().unwrap(),
            bmax[2].as_f64().unwrap(),
        ];
        assert!((min[0] - 100.0).abs() < 1e-3);
        assert!((max[0] - 110.0).abs() < 1e-3);

        let pos = decode_f32s(body["positions"].as_str().unwrap());
        for p in pos.as_chunks::<3>().0 {
            for k in 0..3 {
                assert!(
                    (p[k] as f64) >= min[k] - 1e-2 && (p[k] as f64) <= max[k] + 1e-2,
                    "vertex {p:?} outside bbox min={min:?} max={max:?}"
                );
            }
        }
    }

    fn box_with_hole_studio(hole_x: f64, hole_y: f64, add_second_body: bool) -> Value {
        let mut features = Map::new();
        features.insert(
            "sk1".to_string(),
            json!({
                "id": "sk1",
                "name": "Box Sketch",
                "kind": "sketch",
                "order": "a1",
                "params": {
                    "plane": { "v": ["plane:top"] },
                    "geometry": {
                        "v": {
                            "points": [
                                {"id": "p1", "x": 0.0, "y": 0.0},
                                {"id": "p2", "x": 20.0, "y": 0.0},
                                {"id": "p3", "x": 20.0, "y": 20.0},
                                {"id": "p4", "x": 0.0, "y": 20.0}
                            ],
                            "entities": [
                                {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                            ]
                        }
                    }
                }
            }),
        );
        features.insert(
            "ex1".to_string(),
            json!({
                "id": "ex1",
                "name": "Extrude 1",
                "kind": "extrude",
                "order": "a2",
                "params": {
                    "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                    "depth": { "v": "10" },
                    "operation": { "v": "new" }
                }
            }),
        );
        features.insert(
            "sk_hole".to_string(),
            json!({
                "id": "sk_hole",
                "name": "Hole Center",
                "kind": "sketch",
                "order": "a3",
                "params": {
                    "plane": { "v": ["face:ex1.end"] },
                    "geometry": {
                        "v": {
                            "points": [
                                {"id": "hc", "x": hole_x, "y": hole_y}
                            ],
                            "entities": []
                        }
                    }
                }
            }),
        );
        features.insert(
            "h1".to_string(),
            json!({
                "id": "h1",
                "name": "Through Hole",
                "kind": "hole",
                "order": "a4",
                "params": {
                    "points": { "v": ["spoint:sk_hole:hc"] },
                    "diameter": { "v": "6" },
                    "end": { "v": "through_all" },
                    "style": { "v": "simple" }
                }
            }),
        );
        if add_second_body {
            features.insert(
                "sk2".to_string(),
                json!({
                    "id": "sk2",
                    "name": "Second Box Sketch",
                    "kind": "sketch",
                    "order": "a5",
                    "params": {
                        "plane": { "v": ["plane:top"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "q1", "x": 40.0, "y": 0.0},
                                    {"id": "q2", "x": 50.0, "y": 0.0},
                                    {"id": "q3", "x": 50.0, "y": 10.0},
                                    {"id": "q4", "x": 40.0, "y": 10.0}
                                ],
                                "entities": [
                                    {"id": "f1", "type": "line", "p1": "q1", "p2": "q2"},
                                    {"id": "f2", "type": "line", "p1": "q2", "p2": "q3"},
                                    {"id": "f3", "type": "line", "p1": "q3", "p2": "q4"},
                                    {"id": "f4", "type": "line", "p1": "q4", "p2": "q1"}
                                ]
                            }
                        }
                    }
                }),
            );
            features.insert(
                "ex2".to_string(),
                json!({
                    "id": "ex2",
                    "name": "Extrude 2",
                    "kind": "extrude",
                    "order": "a6",
                    "params": {
                        "profiles": { "v": ["region:sk2:f1+f2+f3+f4"] },
                        "depth": { "v": "5" },
                        "operation": { "v": "new" }
                    }
                }),
            );
        }
        json!({
            "type": "part_studio",
            "features": features,
        })
    }

    #[test]
    fn level1_studio_cache_hit_returns_identical_payload_sub_ms() {
        let cache = WorkerCache::with_limits(8 * 1024 * 1024, 32, 8 * 1024 * 1024, 64);
        let studio = box_with_hole_studio(0.0, 0.0, false);

        let r1 = build_worker_response_cached(&studio, "standard", &cache);
        assert_eq!(r1["eligible"], true, "r1={r1}");
        assert_eq!(r1["result"]["timings"]["cache"], "miss");
        assert_eq!(r1["result"]["timings"]["bodies_reused"], 0);
        let s1 = cache.stats();
        assert_eq!(s1.studio_hits, 0);
        assert_eq!(s1.studio_entries, 1);
        assert_eq!(s1.body_entries, 1);
        assert!(s1.studio_bytes > 0);

        let t0 = Instant::now();
        let r2 = build_worker_response_cached(&studio, "standard", &cache);
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(r2["eligible"], true);
        assert_eq!(r2["result"]["timings"]["cache"], "hit");
        assert_eq!(r2["result"]["timings"]["regen_ms"], 0.0);
        assert_eq!(r2["result"]["timings"]["mesh_ms"], 0.0);
        assert_eq!(r2["result"]["timings"]["mass_ms"], 0.0);
        assert!(
            r2["result"]["timings"]["total_ms"].as_f64().unwrap() < 1.0,
            "cached lookup total_ms={}",
            r2["result"]["timings"]["total_ms"]
        );
        assert!(wall_ms < 2.0, "wall_ms={wall_ms}");
        assert_eq!(r1["result"]["bodies"], r2["result"]["bodies"]);
        assert_eq!(r1["result"]["planes"], r2["result"]["planes"]);
        assert_eq!(cache.stats().studio_hits, 1);

        // Changing quality must miss Level 1 and Level 2.
        let r3 = build_worker_response_cached(&studio, "draft", &cache);
        assert_eq!(r3["result"]["timings"]["cache"], "miss");
        assert_eq!(r3["result"]["timings"]["bodies_reused"], 0);
        assert_eq!(cache.stats().studio_entries, 2);
        assert_eq!(cache.stats().body_entries, 2);
    }

    #[test]
    fn level2_body_cache_reuses_unchanged_body_when_adding_second_body() {
        let cache = WorkerCache::with_limits(8 * 1024 * 1024, 32, 8 * 1024 * 1024, 64);
        let studio1 = box_with_hole_studio(0.0, 0.0, false);
        let studio2 = box_with_hole_studio(0.0, 0.0, true);

        let r1 = build_worker_response_cached(&studio1, "standard", &cache);
        assert_eq!(r1["eligible"], true, "r1={r1}");
        assert_eq!(cache.stats().body_hits, 0);
        assert_eq!(cache.stats().body_entries, 1);

        // Adding an independent Body 2 misses Level 1, hits Level 2 for Body 1,
        // and freshly meshes Body 2.
        let r2 = build_worker_response_cached(&studio2, "standard", &cache);
        assert_eq!(r2["eligible"], true, "r2={r2}");
        assert_eq!(r2["result"]["timings"]["cache"], "miss");
        assert_eq!(r2["result"]["timings"]["bodies_sent"], 2);
        assert_eq!(r2["result"]["timings"]["bodies_reused"], 1);
        assert_eq!(r2["result"]["timings"]["bodies_unchanged"], 1);
        assert_eq!(cache.stats().body_hits, 1);
        assert_eq!(cache.stats().body_entries, 2);

        let b1_first = &r1["result"]["bodies"][0];
        let b1_second = r2["result"]["bodies"]
            .as_array()
            .unwrap()
            .iter()
            .find(|b| b["id"] == "ex1")
            .unwrap();
        let b2_second = r2["result"]["bodies"]
            .as_array()
            .unwrap()
            .iter()
            .find(|b| b["id"] == "ex2")
            .unwrap();
        assert_eq!(b1_first, b1_second);
        let vol2 = b2_second["mass"]["volume"].as_f64().unwrap();
        assert!((vol2 - 500.0).abs() < 1e-3, "vol2={vol2}");
    }

    #[test]
    fn level2_geometric_fingerprint_prevents_false_hit_on_moved_hole() {
        let cache = WorkerCache::with_limits(8 * 1024 * 1024, 32, 8 * 1024 * 1024, 64);

        // Two studios with identical outer 20x20x10 box bbox, identical volume,
        // identical surface area, identical topology counts, and identical face names,
        // differing ONLY in the hole position on the top face: (-4,-4) vs (+4,+4).
        let studio_a = box_with_hole_studio(-4.0, -4.0, false);
        let studio_b = box_with_hole_studio(4.0, 4.0, false);

        let ra = build_worker_response_cached(&studio_a, "standard", &cache);
        assert_eq!(ra["eligible"], true, "ra={ra}");
        assert_eq!(cache.stats().body_hits, 0);

        let rb = build_worker_response_cached(&studio_b, "standard", &cache);
        assert_eq!(rb["eligible"], true, "rb={rb}");
        assert_eq!(
            rb["result"]["timings"]["bodies_reused"], 0,
            "moved hole must NOT falsely hit Level 2 body cache"
        );
        assert_eq!(cache.stats().body_hits, 0);
        assert_eq!(cache.stats().body_entries, 2);

        let ba = &ra["result"]["bodies"][0];
        let bb = &rb["result"]["bodies"][0];
        // Confirm volumes & bboxes really are equal, so only the geometric face
        // fingerprint differentiated them.
        let va = ba["mass"]["volume"].as_f64().unwrap();
        let vb = bb["mass"]["volume"].as_f64().unwrap();
        assert!((va - vb).abs() < 1e-4, "va={va} vb={vb}");
        assert_eq!(ba["bbox"], bb["bbox"]);
        assert_ne!(ba["hash"], bb["hash"]);

        let cyl_a = ba["faces"]
            .as_array()
            .unwrap()
            .iter()
            .find(|f| f["type"] == "cylinder")
            .unwrap();
        let cyl_b = bb["faces"]
            .as_array()
            .unwrap()
            .iter()
            .find(|f| f["type"] == "cylinder")
            .unwrap();
        let dx = (cyl_b["origin"][0].as_f64().unwrap() - cyl_a["origin"][0].as_f64().unwrap()).abs();
        let dy = (cyl_b["origin"][1].as_f64().unwrap() - cyl_a["origin"][1].as_f64().unwrap()).abs();
        assert!(dx > 7.5 && dy > 7.5, "cyl_a={cyl_a} cyl_b={cyl_b}");
    }

    #[test]
    fn strict_lru_eviction_respects_byte_budget() {
        // 1. Direct unit test of LruCache byte budget + recency order.
        let mut lru: LruCache<&'static str> = LruCache::new(250, 10);
        assert!(lru.insert(1, "one", 100));
        assert!(lru.insert(2, "two", 100));
        assert_eq!(lru.len(), 2);
        assert_eq!(lru.total_bytes(), 200);

        // Touch key 1 so key 2 becomes least-recently-used.
        assert_eq!(lru.get(1), Some(&"one"));

        // Inserting key 3 (100 bytes) would exceed 250 bytes -> must evict key 2.
        assert!(lru.insert(3, "three", 100));
        assert_eq!(lru.len(), 2);
        assert_eq!(lru.total_bytes(), 200);
        assert!(lru.total_bytes() <= 250);
        assert_eq!(lru.get(2), None);
        assert_eq!(lru.get(1), Some(&"one"));
        assert_eq!(lru.get(3), Some(&"three"));

        // Oversized entry (> max_bytes) is never stored and never breaches budget.
        assert!(!lru.insert(4, "huge", 300));
        assert!(lru.total_bytes() <= 250);

        // 2. End-to-end WorkerCache byte budget enforcement across real studios.
        let probe = build_worker_response(&box_with_hole_studio(0.0, 0.0, false), "draft");
        let one_studio_bytes = estimate_json_bytes(&probe);
        // Allow ~1.5x one studio in Level 1 so inserting a 2nd studio evicts the 1st.
        let studio_budget = one_studio_bytes + one_studio_bytes / 2;
        let cache = WorkerCache::with_limits(studio_budget, 16, studio_budget, 16);

        let st1 = box_with_hole_studio(-2.0, 0.0, false);
        let st2 = box_with_hole_studio(2.0, 0.0, false);
        let _ = build_worker_response_cached(&st1, "draft", &cache);
        assert_eq!(cache.stats().studio_entries, 1);
        assert!(cache.stats().studio_bytes <= studio_budget);

        let _ = build_worker_response_cached(&st2, "draft", &cache);
        let st = cache.stats();
        assert_eq!(st.studio_entries, 1, "older studio must have been evicted");
        assert!(
            st.studio_bytes <= studio_budget,
            "studio_bytes={} > budget={studio_budget}",
            st.studio_bytes
        );
        assert!(
            st.body_bytes <= studio_budget,
            "body_bytes={} > budget={studio_budget}",
            st.body_bytes
        );

        // st2 is still hot (hit), while st1 was evicted (miss).
        let r2_hit = build_worker_response_cached(&st2, "draft", &cache);
        assert_eq!(r2_hit["result"]["timings"]["cache"], "hit");
        let r1_miss = build_worker_response_cached(&st1, "draft", &cache);
        assert_eq!(r1_miss["result"]["timings"]["cache"], "miss");
    }

    #[test]
    fn level1_negative_cache_skips_repeat_eval_for_ineligible_studio() {
        let cache = WorkerCache::with_limits(8 * 1024 * 1024, 32, 8 * 1024 * 1024, 64);
        let ineligible_studio = json!({
            "type": "part_studio",
            "variables": {},
            "features": {
                "imp": {
                    "id": "imp", "name": "Import", "order": "a", "kind": "import",
                    "params": {}
                }
            }
        });
        let r1 = build_worker_response_cached(&ineligible_studio, "standard", &cache);
        assert_eq!(r1["eligible"], false);
        assert!(r1.get("cache").is_none());

        let r2 = build_worker_response_cached(&ineligible_studio, "standard", &cache);
        assert_eq!(r2["eligible"], false);
        assert_eq!(r2["cache"], "hit");
        assert_eq!(r2["regen_ms"], 0.0);
        assert_eq!(cache.stats().studio_hits, 1);
    }

    /// A motion sweep's solid has free-form faces (helicoids here): its volume must read as
    /// exactly as Thrivima's OCCT path reads it, not to the fixed Gauss rule's ~1e-4.
    #[test]
    fn a_swept_solid_reports_its_exact_volume() {
        // A pin r = 2 at R = 10 (z −5 to 15), screwed half a turn about z rising 4 per turn, kept
        // as a new body: a point of the annulus 8 < r < 12 is covered over an angle interval of
        // length L, at heights spanning 20 + 4·L/2π. Integrated, ∫ r·(20·(π + 2α) + 4α) dr with
        // ∫ 2α·r dr = 4π (the pin's disk) is 888π.
        let studio = json!({
            "type": "part_studio",
            "variables": {},
            "features": {
                "sk_pin": {
                    "id": "sk_pin", "name": "Pin", "kind": "sketch", "order": "a1",
                    "params": {
                        "plane": { "t": "refs", "v": ["frame:0,0,-5;0,0,1;1,0,0"] },
                        "geometry": { "t": "json", "v": {
                            "points": [{ "id": "c", "x": 10.0, "y": 0.0 }],
                            "entities": [{ "id": "c1", "type": "circle", "center": "c", "r": 2.0 }]
                        }}
                    }
                },
                "pin": {
                    "id": "pin", "name": "Pin", "kind": "extrude", "order": "a2",
                    "params": {
                        "depth": { "t": "expr", "v": "20 mm" },
                        "operation": { "t": "choice", "v": "new" },
                        "profiles": { "t": "refs", "v": ["region:sk_pin:c1"] }
                    }
                },
                "ms": {
                    "id": "ms", "name": "Motion sweep", "kind": "motion_sweep", "order": "a3",
                    "params": {
                        "tool": { "t": "refs", "v": ["body:pin"] },
                        "motion": { "t": "choice", "v": "screw" },
                        "axis": { "t": "refs", "v": ["axis:z"] },
                        "angle": { "t": "expr", "v": "180 deg" },
                        "pitch": { "t": "expr", "v": "4 mm" },
                        "operation": { "t": "choice", "v": "new" },
                        "keep_tool": { "t": "bool", "v": true }
                    }
                }
            }
        });
        let resp = build_worker_response(&studio, "draft");
        assert_eq!(resp["eligible"], true, "{resp}");
        let res = &resp["result"];
        assert_eq!(
            res["features"]["ms"]["status"], "ok",
            "{}",
            res["features"]["ms"]
        );
        let bodies = res["bodies"].as_array().unwrap();
        let swept = bodies
            .iter()
            .find(|b| b["id"] == "ms")
            .expect("the swept body");
        let v = swept["mass"]["volume"].as_f64().unwrap();
        let want = 888.0 * std::f64::consts::PI;
        assert!((v - want).abs() < 1e-6 * want, "{v} vs {want}");
        let pin = bodies
            .iter()
            .find(|b| b["id"] == "pin")
            .expect("the pin is kept");
        let vp = pin["mass"]["volume"].as_f64().unwrap();
        assert!((vp - 80.0 * std::f64::consts::PI).abs() < 1e-9 * vp, "{vp}");
    }
}
