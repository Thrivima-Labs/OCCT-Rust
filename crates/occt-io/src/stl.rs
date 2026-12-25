// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! Binary and ASCII STL reader, B-Rep shape builder (`stl_to_shape`), and tessellated writer.

use std::fmt::Write as _;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_geom::{Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_mesh::IncrementalMesh;
use occt_sewing::Sewing;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum, Shell};

use crate::error::{IoError, Result};

/// A single triangle facet in an STL mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StlTriangle {
    pub normal: [f32; 3],
    pub v: [[f32; 3]; 3],
}

/// Collection of triangular facets read from or ready to write to STL.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StlMesh {
    pub triangles: Vec<StlTriangle>,
}

impl StlMesh {
    /// Axis-aligned bounding box `([xmin, ymin, zmin], [xmax, ymax, zmax])`, or `None` if empty.
    pub fn bounding_box(&self) -> Option<([f64; 3], [f64; 3])> {
        if self.triangles.is_empty() {
            return None;
        }
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for t in &self.triangles {
            for p in &t.v {
                for axis in 0..3 {
                    let c = f64::from(p[axis]);
                    if c < min[axis] {
                        min[axis] = c;
                    }
                    if c > max[axis] {
                        max[axis] = c;
                    }
                }
            }
        }
        Some((min, max))
    }

    /// Signed volume of the closed triangle mesh via the divergence theorem (`1/6 * sum v0 . (v1 x v2)`).
    pub fn signed_volume(&self) -> f64 {
        let mut vol6 = 0.0_f64;
        for t in &self.triangles {
            let a = [f64::from(t.v[0][0]), f64::from(t.v[0][1]), f64::from(t.v[0][2])];
            let b = [f64::from(t.v[1][0]), f64::from(t.v[1][1]), f64::from(t.v[1][2])];
            let c = [f64::from(t.v[2][0]), f64::from(t.v[2][1]), f64::from(t.v[2][2])];
            let cx = b[1] * c[2] - b[2] * c[1];
            let cy = b[2] * c[0] - b[0] * c[2];
            let cz = b[0] * c[1] - b[1] * c[0];
            vol6 += a[0] * cx + a[1] * cy + a[2] * cz;
        }
        vol6 / 6.0
    }
}

/// Cross product and length-squared check for triangle degeneracy.
#[inline]
fn triangle_cross_f64(v0: [f64; 3], v1: [f64; 3], v2: [f64; 3]) -> ([f64; 3], f64) {
    let e1 = [v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]];
    let e2 = [v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]];
    let cx = e1[1] * e2[2] - e1[2] * e2[1];
    let cy = e1[2] * e2[0] - e1[0] * e2[2];
    let cz = e1[0] * e2[1] - e1[1] * e2[0];
    ([cx, cy, cz], cx * cx + cy * cy + cz * cz)
}

#[inline]
fn is_finite_tri(v: &[[f32; 3]; 3]) -> bool {
    v.iter().all(|p| p.iter().all(|c| c.is_finite()))
}

#[inline]
fn normalize_or_compute_normal(stored: [f32; 3], v: &[[f32; 3]; 3]) -> Option<[f32; 3]> {
    if !is_finite_tri(v) {
        return None;
    }
    let p0 = [f64::from(v[0][0]), f64::from(v[0][1]), f64::from(v[0][2])];
    let p1 = [f64::from(v[1][0]), f64::from(v[1][1]), f64::from(v[1][2])];
    let p2 = [f64::from(v[2][0]), f64::from(v[2][1]), f64::from(v[2][2])];
    let (cross, len2) = triangle_cross_f64(p0, p1, p2);
    // Skip zero-area degenerate triangles.
    if !len2.is_finite() || len2 <= 1e-24 {
        return None;
    }
    let sn2 = f64::from(stored[0]).powi(2)
        + f64::from(stored[1]).powi(2)
        + f64::from(stored[2]).powi(2);
    if stored.iter().all(|c| c.is_finite()) && sn2 > 1e-24 {
        let inv = 1.0 / sn2.sqrt();
        Some([
            (f64::from(stored[0]) * inv) as f32,
            (f64::from(stored[1]) * inv) as f32,
            (f64::from(stored[2]) * inv) as f32,
        ])
    } else {
        let inv = 1.0 / len2.sqrt();
        Some([(cross[0] * inv) as f32, (cross[1] * inv) as f32, (cross[2] * inv) as f32])
    }
}

/// Read an STL file (binary or ASCII) from raw bytes, auto-detecting the format.
///
/// Correctly distinguishes binary STLs whose 80-byte header begins with `"solid "` by checking
/// `84 + 50 * n_tri == bytes.len()`. Degenerate zero-area triangles are skipped.
pub fn read_stl(bytes: &[u8]) -> Result<StlMesh> {
    if bytes.is_empty() {
        return Err(IoError::InvalidFormat("empty STL input".into()));
    }

    // Binary STL check: 80-byte header + 4-byte LE triangle count + 50 bytes per triangle.
    if bytes.len() >= 84 {
        let n_tri = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        if let Some(expected_len) = n_tri.checked_mul(50).and_then(|n| n.checked_add(84)) {
            if expected_len == bytes.len() {
                return parse_stl_binary(bytes, n_tri);
            }
        }
    }

    // Otherwise parse as ASCII STL.
    parse_stl_ascii(bytes)
}

fn read_f32_le(bytes: &[u8], offset: usize) -> f32 {
    f32::from_le_bytes([
        bytes[offset],
        bytes[offset + 1],
        bytes[offset + 2],
        bytes[offset + 3],
    ])
}

fn parse_stl_binary(bytes: &[u8], n_tri: usize) -> Result<StlMesh> {
    let mut triangles = Vec::with_capacity(n_tri);
    let mut off = 84usize;
    for _ in 0..n_tri {
        let stored_n = [
            read_f32_le(bytes, off),
            read_f32_le(bytes, off + 4),
            read_f32_le(bytes, off + 8),
        ];
        let v = [
            [
                read_f32_le(bytes, off + 12),
                read_f32_le(bytes, off + 16),
                read_f32_le(bytes, off + 20),
            ],
            [
                read_f32_le(bytes, off + 24),
                read_f32_le(bytes, off + 28),
                read_f32_le(bytes, off + 32),
            ],
            [
                read_f32_le(bytes, off + 36),
                read_f32_le(bytes, off + 40),
                read_f32_le(bytes, off + 44),
            ],
        ];
        off += 50; // 48 bytes floats + 2-byte attribute byte count
        if let Some(normal) = normalize_or_compute_normal(stored_n, &v) {
            triangles.push(StlTriangle { normal, v });
        }
    }
    Ok(StlMesh { triangles })
}

fn parse_stl_ascii(bytes: &[u8]) -> Result<StlMesh> {
    let text = std::str::from_utf8(bytes)?;
    let mut triangles = Vec::new();
    let mut saw_solid = false;
    let mut cur_normal = [0.0_f32; 3];
    let mut cur_verts: Vec<[f32; 3]> = Vec::with_capacity(3);

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(kw) = parts.next() else {
            continue;
        };
        if kw.eq_ignore_ascii_case("solid") {
            saw_solid = true;
        } else if kw.eq_ignore_ascii_case("facet") {
            cur_verts.clear();
            let next_kw = parts.next().unwrap_or("");
            if next_kw.eq_ignore_ascii_case("normal") {
                cur_normal = parse_vec3_f32(&mut parts, line_idx + 1)?;
            } else {
                cur_normal = [0.0; 3];
            }
        } else if kw.eq_ignore_ascii_case("vertex") {
            let p = parse_vec3_f32(&mut parts, line_idx + 1)?;
            cur_verts.push(p);
        } else if kw.eq_ignore_ascii_case("endfacet") {
            if cur_verts.len() == 3 {
                let v = [cur_verts[0], cur_verts[1], cur_verts[2]];
                if let Some(normal) = normalize_or_compute_normal(cur_normal, &v) {
                    triangles.push(StlTriangle { normal, v });
                }
            }
            cur_verts.clear();
        }
    }

    if !saw_solid && triangles.is_empty() {
        return Err(IoError::InvalidFormat(
            "not a valid binary or ASCII STL file".into(),
        ));
    }

    Ok(StlMesh { triangles })
}

fn parse_vec3_f32<'a>(parts: &mut impl Iterator<Item = &'a str>, line_no: usize) -> Result<[f32; 3]> {
    let mut out = [0.0_f32; 3];
    for slot in &mut out {
        let tok = parts.next().ok_or_else(|| {
            IoError::ParseError(format!("ASCII STL line {line_no}: expected 3 coordinates"))
        })?;
        let val = tok.parse::<f64>().map_err(|_| {
            IoError::ParseError(format!("ASCII STL line {line_no}: invalid float '{tok}'"))
        })?;
        *slot = val as f32;
    }
    Ok(out)
}

/// Check whether every non-degenerated edge of `shell` is shared by at least 2 faces.
fn is_shell_closed_manifold(shell: &Shell) -> bool {
    let mut map = IndexedDataMapOfShapeListOfShape::new();
    occt_topo::top_exp::map_shapes_and_ancestors(
        shell.as_shape(),
        ShapeEnum::Edge,
        ShapeEnum::Face,
        &mut map,
    );
    if map.extent() == 0 {
        return false;
    }
    for i in 1..=map.extent() {
        let faces = map.find_from_index(i);
        if faces.len() < 2 {
            return false;
        }
    }
    true
}

/// Convert an [`StlMesh`] into a sewn B-Rep [`Shape`] (`Solid` if closed, `Shell` if open,
/// or `Compound` for multiple components).
pub fn stl_to_shape(mesh: &StlMesh, sew_tol: f64) -> Result<Shape> {
    if mesh.triangles.is_empty() {
        return Err(IoError::EmptyShape("STL mesh contains no triangles"));
    }

    let tol = sew_tol.max(occt_gp::precision::confusion());
    let mut sewing = Sewing::new(tol, true, true, true, false);
    let mut added_faces = 0usize;

    for tri in &mesh.triangles {
        let p0 = Pnt::new(f64::from(tri.v[0][0]), f64::from(tri.v[0][1]), f64::from(tri.v[0][2]));
        let p1 = Pnt::new(f64::from(tri.v[1][0]), f64::from(tri.v[1][1]), f64::from(tri.v[1][2]));
        let p2 = Pnt::new(f64::from(tri.v[2][0]), f64::from(tri.v[2][1]), f64::from(tri.v[2][2]));

        let v01 = Vec3::from_points(&p0, &p1);
        let v02 = Vec3::from_points(&p0, &p2);
        let cross = v01.crossed(&v02);
        if cross.square_magnitude() <= 1e-24 {
            continue;
        }
        let Ok(normal_dir) = Dir::from_vec(cross) else {
            continue;
        };

        let me0 = MakeEdge::from_points(&p0, &p1)?;
        let me1 = MakeEdge::from_points(&p1, &p2)?;
        let me2 = MakeEdge::from_points(&p2, &p0)?;
        if !me0.is_done() || !me1.is_done() || !me2.is_done() {
            continue;
        }

        let mw = MakeWire::from_edges(&[
            me0.edge()?.clone(),
            me1.edge()?.clone(),
            me2.edge()?.clone(),
        ])?;
        if !mw.is_done() {
            continue;
        }

        let surf = Arc::new(Surface::Plane(Plane::from_pnt_dir(p0, normal_dir)));
        let mf = MakeFace::surface_wire(&surf, mw.wire()?, true)?;
        if !mf.is_done() {
            continue;
        }

        sewing.add(mf.face_result()?.as_shape())?;
        added_faces += 1;
    }

    if added_faces == 0 {
        return Err(IoError::EmptyShape(
            "no valid non-degenerate faces could be built from STL mesh",
        ));
    }

    sewing.perform()?;
    let sewed = sewing.sewed_shape().clone();
    if sewed.is_null() {
        return Err(IoError::EmptyShape("sewing produced a null shape"));
    }

    // Collect shells and promote closed shells to positively-oriented Solids.
    let mut shells: Vec<Shell> = Vec::new();
    let mut ex = Explorer::find(&sewed, ShapeEnum::Shell);
    while ex.more() {
        shells.push(Shell::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }

    if shells.is_empty() {
        return Ok(sewed);
    }

    let mut results: Vec<Shape> = Vec::with_capacity(shells.len());
    for shell in shells {
        if is_shell_closed_manifold(&shell) {
            shell.set_closed(true);
            let ms = MakeSolid::from_shells(std::slice::from_ref(&shell))?;
            let mut solid_shape = ms.shape().clone();
            if let Ok(props) = volume_properties(&solid_shape, false, false) {
                if props.mass() < 0.0 {
                    let rev_shell = shell.reversed();
                    let ms_rev = MakeSolid::from_shells(&[rev_shell])?;
                    solid_shape = ms_rev.shape().clone();
                }
            }
            results.push(solid_shape);
        } else {
            results.push(shell.into_shape());
        }
    }

    if results.len() == 1 {
        Ok(results.pop().unwrap())
    } else {
        let comp = Builder.make_compound();
        for s in results {
            Builder.add(comp.as_shape(), &s)?;
        }
        Ok(comp.into_shape())
    }
}

/// Tessellate `shape` via `occt_mesh::IncrementalMesh` into an [`StlMesh`].
fn tessellate_shape(
    shape: &Shape,
    linear_deflection: f64,
    angular_deflection: f64,
) -> Result<StlMesh> {
    if shape.is_null() {
        return Err(IoError::EmptyShape("cannot export a null shape to STL"));
    }
    let lin_defl = if linear_deflection > 0.0 {
        linear_deflection
    } else {
        0.1
    };
    let ang_defl = if angular_deflection > 0.0 {
        angular_deflection
    } else {
        0.5
    };

    let mesher = IncrementalMesh::new(shape, lin_defl, false, ang_defl);
    let mesh_res = mesher.result();

    let mut triangles = Vec::new();
    let mut ex = Explorer::find(shape, ShapeEnum::Face);
    while ex.more() {
        let face = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        ex.next();

        let Some(tri) = mesh_res.triangulation_for_face(&face) else {
            continue;
        };
        let is_reversed = face.orientation() == Orientation::Reversed;
        let is_neg_trsf = face.location().transformation().is_negative();
        let flip = is_reversed ^ is_neg_trsf;

        for &[n1, n2, n3] in &tri.triangles {
            if n1 == 0 || n2 == 0 || n3 == 0 {
                continue;
            }
            let (Some(&p0), Some(&p1), Some(&p2)) = (
                tri.nodes.get(n1 - 1),
                tri.nodes.get(if flip { n3 - 1 } else { n2 - 1 }),
                tri.nodes.get(if flip { n2 - 1 } else { n3 - 1 }),
            ) else {
                continue;
            };

            let v = [
                [p0.x() as f32, p0.y() as f32, p0.z() as f32],
                [p1.x() as f32, p1.y() as f32, p1.z() as f32],
                [p2.x() as f32, p2.y() as f32, p2.z() as f32],
            ];
            // Two corners written as one point: its two other sides close on each other without it. A triangle that is
            // only flat stays, its sides being its neighbours' too, and so does a small one, whatever its size.
            if v[0] == v[1] || v[1] == v[2] || v[2] == v[0] {
                continue;
            }
            let (cross, len2) = triangle_cross_f64(
                [p0.x(), p0.y(), p0.z()],
                [p1.x(), p1.y(), p1.z()],
                [p2.x(), p2.y(), p2.z()],
            );
            let inv = if len2 > 0.0 && len2.is_finite() { 1.0 / len2.sqrt() } else { 0.0 };
            let normal = [
                (cross[0] * inv) as f32,
                (cross[1] * inv) as f32,
                (cross[2] * inv) as f32,
            ];
            triangles.push(StlTriangle { normal, v });
        }
    }

    if triangles.is_empty() {
        return Err(IoError::EmptyShape(
            "tessellation produced zero triangles for STL export",
        ));
    }

    Ok(StlMesh { triangles })
}

/// Tessellate `shape` and encode it as a binary STL byte vector.
pub fn write_stl_binary(
    shape: &Shape,
    linear_deflection: f64,
    angular_deflection: f64,
) -> Result<Vec<u8>> {
    let mesh = tessellate_shape(shape, linear_deflection, angular_deflection)?;
    let n_tri = u32::try_from(mesh.triangles.len())
        .map_err(|_| IoError::InvalidFormat("triangle count exceeds binary STL u32 limit".into()))?;

    let mut out = Vec::with_capacity(84 + 50 * mesh.triangles.len());
    let mut header = [0u8; 80];
    let banner = b"occt-rs binary STL";
    header[..banner.len()].copy_from_slice(banner);
    out.extend_from_slice(&header);
    out.extend_from_slice(&n_tri.to_le_bytes());

    for t in &mesh.triangles {
        for &c in &t.normal {
            out.extend_from_slice(&c.to_le_bytes());
        }
        for vert in &t.v {
            for &c in vert {
                out.extend_from_slice(&c.to_le_bytes());
            }
        }
        out.extend_from_slice(&0u16.to_le_bytes());
    }

    Ok(out)
}

/// Tessellate `shape` and encode it as an ASCII STL string.
pub fn write_stl_ascii(
    shape: &Shape,
    name: &str,
    linear_deflection: f64,
    angular_deflection: f64,
) -> Result<String> {
    let mesh = tessellate_shape(shape, linear_deflection, angular_deflection)?;
    let solid_name = if name.is_empty() { "occt_shape" } else { name };
    let mut out = String::with_capacity(64 + mesh.triangles.len() * 200);
    let _ = writeln!(out, "solid {solid_name}");

    for t in &mesh.triangles {
        let _ = writeln!(
            out,
            "  facet normal {:.7e} {:.7e} {:.7e}",
            t.normal[0], t.normal[1], t.normal[2]
        );
        out.push_str("    outer loop\n");
        for vert in &t.v {
            let _ = writeln!(
                out,
                "      vertex {:.7e} {:.7e} {:.7e}",
                vert[0], vert[1], vert[2]
            );
        }
        out.push_str("    endloop\n  endfacet\n");
    }

    let _ = writeln!(out, "endsolid {solid_name}");
    Ok(out)
}
