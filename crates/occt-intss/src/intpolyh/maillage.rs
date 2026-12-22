//! Port of IntPolyh_MaillageAffinage (IntPolyh_MaillageAffinage.hxx/.cxx): the two triangulations, their
//! common box, the deflection-driven refinement, the triangle/triangle interference (couples), the start
//! points on each interfering couple and their chaining into section lines and tangent zones.
//!
//! OCCT finds interfering triangle boxes with a BVH pair traversal and then sorts the pairs by
//! (triangle 1, triangle 2); the result is the set of all pairs whose BVH boxes (the triangles' Bnd_Box with
//! gap) overlap, which does not depend on the tree. The port computes that same set with a sweep along X and
//! sorts it the same way (`interfering_triangles`).

use super::tools;
use super::triangle::{middle_refinement, multiple_middle_refinement, Triangle};
use super::types::{
    ArrayOfEdges, ArrayOfPointNormal, ArrayOfPoints, ArrayOfSectionLines, ArrayOfTangentZones, ArrayOfTriangles,
    Couple, Point, SectionLine, StartPoint,
};
use crate::adaptor::Surface;
use crate::{Error, Result};
use occt_bnd::BndBox;
use occt_gp::{precision, Pnt, Vec3};

const MY_TOLERANCE: f64 = 10.0e-7;
const MY_CONFUSION_PRECISION: f64 = 10.0e-12;
const SQUARE_MY_CONFUSION_PRECISION: f64 = 10.0e-24;
const EPS: f64 = MY_CONFUSION_PRECISION;

fn bnd_get(b: &BndBox) -> Result<(f64, f64, f64, f64, f64, f64)> {
    b.get().map_err(|_| Error::Construction("Bnd_Box is void"))
}

/// One surface's triangulation: sampling sizes, box, deflection range, points, edges, triangles.
#[derive(Clone, Debug, Default)]
pub struct Mesh {
    pub nb_samples_u: i32,
    pub nb_samples_v: i32,
    pub bbox: BndBox,
    pub fleche_max: f64,
    pub fleche_min: f64,
    pub points: ArrayOfPoints,
    pub edges: ArrayOfEdges,
    pub triangles: ArrayOfTriangles,
}

/// IntPolyh_MaillageAffinage
pub struct MaillageAffinage<'a> {
    pub s1: &'a Surface,
    pub s2: &'a Surface,
    pub m1: Mesh,
    pub m2: Mesh,
    /// TTrianglesContacts
    pub couples: Vec<Couple>,
    pub enlarge_zone: bool,
}

impl<'a> MaillageAffinage<'a> {
    /// IntPolyh_MaillageAffinage(S1, NbSU1, NbSV1, S2, NbSU2, NbSV2, PRINT)
    pub fn new(s1: &'a Surface, nbsu1: i32, nbsv1: i32, s2: &'a Surface, nbsu2: i32, nbsv2: i32) -> Self {
        let mk = |nu, nv| Mesh { nb_samples_u: nu, nb_samples_v: nv, ..Mesh::default() };
        MaillageAffinage { s1, s2, m1: mk(nbsu1, nbsv1), m2: mk(nbsu2, nbsv2), couples: Vec::new(), enlarge_zone: false }
    }
    /// IntPolyh_MaillageAffinage(S1, S2, PRINT): 10 x 10 samples on both.
    pub fn new_default(s1: &'a Surface, s2: &'a Surface) -> Self {
        Self::new(s1, 10, 10, s2, 10, 10)
    }

    fn side(&mut self, id: i32) -> (&'a Surface, &mut Mesh) {
        if id == 1 {
            (self.s1, &mut self.m1)
        } else {
            (self.s2, &mut self.m2)
        }
    }
    pub fn mesh(&self, id: i32) -> &Mesh {
        if id == 1 {
            &self.m1
        } else {
            &self.m2
        }
    }

    /// MakeSampling
    pub fn make_sampling(&self, id: i32) -> Result<(Vec<f64>, Vec<f64>)> {
        let (s, m) = if id == 1 { (self.s1, &self.m1) } else { (self.s2, &self.m2) };
        tools::make_sampling(s, m.nb_samples_u, m.nb_samples_v, self.enlarge_zone)
    }

    /// FillArrayOfPnt(SurfID): uniform sampling (on the enlarged zone when set).
    pub fn fill_array_of_pnt(&mut self, id: i32) -> Result<()> {
        let (u, v) = self.make_sampling(id)?;
        self.fill_array_of_pnt_params(id, &u, &v, None)
    }

    /// FillArrayOfPnt(SurfID, isShiftFwd): uniform sampling, points shifted along the normals.
    pub fn fill_array_of_pnt_shift(&mut self, id: i32, is_shift_fwd: bool) -> Result<()> {
        let (u, v) = self.make_sampling(id)?;
        self.fill_array_of_pnt_shift_params(id, is_shift_fwd, &u, &v, None)
    }

    /// FillArrayOfPnt(SurfID, Upars, Vpars, theDeflTol): the surface points of the grid, flagged degenerated on
    /// degenerated boundary isolines; the surface's box grows by 1.2 x the deflection, then gets a 1e-6 gap.
    pub fn fill_array_of_pnt_params(&mut self, id: i32, upars: &[f64], vpars: &[f64], defl_tol: Option<f64>) -> Result<()> {
        let (s, m) = self.side(id);
        let nu = m.nb_samples_u;
        let nv = m.nb_samples_v;
        let (jd1, jd2) = degenerated_index(vpars, nv, s, 1)?;
        let (mut id1, mut id2) = (0, 0);
        if !(jd1 != 0 || jd2 != 0) {
            (id1, id2) = degenerated_index(upars, nu, s, 2)?;
        }
        m.points.init(nu * nv);
        let mut cnt = 0;
        for i in 1..=nu {
            let bdeg_i = id1 == i || id2 == i;
            let u = upars[(i - 1) as usize];
            for j in 1..=nv {
                let v = vpars[(j - 1) as usize];
                let p = s.value(u, v)?;
                let ip = &mut m.points[cnt];
                ip.set(p.x(), p.y(), p.z(), u, v);
                let bdeg = bdeg_i || (jd1 == j || jd2 == j);
                if bdeg {
                    ip.degenerated = true;
                }
                cnt += 1;
                m.bbox.add_pnt(&p);
            }
        }
        m.points.set_nb_items(cnt);
        let mut tol = match defl_tol {
            Some(t) => t,
            None => tools::compute_deflection(s, upars, vpars)?,
        };
        tol *= 1.2;
        let (a1, a2, a3, b1, b2, b3) = bnd_get(&m.bbox)?;
        m.bbox.update(a1 - tol, a2 - tol, a3 - tol, b1 + tol, b2 + tol, b3 + tol);
        m.bbox.enlarge(MY_TOLERANCE);
        Ok(())
    }

    /// FillArrayOfPnt(SurfID, isShiftFwd, PointsNormals, Upars, Vpars, theDeflTol): the grid points moved by
    /// 1.5 x the deflection along (or against) the surface normal.
    pub fn fill_array_of_pnt_normals(
        &mut self,
        id: i32,
        is_shift_fwd: bool,
        pn: &ArrayOfPointNormal,
        upars: &[f64],
        vpars: &[f64],
        defl_tol: f64,
    ) -> Result<()> {
        let (s, m) = self.side(id);
        let nu = m.nb_samples_u;
        let nv = m.nb_samples_v;
        let (jd1, jd2) = degenerated_index(vpars, nv, s, 1)?;
        let (mut id1, mut id2) = (0, 0);
        if !(jd1 != 0 || jd2 != 0) {
            (id1, id2) = degenerated_index(upars, nu, s, 2)?;
        }
        let mut cnt = 0;
        m.points.init(pn.nb_items());
        for i in 1..=nu {
            let u = upars[(i - 1) as usize];
            let bdeg_i = id1 == i || id2 == i;
            for j in 1..=nv {
                let v = vpars[(j - 1) as usize];
                let a = &pn[cnt];
                let mut n = a.normal.multiplied(1.5 * defl_tol);
                if !is_shift_fwd {
                    n.reverse();
                }
                let p = a.point.translated(&n);
                let ip = &mut m.points[cnt];
                ip.set(p.x(), p.y(), p.z(), u, v);
                let bdeg = bdeg_i || (jd1 == j || jd2 == j);
                if bdeg {
                    ip.degenerated = true;
                }
                cnt += 1;
                m.bbox.add_pnt(&p);
            }
        }
        m.points.set_nb_items(cnt);
        let tol = defl_tol * 1.2;
        let (a1, a2, a3, b1, b2, b3) = bnd_get(&m.bbox)?;
        m.bbox.update(a1 - tol, a2 - tol, a3 - tol, b1 + tol, b2 + tol, b3 + tol);
        m.bbox.enlarge(MY_TOLERANCE);
        Ok(())
    }

    /// FillArrayOfPnt(SurfID, isShiftFwd, Upars, Vpars, theDeflTol). Faithful quirk: OCCT fills surface 1
    /// whatever `id` is (it calls FillArrayOfPnt(1, ..) with the points of surface `id`).
    pub fn fill_array_of_pnt_shift_params(
        &mut self,
        id: i32,
        is_shift_fwd: bool,
        upars: &[f64],
        vpars: &[f64],
        defl_tol: Option<f64>,
    ) -> Result<()> {
        let s = if id == 1 { self.s1 } else { self.s2 };
        let tol = match defl_tol {
            Some(t) => t,
            None => tools::compute_deflection(s, upars, vpars)?,
        };
        let mut pts = ArrayOfPointNormal::new();
        tools::fill_array_of_point_normal(s, upars, vpars, &mut pts)?;
        self.fill_array_of_pnt_normals(1, is_shift_fwd, &pts, upars, vpars, tol)
    }

    /// CommonBox: the intersection of the two boxes enlarged by 10% of its size (with substitutes for flat
    /// directions); every point gets its out-code against it (PartOfCommon).
    pub fn common_box(&mut self) -> Result<[f64; 6]> {
        let (x10, y10, z10, x11, y11, z11) = bnd_get(&self.m1.bbox)?;
        let (x20, y20, z20, x21, y21, z21) = bnd_get(&self.m2.bbox)?;
        let (mut xmin, mut ymin, mut zmin, mut xmax, mut ymax, mut zmax) = (0., 0., 0., 0., 0., 0.);
        if (x10 > x21) || (x20 > x11) || (y10 > y21) || (y20 > y11) || (z10 > z21) || (z20 > z11) {
        } else {
            if x11 <= x21 {
                xmax = x11;
            } else if x21 <= x11 {
                xmax = x21;
            }
            if x20 <= x10 {
                xmin = x10;
            } else if x10 <= x20 {
                xmin = x20;
            }
            if y11 <= y21 {
                ymax = y11;
            } else if y21 <= y11 {
                ymax = y21;
            }
            if y20 <= y10 {
                ymin = y10;
            } else if y10 <= y20 {
                ymin = y20;
            }
            if z11 <= z21 {
                zmax = z11;
            } else if z21 <= z11 {
                zmax = z21;
            }
            if z20 <= z10 {
                zmin = z10;
            } else if z10 <= z20 {
                zmin = z20;
            }
        }
        let mut x = xmax - xmin;
        let mut y = ymax - ymin;
        let mut z = zmax - zmin;
        if (x == 0.0) && (y != 0.0) {
            x = y * 0.1;
        } else if (x == 0.0) && (z != 0.0) {
            x = z * 0.1;
        } else {
            x *= 0.1;
        }
        if (y == 0.0) && (x != 0.0) {
            y = x * 0.1;
        } else if (y == 0.0) && (z != 0.0) {
            y = z * 0.1;
        } else {
            y *= 0.1;
        }
        if (z == 0.0) && (x != 0.0) {
            z = x * 0.1;
        } else if (z == 0.0) && (y != 0.0) {
            z = y * 0.1;
        } else {
            z *= 0.1;
        }
        xmin -= x;
        xmax += x;
        ymin -= y;
        ymax += y;
        zmin -= z;
        zmax += z;
        for m in [&mut self.m1, &mut self.m2] {
            let n = m.points.nb_items();
            for i in 0..n {
                let p = &mut m.points[i];
                let mut r = if p.x < xmin {
                    1
                } else if p.x > xmax {
                    2
                } else {
                    0
                };
                if p.y < ymin {
                    r |= 4;
                } else if p.y > ymax {
                    r |= 8;
                }
                if p.z < zmin {
                    r |= 16;
                } else if p.z > zmax {
                    r |= 32;
                }
                p.poc = r;
            }
        }
        Ok([xmin, ymin, zmin, xmax, ymax, zmax])
    }

    /// FillArrayOfEdges: the edges of the regular grid triangulation, linked to their triangles.
    pub fn fill_array_of_edges(&mut self, id: i32) {
        let (_, m) = self.side(id);
        let nu = m.nb_samples_u;
        let nv = m.nb_samples_v;
        let edges = &mut m.edges;
        let tris = &mut m.triangles;
        let nb_edges = 3 * nu * nv - 2 * (nu + nv) + 1;
        edges.init(nb_edges);
        let mut c = 0;
        // Each step: set the edge's fields that OCCT sets (the others keep their stored values), and link it.
        macro_rules! fp {
            ($v:expr) => {
                edges[c].point1 = $v
            };
        }
        macro_rules! sp {
            ($v:expr) => {
                edges[c].point2 = $v
            };
        }
        macro_rules! ft {
            ($t:expr) => {{
                let t = $t;
                edges[c].triangle1 = t;
                let e = edges[c];
                tris[t].set_edge_and_orientation(&e, c);
            }};
        }
        macro_rules! st {
            ($t:expr) => {{
                let t = $t;
                edges[c].triangle2 = t;
                let e = edges[c];
                tris[t].set_edge_and_orientation(&e, c);
            }};
        }
        fp!(0);
        sp!(1);
        st!(0);
        c += 1;
        fp!(0);
        sp!(nv);
        ft!(1);
        c += 1;
        fp!(0);
        sp!(nv + 1);
        ft!(0);
        st!(1);
        c += 1;
        let mut pnt_init = 1;
        let mut bv = 1;
        while bv < nv - 1 {
            fp!(pnt_init);
            sp!(pnt_init + 1);
            st!(bv * 2);
            c += 1;
            fp!(pnt_init);
            sp!(pnt_init + nv + 1);
            ft!(bv * 2);
            st!(bv * 2 + 1);
            c += 1;
            fp!(pnt_init);
            sp!(pnt_init + nv);
            ft!(bv * 2 + 1);
            st!(bv * 2 - 2);
            c += 1;
            pnt_init += 1;
            bv += 1;
        }
        pnt_init = nv;
        bv = 1;
        while bv < nu - 1 {
            fp!(pnt_init);
            sp!(pnt_init + 1);
            ft!((bv - 1) * (nv - 1) * 2 + 1);
            st!(bv * (nv - 1) * 2);
            c += 1;
            fp!(pnt_init);
            sp!(pnt_init + nv + 1);
            ft!(bv * (nv - 1) * 2);
            st!(bv * (nv - 1) * 2 + 1);
            c += 1;
            fp!(pnt_init);
            sp!(pnt_init + nv);
            ft!(bv * (nv - 1) * 2 + 1);
            c += 1;
            pnt_init += nv;
            bv += 1;
        }
        pnt_init = nv + 1;
        let mut bu = 1;
        while bu < nu - 1 {
            bv = 1;
            while bv < nv - 1 {
                fp!(pnt_init);
                sp!(pnt_init + 1);
                ft!((nv - 1) * 2 * (bu - 1) + bv * 2 + 1);
                st!((nv - 1) * 2 * bu + bv * 2);
                c += 1;
                fp!(pnt_init);
                sp!(pnt_init + nv + 1);
                ft!((nv - 1) * 2 * bu + bv * 2);
                st!((nv - 1) * 2 * bu + bv * 2 + 1);
                c += 1;
                fp!(pnt_init);
                sp!(pnt_init + nv);
                ft!((nv - 1) * 2 * bu + bv * 2 + 1);
                st!((nv - 1) * 2 * bu + bv * 2 - 2);
                c += 1;
                pnt_init += 1;
                bv += 1;
            }
            pnt_init += 1;
            pnt_init += 1;
            bu += 1;
        }
        pnt_init = (nu - 1) * nv;
        bv = 0;
        while bv < nv - 1 {
            fp!(pnt_init);
            sp!(pnt_init + 1);
            ft!((nu - 2) * (nv - 1) * 2 + bv * 2 + 1);
            c += 1;
            pnt_init += 1;
            bv += 1;
        }
        bv = 0;
        while bv < nu - 1 {
            fp!(nv - 1 + bv * nv);
            sp!(nv - 1 + (bv + 1) * nv);
            st!(bv * 2 * (nv - 1) + (nv - 2) * 2);
            c += 1;
            bv += 1;
        }
        edges.set_nb_items(c);
    }

    /// FillArrayOfTriangles: two triangles per grid cell; a triangle whose three nodes are pairwise on the
    /// same outer side of the common box cannot intersect.
    pub fn fill_array_of_triangles(&mut self, id: i32) {
        let (_, m) = self.side(id);
        let nu = m.nb_samples_u;
        let nv = m.nb_samples_v;
        let pts = &m.points;
        let tris = &mut m.triangles;
        let mut c = 0;
        let mut pnt_init = 0;
        tris.init(2 * (nu - 1) * (nv - 1));
        let poc = |i: i32| pts[i].poc;
        let mut bu = 0;
        while bu < nu - 1 {
            let mut bv = 0;
            while bv < nv - 1 {
                let t = &mut tris[c];
                t.points = [pnt_init, pnt_init + 1, pnt_init + nv + 1];
                if (poc(pnt_init) & poc(pnt_init + 1)) != 0
                    && (poc(pnt_init + 1) & poc(pnt_init + nv + 1)) != 0
                    && (poc(pnt_init + nv + 1) & poc(pnt_init)) != 0
                {
                    t.is_intersection_possible = false;
                }
                c += 1;
                let t = &mut tris[c];
                t.points = [pnt_init, pnt_init + nv + 1, pnt_init + nv];
                if (poc(pnt_init) & poc(pnt_init + nv + 1)) != 0
                    && (poc(pnt_init + nv + 1) & poc(pnt_init + nv)) != 0
                    && (poc(pnt_init + nv) & poc(pnt_init)) != 0
                {
                    t.is_intersection_possible = false;
                }
                c += 1;
                pnt_init += 1;
                bv += 1;
            }
            pnt_init += 1;
            bu += 1;
        }
        tris.set_nb_items(c);
    }

    /// CommonPartRefinement: middle refinement of every triangle that may intersect, on both surfaces.
    pub fn common_part_refinement(&mut self) -> Result<()> {
        self.local_surface_refinement(1)?;
        self.local_surface_refinement(2)
    }

    /// LocalSurfaceRefinement
    pub fn local_surface_refinement(&mut self, id: i32) -> Result<()> {
        let (s, m) = self.side(id);
        let fin = m.triangles.nb_items();
        for i in 0..fin {
            if m.triangles[i].is_intersection_possible {
                middle_refinement(i, s, &mut m.points, &mut m.triangles, &mut m.edges)?;
            }
        }
        Ok(())
    }

    /// ComputeDeflections: every triangle's deflection, and their range.
    pub fn compute_deflections(&mut self, id: i32) -> Result<()> {
        let (s, m) = self.side(id);
        m.fleche_max = -precision::REAL_LAST;
        m.fleche_min = precision::REAL_LAST;
        let fin = m.triangles.nb_items();
        for i in 0..fin {
            let f = m.triangles[i].compute_deflection(s, &m.points)?;
            if f > m.fleche_max {
                m.fleche_max = f;
            }
            if f < m.fleche_min {
                m.fleche_min = f;
            }
        }
        Ok(())
    }

    /// TrianglesDeflectionsRefinementBSB
    pub fn triangles_deflections_refinement_bsb(&mut self) -> Result<()> {
        self.compute_deflections(1)?;
        if self.m1.fleche_min > self.m1.fleche_max {
            return Ok(());
        }
        let fc1 = self.m1.fleche_min * 0.2 + self.m1.fleche_max * 0.8;
        self.compute_deflections(2)?;
        if self.m2.fleche_min > self.m2.fleche_max {
            return Ok(());
        }
        let fc2 = self.m2.fleche_min * 0.2 + self.m2.fleche_max * 0.8;
        let diag = |b: &BndBox, nu: i32, nv: i32| -> Result<f64> {
            let (mut x0, mut y0, mut z0, x1, y1, z1) = bnd_get(b)?;
            x0 -= x1;
            y0 -= y1;
            z0 -= z1;
            let mut d = x0 * x0 + y0 * y0 + z0 * z0;
            let n = nu as f64 * nv as f64;
            d /= n;
            Ok(d)
        };
        let diag1 = diag(&self.m1.bbox, self.m1.nb_samples_u, self.m1.nb_samples_v)?;
        let diag2 = diag(&self.m2.bbox, self.m2.nb_samples_u, self.m2.nb_samples_v)?;
        let (s1, s2) = (self.s1, self.s2);
        if diag1 < diag2 {
            if fc2 < diag1 {
                triangles_deflections_refinement(s1, &mut self.m1, fc1, s2, &mut self.m2, fc2)?;
            } else {
                let b = self.m1.bbox;
                large_triangles_deflections_refinement(s2, &mut self.m2, &b)?;
            }
        } else {
            if fc1 < diag2 {
                triangles_deflections_refinement(s2, &mut self.m2, fc2, s1, &mut self.m1, fc1)?;
            } else {
                let b = self.m2.bbox;
                large_triangles_deflections_refinement(s1, &mut self.m1, &b)?;
            }
        }
        Ok(())
    }

    /// TriContact
    pub fn tri_contact(&self, p1: &Point, p2: &Point, p3: &Point, q1: &Point, q2: &Point, q3: &Point, angle: &mut f64) -> i32 {
        tri_contact(p1, p2, p3, q1, q2, q3, angle)
    }

    /// TriangleCompare: the couples of interfering triangles (box overlap, then the separating-axis test),
    /// appended to the couples; returns their number.
    pub fn triangle_compare(&mut self) -> i32 {
        let pairs = interfering_triangles(&mut self.m1, &mut self.m2);
        if pairs.is_empty() {
            return 0;
        }
        let mut couple_angle = -2.0;
        for (i_s1, list) in &pairs {
            let t1 = self.m1.triangles[*i_s1];
            let p1 = self.m1.points[t1.points[0]];
            let p2 = self.m1.points[t1.points[1]];
            let p3 = self.m1.points[t1.points[2]];
            for &i_s2 in list {
                let t2 = self.m2.triangles[i_s2];
                let q1 = self.m2.points[t2.points[0]];
                let q2 = self.m2.points[t2.points[1]];
                let q3 = self.m2.points[t2.points[2]];
                if tri_contact(&p1, &p2, &p3, &q1, &q2, &q3, &mut couple_angle) != 0 {
                    self.couples.push(Couple::new(*i_s1, i_s2, couple_angle));
                    self.m1.triangles[*i_s1].has_intersection = true;
                    self.m2.triangles[i_s2].has_intersection = true;
                }
            }
        }
        self.couples.len() as i32
    }

    fn tri_points(&self, t1: i32, t2: i32) -> (Triangle, Triangle, [Point; 6]) {
        let tri1 = self.m1.triangles[t1];
        let tri2 = self.m2.triangles[t2];
        let p = [
            self.m1.points[tri1.points[0]],
            self.m1.points[tri1.points[1]],
            self.m1.points[tri1.points[2]],
            self.m2.points[tri2.points[0]],
            self.m2.points[tri2.points[1]],
            self.m2.points[tri2.points[2]],
        ];
        (tri1, tri2, p)
    }

    /// StartingPointsResearch: the start points (at most 2 kept; 3 means more) where the edges of each
    /// triangle cross the other triangle.
    pub fn starting_points_research(&self, t1: i32, t2: i32, sp1: &mut StartPoint, sp2: &mut StartPoint) -> i32 {
        let (tri1, tri2, [p1, p2, p3, q1, q2, q3]) = self.tri_points(t1, t2);
        let e1 = p2.sub(&p1);
        let e2 = p3.sub(&p2);
        let e3 = p1.sub(&p3);
        let f1 = q2.sub(&q1);
        let f2 = q3.sub(&q2);
        let f3 = q1.sub(&q3);
        let mut nn1 = Point::default();
        let mut mm1 = Point::default();
        nn1.cross(&e1, &e2);
        mm1.cross(&f1, &f2);
        let nn1m = nn1.square_modulus().sqrt();
        let mm1m = mm1.square_modulus().sqrt();
        let mut nbt = 0;
        if nn1m.abs() < EPS {
        } else {
            let n1 = nn1.divide(nn1m);
            let edges = [(1, &q1, &q2, &f1), (2, &q2, &q3, &f2), (3, &q3, &q1, &f3)];
            for (k, a, b, f) in edges {
                if nbt < 3 {
                    let (mut pt1, mut pt2) = (StartPoint::default(), StartPoint::default());
                    let nb = triangle_edge_contact(1, k, &tri1, &tri2, &p1, &p2, &p3, &e1, &e2, &e3, a, b, f, &n1, &mut pt1, &mut pt2);
                    test_nb_points(nb, &mut nbt, &pt1, &pt2, sp1, sp2);
                }
            }
        }
        if mm1m.abs() < EPS {
        } else {
            let m1 = mm1.divide(mm1m);
            let edges = [(1, &p1, &p2, &e1), (2, &p2, &p3, &e2), (3, &p3, &p1, &e3)];
            for (k, a, b, e) in edges {
                if nbt < 3 {
                    let (mut pt1, mut pt2) = (StartPoint::default(), StartPoint::default());
                    let nb = triangle_edge_contact(2, k, &tri1, &tri2, &q1, &q2, &q3, &f1, &f2, &f3, a, b, e, &m1, &mut pt1, &mut pt2);
                    test_nb_points(nb, &mut nbt, &pt1, &pt2, sp1, sp2);
                }
            }
        }
        if nbt == 2 {
            sp1.set_couple_value(t1, t2);
            sp2.set_couple_value(t1, t2);
        } else if nbt == 1 || nbt == 3 {
            sp1.set_couple_value(t1, t2);
        }
        nbt
    }

    /// NextStartingPointsResearch: the start point of the couple (T1, T2) other than `sp_init`.
    pub fn next_starting_points_research(&self, t1: i32, t2: i32, sp_init: &StartPoint, sp_next: &mut StartPoint) -> i32 {
        let mut nbt = 0;
        let edge_init1 = sp_init.e1;
        let edge_init2 = sp_init.e2;
        if (t1 < 0) || (t2 < 0) {
            nbt = 0;
        } else {
            let (tri1, tri2, [p1, p2, p3, q1, q2, q3]) = self.tri_points(t1, t2);
            let e1 = p2.sub(&p1);
            let e2 = p3.sub(&p2);
            let e3 = p1.sub(&p3);
            let f1 = q2.sub(&q1);
            let f2 = q3.sub(&q2);
            let f3 = q1.sub(&q3);
            let mut nn1 = Point::default();
            let mut mm1 = Point::default();
            nn1.cross(&e1, &e2);
            mm1.cross(&f1, &f2);
            let nn1m = nn1.square_modulus().sqrt();
            let mm1m = mm1.square_modulus().sqrt();
            let (mut sp1, mut sp2) = (StartPoint::default(), StartPoint::default());
            if nn1m.abs() < EPS {
            } else {
                let n1 = nn1.divide(nn1m);
                let edges = [(1, &q1, &q2, &f1), (2, &q2, &q3, &f2), (3, &q3, &q1, &f3)];
                for (k, a, b, f) in edges {
                    if (nbt < 3) && (edge_init2 != tri2.edges[(k - 1) as usize]) {
                        let (mut pt1, mut pt2) = (StartPoint::default(), StartPoint::default());
                        let nb = triangle_edge_contact(1, k, &tri1, &tri2, &p1, &p2, &p3, &e1, &e2, &e3, a, b, f, &n1, &mut pt1, &mut pt2);
                        test_nb_points(nb, &mut nbt, &pt1, &pt2, &mut sp1, &mut sp2);
                    }
                }
            }
            if mm1m.abs() < EPS {
            } else {
                let m1 = mm1.divide(mm1m);
                let edges = [(1, &p1, &p2, &e1), (2, &p2, &p3, &e2), (3, &p3, &p1, &e3)];
                for (k, a, b, e) in edges {
                    if (nbt < 3) && (edge_init1 != tri1.edges[(k - 1) as usize]) {
                        let (mut pt1, mut pt2) = (StartPoint::default(), StartPoint::default());
                        let nb = triangle_edge_contact(2, k, &tri1, &tri2, &q1, &q2, &q3, &f1, &f2, &f3, a, b, e, &m1, &mut pt1, &mut pt2);
                        test_nb_points(nb, &mut nbt, &pt1, &pt2, &mut sp1, &mut sp2);
                    }
                }
            }
            if nbt == 1 {
                if sp1.check_same_sp(sp_init) != 0 {
                    nbt = 0;
                } else {
                    *sp_next = sp1;
                }
            } else if (nbt == 2) && (sp1.check_same_sp(sp_init) != 0) {
                nbt = 1;
                *sp_next = sp2;
            } else if (nbt == 2) && (sp2.check_same_sp(sp_init) != 0) {
                nbt = 1;
                *sp_next = sp1;
            }
        }
        sp_next.set_couple_value(t1, t2);
        nbt
    }

    /// StartPointsChain: walks every couple not analysed yet, from its start points along the neighbouring
    /// couples, appending (or prepending) the points to a new section line; vertices go to the tangent zones.
    pub fn start_points_chain(&mut self, lines: &mut ArrayOfSectionLines, tzones: &mut ArrayOfTangentZones) -> i32 {
        let mut k = 0;
        while k < self.couples.len() {
            if !self.couples[k].analyzed {
                let mut sl_index = lines.nb_items();
                if sl_index > 0 && lines[sl_index - 1].nb_start_points() == 0 {
                    sl_index -= 1;
                } else {
                    lines.increment_nb_items();
                }
                let line = &mut lines[sl_index];
                if line.get_n() == 0 {
                    line.init();
                }
                let t1i = self.couples[k].index1;
                let t2i = self.couples[k].index2;
                let couple_angle = self.couples[k].angle;
                let (mut sp1, mut sp2) = (StartPoint::default(), StartPoint::default());
                let nb = self.starting_points_research(t1i, t2i, &mut sp1, &mut sp2);
                self.couples[k].analyzed = true;
                if nb == 1 {
                    sp1.chain_list = sl_index;
                    sp1.angle = couple_angle;
                    if check_next_start_point(line, tzones, &mut sp1, false) != 0 {
                        let mut sp_next1 = StartPoint::default();
                        let mut sp11 = StartPoint::default();
                        if sp1.e1 >= 0 {
                            let e = self.m1.edges[sp1.e1];
                            let next1 = if e.triangle1 != t1i { e.triangle1 } else { e.triangle2 };
                            let mut angle = -2.0;
                            if check_couple_and_get_angle(next1, t2i, &mut angle, &mut self.couples) {
                                let nb11 = self.next_starting_points_research(next1, t2i, &sp1, &mut sp11);
                                if nb11 == 1 {
                                    sp11.chain_list = sl_index;
                                    sp11.angle = angle;
                                    if check_next_start_point(line, tzones, &mut sp11, false) != 0 {
                                        loop {
                                            let t = self.get_next_chain_start_point(&sp11, &mut sp_next1, line, tzones, false);
                                            if t == 1 {
                                                sp_next1.chain_list = sl_index;
                                                if check_next_start_point(line, tzones, &mut sp_next1, false) != 0 {
                                                    sp11 = sp_next1;
                                                } else {
                                                    break;
                                                }
                                            } else {
                                                break;
                                            }
                                        }
                                    }
                                } else if nb11 > 1 {
                                    let n = tzones.nb_items();
                                    tzones[n] = sp11;
                                    tzones.increment_nb_items();
                                }
                            }
                        }
                        let mut sp12 = StartPoint::default();
                        if sp1.e2 >= 0 {
                            let e = self.m2.edges[sp1.e2];
                            let next2 = if e.triangle1 != t2i { e.triangle1 } else { e.triangle2 };
                            let mut angle = -2.0;
                            if check_couple_and_get_angle(t1i, next2, &mut angle, &mut self.couples) {
                                let nb12 = self.next_starting_points_research(t1i, next2, &sp1, &mut sp12);
                                if nb12 == 1 {
                                    sp12.chain_list = sl_index;
                                    sp12.angle = angle;
                                    if check_next_start_point(line, tzones, &mut sp12, true) != 0 {
                                        loop {
                                            let t = self.get_next_chain_start_point(&sp12, &mut sp_next1, line, tzones, true);
                                            if t == 1 {
                                                sp_next1.chain_list = sl_index;
                                                if check_next_start_point(line, tzones, &mut sp_next1, true) != 0 {
                                                    sp12 = sp_next1;
                                                } else {
                                                    break;
                                                }
                                            } else {
                                                break;
                                            }
                                        }
                                    }
                                    // OCCT's "NbPoints12 > 1" branch here is unreachable (NbPoints12 == 1).
                                }
                            }
                        }
                    }
                } else if nb == 2 {
                    let mut sp_next2 = StartPoint::default();
                    sp1.chain_list = sl_index;
                    sp1.angle = couple_angle;
                    if check_next_start_point(line, tzones, &mut sp1, false) != 0 {
                        loop {
                            let t = self.get_next_chain_start_point(&sp1, &mut sp_next2, line, tzones, false);
                            if t == 1 {
                                sp_next2.chain_list = sl_index;
                                if check_next_start_point(line, tzones, &mut sp_next2, false) != 0 {
                                    sp1 = sp_next2;
                                } else {
                                    break;
                                }
                            } else {
                                break;
                            }
                        }
                    }
                    sp2.chain_list = sl_index;
                    sp2.angle = couple_angle;
                    if check_next_start_point(line, tzones, &mut sp2, true) != 0 {
                        loop {
                            let t = self.get_next_chain_start_point(&sp2, &mut sp_next2, line, tzones, true);
                            if t == 1 {
                                sp_next2.chain_list = sl_index;
                                if check_next_start_point(line, tzones, &mut sp_next2, true) != 0 {
                                    sp2 = sp_next2;
                                } else {
                                    break;
                                }
                            } else {
                                break;
                            }
                        }
                    }
                } else if (nb > 2) && (nb < 7) {
                    sp1.chain_list = sl_index;
                    check_next_start_point(line, tzones, &mut sp1, false);
                }
            }
            k += 1;
        }
        1
    }

    /// GetNextChainStartPoint: the next start point of the chain across the edge(s) the point lies on.
    pub fn get_next_chain_start_point(
        &mut self,
        sp: &StartPoint,
        sp_next: &mut StartPoint,
        line: &mut SectionLine,
        tzones: &mut ArrayOfTangentZones,
        prepend: bool,
    ) -> i32 {
        let mut nb = 0;
        let next_of = |edges: &ArrayOfEdges, e: i32, t: i32| {
            let ed = edges[e];
            if ed.triangle1 != t {
                ed.triangle1
            } else {
                ed.triangle2
            }
        };
        if (sp.e1 >= 0) && (sp.e2 == -2) {
            let next1 = next_of(&self.m1.edges, sp.e1, sp.t1);
            let mut angle = -2.0;
            if check_couple_and_get_angle(next1, sp.t2, &mut angle, &mut self.couples) {
                nb = self.next_starting_points_research(next1, sp.t2, sp, sp_next);
                if nb != 1 {
                    if nb > 1 {
                        check_next_start_point(line, tzones, sp_next, prepend);
                    } else {
                        nb = 0;
                    }
                } else {
                    sp_next.angle = angle;
                }
            } else {
                nb = 0;
            }
        } else if (sp.e1 == -2) && (sp.e2 >= 0) {
            let next2 = next_of(&self.m2.edges, sp.e2, sp.t2);
            let mut angle = -2.0;
            if check_couple_and_get_angle(sp.t1, next2, &mut angle, &mut self.couples) {
                nb = self.next_starting_points_research(sp.t1, next2, sp, sp_next);
                if nb != 1 {
                    if nb > 1 {
                        check_next_start_point(line, tzones, sp_next, prepend);
                    } else {
                        nb = 0;
                    }
                } else {
                    sp_next.angle = angle;
                }
            } else {
                nb = 0;
            }
        } else if (sp.e1 == -2) && (sp.e2 == -2) {
            nb = 0;
        } else if (sp.e1 >= 0) && (sp.e2 >= 0) {
            let next1 = next_of(&self.m1.edges, sp.e1, sp.t1);
            let next2 = next_of(&self.m2.edges, sp.e2, sp.t2);
            let mut angle = -2.0;
            let (mut it11, mut it22) = (None, None);
            if check_couple_and_get_angle2(next1, next2, sp.t1, sp.t2, &mut it11, &mut it22, &mut angle, &mut self.couples) {
                nb = self.next_starting_points_research(next1, next2, sp, sp_next);
                if nb != 1 {
                    if nb > 1 {
                        check_next_start_point(line, tzones, sp_next, prepend);
                    }
                    nb = 0;
                } else {
                    sp_next.angle = angle;
                    if let Some(i) = it11 {
                        self.couples[i].analyzed = true;
                    }
                    if let Some(i) = it22 {
                        self.couples[i].analyzed = true;
                    }
                }
            } else {
                nb = 0;
            }
        }
        nb
    }
}

/// DegeneratedIndex: the 1-based indices of the parameters (in `xpars`) of the degenerated boundary isolines
/// in direction `iso` (1: V = const, 2: U = const), 0 when none.
fn degenerated_index(xpars: &[f64], nbx: i32, s: &Surface, iso: i32) -> Result<(i32, i32)> {
    let (mut i1, mut i2) = (0, 0);
    let tol2 = MY_TOLERANCE * MY_TOLERANCE;
    let (b1, d1, b2, d2) = if iso == 1 {
        let (b1, d1) = is_degenerated(s, 1, tol2)?;
        let (b2, d2) = is_degenerated(s, 2, tol2)?;
        (b1, d1, b2, d2)
    } else if iso == 2 {
        let (b1, d1) = is_degenerated(s, 3, tol2)?;
        let (b2, d2) = is_degenerated(s, 4, tol2)?;
        (b1, d1, b2, d2)
    } else {
        return Ok((0, 0));
    };
    if !(b1 || b2) {
        return Ok((0, 0));
    }
    for i in 1..=nbx {
        let x = xpars[(i - 1) as usize];
        if b1 && (x - d1).abs() < MY_TOLERANCE {
            i1 = i;
        }
        if b2 && (x - d2).abs() < MY_TOLERANCE {
            i2 = i;
        }
    }
    Ok((i1, i2))
}

/// IsDegenerated: whether the boundary isoline `index` (1: V = V1, 2: V = V2, 3: U = U1, 4: U = U2) is one
/// point, from 3 samples. Faithful quirk: the samples after the first are taken at i * dU (i * dV), not from
/// the first parameter.
fn is_degenerated(s: &Surface, index: i32, tol2: f64) -> Result<(bool, f64)> {
    let nbp = 3;
    let mut deg_x = 99.0;
    let u1 = s.first_u_parameter();
    let u2 = s.last_u_parameter();
    let v1 = s.first_v_parameter();
    let v2 = s.last_v_parameter();
    if index < 3 {
        let v = if index == 2 { v2 } else { v1 };
        let du = (u2 - u1) / (nbp - 1) as f64;
        let mut p1 = s.value(u1, v)?;
        for i in 1..nbp {
            let mut u = i as f64 * du;
            if i == nbp - 1 {
                u = u2;
            }
            let p2 = s.value(u, v)?;
            if p1.square_distance(&p2) > tol2 {
                return Ok((false, deg_x));
            }
            p1 = p2;
        }
        deg_x = v;
        Ok((true, deg_x))
    } else {
        let u = if index == 4 { u2 } else { u1 };
        let dv = (v2 - v1) / (nbp - 1) as f64;
        let mut p1 = s.value(u, v1)?;
        for i in 1..nbp {
            let mut v = i as f64 * dv;
            if i == nbp - 1 {
                v = v2;
            }
            let p2 = s.value(u, v)?;
            if p1.square_distance(&p2) > tol2 {
                return Ok((false, deg_x));
            }
            p1 = p2;
        }
        deg_x = u;
        Ok((true, deg_x))
    }
}

/// The BVH box (Bnd_Tools::Bnd2BVH) of a triangle's Bnd_Box: (min, max) with the gap included.
type BvhBox = ([f64; 3], [f64; 3]);

fn bvh_is_out(a: &BvhBox, b: &BvhBox) -> bool {
    // BVH_Box::IsOut(BVH_Box): invalid boxes (min.x > max.x) are out.
    if !(b.0[0] <= b.1[0]) || !(a.0[0] <= a.1[0]) {
        return true;
    }
    for i in 0..3 {
        if a.0[i] > b.1[i] || a.1[i] < b.0[i] {
            return true;
        }
    }
    false
}

struct BvhNode {
    bmin: [f64; 3],
    bmax: [f64; 3],
    /// When `len > 0`, leaf covering `s2[start..start+len]`.
    /// When `len == 0`, internal node with left child `idx + 1` and right child `right`.
    start: u32,
    len: u32,
    right: u32,
}

fn build_bvh(items: &mut [(i32, BvhBox)], start: usize, len: usize, nodes: &mut Vec<BvhNode>) -> usize {
    let idx = nodes.len();
    let mut bmin = [f64::INFINITY; 3];
    let mut bmax = [f64::NEG_INFINITY; 3];
    for (_, (lo, hi)) in &items[start..start + len] {
        for a in 0..3 {
            if lo[a] < bmin[a] {
                bmin[a] = lo[a];
            }
            if hi[a] > bmax[a] {
                bmax[a] = hi[a];
            }
        }
    }
    if len <= 8 {
        nodes.push(BvhNode { bmin, bmax, start: start as u32, len: len as u32, right: 0 });
        return idx;
    }
    let mut cmin = [f64::INFINITY; 3];
    let mut cmax = [f64::NEG_INFINITY; 3];
    for (_, (lo, hi)) in &items[start..start + len] {
        for a in 0..3 {
            let c = lo[a] + hi[a];
            if c < cmin[a] {
                cmin[a] = c;
            }
            if c > cmax[a] {
                cmax[a] = c;
            }
        }
    }
    let sx = cmax[0] - cmin[0];
    let sy = cmax[1] - cmin[1];
    let sz = cmax[2] - cmin[2];
    let ax = if sx >= sy && sx >= sz {
        0
    } else if sy >= sz {
        1
    } else {
        2
    };
    let mid = len / 2;
    items[start..start + len].select_nth_unstable_by(mid, |a, b| {
        (a.1 .0[ax] + a.1 .1[ax]).total_cmp(&(b.1 .0[ax] + b.1 .1[ax]))
    });
    nodes.push(BvhNode { bmin, bmax, start: 0, len: 0, right: 0 });
    build_bvh(items, start, mid, nodes);
    let right = build_bvh(items, start + mid, len - mid, nodes);
    nodes[idx].right = right as u32;
    idx
}

/// GetInterferingTriangles: for every triangle of surface 1 (ascending) that may intersect, the triangles of
/// surface 2 (ascending) whose boxes overlap its box. The boxes are computed (and cached in the triangles) for
/// surface 1 first; OCCT stops before surface 2 when surface 1 has no candidate.
fn interfering_triangles(m1: &mut Mesh, m2: &mut Mesh) -> Vec<(i32, Vec<i32>)> {
    let mut sets: [Vec<(i32, BvhBox)>; 2] = [Vec::new(), Vec::new()];
    for (k, m) in [m1, m2].into_iter().enumerate() {
        let n = m.triangles.nb_items();
        sets[k].reserve(n.max(0) as usize);
        for j in 0..n {
            let t = &mut m.triangles[j];
            if !t.is_intersection_possible || t.is_degenerated {
                continue;
            }
            let b = t.bounding_box(&m.points);
            let (x0, y0, z0, x1, y1, z1) = b.get().expect("a triangle box is never void");
            sets[k].push((j, ([x0, y0, z0], [x1, y1, z1])));
        }
        if sets[k].is_empty() {
            return Vec::new();
        }
    }
    let [set0, mut s2] = sets;
    let s2_len = s2.len();
    let mut nodes: Vec<BvhNode> = Vec::with_capacity((s2_len / 4).max(1) * 2);
    build_bvh(&mut s2, 0, s2_len, &mut nodes);

    let mut out: Vec<(i32, Vec<i32>)> = Vec::new();
    let mut stack = [0usize; 64];
    for (i, bi) in &set0 {
        if !(bi.0[0] <= bi.1[0]) {
            continue;
        }
        let mut js: Vec<i32> = Vec::new();
        let mut sp = 1usize;
        stack[0] = 0;
        while sp > 0 {
            sp -= 1;
            let ni = stack[sp];
            let node = &nodes[ni];
            if bi.0[0] > node.bmax[0]
                || bi.1[0] < node.bmin[0]
                || bi.0[1] > node.bmax[1]
                || bi.1[1] < node.bmin[1]
                || bi.0[2] > node.bmax[2]
                || bi.1[2] < node.bmin[2]
            {
                continue;
            }
            if node.len > 0 {
                let st = node.start as usize;
                let en = st + node.len as usize;
                for (j, bj) in &s2[st..en] {
                    if !bvh_is_out(bi, bj) {
                        js.push(*j);
                    }
                }
            } else {
                stack[sp] = node.right as usize;
                stack[sp + 1] = ni + 1;
                sp += 2;
            }
        }
        if !js.is_empty() {
            js.sort_unstable();
            out.push((*i, js));
        }
    }
    out
}

/// TrianglesDeflectionsRefinement (static in OCCT): refines the interfering triangles that deflect more than
/// the critical deflections; triangles without a partner cannot intersect.
fn triangles_deflections_refinement(
    s1: &Surface,
    m1: &mut Mesh,
    fc1: f64,
    s2: &Surface,
    m2: &mut Mesh,
    fc2: f64,
) -> Result<()> {
    let pairs = interfering_triangles(m1, m2);
    // IndexedDataMap Seek by triangle index.
    let mut seek: Vec<Option<usize>> = vec![None; m1.triangles.nb_items().max(0) as usize];
    for (k, (i, _)) in pairs.iter().enumerate() {
        seek[*i as usize] = Some(k);
    }
    let fin1 = m1.triangles.nb_items();
    let fin2 = m2.triangles.nb_items();
    let mut in_s2 = vec![false; fin2.max(0) as usize];
    let mut extent = 0;
    for i_s1 in 0..fin1 {
        if !m1.triangles[i_s1].is_intersection_possible {
            continue;
        }
        let li = match seek[i_s1 as usize] {
            Some(k) if !pairs[k].1.is_empty() => &pairs[k].1,
            _ => {
                m1.triangles[i_s1].is_intersection_possible = false;
                continue;
            }
        };
        if m1.triangles[i_s1].deflection > fc1 {
            middle_refinement(i_s1, s1, &mut m1.points, &mut m1.triangles, &mut m1.edges)?;
        }
        for &i_s2 in li {
            if !in_s2[i_s2 as usize] {
                in_s2[i_s2 as usize] = true;
                extent += 1;
                if m2.triangles[i_s2].deflection > fc2 {
                    middle_refinement(i_s2, s2, &mut m2.points, &mut m2.triangles, &mut m2.edges)?;
                }
            }
        }
    }
    if extent < fin2 {
        for i_s2 in 0..fin2 {
            if !in_s2[i_s2 as usize] {
                m2.triangles[i_s2].is_intersection_possible = false;
            }
        }
    }
    Ok(())
}

/// LargeTrianglesDeflectionsRefinement (static in OCCT): refines the triangles of one surface that meet the
/// other surface's box, repeatedly where they deflect more than half the box's smallest size.
fn large_triangles_deflections_refinement(s: &Surface, m: &mut Mesh, opposite: &BndBox) -> Result<()> {
    let mut lit: Vec<i32> = Vec::new();
    let n = m.triangles.nb_items();
    for i in 0..n {
        let t = &mut m.triangles[i];
        if !t.is_intersection_possible || t.is_degenerated {
            continue;
        }
        let b = *t.bounding_box(&m.points);
        if b.is_void() {
            continue;
        }
        if b.is_out(opposite) {
            t.is_intersection_possible = false;
            continue;
        }
        lit.push(i);
    }
    if lit.is_empty() {
        return Ok(());
    }
    let (x0, y0, z0, x1, y1, z1) = bnd_get(opposite)?;
    let dx = (x1 - x0).abs();
    let dy = (y1 - y0).abs();
    let mut diag = (z1 - z0).abs();
    let dd = if dx > dy { dy } else { dx };
    if diag > dd {
        diag = dd;
    }
    let crit = diag * 0.5;
    for i in lit {
        if m.triangles[i].deflection > crit {
            multiple_middle_refinement(crit, opposite, i, s, &mut m.points, &mut m.triangles, &mut m.edges)?;
        } else {
            middle_refinement(i, s, &mut m.points, &mut m.triangles, &mut m.edges)?;
        }
    }
    Ok(())
}

#[inline]
fn max_sr(a: f64, b: f64, c: f64) -> f64 {
    let mut t = a;
    if b > t {
        t = b;
    }
    if c > t {
        t = c;
    }
    t
}
#[inline]
fn min_sr(a: f64, b: f64, c: f64) -> f64 {
    let mut t = a;
    if b < t {
        t = b;
    }
    if c < t {
        t = c;
    }
    t
}

fn project6(ax: &Point, p1: &Point, p2: &Point, p3: &Point, q1: &Point, q2: &Point, q3: &Point) -> bool {
    let (pp1, pp2, pp3) = (ax.dot(p1), ax.dot(p2), ax.dot(p3));
    let (qq1, qq2, qq3) = (ax.dot(q1), ax.dot(q2), ax.dot(q3));
    let mx1 = max_sr(pp1, pp2, pp3);
    let mn1 = min_sr(pp1, pp2, pp3);
    let mx2 = max_sr(qq1, qq2, qq3);
    let mn2 = min_sr(qq1, qq2, qq3);
    if mn1 > mx2 {
        return false;
    }
    if mn2 > mx1 {
        return false;
    }
    true
}

fn xyz(x: f64, y: f64, z: f64) -> Point {
    Point { x, y, z, ..Point::default() }
}

/// IntPolyh_MaillageAffinage::TriContact: separating-axis test of two triangles (box, both normals, the 9
/// edge cross products, the 6 in-plane outward normals); `angle` gets the cosine between the normals when
/// both are not null (else keeps its value).
pub fn tri_contact(pp1: &Point, pp2: &Point, pp3: &Point, qq1: &Point, qq2: &Point, qq3: &Point, angle: &mut f64) -> i32 {
    if max_sr(pp1.x, pp2.x, pp3.x) < min_sr(qq1.x, qq2.x, qq3.x) {
        return 0;
    }
    if max_sr(pp1.y, pp2.y, pp3.y) < min_sr(qq1.y, qq2.y, qq3.y) {
        return 0;
    }
    if max_sr(pp1.z, pp2.z, pp3.z) < min_sr(qq1.z, qq2.z, qq3.z) {
        return 0;
    }
    if min_sr(pp1.x, pp2.x, pp3.x) > max_sr(qq1.x, qq2.x, qq3.x) {
        return 0;
    }
    if min_sr(pp1.y, pp2.y, pp3.y) > max_sr(qq1.y, qq2.y, qq3.y) {
        return 0;
    }
    if min_sr(pp1.z, pp2.z, pp3.z) > max_sr(qq1.z, qq2.z, qq3.z) {
        return 0;
    }
    let rel = |a: &Point| xyz(a.x - pp1.x, a.y - pp1.y, a.z - pp1.z);
    let p1 = rel(pp1);
    let p2 = rel(pp2);
    let p3 = rel(pp3);
    let q1 = rel(qq1);
    let q2 = rel(qq2);
    let q3 = rel(qq3);
    let d = |a: &Point, b: &Point| xyz(a.x - b.x, a.y - b.y, a.z - b.z);
    let e1 = d(&p2, &p1);
    let e2 = d(&p3, &p2);
    let e3 = d(&p1, &p3);
    let f1 = d(&q2, &q1);
    let f2 = d(&q3, &q2);
    let f3 = d(&q1, &q3);
    let cr = |a: &Point, b: &Point| {
        let mut r = Point::default();
        r.cross(a, b);
        r
    };
    let n1 = cr(&e1, &e2);
    let m1 = cr(&f1, &f2);
    let g1 = cr(&e1, &n1);
    let g2 = cr(&e2, &n1);
    let g3 = cr(&e3, &n1);
    let h1 = cr(&f1, &m1);
    let h2 = cr(&f2, &m1);
    let h3 = cr(&f3, &m1);
    let ef = [
        cr(&e1, &f1),
        cr(&e1, &f2),
        cr(&e1, &f3),
        cr(&e2, &f1),
        cr(&e2, &f2),
        cr(&e2, &f3),
        cr(&e3, &f1),
        cr(&e3, &f2),
        cr(&e3, &f3),
    ];
    let axes = [&n1, &m1, &ef[0], &ef[1], &ef[2], &ef[3], &ef[4], &ef[5], &ef[6], &ef[7], &ef[8], &g1, &g2, &g3, &h1, &h2, &h3];
    for ax in axes {
        if !project6(ax, &p1, &p2, &p3, &q1, &q2, &q3) {
            return 0;
        }
    }
    let sq_n1 = n1.square_modulus();
    let mut sq_m1 = -1.0;
    if sq_n1 > SQUARE_MY_CONFUSION_PRECISION {
        sq_m1 = m1.square_modulus();
    }
    if sq_m1 > SQUARE_MY_CONFUSION_PRECISION {
        *angle = (n1.dot(&m1)) / (sq_n1.sqrt() * sq_m1.sqrt());
    }
    1
}

/// TestNbPoints: merges the 0, 1 or 2 points found on one edge into the couple's points (3 = too many).
fn test_nb_points(nb: i32, total: &mut i32, pt1: &StartPoint, pt2: &StartPoint, sp1: &mut StartPoint, sp2: &mut StartPoint) {
    if nb > 2 {
        return;
    }
    if (nb == 1) && (*total == 0) {
        *sp1 = *pt1;
        *total = 1;
    } else if (nb == 1) && (*total == 1) {
        if pt1.check_same_sp(sp1) != 1 {
            *sp2 = *pt1;
            *total = 2;
        }
    } else if (nb == 1) && (*total == 2) {
        if (sp1.check_same_sp(pt1) != 0) || (sp2.check_same_sp(pt1) != 0) {
            *total = 2;
        } else {
            *total = 3;
        }
    } else if (nb == 2) && (*total == 0) {
        *sp1 = *pt1;
        *sp2 = *pt2;
        *total = 2;
    } else if (nb == 2) && (*total == 1) {
        if sp1.check_same_sp(pt1) != 0 {
            *sp2 = *pt2;
            *total = 2;
        } else if sp1.check_same_sp(pt2) != 0 {
            *sp2 = *pt1;
            *total = 2;
        } else {
            *total = 3;
        }
    } else if (nb == 2) && (*total == 2) {
        if (sp1.check_same_sp(pt1) != 0) || (sp1.check_same_sp(pt2) != 0) {
            if (sp2.check_same_sp(pt1) != 0) || (sp2.check_same_sp(pt2) != 0) {
                *total = 2;
            } else {
                *total = 3;
            }
        } else {
            *total = 3;
        }
    }
}

/// CalculPtsInterTriEdgeCoplanaires: the points where an edge lying in the plane of a triangle crosses the
/// triangle's side `cote` (or overlaps it when parallel).
#[allow(clippy::too_many_arguments)]
fn calcul_pts_inter_tri_edge_coplanaires(
    tri_surf_id: i32,
    normale_tri: &Point,
    tri1: &Triangle,
    tri2: &Triangle,
    pe1: &Point,
    pe2: &Point,
    edge: &Point,
    edge_index: i32,
    pt1: &Point,
    pt2: &Point,
    cote: &Point,
    cote_index: i32,
    sp1: &mut StartPoint,
    sp2: &mut StartPoint,
    nb_points: &mut i32,
) {
    let mut ave = Vec3::new(edge.x, edge.y, edge.z);
    let mut avc = Vec3::new(cote.x, cote.y, cote.z);
    let de = ave.square_magnitude();
    let dc = avc.square_magnitude();
    if de > SQUARE_MY_CONFUSION_PRECISION {
        ave.divide(de);
    }
    if dc > SQUARE_MY_CONFUSION_PRECISION {
        avc.divide(dc);
    }
    // gp_Vec::IsParallel; its null-magnitude check is compiled out of release OCCT and the edges here are not
    // null (TriangleEdgeContact rejects zero-length sides and edges).
    let parallel = ave.is_parallel(&avc, MY_CONFUSION_PRECISION).unwrap_or(false);
    if !parallel {
        let mut per = Point::default();
        per.cross(normale_tri, cote);
        let p1p = per.dot(pe1);
        let p2p = per.dot(pe2);
        let p0p = per.dot(pt1);
        if (((p1p >= p0p) && (p0p >= p2p)) || ((p1p <= p0p) && (p0p <= p2p))) && ((p1p - p2p).abs() > EPS) {
            let lambda = (p1p - p0p) / (p1p - p2p);
            let pie = if lambda.abs() < EPS {
                *pe1
            } else if lambda.abs() > 1.0 - EPS {
                *pe2
            } else {
                pe1.add(&edge.mul(lambda))
            };
            let mut alpha = precision::REAL_LAST;
            if cote.x != 0.0 {
                alpha = (pie.x - pt1.x) / cote.x;
            } else if cote.y != 0.0 {
                alpha = (pie.y - pt1.y) / cote.y;
            } else if cote.z != 0.0 {
                alpha = (pie.z - pt1.z) / cote.z;
            }
            if alpha < -EPS {
            } else if *nb_points == 0 || *nb_points == 1 {
                let sp: &mut StartPoint = if *nb_points == 0 { sp1 } else { sp2 };
                let second = *nb_points == 1;
                sp.set_xyz(pie.x, pie.y, pie.z);
                if tri_surf_id == 1 {
                    if alpha.abs() < EPS {
                        sp.set_uv1(pt1.u, pt1.v);
                        sp.set_uv2(pie.u, pie.v);
                        sp.e1 = -1;
                    }
                    if alpha.abs() > 1.0 - EPS {
                        sp.set_uv1(pt2.u, pt2.v);
                        sp.set_uv2(pie.u, pie.v);
                        sp.e1 = -1;
                    } else {
                        sp.set_uv1(pt1.u + cote.u * alpha, pt1.v + cote.v * alpha);
                        sp.set_uv2(pie.u, pie.v);
                        sp.e1 = tri1.get_edge_number(cote_index);
                        if tri1.get_edge_orientation(cote_index) > 0 {
                            sp.lambda1 = alpha;
                        } else {
                            sp.lambda1 = 1.0 - alpha;
                        }
                    }
                    *nb_points += 1;
                } else if tri_surf_id == 2 {
                    if alpha.abs() < EPS {
                        sp.set_uv2(pt1.u, pt1.v);
                        sp.set_uv1(pie.u, pie.v);
                        sp.e2 = -1;
                    }
                    if alpha.abs() > 1.0 - EPS {
                        sp.set_uv2(pt2.u, pt2.v);
                        sp.set_uv1(pie.u, pie.v);
                        sp.e2 = -1;
                    } else {
                        sp.set_uv1(pie.u, pie.v);
                        sp.set_uv2(pt1.u + cote.u * alpha, pt1.v + cote.v * alpha);
                        sp.e2 = tri2.get_edge_number(cote_index);
                        // Faithful quirk: the second point reads Tri1's orientation here.
                        let o = if second { tri1.get_edge_orientation(cote_index) } else { tri2.get_edge_orientation(cote_index) };
                        if o > 0 {
                            sp.lambda2 = alpha;
                        } else {
                            sp.lambda2 = 1.0 - alpha;
                        }
                    }
                    *nb_points += 1;
                }
            }
        }
    } else {
        let pe1p = cote.dot(pe1);
        let pe2p = cote.dot(pe2);
        let pt1p = cote.dot(pt1);
        let pt2p = cote.dot(pt2);
        let (mut lambda1, mut alpha1) = (0., 0.);
        let mut pep1 = Point::default();
        let mut ptp1 = Point::default();
        let mut pep2 = Point::default();
        let mut ptp2 = Point::default();
        if pe1p > pe2p {
            if (pt1p < pe1p) && (pe1p <= pt2p) {
                lambda1 = 0.0;
                pep1 = *pe1;
                alpha1 = (pe1p - pt1p) / (pt2p - pt1p);
                ptp1 = pt1.add(&cote.mul(alpha1));
                *nb_points = 1;
                if pt1p <= pe2p {
                    pep2 = *pe2;
                    let alpha2 = (pe2p - pt1p) / (pt2p - pt1p);
                    ptp2 = pt1.add(&cote.mul(alpha2));
                    *nb_points = 2;
                } else {
                    let lambda2 = (pt1p - pe1p) / (pe2p - pe1p);
                    pep2 = pe1.add(&edge.mul(lambda2));
                    ptp2 = *pt1;
                    *nb_points = 2;
                }
            } else if (pt2p < pe1p) && (pe1p <= pt1p) {
                lambda1 = 0.0;
                pep1 = *pe1;
                alpha1 = (pt1p - pe1p) / (pt1p - pt2p);
                ptp1 = pt1.add(&cote.mul(alpha1));
                *nb_points = 1;
                if pt2p <= pe2p {
                    pep2 = *pe2;
                    let alpha2 = (pe2p - pt1p) / (pt2p - pt1p);
                    ptp2 = pt1.add(&cote.mul(alpha2));
                    *nb_points = 2;
                } else {
                    let lambda2 = (pt2p - pe1p) / (pe2p - pe1p);
                    pep2 = pe1.add(&edge.mul(lambda2));
                    ptp2 = *pt2;
                    *nb_points = 2;
                }
            }
        }
        if pe1p < pe2p {
            if (pt1p < pe2p) && (pe2p <= pt2p) {
                lambda1 = 1.0;
                pep1 = *pe2;
                alpha1 = (pe2p - pt1p) / (pt2p - pt1p);
                ptp1 = pt1.add(&cote.mul(alpha1));
                *nb_points = 1;
                if pt1p <= pe1p {
                    pep2 = *pe1;
                    let alpha2 = (pe1p - pt1p) / (pt2p - pt1p);
                    ptp2 = pt1.add(&cote.mul(alpha2));
                    *nb_points = 2;
                } else {
                    let lambda2 = (pt1p - pe1p) / (pe2p - pe1p);
                    // Faithful quirk: from PE2, not PE1.
                    pep2 = pe2.add(&edge.mul(lambda2));
                    ptp2 = *pt1;
                    *nb_points = 2;
                }
            } else if (pt2p < pe2p) && (pe2p <= pt1p) {
                lambda1 = 1.0;
                pep1 = *pe2;
                alpha1 = (pt1p - pe2p) / (pt1p - pt2p);
                ptp1 = pt1.add(&cote.mul(alpha1));
                *nb_points = 1;
                if pt2p <= pe1p {
                    pep2 = *pe1;
                    let alpha2 = (pe1p - pt1p) / (pt2p - pt1p);
                    ptp2 = pt1.add(&cote.mul(alpha2));
                    *nb_points = 2;
                } else {
                    let lambda2 = (pt2p - pe1p) / (pe2p - pe1p);
                    pep2 = pe1.add(&edge.mul(lambda2));
                    ptp2 = *pt2;
                    *nb_points = 2;
                }
            }
        }
        if *nb_points != 0 {
            sp1.set_xyz(pep1.x, pep1.y, pep1.z);
            if tri_surf_id == 1 {
                sp1.set_uv1(ptp1.u, ptp1.v);
                sp1.set_uv2(pep1.u, pep1.v);
                sp1.e1 = tri1.get_edge_number(cote_index);
                sp1.lambda1 = if tri1.get_edge_orientation(cote_index) > 0 { alpha1 } else { 1.0 - alpha1 };
                sp1.lambda2 = if tri2.get_edge_orientation(edge_index) > 0 { lambda1 } else { 1.0 - lambda1 };
            }
            if tri_surf_id == 2 {
                // Faithful quirk: U and V are crossed between the two points.
                sp1.set_uv1(pep1.u, ptp1.v);
                sp1.set_uv2(ptp1.u, pep1.v);
                sp1.e2 = tri2.get_edge_number(cote_index);
                sp1.lambda1 = if tri2.get_edge_orientation(cote_index) > 0 { alpha1 } else { 1.0 - alpha1 };
                sp1.lambda2 = if tri1.get_edge_orientation(edge_index) > 0 { lambda1 } else { 1.0 - lambda1 };
            }
            if (*nb_points == 2) && ((pep1.u - pep2.u).abs() < EPS) && ((pep1.v - pep2.v).abs() < EPS) {
                *nb_points = 1;
            }
            if *nb_points == 2 {
                // Faithful quirk: the second point gets the first point's alpha1/lambda1.
                sp2.set_xyz(pep2.x, pep2.y, pep2.z);
                if tri_surf_id == 1 {
                    sp2.set_uv1(ptp2.u, ptp2.v);
                    sp2.set_uv2(pep2.u, pep2.v);
                    sp2.e1 = tri1.get_edge_number(cote_index);
                    sp2.lambda1 = if tri1.get_edge_orientation(cote_index) > 0 { alpha1 } else { 1.0 - alpha1 };
                    sp2.lambda2 = if tri2.get_edge_orientation(edge_index) > 0 { lambda1 } else { 1.0 - lambda1 };
                }
                if tri_surf_id == 2 {
                    sp2.set_uv1(pep2.u, ptp2.v);
                    sp2.set_uv2(ptp2.u, pep2.v);
                    sp2.e2 = tri2.get_edge_number(cote_index);
                    sp2.lambda1 = if tri1.get_edge_orientation(cote_index) > 0 { alpha1 } else { 1.0 - alpha1 };
                    sp2.lambda2 = if tri2.get_edge_orientation(edge_index) > 0 { lambda1 } else { 1.0 - lambda1 };
                }
            }
        }
    }
    if *nb_points > 0 {
        if sp1.lambda1.abs() < EPS {
            sp1.e1 = -1;
        }
        if (sp1.lambda1 - 1.0).abs() < EPS {
            sp1.e1 = -1;
        }
        if sp1.lambda2.abs() < EPS {
            sp1.e2 = -1;
        }
        if (sp1.lambda2 - 1.0).abs() < EPS {
            sp1.e2 = -1;
        }
    }
    if *nb_points == 2 {
        if sp2.lambda1.abs() < EPS {
            sp2.e1 = -1;
        }
        if (sp2.lambda1 - 1.0).abs() < EPS {
            sp2.e1 = -1;
        }
        if sp2.lambda2.abs() < EPS {
            sp2.e2 = -1;
        }
        if (sp2.lambda2 - 1.0).abs() < EPS {
            sp2.e2 = -1;
        }
    }
}

/// IntPolyh_MaillageAffinage::TriangleEdgeContact: the points where edge (PE1, PE2) of one triangle crosses
/// the other triangle (PT1, PT2, PT3) with normal `normale_t`.
#[allow(clippy::too_many_arguments)]
pub fn triangle_edge_contact(
    tri_surf_id: i32,
    edge_index: i32,
    tri1: &Triangle,
    tri2: &Triangle,
    pt1: &Point,
    pt2: &Point,
    pt3: &Point,
    cote12: &Point,
    cote23: &Point,
    cote31: &Point,
    pe1: &Point,
    pe2: &Point,
    edge: &Point,
    normale_t: &Point,
    sp1: &mut StartPoint,
    sp2: &mut StartPoint,
) -> i32 {
    let alpha;
    let mut beta = 0.;
    if tri_surf_id == 1 {
        sp1.e2 = tri2.get_edge_number(edge_index);
        sp2.e2 = tri2.get_edge_number(edge_index);
    } else if tri_surf_id == 2 {
        sp1.e1 = tri1.get_edge_number(edge_index);
        sp2.e1 = tri1.get_edge_number(edge_index);
    }
    let mut nb_points = 0;
    let degenerate = normale_t.square_modulus() == 0.0
        || (cote12.square_modulus() == 0.0)
        || (cote23.square_modulus() == 0.0)
        || (cote31.square_modulus() == 0.0)
        || edge.square_modulus() == 0.0;
    if !degenerate {
        let pe1d = normale_t.dot(pe1);
        let pe2d = normale_t.dot(pe2);
        let pt1d = normale_t.dot(pt1);
        if ((pe1d - pt1d).abs() < EPS) && ((pe2d - pt1d).abs() < EPS) {
            let mut perp = Point::default();
            perp.cross(normale_t, edge);
            let pp1 = perp.dot(pt1);
            let pp2 = perp.dot(pt2);
            let pp3 = perp.dot(pt3);
            let ppe1 = perp.dot(pe1);
            if ((pp1 - pp2).abs() < EPS) && ((pp1 - pp3).abs() < EPS) {
            } else {
                let calc = |a: &Point, b: &Point, c: &Point, ci: i32, sp1: &mut StartPoint, sp2: &mut StartPoint, nb: &mut i32| {
                    calcul_pts_inter_tri_edge_coplanaires(
                        tri_surf_id, normale_t, tri1, tri2, pe1, pe2, edge, edge_index, a, b, c, ci, sp1, sp2, nb,
                    )
                };
                if ((pp1 >= ppe1) && (pp2 <= ppe1) && (pp3 <= ppe1)) || ((pp1 <= ppe1) && (pp2 >= ppe1) && (pp3 >= ppe1)) {
                    calc(pt1, pt2, cote12, 1, sp1, sp2, &mut nb_points);
                    if (nb_points > 1) && ((sp2.u1 - sp1.u1).abs() < EPS) && ((sp1.v1 - sp2.v1).abs() < EPS) {
                        nb_points = 1;
                    }
                    if nb_points < 2 {
                        calc(pt3, pt1, cote31, 3, sp1, sp2, &mut nb_points);
                    }
                }
                // Faithful quirk: compares V2 of SP1 with V1 of SP2.
                if (nb_points > 1) && ((sp1.u1 - sp2.u1).abs() < EPS) && ((sp1.v2 - sp2.v1).abs() < EPS) {
                    nb_points = 1;
                }
                if nb_points >= 2 {
                    return nb_points;
                } else if (((pp2 >= ppe1) && (pp1 <= ppe1) && (pp3 <= ppe1)) || ((pp2 <= ppe1) && (pp1 >= ppe1) && (pp3 >= ppe1)))
                    && (nb_points < 2)
                {
                    calc(pt1, pt2, cote12, 1, sp1, sp2, &mut nb_points);
                    if (nb_points > 1) && ((sp2.u1 - sp1.u1).abs() < EPS) && ((sp1.v1 - sp2.v1).abs() < EPS) {
                        nb_points = 1;
                    }
                    if nb_points < 2 {
                        calc(pt2, pt3, cote23, 2, sp1, sp2, &mut nb_points);
                    }
                }
                if (nb_points > 1) && ((sp2.u1 - sp1.u1).abs() < EPS) && ((sp1.v1 - sp2.v1).abs() < EPS) {
                    nb_points = 1;
                }
                if nb_points >= 2 {
                    return nb_points;
                } else if (((pp3 >= ppe1) && (pp1 <= ppe1) && (pp2 <= ppe1)) || ((pp3 <= ppe1) && (pp1 >= ppe1) && (pp2 >= ppe1)))
                    && (nb_points < 2)
                {
                    calc(pt3, pt1, cote31, 3, sp1, sp2, &mut nb_points);
                    if (nb_points > 1) && ((sp2.u1 - sp1.u1).abs() < EPS) && ((sp1.v1 - sp2.v1).abs() < EPS) {
                        nb_points = 1;
                    }
                    if nb_points < 2 {
                        calc(pt2, pt3, cote23, 2, sp1, sp2, &mut nb_points);
                    }
                }
                if (nb_points > 1) && ((sp2.u1 - sp1.u1).abs() < EPS) && ((sp2.v1 - sp1.v1).abs() < EPS) {
                    nb_points = 1;
                }
                if nb_points >= 2 {
                    return nb_points;
                }
            }
        } else if ((pe1d >= pt1d) && (pt1d >= pe2d)) || ((pe1d <= pt1d) && (pt1d <= pe2d)) {
            let lambda = (pe1d - pt1d) / (pe1d - pe2d);
            let mut pi = Point::default();
            if lambda < -EPS {
            } else if lambda.abs() < EPS {
                pi = *pe1;
                if tri_surf_id == 1 {
                    sp1.e2 = -1;
                } else {
                    sp1.e1 = -1;
                }
            } else if (lambda - 1.0).abs() < EPS {
                pi = *pe2;
                if tri_surf_id == 1 {
                    sp1.e2 = -1;
                } else {
                    sp1.e1 = -1;
                }
            } else {
                pi = pe1.add(&edge.mul(lambda));
                if tri_surf_id == 1 {
                    sp1.lambda2 = if tri2.get_edge_orientation(edge_index) > 0 { lambda } else { 1.0 - lambda };
                }
                if tri_surf_id == 2 {
                    sp1.lambda1 = if tri1.get_edge_orientation(edge_index) > 0 { lambda } else { 1.0 - lambda };
                }
            }
            let cote23x = cote23.x;
            let mut d1 = 0.0;
            let mut d3 = 0.0;
            let mut d4 = 0.0;
            if cote23x.abs() > EPS {
                d1 = cote12.y - cote12.x * cote23.y / cote23x;
            }
            if d1.abs() > EPS {
                alpha = (pi.y - pt1.y - (pi.x - pt1.x) * cote23.y / cote23x) / d1;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else {
                    beta = (pi.x - pt1.x - alpha * cote12.x) / cote23x;
                }
            } else if (cote12.x.abs() > EPS) && (cote23x.abs() < EPS) {
                alpha = (pi.x - pt1.x) / cote12.x;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else if cote23.y.abs() > EPS {
                    beta = (pi.y - pt1.y - alpha * cote12.y) / cote23.y;
                } else if cote23.z.abs() > EPS {
                    beta = (pi.z - pt1.z - alpha * cote12.z) / cote23.z;
                }
            } else if (cote23.x.abs() > EPS) && {
                d3 = cote12.z - cote12.x * cote23.z / cote23.x;
                d3.abs() > EPS
            } {
                alpha = (pi.z - pt1.z - (pi.x - pt1.x) * cote23.z / cote23.x) / d3;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else {
                    beta = (pi.x - pt1.x - alpha * cote12.x) / cote23.x;
                }
            } else if (cote23.y.abs() > EPS) && {
                d4 = cote12.z - cote12.y * cote23.z / cote23.y;
                d4.abs() > EPS
            } {
                alpha = (pi.z - pt1.z - (pi.y - pt1.y) * cote23.z / cote23.y) / d4;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else {
                    beta = (pi.y - pt1.y - alpha * cote12.y) / cote23.y;
                }
            } else if (cote12.y.abs() > EPS) && (cote23.y.abs() < EPS) {
                alpha = (pi.y - pt1.y) / cote12.y;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else if cote23.z.abs() > EPS {
                    beta = (pi.z - pt1.z - alpha * cote12.z) / cote23.z;
                }
                // (OCCT prints "Cote PT2PT3 nul1" and both points otherwise.)
            } else if (cote12.z.abs() > EPS) && (cote23.z.abs() < EPS) {
                alpha = (pi.z - pt1.z) / cote12.z;
                if (alpha < -EPS) || (alpha > (1.0 + EPS)) {
                    return 0;
                } else if cote23.x.abs() > EPS {
                    beta = (pi.x - pt1.x - alpha * cote12.x) / cote23.x;
                }
            } else {
                alpha = precision::REAL_LAST;
                beta = precision::REAL_LAST;
            }
            let _ = (d3, d4);
            if (beta < -EPS) || (beta > (alpha + EPS)) {
                return 0;
            } else {
                sp1.set_xyz(pi.x, pi.y, pi.z);
                if tri_surf_id == 1 {
                    sp1.set_uv2(pi.u, pi.v);
                    sp1.set_uv1(pt1.u + cote12.u * alpha + cote23.u * beta, pt1.v + cote12.v * alpha + cote23.v * beta);
                    nb_points += 1;
                    if alpha < EPS {
                        sp1.set_xyz(pt1.x, pt1.y, pt1.z);
                        sp1.set_uv1(pt1.u, pt1.v);
                        sp1.e1 = -1;
                    } else if (beta < EPS) && ((1.0 - alpha).abs() < EPS) {
                        sp1.set_xyz(pt2.x, pt2.y, pt2.z);
                        sp1.set_uv1(pt2.u, pt2.v);
                        sp1.e1 = -1;
                    } else if ((beta - 1.0).abs() < EPS) && ((1.0 - alpha).abs() < EPS) {
                        sp1.set_xyz(pt3.x, pt3.y, pt3.z);
                        sp1.set_uv1(pt3.u, pt3.v);
                        sp1.e1 = -1;
                    } else if beta < EPS {
                        sp1.e1 = tri1.get_edge_number(1);
                        sp1.lambda1 = if tri1.get_edge_orientation(1) > 0 { alpha } else { 1.0 - alpha };
                    } else if (beta - alpha).abs() < EPS {
                        sp1.e1 = tri1.get_edge_number(3);
                        sp1.lambda1 = if tri1.get_edge_orientation(3) > 0 { 1.0 - alpha } else { alpha };
                    } else if (alpha - 1.0).abs() < EPS {
                        sp1.e1 = tri1.get_edge_number(2);
                        sp1.lambda1 = if tri1.get_edge_orientation(2) > 0 { beta } else { 1.0 - beta };
                    }
                } else if tri_surf_id == 2 {
                    sp1.set_uv1(pi.u, pi.v);
                    sp1.set_uv2(pt1.u + cote12.u * alpha + cote23.u * beta, pt1.v + cote12.v * alpha + cote23.v * beta);
                    nb_points += 1;
                    if alpha < EPS {
                        sp1.set_xyz(pt1.x, pt1.y, pt1.z);
                        sp1.set_uv2(pt1.u, pt1.v);
                        sp1.e2 = -1;
                    } else if (beta < EPS) && ((1.0 - alpha).abs() < EPS) {
                        sp1.set_xyz(pt2.x, pt2.y, pt2.z);
                        sp1.set_uv2(pt2.u, pt2.v);
                        sp1.e2 = -1;
                    } else if ((beta - 1.0).abs() < EPS) && ((1.0 - alpha).abs() < EPS) {
                        sp1.set_xyz(pt3.x, pt3.y, pt3.z);
                        sp1.set_uv2(pt3.u, pt3.v);
                        sp1.e2 = -1;
                    } else if beta < EPS {
                        sp1.e2 = tri2.get_edge_number(1);
                        sp1.lambda2 = if tri2.get_edge_orientation(1) > 0 { alpha } else { 1.0 - alpha };
                    } else if (beta - alpha).abs() < EPS {
                        sp1.e2 = tri2.get_edge_number(3);
                        sp1.lambda2 = if tri2.get_edge_orientation(3) > 0 { 1.0 - alpha } else { alpha };
                    } else if (alpha - 1.0).abs() < EPS {
                        // Faithful quirk: alpha where surface 1 uses beta.
                        sp1.e2 = tri2.get_edge_number(2);
                        sp1.lambda2 = if tri2.get_edge_orientation(2) > 0 { alpha } else { 1.0 - alpha };
                    }
                }
            }
        } else {
            return 0;
        }
    }
    nb_points
}

/// CheckCoupleAndGetAngle: marks the couple (T1, T2) analysed and returns its angle, if it is not yet.
fn check_couple_and_get_angle(t1: i32, t2: i32, angle: &mut f64, couples: &mut [Couple]) -> bool {
    for c in couples.iter_mut() {
        if !c.analyzed && c.index1 == t1 && c.index2 == t2 {
            c.analyzed = true;
            *angle = c.angle;
            return true;
        }
    }
    false
}

/// CheckCoupleAndGetAngle2: like CheckCoupleAndGetAngle for (T1, T2), also locating the couples (T1, T22)
/// and (T11, T2) (positions in `it11`, `it22`).
#[allow(clippy::too_many_arguments)]
fn check_couple_and_get_angle2(
    t1: i32,
    t2: i32,
    t11: i32,
    t22: i32,
    it11: &mut Option<usize>,
    it22: &mut Option<usize>,
    angle: &mut f64,
    couples: &mut [Couple],
) -> bool {
    let (mut test1, mut test2, mut test3) = (false, false, false);
    for (k, c) in couples.iter_mut().enumerate() {
        if c.analyzed {
            continue;
        }
        if c.index1 == t1 {
            if c.index2 == t2 {
                test1 = true;
                c.analyzed = true;
                *angle = c.angle;
            } else if c.index2 == t22 {
                test2 = true;
                *it11 = Some(k);
                *angle = c.angle;
            }
        } else if c.index1 == t11 {
            if c.index2 == t2 {
                test3 = true;
                *it22 = Some(k);
                *angle = c.angle;
            }
        }
        if test1 && test2 && test3 {
            break;
        }
    }
    test1
}

/// CheckNextStartPoint: a point on a vertex goes to the tangent zones (once; returns 0), any other point is
/// appended (or prepended) to the section line (returns 1).
fn check_next_start_point(line: &mut SectionLine, tzones: &mut ArrayOfTangentZones, sp: &mut StartPoint, prepend: bool) -> i32 {
    let mut test = 1;
    if (sp.e1 == -1) || (sp.e2 == -1) {
        let fin = tzones.nb_items();
        let mut k = 0;
        while k < fin {
            let t = tzones[k];
            if ((sp.u1 - t.u1).abs() < EPS) && ((sp.v1 - t.v1).abs() < EPS) && ((sp.u2 - t.u2).abs() < EPS) && ((sp.v2 - t.v2).abs() < EPS) {
                test = 0;
                k = fin;
            }
            k += 1;
        }
        if test != 0 {
            sp.chain_list = -1;
            tzones[fin] = *sp;
            tzones.increment_nb_items();
            test = 0;
        }
    } else if prepend {
        line.prepend(*sp);
    } else {
        let n = line.nb_start_points();
        *line.change_value(n) = *sp;
        line.increment_nb_start_points();
    }
    test
}

#[allow(dead_code)]
fn pnt(p: &Point) -> Pnt {
    Pnt::new(p.x, p.y, p.z)
}
