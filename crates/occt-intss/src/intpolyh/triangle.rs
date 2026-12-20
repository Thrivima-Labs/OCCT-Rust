//! Port of IntPolyh_Triangle (IntPolyh_Triangle.hxx/.cxx): a mesh triangle, its deflection, bounding box and
//! the middle refinement that splits it (and its neighbour across the longest edge) at the edge's middle.
//!
//! OCCT calls the refinement as a method of `TTriangles[NumTri]` while it appends to `TTriangles`; the port
//! takes the triangle by index (`middle_refinement(num_tri, ..)`), which is the same object.

use super::types::{ArrayOfEdges, ArrayOfPoints, ArrayOfTriangles, Edge, Point};
use crate::adaptor::Surface;
use crate::Result;
use occt_bnd::BndBox;
use occt_gp::{precision, Pnt};

const SQUARE_MY_CONFUSION_PRECISION: f64 = 10.0e-24;

/// IntPolyh_Triangle
#[derive(Clone, Copy, Debug)]
pub struct Triangle {
    pub points: [i32; 3],
    pub edges: [i32; 3],
    pub edges_orientations: [i32; 3],
    pub has_intersection: bool,
    pub is_intersection_possible: bool,
    pub is_degenerated: bool,
    pub deflection: f64,
    /// The cached bounding box (computed once, at the first BoundingBox call).
    pub bbox: BndBox,
}

impl Default for Triangle {
    fn default() -> Self {
        Triangle {
            points: [-1; 3],
            edges: [-1; 3],
            edges_orientations: [0; 3],
            has_intersection: false,
            is_intersection_possible: true,
            is_degenerated: false,
            deflection: 0.0,
            bbox: BndBox::new(),
        }
    }
}

impl Triangle {
    #[inline]
    pub fn first_point(&self) -> i32 {
        self.points[0]
    }
    #[inline]
    pub fn second_point(&self) -> i32 {
        self.points[1]
    }
    #[inline]
    pub fn third_point(&self) -> i32 {
        self.points[2]
    }
    #[inline]
    pub fn first_edge(&self) -> i32 {
        self.edges[0]
    }
    #[inline]
    pub fn second_edge(&self) -> i32 {
        self.edges[1]
    }
    #[inline]
    pub fn third_edge(&self) -> i32 {
        self.edges[2]
    }
    /// GetEdgeNumber(1..3), 0 outside.
    #[inline]
    pub fn get_edge_number(&self, i: i32) -> i32 {
        if (1..=3).contains(&i) {
            self.edges[(i - 1) as usize]
        } else {
            0
        }
    }
    /// GetEdgeOrientation(1..3), 0 outside.
    #[inline]
    pub fn get_edge_orientation(&self, i: i32) -> i32 {
        if (1..=3).contains(&i) {
            self.edges_orientations[(i - 1) as usize]
        } else {
            0
        }
    }

    /// ComputeDeflection: the distance from the surface point at the barycentre of the parameters to the
    /// triangle's plane (sets the degenerated flag when two nodes are degenerated or the triangle is flat).
    pub fn compute_deflection(&mut self, s: &Surface, pts: &ArrayOfPoints) -> Result<f64> {
        self.deflection = 0.;
        let p1 = pts[self.points[0]];
        let p2 = pts[self.points[1]];
        let p3 = pts[self.points[2]];
        let ideg = p1.degenerated as i32 + p2.degenerated as i32 + p3.degenerated as i32;
        if ideg > 1 {
            self.is_degenerated = true;
            return Ok(self.deflection);
        }
        let mut n = Point::default();
        n.cross(&p2.sub(&p1), &p3.sub(&p1));
        let sq = n.square_modulus();
        if sq < SQUARE_MY_CONFUSION_PRECISION {
            self.is_degenerated = true;
            return Ok(self.deflection);
        }
        let gu = (p1.u + p2.u + p3.u) / 3.0;
        let gv = (p1.v + p2.v + p3.v) / 3.0;
        let p = s.value(gu, gv)?;
        let bary = Point::new(p.x(), p.y(), p.z(), gu, gv);
        let n = n.divide(sq.sqrt());
        self.deflection = n.dot(&bary.sub(&p1)).abs();
        Ok(self.deflection)
    }

    /// GetNextTriangle: the triangle across edge `edge_num` (1..3), -1 when none.
    pub fn get_next_triangle(&self, tri: i32, edge_num: i32, edges: &ArrayOfEdges) -> i32 {
        if !(1..=3).contains(&edge_num) {
            return -1;
        }
        let e = &edges[self.edges[(edge_num - 1) as usize]];
        if e.triangle1 == tri {
            e.triangle2
        } else {
            e.triangle1
        }
    }

    /// LinkEdges2Triangle
    pub fn link_edges_2_triangle(&mut self, edges: &ArrayOfEdges, e1: i32, e2: i32, e3: i32) {
        if e1 < 0 || e2 < 0 || e3 < 0 {
            return;
        }
        self.edges = [e1, e2, e3];
        for k in 0..3 {
            self.edges_orientations[k] = if edges[self.edges[k]].point1 == self.points[k] { 1 } else { -1 };
        }
    }

    /// SetEdgeAndOrientation
    pub fn set_edge_and_orientation(&mut self, e: &Edge, index: i32) {
        let (pe1, pe2) = (e.point1, e.point2);
        let mut i1 = 1usize;
        for i in 0..3 {
            if i1 > 2 {
                i1 = 0;
            }
            if pe1 == self.points[i] && pe2 == self.points[i1] {
                self.edges[i] = index;
                self.edges_orientations[i] = 1;
                break;
            }
            if pe1 == self.points[i1] && pe2 == self.points[i] {
                self.edges[i] = index;
                self.edges_orientations[i] = -1;
                break;
            }
            i1 += 1;
        }
    }

    /// BoundingBox: computed on the first call (with the deflection of that moment plus Confusion as gap),
    /// then cached.
    pub fn bounding_box(&mut self, pts: &ArrayOfPoints) -> &BndBox {
        if self.bbox.is_void() {
            for k in 0..3 {
                let p = pts[self.points[k]];
                self.bbox.add_pnt(&Pnt::new(p.x, p.y, p.z));
            }
            self.bbox.set_gap(self.deflection + precision::confusion());
        }
        &self.bbox
    }
}

/// GetInfoTA: in the adjacent triangle `num_ta`, the point opposite the edge (P1, P2) and its two other edges.
fn get_info_ta(p1: i32, p2: i32, num_ta: i32, tris: &ArrayOfTriangles, out: &mut (i32, i32, i32, i32)) {
    let t = &tris[num_ta];
    let (p1b, p2b, p3b) = (t.points[0], t.points[1], t.points[2]);
    // out = (numP3b, P3bIndex, Edge2b, Edge3b)
    if (p1b != p1) && (p1b != p2) {
        out.0 = p1b;
        out.1 = 1;
        if p2b == p1 {
            out.3 = t.edges[0];
            out.2 = t.edges[2];
        } else {
            out.2 = t.edges[0];
            out.3 = t.edges[2];
        }
    } else if (p2b != p1) && (p2b != p2) {
        out.0 = p2b;
        out.1 = 2;
        if p1b == p1 {
            out.3 = t.edges[0];
            out.2 = t.edges[1];
        } else {
            out.2 = t.edges[0];
            out.3 = t.edges[1];
        }
    } else if (p3b != p1) && (p3b != p2) {
        out.0 = p3b;
        out.1 = 3;
        if p2b == p1 {
            out.3 = t.edges[1];
            out.2 = t.edges[2];
        } else {
            out.2 = t.edges[1];
            out.3 = t.edges[2];
        }
    }
}

fn new_triangle(
    p1: i32,
    p2: i32,
    p3: i32,
    tris: &mut ArrayOfTriangles,
    s: &Surface,
    pts: &ArrayOfPoints,
) -> Result<()> {
    let fin = tris.nb_items();
    let t = &mut tris[fin];
    t.points = [p1, p2, p3];
    t.compute_deflection(s, pts)?;
    tris.increment_nb_items();
    Ok(())
}

fn new_edge(p1: i32, p2: i32, t1: i32, t2: i32, edges: &mut ArrayOfEdges) {
    let fin = edges.nb_items();
    edges[fin] = Edge { point1: p1, point2: p2, triangle1: t1, triangle2: t2 };
    edges.increment_nb_items();
}

fn old_edge(e: i32, num_tri: i32, new_tri: i32, edges: &mut ArrayOfEdges) {
    if edges[e].triangle1 == num_tri {
        edges[e].triangle1 = new_tri;
    } else {
        edges[e].triangle2 = new_tri;
    }
}

fn link(tris: &mut ArrayOfTriangles, t: i32, edges: &ArrayOfEdges, e1: i32, e2: i32, e3: i32) {
    tris[t].link_edges_2_triangle(edges, e1, e2, e3);
}

/// IntPolyh_Triangle::MiddleRefinement of `tris[num_tri]`.
pub fn middle_refinement(
    num_tri: i32,
    s: &Surface,
    pts: &mut ArrayOfPoints,
    tris: &mut ArrayOfTriangles,
    edges: &mut ArrayOfEdges,
) -> Result<()> {
    let mut fin_te = edges.nb_items();
    let mut fin_tt = tris.nb_items();
    let me = tris[num_tri];
    let (n1, n2, n3) = (me.points[0], me.points[1], me.points[2]);
    let (p1, p2, p3) = (pts[n1], pts[n2], pts[n3]);
    let l12 = p1.square_distance(&p2);
    let l23 = p2.square_distance(&p3);
    let l31 = p3.square_distance(&p1);
    let my_edges = me.edges;

    if (l12 > l23) && (l12 > l31) {
        let fin_tp = pts.nb_items();
        pts[fin_tp].middle(s, &p1, &p2)?;
        let t1 = fin_tt;
        new_triangle(n2, n3, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let t2 = fin_tt;
        new_triangle(n3, n1, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let num_ta = me.get_next_triangle(num_tri, 1, edges);
        if num_ta >= 0 {
            let mut info = (-1, -1, -1, -1);
            get_info_ta(n1, n2, num_ta, tris, &mut info);
            let (num_p3b, _, edge2b, edge3b) = info;
            let t3 = fin_tt;
            new_triangle(n2, num_p3b, fin_tp, tris, s, pts)?;
            fin_tt += 1;
            let t4 = fin_tt;
            new_triangle(num_p3b, n1, fin_tp, tris, s, pts)?;
            let e1 = fin_te;
            new_edge(n1, fin_tp, t2, t4, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n2, t1, t3, edges);
            fin_te += 1;
            let e3 = fin_te;
            new_edge(fin_tp, n3, t1, t2, edges);
            fin_te += 1;
            let e4 = fin_te;
            new_edge(fin_tp, num_p3b, t3, t4, edges);
            old_edge(my_edges[1], num_tri, t1, edges);
            old_edge(my_edges[2], num_tri, t2, edges);
            old_edge(edge2b, num_ta, t3, edges);
            old_edge(edge3b, num_ta, t4, edges);
            link(tris, t1, edges, my_edges[1], e3, e2);
            link(tris, t2, edges, my_edges[2], e1, e3);
            link(tris, t3, edges, edge2b, e4, e2);
            link(tris, t4, edges, edge3b, e1, e4);
            tris[num_ta].deflection = -1.0;
            tris[num_ta].is_intersection_possible = false;
        } else {
            let e1 = fin_te;
            new_edge(n1, fin_tp, t2, -1, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n2, t1, -1, edges);
            fin_te += 1;
            let e3 = fin_te;
            new_edge(fin_tp, n3, t1, t2, edges);
            old_edge(my_edges[1], num_tri, t1, edges);
            old_edge(my_edges[2], num_tri, t2, edges);
            link(tris, t1, edges, my_edges[1], e3, e2);
            link(tris, t2, edges, my_edges[2], e1, e3);
        }
    } else if (l23 > l31) && (l23 > l12) {
        let fin_tp = pts.nb_items();
        pts[fin_tp].middle(s, &p2, &p3)?;
        let t1 = fin_tt;
        new_triangle(n1, n2, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let t2 = fin_tt;
        new_triangle(n3, n1, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let num_ta = me.get_next_triangle(num_tri, 2, edges);
        if num_ta >= 0 {
            let mut info = (-1, -1, -1, -1);
            // GetInfoTA(numP2, numP3, numTA, .., numP1b, P1bIndex, Edge3b, Edge1b)
            get_info_ta(n2, n3, num_ta, tris, &mut info);
            let (num_p1b, _, edge3b, edge1b) = info;
            let t3 = fin_tt;
            new_triangle(n2, num_p1b, fin_tp, tris, s, pts)?;
            fin_tt += 1;
            let t4 = fin_tt;
            new_triangle(num_p1b, n3, fin_tp, tris, s, pts)?;
            let e1 = fin_te;
            new_edge(n2, fin_tp, t1, t3, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n3, t2, t4, edges);
            fin_te += 1;
            let e3 = fin_te;
            new_edge(fin_tp, n1, t1, t2, edges);
            fin_te += 1;
            let e4 = fin_te;
            new_edge(fin_tp, num_p1b, t3, t4, edges);
            old_edge(my_edges[0], num_tri, t1, edges);
            old_edge(my_edges[2], num_tri, t2, edges);
            old_edge(edge1b, num_ta, t3, edges);
            old_edge(edge3b, num_ta, t4, edges);
            link(tris, t1, edges, my_edges[0], e1, e3);
            link(tris, t2, edges, my_edges[2], e3, e2);
            link(tris, t3, edges, edge1b, e4, e1);
            link(tris, t4, edges, edge3b, e2, e4);
            tris[num_ta].deflection = -1.0;
            tris[num_ta].is_intersection_possible = false;
        } else {
            let e1 = fin_te;
            new_edge(n2, fin_tp, t1, -1, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n3, t2, -1, edges);
            fin_te += 1;
            let e3 = fin_te;
            new_edge(fin_tp, n1, t1, t2, edges);
            old_edge(my_edges[0], num_tri, t1, edges);
            old_edge(my_edges[2], num_tri, t2, edges);
            link(tris, t1, edges, my_edges[0], e1, e3);
            link(tris, t2, edges, my_edges[2], e3, e2);
        }
    } else {
        let fin_tp = pts.nb_items();
        pts[fin_tp].middle(s, &p3, &p1)?;
        let t1 = fin_tt;
        new_triangle(n1, n2, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let t2 = fin_tt;
        new_triangle(n2, n3, fin_tp, tris, s, pts)?;
        fin_tt += 1;
        let num_ta = me.get_next_triangle(num_tri, 3, edges);
        if num_ta >= 0 {
            let mut info = (-1, -1, -1, -1);
            // GetInfoTA(numP3, numP1, numTA, .., numP2b, P2bIndex, Edge1b, Edge2b)
            get_info_ta(n3, n1, num_ta, tris, &mut info);
            let (num_p2b, _, edge1b, edge2b) = info;
            let t3 = fin_tt;
            new_triangle(n1, num_p2b, fin_tp, tris, s, pts)?;
            fin_tt += 1;
            let t4 = fin_tt;
            new_triangle(num_p2b, n3, fin_tp, tris, s, pts)?;
            let e1 = fin_te;
            new_edge(n2, fin_tp, t1, t2, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n3, t2, t4, edges);
            fin_te += 1;
            let e3 = fin_te;
            new_edge(fin_tp, num_p2b, t4, t3, edges);
            fin_te += 1;
            let e4 = fin_te;
            new_edge(fin_tp, n1, t1, t3, edges);
            old_edge(my_edges[0], num_tri, t1, edges);
            old_edge(my_edges[1], num_tri, t2, edges);
            old_edge(edge1b, num_ta, t3, edges);
            old_edge(edge2b, num_ta, t4, edges);
            link(tris, t1, edges, my_edges[0], e1, e4);
            link(tris, t2, edges, my_edges[1], e2, e1);
            link(tris, t3, edges, edge1b, e3, e4);
            link(tris, t4, edges, edge2b, e2, e3);
            tris[num_ta].deflection = -1.0;
            tris[num_ta].is_intersection_possible = false;
        } else {
            let e1 = fin_te;
            new_edge(n2, fin_tp, t1, t2, edges);
            fin_te += 1;
            let e2 = fin_te;
            new_edge(fin_tp, n3, t2, -1, edges);
            fin_te += 1;
            let e4 = fin_te;
            new_edge(fin_tp, n1, t1, -1, edges);
            old_edge(my_edges[0], num_tri, t1, edges);
            old_edge(my_edges[1], num_tri, t2, edges);
            link(tris, t1, edges, my_edges[0], e1, e4);
            link(tris, t2, edges, my_edges[1], e2, e1);
        }
    }
    pts.increment_nb_items();
    let me = &mut tris[num_tri];
    me.deflection = -1.0;
    me.is_intersection_possible = false;
    Ok(())
}

/// IntPolyh_Triangle::MultipleMiddleRefinement of `tris[num_tri]`: refines it, then every new triangle
/// that is inside `bx` and deflects more than `criterion`, up to 2 * (initial count) + 1000 triangles.
pub fn multiple_middle_refinement(
    criterion: f64,
    bx: &BndBox,
    num_tri: i32,
    s: &Surface,
    pts: &mut ArrayOfPoints,
    tris: &mut ArrayOfTriangles,
    edges: &mut ArrayOfEdges,
) -> Result<()> {
    let fin_tt_init = tris.nb_items();
    let max_nb_tt = 2 * fin_tt_init + 1000;
    middle_refinement(num_tri, s, pts, tris, edges)?;
    let mut i = fin_tt_init;
    while i < tris.nb_items() && i < max_nb_tt {
        let out = bx.is_out(tris[i].bounding_box(pts));
        if out {
            tris[i].is_intersection_possible = false;
        } else if tris[i].deflection > criterion {
            middle_refinement(i, s, pts, tris, edges)?;
        }
        i += 1;
    }
    Ok(())
}
