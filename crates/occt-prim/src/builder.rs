//! BRepPrim_Builder (TKPrim/BRepPrim/BRepPrim_Builder.cxx/.lxx) and the parts of BRepTools it calls
//! (BRepTools::Update for faces and shells, BRepTools::UpdateFaceUVPoints from TKBRep/BRepTools/BRepTools.cxx).
//!
//! OCCT's out-parameters (`MakeFace(TopoDS_Face& F, ...)`) become return values.

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, Curve, Line, Plane, Surface};
use occt_gp::{precision, Circ, Circ2d, Lin, Lin2d, Pln, Pnt};
use occt_topo::brep::{tool, Continuity};
use occt_topo::{Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Vertex, Wire};
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();

/// BRepPrim_Builder: the BRep_Builder calls the primitives make, with Precision::Confusion() tolerances.
#[derive(Clone, Copy, Debug, Default)]
pub struct PrimBuilder {
    pub b: Builder,
}

impl PrimBuilder {
    /// The BRep_Builder (BRepPrim_Builder::Builder).
    #[inline]
    pub fn builder(&self) -> &Builder {
        &self.b
    }
    /// MakeShell: a shell flagged Closed.
    pub fn make_shell(&self) -> Shell {
        let s = self.b.make_shell();
        s.set_closed(true);
        s
    }
    /// MakeFace(F, P): a face on a new Geom_Plane.
    pub fn make_face(&self, p: &Pln) -> Face {
        self.b.make_face(Some(Arc::new(Surface::Plane(Plane::from_pln(p)))), CONFUSION)
    }
    pub fn make_wire(&self) -> Wire {
        self.b.make_wire()
    }
    /// MakeDegeneratedEdge
    pub fn make_degenerated_edge(&self) -> Edge {
        let e = self.b.make_edge_empty();
        self.b.degenerated(&e, true).expect("new edge");
        e
    }
    /// MakeEdge(E, gp_Lin)
    pub fn make_edge_lin(&self, l: &Lin) -> Edge {
        self.b.make_edge(Some(Arc::new(Curve::Line(Line::from_lin(l)))), CONFUSION)
    }
    /// MakeEdge(E, gp_Circ)
    pub fn make_edge_circ(&self, c: &Circ) -> Edge {
        self.b.make_edge(Some(Arc::new(Curve::Circle(Circle::from_circ(c)))), CONFUSION)
    }
    /// SetPCurve(E, F, gp_Lin2d)
    pub fn set_pcurve_lin(&self, e: &Edge, f: &Face, l: &Lin2d) {
        self.b
            .update_edge_pcurve_face(e, Some(Arc::new(Curve2d::Line(Line2d::from_lin2d(l)))), f, CONFUSION)
            .expect("unlocked edge");
    }
    /// SetPCurve(E, F, L1, L2): the two pcurves of a seam (on the FORWARD edge), then the CN regularity.
    pub fn set_pcurve_seam(&self, e: &Edge, f: &Face, l1: &Lin2d, l2: &Lin2d) {
        let le = e.oriented(Orientation::Forward);
        self.b
            .update_edge_pcurves_face(
                &le,
                Some(Arc::new(Curve2d::Line(Line2d::from_lin2d(l1)))),
                Some(Arc::new(Curve2d::Line(Line2d::from_lin2d(l2)))),
                f,
                CONFUSION,
            )
            .expect("unlocked edge");
        self.b.continuity_faces(e, f, f, Continuity::CN).expect("unlocked edge");
    }
    /// SetPCurve(E, F, gp_Circ2d)
    pub fn set_pcurve_circ(&self, e: &Edge, f: &Face, c: &Circ2d) {
        self.b
            .update_edge_pcurve_face(e, Some(Arc::new(Curve2d::Circle(Circle2d::from_circ2d(c)))), f, CONFUSION)
            .expect("unlocked edge");
    }
    /// MakeVertex(V, P)
    pub fn make_vertex(&self, p: &Pnt) -> Vertex {
        self.b.make_vertex(p, CONFUSION)
    }
    /// ReverseFace
    pub fn reverse_face(&self, f: &mut Face) {
        f.reverse();
    }
    /// AddEdgeVertex(E, V, P, direct): the vertex (reversed unless `direct`) at parameter `p`.
    /// Err(Domain) on an infinite parameter (BRep_Builder::UpdateVertex throws).
    pub fn add_edge_vertex(&self, e: &Edge, v: &Vertex, p: f64, direct: bool) -> crate::Result<()> {
        let mut vv = v.clone();
        if !direct {
            vv.reverse();
        }
        self.b.add(e, &vv).expect("free edge");
        self.b.update_vertex_on_edge(&vv, p, e, CONFUSION)?;
        Ok(())
    }
    /// AddEdgeVertex(E, V, P1, P2): a closed edge: the vertex FORWARD and REVERSED, then the range.
    pub fn add_edge_vertex_closed(&self, e: &Edge, v: &Vertex, p1: f64, p2: f64) {
        let mut vv = v.clone();
        vv.set_orientation(Orientation::Forward);
        self.b.add(e, &vv).expect("free edge");
        vv.set_orientation(Orientation::Reversed);
        self.b.add(e, &vv).expect("free edge");
        self.b.range(e, p1, p2, false).expect("unlocked edge");
    }
    /// SetParameters(E, V, P1, P2)
    pub fn set_parameters(&self, e: &Edge, _v: &Vertex, p1: f64, p2: f64) {
        self.b.range(e, p1, p2, false).expect("unlocked edge");
    }
    /// AddWireEdge(W, E, direct)
    pub fn add_wire_edge(&self, w: &Wire, e: &Edge, direct: bool) {
        let mut ee = e.clone();
        if !direct {
            ee.reverse();
        }
        self.b.add(w, &ee).expect("free wire");
    }
    /// AddFaceWire
    pub fn add_face_wire(&self, f: &Face, w: &Wire) {
        self.b.add(f, w).expect("free face");
    }
    /// AddShellFace
    pub fn add_shell_face(&self, s: &Shell, f: &Face) {
        self.b.add(s, f).expect("free shell");
    }
    /// CompleteEdge: BRepTools::Update(E) does nothing.
    pub fn complete_edge(&self, _e: &Edge) {}
    /// CompleteWire: Closed from BRep_Tool::IsClosed.
    pub fn complete_wire(&self, w: &Wire) {
        w.set_closed(tool::is_closed(w));
    }
    /// CompleteFace: BRepTools::Update(F).
    pub fn complete_face(&self, f: &Face) {
        update_face(f);
    }
    /// CompleteShell: Closed from BRep_Tool::IsClosed, then BRepTools::Update(S).
    pub fn complete_shell(&self, s: &Shell) {
        s.set_closed(tool::is_closed(s));
        update_faces(s);
    }
}

/// BRepTools::Update(F): reset the UV points once (until the face is modified again), then flag it Checked.
pub fn update_face(f: &Face) {
    if !f.checked() {
        update_face_uv_points(f);
        f.tshape().expect("face").set_checked(true);
    }
}

/// BRepTools::Update(Shell / Solid / CompSolid / Compound): every face reached by an explorer.
pub fn update_faces(s: &Shape) {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        update_face(&Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
}

/// BRepTools::Update(S) dispatched on the type (vertices, edges and wires: nothing).
pub fn update(s: &Shape) {
    match s.shape_type() {
        ShapeEnum::Face => update_face(&Face::from_shape_unchecked(s.clone())),
        ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Wire | ShapeEnum::Shape => {}
        _ => update_faces(s),
    }
}

/// BRepTools::UpdateFaceUVPoints: for each edge of the face, the first GCurve on the face's surface recomputes its
/// UV points (BRep_GCurve::Update). Stops at the first Locked edge, as OCCT does.
pub fn update_face_uv_points(f: &Face) {
    let (s, l) = tool::surface(f);
    let mut ex = Explorer::find(f, ShapeEnum::Edge);
    while ex.more() {
        let e = ex.current();
        let ts = e.tshape().expect("edge");
        if ts.locked() {
            return;
        }
        let eloc = l.predivided(e.location());
        {
            let mut te = ts.edge_data_mut().expect("BRep_TEdge");
            if let Some(gc) = te.curves.iter_mut().find(|gc| gc.is_gcurve() && gc.is_curve_on_surface_sl(s.as_ref(), &eloc))
            {
                // GC->Update(): SetRange with its own range recomputes the UV points and nothing else.
                let (a, b) = gc.range();
                gc.set_range(a, b);
            }
        }
        ex.next();
    }
}
