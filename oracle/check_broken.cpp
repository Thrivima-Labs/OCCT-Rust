// Golden data for occt-check: BRepCheck_Analyzer on shapes broken on purpose (built here with BRep_Builder from
// copies of primitives, then exchanged as .brep text), next to valid shapes made the same way. Each case names the
// defect it carries. See check_common.hxx for the case format.
#include "check_common.hxx"
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <ElCLib.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeCircle.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Wire.hxx>
#include <functional>

static oracle::Out out;
static BRep_Builder B;

static void emit(const std::string &name, const std::function<TopoDS_Shape()> &make) {
  TopoDS_Shape s;
  try {
    s = make();
  } catch (Standard_Failure &e) {
    std::fprintf(stderr, "construction of %s throws %s\n", name.c_str(), e.ExceptionType());
    return;
  }
  out.case_(check::analyze_case(name, s));
}

static TopoDS_Shape copy(const TopoDS_Shape &s) { return BRepBuilderAPI_Copy(s).Shape(); }
static TopoDS_Shape box(double x = 10, double y = 20, double z = 30) { return copy(BRepPrimAPI_MakeBox(x, y, z).Shape()); }
static TopoDS_Shape cyl(double r = 5, double h = 10) { return copy(BRepPrimAPI_MakeCylinder(r, h).Shape()); }
static TopoDS_Shape sphere(double r = 7) { return copy(BRepPrimAPI_MakeSphere(r).Shape()); }
static TopoDS_Shape cone() { return copy(BRepPrimAPI_MakeCone(6, 2, 9).Shape()); }
static TopoDS_Shape torus() { return copy(BRepPrimAPI_MakeTorus(10, 3).Shape()); }

static TopoDS_Shape sub(const TopoDS_Shape &s, TopAbs_ShapeEnum t, int i) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, t, m);
  return m(i);
}
static TopoDS_Shape shell_of(const TopoDS_Shape &solid) { return sub(solid, TopAbs_SHELL, 1); }

// A planar face on a polygon (BRepBuilderAPI_MakeFace of the polygon wire).
static TopoDS_Face poly_face(std::initializer_list<gp_Pnt> pts, bool close = true) {
  BRepBuilderAPI_MakePolygon p;
  for (const gp_Pnt &q : pts) p.Add(q);
  if (close) p.Close();
  return BRepBuilderAPI_MakeFace(p.Wire(), true).Face();
}
static TopoDS_Wire poly_wire(std::initializer_list<gp_Pnt> pts) {
  BRepBuilderAPI_MakePolygon p;
  for (const gp_Pnt &q : pts) p.Add(q);
  p.Close();
  return p.Wire();
}

// A face on the surface of `f` (same location) with the given wires.
static TopoDS_Face face_with(const TopoDS_Face &f, std::initializer_list<TopoDS_Shape> wires) {
  TopLoc_Location L;
  occ::handle<Geom_Surface> S = BRep_Tool::Surface(f, L);
  TopoDS_Face nf;
  B.MakeFace(nf, S, L, BRep_Tool::Tolerance(f));
  for (const TopoDS_Shape &w : wires) B.Add(nf, w);
  return nf;
}

// Edges of the face of `s` with index fi, in the order of its outer wire.
static TopoDS_Edge face_edge(const TopoDS_Shape &s, int fi, int ei) {
  TopoDS_Face f = TopoDS::Face(sub(s, TopAbs_FACE, fi));
  return TopoDS::Edge(sub(f, TopAbs_EDGE, ei));
}

int main() {
  out.begin("check_broken");

  // ---------------------------------------------------------------- valid references
  emit("valid box", [] { return box(); });
  emit("valid cylinder", [] { return cyl(); });
  emit("valid sphere", [] { return sphere(); });
  emit("valid cone", [] { return cone(); });
  emit("valid torus", [] { return torus(); });
  emit("valid box moved", [] {
    gp_Trsf t;
    t.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 0)), 0.7);
    t.SetTranslationPart(gp_Vec(5, -3, 2));
    return box().Moved(TopLoc_Location(t));
  });
  emit("valid compound of two placements of one cylinder", [] {
    TopoDS_Shape c = cyl();
    gp_Trsf t;
    t.SetTranslation(gp_Vec(20, 0, 0));
    TopoDS_Compound cp;
    B.MakeCompound(cp);
    B.Add(cp, c);
    B.Add(cp, c.Moved(TopLoc_Location(t)));
    return TopoDS_Shape(cp);
  });
  emit("valid compound of a box and its reversed copy", [] {
    TopoDS_Shape b = box();
    TopoDS_Compound cp;
    B.MakeCompound(cp);
    B.Add(cp, b);
    B.Add(cp, b.Reversed());
    return TopoDS_Shape(cp);
  });
  emit("valid planar polygon face", [] { return poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(5, 3, 0), gp_Pnt(1, 4, 0)}); });
  emit("valid face with a hole", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0), gp_Pnt(10, 10, 0), gp_Pnt(0, 10, 0)});
    TopoDS_Wire outer = BRepTools::OuterWire(f);
    TopoDS_Wire hole = poly_wire({gp_Pnt(2, 2, 0), gp_Pnt(2, 5, 0), gp_Pnt(5, 5, 0), gp_Pnt(5, 2, 0)});
    return TopoDS_Shape(face_with(f, {outer, hole}));
  });
  emit("valid b-spline surface face", [] {
    TColgp_Array2OfPnt p(1, 4, 1, 4);
    for (int i = 1; i <= 4; ++i)
      for (int j = 1; j <= 4; ++j) p(i, j) = gp_Pnt(i * 3.0, j * 3.0, std::sin(i * 0.9) * std::cos(j * 0.7) * 2);
    occ::handle<Geom_BSplineSurface> s = GeomAPI_PointsToBSplineSurface(p).Surface();
    return TopoDS_Shape(BRepBuilderAPI_MakeFace(s, 1e-7).Face());
  });
  emit("valid planar face bounded by a b-spline", [] {
    TColgp_Array1OfPnt p(1, 5);
    p(1) = gp_Pnt(0, 0, 0);
    p(2) = gp_Pnt(3, 2, 0);
    p(3) = gp_Pnt(6, -1, 0);
    p(4) = gp_Pnt(9, 1, 0);
    p(5) = gp_Pnt(12, 0, 0);
    occ::handle<Geom_BSplineCurve> c = GeomAPI_PointsToBSpline(p).Curve();
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(c).Edge();
    TopoDS_Vertex v1, v2;
    TopExp::Vertices(e1, v1, v2);
    TopoDS_Vertex v3 = BRepBuilderAPI_MakeVertex(gp_Pnt(12, 8, 0)).Vertex();
    TopoDS_Vertex v4 = BRepBuilderAPI_MakeVertex(gp_Pnt(0, 8, 0)).Vertex();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(v2, v3).Edge();
    TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(v3, v4).Edge();
    TopoDS_Edge e4 = BRepBuilderAPI_MakeEdge(v4, v1).Edge();
    TopoDS_Wire w = BRepBuilderAPI_MakeWire(e1, e2, e3, e4).Wire();
    return TopoDS_Shape(BRepBuilderAPI_MakeFace(w, true).Face());
  });

  // ---------------------------------------------------------------- vertices
  for (double d : {1e-8, 1e-6, 1e-4, 0.01, 1.0}) {
    emit("box with a vertex moved by " + std::to_string(d), [d] {
      TopoDS_Shape b = box();
      TopoDS_Vertex v = TopoDS::Vertex(sub(b, TopAbs_VERTEX, 3));
      gp_Pnt p = BRep_Tool::Pnt(v);
      B.UpdateVertex(v, gp_Pnt(p.X() + d, p.Y() - d / 2, p.Z()), BRep_Tool::Tolerance(v));
      return b;
    });
  }
  emit("box with a vertex moved inside a raised tolerance", [] {
    TopoDS_Shape b = box();
    TopoDS_Vertex v = TopoDS::Vertex(sub(b, TopAbs_VERTEX, 5));
    gp_Pnt p = BRep_Tool::Pnt(v);
    B.UpdateVertex(v, gp_Pnt(p.X() + 0.01, p.Y(), p.Z()), 0.02);
    return b;
  });
  emit("cylinder with a vertex off its circle", [] {
    TopoDS_Shape c = cyl();
    TopoDS_Vertex v = TopoDS::Vertex(sub(c, TopAbs_VERTEX, 1));
    gp_Pnt p = BRep_Tool::Pnt(v);
    B.UpdateVertex(v, gp_Pnt(p.X() + 0.001, p.Y(), p.Z()), BRep_Tool::Tolerance(v));
    return c;
  });

  // ---------------------------------------------------------------- edges: flags and ranges
  emit("box with SameParameter off on an edge", [] {
    TopoDS_Shape b = box();
    B.SameParameter(TopoDS::Edge(sub(b, TopAbs_EDGE, 2)), false);
    return b;
  });
  emit("box with SameRange off on an edge", [] {
    TopoDS_Shape b = box();
    B.SameRange(TopoDS::Edge(sub(b, TopAbs_EDGE, 4)), false);
    return b;
  });
  emit("box with the Degenerated flag on a real edge", [] {
    TopoDS_Shape b = box();
    B.Degenerated(TopoDS::Edge(sub(b, TopAbs_EDGE, 1)), true);
    return b;
  });
  emit("box with a reversed 3D range", [] {
    TopoDS_Shape b = box();
    TopoDS_Edge e = TopoDS::Edge(sub(b, TopAbs_EDGE, 3));
    double f, l;
    BRep_Tool::Range(e, f, l);
    B.Range(e, l, f, true);
    return b;
  });
  emit("cylinder with a circle range over the period", [] {
    TopoDS_Shape c = cyl();
    for (int i = 1;; ++i) {
      TopoDS_Edge e = TopoDS::Edge(sub(c, TopAbs_EDGE, i));
      if (BRep_Tool::Degenerated(e)) continue;
      double f, l;
      occ::handle<Geom_Curve> cu = BRep_Tool::Curve(e, f, l);
      if (cu->IsPeriodic()) {
        B.Range(e, 0, 7, true);
        break;
      }
    }
    return c;
  });
  for (double d : {1e-6, 1e-3, 0.5}) {
    emit("box with a pcurve range shifted by " + std::to_string(d), [d] {
      TopoDS_Shape b = box();
      TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 2));
      TopoDS_Edge e = TopoDS::Edge(sub(f, TopAbs_EDGE, 2));
      double first, last;
      BRep_Tool::CurveOnSurface(e, f, first, last);
      B.Range(e, f, first + d, last + d);
      return b;
    });
  }
  emit("cylinder with a pcurve range shifted on its side", [] {
    TopoDS_Shape c = cyl();
    TopoDS_Face f = TopoDS::Face(sub(c, TopAbs_FACE, 1));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, f)) continue;
      double first, last;
      BRep_Tool::CurveOnSurface(e, f, first, last);
      B.Range(e, f, first + 0.01, last + 0.01);
      break;
    }
    return c;
  });

  // ---------------------------------------------------------------- edges: pcurves
  for (double d : {1e-9, 1e-5, 0.01, 1.0}) {
    emit("box with a pcurve moved by " + std::to_string(d), [d] {
      TopoDS_Shape b = box();
      TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 3));
      TopoDS_Edge e = TopoDS::Edge(sub(f, TopAbs_EDGE, 1));
      double first, last;
      occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(e, f, first, last);
      occ::handle<Geom2d_Curve> moved = occ::down_cast<Geom2d_Curve>(pc->Translated(gp_Vec2d(d, d / 3)));
      B.UpdateEdge(e, moved, f, BRep_Tool::Tolerance(e));
      return b;
    });
  }
  emit("box with a pcurve of another speed (SameParameter set but false)", [] {
    TopoDS_Shape b = box();
    TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 1));
    TopoDS_Edge e = TopoDS::Edge(sub(f, TopAbs_EDGE, 2));
    double first, last;
    occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(e, f, first, last);
    occ::handle<Geom2d_Line> l = occ::down_cast<Geom2d_Line>(pc);
    gp_Lin2d lin = l->Lin2d();
    gp_Pnt2d p0 = ElCLib::Value(first, lin);
    gp_Pnt2d p1 = ElCLib::Value(last, lin);
    // A degree-2 b-spline through the same ends, with its interior parameterised unevenly.
    NCollection_Array1<gp_Pnt2d> poles(1, 3);
    poles(1) = p0;
    poles(2) = gp_Pnt2d(p0.X() + 0.8 * (p1.X() - p0.X()), p0.Y() + 0.8 * (p1.Y() - p0.Y()));
    poles(3) = p1;
    NCollection_Array1<double> knots(1, 2);
    knots(1) = first;
    knots(2) = last;
    NCollection_Array1<int> mults(1, 2);
    mults(1) = 3;
    mults(2) = 3;
    occ::handle<Geom2d_BSplineCurve> bs = new Geom2d_BSplineCurve(poles, knots, mults, 2);
    B.UpdateEdge(e, bs, f, BRep_Tool::Tolerance(e));
    return b;
  });
  emit("box with a pcurve removed on a plane", [] {
    TopoDS_Shape b = box();
    TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 4));
    TopoDS_Edge e = TopoDS::Edge(sub(f, TopAbs_EDGE, 3));
    B.UpdateEdge(e, occ::handle<Geom2d_Curve>(), f, BRep_Tool::Tolerance(e));
    return b;
  });
  emit("box with all pcurves removed on a plane", [] {
    TopoDS_Shape b = box();
    TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 5));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      B.UpdateEdge(e, occ::handle<Geom2d_Curve>(), f, BRep_Tool::Tolerance(e));
    }
    return b;
  });
  emit("cylinder with a pcurve removed on its side", [] {
    TopoDS_Shape c = cyl();
    TopoDS_Face f = TopoDS::Face(sub(c, TopAbs_FACE, 1));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, f)) continue;
      B.UpdateEdge(e, occ::handle<Geom2d_Curve>(), f, BRep_Tool::Tolerance(e));
      break;
    }
    return c;
  });
  emit("sphere with the pcurve of a pole removed", [] {
    TopoDS_Shape s = sphere();
    TopoDS_Face f = TopoDS::Face(sub(s, TopAbs_FACE, 1));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      if (!BRep_Tool::Degenerated(e)) continue;
      B.UpdateEdge(e, occ::handle<Geom2d_Curve>(), f, BRep_Tool::Tolerance(e));
      break;
    }
    return s;
  });
  emit("cylinder with its seam pcurves swapped", [] {
    TopoDS_Shape c = cyl();
    TopoDS_Face f = TopoDS::Face(sub(c, TopAbs_FACE, 1));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      if (!BRep_Tool::IsClosed(e, f)) continue;
      double first, last;
      occ::handle<Geom2d_Curve> c1 = BRep_Tool::CurveOnSurface(e, f, first, last);
      occ::handle<Geom2d_Curve> c2 = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Reversed()), f, first, last);
      B.UpdateEdge(e, c2, c1, f, BRep_Tool::Tolerance(e));
      break;
    }
    return c;
  });
  // Not a case: an edge without its 3D curve on a plane. BRepCheck_Edge::InContext then projects its reference
  // pcurve with a null down_cast to GeomAdaptor_Curve and crashes (undefined behaviour; the port refuses the shape).
  emit("box with a tiny edge tolerance and a nearly-right pcurve", [] {
    TopoDS_Shape b = box();
    TopoDS_Face f = TopoDS::Face(sub(b, TopAbs_FACE, 6));
    TopoDS_Edge e = TopoDS::Edge(sub(f, TopAbs_EDGE, 1));
    double first, last;
    occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(e, f, first, last);
    B.UpdateEdge(e, occ::down_cast<Geom2d_Curve>(pc->Translated(gp_Vec2d(2e-7, 0))), f, 1e-7);
    return b;
  });

  // ---------------------------------------------------------------- wires
  emit("square face with one edge reversed in its wire", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(0, 4, 0)});
    TopoDS_Wire w0 = BRepTools::OuterWire(f);
    TopoDS_Wire w;
    B.MakeWire(w);
    int i = 0;
    for (TopoDS_Iterator it(w0); it.More(); it.Next(), ++i) B.Add(w, i == 1 ? it.Value().Reversed() : it.Value());
    return TopoDS_Shape(face_with(f, {w}));
  });
  emit("bow-tie face (self-intersecting wire)", [] {
    return poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(4, 0, 0), gp_Pnt(0, 4, 0)});
  });
  emit("face with a wire that misses an edge", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(0, 4, 0)});
    TopoDS_Wire w0 = BRepTools::OuterWire(f);
    TopoDS_Wire w;
    B.MakeWire(w);
    int i = 0;
    for (TopoDS_Iterator it(w0); it.More(); it.Next(), ++i)
      if (i != 2) B.Add(w, it.Value());
    return TopoDS_Shape(face_with(f, {w}));
  });
  emit("face with a disconnected wire", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(0, 4, 0)});
    TopoDS_Wire w0 = BRepTools::OuterWire(f);
    TopoDS_Wire w;
    B.MakeWire(w);
    int i = 0;
    for (TopoDS_Iterator it(w0); it.More(); it.Next(), ++i)
      if (i == 0 || i == 2) B.Add(w, it.Value());
    return TopoDS_Shape(face_with(f, {w}));
  });
  emit("face with an edge twice in its wire", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(0, 4, 0)});
    TopoDS_Wire w0 = BRepTools::OuterWire(f);
    TopoDS_Wire w;
    B.MakeWire(w);
    TopoDS_Iterator it(w0);
    TopoDS_Shape first = it.Value();
    for (; it.More(); it.Next()) B.Add(w, it.Value());
    B.Add(w, first);
    return TopoDS_Shape(face_with(f, {w}));
  });
  emit("empty wire in a face", [] {
    TopoDS_Face f = poly_face({gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(0, 4, 0)});
    TopoDS_Wire w;
    B.MakeWire(w);
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), w}));
  });
  emit("lone empty wire", [] {
    TopoDS_Wire w;
    B.MakeWire(w);
    return TopoDS_Shape(w);
  });
  emit("lone open wire", [] {
    BRepBuilderAPI_MakePolygon p(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 1));
    return TopoDS_Shape(p.Wire());
  });

  // ---------------------------------------------------------------- faces: wires against each other
  auto square = [] { return poly_face({gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0), gp_Pnt(10, 10, 0), gp_Pnt(0, 10, 0)}); };
  emit("face with a hole crossing its outer wire", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire hole = poly_wire({gp_Pnt(8, 2, 0), gp_Pnt(8, 5, 0), gp_Pnt(12, 5, 0), gp_Pnt(12, 2, 0)});
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), hole}));
  });
  emit("face with a hole outside it", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire hole = poly_wire({gp_Pnt(12, 2, 0), gp_Pnt(12, 5, 0), gp_Pnt(15, 5, 0), gp_Pnt(15, 2, 0)});
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), hole}));
  });
  emit("face with a hole oriented like its outer wire", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire hole = poly_wire({gp_Pnt(2, 2, 0), gp_Pnt(5, 2, 0), gp_Pnt(5, 5, 0), gp_Pnt(2, 5, 0)});
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), hole}));
  });
  emit("face with two holes, one inside the other", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire h1 = poly_wire({gp_Pnt(1, 1, 0), gp_Pnt(1, 8, 0), gp_Pnt(8, 8, 0), gp_Pnt(8, 1, 0)});
    TopoDS_Wire h2 = poly_wire({gp_Pnt(3, 3, 0), gp_Pnt(3, 5, 0), gp_Pnt(5, 5, 0), gp_Pnt(5, 3, 0)});
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), h1, h2}));
  });
  emit("face with two outer wires side by side", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire w2 = poly_wire({gp_Pnt(20, 0, 0), gp_Pnt(30, 0, 0), gp_Pnt(30, 10, 0), gp_Pnt(20, 10, 0)});
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), w2}));
  });
  emit("face with the same wire twice", [square] {
    TopoDS_Face f = square();
    return TopoDS_Shape(face_with(f, {BRepTools::OuterWire(f), BRepTools::OuterWire(f)}));
  });
  emit("face with a hole touching the outer wire at a vertex", [square] {
    TopoDS_Face f = square();
    TopoDS_Wire outer = BRepTools::OuterWire(f);
    TopoDS_Vertex v0 = TopoDS::Vertex(sub(outer, TopAbs_VERTEX, 1));
    gp_Pnt p0 = BRep_Tool::Pnt(v0);
    // A triangle hole sharing the outer wire's first vertex.
    TopoDS_Vertex a = BRepBuilderAPI_MakeVertex(gp_Pnt(p0.X() + 3, p0.Y() + 1, 0)).Vertex();
    TopoDS_Vertex b = BRepBuilderAPI_MakeVertex(gp_Pnt(p0.X() + 1, p0.Y() + 3, 0)).Vertex();
    TopoDS_Wire h = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(v0, b).Edge(), BRepBuilderAPI_MakeEdge(b, a).Edge(),
                                            BRepBuilderAPI_MakeEdge(a, v0).Edge())
                        .Wire();
    return TopoDS_Shape(face_with(f, {outer, h}));
  });
  emit("face without surface", [] {
    TopoDS_Face f;
    B.MakeFace(f);
    return TopoDS_Shape(f);
  });
  emit("reversed face of a box", [] { return sub(box(), TopAbs_FACE, 2).Reversed(); });
  emit("cylinder side face alone", [] { return sub(cyl(), TopAbs_FACE, 1); });

  // ---------------------------------------------------------------- shells
  emit("solid whose shell misses a face", [] {
    TopoDS_Shape b = box();
    TopoDS_Shell sh;
    B.MakeShell(sh);
    int i = 0;
    for (TopoDS_Iterator it(shell_of(b)); it.More(); it.Next(), ++i)
      if (i != 3) B.Add(sh, it.Value());
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, sh);
    return TopoDS_Shape(so);
  });
  emit("solid with one face reversed in its shell", [] {
    TopoDS_Shape b = box();
    TopoDS_Shell sh;
    B.MakeShell(sh);
    int i = 0;
    for (TopoDS_Iterator it(shell_of(b)); it.More(); it.Next(), ++i) B.Add(sh, i == 2 ? it.Value().Reversed() : it.Value());
    sh.Closed(true);
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, sh);
    return TopoDS_Shape(so);
  });
  emit("solid with a face twice in its shell", [] {
    TopoDS_Shape b = box();
    TopoDS_Shell sh;
    B.MakeShell(sh);
    TopoDS_Iterator it(shell_of(b));
    TopoDS_Shape f0 = it.Value();
    for (; it.More(); it.Next()) B.Add(sh, it.Value());
    B.Add(sh, f0);
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, sh);
    return TopoDS_Shape(so);
  });
  emit("shell of two faces that do not touch", [] {
    TopoDS_Shell sh;
    B.MakeShell(sh);
    B.Add(sh, poly_face({gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 0)}));
    B.Add(sh, poly_face({gp_Pnt(0, 0, 5), gp_Pnt(1, 0, 5), gp_Pnt(1, 1, 5)}));
    return TopoDS_Shape(sh);
  });
  emit("empty shell", [] {
    TopoDS_Shell sh;
    B.MakeShell(sh);
    return TopoDS_Shape(sh);
  });
  emit("solid of a box shell with a fin on an edge", [] {
    TopoDS_Shape b = box();
    TopoDS_Shell sh0 = TopoDS::Shell(shell_of(b));
    TopoDS_Edge e;
    for (TopExp_Explorer ex(sh0, TopAbs_EDGE); ex.More(); ex.Next()) {
      e = TopoDS::Edge(ex.Current());
      break;
    }
    TopoDS_Vertex v1, v2;
    TopExp::Vertices(e, v1, v2);
    gp_Pnt p1 = BRep_Tool::Pnt(v1), p2 = BRep_Tool::Pnt(v2);
    gp_Vec off(-3, -3, 0);
    if (std::abs(p1.Z() - p2.Z()) < 1e-9) off = gp_Vec(0, -3, -3);
    TopoDS_Vertex v3 = BRepBuilderAPI_MakeVertex(p2.Translated(off)).Vertex();
    TopoDS_Vertex v4 = BRepBuilderAPI_MakeVertex(p1.Translated(off)).Vertex();
    TopoDS_Wire w = BRepBuilderAPI_MakeWire(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), BRepBuilderAPI_MakeEdge(v2, v3).Edge(),
                                            BRepBuilderAPI_MakeEdge(v3, v4).Edge(), BRepBuilderAPI_MakeEdge(v4, v1).Edge())
                        .Wire();
    TopoDS_Face fin = BRepBuilderAPI_MakeFace(w, true).Face();
    TopoDS_Shell sh;
    B.MakeShell(sh);
    for (TopoDS_Iterator it(sh0); it.More(); it.Next()) B.Add(sh, it.Value());
    B.Add(sh, fin);
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, sh);
    return TopoDS_Shape(so);
  });

  // ---------------------------------------------------------------- solids
  emit("solid of two disjoint box shells", [] {
    TopoDS_Shape b1 = box(), b2 = box(3, 3, 3);
    gp_Trsf t;
    t.SetTranslation(gp_Vec(50, 0, 0));
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(b1));
    B.Add(so, shell_of(b2).Moved(TopLoc_Location(t)));
    return TopoDS_Shape(so);
  });
  emit("solid with a cavity", [] {
    TopoDS_Shape b1 = box(), b2 = box(3, 3, 3);
    gp_Trsf t;
    t.SetTranslation(gp_Vec(2, 2, 2));
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(b1));
    B.Add(so, shell_of(b2).Moved(TopLoc_Location(t)).Reversed());
    return TopoDS_Shape(so);
  });
  emit("solid with a reversed shell outside", [] {
    TopoDS_Shape b1 = box(), b2 = box(3, 3, 3);
    gp_Trsf t;
    t.SetTranslation(gp_Vec(50, 2, 2));
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(b1));
    B.Add(so, shell_of(b2).Moved(TopLoc_Location(t)).Reversed());
    return TopoDS_Shape(so);
  });
  emit("solid with a face directly in it", [] {
    TopoDS_Shape b = box();
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(b));
    B.Add(so, poly_face({gp_Pnt(1, 1, 1), gp_Pnt(2, 1, 1), gp_Pnt(2, 2, 1)}));
    return TopoDS_Shape(so);
  });
  emit("solid with an internal face directly in it", [] {
    TopoDS_Shape b = box();
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(b));
    B.Add(so, poly_face({gp_Pnt(1, 1, 1), gp_Pnt(2, 1, 1), gp_Pnt(2, 2, 1)}).Oriented(TopAbs_INTERNAL));
    return TopoDS_Shape(so);
  });
  emit("solid of an internal shell only", [] {
    TopoDS_Shell sh;
    B.MakeShell(sh);
    B.Add(sh, poly_face({gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 0)}).Oriented(TopAbs_INTERNAL));
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, sh);
    return TopoDS_Shape(so);
  });
  emit("solid of a sphere and a box shell that overlap", [] {
    TopoDS_Solid so;
    B.MakeSolid(so);
    B.Add(so, shell_of(box()));
    B.Add(so, shell_of(sphere(4)));
    return TopoDS_Shape(so);
  });
  emit("empty solid", [] {
    TopoDS_Solid so;
    B.MakeSolid(so);
    return TopoDS_Shape(so);
  });

  // ---------------------------------------------------------------- loose edges and vertices
  emit("lone vertex", [] { return TopoDS_Shape(BRepBuilderAPI_MakeVertex(gp_Pnt(1, 2, 3)).Vertex()); });
  emit("lone edge", [] { return TopoDS_Shape(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 2, 3)).Edge()); });
  emit("lone circle edge", [] {
    return TopoDS_Shape(BRepBuilderAPI_MakeEdge(GC_MakeCircle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 3).Value()).Edge());
  });
  emit("edge with a vertex off its end", [] {
    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 2, 3)).Edge();
    TopoDS_Vertex v1, v2;
    TopExp::Vertices(e, v1, v2);
    B.UpdateVertex(v2, gp_Pnt(1, 2, 3.5), 1e-7);
    return TopoDS_Shape(e);
  });
  emit("empty compound", [] {
    TopoDS_Compound c;
    B.MakeCompound(c);
    return TopoDS_Shape(c);
  });

  out.end();
}
