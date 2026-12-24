// Golden data for occt-check: BRepCheck_Analyzer on shapes made by OCCT's modelling algorithms (booleans, fillets,
// chamfers, prisms and revolutions of sketches, offsets), each read back from its .brep text. See check_common.hxx.
#include "check_common.hxx"
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Plane.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopExp.hxx>
#include <functional>

static oracle::Out out;

static void emit(const std::string &name, const std::function<TopoDS_Shape()> &make) {
  TopoDS_Shape s;
  try {
    s = make();
  } catch (Standard_Failure &e) {
    std::fprintf(stderr, "construction of %s throws %s\n", name.c_str(), e.ExceptionType());
    return;
  }
  if (s.IsNull()) {
    std::fprintf(stderr, "construction of %s failed\n", name.c_str());
    return;
  }
  out.case_(check::analyze_case(name, s));
}

static TopoDS_Shape moved(const TopoDS_Shape &s, double x, double y, double z) {
  gp_Trsf t;
  t.SetTranslation(gp_Vec(x, y, z));
  return BRepBuilderAPI_Transform(s, t, true).Shape();
}
static TopoDS_Shape box(double x, double y, double z) { return BRepPrimAPI_MakeBox(x, y, z).Shape(); }
static TopoDS_Shape cyl(double r, double h) { return BRepPrimAPI_MakeCylinder(r, h).Shape(); }

static TopoDS_Shape fillet_all(const TopoDS_Shape &s, double r) {
  BRepFilletAPI_MakeFillet f(s);
  for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) f.Add(r, TopoDS::Edge(ex.Current()));
  f.Build();
  return f.IsDone() ? f.Shape() : TopoDS_Shape();
}
static TopoDS_Shape fillet_some(const TopoDS_Shape &s, double r, int every) {
  BRepFilletAPI_MakeFillet f(s);
  int i = 0;
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_EDGE, m);
  for (int k = 1; k <= m.Extent(); ++k)
    if (k % every == 0) f.Add(r, TopoDS::Edge(m(k))), ++i;
  f.Build();
  return f.IsDone() ? f.Shape() : TopoDS_Shape();
}
static TopoDS_Shape chamfer_all(const TopoDS_Shape &s, double d) {
  BRepFilletAPI_MakeChamfer c(s);
  for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) c.Add(d, TopoDS::Edge(ex.Current()));
  c.Build();
  return c.IsDone() ? c.Shape() : TopoDS_Shape();
}

int main() {
  out.begin("check_occt");
  // Booleans of primitives.
  for (int i = 0; i < 6; ++i) {
    double r = 2 + i * 0.7, off = 1 + i * 0.9;
    emit("box minus cylinder " + std::to_string(i), [=] {
      return BRepAlgoAPI_Cut(box(10, 10, 10), moved(cyl(r, 20), off + 3, 5, -5)).Shape();
    });
    emit("box fuse cylinder " + std::to_string(i), [=] {
      return BRepAlgoAPI_Fuse(box(10, 10, 10), moved(cyl(r, 20), off + 3, 5, -5)).Shape();
    });
    emit("box common sphere " + std::to_string(i), [=] {
      return BRepAlgoAPI_Common(box(10, 10, 10), moved(BRepPrimAPI_MakeSphere(4 + i).Shape(), 5, 5, off)).Shape();
    });
    emit("box minus sphere " + std::to_string(i), [=] {
      return BRepAlgoAPI_Cut(box(10, 10, 10), moved(BRepPrimAPI_MakeSphere(3 + i * 0.5).Shape(), 10, off + 2, 5)).Shape();
    });
    emit("box minus box " + std::to_string(i), [=] {
      return BRepAlgoAPI_Cut(box(10, 10, 10), moved(box(4, 4 + i, 20), 2 + i * 0.5, 3, -5)).Shape();
    });
    emit("cylinder minus cone " + std::to_string(i), [=] {
      return BRepAlgoAPI_Cut(cyl(6, 10), moved(BRepPrimAPI_MakeCone(1 + i * 0.4, 3, 6).Shape(), 0, 0, 6)).Shape();
    });
    emit("torus fuse box " + std::to_string(i), [=] {
      return BRepAlgoAPI_Fuse(BRepPrimAPI_MakeTorus(8, 2).Shape(), moved(box(4, 4, 6), 6 + i * 0.3, -2, -3)).Shape();
    });
  }
  emit("plate with a grid of holes", [] {
    TopoDS_Shape s = box(40, 30, 4);
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 3; ++j) s = BRepAlgoAPI_Cut(s, moved(cyl(2, 10), 6 + i * 9, 6 + j * 9, -3)).Shape();
    return s;
  });
  emit("section of a box and a sphere", [] {
    return BRepAlgoAPI_Section(box(10, 10, 10), moved(BRepPrimAPI_MakeSphere(6).Shape(), 5, 5, 5)).Shape();
  });
  // Fillets and chamfers.
  for (int i = 0; i < 4; ++i) {
    double r = 0.5 + i * 0.6;
    emit("filleted box " + std::to_string(i), [=] { return fillet_all(box(10, 12, 8), r); });
    emit("box with some edges filleted " + std::to_string(i), [=] { return fillet_some(box(10, 12, 8), r, 2 + i % 2); });
    emit("chamfered box " + std::to_string(i), [=] { return chamfer_all(box(10, 12, 8), r); });
    emit("filleted cylinder " + std::to_string(i), [=] { return fillet_all(cyl(5, 10), r); });
    emit("filleted box minus cylinder " + std::to_string(i), [=] {
      return fillet_some(BRepAlgoAPI_Cut(box(10, 10, 10), moved(cyl(3, 20), 5, 5, -5)).Shape(), r * 0.5, 3);
    });
  }
  // Prism and revolution of a profile with an arc.
  emit("prism of a profile with an arc", [] {
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(10, 0, 0), gp_Pnt(13, 4, 0), gp_Pnt(10, 8, 0)).Value()).Edge();
    TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(10, 8, 0), gp_Pnt(0, 8, 0)).Edge();
    TopoDS_Edge e4 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 8, 0), gp_Pnt(0, 0, 0)).Edge();
    TopoDS_Face f = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e1, e2, e3, e4).Wire()).Face();
    return BRepPrimAPI_MakePrism(f, gp_Vec(0, 0, 5)).Shape();
  });
  emit("revolution of a profile", [] {
    BRepBuilderAPI_MakePolygon p;
    p.Add(gp_Pnt(2, 0, 0));
    p.Add(gp_Pnt(6, 0, 0));
    p.Add(gp_Pnt(6, 0, 2));
    p.Add(gp_Pnt(4, 0, 5));
    p.Add(gp_Pnt(2, 0, 5));
    p.Close();
    TopoDS_Face f = BRepBuilderAPI_MakeFace(p.Wire()).Face();
    return BRepPrimAPI_MakeRevol(f, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 4.0).Shape();
  });
  emit("hollowed box", [] {
    TopoDS_Shape b = box(10, 10, 10);
    TopTools_ListOfShape rm;
    rm.Append(TopExp_Explorer(b, TopAbs_FACE).Current());
    BRepOffsetAPI_MakeThickSolid t;
    t.MakeThickSolidByJoin(b, rm, -1, 1e-3);
    return t.Shape();
  });
  emit("hollowed cylinder", [] {
    TopoDS_Shape b = cyl(5, 10);
    TopTools_ListOfShape rm;
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(b, TopAbs_FACE, m);
    rm.Append(m(2));
    BRepOffsetAPI_MakeThickSolid t;
    t.MakeThickSolidByJoin(b, rm, -0.8, 1e-3);
    return t.Shape();
  });
  // Sections that are B-splines, not conics (a ball and a cylinder leaning off its center, a cylinder leaning
  // through a step): their pcurves go through the wire's self-intersection test (Geom2dInt_GInter on one curve).
  for (int i = 0; i < 4; ++i) {
    double lean = 10.0 + 15.0 * i;
    emit("box minus ball minus a leaning cylinder " + std::to_string(i), [=] {
      double a = lean * M_PI / 180.0;
      TopoDS_Shape b = moved(box(40, 40, 40), -20, -20, -20);
      TopoDS_Shape hollow = BRepAlgoAPI_Cut(b, BRepPrimAPI_MakeSphere(13).Shape()).Shape();
      gp_Ax2 ax(gp_Pnt(0, 0, 0), gp_Dir(std::sin(a), 0, std::cos(a)));
      return BRepAlgoAPI_Cut(hollow, BRepPrimAPI_MakeCylinder(ax, 5, 32).Shape()).Shape();
    });
  }
  emit("stepped block drilled aslant across its step", [] {
    BRepBuilderAPI_MakePolygon p;
    for (auto q : {gp_Pnt(0, 0, 0), gp_Pnt(40, 0, 0), gp_Pnt(40, 0, 10), gp_Pnt(20, 0, 10), gp_Pnt(20, 0, 20), gp_Pnt(0, 0, 20)})
      p.Add(q);
    p.Close();
    TopoDS_Shape blk = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(), gp_Vec(0, 30, 0)).Shape();
    double a = M_PI / 6;
    gp_Pnt start(20 - 24.0 * std::sin(a), 15, 14 - 24.0 * std::cos(a));
    gp_Ax2 ax(start, gp_Dir(std::sin(a), 0, std::cos(a)));
    return BRepAlgoAPI_Cut(blk, BRepPrimAPI_MakeCylinder(ax, 5, 40).Shape()).Shape();
  });
  // Planar faces bounded by a Bezier and a line: one whose Bezier loops over itself (SelfIntersectingWire), and
  // one whose Bezier turns back without crossing itself.
  auto bezier_face = [](std::initializer_list<gp_Pnt> pts) {
    TColgp_Array1OfPnt a(1, (int)pts.size());
    int i = 1;
    for (const gp_Pnt &q : pts) a(i++) = q;
    occ::handle<Geom_BezierCurve> c = new Geom_BezierCurve(a);
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(c).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(c->EndPoint(), c->StartPoint()).Edge();
    TopoDS_Wire w = BRepBuilderAPI_MakeWire(e1, e2).Wire();
    return TopoDS_Shape(BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), w).Face());
  };
  emit("plane face bounded by a looped Bezier", [=] {
    return bezier_face({gp_Pnt(0, 0, 0), gp_Pnt(8, 6, 0), gp_Pnt(-4, 6, 0), gp_Pnt(4, 0, 0)});
  });
  emit("plane face bounded by a Bezier that turns back", [=] {
    return bezier_face({gp_Pnt(0, 0, 0), gp_Pnt(6, 4, 0), gp_Pnt(6, 8, 0), gp_Pnt(-3, 8, 0), gp_Pnt(-3, 3, 0)});
  });
  out.end();
}
