// Golden data for occt-prim: BRepPrimAPI_MakePrism of vertices, edges (line, circle, arc, ellipse, B-spline,
// Bezier), wires (open and closed polygons, tangent line/arc chains, circles), faces (planar polygons, disks, faces
// with holes, faces of boxes, cylinders, cones, spheres and tori), shells and compounds; along random and oblique
// vectors (finite) and directions (infinite and semi-infinite), with Copy and Canonize on and off; inputs placed
// by a random location. The input is written as .brep text and read back, and the prism is made from the read-back
// shape, so the Rust port starts from the very same shape (it reads the text with occt-topo's reader). Each case
// records the input text, the parameters, and the fingerprint of the result, or "err": 1 when OCCT throws (or
// returns a null shape).
#include "prim_fp.hxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRep_Builder.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Quaternion.hxx>
#include <array>
#include <cmath>
#include <functional>

using prim::W;

static oracle::Out out;
static oracle::Rng r(0x9a15);
static int counter = 0;

static gp_Pnt rp(double s) { return gp_Pnt(r.uniform(-s, s), r.uniform(-s, s), r.uniform(-s, s)); }
static gp_Dir rd() {
  for (;;) {
    gp_Vec v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
    if (v.Magnitude() > 0.1) return gp_Dir(v);
  }
}
static gp_Ax2 rax(double s) {
  for (;;) {
    gp_Dir n = rd(), x = rd();
    if (n.IsParallel(x, 0.2)) continue;
    return gp_Ax2(rp(s), n, x);
  }
}

static TopoDS_Edge seg(const gp_Pnt &a, const gp_Pnt &b) { return BRepBuilderAPI_MakeEdge(a, b); }

// Regular polygon in the frame `a`, n sides of radius `R`.
static TopoDS_Wire polygon(const gp_Ax2 &a, int n, double R, bool close) {
  BRepBuilderAPI_MakePolygon p;
  for (int i = 0; i < n; ++i) {
    double t = 2 * M_PI * i / n + 0.1;
    gp_Pnt q = a.Location().Translated(gp_Vec(a.XDirection()) * (R * cos(t)) + gp_Vec(a.YDirection()) * (R * sin(t)));
    p.Add(q);
  }
  if (close) p.Close();
  return p.Wire();
}

// A slot: two segments and two tangent half circles (G1 continuity at the four joints).
static TopoDS_Wire slot(const gp_Ax2 &a, double L, double R) {
  gp_Vec X(a.XDirection()), Y(a.YDirection());
  gp_Pnt O = a.Location();
  gp_Pnt p1 = O.Translated(Y * -R), p2 = O.Translated(X * L + Y * -R), p3 = O.Translated(X * L + Y * R),
         p4 = O.Translated(Y * R);
  gp_Pnt m1 = O.Translated(X * (L + R)), m2 = O.Translated(X * -R);
  BRepBuilderAPI_MakeWire w;
  w.Add(seg(p1, p2));
  w.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p2, m1, p3).Value()));
  w.Add(seg(p3, p4));
  w.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p4, m2, p1).Value()));
  return w.Wire();
}

static TopoDS_Edge bspline_edge(const gp_Ax2 &a, double s) {
  int np = 5;
  TColgp_Array1OfPnt poles(1, np);
  for (int i = 1; i <= np; ++i)
    poles(i) = a.Location().Translated(gp_Vec(a.XDirection()) * (s * i) + gp_Vec(a.YDirection()) * (s * r.uniform(-1, 1)) +
                                       gp_Vec(a.Direction()) * (s * r.uniform(-0.3, 0.3)));
  TColStd_Array1OfReal knots(1, 3);
  TColStd_Array1OfInteger mults(1, 3);
  knots(1) = 0; knots(2) = 0.4; knots(3) = 1;
  mults(1) = 4; mults(2) = 1; mults(3) = 4;
  occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(poles, knots, mults, 3);
  return BRepBuilderAPI_MakeEdge(c);
}

static TopoDS_Edge bezier_edge(const gp_Ax2 &a, double s) {
  TColgp_Array1OfPnt poles(1, 4);
  for (int i = 1; i <= 4; ++i)
    poles(i) = a.Location().Translated(gp_Vec(a.XDirection()) * (s * i) + gp_Vec(a.YDirection()) * (s * r.uniform(-1, 1)));
  occ::handle<Geom_BezierCurve> c = new Geom_BezierCurve(poles);
  return BRepBuilderAPI_MakeEdge(c);
}

static TopoDS_Face first_face(const TopoDS_Shape &s, int k) {
  int i = 0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next(), ++i)
    if (i == k) return TopoDS::Face(ex.Current());
  return TopoDS_Face();
}

// The generating shape of kind `g`.
static TopoDS_Shape make_input(int g, double s, std::string &name) {
  gp_Ax2 a = rax(s);
  double R = s * r.uniform(0.2, 1);
  switch (g) {
    case 0: name = "vertex"; return BRepBuilderAPI_MakeVertex(rp(s));
    case 1: name = "segment"; return seg(rp(s), rp(s));
    case 2: name = "circle"; return BRepBuilderAPI_MakeEdge(gp_Circ(a, R));
    case 3: name = "arc"; return BRepBuilderAPI_MakeEdge(gp_Circ(a, R), r.uniform(-1, 1), r.uniform(1.5, 5));
    case 4: name = "ellipse_arc"; return BRepBuilderAPI_MakeEdge(gp_Elips(a, R * 1.5, R), 0.3, r.uniform(1, 6));
    case 5: name = "bspline"; return bspline_edge(a, s * 0.3);
    case 6: name = "bezier"; return bezier_edge(a, s * 0.3);
    case 7: name = "open_polygon"; return polygon(a, 3 + (int)(r.next() % 4), R, false);
    case 8: name = "closed_polygon"; return polygon(a, 3 + (int)(r.next() % 5), R, true);
    case 9: name = "slot_wire"; return slot(a, R * 2, R * 0.5);
    case 10: name = "polygon_face"; return BRepBuilderAPI_MakeFace(polygon(a, 3 + (int)(r.next() % 5), R, true));
    case 11: name = "disk"; return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(a, R))));
    case 12: {
      name = "face_with_hole";
      BRepBuilderAPI_MakeFace mf(polygon(a, 4, R * 2, true));
      TopoDS_Wire hole = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(a, R * 0.5)));
      hole.Reverse();
      mf.Add(hole);
      return mf.Face();
    }
    case 13: name = "slot_face"; return BRepBuilderAPI_MakeFace(slot(a, R * 2, R * 0.5));
    case 14: name = "box_face"; return first_face(BRepPrimAPI_MakeBox(a, R, R * 2, R * 3).Shape(), (int)(r.next() % 6));
    case 15: name = "cylinder_face"; return first_face(BRepPrimAPI_MakeCylinder(a, R, R * 2, r.uniform(1, 6.5)).Shape(), 0);
    case 16: name = "cone_face"; return first_face(BRepPrimAPI_MakeCone(a, R, 0, R * 2).Shape(), (int)(r.next() % 2));
    case 17: name = "sphere_face"; return first_face(BRepPrimAPI_MakeSphere(a, R).Shape(), 0);
    case 18: name = "torus_face"; return first_face(BRepPrimAPI_MakeTorus(a, R, R * 0.3, r.uniform(1, 6.5)).Shape(), 0);
    case 19: name = "box_shell"; return BRepPrimAPI_MakeBox(a, R, R * 2, R * 3).Shell();
    case 20: {
      name = "compound";
      BRep_Builder b;
      TopoDS_Compound c;
      b.MakeCompound(c);
      b.Add(c, seg(rp(s), rp(s)));
      b.Add(c, BRepBuilderAPI_MakeFace(polygon(a, 5, R, true)));
      b.Add(c, BRepBuilderAPI_MakeVertex(rp(s)));
      return c;
    }
    case 21: name = "half_sphere_face"; return first_face(BRepPrimAPI_MakeSphere(a, R, 0, M_PI / 2).Shape(), 0);
    default: name = "box_solid"; return BRepPrimAPI_MakeBox(a, R, R, R).Shape();
  }
}

static const int NKIND = 23;

int main() {
  out.begin("prim_prism");
  for (int k = 0; k < 460; ++k) {
    int g = k % NKIND;
    double s = k % 17 == 3 ? 1e-3 : k % 17 == 5 ? 1e3 : 10;
    std::string name;
    TopoDS_Shape s0 = make_input(g, s, name);
    if (k % 3 == 1) {
      gp_Trsf t;
      t.SetRotation(gp_Ax1(rp(s), rd()), r.uniform(-3, 3));
      gp_Trsf t2;
      t2.SetTranslation(gp_Vec(rp(s).XYZ()));
      s0.Move(TopLoc_Location(t2 * t));
    }
    if (k % 5 == 2) s0.Reverse();
    std::string text = prim::brep_text(s0);
    TopoDS_Shape in = prim::brep_read(text);
    int mode = (k / NKIND) % 6;  // 0..3 vector, 4 infinite direction, 5 semi-infinite
    bool copy = (k / 3) % 2 == 1, canon = (k / 7) % 4 != 3;
    gp_Vec v = gp_Vec(rd()) * (s * r.uniform(0.1, 3));
    if (k % 19 == 4) v = gp_Vec(rd()) * 1e-8;  // below Precision::Confusion: Standard_ConstructionError
    if (k % 19 == 9) v = gp_Vec(rd()) * 2e-7;  // just above
    W w;
    w.n(v.X()); w.n(v.Y()); w.n(v.Z());
    w.i(mode); w.i(copy); w.i(canon);
    std::string j = "{\"kind\":\"" + name + "\",\"in\":" + w.arr() + ",\"input\":" + prim::jstr(text);
    try {
      TopoDS_Shape res;
      if (mode < 4) {
        // BRepSweep_Prism's check is compiled out of release OCCT; the port keeps it (Err like a checked build).
        if (v.Magnitude() <= Precision::Confusion()) throw Standard_ConstructionError("BRepSweep_Prism");
        res = BRepPrimAPI_MakePrism(in, v, copy, canon).Shape();
      } else {
        res = BRepPrimAPI_MakePrism(in, gp_Dir(v), mode == 4, copy, canon).Shape();
      }
      if (res.IsNull()) throw Standard_Failure("null");
      j += ",\"fp\":" + prim::fp(res);
      if (counter % 5 == 0) {
        std::string t2 = prim::brep_text(res);
        j += ",\"brep\":" + prim::jstr(t2) + ",\"fpr\":" + prim::fp(prim::brep_read(t2));
      }
    } catch (Standard_Failure &) {
      j += ",\"err\":1";
    }
    ++counter;
    out.case_(j + "}");
  }
  out.end();
  return 0;
}
