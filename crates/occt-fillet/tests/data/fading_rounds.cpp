// The rounds of tests/fading_rounds.rs by OCCT, the solids made here too: prints volume and area before and after.
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Elips.hxx>
#include <cstdio>
#include <functional>

static void mass(const char* what, const TopoDS_Shape& s)
{
  GProp_GProps g, h;
  BRepGProp::VolumePropertiesGK(s, g, 1e-11);
  BRepGProp::SurfaceProperties(s, h, 1e-11);
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_FACE, m);
  printf("%s: volume %.10f area %.10f faces %d valid %d\n", what, g.Mass(), h.Mass(), m.Extent(), (int)BRepCheck_Analyzer(s).IsValid());
}

static TopoDS_Shape rounded(const TopoDS_Shape& s, double r, std::function<bool(gp_Pnt)> which)
{
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_EDGE, m);
  BRepFilletAPI_MakeFillet f(s);
  for (int i = 1; i <= m.Extent(); i++)
  {
    BRepAdaptor_Curve c(TopoDS::Edge(m(i)));
    if (which(c.Value(0.5 * (c.FirstParameter() + c.LastParameter())))) f.Add(r, TopoDS::Edge(m(i)));
  }
  try { f.Build(); } catch (Standard_Failure& e) { printf("raised %s\n", e.what()); }
  if (!f.IsDone()) { printf("not done\n"); return s; }
  return f.Shape();
}

int main()
{
  TopoDS_Shape block = BRepPrimAPI_MakeBox(10., 8., 6.).Shape();
  TopoDS_Shape s = BRepAlgoAPI_Common(rounded(block, 1, [](gp_Pnt p) { return p.Y() < 1e-9 && p.Z() < 1e-9; }),
                                      rounded(block, 1, [](gp_Pnt p) { return p.X() < 1e-9 && p.Z() < 1e-9; })).Shape();
  mass("mitre", s);
  mass("crease rounded", rounded(s, 0.6, [](gp_Pnt p) { return std::abs(p.X() - p.Y()) < 1e-6 && p.X() < 1; }));

  TopoDS_Shape drum = BRepPrimAPI_MakeCylinder(10., 12.).Shape();
  double h = 20 * std::tan(0.6);
  BRepBuilderAPI_MakePolygon w(gp_Pnt(-20, -20, 0), gp_Pnt(0, -20, 0), gp_Pnt(20, -20, h), gp_Pnt(20, -20, 30));
  w.Add(gp_Pnt(-20, -20, 30));
  w.Close();
  s = BRepAlgoAPI_Common(drum, BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(), gp_Vec(0, 40, 0)).Shape()).Shape();
  mass("drum", s);
  mass("drum rounded", rounded(s, 1, [](gp_Pnt p) { return std::hypot(p.X(), p.Y()) > 9.999 && (p.Z() < 1e-9 || p.Z() > 11.99 || p.X() > 0.1) || (std::abs(p.X()) < 1e-6 && p.Z() < 1e-6); }));

  // A post on a plate, elliptic corners.
  BRepBuilderAPI_MakeWire o;
  const double a = 6, b = 4, p = 3, q = 2, z = 5;
  for (int k = 0; k < 4; k++)
  {
    double sx = (k == 0 || k == 3) ? 1 : -1, sy = k < 2 ? 1 : -1;
    gp_Elips e(gp_Ax2(gp_Pnt(sx * a, sy * b, z), gp::DZ(), gp::DX()), p, q);
    o.Add(BRepBuilderAPI_MakeEdge(e, k * M_PI / 2, (k + 1) * M_PI / 2).Edge());
    gp_Pnt l[4][2] = {{{a, b + q, z}, {-a, b + q, z}}, {{-a - p, b, z}, {-a - p, -b, z}},
                      {{-a, -b - q, z}, {a, -b - q, z}}, {{a + p, -b, z}, {a + p, b, z}}};
    o.Add(BRepBuilderAPI_MakeEdge(l[k][0], l[k][1]).Edge());
  }
  TopoDS_Shape post = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(o.Wire(), true).Face(), gp_Vec(0, 0, 10)).Shape();
  s = BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(gp_Pnt(-15, -15, 1), gp_Pnt(15, 15, 5)).Shape(), post).Shape();
  mass("post", s);
  mass("post rounded", rounded(s, 1, [&](gp_Pnt t) { return std::abs(t.Z() - z) < 1e-9 && std::abs(t.X()) < 14 && std::abs(t.Y()) < 14; }));
}
