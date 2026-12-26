// The lids of tests/swallowed_face.rs by OCCT: what the round along the plate's lower edge takes away.
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Circ.hxx>
#include <cstdio>
#include <functional>

static TopoDS_Shape oval(double x, double a, double b, double r, double z, double h)
{
  BRepBuilderAPI_MakeWire o;
  for (int k = 0; k < 4; k++)
  {
    double sx = (k == 0 || k == 3) ? 1 : -1, sy = k < 2 ? 1 : -1;
    gp_Circ c(gp_Ax2(gp_Pnt(x + sx * a, sy * b, z), gp::DZ(), gp::DX()), r);
    o.Add(BRepBuilderAPI_MakeEdge(c, k * M_PI / 2, (k + 1) * M_PI / 2).Edge());
    gp_Pnt l[4][2] = {{{x + a, b + r, z}, {x - a, b + r, z}}, {{x - a - r, b, z}, {x - a - r, -b, z}},
                      {{x - a, -b - r, z}, {x + a, -b - r, z}}, {{x + a + r, -b, z}, {x + a + r, b, z}}};
    o.Add(BRepBuilderAPI_MakeEdge(l[k][0], l[k][1]).Edge());
  }
  return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(o.Wire(), true).Face(), gp_Vec(0, 0, h)).Shape();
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
  for (double x : {0.0, 0.1})
  {
    auto on = [](gp_Pnt p) { return std::abs(p.Z()) < 1e-9; };
    auto out = [](gp_Pnt p) {
      return std::abs(std::hypot(std::max(std::abs(p.X()) - 5, 0.0), std::max(std::abs(p.Y()) - 3, 0.0)) - 3) < 1e-6;
    };
    TopoDS_Shape s = BRepAlgoAPI_Fuse(oval(0, 5, 3, 3, 0, 3), oval(x, 5 - x, 3 - x, 3 - 0.8, -9, 9)).Shape();
    TopoDS_Shape before = rounded(s, 0.75, [&](gp_Pnt p) { return on(p) && !out(p); });
    TopoDS_Shape after = rounded(before, 0.4, [&](gp_Pnt p) { return on(p) && out(p); });
    GProp_GProps v0, a0, v1, a1;
    BRepGProp::VolumePropertiesGK(before, v0, 1e-11);
    BRepGProp::SurfaceProperties(before, a0, 1e-11);
    BRepGProp::VolumePropertiesGK(after, v1, 1e-11);
    BRepGProp::SurfaceProperties(after, a1, 1e-11);
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(after, TopAbs_FACE, m);
    printf("off by %.1f: volume %.10f less, area %.10f less, %d faces, valid %d\n", x, v0.Mass() - v1.Mass(),
           a0.Mass() - a1.Mass(), m.Extent(), (int)BRepCheck_Analyzer(after).IsValid());
  }
}
