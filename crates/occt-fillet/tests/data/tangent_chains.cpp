// The rounds of tests/tangent_chains.rs by OCCT: tangent_chains PART.step R (the part as the test makes it).
// Prints the volume and the area that rounding the top's edge takes away, one edge added and the rest followed.
#include <BRepAdaptor_Curve.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <cstdio>
#include <cstdlib>

static void mass(const TopoDS_Shape& s, double& v, double& a)
{
  GProp_GProps g, h;
  BRepGProp::VolumePropertiesGK(s, g, 1e-10);
  BRepGProp::SurfaceProperties(s, h, 1e-10);
  v = g.Mass();
  a = h.Mass();
}

int main(int, char** v)
{
  STEPControl_Reader r;
  r.ReadFile(v[1]);
  r.TransferRoots();
  TopoDS_Shape s = r.OneShape();
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, TopAbs_EDGE, m);
  BRepFilletAPI_MakeFillet f(s);
  f.SetParams(1e-3, 1e-6, 1e-7, 1e-6, 1e-7, 1e-4);
  for (int i = 1; i <= m.Extent(); i++)
  {
    BRepAdaptor_Curve c(TopoDS::Edge(m(i)));
    gp_Pnt p = c.Value(c.FirstParameter()), q = c.Value(c.LastParameter());
    gp_Pnt k = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
    bool across = p.Y() * q.Y() < 0, up = std::hypot(p.X() - q.X(), p.Y() - q.Y()) < 1e-6;
    if (k.Z() > 5.9 && p.X() + q.X() < 59.9 && !across && !up && f.Contour(TopoDS::Edge(m(i))) == 0)
      f.Add(atof(v[2]), TopoDS::Edge(m(i)));
  }
  f.Build();
  double v0, a0, v1, a1;
  mass(s, v0, a0);
  mass(f.Shape(), v1, a1);
  printf("contours %d valid %d: %.9f %.9f %.9f %.9f\n", f.NbContours(), BRepCheck_Analyzer(f.Shape()).IsValid(), v0, a0, v0 - v1, a0 - a1);
}
