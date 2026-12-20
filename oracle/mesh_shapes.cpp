// Oracle for OCCT 8.0.2 BRepMesh_IncrementalMesh (sequential, inParallel = false, Watson default).
// Covers box, wedge, cylinder, cone, sphere, torus, angle-limited primitives, revolutions,
// prisms, B-spline & Bezier faces, and holed/multi-wire planar faces at multiple deflections.
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.
#include "oracle.hxx"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepMesh_GeomTool.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Plane.hxx>
#include <IMeshTools_Parameters.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <Standard_Failure.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TopAbs_Orientation.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::str;

namespace {

std::string surf_type_name(GeomAbs_SurfaceType t) {
  switch (t) {
    case GeomAbs_Plane: return "Plane";
    case GeomAbs_Cylinder: return "Cylinder";
    case GeomAbs_Cone: return "Cone";
    case GeomAbs_Sphere: return "Sphere";
    case GeomAbs_Torus: return "Torus";
    case GeomAbs_BezierSurface: return "BezierSurface";
    case GeomAbs_BSplineSurface: return "BSplineSurface";
    case GeomAbs_SurfaceOfRevolution: return "SurfaceOfRevolution";
    case GeomAbs_SurfaceOfExtrusion: return "SurfaceOfExtrusion";
    case GeomAbs_OffsetSurface: return "OffsetSurface";
    default: return "OtherSurface";
  }
}

void emit_shape(Out& out,
                const std::string& name,
                const TopoDS_Shape& shape_in,
                double lin_defl,
                double ang_defl,
                bool relative = false,
                bool include_brep = false,
                bool include_full_mesh = true) {
  TopoDS_Shape shape = shape_in;
  IMeshTools_Parameters params;
  params.Deflection = lin_defl;
  params.Angle = ang_defl;
  params.Relative = relative;
  params.InParallel = false;

  int status = 0;
  bool err = false;
  try {
    BRepMesh_IncrementalMesh mesher(shape, params);
    status = mesher.GetStatusFlags();
  } catch (Standard_Failure const&) {
    err = true;
  }

  std::ostringstream os;
  os << "{\"name\":" << str(name)
     << ",\"lin_defl\":" << num(lin_defl)
     << ",\"ang_defl\":" << num(ang_defl)
     << ",\"relative\":" << (relative ? "true" : "false")
     << ",\"status\":" << status
     << ",\"err\":" << (err ? "true" : "false");

  if (include_brep && !shape.IsNull()) {
    std::ostringstream bos;
    BRepTools::Write(shape, bos, false, false, TopTools_FormatVersion_VERSION_3);
    std::string raw = bos.str();
    os << ",\"brep\":\"";
    for (char c : raw) {
      if (c == '\\') os << "\\\\";
      else if (c == '"') os << "\\\"";
      else if (c == '\n') os << "\\n";
      else if (c == '\r') os << "\\r";
      else if (c == '\t') os << "\\t";
      else os << c;
    }
    os << "\"";
  }

  os << ",\"faces\":[";
  bool first_face = true;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    const TopoDS_Face& face = TopoDS::Face(ex.Current());
    TopLoc_Location loc;
    occ::handle<Poly_Triangulation> tri = BRep_Tool::Triangulation(face, loc);
    occ::handle<BRepAdaptor_Surface> surf = new BRepAdaptor_Surface(face, false);
    if (!first_face) os << ",";
    first_face = false;

    os << "{\"surf\":" << str(surf_type_name(surf->GetType()))
       << ",\"ori\":" << (face.Orientation() == TopAbs_REVERSED ? 1 : 0);

    if (tri.IsNull()) {
      os << ",\"null\":true}";
      continue;
    }

    const gp_Trsf trsf = loc.Transformation();
    const bool has_loc = !loc.IsIdentity();
    os << ",\"null\":false"
       << ",\"defl\":" << num(tri->Deflection())
       << ",\"nb_nodes\":" << tri->NbNodes()
       << ",\"nb_tris\":" << tri->NbTriangles()
       << ",\"has_uv\":" << (tri->HasUVNodes() ? "true" : "false");

    if (include_full_mesh) {
      os << ",\"nodes\":[";
      for (int i = 1; i <= tri->NbNodes(); ++i) {
        if (i > 1) os << ",";
        gp_Pnt p = tri->Node(i);
        if (has_loc) p.Transform(trsf);
        os << arr({p.X(), p.Y(), p.Z()});
      }
      os << "]";

      if (tri->HasUVNodes()) {
        os << ",\"uvs\":[";
        for (int i = 1; i <= tri->NbNodes(); ++i) {
          if (i > 1) os << ",";
          gp_Pnt2d uv = tri->UVNode(i);
          os << arr({uv.X(), uv.Y()});
        }
        os << "]";
      }

      os << ",\"tris\":[";
      for (int i = 1; i <= tri->NbTriangles(); ++i) {
        if (i > 1) os << ",";
        int n1, n2, n3;
        tri->Triangle(i).Get(n1, n2, n3);
        os << "[" << n1 << "," << n2 << "," << n3 << "]";
      }
      os << "]";

      // Edge polygons on triangulation
      os << ",\"edge_polys\":[";
      bool first_ep = true;
      for (TopExp_Explorer eex(face, TopAbs_EDGE); eex.More(); eex.Next()) {
        const TopoDS_Edge& edge = TopoDS::Edge(eex.Current());
        occ::handle<Poly_PolygonOnTriangulation> poly =
            BRep_Tool::PolygonOnTriangulation(edge, tri, loc);
        if (!first_ep) os << ",";
        first_ep = false;
        if (poly.IsNull()) {
          os << "[]";
        } else {
          os << "[";
          const auto& nodes = poly->Nodes();
          for (int k = nodes.Lower(); k <= nodes.Upper(); ++k) {
            if (k > nodes.Lower()) os << ",";
            os << nodes.Value(k);
          }
          os << "]";
        }
      }
      os << "]";

      // Sampled surface normals at triangle nodes (first 8 nodes max to keep JSON small)
      os << ",\"normals\":[";
      int nmax = std::min(tri->NbNodes(), 8);
      for (int i = 1; i <= nmax; ++i) {
        if (i > 1) os << ",";
        if (tri->HasUVNodes()) {
          gp_Pnt2d uv = tri->UVNode(i);
          gp_Pnt p;
          gp_Dir n;
          if (BRepMesh_GeomTool::Normal(surf, uv.X(), uv.Y(), p, n)) {
            os << arr({n.X(), n.Y(), n.Z()});
          } else {
            os << "null";
          }
        } else {
          os << "null";
        }
      }
      os << "]";
    }
    os << "}";
  }
  os << "]}";
  out.case_(os.str());
}

TopoDS_Face make_bezier_face() {
  TColgp_Array2OfPnt poles(1, 3, 1, 3);
  for (int i = 1; i <= 3; ++i) {
    for (int j = 1; j <= 3; ++j) {
      double x = (i - 1) * 5.0;
      double y = (j - 1) * 5.0;
      double z = (i == 2 && j == 2) ? 3.0 : ((i == 2 || j == 2) ? 1.0 : 0.0);
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  }
  occ::handle<Geom_BezierSurface> bez = new Geom_BezierSurface(poles);
  return BRepBuilderAPI_MakeFace(bez, Precision::Confusion()).Face();
}

TopoDS_Face make_bspline_face() {
  const int nu = 5, nv = 5;
  TColgp_Array2OfPnt poles(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i) {
    for (int j = 1; j <= nv; ++j) {
      double x = (i - 1) * 2.5;
      double y = (j - 1) * 2.5;
      double z = 1.5 * std::sin(0.6 * x) * std::cos(0.5 * y);
      poles.SetValue(i, j, gp_Pnt(x, y, z));
    }
  }
  TColStd_Array1OfReal uknots(1, 3), vknots(1, 3);
  uknots(1) = 0.0; uknots(2) = 0.5; uknots(3) = 1.0;
  vknots(1) = 0.0; vknots(2) = 0.5; vknots(3) = 1.0;
  TColStd_Array1OfInteger umults(1, 3), vmults(1, 3);
  umults(1) = 4; umults(2) = 1; umults(3) = 4;
  vmults(1) = 4; vmults(2) = 1; vmults(3) = 4;
  occ::handle<Geom_BSplineSurface> bs =
      new Geom_BSplineSurface(poles, uknots, vknots, umults, vmults, 3, 3);
  return BRepBuilderAPI_MakeFace(bs, Precision::Confusion()).Face();
}

TopoDS_Face make_holed_plane_face(int num_holes) {
  gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  BRepBuilderAPI_MakePolygon outer;
  outer.Add(gp_Pnt(0, 0, 0));
  outer.Add(gp_Pnt(20, 0, 0));
  outer.Add(gp_Pnt(20, 12, 0));
  outer.Add(gp_Pnt(0, 12, 0));
  outer.Close();

  BRepBuilderAPI_MakeFace mf(pln, outer.Wire(), true);
  if (num_holes >= 1) {
    BRepBuilderAPI_MakePolygon h1;
    h1.Add(gp_Pnt(2, 2, 0));
    h1.Add(gp_Pnt(2, 8, 0));
    h1.Add(gp_Pnt(8, 8, 0));
    h1.Add(gp_Pnt(8, 2, 0));
    h1.Close();
    mf.Add(h1.Wire());
  }
  if (num_holes >= 2) {
    BRepBuilderAPI_MakePolygon h2;
    h2.Add(gp_Pnt(12, 3, 0));
    h2.Add(gp_Pnt(12, 9, 0));
    h2.Add(gp_Pnt(17, 9, 0));
    h2.Add(gp_Pnt(17, 3, 0));
    h2.Close();
    mf.Add(h2.Wire());
  }
  return mf.Face();
}

TopoDS_Shape make_revol_shape() {
  BRepBuilderAPI_MakeEdge e(gp_Pnt(2, 0, 0), gp_Pnt(4, 0, 5));
  gp_Ax1 ax(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  return BRepPrimAPI_MakeRevol(e.Edge(), ax, M_PI * 1.5).Shape();
}

TopoDS_Shape make_prism_shape() {
  BRepBuilderAPI_MakePolygon poly;
  poly.Add(gp_Pnt(0, 0, 0));
  poly.Add(gp_Pnt(6, 0, 0));
  poly.Add(gp_Pnt(6, 3, 0));
  poly.Add(gp_Pnt(3, 3, 0));
  poly.Add(gp_Pnt(3, 6, 0));
  poly.Add(gp_Pnt(0, 6, 0));
  poly.Close();
  TopoDS_Face f = BRepBuilderAPI_MakeFace(poly.Wire(), true).Face();
  return BRepPrimAPI_MakePrism(f, gp_Vec(0, 0, 4)).Shape();
}

}  // namespace

int main() {
  Out out;
  out.begin("mesh_shapes");

  // 1. Box
  emit_shape(out, "box_0.1_0.5", BRepPrimAPI_MakeBox(10, 20, 30).Shape(), 0.1, 0.5, false, true);
  emit_shape(out, "box_rel_0.05", BRepPrimAPI_MakeBox(10, 20, 30).Shape(), 0.05, 0.5, true);

  // 2. Wedge
  emit_shape(out, "wedge", BRepPrimAPI_MakeWedge(10, 8, 6, 4).Shape(), 0.1, 0.5, false, true);

  // 3. Cylinder (full & partial)
  emit_shape(out, "cyl_full_0.2_0.5", BRepPrimAPI_MakeCylinder(5, 10).Shape(), 0.2, 0.5, false, true);
  emit_shape(out, "cyl_full_0.05_0.2", BRepPrimAPI_MakeCylinder(5, 10).Shape(), 0.05, 0.2);
  emit_shape(out, "cyl_part_0.2_0.5", BRepPrimAPI_MakeCylinder(5, 10, M_PI * 1.25).Shape(), 0.2, 0.5, false, true);

  // 4. Cone (frustum, pointed, partial)
  emit_shape(out, "cone_frustum_0.2_0.5", BRepPrimAPI_MakeCone(5, 2, 10).Shape(), 0.2, 0.5, false, true);
  emit_shape(out, "cone_apex_0.2_0.5", BRepPrimAPI_MakeCone(5, 0, 10).Shape(), 0.2, 0.5, false, true);
  emit_shape(out, "cone_part_0.2_0.5", BRepPrimAPI_MakeCone(5, 2, 10, M_PI).Shape(), 0.2, 0.5, false, true);

  // 5. Sphere (full, angle-limited, lat-trimmed)
  emit_shape(out, "sphere_full_0.3_0.6", BRepPrimAPI_MakeSphere(5).Shape(), 0.3, 0.6, false, true);
  emit_shape(out, "sphere_full_0.1_0.4", BRepPrimAPI_MakeSphere(5).Shape(), 0.1, 0.4);
  emit_shape(out, "sphere_part_0.3_0.6",
             BRepPrimAPI_MakeSphere(5, -0.4, 0.8, M_PI * 1.1).Shape(), 0.3, 0.6, false, true);

  // 6. Torus (full R>r, partial, R<r spindle)
  emit_shape(out, "torus_full_0.4_0.8", BRepPrimAPI_MakeTorus(10, 3).Shape(), 0.4, 0.8, false, true);
  emit_shape(out, "torus_part_0.4_0.8",
             BRepPrimAPI_MakeTorus(10, 3, -M_PI * 0.5, M_PI * 0.5, M_PI).Shape(), 0.4, 0.8, false, true);

  // 7. Prism (L-shape extruded)
  emit_shape(out, "prism_lshape", make_prism_shape(), 0.1, 0.5, false, true);

  // 8. Revolution
  emit_shape(out, "revol_cone_part", make_revol_shape(), 0.2, 0.5, false, true);

  // 9. Bezier & B-spline faces
  emit_shape(out, "bezier_0.2_0.5", make_bezier_face(), 0.2, 0.5, false, true);
  emit_shape(out, "bspline_0.2_0.5", make_bspline_face(), 0.2, 0.5, false, true);

  // 10. Holed planar faces (1 hole & 2 holes)
  emit_shape(out, "holed_plane_1", make_holed_plane_face(1), 0.1, 0.5, false, true);
  emit_shape(out, "holed_plane_2", make_holed_plane_face(2), 0.1, 0.5, false, true);

  // 11. Empty / null shape
  emit_shape(out, "null_shape", TopoDS_Shape(), 0.1, 0.5);

  out.end();
  return 0;
}
