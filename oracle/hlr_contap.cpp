// Oracle for Contap_ContAna & Contap_Contour against OCCT 8.0.2.
#include "oracle.hxx"

#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <Contap_ContAna.hxx>
#include <Contap_Contour.hxx>
#include <Contap_Line.hxx>
#include <Contap_Point.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Sphere.hxx>
#include <math.h>

#include <cmath>
#include <string>
#include <vector>

static const char* itype_name(Contap_IType t) {
  switch (t) {
    case Contap_Lin: return "Lin";
    case Contap_Circle: return "Circle";
    case Contap_Walking: return "Walking";
    case Contap_Restriction: return "Restriction";
  }
  return "Unknown";
}

static const char* ctype_name(GeomAbs_CurveType t) {
  switch (t) {
    case GeomAbs_Line: return "Lin";
    case GeomAbs_Circle: return "Circle";
    default: return "Other";
  }
}

static std::string contana_case(const char* name, const Contap_ContAna& ca) {
  std::string s = "{\"kind\":\"contana\",\"name\":" + oracle::str(name);
  s += ",\"done\":" + std::string(ca.IsDone() ? "true" : "false");
  if (ca.IsDone()) {
    s += ",\"nb\":" + std::to_string(ca.NbContours());
    s += ",\"type\":" + oracle::str(ctype_name(ca.TypeContour()));
    if (ca.TypeContour() == GeomAbs_Line) {
      s += ",\"lines\":[";
      for (int i = 1; i <= ca.NbContours(); ++i) {
        if (i > 1) s += ",";
        gp_Lin l = ca.Line(i);
        s += "{\"loc\":" + oracle::arr({l.Location().X(), l.Location().Y(), l.Location().Z()});
        s += ",\"dir\":" + oracle::arr({l.Direction().X(), l.Direction().Y(), l.Direction().Z()});
        s += "}";
      }
      s += "]";
    } else if (ca.TypeContour() == GeomAbs_Circle) {
      gp_Circ c = ca.Circle();
      s += ",\"circ\":{\"loc\":" + oracle::arr({c.Location().X(), c.Location().Y(), c.Location().Z()});
      s += ",\"n\":" + oracle::arr({c.Axis().Direction().X(), c.Axis().Direction().Y(), c.Axis().Direction().Z()});
      s += ",\"r\":" + oracle::num(c.Radius()) + "}";
    }
  }
  s += "}";
  return s;
}

static std::string contour_shape_case(const char* shape_name, const TopoDS_Shape& shape,
                                      const char* view_name, const gp_Dir& dir, bool persp, const gp_Pnt& eye) {
  int nb_lines = 0;
  int nb_lin = 0, nb_circ = 0, nb_walk = 0, nb_rst = 0;
  std::string lines_json = "[";
  bool first_l = true;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    const TopoDS_Face& f = TopoDS::Face(ex.Current());
    occ::handle<BRepAdaptor_Surface> hs = new BRepAdaptor_Surface(f, true);
    if (hs->GetType() == GeomAbs_Plane) continue;
    occ::handle<Adaptor3d_TopolTool> dom = new Adaptor3d_TopolTool(hs);
    Contap_Contour ct;
    if (persp) {
      ct.Init(eye);
    } else {
      ct.Init(dir);
    }
    ct.Perform(hs, dom);
    if (!ct.IsDone()) continue;
    for (int i = 1; i <= ct.NbLines(); ++i) {
      const Contap_Line& cl = ct.Line(i);
      ++nb_lines;
      Contap_IType ty = cl.TypeContour();
      if (ty == Contap_Lin) ++nb_lin;
      else if (ty == Contap_Circle) ++nb_circ;
      else if (ty == Contap_Walking) ++nb_walk;
      else if (ty == Contap_Restriction) ++nb_rst;
      if (!first_l) lines_json += ",";
      first_l = false;
      lines_json += "{\"type\":" + oracle::str(itype_name(ty));
      lines_json += ",\"nb_v\":" + std::to_string(cl.NbVertex());
      if (cl.NbVertex() >= 1) {
        const Contap_Point& v1 = cl.Vertex(1);
        lines_json += ",\"v1\":" + oracle::arr({v1.Value().X(), v1.Value().Y(), v1.Value().Z()});
      }
      if (cl.NbVertex() >= 2) {
        const Contap_Point& v2 = cl.Vertex(cl.NbVertex());
        lines_json += ",\"v2\":" + oracle::arr({v2.Value().X(), v2.Value().Y(), v2.Value().Z()});
      }
      if (ty == Contap_Walking && cl.NbPnts() >= 1) {
        const gp_Pnt& pm = cl.Point(1 + cl.NbPnts() / 2).Value();
        lines_json += ",\"nb_p\":" + std::to_string(cl.NbPnts());
        lines_json += ",\"pmid\":" + oracle::arr({pm.X(), pm.Y(), pm.Z()});
      } else if (ty == Contap_Lin) {
        gp_Lin l = cl.Line();
        lines_json += ",\"loc\":" + oracle::arr({l.Location().X(), l.Location().Y(), l.Location().Z()});
        lines_json += ",\"dir\":" + oracle::arr({l.Direction().X(), l.Direction().Y(), l.Direction().Z()});
      } else if (ty == Contap_Circle) {
        gp_Circ c = cl.Circle();
        lines_json += ",\"loc\":" + oracle::arr({c.Location().X(), c.Location().Y(), c.Location().Z()});
        lines_json += ",\"r\":" + oracle::num(c.Radius());
      }
      lines_json += "}";
    }
  }
  lines_json += "]";
  std::string s = "{\"kind\":\"contour\",\"shape\":" + oracle::str(shape_name);
  s += ",\"view\":" + oracle::str(view_name);
  s += ",\"nb_lines\":" + std::to_string(nb_lines);
  s += ",\"nb_lin\":" + std::to_string(nb_lin);
  s += ",\"nb_circ\":" + std::to_string(nb_circ);
  s += ",\"nb_walk\":" + std::to_string(nb_walk);
  s += ",\"nb_rst\":" + std::to_string(nb_rst);
  s += ",\"lines\":" + lines_json + "}";
  return s;
}

int main() {
  oracle::Out out;
  out.begin("hlr_contap");

  gp_Ax3 ax;
  gp_Sphere sph(ax, 8.0);
  gp_Cylinder cyl(ax, 5.0);
  gp_Cone cone(ax, M_PI / 6.0, 4.0);
  gp_Pln pln(ax);
  gp_Dir d_iso(1.0, 1.0, 1.0);
  gp_Dir d_obl(1.3, -2.1, 0.7);
  gp_Dir d_side(1.0, 0.0, 0.0);
  gp_Pnt eye(40.0, -30.0, 25.0);

  Contap_ContAna ca;
  ca.Perform(sph, d_iso);
  out.case_(contana_case("sph_ortho_iso", ca));
  ca.Perform(sph, eye);
  out.case_(contana_case("sph_persp", ca));
  ca.Perform(cyl, d_side);
  out.case_(contana_case("cyl_ortho_side", ca));
  ca.Perform(cyl, d_iso);
  out.case_(contana_case("cyl_ortho_iso", ca));
  ca.Perform(cyl, eye);
  out.case_(contana_case("cyl_persp", ca));
  ca.Perform(cone, d_side);
  out.case_(contana_case("cone_ortho_side", ca));
  ca.Perform(cone, d_obl);
  out.case_(contana_case("cone_ortho_obl", ca));
  ca.Perform(cone, eye);
  out.case_(contana_case("cone_persp", ca));

  TopoDS_Shape s_cyl = BRepPrimAPI_MakeCylinder(5.0, 15.0).Shape();
  TopoDS_Shape s_cone = BRepPrimAPI_MakeCone(6.0, 2.0, 12.0).Shape();
  TopoDS_Shape s_sph = BRepPrimAPI_MakeSphere(8.0).Shape();
  TopoDS_Shape s_tor = BRepPrimAPI_MakeTorus(10.0, 3.0).Shape();

  struct View { const char* name; gp_Dir dir; bool persp; gp_Pnt eye; };
  std::vector<View> views = {
      {"front", gp_Dir(0.0, -1.0, 0.0), false, gp_Pnt()},
      {"top", gp_Dir(0.0, 0.0, 1.0), false, gp_Pnt()},
      {"iso", gp_Dir(1.0, 1.0, 1.0), false, gp_Pnt()},
      {"oblique", gp_Dir(1.3, -2.1, 0.7), false, gp_Pnt()},
      {"persp_iso", gp_Dir(1.0, 1.0, 1.0), true, gp_Pnt(60.0, 60.0, 60.0)},
  };

  for (const auto& v : views) {
    out.case_(contour_shape_case("cylinder", s_cyl, v.name, v.dir, v.persp, v.eye));
    out.case_(contour_shape_case("cone", s_cone, v.name, v.dir, v.persp, v.eye));
    out.case_(contour_shape_case("sphere", s_sph, v.name, v.dir, v.persp, v.eye));
    out.case_(contour_shape_case("torus", s_tor, v.name, v.dir, v.persp, v.eye));
  }

  out.end();
  return 0;
}
