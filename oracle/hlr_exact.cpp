// Oracle for exact HLRBRep_Algo + HLRBRep_HLRToShape against OCCT 8.0.2.
#include "oracle.hxx"

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRep_Builder.hxx>
#include <GeomAbs_CurveType.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRBRep_Algo.hxx>
#include <HLRBRep_HLRToShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <string>
#include <utility>
#include <vector>

static const char* ctype_name(GeomAbs_CurveType t) {
  switch (t) {
    case GeomAbs_Line: return "Line";
    case GeomAbs_Circle: return "Circle";
    case GeomAbs_Ellipse: return "Ellipse";
    case GeomAbs_Hyperbola: return "Hyperbola";
    case GeomAbs_Parabola: return "Parabola";
    case GeomAbs_BezierCurve: return "Bezier";
    case GeomAbs_BSplineCurve: return "BSpline";
    case GeomAbs_OffsetCurve: return "Offset";
    case GeomAbs_OtherCurve: return "Other";
  }
  return "Unknown";
}

static std::string dump_bucket(const char* name, TopoDS_Shape s, int& out_count) {
  out_count = 0;
  std::string j = oracle::str(name) + ":[";
  if (!s.IsNull()) {
    BRepLib::BuildCurves3d(s);
    bool first = true;
    for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) {
      const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
      BRepAdaptor_Curve c(e);
      double u1 = c.FirstParameter(), u2 = c.LastParameter();
      gp_Pnt p1 = c.Value(u1), p2 = c.Value(u2);
      gp_Pnt pm = c.Value(0.5 * (u1 + u2));
      if (!first) j += ",";
      first = false;
      j += "{\"t\":" + oracle::str(ctype_name(c.GetType()));
      j += ",\"p1\":" + oracle::arr({p1.X(), p1.Y()});
      j += ",\"pm\":" + oracle::arr({pm.X(), pm.Y()});
      j += ",\"p2\":" + oracle::arr({p2.X(), p2.Y()});
      j += "}";
      ++out_count;
    }
  }
  j += "]";
  return j;
}

static TopoDS_Shape make_prism() {
  BRepBuilderAPI_MakePolygon poly;
  poly.Add(gp_Pnt(0, 0, 0));
  poly.Add(gp_Pnt(10, 0, 0));
  poly.Add(gp_Pnt(10, 4, 0));
  poly.Add(gp_Pnt(4, 4, 0));
  poly.Add(gp_Pnt(4, 9, 0));
  poly.Add(gp_Pnt(0, 9, 0));
  poly.Close();
  TopoDS_Shape face = BRepBuilderAPI_MakeFace(poly.Wire()).Shape();
  return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, 12)).Shape();
}

static TopoDS_Shape make_compound() {
  BRep_Builder b;
  TopoDS_Compound comp;
  b.MakeCompound(comp);
  b.Add(comp, BRepPrimAPI_MakeBox(10.0, 8.0, 6.0).Shape());
  gp_Trsf t1;
  t1.SetTranslation(gp_Vec(14.0, 2.0, 0.0));
  b.Add(comp, BRepBuilderAPI_Transform(BRepPrimAPI_MakeCylinder(3.0, 12.0).Shape(), t1, true).Shape());
  gp_Trsf t2;
  t2.SetTranslation(gp_Vec(-6.0, 10.0, 3.0));
  b.Add(comp, BRepBuilderAPI_Transform(BRepPrimAPI_MakeBox(5.0, 5.0, 8.0).Shape(), t2, true).Shape());
  return comp;
}

int main() {
  oracle::Out out;
  out.begin("hlr_exact");

  std::vector<std::pair<const char*, TopoDS_Shape>> shapes = {
      {"box", BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape()},
      {"cylinder", BRepPrimAPI_MakeCylinder(5.0, 15.0).Shape()},
      {"cone", BRepPrimAPI_MakeCone(6.0, 2.0, 12.0).Shape()},
      {"sphere", BRepPrimAPI_MakeSphere(8.0).Shape()},
      {"torus", BRepPrimAPI_MakeTorus(10.0, 3.0).Shape()},
      {"prism", make_prism()},
      {"compound", make_compound()},
  };

  struct View { const char* name; HLRAlgo_Projector proj; };
  std::vector<View> views = {
      {"front", HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, -1, 0), gp_Dir(1, 0, 0)))},
      {"top", HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)))},
      {"iso", HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 1, 1)))},
      {"oblique", HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1.3, -2.1, 0.7)))},
      {"persp_iso", HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 1, 1)), 100.0)},
  };

  for (const auto& [sname, shape] : shapes) {
    for (const auto& v : views) {
      occ::handle<HLRBRep_Algo> hlr = new HLRBRep_Algo();
      hlr->Add(shape, 1);
      hlr->Projector(v.proj);
      hlr->Update();
      hlr->Hide();

      HLRBRep_HLRToShape h2s(hlr);
      int nv = 0, nh = 0, nrg1v = 0, nrg1h = 0, nrgnv = 0, nrgnh = 0, nolv = 0, nolh = 0, nisov = 0, nisoh = 0;
      std::string j = "{\"shape\":" + oracle::str(sname) + ",\"view\":" + oracle::str(v.name);
      j += ",\"buckets\":{";
      j += dump_bucket("v", h2s.VCompound(), nv) + ",";
      j += dump_bucket("h", h2s.HCompound(), nh) + ",";
      j += dump_bucket("rg1_v", h2s.Rg1LineVCompound(), nrg1v) + ",";
      j += dump_bucket("rg1_h", h2s.Rg1LineHCompound(), nrg1h) + ",";
      j += dump_bucket("rgn_v", h2s.RgNLineVCompound(), nrgnv) + ",";
      j += dump_bucket("rgn_h", h2s.RgNLineHCompound(), nrgnh) + ",";
      j += dump_bucket("out_v", h2s.OutLineVCompound(), nolv) + ",";
      j += dump_bucket("out_h", h2s.OutLineHCompound(), nolh) + ",";
      j += dump_bucket("iso_v", h2s.IsoLineVCompound(), nisov) + ",";
      j += dump_bucket("iso_h", h2s.IsoLineHCompound(), nisoh);
      j += "},\"counts\":{\"v\":" + std::to_string(nv)
        + ",\"h\":" + std::to_string(nh)
        + ",\"rg1_v\":" + std::to_string(nrg1v)
        + ",\"rg1_h\":" + std::to_string(nrg1h)
        + ",\"rgn_v\":" + std::to_string(nrgnv)
        + ",\"rgn_h\":" + std::to_string(nrgnh)
        + ",\"out_v\":" + std::to_string(nolv)
        + ",\"out_h\":" + std::to_string(nolh)
        + ",\"iso_v\":" + std::to_string(nisov)
        + ",\"iso_h\":" + std::to_string(nisoh) + "}}";
      out.case_(j);
    }
  }

  out.end();
  return 0;
}
