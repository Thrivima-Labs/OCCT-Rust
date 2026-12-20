// Oracle for HLRBRep_PolyAlgo + HLRBRep_PolyHLRToShape against OCCT 8.0.2.
// Also exports each shape's OCCT triangulation once so Rust can verify both raw-triangulation
// bit-identity and end-to-end occt-mesh projections.
#include "oracle.hxx"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <CSLib.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRBRep_PolyAlgo.hxx>
#include <HLRBRep_PolyHLRToShape.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <string>
#include <utility>
#include <vector>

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

static std::string dump_poly_bucket(const char* name, TopoDS_Shape s, int& out_count) {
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
      if (!first) j += ",";
      first = false;
      j += oracle::arr({p1.X(), p1.Y(), p2.X(), p2.Y()});
      ++out_count;
    }
  }
  j += "]";
  return j;
}

static std::string dump_raw_mesh(const char* sname, const TopoDS_Shape& shape) {
  TopTools_IndexedMapOfShape fmap, emap;
  TopExp::MapShapes(shape, TopAbs_FACE, fmap);
  TopExp::MapShapes(shape, TopAbs_EDGE, emap);
  TopTools_IndexedDataMapOfShapeListOfShape ef_map;
  TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, ef_map);

  std::string j = "{\"kind\":\"mesh\",\"shape\":" + oracle::str(sname) + ",\"faces\":[";
  bool first_f = true;
  for (int fi = 1; fi <= fmap.Extent(); ++fi) {
    const TopoDS_Face& f = TopoDS::Face(fmap(fi));
    TopLoc_Location loc;
    occ::handle<Poly_Triangulation> tri = BRep_Tool::Triangulation(f, loc);
    if (tri.IsNull()) continue;
    if (!first_f) j += ",";
    first_f = false;
    BRepAdaptor_Surface bas(f, false);
    bool planar = bas.GetType() == GeomAbs_Plane;
    gp_Trsf tr = loc.Transformation();
    j += "{\"planar\":" + std::string(planar ? "true" : "false");
    j += ",\"rev\":" + std::string(f.Orientation() == TopAbs_REVERSED ? "true" : "false");
    j += ",\"nodes\":[";
    for (int i = 1; i <= tri->NbNodes(); ++i) {
      if (i > 1) j += ",";
      gp_Pnt p = tri->Node(i).Transformed(tr);
      j += oracle::arr({p.X(), p.Y(), p.Z()});
    }
    j += "],\"normals\":[";
    if (!planar && tri->HasUVNodes()) {
      for (int i = 1; i <= tri->NbNodes(); ++i) {
        if (i > 1) j += ",";
        gp_Pnt2d uv = tri->UVNode(i);
        gp_Pnt p;
        gp_Vec d1u, d1v;
        bas.D1(uv.X(), uv.Y(), p, d1u, d1v);
        gp_Dir norm;
        CSLib_DerivativeStatus st;
        CSLib::Normal(d1u, d1v, Precision::Angular(), st, norm);
        if (st == CSLib_Done) {
          norm.Transform(tr);
          j += oracle::arr({norm.X(), norm.Y(), norm.Z()});
        } else {
          j += "[0,0,0]";
        }
      }
    }
    j += "],\"tris\":[";
    for (int i = 1; i <= tri->NbTriangles(); ++i) {
      if (i > 1) j += ",";
      int n1, n2, n3;
      tri->Triangle(i).Get(n1, n2, n3);
      j += "[" + std::to_string(n1) + "," + std::to_string(n2) + "," + std::to_string(n3) + "]";
    }
    j += "]}";
  }
  j += "],\"edges\":[";
  bool first_e = true;
  for (int ei = 1; ei <= emap.Extent(); ++ei) {
    const TopoDS_Edge& e = TopoDS::Edge(emap(ei));
    if (BRep_Tool::Degenerated(e)) continue;
    if (!ef_map.Contains(e)) continue;
    const TopTools_ListOfShape& fl = ef_map.FindFromKey(e);
    if (fl.IsEmpty()) continue;
    const TopoDS_Face& f1 = TopoDS::Face(fl.First());
    TopLoc_Location loc1;
    occ::handle<Poly_Triangulation> t1 = BRep_Tool::Triangulation(f1, loc1);
    if (t1.IsNull()) continue;
    occ::handle<Poly_PolygonOnTriangulation> p1 = BRep_Tool::PolygonOnTriangulation(e, t1, loc1);
    if (p1.IsNull() || p1->NbNodes() < 2) continue;
    int f1_idx = fmap.FindIndex(f1);
    bool reg1 = false, regn = false;
    if (fl.Extent() >= 2) {
      const TopoDS_Face& f2 = TopoDS::Face(fl.Last());
      GeomAbs_Shape cont = BRep_Tool::Continuity(e, f1, f2);
      reg1 = cont >= GeomAbs_G1;
      regn = cont >= GeomAbs_G2;
    }
    if (!first_e) j += ",";
    first_e = false;
    j += "{\"f\":" + std::to_string(f1_idx);
    j += ",\"reg1\":" + std::string(reg1 ? "true" : "false");
    j += ",\"regn\":" + std::string(regn ? "true" : "false");
    j += ",\"nodes\":[";
    for (int i = 1; i <= p1->NbNodes(); ++i) {
      if (i > 1) j += ",";
      j += std::to_string(p1->Node(i));
    }
    j += "]";
    if (fl.Extent() >= 2) {
      const TopoDS_Face& f2 = TopoDS::Face(fl.Last());
      TopLoc_Location loc2;
      occ::handle<Poly_Triangulation> t2 = BRep_Tool::Triangulation(f2, loc2);
      occ::handle<Poly_PolygonOnTriangulation> p2 = t2.IsNull() ? occ::handle<Poly_PolygonOnTriangulation>() : BRep_Tool::PolygonOnTriangulation(e, t2, loc2);
      if (!p2.IsNull() && p2->NbNodes() >= 2) {
        j += ",\"f2\":" + std::to_string(fmap.FindIndex(f2));
        j += ",\"nodes2\":[";
        for (int i = 1; i <= p2->NbNodes(); ++i) {
          if (i > 1) j += ",";
          j += std::to_string(p2->Node(i));
        }
        j += "]";
      }
    }
    j += "}";
  }
  j += "]}";
  return j;
}

int main() {
  oracle::Out out;
  out.begin("hlr_poly");

  std::vector<std::pair<const char*, TopoDS_Shape>> shapes = {
      {"box", BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape()},
      {"cylinder", BRepPrimAPI_MakeCylinder(5.0, 15.0).Shape()},
      {"cone", BRepPrimAPI_MakeCone(6.0, 2.0, 12.0).Shape()},
      {"sphere", BRepPrimAPI_MakeSphere(8.0).Shape()},
      {"torus", BRepPrimAPI_MakeTorus(10.0, 3.0).Shape()},
      {"prism", make_prism()},
      {"compound", make_compound()},
  };

  for (auto& [sname, shape] : shapes) {
    BRepMesh_IncrementalMesh(shape, 0.5);
    out.case_(dump_raw_mesh(sname, shape));
  }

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
      occ::handle<HLRBRep_PolyAlgo> hlr = new HLRBRep_PolyAlgo();
      hlr->Load(shape);
      hlr->Projector(v.proj);
      hlr->Update();

      HLRBRep_PolyHLRToShape h2s;
      h2s.Update(hlr);
      int nv = 0, nh = 0, nrg1v = 0, nrg1h = 0, nrgnv = 0, nrgnh = 0, nolv = 0, nolh = 0;
      std::string j = "{\"kind\":\"proj\",\"shape\":" + oracle::str(sname) + ",\"view\":" + oracle::str(v.name);
      j += ",\"buckets\":{";
      j += dump_poly_bucket("v", h2s.VCompound(), nv) + ",";
      j += dump_poly_bucket("h", h2s.HCompound(), nh) + ",";
      j += dump_poly_bucket("rg1_v", h2s.Rg1LineVCompound(), nrg1v) + ",";
      j += dump_poly_bucket("rg1_h", h2s.Rg1LineHCompound(), nrg1h) + ",";
      j += dump_poly_bucket("rgn_v", h2s.RgNLineVCompound(), nrgnv) + ",";
      j += dump_poly_bucket("rgn_h", h2s.RgNLineHCompound(), nrgnh) + ",";
      j += dump_poly_bucket("out_v", h2s.OutLineVCompound(), nolv) + ",";
      j += dump_poly_bucket("out_h", h2s.OutLineHCompound(), nolh);
      j += "},\"counts\":{\"v\":" + std::to_string(nv)
        + ",\"h\":" + std::to_string(nh)
        + ",\"rg1_v\":" + std::to_string(nrg1v)
        + ",\"rg1_h\":" + std::to_string(nrg1h)
        + ",\"rgn_v\":" + std::to_string(nrgnv)
        + ",\"rgn_h\":" + std::to_string(nrgnh)
        + ",\"out_v\":" + std::to_string(nolv)
        + ",\"out_h\":" + std::to_string(nolh) + "}}";
      out.case_(j);
    }
  }

  out.end();
  return 0;
}
