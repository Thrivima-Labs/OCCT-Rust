// Oracle for ShapeFix core: Root, ShapeTolerance, LeastEdgeSize, Edge, EdgeConnect,
// EdgeProjAux, WireSegment, WireVertex, EncodeRegularity.
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_Edge.hxx>
#include <ShapeAnalysis_WireVertex.hxx>
#include <ShapeExtend_WireData.hxx>
#include <ShapeFix.hxx>
#include <ShapeFix_Edge.hxx>
#include <ShapeFix_EdgeConnect.hxx>
#include <ShapeFix_EdgeProjAux.hxx>
#include <ShapeFix_Root.hxx>
#include <ShapeFix_ShapeTolerance.hxx>
#include <ShapeFix_WireSegment.hxx>
#include <ShapeFix_WireVertex.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

#include <sstream>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::Rng;
using oracle::str;

static std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 16);
  for (char c : s) {
    if (c == '\\') out += "\\\\";
    else if (c == '"') out += "\\\"";
    else if (c == '\n') out += "\\n";
    else if (c == '\r') out += "\\r";
    else out += c;
  }
  return out;
}

static std::string brep_str(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return str(json_escape(os.str()));
}

static TopoDS_Shape brep_roundtrip(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  std::istringstream is(os.str());
  TopoDS_Shape out;
  BRep_Builder b;
  BRepTools::Read(out, is, b);
  return out;
}

static std::vector<double> collect_tolerances(const TopoDS_Shape& s, TopAbs_ShapeEnum st) {
  std::vector<double> out;
  for (TopExp_Explorer ex(s, st); ex.More(); ex.Next()) {
    if (st == TopAbs_VERTEX) out.push_back(BRep_Tool::Tolerance(TopoDS::Vertex(ex.Current())));
    else if (st == TopAbs_EDGE) out.push_back(BRep_Tool::Tolerance(TopoDS::Edge(ex.Current())));
    else if (st == TopAbs_FACE) out.push_back(BRep_Tool::Tolerance(TopoDS::Face(ex.Current())));
  }
  return out;
}

struct RootAccess : public ShapeFix_Root {
  static bool TestNeedFix(int f, bool n) { return NeedFix(f, n); }
};

static void emit_root(Out& out, Rng& rng) {
  for (int i = 0; i < 60; ++i) {
    double p = (i < 4) ? (i == 0 ? Precision::Confusion() : i == 1 ? 1e-3 : i == 2 ? 0.0 : 10.0)
                       : std::pow(10.0, rng.uniform(-10.0, 2.0));
    double min_t = (i < 4) ? 1e-8 : std::pow(10.0, rng.uniform(-10.0, 1.0));
    double max_t = (i < 4) ? 1e-2 : std::pow(10.0, rng.uniform(-8.0, 3.0));
    double q = (i < 4) ? 5e-4 : std::pow(10.0, rng.uniform(-10.0, 3.0));
    int flag = (i % 3) - 1;
    bool need = (i % 2) == 0;

    occ::handle<ShapeFix_Root> r = new ShapeFix_Root();
    r->SetMinTolerance(min_t);
    r->SetMaxTolerance(max_t);
    r->SetPrecision(p);
    double lim = r->LimitTolerance(q);
    bool nf = RootAccess::TestNeedFix(flag, need);

    std::vector<double> outv = {
      r->Precision(), r->MinTolerance(), r->MaxTolerance(), lim, nf ? 1.0 : 0.0
    };
    out.case_("{\"op\":\"root\",\"in\":"
              + arr({p, min_t, max_t, q, (double)flag, need ? 1.0 : 0.0})
              + ",\"out\":" + arr(outv) + "}");
  }
}

static void emit_shape_tolerance(Out& out, Rng& rng) {
  TopoDS_Shape box = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape());
  std::string brep = brep_str(box);

  struct Case { int kind; double a; double b; int st; };
  std::vector<Case> cases = {
    {0, 1e-5, 1e-3, TopAbs_VERTEX},
    {0, 1e-5, 1e-3, TopAbs_EDGE},
    {0, 1e-5, 1e-3, TopAbs_FACE},
    {0, 1e-4, 1e-2, TopAbs_WIRE},
    {0, 1e-6, 1e-4, TopAbs_SHAPE},
    {0, -1.0, 1e-3, TopAbs_SHAPE},
    {0, 1e-2, 1e-4, TopAbs_VERTEX},
    {1, 1e-4, 0.0, TopAbs_VERTEX},
    {1, 2e-3, 0.0, TopAbs_EDGE},
    {1, 5e-4, 0.0, TopAbs_FACE},
    {1, 3e-4, 0.0, TopAbs_WIRE},
    {1, 1e-3, 0.0, TopAbs_SHAPE},
    {1, 0.0, 0.0, TopAbs_SHAPE},
  };
  for (int i = 0; i < 40; ++i) {
    int kind = i % 2;
    double a = std::pow(10.0, rng.uniform(-9.0, -1.0));
    double b = std::pow(10.0, rng.uniform(-9.0, -1.0));
    int sts[] = {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_FACE, TopAbs_WIRE, TopAbs_SHAPE};
    cases.push_back({kind, a, b, sts[i % 5]});
  }

  for (const auto& c : cases) {
    TopoDS_Shape s = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Shape());
    ShapeFix_ShapeTolerance st;
    bool ret = false;
    if (c.kind == 0) {
      ret = st.LimitTolerance(s, c.a, c.b, (TopAbs_ShapeEnum)c.st);
    } else {
      st.SetTolerance(s, c.a, (TopAbs_ShapeEnum)c.st);
    }
    auto tv = collect_tolerances(s, TopAbs_VERTEX);
    auto te = collect_tolerances(s, TopAbs_EDGE);
    auto tf = collect_tolerances(s, TopAbs_FACE);
    double vsum = 0, esum = 0, fsum = 0;
    for (double x : tv) vsum += x;
    for (double x : te) esum += x;
    for (double x : tf) fsum += x;
    out.case_("{\"op\":\"shape_tol\",\"brep\":" + brep
              + ",\"kind\":" + std::to_string(c.kind)
              + ",\"a\":" + num(c.a)
              + ",\"b\":" + num(c.b)
              + ",\"st\":" + std::to_string(c.st)
              + ",\"ret\":" + (ret ? "1" : "0")
              + ",\"tv\":" + arr({(double)tv.size(), tv.front(), tv.back(), vsum})
              + ",\"te\":" + arr({(double)te.size(), te.front(), te.back(), esum})
              + ",\"tf\":" + arr({(double)tf.size(), tf.front(), tf.back(), fsum}) + "}");
  }
}

static void emit_least_edge_size(Out& out, Rng& rng) {
  std::vector<TopoDS_Shape> shapes = {
    BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape(),
    BRepPrimAPI_MakeBox(0.01, 0.5, 10.0).Shape(),
    BRepPrimAPI_MakeCylinder(1.5, 4.0).Shape(),
    BRepPrimAPI_MakeSphere(2.0).Shape(),
    BRepPrimAPI_MakeTorus(5.0, 1.0).Shape(),
  };
  for (int i = 0; i < 30; ++i) {
    double dx = rng.uniform(0.05, 5.0);
    double dy = rng.uniform(0.05, 5.0);
    double dz = rng.uniform(0.05, 5.0);
    shapes.push_back(BRepPrimAPI_MakeBox(dx, dy, dz).Shape());
  }
  for (const auto& raw : shapes) {
    TopoDS_Shape s = brep_roundtrip(raw);
    double les = ShapeFix::LeastEdgeSize(s);
    out.case_("{\"op\":\"least_edge_size\",\"brep\":" + brep_str(s) + ",\"out\":" + num(les) + "}");
  }
}

static void emit_wire_segment(Out& out, Rng& rng) {
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 0, 0), gp_Pnt(1, 1, 0)).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, 0), gp_Pnt(0, 0, 0)).Edge();
  occ::handle<ShapeExtend_WireData> wd = new ShapeExtend_WireData;
  wd->Add(e1); wd->Add(e2); wd->Add(e3);
  ShapeFix_WireSegment seg(wd, TopAbs_FORWARD);

  for (int i = 0; i < 40; ++i) {
    int iun = (int)rng.uniform(0, 5);
    int iux = iun + (int)rng.uniform(0, 3);
    int ivn = (int)rng.uniform(0, 5);
    int ivx = ivn + (int)rng.uniform(0, 3);
    int idx = (i % 3) + 1;
    seg.SetPatchIndex(idx, iun, iux, ivn, ivx);
    int du = (int)rng.uniform(0, 3);
    int dumax = (int)rng.uniform(0, 2);
    int dvmin = (int)rng.uniform(0, 2);
    int dvmax = (int)rng.uniform(0, 2);
    seg.DefineIUMin(idx, iun + du);
    seg.DefineIUMax(idx, iux - dumax);
    seg.DefineIVMin(idx, ivn + dvmin);
    seg.DefineIVMax(idx, ivx - dvmax);
    int r1, r2, r3, r4;
    seg.GetPatchIndex(idx, r1, r2, r3, r4);
    bool ok = seg.CheckPatchIndex(idx);
    out.case_("{\"op\":\"wire_segment\",\"in\":"
              + arr({(double)idx, (double)iun, (double)iux, (double)ivn, (double)ivx,
                     (double)du, (double)dumax, (double)dvmin, (double)dvmax})
              + ",\"out\":"
              + arr({(double)r1, (double)r2, (double)r3, (double)r4, ok ? 1.0 : 0.0}) + "}");
  }
}

static void emit_wire_vertex(Out& out) {
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1.0005, 0, 0), gp_Pnt(1, 1, 0)).Edge();
  TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1, 0), gp_Pnt(0, 1, 0)).Edge();
  TopoDS_Edge e4 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 1, 0), gp_Pnt(0, 0.002, 0)).Edge();
  occ::handle<ShapeExtend_WireData> wd = new ShapeExtend_WireData;
  wd->Add(e1); wd->Add(e2); wd->Add(e3); wd->Add(e4);
  TopoDS_Wire w = TopoDS::Wire(brep_roundtrip(wd->Wire()));

  double precs[] = {1e-6, 1e-3, 1e-2};
  for (double p : precs) {
    TopoDS_Wire w_c = TopoDS::Wire(brep_roundtrip(w));
    for (TopExp_Explorer ex(w_c, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      e.Free(true);
    }
    ShapeFix_WireVertex wv;
    wv.Init(w_c, p);
    const auto& an = wv.Analyzer();
    std::vector<double> stats, stats_after;
    for (int i = 1; i <= an.NbEdges(); ++i) stats.push_back((double)an.Status(i));
    int nfix_same = 0;
    try {
      nfix_same = wv.FixSame();
    } catch (const Standard_Failure&) {
      nfix_same = -1;
    }
    for (int i = 1; i <= an.NbEdges(); ++i) stats_after.push_back((double)an.Status(i));
    out.case_("{\"op\":\"wire_vertex\",\"brep\":" + brep_str(w)
              + ",\"prec\":" + num(p)
              + ",\"nfix_same\":" + std::to_string(nfix_same)
              + ",\"stats\":" + arr(stats)
              + ",\"stats_after\":" + arr(stats_after) + "}");
  }
}

static void emit_edge_connect(Out& out, Rng& rng) {
  for (int i = 0; i < 20; ++i) {
    double g = (i == 0) ? 0.0 : rng.uniform(1e-4, 5e-2);
    TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)).Edge();
    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(1.0 + g, g * 0.5, 0), gp_Pnt(1, 1, 0)).Edge();
    TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(1, 1.0 + g * 0.25, 0), gp_Pnt(0, 0, 0)).Edge();
    BRep_Builder b;
    TopoDS_Wire w;
    b.MakeWire(w);
    b.Add(w, e1); b.Add(w, e2); b.Add(w, e3);
    w.Closed(true);
    TopoDS_Shape rt = brep_roundtrip(w);
    ShapeFix_EdgeConnect ec;
    ec.Add(rt);
    ec.Build();
    std::vector<double> vtols;
    for (TopExp_Explorer ex(rt, TopAbs_VERTEX); ex.More(); ex.Next()) {
      vtols.push_back(BRep_Tool::Tolerance(TopoDS::Vertex(ex.Current())));
    }
    double max_t = 0.0;
    for (double t : vtols) if (t > max_t) max_t = t;
    out.case_("{\"op\":\"edge_connect\",\"brep\":" + brep_str(w)
              + ",\"n_verts\":" + std::to_string(vtols.size())
              + ",\"max_tol\":" + num(max_t) + "}");
  }
}

static void emit_edge_ops(Out& out) {
  occ::handle<Geom_CylindricalSurface> cyl = new Geom_CylindricalSurface(gp_Ax3(), 2.0);
  occ::handle<Geom2d_Line> l2d = new Geom2d_Line(gp_Pnt2d(0.0, 0.0), gp_Dir2d(1.0, 0.5));
  TopoDS_Edge e_cyl = BRepBuilderAPI_MakeEdge(l2d, cyl, 0.0, 1.5).Edge();
  TopoDS_Edge e_rt = TopoDS::Edge(brep_roundtrip(e_cyl));
  {
    ShapeFix_Edge sfe;
    bool r = sfe.FixAddCurve3d(e_rt);
    ShapeAnalysis_Edge sae;
    out.case_("{\"op\":\"edge_add_c3d\",\"brep\":" + brep_str(e_cyl)
              + ",\"ret\":" + (r ? "1" : "0")
              + ",\"has_c3d\":" + (sae.HasCurve3d(e_rt) ? "1" : "0") + "}");
  }

  TopoDS_Shape box = brep_roundtrip(BRepPrimAPI_MakeBox(1.5, 2.5, 3.5).Shape());
  ShapeFix_Edge sfe;
  int n_vt = 0, n_sp = 0;
  for (TopExp_Explorer ex(box, TopAbs_EDGE); ex.More(); ex.Next()) {
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    if (sfe.FixVertexTolerance(e)) ++n_vt;
    if (sfe.FixSameParameter(e, Precision::Confusion())) ++n_sp;
  }
  out.case_("{\"op\":\"edge_box_fix\",\"brep\":" + brep_str(box)
            + ",\"n_vt\":" + std::to_string(n_vt)
            + ",\"n_sp\":" + std::to_string(n_sp) + "}");
}

static void emit_edge_proj_aux(Out& out) {
  occ::handle<Geom_Plane> pln = new Geom_Plane(gp_Ax3());
  TopoDS_Face f = BRepBuilderAPI_MakeFace(pln, -5.0, 5.0, -5.0, 5.0, Precision::Confusion()).Face();
  TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(2.0, 1.0, 0.0)).Edge();
  BRepLib::BuildCurve3d(e);
  occ::handle<Geom2d_Line> l2d = new Geom2d_Line(gp_Pnt2d(0.0, 0.0), gp_Dir2d(2.0, 1.0));
  BRep_Builder b;
  b.UpdateEdge(e, l2d, f, Precision::Confusion());
  TopoDS_Face f_rt = TopoDS::Face(brep_roundtrip(f));
  TopoDS_Edge e_rt = TopoDS::Edge(brep_roundtrip(e));
  ShapeFix_EdgeProjAux aux(f_rt, e_rt);
  aux.Compute(1e-6);
  out.case_("{\"op\":\"edge_proj_aux\",\"face\":" + brep_str(f_rt)
            + ",\"edge\":" + brep_str(e_rt)
            + ",\"first_done\":" + (aux.IsFirstDone() ? "1" : "0")
            + ",\"last_done\":" + (aux.IsLastDone() ? "1" : "0")
            + ",\"first\":" + num(aux.FirstParam())
            + ",\"last\":" + num(aux.LastParam()) + "}");
}

static void emit_encode_regularity(Out& out) {
  TopoDS_Shape box = brep_roundtrip(BRepPrimAPI_MakeBox(2.0, 2.0, 2.0).Shape());
  ShapeFix::EncodeRegularity(box, 1e-4);
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> mapEF;
  TopExp::MapShapesAndAncestors(box, TopAbs_EDGE, TopAbs_FACE, mapEF);
  int n_c0 = 0, n_g1 = 0, n_other = 0;
  for (TopExp_Explorer ex(box, TopAbs_EDGE); ex.More(); ex.Next()) {
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    if (mapEF.Contains(e) && mapEF.FindFromKey(e).Extent() >= 2) {
      auto it = mapEF.FindFromKey(e).cbegin();
      TopoDS_Face f1 = TopoDS::Face(*it);
      ++it;
      TopoDS_Face f2 = TopoDS::Face(*it);
      GeomAbs_Shape c = BRep_Tool::Continuity(e, f1, f2);
      if (c == GeomAbs_C0) ++n_c0;
      else if (c == GeomAbs_G1) ++n_g1;
      else ++n_other;
    }
  }
  out.case_("{\"op\":\"encode_regularity\",\"brep\":" + brep_str(box)
            + ",\"n_c0\":" + std::to_string(n_c0)
            + ",\"n_g1\":" + std::to_string(n_g1)
            + ",\"n_other\":" + std::to_string(n_other) + "}");
}

int main() {
  Rng rng(0x5F1C0001ULL);
  Out out;
  out.begin("shapefix_core");
  emit_root(out, rng);
  emit_shape_tolerance(out, rng);
  emit_least_edge_size(out, rng);
  emit_wire_segment(out, rng);
  emit_wire_vertex(out);
  emit_edge_connect(out, rng);
  emit_edge_ops(out);
  emit_edge_proj_aux(out);
  emit_encode_regularity(out);
  out.end();
  return 0;
}
