// Oracle for BOPAlgo_PaveFiller (OCCT 8.0.2, SetRunParallel(false)).
// Prints deterministic JSON goldens of the filled BOPDS_DS to stdout.
#include "oracle.hxx"

#include <BOPAlgo_PaveFiller.hxx>
#include <BOPDS_CommonBlock.hxx>
#include <BOPDS_Curve.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_FaceInfo.hxx>
#include <BOPDS_Interf.hxx>
#include <BOPDS_PaveBlock.hxx>
#include <BOPDS_Point.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <Geom_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <IntTools_Curve.hxx>
#include <NCollection_List.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

static const char* curve_type_name(GeomAbs_CurveType t) {
  switch (t) {
    case GeomAbs_Line: return "Line";
    case GeomAbs_Circle: return "Circle";
    case GeomAbs_Ellipse: return "Ellipse";
    case GeomAbs_Hyperbola: return "Hyperbola";
    case GeomAbs_Parabola: return "Parabola";
    case GeomAbs_BezierCurve: return "BezierCurve";
    case GeomAbs_BSplineCurve: return "BSplineCurve";
    case GeomAbs_OffsetCurve: return "OffsetCurve";
    default: return "OtherCurve";
  }
}

static void run_case(oracle::Out& out,
                     const char* name,
                     const std::vector<TopoDS_Shape>& args_vec,
                     double fuzzy = 0.0) {
  NCollection_List<TopoDS_Shape> args;
  for (const auto& s : args_vec) args.Append(s);

  BOPAlgo_PaveFiller pf;
  pf.SetRunParallel(false);
  if (fuzzy > 0.0) pf.SetFuzzyValue(fuzzy);
  pf.SetArguments(args);
  pf.Perform();

  std::ostringstream os;
  os << "{\"name\":" << oracle::str(name)
     << ",\"has_errors\":" << (pf.HasErrors() ? "true" : "false")
     << ",\"has_warnings\":" << (pf.HasWarnings() ? "true" : "false");

  if (pf.HasErrors()) {
    os << "}";
    out.case_(os.str());
    return;
  }

  BOPDS_DS& ds = *pf.PDS();
  const int nb_src = ds.NbSourceShapes();
  const int nb_all = ds.NbShapes();
  int split_edges = 0;
  for (int i = nb_src; i < nb_all; ++i) {
    if (ds.ShapeInfo(i).ShapeType() == TopAbs_EDGE) ++split_edges;
  }

  // Interferences
  auto& ivv = ds.InterfVV();
  auto& ive = ds.InterfVE();
  auto& iee = ds.InterfEE();
  auto& ivf = ds.InterfVF();
  auto& ief = ds.InterfEF();
  auto& iff = ds.InterfFF();

  std::vector<std::tuple<int, int, int>> vv_list;
  for (int i = 0; i < ivv.Length(); ++i) {
    int n1, n2; ivv(i).Indices(n1, n2);
    if (n1 > n2) std::swap(n1, n2);
    vv_list.emplace_back(n1, n2, ivv(i).IndexNew());
  }
  std::sort(vv_list.begin(), vv_list.end());

  std::vector<std::tuple<int, int, double>> ve_list;
  for (int i = 0; i < ive.Length(); ++i) {
    int n1, n2; ive(i).Indices(n1, n2);
    ve_list.emplace_back(n1, n2, ive(i).Parameter());
  }
  std::sort(ve_list.begin(), ve_list.end());

  std::vector<std::tuple<int, int, int, int>> ff_summary;
  int n_ff_curves = 0, n_ff_points = 0, n_ff_tangent = 0;
  struct CurveInfo {
    int f1, f2;
    std::string type;
    bool has_bounds;
    double first, last, tol, tang_tol;
    std::vector<double> samples;
  };
  std::vector<CurveInfo> curves;
  for (int i = 0; i < iff.Length(); ++i) {
    auto& f = iff(i);
    int n1, n2; f.Indices(n1, n2);
    if (n1 > n2) std::swap(n1, n2);
    int nc = f.Curves().Length();
    int np = f.Points().Length();
    n_ff_curves += nc;
    n_ff_points += np;
    if (f.TangentFaces()) ++n_ff_tangent;
    ff_summary.emplace_back(n1, n2, nc, np);
    for (int j = 0; j < nc; ++j) {
      const IntTools_Curve& ic = f.Curves().Value(j).Curve();
      CurveInfo ci{};
      ci.f1 = n1; ci.f2 = n2;
      ci.type = ic.Curve().IsNull() ? "Null" : curve_type_name(ic.Type());
      ci.has_bounds = ic.HasBounds();
      ci.first = 0; ci.last = 0;
      ci.tol = ic.Tolerance();
      ci.tang_tol = ic.TangentialTolerance();
      if (!ic.Curve().IsNull() && ic.HasBounds()) {
        gp_Pnt p0, p1;
        ic.Bounds(ci.first, ci.last, p0, p1);
        for (double frac : {0.25, 0.5, 0.75}) {
          double t = ci.first + frac * (ci.last - ci.first);
          gp_Pnt pm = ic.Curve()->Value(t);
          ci.samples.push_back(pm.X());
          ci.samples.push_back(pm.Y());
          ci.samples.push_back(pm.Z());
        }
      }
      curves.push_back(std::move(ci));
    }
  }
  std::sort(ff_summary.begin(), ff_summary.end());

  // PaveBlocks & CommonBlocks
  int n_pb = 0;
  std::vector<occ::handle<BOPDS_CommonBlock>> seen_cb;
  int n_cb_edge = 0, n_cb_face = 0;
  for (int i = 0; i < nb_src; ++i) {
    if (ds.ShapeInfo(i).ShapeType() == TopAbs_EDGE && ds.HasPaveBlocks(i)) {
      const auto& pbs = ds.PaveBlocks(i);
      n_pb += pbs.Extent();
      for (auto it = pbs.cbegin(); it != pbs.cend(); ++it) {
        if (ds.IsCommonBlock(*it)) {
          auto cb = ds.CommonBlock(*it);
          bool found = false;
          for (const auto& s : seen_cb) {
            if (s == cb) { found = true; break; }
          }
          if (!found) {
            seen_cb.push_back(cb);
            if (cb->PaveBlocks().Extent() > 1) ++n_cb_edge;
            if (cb->Faces().Extent() > 0) ++n_cb_face;
          }
        }
      }
    }
  }

  // Face info
  int n_fi = 0, sum_vin = 0, sum_von = 0, sum_vsc = 0;
  int sum_pbin = 0, sum_pbon = 0, sum_pbsc = 0;
  for (int i = 0; i < nb_src; ++i) {
    if (ds.ShapeInfo(i).ShapeType() == TopAbs_FACE && ds.HasFaceInfo(i)) {
      ++n_fi;
      const BOPDS_FaceInfo& fi = ds.FaceInfo(i);
      sum_vin += fi.VerticesIn().Extent();
      sum_von += fi.VerticesOn().Extent();
      sum_vsc += fi.VerticesSc().Extent();
      sum_pbin += fi.PaveBlocksIn().Extent();
      sum_pbon += fi.PaveBlocksOn().Extent();
      sum_pbsc += fi.PaveBlocksSc().Extent();
    }
  }

  os << ",\"nb_source\":" << nb_src
     << ",\"nb_shapes\":" << nb_all
     << ",\"split_edges\":" << split_edges
     << ",\"n_vv\":" << ivv.Length()
     << ",\"n_ve\":" << ive.Length()
     << ",\"n_ee\":" << iee.Length()
     << ",\"n_vf\":" << ivf.Length()
     << ",\"n_ef\":" << ief.Length()
     << ",\"n_ff\":" << iff.Length()
     << ",\"n_ff_tangent\":" << n_ff_tangent
     << ",\"n_ff_curves\":" << n_ff_curves
     << ",\"n_ff_points\":" << n_ff_points
     << ",\"n_pb\":" << n_pb
     << ",\"n_cb\":" << seen_cb.size()
     << ",\"n_cb_edge\":" << n_cb_edge
     << ",\"n_cb_face\":" << n_cb_face
     << ",\"n_fi\":" << n_fi
     << ",\"fi_verts\":[" << sum_vin << "," << sum_von << "," << sum_vsc << "]"
     << ",\"fi_pbs\":[" << sum_pbin << "," << sum_pbon << "," << sum_pbsc << "]";

  os << ",\"vv\":[";
  for (size_t i = 0; i < vv_list.size(); ++i) {
    if (i) os << ",";
    os << "[" << std::get<0>(vv_list[i]) << "," << std::get<1>(vv_list[i]) << ","
       << std::get<2>(vv_list[i]) << "]";
  }
  os << "]";

  os << ",\"ve\":[";
  for (size_t i = 0; i < ve_list.size(); ++i) {
    if (i) os << ",";
    os << "[" << std::get<0>(ve_list[i]) << "," << std::get<1>(ve_list[i]) << ","
       << oracle::num(std::get<2>(ve_list[i])) << "]";
  }
  os << "]";

  os << ",\"ff\":[";
  for (size_t i = 0; i < ff_summary.size(); ++i) {
    if (i) os << ",";
    os << "[" << std::get<0>(ff_summary[i]) << "," << std::get<1>(ff_summary[i]) << ","
       << std::get<2>(ff_summary[i]) << "," << std::get<3>(ff_summary[i]) << "]";
  }
  os << "]";

  os << ",\"curves\":[";
  for (size_t i = 0; i < curves.size(); ++i) {
    if (i) os << ",";
    const auto& c = curves[i];
    os << "{\"f1\":" << c.f1 << ",\"f2\":" << c.f2
       << ",\"type\":" << oracle::str(c.type)
       << ",\"bounded\":" << (c.has_bounds ? "true" : "false")
       << ",\"first\":" << oracle::num(c.first)
       << ",\"last\":" << oracle::num(c.last)
       << ",\"tol\":" << oracle::num(c.tol)
       << ",\"samples\":" << oracle::arr(c.samples) << "}";
  }
  os << "]}";
  out.case_(os.str());
}

int main() {
  oracle::Out out;
  out.begin("bopds_filler");

  run_case(out, "box_box_overlap", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(0.5, 0.5, 0.5), gp_Pnt(1.5, 1.5, 1.5)).Shape(),
  });

  run_case(out, "box_box_partial", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(0.5, 0, 0), gp_Pnt(1.5, 1, 1)).Shape(),
  });

  run_case(out, "cyl_through_box", {
    BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -0.5), gp_Dir(0, 0, 1)), 0.3, 2.0).Shape(),
  });

  run_case(out, "sphere_cone", {
    BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 1.0).Shape(),
    BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, -1), gp_Dir(0, 0, 1)), 1.2, 0.2, 2.0).Shape(),
  });

  run_case(out, "coincident_faces", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(1, 0, 0), gp_Pnt(2, 1, 1)).Shape(),
  });

  run_case(out, "tangent_cyl_box", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.5, 0.5, -0.5), gp_Dir(0, 0, 1)), 0.5, 2.0).Shape(),
  });

  run_case(out, "disjoint_boxes", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(5, 5, 5), gp_Pnt(6, 6, 6)).Shape(),
  });

  run_case(out, "multi_arg_three", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(0.5, 0.5, 0.5), gp_Pnt(1.5, 1.5, 1.5)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(0.25, 0.25, 0.25), gp_Pnt(1.25, 1.25, 1.25)).Shape(),
  });

  run_case(out, "fuzzy_near_touch", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(1.0 + 1e-4, 0, 0), gp_Pnt(2.0 + 1e-4, 1, 1)).Shape(),
  }, 1e-3);

  run_case(out, "box_sphere", {
    BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, 0), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 0.8).Shape(),
  });

  run_case(out, "box_rotated_cyl", {
    BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, -1), gp_Pnt(1, 1, 1)).Shape(),
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -1.5), gp_Dir(0.3, 0.4, 0.8660254037844386)), 0.4, 3.0).Shape(),
  });

  run_case(out, "far_from_origin", {
    BRepPrimAPI_MakeBox(gp_Pnt(1e6, 0, 0), gp_Pnt(1e6 + 1, 1, 1)).Shape(),
    BRepPrimAPI_MakeBox(gp_Pnt(1e6 + 0.5, 0.5, 0.5), gp_Pnt(1e6 + 1.5, 1.5, 1.5)).Shape(),
  });

  run_case(out, "err_too_few_args", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
  });

  run_case(out, "err_null_input", {
    BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape(),
    TopoDS_Shape(),
  });

  out.end();
  return 0;
}
