// Oracle for BOPDS, BOPTools, and BOPAlgo_Tools unit operations (OCCT 8.0.2).
// Prints deterministic JSON goldens to stdout using %.17g round-tripping.
#include "oracle.hxx"

#include <Bnd_Box.hxx>
#include <BOPAlgo_Tools.hxx>
#include <BOPDS_CommonBlock.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_IndexRange.hxx>
#include <BOPDS_Iterator.hxx>
#include <BOPDS_IteratorSI.hxx>
#include <BOPDS_Pair.hxx>
#include <BOPDS_Pave.hxx>
#include <BOPDS_PaveBlock.hxx>
#include <BOPDS_SubIterator.hxx>
#include <BOPTools_AlgoTools.hxx>
#include <BOPTools_AlgoTools2D.hxx>
#include <BOPTools_AlgoTools3D.hxx>
#include <BOPTools_Set.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <Geom_Plane.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <IntTools_Context.hxx>
#include <IntTools_Range.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <sstream>
#include <vector>

static std::string box_json(const Bnd_Box& b) {
  if (b.IsVoid()) return "null";
  double x0, y0, z0, x1, y1, z1;
  b.Get(x0, y0, z0, x1, y1, z1);
  std::ostringstream os;
  os << "{\"min\":" << oracle::arr({x0, y0, z0})
     << ",\"max\":" << oracle::arr({x1, y1, z1})
     << ",\"gap\":" << oracle::num(b.GetGap()) << "}";
  return os.str();
}

static std::vector<std::pair<int, int>> collect_iter_pairs(BOPDS_Iterator& it,
                                                           TopAbs_ShapeEnum t1,
                                                           TopAbs_ShapeEnum t2) {
  std::vector<std::pair<int, int>> out;
  it.Initialize(t1, t2);
  for (; it.More(); it.Next()) {
    int n1 = 0, n2 = 0;
    it.Value(n1, n2);
    out.emplace_back(n1, n2);
  }
  std::sort(out.begin(), out.end());
  return out;
}

static std::string pairs_json(const std::vector<std::pair<int, int>>& ps) {
  std::ostringstream os;
  os << "[";
  for (size_t i = 0; i < ps.size(); ++i) {
    if (i) os << ",";
    os << "[" << ps[i].first << "," << ps[i].second << "]";
  }
  os << "]";
  return os.str();
}

int main() {
  oracle::Out out;
  out.begin("bopds_core");

  // 1. IndexRange
  {
    BOPDS_IndexRange r;
    r.SetIndices(3, 7);
    std::ostringstream os;
    os << "{\"name\":\"index_range\""
       << ",\"first\":" << r.First()
       << ",\"last\":" << r.Last()
       << ",\"contains\":[";
    for (int i = 2; i <= 8; ++i) {
      if (i > 2) os << ",";
      os << (r.Contains(i) ? "true" : "false");
    }
    os << "],\"nb\":" << r.Last() - r.First() + 1 << "}";
    out.case_(os.str());
  }

  // 2. Pair (ordered operator< vs unordered operator==)
  {
    BOPDS_Pair p1(2, 5), p2(5, 2), p3(2, 6);
    std::ostringstream os;
    os << "{\"name\":\"pair\""
       << ",\"eq_12\":" << (p1.IsEqual(p2) ? "true" : "false")
       << ",\"eq_13\":" << (p1.IsEqual(p3) ? "true" : "false")
       << ",\"lt_12\":" << ((p1 < p2) ? "true" : "false")
       << ",\"lt_21\":" << ((p2 < p1) ? "true" : "false")
       << ",\"lt_13\":" << ((p1 < p3) ? "true" : "false") << "}";
    out.case_(os.str());
  }

  // 3. Pave (IsLess compares param only; IsEqual compares both)
  {
    BOPDS_Pave a, b, c;
    a.SetIndex(1); a.SetParameter(0.5);
    b.SetIndex(2); b.SetParameter(0.5);
    c.SetIndex(1); c.SetParameter(0.75);
    std::ostringstream os;
    os << "{\"name\":\"pave\""
       << ",\"less_ab\":" << (a.IsLess(b) ? "true" : "false")
       << ",\"less_ac\":" << (a.IsLess(c) ? "true" : "false")
       << ",\"eq_ab\":" << (a.IsEqual(b) ? "true" : "false")
       << ",\"eq_aa\":" << (a.IsEqual(a) ? "true" : "false") << "}";
    out.case_(os.str());
  }

  // 4. PaveBlock & CommonBlock
  {
    occ::handle<BOPDS_PaveBlock> pb = new BOPDS_PaveBlock();
    BOPDS_Pave pv1, pv2, pv3;
    pv1.SetIndex(10); pv1.SetParameter(0.0);
    pv2.SetIndex(20); pv2.SetParameter(1.0);
    pv3.SetIndex(30); pv3.SetParameter(0.5);
    pb->SetPave1(pv1);
    pb->SetPave2(pv2);
    pb->SetOriginalEdge(5);
    pb->SetEdge(12);
    pb->AppendExtPave(pv3);
    NCollection_List<occ::handle<BOPDS_PaveBlock>> lpb;
    pb->Update(lpb, true);
    int ci05 = -1, ci02 = -1;
    bool has05 = pb->ContainsParameter(0.5, 1e-7, ci05);
    bool has02 = pb->ContainsParameter(0.2, 1e-7, ci02);

    BOPDS_CommonBlock cb;
    cb.AddPaveBlock(pb);
    cb.AddFace(7);
    cb.SetTolerance(1.5e-5);
    std::ostringstream os;
    double rf = 0, rl = 0;
    pb->Range(rf, rl);
    os << "{\"name\":\"pave_common_block\""
       << ",\"range\":" << oracle::arr({rf, rl})
       << ",\"nb_split\":" << lpb.Extent()
       << ",\"has_edge\":" << (pb->HasEdge() ? "true" : "false")
       << ",\"contains_05\":" << (has05 ? ci05 : -1)
       << ",\"contains_02\":" << (has02 ? ci02 : -1)
       << ",\"cb_nb_pb\":" << cb.PaveBlocks().Extent()
       << ",\"cb_nb_f\":" << cb.Faces().Extent()
       << ",\"cb_tol\":" << oracle::num(cb.Tolerance())
       << ",\"cb_contains_7\":" << (cb.Contains(7) ? "true" : "false")
       << ",\"cb_contains_8\":" << (cb.Contains(8) ? "true" : "false") << "}";
    out.case_(os.str());
  }

  // 5. DS::Init + Iterator + IteratorSI on two overlapping boxes
  {
    TopoDS_Shape b1 = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape();
    TopoDS_Shape b2 = BRepPrimAPI_MakeBox(gp_Pnt(0.5, 0.5, 0.5), gp_Pnt(1.5, 1.5, 1.5)).Shape();
    NCollection_List<TopoDS_Shape> args;
    args.Append(b1);
    args.Append(b2);
    BOPDS_DS ds;
    ds.SetArguments(args);
    ds.Init(Precision::Confusion());

    int n_v = 0, n_e = 0, n_f = 0, n_sh = 0, n_sol = 0;
    for (int i = 0; i < ds.NbSourceShapes(); ++i) {
      switch (ds.ShapeInfo(i).ShapeType()) {
        case TopAbs_VERTEX: ++n_v; break;
        case TopAbs_EDGE: ++n_e; break;
        case TopAbs_FACE: ++n_f; break;
        case TopAbs_SHELL: ++n_sh; break;
        case TopAbs_SOLID: ++n_sol; break;
        default: break;
      }
    }

    BOPDS_Iterator it;
    it.SetDS(&ds);
    it.Prepare(new IntTools_Context(), false, 0.0);
    auto p_vv = collect_iter_pairs(it, TopAbs_VERTEX, TopAbs_VERTEX);
    auto p_ve = collect_iter_pairs(it, TopAbs_VERTEX, TopAbs_EDGE);
    auto p_ee = collect_iter_pairs(it, TopAbs_EDGE, TopAbs_EDGE);
    auto p_vf = collect_iter_pairs(it, TopAbs_VERTEX, TopAbs_FACE);
    auto p_ef = collect_iter_pairs(it, TopAbs_EDGE, TopAbs_FACE);
    auto p_ff = collect_iter_pairs(it, TopAbs_FACE, TopAbs_FACE);

    NCollection_List<TopoDS_Shape> si_args;
    si_args.Append(b1);
    BOPDS_DS ds_si;
    ds_si.SetArguments(si_args);
    ds_si.Init(Precision::Confusion());
    BOPDS_IteratorSI itsi;
    itsi.SetDS(&ds_si);
    itsi.Prepare(new IntTools_Context(), false, 0.0);
    auto si_ff = collect_iter_pairs(itsi, TopAbs_FACE, TopAbs_FACE);
    auto si_ee = collect_iter_pairs(itsi, TopAbs_EDGE, TopAbs_EDGE);

    std::ostringstream os;
    os << "{\"name\":\"ds_init_iter_boxes\""
       << ",\"nb_source\":" << ds.NbSourceShapes()
       << ",\"nb_ranges\":" << ds.NbRanges()
       << ",\"counts\":[" << n_sol << "," << n_sh << "," << n_f << "," << n_e << "," << n_v << "]"
       << ",\"box0\":" << box_json(ds.ShapeInfo(0).Box())
       << ",\"n_vv\":" << p_vv.size()
       << ",\"n_ve\":" << p_ve.size()
       << ",\"n_ee\":" << p_ee.size()
       << ",\"n_vf\":" << p_vf.size()
       << ",\"n_ef\":" << p_ef.size()
       << ",\"n_ff\":" << p_ff.size()
       << ",\"si_n_ff\":" << si_ff.size()
       << ",\"si_n_ee\":" << si_ee.size()
       << ",\"ff_pairs\":" << pairs_json(p_ff) << "}";
    out.case_(os.str());
  }

  // 6. BOPTools_AlgoTools unit ops
  {
    TopoDS_Vertex v1 = BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 0)).Vertex();
    TopoDS_Vertex v2 = BRepBuilderAPI_MakeVertex(gp_Pnt(1e-8, 0, 0)).Vertex();
    TopoDS_Vertex v3 = BRepBuilderAPI_MakeVertex(gp_Pnt(0.1, 0, 0)).Vertex();
    TopoDS_Vertex v4 = BRepBuilderAPI_MakeVertex(gp_Pnt(1.0, 2.0, 3.0)).Vertex();

    NCollection_List<TopoDS_Shape> lv;
    lv.Append(v1);
    lv.Append(v2);
    TopoDS_Vertex vnew;
    BOPTools_AlgoTools::MakeVertex(lv, vnew);
    gp_Pnt pn = BRep_Tool::Pnt(vnew);

    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(2, 0, 0)).Edge();
    gp_Pnt pe;
    BOPTools_AlgoTools::PointOnEdge(e, 0.75, pe);

    TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, -1, 0), gp_Pnt(0, 1, 0)).Edge();
    IntTools_Range sr_in(0.0, 2.0), sr_out;
    BOPTools_AlgoTools::CorrectRange(e, e2, sr_in, sr_out);

    TopoDS_Edge e_micro = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(1e-9, 0, 0)).Edge();
    TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape();
    TopExp_Explorer exp_sh(box, TopAbs_SHELL);
    TopoDS_Shell sh = TopoDS::Shell(exp_sh.Current());
    TopoDS_Solid sol = TopoDS::Solid(box);
    TopoDS_Solid sol_rev = TopoDS::Solid(box.Reversed());

    std::ostringstream os;
    os << "{\"name\":\"algo_tools_unit\""
       << ",\"dtol\":" << oracle::num(BOPTools_AlgoTools::DTolerance())
       << ",\"vv_close\":" << BOPTools_AlgoTools::ComputeVV(v1, v2, 0.0)
       << ",\"vv_far\":" << BOPTools_AlgoTools::ComputeVV(v1, v3, 0.0)
       << ",\"vv_fuzzy\":" << BOPTools_AlgoTools::ComputeVV(v1, v3, 0.2)
       << ",\"make_v_pnt\":" << oracle::arr({pn.X(), pn.Y(), pn.Z()})
       << ",\"make_v_tol\":" << oracle::num(BRep_Tool::Tolerance(vnew))
       << ",\"pnt_on_edge\":" << oracle::arr({pe.X(), pe.Y(), pe.Z()})
       << ",\"correct_range_ee\":" << oracle::arr({sr_out.First(), sr_out.Last()})
       << ",\"is_micro_normal\":" << (BOPTools_AlgoTools::IsMicroEdge(e, new IntTools_Context(), false) ? "true" : "false")
       << ",\"is_micro_tiny\":" << (BOPTools_AlgoTools::IsMicroEdge(e_micro, new IntTools_Context(), false) ? "true" : "false")
       << ",\"is_open_box_shell\":" << (BOPTools_AlgoTools::IsOpenShell(sh) ? "true" : "false")
       << ",\"is_inv_box\":" << (BOPTools_AlgoTools::IsInvertedSolid(sol) ? "true" : "false")
       << ",\"is_inv_box_rev\":" << (BOPTools_AlgoTools::IsInvertedSolid(sol_rev) ? "true" : "false") << "}";
    out.case_(os.str());
  }

  // 7. BOPTools_AlgoTools2D & AlgoTools3D (incl. line 431 quirk!)
  {
    double t_mid = BOPTools_AlgoTools2D::IntermediatePoint(0.0, 1.0);
    double t_mid2 = BOPTools_AlgoTools2D::IntermediatePoint(-2.5, 4.75);

    TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(1, 1, 1)).Shape();
    TopExp_Explorer exp_f(box, TopAbs_FACE);
    TopoDS_Face f = TopoDS::Face(exp_f.Current());
    TopExp_Explorer exp_e(f, TopAbs_EDGE);
    TopoDS_Edge e = TopoDS::Edge(exp_e.Current());
    bool has_pc = BOPTools_AlgoTools2D::HasCurveOnSurface(e, f);
    bool is_u = false, is_v = false;
    BOPTools_AlgoTools2D::IsEdgeIsoline(e, f, is_u, is_v);

    occ::handle<Geom_Surface> pln = new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    gp_Dir dns;
    bool got_n = BOPTools_AlgoTools3D::GetNormalToSurface(pln, 0.5, 0.5, dns);
    occ::handle<Geom_Surface> cyl = new Geom_CylindricalSurface(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0);
    gp_Dir dns_c;
    bool got_nc = BOPTools_AlgoTools3D::GetNormalToSurface(cyl, 0.3, 1.0, dns_c);

    gp_Dir d1(1, 0, 0), d2(0, 1, 0), d3(0, 0, 1);
    int sf_pos = BOPTools_AlgoTools3D::SenseFlag(d1, d2);
    int sf_neg = BOPTools_AlgoTools3D::SenseFlag(d1, gp_Dir(-1, 0, 0));
    int sf_zero = BOPTools_AlgoTools3D::SenseFlag(d1, d1);

    std::ostringstream os;
    os << "{\"name\":\"algo_tools_2d_3d\""
       << ",\"mid_01\":" << oracle::num(t_mid)
       << ",\"mid_25_475\":" << oracle::num(t_mid2)
       << ",\"has_pcurve\":" << (has_pc ? "true" : "false")
       << ",\"is_iso\":[" << (is_u ? "true" : "false") << "," << (is_v ? "true" : "false") << "]"
       << ",\"get_normal_pln\":" << (got_n ? "true" : "false")
       << ",\"get_normal_cyl\":" << (got_nc ? "true" : "false")
       << ",\"sense_flags\":[" << sf_pos << "," << sf_neg << "," << sf_zero << "]"
       << ",\"d3_unused\":" << oracle::num(d3.Z()) << "}";
    out.case_(os.str());
  }

  // 8. BOPAlgo_Tools::IntersectVertices & TrsfToPoint
  {
    NCollection_IndexedDataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> mv;
    mv.Add(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 0)).Vertex(), 0.01);
    mv.Add(BRepBuilderAPI_MakeVertex(gp_Pnt(0.015, 0, 0)).Vertex(), 0.01);
    mv.Add(BRepBuilderAPI_MakeVertex(gp_Pnt(10, 0, 0)).Vertex(), 0.01);
    NCollection_List<NCollection_List<TopoDS_Shape>> chains;
    BOPAlgo_Tools::IntersectVertices(mv, 0.0, chains);
    std::vector<int> chain_sizes;
    for (auto it = chains.cbegin(); it != chains.cend(); ++it) {
      chain_sizes.push_back(it->Extent());
    }
    std::sort(chain_sizes.begin(), chain_sizes.end());

    Bnd_Box b1, b2;
    b1.Update(1e6, 0, 0, 1e6 + 1, 1, 1);
    b2.Update(1e6 + 0.5, 0, 0, 1e6 + 1.5, 1, 1);
    gp_Trsf trsf;
    bool moved = BOPAlgo_Tools::TrsfToPoint(b1, b2, trsf, gp_Pnt(0, 0, 0));
    gp_XYZ t = trsf.TranslationPart();

    std::ostringstream os;
    os << "{\"name\":\"bopalgo_tools_unit\""
       << ",\"n_chains\":" << chains.Extent()
       << ",\"chain_sizes\":[";
    for (size_t i = 0; i < chain_sizes.size(); ++i) {
      if (i) os << ",";
      os << chain_sizes[i];
    }
    os << "],\"trsf_moved\":" << (moved ? "true" : "false")
       << ",\"trsf_xyz\":" << oracle::arr({t.X(), t.Y(), t.Z()}) << "}";
    out.case_(os.str());
  }

  out.end();
  return 0;
}
