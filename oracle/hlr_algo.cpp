// Oracle for HLRAlgo & Intrv against OCCT 8.0.2.
#include "oracle.hxx"

#include <HLRAlgo.hxx>
#include <HLRAlgo_Coincidence.hxx>
#include <HLRAlgo_EdgeIterator.hxx>
#include <HLRAlgo_EdgeStatus.hxx>
#include <HLRAlgo_EdgesBlock.hxx>
#include <HLRAlgo_Interference.hxx>
#include <HLRAlgo_Intersection.hxx>
#include <HLRAlgo_PolyAlgo.hxx>
#include <HLRAlgo_PolyData.hxx>
#include <HLRAlgo_PolyHidingData.hxx>
#include <HLRAlgo_PolyShellData.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRAlgo_TriangleData.hxx>
#include <Intrv_Interval.hxx>
#include <Intrv_Intervals.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#include <cmath>
#include <string>
#include <vector>

static std::string proj_case(const char* name, const HLRAlgo_Projector& pr, const std::vector<gp_Pnt>& pts) {
  gp_Vec2d d1, d2, d3;
  pr.Directions(d1, d2, d3);
  std::string s = "{\"kind\":\"projector\",\"name\":" + oracle::str(name);
  s += ",\"persp\":" + std::string(pr.Perspective() ? "true" : "false");
  s += ",\"d1\":" + oracle::arr({d1.X(), d1.Y()});
  s += ",\"d2\":" + oracle::arr({d2.X(), d2.Y()});
  s += ",\"d3\":" + oracle::arr({d3.X(), d3.Y()});
  s += ",\"pts\":[";
  for (size_t i = 0; i < pts.size(); ++i) {
    if (i) s += ",";
    const gp_Pnt& p = pts[i];
    gp_Pnt2d p2;
    pr.Project(p, p2);
    double x = 0, y = 0, z = 0;
    pr.Project(p, x, y, z);
    gp_Vec v(1.5, -0.7, 2.3);
    gp_Pnt2d p2d1;
    gp_Vec2d vd1;
    pr.Project(p, v, p2d1, vd1);
    gp_Lin ray = pr.Shoot(p2.X(), p2.Y());
    s += "{\"p2\":" + oracle::arr({p2.X(), p2.Y()});
    s += ",\"xyz\":" + oracle::arr({x, y, z});
    s += ",\"d1p\":" + oracle::arr({p2d1.X(), p2d1.Y()});
    s += ",\"d1v\":" + oracle::arr({vd1.X(), vd1.Y()});
    s += ",\"shoot_loc\":" + oracle::arr({ray.Location().X(), ray.Location().Y(), ray.Location().Z()});
    s += ",\"shoot_dir\":" + oracle::arr({ray.Direction().X(), ray.Direction().Y(), ray.Direction().Z()});
    s += "}";
  }
  s += "]}";
  return s;
}

static std::string minmax_case() {
  double tot_min[16], tot_max[16];
  HLRAlgo::InitMinMax(1.0e50, tot_min, tot_max);

  oracle::Rng rng(0x123456789ABCDEF0ULL);
  for (int i = 0; i < 12; ++i) {
    double x = rng.uniform(-10.0, 10.0);
    double y = rng.uniform(-10.0, 10.0);
    double z = rng.uniform(-10.0, 10.0);
    HLRAlgo::UpdateMinMax(x, y, z, tot_min, tot_max);
  }
  HLRAlgo::EnlargeMinMax(0.05, tot_min, tot_max);

  HLRAlgo_EdgesBlock::MinMaxIndices i_min, i_max, enc, dec_min, dec_max;
  for (int i = 0; i < 8; ++i) {
    i_min.Min[i] = static_cast<int>(std::floor(tot_min[i] * 100.0));
    i_min.Max[i] = static_cast<int>(std::floor(tot_min[i + 8] * 100.0));
    i_max.Min[i] = static_cast<int>(std::ceil(tot_max[i] * 100.0));
    i_max.Max[i] = static_cast<int>(std::ceil(tot_max[i + 8] * 100.0));
  }
  HLRAlgo::EncodeMinMax(i_min, i_max, enc);
  HLRAlgo::DecodeMinMax(enc, dec_min, dec_max);
  double sz = HLRAlgo::SizeBox(i_min, i_max);

  std::vector<double> vmin(tot_min, tot_min + 16), vmax(tot_max, tot_max + 16);
  std::vector<double> dmin, dmax;
  for (int i = 0; i < 8; ++i) dmin.push_back(static_cast<double>(dec_min.Min[i]));
  for (int i = 0; i < 8; ++i) dmin.push_back(static_cast<double>(dec_min.Max[i]));
  for (int i = 0; i < 8; ++i) dmax.push_back(static_cast<double>(dec_max.Min[i]));
  for (int i = 0; i < 8; ++i) dmax.push_back(static_cast<double>(dec_max.Max[i]));
  std::string s = "{\"kind\":\"minmax\"";
  s += ",\"tot_min\":" + oracle::arr(vmin);
  s += ",\"tot_max\":" + oracle::arr(vmax);
  s += ",\"dec_min\":" + oracle::arr(dmin);
  s += ",\"dec_max\":" + oracle::arr(dmax);
  s += ",\"size\":" + oracle::num(sz);
  s += "}";
  return s;
}

static std::string intrv_case() {
  Intrv_Intervals a(Intrv_Interval(0.0, 10.0));
  a.Subtract(Intrv_Interval(2.0, 3.5));
  a.Subtract(Intrv_Interval(6.0, 8.0));
  a.Intersect(Intrv_Interval(1.0, 9.0));

  std::string s = "{\"kind\":\"intrv\",\"intervals\":[";
  for (int i = 1; i <= a.NbIntervals(); ++i) {
    if (i > 1) s += ",";
    const Intrv_Interval& iv = a.Value(i);
    s += oracle::arr({iv.Start(), iv.End()});
  }
  s += "]}";
  return s;
}

static std::string edge_status_case() {
  HLRAlgo_EdgeStatus es;
  es.Initialize(0.0, 1.0e-7f, 1.0, 1.0e-7f);
  es.Hide(0.1, 1.0e-7f, 0.3, 1.0e-7f, false, false);
  es.Hide(0.25, 1.0e-7f, 0.5, 1.0e-7f, false, false);
  es.Hide(0.7, 1.0e-7f, 0.9, 1.0e-7f, false, false);

  HLRAlgo_EdgeIterator it;
  std::vector<double> vis, hid;
  for (it.InitVisible(es); it.MoreVisible(); it.NextVisible()) {
    double p1, p2;
    float t1, t2;
    it.Visible(p1, t1, p2, t2);
    vis.push_back(p1);
    vis.push_back(p2);
  }
  for (it.InitHidden(es); it.MoreHidden(); it.NextHidden()) {
    double p1, p2;
    float t1, t2;
    it.Hidden(p1, t1, p2, t2);
    hid.push_back(p1);
    hid.push_back(p2);
  }
  std::string s = "{\"kind\":\"edge_status\"";
  s += ",\"all_vis\":" + std::string(es.AllVisible() ? "true" : "false");
  s += ",\"all_hid\":" + std::string(es.AllHidden() ? "true" : "false");
  s += ",\"vis\":" + oracle::arr(vis);
  s += ",\"hid\":" + oracle::arr(hid);
  s += "}";
  return s;
}

int main() {
  oracle::Out out;
  out.begin("hlr_algo");

  oracle::Rng rng(0xCAFEBABE12340001ULL);
  std::vector<gp_Pnt> pts;
  for (int i = 0; i < 6; ++i) {
    double px = rng.uniform(-10.0, 10.0);
    double py = rng.uniform(-10.0, 10.0);
    double pz = rng.uniform(-10.0, 10.0);
    pts.emplace_back(px, py, pz);
  }

  gp_Ax2 front(gp_Pnt(0, 0, 0), gp_Dir(0, -1, 0), gp_Dir(1, 0, 0));
  gp_Ax2 top(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
  gp_Ax2 iso(gp_Pnt(0, 0, 0), gp_Dir(1, 1, 1));
  gp_Ax2 obl(gp_Pnt(1.5, -2.0, 0.5), gp_Dir(1.3, -2.1, 0.7));
  gp_Trsf tr;
  tr.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(0.3, -0.5, 0.8)), 0.75);
  tr.SetTranslationPart(gp_Vec(-4.0, 3.0, -2.0));

  out.case_(proj_case("front", HLRAlgo_Projector(front), pts));
  out.case_(proj_case("top", HLRAlgo_Projector(top), pts));
  out.case_(proj_case("iso", HLRAlgo_Projector(iso), pts));
  out.case_(proj_case("oblique", HLRAlgo_Projector(obl), pts));
  out.case_(proj_case("iso_persp", HLRAlgo_Projector(iso, 50.0), pts));
  out.case_(proj_case("trsf_ortho", HLRAlgo_Projector(tr, false, 0.0), pts));
  out.case_(proj_case("trsf_persp", HLRAlgo_Projector(tr, true, 80.0), pts));
  out.case_(minmax_case());
  out.case_(intrv_case());
  out.case_(edge_status_case());

  out.end();
  return 0;
}
