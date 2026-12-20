// Golden data for occt-gprop: GProp_GProps and BRepGProp (Linear/Surface/Volume properties, default and adaptive,
// SkipShared, OnlyClosed, VolumePropertiesGK with and without a plane) and BRepGProp_Vinert per face with a point
// or plane reference, on the shapes of gprop_common.hxx. Each shape is written as .brep text into the golden and
// every property is computed on the shape read back from that text.
//
// A property record P is [mass, centre(3), matrix of inertia (9, row-major), principal moments (3), radii of
// gyration (3), principal axes (9: v1, v2, v3), static moments (3), moment of inertia and radius of gyration about
// the axis (1,2,3)+(0.3,-0.5,0.8)].
#include "gprop_common.hxx"
#include <BRepGProp.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepGProp_Domain.hxx>
#include <BRepGProp_Vinert.hxx>
#include <BRepGProp_Sinert.hxx>
#include <GProp_GProps.hxx>
#include <GProp_PrincipalProps.hxx>
#include <gp_Pln.hxx>
#include <Standard_Failure.hxx>

using oracle::num;

static std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

static std::string props(const GProp_GProps &g) {
  std::vector<double> v;
  v.push_back(g.Mass());
  gp_Pnt c = g.CentreOfMass();
  v.insert(v.end(), {c.X(), c.Y(), c.Z()});
  gp_Mat m = g.MatrixOfInertia();
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j) v.push_back(m.Value(i, j));
  GProp_PrincipalProps pp = g.PrincipalProperties();
  double a, b, cc;
  pp.Moments(a, b, cc);
  v.insert(v.end(), {a, b, cc});
  pp.RadiusOfGyration(a, b, cc);
  v.insert(v.end(), {a, b, cc});
  for (const gp_Vec *w : {&pp.FirstAxisOfInertia(), &pp.SecondAxisOfInertia(), &pp.ThirdAxisOfInertia()})
    v.insert(v.end(), {w->X(), w->Y(), w->Z()});
  g.StaticMoments(a, b, cc);
  v.insert(v.end(), {a, b, cc});
  gp_Ax1 ax(gp_Pnt(1, 2, 3), gp_Dir(0.3, -0.5, 0.8));
  v.push_back(g.MomentOfInertia(ax));
  v.push_back(g.RadiusOfGyration(ax));
  return oracle::arr(v);
}

int main() {
  oracle::Out out;
  out.begin("gprop");
  std::vector<gprop::Case> cases = gprop::make_cases(12, 0x6770726f70ull);
  const double eps_list[] = {0.01, 1e-5};
  for (auto &c : cases) {
    std::string text = gprop::to_brep(c.shape);
    TopoDS_Shape s = gprop::from_brep(text);
    std::string j = "{\"name\":" + jstr(c.name) + ",\"brep\":" + jstr(text);
    j += ",\"curve_on_plane\":" + std::string(gprop::needs_curve_on_plane(s) ? "true" : "false");
    try {
      GProp_GProps g;
      BRepGProp::LinearProperties(s, g);
      j += ",\"lin\":" + props(g);
      BRepGProp::LinearProperties(s, g, true);
      j += ",\"lin_skip\":" + props(g);
      BRepGProp::SurfaceProperties(s, g);
      j += ",\"surf\":" + props(g);
      BRepGProp::SurfaceProperties(s, g, true);
      j += ",\"surf_skip\":" + props(g);
      j += ",\"surf_eps\":[";
      for (int k = 0; k < 2; ++k) {
        double e = BRepGProp::SurfaceProperties(s, g, eps_list[k]);
        j += std::string(k ? "," : "") + "[" + num(eps_list[k]) + "," + num(e) + "," + props(g) + "]";
      }
      j += "]";
      BRepGProp::VolumeProperties(s, g);
      j += ",\"vol\":" + props(g);
      BRepGProp::VolumeProperties(s, g, true);
      j += ",\"vol_closed\":" + props(g);
      BRepGProp::VolumeProperties(s, g, false, true);
      j += ",\"vol_skip\":" + props(g);
      j += ",\"vol_eps\":[";
      for (int k = 0; k < 2; ++k) {
        double e = BRepGProp::VolumeProperties(s, g, eps_list[k]);
        j += std::string(k ? "," : "") + "[" + num(eps_list[k]) + "," + num(e) + "," + props(g) + "]";
      }
      double e = BRepGProp::VolumeProperties(s, g, 1e-4, true, true);
      j += ",[" + num(1e-4) + "," + num(e) + "," + props(g) + "]]";
      // VolumePropertiesGK: [eps, span, cg, inertia, plane?] -> [error, P]
      j += ",\"gk\":[";
      gp_Pln pln(gp_Pnt(0.5, -1, 2), gp_Dir(0.2, 0.3, 0.9));
      struct GK { double eps; bool span, cg, in, plane; };
      const GK gks[] = {{0.001, false, false, false, false}, {1e-6, false, true, true, false},
                        {1e-4, true, true, true, false}, {1e-5, false, true, true, true}};
      for (int k = 0; k < 4; ++k) {
        const GK &q = gks[k];
        double err = q.plane ? BRepGProp::VolumePropertiesGK(s, g, pln, q.eps, false, q.span, q.cg, q.in)
                             : BRepGProp::VolumePropertiesGK(s, g, q.eps, false, q.span, q.cg, q.in);
        j += std::string(k ? "," : "") + "[" + num(q.eps) + "," + (q.span ? "1" : "0") + "," + (q.cg ? "1" : "0") + "," +
             (q.in ? "1" : "0") + "," + (q.plane ? "1" : "0") + "," + num(err) + "," + props(g) + "]";
      }
      j += "]";
      // Per face: BRepGProp_Vinert with a point and with a plane, default and adaptive; Sinert default.
      j += ",\"faces\":[";
      int nf = 0;
      gp_Pnt O(1.5, -2, 0.7);
      for (TopExp_Explorer fx(s, TopAbs_FACE); fx.More() && nf < 6; fx.Next(), ++nf) {
        TopoDS_Face f = TopoDS::Face(fx.Current());
        BRepGProp_Face bf(f);
        BRepGProp_Domain bd(f);
        bool nat = f.NbChildren() == 0;
        gp_Pnt L(0.1 * nf, -0.2, 0.3);
        BRepGProp_Vinert v1;
        v1.SetLocation(L);
        if (nat) v1.Perform(bf, O); else v1.Perform(bf, bd, O);
        BRepGProp_Vinert v2;
        v2.SetLocation(L);
        bd.Init();
        if (nat) v2.Perform(bf, pln); else v2.Perform(bf, bd, pln);
        BRepGProp_Vinert v3;
        v3.SetLocation(L);
        bd.Init();
        double e3 = v3.Perform(bf, bd, O, 1e-3);
        BRepGProp_Vinert v4;
        v4.SetLocation(L);
        bd.Init();
        double e4 = v4.Perform(bf, bd, pln, 0.01);
        j += std::string(nf ? "," : "") + "{\"pt\":" + props(v1) + ",\"pln\":" + props(v2) + ",\"pt_eps\":[" + num(e3) +
             "," + props(v3) + "],\"pln_eps\":[" + num(e4) + "," + props(v4) + "]}";
      }
      j += "]";
      // GProp_GProps::Add with a density.
      GProp_GProps gs, gv;
      BRepGProp::SurfaceProperties(s, gs);
      BRepGProp::VolumeProperties(s, gv);
      GProp_GProps sum(gp_Pnt(-1, 2, -3));
      sum.Add(gv, 2.5);
      sum.Add(gs, 0.75);
      j += ",\"added\":" + props(sum);
    } catch (Standard_Failure &ex) {
      j += ",\"error\":" + jstr(ex.what());
    }
    out.case_(j + "}");
  }
  out.end();
  return 0;
}
