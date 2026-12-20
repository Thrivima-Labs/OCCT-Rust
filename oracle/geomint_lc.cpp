// Oracle for GeomInt_LineConstructor and GeomInt_LineTool (FirstParameter, LastParameter, DecompositionOfWLine).
#include "geomint_common.hxx"

#include <Adaptor3d_TopolTool.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomInt_LineConstructor.hxx>
#include <GeomInt_LineTool.hxx>
#include <IntPatch_Intersection.hxx>
#include <IntPatch_Line.hxx>
#include <IntPatch_WLine.hxx>
#include <Standard_Failure.hxx>

using namespace gi;

static void emit_lc_pair(oracle::Out& out, const char* tag, const SurfDesc& s1, const SurfDesc& s2) {
  occ::handle<GeomAdaptor_Surface> hs1 = new GeomAdaptor_Surface(s1.s);
  occ::handle<GeomAdaptor_Surface> hs2 = new GeomAdaptor_Surface(s2.s);
  occ::handle<Adaptor3d_TopolTool> d1 = new Adaptor3d_TopolTool(hs1);
  occ::handle<Adaptor3d_TopolTool> d2 = new Adaptor3d_TopolTool(hs2);
  IntPatch_Intersection inter;
  inter.SetTolerances(1e-7, 1e-7, 0.001, 0.1);
  inter.Perform(hs1, d1, hs2, d2, 1e-7, 1e-7, true, false, true);
  if (!inter.IsDone()) return;

  GeomInt_LineConstructor lc;
  lc.Load(d1, d2, hs1, hs2);

  std::string j = "{\"op\":\"lc\",\"tag\":" + str(tag) + ",\"s1\":" + s1.json + ",\"s2\":" + s2.json +
                  ",\"lines\":[";
  for (int i = 1; i <= inter.NbLines(); ++i) {
    if (i > 1) j += ",";
    occ::handle<IntPatch_Line> l = inter.Line(i);
    lc.Perform(l);
    double fp = GeomInt_LineTool::FirstParameter(l);
    double lp = GeomInt_LineTool::LastParameter(l);
    j += "{\"ty\":" + std::to_string((int)l->ArcType()) + ",\"nv\":" + std::to_string(GeomInt_LineTool::NbVertex(l)) +
         ",\"fp\":" + num(fp) + ",\"lp\":" + num(lp) + ",\"done\":" + (lc.IsDone() ? "true" : "false");
    if (lc.IsDone()) {
      int np = lc.NbParts();
      j += ",\"parts\":[";
      for (int p = 1; p <= np; ++p) {
        if (p > 1) j += ",";
        double wf, wl;
        lc.Part(p, wf, wl);
        j += arr({wf, wl});
      }
      j += "]";
      if (l->ArcType() == IntPatch_Walking) {
        occ::handle<IntPatch_WLine> wl = occ::down_cast<IntPatch_WLine>(l);
        NCollection_Sequence<occ::handle<IntPatch_Line>> seq;
        bool dec = GeomInt_LineTool::DecompositionOfWLine(wl, hs1, hs2, 2e-7, lc, seq);
        j += ",\"dec\":" + std::string(dec ? "true" : "false") + ",\"dlen\":" + std::to_string(seq.Length()) +
             ",\"dpts\":[";
        for (int k = 1; k <= seq.Length(); ++k) {
          if (k > 1) j += ",";
          j += std::to_string(occ::down_cast<IntPatch_WLine>(seq.Value(k))->NbPnts());
        }
        j += "]";
      }
    }
    j += "}";
  }
  j += "]}";
  out.case_(j);
}

int main() {
  Rng rng(0x6E011C00ull);
  oracle::Out out;
  out.begin("geomint_lc");

  gp_Ax3 z0(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  gp_Ax3 x0(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));

  emit_lc_pair(out, "pln_pln", make_plane(z0), make_plane(x0));
  emit_lc_pair(out, "trim_pln_pln", make_trim(make_plane(z0), -2, 2, -2, 2), make_trim(make_plane(x0), -1, 3, -1, 1));
  emit_lc_pair(out, "pln_cyl", make_plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 2))), make_cyl(z0, 2.0));
  emit_lc_pair(out, "trim_pln_cyl", make_trim(make_plane(z0), -3, 3, -3, 3), make_trim(make_cyl(z0, 2.0), 0.5, 4.5, -2, 2));
  emit_lc_pair(out, "pln_sph", make_plane(gp_Ax3(gp_Pnt(0, 0, 1.0), gp_Dir(0, 0, 1))), make_sphere(z0, 2.5));
  emit_lc_pair(out, "trim_pln_sph", make_trim(make_plane(gp_Ax3(gp_Pnt(0, 0, 0.5), gp_Dir(0, 0, 1))), -5, 5, -5, 5),
               make_trim(make_sphere(z0, 2.0), 0.2, 5.0, -1.0, 1.0));
  emit_lc_pair(out, "cyl_cyl_wline", make_cyl(z0, 2.0), make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2));
  emit_lc_pair(out, "trim_cyl_cyl", make_trim(make_cyl(z0, 2.0), 0.0, 2.0 * M_PI, -3, 3),
               make_trim(make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2), 0.0, 2.0 * M_PI, -3, 3));
  emit_lc_pair(out, "pln_cone", make_plane(gp_Ax3(gp_Pnt(1.5, 0, 0), gp_Dir(1, 0, 0))), make_cone(z0, 0.5, 1.0));
  emit_lc_pair(out, "cyl_sph", make_cyl(gp_Ax3(gp_Pnt(0.5, 0, 0), gp_Dir(0, 0, 1)), 1.0), make_sphere(z0, 2.0));
  emit_lc_pair(out, "sph_sph", make_sphere(z0, 2.5), make_sphere(gp_Ax3(gp_Pnt(2.0, 0, 0), gp_Dir(0, 0, 1)), 2.0));
  emit_lc_pair(out, "pln_bez", make_plane(gp_Ax3(gp_Pnt(0, 0, 0.1), gp_Dir(0.1, 0.2, 1.0))),
               make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false));
  emit_lc_pair(out, "bez_bez", make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false),
               make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, true));

  out.end();
  return 0;
}
