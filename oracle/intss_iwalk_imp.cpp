// Oracle for occt-intss "iwalk" (b): IntPatch_ImpPrmIntersection::Perform on implicit/parametric pairs built around
// a point of the parametric surface (oracle/intss_iwalk_common.hxx: tangent and near-tangent planes, spheres and
// cylinders, cones with their apex on the surface, arbitrary planes, cylinders and cones through it), the quadric
// given first or second. Records IsDone, IsEmpty, every line in full (iss::line: type, transitions, vertices with
// parameters, arcs by index and transitions, all points) and NbPnts; "e":1 when Perform throws.
#include "intss_common.hxx"
#include "intss_iwalk_common.hxx"
#include <IntPatch_ImpPrmIntersection.hxx>

using namespace iwk;

int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 550;
  oracle::Out out;
  out.begin("intss_iwalk_imp");
  Rng r(0x1a3a1d);
  int kept = 0, tries = 0, big = 0;
  while (kept < n && tries < 20000) {
    ++tries;
    Case c;
    if (!makeCase(r, c)) continue;
    static const double ps[] = {0.01, 0.05, 0.1};
    double tolArc = 1e-7, tolTang = 1e-7, fleche = 0.01, pas = ps[r.next() % 3];
    bool qfirst = r.next() % 4 != 0;
    occ::handle<Adaptor3d_Surface> S1 = qfirst ? occ::handle<Adaptor3d_Surface>(c.qa) : occ::handle<Adaptor3d_Surface>(c.pa);
    occ::handle<Adaptor3d_Surface> S2 = qfirst ? occ::handle<Adaptor3d_Surface>(c.pa) : occ::handle<Adaptor3d_Surface>(c.qa);
    occ::handle<Adaptor3d_TopolTool> D1 = qfirst ? c.qt : c.pt, D2 = qfirst ? c.pt : c.qt;
    // One case in ten starts the interior search from a given point (SetStartPoint); one in fifty pairs the
    // parametric surface with itself (no quadric: Standard_ConstructionError).
    bool sp = kept % 10 == 9, noquad = kept % 50 == 49;
    if (noquad) { S1 = S2 = c.pa; D1 = D2 = c.pt; }
    double su = 0.5 * (c.pb[0] + c.pb[1]), sv = 0.5 * (c.pb[2] + c.pb[3]);
    std::string j = "{" + c.json() + ",\"tol\":" + oracle::arr({tolArc, tolTang, fleche, pas}) + ",\"qfirst\":" + std::to_string(qfirst) +
                    ",\"noquad\":" + std::to_string(noquad) + (sp ? ",\"sp\":" + oracle::arr({su, sv}) : std::string());
    try {
      IntPatch_ImpPrmIntersection I;
      if (sp) I.SetStartPoint(su, sv);
      I.Perform(S1, D1, S2, D2, tolArc, tolTang, fleche, pas);
      j += ",\"e\":0,\"done\":" + iss::b(I.IsDone());
      if (I.IsDone()) {
        j += ",\"empty\":" + iss::b(I.IsEmpty()) + ",\"np\":" + iss::i(I.NbPnts()) + ",\"lines\":[";
        for (int l = 1; l <= I.NbLines(); ++l) j += (l > 1 ? "," : "") + iss::line(I.Line(l), D1, D2);
        j += "]";
      }
    } catch (Standard_Failure &) {
      j += ",\"e\":1";
    }
    // A tangent case can make thousands of lines (one ran to 23 MB): such cases stay out of the golden.
    if (j.size() > 600000) { ++big; continue; }
    out.case_(j + "}");
    ++kept;
  }
  out.end();
  std::fprintf(stderr, "intss_iwalk_imp: %d cases from %d tries, %d left out for size\n", kept, tries, big);
}
