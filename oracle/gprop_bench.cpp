// Timing of BRepGProp in OCCT 8.0.2, the C++ side of crates/occt-gprop/examples/bench.rs: the shapes of
// gprop_common.hxx (make_cases(12, the golden's seed), each read back from its .brep text), grouped by kind.
// For each kind: ns per shape, best of 5 rounds over the kind's shapes, for
//
//   lin       BRepGProp::LinearProperties
//   surf      BRepGProp::SurfaceProperties (fixed Gauss orders)
//   surf_eps  BRepGProp::SurfaceProperties, Eps = 1e-5 (adaptive)
//   vol       BRepGProp::VolumeProperties (fixed Gauss orders)
//   vol_eps   BRepGProp::VolumeProperties, Eps = 1e-5 (adaptive)
//   gk        BRepGProp::VolumePropertiesGK, Eps = 1e-6, centre and inertia
//
// and a checksum (sum of the masses) that the Rust side prints too. The kinds Rust cannot read yet (2D B-spline
// pcurves: loft, prism_curved2_, revol2_) or compute (prism_raw: BRep_Tool::CurveOnPlane) are left out.
#include "gprop_common.hxx"
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <chrono>
#include <cstdio>
#include <map>

template <class F>
static double best(F f) {
  double b = 1e300;
  for (int r = 0; r < 5; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
    if (ns < b) b = ns;
  }
  return b;
}

static std::string kind_of(const std::string &n) {
  size_t e = n.size();
  while (e > 0 && std::isdigit((unsigned char)n[e - 1])) --e;
  return n.substr(0, e);
}

int main() {
  std::vector<gprop::Case> cases = gprop::make_cases(12, 0x6770726f70ull);
  std::map<std::string, std::vector<TopoDS_Shape>> kinds;
  std::vector<std::string> order;
  for (auto &c : cases) {
    std::string k = kind_of(c.name);
    if (k == "loft" || k == "prism_curved2_" || k == "revol2_" || k == "prism_raw") continue;
    if (!kinds.count(k)) order.push_back(k);
    kinds[k].push_back(gprop::from_brep(gprop::to_brep(c.shape)));
  }
  std::printf("%-16s %10s %10s %10s %10s %10s %10s  %s\n", "kind", "lin", "surf", "surf_eps", "vol", "vol_eps", "gk",
              "checksum");
  for (auto &k : order) {
    auto &v = kinds[k];
    double n = (double)v.size();
    double sum = 0;
    GProp_GProps g;
    double t[6];
    t[0] = best([&] { for (auto &s : v) { BRepGProp::LinearProperties(s, g); sum += g.Mass(); } });
    t[1] = best([&] { for (auto &s : v) { BRepGProp::SurfaceProperties(s, g); sum += g.Mass(); } });
    t[2] = best([&] { for (auto &s : v) { BRepGProp::SurfaceProperties(s, g, 1e-5); sum += g.Mass(); } });
    t[3] = best([&] { for (auto &s : v) { BRepGProp::VolumeProperties(s, g); sum += g.Mass(); } });
    t[4] = best([&] { for (auto &s : v) { BRepGProp::VolumeProperties(s, g, 1e-5); sum += g.Mass(); } });
    t[5] = best([&] {
      for (auto &s : v) { BRepGProp::VolumePropertiesGK(s, g, 1e-6, false, false, true, true); sum += g.Mass(); }
    });
    std::printf("%-16s %10.0f %10.0f %10.0f %10.0f %10.0f %10.0f  %.17g\n", k.c_str(), t[0] / n, t[1] / n, t[2] / n,
                t[3] / n, t[4] / n, t[5] / n, sum);
  }
  return 0;
}
