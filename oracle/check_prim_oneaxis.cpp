// Golden data for occt-check: BRepCheck_Analyzer on every shape the occt-prim oracle prim_oneaxis.cpp builds (its
// inputs, untouched: the file is included with its fingerprint function replaced by a capture), each read back
// from its .brep text. See check_common.hxx for the case format.
#include "prim_fp.hxx"
#include "check_common.hxx"
#include <set>

namespace oracle {
struct NullOut {
  void begin(const char *) {}
  void case_(const std::string &) {}
  void end() {}
};
}  // namespace oracle

namespace prim {
static std::vector<TopoDS_Shape> captured;
inline std::string fp_hook(const TopoDS_Shape &s) {
  captured.push_back(s);
  return "{}";
}
}  // namespace prim

#define fp fp_hook
#define main prim_main
#define Out NullOut
#include "prim_oneaxis.cpp"
#undef fp
#undef main
#undef Out

int main() {
  prim_main();
  oracle::Out out;
  out.begin("check_prim_oneaxis");
  std::set<std::string> seen;
  int n = 0;
  for (const TopoDS_Shape &s : prim::captured) {
    std::string text = check::brep_text(s);
    if (!seen.insert(text).second) continue;  // a read-back copy the prim oracle fingerprints too
    out.case_(check::analyze_case("prim_oneaxis " + std::to_string(n++), s));
  }
  out.end();
}
