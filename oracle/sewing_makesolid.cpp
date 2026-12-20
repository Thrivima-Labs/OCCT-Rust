// BRepBuilderAPI_MakeSolid(TopoDS_CompSolid): is OCCT 8.0.2 deterministic run to run? BRepLib_MakeSolid keeps the
// faces met once in a NCollection_Map keyed by TShape address and adds them to the new shell in that map's
// iteration order. This program builds compsolids (two to four boxes, cylinders and prisms glued by shared faces
// through BRepAlgoAPI_Fuse-free construction: solids built on shells sharing face TShapes) and prints the result
// of MakeSolid(CompSolid) as BRepTools::Write text. Run it three times and compare the md5s:
//   for i in 1 2 3; do oracle/bin/sewing_makesolid | md5sum; done
// Different sums prove the result depends on addresses (ASLR moves the heap from run to run).
#include "brepb_common.hxx"
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <TopoDS_CompSolid.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

using namespace bb;

int main() {
  oracle::Out out;
  out.begin("sewing_makesolid");
  Rng r(0x5e3150);
  for (int c = 0; c < 40; ++c) {
    // Two solids sharing one face: a box and a copy of its shell with one face kept shared.
    TopoDS_Shape a = BRepPrimAPI_MakeBox(axes(r), len(r) + 1, len(r) + 1, len(r) + 1).Shape();
    BRep_Builder B;
    TopoDS_CompSolid cs;
    B.MakeCompSolid(cs);
    int nsol = 2 + (int)(r.next() % 3);
    std::vector<TopoDS_Shape> faces;
    for (TopExp_Explorer ex(a, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(ex.Current());
    for (int s = 0; s < nsol; ++s) {
      TopoDS_Shell sh;
      B.MakeShell(sh);
      for (size_t i = 0; i < faces.size(); ++i) {
        // Face 0 is shared by every solid; the others are copies.
        if (i == 0) B.Add(sh, faces[i]);
        else B.Add(sh, BRepBuilderAPI_Copy(faces[i]).Shape());
      }
      TopoDS_Solid so;
      B.MakeSolid(so);
      B.Add(so, sh);
      B.Add(cs, so);
    }
    BRepBuilderAPI_MakeSolid ms(cs);
    out.case_("{\"s\":" + jstr(text(ms.Shape())) + "}");
  }
  out.end();
  return 0;
}
