// Additional BRepBuilderAPI_Sewing coverage beyond goldens/sewing.json:
//   0: Load(context) local sewing of a displaced face into a shell
//   1: floatingEdgesMode = true with loose edges alongside faces and meeting loose edges
//   2: floatingEdgesMode = false with loose edges alongside faces
//   3: sliver / tiny edges below tolerance (triggers FaceAnalysis, DegeneratedShape, DeletedFace, EdgeProcessing)
//   4: 3 faces sharing one edge (non-manifold vs manifold, MultipleEdge, ContigousEdge)
//   5: faceMode = false (only floating edges)
//   6: empty Perform() / null Add() / sewing=false
//   make -C oracle bin/sewing_extra && oracle/bin/sewing_extra > goldens/sewing_extra.json
#include "sewing_common.hxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeShell.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <gp_Pln.hxx>

using namespace sw;

static TopoDS_Shape makeSliverFace(Rng &r, double w, double h) {
  BRepBuilderAPI_MakePolygon mp;
  mp.Add(gp_Pnt(0, 0, 0));
  mp.Add(gp_Pnt(w, 0, 0));
  mp.Add(gp_Pnt(w * r.uniform(0.3, 0.7), h, 0));
  mp.Close();
  return BRepBuilderAPI_MakeFace(mp.Wire(), true).Shape();
}

static TopoDS_Shape makeQuadFace(double x0, double y0, double z0,
                                 double x1, double y1, double z1,
                                 double x2, double y2, double z2,
                                 double x3, double y3, double z3) {
  BRepBuilderAPI_MakePolygon mp;
  mp.Add(gp_Pnt(x0, y0, z0));
  mp.Add(gp_Pnt(x1, y1, z1));
  mp.Add(gp_Pnt(x2, y2, z2));
  mp.Add(gp_Pnt(x3, y3, z3));
  mp.Close();
  return BRepBuilderAPI_MakeFace(mp.Wire(), true).Shape();
}

int main() {
  oracle::Out out;
  out.begin("sewing_extra");
  Rng r(0x5e31e0);

  // Mode 0: Load(context) local sewing.
  for (int i = 0; i < 12; ++i) {
    double s = r.uniform(2, 10);
    double tol = (i % 3 == 0) ? 1e-4 : (i % 3 == 1 ? 1e-3 : 1e-2);
    TopoDS_Shape box = BRepPrimAPI_MakeBox(axes(r), s, s * r.uniform(0.5, 1.5), s * r.uniform(0.5, 1.5)).Shape();
    auto faces = explode(box);
    // Put face 0 as a displaced copy to Add(), remaining faces in a compound to Load().
    BRep_Builder B;
    TopoDS_Compound ctx;
    B.MakeCompound(ctx);
    for (size_t k = 1; k < faces.size(); ++k) B.Add(ctx, faces[k]);
    TopoDS_Shape f0 = shift(faces[0], gp_Vec(bdir(r)) * (0.4 * tol), r.next() % 2 == 0);
    std::vector<TopoDS_Shape> kids = {ctx, f0};
    std::string in = compoundText(kids);
    std::string ops;
    Op op1; op1.tol = tol; op1.load = 0; op1.adds = {1};
    Op op2; op2.tol = tol; op2.load = 0; op2.adds = {1}; op2.nonmanifold = true;
    Op op3; op3.tol = tol; op3.load = 0; op3.adds = {}; // load only, no adds
    ops = run(in, op1) + ",\n" + run(in, op2) + ",\n" + run(in, op3);
    out.case_("{\"k\":0,\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }

  // Mode 1 & 2: floatingEdgesMode = true/false with loose edges and faces.
  for (int i = 0; i < 16; ++i) {
    double s = r.uniform(2, 10);
    double tol = (i % 2 == 0) ? 1e-3 : 1e-2;
    TopoDS_Shape f1 = makeQuadFace(0, 0, 0, s, 0, 0, s, s, 0, 0, s, 0);
    double gap = (i % 3 == 0) ? 0.0 : 0.3 * tol;
    TopoDS_Shape f2 = makeQuadFace(s + gap, 0, 0, 2 * s, 0, 0, 2 * s, s, 0, s + gap, s, 0);
    TopoDS_Shape e1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, s), gp_Pnt(s, 0, s)).Shape();
    TopoDS_Shape e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(s + 0.2 * tol, 0, s), gp_Pnt(2 * s, 0, s)).Shape();
    TopoDS_Shape e3 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(0, s, 0)).Shape();
    std::vector<TopoDS_Shape> kids = {f1, f2, e1, e2, e3};
    if (r.next() % 2) shuffle(r, kids);
    std::string in = compoundText(kids);
    Op op1; op1.tol = tol; op1.floatMode = true; op1.adds = iota((int)kids.size());
    Op op2; op2.tol = tol; op2.floatMode = false; op2.adds = iota((int)kids.size());
    Op op3; op3.tol = tol; op3.floatMode = true; op3.faceMode = false; op3.adds = iota((int)kids.size());
    Op op4; op4.tol = tol; op4.floatMode = true; op4.nonmanifold = true; op4.adds = iota((int)kids.size());
    std::string ops = run(in, op1) + ",\n" + run(in, op2) + ",\n" + run(in, op3) + ",\n" + run(in, op4);
    out.case_("{\"k\":1,\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }

  // Mode 3: sliver / tiny faces & edges triggering FaceAnalysis, DegeneratedShape, DeletedFace, EdgeProcessing.
  for (int i = 0; i < 16; ++i) {
    double tol = (i % 2 == 0) ? 1e-2 : 1e-1;
    double w = (i % 4 == 0) ? tol * 0.4 : r.uniform(1, 5);
    double h = (i % 2 == 0) ? tol * 0.3 : tol * 1.5;
    TopoDS_Shape sl = makeSliverFace(r, w, h);
    TopoDS_Shape q = makeQuadFace(0, 0, 0, w, 0, 0, w, 2.0, 0, 0, 2.0, 0);
    TopoDS_Shape t = makeQuadFace(0, 0, 0, tol * 0.2, 0, 0, tol * 0.2, tol * 0.2, 0, 0, tol * 0.2, 0);
    std::vector<TopoDS_Shape> kids = {sl, q, t};
    std::string in = compoundText(kids);
    Op op1; op1.tol = tol; op1.analysis = true; op1.adds = iota(3);
    Op op2; op2.tol = tol; op2.analysis = false; op2.adds = iota(3);
    Op op3; op3.tol = tol; op3.analysis = true; op3.cutting = false; op3.adds = iota(3);
    std::string ops = run(in, op1) + ",\n" + run(in, op2) + ",\n" + run(in, op3);
    out.case_("{\"k\":3,\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }

  // Mode 4: 3 faces sharing one edge (T-junction) -> multiple edges in manifold, contiguous in non-manifold.
  for (int i = 0; i < 12; ++i) {
    double s = r.uniform(2, 10);
    double tol = (i % 2 == 0) ? 1e-4 : 1e-2;
    TopoDS_Shape f1 = makeQuadFace(0, 0, 0, s, 0, 0, s, s, 0, 0, s, 0);
    TopoDS_Shape f2 = makeQuadFace(0, 0, 0, s, 0, 0, s, -s, 0, 0, -s, 0);
    TopoDS_Shape f3 = makeQuadFace(0, 0, 0, s, 0, 0, s, 0, s, 0, 0, s);
    // Slightly perturb f2/f3 on some iterations.
    if (i % 3 == 1) f2 = shift(f2, gp_Vec(0, 0, 0.2 * tol), false);
    if (i % 3 == 2) f3 = shift(f3, gp_Vec(0, 0.2 * tol, 0), true);
    // Also a split edge on f2 (tests Cutting!).
    TopoDS_Shape f4 = makeQuadFace(0, -s, 0, s * 0.5, -s, 0, s * 0.5, 0, 0, 0, 0, 0);
    TopoDS_Shape f5 = makeQuadFace(s * 0.5, -s, 0, s, -s, 0, s, 0, 0, s * 0.5, 0, 0);
    std::vector<TopoDS_Shape> kids = (i < 6) ? std::vector<TopoDS_Shape>{f1, f2, f3}
                                             : std::vector<TopoDS_Shape>{f1, f4, f5, f3};
    if (r.next() % 2) shuffle(r, kids);
    std::string in = compoundText(kids);
    Op op1; op1.tol = tol; op1.nonmanifold = false; op1.cutting = true; op1.adds = iota((int)kids.size());
    Op op2; op2.tol = tol; op2.nonmanifold = true; op2.cutting = true; op2.adds = iota((int)kids.size());
    Op op3; op3.tol = tol; op3.nonmanifold = true; op3.cutting = false; op3.adds = iota((int)kids.size());
    std::string ops = run(in, op1) + ",\n" + run(in, op2) + ",\n" + run(in, op3);
    out.case_("{\"k\":4,\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }

  // Mode 6: empty Perform() and sewing = false.
  {
    TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 3, 4, 5).Shape();
    auto faces = explode(box);
    std::string in = compoundText(faces);
    Op op1; op1.tol = 1e-6; op1.adds = {}; // empty
    Op op2; op2.tol = 1e-6; op2.sewing = false; op2.adds = iota((int)faces.size());
    Op op3; op3.tol = 1e-6; op3.sewing = false; op3.analysis = false; op3.cutting = false; op3.adds = iota((int)faces.size());
    std::string ops = run(in, op1) + ",\n" + run(in, op2) + ",\n" + run(in, op3);
    out.case_("{\"k\":6,\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }

  out.end();
  return 0;
}
