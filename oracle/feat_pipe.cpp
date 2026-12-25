// BRepFeat_MakePipe: features swept along a wire on a block 40 x 40 x 10. A rib along a line, a rib along an L
// with a rounded corner (the plane faces one profile edge sweeps along both legs: merged where they share a plane;
// OCCT drops the last face of an edge whose plane faces lie on different planes, leaving the pipe open), a groove cut along an arc, a
// round boss along an arc, the feature alone (Mode 2), and up to / from-until walls along a line, where
// LocOpe_Pipe::Curves throws (Standard_DomainError: GeomConvert takes no unbounded line). Along an arc OCCT's
// BRepFill_Pipe::PipeLine gives a null wire and LocOpe_Pipe::BarycCurve then reads past an empty sequence
// (a segmentation fault): no case. The inputs are rebuilt in crates/occt-feat/tests/feat_pipe.rs from the case names.
// Case: see feat_common.hxx.
#include "feat_common.hxx"

#include <BRepFeat_MakePipe.hxx>
#include <GC_MakeArcOfCircle.hxx>

static TopoDS_Shape block() { return BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(40, 40, 10)).Shape(); }

static TopoDS_Shape wall(double x0, double x1) { return BRepPrimAPI_MakeBox(gp_Pnt(x0, 0, 0), gp_Pnt(x1, 40, 25)).Shape(); }

static TopoDS_Wire line_spine(const gp_Pnt &a, const gp_Pnt &b) {
  return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(a, b).Edge()).Wire();
}

// An L with a rounded corner: (5, 8) to (25, 8), a quarter circle of radius 5 about (25, 13), (30, 13) to (30, 34),
// in the plane z = 10 (BRepFill_Pipe wants a tangent-continuous spine).
static TopoDS_Wire l_spine() {
  gp_Circ c(gp_Ax2(gp_Pnt(25, 13, 10), gp_Dir(0, 0, 1), gp_Dir(0, -1, 0)), 5);
  BRepBuilderAPI_MakeWire mw;
  mw.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(5, 8, 10), gp_Pnt(25, 8, 10)).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(c, 0, M_PI / 2, true).Value()).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(30, 13, 10), gp_Pnt(30, 34, 10)).Edge());
  return mw.Wire();
}

// A quarter circle about (5, 5, 10) of radius 25 in the plane z = 10, from (30, 5, 10) to (5, 30, 10).
static TopoDS_Wire arc_spine() {
  gp_Circ c(gp_Ax2(gp_Pnt(5, 5, 10), gp_Dir(0, 0, 1)), 25);
  return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(c, 0, M_PI / 2, true).Value()).Edge()).Wire();
}

// The rectangle y in [y0, y1], z in [z0, z1] in the plane x = x.
static TopoDS_Face rect_x(double x, double y0, double y1, double z0, double z1) {
  return polygon({gp_Pnt(x, y0, z0), gp_Pnt(x, y1, z0), gp_Pnt(x, y1, z1), gp_Pnt(x, y0, z1)}, gp_Dir(1, 0, 0));
}

static TopoDS_Face block_face_x(const TopoDS_Shape &s, double x) {
  return faces(s, [&](const TopoDS_Face &f) { return flat_at(f, 0, x); })[0];
}

int main() {
  out.begin("feat_pipe");

  emit("rib_line", [&](std::string &s) {
    BRepFeat_MakePipe mp(block(), rect_x(5, 18, 22, 8, 13), TopoDS_Face(), line_spine(gp_Pnt(5, 20, 10), gp_Pnt(35, 20, 10)), 1, false);
    mp.Perform();
    result(s, mp);
  });
  emit("rib_l", [&](std::string &s) {
    BRepFeat_MakePipe mp(block(), rect_x(5, 6, 10, 8, 13), TopoDS_Face(), l_spine(), 1, false);
    mp.Perform();
    result(s, mp);
  });
  emit("groove_arc", [&](std::string &s) {
    // the profile in the plane y = 5 at the start of the arc, normal to its tangent (0, 1, 0)
    TopoDS_Face prof = polygon({gp_Pnt(28, 5, 7), gp_Pnt(32, 5, 7), gp_Pnt(32, 5, 12), gp_Pnt(28, 5, 12)}, gp_Dir(0, 1, 0));
    BRepFeat_MakePipe mp(block(), prof, TopoDS_Face(), arc_spine(), 0, false);
    mp.Perform();
    result(s, mp);
  });
  emit("boss_arc", [&](std::string &s) {
    BRepFeat_MakePipe mp(block(), disk(gp_Pnt(30, 5, 10), gp_Dir(0, 1, 0), 3), TopoDS_Face(), arc_spine(), 1, false);
    mp.Perform();
    result(s, mp);
  });
  emit("rib_line_alone", [&](std::string &s) {
    BRepFeat_MakePipe mp(block(), rect_x(5, 18, 22, 8, 13), TopoDS_Face(), line_spine(gp_Pnt(5, 20, 10), gp_Pnt(35, 20, 10)), 2, false);
    mp.Perform();
    result(s, mp);
  });
  emit("rib_until_wall", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(block(), wall(30, 34)).Shape();
    BRepFeat_MakePipe mp(base, rect_x(5, 18, 22, 8, 13), TopoDS_Face(), line_spine(gp_Pnt(5, 20, 10), gp_Pnt(45, 20, 10)), 1, false);
    mp.Perform(block_face_x(base, 30));
    result(s, mp);
  });
  emit("rib_from_until_walls", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(block(), wall(8, 12)).Shape(), wall(30, 34)).Shape();
    BRepFeat_MakePipe mp(base, rect_x(2, 18, 22, 8, 13), TopoDS_Face(), line_spine(gp_Pnt(2, 20, 10), gp_Pnt(45, 20, 10)), 1, false);
    mp.Perform(block_face_x(base, 12), block_face_x(base, 30));
    result(s, mp);
  });
  emit("groove_until_wall", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(block(), wall(30, 34)).Shape();
    BRepFeat_MakePipe mp(base, rect_x(5, 18, 22, 7, 12), TopoDS_Face(), line_spine(gp_Pnt(5, 20, 10), gp_Pnt(45, 20, 10)), 0, false);
    mp.Perform(block_face_x(base, 34));
    result(s, mp);
  });

  out.end();
}
