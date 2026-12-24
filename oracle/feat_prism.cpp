// BRepFeat_MakePrism: prism features up to a face (faces of the basis shape, or an unbounded plane that is
// enlarged and turned into a half-space), from a face to a face, by a length, through all, to the end of the
// shape and up to a height, fused, cut and alone. The basis shapes: a frame with a gabled opening (posts up to the
// two slopes of its ceiling, across the ridge and on it), a hollow dome (a post up to the inside of the dome), a
// cylinder with a pad extruded down to it, a block with a sealed ball-shaped void (a vent cut aslant down to the
// void, from outside or from its top), a C-shaped bracket (holes through the upper arm only, posts from arm to arm) and a box (bosses and holes up
// to slanted planes). The inputs are rebuilt in crates/occt-feat/tests/feat_prism.rs from the case names.
// Case: {"name", "done", "status", "solids", "shells", "faces", "edges", "verts", "valid", "vol", "area",
//        "first", "last" (the faces FirstShape / LastShape list), "brep"} or {"name", "e": 1} when OCCT threw.
#include "feat_common.hxx"

#include <BRepFeat_MakePrism.hxx>

// A plane that is not square to an axis: the slopes of the gabled ceiling.
static bool slanted(const TopoDS_Face &f) {
  BRepAdaptor_Surface a(f);
  if (a.GetType() != GeomAbs_Plane) return false;
  gp_Dir n = a.Plane().Axis().Direction();
  return std::fabs(n.X()) > 1e-9 && std::fabs(n.Z()) > 1e-9;
}

static bool sphere_of(const TopoDS_Face &f, double r) {
  BRepAdaptor_Surface a(f);
  return a.GetType() == GeomAbs_Sphere && std::fabs(a.Sphere().Radius() - r) < 1e-9;
}

static bool cylinder_face(const TopoDS_Face &f) { return BRepAdaptor_Surface(f).GetType() == GeomAbs_Cylinder; }

static TopoDS_Shape gabled_frame() {
  TopoDS_Shape frame = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(36, 20, 30)).Shape();
  std::vector<gp_Pnt> sec;
  for (auto xz : std::vector<std::pair<double, double>>{{4, 4}, {32, 4}, {32, 20}, {20, 25}, {4, 13}})
    sec.push_back(gp_Pnt(xz.first, -1, xz.second));
  TopoDS_Shape opening = BRepPrimAPI_MakePrism(polygon(sec, gp_Dir(0, 1, 0)), gp_Vec(0, 22, 0)).Shape();
  return BRepAlgoAPI_Cut(frame, opening).Shape();
}

static TopoDS_Shape hollow_dome() {
  TopoDS_Shape plate = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -2), gp_Dir(0, 0, 1)), 20, 2).Shape();
  TopoDS_Shape outer = BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 20, 0, M_PI / 2).Shape();
  TopoDS_Shape inner = BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 18, 0, M_PI / 2).Shape();
  return BRepAlgoAPI_Cut(BRepAlgoAPI_Fuse(plate, outer).Shape(), inner).Shape();
}

static TopoDS_Shape c_bracket() {
  std::vector<gp_Pnt> sec;
  for (auto xz : std::vector<std::pair<double, double>>{{0, 0}, {40, 0}, {40, 6}, {6, 6}, {6, 24}, {40, 24}, {40, 30}, {0, 30}})
    sec.push_back(gp_Pnt(xz.first, -10, xz.second));
  return BRepPrimAPI_MakePrism(polygon(sec, gp_Dir(0, 1, 0)), gp_Vec(0, 20, 0)).Shape();
}

static TopoDS_Shape voided_block() {
  TopoDS_Shape block = BRepPrimAPI_MakeBox(gp_Pnt(-20, -20, -20), gp_Pnt(20, 20, 20)).Shape();
  return BRepAlgoAPI_Cut(block, BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 13).Shape()).Shape();
}

static TopoDS_Shape cube20() { return BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(20, 20, 20)).Shape(); }

static TopoDS_Face square_at(double z, double lo, double hi) {
  return polygon({gp_Pnt(lo, lo, z), gp_Pnt(hi, lo, z), gp_Pnt(hi, hi, z), gp_Pnt(lo, hi, z)}, gp_Dir(0, 0, 1));
}

static TopoDS_Face unbounded_plane(const gp_Pnt &o, const gp_Dir &n) { return BRepBuilderAPI_MakeFace(gp_Pln(o, n)).Face(); }

int main() {
  out.begin("feat_prism");

  // Posts on the floor of the gabled opening, up to its ceiling (both slopes, or the left one), across the ridge,
  // on it, and wholly under one slope.
  for (double x : {14.0, 18.0, 20.0, 21.0, 26.0}) {
    for (int which = 0; which < 2; ++which) {
      char nm[64];
      std::snprintf(nm, sizeof nm, "gable_x%g_%s", x, which ? "left" : "both");
      emit(nm, [&](std::string &s) {
        TopoDS_Shape fr = gabled_frame();
        std::vector<TopoDS_Face> sl = faces(fr, slanted);
        TopoDS_Shape until = which ? TopoDS_Shape(sl[0]) : compound(sl);
        TopoDS_Face floor = faces(fr, [](const TopoDS_Face &f) { return flat_at(f, 2, 4); })[0];
        BRepFeat_MakePrism mp(fr, disk(gp_Pnt(x, 10, 4), gp_Dir(0, 0, 1), 4), floor, gp_Dir(0, 0, 1), 1, false);
        mp.Perform(until);
        result(s, mp);
      });
    }
  }

  // A post on the dome's plate up to the inside of the dome, of three radii.
  for (double r : {3.0, 7.5, 12.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "dome_r%g", r);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape d = hollow_dome();
      TopoDS_Face in = faces(d, [](const TopoDS_Face &f) { return sphere_of(f, 18); })[0];
      BRepFeat_MakePrism mp(d, disk(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), r), TopoDS_Face(), gp_Dir(0, 0, 1), 1, false);
      mp.Perform(in);
      result(s, mp);
    });
  }

  // A square pad above a cylinder, extruded down to it; half-widths 3 and 9.5.
  for (double h : {3.0, 9.5}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "pad_h%g", h);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-20, 0, 0), gp_Dir(1, 0, 0)), 10, 40).Shape();
      TopoDS_Face side = faces(cyl, cylinder_face)[0];
      BRepFeat_MakePrism mp(cyl, square_at(15, -h, h), TopoDS_Face(), gp_Dir(0, 0, -1), 1, false);
      mp.Perform(side);
      result(s, mp);
    });
  }

  // A vent cut aslant from outside the block down to the sealed void, at two leans.
  for (double lean : {30.0, 10.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "vent_lean%g", lean);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape b = voided_block();
      TopoDS_Face ball = faces(b, [](const TopoDS_Face &f) { return sphere_of(f, 13); })[0];
      double a = lean * M_PI / 180;
      gp_Dir ax(std::sin(a), 0, std::cos(a));
      gp_Pnt c(30 * ax.X(), 0, 30 * ax.Z());
      BRepFeat_MakePrism mp(b, disk(c, ax, 5), TopoDS_Face(), ax.Reversed(), 0, false);
      mp.Perform(ball);
      result(s, mp);
    });
  }

  // The same vent drilled from the block's top until the void, its profile on the plane through the void's center.
  for (double lean : {30.0, 10.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "vent_from_top_lean%g", lean);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape b = voided_block();
      TopoDS_Face ball = faces(b, [](const TopoDS_Face &f) { return sphere_of(f, 13); })[0];
      TopoDS_Face top = faces(b, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
      double a = lean * M_PI / 180;
      gp_Dir ax(std::sin(a), 0, std::cos(a));
      BRepFeat_MakePrism mp(b, disk(gp_Pnt(0, 0, 0), ax, 5), TopoDS_Face(), ax, 0, false);
      mp.Perform(top, ball);
      result(s, mp);
    });
  }

  // The C bracket: a hole from the top through the upper arm only (cut up to its underside), a post from the
  // lower arm up to the upper one (From, Until), a hole through all, a boss by a length, a hole to the end.
  emit("arm_hole", [&](std::string &s) {
    TopoDS_Shape br = c_bracket();
    TopoDS_Face top = faces(br, [](const TopoDS_Face &f) { return flat_at(f, 2, 30); })[0];
    TopoDS_Face under = faces(br, [](const TopoDS_Face &f) { return flat_at(f, 2, 24); })[0];
    BRepFeat_MakePrism mp(br, disk(gp_Pnt(28, 0, 30), gp_Dir(0, 0, 1), 4), top, gp_Dir(0, 0, -1), 0, false);
    mp.Perform(under);
    result(s, mp);
  });
  emit("arm_post_from_until", [&](std::string &s) {
    TopoDS_Shape br = c_bracket();
    TopoDS_Face low = faces(br, [](const TopoDS_Face &f) { return flat_at(f, 2, 6); })[0];
    TopoDS_Face under = faces(br, [](const TopoDS_Face &f) { return flat_at(f, 2, 24); })[0];
    BRepFeat_MakePrism mp(br, disk(gp_Pnt(20, 0, 15), gp_Dir(0, 0, 1), 3), TopoDS_Face(), gp_Dir(0, 0, 1), 1, false);
    mp.Perform(low, under);
    result(s, mp);
  });
  emit("arm_thru_all", [&](std::string &s) {
    TopoDS_Shape br = c_bracket();
    BRepFeat_MakePrism mp(br, disk(gp_Pnt(28, 0, 15), gp_Dir(0, 0, 1), 4), TopoDS_Face(), gp_Dir(0, 0, 1), 0, false);
    mp.PerformThruAll();
    result(s, mp);
  });
  emit("arm_until_end", [&](std::string &s) {
    TopoDS_Shape br = c_bracket();
    BRepFeat_MakePrism mp(br, disk(gp_Pnt(28, 0, 15), gp_Dir(0, 0, 1), 4), TopoDS_Face(), gp_Dir(0, 0, 1), 0, false);
    mp.PerformUntilEnd();
    result(s, mp);
  });
  emit("box_boss_length", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    TopoDS_Face top = faces(bx, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
    BRepFeat_MakePrism mp(bx, square_at(20, 5, 15), top, gp_Dir(0, 0, 1), 1, false);
    mp.Perform(7.0);
    result(s, mp);
  });
  emit("box_hole_length", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    TopoDS_Face top = faces(bx, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
    BRepFeat_MakePrism mp(bx, square_at(20, 5, 15), top, gp_Dir(0, 0, -1), 0, false);
    mp.Perform(7.0);
    result(s, mp);
  });

  // A boss and a hole up to a slanted plane given unbounded: it is enlarged to cut through the box and made a
  // half-space; then from one slanted plane to another.
  emit("box_boss_until_plane", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    TopoDS_Face top = faces(bx, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
    BRepFeat_MakePrism mp(bx, square_at(20, 5, 15), top, gp_Dir(0, 0, 1), 1, false);
    mp.Perform(unbounded_plane(gp_Pnt(0, 0, 30), gp_Dir(0.2, 0, 1)));
    result(s, mp);
  });
  emit("box_hole_until_plane", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    TopoDS_Face top = faces(bx, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
    BRepFeat_MakePrism mp(bx, square_at(20, 5, 15), top, gp_Dir(0, 0, -1), 0, false);
    mp.Perform(unbounded_plane(gp_Pnt(0, 0, 8), gp_Dir(0.1, 0.2, 1)));
    result(s, mp);
  });
  emit("box_boss_from_until_planes", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    BRepFeat_MakePrism mp(bx, square_at(25, 5, 15), TopoDS_Face(), gp_Dir(0, 0, 1), 1, false);
    mp.Perform(unbounded_plane(gp_Pnt(0, 0, 18), gp_Dir(0, 0.1, 1)), unbounded_plane(gp_Pnt(0, 0, 32), gp_Dir(0.2, 0, 1)));
    result(s, mp);
  });
  emit("box_boss_until_height", [&](std::string &s) {
    TopoDS_Shape bx = cube20();
    TopoDS_Face top = faces(bx, [](const TopoDS_Face &f) { return flat_at(f, 2, 20); })[0];
    BRepFeat_MakePrism mp(bx, square_at(20, 5, 15), top, gp_Dir(0, 0, 1), 1, false);
    mp.PerformUntilHeight(unbounded_plane(gp_Pnt(0, 0, 30), gp_Dir(0, 0, 1)), 4.0);
    result(s, mp);
  });
  // The feature alone (mode 2), up to the ceiling.
  emit("gable_x18_alone", [&](std::string &s) {
    TopoDS_Shape fr = gabled_frame();
    TopoDS_Face floor = faces(fr, [](const TopoDS_Face &f) { return flat_at(f, 2, 4); })[0];
    BRepFeat_MakePrism mp(fr, disk(gp_Pnt(18, 10, 4), gp_Dir(0, 0, 1), 4), floor, gp_Dir(0, 0, 1), 2, false);
    mp.Perform(compound(faces(fr, slanted)));
    result(s, mp);
  });
  out.end();
  return 0;
}
