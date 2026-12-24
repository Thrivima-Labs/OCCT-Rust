// BRepFeat_MakePrism: prism features up to a face (faces of the basis shape, or an unbounded plane that is
// enlarged and turned into a half-space), from a face to a face, by a length, through all, to the end of the
// shape and up to a height, fused, cut and alone. The basis shapes: a frame with a gabled opening (posts up to the
// two slopes of its ceiling, across the ridge and on it), a hollow dome (a post up to the inside of the dome), a
// cylinder with a pad extruded down to it, a block with a sealed ball-shaped void (a vent cut aslant down to the
// void, from outside or from its top), a C-shaped bracket (holes through the upper arm only, posts from arm to arm) and a box (bosses and holes up
// to slanted planes). The inputs are rebuilt in crates/occt-feat/tests/feat_prism.rs from the case names.
// Case: {"name", "done", "status", "solids", "shells", "faces", "edges", "verts", "valid", "vol", "area",
//        "first", "last" (the faces FirstShape / LastShape list), "brep"} or {"name", "e": 1} when OCCT threw.
#include "oracle.hxx"

#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFeat_MakePrism.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

#include <cmath>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

static oracle::Out out;

static int count(const TopoDS_Shape &s, TopAbs_ShapeEnum t) {
  if (s.IsNull()) return 0;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static std::string brep_text(const TopoDS_Shape &s) {
  if (s.IsNull()) return "";
  std::ostringstream oss;
  BRepTools::Write(s, oss, false, false, TopTools_FormatVersion_VERSION_3);
  std::string r;
  for (char c : oss.str()) {
    if (c == '\\') r += "\\\\";
    else if (c == '"') r += "\\\"";
    else if (c == '\n') r += "\\n";
    else if (c == '\r') r += "\\r";
    else if (c == '\t') r += "\\t";
    else r += c;
  }
  return r;
}

static TopoDS_Face plane_face(const gp_Pnt &o, const gp_Dir &n, const TopoDS_Wire &w) {
  return BRepBuilderAPI_MakeFace(gp_Pln(o, n), w, true).Face();
}

static TopoDS_Face polygon(const std::vector<gp_Pnt> &pts, const gp_Dir &n) {
  BRepBuilderAPI_MakePolygon mp;
  for (auto &p : pts) mp.Add(p);
  mp.Close();
  return plane_face(pts[0], n, mp.Wire());
}

static TopoDS_Face disk(const gp_Pnt &c, const gp_Dir &n, double r) {
  TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(c, n), r)).Edge();
  return plane_face(c, n, BRepBuilderAPI_MakeWire(e).Wire());
}

static std::vector<TopoDS_Face> faces(const TopoDS_Shape &s, const std::function<bool(const TopoDS_Face &)> &keep) {
  std::vector<TopoDS_Face> v;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    if (keep(TopoDS::Face(e.Current()))) v.push_back(TopoDS::Face(e.Current()));
  return v;
}

static TopoDS_Shape compound(const std::vector<TopoDS_Face> &fs) {
  BRep_Builder b;
  TopoDS_Compound c;
  b.MakeCompound(c);
  for (auto &f : fs) b.Add(c, f);
  return c;
}

// A planar face whose vertices all have coordinate `k` (0 x, 1 y, 2 z) equal to `v`.
static bool flat_at(const TopoDS_Face &f, int k, double v) {
  if (BRepAdaptor_Surface(f).GetType() != GeomAbs_Plane) return false;
  for (TopExp_Explorer e(f, TopAbs_VERTEX); e.More(); e.Next()) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(e.Current()));
    if (std::fabs(p.Coord(k + 1) - v) > 1e-9) return false;
  }
  return true;
}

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

static void emit(const std::string &name, const std::function<void(std::string &)> &run) {
  std::string s = "{\"name\":" + oracle::str(name) + ",";
  try {
    run(s);
  } catch (Standard_Failure &) {
    s += "\"e\":1}";
  }
  out.case_(s);
}

static void result(std::string &s, BRepFeat_MakePrism &mp) {
  const TopoDS_Shape &r = mp.IsDone() ? mp.Shape() : TopoDS_Shape();
  bool valid = false;
  double vol = 0, area = 0;
  if (!r.IsNull()) {
    valid = BRepCheck_Analyzer(r).IsValid();
    GProp_GProps gv, ga;
    BRepGProp::VolumeProperties(r, gv);
    BRepGProp::SurfaceProperties(r, ga);
    vol = gv.Mass();
    area = ga.Mass();
  }
  s += "\"done\":" + std::to_string(mp.IsDone() ? 1 : 0) + ",\"status\":" + std::to_string((int)mp.CurrentStatusError()) +
       ",\"solids\":" + std::to_string(count(r, TopAbs_SOLID)) + ",\"shells\":" + std::to_string(count(r, TopAbs_SHELL)) +
       ",\"faces\":" + std::to_string(count(r, TopAbs_FACE)) + ",\"edges\":" + std::to_string(count(r, TopAbs_EDGE)) +
       ",\"verts\":" + std::to_string(count(r, TopAbs_VERTEX)) + ",\"valid\":" + std::to_string(valid ? 1 : 0) +
       ",\"vol\":" + oracle::num(vol) + ",\"area\":" + oracle::num(area) +
       ",\"first\":" + std::to_string(mp.IsDone() ? mp.FirstShape().Extent() : 0) +
       ",\"last\":" + std::to_string(mp.IsDone() ? mp.LastShape().Extent() : 0) + ",\"brep\":\"" + brep_text(r) + "\"}";
}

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
