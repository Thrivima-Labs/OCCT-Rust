// BRepFeat_MakeRevol: revolved features about the z axis on a hub with stops. The profile is a rectangle in the
// plane y = 0 (x from 5 to 20, z from 0 to 4, its inner part inside the hub); angles turn from +x toward +y.
// Up to a stop (a 15° wedge out to radius 25, at three angles: a plane, so OCCT cuts by its half-space), up to a
// ball (not a plane: the Boolean way of BRepFeat_Form with its periodic selection), up to two stops at once, from
// one stop to another (planes, and balls), by an angle (fused, cut, alone), a full turn, and up to a stop within an
// angle. The inputs are rebuilt in crates/occt-feat/tests/feat_revol.rs from the case names.
// Case: see feat_common.hxx.
#include "feat_common.hxx"

#include <BRepFeat_MakeRevol.hxx>


static const gp_Ax1 AXIS(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));

static TopoDS_Shape hub() { return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 10, 10).Shape(); }

// The wedge between the half-planes at `from` and `from` + 15 degrees, out to radius 25, z from 0 to 10.
static TopoDS_Shape stop_at(double from_deg) {
  double a = from_deg * M_PI / 180;
  gp_Ax2 ax(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(std::cos(a), std::sin(a), 0));
  return BRepPrimAPI_MakeCylinder(ax, 25, 10, 15 * M_PI / 180).Shape();
}

// The planar face of `s` in the half-plane at `deg` about the z axis.
static TopoDS_Face half_plane_face(const TopoDS_Shape &s, double deg) {
  double a = deg * M_PI / 180, c = std::cos(a), sn = std::sin(a);
  return faces(s, [&](const TopoDS_Face &f) {
    if (BRepAdaptor_Surface(f).GetType() != GeomAbs_Plane) return false;
    for (TopExp_Explorer e(f, TopAbs_VERTEX); e.More(); e.Next()) {
      gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(e.Current()));
      if (std::fabs(p.X() * sn - p.Y() * c) > 1e-9 || p.X() * c + p.Y() * sn < -1e-9) return false;
    }
    return true;
  })[0];
}

static TopoDS_Shape ball_at(double deg, double r) {
  double a = deg * M_PI / 180;
  return BRepPrimAPI_MakeSphere(gp_Pnt(12.5 * std::cos(a), 12.5 * std::sin(a), 2), r).Shape();
}

static TopoDS_Face rib_profile() {
  return polygon({gp_Pnt(5, 0, 0), gp_Pnt(20, 0, 0), gp_Pnt(20, 0, 4), gp_Pnt(5, 0, 4)}, gp_Dir(0, -1, 0));
}

int main() {
  out.begin("feat_revol");

  // The rib turned until it meets a stop's face (a plane through the axis), the stop at three angles.
  for (double deg : {60.0, 120.0, 200.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "rib_stop%g", deg);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape base = BRepAlgoAPI_Fuse(hub(), stop_at(deg)).Shape();
      BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
      mr.Perform(half_plane_face(base, deg));
      result(s, mr);
    });
  }

  // The rib turned until it meets a ball, of two radii.
  for (double r : {3.0, 5.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "rib_ball_r%g", r);
    emit(nm, [&](std::string &s) {
      TopoDS_Shape base = BRepAlgoAPI_Fuse(hub(), ball_at(120, r)).Shape();
      TopoDS_Face ball = faces(base, [](const TopoDS_Face &f) { return BRepAdaptor_Surface(f).GetType() == GeomAbs_Sphere; })[0];
      BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
      mr.Perform(ball);
      result(s, mr);
    });
  }

  // Until two stops at once (a compound of their faces): it stops at the first.
  emit("rib_two_stops", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(hub(), stop_at(100)).Shape(), stop_at(230)).Shape();
    BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.Perform(compound({half_plane_face(base, 100), half_plane_face(base, 230)}));
    result(s, mr);
  });

  // From one stop to another: planes (the half-space way) and balls (the Boolean way).
  emit("rib_from_until_planes", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(hub(), stop_at(-60)).Shape(), stop_at(100)).Shape();
    BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.Perform(half_plane_face(base, -45), half_plane_face(base, 100));
    result(s, mr);
  });
  emit("rib_from_until_balls", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(hub(), ball_at(-50, 4)).Shape(), ball_at(110, 4)).Shape();
    std::vector<TopoDS_Face> b = faces(base, [](const TopoDS_Face &f) { return BRepAdaptor_Surface(f).GetType() == GeomAbs_Sphere; });
    // the ball at -50 degrees has y < 0
    TopoDS_Face from = b[0], until = b[1];
    for (TopExp_Explorer e(b[0], TopAbs_VERTEX); e.More(); e.Next())
      if (BRep_Tool::Pnt(TopoDS::Vertex(e.Current())).Y() > 0) std::swap(from, until);
    BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.Perform(from, until);
    result(s, mr);
  });

  // By an angle: fused, a groove cut into a ring, alone; and a full turn.
  emit("rib_angle90", [&](std::string &s) {
    BRepFeat_MakeRevol mr(hub(), rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.Perform(M_PI / 2);
    result(s, mr);
  });
  emit("groove_angle135", [&](std::string &s) {
    TopoDS_Shape ring = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 25, 10).Shape();
    TopoDS_Face prof = polygon({gp_Pnt(15, 0, 7), gp_Pnt(20, 0, 7), gp_Pnt(20, 0, 12), gp_Pnt(15, 0, 12)}, gp_Dir(0, -1, 0));
    BRepFeat_MakeRevol mr(ring, prof, TopoDS_Face(), AXIS, 0, false);
    mr.Perform(135 * M_PI / 180);
    result(s, mr);
  });
  emit("rib_alone_angle45", [&](std::string &s) {
    BRepFeat_MakeRevol mr(hub(), rib_profile(), TopoDS_Face(), AXIS, 2, false);
    mr.Perform(M_PI / 4);
    result(s, mr);
  });
  emit("rib_thru_all", [&](std::string &s) {
    BRepFeat_MakeRevol mr(hub(), rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.PerformThruAll();
    result(s, mr);
  });

  // Up to a stop within an angle: the stop a plane (OCCT then takes the Boolean way) and a ball.
  emit("rib_until_angle_plane", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(hub(), stop_at(120)).Shape();
    BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.PerformUntilAngle(half_plane_face(base, 120), 150 * M_PI / 180);
    result(s, mr);
  });
  emit("rib_until_angle_ball", [&](std::string &s) {
    TopoDS_Shape base = BRepAlgoAPI_Fuse(hub(), ball_at(120, 4)).Shape();
    TopoDS_Face ball = faces(base, [](const TopoDS_Face &f) { return BRepAdaptor_Surface(f).GetType() == GeomAbs_Sphere; })[0];
    BRepFeat_MakeRevol mr(base, rib_profile(), TopoDS_Face(), AXIS, 1, false);
    mr.PerformUntilAngle(ball, 170 * M_PI / 180);
    result(s, mr);
  });

  // A groove cut into a ring up to an unbounded plane through the axis at 100 degrees (made into a half-space).
  emit("groove_until_plane", [&](std::string &s) {
    TopoDS_Shape ring = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 25, 10).Shape();
    TopoDS_Face prof = polygon({gp_Pnt(15, 0, 7), gp_Pnt(20, 0, 7), gp_Pnt(20, 0, 12), gp_Pnt(15, 0, 12)}, gp_Dir(0, -1, 0));
    double a = 100 * M_PI / 180;
    BRepFeat_MakeRevol mr(ring, prof, TopoDS_Face(), AXIS, 0, false);
    mr.Perform(BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(-std::sin(a), std::cos(a), 0))).Face());
    result(s, mr);
  });

  out.end();
  return 0;
}
