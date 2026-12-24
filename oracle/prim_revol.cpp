// BRepPrimAPI_MakeRevol (BRepSweep_Revol / BRepSweep_Rotation): the rotational sweep of a face, a wire, an edge
// or a vertex. Profiles in the plane y = 0 turned about the z axis (unless the name says otherwise): rectangles off
// the axis and on it (planes, cylinders, discs), triangles (cones, a tip on the axis, two cones sharing a pole),
// discs (tori, both orientations), a half disc (sphere), a Bezier side (surface of revolution), a face with a hole
// (a full turn splits the shell in two), a skew axis (hyperboloids), a located profile, an open wire, a lone edge,
// a lone vertex, and a profile crossing the axis (CheckValidity refuses it). Angles: partial, negative, full.
// A few again with Copy (copy_ prefix).
// The inputs are rebuilt in crates/occt-prim/tests/revol_golden.rs from the case names.
// Case: name, done, counts, validity, volume, area, the counts of FirstShape / LastShape, Generated / IsDeleted of
// the profile's edges and vertices, .brep of the result.
#include "feat_common.hxx"

#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <Geom_BezierCurve.hxx>
#include <TColgp_Array1OfPnt.hxx>

static const gp_Dir NY(0, -1, 0);

static void revol(std::string &s, const TopoDS_Shape &prof, const gp_Ax1 &ax, double deg, bool copy = false) {
  BRepPrimAPI_MakeRevol mr(prof, ax, deg * M_PI / 180, copy);
  bool done = mr.IsDone();
  TopoDS_Shape r = done ? mr.Shape() : TopoDS_Shape();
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
  TopoDS_Shape f = done ? mr.FirstShape() : TopoDS_Shape(), l = done ? mr.LastShape() : TopoDS_Shape();
  // Generated / IsDeleted of the profile's edges, then its vertices, in explorer order.
  std::string gen;
  if (done)
    for (TopAbs_ShapeEnum t : {TopAbs_EDGE, TopAbs_VERTEX})
      for (TopExp_Explorer e(prof, t); e.More(); e.Next())
        gen += std::to_string(mr.Generated(e.Current()).Extent()) + (mr.IsDeleted(e.Current()) ? "d" : "") + " ";
  s += "\"done\":" + std::to_string(done ? 1 : 0) + ",\"null\":" + std::to_string(r.IsNull() ? 1 : 0) +
       ",\"solids\":" + std::to_string(count(r, TopAbs_SOLID)) + ",\"shells\":" + std::to_string(count(r, TopAbs_SHELL)) +
       ",\"faces\":" + std::to_string(count(r, TopAbs_FACE)) + ",\"edges\":" + std::to_string(count(r, TopAbs_EDGE)) +
       ",\"verts\":" + std::to_string(count(r, TopAbs_VERTEX)) + ",\"valid\":" + std::to_string(valid ? 1 : 0) +
       ",\"vol\":" + oracle::num(vol) + ",\"area\":" + oracle::num(area) +
       ",\"first_faces\":" + std::to_string(count(f, TopAbs_FACE)) + ",\"first_edges\":" + std::to_string(count(f, TopAbs_EDGE)) +
       ",\"last_faces\":" + std::to_string(count(l, TopAbs_FACE)) + ",\"last_edges\":" + std::to_string(count(l, TopAbs_EDGE)) +
       ",\"gen\":\"" + gen + "\",\"brep\":\"" + brep_text(r) + "\"}";
}

static TopoDS_Edge seg(const gp_Pnt &a, const gp_Pnt &b) { return BRepBuilderAPI_MakeEdge(a, b).Edge(); }

static TopoDS_Face from_edges(const std::vector<TopoDS_Edge> &es, const gp_Pnt &o, const gp_Dir &n) {
  BRepBuilderAPI_MakeWire mw;
  for (auto &e : es) mw.Add(e);
  return plane_face(o, n, mw.Wire());
}

int main() {
  out.begin("prim_revol");
  const gp_Ax1 Z(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  auto rect = [](double x0, double x1, double z0, double z1) {
    return polygon({gp_Pnt(x0, 0, z0), gp_Pnt(x1, 0, z0), gp_Pnt(x1, 0, z1), gp_Pnt(x0, 0, z1)}, NY);
  };

  for (double deg : {90.0, 360.0, -60.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "rect_off_%g", deg);
    emit(nm, [&](std::string &s) { revol(s, rect(5, 20, 0, 4), Z, deg); });
  }
  for (double deg : {360.0, 120.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "rect_on_axis_%g", deg);
    emit(nm, [&](std::string &s) { revol(s, rect(0, 10, 0, 6), Z, deg); });
  }
  for (double deg : {360.0, 45.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "tri_cone_%g", deg);
    emit(nm, [&](std::string &s) {
      revol(s, polygon({gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0), gp_Pnt(0, 0, 10)}, NY), Z, deg);
    });
  }
  emit("tri_off_250", [&](std::string &s) {
    revol(s, polygon({gp_Pnt(5, 0, 0), gp_Pnt(12, 0, 0), gp_Pnt(5, 0, 7)}, NY), Z, 250);
  });
  for (double deg : {360.0, 70.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "fan_%g", deg);
    emit(nm, [&](std::string &s) {
      revol(s, polygon({gp_Pnt(0, 0, 0), gp_Pnt(6, 0, 2), gp_Pnt(6, 0, 6)}, NY), Z, deg);
    });
  }
  for (double deg : {360.0, 90.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "torus_%g", deg);
    emit(nm, [&](std::string &s) { revol(s, disk(gp_Pnt(15, 0, 5), NY, 3), Z, deg); });
  }
  emit("torus_flip_200", [&](std::string &s) { revol(s, disk(gp_Pnt(15, 0, 5), gp_Dir(0, 1, 0), 3), Z, 200); });
  for (double deg : {360.0, 100.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "sphere_%g", deg);
    emit(nm, [&](std::string &s) {
      // From the south pole through +x to the north pole, closed along the axis.
      gp_Circ c(gp_Ax2(gp_Pnt(0, 0, 0), NY, gp_Dir(0, 0, -1)), 5);
      TopoDS_Edge arc = BRepBuilderAPI_MakeEdge(c, 0, M_PI).Edge();
      revol(s, from_edges({arc, seg(gp_Pnt(0, 0, 5), gp_Pnt(0, 0, -5))}, gp_Pnt(0, 0, 0), NY), Z, deg);
    });
  }
  for (double deg : {360.0, 150.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "bezier_%g", deg);
    emit(nm, [&](std::string &s) {
      TColgp_Array1OfPnt poles(1, 3);
      poles(1) = gp_Pnt(15, 0, 0);
      poles(2) = gp_Pnt(20, 0, 4);
      poles(3) = gp_Pnt(12, 0, 8);
      TopoDS_Edge bz = BRepBuilderAPI_MakeEdge(occ::handle<Geom_BezierCurve>(new Geom_BezierCurve(poles))).Edge();
      revol(s,
            from_edges({seg(gp_Pnt(5, 0, 0), gp_Pnt(15, 0, 0)), bz, seg(gp_Pnt(12, 0, 8), gp_Pnt(5, 0, 8)),
                        seg(gp_Pnt(5, 0, 8), gp_Pnt(5, 0, 0))},
                       gp_Pnt(5, 0, 0), NY),
            Z, deg);
    });
  }
  for (double deg : {360.0, 90.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "hole_%g", deg);
    emit(nm, [&](std::string &s) {
      TopoDS_Face f = rect(10, 20, -5, 5);
      TopoDS_Edge ce = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(15, 0, 0), NY), 2)).Edge();
      TopoDS_Wire hw = BRepBuilderAPI_MakeWire(ce).Wire();
      hw.Reverse();
      BRepBuilderAPI_MakeFace mf(f, hw);
      revol(s, mf.Face(), Z, deg);
    });
  }
  emit("skew_axis_120", [&](std::string &s) {
    revol(s, rect(5, 20, 0, 4), gp_Ax1(gp_Pnt(0, -1, 0), gp_Dir(0, 0, 1)), 120);
  });
  emit("tilted_axis_80", [&](std::string &s) {
    revol(s, rect(5, 20, 0, 4), gp_Ax1(gp_Pnt(1, 0, -2), gp_Dir(0.2, 0, 1)), 80);
  });
  emit("rect_located_90", [&](std::string &s) {
    gp_Trsf t;
    t.SetTranslation(gp_Vec(0, 0, 3));
    revol(s, rect(5, 20, 0, 4).Moved(TopLoc_Location(t)), Z, 90);
  });
  emit("wire_open_180", [&](std::string &s) {
    BRepBuilderAPI_MakePolygon mp(gp_Pnt(5, 0, 0), gp_Pnt(10, 0, 5), gp_Pnt(10, 0, 10));
    revol(s, mp.Wire(), Z, 180);
  });
  emit("edge_300", [&](std::string &s) { revol(s, seg(gp_Pnt(3, 0, 0), gp_Pnt(8, 0, 6)), Z, 300); });
  emit("edge_on_axis_end_360", [&](std::string &s) { revol(s, seg(gp_Pnt(0, 0, 0), gp_Pnt(8, 0, 6)), Z, 360); });
  emit("vertex_90", [&](std::string &s) { revol(s, BRepBuilderAPI_MakeVertex(gp_Pnt(7, 0, 2)).Vertex(), Z, 90); });
  // With Copy: the profile is copied, the full turn's plane faces are reported by Generated.
  for (double deg : {360.0, 90.0}) {
    char nm[64];
    std::snprintf(nm, sizeof nm, "copy_rect_off_%g", deg);
    emit(nm, [&](std::string &s) { revol(s, rect(5, 20, 0, 4), Z, deg, true); });
    std::snprintf(nm, sizeof nm, "copy_rect_on_axis_%g", deg);
    emit(nm, [&](std::string &s) { revol(s, rect(0, 10, 0, 6), Z, deg, true); });
    std::snprintf(nm, sizeof nm, "copy_fan_%g", deg);
    emit(nm, [&](std::string &s) {
      revol(s, polygon({gp_Pnt(0, 0, 0), gp_Pnt(6, 0, 2), gp_Pnt(6, 0, 6)}, NY), Z, deg, true);
    });
  }
  emit("crossing_axis", [&](std::string &s) { revol(s, rect(-5, 5, 0, 4), Z, 90); });

  out.end();
}
