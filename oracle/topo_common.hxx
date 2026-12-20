// Shared helpers for the occt-topo oracles: stable ids for TShapes and datums (pointers differ per run, ids do
// not), and JSON for shapes and locations.
#pragma once
#include "oracle.hxx"
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_TShape.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopLoc_Location.hxx>
#include <TopLoc_Datum3D.hxx>
#include <gp_Trsf.hxx>
#include <gp_Ax1.hxx>
#include <map>
#include <string>
#include <cstdlib>

namespace topo {
using oracle::num;

struct Ids {
  std::map<const void *, int> tshape, datum;
  bool auto_datum = false;  // assign ids to unseen datums in first-seen order (else an unknown datum is an error)
  int tid(const TopoDS_Shape &s) {
    if (s.IsNull()) return -1;
    auto it = tshape.find(s.TShape().get());
    if (it != tshape.end()) return it->second;
    int id = (int)tshape.size();
    tshape[s.TShape().get()] = id;
    return id;
  }
  int did(const occ::handle<TopLoc_Datum3D> &d, bool may_add = false) {
    auto it = datum.find(d.get());
    if (it != datum.end()) return it->second;
    if (!may_add && !auto_datum) { std::fprintf(stderr, "unknown datum\n"); std::exit(2); }
    int id = (int)datum.size();
    datum[d.get()] = id;
    return id;
  }
  std::string loc(const TopLoc_Location &l) {
    std::string s = "[";
    TopLoc_Location x = l;
    bool f = true;
    while (!x.IsIdentity()) {
      if (!f) s += ",";
      f = false;
      s += "[" + std::to_string(did(x.FirstDatum())) + "," + std::to_string(x.FirstPower()) + "]";
      x = x.NextLocation();
    }
    return s + "]";
  }
  std::string shape_or_null(const TopoDS_Shape &s) { return s.IsNull() ? "null" : shape(s); }
  // [tshape id, orientation, location items]
  std::string shape(const TopoDS_Shape &s) {
    return "[" + std::to_string(tid(s)) + "," + std::to_string((int)s.Orientation()) + "," + loc(s.Location()) + "]";
  }
};

inline std::string trsf(const gp_Trsf &t) {
  const gp_Mat &m = t.HVectorialPart();
  const gp_XYZ &p = t.TranslationPart();
  std::string s = "[";
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j) s += num(m(i, j)) + ",";
  s += num(p.X()) + "," + num(p.Y()) + "," + num(p.Z()) + "," + num(t.ScaleFactor()) + "," +
       std::to_string((int)t.Form()) + "]";
  return s;
}

inline int flags(const TopoDS_Shape &s) {
  return (s.Free() ? 1 : 0) | (s.Modified() ? 2 : 0) | (s.Checked() ? 4 : 0) | (s.Orientable() ? 8 : 0) |
         (s.Closed() ? 16 : 0) | (s.Infinite() ? 32 : 0) | (s.Convex() ? 64 : 0) | (s.Locked() ? 128 : 0);
}

// A datum built from inputs the Rust side can rebuild bit for bit: rotation about (p, d) by a, then translation v,
// then optionally a scale about the origin. JSON spec: [px,py,pz,dx,dy,dz,a,vx,vy,vz,s] (s = 0: no scale).
struct DatumSpec {
  double v[11];
  gp_Trsf make() const {
    gp_Trsf r, t;
    r.SetRotation(gp_Ax1(gp_Pnt(v[0], v[1], v[2]), gp_Dir(v[3], v[4], v[5])), v[6]);
    t.SetTranslation(gp_Vec(v[7], v[8], v[9]));
    gp_Trsf x = t.Multiplied(r);
    if (v[10] != 0) {
      gp_Trsf sc;
      sc.SetScale(gp_Pnt(0, 0, 0), v[10]);
      x = x.Multiplied(sc);
    }
    return x;
  }
  std::string json() const {
    std::string s = "[";
    for (int i = 0; i < 11; ++i) s += (i ? "," : "") + num(v[i]);
    return s + "]";
  }
};

inline DatumSpec random_spec(oracle::Rng &r, bool scale) {
  DatumSpec d;
  d.v[0] = r.uniform(-10, 10); d.v[1] = r.uniform(-10, 10); d.v[2] = r.uniform(-10, 10);
  d.v[3] = r.uniform(0.1, 1); d.v[4] = r.uniform(-1, 1); d.v[5] = r.uniform(-1, 1);
  d.v[6] = r.uniform(-3, 3);
  d.v[7] = r.uniform(-50, 50); d.v[8] = r.uniform(-50, 50); d.v[9] = r.uniform(-50, 50);
  d.v[10] = scale ? r.uniform(0.5, 2) : 0;
  return d;
}
}  // namespace topo
