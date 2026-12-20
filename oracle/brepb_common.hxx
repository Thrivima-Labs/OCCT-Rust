// Shared by the occt-brepbuilder oracles. Every case carries its inputs (curves on edges, surfaces on faces,
// vertices, edges, wires) as a compound written with BRepTools::Write in "in"; OCCT reads it back and builds from
// the read-back shapes, so both sides start from the very same bits. Each op records the builder's error enum
// value ("e"), the result written with BRepTools::Write format 3 ("s", "" when not done) and whether it threw
// ("x"). Children of the input compound are referenced by index (TopoDS_Iterator order; -1 = a null shape).
#pragma once
#include "badapt_common.hxx"
#include <BRepLib.hxx>
#include <BRepLib_MakeEdge.hxx>
#include <BRepLib_MakePolygon.hxx>
#include <BRepLib_MakeVertex.hxx>
#include <BRepLib_MakeWire.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Compound.hxx>

namespace bb {
using namespace ba;

inline std::string text(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}

/// The input compound read back, and its children by index.
struct Inputs {
  std::string brep;
  std::vector<TopoDS_Shape> items;
  explicit Inputs(const std::vector<TopoDS_Shape> &in) {
    BRep_Builder B;
    TopoDS_Compound c;
    B.MakeCompound(c);
    for (auto &s : in) B.Add(c, s);
    if (std::getenv("BB_DEBUG")) std::fprintf(stderr, "%s\n----\n", text(c).c_str());
    TopoDS_Shape rb = roundTrip(c, brep);
    for (TopoDS_Iterator it(rb); it.More(); it.Next()) items.push_back(it.Value());
  }
  TopoDS_Vertex v(int i) const { return i < 0 ? TopoDS_Vertex() : TopoDS::Vertex(items[i]); }
  TopoDS_Edge e(int i) const { return TopoDS::Edge(items[i]); }
};

/// The ops of one case.
struct Ops {
  std::string s;
  int n = 0, done = 0, thrown = 0;
  /// f runs the op and returns (error code, result shape or null).
  template <class F> void op(const std::string &name, const V &a, F &&f) {
    std::string rec = "{\"o\":" + oracle::str(name) + ",\"a\":" + oracle::arr(a);
    try {
      std::pair<int, TopoDS_Shape> res = f();
      rec += ",\"e\":" + std::to_string(res.first) + ",\"s\":" + jstr(res.second.IsNull() ? "" : text(res.second));
      if (!res.second.IsNull()) ++done;
    } catch (const Standard_Failure &) {
      rec += ",\"x\":1";
      ++thrown;
    }
    s += (n++ ? ",\n" : "") + rec + "}";
  }
};

inline gp_Pnt noisy(Rng &r, const gp_Pnt &p) {
  static const double lv[] = {0, 0, 1e-9, 1e-8, 1e-6, 1e-4, 1e-2};
  double d = lv[r.next() % 7];
  if (d == 0) return p;
  return p.Translated(gp_Vec(bdir(r)) * d);
}
inline double vtol(Rng &r) {
  static const double t[] = {1e-7, 1e-7, 1e-6, 1e-5, 1e-3, 1e-1};
  return t[r.next() % 6];
}
}  // namespace bb
