// Structural fingerprint of a B-rep shape for the occt-prim oracles, mirrored by crates/occt-prim/tests/common.
//
// A shape becomes one JSON object:
//   "root": [tid, orientation, lid]
//   "ts":   TShapes in first-visit (pre-order DFS) order: {"t": type, "f": flags, "ch": [[tid, ori, lid], ...],
//           and for a vertex "v": [x, y, z, tol, [point reps]], an edge "e": [tol, SameParameter, SameRange,
//           Degenerated, [curve reps]], a face "fa": [surface id, lid, tol, NaturalRestriction]}
//   "locs": distinct locations (TopLoc IsEqual) in first-seen order: [[datum id, power]..., 12 trsf values]
//   "c3", "c2", "s": 3D curves, 2D curves and surfaces in first-seen order (shared handles appear once), each a
//           flat array: a kind letter and the defining data (see dump_* below)
//   "ex":   explorer occurrence counts for VERTEX, EDGE, WIRE, FACE, SHELL, SOLID, and MapShapes extents.
// Ids are first-seen indices, so two shapes built in the same order by OCCT and the port have the same JSON when
// they have the same structure, sharing, orientations, locations, flags and geometry (floats printed %.17g).
#pragma once
#include "oracle.hxx"
#include <BRep_Builder.hxx>
#include <BRep_Curve3D.hxx>
#include <BRep_CurveOn2Surfaces.hxx>
#include <BRep_CurveOnClosedSurface.hxx>
#include <BRep_CurveOnSurface.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <BRep_GCurve.hxx>
#include <BRep_PointOnCurve.hxx>
#include <BRep_PointOnCurveOnSurface.hxx>
#include <BRep_PointOnSurface.hxx>
#include <BRep_PointRepresentation.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_TFace.hxx>
#include <BRep_TVertex.hxx>
#include <BRep_Tool.hxx>
#include <BRepTools.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Datum3D.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_TShape.hxx>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace prim {
using oracle::num;

inline std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

struct W {  // comma-separated items
  std::string s;
  void raw(const std::string &x) { if (!s.empty()) s += ","; s += x; }
  void n(double v) { raw(num(v)); }
  void i(long v) { raw(std::to_string(v)); }
  void k(const char *x) { raw(std::string("\"") + x + "\""); }
  void xyz(const gp_XYZ &p) { n(p.X()); n(p.Y()); n(p.Z()); }
  void xy(const gp_XY &p) { n(p.X()); n(p.Y()); }
  std::string arr() const { return "[" + s + "]"; }
};

struct Fp {
  std::map<const void *, int> tsh, dat, c3, c2, su;
  std::vector<TopLoc_Location> locs;
  std::vector<std::string> ts, locj, c3j, c2j, sj;

  int did(const occ::handle<TopLoc_Datum3D> &d) {
    auto it = dat.find(d.get());
    if (it != dat.end()) return it->second;
    int id = (int)dat.size();
    dat[d.get()] = id;
    return id;
  }
  int lid(const TopLoc_Location &l) {
    for (size_t i = 0; i < locs.size(); ++i)
      if (locs[i].IsEqual(l)) return (int)i;
    W w;
    TopLoc_Location x = l;
    while (!x.IsIdentity()) {
      W it;
      it.i(did(x.FirstDatum()));
      it.i(x.FirstPower());
      w.raw(it.arr());
      x = x.NextLocation();
    }
    const gp_Trsf &t = l.Transformation();
    for (int r = 1; r <= 3; ++r)
      for (int c = 1; c <= 4; ++c) w.n(t.Value(r, c));
    locs.push_back(l);
    locj.push_back(w.arr());
    return (int)locs.size() - 1;
  }

  static void ax2(W &w, const gp_Ax2 &a) {
    w.xyz(a.Location().XYZ()); w.xyz(a.Direction().XYZ()); w.xyz(a.XDirection().XYZ()); w.xyz(a.YDirection().XYZ());
  }
  static void ax3(W &w, const gp_Ax3 &a) {
    w.xyz(a.Location().XYZ()); w.xyz(a.Direction().XYZ()); w.xyz(a.XDirection().XYZ()); w.xyz(a.YDirection().XYZ());
  }
  static void ax22d(W &w, const gp_Ax22d &a) {
    w.xy(a.Location().XY()); w.xy(a.XDirection().XY()); w.xy(a.YDirection().XY());
  }

  std::string curve(const occ::handle<Geom_Curve> &c) {
    W w;
    if (auto l = occ::down_cast<Geom_Line>(c)) {
      w.k("L"); w.xyz(l->Position().Location().XYZ()); w.xyz(l->Position().Direction().XYZ());
    } else if (auto ci = occ::down_cast<Geom_Circle>(c)) {
      w.k("C"); ax2(w, ci->Position()); w.n(ci->Radius());
    } else if (auto e = occ::down_cast<Geom_Ellipse>(c)) {
      w.k("E"); ax2(w, e->Position()); w.n(e->MajorRadius()); w.n(e->MinorRadius());
    } else if (auto t = occ::down_cast<Geom_TrimmedCurve>(c)) {
      w.k("T"); w.raw(curve(t->BasisCurve())); w.n(t->FirstParameter()); w.n(t->LastParameter());
    } else if (auto b = occ::down_cast<Geom_BSplineCurve>(c)) {
      w.k("B"); w.i(b->Degree()); w.i(b->IsPeriodic()); w.i(b->IsRational()); w.i(b->NbPoles()); w.i(b->NbKnots());
      for (int i = 1; i <= b->NbPoles(); ++i) w.xyz(b->Pole(i).XYZ());
      for (int i = 1; i <= b->NbPoles(); ++i) w.n(b->Weight(i));
      for (int i = 1; i <= b->NbKnots(); ++i) { w.n(b->Knot(i)); w.i(b->Multiplicity(i)); }
    } else if (auto z = occ::down_cast<Geom_BezierCurve>(c)) {
      w.k("Z"); w.i(z->NbPoles());
      for (int i = 1; i <= z->NbPoles(); ++i) { w.xyz(z->Pole(i).XYZ()); w.n(z->Weight(i)); }
    } else {
      w.k("?"); w.raw(jstr(c->DynamicType()->Name()));
    }
    return w.arr();
  }
  std::string pcurve(const occ::handle<Geom2d_Curve> &c) {
    W w;
    if (auto l = occ::down_cast<Geom2d_Line>(c)) {
      w.k("L"); w.xy(l->Position().Location().XY()); w.xy(l->Position().Direction().XY());
    } else if (auto ci = occ::down_cast<Geom2d_Circle>(c)) {
      w.k("C"); ax22d(w, ci->Position()); w.n(ci->Radius());
    } else if (auto e = occ::down_cast<Geom2d_Ellipse>(c)) {
      w.k("E"); ax22d(w, e->Position()); w.n(e->MajorRadius()); w.n(e->MinorRadius());
    } else if (auto t = occ::down_cast<Geom2d_TrimmedCurve>(c)) {
      w.k("T"); w.raw(pcurve(t->BasisCurve())); w.n(t->FirstParameter()); w.n(t->LastParameter());
    } else if (auto b = occ::down_cast<Geom2d_BSplineCurve>(c)) {
      w.k("B"); w.i(b->Degree()); w.i(b->IsPeriodic()); w.i(b->IsRational()); w.i(b->NbPoles()); w.i(b->NbKnots());
      for (int i = 1; i <= b->NbPoles(); ++i) w.xy(b->Pole(i).XY());
      for (int i = 1; i <= b->NbPoles(); ++i) w.n(b->Weight(i));
      for (int i = 1; i <= b->NbKnots(); ++i) { w.n(b->Knot(i)); w.i(b->Multiplicity(i)); }
    } else if (auto z = occ::down_cast<Geom2d_BezierCurve>(c)) {
      w.k("Z"); w.i(z->NbPoles());
      for (int i = 1; i <= z->NbPoles(); ++i) { w.xy(z->Pole(i).XY()); w.n(z->Weight(i)); }
    } else {
      w.k("?"); w.raw(jstr(c->DynamicType()->Name()));
    }
    return w.arr();
  }
  std::string surface(const occ::handle<Geom_Surface> &s) {
    W w;
    if (auto p = occ::down_cast<Geom_Plane>(s)) {
      w.k("P"); ax3(w, p->Position());
    } else if (auto c = occ::down_cast<Geom_CylindricalSurface>(s)) {
      w.k("Y"); ax3(w, c->Position()); w.n(c->Radius());
    } else if (auto k = occ::down_cast<Geom_ConicalSurface>(s)) {
      w.k("K"); ax3(w, k->Position()); w.n(k->SemiAngle()); w.n(k->RefRadius());
    } else if (auto sp = occ::down_cast<Geom_SphericalSurface>(s)) {
      w.k("S"); ax3(w, sp->Position()); w.n(sp->Radius());
    } else if (auto t = occ::down_cast<Geom_ToroidalSurface>(s)) {
      w.k("O"); ax3(w, t->Position()); w.n(t->MajorRadius()); w.n(t->MinorRadius());
    } else if (auto x = occ::down_cast<Geom_SurfaceOfLinearExtrusion>(s)) {
      w.k("X"); w.raw(curve(x->BasisCurve())); w.xyz(x->Direction().XYZ());
    } else if (auto r = occ::down_cast<Geom_SurfaceOfRevolution>(s)) {
      w.k("R"); w.raw(curve(r->BasisCurve())); w.xyz(r->Location().XYZ()); w.xyz(r->Direction().XYZ());
    } else if (auto rt = occ::down_cast<Geom_RectangularTrimmedSurface>(s)) {
      double u1, u2, v1, v2;
      rt->Bounds(u1, u2, v1, v2);
      w.k("RT"); w.raw(surface(rt->BasisSurface())); w.n(u1); w.n(u2); w.n(v1); w.n(v2);
    } else {
      w.k("?"); w.raw(jstr(s->DynamicType()->Name()));
    }
    return w.arr();
  }
  int c3id(const occ::handle<Geom_Curve> &c) {
    if (c.IsNull()) return -1;
    auto it = c3.find(c.get());
    if (it != c3.end()) return it->second;
    int id = (int)c3j.size();
    c3[c.get()] = id;
    c3j.push_back(curve(c));
    return id;
  }
  int c2id(const occ::handle<Geom2d_Curve> &c) {
    if (c.IsNull()) return -1;
    auto it = c2.find(c.get());
    if (it != c2.end()) return it->second;
    int id = (int)c2j.size();
    c2[c.get()] = id;
    c2j.push_back(pcurve(c));
    return id;
  }
  int sid(const occ::handle<Geom_Surface> &s) {
    if (s.IsNull()) return -1;
    auto it = su.find(s.get());
    if (it != su.end()) return it->second;
    int id = (int)sj.size();
    su[s.get()] = id;
    sj.push_back(surface(s));
    return id;
  }

  static int flags(const TopoDS_Shape &s) {
    return (s.Free() ? 1 : 0) | (s.Modified() ? 2 : 0) | (s.Checked() ? 4 : 0) | (s.Orientable() ? 8 : 0) |
           (s.Closed() ? 16 : 0) | (s.Infinite() ? 32 : 0) | (s.Convex() ? 64 : 0) | (s.Locked() ? 128 : 0);
  }

  std::string ref(const TopoDS_Shape &s) {
    W w;
    w.i(visit(s));
    w.i((int)s.Orientation());
    w.i(lid(s.Location()));
    return w.arr();
  }

  int visit(const TopoDS_Shape &s) {
    auto it = tsh.find(s.TShape().get());
    if (it != tsh.end()) return it->second;
    int id = (int)ts.size();
    tsh[s.TShape().get()] = id;
    ts.push_back("");
    W ch;
    for (TopoDS_Iterator i(s, false, false); i.More(); i.Next()) ch.raw(ref(i.Value()));
    std::string r = "{\"t\":" + std::to_string((int)s.ShapeType()) + ",\"f\":" + std::to_string(flags(s)) +
                    ",\"ch\":" + ch.arr();
    if (s.ShapeType() == TopAbs_VERTEX) {
      auto tv = occ::down_cast<BRep_TVertex>(s.TShape());
      W v;
      v.xyz(tv->Pnt().XYZ());
      v.n(tv->Tolerance());
      W prs;
      for (auto p = tv->Points().cbegin(); p != tv->Points().cend(); ++p) {
        const occ::handle<BRep_PointRepresentation> &pr = *p;
        W q;
        if (pr->IsPointOnCurve()) {
          q.k("PC"); q.n(pr->Parameter()); q.i(c3id(pr->Curve()));
        } else if (pr->IsPointOnCurveOnSurface()) {
          q.k("PCS"); q.n(pr->Parameter()); q.i(c2id(pr->PCurve())); q.i(sid(pr->Surface()));
        } else {
          q.k("PS"); q.n(pr->Parameter()); q.n(pr->Parameter2()); q.i(sid(pr->Surface()));
        }
        q.i(lid(pr->Location()));
        prs.raw(q.arr());
      }
      v.raw(prs.arr());
      r += ",\"v\":" + v.arr();
    } else if (s.ShapeType() == TopAbs_EDGE) {
      auto te = occ::down_cast<BRep_TEdge>(s.TShape());
      W e;
      e.n(te->Tolerance());
      e.i(te->SameParameter());
      e.i(te->SameRange());
      e.i(te->Degenerated());
      W crs;
      for (auto c = te->Curves().cbegin(); c != te->Curves().cend(); ++c) {
        const occ::handle<BRep_CurveRepresentation> &cr = *c;
        W q;
        if (cr->IsCurve3D()) {
          auto gc = occ::down_cast<BRep_GCurve>(cr);
          q.k("C3"); q.i(lid(cr->Location())); q.n(gc->First()); q.n(gc->Last()); q.i(c3id(cr->Curve3D()));
        } else if (cr->IsCurveOnClosedSurface()) {
          auto cc = occ::down_cast<BRep_CurveOnClosedSurface>(cr);
          gp_Pnt2d a, b, c2, d;
          cc->UVPoints(a, b);
          cc->UVPoints2(c2, d);
          q.k("CC"); q.i(lid(cr->Location())); q.n(cc->First()); q.n(cc->Last()); q.i(c2id(cc->PCurve()));
          q.i(c2id(cc->PCurve2())); q.i(sid(cc->Surface())); q.i((int)cc->Continuity());
          q.xy(a.XY()); q.xy(b.XY()); q.xy(c2.XY()); q.xy(d.XY());
        } else if (cr->IsCurveOnSurface()) {
          auto cs = occ::down_cast<BRep_CurveOnSurface>(cr);
          gp_Pnt2d a, b;
          cs->UVPoints(a, b);
          q.k("CS"); q.i(lid(cr->Location())); q.n(cs->First()); q.n(cs->Last()); q.i(c2id(cs->PCurve()));
          q.i(sid(cs->Surface())); q.xy(a.XY()); q.xy(b.XY());
        } else if (cr->IsRegularity()) {
          q.k("R"); q.i(lid(cr->Location())); q.i(sid(cr->Surface())); q.i(sid(cr->Surface2()));
          q.i(lid(cr->Location2())); q.i((int)cr->Continuity());
        } else {
          q.k("?");
        }
        crs.raw(q.arr());
      }
      e.raw(crs.arr());
      r += ",\"e\":" + e.arr();
    } else if (s.ShapeType() == TopAbs_FACE) {
      auto tf = occ::down_cast<BRep_TFace>(s.TShape());
      W f;
      f.i(sid(tf->Surface()));
      f.i(lid(tf->Location()));
      f.n(tf->Tolerance());
      f.i(tf->NaturalRestriction());
      r += ",\"fa\":" + f.arr();
    }
    ts[id] = r + "}";
    return id;
  }

  static std::string join(const std::vector<std::string> &v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += v[i]; }
    return s + "]";
  }

  std::string json(const TopoDS_Shape &s) {
    if (s.IsNull()) return "null";
    std::string root = ref(s);
    W ex;
    for (TopAbs_ShapeEnum t : {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_WIRE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID}) {
      int n = 0;
      for (TopExp_Explorer e(s, t); e.More(); e.Next()) ++n;
      TopTools_IndexedMapOfShape m;
      TopExp::MapShapes(s, t, m);
      ex.i(n);
      ex.i(m.Extent());
    }
    return "{\"root\":" + root + ",\"ts\":" + join(ts) + ",\"locs\":" + join(locj) + ",\"c3\":" + join(c3j) +
           ",\"c2\":" + join(c2j) + ",\"s\":" + join(sj) + ",\"ex\":" + ex.arr() + "}";
  }
};

// One fingerprint per call (fresh ids).
inline std::string fp(const TopoDS_Shape &s) {
  Fp f;
  return f.json(s);
}

inline std::string brep_text(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}

inline TopoDS_Shape brep_read(const std::string &text) {
  std::istringstream is(text);
  TopoDS_Shape s;
  BRep_Builder B;
  BRepTools::Read(s, is, B);
  return s;
}
}  // namespace prim
