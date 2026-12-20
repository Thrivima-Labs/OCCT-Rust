// Shared by the occt-brepadaptor oracles (oracle/badapt*.cpp): random shapes (solids, faces on every surface kind
// including B-spline, extrusion and revolution surfaces, faces with free pcurve-only edges, polygon and chained
// wires in shuffled order), all optionally moved by a rigid location, and the query sequences run on an
// Adaptor3d_Curve / Adaptor3d_Surface. Every case carries its shape as BRepTools::Write text in "brep"; OCCT
// queries the shape it reads back from that text, as the Rust test does.
//
// A record is {"k":kind,"i":[ints],"v":[values],"x":[query ids that threw]}: queries are numbered in call order,
// a query that throws adds nothing to "v" and its id to "x". Queries that OCCT guards with *_Raise_if only (compiled
// out in the release build, so undefined behaviour on bad input) are only made when their precondition holds.
#pragma once
#include "extrema_common.hxx"
#include "bnd_common.hxx"
#include <Adaptor3d_Curve.hxx>
#include <Adaptor3d_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <algorithm>
#include <sstream>

namespace ba {
using gpo::V;
using gpo::put;
using oracle::Rng;
using bndo::bdir;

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
inline std::string iarr(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}

/// One record: the values of the queries that returned, the ids of those that threw.
struct Rec {
  V v;
  std::vector<int> x;
  int id = 0;
  template <class F> void q(F &&f) {
    V tmp;
    int me = id++;
    try {
      f(tmp);
    } catch (const Standard_Failure &) {
      x.push_back(me);
      return;
    }
    v.insert(v.end(), tmp.begin(), tmp.end());
  }
  std::string json(const char *kind, const std::vector<int> &ints) const {
    return std::string("{\"k\":\"") + kind + "\",\"i\":" + iarr(ints) + ",\"v\":" + oracle::arr(v) + ",\"x\":" + iarr(x) + "}";
  }
};

inline double len(Rng &r) { return r.next() % 6 == 0 ? r.uniform(1e-2, 1e-1) : r.uniform(0.5, 50); }
inline gp_Ax2 axes(Rng &r) {
  gp_Pnt p = gpo::pnt(r);
  gp_Dir n = bdir(r), x;
  for (;;) { x = bdir(r); if (!n.IsParallel(x, 1e-3)) break; }
  return gp_Ax2(p, n, x);
}
inline gp_Ax3 bax3(Rng &r) { gp_Ax3 a(axes(r)); if (r.next() % 4 == 0) a.YReverse(); return a; }
inline double ang(Rng &r) { return r.next() % 3 == 0 ? 2 * M_PI : r.uniform(0.1, 2 * M_PI); }
inline gp_Trsf rigid(Rng &r) {
  gp_Trsf t;
  t.SetRotation(gp_Ax1(gpo::pnt(r), bdir(r)), r.uniform(-M_PI, M_PI));
  gp_Trsf t2;
  t2.SetTranslation(gp_Vec(gpo::xyz(r)));
  return t2 * t;
}

inline TopoDS_Shape solid(Rng &r) {
  switch (r.next() % 6) {
    case 0: return BRepPrimAPI_MakeBox(axes(r), len(r), len(r), len(r)).Shape();
    case 1: return BRepPrimAPI_MakeWedge(axes(r), len(r), len(r), len(r), r.uniform(0, 10)).Shape();
    case 2: return BRepPrimAPI_MakeCylinder(axes(r), len(r), len(r), ang(r)).Shape();
    case 3: { double r1 = len(r), r2 = r.next() % 3 == 0 ? 0.0 : len(r); if (r1 == r2) r2 = r1 * 0.5; return BRepPrimAPI_MakeCone(axes(r), r1, r2, len(r), ang(r)).Shape(); }
    case 4: {
      double a1 = r.next() % 2 ? -M_PI / 2 : r.uniform(-M_PI / 2, 0), a2 = r.next() % 2 ? M_PI / 2 : r.uniform(0.05, M_PI / 2);
      return BRepPrimAPI_MakeSphere(axes(r), len(r), a1, a2, ang(r)).Shape();
    }
    default: { double R = len(r) + 1; double rr = R * r.uniform(0.05, 0.9); return BRepPrimAPI_MakeTorus(axes(r), R, rr, ang(r)).Shape(); }
  }
}

/// A random clamped B-spline surface (sometimes rational, with repeated interior knots).
inline occ::handle<Geom_BSplineSurface> bsurf(Rng &r) {
  auto knots = [&](int deg, NCollection_Array1<double> *&k, NCollection_Array1<int> *&m, int &np) {
    int ni = (int)(r.next() % 4);
    std::vector<double> kv{0.0};
    std::vector<int> mv{deg + 1};
    double t = 0;
    np = deg + 1;
    for (int i = 0; i < ni; ++i) {
      t += r.uniform(0.2, 2);
      int mu = 1 + (int)(r.next() % deg);
      kv.push_back(t); mv.push_back(mu); np += mu;
    }
    t += r.uniform(0.2, 2);
    kv.push_back(t); mv.push_back(deg + 1);
    double s = r.next() % 3 == 0 ? r.uniform(-5, 5) : 0.0;
    k = new NCollection_Array1<double>(1, (int)kv.size());
    m = new NCollection_Array1<int>(1, (int)kv.size());
    for (size_t i = 0; i < kv.size(); ++i) { (*k)((int)i + 1) = kv[i] + s; (*m)((int)i + 1) = mv[i]; }
  };
  int du = 1 + (int)(r.next() % 3), dv = 1 + (int)(r.next() % 3);
  NCollection_Array1<double> *uk, *vk; NCollection_Array1<int> *um, *vm; int nu, nv;
  knots(du, uk, um, nu); knots(dv, vk, vm, nv);
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  double sx = r.uniform(1, 10), sy = r.uniform(1, 10);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) {
      p(i, j) = gp_Pnt(i * sx + r.uniform(-1, 1), j * sy + r.uniform(-1, 1), r.uniform(-5, 5));
      w(i, j) = r.uniform(0.5, 2);
    }
  occ::handle<Geom_BSplineSurface> s = r.next() % 3 == 0 ? new Geom_BSplineSurface(p, w, *uk, *vk, *um, *vm, du, dv)
                                                         : new Geom_BSplineSurface(p, *uk, *vk, *um, *vm, du, dv);
  delete uk; delete vk; delete um; delete vm;
  return s;
}

inline TopoDS_Edge curveEdge(Rng &r, int fam) {
  for (;;) {
    V e;
    ext::genCurve(r, e, fam);
    occ::handle<Geom_Curve> c;
    try { c = ext::decode(e); } catch (const Standard_Failure &) { continue; }
    double f = c->FirstParameter(), l = c->LastParameter();
    if (Precision::IsInfinite(f)) f = -r.uniform(0.1, 10);
    if (Precision::IsInfinite(l)) l = r.uniform(0.1, 10);
    double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
    if (u2 < u1) std::swap(u1, u2);
    if (r.next() % 3 == 0) { u1 = f; u2 = l; }
    if (u2 - u1 < 1e-3) continue;
    BRepBuilderAPI_MakeEdge me(c, u1, u2);
    if (!me.IsDone()) continue;
    return me.Edge();
  }
}

/// A face on a random surface: elementary faces, B-spline faces (whole or a sub-box), prisms and revolutions of
/// curve edges (extrusion / revolution surfaces).
inline TopoDS_Shape face(Rng &r, int kind = -1) {
  double v1 = r.uniform(-20, 20), v2 = v1 + r.uniform(0.1, 30);
  double a1 = r.uniform(-5, 5), a2 = a1 + r.uniform(0.1, 2 * M_PI);
  switch (kind >= 0 ? kind : (int)(r.next() % 8)) {
    case 0: return BRepBuilderAPI_MakeFace(gp_Pln(bax3(r)), v1, v2, a1, a2 + 3).Shape();
    case 1: return BRepBuilderAPI_MakeFace(gp_Cylinder(bax3(r), len(r)), a1, a2, v1, v2).Shape();
    case 2: return BRepBuilderAPI_MakeFace(gp_Cone(bax3(r), r.uniform(0.1, 1.4), len(r)), a1, a2, v1, v2).Shape();
    case 3: { double w1 = r.uniform(-M_PI / 2, M_PI / 2), w2 = r.uniform(w1, M_PI / 2); return BRepBuilderAPI_MakeFace(gp_Sphere(bax3(r), len(r)), a1, a2, w1, w2 + 1e-3).Shape(); }
    case 4: { double R = len(r) + 1; double w1 = r.uniform(-5, 5); return BRepBuilderAPI_MakeFace(gp_Torus(bax3(r), R, R * r.uniform(0.05, 0.9)), a1, a2, w1, w1 + r.uniform(0.1, 2 * M_PI)).Shape(); }
    case 5: {
      occ::handle<Geom_BSplineSurface> s = bsurf(r);
      double u1, u2, w1, w2; s->Bounds(u1, u2, w1, w2);
      if (r.next() % 2) {
        double a = r.uniform(u1, u2), b = r.uniform(u1, u2), c = r.uniform(w1, w2), d = r.uniform(w1, w2);
        if (std::abs(a - b) > 1e-2 && std::abs(c - d) > 1e-2) { u1 = std::min(a, b); u2 = std::max(a, b); w1 = std::min(c, d); w2 = std::max(c, d); }
      }
      return BRepBuilderAPI_MakeFace(s, u1, u2, w1, w2, 1e-7).Shape();
    }
    case 6: {
      static const int fams[] = {1, 2, 5, 6, 6, 7};
      TopoDS_Edge e = curveEdge(r, fams[r.next() % 6]);
      gp_Vec v(bdir(r)); v *= len(r);
      return BRepPrimAPI_MakePrism(e, v).Shape();
    }
    default: {
      // A meridian in the XZ plane away from the Z axis, revolved about Z (then the whole thing is placed).
      int np = 4 + (int)(r.next() % 3);
      NCollection_Array1<gp_Pnt> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt(r.uniform(1, 6), 0, i * r.uniform(0.5, 3));
      int deg = 1 + (int)(r.next() % 3);
      int nk = np - deg + 1;
      NCollection_Array1<double> k(1, nk); NCollection_Array1<int> m(1, nk);
      for (int i = 1; i <= nk; ++i) { k(i) = i; m(i) = 1; }
      m(1) = m(nk) = deg + 1;
      occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(p, k, m, deg);
      TopoDS_Edge e = BRepBuilderAPI_MakeEdge(c).Edge();
      gp_Trsf t; t.SetTransformation(gp_Ax3(axes(r)), gp_Ax3());
      return BRepPrimAPI_MakeRevol(e, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), ang(r)).Shape().Moved(TopLoc_Location(t));
    }
  }
}

/// A face with free edges that only carry pcurves on it: iso lines (U and V), lines in any direction (crossing
/// B-spline knots), circles (on planes), B-spline pcurves. Returned as a compound [face, edges...].
inline TopoDS_Shape faceWithPcurves(Rng &r) {
  TopoDS_Face F;
  for (;;) {
    // Weighted to the surfaces whose curves on surface split at knots (B-spline, extrusion, revolution).
    TopoDS_Shape s = r.next() % 2 ? face(r, 5 + (int)(r.next() % 3)) : face(r);
    TopExp_Explorer ex(s, TopAbs_FACE);
    if (ex.More()) { F = TopoDS::Face(ex.Current()); break; }
  }
  double u1, u2, v1, v2;
  BRepTools::UVBounds(F, u1, u2, v1, v2);
  BRep_Builder B;
  TopoDS_Compound C; B.MakeCompound(C);
  B.Add(C, F);
  int n = 2 + (int)(r.next() % 4);
  for (int i = 0; i < n; ++i) {
    occ::handle<Geom2d_Curve> pc;
    double f, l;
    gp_Pnt2d p0(r.uniform(u1, u2), r.uniform(v1, v2));
    switch (r.next() % 6) {
      case 0: pc = new Geom2d_Line(gp_Pnt2d(u1 + (u2 - u1) * r.uniform(0, 1), v1), gp_Dir2d(0, r.next() % 2 ? 1 : -1)); f = 0; l = v2 - v1; break;
      case 1: pc = new Geom2d_Line(gp_Pnt2d(u1, v1 + (v2 - v1) * r.uniform(0, 1)), gp_Dir2d(r.next() % 2 ? 1 : -1, 0)); f = 0; l = u2 - u1; break;
      case 2: case 3: {
        gp_Pnt2d p1(r.uniform(u1, u2), r.uniform(v1, v2));
        if (r.next() % 3 == 0) p1 = gp_Pnt2d(u2, v2), p0 = gp_Pnt2d(u1, v1);
        if (p0.Distance(p1) < 1e-3) continue;
        pc = new Geom2d_Line(p0, gp_Dir2d(gp_Vec2d(p0, p1)));
        f = 0; l = p0.Distance(p1);
        if (r.next() % 4 == 0) { f = -l * 0.1; l *= 1.1; }  // a little out of the face's box
        break;
      }
      case 4: {
        double rad = std::min(u2 - u1, v2 - v1) * r.uniform(0.05, 0.5);
        pc = new Geom2d_Circle(gp_Ax2d(p0, gp_Dir2d(r.uniform(-1, 1), 1)), rad);
        f = r.uniform(-1, 1); l = f + r.uniform(0.1, 2 * M_PI);
        break;
      }
      default: {
        int np = 3 + (int)(r.next() % 4), deg = 1 + (int)(r.next() % 2);
        NCollection_Array1<gp_Pnt2d> p(1, np);
        for (int k = 1; k <= np; ++k) p(k) = gp_Pnt2d(r.uniform(u1, u2), r.uniform(v1, v2));
        int nk = np - deg + 1;
        NCollection_Array1<double> k(1, nk); NCollection_Array1<int> m(1, nk);
        for (int j = 1; j <= nk; ++j) { k(j) = j * 0.5; m(j) = 1; }
        m(1) = m(nk) = deg + 1;
        pc = new Geom2d_BSplineCurve(p, k, m, deg);
        f = k(1); l = k(nk);
      }
    }
    TopoDS_Edge E;
    B.MakeEdge(E);
    B.UpdateEdge(E, pc, F, 1e-7);
    B.Range(E, f, l);
    B.Add(C, E);
  }
  return C;
}

/// A closed polygon (planar) or a chain of lines, arcs and B-spline edges, as a wire whose edges are added in a
/// shuffled order with random orientations kept consistent (BRep_Builder, so the wire is not sorted); sometimes
/// made into a planar face, sometimes left open.
inline TopoDS_Shape wireShape(Rng &r) {
  int n = 3 + (int)(r.next() % 4);
  gp_Ax2 a = axes(r);
  std::vector<gp_Pnt> p;
  double R = len(r) + 1;
  for (int i = 0; i < n; ++i) {
    double t = 2 * M_PI * i / n + r.uniform(-0.2, 0.2);
    p.push_back(gp_Pnt(a.Location().XYZ() + R * (std::cos(t) * a.XDirection().XYZ() + std::sin(t) * a.YDirection().XYZ())));
  }
  bool closed = r.next() % 4 != 0;
  std::vector<TopoDS_Vertex> vs;
  BRep_Builder B;
  for (auto &q : p) { TopoDS_Vertex v; B.MakeVertex(v, q, 1e-7); vs.push_back(v); }
  std::vector<TopoDS_Edge> es;
  int ne = closed ? n : n - 1;
  for (int i = 0; i < ne; ++i) {
    const TopoDS_Vertex &v1 = vs[i], &v2 = vs[(i + 1) % n];
    gp_Pnt q1 = p[i], q2 = p[(i + 1) % n];
    switch (r.next() % 3) {
      case 0: es.push_back(BRepBuilderAPI_MakeEdge(v1, v2).Edge()); break;
      case 1: {
        gp_Pnt m((q1.XYZ() + q2.XYZ()) * 0.5 + a.Direction().XYZ() * 0.0 + (q1.XYZ() - a.Location().XYZ()).Crossed(a.Direction().XYZ()) * 0.0);
        gp_Vec off = gp_Vec(q1, q2).Crossed(gp_Vec(a.Direction())) * r.uniform(-0.3, 0.3);
        m.Translate(off);
        occ::handle<Geom_TrimmedCurve> c = GC_MakeArcOfCircle(q1, m, q2).Value();
        if (c.IsNull()) { es.push_back(BRepBuilderAPI_MakeEdge(v1, v2).Edge()); break; }
        es.push_back(BRepBuilderAPI_MakeEdge(c, v1, v2).Edge());
        break;
      }
      default: {
        NCollection_Array1<gp_Pnt> pp(1, 4);
        pp(1) = q1; pp(4) = q2;
        for (int k = 2; k <= 3; ++k) {
          gp_XYZ b = q1.XYZ() + (q2.XYZ() - q1.XYZ()) * ((k - 1) / 3.0);
          pp(k) = gp_Pnt(b + a.XDirection().XYZ() * r.uniform(-1, 1) + a.YDirection().XYZ() * r.uniform(-1, 1));
        }
        NCollection_Array1<double> k(1, 2); NCollection_Array1<int> m(1, 2);
        k(1) = 0; k(2) = r.uniform(0.5, 3); m(1) = m(2) = 4;
        occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(pp, k, m, 3);
        es.push_back(BRepBuilderAPI_MakeEdge(c, v1, v2).Edge());
      }
    }
  }
  // Shuffle the order and flip some edges (with the wire's orientation of the edge reversed accordingly).
  for (size_t i = es.size(); i > 1; --i) std::swap(es[i - 1], es[r.next() % i]);
  if (r.next() % 2) std::rotate(es.begin(), es.begin() + 1, es.end());
  TopoDS_Wire W;
  B.MakeWire(W);
  for (auto &e : es) B.Add(W, r.next() % 4 == 0 ? e.Reversed() : e);
  W.Closed(closed && r.next() % 5 != 0 ? true : BRep_Tool::IsClosed(W));
  if (closed && r.next() % 2) {
    // Rebuild in order (BRepBuilderAPI_MakeWire would sort; MakePolygon gives lines only).
    BRepBuilderAPI_MakePolygon mp;
    for (auto &q : p) mp.Add(q);
    mp.Close();
    BRepBuilderAPI_MakeFace mf(mp.Wire(), true);
    if (mf.IsDone()) return mf.Shape();
  }
  return W;
}

inline TopoDS_Shape place(Rng &r, const TopoDS_Shape &s) {
  if (r.next() % 2) return s.Moved(TopLoc_Location(rigid(r)));
  return s;
}

/// BRepTools::Write then BRepTools::Read: the text for the Rust side and the shape OCCT queries.
inline TopoDS_Shape roundTrip(const TopoDS_Shape &s, std::string &text) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_CURRENT);
  text = os.str();
  TopoDS_Shape S;
  std::istringstream is(text);
  BRep_Builder B2;
  BRepTools::Read(S, is, B2);
  return S;
}

// ---- queries

inline double clampLo(double f) { return Precision::IsInfinite(f) || f < -1e3 ? -10.0 : f; }
inline double clampHi(double l) { return Precision::IsInfinite(l) || l > 1e3 ? 10.0 : l; }
static const GeomAbs_Shape kShapes[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2, GeomAbs_C3, GeomAbs_CN};

inline void putBSpline(V &o, const occ::handle<Geom_BSplineCurve> &b) {
  put(o, (double)b->Degree(), (double)b->NbPoles(), (double)b->NbKnots(), (double)b->IsRational(), (double)b->IsPeriodic());
  for (int i = 1; i <= b->NbPoles(); ++i) { put(o, b->Pole(i)); put(o, b->Weight(i)); }
  for (int i = 1; i <= b->NbKnots(); ++i) { put(o, b->Knot(i)); put(o, (double)b->Multiplicity(i)); }
}
inline void putBezier(V &o, const occ::handle<Geom_BezierCurve> &b) {
  put(o, (double)b->Degree(), (double)b->NbPoles(), (double)b->IsRational());
  for (int i = 1; i <= b->NbPoles(); ++i) { put(o, b->Pole(i)); put(o, b->Weight(i)); }
}

/// The curve query sequence (the Rust test mirrors it query by query).
inline void curveQueries(Rec &R, const Adaptor3d_Curve &c, bool other) {
  double f = c.FirstParameter(), l = c.LastParameter();
  R.q([&](V &o) { put(o, f, l); });
  R.q([&](V &o) { put(o, (double)c.Continuity()); });
  for (GeomAbs_Shape s : kShapes) {
    R.q([&](V &o) {
      int n = c.NbIntervals(s);
      NCollection_Array1<double> t(1, n + 1);
      c.Intervals(t, s);
      put(o, (double)n);
      for (int i = 1; i <= n + 1; ++i) put(o, t(i));
    });
  }
  bool per = false;
  R.q([&](V &o) { put(o, (double)c.IsClosed()); });
  R.q([&](V &o) { per = c.IsPeriodic(); put(o, (double)per); });
  if (per) R.q([&](V &o) { put(o, c.Period()); });
  GeomAbs_CurveType ty = c.GetType();
  R.q([&](V &o) { put(o, (double)ty); });
  R.q([&](V &o) { put(o, c.Resolution(1e-3)); });
  double a = clampLo(f), b = clampHi(l);
  for (int k = 0; k <= 4; ++k) {
    double t = a + (b - a) * k / 4;
    R.q([&](V &o) { put(o, c.Value(t)); });
    R.q([&](V &o) { gp_Pnt p; gp_Vec v1; c.D1(t, p, v1); put(o, p, v1); });
    R.q([&](V &o) { gp_Pnt p; gp_Vec v1, v2; c.D2(t, p, v1, v2); put(o, p, v1, v2); });
    R.q([&](V &o) { gp_Pnt p; gp_Vec v1, v2, v3; c.D3(t, p, v1, v2, v3); put(o, p, v1, v2, v3); });
    for (int n = 1; n <= 4; ++n) R.q([&](V &o) { put(o, c.DN(t, n)); });
  }
  if (!other) {
    switch (ty) {
      case GeomAbs_Line: R.q([&](V &o) { put(o, c.Line().Position()); }); break;
      case GeomAbs_Circle: R.q([&](V &o) { gp_Circ x = c.Circle(); put(o, x.Position(), x.Radius()); }); break;
      case GeomAbs_Ellipse: R.q([&](V &o) { gp_Elips x = c.Ellipse(); put(o, x.Position(), x.MajorRadius(), x.MinorRadius()); }); break;
      case GeomAbs_Hyperbola: R.q([&](V &o) { gp_Hypr x = c.Hyperbola(); put(o, x.Position(), x.MajorRadius(), x.MinorRadius()); }); break;
      case GeomAbs_Parabola: R.q([&](V &o) { gp_Parab x = c.Parabola(); put(o, x.Position(), x.Focal()); }); break;
      case GeomAbs_BSplineCurve:
        R.q([&](V &o) { put(o, (double)c.Degree(), (double)c.IsRational(), (double)c.NbPoles(), (double)c.NbKnots()); });
        R.q([&](V &o) { putBSpline(o, c.BSpline()); });
        break;
      case GeomAbs_BezierCurve:
        R.q([&](V &o) { put(o, (double)c.Degree(), (double)c.IsRational(), (double)c.NbPoles()); });
        R.q([&](V &o) { putBezier(o, c.Bezier()); });
        break;
      default: break;
    }
    // Trim to an inner range.
    double t1 = a + (b - a) * 0.2, t2 = b - (b - a) * 0.35;
    R.q([&](V &o) {
      occ::handle<Adaptor3d_Curve> h = c.Trim(t1, t2, 1e-9);
      double m = 0.5 * (h->FirstParameter() + h->LastParameter());
      gp_Pnt p; gp_Vec v1; h->D1(m, p, v1);
      put(o, h->FirstParameter(), h->LastParameter(), p, v1, (double)h->GetType());
    });
  }
}

inline void putSurfData(Rec &R, const Adaptor3d_Surface &s, GeomAbs_SurfaceType ty) {
  switch (ty) {
    case GeomAbs_Plane: R.q([&](V &o) { put(o, s.Plane().Position()); }); break;
    case GeomAbs_Cylinder: R.q([&](V &o) { gp_Cylinder x = s.Cylinder(); put(o, x.Position(), x.Radius()); }); break;
    case GeomAbs_Cone: R.q([&](V &o) { gp_Cone x = s.Cone(); put(o, x.Position(), x.RefRadius(), x.SemiAngle()); }); break;
    case GeomAbs_Sphere: R.q([&](V &o) { gp_Sphere x = s.Sphere(); put(o, x.Position(), x.Radius()); }); break;
    case GeomAbs_Torus: R.q([&](V &o) { gp_Torus x = s.Torus(); put(o, x.Position(), x.MajorRadius(), x.MinorRadius()); }); break;
    case GeomAbs_BSplineSurface:
      R.q([&](V &o) {
        put(o, (double)s.UDegree(), (double)s.VDegree(), (double)s.NbUPoles(), (double)s.NbVPoles(), (double)s.IsURational(), (double)s.IsVRational());
        occ::handle<Geom_BSplineSurface> b = s.BSpline();
        put(o, b->Pole(1, 1), b->Pole(b->NbUPoles(), b->NbVPoles()), b->UKnot(1), b->VKnot(b->NbVKnots()));
      });
      break;
    case GeomAbs_SurfaceOfExtrusion: R.q([&](V &o) { put(o, s.Direction()); }); break;
    case GeomAbs_SurfaceOfRevolution: R.q([&](V &o) { put(o, s.AxeOfRevolution()); }); break;
    default: break;
  }
}

/// The surface query sequence.
inline void surfQueries(Rec &R, const Adaptor3d_Surface &s) {
  double fu = s.FirstUParameter(), lu = s.LastUParameter(), fv = s.FirstVParameter(), lv = s.LastVParameter();
  R.q([&](V &o) { put(o, fu, lu, fv, lv); });
  R.q([&](V &o) { put(o, (double)s.UContinuity(), (double)s.VContinuity()); });
  for (GeomAbs_Shape sh : kShapes) {
    R.q([&](V &o) {
      int n = s.NbUIntervals(sh);
      NCollection_Array1<double> t(1, n + 1);
      s.UIntervals(t, sh);
      put(o, (double)n);
      for (int i = 1; i <= n + 1; ++i) put(o, t(i));
    });
    R.q([&](V &o) {
      int n = s.NbVIntervals(sh);
      NCollection_Array1<double> t(1, n + 1);
      s.VIntervals(t, sh);
      put(o, (double)n);
      for (int i = 1; i <= n + 1; ++i) put(o, t(i));
    });
  }
  bool up = false, vp = false;
  R.q([&](V &o) { put(o, (double)s.IsUClosed(), (double)s.IsVClosed()); });
  R.q([&](V &o) { up = s.IsUPeriodic(); vp = s.IsVPeriodic(); put(o, (double)up, (double)vp); });
  if (up) R.q([&](V &o) { put(o, s.UPeriod()); });
  if (vp) R.q([&](V &o) { put(o, s.VPeriod()); });
  GeomAbs_SurfaceType ty = s.GetType();
  R.q([&](V &o) { put(o, (double)ty); });
  R.q([&](V &o) { put(o, s.UResolution(1e-3), s.VResolution(1e-3)); });
  double a = clampLo(fu), b = clampHi(lu), c = clampLo(fv), d = clampHi(lv);
  for (int i = 0; i <= 3; ++i)
    for (int j = 0; j <= 3; ++j) {
      double u = a + (b - a) * i / 3, v = c + (d - c) * j / 3;
      R.q([&](V &o) { put(o, s.Value(u, v)); });
      R.q([&](V &o) { gp_Pnt p; gp_Vec du, dv; s.D1(u, v, p, du, dv); put(o, p, du, dv); });
      R.q([&](V &o) { gp_Pnt p; gp_Vec du, dv, duu, dvv, duv; s.D2(u, v, p, du, dv, duu, dvv, duv); put(o, p, du, dv, duu, dvv, duv); });
      R.q([&](V &o) {
        gp_Pnt p; gp_Vec du, dv, duu, dvv, duv, duuu, dvvv, duuv, duvv;
        s.D3(u, v, p, du, dv, duu, dvv, duv, duuu, dvvv, duuv, duvv);
        put(o, p, du, dv, duu, dvv, duv, duuu, dvvv, duuv, duvv);
      });
      static const int nn[][2] = {{1, 0}, {0, 1}, {1, 1}, {0, 2}, {3, 1}};
      for (auto &k : nn) R.q([&](V &o) { put(o, s.DN(u, v, k[0], k[1])); });
    }
  putSurfData(R, s, ty);
  double u1 = a + (b - a) * 0.25, u2 = b - (b - a) * 0.3, v1 = c + (d - c) * 0.1, v2 = d - (d - c) * 0.45;
  R.q([&](V &o) {
    occ::handle<Adaptor3d_Surface> h = s.UTrim(u1, u2, 1e-9);
    double mu = 0.5 * (h->FirstUParameter() + h->LastUParameter()), mv = 0.5 * (clampLo(h->FirstVParameter()) + clampHi(h->LastVParameter()));
    put(o, h->FirstUParameter(), h->LastUParameter(), h->FirstVParameter(), h->LastVParameter(), h->Value(mu, mv), (double)h->GetType());
  });
  R.q([&](V &o) {
    occ::handle<Adaptor3d_Surface> h = s.VTrim(v1, v2, 1e-9);
    double mu = 0.5 * (clampLo(h->FirstUParameter()) + clampHi(h->LastUParameter())), mv = 0.5 * (h->FirstVParameter() + h->LastVParameter());
    put(o, h->FirstUParameter(), h->LastUParameter(), h->FirstVParameter(), h->LastVParameter(), h->Value(mu, mv), (double)h->GetType());
  });
}
}  // namespace ba
