// Shared helpers for the occt-int2d oracles: conic and domain descriptions the Rust tests rebuild with the same
// constructor calls, and the JSON form of an IntRes2d_Intersection.
//
// Conic description: [kind, px, py, dx, dy, sense, r1, r2]
//   kind 0 Line gp_Lin2d(P, gp_Dir2d(dx, dy))            (sense, r1, r2 unused)
//   kind 1 Circle gp_Circ2d(gp_Ax2d(P, D), r1, sense)
//   kind 2 Ellipse gp_Elips2d(gp_Ax2d(P, D), r1, r2, sense)
//   kind 3 Hyperbola gp_Hypr2d(gp_Ax2d(P, D), r1, r2, sense)
//   kind 4 Parabola gp_Parab2d(gp_Ax2d(P, D), r1, sense)
// Domain description: [status, p1x, p1y, par1, tol1, p2x, p2y, par2, tol2, closed, eq0, eq1]
//   status 0 infinite, 1 first only, 2 last only, 3 bounded; closed => SetEquivalentParameters(eq0, eq1).
// Transition: [position (0 Head, 1 Middle, 2 End), type (0 In, 1 Out, 2 Touch, 3 Undecided),
//              tangent (-1 if undecided), situation (0 Inside, 1 Outside, 2 Unknown; -1 unless Touch),
//              opposite (-1 unless Touch)]
// Point: [x, y, u1, u2, transition1 (5), transition2 (5)]  (14 numbers)
// Result: "d": done; "p": points; "s": segments [oppos, hasfirst, haslast, first point (14), last point (14)]
//   (a missing end point is written as 14 zeros).
#pragma once
#include "oracle.hxx"
#include <ElCLib.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Pnt2d.hxx>
#include <IntRes2d_Domain.hxx>
#include <IntRes2d_Intersection.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <IntRes2d_IntersectionSegment.hxx>
#include <IntRes2d_Transition.hxx>
#include <Standard_Failure.hxx>
#include <cmath>
#include <string>
#include <vector>

namespace i2d {
using oracle::Rng;
using V = std::vector<double>;

struct Conic {
  int kind = 0;
  double px = 0, py = 0, dx = 1, dy = 0;
  bool sense = true;
  double r1 = 1, r2 = 1;
  V desc() const { return {double(kind), px, py, dx, dy, sense ? 1.0 : 0.0, r1, r2}; }
  gp_Ax2d ax() const { return gp_Ax2d(gp_Pnt2d(px, py), gp_Dir2d(dx, dy)); }
  gp_Lin2d lin() const { return gp_Lin2d(gp_Pnt2d(px, py), gp_Dir2d(dx, dy)); }
  gp_Circ2d circ() const { return gp_Circ2d(ax(), r1, sense); }
  gp_Elips2d elips() const { return gp_Elips2d(ax(), r1, r2, sense); }
  gp_Hypr2d hypr() const { return gp_Hypr2d(ax(), r1, r2, sense); }
  gp_Parab2d parab() const { return gp_Parab2d(ax(), r1, sense); }
  gp_Pnt2d value(double u) const {
    switch (kind) {
      case 0: return ElCLib::Value(u, lin());
      case 1: return ElCLib::Value(u, circ());
      case 2: return ElCLib::Value(u, elips());
      case 3: return ElCLib::Value(u, hypr());
      default: return ElCLib::Value(u, parab());
    }
  }
};

struct Dom {
  int status = 3;
  double par1 = 0, tol1 = 1e-7, par2 = 1, tol2 = 1e-7;
  bool closed = false;
  double eq0 = 0, eq1 = 0;
  gp_Pnt2d p1, p2;
  // Points from the conic.
  void eval(const Conic &c) { p1 = c.value(par1); p2 = c.value(par2); }
  V desc() const { return {double(status), p1.X(), p1.Y(), par1, tol1, p2.X(), p2.Y(), par2, tol2, closed ? 1.0 : 0.0, eq0, eq1}; }
  IntRes2d_Domain make() const {
    IntRes2d_Domain d;
    if (status == 3) d.SetValues(p1, par1, tol1, p2, par2, tol2);
    else if (status == 1) d.SetValues(p1, par1, tol1, true);
    else if (status == 2) d.SetValues(p2, par2, tol2, false);
    else d.SetValues();
    if (closed) d.SetEquivalentParameters(eq0, eq1);
    return d;
  }
};

inline Dom bounded(const Conic &c, double a, double b, double t1, double t2) {
  Dom d; d.status = 3; d.par1 = a; d.par2 = b; d.tol1 = t1; d.tol2 = t2; d.eval(c); return d;
}

inline void tr(V &v, const IntRes2d_Transition &t) {
  v.push_back(double(t.PositionOnCurve()));
  v.push_back(double(t.TransitionType()));
  if (t.TransitionType() == IntRes2d_Undecided) { v.push_back(-1); v.push_back(-1); v.push_back(-1); return; }
  v.push_back(t.IsTangent() ? 1 : 0);
  if (t.TransitionType() == IntRes2d_Touch) { v.push_back(double(t.Situation())); v.push_back(t.IsOpposite() ? 1 : 0); }
  else { v.push_back(-1); v.push_back(-1); }
}
inline void pt(V &v, const IntRes2d_IntersectionPoint &p) {
  v.push_back(p.Value().X()); v.push_back(p.Value().Y());
  v.push_back(p.ParamOnFirst()); v.push_back(p.ParamOnSecond());
  tr(v, p.TransitionOfFirst()); tr(v, p.TransitionOfSecond());
}
inline std::string result(const IntRes2d_Intersection &I) {
  std::string s = "\"d\":" + std::string(I.IsDone() ? "1" : "0");
  if (!I.IsDone()) return s;
  s += ",\"p\":[";
  for (int i = 1; i <= I.NbPoints(); ++i) { V v; pt(v, I.Point(i)); s += (i > 1 ? "," : "") + oracle::arr(v); }
  s += "],\"s\":[";
  for (int i = 1; i <= I.NbSegments(); ++i) {
    const IntRes2d_IntersectionSegment &g = I.Segment(i);
    V v{g.IsOpposite() ? 1.0 : 0.0, g.HasFirstPoint() ? 1.0 : 0.0, g.HasLastPoint() ? 1.0 : 0.0};
    if (g.HasFirstPoint()) pt(v, g.FirstPoint()); else v.insert(v.end(), 14, 0.0);
    if (g.HasLastPoint()) pt(v, g.LastPoint()); else v.insert(v.end(), 14, 0.0);
    s += (i > 1 ? "," : "") + oracle::arr(v);
  }
  return s + "]";
}

// Generators.
inline double pick(Rng &r, std::initializer_list<double> v) {
  size_t i = size_t(r.next() % v.size());
  return *(v.begin() + i);
}
inline bool coin(Rng &r) { return (r.next() & 1) != 0; }
inline void rdir(Rng &r, double &dx, double &dy) {
  double a = r.uniform(-M_PI, M_PI);
  switch (r.next() % 6) {
    case 0: dx = 1; dy = 0; break;
    case 1: dx = 0; dy = 1; break;
    case 2: dx = -1; dy = 0; break;
    default: dx = std::cos(a); dy = std::sin(a);
  }
}
}  // namespace i2d
