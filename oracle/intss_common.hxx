// Shared by the occt-intss oracles (oracle/intss_*.cpp): deterministic surfaces (planes, cylinders, cones,
// spheres, tori, B-spline and Bezier patches, whole or trimmed) as GeomAdaptor_Surface + Adaptor3d_TopolTool, their
// JSON form (rebuilt by crates/occt-intss/tests/common/mod.rs), and a JSON dump of any IntPatch_Line with all its
// vertices. See docs/intss/model.md for the formats.
#pragma once
#include "oracle.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_HVertex.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <IntPatch_ALine.hxx>
#include <IntPatch_GLine.hxx>
#include <IntPatch_Line.hxx>
#include <IntPatch_Point.hxx>
#include <IntPatch_RLine.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <IntSurf_Transition.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <string>
#include <vector>

namespace iss {
using oracle::Rng;
using oracle::num;

inline std::string b(bool v) { return v ? "1" : "0"; }
inline std::string i(long v) { return std::to_string(v); }
inline std::string nums(const std::vector<double> &v) { return oracle::arr(v); }
inline std::string ints(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t k = 0; k < v.size(); ++k) { if (k) s += ","; s += std::to_string(v[k]); }
  return s + "]";
}
inline void put(std::vector<double> &v, const gp_XYZ &p) { v.push_back(p.X()); v.push_back(p.Y()); v.push_back(p.Z()); }
inline std::string pnt(const gp_Pnt &p) { return oracle::arr({p.X(), p.Y(), p.Z()}); }
inline std::string ax2(const gp_Ax2 &a) {
  std::vector<double> v;
  put(v, a.Location().XYZ()); put(v, a.Direction().XYZ()); put(v, a.XDirection().XYZ()); put(v, a.YDirection().XYZ());
  return nums(v);
}

// ---------------------------------------------------------------------------------------------------------------
// Surfaces
// ---------------------------------------------------------------------------------------------------------------

/// A surface with its adaptor, its topology tool (the four restriction lines of a bounded adaptor) and its JSON.
struct Surf {
  occ::handle<Geom_Surface> geom;
  occ::handle<GeomAdaptor_Surface> adaptor;
  occ::handle<Adaptor3d_TopolTool> tool;
  std::string json;
  int kind = 0;  // 0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus, 5 B-spline, 6 Bezier
};

/// The raw inputs of a gp_Ax3(P, N, Vx) (+ YReverse when `ind`): printed as given, so the test rebuilds the very
/// same axes with the same constructors.
struct AxIn {
  double p[3], n[3], x[3];
  bool ind = false;
  gp_Ax3 ax3() const {
    gp_Ax3 a(gp_Pnt(p[0], p[1], p[2]), gp_Dir(n[0], n[1], n[2]), gp_Dir(x[0], x[1], x[2]));
    if (ind) a.YReverse();
    return a;
  }
  std::string json() const { return std::string("[") + num(p[0]) + "," + num(p[1]) + "," + num(p[2]) + "," + num(n[0]) + "," + num(n[1]) + "," + num(n[2]) + "," + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "," + (ind ? "1" : "0") + "]"; }
};

/// Random axes: one in four exactly along the coordinate axes (the coaxial / parallel cases of the analytic
/// intersections), the rest arbitrary; one in four left-handed.
inline AxIn randomAx(Rng &r, double spread = 5.0) {
  AxIn a;
  bool aligned = r.next() % 4 == 0;
  for (int k = 0; k < 3; ++k) a.p[k] = aligned && r.next() % 2 ? 0.0 : r.uniform(-spread, spread);
  if (aligned) {
    int ax = (int)(r.next() % 3);
    double s = r.next() % 2 ? 1.0 : -1.0;
    for (int k = 0; k < 3; ++k) { a.n[k] = k == ax ? s : 0.0; a.x[k] = k == (ax + 1) % 3 ? 1.0 : 0.0; }
  } else {
    for (;;) {
      for (int k = 0; k < 3; ++k) { a.n[k] = r.uniform(-1, 1); a.x[k] = r.uniform(-1, 1); }
      gp_Vec n(a.n[0], a.n[1], a.n[2]), x(a.x[0], a.x[1], a.x[2]);
      if (n.Magnitude() > 0.1 && x.Magnitude() > 0.1 && n.CrossMagnitude(x) > 0.2 * n.Magnitude() * x.Magnitude()) break;
    }
  }
  a.ind = r.next() % 4 == 0;
  return a;
}

/// Finishes a Surf: the adaptor (trimmed to `bnd` when given, tolerances 0) and the topology tool.
inline void finish(Surf &s, const std::string &body, const double *bnd) {
  if (bnd) s.adaptor = new GeomAdaptor_Surface(s.geom, bnd[0], bnd[1], bnd[2], bnd[3]);
  else s.adaptor = new GeomAdaptor_Surface(s.geom);
  s.tool = new Adaptor3d_TopolTool(s.adaptor);
  s.json = "{" + body + (bnd ? ",\"b\":" + oracle::arr({bnd[0], bnd[1], bnd[2], bnd[3]}) : std::string()) + "}";
}

inline Surf plane(const AxIn &a, const double *bnd) {
  Surf s; s.kind = 0;
  s.geom = new Geom_Plane(a.ax3());
  finish(s, "\"k\":\"pln\",\"ax\":" + a.json(), bnd);
  return s;
}
inline Surf cylinder(const AxIn &a, double R, const double *bnd) {
  Surf s; s.kind = 1;
  s.geom = new Geom_CylindricalSurface(a.ax3(), R);
  finish(s, "\"k\":\"cyl\",\"ax\":" + a.json() + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf cone(const AxIn &a, double ang, double R, const double *bnd) {
  Surf s; s.kind = 2;
  s.geom = new Geom_ConicalSurface(a.ax3(), ang, R);
  finish(s, "\"k\":\"con\",\"ax\":" + a.json() + ",\"ang\":" + num(ang) + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf sphere(const AxIn &a, double R, const double *bnd) {
  Surf s; s.kind = 3;
  s.geom = new Geom_SphericalSurface(a.ax3(), R);
  finish(s, "\"k\":\"sph\",\"ax\":" + a.json() + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf torus(const AxIn &a, double R1, double R2, const double *bnd) {
  Surf s; s.kind = 4;
  s.geom = new Geom_ToroidalSurface(a.ax3(), R1, R2);
  finish(s, "\"k\":\"tor\",\"ax\":" + a.json() + ",\"r\":" + num(R1) + ",\"r2\":" + num(R2), bnd);
  return s;
}

/// A B-spline patch over a grid (poles row-major, U rows), optionally rational, optionally U-periodic.
inline Surf bspline(Rng &r, const double *bnd) {
  Surf s; s.kind = 5;
  int ud = 1 + (int)(r.next() % 3), vd = 1 + (int)(r.next() % 3);
  bool uper = r.next() % 5 == 0;
  int nu = ud + 1 + (int)(r.next() % 4), nv = vd + 1 + (int)(r.next() % 4);
  if (uper) nu = std::max(nu, ud + 2);
  int nuk = uper ? nu + 1 : nu - ud + 1, nvk = nv - vd + 1;
  NCollection_Array1<double> uk(1, nuk), vk(1, nvk);
  NCollection_Array1<int> um(1, nuk), vm(1, nvk);
  double t = 0;
  for (int k = 1; k <= nuk; ++k) { uk(k) = t; um(k) = 1; t += r.next() % 3 == 0 ? r.uniform(0.3, 2) : 1.0; }
  if (!uper) { um(1) = um(nuk) = ud + 1; }
  t = 0;
  for (int k = 1; k <= nvk; ++k) { vk(k) = t; vm(k) = 1; t += r.next() % 3 == 0 ? r.uniform(0.3, 2) : 1.0; }
  vm(1) = vm(nvk) = vd + 1;
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  double sx = r.uniform(1, 4), sy = r.uniform(1, 4), h = r.uniform(0.2, 3);
  AxIn a = randomAx(r, 3.0);
  gp_Ax3 ax = a.ax3();
  double R = r.uniform(2, 6);
  bool rational = r.next() % 3 == 0;
  std::vector<double> pv, wv;
  for (int iu = 1; iu <= nu; ++iu)
    for (int iv = 1; iv <= nv; ++iv) {
      gp_XYZ q;
      if (uper) {
        double an = 2 * M_PI * (iu - 1) / nu, rr = R * r.uniform(0.85, 1.15);
        q = ax.Location().XYZ() + ax.XDirection().XYZ() * (rr * cos(an)) + ax.YDirection().XYZ() * (rr * sin(an)) + ax.Direction().XYZ() * (iv * sy);
      } else {
        q = ax.Location().XYZ() + ax.XDirection().XYZ() * (iu * sx) + ax.YDirection().XYZ() * (iv * sy) + ax.Direction().XYZ() * r.uniform(-h, h);
      }
      p(iu, iv) = gp_Pnt(q);
      w(iu, iv) = rational ? r.uniform(0.5, 2) : 1.0;
      put(pv, q); wv.push_back(w(iu, iv));
    }
  if (rational) s.geom = new Geom_BSplineSurface(p, w, uk, vk, um, vm, ud, vd, uper, false);
  else s.geom = new Geom_BSplineSurface(p, uk, vk, um, vm, ud, vd, uper, false);
  std::vector<double> ukv, vkv; std::vector<int> umv, vmv;
  for (int k = 1; k <= nuk; ++k) { ukv.push_back(uk(k)); umv.push_back(um(k)); }
  for (int k = 1; k <= nvk; ++k) { vkv.push_back(vk(k)); vmv.push_back(vm(k)); }
  std::string body = "\"k\":\"bsp\",\"nu\":" + i(nu) + ",\"nv\":" + i(nv) + ",\"ud\":" + i(ud) + ",\"vd\":" + i(vd) +
                     ",\"up\":" + b(uper) + ",\"p\":" + nums(pv) + (rational ? ",\"w\":" + nums(wv) : std::string()) +
                     ",\"uk\":" + nums(ukv) + ",\"um\":" + ints(umv) + ",\"vk\":" + nums(vkv) + ",\"vm\":" + ints(vmv);
  finish(s, body, bnd);
  return s;
}

/// A Bezier patch (poles row-major, U rows), optionally rational.
inline Surf bezier(Rng &r, const double *bnd) {
  Surf s; s.kind = 6;
  int nu = 2 + (int)(r.next() % 4), nv = 2 + (int)(r.next() % 4);
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  bool rational = r.next() % 3 == 0;
  double sx = r.uniform(1, 4), sy = r.uniform(1, 4), h = r.uniform(0.2, 3);
  gp_Ax3 ax = randomAx(r, 3.0).ax3();
  std::vector<double> pv, wv;
  for (int iu = 1; iu <= nu; ++iu)
    for (int iv = 1; iv <= nv; ++iv) {
      gp_XYZ q = ax.Location().XYZ() + ax.XDirection().XYZ() * (iu * sx) + ax.YDirection().XYZ() * (iv * sy) + ax.Direction().XYZ() * r.uniform(-h, h);
      p(iu, iv) = gp_Pnt(q);
      w(iu, iv) = rational ? r.uniform(0.5, 2) : 1.0;
      put(pv, q); wv.push_back(w(iu, iv));
    }
  if (rational) s.geom = new Geom_BezierSurface(p, w);
  else s.geom = new Geom_BezierSurface(p);
  std::string body = "\"k\":\"bez\",\"nu\":" + i(nu) + ",\"nv\":" + i(nv) + ",\"p\":" + nums(pv) + (rational ? ",\"w\":" + nums(wv) : std::string());
  finish(s, body, bnd);
  return s;
}

/// A random surface of `kind` (0 plane .. 6 Bezier); `trimmed` restricts the adaptor to a random UV box (planes
/// always get a box: their own domain is infinite and has no restriction arcs).
inline Surf randomSurf(Rng &r, int kind, bool trimmed) {
  AxIn a = randomAx(r);
  double bnd[4];
  const double *pb = nullptr;
  auto ubox = [&](double u0, double u1) { bnd[0] = u0; bnd[1] = u1; pb = bnd; };
  switch (kind) {
    case 0: {
      double u0 = r.uniform(-10, 0), v0 = r.uniform(-10, 0);
      bnd[0] = u0; bnd[1] = u0 + r.uniform(1, 20); bnd[2] = v0; bnd[3] = v0 + r.uniform(1, 20); pb = bnd;
      return plane(a, pb);
    }
    case 1: {
      double R = r.uniform(0.5, 6);
      if (trimmed) ubox(r.next() % 2 ? 0.0 : r.uniform(0, 3), 0); else ubox(0, 0);
      bnd[1] = r.next() % 2 ? 2 * M_PI : bnd[0] + r.uniform(0.5, 2 * M_PI - bnd[0]);
      bnd[2] = r.uniform(-10, 0); bnd[3] = bnd[2] + r.uniform(1, 20);
      return cylinder(a, R, pb);
    }
    case 2: {
      double ang = r.next() % 4 == 0 ? M_PI / 4 : r.uniform(0.1, 1.3), R = r.next() % 4 == 0 ? 0.0 : r.uniform(0.5, 6);
      ubox(0, 2 * M_PI);
      if (trimmed && r.next() % 2) { bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(0.5, 2 * M_PI - bnd[0]); }
      // V from below the apex to above, or one nappe only.
      double vapex = -R / sin(ang);
      if (r.next() % 2) { bnd[2] = vapex + r.uniform(0.01, 2); bnd[3] = bnd[2] + r.uniform(1, 15); }
      else { bnd[2] = r.uniform(-15, vapex); bnd[3] = vapex + r.uniform(-1, 15); if (bnd[3] <= bnd[2]) bnd[3] = bnd[2] + 1; }
      return cone(a, ang, R, pb);
    }
    case 3: {
      double R = r.uniform(0.5, 8);
      if (trimmed) {
        bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(0.5, 2 * M_PI - bnd[0]);
        bnd[2] = r.next() % 2 ? -M_PI / 2 : r.uniform(-1.5, 0); bnd[3] = r.next() % 2 ? M_PI / 2 : r.uniform(0.1, 1.5);
        pb = bnd;
      }
      return sphere(a, R, pb);
    }
    case 4: {
      double R1 = r.uniform(2, 8), R2 = R1 * r.uniform(0.05, 0.9);
      if (trimmed) {
        bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(0.5, 2 * M_PI - bnd[0]);
        bnd[2] = r.uniform(0, 3); bnd[3] = bnd[2] + r.uniform(0.5, 2 * M_PI - bnd[2]);
        pb = bnd;
      }
      return torus(a, R1, R2, pb);
    }
    case 5: {
      Surf s0 = bspline(r, nullptr);
      if (!trimmed) return s0;
      double u0, u1, v0, v1; s0.geom->Bounds(u0, u1, v0, v1);
      double du = u1 - u0, dv = v1 - v0;
      bnd[0] = u0 + du * r.uniform(0, 0.3); bnd[1] = u1 - du * r.uniform(0, 0.3);
      bnd[2] = v0 + dv * r.uniform(0, 0.3); bnd[3] = v1 - dv * r.uniform(0, 0.3);
      Surf s = s0; finish(s, s0.json.substr(1, s0.json.size() - 2), bnd);
      return s;
    }
    default: {
      Surf s0 = bezier(r, nullptr);
      if (!trimmed) return s0;
      bnd[0] = r.uniform(0, 0.3); bnd[1] = r.uniform(0.7, 1); bnd[2] = r.uniform(0, 0.3); bnd[3] = r.uniform(0.7, 1);
      Surf s = s0; finish(s, s0.json.substr(1, s0.json.size() - 2), bnd);
      return s;
    }
  }
}

// ---------------------------------------------------------------------------------------------------------------
// Lines
// ---------------------------------------------------------------------------------------------------------------

/// The index (0-based) of `a` in the tool's arc order; -1 for a null handle, -2 when not one of the tool's arcs.
inline int arcIndex(const occ::handle<Adaptor3d_TopolTool> &d, const occ::handle<Adaptor2d_Curve2d> &a) {
  if (a.IsNull()) return -1;
  if (d.IsNull()) return -2;
  int k = 0;
  for (d->Init(); d->More(); d->Next(), ++k)
    if (d->Value() == a) return k;
  return -2;
}

/// [type, tangent, situation, opposite]: tangent -1 when undecided, situation and opposite -1 unless Touch.
inline std::string trans(const IntSurf_Transition &t) {
  int ty = (int)t.TransitionType();
  int tg = ty == IntSurf_Undecided ? -1 : (t.IsTangent() ? 1 : 0);
  int si = ty == IntSurf_Touch ? (int)t.Situation() : -1;
  int op = ty == IntSurf_Touch ? (t.IsOpposite() ? 1 : 0) : -1;
  return ints({ty, tg, si, op});
}

/// One side (`f` true: S1) of a vertex: {"on","vx","arc","pa","tl","ta"[,"hv":[u,v,orientation] or null]}.
inline std::string side(const IntPatch_Point &p, bool f, const occ::handle<Adaptor3d_TopolTool> &d) {
  bool on = f ? p.IsOnDomS1() : p.IsOnDomS2();
  bool vx = f ? p.IsVertexOnS1() : p.IsVertexOnS2();
  std::string s = "{\"on\":" + b(on) + ",\"vx\":" + b(vx);
  if (on) {
    s += ",\"arc\":" + i(arcIndex(d, f ? p.ArcOnS1() : p.ArcOnS2()));
    s += ",\"pa\":" + num(f ? p.ParameterOnArc1() : p.ParameterOnArc2());
    s += ",\"tl\":" + trans(f ? p.TransitionLineArc1() : p.TransitionLineArc2());
    s += ",\"ta\":" + trans(f ? p.TransitionOnS1() : p.TransitionOnS2());
  }
  if (vx) {
    const occ::handle<Adaptor3d_HVertex> &v = f ? p.VertexOnS1() : p.VertexOnS2();
    if (v.IsNull()) s += ",\"hv\":null";
    else { gp_Pnt2d q = v->Value(); s += ",\"hv\":" + oracle::arr({q.X(), q.Y(), (double)v->Orientation()}); }
  }
  return s + "}";
}

/// A vertex: {"p":[x,y,z,u1,v1,u2,v2],"par","tol","tg","mu","s1":side,"s2":side}.
inline std::string point(const IntPatch_Point &p, const occ::handle<Adaptor3d_TopolTool> &d1, const occ::handle<Adaptor3d_TopolTool> &d2) {
  double u1, v1, u2, v2;
  p.Parameters(u1, v1, u2, v2);
  const gp_Pnt &q = p.Value();
  return "{\"p\":" + oracle::arr({q.X(), q.Y(), q.Z(), u1, v1, u2, v2}) + ",\"par\":" + num(p.ParameterOnLine()) +
         ",\"tol\":" + num(p.Tolerance()) + ",\"tg\":" + b(p.IsTangencyPoint()) + ",\"mu\":" + b(p.IsMultiple()) +
         ",\"s1\":" + side(p, true, d1) + ",\"s2\":" + side(p, false, d2) + "}";
}

/// The index (1-based) of the vertex `v` refers to, found by address; 0 when absent.
template <class L> inline int indexOf(const L &l, const IntPatch_Point *v) {
  for (int k = 1; k <= l.NbVertex(); ++k)
    if (&l.Vertex(k) == v) return k;
  return 0;
}
/// "fi"/"li": 0 without a first/last point, the index otherwise, -1 when the stored index is out of range.
template <class L> inline std::string ends(const L &l) {
  std::string s;
  int fi = 0, li = 0;
  if (l.HasFirstPoint()) { try { fi = indexOf(l, &l.FirstPoint()); if (!fi) fi = -1; } catch (Standard_Failure &) { fi = -1; } }
  if (l.HasLastPoint()) { try { li = indexOf(l, &l.LastPoint()); if (!li) li = -1; } catch (Standard_Failure &) { li = -1; } }
  return ",\"fi\":" + i(fi) + ",\"li\":" + i(li);
}
template <class L> inline std::string vertices(const L &l, const occ::handle<Adaptor3d_TopolTool> &d1, const occ::handle<Adaptor3d_TopolTool> &d2) {
  std::string s = ",\"vtx\":[";
  for (int k = 1; k <= l.NbVertex(); ++k) { if (k > 1) s += ","; s += point(l.Vertex(k), d1, d2); }
  return s + "]";
}
inline std::string pointsOf(const occ::handle<IntSurf_LineOn2S> &c) {
  std::vector<double> v;
  for (int k = 1; k <= c->NbPoints(); ++k) {
    const IntSurf_PntOn2S &p = c->Value(k);
    double u1, v1, u2, v2; p.Parameters(u1, v1, u2, v2);
    put(v, p.Value().XYZ()); v.push_back(u1); v.push_back(v1); v.push_back(u2); v.push_back(v2);
  }
  return nums(v);
}

/// A whole line: {"type","tg","t1","t2","s1","s2","iso":[u1,v1,u2,v2], kind data, "fi","li","vtx":[...]}.
/// Kind data: GLine "geom" (Lin: [loc, dir]; Circle: [ax2, r]; Ellipse/Hyperbola: [ax2, R, r]; Parabola: [ax2,
/// focal]); ALine "first"/"last" ([param, included]); RLine "a1"/"a2" (arc index or absent), "pr1"/"pr2"
/// (ParamOnS1/S2), "pts" (7 per point) or absent without polygon; WLine "per" (4 periods), "a1"/"a2",
/// "way", "purge", "pts".
inline std::string line(const occ::handle<IntPatch_Line> &L, const occ::handle<Adaptor3d_TopolTool> &d1, const occ::handle<Adaptor3d_TopolTool> &d2) {
  std::string s = "{\"type\":" + i((int)L->ArcType()) + ",\"tg\":" + b(L->IsTangent()) +
                  ",\"t1\":" + i((int)L->TransitionOnS1()) + ",\"t2\":" + i((int)L->TransitionOnS2());
  s += ",\"s1\":" + i(L->TransitionOnS1() == IntSurf_Touch ? (int)L->SituationS1() : -1);
  s += ",\"s2\":" + i(L->TransitionOnS2() == IntSurf_Touch ? (int)L->SituationS2() : -1);
  s += ",\"iso\":" + ints({L->IsUIsoOnS1(), L->IsVIsoOnS1(), L->IsUIsoOnS2(), L->IsVIsoOnS2()});
  if (auto g = occ::down_cast<IntPatch_GLine>(L)) {
    switch (g->ArcType()) {
      case IntPatch_Lin: { gp_Lin l = g->Line(); s += ",\"geom\":" + oracle::arr({l.Location().X(), l.Location().Y(), l.Location().Z(), l.Direction().X(), l.Direction().Y(), l.Direction().Z()}); break; }
      case IntPatch_Circle: { gp_Circ c = g->Circle(); s += ",\"geom\":" + ax2(c.Position()) + ",\"r\":" + oracle::arr({c.Radius()}); break; }
      case IntPatch_Ellipse: { gp_Elips c = g->Ellipse(); s += ",\"geom\":" + ax2(c.Position()) + ",\"r\":" + oracle::arr({c.MajorRadius(), c.MinorRadius()}); break; }
      case IntPatch_Parabola: { gp_Parab c = g->Parabola(); s += ",\"geom\":" + ax2(c.Position()) + ",\"r\":" + oracle::arr({c.Focal()}); break; }
      default: { gp_Hypr c = g->Hyperbola(); s += ",\"geom\":" + ax2(c.Position()) + ",\"r\":" + oracle::arr({c.MajorRadius(), c.MinorRadius()}); break; }
    }
    s += ends(*g) + vertices(*g, d1, d2);
  } else if (auto a = occ::down_cast<IntPatch_ALine>(L)) {
    try {
      bool inc1, inc2;
      double f = a->FirstParameter(inc1), l = a->LastParameter(inc2);
      s += ",\"first\":" + oracle::arr({f, (double)inc1}) + ",\"last\":" + oracle::arr({l, (double)inc2});
    } catch (Standard_Failure &) { s += ",\"first\":null,\"last\":null"; }
    s += ends(*a) + vertices(*a, d1, d2);
  } else if (auto rl = occ::down_cast<IntPatch_RLine>(L)) {
    if (rl->IsArcOnS1()) s += ",\"a1\":" + i(arcIndex(d1, rl->ArcOnS1()));
    if (rl->IsArcOnS2()) s += ",\"a2\":" + i(arcIndex(d2, rl->ArcOnS2()));
    double p1, p2;
    rl->ParamOnS1(p1, p2); s += ",\"pr1\":" + oracle::arr({p1, p2});
    rl->ParamOnS2(p1, p2); s += ",\"pr2\":" + oracle::arr({p1, p2});
    if (rl->HasPolygon()) s += ",\"pts\":" + pointsOf(rl->Curve());
    s += ends(*rl) + vertices(*rl, d1, d2);
  } else if (auto w = occ::down_cast<IntPatch_WLine>(L)) {
    s += ",\"per\":" + oracle::arr({w->U1Period(), w->V1Period(), w->U2Period(), w->V2Period()});
    if (w->HasArcOnS1()) s += ",\"a1\":" + i(arcIndex(d1, w->GetArcOnS1()));
    if (w->HasArcOnS2()) s += ",\"a2\":" + i(arcIndex(d2, w->GetArcOnS2()));
    s += ",\"way\":" + i((int)w->GetCreatingWay()) + ",\"purge\":" + b(w->IsPurgingAllowed());
    s += ",\"pts\":" + pointsOf(w->Curve());
    s += ends(*w) + vertices(*w, d1, d2);
  }
  return s + "}";
}
}  // namespace iss
