// Shared by the occt-intss walk oracles (oracle/intss_walk*.cpp): surfaces given by explicit parameters (and their
// JSON, rebuilt by crates/occt-intss/tests/intss_walk.rs), a counting Adaptor3d_Surface (Value/D1/D2 calls), and a
// start-point finder (sign change of the signed distance along a segment of S1's UV box, then bisection).
#pragma once
#include "oracle.hxx"
#include <Adaptor3d_Surface.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax3.hxx>
#include <string>
#include <vector>

namespace iw {
using oracle::Rng;
using oracle::num;

inline std::string nums(const std::vector<double> &v) { return oracle::arr(v); }
inline std::string ints(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t k = 0; k < v.size(); ++k) { if (k) s += ","; s += std::to_string(v[k]); }
  return s + "]";
}
inline void put(std::vector<double> &v, const gp_XYZ &p) { v.push_back(p.X()); v.push_back(p.Y()); v.push_back(p.Z()); }

// ---- counting adaptor

/// Surface evaluations made through any CountSurf: [Value/D0, D1, D2].
static long gCount[3] = {0, 0, 0};
inline void resetCount() { gCount[0] = gCount[1] = gCount[2] = 0; }
inline std::string counts() { return "[" + std::to_string(gCount[0]) + "," + std::to_string(gCount[1]) + "," + std::to_string(gCount[2]) + "]"; }

/// Forwards everything to a GeomAdaptor_Surface and counts EvalD0 / EvalD1 / EvalD2.
class CountSurf : public Adaptor3d_Surface {
public:
  occ::handle<GeomAdaptor_Surface> s;
  explicit CountSurf(const occ::handle<GeomAdaptor_Surface> &a) : s(a) {}
  occ::handle<Adaptor3d_Surface> ShallowCopy() const override { return new CountSurf(occ::down_cast<GeomAdaptor_Surface>(s->ShallowCopy())); }
  double FirstUParameter() const override { return s->FirstUParameter(); }
  double LastUParameter() const override { return s->LastUParameter(); }
  double FirstVParameter() const override { return s->FirstVParameter(); }
  double LastVParameter() const override { return s->LastVParameter(); }
  GeomAbs_Shape UContinuity() const override { return s->UContinuity(); }
  GeomAbs_Shape VContinuity() const override { return s->VContinuity(); }
  int NbUIntervals(const GeomAbs_Shape S) const override { return s->NbUIntervals(S); }
  int NbVIntervals(const GeomAbs_Shape S) const override { return s->NbVIntervals(S); }
  void UIntervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { s->UIntervals(T, S); }
  void VIntervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { s->VIntervals(T, S); }
  occ::handle<Adaptor3d_Surface> UTrim(const double F, const double L, const double T) const override { return s->UTrim(F, L, T); }
  occ::handle<Adaptor3d_Surface> VTrim(const double F, const double L, const double T) const override { return s->VTrim(F, L, T); }
  bool IsUClosed() const override { return s->IsUClosed(); }
  bool IsVClosed() const override { return s->IsVClosed(); }
  bool IsUPeriodic() const override { return s->IsUPeriodic(); }
  double UPeriod() const override { return s->UPeriod(); }
  bool IsVPeriodic() const override { return s->IsVPeriodic(); }
  double VPeriod() const override { return s->VPeriod(); }
  double UResolution(const double R) const override { return s->UResolution(R); }
  double VResolution(const double R) const override { return s->VResolution(R); }
  GeomAbs_SurfaceType GetType() const override { return s->GetType(); }
  gp_Pln Plane() const override { return s->Plane(); }
  gp_Cylinder Cylinder() const override { return s->Cylinder(); }
  gp_Cone Cone() const override { return s->Cone(); }
  gp_Sphere Sphere() const override { return s->Sphere(); }
  gp_Torus Torus() const override { return s->Torus(); }
  int UDegree() const override { return s->UDegree(); }
  int NbUPoles() const override { return s->NbUPoles(); }
  int VDegree() const override { return s->VDegree(); }
  int NbVPoles() const override { return s->NbVPoles(); }
  int NbUKnots() const override { return s->NbUKnots(); }
  int NbVKnots() const override { return s->NbVKnots(); }
  bool IsURational() const override { return s->IsURational(); }
  bool IsVRational() const override { return s->IsVRational(); }
  occ::handle<Geom_BezierSurface> Bezier() const override { return s->Bezier(); }
  occ::handle<Geom_BSplineSurface> BSpline() const override { return s->BSpline(); }
  gp_Ax1 AxeOfRevolution() const override { return s->AxeOfRevolution(); }
  gp_Dir Direction() const override { return s->Direction(); }
  occ::handle<Adaptor3d_Curve> BasisCurve() const override { return s->BasisCurve(); }
  occ::handle<Adaptor3d_Surface> BasisSurface() const override { return s->BasisSurface(); }
  double OffsetValue() const override { return s->OffsetValue(); }
  gp_Pnt EvalD0(const double u, const double v) const override { ++gCount[0]; return s->EvalD0(u, v); }
  Geom_Surface::ResD1 EvalD1(const double u, const double v) const override { ++gCount[1]; return s->EvalD1(u, v); }
  Geom_Surface::ResD2 EvalD2(const double u, const double v) const override { ++gCount[2]; return s->EvalD2(u, v); }
  Geom_Surface::ResD3 EvalD3(const double u, const double v) const override { return s->EvalD3(u, v); }
  gp_Vec EvalDN(const double u, const double v, const int nu, const int nv) const override { return s->EvalDN(u, v, nu, nv); }
};

// ---- surfaces

struct Surf {
  occ::handle<Geom_Surface> geom;
  occ::handle<CountSurf> ad;
  std::string json;
  double b[4];
};

/// gp_Ax3(P, N, Vx) from raw inputs, printed as given.
struct AxIn {
  double p[3], n[3], x[3];
  gp_Ax3 ax3() const { return gp_Ax3(gp_Pnt(p[0], p[1], p[2]), gp_Dir(n[0], n[1], n[2]), gp_Dir(x[0], x[1], x[2])); }
  std::string json() const {
    return "[" + num(p[0]) + "," + num(p[1]) + "," + num(p[2]) + "," + num(n[0]) + "," + num(n[1]) + "," + num(n[2]) + "," +
           num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "]";
  }
};
inline AxIn ax(double px, double py, double pz, double nx, double ny, double nz, double xx, double xy, double xz) {
  AxIn a;
  a.p[0] = px; a.p[1] = py; a.p[2] = pz; a.n[0] = nx; a.n[1] = ny; a.n[2] = nz; a.x[0] = xx; a.x[1] = xy; a.x[2] = xz;
  return a;
}
/// Random axes; one in four along the coordinate axes.
inline AxIn randomAx(Rng &r, double spread = 3.0) {
  AxIn a;
  bool aligned = r.next() % 4 == 0;
  for (int k = 0; k < 3; ++k) a.p[k] = aligned && r.next() % 2 ? 0.0 : r.uniform(-spread, spread);
  if (aligned) {
    int i = (int)(r.next() % 3);
    double s = r.next() % 2 ? 1.0 : -1.0;
    for (int k = 0; k < 3; ++k) { a.n[k] = k == i ? s : 0.0; a.x[k] = k == (i + 1) % 3 ? 1.0 : 0.0; }
  } else {
    for (;;) {
      for (int k = 0; k < 3; ++k) { a.n[k] = r.uniform(-1, 1); a.x[k] = r.uniform(-1, 1); }
      gp_Vec n(a.n[0], a.n[1], a.n[2]), x(a.x[0], a.x[1], a.x[2]);
      if (n.Magnitude() > 0.1 && x.Magnitude() > 0.1 && n.CrossMagnitude(x) > 0.2 * n.Magnitude() * x.Magnitude()) break;
    }
  }
  return a;
}

/// The adaptor, bounded to `bnd` when given (GeomAdaptor_Surface(S, U1, U2, V1, V2), tolerances 0).
inline void finish(Surf &s, const std::string &body, const double *bnd) {
  occ::handle<GeomAdaptor_Surface> g = bnd ? new GeomAdaptor_Surface(s.geom, bnd[0], bnd[1], bnd[2], bnd[3]) : new GeomAdaptor_Surface(s.geom);
  s.ad = new CountSurf(g);
  s.b[0] = g->FirstUParameter(); s.b[1] = g->LastUParameter(); s.b[2] = g->FirstVParameter(); s.b[3] = g->LastVParameter();
  s.json = "{" + body + (bnd ? ",\"b\":" + oracle::arr({bnd[0], bnd[1], bnd[2], bnd[3]}) : std::string()) + "}";
}
inline Surf plane(const AxIn &a, const double *bnd) {
  Surf s; s.geom = new Geom_Plane(a.ax3());
  finish(s, "\"k\":\"pln\",\"ax\":" + a.json(), bnd);
  return s;
}
inline Surf cylinder(const AxIn &a, double R, const double *bnd) {
  Surf s; s.geom = new Geom_CylindricalSurface(a.ax3(), R);
  finish(s, "\"k\":\"cyl\",\"ax\":" + a.json() + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf cone(const AxIn &a, double ang, double R, const double *bnd) {
  Surf s; s.geom = new Geom_ConicalSurface(a.ax3(), ang, R);
  finish(s, "\"k\":\"con\",\"ax\":" + a.json() + ",\"ang\":" + num(ang) + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf sphere(const AxIn &a, double R, const double *bnd) {
  Surf s; s.geom = new Geom_SphericalSurface(a.ax3(), R);
  finish(s, "\"k\":\"sph\",\"ax\":" + a.json() + ",\"r\":" + num(R), bnd);
  return s;
}
inline Surf torus(const AxIn &a, double R1, double R2, const double *bnd) {
  Surf s; s.geom = new Geom_ToroidalSurface(a.ax3(), R1, R2);
  finish(s, "\"k\":\"tor\",\"ax\":" + a.json() + ",\"r\":" + num(R1) + ",\"r2\":" + num(R2), bnd);
  return s;
}
/// A clamped (or U-periodic) B-spline patch over a frame: poles row-major (U rows), heights from `hf(iu, iv)`.
template <class H>
inline Surf bsplineGrid(Rng &r, const AxIn &a, int nu, int nv, int ud, int vd, bool uper, double sx, double sy, double R, bool rational, H hf,
                        const double *bnd) {
  Surf s;
  int nuk = uper ? nu + 1 : nu - ud + 1, nvk = nv - vd + 1;
  NCollection_Array1<double> uk(1, nuk), vk(1, nvk);
  NCollection_Array1<int> um(1, nuk), vm(1, nvk);
  for (int k = 1; k <= nuk; ++k) { uk(k) = k - 1; um(k) = 1; }
  if (!uper) um(1) = um(nuk) = ud + 1;
  for (int k = 1; k <= nvk; ++k) { vk(k) = k - 1; vm(k) = 1; }
  vm(1) = vm(nvk) = vd + 1;
  gp_Ax3 x3 = a.ax3();
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  std::vector<double> pv, wv;
  for (int iu = 1; iu <= nu; ++iu)
    for (int iv = 1; iv <= nv; ++iv) {
      gp_XYZ q;
      if (uper) {
        double an = 2 * M_PI * (iu - 1) / nu;
        q = x3.Location().XYZ() + x3.XDirection().XYZ() * (R * cos(an)) + x3.YDirection().XYZ() * (R * sin(an)) + x3.Direction().XYZ() * (iv * sy + hf(iu, iv));
      } else {
        q = x3.Location().XYZ() + x3.XDirection().XYZ() * (iu * sx) + x3.YDirection().XYZ() * (iv * sy) + x3.Direction().XYZ() * hf(iu, iv);
      }
      p(iu, iv) = gp_Pnt(q);
      w(iu, iv) = rational ? r.uniform(0.6, 1.6) : 1.0;
      put(pv, q); wv.push_back(w(iu, iv));
    }
  if (rational) s.geom = new Geom_BSplineSurface(p, w, uk, vk, um, vm, ud, vd, uper, false);
  else s.geom = new Geom_BSplineSurface(p, uk, vk, um, vm, ud, vd, uper, false);
  std::vector<double> ukv, vkv; std::vector<int> umv, vmv;
  for (int k = 1; k <= nuk; ++k) { ukv.push_back(uk(k)); umv.push_back(um(k)); }
  for (int k = 1; k <= nvk; ++k) { vkv.push_back(vk(k)); vmv.push_back(vm(k)); }
  std::string body = "\"k\":\"bsp\",\"nv\":" + std::to_string(nv) + ",\"ud\":" + std::to_string(ud) + ",\"vd\":" + std::to_string(vd) +
                     ",\"up\":" + (uper ? "1" : "0") + ",\"p\":" + nums(pv) + (rational ? ",\"w\":" + nums(wv) : std::string()) +
                     ",\"uk\":" + nums(ukv) + ",\"um\":" + ints(umv) + ",\"vk\":" + nums(vkv) + ",\"vm\":" + ints(vmv);
  finish(s, body, bnd);
  return s;
}
template <class H>
inline Surf bezierGrid(Rng &r, const AxIn &a, int nu, int nv, double sx, double sy, bool rational, H hf, const double *bnd) {
  Surf s;
  gp_Ax3 x3 = a.ax3();
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  std::vector<double> pv, wv;
  for (int iu = 1; iu <= nu; ++iu)
    for (int iv = 1; iv <= nv; ++iv) {
      gp_XYZ q = x3.Location().XYZ() + x3.XDirection().XYZ() * (iu * sx) + x3.YDirection().XYZ() * (iv * sy) + x3.Direction().XYZ() * hf(iu, iv);
      p(iu, iv) = gp_Pnt(q);
      w(iu, iv) = rational ? r.uniform(0.6, 1.6) : 1.0;
      put(pv, q); wv.push_back(w(iu, iv));
    }
  if (rational) s.geom = new Geom_BezierSurface(p, w);
  else s.geom = new Geom_BezierSurface(p);
  std::string body = "\"k\":\"bez\",\"nv\":" + std::to_string(nv) + ",\"p\":" + nums(pv) + (rational ? ",\"w\":" + nums(wv) : std::string());
  finish(s, body, bnd);
  return s;
}

// ---- start points

/// Signed distance from S1(u, v) to S2 (by projection; sign from S2's normal); the foot in (u2, v2).
inline bool signedDist(const Surf &s1, const Surf &s2, double u, double v, double &d, double &u2, double &v2) {
  gp_Pnt P = s1.geom->Value(u, v);
  GeomAPI_ProjectPointOnSurf pr(P, s2.geom, s2.b[0], s2.b[1], s2.b[2], s2.b[3]);
  if (!pr.IsDone() || pr.NbPoints() == 0) return false;
  pr.LowerDistanceParameters(u2, v2);
  gp_Pnt Q; gp_Vec du, dv;
  s2.geom->D1(u2, v2, Q, du, dv);
  gp_Vec n = du.Crossed(dv);
  if (n.SquareMagnitude() < 1e-24) return false;
  d = gp_Vec(Q, P).Dot(n) / n.Magnitude();
  return true;
}

/// A start (u1, v1, u2, v2) near an intersection point: random segments of S1's box, a sign change of the
/// signed distance, bisection. False when none is found.
inline bool findStart(Rng &r, const Surf &s1, const Surf &s2, double st[4]) {
  for (int attempt = 0; attempt < 12; ++attempt) {
    double ua = r.uniform(s1.b[0], s1.b[1]), va = r.uniform(s1.b[2], s1.b[3]);
    double ub = r.uniform(s1.b[0], s1.b[1]), vb = r.uniform(s1.b[2], s1.b[3]);
    const int N = 40;
    double dprev = 0, tprev = 0, uu, vv;
    bool have = false;
    for (int k = 0; k <= N; ++k) {
      double t = (double)k / N, d;
      if (!signedDist(s1, s2, ua + t * (ub - ua), va + t * (vb - va), d, uu, vv)) { have = false; continue; }
      if (have && ((d < 0) != (dprev < 0)) && std::abs(d - dprev) < 0.5 * (s1.b[1] - s1.b[0] + s1.b[3] - s1.b[2]) + 10) {
        double t0 = tprev, t1 = t, d0 = dprev;
        for (int it = 0; it < 60; ++it) {
          double tm = 0.5 * (t0 + t1), dm;
          if (!signedDist(s1, s2, ua + tm * (ub - ua), va + tm * (vb - va), dm, uu, vv)) break;
          if ((dm < 0) == (d0 < 0)) { t0 = tm; d0 = dm; } else t1 = tm;
        }
        double tm = 0.5 * (t0 + t1), dm;
        st[0] = ua + tm * (ub - ua); st[1] = va + tm * (vb - va);
        if (!signedDist(s1, s2, st[0], st[1], dm, st[2], st[3])) break;
        if (std::abs(dm) < 1e-6) return true;
        break;
      }
      dprev = d; tprev = t; have = true;
    }
  }
  return false;
}

inline std::string line(const occ::handle<IntSurf_LineOn2S> &l) {
  std::vector<double> v;
  if (!l.IsNull())
    for (int k = 1; k <= l->NbPoints(); ++k) {
      const IntSurf_PntOn2S &p = l->Value(k);
      put(v, p.Value().XYZ());
      double a, b, c, d; p.Parameters(a, b, c, d);
      v.push_back(a); v.push_back(b); v.push_back(c); v.push_back(d);
    }
  return nums(v);
}
inline std::string pnt2s(const IntSurf_PntOn2S &p) {
  double a, b, c, d; p.Parameters(a, b, c, d);
  return oracle::arr({p.Value().X(), p.Value().Y(), p.Value().Z(), a, b, c, d});
}
}  // namespace iw
