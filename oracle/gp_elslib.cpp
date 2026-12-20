// Oracle for occt-gp ElSLib (axis-based functions; Iso and surface-type overloads in later sections).
// Layout per case: see gp_common.hxx (Ax3 = loc, dir, xdir, ydir).
#include "gp_common.hxx"
#include <cmath>
#include <vector>
#include <ElSLib.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

using namespace gpo;

// Angles where glibc's sincos differs from its sin or cos (about 0.13% of arguments): GCC turns sin(x) and cos(x)
// of one argument into sincos in most ElCLib/ElSLib functions, so the port must call sincos exactly there.
static std::vector<double> sincosSensitive() {
  std::vector<double> out;
  Rng g(0x51C05u);
  volatile double vx;
  while (out.size() < 64) {
    vx = g.uniform(-10, 10);
    double x = vx, s, c;
    sincos(x, &s, &c);
    vx = x;
    double s1 = std::sin(vx);
    vx = x;
    double c1 = std::cos(vx);
    if (s != s1 || c != c1) out.push_back(x);
  }
  return out;
}
static double param(Rng &r) {
  static const double s[] = {0.0, M_PI, -M_PI, 2 * M_PI, M_PI / 2, -M_PI / 2, 1e-13, 3 * M_PI / 2, 1e6, -1e5, 4 * M_PI, 1e-300};
  static const std::vector<double> sens = sincosSensitive();
  switch (r.next() % 8) {
    case 0: case 1: return s[r.next() % 12];
    case 2: case 3: case 4: return sens[r.next() % sens.size()];
    default: return r.uniform(-10, 10);
  }
}
static double radius(Rng &r) {
  switch (r.next() % 6) {
    case 0: return r.uniform(1e-6, 1e-3);
    case 1: return r.uniform(1e3, 1e6);
    default: return r.uniform(0.1, 100);
  }
}
static double semi(Rng &r) {
  static const double s[] = {M_PI / 4, -M_PI / 4, 1e-9, M_PI / 2 - 1e-9, -1.2};
  static const std::vector<double> sens = sincosSensitive();
  if (r.next() % 3 == 0) return s[r.next() % 5];
  if (r.next() % 2 == 0) {
    double a = sens[r.next() % sens.size()];
    if (std::fabs(a) < 1.5) return a;
  }
  return r.uniform(-1.5, 1.5);
}

template <class D2F> static V d2vals(D2F f) {
  gp_Pnt P; gp_Vec Vu, Vv, Vuu, Vvv, Vuv;
  f(P, Vu, Vv, Vuu, Vvv, Vuv);
  return vals(P, Vu, Vv, Vuu, Vvv, Vuv);
}
template <class D3F> static V d3vals(D3F f) {
  gp_Pnt P; gp_Vec Vu, Vv, Vuu, Vvv, Vuv, Vuuu, Vvvv, Vuuv, Vuvv;
  f(P, Vu, Vv, Vuu, Vvv, Vuv, Vuuu, Vvvv, Vuuv, Vuvv);
  return vals(P, Vu, Vv, Vuu, Vvv, Vuv, Vuuu, Vvvv, Vuuv, Vuvv);
}

int main() {
  Writer w("gp_elslib");
  Rng r(0xE15Bu);
  const int N = 80;
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double u = param(r), v = param(r), ra = radius(r), rb = radius(r), sa = semi(r);
    if (i % 5 == 0) rb = ra * r.uniform(1.01, 3);  // torus with minor > major (lemon/apple)
    if (i % 11 == 0) v = r.uniform(-1e-3, 1e-3);
    // plane
    w("plane_value", vals(u, v, a), [&] { return vals(ElSLib::PlaneValue(u, v, a)); });
    w("plane_d0", vals(u, v, a), [&] { gp_Pnt P; ElSLib::PlaneD0(u, v, a, P); return vals(P); });
    w("plane_d1", vals(u, v, a), [&] { gp_Pnt P; gp_Vec A, B; ElSLib::PlaneD1(u, v, a, P, A, B); return vals(P, A, B); });
    // cone
    w("cone_value", vals(u, v, a, ra, sa), [&] { return vals(ElSLib::ConeValue(u, v, a, ra, sa)); });
    w("cone_d0", vals(u, v, a, ra, sa), [&] { gp_Pnt P; ElSLib::ConeD0(u, v, a, ra, sa, P); return vals(P); });
    w("cone_d1", vals(u, v, a, ra, sa), [&] { gp_Pnt P; gp_Vec A, B; ElSLib::ConeD1(u, v, a, ra, sa, P, A, B); return vals(P, A, B); });
    w("cone_d2", vals(u, v, a, ra, sa), [&] { return d2vals([&](auto &...o) { ElSLib::ConeD2(u, v, a, ra, sa, o...); }); });
    w("cone_d3", vals(u, v, a, ra, sa), [&] { return d3vals([&](auto &...o) { ElSLib::ConeD3(u, v, a, ra, sa, o...); }); });
    // cylinder
    w("cylinder_value", vals(u, v, a, ra), [&] { return vals(ElSLib::CylinderValue(u, v, a, ra)); });
    w("cylinder_d0", vals(u, v, a, ra), [&] { gp_Pnt P; ElSLib::CylinderD0(u, v, a, ra, P); return vals(P); });
    w("cylinder_d1", vals(u, v, a, ra), [&] { gp_Pnt P; gp_Vec A, B; ElSLib::CylinderD1(u, v, a, ra, P, A, B); return vals(P, A, B); });
    w("cylinder_d2", vals(u, v, a, ra), [&] { return d2vals([&](auto &...o) { ElSLib::CylinderD2(u, v, a, ra, o...); }); });
    w("cylinder_d3", vals(u, v, a, ra), [&] { return d3vals([&](auto &...o) { ElSLib::CylinderD3(u, v, a, ra, o...); }); });
    // sphere
    w("sphere_value", vals(u, v, a, ra), [&] { return vals(ElSLib::SphereValue(u, v, a, ra)); });
    w("sphere_d0", vals(u, v, a, ra), [&] { gp_Pnt P; ElSLib::SphereD0(u, v, a, ra, P); return vals(P); });
    w("sphere_d1", vals(u, v, a, ra), [&] { gp_Pnt P; gp_Vec A, B; ElSLib::SphereD1(u, v, a, ra, P, A, B); return vals(P, A, B); });
    w("sphere_d2", vals(u, v, a, ra), [&] { return d2vals([&](auto &...o) { ElSLib::SphereD2(u, v, a, ra, o...); }); });
    w("sphere_d3", vals(u, v, a, ra), [&] { return d3vals([&](auto &...o) { ElSLib::SphereD3(u, v, a, ra, o...); }); });
    // torus
    w("torus_value", vals(u, v, a, ra, rb), [&] { return vals(ElSLib::TorusValue(u, v, a, ra, rb)); });
    w("torus_d0", vals(u, v, a, ra, rb), [&] { gp_Pnt P; ElSLib::TorusD0(u, v, a, ra, rb, P); return vals(P); });
    w("torus_d1", vals(u, v, a, ra, rb), [&] { gp_Pnt P; gp_Vec A, B; ElSLib::TorusD1(u, v, a, ra, rb, P, A, B); return vals(P, A, B); });
    w("torus_d2", vals(u, v, a, ra, rb), [&] { return d2vals([&](auto &...o) { ElSLib::TorusD2(u, v, a, ra, rb, o...); }); });
    w("torus_d3", vals(u, v, a, ra, rb), [&] { return d3vals([&](auto &...o) { ElSLib::TorusD3(u, v, a, ra, rb, o...); }); });
    // DN for Nu, Nv in -1..6
    for (int nu = -1; nu <= 6 && i % 4 == 0; ++nu)
      for (int nv = -1; nv <= 6; ++nv) {
        double fu = nu, fv = nv;
        w("plane_dn", vals(u, v, a, fu, fv), [&] { return vals(ElSLib::PlaneDN(u, v, a, nu, nv)); });
        w("cone_dn", vals(u, v, a, ra, sa, fu, fv), [&] { return vals(ElSLib::ConeDN(u, v, a, ra, sa, nu, nv)); });
        w("cylinder_dn", vals(u, v, a, ra, fu, fv), [&] { return vals(ElSLib::CylinderDN(u, v, a, ra, nu, nv)); });
        w("sphere_dn", vals(u, v, a, ra, fu, fv), [&] { return vals(ElSLib::SphereDN(u, v, a, ra, nu, nv)); });
        w("torus_dn", vals(u, v, a, ra, rb, fu, fv), [&] { return vals(ElSLib::TorusDN(u, v, a, ra, rb, nu, nv)); });
      }
    // Parameters: on the surface, off it, on the axis, at the origin, at the apex / poles.
    double pu = r.uniform(-7, 7), pv = r.uniform(-3, 3);
    gp_Pnt Z = a.Location().Translated(gp_Vec(a.Direction()) * pv);
    gp_Pnt pts[] = {pnt(r), a.Location(), Z, ElSLib::PlaneValue(pu, pv, a), ElSLib::CylinderValue(pu, pv, a, ra),
                    ElSLib::ConeValue(pu, pv, a, ra, sa), ElSLib::ConeValue(pu, -ra / std::sin(sa), a, ra, sa),
                    ElSLib::ConeValue(pu, -2 * ra / std::sin(sa), a, ra, sa), ElSLib::SphereValue(pu, pv, a, ra),
                    ElSLib::SphereValue(pu, M_PI / 2, a, ra), ElSLib::SphereValue(pu, -M_PI / 2, a, ra),
                    ElSLib::TorusValue(pu, pv, a, ra, rb), ElSLib::TorusValue(pu, M_PI, a, ra, ra)};
    for (const gp_Pnt &p : pts) {
      w("plane_parameters", vals(a, p), [&] { double U, V; ElSLib::PlaneParameters(a, p, U, V); return vals(U, V); });
      w("cylinder_parameters", vals(a, ra, p), [&] { double U, V; ElSLib::CylinderParameters(a, ra, p, U, V); return vals(U, V); });
      w("cone_parameters", vals(a, ra, sa, p), [&] { double U, V; ElSLib::ConeParameters(a, ra, sa, p, U, V); return vals(U, V); });
      w("sphere_parameters", vals(a, ra, p), [&] { double U, V; ElSLib::SphereParameters(a, ra, p, U, V); return vals(U, V); });
      w("torus_parameters", vals(a, ra, rb, p), [&] { double U, V; ElSLib::TorusParameters(a, ra, rb, p, U, V); return vals(U, V); });
      w("torus_parameters", vals(a, ra, ra, p), [&] { double U, V; ElSLib::TorusParameters(a, ra, ra, p, U, V); return vals(U, V); });
    }
  }
  // Iso curves, and the surface-type overloads (ElSLib.lxx) with every wrapper of one surface in one case.
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a = ax3(r);
    double u = param(r), v = param(r), ra = radius(r), rb = radius(r), sa = semi(r);
    if (i % 5 == 0) rb = ra * r.uniform(1.01, 3);
    if (i % 4 == 1) v = -r.uniform(0.5, 3) * ra;  // cone / torus sections with negative radius
    auto lin = [](const gp_Lin &L) { return vals(L.Position()); };
    auto circ = [](const gp_Circ &C) { return vals(C.Position(), C.Radius()); };
    w("plane_u_iso", vals(a, u), [&] { return lin(ElSLib::PlaneUIso(a, u)); });
    w("plane_v_iso", vals(a, v), [&] { return lin(ElSLib::PlaneVIso(a, v)); });
    w("cylinder_u_iso", vals(a, ra, u), [&] { return lin(ElSLib::CylinderUIso(a, ra, u)); });
    w("cylinder_v_iso", vals(a, ra, v), [&] { return circ(ElSLib::CylinderVIso(a, ra, v)); });
    w("cone_u_iso", vals(a, ra, sa, u), [&] { return lin(ElSLib::ConeUIso(a, ra, sa, u)); });
    w("cone_v_iso", vals(a, ra, sa, v), [&] { return circ(ElSLib::ConeVIso(a, ra, sa, v)); });
    w("sphere_u_iso", vals(a, ra, u), [&] { return circ(ElSLib::SphereUIso(a, ra, u)); });
    w("sphere_v_iso", vals(a, ra, v), [&] { return circ(ElSLib::SphereVIso(a, ra, v)); });
    w("torus_u_iso", vals(a, ra, rb, u), [&] { return circ(ElSLib::TorusUIso(a, ra, rb, u)); });
    w("torus_v_iso", vals(a, ra, rb, v), [&] { return circ(ElSLib::TorusVIso(a, ra, rb, v)); });
    double rr = (i % 7 == 0) ? -ra : ra;
    gp_Pnt p = (i % 2 == 0) ? pnt(r) : ElSLib::TorusValue(r.uniform(-7, 7), r.uniform(-7, 7), a, ra, rb);
    w("pln_all", vals(u, v, a, p), [&] {
      gp_Pln S(a); gp_Pnt P0, P1; gp_Vec A, B; double U, V;
      ElSLib::D0(u, v, S, P0); ElSLib::D1(u, v, S, P1, A, B); ElSLib::Parameters(S, p, U, V);
      return vals(ElSLib::Value(u, v, S), P0, P1, A, B, ElSLib::DN(u, v, S, 1, 0), ElSLib::DN(u, v, S, 0, 1), U, V);
    });
#define SURF_ALL(NAME, MAKE, ...)                                                                                   \
    w(NAME, vals(u, v, a, __VA_ARGS__, p), [&] {                                                                     \
      MAKE; gp_Pnt P0, P1; gp_Vec A, B; double PU, PV;                                                                 \
      ElSLib::D0(u, v, S, P0); ElSLib::D1(u, v, S, P1, A, B); ElSLib::Parameters(S, p, PU, PV);                        \
      V d2 = d2vals([&](auto &...o) { ElSLib::D2(u, v, S, o...); });                                                 \
      V d3 = d3vals([&](auto &...o) { ElSLib::D3(u, v, S, o...); });                                                 \
      V out = vals(ElSLib::Value(u, v, S), P0, P1, A, B, ElSLib::DN(u, v, S, 1, 1), ElSLib::DN(u, v, S, 2, 3), PU, PV); \
      out.insert(out.end(), d2.begin(), d2.end());                                                                   \
      out.insert(out.end(), d3.begin(), d3.end());                                                                   \
      return out;                                                                                                    \
    });
    SURF_ALL("cone_all", gp_Cone S(a, sa, rr), rr, sa)
    SURF_ALL("cylinder_all", gp_Cylinder S(a, rr), rr)
    SURF_ALL("sphere_all", gp_Sphere S(a, rr), rr)
    SURF_ALL("torus_all", gp_Torus S(a, rr, rb), rr, rb)
  }
  return 0;
}
