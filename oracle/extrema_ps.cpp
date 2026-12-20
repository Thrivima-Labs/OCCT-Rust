// Oracle for occt-extrema: Extrema_ExtPS on elementary surfaces (Extrema_ExtPElS + TreatSolution) and
// GeomAPI_ProjectPointOnSurf.
//
// Case inputs: surface kind (0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus), Ax3, radii/angle (2 numbers),
// mode (0 whole surface, 1 bounded), bounds u1 u2 v1 v2, tolerance, point P.
// Outputs: IsDone; when done NbExt and per extremum SquareDistance, U, V, point; then GeomAPI_ProjectPointOnSurf
// (mode 0: Init(P, S); mode 1: Init(P, S, u1, u2, v1, v2, tol)): NbPoints and, when > 0, LowerDistance,
// LowerDistanceParameters, NearestPoint. "e":1 when OCCT throws.
#include "extrema_common.hxx"
#include <ElSLib.hxx>
#include <Extrema_ExtPS.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>

using namespace ext;

namespace {
occ::handle<Geom_Surface> build(int k, const gp_Ax3 &a, double r1, double r2) {
  switch (k) {
    case 0: return new Geom_Plane(a);
    case 1: return new Geom_CylindricalSurface(a, r1);
    case 2: return new Geom_ConicalSurface(a, r2, r1);
    case 3: return new Geom_SphericalSurface(a, r1);
    default: return new Geom_ToroidalSurface(a, r1, r2);
  }
}

// A point: on special spots (axis, apex, poles, centre), on or near the surface, or anywhere.
gp_Pnt genPoint(Rng &r, int k, const gp_Ax3 &a, double r1, double r2, const occ::handle<Geom_Surface> &s) {
  gp_Vec z(a.Direction());
  switch (r.next() % 8) {
    case 0: return a.Location();                                                  // centre / apex / origin
    case 1: return a.Location().Translated(r.uniform(-20, 20) * z);               // on the axis
    case 2:
      if (k == 3) return a.Location().Translated((r.next() % 2 ? r1 : -r1) * z);   // a pole
      if (k == 2) return ElSLib::Value(0, -r1 / std::cos(r2), gp_Cone(a, r2, r1)); // the apex
      break;
    case 3: return a.Location().Translated(r.uniform(-1e-9, 1e-9) * gp_Vec(a.XDirection())); // near the axis
    default: break;
  }
  double u = r.uniform(-7, 7), v = (k == 3) ? r.uniform(-1.5, 1.5) : r.uniform(-10, 10);
  if (k == 4) v = r.uniform(-7, 7);
  gp_Pnt p;
  try { p = s->Value(u, v); } catch (const Standard_Failure &) { p = a.Location(); }
  static const double ds[] = {0.0, 1e-9, 1e-4, 0.5, 3.0, 40.0};
  return p.Translated(ds[r.next() % 6] * gp_Vec(dir(r)));
}
} // namespace

int main() {
  Writer w("extrema_ps");
  Rng r(0xE7A9500u);
  static const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus"};
  static const char *modes[] = {"full", "bounded"};
  for (int k = 0; k < 5; ++k) {
    for (int n = 0; n < 300; ++n) {
      for (int mode = 0; mode < 2; ++mode) {
        gp_Ax3 a = ax3(r);
        double r1 = r.uniform(0.5, 20), r2;
        if (k == 2) r2 = (r.next() % 2 ? 1 : -1) * r.uniform(0.05, 1.5);
        else if (k == 4) r2 = r.next() % 5 == 0 ? r1 * r.uniform(1.0, 1.5) : r1 * r.uniform(0.05, 0.9); // spindle tori too
        else r2 = 0;
        if (k == 4 && r.next() % 6 == 0) r2 = r1; // horn torus
        occ::handle<Geom_Surface> s;
        try { s = build(k, a, r1, r2); } catch (const Standard_Failure &) { continue; }
        double u1 = r.uniform(-7, 7), u2 = u1 + r.uniform(0.1, 7);
        double v1, v2;
        if (k == 3) { v1 = r.uniform(-1.57, 1.0); v2 = std::min(v1 + r.uniform(0.1, 3), M_PI / 2); }
        else { v1 = r.uniform(-10, 10); v2 = v1 + r.uniform(0.1, 10); }
        if (r.next() % 4 == 0) { u1 = 0; u2 = 2 * M_PI; }
        double tol = r.next() % 2 ? 1e-9 : 1e-7;
        gp_Pnt P = genPoint(r, k, a, r1, r2, s);
        V in;
        put(in, (double)k, a, r1, r2, (double)mode, u1, u2, v1, v2, tol, P);
        w(std::string(kinds[k]) + "_" + modes[mode], in, [&] {
          V o;
          GeomAdaptor_Surface ad;
          if (mode == 0) ad.Load(s);
          else ad.Load(s, u1, u2, v1, v2);
          Extrema_ExtPS e(P, ad, tol, tol);
          put(o, e.IsDone() ? 1.0 : 0.0);
          if (e.IsDone()) {
            put(o, (double)e.NbExt());
            for (int i = 1; i <= e.NbExt(); ++i) {
              double u, v;
              e.Point(i).Parameter(u, v);
              put(o, e.SquareDistance(i), u, v, e.Point(i).Value());
            }
          }
          GeomAPI_ProjectPointOnSurf api;
          if (mode == 0) api.Init(P, s);
          else api.Init(P, s, u1, u2, v1, v2, tol);
          put(o, (double)api.NbPoints());
          if (api.NbPoints() > 0) {
            double u, v;
            api.LowerDistanceParameters(u, v);
            put(o, api.LowerDistance(), u, v, api.NearestPoint());
          }
          return o;
        });
      }
    }
  }
  return 0;
}
