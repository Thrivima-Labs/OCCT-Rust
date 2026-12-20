// GeomAPI_PointsToBSplineSurface: Init(Points, ParType, DegMin, DegMax, Continuity, Tol3D, periodic),
// Interpolate(Points, ParType, periodic), Init(ZPoints, X0, dX, Y0, dY, …) and Interpolate(ZPoints, …) on random
// grids (smooth sheets with noise, wavy, random, near-degenerate rows/columns, closed rings for the periodic form).
//   make -C oracle bin/approx_surf && oracle/bin/approx_surf > goldens/approx_surf.json
#include "approx_common.hxx"
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <cmath>
#include <cstdlib>

using namespace apx;

static double rtol(oracle::Rng &r) {
  double u = r.uniform(0, 1);
  return u < 0.2 ? 1e-7 : (u < 0.45 ? 1e-3 : (u < 0.65 ? 1e-1 : std::pow(10.0, r.uniform(-6, 0))));
}

static void surf_json(Obj &o, const occ::handle<Geom_BSplineSurface> &S) {
  V p, uk, vk;
  I um, vm;
  for (int i = 1; i <= S->NbUPoles(); ++i)
    for (int j = 1; j <= S->NbVPoles(); ++j) { gp_Pnt q = S->Pole(i, j); p.push_back(q.X()); p.push_back(q.Y()); p.push_back(q.Z()); }
  for (int i = 1; i <= S->NbUKnots(); ++i) { uk.push_back(S->UKnot(i)); um.push_back(S->UMultiplicity(i)); }
  for (int i = 1; i <= S->NbVKnots(); ++i) { vk.push_back(S->VKnot(i)); vm.push_back(S->VMultiplicity(i)); }
  o.a("poles", p).i("nvp", S->NbVPoles()).a("uk", uk).a("vk", vk).ia("um", um).ia("vm", vm).i("ud", S->UDegree())
    .i("vd", S->VDegree()).i("up", S->IsUPeriodic());
}

int main(int argc, char **argv) {
  int ncases = argc > 1 ? std::atoi(argv[1]) : 1200;
  const char *only = std::getenv("APX_ONLY");
  oracle::Rng r(0xA9910C05);
  oracle::Out out;
  out.begin("approx_surf");
  for (int cs = 0; cs < ncases; ++cs) {
    Obj o;
    int form = cs % 4;
    double q = r.uniform(0, 1);
    int nu = q < 0.1 ? 2 + (int)r.uniform(0, 2) : 3 + (int)r.uniform(0, 9);
    int nv = r.uniform(0, 1) < 0.1 ? 2 + (int)r.uniform(0, 2) : 3 + (int)r.uniform(0, 9);
    int kind = (int)r.uniform(0, 5);
    double a = r.uniform(0.5, 3), b = r.uniform(0.5, 3), w = r.uniform(0.2, 2), noise = r.uniform(0, 1) < 0.5 ? 0 : r.uniform(0, 0.05);
    bool per = (form == 0 || form == 1) && r.uniform(0, 1) < 0.25;
    V pts;
    for (int i = 1; i <= nu; ++i)
      for (int j = 1; j <= nv; ++j) {
        double x, y, z;
        if (per) {
          double t = 2 * M_PI * (i - 1) / nu;
          x = a * std::cos(t); y = a * std::sin(t); z = b * (j - 1) + noise * r.uniform(-1, 1);
        } else if (kind == 0) { x = a * i + noise * r.uniform(-1, 1); y = b * j; z = std::sin(w * i) * std::cos(w * j); }
        else if (kind == 1) { x = a * i; y = b * j; z = 0.1 * i * j + noise * r.uniform(-1, 1); }
        else if (kind == 2) { x = r.uniform(-5, 5); y = r.uniform(-5, 5); z = r.uniform(-5, 5); }
        else if (kind == 3) { x = a * i; y = b * (j == 2 ? 1 : j); z = std::sin(w * i * j); }  // two equal columns
        else { x = a * i + 1e-9 * r.uniform(-1, 1); y = b * j; z = 1e-6 * r.uniform(-1, 1); }  // flat
        pts.push_back(x); pts.push_back(y); pts.push_back(z);
      }
    int dmin = 1 + (int)r.uniform(0, 5), dmax = dmin + (int)r.uniform(0, 6);
    int cont = (int)r.uniform(0, 7), par = (int)r.uniform(0, 3);
    double tol = rtol(r);
    double x0 = r.uniform(-5, 5), dx = r.uniform(0.1, 2), y0 = r.uniform(-5, 5), dy = r.uniform(0.1, 2);
    o.i("form", form).i("nu", nu).i("nv", nv).a("pts", pts).i("dmin", dmin).i("dmax", dmax).i("cont", cont).i("par", par)
      .f("tol", tol).i("per", per).f("x0", x0).f("dx", dx).f("y0", y0).f("dy", dy);
    if (only && std::atoi(only) != cs) continue;
    if (std::getenv("APX_TRACE")) std::fprintf(stderr, "case %d\n", cs);
    try {
      GeomAPI_PointsToBSplineSurface A;
      if (form <= 1) {
        NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
        for (int i = 1; i <= nu; ++i)
          for (int j = 1; j <= nv; ++j) { int k = 3 * ((i - 1) * nv + (j - 1)); P(i, j) = gp_Pnt(pts[k], pts[k + 1], pts[k + 2]); }
        if (form == 0) A.Init(P, (Approx_ParametrizationType)par, dmin, dmax, (GeomAbs_Shape)cont, tol, per);
        else A.Interpolate(P, (Approx_ParametrizationType)par, per);
      } else {
        NCollection_Array2<double> Z(1, nu, 1, nv);
        for (int i = 1; i <= nu; ++i)
          for (int j = 1; j <= nv; ++j) Z(i, j) = pts[3 * ((i - 1) * nv + (j - 1)) + 2];
        if (form == 2) A.Init(Z, x0, dx, y0, dy, dmin, dmax, (GeomAbs_Shape)cont, tol);
        else A.Interpolate(Z, x0, dx, y0, dy);
      }
      surf_json(o, A.Surface());
    } catch (Standard_Failure &) {
      o.i("e", 1);
    }
    out.case_(o.done());
  }
  out.end();
}
