// BndLib_AddSurface::Add / AddOptimal (OCCT 8: GeomBndLib_Surface) on GeomAdaptor_Surface over the elementary Geom
// surfaces (plane, cylinder, cone, sphere, torus), bare or in a Geom_RectangularTrimmedSurface, on the adaptor's
// bounds or on explicit (finite, infinite, wrapped, reversed) ranges, onto void or filled boxes, with tolerances.
// Case inputs: box recipe, mode (0 Add(S, Tol), 1 Add(S, U1, U2, V1, V2, Tol)), u1, u2, v1, v2, tol, load
// (0 Load(S), 1 Load(S, bounds)), lu1, lu2, lv1, lv2, trimmed (0/1), tu1, tu2, tv1, tv2, kind, Ax3 as P, N, X, Y,
// r1, r2.
#include "bnd_common.hxx"
#include <BndLib_AddSurface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>

using namespace bndo;

static double par(Rng &r, double lo, double hi) {
  switch (r.next() % 14) {
    case 0: return -2e100;
    case 1: return 2e100;
    case 2: return 0.0;
    default: return r.uniform(lo, hi);
  }
}
static void urange(Rng &r, double &u1, double &u2) {
  switch (r.next() % 9) {
    case 0: u1 = 0; u2 = 2 * M_PI; return;
    case 1: u1 = r.uniform(-10, 10); u2 = u1 + 2 * M_PI; return;
    case 2: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(2 * M_PI, 20); return;
    case 3: u1 = r.uniform(-10, 10); u2 = u1 - r.uniform(0, 3); return;
    case 4: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(0, 1e-3); return;
    case 5: u1 = (double)(int)r.uniform(-8, 8) * M_PI / 4; u2 = (double)(int)r.uniform(-8, 8) * M_PI / 4; return;
    default: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(0, 2 * M_PI); return;
  }
}
static void vrange(Rng &r, int kind, double &v1, double &v2) {
  if (kind == 3) {
    switch (r.next() % 5) {
      case 0: v1 = -M_PI / 2; v2 = M_PI / 2; return;
      case 1: v1 = r.uniform(-M_PI / 2, 0); v2 = M_PI / 2; return;
      case 2: v1 = r.uniform(-7, 7); v2 = v1 + r.uniform(-1, 7); return;
      default: v1 = r.uniform(-M_PI / 2, M_PI / 2); v2 = r.uniform(v1, M_PI / 2); return;
    }
  }
  if (kind == 4) { urange(r, v1, v2); return; }
  v1 = par(r, -50, 50); v2 = par(r, -50, 50);
  if (r.next() % 4 == 0 && v2 < v1) std::swap(v1, v2);
}
static double radius(Rng &r) {
  switch (r.next() % 8) {
    case 0: return r.uniform(0, 1e-6);
    case 1: return r.uniform(1e3, 1e5);
    default: return r.uniform(0.01, 50);
  }
}

int main() {
  gpo::Writer w("bnd_surf");
  Rng r(0xb5f5);
  auto res3 = [](const Bnd_Box &b) { V v; raw(v, b); return v; };
  for (int i = 0; i < 6000; ++i) {
    int kind = i % 5;
    gp_Pnt p = gpo::pnt(r);
    gp_Dir n = bdir(r), x;
    for (;;) { x = bdir(r); if (!n.IsParallel(x, 1e-3)) break; }
    gp_Ax3 A(p, n, x);
    if (r.next() % 4 == 0) A.YReverse();
    double r1 = radius(r), r2 = 0;
    if (kind == 2) r2 = (r.next() % 2 ? 1 : -1) * r.uniform(0.05, 1.5);
    if (kind == 4) r2 = r.next() % 5 == 0 ? r1 * r.uniform(1, 2) : r1 * r.uniform(0.01, 1);
    occ::handle<Geom_Surface> s;
    try {
      switch (kind) {
        case 0: s = new Geom_Plane(A); break;
        case 1: s = new Geom_CylindricalSurface(A, r1); break;
        case 2: s = new Geom_ConicalSurface(A, r2, r1); break;
        case 3: s = new Geom_SphericalSurface(A, r1); break;
        default: s = new Geom_ToroidalSurface(A, r1, r2); break;
      }
    } catch (const Standard_Failure &) { continue; }
    double tu1, tu2, tv1, tv2;
    urange(r, tu1, tu2); vrange(r, kind, tv1, tv2);
    if (kind == 0) { tu1 = par(r, -50, 50); tu2 = par(r, -50, 50); }
    bool trimmed = r.next() % 3 == 0;
    if (trimmed) {
      if (Precision::IsInfinite(tv1) || Precision::IsInfinite(tv2) || Precision::IsInfinite(tu1) || Precision::IsInfinite(tu2)) trimmed = false;
      else {
        try { s = new Geom_RectangularTrimmedSurface(s, tu1, tu2, tv1, tv2); } catch (const Standard_Failure &) { trimmed = false; }
      }
    }
    GeomAdaptor_Surface ga;
    int load = (int)(r.next() % 3 == 0);
    double lu1, lu2, lv1, lv2;
    urange(r, lu1, lu2); vrange(r, kind, lv1, lv2);
    if (lu2 < lu1) std::swap(lu1, lu2);
    if (lv2 < lv1) std::swap(lv1, lv2);
    try {
      if (load) ga.Load(s, lu1, lu2, lv1, lv2); else ga.Load(s);
    } catch (const Standard_Failure &) { continue; }
    int mode = (int)(r.next() % 2);
    double u1, u2, v1, v2;
    urange(r, u1, u2); vrange(r, kind, v1, v2);
    if (kind == 0) { u1 = par(r, -50, 50); u2 = par(r, -50, 50); }
    V a;
    Box3 B = r.next() % 3 ? Box3() : box3(r);
    V rec = B.recipe();
    a.insert(a.end(), rec.begin(), rec.end());
    double t = tol(r);
    put(a, (double)mode, u1, u2, v1, v2, t, (double)load, lu1, lu2, lv1, lv2, (double)trimmed, tu1, tu2, tv1, tv2);
    put(a, (double)kind, A.Location(), A.Direction(), A.XDirection(), A.YDirection(), r1, r2);
    Box3 B2 = B;
    w("add", a, [&] {
      if (mode == 0) BndLib_AddSurface::Add(ga, t, B.b); else BndLib_AddSurface::Add(ga, u1, u2, v1, v2, t, B.b);
      return res3(B.b);
    });
    if (kind < 4)
      w("addopt", a, [&] {
        if (mode == 0) BndLib_AddSurface::AddOptimal(ga, t, B2.b); else BndLib_AddSurface::AddOptimal(ga, u1, u2, v1, v2, t, B2.b);
        return res3(B2.b);
      });
  }
}
