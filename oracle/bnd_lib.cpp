// BndLib::Add for gp curves and surfaces (lines, conics, quadrics, torus), 3D and 2D, finite / infinite / wrapped /
// reversed parameter ranges, onto void or already filled boxes, with tolerances.
#include "bnd_common.hxx"
#include <BndLib.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Parab.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Cone.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Ax22d.hxx>

using namespace bndo;

// Parameters: infinite (both conventions), the 0.5*Infinite threshold, finite.
static double par(Rng &r, double lo, double hi) {
  switch (r.next() % 14) {
    case 0: return -2e100;
    case 1: return 2e100;
    case 2: return -1e100;
    case 3: return 1e100;
    case 4: return -9.99e99;
    case 5: return 0.0;
    default: return r.uniform(lo, hi);
  }
}
// An angular range: full, partial, wrapped, reversed, longer than a period, negative.
static void urange(Rng &r, double &u1, double &u2) {
  switch (r.next() % 10) {
    case 0: u1 = 0; u2 = 2 * M_PI; return;
    case 1: u1 = r.uniform(-10, 10); u2 = u1 + 2 * M_PI; return;
    case 2: u1 = r.uniform(-10, 10); u2 = u1 + 2 * M_PI - 1e-15; return;
    case 3: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(2 * M_PI, 20); return;
    case 4: u1 = r.uniform(-10, 10); u2 = u1 - r.uniform(0, 3); return;
    case 5: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(0, 1e-3); return;
    case 6: u1 = (double)(int)r.uniform(-8, 8) * M_PI / 4; u2 = (double)(int)r.uniform(-8, 8) * M_PI / 4; return;
    default: u1 = r.uniform(-10, 10); u2 = u1 + r.uniform(0, 2 * M_PI); return;
  }
}

struct In {
  V a;
  Box3 B;
  Box2 B2;
};
static gp_Ax2 ax2(Rng &r, V &a) {
  gp_Pnt p = gpo::pnt(r);
  gp_Dir n = bdir(r), x;
  for (;;) { x = bdir(r); if (!n.IsParallel(x, 1e-3)) break; }
  put(a, p, n, x);
  return gp_Ax2(p, n, x);
}
static gp_Ax3 ax3(Rng &r, V &a) {
  gp_Pnt p = gpo::pnt(r);
  gp_Dir n = bdir(r), x;
  for (;;) { x = bdir(r); if (!n.IsParallel(x, 1e-3)) break; }
  bool left = r.next() % 4 == 0;
  put(a, p, n, x);
  a.push_back(left);
  gp_Ax3 A(p, n, x);
  if (left) A.YReverse();
  return A;
}
static gp_Ax22d ax22(Rng &r, V &a) {
  gp_Pnt2d p(gpo::coord(r), gpo::coord(r));
  gp_Dir2d d = bdir2(r);
  bool sense = r.next() % 3 != 0;
  put2(a, p.XY()); put2(a, d.XY()); a.push_back(sense);
  return gp_Ax22d(p, d, sense);
}
static double radius(Rng &r) {
  switch (r.next() % 8) {
    case 0: return r.uniform(0, 1e-6);
    case 1: return r.uniform(1e3, 1e5);
    default: return r.uniform(0.01, 50);
  }
}

int main() {
  gpo::Writer w("bnd_lib");
  Rng r(0xb11b);
  auto start3 = [&](V &a) { Box3 B = r.next() % 3 ? Box3() : box3(r); V rec = B.recipe(); a.insert(a.end(), rec.begin(), rec.end()); return B; };
  auto start2 = [&](V &a) { Box2 B = r.next() % 3 ? Box2() : box2(r); V rec = B.recipe(); a.insert(a.end(), rec.begin(), rec.end()); return B; };
  auto res3 = [](const Bnd_Box &b) { V v; raw(v, b); return v; };
  auto res2 = [](const Bnd_Box2d &b) { V v; raw(v, b); return v; };
  for (int i = 0; i < 1500; ++i) {
    {  // line
      V a; Box3 B = start3(a);
      gp_Pnt p = gpo::pnt(r); gp_Dir d = bdir(r); double p1 = par(r, -100, 100), p2 = par(r, -100, 100), t = tol(r);
      put(a, p, d); a.push_back(p1); a.push_back(p2); a.push_back(t);
      w("lin", a, [&] { BndLib::Add(gp_Lin(p, d), p1, p2, t, B.b); return res3(B.b); });
    }
    {
      V a; Box2 B = start2(a);
      gp_Pnt2d p(gpo::coord(r), gpo::coord(r)); gp_Dir2d d = bdir2(r); double p1 = par(r, -100, 100), p2 = par(r, -100, 100), t = tol(r);
      put2(a, p.XY()); put2(a, d.XY()); a.push_back(p1); a.push_back(p2); a.push_back(t);
      w("lin2d", a, [&] { BndLib::Add(gp_Lin2d(p, d), p1, p2, t, B.b); return res2(B.b); });
    }
    {  // circle / ellipse
      V a; Box3 B = start3(a);
      gp_Ax2 A = ax2(r, a); double R = radius(r), R2 = r.next() % 4 == 0 ? R : R * r.uniform(0, 1); double u1, u2; urange(r, u1, u2); double t = tol(r);
      bool full = r.next() % 6 == 0;
      a.push_back(R); a.push_back(R2); a.push_back(u1); a.push_back(u2); a.push_back(t); a.push_back(full);
      Box3 B2 = B;
      w("circ", a, [&] { if (full) BndLib::Add(gp_Circ(A, R), t, B.b); else BndLib::Add(gp_Circ(A, R), u1, u2, t, B.b); return res3(B.b); });
      w("elips", a, [&] { if (full) BndLib::Add(gp_Elips(A, R, R2), t, B2.b); else BndLib::Add(gp_Elips(A, R, R2), u1, u2, t, B2.b); return res3(B2.b); });
    }
    {
      V a; Box2 B = start2(a);
      gp_Ax22d A = ax22(r, a); double R = radius(r), R2 = r.next() % 4 == 0 ? R : R * r.uniform(0, 1); double u1, u2; urange(r, u1, u2); double t = tol(r);
      bool full = r.next() % 6 == 0;
      a.push_back(R); a.push_back(R2); a.push_back(u1); a.push_back(u2); a.push_back(t); a.push_back(full);
      Box2 B2 = B;
      w("circ2d", a, [&] { if (full) BndLib::Add(gp_Circ2d(A, R), t, B.b); else BndLib::Add(gp_Circ2d(A, R), u1, u2, t, B.b); return res2(B.b); });
      w("elips2d", a, [&] { if (full) BndLib::Add(gp_Elips2d(A, R, R2), t, B2.b); else BndLib::Add(gp_Elips2d(A, R, R2), u1, u2, t, B2.b); return res2(B2.b); });
    }
    {  // parabola / hyperbola
      V a; Box3 B = start3(a);
      gp_Ax2 A = ax2(r, a); double f = radius(r), R2 = radius(r); double p1 = par(r, -4, 4), p2 = par(r, -4, 4), t = tol(r);
      a.push_back(f); a.push_back(R2); a.push_back(p1); a.push_back(p2); a.push_back(t);
      Box3 B2 = B;
      w("parab", a, [&] { BndLib::Add(gp_Parab(A, f), p1, p2, t, B.b); return res3(B.b); });
      w("hypr", a, [&] { BndLib::Add(gp_Hypr(A, f, R2), p1, p2, t, B2.b); return res3(B2.b); });
    }
    {
      V a; Box2 B = start2(a);
      gp_Ax22d A = ax22(r, a); double f = radius(r), R2 = radius(r); double p1 = par(r, -4, 4), p2 = par(r, -4, 4), t = tol(r);
      a.push_back(f); a.push_back(R2); a.push_back(p1); a.push_back(p2); a.push_back(t);
      Box2 B2 = B;
      w("parab2d", a, [&] { BndLib::Add(gp_Parab2d(A, f), p1, p2, t, B.b); return res2(B.b); });
      w("hypr2d", a, [&] { BndLib::Add(gp_Hypr2d(A, f, R2), p1, p2, t, B2.b); return res2(B2.b); });
    }
    {  // cylinder / cone
      V a; Box3 B = start3(a);
      gp_Ax3 A = ax3(r, a); double R = radius(r); double u1, u2; urange(r, u1, u2);
      double v1 = par(r, -50, 50), v2 = par(r, -50, 50), t = tol(r);
      double ang = (r.next() % 2 ? 1 : -1) * r.uniform(0.05, 1.5);
      bool vonly = r.next() % 5 == 0;
      if (r.next() % 4 == 0) { v1 = -R / std::sin(ang); }  // the apex
      a.push_back(R); a.push_back(ang); a.push_back(u1); a.push_back(u2); a.push_back(v1); a.push_back(v2); a.push_back(t); a.push_back(vonly);
      Box3 B2 = B;
      w("cylinder", a, [&] { if (vonly) BndLib::Add(gp_Cylinder(A, R), v1, v2, t, B.b); else BndLib::Add(gp_Cylinder(A, R), u1, u2, v1, v2, t, B.b); return res3(B.b); });
      w("cone", a, [&] { if (vonly) BndLib::Add(gp_Cone(A, ang, R), v1, v2, t, B2.b); else BndLib::Add(gp_Cone(A, ang, R), u1, u2, v1, v2, t, B2.b); return res3(B2.b); });
    }
    {  // sphere / torus
      V a; Box3 B = start3(a);
      gp_Ax3 A = ax3(r, a); double R = radius(r), Ri = r.next() % 5 == 0 ? R * r.uniform(1, 2) : (r.next() % 8 == 0 ? R : R * r.uniform(0.01, 1));
      double u1, u2; urange(r, u1, u2);
      if (u2 < u1) std::swap(u1, u2);
      double v1, v2;
      switch (r.next() % 6) {
        case 0: v1 = -M_PI / 2; v2 = M_PI / 2; break;
        case 1: v1 = r.uniform(-M_PI / 2, 0); v2 = M_PI / 2; break;
        case 2: v1 = -M_PI / 2; v2 = r.uniform(-M_PI / 2, M_PI / 2); break;
        case 3: v1 = r.uniform(-7, 7); v2 = v1 + r.uniform(0, 7); break;
        case 4: v1 = r.uniform(-7, 7); v2 = v1 - r.uniform(0, 2); break;
        default: v1 = r.uniform(-M_PI / 2, M_PI / 2); v2 = r.uniform(v1, M_PI / 2); break;
      }
      double t = tol(r);
      bool full = r.next() % 6 == 0;
      a.push_back(R); a.push_back(Ri); a.push_back(u1); a.push_back(u2); a.push_back(v1); a.push_back(v2); a.push_back(t); a.push_back(full);
      Box3 B2 = B;
      w("sphere", a, [&] { if (full) BndLib::Add(gp_Sphere(A, R), t, B.b); else BndLib::Add(gp_Sphere(A, R), u1, u2, v1, v2, t, B.b); return res3(B.b); });
      w("torus", a, [&] { if (full) BndLib::Add(gp_Torus(A, R, Ri), t, B2.b); else BndLib::Add(gp_Torus(A, R, Ri), u1, u2, v1, v2, t, B2.b); return res3(B2.b); });
    }
  }
}
