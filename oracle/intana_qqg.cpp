// Goldens for IntAna_QuadQuadGeo: every pair of natural quadrics, weighted toward the exact special positions
// (coaxial, tangent, parallel within the angular tolerance, apex on the other surface, ...). Each case records the
// raw state and every accessor (layout in intana_common.hxx).
#include "intana_common.hxx"

using namespace ia;

static gp_Pln plnThrough(Rng &r, const gp_Pnt &p, const gp_Dir &n) { return gp_Pln(frame(r, p, n)); }

int main() {
  gpo::Writer w("intana_qqg");
  Rng r(0x1a7a9a01);
  const int N = 400;

  // ---- Pln / Pln --------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a1 = frame(r);
    gp_Pln p1(a1);
    gp_Dir n2;
    switch (r.next() % 4) {
      case 0: n2 = dir(r); break;
      case 1: n2 = tilt(r, a1.Direction(), smallAng(r)); break;
      case 2: n2 = tilt(r, a1.Direction(), M_PI - smallAng(r)); break;
      default: n2 = r.next() % 2 ? a1.Direction() : a1.Direction().Reversed();
    }
    double off = pick(r, {0.0, 1e-9, 1e-7, 1e-6, 1.0, r.uniform(-50, 50)});
    gp_Pnt q = r.next() % 2 ? gp_Pnt(a1.Location().XYZ() + off * a1.Direction().XYZ()) : pnt(r);
    gp_Pln p2 = plnThrough(r, q, n2);
    double ta = tolang(r), t = tol(r);
    V a; putS(a, p1); putS(a, p2); put(a, ta, t);
    w("pln_pln", a, [&] { V o; QQG g; g.Perform(p1, p2, ta, t); g.dump(o); return o; });
  }

  // ---- Pln / Cylinder ---------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 ac = frame(r);
    double R = rad(r);
    gp_Cylinder cyl(ac, R);
    gp_Dir n;
    switch (r.next() % 5) {
      case 0: n = dir(r); break;
      case 1: n = tilt(r, ac.Direction(), smallAng(r)); break;                 // ~ perpendicular to the axis
      case 2: n = tilt(r, ac.XDirection(), smallAng(r)); break;                // ~ parallel to the axis
      case 3: n = tilt(r, ac.XDirection(), pick(r, {1e-5, 2e-5, 1e-4, 1e-3})); break;
      default: n = ac.XDirection();
    }
    double d = pick(r, {0.0, R, -R, R * (1 + 1e-12), R + 1e-8, R - 1e-8, R * 0.5, R * 2, r.uniform(-2 * R, 2 * R)});
    gp_Pnt q(ac.Location().XYZ() + r.uniform(-5, 5) * ac.Direction().XYZ() + d * n.XYZ());
    gp_Pln p = plnThrough(r, q, n);
    double ta = tolang(r), t = tol(r);
    double H = pick(r, {0.0, 0.0, 1.0, 100.0, 1e-3});
    V a; putS(a, p); putS(a, cyl); put(a, ta, t, H);
    w("pln_cyl", a, [&] { V o; QQG g; g.Perform(p, cyl, ta, t, H); g.dump(o); return o; });
  }

  // ---- Pln / Sphere -----------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 as = frame(r);
    double R = rad(r);
    gp_Sphere s(as, R);
    gp_Dir n = dir(r);
    double d = pick(r, {0.0, R, -R, R * (1 + 1e-15), R * (1 - 1e-15), R + 1e-7, r.uniform(-1.5 * R, 1.5 * R)});
    gp_Pln p = plnThrough(r, gp_Pnt(as.Location().XYZ() + d * n.XYZ()), n);
    V a; putS(a, p); putS(a, s);
    w("pln_sph", a, [&] { V o; QQG g; g.Perform(p, s); g.dump(o); return o; });
  }

  // ---- Pln / Cone -------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 ac = frame(r);
    double ang = coneAng(r), R = r.next() % 4 == 0 ? 0.0 : rad(r);
    gp_Cone co(ac, ang, R);
    gp_Pnt apex = co.Apex();
    double sa = std::abs(ang);
    gp_Dir n;
    switch (r.next() % 7) {
      case 0: n = dir(r); break;
      case 1: n = tilt(r, ac.Direction(), smallAng(r)); break;                           // circle
      case 2: n = tilt(r, ac.Direction(), M_PI / 2 - sa + pick(r, {0.0, 1e-13, -1e-13, 1e-9})); break;  // parabola
      case 3: n = tilt(r, ac.Direction(), M_PI / 2 - smallAng(r)); break;                // hyperbola
      case 4: n = tilt(r, ac.Direction(), r.uniform(0, M_PI / 2 - sa)); break;           // ellipse
      case 5: n = tilt(r, ac.Direction(), r.uniform(M_PI / 2 - sa, M_PI / 2)); break;    // hyperbola
      default: n = ac.XDirection();
    }
    double d = pick(r, {0.0, 1e-8, 1e-6, r.uniform(-20, 20), r.uniform(-20, 20)});
    gp_Pnt q = r.next() % 3 ? gp_Pnt(apex.XYZ() + d * ac.Direction().XYZ()) : pnt(r);
    gp_Pln p = plnThrough(r, q, n);
    double ta = tolang(r), t = tol(r);
    V a; putS(a, p); putS(a, co); put(a, ta, t);
    w("pln_cone", a, [&] { V o; QQG g; g.Perform(p, co, ta, t); g.dump(o); return o; });
  }

  // ---- Cylinder / Cylinder ----------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a1 = frame(r);
    double R1 = rad(r);
    double R2 = pick(r, {R1, R1, R1 * (1 + 1e-14), R1 * 0.5, R1 * 2, rad(r)});
    gp_Cylinder c1(a1, R1);
    gp_Ax3 a2;
    double t = tol(r);
    switch (r.next() % 6) {
      case 0: {  // parallel axes at special distances
        double d = pick(r, {0.0, 1e-9, R1 + R2, R1 + R2 + t * 0.5, R1 + R2 - 1e-12, std::abs(R1 - R2), std::abs(R1 - R2) + 1e-9,
                            std::abs(R1 - R2) - t * 0.5, r.uniform(0, 2 * (R1 + R2))});
        gp_Pnt q = offsetNormal(r, gp_Pnt(a1.Location().XYZ() + r.uniform(-5, 5) * a1.Direction().XYZ()), a1.Direction(), d);
        a2 = frame(r, q, r.next() % 2 ? a1.Direction() : a1.Direction().Reversed());
        break;
      }
      case 1: {  // nearly parallel
        gp_Pnt q = offsetNormal(r, a1.Location(), a1.Direction(), r.uniform(0, R1 + R2));
        a2 = frame(r, q, tilt(r, a1.Direction(), smallAng(r)));
        break;
      }
      case 2: {  // intersecting axes (ellipses when radii equal)
        gp_Pnt q(a1.Location().XYZ() + r.uniform(-5, 5) * a1.Direction().XYZ());
        a2 = frame(r, q, tilt(r, a1.Direction(), pick(r, {M_PI / 2, M_PI / 3, M_PI / 4, 0.1, r.uniform(0.01, 3.1)})));
        break;
      }
      case 3: {  // skew axes at distance R1 + R2 (one point)
        gp_Dir d2 = tilt(r, a1.Direction(), r.uniform(0.1, 3.0));
        gp_Dir nn = a1.Direction().Crossed(d2);
        double d = pick(r, {R1 + R2, R1 + R2 + 1e-9, R1 + R2 + t * 0.5});
        a2 = frame(r, gp_Pnt(a1.Location().XYZ() + d * nn.XYZ()), d2);
        break;
      }
      default: a2 = frame(r);
    }
    gp_Cylinder c2(a2, R2);
    V a; putS(a, c1); putS(a, c2); put(a, t);
    w("cyl_cyl", a, [&] { V o; QQG g; g.Perform(c1, c2, t); g.dump(o); return o; });
  }

  // ---- Cylinder / Cone, Cylinder / Sphere -------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a1 = frame(r);
    double R = rad(r);
    gp_Cylinder c(a1, R);
    gp_Ax3 a2;
    switch (r.next() % 4) {
      case 0: a2 = frame(r, gp_Pnt(a1.Location().XYZ() + r.uniform(-5, 5) * a1.Direction().XYZ()), r.next() % 2 ? a1.Direction() : a1.Direction().Reversed()); break;
      case 1: a2 = frame(r, a1.Location(), a1.Direction()); break;
      case 2: a2 = frame(r, offsetNormal(r, a1.Location(), a1.Direction(), pick(r, {1e-15, 1e-13, 1e-10})), a1.Direction()); break;
      default: a2 = frame(r);
    }
    double t = tol(r);
    gp_Cone co(a2, coneAng(r), rad(r));
    V a; putS(a, c); putS(a, co); put(a, t);
    w("cyl_cone", a, [&] { V o; QQG g; g.Perform(c, co, t); g.dump(o); return o; });
    double Rs = pick(r, {R, R * (1 + 1e-15), R * 0.5, R * 2, rad(r)});
    gp_Sphere s(a2, Rs);
    V b; putS(b, c); putS(b, s); put(b, t);
    w("cyl_sph", b, [&] { V o; QQG g; g.Perform(c, s, t); g.dump(o); return o; });
  }

  // ---- Sphere / Sphere --------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a1 = frame(r);
    double R1 = rad(r), R2 = pick(r, {R1, R1 * 0.5, R1 * 2, rad(r)});
    double t = tol(r);
    double d = pick(r, {0.0, t * 0.5, R1 + R2, R1 + R2 + t * 0.5, R1 + R2 + 2 * t, std::abs(R1 - R2), std::abs(R1 - R2) - t * 0.5,
                        std::abs(R1 - R2) + 1e-9, r.uniform(0, 2 * (R1 + R2))});
    gp_Sphere s1(a1, R1), s2(frame(r, gp_Pnt(a1.Location().XYZ() + d * dir(r).XYZ()), dir(r)), R2);
    V a; putS(a, s1); putS(a, s2); put(a, t);
    w("sph_sph", a, [&] { V o; QQG g; g.Perform(s1, s2, t); g.dump(o); return o; });
  }

  // ---- Sphere / Cone ----------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 ac = frame(r);
    gp_Cone co(ac, coneAng(r), r.next() % 3 == 0 ? 0.0 : rad(r));
    gp_Pnt c;
    switch (r.next() % 4) {
      case 0: c = co.Apex(); break;
      case 1: c = gp_Pnt(co.Apex().XYZ() + r.uniform(-10, 10) * ac.Direction().XYZ()); break;
      case 2: c = ac.Location(); break;
      default: c = pnt(r);
    }
    double R = pick(r, {rad(r), 1e-8, 1e-6, c.Distance(co.Apex()), c.Distance(co.Apex()) * (1 + 1e-9)});
    gp_Sphere s(frame(r, c, dir(r)), R > 0 ? R : 1.0);
    double t = tol(r);
    V a; putS(a, s); putS(a, co); put(a, t);
    w("sph_cone", a, [&] { V o; QQG g; g.Perform(s, co, t); g.dump(o); return o; });
  }

  // ---- Cone / Cone ------------------------------------------------------------------------------------------
  for (int i = 0; i < 3 * N; ++i) {
    gp_Ax3 a1 = frame(r);
    double ang1 = coneAng(r), R1 = r.next() % 3 == 0 ? 0.0 : rad(r);
    gp_Cone c1(a1, ang1, R1);
    gp_Pnt ap1 = c1.Apex();
    double ang2 = pick(r, {ang1, ang1, -ang1, ang1 * (1 + 1e-12), coneAng(r)});
    gp_Ax3 a2;
    double t = tol(r);
    switch (r.next() % 6) {
      case 0: a2 = frame(r, gp_Pnt(ap1.XYZ() + pick(r, {0.0, 1e-11, 1.0, r.uniform(-10, 10)}) * a1.Direction().XYZ()), r.next() % 2 ? a1.Direction() : a1.Direction().Reversed()); break;
      case 1: a2 = frame(r, offsetNormal(r, ap1, a1.Direction(), pick(r, {1.0, 5.0, r.uniform(0.01, 20)})), r.next() % 3 ? a1.Direction() : a1.Direction().Reversed()); break;
      case 2: a2 = frame(r, gp_Pnt(ap1.XYZ() + pick(r, {0.0, t * 0.1}) * dir(r).XYZ()), tilt(r, a1.Direction(), r.uniform(0.01, 3.1))); break;
      case 3: {  // common generatrix: rotate cone 1 about a line through its apex normal to a generatrix plane
        gp_Dir axis = a1.XDirection();
        double rot = pick(r, {2 * std::abs(ang1), std::abs(ang1), 0.3, r.uniform(0.05, 1.0)});
        gp_Dir gdir = a1.Direction().Rotated(gp_Ax1(gp_Pnt(0, 0, 0), axis), std::abs(ang1));
        gp_Pnt ap2(ap1.XYZ() + r.uniform(-10, 10) * gdir.XYZ());
        gp_Dir d2 = a1.Direction().Rotated(gp_Ax1(gp_Pnt(0, 0, 0), axis), rot);
        // apex 2 on the generatrix, axis making ang2 with it
        a2 = frame(r, ap2, d2);
        ang2 = std::abs(rot - std::abs(ang1));
        if (ang2 < 1e-3 || ang2 > M_PI / 2 - 1e-3) ang2 = 0.4;
        break;
      }
      case 4: a2 = frame(r, gp_Pnt(ap1.XYZ() + r.uniform(-5, 5) * a1.Direction().XYZ()), tilt(r, a1.Direction(), r.uniform(0.01, 3.1))); break;
      default: a2 = frame(r);
    }
    double R2 = r.next() % 3 == 0 ? 0.0 : rad(r);
    gp_Cone c2(a2, ang2, R2);
    V a; putS(a, c1); putS(a, c2); put(a, t);
    w("cone_cone", a, [&] { V o; QQG g; g.Perform(c1, c2, t); g.dump(o); return o; });
  }

  // ---- Torus pairs ------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 at = frame(r);
    double Rm = rad(r), rm = pick(r, {Rm * 0.25, Rm * 0.5, Rm * 0.999, Rm, Rm * 1.5, r.uniform(0.01, 0.9) * Rm});
    gp_Torus tor(at, Rm, rm);
    double t = tol(r);
    gp_Dir ax = at.Direction();
    gp_Pnt c = at.Location();
    auto onAxis = [&](double h) { return gp_Pnt(c.XYZ() + h * ax.XYZ()); };
    // plane
    {
      gp_Pln p;
      switch (r.next() % 4) {
        case 0: p = plnThrough(r, onAxis(pick(r, {0.0, rm, -rm, rm * (1 - 1e-14), rm * 0.5, r.uniform(-2 * rm, 2 * rm)})), r.next() % 2 ? ax : ax.Reversed()); break;
        case 1: p = plnThrough(r, onAxis(pick(r, {0.0, 1e-15, 1.0})), tilt(r, frame(r, c, ax).XDirection(), pick(r, {0.0, 1e-13}))); break;
        case 2: p = plnThrough(r, onAxis(r.uniform(-rm, rm)), tilt(r, ax, smallAng(r))); break;
        default: p = gp_Pln(frame(r));
      }
      V a; putS(a, p); putS(a, tor); put(a, t);
      w("pln_tor", a, [&] { V o; QQG g; g.Perform(p, tor, t); g.dump(o); return o; });
    }
    // cylinder
    {
      double Rc = pick(r, {Rm, Rm + rm, std::abs(Rm - rm) + 1e-3, Rm + rm + t * 0.5, Rm + 0.5 * rm, rad(r)});
      gp_Ax3 ac = r.next() % 4 ? frame(r, onAxis(r.uniform(-5, 5)), r.next() % 2 ? ax : ax.Reversed()) : frame(r);
      gp_Cylinder cyl(ac, Rc);
      V a; putS(a, cyl); putS(a, tor); put(a, t);
      w("cyl_tor", a, [&] { V o; QQG g; g.Perform(cyl, tor, t); g.dump(o); return o; });
    }
    // cone (apex on the torus axis)
    {
      double ang = coneAng(r);
      gp_Pnt apex = onAxis(pick(r, {0.0, r.uniform(-3 * Rm, 3 * Rm)}));
      gp_Dir cd = r.next() % 2 ? ax : ax.Reversed();
      double Rc = r.next() % 3 ? rad(r) : 0.0;
      // gp_Cone location = apex + Rc/tan(ang) * dir
      gp_Ax3 ac = r.next() % 5 ? frame(r, gp_Pnt(apex.XYZ() + (Rc / std::tan(ang)) * cd.XYZ()), cd) : frame(r);
      gp_Cone co(ac, ang, Rc);
      V a; putS(a, co); putS(a, tor); put(a, t);
      w("cone_tor", a, [&] { V o; QQG g; g.Perform(co, tor, t); g.dump(o); return o; });
    }
    // sphere (centre on the axis)
    {
      gp_Pnt sc = r.next() % 4 ? onAxis(pick(r, {0.0, r.uniform(-2 * Rm, 2 * Rm)})) : pnt(r);
      double Rs = pick(r, {Rm, std::sqrt(Rm * Rm + rm * rm), Rm + rm, std::abs(Rm - rm) + 1e-3, rad(r)});
      gp_Sphere s(frame(r, sc, dir(r)), Rs);
      V a; putS(a, s); putS(a, tor); put(a, t);
      w("sph_tor", a, [&] { V o; QQG g; g.Perform(s, tor, t); g.dump(o); return o; });
    }
    // torus (coaxial)
    {
      double Rm2 = pick(r, {Rm, Rm + rm, Rm * 1.2, rad(r)}), rm2 = pick(r, {rm, rm * 0.5, Rm2 * 0.3, Rm2 * 1.2});
      gp_Ax3 a2 = r.next() % 5 ? frame(r, onAxis(pick(r, {0.0, t * 0.1, r.uniform(-rm, rm)})), r.next() % 2 ? ax : ax.Reversed()) : frame(r);
      gp_Torus t2(a2, Rm2, rm2);
      V a; putS(a, tor); putS(a, t2); put(a, t);
      w("tor_tor", a, [&] { V o; QQG g; g.Perform(tor, t2, t); g.dump(o); return o; });
    }
  }
  return 0;
}
