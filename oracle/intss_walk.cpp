// Golden for occt-intss IntWalk_PWalking and IntWalk_TheInt2S (crates/occt-intss/tests/intss_walk.rs).
// Surface pairs weighted to the hard cases: tangent and nearly tangent pairs, curves crossing the seams of periodic
// surfaces, closed loops, lines through poles and apexes, cylinder/cylinder near the singular equal-radii case,
// B-spline and Bezier pairs with several branches, trimmed boxes (walks that stop on boundaries). Start points from
// a sign change of the signed distance (bisection), or analytic for tangent pairs, sometimes perturbed.
//
// ops:
//  "walk": IntWalk_PWalking (ctor 0: (S1,S2,TolTang,Eps,Defl,Incr) + Perform / Perform(bounds); ctor 1: the
//          constructor with a start point) then PutToBoundary and SeekAdditionalPoints as PrmPrm calls them.
//          Records the flags, every line point (x,y,z,u1,v1,u2,v2), MaxStep, the surface evaluation counts.
//  "first": PerformFirstPoint.
//  "i2s":  IntWalk_TheInt2S::Perform(Param, Rsnld) (k = -1) or Perform(Param, Rsnld, ChoixIso = k).
//  "dmg" / "dme" / "hssp": DistanceMinimizeByGradient / DistanceMinimizeByExtrema / HandleSingleSingularPoint.
#include "intss_walk_common.hxx"
#include <IntWalk_PWalking.hxx>
#include <IntWalk_TheInt2S.hxx>
#include <math_FunctionSetRoot.hxx>

using namespace iw;
using oracle::Rng;

struct PWX : public IntWalk_PWalking {
  using IntWalk_PWalking::IntWalk_PWalking;
  using IntWalk_PWalking::DistanceMinimizeByExtrema;
  using IntWalk_PWalking::DistanceMinimizeByGradient;
  using IntWalk_PWalking::HandleSingleSingularPoint;
};

static Surf randomSurf(Rng &r, int kind, bool trimmed) {
  AxIn a = randomAx(r);
  double bnd[4];
  switch (kind) {
    case 0: {
      double u0 = r.uniform(-12, -1), v0 = r.uniform(-12, -1);
      bnd[0] = u0; bnd[1] = u0 + r.uniform(4, 24); bnd[2] = v0; bnd[3] = v0 + r.uniform(4, 24);
      return plane(a, bnd);
    }
    case 1: {
      double R = r.uniform(0.8, 5);
      bnd[0] = 0; bnd[1] = 2 * M_PI;
      if (trimmed) { bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(1, 2 * M_PI - bnd[0]); }
      bnd[2] = r.uniform(-10, -2); bnd[3] = r.uniform(2, 10);
      return cylinder(a, R, bnd);
    }
    case 2: {
      double ang = r.uniform(0.2, 1.2), R = r.next() % 3 == 0 ? 0.0 : r.uniform(0.5, 4);
      bnd[0] = 0; bnd[1] = 2 * M_PI;
      if (trimmed) { bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(1, 2 * M_PI - bnd[0]); }
      double vapex = -R / sin(ang);
      bnd[2] = r.next() % 2 ? vapex : vapex + r.uniform(0.1, 3);
      bnd[3] = bnd[2] + r.uniform(3, 12);
      return cone(a, ang, R, bnd);
    }
    case 3: {
      double R = r.uniform(1, 6);
      if (!trimmed) return sphere(a, R, nullptr);
      bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(1, 2 * M_PI - bnd[0]);
      bnd[2] = r.next() % 2 ? -M_PI / 2 : r.uniform(-1.5, 0); bnd[3] = r.next() % 2 ? M_PI / 2 : r.uniform(0.1, 1.5);
      return sphere(a, R, bnd);
    }
    case 4: {
      double R1 = r.uniform(2, 6), R2 = R1 * r.uniform(0.15, 0.8);
      if (!trimmed) return torus(a, R1, R2, nullptr);
      bnd[0] = r.uniform(0, 3); bnd[1] = bnd[0] + r.uniform(1, 2 * M_PI - bnd[0]);
      bnd[2] = r.uniform(0, 3); bnd[3] = bnd[2] + r.uniform(1, 2 * M_PI - bnd[2]);
      return torus(a, R1, R2, bnd);
    }
    case 5: {
      int ud = 1 + (int)(r.next() % 3), vd = 1 + (int)(r.next() % 3);
      bool uper = r.next() % 5 == 0;
      int nu = ud + 1 + (int)(r.next() % 4), nv = vd + 1 + (int)(r.next() % 4);
      if (uper) nu = std::max(nu, ud + 3);
      double h = r.uniform(0.3, 3), sx = r.uniform(1, 3), sy = r.uniform(1, 3);
      bool rat = r.next() % 3 == 0;
      Surf s = bsplineGrid(r, a, nu, nv, ud, vd, uper, sx, sy, r.uniform(2, 5), rat, [&](int, int) { return r.uniform(-h, h); }, nullptr);
      if (!trimmed) return s;
      double u0, u1, v0, v1; s.geom->Bounds(u0, u1, v0, v1);
      bnd[0] = u0 + (u1 - u0) * r.uniform(0, 0.3); bnd[1] = u1 - (u1 - u0) * r.uniform(0, 0.3);
      bnd[2] = v0 + (v1 - v0) * r.uniform(0, 0.3); bnd[3] = v1 - (v1 - v0) * r.uniform(0, 0.3);
      std::string body = s.json.substr(1, s.json.size() - 2);
      finish(s, body, bnd);
      return s;
    }
    default: {
      int nu = 2 + (int)(r.next() % 4), nv = 2 + (int)(r.next() % 4);
      double h = r.uniform(0.3, 3), sx = r.uniform(1, 3), sy = r.uniform(1, 3);
      bool rat = r.next() % 3 == 0;
      Surf s = bezierGrid(r, a, nu, nv, sx, sy, rat, [&](int, int) { return r.uniform(-h, h); }, nullptr);
      if (!trimmed) return s;
      bnd[0] = r.uniform(0, 0.3); bnd[1] = r.uniform(0.7, 1); bnd[2] = r.uniform(0, 0.3); bnd[3] = r.uniform(0.7, 1);
      std::string body = s.json.substr(1, s.json.size() - 2);
      finish(s, body, bnd);
      return s;
    }
  }
}

/// Start parameters of a 3D point on both surfaces (by projection).
static bool startAt(const Surf &s1, const Surf &s2, const gp_Pnt &P, double st[4]) {
  GeomAPI_ProjectPointOnSurf p1(P, s1.geom, s1.b[0], s1.b[1], s1.b[2], s1.b[3]);
  GeomAPI_ProjectPointOnSurf p2(P, s2.geom, s2.b[0], s2.b[1], s2.b[2], s2.b[3]);
  if (!p1.IsDone() || !p2.IsDone() || p1.NbPoints() == 0 || p2.NbPoints() == 0) return false;
  p1.LowerDistanceParameters(st[0], st[1]);
  p2.LowerDistanceParameters(st[2], st[3]);
  return true;
}

struct Pair {
  Surf s1, s2;
  double st[4];
  bool ok = false;
};

/// A surface pair of family `fam` with a start point.
static Pair makePair(Rng &r, int fam) {
  Pair P;
  double bc[4], bp[4] = {-20, 20, -20, 20};
  auto rnd = [&](bool trimmed) {
    int k1 = (int)(r.next() % 7), k2 = (int)(r.next() % 7);
    P.s1 = randomSurf(r, k1, trimmed && r.next() % 2);
    P.s2 = randomSurf(r, k2, trimmed);
  };
  switch (fam) {
    case 0: rnd(false); break;
    case 1: {  // plane x cylinder, oblique: an ellipse crossing the cylinder's seam
      double R = r.uniform(1, 4), t = r.uniform(0.1, 1.2);
      bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -15; bc[3] = 15;
      P.s1 = cylinder(randomAx(r), R, bc);
      gp_Ax3 c = occ::down_cast<Geom_CylindricalSurface>(P.s1.geom)->Position();
      gp_Dir n = gp_Dir(c.Direction().XYZ() * cos(t) + c.XDirection().XYZ() * sin(t));
      gp_Pnt o = c.Location().Translated(gp_Vec(c.Direction()) * r.uniform(-2, 2));
      gp_Dir x = gp_Dir(n.XYZ().Crossed(c.YDirection().XYZ()));
      P.s2 = plane(ax(o.X(), o.Y(), o.Z(), n.X(), n.Y(), n.Z(), x.X(), x.Y(), x.Z()), bp);
      if (r.next() % 2) std::swap(P.s1, P.s2);
      break;
    }
    case 2: {  // perpendicular cylinders, radii equal (singular points) or nearly
      static const double dl[] = {0.0, 1e-9, 1e-6, 1e-4, 1e-2, 0.2, -0.2, -1e-5};
      double R = r.uniform(1, 4), d = dl[r.next() % 8];
      bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -12; bc[3] = 12;
      double off = r.next() % 3 == 0 ? r.uniform(-0.5, 0.5) : 0.0;
      P.s1 = cylinder(ax(0, 0, -6, 0, 0, 1, 1, 0, 0), R, bc);
      P.s2 = cylinder(ax(-6, off, 0, 1, 0, 0, 0, 1, 0), R * (1 + d), bc);
      break;
    }
    case 3: {  // Viviani: sphere and a cylinder of half its radius through its poles
      double R = r.uniform(1, 5);
      bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -R - 1; bc[3] = R + 1;
      P.s1 = sphere(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), R, nullptr);
      double e = r.next() % 2 ? 0.0 : r.uniform(-0.05, 0.05);
      P.s2 = cylinder(ax(R / 2 + e, 0, -R - 1, 0, 0, 1, 1, 0, 0), R / 2, bc);
      if (r.next() % 2) std::swap(P.s1, P.s2);
      break;
    }
    case 4: {  // cone x plane: through the apex (two lines) or oblique (conics)
      double ang = r.uniform(0.3, 1.0);
      bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -10; bc[3] = 10;
      P.s1 = cone(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), ang, 0.0, bc);
      double t = r.uniform(0, 1.4);
      double h = r.next() % 2 ? 0.0 : r.uniform(-3, 3);
      gp_Dir n(sin(t), 0.3 * cos(t), cos(t));
      gp_Dir x = gp_Dir(n.XYZ().Crossed(gp_XYZ(0, 1, 0.1)));
      P.s2 = plane(ax(0, 0, h, n.X(), n.Y(), n.Z(), x.X(), x.Y(), x.Z()), bp);
      if (r.next() % 2) std::swap(P.s1, P.s2);
      break;
    }
    case 5: {  // torus x plane / cylinder: several branches
      double R1 = r.uniform(2, 5), R2 = R1 * r.uniform(0.2, 0.6);
      P.s1 = torus(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), R1, R2, nullptr);
      if (r.next() % 2) {
        double t = r.uniform(1.2, M_PI / 2);
        gp_Dir n(sin(t), 0, cos(t));
        P.s2 = plane(ax(r.uniform(-0.5, 0.5), 0, 0, n.X(), n.Y(), n.Z(), 0, 1, 0), bp);
      } else {
        bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -12; bc[3] = 12;
        P.s2 = cylinder(ax(R1 * r.uniform(0.3, 1.2), 0, -6, 0, 0, 1, 1, 0, 0), R2 * r.uniform(0.5, 3), bc);
      }
      if (r.next() % 2) std::swap(P.s1, P.s2);
      break;
    }
    case 6: {  // B-spline bumps x tilted B-spline / plane
      double h = r.uniform(0.5, 2.5);
      AxIn a = ax(0, 0, 0, 0, 0, 1, 1, 0, 0);
      int n = 5 + (int)(r.next() % 4), dg = 2 + (int)(r.next() % 2);
      P.s1 = bsplineGrid(r, a, n, n, dg, dg, false, 1.5, 1.5, 0, r.next() % 3 == 0, [&](int i, int j) { return ((i + j) % 2 ? h : -h) * r.uniform(0.7, 1.0); }, nullptr);
      AxIn b = ax(0, 0, r.uniform(-0.3, 0.3), r.uniform(-0.2, 0.2), r.uniform(-0.2, 0.2), 1, 1, 0, 0);
      if (r.next() % 2)
        P.s2 = bsplineGrid(r, b, 4, 4, 2, 2, false, 3.0, 3.0, 0, false, [&](int, int) { return r.uniform(-0.3, 0.3); }, nullptr);
      else
        P.s2 = plane(b, bp);
      if (r.next() % 2) std::swap(P.s1, P.s2);
      break;
    }
    case 7: {  // Bezier x Bezier
      double h = r.uniform(0.5, 3);
      AxIn a = randomAx(r, 0.5);
      P.s1 = bezierGrid(r, a, 3 + (int)(r.next() % 3), 3 + (int)(r.next() % 3), 2, 2, r.next() % 3 == 0, [&](int, int) { return r.uniform(-h, h); }, nullptr);
      AxIn b = a;
      for (int k = 0; k < 3; ++k) b.n[k] += r.uniform(-0.3, 0.3);
      P.s2 = bezierGrid(r, b, 3 + (int)(r.next() % 3), 3 + (int)(r.next() % 3), 2, 2, r.next() % 3 == 0, [&](int, int) { return r.uniform(-h, h); }, nullptr);
      break;
    }
    case 8: {  // tangent and nearly tangent: sphere / cylinder against a plane
      double R = r.uniform(1, 4);
      static const double gap[] = {0.0, 1e-9, 1e-7, 1e-5, 1e-3, 0.05, -1e-6};
      double g = gap[r.next() % 7];
      gp_Dir d(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(0.2, 1));
      bool cyl = r.next() % 2;
      if (cyl) {
        bc[0] = 0; bc[1] = 2 * M_PI; bc[2] = -8; bc[3] = 8;
        P.s1 = cylinder(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), R, bc);
        d = gp_Dir(d.X(), d.Y(), 0);
      } else {
        P.s1 = sphere(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), R, nullptr);
      }
      gp_Pnt o(d.XYZ() * (R - g));
      gp_Dir x = d.IsParallel(gp::DZ(), 1e-3) ? gp::DX() : gp_Dir(d.XYZ().Crossed(gp_XYZ(0, 0, 1)));
      P.s2 = plane(ax(o.X(), o.Y(), o.Z(), d.X(), d.Y(), d.Z(), x.X(), x.Y(), x.Z()), bp);
      if (r.next() % 2) std::swap(P.s1, P.s2);
      if (g <= 0 || r.next() % 2) {
        P.ok = startAt(P.s1, P.s2, gp_Pnt(d.XYZ() * R), P.st);
        if (P.ok && r.next() % 2)
          for (int k = 0; k < 4; ++k) P.st[k] += r.uniform(-1e-3, 1e-3);
        return P;
      }
      break;
    }
    case 9: {  // sphere x sphere
      double R1 = r.uniform(1, 4), R2 = r.uniform(1, 4), dd = r.uniform(std::abs(R1 - R2) + 0.05, R1 + R2 - 0.05);
      gp_Dir d(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      P.s1 = sphere(ax(0, 0, 0, 0, 0, 1, 1, 0, 0), R1, nullptr);
      gp_Pnt c(d.XYZ() * dd);
      P.s2 = sphere(ax(c.X(), c.Y(), c.Z(), 0, 0, 1, 1, 0, 0), R2, nullptr);
      break;
    }
    default: rnd(true); break;  // 10..12: trimmed boxes
  }
  P.ok = findStart(r, P.s1, P.s2, P.st);
  if (P.ok && r.next() % 4 == 0)
    for (int k = 0; k < 4; ++k) P.st[k] += r.uniform(-1e-4, 1e-4);
  return P;
}

static std::string walkRecord(Rng &r, int fam, Pair &P) {
  static const double TT[] = {1e-6, 1e-7, 1e-8}, EP[] = {1e-6, 1e-7, 1e-5}, DF[] = {0.01, 0.001, 0.05, 0.1}, IN[] = {0.01, 0.05, 0.1, 0.2};
  double tt = TT[r.next() % 3], ep = EP[r.next() % 3], df = DF[r.next() % 4], in = IN[r.next() % 4];
  int ctor = fam == 11 ? 1 : 0;
  bool bounded = fam == 12;
  double bd[8];
  if (bounded) {
    for (int k = 0; k < 2; ++k) {
      const Surf &s = k == 0 ? P.s1 : P.s2;
      double cu = P.st[2 * k], cv = P.st[2 * k + 1];
      double hu = (s.b[1] - s.b[0]) * r.uniform(0.02, 0.5), hv = (s.b[3] - s.b[2]) * r.uniform(0.02, 0.5);
      bd[2 * k] = cu - hu; bd[2 * k + 1] = cv - hv; bd[4 + 2 * k] = cu + hu; bd[4 + 2 * k + 1] = cv + hv;
    }
  }
  std::string j = "{\"op\":\"walk\",\"f\":" + std::to_string(fam) + ",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json +
                  ",\"prm\":" + oracle::arr({tt, ep, df, in}) + ",\"ctor\":" + std::to_string(ctor) +
                  ",\"st\":" + oracle::arr({P.st[0], P.st[1], P.st[2], P.st[3]});
  if (bounded) j += ",\"bd\":" + nums(std::vector<double>(bd, bd + 8));
  resetCount();
  try {
    PWX *pw;
    if (ctor == 1) {
      pw = new PWX(P.s1.ad, P.s2.ad, tt, ep, df, in, P.st[0], P.st[1], P.st[2], P.st[3]);
    } else {
      pw = new PWX(P.s1.ad, P.s2.ad, tt, ep, df, in);
      NCollection_Array1<double> par(1, 4);
      for (int k = 0; k < 4; ++k) par(k + 1) = P.st[k];
      if (bounded) pw->Perform(par, bd[0], bd[1], bd[2], bd[3], bd[4], bd[5], bd[6], bd[7]);
      else pw->Perform(par);
    }
    j += ",\"done\":" + std::string(pw->IsDone() ? "1" : "0");
    j += ",\"cnt\":" + counts();
    if (pw->IsDone()) {
      int ti;
      gp_Dir td = pw->TangentAtLine(ti);
      j += ",\"n\":" + std::to_string(pw->NbPoints()) + ",\"cl\":" + std::to_string(pw->IsClosed()) +
           ",\"tf\":" + std::to_string(pw->TangentAtFirst()) + ",\"tl\":" + std::to_string(pw->TangentAtLast()) +
           ",\"ti\":" + std::to_string(ti) + ",\"td\":" + oracle::arr({td.X(), td.Y(), td.Z()}) +
           ",\"ms\":" + oracle::arr({pw->MaxStep(0), pw->MaxStep(1), pw->MaxStep(2), pw->MaxStep(3)}) +
           ",\"pts\":" + line(pw->Line());
      // What IntPatch_PrmPrmIntersection does next with a line.
      if (pw->NbPoints() >= 1) {
        resetCount();
        bool ptb = pw->PutToBoundary(P.s1.ad, P.s2.ad);
        int want = pw->NbPoints() + 1 + (int)(r.next() % 6);
        bool sap = pw->SeekAdditionalPoints(P.s1.ad, P.s2.ad, want);
        j += ",\"ptb\":" + std::to_string(ptb) + ",\"sapn\":" + std::to_string(want) + ",\"sap\":" + std::to_string(sap) +
             ",\"cnt2\":" + counts() + ",\"pts2\":" + line(pw->Line());
      }
    }
    delete pw;
  } catch (Standard_Failure &) {
    j += ",\"e\":1";
  }
  return j + "}";
}

static std::string firstRecord(Pair &P) {
  std::string j = "{\"op\":\"first\",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json + ",\"st\":" + oracle::arr({P.st[0], P.st[1], P.st[2], P.st[3]});
  resetCount();
  try {
    IntWalk_PWalking pw(P.s1.ad, P.s2.ad, 1e-7, 1e-6, 0.01, 0.05);
    NCollection_Array1<double> par(1, 4);
    for (int k = 0; k < 4; ++k) par(k + 1) = P.st[k];
    IntSurf_PntOn2S fp;
    bool ok = pw.PerformFirstPoint(par, fp);
    j += ",\"ok\":" + std::to_string(ok);
    if (ok) j += ",\"p\":" + pnt2s(fp);
    j += ",\"cnt\":" + counts();
  } catch (Standard_Failure &) {
    j += ",\"e\":1";
  }
  return j + "}";
}

static std::string int2sRecord(Rng &r, Pair &P, int k, double tt, const double pr[4]) {
  std::string j = "{\"op\":\"i2s\",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json + ",\"tt\":" + num(tt) + ",\"k\":" + std::to_string(k) +
                  ",\"st\":" + oracle::arr({pr[0], pr[1], pr[2], pr[3]});
  (void)r;
  resetCount();
  try {
    IntWalk_TheInt2S I(P.s1.ad, P.s2.ad, tt);
    math_FunctionSetRoot R(I.Function());
    NCollection_Array1<double> par(1, 4);
    for (int q = 0; q < 4; ++q) par(q + 1) = pr[q];
    IntImp_ConstIsoparametric c = k < 0 ? I.Perform(par, R) : I.Perform(par, R, (IntImp_ConstIsoparametric)k);
    j += ",\"iso\":" + std::to_string((int)c) + ",\"done\":" + std::to_string(I.IsDone()) + ",\"empty\":" + std::to_string(I.IsEmpty());
    if (!I.IsEmpty()) {
      j += ",\"p\":" + pnt2s(I.Point()) + ",\"tg\":" + std::to_string(I.IsTangent());
      if (!I.IsTangent()) {
        gp_Dir d = I.Direction();
        gp_Dir2d d1 = I.DirectionOnS1(), d2 = I.DirectionOnS2();
        j += ",\"d\":" + oracle::arr({d.X(), d.Y(), d.Z(), d1.X(), d1.Y(), d2.X(), d2.Y()});
      }
    }
    j += ",\"cnt\":" + counts();
  } catch (Standard_Failure &) {
    j += ",\"e\":1";
  }
  return j + "}";
}

static std::string helperRecords(Rng &r, Pair &P) {
  std::string out;
  PWX pw(P.s1.ad, P.s2.ad, 1e-7, 1e-6, 0.01, 0.05);
  // DistanceMinimizeByGradient (free-form pairs do the work; others return at once).
  {
    double init[4];
    for (int k = 0; k < 4; ++k) init[k] = P.st[k] + (r.next() % 2 ? r.uniform(-0.05, 0.05) : 0.0);
    bool step = r.next() % 3 == 0;
    double s0[4] = {1e-4, 1e-4, 1e-4, 1e-4};
    std::string j = "{\"op\":\"dmg\",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json + ",\"in\":" + oracle::arr({init[0], init[1], init[2], init[3]}) +
                    ",\"step\":" + std::to_string(step);
    resetCount();
    try {
      NCollection_Array1<double> a(1, 4);
      for (int k = 0; k < 4; ++k) a(k + 1) = init[k];
      bool ok = pw.DistanceMinimizeByGradient(P.s1.ad, P.s2.ad, a, step ? s0 : nullptr);
      j += ",\"ok\":" + std::to_string(ok) + ",\"out\":" + oracle::arr({a(1), a(2), a(3), a(4)}) + ",\"cnt\":" + counts();
    } catch (Standard_Failure &) { j += ",\"e\":1"; }
    out += j + "}";
  }
  // DistanceMinimizeByExtrema of S2(u2, v2) onto S1 from a perturbed (u1, v1).
  {
    double u = P.st[0] + r.uniform(-0.1, 0.1), v = P.st[1] + r.uniform(-0.1, 0.1);
    bool step = r.next() % 3 == 0;
    double s0[2] = {0.5, 0.7};
    std::string j = "{\"op\":\"dme\",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json + ",\"in\":" + oracle::arr({u, v, P.st[2], P.st[3]}) +
                    ",\"step\":" + std::to_string(step);
    resetCount();
    try {
      gp_Pnt p0 = P.s2.ad->Value(P.st[2], P.st[3]);
      bool ok = pw.DistanceMinimizeByExtrema(P.s1.ad, p0, u, v, step ? s0 : nullptr);
      j += ",\"ok\":" + std::to_string(ok) + ",\"out\":" + oracle::arr({u, v}) + ",\"cnt\":" + counts();
    } catch (Standard_Failure &) { j += ",\"e\":1"; }
    out += ",\n" + j + "}";
  }
  // HandleSingleSingularPoint from the start with one parameter put on a bound.
  {
    double p[4] = {P.st[0], P.st[1], P.st[2], P.st[3]};
    int k = (int)(r.next() % 4);
    const Surf &s = k < 2 ? P.s1 : P.s2;
    p[k] = s.b[(k % 2) * 2 + (int)(r.next() % 2)];
    double tol = r.next() % 2 ? 1e-7 : 1e-4;
    std::string j = "{\"op\":\"hssp\",\"s1\":" + P.s1.json + ",\"s2\":" + P.s2.json + ",\"in\":" + oracle::arr({p[0], p[1], p[2], p[3]}) + ",\"tol\":" + num(tol);
    resetCount();
    try {
      NCollection_Array1<double> a(1, 4);
      for (int q = 0; q < 4; ++q) a(q + 1) = p[q];
      bool ok = pw.HandleSingleSingularPoint(P.s1.ad, P.s2.ad, tol, a);
      j += ",\"ok\":" + std::to_string(ok) + ",\"out\":" + oracle::arr({a(1), a(2), a(3), a(4)}) + ",\"cnt\":" + counts();
    } catch (Standard_Failure &) { j += ",\"e\":1"; }
    out += ",\n" + j + "}";
  }
  return out;
}

// Usage: intss_walk [cases per weight] [hard]. "hard" writes goldens/intss_walk_hard.json: another seed, only the
// tangent, singular, apex, trimmed, bounded and start-point-constructor families.
int main(int argc, char **argv) {
  int nPer = argc > 1 ? atoi(argv[1]) : 16;
  bool hard = argc > 2 && std::string(argv[2]) == "hard";
  Rng r(hard ? 0x4A2D5EEDull : 0x1257A1Cull);
  oracle::Out o;
  o.begin(hard ? "intss_walk_hard" : "intss_walk");
  static const int weightAll[13] = {3, 2, 3, 2, 2, 2, 3, 2, 3, 1, 2, 1, 1};
  static const int weightHard[13] = {0, 0, 3, 2, 2, 0, 0, 0, 6, 0, 3, 3, 4};
  const int *weight = hard ? weightHard : weightAll;
  for (int fam = 0; fam < 13; ++fam) {
    int n = nPer * weight[fam];
    for (int c = 0; c < n; ++c) {
      Pair P = makePair(r, fam);
      if (!P.ok) {
        // No start found: a random start (the walk mostly finds nothing).
        for (int k = 0; k < 2; ++k) {
          const Surf &s = k == 0 ? P.s1 : P.s2;
          P.st[2 * k] = r.uniform(s.b[0], s.b[1]);
          P.st[2 * k + 1] = r.uniform(s.b[2], s.b[3]);
        }
        if (r.next() % 3) continue;
      }
      o.case_(walkRecord(r, fam, P));
      if (c % 3 == 0) o.case_(firstRecord(P));
      if (c % 2 == 0) {
        double tt = r.next() % 2 ? 1e-7 : 1e-5;
        double pr[4];
        for (int k = 0; k < 4; ++k) pr[k] = P.st[k] + (r.next() % 2 ? r.uniform(-0.02, 0.02) : 0.0);
        int k = (int)(r.next() % 5) - 1;
        o.case_(int2sRecord(r, P, k, tt, pr));
      }
      if (c % 4 == 1) o.case_(helperRecords(r, P));
    }
  }
  o.end();
  return 0;
}
