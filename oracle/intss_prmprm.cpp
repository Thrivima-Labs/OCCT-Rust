// IntPatch_PrmPrmIntersection (with IntPatch_RstInt, IntPatch_WLineTool) on pairs of parametric surfaces
// (GeomAdaptor_Surface + Adaptor3d_TopolTool, always bounded), the goldens of crates/occt-intss/tests/intss_prmprm.rs.
// Usage: intss_prmprm [part] [cases per family] (parts 4 and 5: parts 0 and 1 with another seed)
//   0 (intss_prmprm):      the ClearFlag Perform on B-spline / Bezier / quadric pairs: crossing, multi-branch, closed
//                          loops, nearly tangent, seams of periodic patches, apexes and poles, no intersection;
//                          every result line also through ComputePurgedWLine.
//   1 (intss_prmprm_q):    quadric pairs walked as parametric surfaces; ComputePurgedWLine per line, JoinWLines
//                          (cylinder pairs) and ExtendTwoWLines (as IntPatch_Intersection calls them).
//   2 (intss_prmprm_lst):  the list-of-points Perform followed by the ClearFlag Perform with ClearFlag = false (as
//                          IntPatch_Intersection does), and the start-point Perform.
//   3 (intss_prmprm_grid): the PointDepart branch (more than 2500 samples on a surface).
//   7 (intss_prmprm_tz):   tangent configurations (tangent zones, coincident patches), see pair7.
//   6 (intss_prmprm_wlt):  JoinWLines and ExtendTwoWLines on two pieces cut from a walked line (see caseWlt).
//
// A case: {"f" family,"s1","s2" (intss_common.hxx surfaces),"tt","ep","df","in" (TolTangency, Epsilon,
// Deflection, Increment),"k" ("cf" | "lst" | "st"), "lp" (list of points, 7 numbers each) for "lst", "sp" (4 start
// parameters) for "st"; then "e":1 when Perform threw, else "dn","em" (-1 when IsEmpty throws),"lines":[line];
// for "lst" also "lo" (the list after Perform: OCCT appends the images across the closed directions) and "e2"/"dn2",
// "em2","lines2" for the second Perform; "ns" (NbSamplesU/V of both tools after Perform) for "cf"; "pg":[line or null] (ComputePurgedWLine of every result WLine, "e" in
// place of the line when it threw); "jn":{"e"} or {"lines"} (JoinWLines), "ex" the same for ExtendTwoWLines.
#include "intss_common.hxx"
#include <IntPatch_PrmPrmIntersection.hxx>
#include <IntPatch_WLineTool.hxx>
#include <IntPolyh_Intersection.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <Bnd_Box2d.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Ax3.hxx>
#include <cstdlib>

using namespace iss;

namespace {

AxIn makeAx(const gp_XYZ &o, const gp_XYZ &n, const gp_XYZ &x) {
  AxIn a;
  for (int k = 0; k < 3; ++k) { a.p[k] = o.Coord(k + 1); a.n[k] = n.Coord(k + 1); a.x[k] = x.Coord(k + 1); }
  a.ind = false;
  return a;
}

// A frame from a random direction (never parallel to its x).
gp_XYZ randDir(Rng &r) {
  gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
  if (n.Modulus() < 0.2) n = gp_XYZ(0.3, -0.2, 1);
  return n / n.Modulus();
}
gp_XYZ perp(const gp_XYZ &n) {
  gp_XYZ x = n.Crossed(fabs(n.X()) < 0.8 ? gp_XYZ(1, 0, 0) : gp_XYZ(0, 1, 0));
  return x / x.Modulus();
}

/// A wavy B-spline or Bezier patch centred on the frame origin (poles row-major, U rows), side L, bumps of height
/// h; `uper` makes a U-periodic B-spline tube of radius L/2 around the frame axis instead.
Surf patch(Rng &r, const gp_Ax3 &f, bool bez, double L, double h, int nu, int nv, int ud, int vd, bool rational,
           bool uper, const double *bnd) {
  Surf s;
  s.kind = bez ? 6 : 5;
  if (bez) { ud = nu - 1; vd = nv - 1; uper = false; }
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  NCollection_Array2<double> w(1, nu, 1, nv);
  std::vector<double> pv, wv;
  gp_XYZ O = f.Location().XYZ(), X = f.XDirection().XYZ(), Y = f.YDirection().XYZ(), Z = f.Direction().XYZ();
  for (int iu = 1; iu <= nu; ++iu)
    for (int iv = 1; iv <= nv; ++iv) {
      gp_XYZ q;
      if (uper) {
        double an = 2 * M_PI * (iu - 1) / nu, rr = 0.5 * L * r.uniform(0.9, 1.1);
        q = O + X * (rr * cos(an)) + Y * (rr * sin(an)) + Z * (L * ((iv - 1.0) / (nv - 1) - 0.5));
      } else {
        double x = L * ((iu - 1.0) / (nu - 1) - 0.5), y = L * ((iv - 1.0) / (nv - 1) - 0.5);
        q = O + X * x + Y * y + Z * r.uniform(-h, h);
      }
      p(iu, iv) = gp_Pnt(q);
      w(iu, iv) = rational ? r.uniform(0.6, 1.6) : 1.0;
      put(pv, q);
      wv.push_back(w(iu, iv));
    }
  std::string body;
  if (bez) {
    if (rational) s.geom = new Geom_BezierSurface(p, w);
    else s.geom = new Geom_BezierSurface(p);
    body = "\"k\":\"bez\",\"nu\":" + i(nu) + ",\"nv\":" + i(nv) + ",\"p\":" + nums(pv) +
           (rational ? ",\"w\":" + nums(wv) : std::string());
  } else {
    int nuk = uper ? nu + 1 : nu - ud + 1, nvk = nv - vd + 1;
    NCollection_Array1<double> uk(1, nuk), vk(1, nvk);
    NCollection_Array1<int> um(1, nuk), vm(1, nvk);
    double t = 0;
    for (int k = 1; k <= nuk; ++k) { uk(k) = t; um(k) = 1; t += r.next() % 4 == 0 ? r.uniform(0.4, 1.8) : 1.0; }
    if (!uper) um(1) = um(nuk) = ud + 1;
    t = 0;
    for (int k = 1; k <= nvk; ++k) { vk(k) = t; vm(k) = 1; t += r.next() % 4 == 0 ? r.uniform(0.4, 1.8) : 1.0; }
    vm(1) = vm(nvk) = vd + 1;
    if (rational) s.geom = new Geom_BSplineSurface(p, w, uk, vk, um, vm, ud, vd, uper, false);
    else s.geom = new Geom_BSplineSurface(p, uk, vk, um, vm, ud, vd, uper, false);
    std::vector<double> ukv, vkv;
    std::vector<int> umv, vmv;
    for (int k = 1; k <= nuk; ++k) { ukv.push_back(uk(k)); umv.push_back(um(k)); }
    for (int k = 1; k <= nvk; ++k) { vkv.push_back(vk(k)); vmv.push_back(vm(k)); }
    body = "\"k\":\"bsp\",\"nu\":" + i(nu) + ",\"nv\":" + i(nv) + ",\"ud\":" + i(ud) + ",\"vd\":" + i(vd) +
           ",\"up\":" + b(uper) + ",\"p\":" + nums(pv) + (rational ? ",\"w\":" + nums(wv) : std::string()) +
           ",\"uk\":" + nums(ukv) + ",\"um\":" + ints(umv) + ",\"vk\":" + nums(vkv) + ",\"vm\":" + ints(vmv);
  }
  if (bnd) {
    finish(s, body, bnd);
  } else {
    double u0, u1, v0, v1;
    s.geom->Bounds(u0, u1, v0, v1);
    if (r.next() % 3 == 0 && !uper) {
      double du = u1 - u0, dv = v1 - v0, b4[4] = {u0 + du * r.uniform(0, 0.2), u1 - du * r.uniform(0, 0.2),
                                                 v0 + dv * r.uniform(0, 0.2), v1 - dv * r.uniform(0, 0.2)};
      finish(s, body, b4);
    } else {
      finish(s, body, nullptr);
    }
  }
  return s;
}

Surf randPatch(Rng &r, const gp_Ax3 &f, int kind, double L) {
  bool bez = kind == 1 || (kind == 2 && r.next() % 2);
  int nu = bez ? 3 + (int)(r.next() % 4) : 4 + (int)(r.next() % 6);
  int nv = bez ? 3 + (int)(r.next() % 4) : 4 + (int)(r.next() % 6);
  int ud = 2 + (int)(r.next() % 2), vd = 2 + (int)(r.next() % 2);
  if (ud >= nu) ud = nu - 1;
  if (vd >= nv) vd = nv - 1;
  double h = r.uniform(0.05, 0.4) * L;
  return patch(r, f, bez, L, h, nu, nv, ud, vd, r.next() % 4 == 0, false, nullptr);
}

gp_Ax3 ax3(const gp_XYZ &o, const gp_XYZ &n, const gp_XYZ &x) { return gp_Ax3(gp_Pnt(o), gp_Dir(n), gp_Dir(x)); }

// A bounded quadric around the frame: 0 cylinder, 1 sphere, 2 cone, 3 torus, 4 plane.
Surf quadric(Rng &r, int q, const AxIn &a, double R, bool whole) {
  double bnd[4];
  bnd[0] = whole ? 0.0 : r.uniform(0, 2);
  bnd[1] = whole ? 2 * M_PI : bnd[0] + r.uniform(1.5, 2 * M_PI - bnd[0]);
  switch (q) {
    case 0: bnd[2] = -2 * R - r.uniform(0, R); bnd[3] = 2 * R + r.uniform(0, R); return cylinder(a, R, bnd);
    case 1: bnd[2] = r.next() % 2 ? -M_PI / 2 : r.uniform(-1.4, 0); bnd[3] = r.next() % 2 ? M_PI / 2 : r.uniform(0.1, 1.4); return sphere(a, R, bnd);
    case 2: {
      double ang = r.uniform(0.15, 1.1), r0 = r.next() % 3 == 0 ? 0.0 : R * 0.5, vapex = -r0 / sin(ang);
      if (r.next() % 2) { bnd[2] = vapex - r.uniform(0.5, 2) * R; bnd[3] = vapex + r.uniform(0.5, 2) * R; }
      else { bnd[2] = vapex + 0.05 * R; bnd[3] = vapex + 3 * R; }
      return cone(a, ang, r0, bnd);
    }
    case 3: {
      bnd[2] = whole ? 0.0 : r.uniform(0, 2);
      bnd[3] = whole ? 2 * M_PI : bnd[2] + r.uniform(1.5, 2 * M_PI - bnd[2]);
      return torus(a, R, R * r.uniform(0.2, 0.6), bnd);
    }
    default: bnd[0] = -2 * R; bnd[1] = 2 * R; bnd[2] = -2 * R; bnd[3] = 2 * R; return plane(a, bnd);
  }
}

struct Pair {
  Surf s1, s2;
  int fam;
};

// Part 0 families: 0 B-spline x B-spline crossing, 1 Bezier x Bezier, 2 B-spline x Bezier, 3 patch x quadric,
// 4 nearly tangent patches, 5 U-periodic tube x patch (seam), 6 patch x cone/sphere through apex or pole,
// 7 no intersection.
Pair pair0(Rng &r, int fam) {
  Pair p;
  p.fam = fam;
  double L = r.uniform(2, 8);
  gp_XYZ o(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3)), n = randDir(r), x = perp(n);
  gp_Ax3 f1 = ax3(o, n, x);
  gp_XYZ X = f1.XDirection().XYZ(), Y = f1.YDirection().XYZ(), Z = f1.Direction().XYZ();
  auto tilted = [&](double a) {
    gp_XYZ n2 = Z * cos(a) + X * sin(a), o2 = o + Z * r.uniform(-0.1, 0.1) * L + Y * r.uniform(-0.2, 0.2) * L;
    gp_XYZ x2 = Y * cos(0.3 * a) + n2.Crossed(Y) * sin(0.3 * a);
    return ax3(o2, n2, x2 - n2 * (x2.Dot(n2)));
  };
  switch (fam) {
    case 0: case 1: case 2: {
      int k1 = fam == 1 ? 1 : 0, k2 = fam == 0 ? 0 : 1;
      p.s1 = randPatch(r, f1, k1, L);
      p.s2 = randPatch(r, tilted(r.uniform(0.3, M_PI / 2)), k2, L * r.uniform(0.7, 1.3));
      break;
    }
    case 3: {
      p.s1 = randPatch(r, f1, (int)(r.next() % 3), L);
      int q = (int)(r.next() % 4);
      double R = L * r.uniform(0.15, 0.35);
      gp_XYZ ax = r.next() % 2 ? X : (X + Z * r.uniform(-1, 1));
      gp_XYZ c = o + Z * r.uniform(-0.3, 0.3) * R;
      AxIn a = q == 1 || q == 3 ? makeAx(c, r.next() % 2 ? Z : ax, perp(r.next() % 2 ? Z : ax)) : makeAx(c, ax, perp(ax));
      p.s2 = quadric(r, q, a, R, r.next() % 2);
      break;
    }
    case 4: {
      p.s1 = randPatch(r, f1, (int)(r.next() % 3), L);
      p.s2 = randPatch(r, tilted(r.uniform(1e-3, 0.06)), (int)(r.next() % 3), L);
      break;
    }
    case 5: {
      p.s1 = patch(r, f1, false, L * 0.6, 0, 5 + (int)(r.next() % 4), 4 + (int)(r.next() % 3), 2 + (int)(r.next() % 2), 2,
                   r.next() % 4 == 0, true, nullptr);
      gp_XYZ n2 = r.next() % 2 ? X : (X + Z * r.uniform(-0.5, 0.5));
      n2 /= n2.Modulus();
      p.s2 = randPatch(r, ax3(o + X * r.uniform(-0.1, 0.1) * L, n2, perp(n2)), (int)(r.next() % 3), L * 1.5);
      break;
    }
    case 6: {
      p.s1 = randPatch(r, f1, (int)(r.next() % 3), L);
      double R = L * r.uniform(0.15, 0.3);
      if (r.next() % 2) {  // a cone with its apex on the patch's centre region
        double ang = r.uniform(0.2, 1.0), bnd[4] = {0, 2 * M_PI, -R * 2, R * 2};
        gp_XYZ ax = Z + X * r.uniform(-0.5, 0.5);
        p.s2 = cone(makeAx(o, ax, perp(ax)), ang, 0.0, bnd);
      } else {  // a sphere whose pole touches the patch region
        double bnd[4] = {0, 2 * M_PI, -M_PI / 2, M_PI / 2};
        p.s2 = sphere(makeAx(o + Z * r.uniform(-0.5, 0.5) * R, Z, X), R, bnd);
      }
      break;
    }
    default: {
      p.s1 = randPatch(r, f1, (int)(r.next() % 3), L);
      gp_Ax3 f2 = ax3(o + Z * (L * r.uniform(0.8, 2.0)), n, x);
      p.s2 = randPatch(r, f2, (int)(r.next() % 3), L);
      break;
    }
  }
  if (r.next() % 2) std::swap(p.s1, p.s2);
  return p;
}

// Part 1: quadric pairs. 0 cylinder/cylinder perpendicular (equal or close radii), 1 cylinder/cylinder skew,
// 2 cone/cone small angle, 3 sphere/cylinder, 4 torus/cylinder or sphere, 5 cone/plane or cylinder through the apex.
Pair pair1(Rng &r, int fam) {
  Pair p;
  p.fam = fam;
  gp_XYZ o(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)), n = randDir(r), x = perp(n), y = n.Crossed(x);
  double R = r.uniform(0.5, 3);
  switch (fam) {
    case 0: {
      double R2 = r.next() % 2 ? R : R * r.uniform(0.6, 1.4);
      p.s1 = quadric(r, 0, makeAx(o, n, x), R, r.next() % 2);
      gp_XYZ c = o + y * (r.next() % 2 ? 0.0 : r.uniform(-0.3, 0.3) * R);
      p.s2 = quadric(r, 0, makeAx(c, x, y), R2, r.next() % 2);
      break;
    }
    case 1: {
      p.s1 = quadric(r, 0, makeAx(o, n, x), R, r.next() % 2);
      gp_XYZ n2 = n + x * r.uniform(-1, 1) + y * r.uniform(-1, 1);
      n2 /= n2.Modulus();
      p.s2 = quadric(r, 0, makeAx(o + x * r.uniform(-0.8, 0.8) * R, n2, perp(n2)), R * r.uniform(0.5, 1.2), r.next() % 2);
      break;
    }
    case 2: {
      p.s1 = quadric(r, 2, makeAx(o, n, x), R, r.next() % 2);
      gp_XYZ n2 = n + x * r.uniform(0.02, 0.3);
      n2 /= n2.Modulus();
      p.s2 = quadric(r, 2, makeAx(o + y * r.uniform(-0.3, 0.3) * R, n2, perp(n2)), R, r.next() % 2);
      break;
    }
    case 3: {
      p.s1 = quadric(r, 1, makeAx(o, n, x), R, r.next() % 2);
      gp_XYZ n2 = r.next() % 2 ? n : x;
      p.s2 = quadric(r, 0, makeAx(o + perp(n2) * r.uniform(0, 1.2) * R, n2, perp(n2)), R * r.uniform(0.3, 1.0), r.next() % 2);
      break;
    }
    case 4: {
      p.s1 = quadric(r, 3, makeAx(o, n, x), R, r.next() % 2);
      int q = r.next() % 2 ? 0 : 1;
      gp_XYZ c = o + x * R;
      p.s2 = quadric(r, q, makeAx(c, q == 0 ? y : n, q == 0 ? n : x), R * r.uniform(0.3, 0.8), r.next() % 2);
      break;
    }
    default: {
      double ang = r.uniform(0.2, 1.0), bnd[4] = {0, 2 * M_PI, -2 * R, 2 * R};
      p.s1 = cone(makeAx(o, n, x), ang, 0.0, bnd);
      gp_XYZ n2 = x + n * r.uniform(-0.3, 0.3);
      n2 /= n2.Modulus();
      if (r.next() % 2) p.s2 = quadric(r, 4, makeAx(o, n2, perp(n2)), R, true);
      else p.s2 = quadric(r, 0, makeAx(o + perp(n2) * R * r.uniform(0.0, 0.5), n2, perp(n2)), R * 0.5, r.next() % 2);
      break;
    }
  }
  if (r.next() % 2) std::swap(p.s1, p.s2);
  return p;
}

// Part 3: big B-spline patches (more than 2500 samples) crossing a patch or a quadric.
Pair pair3(Rng &r, int fam) {
  Pair p;
  p.fam = fam;
  double L = r.uniform(3, 8);
  gp_XYZ o(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)), n = randDir(r), x = perp(n);
  gp_Ax3 f1 = ax3(o, n, x);
  int nn = 28 + (int)(r.next() % 10);
  p.s1 = patch(r, f1, false, L, 0.05 * L, nn, nn + (int)(r.next() % 5), 3, 3, false, false, nullptr);
  gp_XYZ X = f1.XDirection().XYZ(), Z = f1.Direction().XYZ();
  gp_XYZ n2 = Z * cos(1.0) + X * sin(1.0);
  if (fam % 2) {
    double bnd[4] = {0, 2 * M_PI, -L, L};
    p.s2 = cylinder(makeAx(o, X, Z), L * 0.25, bnd);
  } else {
    p.s2 = randPatch(r, ax3(o, n2, f1.YDirection().XYZ()), 0, L);
  }
  if (r.next() % 2) std::swap(p.s1, p.s2);
  return p;
}

std::string lines(const IntPatch_PrmPrmIntersection &I, const Surf &s1, const Surf &s2) {
  std::string j = "[";
  for (int k = 1; k <= I.NbLines(); ++k) { if (k > 1) j += ","; j += line(I.Line(k), s1.tool, s2.tool); }
  return j + "]";
}
std::string seqLines(const NCollection_Sequence<occ::handle<IntPatch_Line>> &s, const Surf &s1, const Surf &s2) {
  std::string j = "[";
  for (int k = 1; k <= s.Length(); ++k) { if (k > 1) j += ","; j += line(s(k), s1.tool, s2.tool); }
  return j + "]";
}
std::string pnts(const NCollection_List<IntSurf_PntOn2S> &l) {
  std::vector<double> v;
  for (NCollection_List<IntSurf_PntOn2S>::Iterator it(l); it.More(); it.Next()) {
    const IntSurf_PntOn2S &p = it.Value();
    double u1, v1, u2, v2;
    p.Parameters(u1, v1, u2, v2);
    for (double q : {p.Value().X(), p.Value().Y(), p.Value().Z(), u1, v1, u2, v2}) v.push_back(q);
  }
  return nums(v);
}
std::string em(const IntPatch_PrmPrmIntersection &I) {
  try { return I.IsEmpty() ? "1" : "0"; } catch (Standard_Failure &) { return "-1"; }
}

// "pg": ComputePurgedWLine of every result line.
std::string purged(const IntPatch_PrmPrmIntersection &I, const Surf &s1, const Surf &s2) {
  std::string j = "[";
  for (int k = 1; k <= I.NbLines(); ++k) {
    if (k > 1) j += ",";
    occ::handle<IntPatch_WLine> w = occ::down_cast<IntPatch_WLine>(I.Line(k));
    if (w.IsNull()) { j += "null"; continue; }
    try {
      occ::handle<IntPatch_WLine> p = IntPatch_WLineTool::ComputePurgedWLine(w, s1.adaptor, s2.adaptor, s1.tool, s2.tool);
      j += p.IsNull() ? std::string("null") : line(p, s1.tool, s2.tool);
    } catch (Standard_Failure &) { j += "{\"e\":1}"; }
  }
  return j + "]";
}

struct Params { double tt, ep, df, in; };
Params params(Rng &r) {
  Params q;
  q.tt = r.next() % 2 ? 1e-7 : 1e-6;
  q.ep = r.next() % 2 ? 1e-7 : 1e-6;
  q.df = r.next() % 3 ? 0.01 : 0.1;
  q.in = r.next() % 3 ? 0.01 : 0.05;
  return q;
}
std::string head(const Pair &p, const Params &q, const char *k) {
  return "{\"f\":" + i(p.fam) + ",\"s1\":" + p.s1.json + ",\"s2\":" + p.s2.json + ",\"tt\":" + num(q.tt) +
         ",\"ep\":" + num(q.ep) + ",\"df\":" + num(q.df) + ",\"in\":" + num(q.in) + ",\"k\":\"" + k + "\"";
}

// The ClearFlag Perform, with the purge and (quadric pairs) the join and extension.
std::string caseCf(const Pair &p, const Params &q, bool tools) {
  std::string j = head(p, q, "cf");
  IntPatch_PrmPrmIntersection I;
  try {
    I.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, q.tt, q.ep, q.df, q.in);
  } catch (Standard_Failure &) { return j + ",\"e\":1}"; }
  j += ",\"ns\":" + ints({p.s1.tool->NbSamplesU(), p.s1.tool->NbSamplesV(), p.s2.tool->NbSamplesU(), p.s2.tool->NbSamplesV()});
  j += ",\"dn\":" + b(I.IsDone()) + ",\"em\":" + em(I);
  if (!I.IsDone()) return j + "}";
  j += ",\"lines\":" + lines(I, p.s1, p.s2);
  j += ",\"pg\":" + purged(I, p.s1, p.s2);
  if (!tools) return j + "}";
  GeomAbs_SurfaceType t1 = p.s1.adaptor->GetType(), t2 = p.s2.adaptor->GetType();
  if (t1 == GeomAbs_Cylinder && t2 == GeomAbs_Cylinder) {
    NCollection_Sequence<occ::handle<IntPatch_Line>> sl;
    NCollection_Sequence<IntPatch_Point> sp;
    for (int k = 1; k <= I.NbLines(); ++k) sl.Append(I.Line(k));
    try {
      IntPatch_WLineTool::JoinWLines(sl, sp, p.s1.adaptor, p.s2.adaptor, q.tt);
      j += ",\"jn\":{\"lines\":" + seqLines(sl, p.s1, p.s2) + "}";
    } catch (Standard_Failure &) { j += ",\"jn\":{\"e\":1}"; }
  }
  // ExtendTwoWLines on the lines of a second, identical Perform (the join changed the first ones).
  IntPatch_PrmPrmIntersection I2;
  try {
    I2.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, q.tt, q.ep, q.df, q.in);
  } catch (Standard_Failure &) { return j + ",\"ex\":{\"e2\":1}}"; }
  if (!I2.IsDone()) return j + "}";
  NCollection_Sequence<occ::handle<IntPatch_Line>> sl;
  for (int k = 1; k <= I2.NbLines(); ++k) sl.Append(I2.Line(k));
  const Adaptor3d_Surface &a1 = *p.s1.adaptor, &a2 = *p.s2.adaptor;
  Bnd_Box2d b1, b2;
  b1.Add(gp_Pnt2d(a1.FirstUParameter(), a1.FirstVParameter()));
  b1.Add(gp_Pnt2d(a1.LastUParameter(), a1.FirstVParameter()));
  b1.Add(gp_Pnt2d(a1.LastUParameter(), a1.LastVParameter()));
  b1.Add(gp_Pnt2d(a1.FirstUParameter(), a1.LastVParameter()));
  b2.Add(gp_Pnt2d(a2.FirstUParameter(), a2.FirstVParameter()));
  b2.Add(gp_Pnt2d(a2.LastUParameter(), a2.FirstVParameter()));
  b2.Add(gp_Pnt2d(a2.LastUParameter(), a2.LastVParameter()));
  b2.Add(gp_Pnt2d(a2.FirstUParameter(), a2.LastVParameter()));
  b1.Enlarge(Precision::PConfusion());
  b2.Enlarge(Precision::PConfusion());
  const double per[4] = {a1.IsUPeriodic() ? a1.UPeriod() : 0.0, a1.IsVPeriodic() ? a1.VPeriod() : 0.0,
                         a2.IsUPeriodic() ? a2.UPeriod() : 0.0, a2.IsVPeriodic() ? a2.VPeriod() : 0.0};
  NCollection_List<gp_Pnt> crit;
  for (const Adaptor3d_Surface *a : {&a1, &a2}) {
    if (a->GetType() == GeomAbs_Cone) crit.Append(a->Cone().Apex());
    else if (a->GetType() == GeomAbs_Sphere) { crit.Append(a->Value(0.0, M_PI_2)); crit.Append(a->Value(0.0, -M_PI_2)); }
  }
  try {
    IntPatch_WLineTool::ExtendTwoWLines(sl, p.s1.adaptor, p.s2.adaptor, q.tt, per, b1, b2, crit);
    j += ",\"ex\":{\"lines\":" + seqLines(sl, p.s1, p.s2) + "}";
  } catch (Standard_Failure &) { j += ",\"ex\":{\"e\":1}"; }
  return j + "}";
}

// Start points from IntPolyh (10 x 10 samples): up to `n` section-line points, some snapped onto a closed bound.
NCollection_List<IntSurf_PntOn2S> startPoints(Rng &r, const Pair &p, int n) {
  NCollection_List<IntSurf_PntOn2S> l;
  try {
    IntPolyh_Intersection P(p.s1.adaptor, 10, 10, p.s2.adaptor, 10, 10);
    if (!P.IsDone()) return l;
    for (int k = 1; k <= P.NbSectionLines() && l.Extent() < n; ++k) {
      int np = P.NbPointsInLine(k);
      for (int m : {1, (np + 1) / 2, np}) {
        if (m < 1 || l.Extent() >= n) continue;
        double x, y, z, u1, v1, u2, v2, inc;
        P.GetLinePoint(k, m, x, y, z, u1, v1, u2, v2, inc);
        if (r.next() % 4 == 0) {
          const Adaptor3d_Surface &a = *p.s1.adaptor;
          if (a.IsUClosed()) u1 = r.next() % 2 ? a.FirstUParameter() : a.LastUParameter();
        }
        IntSurf_PntOn2S q;
        q.SetValue(gp_Pnt(x, y, z), u1, v1, u2, v2);
        l.Append(q);
      }
    }
  } catch (Standard_Failure &) {}
  return l;
}

std::string caseLst(Rng &r, const Pair &p, const Params &q) {
  std::string j = head(p, q, "lst");
  NCollection_List<IntSurf_PntOn2S> l = startPoints(r, p, 6);
  j += ",\"lp\":" + pnts(l);
  IntPatch_PrmPrmIntersection I;
  try {
    I.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, q.tt, q.ep, q.df, q.in, l);
  } catch (Standard_Failure &) { return j + ",\"e\":1}"; }
  j += ",\"dn\":" + b(I.IsDone()) + ",\"em\":" + em(I) + ",\"lo\":" + pnts(l);
  if (I.IsDone()) j += ",\"lines\":" + lines(I, p.s1, p.s2);
  try {
    I.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, q.tt, q.ep, q.df, q.in, false);
  } catch (Standard_Failure &) { return j + ",\"e2\":1}"; }
  j += ",\"dn2\":" + b(I.IsDone()) + ",\"em2\":" + em(I);
  if (I.IsDone()) j += ",\"lines2\":" + lines(I, p.s1, p.s2);
  return j + "}";
}

std::string caseSt(Rng &r, const Pair &p, const Params &q) {
  std::string j = head(p, q, "st");
  NCollection_List<IntSurf_PntOn2S> l = startPoints(r, p, 3);
  double u1, v1, u2, v2;
  if (!l.IsEmpty()) {
    int pick = (int)(r.next() % l.Extent());
    NCollection_List<IntSurf_PntOn2S>::Iterator it(l);
    for (int k = 0; k < pick; ++k) it.Next();
    it.Value().Parameters(u1, v1, u2, v2);
  } else {
    const Adaptor3d_Surface &a1 = *p.s1.adaptor, &a2 = *p.s2.adaptor;
    u1 = r.uniform(a1.FirstUParameter(), a1.LastUParameter()); v1 = r.uniform(a1.FirstVParameter(), a1.LastVParameter());
    u2 = r.uniform(a2.FirstUParameter(), a2.LastUParameter()); v2 = r.uniform(a2.FirstVParameter(), a2.LastVParameter());
  }
  j += ",\"sp\":" + nums({u1, v1, u2, v2});
  IntPatch_PrmPrmIntersection I;
  try {
    I.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, u1, v1, u2, v2, q.tt, q.ep, q.df, q.in);
  } catch (Standard_Failure &) { return j + ",\"e\":1}"; }
  j += ",\"dn\":" + b(I.IsDone()) + ",\"em\":" + em(I);
  if (I.IsDone()) j += ",\"lines\":" + lines(I, p.s1, p.s2);
  return j + "}";
}
// A walking line of points a..b of `w` (reversed when `rev`), undecided transitions, with a vertex at each end.
occ::handle<IntPatch_WLine> piece(const occ::handle<IntPatch_WLine> &w, int a, int b, bool rev, double tol) {
  occ::handle<IntSurf_LineOn2S> L = new IntSurf_LineOn2S();
  if (rev) for (int k = b; k >= a; --k) L->Add(w->Point(k));
  else for (int k = a; k <= b; ++k) L->Add(w->Point(k));
  occ::handle<IntPatch_WLine> r = new IntPatch_WLine(L, false);
  for (int e = 0; e < 2; ++e) {
    int k = e ? L->NbPoints() : 1;
    IntPatch_Point v;
    double u1, v1, u2, v2;
    L->Value(k).Parameters(u1, v1, u2, v2);
    v.SetValue(L->Value(k).Value(), tol, false);
    v.SetParameters(u1, v1, u2, v2);
    v.SetParameter(k);
    r->AddVertex(v);
  }
  return r;
}

// Part 6: JoinWLines and ExtendTwoWLines on two pieces of a walked line: "jn" splits line `src` at point `m` (the
// pieces share it), "ex" leaves out the points m-g+1..m+g-1 between the pieces; `rev` reverses the second piece.
// {"f","s1","s2","tt","ep","df","in","k":"wlt", "ops":[{"o","src","m","g","rev", "e":1 | "lines":[...]}]}.
std::string caseWlt(Rng &r, const Pair &p, const Params &q) {
  std::string j = head(p, q, "wlt");
  IntPatch_PrmPrmIntersection I;
  try {
    I.Perform(p.s1.adaptor, p.s1.tool, p.s2.adaptor, p.s2.tool, q.tt, q.ep, q.df, q.in);
  } catch (Standard_Failure &) { return j + ",\"e\":1}"; }
  if (!I.IsDone()) return j + ",\"dn\":0}";
  j += ",\"dn\":1,\"ops\":[";
  bool first = true;
  const Adaptor3d_Surface &a1 = *p.s1.adaptor, &a2 = *p.s2.adaptor;
  for (int src = 1; src <= I.NbLines(); ++src) {
    occ::handle<IntPatch_WLine> w = occ::down_cast<IntPatch_WLine>(I.Line(src));
    if (w.IsNull() || w->NbPnts() < 12) continue;
    int n = w->NbPnts();
    for (int o = 0; o < 2; ++o) {
      int m = 4 + (int)(r.next() % (n - 7)), g = 1 + (int)(r.next() % 3);
      bool rev = r.next() % 2;
      if (o == 1 && (m - g < 2 || m + g > n - 1)) continue;
      NCollection_Sequence<occ::handle<IntPatch_Line>> sl;
      if (o == 0) { sl.Append(piece(w, 1, m, false, q.tt)); sl.Append(piece(w, m, n, rev, q.tt)); }
      else { sl.Append(piece(w, 1, m - g, false, q.tt)); sl.Append(piece(w, m + g, n, rev, q.tt)); }
      std::string op = std::string("{\"o\":\"") + (o ? "ex" : "jn") + "\",\"src\":" + i(src) + ",\"m\":" + i(m) +
                       ",\"g\":" + i(g) + ",\"rev\":" + b(rev);
      try {
        if (o == 0) {
          NCollection_Sequence<IntPatch_Point> sp;
          IntPatch_WLineTool::JoinWLines(sl, sp, p.s1.adaptor, p.s2.adaptor, q.tt);
        } else {
          Bnd_Box2d b1, b2;
          b1.Update(a1.FirstUParameter(), a1.FirstVParameter(), a1.LastUParameter(), a1.LastVParameter());
          b2.Update(a2.FirstUParameter(), a2.FirstVParameter(), a2.LastUParameter(), a2.LastVParameter());
          b1.Enlarge(Precision::PConfusion());
          b2.Enlarge(Precision::PConfusion());
          const double per[4] = {a1.IsUPeriodic() ? a1.UPeriod() : 0.0, a1.IsVPeriodic() ? a1.VPeriod() : 0.0,
                                 a2.IsUPeriodic() ? a2.UPeriod() : 0.0, a2.IsVPeriodic() ? a2.VPeriod() : 0.0};
          NCollection_List<gp_Pnt> crit;
          IntPatch_WLineTool::ExtendTwoWLines(sl, p.s1.adaptor, p.s2.adaptor, 1e-3, per, b1, b2, crit);
        }
        op += ",\"lines\":" + seqLines(sl, p.s1, p.s2) + "}";
      } catch (Standard_Failure &) { op += ",\"e\":1}"; }
      j += (first ? "" : ",") + op;
      first = false;
    }
  }
  return j + "]}";
}
// Part 7: tangent configurations (IntPolyh tangent zones, lines found again from other start points): 0 a flat
// patch and the same patch turned by 1e-7..1e-3 rad about an axis in its plane, 1 a patch and its copy (coincident),
// 2 a sphere and a Bezier cap on it, 3 a cylinder and a plane touching it, 4 a torus and the plane on its top,
// 5 two spheres touching inside, 6 two planes crossing on a row of IntPolyh's sample nodes.
Pair pair7(Rng &r, int fam) {
  Pair p;
  p.fam = fam;
  double L = r.uniform(2, 6);
  gp_XYZ o(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)), n = randDir(r), x = perp(n), y = n.Crossed(x);
  gp_Ax3 f1 = ax3(o, n, x);
  switch (fam) {
    case 0: {
      int nu = 4 + (int)(r.next() % 3), nv = 4 + (int)(r.next() % 3);
      p.s1 = patch(r, f1, r.next() % 2, L, 0.0, nu, nv, 2, 2, false, false, nullptr);
      double a = pow(10.0, r.uniform(-7, -3));
      gp_XYZ n2 = n * cos(a) + x * sin(a);
      p.s2 = patch(r, ax3(o + y * r.uniform(-0.1, 0.1) * L, n2, y.Crossed(n2)), r.next() % 2, L * 0.9, 0.0, nu, nv, 2, 2, false, false, nullptr);
      break;
    }
    case 1: {
      uint64_t seed = r.next();
      Rng r1(seed), r2(seed);
      int k = (int)(r.next() % 2);
      p.s1 = randPatch(r1, f1, k, L);
      p.s2 = randPatch(r2, f1, k, L);
      break;
    }
    case 2: {
      double R = L, a = r.uniform(0.3, 0.8);
      double bnd[4] = {0, 2 * M_PI, -M_PI / 2, M_PI / 2};
      p.s1 = sphere(makeAx(o, n, x), R, bnd);
      // A Bezier cap: poles of the sphere's tangent-plane grid pushed onto the sphere (approximately on it).
      int m = 4;
      NCollection_Array2<gp_Pnt> P(1, m, 1, m);
      std::vector<double> pv;
      for (int iu = 1; iu <= m; ++iu)
        for (int iv = 1; iv <= m; ++iv) {
          double s = a * ((iu - 1.0) / (m - 1) - 0.5) * 2, t = a * ((iv - 1.0) / (m - 1) - 0.5) * 2;
          gp_XYZ d = n + x * s + y * t;
          gp_XYZ q = o + d * (R * r.uniform(0.995, 1.005) / d.Modulus());
          P(iu, iv) = gp_Pnt(q);
          put(pv, q);
        }
      Surf c;
      c.kind = 6;
      c.geom = new Geom_BezierSurface(P);
      finish(c, "\"k\":\"bez\",\"nu\":" + i(m) + ",\"nv\":" + i(m) + ",\"p\":" + nums(pv), nullptr);
      p.s2 = c;
      break;
    }
    case 3: {
      double R = L * 0.3, bc[4] = {0, 2 * M_PI, -L, L}, bp[4] = {-L, L, -L, L};
      p.s1 = cylinder(makeAx(o, n, x), R, bc);
      p.s2 = plane(makeAx(o + x * (R * (1 + pow(10.0, r.uniform(-9, -4)) * (r.next() % 2 ? 1 : -1))), x, n), bp);
      break;
    }
    case 4: {
      double R1 = L * 0.4, R2 = R1 * r.uniform(0.2, 0.5), bt[4] = {0, 2 * M_PI, 0, 2 * M_PI}, bp[4] = {-L, L, -L, L};
      p.s1 = torus(makeAx(o, n, x), R1, R2, bt);
      p.s2 = plane(makeAx(o + n * (R2 * (1 + (r.next() % 2 ? 0.0 : 1e-6))), n, x), bp);
      break;
    }
    case 6: {  // two planes crossing along a row of IntPolyh's sample nodes (vertex start points, "tangent zones")
      double a = (double)(1 + r.next() % 3), b = (double)(1 + r.next() % 3);
      double b1[4] = {-a, 2 * a, -b, 2 * b}, b2[4] = {-b, 2 * b, -a, 2 * a};
      p.s1 = plane(makeAx(o, n, x), b1);
      p.s2 = plane(makeAx(o, x, y), b2);
      break;
    }
    default: {
      double R = L * 0.4, bs[4] = {0, 2 * M_PI, -M_PI / 2, M_PI / 2};
      double R2 = R * r.uniform(0.5, 0.9);
      p.s1 = sphere(makeAx(o, n, x), R, bs);
      p.s2 = sphere(makeAx(o + n * (R - R2), x, n), R2, bs);
      break;
    }
  }
  if (r.next() % 2) std::swap(p.s1, p.s2);
  return p;
}
}  // namespace

int main(int argc, char **argv) {
  int arg = argc > 1 ? atoi(argv[1]) : 0;
  int per = argc > 2 ? atoi(argv[2]) : 0;
  // Parts 4 and 5 are parts 0 and 1 with another seed (the goldens stay under 10 MB each).
  const char *names[] = {"intss_prmprm", "intss_prmprm_q", "intss_prmprm_lst", "intss_prmprm_grid", "intss_prmprm_b",
                         "intss_prmprm_q2", "intss_prmprm_wlt", "intss_prmprm_tz"};
  int part = arg == 4 ? 0 : arg == 5 ? 1 : arg;
  oracle::Out out;
  out.begin(names[arg]);
  Rng r(0x9A9A9Aull + (uint64_t)arg * 104729);
  int nfam = part == 0 ? 8 : part == 1 ? 6 : part == 2 ? 8 : part == 6 ? 9 : part == 7 ? 7 : 2;
  if (!per) per = part == 0 ? 8 : part == 1 ? 7 : part == 2 ? 8 : part == 6 ? 6 : part == 7 ? 6 : 4;
  for (int fam = 0; fam < nfam; ++fam) {
    for (int c = 0; c < per; ++c) {
      Pair p;
      try {
        // Part 6: the quadric families, then three patch families (JoinWLines throws there: no cylinders).
        p = part == 7 ? pair7(r, fam) : part == 1 || (part == 6 && fam < 6) ? pair1(r, fam) : part == 3 ? pair3(r, fam) : pair0(r, part == 6 ? fam - 6 : fam);
      } catch (Standard_Failure &) { continue; }
      Params q = params(r);
      if (getenv("PRMPRM_TRACE")) { fprintf(stderr, "%d %d %d\n", part, fam, c); fflush(stderr); }
      if (part == 6) {
        out.case_(caseWlt(r, p, q));
      } else if (part == 2) {
        out.case_(c % 2 ? caseSt(r, p, q) : caseLst(r, p, q));
      } else {
        out.case_(caseCf(p, q, part == 1));
      }
    }
  }
  out.end();
}
