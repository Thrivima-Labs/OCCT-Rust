// IntPatch_SpecialPoints (OCCT 8.0.2): seam, pole and apex points of the walking lines.
//
// intss_model_sp > goldens/intss_model_sp.json
//
// Cases (every one carries the inputs the Rust test needs to make the same calls):
//   adjust   AdjustPointAndVertex
//   tancone  GetTangentToIntLineForCone (protected; reached through a derived class)
//   psph     ProcessSphere, pcone ProcessCone (protected)
//   cross    AddCrossUVIsoPoint
//   uviso    AddPointOnUorVIso
//   pole     AddSingularPole (sphere pole, cone apex; a cylinder throws Standard_TypeMismatch)
//   cont     ContinueAfterSpecialPoint
#include "intss_common.hxx"
#include <IntPatch_SpecialPoints.hxx>
#include <IntPatch_SpecPntType.hxx>
#include <math_Vector.hxx>

using namespace iss;

struct SP : IntPatch_SpecialPoints {
  using IntPatch_SpecialPoints::GetTangentToIntLineForCone;
  using IntPatch_SpecialPoints::ProcessCone;
  using IntPatch_SpecialPoints::ProcessSphere;
};

static std::string p2s(const IntSurf_PntOn2S &p) {
  double a, b, c, d;
  p.Parameters(a, b, c, d);
  const gp_Pnt &q = p.Value();
  return nums({q.X(), q.Y(), q.Z(), a, b, c, d});
}
static IntSurf_PntOn2S mk(const double v[7]) {
  IntSurf_PntOn2S p;
  p.SetValue(gp_Pnt(v[0], v[1], v[2]), v[3], v[4], v[5], v[6]);
  return p;
}
static std::string raw7(const double v[7]) { return nums({v[0], v[1], v[2], v[3], v[4], v[5], v[6]}); }

/// A random parameter, sometimes far outside a period.
static double rpar(Rng &r) { return r.next() % 3 == 0 ? r.uniform(-30, 30) : r.uniform(-1, 7); }

static void caseAdjust(Rng &r, oracle::Out &out, int id) {
  double ref[7], np[7], per[4];
  for (int k = 0; k < 7; ++k) { ref[k] = k < 3 ? r.uniform(-5, 5) : rpar(r); np[k] = k < 3 ? r.uniform(-5, 5) : rpar(r); }
  for (int k = 0; k < 4; ++k) {
    int m = (int)(r.next() % 4);
    per[k] = m == 0 ? 0.0 : m == 1 ? 2 * M_PI : m == 2 ? M_PI : r.uniform(0.5, 10);
  }
  IntSurf_PntOn2S n = mk(np);
  IntPatch_SpecialPoints::AdjustPointAndVertex(mk(ref), per, n);
  out.case_("{\"op\":\"adjust\",\"id\":" + i(id) + ",\"in\":{\"ref\":" + raw7(ref) + ",\"np\":" + raw7(np) + ",\"per\":" + nums({per[0], per[1], per[2], per[3]}) + "},\"out\":" + p2s(n) + "}");
}

static void caseTanCone(Rng &r, oracle::Out &out, int id) {
  double ang = r.next() % 5 == 0 ? M_PI / 4 : r.uniform(0.05, 1.5);
  double n[3];
  int m = (int)(r.next() % 5);
  if (m == 0) {  // A == 0: nz / tan(a) == nx
    double nz = r.uniform(-1, 1), nx = nz / std::tan(ang), ny = r.next() % 3 == 0 ? 0.0 : r.uniform(-1, 1);
    double l = std::sqrt(nx * nx + ny * ny + nz * nz);
    n[0] = nx / l; n[1] = ny / l; n[2] = nz / l;
    n[0] = n[2] / std::tan(ang);  // keep A exactly 0 after the normalisation where possible
  } else if (m == 1) {  // discriminant 0: |nz| == sin(a)
    double nz = std::sin(ang) * (r.next() % 2 ? 1 : -1), rest = std::sqrt(1 - nz * nz), t = r.uniform(0, 2 * M_PI);
    n[0] = rest * std::cos(t); n[1] = rest * std::sin(t); n[2] = nz;
  } else {
    gp_Vec v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
    if (v.Magnitude() < 0.1) v.SetZ(1);
    v.Normalize();
    n[0] = v.X(); n[1] = v.Y(); n[2] = v.Z();
  }
  gp_XYZ res[2];
  int nb = SP::GetTangentToIntLineForCone(ang, gp_XYZ(n[0], n[1], n[2]), res);
  std::vector<double> o;
  for (int k = 0; k < nb; ++k) put(o, res[k]);
  out.case_("{\"op\":\"tancone\",\"id\":" + i(id) + ",\"in\":{\"ang\":" + num(ang) + ",\"n\":" + nums({n[0], n[1], n[2]}) + "},\"out\":{\"nb\":" + i(nb) + ",\"r\":" + nums(o) + "}}");
}

static void randomD(Rng &r, double d[3], int mode) {
  for (int k = 0; k < 3; ++k) d[k] = r.uniform(-3, 3);
  if (mode == 1) d[2] = r.uniform(-1e-10, 1e-10);
  if (mode == 2) d[2] = 0.0;
}

static void caseProcess(Rng &r, oracle::Out &out, int id, bool sphere) {
  double iso[7], du[3], dv[3];
  for (int k = 0; k < 7; ++k) iso[k] = k < 3 ? r.uniform(-5, 5) : rpar(r);
  int mode = (int)(r.next() % 4);
  randomD(r, du, mode == 3 ? 0 : mode);
  randomD(r, dv, mode == 3 ? 0 : mode);
  if (mode == 3) for (int k = 0; k < 3; ++k) dv[k] = du[k] * 2;  // parallel: no tangent plane
  bool rev = r.next() % 2;
  double uq = r.uniform(-1, 7);
  bool isIso = false;
  std::string in = "{\"iso\":" + raw7(iso) + ",\"du\":" + nums({du[0], du[1], du[2]}) + ",\"dv\":" + nums({dv[0], dv[1], dv[2]}) + ",\"rev\":" + b(rev);
  if (sphere) {
    double vq = r.next() % 2 ? M_PI / 2 : -M_PI / 2;
    SP::ProcessSphere(mk(iso), gp_Vec(du[0], du[1], du[2]), gp_Vec(dv[0], dv[1], dv[2]), rev, vq, uq, isIso);
    in += ",\"vq\":" + num(vq);
  } else {
    double ang = r.uniform(0.05, 1.5);
    gp_Cone co(gp::XOY(), ang, r.uniform(0, 3));
    in += ",\"ang\":" + num(ang) + ",\"r\":" + num(co.RefRadius()) + ",\"uq\":" + num(uq);
    SP::ProcessCone(mk(iso), gp_Vec(du[0], du[1], du[2]), gp_Vec(dv[0], dv[1], dv[2]), co, rev, uq, isIso);
  }
  out.case_("{\"op\":\"" + std::string(sphere ? "psph" : "pcone") + "\",\"id\":" + i(id) + ",\"in\":" + in + "},\"out\":{\"u\":" + num(uq) + ",\"iso\":" + b(isIso) + "}}");
}

/// A surface for the "other" (parametric) side and a parameter pair inside it.
static Surf otherSurf(Rng &r, double &us, double &vs) {
  static const int kinds[] = {0, 1, 3, 4, 5, 5, 6};
  Surf s = randomSurf(r, kinds[r.next() % 7], r.next() % 2);
  double u0 = s.adaptor->FirstUParameter(), u1 = s.adaptor->LastUParameter(), v0 = s.adaptor->FirstVParameter(), v1 = s.adaptor->LastVParameter();
  if (Precision::IsInfinite(u0)) u0 = -5;
  if (Precision::IsInfinite(u1)) u1 = 5;
  if (Precision::IsInfinite(v0)) v0 = -5;
  if (Precision::IsInfinite(v1)) v1 = 5;
  us = u0 + (u1 - u0) * r.uniform(0.1, 0.9);
  vs = v0 + (v1 - v0) * r.uniform(0.1, 0.9);
  return s;
}

/// A quadric of `kind` (0 plane .. 4 torus) placed so that its point (0, 0) is `target`.
static Surf quadricAt(Rng &r, int kind, const gp_Pnt &target, const double *bnd) {
  AxIn a = randomAx(r);
  gp_Dir X = a.ax3().XDirection();
  double R = r.uniform(0.5, 6), R2 = R * r.uniform(0.1, 0.9), ang = r.uniform(0.1, 1.3), r0 = 0;
  if (kind == 1 || kind == 2 || kind == 3) r0 = R;
  if (kind == 4) r0 = R + R2;
  for (int k = 0; k < 3; ++k) a.p[k] = target.Coord(k + 1) - r0 * X.Coord(k + 1);
  switch (kind) {
    case 0: return plane(a, bnd);
    case 1: return cylinder(a, R, bnd);
    case 2: return cone(a, ang, R, bnd);
    case 3: return sphere(a, R, bnd);
    default: return torus(a, R, R2, bnd);
  }
}

static void caseCross(Rng &r, oracle::Out &out, int id) {
  double us, vs;
  Surf p = otherSurf(r, us, vs);
  gp_Pnt T = p.adaptor->Value(us, vs);
  if (r.next() % 4 == 0) T.Translate(gp_Vec(r.uniform(-0.01, 0.01), r.uniform(-0.01, 0.01), r.uniform(-0.01, 0.01)));
  Surf q = quadricAt(r, 1 + (int)(r.next() % 4), T, nullptr);
  bool rev = r.next() % 2;
  double ref[7] = {T.X(), T.Y(), T.Z(), 0, 0, 0, 0};
  double pu = us + r.uniform(-0.05, 0.05), pv = vs + r.uniform(-0.05, 0.05);
  double qu = rpar(r), qv = r.uniform(-1, 1);
  if (rev) { ref[3] = pu; ref[4] = pv; ref[5] = qu; ref[6] = qv; } else { ref[3] = qu; ref[4] = qv; ref[5] = pu; ref[6] = pv; }
  double tol = std::pow(10.0, r.uniform(-8, -1));
  IntSurf_PntOn2S added;
  std::string o;
  try {
    bool ok = IntPatch_SpecialPoints::AddCrossUVIsoPoint(q.adaptor, p.adaptor, mk(ref), tol, added, rev);
    o = ok ? "{\"ok\":1,\"pt\":" + p2s(added) + "}" : std::string("{\"ok\":0}");
  } catch (Standard_Failure &) { o = "{\"e\":1}"; }
  out.case_("{\"op\":\"cross\",\"id\":" + i(id) + ",\"in\":{\"q\":" + q.json + ",\"p\":" + p.json + ",\"ref\":" + raw7(ref) + ",\"tol\":" + num(tol) + ",\"rev\":" + b(rev) + "},\"out\":" + o + "}");
}

static void caseUVIso(Rng &r, oracle::Out &out, int id) {
  int qk = 1 + (int)(r.next() % 3);  // cylinder, cone, sphere
  AxIn a = randomAx(r);
  double R = r.uniform(0.5, 6), ang = r.uniform(0.1, 1.3);
  Surf q = qk == 1 ? cylinder(a, R, nullptr) : qk == 2 ? cone(a, ang, R, nullptr) : sphere(a, R, nullptr);
  bool isU = r.next() % 3 != 0;
  double iso = isU ? (r.next() % 2 ? 0.0 : 2 * M_PI) : (qk == 3 ? r.uniform(-1.2, 1.2) : r.uniform(-3, 3));
  double free = isU ? (qk == 3 ? r.uniform(-1.2, 1.2) : r.uniform(-3, 3)) : r.uniform(0, 2 * M_PI);
  gp_Pnt T = isU ? q.adaptor->Value(iso, free) : q.adaptor->Value(free, iso);
  // The other surface through T: a plane (point (0, 0) at T) or a quadric with its point (0, 0) at T.
  Surf p = quadricAt(r, r.next() % 2 ? 0 : 1 + (int)(r.next() % 4), T, nullptr);
  bool rev = r.next() % 2;
  double nz = r.next() % 4 == 0 ? 0.0 : 0.05;
  double init[3] = {r.uniform(-nz, nz), r.uniform(-nz, nz), free + r.uniform(-nz, nz)};
  double tl = std::pow(10.0, r.uniform(-10, -5));
  double inf[3] = {-10, -10, isU ? (qk == 3 ? -M_PI / 2 : -20) : -1.0}, sup[3] = {10, 10, isU ? (qk == 3 ? M_PI / 2 : 20) : 2 * M_PI + 1};
  if (p.kind != 0) { inf[0] = -1; sup[0] = 2 * M_PI + 1; }
  double ref[7] = {T.X(), T.Y(), T.Z(), 0, 0, 0, 0};
  double qu = isU ? iso : free, qv = isU ? free : iso;
  if (rev) { ref[3] = 0; ref[4] = 0; ref[5] = qu; ref[6] = qv; } else { ref[3] = qu; ref[4] = qv; ref[5] = 0; ref[6] = 0; }
  math_Vector tol(1, 3), x0(1, 3), lo(1, 3), hi(1, 3);
  for (int k = 0; k < 3; ++k) { tol(k + 1) = tl; x0(k + 1) = init[k]; lo(k + 1) = inf[k]; hi(k + 1) = sup[k]; }
  IntSurf_PntOn2S added;
  std::string o;
  try {
    bool ok = IntPatch_SpecialPoints::AddPointOnUorVIso(q.adaptor, p.adaptor, mk(ref), isU, iso, tol, x0, lo, hi, added, rev);
    o = ok ? "{\"ok\":1,\"pt\":" + p2s(added) + "}" : std::string("{\"ok\":0}");
  } catch (Standard_Failure &) { o = "{\"e\":1}"; }
  out.case_("{\"op\":\"uviso\",\"id\":" + i(id) + ",\"in\":{\"q\":" + q.json + ",\"p\":" + p.json + ",\"ref\":" + raw7(ref) + ",\"u\":" + b(isU) + ",\"iso\":" + num(iso) +
            ",\"tol\":" + num(tl) + ",\"x0\":" + nums({init[0], init[1], init[2]}) + ",\"lo\":" + nums({inf[0], inf[1], inf[2]}) + ",\"hi\":" + nums({sup[0], sup[1], sup[2]}) + ",\"rev\":" + b(rev) + "},\"out\":" + o + "}");
}

static void casePole(Rng &r, oracle::Out &out, int id) {
  double us, vs;
  Surf p = otherSurf(r, us, vs);
  gp_Pnt T = p.adaptor->Value(us, vs);
  AxIn a = randomAx(r);
  gp_Dir Z = a.ax3().Direction();
  int qk = r.next() % 10 == 0 ? 1 : r.next() % 2 ? 2 : 3;
  double R = r.next() % 3 == 0 ? 0.0 : r.uniform(0.5, 5), ang = r.uniform(0.1, 1.3);
  bool north = r.next() % 2;
  double off = qk == 3 ? (north ? -R : R) : qk == 2 ? R / std::tan(ang) : 0.0;
  if (qk == 3 && R == 0) R = 1, off = north ? -1 : 1;
  double jit = r.next() % 4 == 0 ? r.uniform(-1e-3, 1e-3) : 0.0;
  for (int k = 0; k < 3; ++k) a.p[k] = T.Coord(k + 1) + off * Z.Coord(k + 1) + jit;
  Surf q = qk == 1 ? cylinder(a, R + 1, nullptr) : qk == 2 ? cone(a, ang, R, nullptr) : sphere(a, R, nullptr);
  bool rev = r.next() % 2, check = r.next() % 2;
  double vq = qk == 3 ? (north ? 1.0 : -1.0) * r.uniform(1.4, 1.5707963) : r.uniform(-3, 3);
  double uq = r.uniform(0, 2 * M_PI);
  double pu = us + (r.next() % 3 ? 0.0 : r.uniform(-0.02, 0.02)), pv = vs + (r.next() % 3 ? 0.0 : r.uniform(-0.02, 0.02));
  double tol = std::pow(10.0, r.uniform(-7, -2));
  double vp[3] = {T.X() + r.uniform(-1e-4, 1e-4), T.Y(), T.Z()};
  if (r.next() % 2) vp[0] = T.X();
  double prm[4];
  if (rev) { prm[0] = pu; prm[1] = pv; prm[2] = uq; prm[3] = vq; } else { prm[0] = uq; prm[1] = vq; prm[2] = pu; prm[3] = pv; }
  IntPatch_Point V;
  V.SetValue(gp_Pnt(vp[0], vp[1], vp[2]), tol, false);
  V.SetParameters(prm[0], prm[1], prm[2], prm[3]);
  double iso[7];
  for (int k = 0; k < 7; ++k) iso[k] = k < 3 ? r.uniform(-5, 5) : rpar(r);
  IntSurf_PntOn2S added;
  std::string o;
  try {
    bool ok = IntPatch_SpecialPoints::AddSingularPole(q.adaptor, p.adaptor, mk(iso), V, added, rev, check);
    o = "{\"ok\":" + b(ok) + (ok ? ",\"pt\":" + p2s(added) : std::string()) + ",\"v\":" + p2s(V.PntOn2S()) + "}";
  } catch (Standard_Failure &) { o = "{\"e\":1}"; }
  out.case_("{\"op\":\"pole\",\"id\":" + i(id) + ",\"in\":{\"q\":" + q.json + ",\"p\":" + p.json + ",\"iso\":" + raw7(iso) + ",\"vp\":" + nums({vp[0], vp[1], vp[2]}) +
            ",\"tol\":" + num(tol) + ",\"prm\":" + nums({prm[0], prm[1], prm[2], prm[3]}) + ",\"rev\":" + b(rev) + ",\"check\":" + b(check) + "},\"out\":" + o + "}");
}

static void caseCont(Rng &r, oracle::Out &out, int id) {
  double us, vs;
  Surf p = otherSurf(r, us, vs);
  gp_Pnt T = p.adaptor->Value(us, vs);
  int qk = 1 + (int)(r.next() % 4);
  Surf q = quadricAt(r, qk, T, nullptr);
  bool rev = r.next() % 2;
  int type = (int)(r.next() % 6);
  if (r.next() % 3 == 0) type = 5;
  double ref[7], np[7];
  double qp[2] = {rpar(r), r.uniform(-1.5, 1.5)};
  double pp[2] = {us, vs};
  ref[0] = T.X(); ref[1] = T.Y(); ref[2] = T.Z();
  double prm[4];
  if (rev) { prm[0] = pp[0]; prm[1] = pp[1]; prm[2] = qp[0]; prm[3] = qp[1]; } else { prm[0] = qp[0]; prm[1] = qp[1]; prm[2] = pp[0]; prm[3] = pp[1]; }
  for (int k = 0; k < 4; ++k) ref[3 + k] = prm[k];
  int same = (int)(r.next() % 5);
  for (int k = 0; k < 7; ++k) np[k] = ref[k];
  if (same != 0) {
    np[0] += r.uniform(-0.1, 0.1);
    for (int k = 3; k < 7; ++k) np[k] += r.next() % 3 == 0 ? r.uniform(-10, 10) : r.uniform(-0.1, 0.1);
  }
  double tol2d = r.next() % 3 == 0 ? -1.0 : std::pow(10.0, r.uniform(-9, -1));
  IntSurf_PntOn2S n = mk(np);
  std::string o;
  try {
    bool ok = IntPatch_SpecialPoints::ContinueAfterSpecialPoint(q.adaptor, p.adaptor, mk(ref), (IntPatch_SpecPntType)type, tol2d, n, rev);
    o = "{\"ok\":" + b(ok) + ",\"pt\":" + p2s(n) + "}";
  } catch (Standard_Failure &) { o = "{\"e\":1}"; }
  out.case_("{\"op\":\"cont\",\"id\":" + i(id) + ",\"in\":{\"q\":" + q.json + ",\"p\":" + p.json + ",\"ref\":" + raw7(ref) + ",\"np\":" + raw7(np) + ",\"type\":" + i(type) +
            ",\"tol2d\":" + num(tol2d) + ",\"rev\":" + b(rev) + "},\"out\":" + o + "}");
}

int main() {
  oracle::Out out;
  out.begin("intss_model_sp");
  Rng r(0x1257A11DA7Dull);
  int id = 0;
  for (int k = 0; k < 600; ++k) caseAdjust(r, out, id++);
  for (int k = 0; k < 600; ++k) caseTanCone(r, out, id++);
  for (int k = 0; k < 500; ++k) caseProcess(r, out, id++, true);
  for (int k = 0; k < 500; ++k) caseProcess(r, out, id++, false);
  for (int k = 0; k < 600; ++k) caseCross(r, out, id++);
  for (int k = 0; k < 600; ++k) caseUVIso(r, out, id++);
  for (int k = 0; k < 800; ++k) casePole(r, out, id++);
  for (int k = 0; k < 600; ++k) caseCont(r, out, id++);
  out.end();
  return 0;
}
