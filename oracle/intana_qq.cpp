// Goldens for IntAna_IntQuadQuad and IntAna_Curve: a cylinder or a cone against a quadric (plane, cylinder, cone,
// sphere), weighted toward tangencies (equal radii, internal/external touching), axes through apexes and poles.
//
// Result: done, guarded IdenticalElements, guarded NbCurve, guarded NbPnt, then for each curve i (1..nb):
//   IsOpen, guarded Domain (first, last), IsFirstOpen, IsLastOpen, the flags of the curve via
//   guarded Value at 5 parameters across the domain and one just outside, guarded Value at each of the 10
//   sincos-sensitive angles of dumpCurve inside the domain, guarded D1u at 3 parameters
//   (ok, P, and V when ok), guarded FindParameter of Value(t) at 2 parameters (count, values);
//   then for i in 1..nb+1: guarded HasPreviousCurve, guarded HasNextCurve, guarded PreviousCurve (index, opposite),
//   guarded NextCurve (index, opposite).
// First surface kinds: 0 cylinder, 1 cone. Quadric kinds as in intana_icq.cpp: 0 plane, 1 cylinder, 2 cone, 3 sphere.
#include "intana_common.hxx"
#include <ElSLib.hxx>
#include <IntAna_Curve.hxx>
#include <IntAna_IntQuadQuad.hxx>
#include <IntAna_Quadric.hxx>
#include <NCollection_List.hxx>

using namespace ia;

static void dumpCurve(V &o, IntAna_Curve c) {
  put(o, c.IsOpen() ? 1.0 : 0.0);
  double f = 0, l = 0;
  bool hasDom = true;
  try { c.Domain(f, l); } catch (const Standard_Failure &) { hasDom = false; }
  guarded(o, [&](V &x) { double a, b; c.Domain(a, b); put(x, a, b); });
  put(o, c.IsFirstOpen() ? 1.0 : 0.0);
  put(o, c.IsLastOpen() ? 1.0 : 0.0);
  if (!hasDom) return;
  const double ts[6] = {f, f + 0.25 * (l - f), f + 0.5 * (l - f), f + 0.75 * (l - f), l, l + 1e-3 * (1 + std::abs(l))};
  for (double t : ts) guarded(o, [&](V &x) { put(x, c.Value(t)); });
  // Angles where glibc's sincos and sin/cos differ (InternalUVValue calls sincos on theta and 2 theta).
  static const double sc[] = {0.46800651464815513, 0.52421466832561148, 1.8234198388525265, 1.7902839659624927, 1.0868350907699966,
                              2 * 0.46800651464815513, 2 * 0.52421466832561148, 2 * 1.8234198388525265, 2 * 1.7902839659624927, 2 * 1.0868350907699966};
  for (double t : sc)
    if (t >= f && t <= l) guarded(o, [&](V &x) { put(x, c.Value(t)); });
  for (double t : {ts[0], ts[2], ts[4]}) {
    guarded(o, [&](V &x) {
      gp_Pnt P;
      gp_Vec Vv;
      bool ok = c.D1u(t, P, Vv);
      put(x, ok ? 1.0 : 0.0);
      put(x, P);
      if (ok) put(x, Vv);
    });
  }
  for (double t : {ts[1], ts[3]}) {
    guarded(o, [&](V &x) {
      gp_Pnt P = c.Value(t);
      NCollection_List<double> L;
      c.FindParameter(P, L);
      put(x, (double)L.Size());
      for (NCollection_List<double>::Iterator it(L); it.More(); it.Next()) put(x, it.Value());
    });
  }
}

static void dumpQQ(V &o, const IntAna_IntQuadQuad &q) {
  put(o, q.IsDone() ? 1.0 : 0.0);
  guarded(o, [&](V &x) { put(x, q.IdenticalElements() ? 1.0 : 0.0); });
  int nb = 0;
  try { nb = q.NbCurve(); } catch (const Standard_Failure &) {}
  guarded(o, [&](V &x) { put(x, (double)q.NbCurve()); });
  guarded(o, [&](V &x) { put(x, (double)q.NbPnt()); });
  for (int i = 1; i <= nb; ++i) dumpCurve(o, q.Curve(i));
  for (int i = 1; i <= nb + 1; ++i) {
    guarded(o, [&](V &x) { put(x, q.HasPreviousCurve(i) ? 1.0 : 0.0); });
    guarded(o, [&](V &x) { put(x, q.HasNextCurve(i) ? 1.0 : 0.0); });
    guarded(o, [&](V &x) { bool op; int k = q.PreviousCurve(i, op); put(x, (double)k, op ? 1.0 : 0.0); });
    guarded(o, [&](V &x) { bool op; int k = q.NextCurve(i, op); put(x, (double)k, op ? 1.0 : 0.0); });
  }
}

int main() {
  gpo::Writer w("intana_qq");
  Rng r(0x1a7a9901);
  const int N = 260;
  for (int first = 0; first < 2; ++first) {
    for (int kind = 0; kind < 4; ++kind) {
      for (int i = 0; i < N; ++i) {
        gp_Ax3 a1 = frame(r);
        double R1 = rad(r);
        double ang1 = coneAng(r);
        gp_Cylinder cyl(a1, R1);
        gp_Cone cone(a1, ang1, r.next() % 3 == 0 ? 0.0 : R1);
        gp_Pnt base = first == 0 ? a1.Location() : cone.Apex();
        // second surface frame
        gp_Ax3 a2;
        double R2 = pick(r, {R1, R1, R1 * 0.5, R1 * 2, rad(r)});
        switch (r.next() % 6) {
          case 0: a2 = frame(r, gp_Pnt(base.XYZ() + r.uniform(-3, 3) * a1.Direction().XYZ()), tilt(r, a1.Direction(), pick(r, {M_PI / 2, M_PI / 3, 0.3, r.uniform(0.05, 3.1)}))); break;
          case 1: {
            double d = pick(r, {R1 + R2, std::abs(R1 - R2), R1, 0.5 * R1, r.uniform(0, 2 * R1)});
            a2 = frame(r, offsetNormal(r, gp_Pnt(base.XYZ() + r.uniform(-3, 3) * a1.Direction().XYZ()), a1.Direction(), d), tilt(r, a1.Direction(), pick(r, {M_PI / 2, 0.7, r.uniform(0.05, 3.1)})));
            break;
          }
          case 2: a2 = frame(r, base, dir(r)); break;
          case 3: a2 = frame(r, offsetNormal(r, base, a1.Direction(), pick(r, {R1, R1 * 0.5, 1e-9})), a1.Direction()); break;
          default: a2 = frame(r);
        }
        V a;
        put(a, (double)first);
        if (first == 0) putS(a, cyl); else putS(a, cone);
        put(a, (double)kind);
        IntAna_Quadric Q;
        switch (kind) {
          case 0: { gp_Pln p(a2); putS(a, p); Q = IntAna_Quadric(p); break; }
          case 1: { gp_Cylinder c(a2, R2); putS(a, c); Q = IntAna_Quadric(c); break; }
          case 2: { gp_Cone c(a2, coneAng(r), r.next() % 3 == 0 ? 0.0 : R2); putS(a, c); Q = IntAna_Quadric(c); break; }
          default: { gp_Sphere s(a2, pick(r, {R2, R1, R1 + R2})); putS(a, s); Q = IntAna_Quadric(s); }
        }
        double t = Precision::Confusion();
        static const char *names[2][4] = {{"cyl_pln", "cyl_cyl", "cyl_cone", "cyl_sph"}, {"cone_pln", "cone_cyl", "cone_cone", "cone_sph"}};
        w(names[first][kind], a, [&] {
          V o;
          IntAna_IntQuadQuad q;
          if (first == 0) q.Perform(cyl, Q, t); else q.Perform(cone, Q, t);
          dumpQQ(o, q);
          return o;
        });
      }
    }
  }
  return 0;
}
