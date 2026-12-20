// Goldens for IntAna_IntConicQuad (every overload), IntAna_Int3Pln, IntAna_IntLinTorus and IntAna_Quadric,
// weighted toward lines and conics tangent to, lying in, or parallel to the quadric.
//
// IntConicQuad result: done, guarded IsInQuadric, guarded IsParallel, guarded NbPoints, then for n in 1..nb+1
//   guarded Point(n), guarded ParamOnConic(n)  (nb = 0 when NbPoints threw).
// Quadric kinds: 0 plane, 1 cylinder, 2 cone, 3 sphere (then the surface layout).
#include "intana_common.hxx"
#include <ElSLib.hxx>
#include <IntAna_Int3Pln.hxx>
#include <IntAna_IntConicQuad.hxx>
#include <IntAna_IntLinTorus.hxx>
#include <IntAna_Quadric.hxx>

using namespace ia;

static void dumpICQ(V &o, const IntAna_IntConicQuad &q) {
  put(o, q.IsDone() ? 1.0 : 0.0);
  guarded(o, [&](V &x) { put(x, q.IsInQuadric() ? 1.0 : 0.0); });
  guarded(o, [&](V &x) { put(x, q.IsParallel() ? 1.0 : 0.0); });
  int nb = 0;
  try { nb = q.NbPoints(); } catch (const Standard_Failure &) { nb = 0; }
  guarded(o, [&](V &x) { put(x, (double)q.NbPoints()); });
  for (int n = 1; n <= nb + 1; ++n) {
    guarded(o, [&](V &x) { put(x, q.Point(n)); });
    guarded(o, [&](V &x) { put(x, q.ParamOnConic(n)); });
  }
}

/// A quadric of a random kind near (or through) the given point, axis along d.
struct Quad {
  int kind;
  gp_Pln pln;
  gp_Cylinder cyl;
  gp_Cone cone;
  gp_Sphere sph;
  void desc(V &v) const {
    put(v, (double)kind);
    switch (kind) {
      case 0: putS(v, pln); break;
      case 1: putS(v, cyl); break;
      case 2: putS(v, cone); break;
      default: putS(v, sph);
    }
  }
  IntAna_Quadric make() const {
    switch (kind) {
      case 0: return IntAna_Quadric(pln);
      case 1: return IntAna_Quadric(cyl);
      case 2: return IntAna_Quadric(cone);
      default: return IntAna_Quadric(sph);
    }
  }
};
static Quad quad(Rng &r) {
  Quad q;
  q.kind = (int)(r.next() % 4);
  gp_Ax3 a = frame(r);
  q.pln = gp_Pln(a);
  q.cyl = gp_Cylinder(a, rad(r));
  q.cone = gp_Cone(a, coneAng(r), r.next() % 3 == 0 ? 0.0 : rad(r));
  q.sph = gp_Sphere(a, rad(r));
  return q;
}
/// A point on the quadric (or near it) and the surface's axis.
static gp_Pnt onQuad(Rng &r, const Quad &q, double off) {
  double u = r.uniform(0, 2 * M_PI), v = r.uniform(-5, 5);
  gp_Pnt p;
  switch (q.kind) {
    case 0: p = ElSLib::Value(u * 3, v, q.pln); break;
    case 1: p = ElSLib::Value(u, v, q.cyl); break;
    case 2: p = r.next() % 4 == 0 ? q.cone.Apex() : ElSLib::Value(u, v, q.cone); break;
    default: p = ElSLib::Value(u, r.uniform(-M_PI / 2, M_PI / 2), q.sph);
  }
  return gp_Pnt(p.XYZ() + off * dir(r).XYZ());
}
static gp_Dir axisOf(const Quad &q) {
  switch (q.kind) {
    case 0: return q.pln.Axis().Direction();
    case 1: return q.cyl.Axis().Direction();
    case 2: return q.cone.Axis().Direction();
    default: return q.sph.Position().Direction();
  }
}
static gp_Ax2 conicFrame(Rng &r, const Quad &q, const gp_Pnt &c) {
  switch (r.next() % 4) {
    case 0: { gp_Ax3 f = frame(r, c, axisOf(q)); return f.Ax2(); }
    case 1: { gp_Ax3 f = frame(r, c, tilt(r, axisOf(q), smallAng(r))); return f.Ax2(); }
    default: { gp_Ax3 f = frame(r, c, dir(r)); return f.Ax2(); }
  }
}

int main() {
  gpo::Writer w("intana_icq");
  Rng r(0x1a7a1c01);
  const int N = 600;

  // ---- conics against quadrics ------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    Quad q = quad(r);
    // line
    {
      gp_Pnt p = onQuad(r, q, pick(r, {0.0, 0.0, 1e-9, r.uniform(-3, 3)}));
      gp_Dir d;
      switch (r.next() % 4) {
        case 0: d = axisOf(q); break;
        case 1: d = tilt(r, axisOf(q), r.next() % 2 ? smallAng(r) : M_PI / 2 - smallAng(r)); break;
        case 2: d = (q.kind == 2 && p.Distance(q.cone.Apex()) > 1e-6) ? gp_Dir(gp_Vec(q.cone.Apex(), p)) : dir(r); break;
        default: d = dir(r);
      }
      gp_Lin l(p, d);
      V a; putS(a, l); q.desc(a);
      w("lin_quad", a, [&] { V o; IntAna_IntConicQuad c; c.Perform(l, q.make()); dumpICQ(o, c); return o; });
    }
    // circle: centred on the axis (coaxial), on the surface, or random
    {
      gp_Pnt c = r.next() % 2 ? gp_Pnt(q.pln.Location().XYZ() + r.uniform(-5, 5) * axisOf(q).XYZ()) : onQuad(r, q, 0.0);
      gp_Ax2 ax = conicFrame(r, q, c);
      double R = pick(r, {q.cyl.Radius(), q.sph.Radius(), rad(r), rad(r)});
      gp_Circ ci(ax, R);
      V a; putS(a, ci); q.desc(a);
      w("circ_quad", a, [&] { V o; IntAna_IntConicQuad c2; c2.Perform(ci, q.make()); dumpICQ(o, c2); return o; });
      double R2 = rad(r), R1 = R2 * pick(r, {1.0, 1.5, 3.0, 1.0 + 1e-12});
      gp_Elips el(ax, R1, R2);
      V b; putS(b, el); q.desc(b);
      w("elips_quad", b, [&] { V o; IntAna_IntConicQuad c2; c2.Perform(el, q.make()); dumpICQ(o, c2); return o; });
      gp_Parab pb(ax, pick(r, {rad(r), 1.0, 1e-3}));
      V d; putS(d, pb); q.desc(d);
      w("parab_quad", d, [&] { V o; IntAna_IntConicQuad c2; c2.Perform(pb, q.make()); dumpICQ(o, c2); return o; });
      gp_Hypr hy(ax, rad(r), rad(r));
      V e; putS(e, hy); q.desc(e);
      w("hypr_quad", e, [&] { V o; IntAna_IntConicQuad c2; c2.Perform(hy, q.make()); dumpICQ(o, c2); return o; });
    }
  }

  // ---- conics against planes with tolerances ----------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 ap = frame(r);
    gp_Pln p(ap);
    double ta = tolang(r), t = tol(r);
    // line
    {
      gp_Dir d;
      switch (r.next() % 4) {
        case 0: d = tilt(r, ap.XDirection(), pick(r, {0.0, ta * 0.5, ta * 0.99, ta * 1.01, ta * 2, 1e-12})); break;
        case 1: d = ap.XDirection(); break;
        default: d = dir(r);
      }
      double off = pick(r, {0.0, t * 0.5, ta * 0.5, 1e-12, r.uniform(-10, 10)});
      gp_Pnt o(ap.Location().XYZ() + r.uniform(-5, 5) * ap.XDirection().XYZ() + off * ap.Direction().XYZ());
      gp_Lin l(o, d);
      double len = pick(r, {0.0, 0.0, 1.0, 100.0, 1e4});
      V a; putS(a, l); putS(a, p); put(a, ta, t, len);
      w("lin_pln", a, [&] { V out; IntAna_IntConicQuad c; c.Perform(l, p, ta, t, len); dumpICQ(out, c); return out; });
    }
    // circle
    {
      double R = rad(r);
      gp_Dir n;
      switch (r.next() % 4) {
        case 0: n = tilt(r, ap.Direction(), smallAng(r)); break;
        case 1: n = r.next() % 2 ? ap.Direction() : ap.Direction().Reversed(); break;
        case 2: n = tilt(r, ap.XDirection(), smallAng(r)); break;
        default: n = dir(r);
      }
      double off = pick(r, {0.0, t * 0.5, R, R * (1 + 1e-14), R * 0.5, r.uniform(-2 * R, 2 * R)});
      gp_Pnt c(ap.Location().XYZ() + off * ap.Direction().XYZ() + r.uniform(-3, 3) * ap.XDirection().XYZ());
      gp_Circ ci(frame(r, c, n).Ax2(), R);
      V a; putS(a, ci); putS(a, p); put(a, ta, t);
      w("circ_pln", a, [&] { V out; IntAna_IntConicQuad q; q.Perform(ci, p, ta, t); dumpICQ(out, q); return out; });
      gp_Elips el(frame(r, c, n).Ax2(), R * 2, R);
      V b; putS(b, el); putS(b, p); put(b, ta, t);
      w("elips_pln", b, [&] { V out; IntAna_IntConicQuad q; q.Perform(el, p, ta, t); dumpICQ(out, q); return out; });
      gp_Parab pb(frame(r, c, n).Ax2(), R);
      V d; putS(d, pb); putS(d, p); put(d, ta);
      w("parab_pln", d, [&] { V out; IntAna_IntConicQuad q; q.Perform(pb, p, ta); dumpICQ(out, q); return out; });
      gp_Hypr hy(frame(r, c, n).Ax2(), R, rad(r));
      V e; putS(e, hy); putS(e, p); put(e, ta);
      w("hypr_pln", e, [&] { V out; IntAna_IntConicQuad q; q.Perform(hy, p, ta); dumpICQ(out, q); return out; });
    }
  }

  // ---- Int3Pln ----------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 a1 = frame(r);
    gp_Pln p1(a1);
    gp_Pln p2(frame(r, pnt(r), r.next() % 4 == 0 ? tilt(r, a1.Direction(), smallAng(r)) : dir(r)));
    gp_Dir n3;
    switch (r.next() % 3) {
      case 0: { gp_XYZ s = a1.Direction().XYZ() + p2.Axis().Direction().XYZ(); n3 = s.Modulus() < 1e-3 ? dir(r) : tilt(r, gp_Dir(s), smallAng(r)); break; }
      default: n3 = dir(r);
    }
    gp_Pln p3(frame(r, pnt(r), n3));
    V a; putS(a, p1); putS(a, p2); putS(a, p3);
    w("int3pln", a, [&] {
      V o;
      IntAna_Int3Pln t(p1, p2, p3);
      put(o, t.IsDone() ? 1.0 : 0.0);
      guarded(o, [&](V &x) { put(x, t.IsEmpty() ? 1.0 : 0.0); });
      guarded(o, [&](V &x) { put(x, t.Value()); });
      return o;
    });
  }

  // ---- IntLinTorus ------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Ax3 at = frame(r);
    double Rm = rad(r), rm = pick(r, {Rm * 0.25, Rm * 0.5, r.uniform(0.01, 0.99) * Rm, Rm * 1.5});
    gp_Torus tor(at, Rm, rm);
    gp_Pnt o;
    gp_Dir d;
    switch (r.next() % 5) {
      case 0: o = gp_Pnt(at.Location().XYZ() + r.uniform(-2, 2) * rm * at.Direction().XYZ()); d = at.Direction(); break;  // along the axis
      case 1: o = gp_Pnt(at.Location().XYZ() + pick(r, {0.0, rm, -rm, rm * 0.5}) * at.Direction().XYZ()); d = frame(r, o, at.Direction()).XDirection(); break;  // through the centre, normal
      case 2: o = gp_Pnt(at.Location().XYZ() + (Rm + pick(r, {rm, -rm})) * at.XDirection().XYZ()); d = at.Direction(); break;  // tangent along the axis
      case 3: o = ElSLib::Value(r.uniform(0, 6.3), r.uniform(0, 6.3), tor); d = dir(r); break;
      default: o = pnt(r); d = dir(r);
    }
    gp_Lin l(o, d);
    V a; putS(a, l); putS(a, tor);
    w("lin_tor", a, [&] {
      V out;
      IntAna_IntLinTorus t(l, tor);
      put(out, t.IsDone() ? 1.0 : 0.0);
      int nb = 0;
      try { nb = t.NbPoints(); } catch (const Standard_Failure &) {}
      guarded(out, [&](V &x) { put(x, (double)t.NbPoints()); });
      for (int n = 1; n <= nb + 1; ++n) {
        guarded(out, [&](V &x) { put(x, t.Value(n)); });
        guarded(out, [&](V &x) { put(x, t.ParamOnLine(n)); });
        guarded(out, [&](V &x) { double u, v; t.ParamOnTorus(n, u, v); put(x, u, v); });
      }
      return out;
    });
  }

  // ---- Quadric ----------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    Quad q = quad(r);
    gp_Ax3 ax = r.next() % 4 == 0 ? gp_Ax3() : frame(r);
    V a; q.desc(a); putS(a, gp_Pln(ax));
    w("quadric", a, [&] {
      V o;
      IntAna_Quadric Q = q.make();
      double c[10];
      Q.Coefficients(c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8], c[9]);
      for (double x : c) put(o, x);
      const NCollection_List<gp_Pnt> &sp = Q.SpecialPoints();
      put(o, (double)sp.Size());
      for (NCollection_List<gp_Pnt>::Iterator it(sp); it.More(); it.Next()) put(o, it.Value());
      Q.NewCoefficients(c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8], c[9], ax);
      for (double x : c) put(o, x);
      return o;
    });
  }
  return 0;
}
