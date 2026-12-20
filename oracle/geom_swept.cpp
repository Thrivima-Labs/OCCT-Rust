// Oracle for occt-geom: Geom_SurfaceOfLinearExtrusion, Geom_SurfaceOfRevolution, Geom_RectangularTrimmedSurface.
// Inputs per case: u, v, a gp_Trsf (gp_common layout), then the surface encoding (geom_swept_common.hxx).
#include "geom_swept_common.hxx"

using namespace gso;

static const int DN[][2] = {{1, 0}, {0, 1}, {1, 1}, {2, 0}, {0, 2}, {2, 1}, {1, 2}, {3, 0}, {0, 3}, {4, 0}, {0, 4}, {5, 2}};

static void cases(Writer &w, const std::string &name, const V &a) {
  auto surf = [a]() { Rd d{a}; d.i = 2 + 14; return buildSurface(d); };
  double u = a[0], v = a[1];
  Rd td{a};
  td.i = 2;
  // Rebuild the gp_Trsf from its flattened form through SetValues + scale (exact for the forms used here).
  auto trsf = [a]() {
    gp_Trsf t;
    double s = a[2];
    int form = (int)a[3];
    const double *m = &a[4];
    const double *l = &a[13];
    struct T { double scale; gp_TrsfForm shape; gp_Mat matrix; gp_XYZ loc; };
    T *r = reinterpret_cast<T *>(&t);
    r->scale = s; r->shape = (gp_TrsfForm)form;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r->matrix.SetValue(i + 1, j + 1, m[3 * i + j]);
    r->loc = gp_XYZ(l[0], l[1], l[2]);
    return t;
  };
  w(name + "_eval", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putD3(o, s, u, v);
    for (auto &k : DN) put(o, s->DN(u, v, k[0], k[1]));
    return o;
  });
  w(name + "_props", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putProps(o, s);
    put(o, s->UReversedParameter(u), s->VReversedParameter(v));
    return o;
  });
  w(name + "_iso", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putCurve(o, s->UIso(u));
    putCurve(o, s->VIso(v));
    return o;
  });
  w(name + "_rev", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    occ::handle<Geom_Surface> su = s->UReversed();
    occ::handle<Geom_Surface> sv = s->VReversed();
    for (auto &x : {su, sv}) {
      double u1, u2, v1, v2;
      x->Bounds(u1, u2, v1, v2);
      gp_Pnt p; gp_Vec du, dv;
      x->D1(u, v, p, du, dv);
      put(o, u1, u2, v1, v2, p, du, dv);
    }
    return o;
  });
  w(name + "_trsf", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    gp_Trsf t = trsf();
    V o;
    occ::handle<Geom_Surface> x = occ::down_cast<Geom_Surface>(s->Transformed(t));
    double u1, u2, v1, v2;
    x->Bounds(u1, u2, v1, v2);
    gp_Pnt p; gp_Vec du, dv;
    x->D1(u, v, p, du, dv);
    double tu = u, tv = v;
    s->TransformParameters(tu, tv, t);
    put(o, u1, u2, v1, v2, p, du, dv, tu, tv);
    putGTrsf2d(o, s->ParametricTransformation(t));
    return o;
  });
  w(name + "_dnbad", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    int nu = (int)(std::fabs(u) * 10) % 3 == 0 ? 0 : -1;
    return vals(s->DN(u, v, nu, 0));
  });
}

static double param(Rng &r) {
  switch (r.next() % 5) {
    case 0: return angle(r);
    case 1: { static const double s[] = {0.0, M_PI, -M_PI / 2, M_PI / 2, 2 * M_PI, 1e-12}; return s[r.next() % 6]; }
    default: return r.uniform(-4, 4);
  }
}

static void genRts(Rng &r, V &e) {
  double mode = (double)(r.next() % 3);
  double u1 = param(r), u2 = param(r), v1 = param(r), v2 = param(r);
  if (r.next() % 10 == 0) u2 = u1;
  put(e, 30.0, mode, u1, u2, v1, v2, (double)(r.next() % 2), (double)(r.next() % 2));
  switch (r.next() % 6) {
    case 0: { V ex; put(ex, 20.0, dir(r)); genCurve(r, ex); e.insert(e.end(), ex.begin(), ex.end()); break; }
    case 1: { V ex; put(ex, 21.0, ax1(r)); genCurve(r, ex); e.insert(e.end(), ex.begin(), ex.end()); break; }
    case 2: { // trimmed of trimmed
      put(e, 30.0, 0.0, param(r), param(r), param(r), param(r), 1.0, 1.0);
      genElementary(r, e);
      break;
    }
    default: genElementary(r, e);
  }
}

int main() {
  Writer w("geom_swept");
  Rng r(0x5EE7u);
  for (int n = 0; n < 400; ++n) {
    for (int kind = 0; kind < 4; ++kind) {
      V a;
      put(a, param(r), param(r), trsf(r));
      std::string name;
      if (kind == 0) { name = "ext"; put(a, 20.0, dir(r)); genCurve(r, a); }
      else if (kind == 1) { name = "rev"; put(a, 21.0, ax1(r)); genCurve(r, a); }
      else if (kind == 2) {
        name = "revpole";
        static const double vs[] = {0.0, M_PI, 2 * M_PI, -M_PI};
        if (r.next() % 2) a[1] = vs[r.next() % 4];
        genPoleRevolution(r, a);
      } else { name = "rts"; genRts(r, a); }
      cases(w, name, a);
    }
  }
  return 0;
}
