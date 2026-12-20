// Oracle for occt-geom elementary surfaces (Geom_Plane, Cylindrical, Conical, Spherical, Toroidal): evaluation
// (D0..D3, DN), properties, iso curves, U/V reversal, transformation, parametric transformation, constructor checks.
// Inputs per case: u, v, a gp_Trsf (gp_common layout), then the surface encoding (geom_swept_common.hxx, shared
// with oracle/geom_swept.cpp).
#include "geom_swept_common.hxx"
#include <cmath>

using namespace gso;

static const int DN[][2] = {{1, 0}, {0, 1}, {1, 1}, {2, 0}, {0, 2}, {2, 1}, {1, 2}, {3, 0}, {0, 3}, {4, 0}, {0, 4}, {5, 2}};

static gp_Trsf trsfAt(const V &a) {
  gp_Trsf t;
  struct T { double scale; gp_TrsfForm shape; gp_Mat matrix; gp_XYZ loc; };
  T *r = reinterpret_cast<T *>(&t);
  r->scale = a[2]; r->shape = (gp_TrsfForm)(int)a[3];
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r->matrix.SetValue(i + 1, j + 1, a[4 + 3 * i + j]);
  r->loc = gp_XYZ(a[13], a[14], a[15]);
  return t;
}

static void cases(Writer &w, const V &a) {
  auto surf = [a]() { Rd d{a}; d.i = 16; return buildSurface(d); };
  double u = a[0], v = a[1];
  w("eval", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    put(o, s->Value(u, v));
    gp_Pnt p; gp_Vec du, dv, duu, dvv, duv;
    s->D1(u, v, p, du, dv); put(o, p, du, dv);
    s->D2(u, v, p, du, dv, duu, dvv, duv); put(o, p, du, dv, duu, dvv, duv);
    putD3(o, s, u, v);
    for (auto &k : DN) put(o, s->DN(u, v, k[0], k[1]));
    return o;
  });
  w("props", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putProps(o, s);
    put(o, s->UReversedParameter(u), s->VReversedParameter(v));
    for (int n = 0; n < 4; ++n) put(o, (double)s->IsCNu(n), (double)s->IsCNv(n));
    return o;
  });
  w("iso", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putCurve(o, s->UIso(u));
    putCurve(o, s->VIso(v));
    return o;
  });
  w("rev", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    for (auto &x : {s->UReversed(), s->VReversed()}) {
      double u1, u2, v1, v2;
      x->Bounds(u1, u2, v1, v2);
      double ru = s->UReversedParameter(u), rv = s->VReversedParameter(v);
      put(o, u1, u2, v1, v2);
      putD3(o, x, ru, v);
      putD3(o, x, u, rv);
    }
    return o;
  });
  w("trsf", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    gp_Trsf t = trsfAt(a);
    V o;
    occ::handle<Geom_Surface> x = occ::down_cast<Geom_Surface>(s->Transformed(t));
    double u1, u2, v1, v2;
    x->Bounds(u1, u2, v1, v2);
    double tu = u, tv = v;
    s->TransformParameters(tu, tv, t);
    put(o, u1, u2, v1, v2, tu, tv);
    putD3(o, x, tu, tv);
    putGTrsf2d(o, s->ParametricTransformation(t));
    return o;
  });
  w("dnbad", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    int nu = (int)(std::fabs(u) * 10) % 3 == 0 ? 0 : -1;
    return vals(s->DN(u, v, nu, 0));
  });
}

// Parameters: angles where glibc's sincos differs from sin/cos (the evaluators call sincos), the poles of the
// sphere and torus seams, and large values.
static std::vector<double> sens;
static double param(Rng &r) {
  switch (r.next() % 7) {
    case 0: return angle(r);
    case 1: { static const double s[] = {0.0, M_PI, -M_PI / 2, M_PI / 2, 2 * M_PI, 1e-12, 3 * M_PI / 2}; return s[r.next() % 7]; }
    case 2: return sens[r.next() % sens.size()];
    case 3: return r.uniform(-1e4, 1e4);
    default: return r.uniform(-4, 4);
  }
}

int main() {
  Rng g(0x51C05u);
  volatile double vx;
  while (sens.size() < 64) {
    vx = g.uniform(-10, 10);
    double x = vx, s, c;
    sincos(x, &s, &c);
    vx = x;
    double s1 = std::sin(vx);
    vx = x;
    double c1 = std::cos(vx);
    if (s != s1 || c != c1) sens.push_back(x);
  }
  Writer w("geom_elem");
  Rng r(0xE1E3u);
  for (int n = 0; n < 1000; ++n) {
    V a;
    put(a, param(r), param(r), trsf(r));
    genElementary(r, a);
    cases(w, a);
  }
  // Constructor checks: negative or zero radii, cone angles at and beyond the limits, torus radii.
  for (int n = 0; n < 200; ++n) {
    V a;
    gp_Ax3 x = ax3(r);
    double r1 = (r.next() % 3 == 0) ? -r.uniform(0, 1) : (r.next() % 4 == 0 ? 0.0 : r.uniform(0, 10));
    double r2 = (r.next() % 3 == 0) ? -r.uniform(0, 1) : (r.next() % 4 == 0 ? 0.0 : r.uniform(0, 10));
    static const double angs[] = {0.0, 1e-13, -1e-13, M_PI / 2, -M_PI / 2, M_PI / 2 - 1e-13, 0.3, -0.7, 2.0};
    double ang = angs[r.next() % 9];
    int k = (int)(r.next() % 4);
    put(a, (double)k, x, r1, r2, ang);
    w("new", a, [&] {
      occ::handle<Geom_Surface> s;
      if (k == 0) s = new Geom_CylindricalSurface(x, r1);
      else if (k == 1) s = new Geom_ConicalSurface(x, ang, r1);
      else if (k == 2) s = new Geom_SphericalSurface(x, r1);
      else s = new Geom_ToroidalSurface(x, r1, r2);
      return vals(s->Value(0.5, 0.25));
    });
  }
  return 0;
}
