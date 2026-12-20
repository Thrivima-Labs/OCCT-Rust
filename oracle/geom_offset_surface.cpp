// Oracle for occt-geom: Geom_OffsetSurface (equivalent-surface path, generic offset formulas, singular points).
// Inputs per case: u, v, a gp_Trsf (gp_common layout), xf (1: evaluate a Transformed copy, which drops the
// equivalent surface), then the surface encoding (geom_swept_common.hxx, code 40 at the top).
#include "geom_swept_common.hxx"
#include <GeomAdaptor_Surface.hxx>

using namespace gso;

static gp_Trsf readTrsf(const V &a, size_t at) {
  gp_Trsf t;
  struct T { double scale; gp_TrsfForm shape; gp_Mat matrix; gp_XYZ loc; };
  T *r = reinterpret_cast<T *>(&t);
  r->scale = a[at]; r->shape = (gp_TrsfForm)(int)a[at + 1];
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r->matrix.SetValue(i + 1, j + 1, a[at + 2 + 3 * i + j]);
  r->loc = gp_XYZ(a[at + 11], a[at + 12], a[at + 13]);
  return t;
}

static const int DN[][2] = {{1, 0}, {0, 1}, {1, 1}, {2, 0}, {0, 2}, {2, 1}, {1, 2}, {3, 0}, {0, 3}};

static void putOffsetState(V &o, const occ::handle<Geom_Surface> &s) {
  occ::handle<Geom_OffsetSurface> os = occ::down_cast<Geom_OffsetSurface>(s);
  if (os.IsNull()) { put(o, -1.0); return; }
  put(o, os->Offset(), (double)os->HasEvalRepresentation(), (double)os->GetBasisSurfContinuity());
}

static void cases(Writer &w, const std::string &name, const V &a) {
  auto surf = [a]() {
    Rd d{a};
    d.i = 17;
    occ::handle<Geom_Surface> s = buildSurface(d);
    if (a[16] != 0) s = occ::down_cast<Geom_Surface>(s->Transformed(readTrsf(a, 2)));
    return s;
  };
  double u = a[0], v = a[1];
  w(name + "_d0", a, [&] { return vals(surf()->Value(u, v)); });
  w(name + "_d1", a, [&] { gp_Pnt p; gp_Vec du, dv; surf()->D1(u, v, p, du, dv); return vals(p, du, dv); });
  w(name + "_d2", a, [&] {
    gp_Pnt p; gp_Vec a1, a2, a3, a4, a5;
    surf()->D2(u, v, p, a1, a2, a3, a4, a5);
    return vals(p, a1, a2, a3, a4, a5);
  });
  w(name + "_d3", a, [&] { V o; putD3(o, surf(), u, v); return o; });
  for (auto &k : DN) {
    int nu = k[0], nv = k[1];
    w(name + "_dn" + std::to_string(nu) + std::to_string(nv), a, [&] { return vals(surf()->DN(u, v, nu, nv)); });
  }
  w(name + "_props", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    putProps(o, s);
    put(o, s->UReversedParameter(u), s->VReversedParameter(v));
    putOffsetState(o, s);
    return o;
  });
  w(name + "_iso", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    occ::handle<Geom_OffsetSurface> os = occ::down_cast<Geom_OffsetSurface>(s);
    V o;
    // Without an equivalent surface OCCT approximates the isos (AdvApprox, not ported): only mark that case.
    bool repU = os->HasEvalRepresentation() || GeomAdaptor_Surface(os->BasisSurface()).GetType() == GeomAbs_SurfaceOfExtrusion;
    if (repU) putCurve(o, s->UIso(u)); else put(o, -2.0);
    if (os->HasEvalRepresentation()) putCurve(o, s->VIso(v)); else put(o, -2.0);
    return o;
  });
  w(name + "_rev", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    V o;
    for (auto &x : {s->UReversed(), s->VReversed()}) {
      double u1, u2, v1, v2;
      x->Bounds(u1, u2, v1, v2);
      gp_Pnt p; gp_Vec du, dv;
      x->D1(x == s ? u : u, v, p, du, dv);
      put(o, u1, u2, v1, v2, p, du, dv);
      putOffsetState(o, x);
    }
    return o;
  });
  w(name + "_trsf", a, [&] {
    occ::handle<Geom_Surface> s = surf();
    gp_Trsf t = readTrsf(a, 2);
    V o;
    double tu = u, tv = v;
    s->TransformParameters(tu, tv, t);
    occ::handle<Geom_Surface> x = occ::down_cast<Geom_Surface>(s->Transformed(t));
    double u1, u2, v1, v2;
    x->Bounds(u1, u2, v1, v2);
    gp_Pnt p; gp_Vec du, dv;
    x->D1(tu, tv, p, du, dv);
    put(o, u1, u2, v1, v2, p, du, dv, tu, tv);
    putGTrsf2d(o, s->ParametricTransformation(t));
    putOffsetState(o, x);
    return o;
  });
}

static double offsetValue(Rng &r) {
  switch (r.next() % 8) {
    case 0: return 0.0;
    case 1: return -r.uniform(0.01, 5);
    case 2: return r.uniform(-1e-3, 1e-3);
    default: return r.uniform(-20, 20);
  }
}

static double param(Rng &r) {
  switch (r.next() % 6) {
    case 0: return angle(r);
    case 1: { static const double s[] = {0.0, M_PI, -M_PI / 2, M_PI / 2, 2 * M_PI}; return s[r.next() % 5]; }
    default: return r.uniform(-3, 3);
  }
}

static void genExtrusion(Rng &r, V &e) {
  put(e, 20.0, dir(r));
  switch (r.next() % 3) {
    case 0: genCurve(r, e); break;
    case 1: genBezier(r, e); break;
    default: genBSpline(r, e); break;
  }
}

int main() {
  Writer w("geom_offset_surface");
  Rng r(0x0FF5u);
  static const char *names[] = {"elem", "elemx", "ext", "rev", "revpole", "trim", "nested", "apex", "collapse", "bspl", "bez", "c0"};
  for (int n = 0; n < 50; ++n) {
    for (int kind = 0; kind < 12; ++kind) {
      V a;
      double u = param(r), v = param(r);
      put(a, u, v, trsf(r), (double)(kind == 1 || kind == 7 || (kind >= 2 && r.next() % 3 == 0)));
      double off = offsetValue(r);
      switch (kind) {
        case 0:
        case 1: put(a, 40.0, off, 0.0); genElementary(r, a); break;
        case 2: put(a, 40.0, off, 0.0); genExtrusion(r, a); break;
        case 3: put(a, 40.0, off, 0.0, 21.0, ax1(r)); genCurve(r, a); break;
        case 4: {
          put(a, 40.0, off, 0.0);
          if (r.next() % 2) { static const double vs[] = {0.0, M_PI}; a[1] = vs[r.next() % 2]; }
          genPoleRevolution(r, a);
          break;
        }
        case 5: {
          put(a, 40.0, off, 0.0, 30.0, 0.0, param(r), param(r), param(r), param(r), (double)(r.next() % 2), (double)(r.next() % 2));
          if (r.next() % 3) genElementary(r, a); else genExtrusion(r, a);
          break;
        }
        case 6: {
          put(a, 40.0, off, 0.0);
          if (r.next() % 2) put(a, 30.0, 0.0, param(r), param(r), param(r), param(r), 1.0, 1.0);
          put(a, 40.0, offsetValue(r), 0.0);
          if (r.next() % 2) genElementary(r, a); else genExtrusion(r, a);
          break;
        }
        case 7: { // cone apex, evaluated through the generic formulas
          gp_Ax3 ax = ax3(r);
          double g = r.uniform(0.1, 1.3) * (r.next() % 2 ? 1 : -1), rr = rad(r);
          put(a, 40.0, off, 0.0, 12.0, ax, g, rr);
          if (r.next() % 2) a[1] = -rr / std::sin(g);
          break;
        }
        case 9: { // B-spline surface basis, parameters spread over (and slightly past) its domain
          put(a, 40.0, off, 0.0);
          genBSplineSurface(r, a);
          a[0] = r.uniform(-2.5, 4); a[1] = r.uniform(-2.5, 4);
          break;
        }
        case 10: {
          put(a, 40.0, off, 0.0);
          genBezierSurface(r, a);
          a[0] = r.next() % 4 ? r.uniform(0, 1) : (double)(r.next() % 2);
          a[1] = r.next() % 4 ? r.uniform(0, 1) : (double)(r.next() % 2);
          break;
        }
        case 11: { // C0 B-spline surface (construction error unless isNotCheckC0), or a C0 B-spline extrusion
          put(a, 40.0, off, (double)(r.next() % 4 == 0));
          if (r.next() % 2) genBSplineSurface(r, a, true);
          else { put(a, 20.0, dir(r)); genBSpline(r, a, 1 + (int)(r.next() % 2)); }
          break;
        }
        default: { // cylinder/sphere whose offset radius collapses (no equivalent surface)
          gp_Ax3 ax = ax3(r);
          double rr = rad(r);
          double sign = ax.Direct() ? 1.0 : -1.0;
          double o2 = r.next() % 2 ? -sign * rr : -sign * rr * (1 + 1e-6);
          put(a, 40.0, o2, 0.0, r.next() % 2 ? 11.0 : 13.0, ax, rr);
          break;
        }
      }
      cases(w, std::string("os_") + names[kind], a);
    }
  }
  return 0;
}
