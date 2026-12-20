// Oracle for occt-geom: Geom_OffsetCurve. Inputs per case: u, a gp_Trsf (gp_common layout), the curve encoding
// (geom_swept_common.hxx; usually code 6 = offset curve around a basis).
#include "geom_swept_common.hxx"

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

static void putOffset(V &o, const occ::handle<Geom_Curve> &c) {
  occ::handle<Geom_OffsetCurve> oc = occ::down_cast<Geom_OffsetCurve>(c);
  if (oc.IsNull()) { put(o, -1.0); return; }
  put(o, oc->Offset(), oc->Direction(), (double)curveCode(oc->BasisCurve()), (double)oc->GetBasisCurveContinuity());
}

static void cases(Writer &w, const std::string &name, const V &a) {
  auto curve = [a]() { Rd d{a}; d.i = 15; return buildCurve(d); };
  double u = a[0];
  w(name + "_d0", a, [&] { return vals(curve()->Value(u)); });
  w(name + "_d1", a, [&] { gp_Pnt p; gp_Vec v1; curve()->D1(u, p, v1); return vals(p, v1); });
  w(name + "_d2", a, [&] { gp_Pnt p; gp_Vec v1, v2; curve()->D2(u, p, v1, v2); return vals(p, v1, v2); });
  w(name + "_d3", a, [&] { gp_Pnt p; gp_Vec v1, v2, v3; curve()->D3(u, p, v1, v2, v3); return vals(p, v1, v2, v3); });
  for (int n : {1, 2, 3, 4, 5}) w(name + "_dn" + std::to_string(n), a, [&] { return vals(curve()->DN(u, n)); });
  w(name + "_props", a, [&] {
    occ::handle<Geom_Curve> c = curve();
    V o;
    put(o, c->FirstParameter(), c->LastParameter(), (double)c->IsClosed(), (double)c->IsPeriodic());
    put(o, c->IsPeriodic() ? c->Period() : 0.0, (double)c->Continuity(), (double)c->IsCN(0), (double)c->IsCN(2));
    put(o, c->ReversedParameter(u));
    putOffset(o, c);
    return o;
  });
  w(name + "_rev", a, [&] {
    occ::handle<Geom_Curve> c = curve()->Reversed();
    gp_Pnt p; gp_Vec v1;
    c->D1(c->ReversedParameter(u), p, v1);
    V o = vals(c->FirstParameter(), c->LastParameter(), p, v1);
    putOffset(o, c);
    return o;
  });
  w(name + "_trsf", a, [&] {
    occ::handle<Geom_Curve> c = curve();
    gp_Trsf t = readTrsf(a, 1);
    occ::handle<Geom_Curve> x = occ::down_cast<Geom_Curve>(c->Transformed(t));
    double tu = c->TransformedParameter(u, t);
    gp_Pnt p; gp_Vec v1;
    x->D1(tu, p, v1);
    V o = vals(x->FirstParameter(), x->LastParameter(), p, v1, tu, c->ParametricTransformation(t));
    putOffset(o, x);
    return o;
  });
}

static double offsetValue(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return -r.uniform(0.01, 20);
    default: return r.uniform(-20, 20);
  }
}

// An offset curve encoding around a generated basis (kind selects the basis family).
static void genOffset(Rng &r, V &e, int kind) {
  put(e, 6.0, offsetValue(r));
  bool notCheck = r.next() % 8 == 0;
  switch (kind) {
    case 0: put(e, dir(r), (double)notCheck); genCurve(r, e); break;
    case 1: put(e, dir(r), (double)notCheck); genBezier(r, e); break;
    case 2: put(e, dir(r), (double)notCheck); genBSpline(r, e, 0); break;
    case 3: put(e, dir(r), (double)notCheck); genBSpline(r, e, 1 + (int)(r.next() % 2)); break;
    case 4: { // nested: offset of (trimmed of) offset
      put(e, dir(r), (double)notCheck);
      if (r.next() % 2) put(e, 5.0, r.uniform(0, 0.4), r.uniform(0.6, 1), 1.0, 0.0);
      genOffset(r, e, (int)(r.next() % 3));
      break;
    }
    case 5: { // planar curve with the offset direction along its normal (the usual use), or degenerate along a line
      gp_Ax2 a2 = ax2(r);
      if (r.next() % 3 == 0) { put(e, a2.Direction(), (double)notCheck, 0.0, a2.Location(), a2.Direction()); }
      else { put(e, a2.Direction(), (double)notCheck, 1.0, a2, rad(r)); }
      break;
    }
    default: put(e, dir(r), (double)notCheck); genBezier(r, e, true); break; // cusp at U = 0
  }
}

int main() {
  Writer w("geom_offset_curve");
  Rng r(0x0FF5E7u);
  for (int n = 0; n < 150; ++n) {
    for (int kind = 0; kind < 7; ++kind) {
      V a;
      double u;
      switch (r.next() % 6) {
        case 0: u = 0.0; break;
        case 1: u = 1.0; break;
        case 2: u = angle(r); break;
        default: u = r.uniform(-2, 3);
      }
      if (kind == 6 && r.next() % 2) u = 0.0;
      put(a, u, trsf(r));
      genOffset(r, a, kind);
      static const char *names[] = {"conic", "bezier", "bspline", "c0", "nested", "planar", "cusp"};
      cases(w, std::string("oc_") + names[kind], a);
    }
  }
  return 0;
}
