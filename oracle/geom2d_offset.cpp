// Oracle for occt-geom, Geom2d part 3: offset curves (Geom2d_OffsetCurve with Geom2d_OffsetCurveUtils), over every
// basis kind, nested offsets and trimmed curves, C0/G1 B-spline bases and singular points of the basis (zero first
// derivative). Layouts in geom2d_common.hxx.
#include "geom2d_common.hxx"

using namespace gpo;

static V eval(const occ::handle<Geom2d_Curve> &c, double u) {
  V v;
  gp_Pnt2d p;
  gp_Vec2d v1, v2, v3;
  c->D0(u, p);
  put(v, p);
  c->D1(u, p, v1);
  put(v, p, v1);
  c->D2(u, p, v1, v2);
  put(v, p, v1, v2);
  c->D3(u, p, v1, v2, v3);
  put(v, p, v1, v2, v3);
  return v;
}

// A Bezier whose first derivative vanishes at u = 0 (first poles equal), at u = 1, or nowhere.
static occ::handle<Geom2d_Curve> cusp_bezier(Rng &r, V &a) {
  int n = 3 + (int)(r.next() % 5);
  std::vector<gp_Pnt2d> p;
  for (int i = 0; i < n; ++i) p.push_back(pnt2d(r));
  int k = (int)(r.next() % 3);
  if (k == 0) p[1] = p[0];
  if (k == 1) p[n - 2] = p[n - 1];
  if (k == 2 && n > 3) { p[1] = p[0]; p[2] = p[0]; }  // D1 and D2 vanish at 0
  bool rat = r.next() % 3 == 0;
  std::vector<double> w;
  for (int i = 0; i < n; ++i) w.push_back(r.uniform(0.5, 2));
  put(a, 5.0, (double)n);
  for (auto &q : p) put(a, q);
  put(a, rat ? 1.0 : 0.0);
  if (rat) { for (double x : w) put(a, x); return new Geom2d_BezierCurve(arr1(p), arr1(w)); }
  return new Geom2d_BezierCurve(arr1(p));
}

int main() {
  Writer w("geom2d_offset");
  Rng r(0x0ff5e7);
  for (int i = 0; i < 2000; ++i) {
    V b;
    occ::handle<Geom2d_Curve> basis;
    try {
      basis = (i % 5 == 4) ? cusp_bezier(r, b) : curve2d(r, b, ELEM | BEZ | BSPL | TRIM | OFFS, 1);
    } catch (const Standard_Failure &) {
      basis = nullptr;
    }
    double off = r.next() % 8 == 0 ? 0.0 : (r.next() % 2 ? r.uniform(-5, 5) : coord(r));
    bool nocheck = r.next() % 4 == 0;
    V a = cat(vals(8.0, off), b);
    occ::handle<Geom2d_OffsetCurve> c;
    try {
      if (!basis.IsNull()) c = new Geom2d_OffsetCurve(basis, off, nocheck);
    } catch (const Standard_Failure &) {
    }
    auto need = [&]() { if (c.IsNull()) throw Standard_ConstructionError("construction"); };
    double f = c.IsNull() ? 0.0 : c->FirstParameter(), l = c.IsNull() ? 1.0 : c->LastParameter();
    double u = (i % 5 == 4 && r.next() % 2) ? (r.next() % 2 ? f : l) : param_in(r, f, l);
    w("new", cat(a, vals(nocheck ? 1.0 : 0.0)), [&] {
      if (basis.IsNull()) throw Standard_ConstructionError("basis");
      occ::handle<Geom2d_OffsetCurve> d = new Geom2d_OffsetCurve(basis, off, nocheck);
      return vals(d->Offset(), (double)d->GetBasisCurveContinuity(), (double)d->Continuity(),
                  d->BasisCurve()->FirstParameter(), d->BasisCurve()->LastParameter());
    });
    a = cat(a, vals(nocheck ? 1.0 : 0.0));
    w("eval", cat(a, vals(u)), [&] { need(); return eval(c, u); });
    w("d0", cat(a, vals(u)), [&] { need(); return vals(c->Value(u)); });
    w("d1", cat(a, vals(u)), [&] { need(); gp_Pnt2d p; gp_Vec2d v; c->D1(u, p, v); return vals(p, v); });
    w("d2", cat(a, vals(u)), [&] { need(); gp_Pnt2d p; gp_Vec2d v, v2; c->D2(u, p, v, v2); return vals(p, v, v2); });
    int nd = (int)(r.next() % 7);
    w("dn", cat(a, vals(u, (double)nd)), [&] { need(); return vals(c->DN(u, nd)); });
    w("props", cat(a, vals(u)), [&] {
      need();
      // IsClosed throws when an end point is undefined (the basis D1 vanishes there); the Rust port answers false.
      bool closed = false;
      try { closed = c->IsClosed(); } catch (const Standard_Failure &) {}
      V v = vals(c->FirstParameter(), c->LastParameter(), closed ? 1.0 : 0.0, c->IsPeriodic() ? 1.0 : 0.0,
                 (double)c->Continuity(), c->ReversedParameter(u));
      for (int k = 0; k <= 4; ++k) put(v, c->IsCN(k) ? 1.0 : 0.0);
      if (c->IsPeriodic()) put(v, c->Period());
      return v;
    });
    gp_Trsf2d t = trsf2d(r);
    w("transform", cat(a, vals(t, u)), [&] {
      need();
      double tp = c->TransformedParameter(u, t), pt = c->ParametricTransformation(t);
      occ::handle<Geom2d_OffsetCurve> d = occ::down_cast<Geom2d_OffsetCurve>(c->Transformed(t));
      return cat(vals(tp, pt, d->Offset(), d->FirstParameter(), d->LastParameter()), eval(d, u));
    });
    w("reverse", cat(a, vals(u)), [&] {
      need();
      occ::handle<Geom2d_OffsetCurve> d = occ::down_cast<Geom2d_OffsetCurve>(c->Reversed());
      return cat(vals(d->Offset(), d->FirstParameter(), d->LastParameter(), d->ReversedParameter(u)), eval(d, u));
    });
  }
}
