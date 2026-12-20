// Oracle for occt-geom, Geom2d part: elementary curves (line, circle, ellipse, hyperbola, parabola) and trimmed
// curves over them. Layouts in geom2d_common.hxx.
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

static void run(Writer &w, Rng &r, int kinds, int n) {
  for (int i = 0; i < n; ++i) {
    V a;
    occ::handle<Geom2d_Curve> c = curve2d(r, a, kinds);
    auto need = [&]() { if (c.IsNull()) throw Standard_ConstructionError("construction"); };
    double f = c.IsNull() ? 0.0 : c->FirstParameter(), l = c.IsNull() ? 1.0 : c->LastParameter();
    double u = param_in(r, f, l);
    w("eval", cat(a, vals(u)), [&] { need(); return eval(c, u); });
    int nd = (int)(r.next() % 8) - 1;
    w("dn", cat(a, vals(u, (double)nd)), [&] { need(); return vals(c->DN(u, nd)); });
    w("props", cat(a, vals(u)), [&] {
      need();
      V v = vals(c->FirstParameter(), c->LastParameter(), c->IsClosed() ? 1.0 : 0.0, c->IsPeriodic() ? 1.0 : 0.0,
                 (double)c->Continuity(), c->ReversedParameter(u));
      for (int k = 0; k <= 4; ++k) put(v, c->IsCN(k) ? 1.0 : 0.0);
      if (c->IsPeriodic()) put(v, c->Period());
      return v;
    });
    gp_Trsf2d t = trsf2d(r);
    w("transform", cat(a, vals(t, u)), [&] {
      need();
      double tp = c->TransformedParameter(u, t), pt = c->ParametricTransformation(t);
      occ::handle<Geom2d_Curve> d = occ::down_cast<Geom2d_Curve>(c->Transformed(t));
      return cat(vals(tp, pt, d->FirstParameter(), d->LastParameter()), eval(d, u));
    });
    w("reverse", cat(a, vals(u)), [&] {
      need();
      occ::handle<Geom2d_Curve> d = c->Reversed();
      return cat(vals(d->FirstParameter(), d->LastParameter(), d->ReversedParameter(u)), eval(d, u));
    });
  }
}

int main() {
  Writer w("geom2d");
  Rng r(0x6e0d2d);
  run(w, r, ELEM, 1500);
  run(w, r, ELEM | TRIM, 1500);
  // Constructors with invalid arguments (explicit throws) and the conic accessors.
  for (int i = 0; i < 600; ++i) {
    gp_Ax2d x = ax2d(r);
    gp_Ax22d x2 = ax22d(r);
    bool s = r.next() % 2;
    double r1 = r.next() % 4 == 0 ? -rad(r) : rad(r), r2 = r.next() % 4 == 0 ? -rad(r) : rad(r);
    if (r.next() % 5 == 0) r2 = r1;
    w("circle_new", vals(x, r1, s ? 1.0 : 0.0), [&] { Geom2d_Circle c(x, r1, s); return vals(c.Position(), c.Radius()); });
    w("ellipse_new", vals(x, r1, r2, s ? 1.0 : 0.0), [&] {
      Geom2d_Ellipse e(x, r1, r2, s);
      V v = vals(e.Position(), e.MajorRadius(), e.MinorRadius(), e.Eccentricity(), e.Focal(), e.Focus1(), e.Focus2(), e.Parameter());
      return v;
    });
    w("ellipse_directrix", vals(x2, r1, r2), [&] {
      Geom2d_Ellipse e(x2, r1, r2);
      // gp_Elips2d::Directrix Raise_if (compiled out; release divides by zero): an error in Rust.
      if (e.Eccentricity() <= gp::Resolution()) throw Standard_ConstructionError("zero eccentricity");
      return vals(e.Directrix1(), e.Directrix2());
    });
    w("hyperbola_new", vals(x, r1, r2, s ? 1.0 : 0.0), [&] {
      Geom2d_Hyperbola h(x, r1, r2, s);
      return vals(h.Position(), h.MajorRadius(), h.MinorRadius(), h.Focal(), h.Focus1(), h.Focus2());
    });
    w("hyperbola_extra", vals(x2, r1, r2), [&] {
      Geom2d_Hyperbola h(x2, r1, r2);
      if (h.MajorRadius() <= gp::Resolution()) throw Standard_DomainError("major radius");  // Raise_if compiled out
      // Asymptote2 is along YDirection * (1 - minor/major): null (NaN in release gp_Dir2d) when minor == major.
      if (h.MinorRadius() == h.MajorRadius()) throw Standard_ConstructionError("null asymptote");
      return vals(h.Eccentricity(), h.Parameter(), h.Asymptote1(), h.Asymptote2(), h.Directrix1(), h.Directrix2());
    });
    w("parabola_new", vals(x, r1, s ? 1.0 : 0.0), [&] {
      Geom2d_Parabola p(x, r1, s);
      return vals(p.Position(), p.Focal(), p.Focus(), p.Directrix(), p.Parameter());
    });
    gp_Pnt2d fp = pnt2d(r);
    w("parabola_df", vals(x, fp), [&] {
      Geom2d_Parabola p(x, fp);
      return vals(p.Position(), p.Focal());
    });
    w("line_dist", vals(x, fp), [&] { Geom2d_Line l(x); return vals(l.Distance(fp)); });
    w("conic_axes", vals(x2, r1 < 0 ? -r1 : r1), [&] {
      Geom2d_Circle c(x2, r1 < 0 ? -r1 : r1);
      return vals(c.XAxis(), c.YAxis());
    });
  }
}
