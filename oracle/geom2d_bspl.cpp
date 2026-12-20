// Oracle for occt-geom, Geom2d part 2: Bezier and B-spline curves (evaluation, queries and modifications).
// Layouts in geom2d_common.hxx.
#include "geom2d_common.hxx"

#include <sys/wait.h>
#include <unistd.h>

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

static int skipped = 0;

// The state of a B-spline: degree, periodic, rational, poles, weights, knots, mults, first/last, continuity.
static V dump(const occ::handle<Geom2d_BSplineCurve> &b) {
  V v = vals((double)b->Degree(), b->IsPeriodic() ? 1.0 : 0.0, b->IsRational() ? 1.0 : 0.0, (double)b->NbPoles(),
             (double)b->NbKnots());
  for (int i = 1; i <= b->NbPoles(); ++i) put(v, b->Pole(i), b->Weight(i));
  for (int i = 1; i <= b->NbKnots(); ++i) put(v, b->Knot(i), (double)b->Multiplicity(i));
  put(v, b->FirstParameter(), b->LastParameter(), (double)b->Continuity(), b->IsClosed() ? 1.0 : 0.0);
  return v;
}
static V dumpz(const occ::handle<Geom2d_BezierCurve> &b) {
  V v = vals((double)b->Degree(), b->IsRational() ? 1.0 : 0.0, b->IsClosed() ? 1.0 : 0.0);
  for (int i = 1; i <= b->NbPoles(); ++i) put(v, b->Pole(i), b->Weight(i));
  return v;
}

static void curves(Writer &w, Rng &r, int kinds, int n) {
  for (int i = 0; i < n; ++i) {
    V a;
    occ::handle<Geom2d_Curve> c = curve2d(r, a, kinds);
    auto need = [&]() { if (c.IsNull()) throw Standard_ConstructionError("construction"); };
    double f = c.IsNull() ? 0.0 : c->FirstParameter(), l = c.IsNull() ? 1.0 : c->LastParameter();
    double u = param_in(r, f, l);
    w("eval", cat(a, vals(u)), [&] { need(); return eval(c, u); });
    int nd = (int)(r.next() % 9) - 1;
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

// A B-spline (always constructible: retried until OCCT accepts it).
static occ::handle<Geom2d_BSplineCurve> good_bspl(Rng &r, V &a) {
  for (;;) {
    V b;
    BSplDesc d = bspl_desc(r);
    try {
      occ::handle<Geom2d_BSplineCurve> c = make_bspl(d);
      put_bspl(b, d);
      a = cat(a, b);
      return c;
    } catch (const Standard_Failure &) {
    }
  }
}
static occ::handle<Geom2d_BezierCurve> good_bez(Rng &r, V &a) {
  for (;;) {
    V b;
    try {
      occ::handle<Geom2d_Curve> c = bezier(r, b);
      a = cat(a, b);
      return occ::down_cast<Geom2d_BezierCurve>(c);
    } catch (const Standard_Failure &) {
    }
  }
}

// Runs `f` in a child process: false when it crashes. A few OCCT 8.0.2 B-spline modifications write past their
// arrays for some periodic curves (heap corruption, not an exception); those cases are left out of the golden.
static bool survives(const std::function<V()> &f) {
  fflush(stdout);
  pid_t pid = fork();
  if (pid == 0) {
    try { f(); } catch (...) {}
    _exit(0);
  }
  int st = 0;
  waitpid(pid, &st, 0);
  return WIFEXITED(st) && WEXITSTATUS(st) == 0;
}

static int ri(Rng &r, int lo, int hi) { return lo + (int)(r.next() % (unsigned)(hi - lo + 1)); }

static void bspl_ops(Writer &w, Rng &r, int n) {
  for (int i = 0; i < n; ++i) {
    V a;
    occ::handle<Geom2d_BSplineCurve> c0 = good_bspl(r, a);
    auto c = [&]() { return occ::down_cast<Geom2d_BSplineCurve>(c0->Copy()); };
    double f = c0->FirstParameter(), l = c0->LastParameter();
    int nk = c0->NbKnots(), np = c0->NbPoles(), deg = c0->Degree();
    double u = param_in(r, f, l);
    // Modifications: op code, two ints, three doubles, a point; output = new state + eval at u.
    int code = (int)(r.next() % 16);
    // IncreaseDegree of some periodic curves writes past its arrays in OCCT 8.0.2 (pole count mismatch): not tested.
    if (code == 0 && c0->IsPeriodic()) code = 12;
    int i1 = ri(r, 0, nk + 1), i2 = ri(r, 0, nk + 1), m = ri(r, -1, deg + 1);
    if (code == 6 || code == 7 || code == 13 || code == 14) i1 = ri(r, 0, np + 1);
    double x1 = param_in(r, f, l), x2 = param_in(r, f, l), wt = r.next() % 4 == 0 ? 1.0 : r.uniform(0.2, 3);
    if (r.next() % 10 == 0) wt = -1;
    if (code == 8 && x2 < x1 && r.next() % 4 != 0) std::swap(x1, x2);
    gp_Pnt2d p = pnt2d(r);
    auto mod = [&] {
      occ::handle<Geom2d_BSplineCurve> d = c();
      double res = 0;
      switch (code) {
        case 0: d->IncreaseDegree(std::min(deg + std::abs(m), 25) + (m < 0 ? 30 : 0)); break;
        // Unchecked indices in OCCT (Raise_if compiled out, or none): out of range is undefined behaviour there,
        // an OutOfRange error in Rust.
        case 1:
          if (i1 < 1 || i1 > nk) throw Standard_OutOfRange("IncreaseMultiplicity");
          d->IncreaseMultiplicity(i1, m);
          break;
        case 2:
          if (std::min(i1, i2) < 1 || std::max(i1, i2) > nk) throw Standard_OutOfRange("IncreaseMultiplicity");
          d->IncreaseMultiplicity(std::min(i1, i2), std::max(i1, i2), m);
          break;
        case 3:
          if (std::min(i1, i2) < 1 || std::max(i1, i2) > nk) throw Standard_OutOfRange("IncrementMultiplicity");
          d->IncrementMultiplicity(std::min(i1, i2), std::max(i1, i2), m);
          break;
        case 4: d->InsertKnot(x1, m, i2 % 2 ? 0.0 : 1e-3); break;
        case 5: {
          NCollection_Array1<double> k(1, 2);
          NCollection_Array1<int> mm(1, 2);
          k(1) = std::min(x1, x2); k(2) = std::max(x1, x2); mm(1) = m; mm(2) = i2 % 3;
          d->InsertKnots(k, mm, i1 % 2 ? 0.0 : 1e-3, i2 % 2 == 0);
          break;
        }
        case 6: d->InsertPoleAfter(i1, p, wt); break;
        case 7: d->RemovePole(i1); break;
        case 8: d->Segment(x1, x2, i2 % 2 ? Precision::PConfusion() : 1e-3); break;
        case 9: d->SetKnot(i1, x1); break;
        case 10: d->SetPeriodic(); break;
        case 11: d->SetOrigin(i1); break;
        case 12: d->SetNotPeriodic(); break;
        case 13: d->SetPole(i1, p, wt); break;
        case 14: d->SetWeight(i1, wt); break;
        default: res = d->RemoveKnot(i1, m, i2 % 2 ? 1e-3 : 1e3) ? 1.0 : 0.0; break;
      }
      return cat(cat(vals(res), dump(d)), eval(d, u));
    };
    if (survives(mod)) w("bs_mod", cat(a, vals((double)code, (double)i1, (double)i2, (double)m, x1, x2, wt, p, u)), mod);
    else ++skipped;
    // Queries.
    double tol = r.next() % 3 == 0 ? 0.0 : r.uniform(0, 0.5);
    w("bs_locate", cat(a, vals(u, tol)), [&] {
      int k1, k2, f1, f2;
      c0->LocateU(u, tol, k1, k2, false);
      c0->LocateU(u, tol, f1, f2, true);
      double pu = u;
      c0->PeriodicNormalization(pu);
      return vals((double)k1, (double)k2, (double)f1, (double)f2, pu, (double)c0->FirstUKnotIndex(),
                  (double)c0->LastUKnotIndex(), (double)c0->KnotDistribution(), c0->StartPoint(), c0->EndPoint());
    });
    double t3 = r.uniform(1e-7, 1);
    auto reso = [&] {
      double ut;
      c0->Resolution(t3, ut);
      return vals(ut);
    };
    if (survives(reso)) w("bs_resolution", cat(a, vals(t3)), reso);
    else ++skipped;
    // Knot bounds as OCCT itself passes them (IsG1): FirstUKnotIndex <= K1 < K2 <= LastUKnotIndex. Other values
    // read outside the arrays in OCCT.
    int fk = c0->FirstUKnotIndex(), lk = c0->LastUKnotIndex();
    int k1 = ri(r, fk, lk - 1), k2 = ri(r, k1 + 1, lk), ln = ri(r, 1, 5);
    if (r.next() % 10 == 0) k2 = k1;
    // LocalD* locate U among the flat knots K1..K2 and then read Mults up to that flat index (BSplCLib::FlatIndex):
    // past NbKnots that is undefined behaviour in OCCT, so such cases are left out.
    int located = 0;
    {
      double uu = u;
      BSplCLib::LocateParameter(deg, c0->KnotSequence(), u, c0->IsPeriodic(), k1, k2, located, uu);
    }
    if (k1 == k2 || (located >= 1 && located <= nk))
    w("bs_local", cat(a, vals(u, (double)k1, (double)k2, (double)ln)), [&] {
      if (k1 == k2) throw Standard_DomainError("LocalValue");  // Raise_if, compiled out of release OCCT
      gp_Pnt2d q;
      gp_Vec2d v1, v2, v3;
      V v;
      c0->LocalD0(u, k1, k2, q);
      put(v, q);
      c0->LocalD1(u, k1, k2, q, v1);
      put(v, q, v1);
      c0->LocalD2(u, k1, k2, q, v1, v2);
      put(v, q, v1, v2);
      c0->LocalD3(u, k1, k2, q, v1, v2, v3);
      put(v, q, v1, v2, v3);
      put(v, c0->LocalDN(u, k1, k2, ln));
      return v;
    });
    double ga = param_in(r, f, l), gb = param_in(r, f, l), at = r.next() % 2 ? Precision::Angular() : 0.1;
    w("bs_isg1", cat(a, vals(ga, gb, at)), [&] { return vals(c0->IsG1(ga, gb, at) ? 1.0 : 0.0); });
  }
}

static void bez_ops(Writer &w, Rng &r, int n) {
  for (int i = 0; i < n; ++i) {
    V a;
    occ::handle<Geom2d_BezierCurve> c0 = good_bez(r, a);
    int np = c0->NbPoles();
    double u = param_in(r, 0, 1);
    int code = (int)(r.next() % 8);
    int i1 = ri(r, -1, np + 1), dg = ri(r, np - 2, 27);
    double x1 = param_in(r, 0, 1), x2 = param_in(r, 0, 1), wt = r.next() % 4 == 0 ? 1.0 : r.uniform(0.2, 3);
    if (r.next() % 10 == 0) wt = -1;
    gp_Pnt2d p = pnt2d(r);
    w("bz_mod", cat(a, vals((double)code, (double)i1, (double)dg, x1, x2, wt, p, u)), [&] {
      occ::handle<Geom2d_BezierCurve> d = occ::down_cast<Geom2d_BezierCurve>(c0->Copy());
      switch (code) {
        case 0:
          if (dg < d->Degree() || dg > 25) throw Standard_ConstructionError("Increase");  // Raise_if
          d->Increase(dg);
          break;
        case 1:
          if (np > 25 || wt <= gp::Resolution()) throw Standard_ConstructionError("InsertPoleAfter");
          if (i1 < 0 || i1 > np) throw Standard_OutOfRange("InsertPoleAfter");
          d->InsertPoleAfter(i1, p, wt);
          break;
        case 2:
          if (np <= 2) throw Standard_ConstructionError("RemovePole");
          if (i1 < 1 || i1 > np) throw Standard_OutOfRange("RemovePole");
          d->RemovePole(i1);
          break;
        case 3: d->Segment(x1, x2); break;
        case 4:
          if (i1 < 1 || i1 > np) throw Standard_OutOfRange("SetPole");
          d->SetPole(i1, p);
          break;
        case 5:
          if (i1 < 1 || i1 > np) throw Standard_OutOfRange("SetWeight");
          if (wt <= gp::Resolution()) throw Standard_ConstructionError("SetWeight");
          d->SetWeight(i1, wt);
          break;
        case 6: d->Reverse(); break;
        default: {
          double ut;
          d->Resolution(x1 * 0.5 + 1e-9, ut);
          return vals(ut);
        }
      }
      return cat(dumpz(d), eval(d, u));
    });
  }
}

int main() {
  Writer w("geom2d_bspl");
  Rng r(0xb5b12d);
  curves(w, r, BEZ, 300);
  curves(w, r, BSPL, 800);
  curves(w, r, BEZ | BSPL | TRIM, 300);
  bspl_ops(w, r, 1000);
  bez_ops(w, r, 800);
  fprintf(stderr, "geom2d_bspl: %d cases skipped (OCCT crashed)\n", skipped);
}
