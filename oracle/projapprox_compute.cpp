// Oracle for occt-projapprox's ProjLib_ComputeApprox: the 2D approximation of curves lying on (or near) planes,
// cylinders, cones, spheres and tori, through a counting adaptor.
//   ops "ca_<surface>_<family>", family: conic (curves the closed forms do not handle), bspline (B-splines through
//   surface points: seams, poles, apexes, C0 knots), off (B-splines lifted off the surface), extrema (the curve kinds
//   of extrema_projlib: rulings, isos, on-plane curves).
//   Inputs: surface kind, Ax3, r1, r2, tolerance, bounded flag, t1, t2, curve encoding (extrema_common.hxx); the
//   adaptor is GeomAdaptor_Curve(C, t1, t2) when bounded.
//   Outputs: Bezier null flag, BSpline null flag; the Bezier poles (count, poles, weights) or the B-spline (degree,
//   periodic, rational, nbknots, nbpoles, knots, mults, poles, weights); Tolerance(); evaluation counts (EvalD0,
//   EvalD1, EvalD2, EvalD3, EvalDN). Cases where OCCT crashes are left out and counted on stderr.
#include "projapprox_common.hxx"
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <ProjLib_ComputeApprox.hxx>

using namespace pa;

namespace {
double clampInf(double x) { return Precision::IsInfinite(x) ? (x > 0 ? 20.0 : -20.0) : x; }

// the curve families of extrema_projlib (rulings, isos, curves in the plane) on surface k
void genExtrema(Rng &r, V &e, int k, const gp_Ax3 &a, double r1, double r2) {
  gp_Pnt O = a.Location();
  gp_Dir Z = a.Direction(), X = a.XDirection();
  double u = r.uniform(-7, 7), v = r.uniform(-10, 10);
  switch (k) {
    case 0: {
      int np = 2 + (int)(r.next() % 6);
      put(e, 8.0, (double)np, 0.0);
      for (int i = 0; i < np; ++i) put(e, ElSLib::Value(r.uniform(-5, 5), r.uniform(-5, 5), gp_Pln(a)));
      return;
    }
    case 1: put(e, 0.0, gp_Ax1(ElSLib::Value(u, v, gp_Cylinder(a, r1)), Z)); return;
    case 2: {
      gp_Cone co(a, r2, r1);
      gp_Pnt P; gp_Vec du, dv;
      ElSLib::D1(u, v, co, P, du, dv);
      put(e, 0.0, gp_Ax1(r.next() % 2 ? co.Apex() : P, gp_Dir(dv)));
      return;
    }
    case 3: {
      gp_Dir xu = X.Rotated(gp_Ax1(O, Z), u);
      put(e, 1.0); put(e, gp_Ax2(O, Z.Crossed(xu), xu)); put(e, r1);
      return;
    }
    default: {
      gp_Dir xu = X.Rotated(gp_Ax1(O, Z), u);
      put(e, 1.0); put(e, gp_Ax2(O.Translated(r1 * gp_Vec(xu)), Z.Crossed(xu), xu)); put(e, r2);
      return;
    }
  }
}
} // namespace

int main() {
  Writer w("projapprox_compute");
  Runner run{w};
  Rng r(0x5EA7C0DEu);
  static const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus"};
  static const char *fams[] = {"conic", "bspline", "off", "extrema"};
  static const int reps[] = {110, 110, 70, 50};
  for (int k = 0; k < 5; ++k) {
    for (int fi = 0; fi < 4; ++fi) {
      for (int n = 0; n < reps[fi]; ++n) {
        gp_Ax3 a; double r1, r2;
        genSurface(r, k, a, r1, r2);
        V enc;
        occ::handle<Geom_Curve> c;
        for (int tries = 0;; ++tries) {
          enc.clear();
          bool ok = true;
          try {
            if (fi == 0) genConicOn(r, enc, k, a, r1, r2);
            else if (fi == 1) ok = genSurfaceBSpline(r, enc, k, a, r1, r2, 0.0);
            else if (fi == 2) ok = genSurfaceBSpline(r, enc, k, a, r1, r2, (r.next() % 2 ? 1 : -1) * std::pow(10.0, r.uniform(-6, -1)));
            else genExtrema(r, enc, k, a, r1, r2);
            if (ok) c = decode(enc);
          } catch (const Standard_Failure &) { ok = false; }
          if (ok) break;
          if (tries > 50) { genSurface(r, k, a, r1, r2); tries = 0; }
        }
        double tol = (r.next() % 3 == 0) ? std::pow(10.0, r.uniform(-7, -2)) : 1e-7;
        bool bounded = c->IsPeriodic() || Precision::IsInfinite(c->FirstParameter()) || Precision::IsInfinite(c->LastParameter()) || r.next() % 3 == 0;
        double f = clampInf(c->FirstParameter()), l = clampInf(c->LastParameter());
        double t1 = f, t2 = l;
        if (bounded) {
          t1 = r.uniform(f, l); t2 = r.uniform(f, l);
          if (t1 > t2) std::swap(t1, t2);
          if (t2 - t1 < 1e-2) { t1 = f; t2 = l; }
          if (c->IsPeriodic() && r.next() % 2) { t1 = r.uniform(-7, 7); t2 = t1 + r.uniform(0.3, 6.28); }
          if (c->IsPeriodic() && r.next() % 4 == 0) { t1 = 0; t2 = 2 * M_PI; }
        }
        V in;
        put(in, (double)k, a, r1, r2, tol, bounded ? 1.0 : 0.0, t1, t2);
        in.insert(in.end(), enc.begin(), enc.end());
        run(std::string("ca_") + kinds[k] + "_" + fams[fi], in, [&] {
          occ::handle<Geom_Curve> cc = decode(enc);
          GeomAdaptor_Curve g = bounded ? GeomAdaptor_Curve(cc, t1, t2) : GeomAdaptor_Curve(cc);
          occ::handle<CountingCurve> hc = new CountingCurve(g);
          occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(surface(k, a, r1, r2));
          ProjLib_ComputeApprox ca(hc, hs, tol);
          V o;
          occ::handle<Geom2d_BezierCurve> bz = ca.Bezier();
          occ::handle<Geom2d_BSplineCurve> bs = ca.BSpline();
          put(o, bz.IsNull() ? 1.0 : 0.0, bs.IsNull() ? 1.0 : 0.0);
          if (!bz.IsNull()) {
            put(o, (double)bz->NbPoles(), bz->IsRational() ? 1.0 : 0.0);
            for (int i = 1; i <= bz->NbPoles(); ++i) put(o, bz->Pole(i).X(), bz->Pole(i).Y());
            if (bz->IsRational()) for (int i = 1; i <= bz->NbPoles(); ++i) put(o, bz->Weight(i));
          }
          if (!bs.IsNull()) put2dBS(o, bs);
          put(o, ca.Tolerance());
          for (int i = 0; i < 5; ++i) put(o, (double)hc->n[i]);
          return o;
        });
      }
    }
  }
  return 0;
}
