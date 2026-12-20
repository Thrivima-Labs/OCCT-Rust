// Oracle for occt-extrema2 Extrema_LocateExtPC (3D; Extrema_GLocateExtPC + Extrema_GenLocateExtPC): the extremum
// of the distance from a point to a curve nearest to U0, on every curve kind of extrema_common.hxx, with points on
// the curve, along its normals, on axes and centres, and U0 inside, at and outside the range (and at knots).
//
// A case is {"c":[curve],"recs":[...]}; a record (ba::Rec) has "a" = [px,py,pz,u0,umin,usup,tolf] and the values
// done, then sq, ismin, u, P when done; and "n" = the curve evaluations (total, D0, D1, D2, DN).
#include "extrema2_common.hxx"
#include "extrema_common.hxx"
#include <Extrema_LocateExtPC.hxx>

using namespace e2;

/// A GeomAdaptor_Curve that counts its evaluations.
class CountCurve : public Adaptor3d_Curve {
public:
  explicit CountCurve(const GeomAdaptor_Curve &c) : myC(c) {}
  mutable long n = 0, k0 = 0, k1 = 0, k2 = 0, kn = 0;
  double FirstParameter() const override { return myC.FirstParameter(); }
  double LastParameter() const override { return myC.LastParameter(); }
  GeomAbs_Shape Continuity() const override { return myC.Continuity(); }
  int NbIntervals(const GeomAbs_Shape S) const override { return myC.NbIntervals(S); }
  void Intervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { myC.Intervals(T, S); }
  bool IsClosed() const override { return myC.IsClosed(); }
  bool IsPeriodic() const override { return myC.IsPeriodic(); }
  double Period() const override { return myC.Period(); }
  double Resolution(const double R) const override { return myC.Resolution(R); }
  GeomAbs_CurveType GetType() const override { return myC.GetType(); }
  gp_Lin Line() const override { return myC.Line(); }
  gp_Circ Circle() const override { return myC.Circle(); }
  gp_Elips Ellipse() const override { return myC.Ellipse(); }
  gp_Hypr Hyperbola() const override { return myC.Hyperbola(); }
  gp_Parab Parabola() const override { return myC.Parabola(); }
  int Degree() const override { return myC.Degree(); }
  bool IsRational() const override { return myC.IsRational(); }
  int NbPoles() const override { return myC.NbPoles(); }
  int NbKnots() const override { return myC.NbKnots(); }
  occ::handle<Geom_BezierCurve> Bezier() const override { return myC.Bezier(); }
  occ::handle<Geom_BSplineCurve> BSpline() const override { return myC.BSpline(); }
  occ::handle<Geom_OffsetCurve> OffsetCurve() const override { return myC.OffsetCurve(); }
  gp_Pnt EvalD0(const double u) const override { ++n; ++k0; return myC.EvalD0(u); }
  Geom_Curve::ResD1 EvalD1(const double u) const override { ++n; ++k1; return myC.EvalD1(u); }
  Geom_Curve::ResD2 EvalD2(const double u) const override { ++n; ++k2; return myC.EvalD2(u); }
  Geom_Curve::ResD3 EvalD3(const double u) const override { ++n; return myC.EvalD3(u); }
  gp_Vec EvalDN(const double u, const int k) const override { ++n; ++kn; return myC.EvalDN(u, k); }

private:
  GeomAdaptor_Curve myC;
};

int main(int argc, char **argv) {
  int nCurves = argc > 1 ? atoi(argv[1]) : 600;
  Rng r(0xE210C);
  oracle::Out out;
  out.begin("extrema2_loc");
  for (int ci = 0; ci < nCurves; ++ci) {
    // Free-form kinds (the GenLocateExtPC paths) more often than elementary ones.
    static const int fams[] = {0, 1, 2, 3, 4, 5, 5, 6, 6, 6, 7, 7, 7, 8, 8, 9, 9};
    int fam = fams[r.next() % (sizeof(fams) / sizeof(fams[0]))];
    V e;
    occ::handle<Geom_Curve> C;
    try {
      ext::genCurve(r, e, fam);
      C = ext::decode(e);
    } catch (const Standard_Failure &) {
      continue;
    }
    if (C.IsNull()) continue;
    double f = C->FirstParameter(), l = C->LastParameter();
    bool hyp = !occ::down_cast<Geom_Hyperbola>(C).IsNull();
    if (Precision::IsInfinite(f)) f = hyp ? -2 : -20;
    if (Precision::IsInfinite(l)) l = hyp ? 2 : 20;
    if (!(l > f)) continue;
    GeomAdaptor_Curve A(C, f, l);
    std::string recs;
    auto add = [&](const std::string &j) { if (!recs.empty()) recs += ","; recs += j; };
    std::vector<double> knots;
    if (A.GetType() == GeomAbs_BSplineCurve || A.GetType() == GeomAbs_OffsetCurve) {
      int n = A.NbIntervals(GeomAbs_C2);
      NCollection_Array1<double> T(1, n + 1);
      A.Intervals(T, GeomAbs_C2);
      for (int i = 1; i <= n + 1; ++i) knots.push_back(T(i));
    }
    for (int k = 0; k < 6; ++k) {
      double umin = f, usup = l;
      if (r.next() % 3 == 0) { umin = r.uniform(f, l); usup = r.uniform(umin, l); if (usup - umin < 1e-6) usup = l; }
      double u = r.uniform(f, l);
      gp_Pnt p;
      gp_Vec d;
      try { A.D1(u, p, d); } catch (const Standard_Failure &) { continue; }
      gp_Pnt q;
      switch (r.next() % 5) {
        case 0: q = p; break;
        case 1:
        case 2: {
          gp_Vec n = d.Crossed(gp_Vec(gpo::dir(r)));
          q = n.Magnitude() > 1e-9 ? p.Translated(n.Normalized() * r.uniform(-8, 8)) : p;
          break;
        }
        case 3:
          if (A.GetType() == GeomAbs_Circle) q = A.Circle().Location().Translated(gp_Vec(A.Circle().Axis().Direction()) * r.uniform(-3, 3));
          else q = gpo::pnt(r);
          break;
        default: q = gpo::pnt(r);
      }
      double u0;
      switch (r.next() % 6) {
        case 0: u0 = umin; break;
        case 1: u0 = usup; break;
        case 2: u0 = r.uniform(umin - 2, usup + 2); break;
        case 3: u0 = knots.empty() ? u : knots[r.next() % knots.size()]; break;
        default: u0 = r.uniform(umin, usup);
      }
      double tolf = r.next() % 2 ? 1e-10 : 1e-6;
      V a{q.X(), q.Y(), q.Z(), u0, umin, usup, tolf};
      {
        Rec R;
        R.q([&](V &o) {
          Extrema_LocateExtPC E(q, A, u0, umin, usup, tolf);
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, E.SquareDistance(), E.IsMin() ? 1.0 : 0.0, E.Point().Parameter(), E.Point().Value());
        });
        std::string j = R.json("loc", {});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        Rec R;
        CountCurve K(A);
        R.q([&](V &o) {
          Extrema_LocateExtPC E(q, K, u0, umin, usup, tolf);
          put(o, (double)K.n, (double)K.k0, (double)K.k1, (double)K.k2, (double)K.kn, E.IsDone() ? 1.0 : 0.0);
        });
        std::string j = R.json("n", {});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
    }
    out.case_("{\"c\":" + oracle::arr(e) + ",\"b\":" + oracle::arr(V{f, l}) + ",\"recs\":[" + recs + "]}");
  }
  out.end();
}
