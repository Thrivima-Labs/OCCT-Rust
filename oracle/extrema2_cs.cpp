// Oracle for occt-extrema2 curve/surface: Extrema_ExtCS (the Extrema_ExtElCS pairs and Extrema_GenExtCS with its
// three PSO starts: free-form/free-form, conic/free-form, curve/quadric), its curve evaluation count,
// GeomAPI_ExtremaCurveSurface and Extrema_GenLocateExtCS, on BRepAdaptor_Surface of faces read back from .brep
// text (the faces of extrema2_ps) and curves of extrema_common.hxx built against them: lines through, along and
// parallel to axes and planes, coaxial and in-plane circles, hyperbolas over planes, free-form curves.
//
// A case is {"brep","fam","c":[curve],"b":[t1,t2,inf],"recs":[...]}; inf = 1 when the curve adaptor is the
// unbounded one. Records (ba::Rec):
//   "cs"  a = [t1, t2, u1, u2, v1, v2, tolc, tols]: done, parallel, n, sq*, (t, P, u, v, Q)*
//   "csn" same a, the curve evaluations (total, D0, D1, D2, DN) then done and n
//   "api" a = [t1, t2, u1, u2, v1, v2] on (Geom_Curve, BRep_Tool::Surface): n, (d, t, u, v, P, Q)*, lower
//   "loc" a = [t, u, v, tol1, tol2]: done, sq, t, P, u, v, Q
#include "extrema2_common.hxx"
#include "extrema_common.hxx"
#include <Extrema_ExtCS.hxx>
#include <Extrema_GenLocateExtCS.hxx>
#include <GeomAPI_ExtremaCurveSurface.hxx>

using namespace e2;

#include <chrono>
#include <cstdlib>
#include <functional>
template <class J> static void benchJobs(const char *name, std::vector<J> &jobs, const std::function<double(J &)> &f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (J &j : jobs) s += f(j);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / double(jobs.size());
    if (ns < best) best = ns;
    sum = s;
  }
  std::fprintf(stderr, "%-30s %11.0f  %.17e\n", name, best, sum);
}

struct CsJob {
  occ::handle<Geom_Curve> C;
  GeomAdaptor_Curve AC;
  BRepAdaptor_Surface A;
  double a[8];
};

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


static gp_Dir anyDir(Rng &r) { return gpo::dir(r); }

/// A curve related to the face: see the kinds below.
static void genCurveFor(Rng &r, V &e, const BRepAdaptor_Surface &A, const FaceInfo &info, int kind) {
  std::vector<gp_Pnt> p = points(r, A, info, 2);
  switch (kind) {
    case 0: { // line through two points near the surface
      gp_Vec d(p[0], p[1]);
      gp_Dir dd = d.Magnitude() > 1e-6 ? gp_Dir(d) : anyDir(r);
      put(e, 0.0, gp_Ax1(p[0], dd));
      break;
    }
    case 1: { // line along / parallel to the axis, or parallel to a plane
      if (A.GetType() == GeomAbs_Plane) {
        gp_Dir n = A.Plane().Axis().Direction();
        gp_Dir t = A.Plane().XAxis().Direction();
        gp_Dir d = r.next() % 2 ? t : gp_Dir(t.XYZ() + n.XYZ() * (r.next() % 2 ? 1e-13 : 0.3));
        put(e, 0.0, gp_Ax1(p[0].Translated(gp_Vec(n) * r.uniform(-3, 3)), d));
      } else if (info.hasAxis) {
        gp_Pnt o = info.axis.Location();
        gp_Dir ad = info.axis.Direction();
        gp_Vec off = r.next() % 2 ? gp_Vec(0, 0, 0) : gp_Vec(gp_Dir(ad.XYZ() ^ anyDir(r).XYZ())) * r.uniform(0.1, 12);
        put(e, 0.0, gp_Ax1(o.Translated(off), ad));
      } else {
        put(e, 0.0, gp_Ax1(p[0], anyDir(r)));
      }
      break;
    }
    case 2: { // circle: coaxial, in a parallel plane, or through a surface point
      double R = r.next() % 4 == 0 ? r.uniform(1e-3, 0.1) : r.uniform(0.5, 15);
      if (info.hasAxis && r.next() % 3 != 0) {
        gp_Pnt o = info.axis.Location().Translated(gp_Vec(info.axis.Direction()) * r.uniform(-10, 10));
        gp_Dir ad = r.next() % 3 == 0 ? gp_Dir(info.axis.Direction().XYZ() + anyDir(r).XYZ() * 0.2) : info.axis.Direction();
        put(e, 1.0, gp_Ax2(o, ad), R);
      } else if (A.GetType() == GeomAbs_Plane && r.next() % 2) {
        gp_Ax3 pa = A.Plane().Position();
        gp_Pnt o = p[0].Translated(gp_Vec(pa.Direction()) * r.uniform(-4, 4));
        gp_Dir ad = r.next() % 2 ? pa.Direction() : gp_Dir(pa.Direction().XYZ() + anyDir(r).XYZ() * 0.7);
        put(e, 1.0, gp_Ax2(o, ad), R);
      } else {
        put(e, 1.0, gp_Ax2(p[0], anyDir(r)), R);
      }
      break;
    }
    case 3: { // hyperbola, often over a plane
      gp_Dir ad = A.GetType() == GeomAbs_Plane && r.next() % 2 ? A.Plane().Axis().Direction() : anyDir(r);
      put(e, 3.0, gp_Ax2(p[0].Translated(gp_Vec(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2))), ad), r.uniform(0.5, 6), r.uniform(0.5, 6));
      break;
    }
    case 4: // ellipse or parabola
      ext::genElem(r, e, r.next() % 2 ? 2 : 4);
      break;
    default: { // free form (Bezier, B-spline, trimmed, offset)
      static const int fams[] = {5, 6, 7, 8, 9};
      ext::genCurve(r, e, fams[r.next() % 5]);
      break;
    }
  }
}

int main(int argc, char **argv) {
  int perFam = argc > 1 ? atoi(argv[1]) : 50;
  Rng r(0xE2C5);
  oracle::Out out;
  out.begin("extrema2_cs");
  std::vector<CsJob> jobs;
  static const int fams[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16};
  const int nf = sizeof(fams) / sizeof(fams[0]);
  for (int fi = 0; fi < nf; ++fi) {
    for (int c = 0; c < perFam; ++c) {
      int fam = fams[fi];
      FaceInfo info;
      TopoDS_Shape F0 = face(r, fam, info);
      std::string text;
      TopoDS_Shape S = ba::roundTrip(F0, text);
      TopExp_Explorer ex(S, TopAbs_FACE);
      TopoDS_Face F = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface A(F, true);
      occ::handle<Geom_Surface> GS = BRep_Tool::Surface(F);
      double u1 = A.FirstUParameter(), u2 = A.LastUParameter(), v1 = A.FirstVParameter(), v2 = A.LastVParameter();
      static const int kinds[] = {0, 0, 1, 1, 2, 2, 2, 3, 4, 5, 5};
      int kind = kinds[r.next() % (sizeof(kinds) / sizeof(kinds[0]))];
      V e;
      occ::handle<Geom_Curve> C;
      try {
        genCurveFor(r, e, A, info, kind);
        C = ext::decode(e);
      } catch (const Standard_Failure &) {
        --c;
        continue;
      }
      if (C.IsNull()) { --c; continue; }
      double f = C->FirstParameter(), l = C->LastParameter();
      bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
      bool keepInf = inf && kind <= 1 && r.next() % 3 == 0;
      bool hyp = !occ::down_cast<Geom_Hyperbola>(C).IsNull();
      if (Precision::IsInfinite(f)) f = hyp ? -2 : -r.uniform(5, 40);
      if (Precision::IsInfinite(l)) l = hyp ? 2 : r.uniform(5, 40);
      if (!(l > f)) { --c; continue; }
      GeomAdaptor_Curve AC = keepInf ? GeomAdaptor_Curve(C) : GeomAdaptor_Curve(C, f, l);
      std::string recs;
      auto add = [&](const std::string &j, const V &a) {
        std::string s = j;
        s.insert(s.size() - 1, ",\"a\":" + oracle::arr(a));
        if (!recs.empty()) recs += ",";
        recs += s;
      };
      for (int k = 0; k < 2; ++k) {
        double t1 = AC.FirstParameter(), t2 = AC.LastParameter();
        double su1 = u1, su2 = u2, sv1 = v1, sv2 = v2;
        if (k == 1) {
          if (r.next() % 2 && !keepInf) { t1 = r.uniform(f, l); t2 = r.uniform(t1, l); }
          if (r.next() % 3 == 0) { double a = clampLo(u1), b = clampHi(u2); su1 = r.uniform(a, b); su2 = r.uniform(su1, b); }
        }
        double tolc = r.next() % 3 == 0 ? 1e-7 : 1e-9, tols = r.next() % 3 == 0 ? 1e-7 : 1e-9;
        V a{t1, t2, su1, su2, sv1, sv2, tolc, tols};
        {
          Rec R;
          R.q([&](V &o) {
            Extrema_ExtCS E(AC, A, t1, t2, su1, su2, sv1, sv2, tolc, tols);
            put(o, E.IsDone() ? 1.0 : 0.0);
            if (!E.IsDone()) return;
            int n = E.NbExt();
            put(o, E.IsParallel() ? 1.0 : 0.0, (double)n);
            for (int i = 1; i <= n; ++i) put(o, E.SquareDistance(i));
            if (E.IsParallel()) return;
            for (int i = 1; i <= n; ++i) {
              Extrema_POnCurv pc; Extrema_POnSurf ps;
              E.Points(i, pc, ps);
              double u, v; ps.Parameter(u, v);
              put(o, pc.Parameter(), pc.Value(), u, v, ps.Value());
            }
          });
          add(R.json("cs", {}), a);
        }
        if (k == 0) jobs.push_back(CsJob{C, AC, A, {t1, t2, su1, su2, sv1, sv2, tolc, tols}});
        {
          Rec R;
          CountCurve K(AC);
          R.q([&](V &o) {
            Extrema_ExtCS E(K, A, t1, t2, su1, su2, sv1, sv2, tolc, tols);
            put(o, (double)K.n, (double)K.k0, (double)K.k1, (double)K.k2, (double)K.kn, E.IsDone() ? 1.0 : 0.0);
            if (E.IsDone()) put(o, (double)E.NbExt());
          });
          add(R.json("csn", {}), a);
        }
      }
      {
        double a1 = f, a2 = l;
        V a{a1, a2, u1, u2, v1, v2};
        Rec R;
        R.q([&](V &o) {
          GeomAPI_ExtremaCurveSurface G(C, GS, a1, a2, u1, u2, v1, v2);
          int n = G.NbExtrema();
          put(o, (double)n);
          for (int i = 1; i <= n; ++i) {
            gp_Pnt P, Q; double t, u, v;
            G.Points(i, P, Q); G.Parameters(i, t, u, v);
            put(o, G.Distance(i), t, u, v, P, Q);
          }
          if (n > 0) {
            gp_Pnt P, Q; double t, u, v;
            G.NearestPoints(P, Q); G.LowerDistanceParameters(t, u, v);
            put(o, G.LowerDistance(), t, u, v, P, Q);
          }
        });
        add(R.json("api", {}), a);
      }
      for (int k = 0; k < 2; ++k) {
        double t = r.uniform(AC.FirstParameter() < -1e9 ? f : AC.FirstParameter(), AC.LastParameter() > 1e9 ? l : AC.LastParameter());
        double u = r.uniform(clampLo(u1), clampHi(u2)), v = r.uniform(clampLo(v1), clampHi(v2));
        double tol1 = 1e-9, tol2 = r.next() % 2 ? 1e-9 : 1e-7;
        V a{t, u, v, tol1, tol2};
        Rec R;
        R.q([&](V &o) {
          Extrema_GenLocateExtCS L(AC, A, t, u, v, tol1, tol2);
          put(o, L.IsDone() ? 1.0 : 0.0);
          if (!L.IsDone()) return;
          double su, sv; L.PointOnSurface().Parameter(su, sv);
          put(o, L.SquareDistance(), L.PointOnCurve().Parameter(), L.PointOnCurve().Value(), su, sv, L.PointOnSurface().Value());
        });
        add(R.json("loc", {}), a);
      }
      out.case_("{\"brep\":" + ba::jstr(text) + ",\"fam\":" + std::to_string(fam) + ",\"kind\":" + std::to_string(kind) +
                ",\"c\":" + oracle::arr(e) + ",\"b\":" + oracle::arr(V{f, l, keepInf ? 1.0 : 0.0}) + ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
  if (std::getenv("E2_BENCH"))
    benchJobs<CsJob>("ExtCS (first cs record)", jobs, [](CsJob &j) {
      try {
        Extrema_ExtCS E(j.AC, j.A, j.a[0], j.a[1], j.a[2], j.a[3], j.a[4], j.a[5], j.a[6], j.a[7]);
        return E.IsDone() && E.NbExt() > 0 ? E.SquareDistance(1) : 0.0;
      } catch (const Standard_Failure &) {
        return 0.0;
      }
    });
}
