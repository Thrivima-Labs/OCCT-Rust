// Oracle for occt-extrema2 surface/surface: Extrema_ExtSS (plane/plane through Extrema_ExtElSS, every other pair
// through Extrema_GenExtSS: 20x20 grids, math_BFGS from the closest pair, math_FunctionSetRoot from the farthest),
// GeomAPI_ExtremaSurfaceSurface and Extrema_GenLocateExtSS, on BRepAdaptor_Surface of two faces read back from
// .brep text (the faces of extrema2_ps). Half the pairs are a face and a moved copy of it (parallel planes,
// coaxial cylinders, offset free-form patches: many near-equal minima).
//
// A case is {"brep1","brep2","fam1","fam2","recs"}; records (ba::Rec):
//   "ss"  a = [u1a, u1b, v1a, v1b, u2a, u2b, v2a, v2b, tol1, tol2]: done, parallel, n, sq*, (u1, v1, P1, u2, v2, P2)*
//   "api" a = the 8 bounds (BRep_Tool::Surface of both faces): n, (d, u1, v1, u2, v2, P1, P2)*, lower
//   "loc" a = [u1, v1, u2, v2, tol1, tol2]: done, sq, u1, v1, P1, u2, v2, P2
#include "extrema2_common.hxx"
#include <Extrema_ExtSS.hxx>
#include <Extrema_GenLocateExtSS.hxx>
#include <GeomAPI_ExtremaSurfaceSurface.hxx>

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

struct SsJob {
  BRepAdaptor_Surface A1, A2;
  double a[10];
};

int main(int argc, char **argv) {
  int perFam = argc > 1 ? atoi(argv[1]) : 50;
  Rng r(0xE255);
  oracle::Out out;
  out.begin("extrema2_ss");
  std::vector<SsJob> jobs;
  static const int fams[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16};
  const int nf = sizeof(fams) / sizeof(fams[0]);
  for (int fi = 0; fi < nf; ++fi) {
    for (int c = 0; c < perFam; ++c) {
      int fam1 = fams[fi];
      bool copy = r.next() % 2 == 0;
      int fam2 = copy ? fam1 : fams[r.next() % nf];
      FaceInfo i1, i2;
      TopoDS_Shape F1, F2;
      try {
        F1 = face(r, fam1, i1);
        F2 = copy ? F1 : face(r, fam2, i2);
      } catch (const Standard_Failure &) {
        --c;
        continue;
      }
      gp_Trsf t;
      switch (r.next() % 3) {
        case 0: t.SetTranslation(gp_Vec(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3))); break;
        case 1: t.SetRotation(gp_Ax1(gp_Pnt(r.uniform(-2, 2), 0, 0), gpo::dir(r)), r.uniform(-0.3, 0.3)); break;
        default: t = ba::rigid(r);
      }
      if (copy) F2 = F2.Moved(TopLoc_Location(t));
      std::string text1, text2;
      TopoDS_Shape S1 = ba::roundTrip(F1, text1), S2 = ba::roundTrip(F2, text2);
      TopoDS_Face G1 = TopoDS::Face(TopExp_Explorer(S1, TopAbs_FACE).Current());
      TopoDS_Face G2 = TopoDS::Face(TopExp_Explorer(S2, TopAbs_FACE).Current());
      BRepAdaptor_Surface A1(G1, true), A2(G2, true);
      std::string recs;
      auto add = [&](const std::string &j, const V &a) {
        std::string s = j;
        s.insert(s.size() - 1, ",\"a\":" + oracle::arr(a));
        if (!recs.empty()) recs += ",";
        recs += s;
      };
      double b1[4] = {A1.FirstUParameter(), A1.LastUParameter(), A1.FirstVParameter(), A1.LastVParameter()};
      double b2[4] = {A2.FirstUParameter(), A2.LastUParameter(), A2.FirstVParameter(), A2.LastVParameter()};
      for (int k = 0; k < 2; ++k) {
        double q1[4], q2[4];
        for (int i = 0; i < 4; ++i) { q1[i] = b1[i]; q2[i] = b2[i]; }
        if (k == 1 && r.next() % 2) { double lo = clampLo(b1[0]), hi = clampHi(b1[1]); q1[0] = r.uniform(lo, hi); q1[1] = r.uniform(q1[0], hi); }
        double tol1 = r.next() % 3 == 0 ? 1e-7 : 1e-9, tol2 = r.next() % 3 == 0 ? 1e-7 : 1e-9;
        V a{q1[0], q1[1], q1[2], q1[3], q2[0], q2[1], q2[2], q2[3], tol1, tol2};
        Rec R;
        R.q([&](V &o) {
          Extrema_ExtSS E(A1, A2, q1[0], q1[1], q1[2], q1[3], q2[0], q2[1], q2[2], q2[3], tol1, tol2);
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          int n = E.NbExt();
          put(o, E.IsParallel() ? 1.0 : 0.0, (double)n);
          for (int i = 1; i <= n; ++i) put(o, E.SquareDistance(i));
          if (E.IsParallel()) return;
          for (int i = 1; i <= n; ++i) {
            Extrema_POnSurf p1, p2;
            E.Points(i, p1, p2);
            double u1, v1, u2, v2;
            p1.Parameter(u1, v1); p2.Parameter(u2, v2);
            put(o, u1, v1, p1.Value(), u2, v2, p2.Value());
          }
        });
        add(R.json("ss", {}), a);
        if (k == 0) jobs.push_back(SsJob{A1, A2, {q1[0], q1[1], q1[2], q1[3], q2[0], q2[1], q2[2], q2[3], tol1, tol2}});
      }
      if (!Precision::IsInfinite(b1[0]) && !Precision::IsInfinite(b1[1]) && !Precision::IsInfinite(b1[2]) && !Precision::IsInfinite(b1[3]) &&
          !Precision::IsInfinite(b2[0]) && !Precision::IsInfinite(b2[1]) && !Precision::IsInfinite(b2[2]) && !Precision::IsInfinite(b2[3])) {
        occ::handle<Geom_Surface> GS1 = BRep_Tool::Surface(G1), GS2 = BRep_Tool::Surface(G2);
        V a{b1[0], b1[1], b1[2], b1[3], b2[0], b2[1], b2[2], b2[3]};
        Rec R;
        R.q([&](V &o) {
          GeomAPI_ExtremaSurfaceSurface G(GS1, GS2, b1[0], b1[1], b1[2], b1[3], b2[0], b2[1], b2[2], b2[3]);
          int n = G.NbExtrema();
          put(o, (double)n);
          for (int i = 1; i <= n; ++i) {
            gp_Pnt P, Q; double u1, v1, u2, v2;
            G.Points(i, P, Q); G.Parameters(i, u1, v1, u2, v2);
            put(o, G.Distance(i), u1, v1, u2, v2, P, Q);
          }
          if (n > 0) {
            gp_Pnt P, Q; double u1, v1, u2, v2;
            G.NearestPoints(P, Q); G.LowerDistanceParameters(u1, v1, u2, v2);
            put(o, G.LowerDistance(), u1, v1, u2, v2, P, Q);
          }
        });
        add(R.json("api", {}), a);
      }
      for (int k = 0; k < 2; ++k) {
        double u1 = r.uniform(clampLo(b1[0]), clampHi(b1[1])), v1 = r.uniform(clampLo(b1[2]), clampHi(b1[3]));
        double u2 = r.uniform(clampLo(b2[0]), clampHi(b2[1])), v2 = r.uniform(clampLo(b2[2]), clampHi(b2[3]));
        double tol1 = 1e-9, tol2 = r.next() % 2 ? 1e-9 : 1e-7;
        V a{u1, v1, u2, v2, tol1, tol2};
        Rec R;
        R.q([&](V &o) {
          Extrema_GenLocateExtSS L(A1, A2, u1, v1, u2, v2, tol1, tol2);
          put(o, L.IsDone() ? 1.0 : 0.0);
          if (!L.IsDone()) return;
          double a1, c1, a2, c2;
          L.PointOnS1().Parameter(a1, c1); L.PointOnS2().Parameter(a2, c2);
          put(o, L.SquareDistance(), a1, c1, L.PointOnS1().Value(), a2, c2, L.PointOnS2().Value());
        });
        add(R.json("loc", {}), a);
      }
      out.case_("{\"fam1\":" + std::to_string(fam1) + ",\"fam2\":" + std::to_string(fam2) + ",\"brep1\":" + ba::jstr(text1) +
                ",\"brep2\":" + ba::jstr(text2) + ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
  if (std::getenv("E2_BENCH"))
    benchJobs<SsJob>("ExtSS (first ss record)", jobs, [](SsJob &j) {
      try {
        Extrema_ExtSS E(j.A1, j.A2, j.a[0], j.a[1], j.a[2], j.a[3], j.a[4], j.a[5], j.a[6], j.a[7], j.a[8], j.a[9]);
        return E.IsDone() && E.NbExt() > 0 ? E.SquareDistance(1) : 0.0;
      } catch (const Standard_Failure &) {
        return 0.0;
      }
    });
}
