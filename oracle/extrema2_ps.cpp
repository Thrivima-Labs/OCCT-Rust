// Oracle for occt-extrema2 point/surface: Extrema_ExtPS (every surface kind: elementary, extrusion and revolution
// analytic and generic, B-spline, Bezier, offset), Extrema_GenExtPS directly (grid sizes, ExtFlag MIN/MAX/MINMAX,
// ExtAlgo Grad/Tree), and GeomAPI_ProjectPointOnSurf, on BRepAdaptor_Surface of faces read back from .brep text.
//
// A case is {"brep":text,"fam":family,"recs":[...]}; a record {"k","i","a","v","x"} (ba::Rec) runs the queries
// on one object in order: "a" holds the parameters then the points, one query per point (Perform on the same
// object, so grids and trees built by the first query are reused, as OCCT does).
//   "ps"   i = [flag, algo]          a = [tol, x,y,z...]          per point: putExt(Extrema_ExtPS)
//   "gen"  i = [flag, algo, nu, nv]  a = [tolu, tolv, x,y,z...]   per point: putExt(Extrema_GenExtPS)
//   "proj" i = [algo]                a = [tol, x,y,z...]          per point: n, (u, v, P, dist)*, lower (u, v, d)
//   "loc"  i = [distance criteria]   a = [tolu, tolv, (x,y,z,u0,v0)...]  per point: done, (u, v, P, d2, IsMinDist)
#include "extrema2_common.hxx"
#include <Extrema_GenLocateExtPS.hxx>

using namespace e2;

static double tolPick(Rng &r) {
  switch (r.next() % 4) {
    case 0: return 1e-9;
    case 1: return 1e-5;
    default: return 1e-7;
  }
}

int main(int argc, char **argv) {
  int perFam = argc > 1 ? atoi(argv[1]) : 30;
  Rng r(0xE27A5);
  oracle::Out out;
  out.begin("extrema2_ps");
  static const int fams[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 9, 10, 10, 10, 11, 12, 13, 13, 14, 16};
  const int nf = sizeof(fams) / sizeof(fams[0]);
  for (int fi = 0; fi < nf; ++fi) {
    for (int c = 0; c < perFam; ++c) {
      int fam = fams[fi];
      FaceInfo info;
      TopoDS_Shape F0 = face(r, fam, info);
      TopoDS_Shape placed = F0;
      bool moved = r.next() % 3 == 0;
      if (moved) {
        gp_Trsf t = ba::rigid(r);
        placed = F0.Moved(TopLoc_Location(t));
        if (info.hasAxis) info.axis.Transform(t);
      }
      std::string text;
      TopoDS_Shape S = ba::roundTrip(placed, text);
      TopExp_Explorer ex(S, TopAbs_FACE);
      TopoDS_Face F = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface A(F, true);
      std::string recs;
      auto add = [&](const std::string &j) { if (!recs.empty()) recs += ","; recs += j; };

      for (int k = 0; k < 3; ++k) {
        int flag = (int)(r.next() % 3), algo = (int)(r.next() % 2);
        if (k == 0) { flag = 2; algo = 0; }
        double tol = tolPick(r);
        std::vector<gp_Pnt> pts = points(r, A, info, 6);
        Rec R;
        V a{tol};
        for (auto &p : pts) put(a, p);
        Extrema_ExtPS E;
        E.SetFlag((Extrema_ExtFlag)flag);
        E.SetAlgo((Extrema_ExtAlgo)algo);
        bool init = true;
        R.q([&](V &o) { E.Initialize(A, A.FirstUParameter(), A.LastUParameter(), A.FirstVParameter(), A.LastVParameter(), tol, tol); o.push_back(1); });
        if (R.x.empty()) {
          for (auto &p : pts) R.q([&](V &o) { E.Perform(p); putExt(o, E); });
        } else init = false;
        (void)init;
        std::string j = R.json("ps", {flag, algo});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        int flag = (int)(r.next() % 3), algo = (int)(r.next() % 2);
        int nu = 2 + (int)(r.next() % 40), nv = 2 + (int)(r.next() % 40);
        double tolu = tolPick(r), tolv = tolPick(r);
        std::vector<gp_Pnt> pts = points(r, A, info, 5);
        Rec R;
        V a{tolu, tolv};
        for (auto &p : pts) put(a, p);
        double u1 = clampLo(A.FirstUParameter()), u2 = clampHi(A.LastUParameter());
        double v1 = clampLo(A.FirstVParameter()), v2 = clampHi(A.LastVParameter());
        Extrema_GenExtPS G;
        G.SetFlag((Extrema_ExtFlag)flag);
        G.SetAlgo((Extrema_ExtAlgo)algo);
        R.q([&](V &o) { G.Initialize(A, nu, nv, u1, u2, v1, v2, tolu, tolv); o.push_back(1); });
        if (R.x.empty())
          for (auto &p : pts) R.q([&](V &o) { G.Perform(p); putExt(o, G); });
        std::string j = R.json("gen", {flag, algo, nu, nv});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        int algo = (int)(r.next() % 2);
        double tol = tolPick(r);
        std::vector<gp_Pnt> pts = points(r, A, info, 4);
        Rec R;
        V a{tol};
        for (auto &p : pts) put(a, p);
        occ::handle<Geom_Surface> GS = BRep_Tool::Surface(F);
        double u1 = A.FirstUParameter(), u2 = A.LastUParameter(), v1 = A.FirstVParameter(), v2 = A.LastVParameter();
        for (auto &p : pts)
          R.q([&](V &o) {
            GeomAPI_ProjectPointOnSurf P(p, GS, u1, u2, v1, v2, tol, (Extrema_ExtAlgo)algo);
            int n = P.NbPoints();
            put(o, (double)n);
            for (int i = 1; i <= n; ++i) {
              double u, v; P.Parameters(i, u, v);
              put(o, u, v, P.Point(i), P.Distance(i));
            }
            if (n > 0) { double u, v; P.LowerDistanceParameters(u, v); put(o, u, v, P.LowerDistance()); }
          });
        std::string j = R.json("proj", {algo});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        int crit = (int)(r.next() % 2);
        double tolu = tolPick(r), tolv = tolPick(r);
        std::vector<gp_Pnt> pts = points(r, A, info, 4);
        double u1 = clampLo(A.FirstUParameter()), u2 = clampHi(A.LastUParameter());
        double v1 = clampLo(A.FirstVParameter()), v2 = clampHi(A.LastVParameter());
        Rec R;
        V a{tolu, tolv};
        Extrema_GenLocateExtPS L(A, tolu, tolv);
        for (auto &p : pts) {
          double u0 = r.uniform(u1, u2), v0 = r.uniform(v1, v2);
          put(a, p, u0, v0);
          R.q([&](V &o) {
            L.Perform(p, u0, v0, crit == 1);
            put(o, L.IsDone() ? 1.0 : 0.0);
            if (L.IsDone()) {
              double u, v; L.Point().Parameter(u, v);
              put(o, u, v, L.Point().Value(), L.SquareDistance());
              put(o, Extrema_GenLocateExtPS::IsMinDist(p, A, u, v) ? 1.0 : 0.0);
            }
          });
        }
        std::string j = R.json("loc", {crit});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      out.case_("{\"fam\":" + std::to_string(fam) + ",\"brep\":" + ba::jstr(text) + ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
  return 0;
}
