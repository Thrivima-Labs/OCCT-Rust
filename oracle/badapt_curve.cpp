// BRepAdaptor_Curve(E), BRepAdaptor_Curve(E, F) (an Adaptor3d_CurveOnSurface in the face's location) and
// BRepAdaptor_Curve2d(E, F) on the edges of random shapes (badapt_common.hxx): solids, faces on elementary,
// B-spline, extrusion and revolution surfaces, faces with free pcurve-only edges (iso lines, lines across
// B-spline knots and out of the face's box, circles, B-spline pcurves), wires; sometimes an edge with no geometry
// (BRepAdaptor_Curve throws NullObject). Records: "e" (i = [edge index in TopExp::MapShapes]), "ef" and "c2d"
// (i = [face index in explorer order, edge index]).
#include "badapt_common.hxx"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Curve2d.hxx>

using namespace ba;

static void curve2dQueries(Rec &R, const BRepAdaptor_Curve2d &c) {
  double f = c.FirstParameter(), l = c.LastParameter();
  R.q([&](V &o) { put(o, f, l, (double)c.GetType(), (double)c.Continuity()); });
  for (int k = 0; k <= 4; ++k) {
    double t = f + (l - f) * k / 4;
    R.q([&](V &o) {
      gp_Pnt2d p; gp_Vec2d v1, v2, v3;
      c.D3(t, p, v1, v2, v3);
      o.push_back(p.X()); o.push_back(p.Y());
      for (auto *v : {&v1, &v2, &v3}) { o.push_back(v->X()); o.push_back(v->Y()); }
    });
  }
}

int main() {
  oracle::Out out;
  out.begin("badapt_curve");
  Rng r(0xbada9c);
  std::map<std::string, int> counts;
  for (int i = 0; i < 180; ++i) {
    TopoDS_Shape s;
    try {
      switch (i % 5) {
        case 0: s = solid(r); break;
        case 1: s = face(r); break;
        case 2: case 3: s = faceWithPcurves(r); break;
        default: s = wireShape(r);
      }
      if (i % 17 == 0) {
        BRep_Builder B; TopoDS_Compound C; B.MakeCompound(C); B.Add(C, s);
        TopoDS_Edge E; B.MakeEdge(E); B.Add(C, E);
        s = C;
      }
      s = place(r, s);
    } catch (const Standard_Failure &) { continue; }
    std::string text;
    TopoDS_Shape S = roundTrip(s, text);
    TopTools_IndexedMapOfShape M;
    TopExp::MapShapes(S, TopAbs_EDGE, M);
    std::string js = "{\"brep\":" + jstr(text) + ",\"recs\":[";
    bool first = true;
    auto emit = [&](const std::string &rec) { js += (first ? "" : ",") + rec; first = false; };
    int ne = M.Extent();
    int pick = std::min(ne, 6);
    for (int k = 0; k < pick; ++k) {
      int idx = 1 + k * ne / pick;
      const TopoDS_Edge &E = TopoDS::Edge(M(idx));
      Rec R;
      BRepAdaptor_Curve c;
      bool ok = true;
      R.q([&](V &o) { c.Initialize(E); o.push_back(c.Tolerance()); });
      if (R.x.empty()) curveQueries(R, c, false); else ok = false;
      (void)ok;
      emit(R.json("e", {idx}));
      counts["e"]++;
    }
    int fi = 0;
    for (TopExp_Explorer fx(S, TopAbs_FACE); fx.More() && fi < 4; fx.Next(), ++fi) {
      const TopoDS_Face &F = TopoDS::Face(fx.Current());
      std::vector<int> cand;
      std::vector<int> own;
      for (TopExp_Explorer ex(F, TopAbs_EDGE); ex.More(); ex.Next()) own.push_back(M.FindIndex(ex.Current()));
      for (int k = 0; k < (int)std::min<size_t>(own.size(), 4); ++k) cand.push_back(own[k * own.size() / std::min<size_t>(own.size(), 4)]);
      int extra = 0;
      for (int idx = 1; idx <= ne && extra < 6; ++idx) {
        if (std::find(own.begin(), own.end(), idx) != own.end()) continue;
        double a, b;
        bool stored = false;
        // Only stored pcurves: projecting another face's edge on a plane often needs ProjLib's approximation,
        // which occt-extrema does not port.
        if (BRep_Tool::CurveOnSurface(TopoDS::Edge(M(idx)), F, a, b, &stored).IsNull() || !stored) continue;
        cand.push_back(idx); extra++;
      }
      // The edges as the face's explorer gives them (with their orientation in the face).
      std::vector<TopoDS_Edge> es;
      for (int idx : cand) {
        TopoDS_Edge E = TopoDS::Edge(M(idx));
        for (TopExp_Explorer ex(F, TopAbs_EDGE); ex.More(); ex.Next())
          if (ex.Current().IsSame(E)) { E = TopoDS::Edge(ex.Current()); break; }
        es.push_back(E);
      }
      for (size_t k = 0; k < es.size(); ++k) {
        const TopoDS_Edge &E = es[k];
        int ori = (int)E.Orientation();
        Rec R;
        BRepAdaptor_Curve c;
        R.q([&](V &o) { c.Initialize(E, F); o.push_back(c.Tolerance()); });
        if (R.x.empty()) curveQueries(R, c, false);
        emit(R.json("ef", {fi, cand[k], ori}));
        counts["ef"]++;
        double a, b;
        if (!BRep_Tool::CurveOnSurface(E, F, a, b).IsNull()) {
          Rec R2;
          BRepAdaptor_Curve2d c2(E, F);
          curve2dQueries(R2, c2);
          emit(R2.json("c2d", {fi, cand[k], ori}));
          counts["c2d"]++;
        }
      }
    }
    js += "]}";
    out.case_(js);
  }
  out.end();
  for (auto &c : counts) std::fprintf(stderr, "%-10s %d\n", c.first.c_str(), c.second);
}
