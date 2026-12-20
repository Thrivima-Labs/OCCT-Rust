// BRepTools_WireExplorer (without and with the face) and BRepAdaptor_CompCurve (whole and trimmed by the
// constructor's First/Last/Tol) on wires: polygon and line/arc/B-spline chains built with BRep_Builder in a
// shuffled order with flipped edges, open and closed, planar faces on polygons, and the wires of solids' faces
// (seams, degenerated edges at poles and apexes). Records: "w" / "wf" (i = [face index or -1, wire index]) and
// "c" / "ct". The arc-length parametrisation (IsAC = true) is not ported and not asked.
#include "badapt_common.hxx"
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepTools_WireExplorer.hxx>

using namespace ba;

int main() {
  oracle::Out out;
  out.begin("badapt_comp");
  Rng r(0xc0c0);
  std::map<std::string, int> counts;
  for (int i = 0; i < 260; ++i) {
    TopoDS_Shape s;
    try {
      switch (i % 4) {
        case 0: s = solid(r); break;
        case 1: s = face(r); break;
        default: s = wireShape(r);
      }
      s = place(r, s);
    } catch (const Standard_Failure &) { continue; }
    std::string text;
    TopoDS_Shape S = roundTrip(s, text);
    TopTools_IndexedMapOfShape M, MV;
    TopExp::MapShapes(S, TopAbs_EDGE, M);
    TopExp::MapShapes(S, TopAbs_VERTEX, MV);
    std::string js = "{\"brep\":" + jstr(text) + ",\"recs\":[";
    bool first = true;
    auto emit = [&](const std::string &rec) { js += (first ? "" : ",") + rec; first = false; };
    // (face index or -1, wire index in the explorer of the face or of the shape)
    std::vector<std::pair<int, int>> ws;
    std::vector<std::pair<TopoDS_Face, TopoDS_Wire>> wv;
    int fi = 0;
    for (TopExp_Explorer fx(S, TopAbs_FACE); fx.More() && fi < 4; fx.Next(), ++fi) {
      int wi = 0;
      for (TopExp_Explorer wx(fx.Current(), TopAbs_WIRE); wx.More(); wx.Next(), ++wi) {
        ws.push_back({fi, wi});
        wv.push_back({TopoDS::Face(fx.Current()), TopoDS::Wire(wx.Current())});
      }
    }
    if (ws.empty()) {
      int wi = 0;
      for (TopExp_Explorer wx(S, TopAbs_WIRE); wx.More(); wx.Next(), ++wi) {
        ws.push_back({-1, wi});
        wv.push_back({TopoDS_Face(), TopoDS::Wire(wx.Current())});
      }
    }
    for (size_t k = 0; k < ws.size(); ++k) {
      const TopoDS_Face &F = wv[k].first;
      const TopoDS_Wire &W = wv[k].second;
      for (int withFace = 0; withFace <= (F.IsNull() ? 0 : 1); ++withFace) {
        Rec R;
        BRepTools_WireExplorer ex;
        R.q([&](V &) { if (withFace) ex.Init(W, F); else ex.Init(W); });
        for (int n = 0; n < 60 && R.x.empty() && ex.More(); ++n) {
          R.q([&](V &o) {
            const TopoDS_Vertex &v = ex.CurrentVertex();
            put(o, (double)M.FindIndex(ex.Current()), (double)ex.Current().Orientation(), v.IsNull() ? 0.0 : (double)MV.FindIndex(v));
          });
          R.q([&](V &o) { o.push_back((double)ex.Orientation()); });
          R.q([&](V &) { ex.Next(); });
        }
        emit(R.json(withFace ? "wf" : "w", {ws[k].first, ws[k].second}));
        counts[withFace ? "wf" : "w"]++;
      }
      int nondeg = 0;
      for (TopExp_Explorer ex(W, TopAbs_EDGE); ex.More(); ex.Next())
        if (!BRep_Tool::Degenerated(TopoDS::Edge(ex.Current()))) nondeg++;
      if (nondeg == 0) continue;
      {
        Rec R;
        BRepAdaptor_CompCurve c;
        R.q([&](V &) { c.Initialize(W, false); });
        if (R.x.empty()) {
          curveQueries(R, c, true);
          double f = c.FirstParameter(), l = c.LastParameter();
          for (int j = 0; j <= 6; ++j) {
            double u = f + (l - f) * j / 6;
            R.q([&](V &o) { TopoDS_Edge E; double ue; c.Edge(u, E, ue); put(o, (double)M.FindIndex(E), (double)E.Orientation(), ue); });
          }
          double a = f + (l - f) * r.uniform(0, 0.45), b = l - (l - f) * r.uniform(0, 0.45);
          R.q([&](V &o) {
            occ::handle<Adaptor3d_Curve> h = c.Trim(a, b, 1e-9);
            double m = 0.5 * (h->FirstParameter() + h->LastParameter());
            gp_Pnt p; gp_Vec v1; h->D1(m, p, v1);
            put(o, h->FirstParameter(), h->LastParameter(), p, v1);
          });
        }
        emit(R.json("c", {ws[k].first, ws[k].second}));
        counts["c"]++;
        double f = R.x.empty() ? c.FirstParameter() : 0, l = R.x.empty() ? c.LastParameter() : 1;
        double a = f + (l - f) * r.uniform(0, 0.45), b = l - (l - f) * r.uniform(0, 0.45);
        if (r.next() % 4 == 0) a = std::floor(a) + (r.next() % 2 ? 0.0 : 1e-12);  // on / next to an edge boundary
        double tol = r.next() % 2 ? 1e-9 : r.uniform(0, 1e-3);
        Rec R2;
        BRepAdaptor_CompCurve c2;
        R2.q([&](V &) { c2.Initialize(W, false, a, b, tol); });
        if (R2.x.empty()) curveQueries(R2, c2, true);
        emit("{\"a\":" + oracle::arr({a, b, tol}) + "," + R2.json("ct", {ws[k].first, ws[k].second}).substr(1));
        counts["ct"]++;
      }
    }
    js += "]}";
    out.case_(js);
  }
  out.end();
  for (auto &c : counts) std::fprintf(stderr, "%-10s %d\n", c.first.c_str(), c.second);
}
