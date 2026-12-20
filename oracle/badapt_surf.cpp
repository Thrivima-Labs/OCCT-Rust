// BRepAdaptor_Surface(F, true / false) on the faces of random shapes (badapt_common.hxx), and
// GeomAdaptor_SurfaceOfLinearExtrusion / GeomAdaptor_SurfaceOfRevolution built on a BRepAdaptor_Curve of an edge:
// directions and axes random or chosen to make the swept surface a plane, cylinder, cone, sphere or torus (GetType
// recognition), or to put the meridian on the axis (Load throws). Records: "s" / "su" (i = [face index in explorer
// order]), "ext" / "rev" (i = [edge index in TopExp::MapShapes]; "a" holds the direction or the axis).
#include "badapt_common.hxx"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <GeomAdaptor_SurfaceOfLinearExtrusion.hxx>
#include <GeomAdaptor_SurfaceOfRevolution.hxx>

using namespace ba;

int main() {
  oracle::Out out;
  out.begin("badapt_surf");
  Rng r(0x5afe);
  std::map<std::string, int> counts;
  for (int i = 0; i < 90; ++i) {
    TopoDS_Shape s;
    try {
      switch (i % 4) {
        case 0: s = solid(r); break;
        case 1: case 2: s = face(r); break;
        default: s = wireShape(r);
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
    int fi = 0;
    for (TopExp_Explorer fx(S, TopAbs_FACE); fx.More() && fi < 3; fx.Next(), ++fi) {
      const TopoDS_Face &F = TopoDS::Face(fx.Current());
      for (int restr = 1; restr >= 0; --restr) {
        Rec R;
        BRepAdaptor_Surface a(F, restr == 1);
        R.q([&](V &o) { o.push_back(a.Tolerance()); });
        surfQueries(R, a);
        emit(R.json(restr ? "s" : "su", {fi}));
        counts[restr ? "s" : "su"]++;
      }
    }
    int ne = M.Extent();
    int pick = std::min(ne, 2);
    for (int k = 0; k < pick; ++k) {
      int idx = 1 + k * ne / pick;
      const TopoDS_Edge &E = TopoDS::Edge(M(idx));
      occ::handle<BRepAdaptor_Curve> c = new BRepAdaptor_Curve();
      try { c->Initialize(E); } catch (const Standard_Failure &) { continue; }
      double f = c->FirstParameter(), l = c->LastParameter();
      gp_Pnt p0 = c->Value(f), pm = c->Value(0.5 * (f + l));
      gp_Vec t0; gp_Pnt q; c->D1(f, q, t0);
      // Extrusion: random, or along the curve's plane normal (plane / cylinder recognition).
      {
        gp_Dir d = bdir(r);
        int mode = (int)(r.next() % 3);
        if (mode == 1 && c->GetType() == GeomAbs_Circle) d = c->Circle().Axis().Direction();
        if (mode == 1 && c->GetType() == GeomAbs_Line) {
          gp_Dir ld = c->Line().Direction();
          if (!ld.IsParallel(d, 1e-3)) d = gp_Dir(ld.Crossed(d));
        }
        if (mode == 2 && c->GetType() == GeomAbs_Line) d = c->Line().Direction();  // degenerate: along the line
        Rec R;
        GeomAdaptor_SurfaceOfLinearExtrusion a(c, d);
        surfQueries(R, a);
        V av; put(av, d);
        emit("{\"a\":" + oracle::arr(av) + "," + R.json("ext", {idx}).substr(1));
        counts["ext"]++;
      }
      // Revolution: random axis; through the circle's centre along a diameter (sphere) or in its plane (torus);
      // parallel to a line (cylinder), crossing it (cone), the line itself (throws).
      {
        gp_Ax1 ax(gpo::pnt(r), bdir(r));
        int mode = (int)(r.next() % 4);
        if (c->GetType() == GeomAbs_Circle) {
          gp_Circ ci = c->Circle();
          if (mode == 1) ax = gp_Ax1(ci.Location(), ci.XAxis().Direction());
          if (mode == 2) ax = gp_Ax1(gp_Pnt(ci.Location().XYZ() + ci.XAxis().Direction().XYZ() * (ci.Radius() * 3)), ci.YAxis().Direction());
        } else if (c->GetType() == GeomAbs_Line) {
          gp_Lin li = c->Line();
          gp_Dir n = bdir(r);
          if (li.Direction().IsParallel(n, 1e-3)) n = gp_Dir(n.X() + 1, n.Y() - 2, n.Z() + 0.5);
          gp_Dir off(li.Direction().Crossed(n));
          if (mode == 1) ax = gp_Ax1(gp_Pnt(li.Location().XYZ() + off.XYZ() * 5), li.Direction());
          if (mode == 2) ax = gp_Ax1(gp_Pnt(p0.XYZ() + off.XYZ() * 5), gp_Dir(gp_Vec(gp_Pnt(p0.XYZ() + off.XYZ() * 5), pm)));
          if (mode == 3) ax = li.Position();
        } else if (mode == 3) {
          ax = gp_Ax1(p0, gp_Dir(gp_Vec(p0, pm).Magnitude() > 1e-9 ? gp_Vec(p0, pm) : gp_Vec(0, 0, 1)));
        }
        Rec R;
        occ::handle<GeomAdaptor_SurfaceOfRevolution> a;
        R.q([&](V &) { a = new GeomAdaptor_SurfaceOfRevolution(c, ax); });
        if (R.x.empty()) {
          R.q([&](V &o) { put(o, a->Axis()); });
          surfQueries(R, *a);
        }
        V av; put(av, ax);
        emit("{\"a\":" + oracle::arr(av) + "," + R.json("rev", {idx}).substr(1));
        counts["rev"]++;
      }
    }
    js += "]}";
    out.case_(js);
  }
  out.end();
  for (auto &c : counts) std::fprintf(stderr, "%-10s %d\n", c.first.c_str(), c.second);
}
