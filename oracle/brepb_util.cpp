// BRepLib::UpdateTolerances (verifyFaceTolerance false / true), BRepLib::UpdateInnerTolerances,
// BRepLib::CheckSameRange, BRepTools::OuterWire, BRepTools::IsReallyClosed, BRepLib_MakeSolid and
// BRepBuilderAPI_Transform (rigid, scaled, mirrored), BRepTools::Update on random
// shapes: primitives (box, wedge, cylinder, cone, sphere, torus, partial ones, sometimes moved), faces on every
// surface kind, planar faces with holes, prisms and revolutions; disturbed: vertex tolerances set below or above
// what they need, vertices moved off their edges, face tolerances changed, pcurve ranges shifted. Every op works
// on a fresh read of the input text (the utilities change the shape in place). Results: the shape written after
// the op ("s"), or a count / index ("e").
// "multiloc": a vertex TShape is used under two locations (prisms and revolutions of closed curves): then
// UpdateTolerances sets that TShape's tolerance once per location, in the iteration order of a DataMap hashed on
// TShape addresses, so OCCT's result (and this golden) changes from run to run; the test accepts either value.
#include "brepb_common.hxx"
#include <BRepLib_MakeFace.hxx>
#include <BRepLib_MakeSolid.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRep_TVertex.hxx>
#include <BRep_TFace.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Circle.hxx>
#include <TopTools_IndexedMapOfShape.hxx>

using namespace bb;

static TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

static TopoDS_Shape holedFace(Rng &r) {
  gp_Pln pl(bax3(r));
  occ::handle<Geom_Plane> S = new Geom_Plane(pl);
  auto poly = [&](double cu, double cv, double rad, int n, bool cw) {
    BRepLib_MakePolygon mp;
    for (int j = 0; j < n; ++j) {
      double a = 2 * M_PI * j / n * (cw ? -1 : 1) + 0.1;
      mp.Add(S->Value(cu + rad * std::cos(a), cv + rad * std::sin(a)));
    }
    mp.Close();
    return mp.Wire();
  };
  int nh = 1 + (int)(r.next() % 3);
  std::vector<TopoDS_Wire> ws;
  for (int k = 0; k < nh; ++k) ws.push_back(poly(-4 + 4 * k, r.uniform(-1, 1), r.uniform(0.3, 1.2), 3 + (int)(r.next() % 4), true));
  int at = (int)(r.next() % (nh + 1)); // the outer wire anywhere in the list
  ws.insert(ws.begin() + at, poly(0, 0, 10, 4 + (int)(r.next() % 3), false));
  BRepLib_MakeFace mf(S, ws[0], false);
  for (size_t k = 1; k < ws.size(); ++k) mf.Add(ws[k]);
  return mf.Shape();
}

static void disturb(Rng &r, const TopoDS_Shape &s) {
  BRep_Builder B;
  TopTools_IndexedMapOfShape vs, es, fs;
  TopExp::MapShapes(s, TopAbs_VERTEX, vs);
  TopExp::MapShapes(s, TopAbs_EDGE, es);
  TopExp::MapShapes(s, TopAbs_FACE, fs);
  for (int i = 1; i <= vs.Extent(); ++i) {
    occ::handle<BRep_TVertex> tv = occ::down_cast<BRep_TVertex>(vs(i).TShape());
    switch (r.next() % 6) {
      case 0: tv->Tolerance(1e-9); break;
      case 1: tv->Tolerance(r.uniform(1e-4, 1e-1)); break;
      case 2: tv->Pnt(tv->Pnt().Translated(gp_Vec(bdir(r)) * r.uniform(1e-6, 1e-2))); break;
      default: break;
    }
  }
  for (int i = 1; i <= fs.Extent(); ++i)
    if (r.next() % 3 == 0) occ::down_cast<BRep_TFace>(fs(i).TShape())->Tolerance(r.next() % 2 ? 1e-9 : r.uniform(1e-5, 1e-2));
  for (int i = 1; i <= es.Extent(); ++i) {
    if (r.next() % 8 != 0 || fs.Extent() == 0) continue;
    const TopoDS_Edge &e = TopoDS::Edge(es(i));
    TopExp_Explorer ex(s, TopAbs_FACE);
    for (; ex.More(); ex.Next()) {
      bool has = false;
      for (TopExp_Explorer ee(ex.Current(), TopAbs_EDGE); ee.More(); ee.Next()) if (ee.Current().IsSame(e)) has = true;
      if (!has) continue;
      double f, l;
      if (BRep_Tool::CurveOnSurface(e, TopoDS::Face(ex.Current()), f, l).IsNull()) continue;
      double d = r.next() % 2 ? 1e-9 : r.uniform(1e-4, 1e-1);
      try { B.Range(e, TopoDS::Face(ex.Current()), f + d, l); } catch (const Standard_Failure &) {} // a computed (planar) pcurve
      break;
    }
  }
}

int main() {
  oracle::Out out;
  out.begin("brepb_util");
  Rng r(0xb5eb5a);
  long nops = 0, ndone = 0, nthrown = 0;
  for (int ci = 0; ci < 300; ++ci) {
    TopoDS_Shape s;
    try {
      switch (ci % 4) {
        case 0: case 1: s = place(r, solid(r)); break;
        case 2: s = place(r, face(r)); break;
        default: s = holedFace(r);
      }
    } catch (const Standard_Failure &) { --ci; continue; }
    std::string t0;
    TopoDS_Shape s0 = roundTrip(s, t0);
    if (r.next() % 4 != 0) disturb(r, s0);
    std::string text0 = text(s0);
    bool multiloc = false;
    {
      std::map<const void *, TopLoc_Location> seen;
      for (TopExp_Explorer ex(s0, TopAbs_VERTEX); ex.More(); ex.Next()) {
        auto it = seen.find(ex.Current().TShape().get());
        if (it == seen.end()) seen[ex.Current().TShape().get()] = ex.Current().Location();
        else if (!it->second.IsEqual(ex.Current().Location())) multiloc = true;
      }
    }
    Ops ops;
    auto fresh = [&] { return readText(text0); };
    ops.op("utol", {0}, [&] { TopoDS_Shape x = fresh(); BRepLib::UpdateTolerances(x, false); return std::make_pair(0, x); });
    ops.op("utol", {1}, [&] { TopoDS_Shape x = fresh(); BRepLib::UpdateTolerances(x, true); return std::make_pair(0, x); });
    ops.op("update", {}, [&] { TopoDS_Shape x = fresh(); BRepTools::Update(x); return std::make_pair(0, x); });
    ops.op("uitol", {}, [&] { TopoDS_Shape x = fresh(); BRepLib::UpdateInnerTolerances(x); return std::make_pair(0, x); });
    static const double tols[] = {1e-12, 1e-7, 1e-3, 1};
    double tol = tols[r.next() % 4];
    ops.op("csr", {tol}, [&] {
      TopoDS_Shape x = fresh();
      TopTools_IndexedMapOfShape es;
      TopExp::MapShapes(x, TopAbs_EDGE, es);
      int n = 0;
      for (int i = 1; i <= es.Extent(); ++i) n += BRepLib::CheckSameRange(TopoDS::Edge(es(i)), tol) ? 1 : 0;
      return std::make_pair(n, TopoDS_Shape());
    });
    ops.op("outer", {}, [&] {
      TopoDS_Shape x = fresh();
      int code = 0, mul = 1;
      for (TopExp_Explorer ef(x, TopAbs_FACE); ef.More() && mul < (1 << 24); ef.Next(), mul *= 8) {
        TopoDS_Wire w = BRepTools::OuterWire(TopoDS::Face(ef.Current()));
        int k = 0, idx = 0;
        for (TopExp_Explorer ew(ef.Current(), TopAbs_WIRE); ew.More(); ew.Next()) { ++k; if (ew.Current().IsEqual(w)) idx = k; }
        code += mul * idx;
      }
      return std::make_pair(code, TopoDS_Shape());
    });
    ops.op("really", {}, [&] {
      TopoDS_Shape x = fresh();
      int n = 0;
      for (TopExp_Explorer ef(x, TopAbs_FACE); ef.More(); ef.Next())
        for (TopExp_Explorer ee(ef.Current(), TopAbs_EDGE); ee.More(); ee.Next())
          n += BRepTools::IsReallyClosed(TopoDS::Edge(ee.Current()), TopoDS::Face(ef.Current())) ? 1 : 0;
      return std::make_pair(n, TopoDS_Shape());
    });
    ops.op("solid", {}, [&] {
      TopoDS_Shape x = fresh();
      TopExp_Explorer ex(x, TopAbs_SHELL);
      if (x.ShapeType() == TopAbs_SOLID) {
        BRepLib_MakeSolid ms(TopoDS::Solid(x));
        if (ex.More()) ms.Add(TopoDS::Shell(ex.Current()));
        return std::make_pair(0, ms.Shape());
      }
      BRepLib_MakeSolid ms;
      return std::make_pair(1, ms.Shape());
    });
    { // BRepBuilderAPI_Transform: rigid (a location), sometimes scaled or mirrored (BRepTools_Modifier path)
      gp_Pnt p(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5));
      gp_Dir d0 = bdir(r);
      gp_Dir d(d0.X(), d0.Y(), d0.Z()); // normalised from the very numbers the Rust side reads
      double ang = r.uniform(-7, 7);
      gp_Vec v(r.uniform(-9, 9), r.uniform(-9, 9), r.uniform(-9, 9));
      double sc = r.next() % 6 == 0 ? r.uniform(0.5, 2) : 1.0;
      double mir = r.next() % 8 == 0 ? 1.0 : 0.0;
      V a; put(a, p); put(a, d0); put(a, ang); put(a, v); put(a, sc); put(a, mir);
      ops.op("trsf", a, [&] {
        gp_Trsf R, Tt, T;
        R.SetRotation(gp_Ax1(p, d), ang);
        Tt.SetTranslation(v);
        T = Tt.Multiplied(R);
        if (sc != 1.0) { gp_Trsf S; S.SetScale(p, sc); T = T.Multiplied(S); }
        if (mir != 0) { gp_Trsf M; M.SetMirror(gp_Ax1(p, d)); T = T.Multiplied(M); }
        TopoDS_Shape x = fresh();
        BRepBuilderAPI_Transform tr(x, T, false);
        return std::make_pair(0, tr.Shape());
      });
    }
    out.case_("{\"multiloc\":" + std::to_string((int)multiloc) + ",\"in\":" + jstr(text0) + ",\"ops\":[\n" + ops.s + "]}");
    nops += ops.n; ndone += ops.done; nthrown += ops.thrown;
  }
  out.end();
  std::fprintf(stderr, "brepb_util: %ld ops, %ld done, %ld threw\n", nops, ndone, nthrown);
}
