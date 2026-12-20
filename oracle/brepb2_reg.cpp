// BRepLib::EncodeRegularity (shape, list of edges, edge between two faces) and BRepLib::ContinuityOfFaces, and
// BRepLib::OrientClosedSolid. Shapes: primitive solids (seams on elementary surfaces, C0 edges), prisms of wires
// of tangent lines and arcs (G1 / C1 junctions between planes and cylinders), prisms of closed B-spline curves
// (non-elementary seams), revolutions of B-spline meridians, compounds holding one solid under two locations,
// solids reversed or built from a reversed shell. Every op runs on a fresh read of the input text.
// Op "a": "er" [TolAng], "erl" [TolAng, every k-th edge], "cof" [edge index, TolAng] (the continuity, as the
// GeomAbs_Shape value, in "e"; -1 when OCCT throws inside), "ocs" [] (the boolean in "e", the solid in "s").
#include "brepb_common.hxx"
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepLib_MakeSolid.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>

using namespace bb;

static TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

/// A closed planar wire of lines and tangent arcs (a rounded polygon), as a face, extruded.
static TopoDS_Shape roundedPrism(Rng &r) {
  gp_Ax2 a = axes(r);
  int n = 3 + (int)(r.next() % 3);
  double R = len(r) + 2, rad = R * r.uniform(0.05, 0.3);
  std::vector<gp_Pnt> c;
  for (int i = 0; i < n; ++i) {
    double t = 2 * M_PI * i / n;
    c.push_back(gp_Pnt(a.Location().XYZ() + R * (std::cos(t) * a.XDirection().XYZ() + std::sin(t) * a.YDirection().XYZ())));
  }
  BRepBuilderAPI_MakeWire mw;
  // Corner i: arc of radius rad around c[i] inset, tangent to both sides.
  std::vector<gp_Pnt> pin(n), pout(n), pmid(n);
  for (int i = 0; i < n; ++i) {
    gp_Vec dprev(c[i], c[(i + n - 1) % n]), dnext(c[i], c[(i + 1) % n]);
    dprev.Normalize(); dnext.Normalize();
    gp_Vec bis = dprev + dnext; bis.Normalize();
    double half = dprev.Angle(dnext) / 2;
    double dist = rad / std::tan(half);
    pin[i] = c[i].Translated(dprev * dist);
    pout[i] = c[i].Translated(dnext * dist);
    gp_Pnt ctr = c[i].Translated(bis * (rad / std::sin(half)));
    pmid[i] = ctr.Translated(-bis * rad);
  }
  for (int i = 0; i < n; ++i) {
    occ::handle<Geom_TrimmedCurve> arc = GC_MakeArcOfCircle(pin[i], pmid[i], pout[i]).Value();
    mw.Add(BRepBuilderAPI_MakeEdge(arc).Edge());
    mw.Add(BRepBuilderAPI_MakeEdge(pout[i], pin[(i + 1) % n]).Edge());
  }
  BRepBuilderAPI_MakeFace mf(mw.Wire(), true);
  gp_Vec v(a.Direction()); v *= len(r);
  return BRepPrimAPI_MakePrism(mf.Face(), v).Shape();
}

/// A prism of a closed (periodic) interpolated B-spline curve: extrusion faces with a seam.
static TopoDS_Shape splinePrism(Rng &r) {
  gp_Ax2 a = axes(r);
  int n = 5 + (int)(r.next() % 4);
  occ::handle<TColgp_HArray1OfPnt> p = new TColgp_HArray1OfPnt(1, n);
  double R = len(r) + 2;
  for (int i = 1; i <= n; ++i) {
    double t = 2 * M_PI * (i - 1) / n, rr = R * r.uniform(0.7, 1.3);
    p->SetValue(i, gp_Pnt(a.Location().XYZ() + rr * (std::cos(t) * a.XDirection().XYZ() + std::sin(t) * a.YDirection().XYZ())));
  }
  GeomAPI_Interpolate in(p, true, 1e-7);
  in.Perform();
  TopoDS_Edge e = BRepBuilderAPI_MakeEdge(in.Curve()).Edge();
  TopoDS_Wire w = BRepBuilderAPI_MakeWire(e).Wire();
  gp_Vec v(a.Direction()); v *= len(r);
  if (r.next() % 2) {
    BRepBuilderAPI_MakeFace mf(w, true);
    if (mf.IsDone()) return BRepPrimAPI_MakePrism(mf.Face(), v).Shape();
  }
  return BRepPrimAPI_MakePrism(w, v).Shape();
}

static TopoDS_Shape input(Rng &r, int kind) {
  switch (kind) {
    case 0: case 1: return place(r, solid(r));
    case 2: return place(r, roundedPrism(r));
    case 3: return place(r, splinePrism(r));
    case 4: return place(r, face(r, 7));
    case 5: {
      TopoDS_Shape s = solid(r);
      BRep_Builder B; TopoDS_Compound c; B.MakeCompound(c);
      B.Add(c, s.Moved(TopLoc_Location(rigid(r))));
      B.Add(c, s.Moved(TopLoc_Location(rigid(r))));
      return c;
    }
    case 6: {
      TopoDS_Shape s = place(r, solid(r));
      return r.next() % 2 ? s.Reversed() : s;
    }
    default: {
      // A solid from a reversed shell of a primitive.
      TopoDS_Shape s = solid(r);
      TopExp_Explorer ex(s, TopAbs_SHELL);
      TopoDS_Shell sh = TopoDS::Shell(ex.Current());
      BRepLib_MakeSolid ms(TopoDS::Shell(r.next() % 2 ? sh.Reversed() : sh));
      return place(r, ms.Solid());
    }
  }
}

int main(int argc, char **argv) {
  int ncase = argc > 1 ? atoi(argv[1]) : 400;
  oracle::Out out;
  out.begin("brepb2_reg");
  Rng r(0xb2e6c1a);
  long nops = 0, ndone = 0, nthrow = 0;
  static const double tolang[] = {1e-10, 1e-10, 1e-6, 1e-4, 1e-2, 0.1};
  for (int ci = 0; ci < ncase; ++ci) {
    int kind = ci % 8;
    TopoDS_Shape s;
    for (;;) {
      try { s = input(r, kind); if (!s.IsNull()) break; } catch (const Standard_Failure &) {}
    }
    std::string text0;
    TopoDS_Shape s0 = roundTrip(s, text0);
    Ops ops;
    auto fresh = [&] { return readText(text0); };
    double ta = tolang[r.next() % 6];
    ops.op("er", {ta}, [&] { TopoDS_Shape x = fresh(); BRepLib::EncodeRegularity(x, ta); return std::make_pair(0, x); });
    int k = 2 + (int)(r.next() % 3);
    double ta2 = tolang[r.next() % 6];
    ops.op("erl", {ta2, (double)k}, [&] {
      TopoDS_Shape x = fresh();
      TopTools_IndexedMapOfShape es; TopExp::MapShapes(x, TopAbs_EDGE, es);
      NCollection_List<TopoDS_Shape> le;
      for (int i = 1; i <= es.Extent(); i += k) le.Append(es(i));
      BRepLib::EncodeRegularity(x, le, ta2);
      return std::make_pair(0, x);
    });
    // ContinuityOfFaces on edges shared by two faces (or seams), each as MapShapesAndAncestors gives them.
    {
      TopTools_IndexedDataMapOfShapeListOfShape m;
      TopExp::MapShapesAndAncestors(s0, TopAbs_EDGE, TopAbs_FACE, m);
      int ncof = 0;
      for (int i = 1; i <= m.Extent() && ncof < 8; ++i) {
        if (m.FindFromIndex(i).Extent() < 2) continue;
        ++ncof;
        double t = tolang[r.next() % 6];
        ops.op("cof", {(double)i, t}, [&] {
          TopoDS_Shape x = fresh();
          TopTools_IndexedDataMapOfShapeListOfShape mm;
          TopExp::MapShapesAndAncestors(x, TopAbs_EDGE, TopAbs_FACE, mm);
          const TopoDS_Edge &E = TopoDS::Edge(mm.FindKey(i));
          const TopoDS_Face &F1 = TopoDS::Face(mm.FindFromIndex(i).First());
          const TopoDS_Face &F2 = TopoDS::Face(mm.FindFromIndex(i).Last());
          int c;
          try { c = (int)BRepLib::ContinuityOfFaces(E, F1, F2, t); } catch (const Standard_Failure &) { c = -1; }
          return std::make_pair(c, TopoDS_Shape());
        });
      }
    }
    for (TopExp_Explorer ex(s0, TopAbs_SOLID); ex.More(); ex.Next()) {
      if (kind == 5) break;
      ops.op("ocs", {}, [&] {
        TopoDS_Shape x = fresh();
        TopExp_Explorer e2(x, TopAbs_SOLID);
        TopoDS_Solid so = TopoDS::Solid(e2.Current());
        bool ok = BRepLib::OrientClosedSolid(so);
        return std::make_pair((int)ok, TopoDS_Shape(so));
      });
      break;
    }
    nops += ops.n; ndone += ops.done; nthrow += ops.thrown;
    out.case_("{\"k\":" + std::to_string(kind) + ",\"in\":" + jstr(text0) + ",\"ops\":[\n" + ops.s + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_reg: %ld ops, %ld results, %ld thrown\n", nops, ndone, nthrow);
}
