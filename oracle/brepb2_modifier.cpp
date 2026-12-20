// BRepTools_Modifier through BRepBuilderAPI_Transform (BRepTools_TrsfModification; or a location move for a
// rigid motion without copy) and BRepBuilderAPI_Copy (BRepTools_CopyModification, with and without copying the
// geometry), on solids (box, wedge, cylinder, cone, sphere, torus: seams, degenerated edges), faces of every
// surface kind, faces with extra pcurve edges, wires, single edges, located shapes, sub-faces of solids and
// compounds of two solids. Transformations: rigid motions, uniform scales (also negative), mirrors about a
// point, an axis and a plane, and scale * rigid. Each op writes the result shape (BRepTools::Write format 3);
// "ms" writes ModifiedShape(sub-shape i) of a transform.
// Case: {"in": compound [shape], "ops": [...]} (brepb_common.hxx). An op's "a": [kind, copy, parameters...].
#include "brepb_common.hxx"
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <TopExp.hxx>

using namespace bb;


/// A transformation and its construction parameters (the Rust test rebuilds it from them).
static gp_Trsf trsf(Rng &r, V &a) {
  int k = (int)(r.next() % 6);
  a.push_back(k);
  gp_Trsf t;
  auto rig = [&]() {
    gp_Pnt p = gpo::pnt(r);
    gp_Dir d = bdir(r);
    double an = r.uniform(-M_PI, M_PI);
    gp_XYZ v = gpo::xyz(r);
    put(a, p.XYZ()); put(a, d.XYZ()); a.push_back(an); put(a, v);
    gp_Trsf t1; t1.SetRotation(gp_Ax1(p, d), an);
    gp_Trsf t2; t2.SetTranslation(gp_Vec(v));
    return t2 * t1;
  };
  static const double sc[] = {0.5, 2.0, 3.7, -1.0, -2.5, 1.0 + 1e-15, 0.1};
  switch (k) {
    case 0: t = rig(); break;
    case 1: { gp_Pnt p = gpo::pnt(r); double s = sc[r.next() % 7]; put(a, p.XYZ()); a.push_back(s); t.SetScale(p, s); break; }
    case 2: { gp_Ax2 ax = axes(r); put(a, ax.Location().XYZ()); put(a, ax.Direction().XYZ()); put(a, ax.XDirection().XYZ()); t.SetMirror(ax); break; }
    case 3: { gp_Pnt p = gpo::pnt(r); gp_Dir d = bdir(r); put(a, p.XYZ()); put(a, d.XYZ()); t.SetMirror(gp_Ax1(p, d)); break; }
    case 4: { gp_Pnt p = gpo::pnt(r); put(a, p.XYZ()); t.SetMirror(p); break; }
    default: {
      gp_Trsf t1 = rig();
      gp_Pnt p = gpo::pnt(r); double s = sc[r.next() % 7]; put(a, p.XYZ()); a.push_back(s);
      gp_Trsf t2; t2.SetScale(p, s);
      t = t2 * t1;
    }
  }
  return t;
}

static TopoDS_Shape input(Rng &r, int &kind) {
  kind = (int)(r.next() % 8);
  switch (kind) {
    case 0: case 1: return place(r, solid(r));
    case 2: return place(r, face(r));
    case 3: return place(r, faceWithPcurves(r));
    case 4: return place(r, wireShape(r));
    case 5: { for (;;) { try { return place(r, curveEdge(r, (int)(r.next() % 9))); } catch (const Standard_Failure &) {} } }
    case 6: {
      TopoDS_Shape s = place(r, solid(r));
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
      TopExp::MapShapes(s, TopAbs_FACE, m);
      return m(1 + (int)(r.next() % m.Extent()));
    }
    default: {
      BRep_Builder B; TopoDS_Compound c; B.MakeCompound(c);
      B.Add(c, place(r, solid(r)));
      B.Add(c, place(r, solid(r)));
      return c;
    }
  }
}

int main(int argc, char **argv) {
  int ncase = argc > 1 ? atoi(argv[1]) : 400;
  oracle::Out out;
  out.begin("brepb2_modifier");
  Rng r(0xb2d1f);
  long nops = 0, ndone = 0, nthrow = 0;
  for (int ci = 0; ci < ncase; ++ci) {
    int kind;
    TopoDS_Shape s0 = input(r, kind);
    Inputs I({s0});
    const TopoDS_Shape &S = I.items[0];
    Ops ops;
    for (int t = 0; t < 3; ++t) {
      V a;
      gp_Trsf T = trsf(r, a);
      bool copy = r.next() % 2;
      a.insert(a.begin() + 1, copy ? 1 : 0);
      ops.op("tr", a, [&] {
        BRepBuilderAPI_Transform tr(S, T, copy);
        return std::make_pair(0, tr.Shape());
      });
      if (t == 0) {
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> m;
        TopExp::MapShapes(S, m);
        int i = 1 + (int)(r.next() % m.Extent());
        V b = a;
        b.insert(b.begin(), i);
        ops.op("ms", b, [&] {
          BRepBuilderAPI_Transform tr(S, T, copy);
          return std::make_pair(0, tr.ModifiedShape(m(i)));
        });
      }
    }
    for (int g = 0; g < 2; ++g)
      ops.op("cp", V{(double)g}, [&] {
        BRepBuilderAPI_Copy cp(S, g == 1);
        return std::make_pair(0, cp.Shape());
      });
    nops += ops.n; ndone += ops.done; nthrow += ops.thrown;
    out.case_("{\"in\":" + jstr(I.brep) + ",\"k\":" + std::to_string(kind) + ",\"ops\":[\n" + ops.s + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_modifier: %ld ops, %ld done, %ld thrown\n", nops, ndone, nthrow);
}
