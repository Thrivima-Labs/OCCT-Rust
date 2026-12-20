// Golden data for occt-topo on real B-rep shapes: BRepPrimAPI primitives, a prism, located/reversed/shared
// compounds, a hand-built shape with INTERNAL/EXTERNAL parts and a compsolid.
//
// Each shape is written with BRepTools::Write (format V3, no triangles) and read back with BRepTools_ShapeSet; every
// record below is taken on the shape read back, so the Rust side, reading the same text with
// occt_topo::brep_tools::read, starts from bit-identical geometry and an identical shape table. Records: the
// location table (trsf), the TShape table (type, flags, children), explorer for every find/avoid pair, iterator,
// MapShapes, MapShapesAndAncestors (and the unique variant), TopExp vertex queries, and BRep_Tool values.
#include "topo_common.hxx"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools.hxx>
#include <BRepTools_ShapeSet.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_CompSolid.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <Geom_Surface.hxx>
#include <Geom_Curve.hxx>
#include <Geom2d_Curve.hxx>
#include <Standard_Failure.hxx>
#include <sstream>
#include <vector>

using oracle::num;
using topo::Ids;

static std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

static gp_Trsf trsf_of(double px, double py, double pz, double dx, double dy, double dz, double a, double vx,
                       double vy, double vz) {
  gp_Trsf r, t;
  r.SetRotation(gp_Ax1(gp_Pnt(px, py, pz), gp_Dir(dx, dy, dz)), a);
  t.SetTranslation(gp_Vec(vx, vy, vz));
  return t.Multiplied(r);
}

static std::vector<TopoDS_Shape> make_shapes(std::vector<std::string> &names) {
  std::vector<TopoDS_Shape> v;
  BRep_Builder B;
  TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(1, 2, 3), 10, 20, 30).Shape();
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5, 12).Shape();
  TopoDS_Shape sph = BRepPrimAPI_MakeSphere(gp_Pnt(1, -2, 0.5), 7).Shape();
  TopoDS_Shape cone = BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(2, 2, 2), gp_Dir(1, 1, 0)), 4, 0, 9).Shape();
  TopoDS_Shape tor = BRepPrimAPI_MakeTorus(10, 3).Shape();
  TopExp_Explorer fx(box, TopAbs_FACE);
  TopoDS_Face f0 = TopoDS::Face(fx.Current());
  TopoDS_Shape prism = BRepPrimAPI_MakePrism(f0, gp_Vec(3, 4, 5)).Shape();
  names = {"box", "cylinder", "sphere", "cone", "torus", "prism"};
  v = {box, cyl, sph, cone, tor, prism};

  // Located, reversed and shared copies.
  gp_Trsf t1 = trsf_of(1, 2, 3, 0.3, -0.5, 0.8, 0.7, 10, -20, 5);
  gp_Trsf t2 = trsf_of(-4, 0, 1, 0, 0, 1, 2.1, 0, 3, -7);
  TopoDS_Compound c1;
  B.MakeCompound(c1);
  B.Add(c1, box.Moved(TopLoc_Location(t1)));
  B.Add(c1, cyl.Reversed());
  B.Add(c1, sph.Moved(TopLoc_Location(t2)));
  B.Add(c1, sph.Moved(TopLoc_Location(t2)).Moved(TopLoc_Location(t1)));
  B.Add(c1, sph);
  names.push_back("located");
  v.push_back(c1);

  TopoDS_Compound c2;
  B.MakeCompound(c2);
  B.Add(c2, c1.Moved(TopLoc_Location(t2)).Reversed());
  B.Add(c2, c1);
  B.Add(c2, tor.Moved(TopLoc_Location(t1)));
  names.push_back("nested");
  v.push_back(c2);

  // A hand-built shape: a face on the box's first surface with a wire of its edges, one of them INTERNAL, an
  // EXTERNAL vertex, a free edge and a lone vertex.
  TopoDS_Compound c3;
  B.MakeCompound(c3);
  TopLoc_Location fl;
  occ::handle<Geom_Surface> fs = BRep_Tool::Surface(f0, fl);
  TopoDS_Face nf;
  B.MakeFace(nf, fs, fl, 1e-6);
  TopoDS_Wire w;
  B.MakeWire(w);
  int k = 0;
  for (TopExp_Explorer ex(f0, TopAbs_EDGE); ex.More(); ex.Next(), ++k) {
    TopoDS_Shape e = ex.Current();
    if (k == 2) e.Orientation(TopAbs_INTERNAL);
    B.Add(w, e);
  }
  TopoDS_Vertex lone;
  B.MakeVertex(lone, gp_Pnt(1.5, 2.5, 3.5), 1e-5);
  B.Add(nf, w);
  B.Add(nf, lone.Oriented(TopAbs_EXTERNAL));
  B.Add(c3, nf);
  TopExp_Explorer ex2(cyl, TopAbs_EDGE);
  B.Add(c3, ex2.Current().Oriented(TopAbs_INTERNAL));
  B.Add(c3, lone);
  names.push_back("built");
  v.push_back(c3);

  TopoDS_CompSolid cs;
  B.MakeCompSolid(cs);
  B.Add(cs, box);
  B.Add(cs, prism.Moved(TopLoc_Location(t2)));
  names.push_back("compsolid");
  v.push_back(cs);
  return v;
}

static const TopAbs_ShapeEnum ALL[] = {TopAbs_COMPOUND, TopAbs_COMPSOLID, TopAbs_SOLID, TopAbs_SHELL,
                                       TopAbs_FACE,     TopAbs_WIRE,      TopAbs_EDGE,  TopAbs_VERTEX};

template <class F>
static std::string list(int n, F f) {
  std::string s = "[";
  for (int i = 0; i < n; ++i) s += (i ? "," : "") + f(i);
  return s + "]";
}

static std::string pnt(const gp_Pnt &p) { return oracle::arr({p.X(), p.Y(), p.Z()}); }
static std::string pnt2(const gp_Pnt2d &p) { return oracle::arr({p.X(), p.Y()}); }

static std::string describe(const std::string &name, const std::string &text) {
  BRepTools_ShapeSet SS;
  std::istringstream is(text);
  SS.Read(is);
  TopoDS_Shape root;
  SS.Read(root, is);
  Ids ids;
  ids.auto_datum = true;
  std::string o = "{\"name\":" + oracle::str(name) + ",\"brep\":" + jstr(text);

  // Location table: datum ids are assigned here, in table order.
  std::string locs = "[";
  for (int i = 1;; ++i) {
    const TopLoc_Location &l = SS.Locations().Location(i);
    if (l.IsIdentity()) break;
    locs += (i > 1 ? "," : "") + std::string("[") + ids.loc(l) + "," + topo::trsf(l.Transformation()) + "]";
  }
  o += ",\"locations\":" + locs + "]";

  // TShape table: tids are table order.
  int n = SS.NbShapes();
  for (int i = 1; i <= n; ++i) ids.tid(SS.Shape(i));
  o += ",\"table\":" + list(n, [&](int i) {
         const TopoDS_Shape &s = SS.Shape(i + 1);
         std::string c = "[";
         bool f = true;
         for (TopoDS_Iterator it(s, false, false); it.More(); it.Next()) {
           c += (f ? "" : ",") + ids.shape(it.Value());
           f = false;
         }
         return "[" + std::to_string((int)s.ShapeType()) + "," + std::to_string(topo::flags(s)) + "," + c + "]]";
       });
  o += ",\"root\":" + ids.shape(root);

  // Iterator on the root, 4 combos.
  std::string itx = "[";
  for (int m = 0; m < 4; ++m) {
    itx += (m ? ",[" : "[");
    bool f = true;
    for (TopoDS_Iterator it(root, m & 1, m & 2); it.More(); it.Next()) {
      itx += (f ? "" : ",") + ids.shape(it.Value());
      f = false;
    }
    itx += "]";
  }
  o += ",\"iter\":" + itx + "]";

  // Explorer: every find type, avoid none (SHAPE) or each type above it.
  std::string exs = "[";
  bool fe = true;
  for (int fi = 0; fi < 8; ++fi)
    for (int ai = -1; ai < fi; ++ai) {
      TopAbs_ShapeEnum av = ai < 0 ? TopAbs_SHAPE : ALL[ai];
      std::string l = "[";
      bool f = true;
      for (TopExp_Explorer ex(root, ALL[fi], av); ex.More(); ex.Next()) {
        l += (f ? "" : ",") + ids.shape(ex.Current());
        f = false;
      }
      exs += (fe ? "" : ",") + std::string("[") + std::to_string(fi) + "," + std::to_string(ai < 0 ? 8 : ai) +
             "," + l + "]]";
      fe = false;
    }
  o += ",\"explorer\":" + exs + "]";

  // MapShapes per type, and the full maps.
  auto keys = [&](const TopTools_IndexedMapOfShape &m) {
    return list(m.Extent(), [&](int i) { return ids.shape(m(i + 1)); });
  };
  std::string ms = "[";
  for (int t = 0; t < 8; ++t) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(root, ALL[t], m);
    ms += (t ? "," : "") + keys(m);
  }
  o += ",\"maps\":" + ms + "]";
  std::string ma = "[";
  for (int c = 0; c < 4; ++c) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(root, m, c & 1, c & 2);
    ma += (c ? "," : "") + keys(m);
  }
  o += ",\"maps_all\":" + ma + "]";

  // Ancestors.
  auto dmap = [&](const TopTools_IndexedDataMapOfShapeListOfShape &m) {
    return list(m.Extent(), [&](int i) {
      std::string l = "[";
      bool f = true;
      for (const TopoDS_Shape &a : m(i + 1)) {
        l += (f ? "" : ",") + ids.shape(a);
        f = false;
      }
      return "[" + ids.shape(m.FindKey(i + 1)) + "," + l + "]]";
    });
  };
  const int pairs[][2] = {{7, 6}, {7, 4}, {6, 4}, {6, 5}, {5, 4}, {4, 3}, {4, 2}, {3, 2}, {2, 1}, {7, 0}};
  std::string an = "[";
  for (int p = 0; p < 10; ++p) {
    TopTools_IndexedDataMapOfShapeListOfShape m;
    TopExp::MapShapesAndAncestors(root, ALL[pairs[p][0]], ALL[pairs[p][1]], m);
    an += (p ? "," : "") + dmap(m);
  }
  o += ",\"ancestors\":" + an + "]";
  std::string un = "[";
  for (int p = 0; p < 6; ++p) {
    TopTools_IndexedDataMapOfShapeListOfShape m;
    TopExp::MapShapesAndUniqueAncestors(root, ALL[pairs[p / 2][0]], ALL[pairs[p / 2][1]], m, p & 1);
    un += (p ? "," : "") + dmap(m);
  }
  o += ",\"unique\":" + un + "]";

  // Vertices.
  TopTools_IndexedMapOfShape vm, em, fm, wm;
  TopExp::MapShapes(root, TopAbs_VERTEX, vm);
  TopExp::MapShapes(root, TopAbs_EDGE, em);
  TopExp::MapShapes(root, TopAbs_FACE, fm);
  TopExp::MapShapes(root, TopAbs_WIRE, wm);
  o += ",\"vertices\":" + list(vm.Extent(), [&](int i) {
         TopoDS_Vertex v = TopoDS::Vertex(vm(i + 1));
         return "[" + pnt(BRep_Tool::Pnt(v)) + "," + num(BRep_Tool::Tolerance(v)) + "]";
       });

  // Faces.
  o += ",\"faces\":" + list(fm.Extent(), [&](int i) {
         TopoDS_Face f = TopoDS::Face(fm(i + 1));
         TopLoc_Location l;
         occ::handle<Geom_Surface> s = BRep_Tool::Surface(f, l);
         return "[" + num(BRep_Tool::Tolerance(f)) + "," + std::to_string(BRep_Tool::NaturalRestriction(f)) + "," +
                std::to_string(!s.IsNull()) + "," + ids.loc(l) + "," + topo::trsf(l.Transformation()) + "]";
       });

  // Edges, with their faces.
  TopTools_IndexedDataMapOfShapeListOfShape ef;
  TopExp::MapShapesAndAncestors(root, TopAbs_EDGE, TopAbs_FACE, ef);
  o += ",\"edges\":" + list(em.Extent(), [&](int i) {
         TopoDS_Edge e = TopoDS::Edge(em(i + 1));
         std::string r = "{";
         TopoDS_Vertex v1, v2, w1, w2;
         TopExp::Vertices(e, v1, v2);
         TopExp::Vertices(e, w1, w2, true);
         r += "\"vx\":[" + ids.shape_or_null(TopExp::FirstVertex(e)) + "," + ids.shape_or_null(TopExp::LastVertex(e)) +
              "," + ids.shape_or_null(TopExp::FirstVertex(e, true)) + "," +
              ids.shape_or_null(TopExp::LastVertex(e, true)) + "," + ids.shape_or_null(v1) + "," +
              ids.shape_or_null(v2) + "," + ids.shape_or_null(w1) + "," + ids.shape_or_null(w2) + "]";
         double a, b;
         BRep_Tool::Range(e, a, b);
         r += ",\"tol\":" + num(BRep_Tool::Tolerance(e)) + ",\"flags\":[" +
              std::to_string(BRep_Tool::SameParameter(e)) + "," + std::to_string(BRep_Tool::SameRange(e)) + "," +
              std::to_string(BRep_Tool::Degenerated(e)) + "," + std::to_string(BRep_Tool::IsGeometric(e)) + "," +
              std::to_string(BRep_Tool::HasContinuity(e)) + "," +
              std::to_string((int)BRep_Tool::MaxContinuity(e)) + "]";
         r += ",\"range\":" + oracle::arr({a, b});
         TopLoc_Location cl;
         double cf = 0, clast = 0;
         occ::handle<Geom_Curve> c = BRep_Tool::Curve(e, cl, cf, clast);
         r += ",\"curve\":[" + std::to_string(!c.IsNull()) + "," + num(cf) + "," + num(clast) + "," + ids.loc(cl) + "]";
         // Vertex parameters on the edge.
         std::string vp = "[";
         bool f = true;
         for (TopoDS_Vertex v : {v1, v2}) {
           if (v.IsNull()) continue;
           std::string x;
           try {
             x = num(BRep_Tool::Parameter(v, e));
           } catch (Standard_Failure const &) {
             x = "null";
           }
           vp += (f ? "" : ",") + x;
           f = false;
         }
         r += ",\"vparams\":" + vp + "]";
         // Per face.
         std::string fs = "[";
         if (ef.Contains(e)) {
           bool ff = true;
           for (const TopoDS_Shape &fsh : ef.FindFromKey(e)) {
             TopoDS_Face fa = TopoDS::Face(fsh);
             double pf = 0, pl = 0;
             occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(e, fa, pf, pl);
             bool stored = false;
             occ::handle<Geom2d_Curve> pc2 = BRep_Tool::CurveOnSurface(e, fa, pf, pl, &stored);
             gp_Pnt2d u1, u2;
             BRep_Tool::UVPoints(e, fa, u1, u2);
             double rf, rl;
             BRep_Tool::Range(e, fa, rf, rl);
             std::string x = "[" + std::to_string(fm.FindIndex(fa)) + "," + std::to_string(!pc.IsNull()) + "," +
                             std::to_string(stored) + "," + num(pf) + "," + num(pl) + "," +
                             std::to_string(BRep_Tool::IsClosed(e, fa)) + "," + pnt2(u1) + "," + pnt2(u2) + "," +
                             oracle::arr({rf, rl});
             std::string pv = "[";
             bool fp = true;
             for (TopoDS_Vertex v : {v1, v2}) {
               if (v.IsNull()) continue;
               std::string y;
               try {
                 y = num(BRep_Tool::Parameter(v, e, fa));
               } catch (Standard_Failure const &) {
                 y = "null";
               }
               std::string z;
               try {
                 z = pnt2(BRep_Tool::Parameters(v, fa));
               } catch (Standard_Failure const &) {
                 z = "null";
               }
               pv += (fp ? "" : ",") + std::string("[") + y + "," + z + "]";
               fp = false;
             }
             x += "," + pv + "]]";
             fs += (ff ? "" : ",") + x;
             ff = false;
           }
           // Continuity between the first two faces.
           const auto &lf = ef.FindFromKey(e);
           if (lf.Size() >= 2) {
             TopoDS_Face fa = TopoDS::Face(lf.First()), fb = TopoDS::Face(lf.Last());
             bool h = BRep_Tool::HasContinuity(e, fa, fb);
             r += ",\"cont\":[" + std::to_string(h) + "," +
                  std::to_string(h ? (int)BRep_Tool::Continuity(e, fa, fb) : -1) + "]";
           }
         }
         r += ",\"onfaces\":" + fs + "]";
         return r + "}";
       });

  // Wires.
  o += ",\"wires\":" + list(wm.Extent(), [&](int i) {
         TopoDS_Wire w = TopoDS::Wire(wm(i + 1));
         TopoDS_Vertex v1, v2;
         TopExp::Vertices(w, v1, v2);
         return "[" + ids.shape_or_null(v1) + "," + ids.shape_or_null(v2) + "," +
                std::to_string(BRep_Tool::IsClosed(w)) + "]";
       });

  // CommonVertex between the first 14 edges.
  std::string cv = "[";
  bool fc = true;
  int ne = std::min(em.Extent(), 14);
  for (int a = 1; a <= ne; ++a)
    for (int b = a + 1; b <= ne; ++b) {
      TopoDS_Vertex v;
      bool ok = TopExp::CommonVertex(TopoDS::Edge(em(a)), TopoDS::Edge(em(b)), v);
      cv += (fc ? "" : ",") + (ok ? ids.shape(v) : std::string("null"));
      fc = false;
    }
  o += ",\"common\":" + cv + "]";

  // IsClosed on every map key of every type, and MaxTolerance.
  std::string cl = "[";
  for (int t = 0; t < 8; ++t) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(root, ALL[t], m);
    cl += (t ? "," : "") + list(m.Extent(), [&](int i) { return std::to_string(BRep_Tool::IsClosed(m(i + 1))); });
  }
  o += ",\"closed\":" + cl + "]";
  o += ",\"maxtol\":" + oracle::arr({BRep_Tool::MaxTolerance(root, TopAbs_VERTEX),
                                     BRep_Tool::MaxTolerance(root, TopAbs_EDGE),
                                     BRep_Tool::MaxTolerance(root, TopAbs_FACE)});
  return o + "}";
}

int main() {
  std::vector<std::string> names;
  std::vector<TopoDS_Shape> shapes = make_shapes(names);
  oracle::Out out;
  out.begin("topo_shapes");
  for (size_t i = 0; i < shapes.size(); ++i) {
    std::ostringstream os;
    BRepTools::Write(shapes[i], os, false, false, TopTools_FormatVersion_VERSION_3);
    out.case_(describe(names[i], os.str()));
  }
  out.end();
}
