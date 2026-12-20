// BRepBndLib::Add and AddClose on shapes without triangulation: BRepPrimAPI solids (box, wedge, full and partial
// cylinders, cones with and without apex, spheres, tori), faces on bounded and unbounded planes and on elementary
// surfaces, edges on every non-offset Geom curve kind (extrema_common.hxx generators), their sub-shapes (a face, an
// edge, a wire, a vertex), all optionally moved by a rigid location. Each case carries the shape as BRepTools::Write
// text in "brep"; OCCT boxes the shape it reads back from that text (as the Rust test does). "a" is the starting
// box recipe (bnd_common.hxx); "r" the raw box.
#include "extrema_common.hxx"
#include "bnd_common.hxx"
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Cone.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Pln.hxx>
#include <sstream>

using namespace bndo;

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
static double len(Rng &r) { return r.next() % 6 == 0 ? r.uniform(1e-3, 1e-1) : r.uniform(0.5, 50); }
static gp_Ax2 axes(Rng &r) {
  gp_Pnt p = gpo::pnt(r);
  gp_Dir n = bdir(r), x;
  for (;;) { x = bdir(r); if (!n.IsParallel(x, 1e-3)) break; }
  return gp_Ax2(p, n, x);
}
static gp_Ax3 bax3(Rng &r) { gp_Ax3 a(axes(r)); if (r.next() % 4 == 0) a.YReverse(); return a; }
static double ang(Rng &r) { return r.next() % 3 == 0 ? 2 * M_PI : r.uniform(0.1, 2 * M_PI); }

static TopoDS_Shape solid(Rng &r) {
  switch (r.next() % 6) {
    case 0: return BRepPrimAPI_MakeBox(axes(r), len(r), len(r), len(r)).Shape();
    case 1: return BRepPrimAPI_MakeWedge(axes(r), len(r), len(r), len(r), r.uniform(0, 10)).Shape();
    case 2: return BRepPrimAPI_MakeCylinder(axes(r), len(r), len(r), ang(r)).Shape();
    case 3: { double r1 = len(r), r2 = r.next() % 3 == 0 ? 0.0 : len(r); if (r1 == r2) r2 = r1 * 0.5; return BRepPrimAPI_MakeCone(axes(r), r1, r2, len(r), ang(r)).Shape(); }
    case 4: {
      double a1 = r.next() % 2 ? -M_PI / 2 : r.uniform(-M_PI / 2, 0), a2 = r.next() % 2 ? M_PI / 2 : r.uniform(0.05, M_PI / 2);
      return BRepPrimAPI_MakeSphere(axes(r), len(r), a1, a2, ang(r)).Shape();
    }
    default: { double R = len(r) + 1; double rr = R * r.uniform(0.05, 0.9); return BRepPrimAPI_MakeTorus(axes(r), R, rr, ang(r)).Shape(); }
  }
}
static double fpar(Rng &r) { return r.uniform(-20, 20); }
static TopoDS_Shape face(Rng &r) {
  double u1 = fpar(r), u2 = u1 + r.uniform(0.1, 30), v1 = fpar(r), v2 = v1 + r.uniform(0.1, 30);
  double a1 = r.uniform(-5, 5), a2 = a1 + r.uniform(0.1, 2 * M_PI);
  switch (r.next() % 6) {
    case 0: return r.next() % 3 == 0 ? BRepBuilderAPI_MakeFace(gp_Pln(bax3(r))).Shape() : BRepBuilderAPI_MakeFace(gp_Pln(bax3(r)), u1, u2, v1, v2).Shape();
    case 1: return BRepBuilderAPI_MakeFace(gp_Cylinder(bax3(r), len(r)), a1, a2, v1, v2).Shape();
    case 2: return BRepBuilderAPI_MakeFace(gp_Cone(bax3(r), r.uniform(0.1, 1.4), len(r)), a1, a2, v1, v2).Shape();
    case 3: { double w1 = r.uniform(-M_PI / 2, M_PI / 2), w2 = r.uniform(w1, M_PI / 2); return BRepBuilderAPI_MakeFace(gp_Sphere(bax3(r), len(r)), a1, a2, w1, w2).Shape(); }
    case 4: { double R = len(r) + 1; double w1 = r.uniform(-5, 5); return BRepBuilderAPI_MakeFace(gp_Torus(bax3(r), R, R * r.uniform(0.05, 0.9)), a1, a2, w1, w1 + r.uniform(0.1, 2 * M_PI)).Shape(); }
    default: return BRepBuilderAPI_MakeFace(gp_Pln(bax3(r)), u1, u2, v1, v2).Shape();
  }
}
static TopoDS_Shape edge(Rng &r) {
  for (;;) {
    V e;
    int fam = (int)(r.next() % 8);
    if (fam == 5) fam = 5; else if (fam >= 6) fam = 6;  // bezier, bspline
    ext::genCurve(r, e, fam);
    occ::handle<Geom_Curve> c;
    try { c = ext::decode(e); } catch (const Standard_Failure &) { continue; }
    double f = c->FirstParameter(), l = c->LastParameter();
    if (Precision::IsInfinite(f)) f = -r.uniform(0.1, 10);
    if (Precision::IsInfinite(l)) l = r.uniform(0.1, 10);
    double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
    if (u2 < u1) std::swap(u1, u2);
    if (r.next() % 3 == 0) { u1 = f; u2 = l; }
    if (u2 - u1 < 1e-6) continue;
    BRepBuilderAPI_MakeEdge me(c, u1, u2);
    if (!me.IsDone()) continue;
    return me.Shape();
  }
}
static TopoDS_Shape sub(Rng &r, const TopoDS_Shape &s) {
  TopAbs_ShapeEnum k;
  switch (r.next() % 8) {
    case 0: k = TopAbs_FACE; break;
    case 1: k = TopAbs_EDGE; break;
    case 2: k = TopAbs_WIRE; break;
    case 3: k = TopAbs_VERTEX; break;
    default: return s;
  }
  std::vector<TopoDS_Shape> v;
  for (TopExp_Explorer ex(s, k); ex.More(); ex.Next()) v.push_back(ex.Current());
  if (v.empty()) return s;
  return v[r.next() % v.size()];
}
static gp_Trsf rigid(Rng &r) {
  gp_Trsf t;
  t.SetRotation(gp_Ax1(gpo::pnt(r), bdir(r)), r.uniform(-M_PI, M_PI));
  gp_Trsf t2;
  t2.SetTranslation(gp_Vec(gpo::xyz(r)));
  return t2 * t;
}

int main() {
  gpo::Writer w("bnd_brep");
  Rng r(0xb4e9);
  for (int i = 0; i < 1500; ++i) {
    TopoDS_Shape s;
    try {
      switch (i % 4) {
        case 0: case 1: s = solid(r); break;
        case 2: s = face(r); break;
        default: {
          if (r.next() % 3 == 0) {
            BRep_Builder B; TopoDS_Compound C; B.MakeCompound(C);
            int n = 1 + (int)(r.next() % 4);
            for (int k = 0; k < n; ++k) B.Add(C, edge(r));
            s = C;
          } else s = edge(r);
        }
      }
      s = sub(r, s);
      if (r.next() % 2) s = s.Moved(TopLoc_Location(rigid(r)));
    } catch (const Standard_Failure &) { continue; }
    std::ostringstream os;
    BRepTools::Write(s, os, false, false, TopTools_FormatVersion_CURRENT);
    std::string text = os.str();
    TopoDS_Shape S;
    std::istringstream is(text);
    BRep_Builder B2;
    BRepTools::Read(S, is, B2);
    for (int op = 0; op < 2; ++op) {
      Box3 B = r.next() % 3 ? Box3() : box3(r);
      V a = B.recipe();
      std::string js = std::string("{\"op\":\"") + (op ? "addclose" : "add") + "\",\"brep\":" + jstr(text) + ",\"a\":" + oracle::arr(a);
      try {
        if (op) BRepBndLib::AddClose(S, B.b); else BRepBndLib::Add(S, B.b);
        V o; raw(o, B.b);
        js += ",\"r\":" + oracle::arr(o) + "}";
      } catch (const Standard_Failure &) {
        js += ",\"e\":1}";
      }
      w.out.case_(js);
      w.counts[op ? "addclose" : "add"]++;
    }
  }
}
