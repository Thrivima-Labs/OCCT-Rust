// Oracle for occt-shapediff: pairs of shapes written by OCCT 8.0.2 (BRepTools::Write, format 3) with the verdict
// shapediff must give, the perturbation applied, and OCCT's own measures of each shape (BRepGProp volume, surface
// and linear properties, BRepBndLib box) computed on the shape read back from the text, as the Rust test reads it.
//
//   make -C oracle bin/shapediff && oracle/bin/shapediff > goldens/shapediff.json
//
// Cases per base solid (box, cylinder, cone, sphere, torus, filleted box, box cut by a cylinder, revolved B-spline
// profile, loft): identical; the same shape with every container's children in reverse order (compound, solid,
// shell, face wires, wire edges); one vertex moved by 1e-12, 1e-9, 1e-6; one surface parameter moved by 1e-12,
// 1e-9, 1e-6 (plane along its normal, radius otherwise, in place so pcurves stay attached); one face missing; one
// face reversed in its shell; and a box against a box 1e-3 taller. Plus benchmark pairs of a few hundred faces.
#include "oracle.hxx"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_TFace.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <GC_MakeCircle.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <NCollection_Array1.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <gp_Ax2.hxx>
#include <map>
#include <sstream>

using namespace oracle;

static std::string brep_text(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}

static TopoDS_Shape brep_read(const std::string &text) {
  std::istringstream is(text);
  TopoDS_Shape s;
  BRep_Builder B;
  BRepTools::Read(s, is, B);
  return s;
}

static std::string esc(const std::string &t) {
  std::string o = "\"";
  for (char c : t) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

// OCCT's measures of the shape read back from `text`.
static std::string measures(const std::string &text) {
  TopoDS_Shape s = brep_read(text);
  GProp_GProps v, a, l;
  BRepGProp::VolumeProperties(s, v);
  BRepGProp::SurfaceProperties(s, a);
  BRepGProp::LinearProperties(s, l);
  gp_Pnt cv = v.CentreOfMass(), ca = a.CentreOfMass();
  gp_Mat m = v.MatrixOfInertia();
  std::vector<double> in;
  for (int r = 1; r <= 3; ++r)
    for (int c = 1; c <= 3; ++c) in.push_back(m(r, c));
  Bnd_Box b;
  BRepBndLib::Add(s, b, false);
  std::string bb = "null";
  if (!b.IsVoid()) {
    double x0, y0, z0, x1, y1, z1;
    b.Get(x0, y0, z0, x1, y1, z1);
    bb = arr({x0, y0, z0, x1, y1, z1});
  }
  return "{\"volume\":" + num(v.Mass()) + ",\"volume_centre\":" + arr({cv.X(), cv.Y(), cv.Z()}) +
         ",\"inertia\":" + arr(in) + ",\"area\":" + num(a.Mass()) + ",\"area_centre\":" +
         arr({ca.X(), ca.Y(), ca.Z()}) + ",\"length\":" + num(l.Mass()) + ",\"bbox\":" + bb + "}";
}

static Out out;
static std::vector<TopoDS_Shape> keep;  // keep every shape alive: no TShape address reuse

static void emit(const std::string &base, const std::string &kind, const TopoDS_Shape &a, const TopoDS_Shape &b,
                 const std::string &expect, const std::string &extra = "") {
  keep.push_back(a);
  keep.push_back(b);
  std::string ta = brep_text(a), tb = brep_text(b);
  int nf = 0;
  for (TopExp_Explorer e(a, TopAbs_FACE); e.More(); e.Next()) ++nf;
  out.case_("{\"base\":" + str(base) + ",\"kind\":" + str(kind) + ",\"expect\":" + str(expect) +
            ",\"faces\":" + std::to_string(nf) + extra + ",\"a\":" + esc(ta) + ",\"b\":" + esc(tb) +
            ",\"ma\":" + measures(ta) + ",\"mb\":" + measures(tb) + "}");
}

static TopoDS_Shape first_solid(const TopoDS_Shape &s) {
  TopExp_Explorer e(s, TopAbs_SOLID);
  return e.More() ? e.Current() : s;
}

static void copy_flags(const TopoDS_Shape &from, TopoDS_Shape &to) {
  to.Closed(from.Closed());
  to.Orientable(from.Orientable());
  to.Infinite(from.Infinite());
  to.Convex(from.Convex());
}

// The same shape with the children of every compound, solid, shell, face and wire in reverse order (vertices,
// edges and geometry shared).
static TopoDS_Shape reorder(const TopoDS_Shape &s, std::map<const TopoDS_TShape *, TopoDS_Shape> &done) {
  TopAbs_ShapeEnum t = s.ShapeType();
  if (t == TopAbs_VERTEX || t == TopAbs_EDGE) return s;
  const TopoDS_TShape *key = s.TShape().get();
  auto it = done.find(key);
  TopoDS_Shape n;
  if (it != done.end()) {
    n = it->second;
  } else {
    BRep_Builder B;
    if (t == TopAbs_FACE) {
      occ::handle<BRep_TFace> TF = occ::down_cast<BRep_TFace>(s.TShape());
      TopoDS_Face f;
      B.MakeFace(f, TF->Surface(), TF->Location(), TF->Tolerance());
      B.NaturalRestriction(f, TF->NaturalRestriction());
      n = f;
    } else if (t == TopAbs_WIRE) {
      TopoDS_Wire w;
      B.MakeWire(w);
      n = w;
    } else if (t == TopAbs_SHELL) {
      TopoDS_Shell w;
      B.MakeShell(w);
      n = w;
    } else if (t == TopAbs_SOLID) {
      TopoDS_Solid w;
      B.MakeSolid(w);
      n = w;
    } else if (t == TopAbs_COMPSOLID) {
      TopoDS_CompSolid w;
      B.MakeCompSolid(w);
      n = w;
    } else {
      TopoDS_Compound w;
      B.MakeCompound(w);
      n = w;
    }
    std::vector<TopoDS_Shape> kids;
    for (TopoDS_Iterator i(s, false, false); i.More(); i.Next()) kids.push_back(i.Value());
    for (auto k = kids.rbegin(); k != kids.rend(); ++k) {
      TopoDS_Shape c = reorder(*k, done);
      c.Location(k->Location());
      c.Orientation(k->Orientation());
      B.Add(n, c);
    }
    copy_flags(s, n);
    done[key] = n;
  }
  TopoDS_Shape r = n;
  r.Location(s.Location());
  r.Orientation(s.Orientation());
  return r;
}

static TopoDS_Shape reordered(const TopoDS_Shape &s) {
  std::map<const TopoDS_TShape *, TopoDS_Shape> done;
  return reorder(s, done);
}

// A solid whose shell keeps every face but `skip` (-1: none) and reverses face `flip` (-1: none).
static TopoDS_Shape rebuild(const TopoDS_Shape &solid, int skip, int flip) {
  BRep_Builder B;
  TopoDS_Solid so;
  B.MakeSolid(so);
  for (TopoDS_Iterator i(solid, false, false); i.More(); i.Next()) {
    const TopoDS_Shape &sh = i.Value();
    TopoDS_Shell ns;
    B.MakeShell(ns);
    int k = 0;
    for (TopoDS_Iterator j(sh, false, false); j.More(); j.Next(), ++k) {
      if (k == skip) continue;
      TopoDS_Shape f = j.Value();
      if (k == flip) f.Reverse();
      B.Add(ns, f);
    }
    copy_flags(sh, ns);
    TopoDS_Shape nss = ns;
    nss.Location(sh.Location());
    nss.Orientation(sh.Orientation());
    B.Add(so, nss);
  }
  copy_flags(solid, so);
  TopoDS_Shape r = so;
  r.Location(solid.Location());
  r.Orientation(solid.Orientation());
  return r;
}

static void cases_for(const std::string &name, const TopoDS_Shape &s0) {
  TopoDS_Shape s = first_solid(s0);
  // Normalise through the text, so both sides of every pair start from what the reader builds.
  s = brep_read(brep_text(s));
  keep.push_back(s);
  emit(name, "identical", s, s, "IDENTICAL");
  emit(name, "reordered", s, reordered(s), "IDENTICAL");
  for (double eps : {1e-12, 1e-9, 1e-6}) {
    const char *ex = eps < 1e-7 ? "EQUIVALENT" : "DIFFERENT";
    {
      TopoDS_Shape c = BRepBuilderAPI_Copy(s).Shape();
      TopTools_IndexedMapOfShape vs;
      TopExp::MapShapes(c, TopAbs_VERTEX, vs);
      TopoDS_Vertex v = TopoDS::Vertex(vs(1));
      gp_Pnt p = BRep_Tool::Pnt(v);
      gp_Pnt q(p.X() + eps, p.Y(), p.Z());
      BRep_Builder().UpdateVertex(v, q, BRep_Tool::Tolerance(v));
      emit(name, "vertex", s, c, ex,
           ",\"eps\":" + num(eps) + ",\"before\":" + num(p.X()) + ",\"after\":" + num(q.X()));
    }
    {
      TopoDS_Shape c = BRepBuilderAPI_Copy(s).Shape();
      TopoDS_Face f = TopoDS::Face(TopExp_Explorer(c, TopAbs_FACE).Current());
      TopLoc_Location l;
      occ::handle<Geom_Surface> g = BRep_Tool::Surface(f, l);
      double before = 0, after = 0;
      std::string what;
      if (auto p = occ::down_cast<Geom_Plane>(g)) {
        gp_Vec n(p->Position().Direction());
        before = p->Position().Location().X();
        p->Translate(n * eps);
        after = p->Position().Location().X();
        what = "plane";
      } else if (auto cy = occ::down_cast<Geom_CylindricalSurface>(g)) {
        before = cy->Radius();
        cy->SetRadius(before + eps);
        after = cy->Radius();
        what = "radius";
      } else if (auto sp = occ::down_cast<Geom_SphericalSurface>(g)) {
        before = sp->Radius();
        sp->SetRadius(before + eps);
        after = sp->Radius();
        what = "radius";
      } else if (auto co = occ::down_cast<Geom_ConicalSurface>(g)) {
        before = co->RefRadius();
        co->SetRadius(before + eps);
        after = co->RefRadius();
        what = "ref_radius";
      } else if (auto to = occ::down_cast<Geom_ToroidalSurface>(g)) {
        before = to->MinorRadius();
        to->SetMinorRadius(before + eps);
        after = to->MinorRadius();
        what = "minor_radius";
      } else {
        gp_Vec n(1, 0, 0);
        g->Translate(n * eps);
        what = "translated";
      }
      emit(name, "surface", s, c, ex,
           ",\"eps\":" + num(eps) + ",\"param\":" + str(what) + ",\"before\":" + num(before) +
               ",\"after\":" + num(after));
    }
  }
  int nf = 0;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) ++nf;
  int k = nf > 1 ? 1 : 0;
  emit(name, "face_missing", s, rebuild(s, k, -1), "DIFFERENT", ",\"face\":" + std::to_string(k));
  emit(name, "face_reversed", s, rebuild(s, -1, k), "DIFFERENT", ",\"face\":" + std::to_string(k));
}

static TopoDS_Shape revol_profile(double r0, double h, double bulge) {
  NCollection_Array1<gp_Pnt> pts(1, 5);
  pts(1) = gp_Pnt(r0, 0, 0);
  pts(2) = gp_Pnt(r0 + bulge, 0, h * 0.25);
  pts(3) = gp_Pnt(r0 + bulge * 1.4, 0, h * 0.5);
  pts(4) = gp_Pnt(r0 + bulge * 0.7, 0, h * 0.8);
  pts(5) = gp_Pnt(r0, 0, h);
  occ::handle<Geom_BSplineCurve> c = GeomAPI_PointsToBSpline(pts).Curve();
  TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(c);
  TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(r0, 0, h), gp_Pnt(r0, 0, 0));
  TopoDS_Wire w = BRepBuilderAPI_MakeWire(e1, e2);
  TopoDS_Face f = BRepBuilderAPI_MakeFace(w, true);
  return BRepPrimAPI_MakeRevol(f, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))).Shape();
}

static TopoDS_Shape loft(double r1, double r2, double r3) {
  BRepOffsetAPI_ThruSections t(true, false);
  double rs[3] = {r1, r2, r3};
  for (int i = 0; i < 3; ++i) {
    gp_Ax2 ax(gp_Pnt(0.3 * i, 0, 4.0 * i), gp_Dir(0, 0.05 * i, 1));
    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(GC_MakeCircle(ax, rs[i]).Value());
    t.AddWire(BRepBuilderAPI_MakeWire(e));
  }
  t.Build();
  return t.Shape();
}

static TopoDS_Shape filleted_box(const gp_Ax2 &ax, double r) {
  TopoDS_Shape box = BRepPrimAPI_MakeBox(ax, 10, 20, 30).Shape();
  BRepFilletAPI_MakeFillet f(box);
  for (TopExp_Explorer e(box, TopAbs_EDGE); e.More(); e.Next()) f.Add(r, TopoDS::Edge(e.Current()));
  f.Build();
  return f.Shape();
}

int main() {
  out.begin("shapediff");
  gp_Ax2 ax(gp_Pnt(1, 2, 3), gp_Dir(0.2, 0.3, 0.9), gp_Dir(0.9, -0.2, 0.0).Crossed(gp_Dir(0.2, 0.3, 0.9)));
  gp_Ax2 ax2(gp_Pnt(-1, 0.5, 2), gp_Dir(0.1, 0.2, 1));
  cases_for("box", BRepPrimAPI_MakeBox(ax, 10, 20, 30).Shape());
  cases_for("cylinder", BRepPrimAPI_MakeCylinder(ax2, 5, 12).Shape());
  cases_for("cone", BRepPrimAPI_MakeCone(ax2, 5, 2, 9).Shape());
  cases_for("sphere", BRepPrimAPI_MakeSphere(ax2, 7).Shape());
  cases_for("torus", BRepPrimAPI_MakeTorus(ax2, 8, 2.5).Shape());
  cases_for("fillet", filleted_box(ax, 2.0));
  {
    TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 20, 30).Shape();
    TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(5, 10, -1), gp_Dir(0, 0, 1)), 3, 32).Shape();
    cases_for("cut", BRepAlgoAPI_Cut(box, cyl).Shape());
  }
  cases_for("revol", revol_profile(2, 5, 1.5));
  cases_for("loft", loft(3, 5, 2));
  {
    TopoDS_Shape a = BRepPrimAPI_MakeBox(ax, 10, 20, 30).Shape();
    TopoDS_Shape b = BRepPrimAPI_MakeBox(ax, 10, 20, 30 + 1e-3).Shape();
    emit("box", "larger_box", brep_read(brep_text(a)), brep_read(brep_text(b)), "DIFFERENT", ",\"eps\":0.001");
  }
  // Benchmark pairs: a few hundred faces, identical, reordered, and moved by 1e-9 (every sample projected).
  {
    BRep_Builder B;
    TopoDS_Compound c;
    B.MakeCompound(c);
    for (int i = 0; i < 12; ++i) {
      gp_Ax2 a(gp_Pnt(40.0 * (i % 4), 40.0 * (i / 4), 0.5 * i), gp_Dir(0.05 * i, 0.02, 1));
      B.Add(c, filleted_box(a, 1.0 + 0.1 * i));
    }
    TopoDS_Shape s = brep_read(brep_text(c));
    gp_Trsf t;
    t.SetTranslation(gp_Vec(1e-9, -1e-9, 1e-9));
    // Moved by a location: the same geometry, placed 1e-9 away (a copying transform would also re-trim pcurves).
    TopoDS_Shape m = s.Moved(TopLoc_Location(t));
    emit("bench_fillets", "identical", s, s, "IDENTICAL");
    emit("bench_fillets", "reordered", s, reordered(s), "IDENTICAL");
    emit("bench_fillets", "moved", s, m, "EQUIVALENT", ",\"eps\":1e-9");
  }
  {
    BRep_Builder B;
    TopoDS_Compound c;
    B.MakeCompound(c);
    for (int i = 0; i < 60; ++i) {
      TopoDS_Shape r = revol_profile(1.0 + 0.05 * i, 3.0 + 0.1 * (i % 7), 0.5 + 0.02 * i);
      gp_Trsf t;
      t.SetTranslation(gp_Vec(12.0 * (i % 8), 12.0 * (i / 8), 0));
      B.Add(c, BRepBuilderAPI_Transform(r, t, true).Shape());
    }
    TopoDS_Shape s = brep_read(brep_text(c));
    gp_Trsf t;
    t.SetTranslation(gp_Vec(1e-9, -1e-9, 1e-9));
    // Moved by a location: the same geometry, placed 1e-9 away (a copying transform would also re-trim pcurves).
    TopoDS_Shape m = s.Moved(TopLoc_Location(t));
    emit("bench_revols", "identical", s, s, "IDENTICAL");
    emit("bench_revols", "moved", s, m, "EQUIVALENT", ",\"eps\":1e-9");
  }
  out.end();
  return 0;
}
