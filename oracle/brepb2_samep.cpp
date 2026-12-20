// BRepLib::SameParameter (edge and shape forms, forced or not), SameRange, CheckSameRange, BuildCurve3d /
// BuildCurves3d and UpdateEdgeTolerance on shapes whose edges were disturbed before the round trip:
//   - pcurves reparametrised affinely onto another range (not SameRange), or non-linearly (an interpolation of the
//     pcurve at t + a t (1 - t): same range, different parameter, small drift from the interpolation);
//   - pcurves moved in UV, 3D curves moved in space (1e-9 .. 1e-2): tolerance growth;
//   - very short ranges (1e-9 .. 1e-3 of the edge);
//   - pcurves made C0 by knot insertion (the C0 branch, not ported: counted as gaps);
//   - 3D curves removed (BuildCurve3d), edges on planes without pcurves (GetEdgeTol).
// Seam edges keep both pcurves (the same disturbance applied to each). Every op runs on a fresh read of the input
// text and writes the whole shape after it ("s"; the edge alone for the edge ops spe, sr, bc3); "e" holds a boolean result where the op has one.
// Case: {"multiloc": 0|1, "k": kind, "in": text, "ops": [...]}. Op "a": [edge index in TopExp::MapShapes(S, EDGE)
// (1-based) or 0, parameters...].
#include "brepb_common.hxx"
#include <BRep_TEdge.hxx>
#include <BRep_GCurve.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2dConvert.hxx>
#include <GeomLib.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <map>

using namespace bb;

static TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

/// The pcurve(s) of E on F: one, or two on a seam (E FORWARD then REVERSED).
static int pcurves(const TopoDS_Edge &E, const TopoDS_Face &F, occ::handle<Geom2d_Curve> pc[2], double &f, double &l) {
  TopoDS_Edge ef = TopoDS::Edge(E.Oriented(TopAbs_FORWARD));
  pc[0] = BRep_Tool::CurveOnSurface(ef, F, f, l);
  if (pc[0].IsNull()) return 0;
  if (!BRep_Tool::IsClosed(ef, F)) return 1;
  double f2, l2;
  pc[1] = BRep_Tool::CurveOnSurface(TopoDS::Edge(ef.Reversed()), F, f2, l2);
  return 2;
}

/// pc reparametrised by t -> f + (l - f) (s + a s (1 - s)), s = (t - f) / (l - f): interpolated at n points.
static occ::handle<Geom2d_Curve> nonlinear(const occ::handle<Geom2d_Curve> &pc, double f, double l, double a, int n) {
  occ::handle<TColgp_HArray1OfPnt2d> pts = new TColgp_HArray1OfPnt2d(1, n);
  occ::handle<NCollection_HArray1<double>> par = new NCollection_HArray1<double>(1, n);
  for (int k = 1; k <= n; ++k) {
    double s = (k - 1) / double(n - 1);
    double t = f + (l - f) * s;
    pts->SetValue(k, pc->Value(f + (l - f) * (s + a * s * (1 - s))));
    par->SetValue(k, t);
  }
  Geom2dAPI_Interpolate in(pts, par, false, 1e-12);
  in.Perform();
  if (!in.IsDone()) return occ::handle<Geom2d_Curve>();
  return occ::handle<Geom2d_Curve>(in.Curve());
}

/// A C0 copy of pc: a B-spline with a knot inserted to full multiplicity in the middle.
static occ::handle<Geom2d_Curve> c0(const occ::handle<Geom2d_Curve> &pc, double f, double l) {
  occ::handle<Geom2d_TrimmedCurve> tc = new Geom2d_TrimmedCurve(pc, f, l);
  occ::handle<Geom2d_BSplineCurve> bs = Geom2dConvert::CurveToBSplineCurve(tc);
  double m = 0.5 * (bs->FirstParameter() + bs->LastParameter());
  bs->InsertKnot(m, bs->Degree());
  NCollection_Array1<double> k(bs->Knots());
  BSplCLib::Reparametrize(f, l, k);
  bs->SetKnots(k);
  return bs;
}

/// Disturbs every non-degenerated edge of s (in place, before the round trip). Kinds: 0 flags only, 1 affine
/// range, 2 non-linear, 3 UV drift, 4 3D drift, 5 short range, 6 non-linear + 3D drift, 7 C0 pcurve.
static void disturb(Rng &r, const TopoDS_Shape &s, int weightC0) {
  BRep_Builder B;
  TopTools_IndexedDataMapOfShapeListOfShape ef;
  TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, ef);
  static const double drift[] = {1e-9, 1e-7, 1e-6, 1e-4, 1e-3, 1e-2};
  for (int i = 1; i <= ef.Extent(); ++i) {
    TopoDS_Edge E = TopoDS::Edge(ef.FindKey(i));
    if (BRep_Tool::Degenerated(E)) continue;
    int kind = (int)(r.next() % 7);
    if ((int)(r.next() % 100) < weightC0) kind = 7;
    if (r.next() % 5 == 0) continue;  // left as built
    double tol = BRep_Tool::Tolerance(E);
    // Choose the disturbance parameters once per edge (applied on each face).
    double sc[] = {1.0, 0.5, 2.0, 1.0};
    double scale = sc[r.next() % 4], shift = r.uniform(-3, 3);
    double a = r.uniform(-0.45, 0.45);
    int n = 8 + (int)(r.next() % 20);
    gp_Vec2d duv(r.uniform(-1, 1), r.uniform(-1, 1));
    duv *= drift[r.next() % 6];
    gp_Vec d3(bdir(r));
    d3 *= drift[r.next() % 6];
    double frac = drift[r.next() % 5] * 0.1;
    std::vector<TopoDS_Face> faces;
    for (NCollection_List<TopoDS_Shape>::Iterator it(ef.FindFromIndex(i)); it.More(); it.Next()) {
      bool dup = false;
      for (auto &x : faces) if (x.IsSame(it.Value())) dup = true;
      if (!dup) faces.push_back(TopoDS::Face(it.Value()));
    }
    double f3, l3;
    TopLoc_Location L3;
    occ::handle<Geom_Curve> c3 = BRep_Tool::Curve(E, L3, f3, l3);
    if (c3.IsNull()) continue;
    if (kind == 5) {
      double len = (l3 - f3) * frac;
      B.Range(E, f3, f3 + len);
      B.SameParameter(E, false);
      continue;
    }
    if (kind == 4 || kind == 6) {
      occ::handle<Geom_Curve> c = occ::down_cast<Geom_Curve>(c3->Translated(d3));
      B.UpdateEdge(E, c, L3, tol);
      // UpdateEdge keeps the 3D range.
    }
    bool newRange = kind == 1;
    double nf = f3 + shift, nl = nf + (l3 - f3) * scale;
    for (auto &F : faces) {
      occ::handle<Geom2d_Curve> pc[2];
      double f, l;
      int np = pcurves(E, F, pc, f, l);
      if (np == 0) continue;
      occ::handle<Geom2d_Curve> q[2];
      bool ok = true;
      for (int k = 0; k < np; ++k) {
        switch (kind) {
          case 1: GeomLib::SameRange(Precision::PConfusion(), pc[k], f, l, nf, nl, q[k]); break;
          case 2: case 6: q[k] = nonlinear(pc[k], f, l, a, n); break;
          case 3: q[k] = occ::down_cast<Geom2d_Curve>(pc[k]->Translated(duv)); break;
          case 7: q[k] = c0(pc[k], f, l); break;
          default: q[k] = pc[k];
        }
        if (q[k].IsNull()) ok = false;
      }
      if (!ok) continue;
      TopoDS_Edge ee = TopoDS::Edge(E.Oriented(TopAbs_FORWARD));
      if (np == 2) B.UpdateEdge(ee, q[0], q[1], F, tol);
      else B.UpdateEdge(ee, q[0], F, tol);
      if (newRange) B.Range(ee, F, nf, nl);
      else B.Range(ee, F, f, l);
    }
    if (newRange) B.SameRange(E, false);
    B.SameParameter(E, false);
  }
}

/// Removes the 3D curve representation of every non-degenerated edge that has a pcurve.
static void strip3d(const TopoDS_Shape &s) {
  TopTools_IndexedMapOfShape es;
  TopExp::MapShapes(s, TopAbs_EDGE, es);
  for (int i = 1; i <= es.Extent(); ++i) {
    occ::handle<BRep_TEdge> te = occ::down_cast<BRep_TEdge>(es(i).TShape());
    bool hasPc = false;
    for (auto &cr : te->Curves()) if (cr->IsCurveOnSurface()) hasPc = true;
    if (!hasPc) continue;
    NCollection_List<occ::handle<BRep_CurveRepresentation>> &l = te->ChangeCurves();
    for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator it(l); it.More();) {
      if (it.Value()->IsCurve3D()) l.Remove(it);
      else it.Next();
    }
  }
}

/// UpdateEdgeTol loops forever when the first representation of an edge without 3D curve is not a curve on
/// surface, and evaluates a null curve when such an edge is SameParameter: those shapes get no "uet" op.
static bool uetSafe(const TopoDS_Shape &s) {
  TopTools_IndexedMapOfShape es;
  TopExp::MapShapes(s, TopAbs_EDGE, es);
  for (int i = 1; i <= es.Extent(); ++i) {
    const TopoDS_Edge &e = TopoDS::Edge(es(i));
    if (BRep_Tool::Degenerated(e)) continue;
    TopLoc_Location L; double f, l;
    if (!BRep_Tool::Curve(e, L, f, l).IsNull()) continue;
    if (BRep_Tool::SameParameter(e)) return false;
    occ::handle<BRep_TEdge> te = occ::down_cast<BRep_TEdge>(e.TShape());
    if (te->Curves().IsEmpty() || !te->Curves().First()->IsCurveOnSurface()) return false;
  }
  return true;
}

int main(int argc, char **argv) {
  int ncase = argc > 1 ? atoi(argv[1]) : 300;
  oracle::Out out;
  out.begin("brepb2_samep");
  Rng r(0xb25a3e9);
  long nops = 0, ndone = 0, nthrow = 0;
  static const double tols[] = {1e-7, 1e-7, 1e-5, 1e-4, 1e-3, 1e-2};
  static const GeomAbs_Shape conts[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2, GeomAbs_C3};
  for (int ci = 0; ci < ncase; ++ci) {
    int kind = ci % 6;
    TopoDS_Shape s;
    for (;;) {
      try {
        switch (kind) {
          case 0: case 1: s = place(r, solid(r)); break;
          case 2: case 3: s = place(r, face(r)); break;
          case 4: s = place(r, wireShape(r)); break;
          default: {
            // Faces split from a solid, as a compound (shared edges kept).
            TopoDS_Shape so = place(r, solid(r));
            BRep_Builder B; TopoDS_Compound c; B.MakeCompound(c);
            for (TopExp_Explorer ex(so, TopAbs_FACE); ex.More(); ex.Next()) B.Add(c, ex.Current());
            s = c;
          }
        }
        break;
      } catch (const Standard_Failure &) {}
    }
    // Copy so the disturbances do not touch shared primitive geometry.
    std::string t0;
    s = roundTrip(s, t0);
    int sub = (int)(r.next() % 4);
    bool stripped = false;
    if (kind == 1 || kind == 3) {
      disturb(r, s, kind == 3 ? 6 : 3);
    } else if (kind == 0) {
      if (sub == 0) { strip3d(s); stripped = true; } else if (sub == 1) disturb(r, s, 0);
    } else if (kind == 2) {
      if (sub < 2) { strip3d(s); stripped = true; }
    } else if (kind == 4) {
      disturb(r, s, 0);
    } else {
      disturb(r, s, 2);
    }
    std::string text0;
    TopoDS_Shape s0 = roundTrip(s, text0);
    bool multiloc = false;
    {
      std::map<const void *, TopLoc_Location> seen;
      for (TopExp_Explorer ex(s0, TopAbs_VERTEX); ex.More(); ex.Next()) {
        auto it = seen.find(ex.Current().TShape().get());
        if (it == seen.end()) seen[ex.Current().TShape().get()] = ex.Current().Location();
        else if (!it->second.IsEqual(ex.Current().Location())) multiloc = true;
      }
    }
    TopTools_IndexedMapOfShape es0;
    TopExp::MapShapes(s0, TopAbs_EDGE, es0);
    int ne = es0.Extent();
    Ops ops;
    auto fresh = [&] { return readText(text0); };
    auto edge = [&](const TopoDS_Shape &x, int i) {
      TopTools_IndexedMapOfShape es;
      TopExp::MapShapes(x, TopAbs_EDGE, es);
      return TopoDS::Edge(es(i));
    };
    double tol = tols[r.next() % 6];
    for (int forced = 0; forced < 2; ++forced)
      ops.op("sps", {0, tol, (double)forced}, [&] { TopoDS_Shape x = fresh(); BRepLib::SameParameter(x, tol, forced == 1); return std::make_pair(0, x); });
    int nE = std::min(ne, 6);
    for (int k = 0; k < nE && ne > 0; ++k) {
      int i = 1 + (int)(r.next() % ne);
      double t = tols[r.next() % 6];
      ops.op("spe", {(double)i, t}, [&] { TopoDS_Shape x = fresh(); TopoDS_Edge e = edge(x, i); BRepLib::SameParameter(e, t); return std::make_pair(0, TopoDS_Shape(e)); });
      if (k < 3) {
        ops.op("sr", {(double)i, t}, [&] { TopoDS_Shape x = fresh(); TopoDS_Edge e = edge(x, i); BRepLib::SameRange(e, t); return std::make_pair(0, TopoDS_Shape(e)); });
        ops.op("csr", {(double)i, t}, [&] { TopoDS_Shape x = fresh(); return std::make_pair((int)BRepLib::CheckSameRange(edge(x, i), t), TopoDS_Shape()); });
      }
      if (stripped || k == 0) {
        GeomAbs_Shape c = conts[r.next() % 4];
        int md = r.next() % 3 == 0 ? 14 : 3 + (int)(r.next() % 9);
        int ms = r.next() % 2 ? 0 : 1 + (int)(r.next() % 40);
        ops.op("bc3", {(double)i, t, (double)c, (double)md, (double)ms}, [&] {
          TopoDS_Shape x = fresh();
          TopoDS_Edge e = edge(x, i);
          bool ok = BRepLib::BuildCurve3d(e, t, c, md, ms);
          return std::make_pair((int)ok, TopoDS_Shape(e));
        });
      }
    }
    if (stripped) {
      double t = tols[r.next() % 6];
      ops.op("bcs", {0, t}, [&] { TopoDS_Shape x = fresh(); bool ok = BRepLib::BuildCurves3d(x, t); return std::make_pair((int)ok, x); });
      // Build the 3D curves, then make them same parameter (the usual sequence).
      ops.op("bcsp", {0, t}, [&] {
        TopoDS_Shape x = fresh();
        BRepLib::BuildCurves3d(x, t);
        BRepLib::SameParameter(x, t, false);
        return std::make_pair(0, x);
      });
    }
    if (uetSafe(s0)) {
      static const double mins[] = {1e-7, 1e-5, 1e-3};
      double mn = mins[r.next() % 3], mx = r.next() % 4 == 0 ? 1e-6 : 1.0;
      ops.op("uet", {0, mn, mx}, [&] { TopoDS_Shape x = fresh(); bool ok = BRepLib::UpdateEdgeTolerance(x, mn, mx); return std::make_pair((int)ok, x); });
    }
    nops += ops.n; ndone += ops.done; nthrow += ops.thrown;
    out.case_("{\"multiloc\":" + std::to_string((int)multiloc) + ",\"k\":" + std::to_string(kind) + ",\"in\":" + jstr(text0) + ",\"ops\":[\n" + ops.s + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_samep: %ld ops, %ld results, %ld thrown\n", nops, ndone, nthrow);
}
