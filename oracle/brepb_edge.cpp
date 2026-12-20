// BRepLib_MakeEdge on 3D curves (the BRepBuilderAPI_MakeEdge constructors forward to it): every Init form (whole
// curve, parameters, points, vertices, vertices + parameters, points + parameters) and the segment forms (two
// points, two vertices). Curves: lines, conics, Bezier, B-spline (periodic and not), trimmed curves (unwrapped
// to the basis), offset curves. Parameters in range, swapped, equal, slightly and far out of range, shifted by
// periods; points on the curve with noise from 0 to 1e-2; vertices with tolerances 1e-7..1e-1, shared, null,
// coincident. Case: {"in": compound [edge carrying the curve, vertices...], "ops": [...]} (brepb_common.hxx).
#include "brepb_common.hxx"
#include <Geom_OffsetCurve.hxx>
#include <Geom_TrimmedCurve.hxx>

// BRepTools::Read does not give back an offset curve with offset 0 or a C0 basis (null curve; inside a trimmed
// curve it crashes the reader).
static bool readable(const occ::handle<Geom_Curve> &c) {
  if (auto t = occ::down_cast<Geom_TrimmedCurve>(c)) return readable(t->BasisCurve());
  if (auto o = occ::down_cast<Geom_OffsetCurve>(c)) return o->Offset() != 0 && o->BasisCurve()->Continuity() != GeomAbs_C0 && readable(o->BasisCurve());
  return true;
}

using namespace bb;

int main() {
  oracle::Out out;
  out.begin("brepb_edge");
  Rng r(0xb5eb0e);
  long nops = 0, ndone = 0, nthrown = 0;
  std::map<int, int> errs;
  for (int ci = 0; ci < 400; ++ci) {
    static const int fams[] = {0, 1, 2, 3, 4, 1, 2, 5, 6, 7, 7, 8, 8, 8, 9};
    int fam = fams[r.next() % 15];
    V enc;
    occ::handle<Geom_Curve> c0;
    for (;;) {
      enc.clear();
      try { ext::genCurve(r, enc, fam); c0 = ext::decode(enc); if (readable(c0)) break; } catch (const Standard_Failure &) {}
    }
    double f = c0->FirstParameter(), l = c0->LastParameter();
    double ff = Precision::IsInfinite(f) ? -r.uniform(1, 20) : f;
    double ll = Precision::IsInfinite(l) ? r.uniform(1, 20) : l;
    BRep_Builder B;
    TopoDS_Edge E0;
    B.MakeEdge(E0, c0, 1e-7);
    std::vector<TopoDS_Shape> in{E0};
    // The vertex pool: on the curve (ends, inside) with noise, a far one, a coincident twin of the first.
    std::vector<double> vt;
    const int nv = 7;
    for (int k = 0; k < nv; ++k) {
      double t = k == 0 ? ff : k == 1 ? ll : r.uniform(ff, ll);
      gp_Pnt p;
      try { p = c0->Value(t); } catch (const Standard_Failure &) { p = gp_Pnt(); }
      if (k == 5) p = p.Translated(gp_Vec(bdir(r)) * r.uniform(1, 10));
      else if (k == 6) p = BRep_Tool::Pnt(TopoDS::Vertex(in[1]));
      else if (k >= 2) p = noisy(r, p);
      TopoDS_Vertex v;
      B.MakeVertex(v, p, vtol(r));
      in.push_back(v);
      vt.push_back(t);
    }
    Inputs I(in);
    occ::handle<Geom_Curve> C;
    { double a, b; C = BRep_Tool::Curve(I.e(0), a, b); }
    if (C.IsNull()) { --ci; continue; } // an offset curve with offset 0 does not read back
    auto vi = [&]() { int k = (int)(r.next() % (nv + 1)); return k == nv ? -1 : k + 1; };
    auto pt = [&]() {
      double t = r.uniform(ff, ll);
      if (r.next() % 4 == 0) t = r.next() % 2 ? ff : ll;
      gp_Pnt p;
      try { p = C->Value(t); } catch (const Standard_Failure &) {}
      return std::make_pair(t, noisy(r, p));
    };
    auto param = [&]() {
      double t = r.uniform(ff, ll);
      switch (r.next() % 12) {
        case 10: return Precision::IsInfinite(f) ? f : t; // infinite ends: a vertex there is refused
        case 11: return Precision::IsInfinite(l) ? l : t;
        case 0: return ff;
        case 1: return ll;
        case 2: return ff - (r.next() % 2 ? 1e-10 : r.uniform(0.01, 2));
        case 3: return ll + (r.next() % 2 ? 1e-10 : r.uniform(0.01, 2));
        case 4: if (C->IsPeriodic()) return t + C->Period() * (double)((int)(r.next() % 5) - 2); return t;
        default: return t;
      }
    };
    Ops ops;
    auto edgeRes = [](BRepLib_MakeEdge &me) {
      return std::make_pair((int)me.Error(), me.IsDone() ? me.Shape() : TopoDS_Shape());
    };
    ops.op("c", {}, [&] { BRepLib_MakeEdge me(C); return edgeRes(me); });
    for (int k = 0; k < 5; ++k) {
      double p1 = param(), p2 = r.next() % 8 == 0 ? p1 : param();
      ops.op("cp", {p1, p2}, [&] { BRepLib_MakeEdge me(C, p1, p2); return edgeRes(me); });
    }
    for (int k = 0; k < 3; ++k) {
      auto a = pt(), b = r.next() % 8 == 0 ? pt() : pt();
      if (r.next() % 10 == 0) b = a;
      V args; put(args, a.second); put(args, b.second);
      ops.op("cP", args, [&] { BRepLib_MakeEdge me(C, a.second, b.second); return edgeRes(me); });
    }
    for (int k = 0; k < 5; ++k) {
      int i1 = vi(), i2 = r.next() % 8 == 0 ? i1 : vi();
      ops.op("cv", {(double)i1, (double)i2}, [&] { BRepLib_MakeEdge me(C, I.v(i1), I.v(i2)); return edgeRes(me); });
    }
    for (int k = 0; k < 4; ++k) {
      int i1 = vi(), i2 = vi();
      double p1 = i1 > 0 && r.next() % 3 ? vt[i1 - 1] : param(), p2 = i2 > 0 && r.next() % 3 ? vt[i2 - 1] : param();
      ops.op("cvp", {(double)i1, (double)i2, p1, p2},
             [&] { BRepLib_MakeEdge me(C, I.v(i1), I.v(i2), p1, p2); return edgeRes(me); });
    }
    for (int k = 0; k < 2; ++k) {
      auto a = pt(), b = pt();
      double p1 = r.next() % 3 ? a.first : param(), p2 = r.next() % 3 ? b.first : param();
      V args; put(args, a.second); put(args, b.second); put(args, p1); put(args, p2);
      ops.op("cPp", args, [&] { BRepLib_MakeEdge me(C, a.second, b.second, p1, p2); return edgeRes(me); });
    }
    {
      auto a = pt(), b = pt();
      if (r.next() % 6 == 0) b = a;
      V args; put(args, a.second); put(args, b.second);
      ops.op("pp", args, [&] { BRepLib_MakeEdge me(a.second, b.second); return edgeRes(me); });
      int i1 = vi(), i2 = vi();
      if (i1 < 0) i1 = 1;
      if (i2 < 0) i2 = 7;
      ops.op("vv", {(double)i1, (double)i2}, [&] { BRepLib_MakeEdge me(I.v(i1), I.v(i2)); return edgeRes(me); });
    }
    out.case_("{\"fam\":" + std::to_string(fam) + ",\"in\":" + jstr(I.brep) + ",\"ops\":[\n" + ops.s + "]}");
    nops += ops.n; ndone += ops.done; nthrown += ops.thrown;
  }
  out.end();
  std::fprintf(stderr, "brepb_edge: %ld ops, %ld done, %ld threw\n", nops, ndone, nthrown);
}
