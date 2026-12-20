// BRepLib_MakeEdge on a pcurve and a surface (the edge carries only the pcurve; BRepBuilderAPI_MakeEdge forwards
// here): whole pcurve, parameters, points, vertices (projected through Adaptor3d_CurveOnSurface + Extrema_ExtPC),
// vertices + parameters, points + parameters. Surfaces: the faces of badapt_common.hxx (planes, cylinders, cones,
// spheres, tori, B-spline, extrusion and revolution surfaces); pcurves: lines (infinite), circles, ellipses,
// Bezier and B-spline curves, trimmed curves; in the face's UV box and beyond. Case: {"in": compound [face carrying
// the surface, edge carrying the pcurve on it, vertices...], "ops": [...]} (brepb_common.hxx).
#include "brepb_common.hxx"

using namespace bb;

static occ::handle<Geom2d_Curve> pcurve(Rng &r, double u1, double u2, double v1, double v2) {
  double du = u2 - u1, dv = v2 - v1;
  gp_Pnt2d c(r.uniform(u1, u2), r.uniform(v1, v2));
  gp_Dir2d d(r.uniform(-1, 1) + 1e-3, r.uniform(-1, 1));
  if (r.next() % 4 == 0) d = r.next() % 2 ? gp_Dir2d(1, 0) : gp_Dir2d(0, 1); // iso lines
  double rad = std::min(du, dv) * r.uniform(0.05, 0.6) + 1e-3;
  switch (r.next() % 7) {
    case 0: case 1: return new Geom2d_Line(c, d);
    case 2: return new Geom2d_Circle(gp_Ax2d(c, d), rad);
    case 3: return new Geom2d_Ellipse(gp_Ax2d(c, d), rad, rad * r.uniform(0.2, 1));
    case 4: {
      int np = 2 + (int)(r.next() % 5);
      NCollection_Array1<gp_Pnt2d> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt2d(r.uniform(u1, u2), r.uniform(v1, v2));
      return new Geom2d_BezierCurve(p);
    }
    case 5: {
      int deg = 1 + (int)(r.next() % 3), nk = 2 + (int)(r.next() % 4);
      NCollection_Array1<double> k(1, nk); NCollection_Array1<int> m(1, nk);
      double t = r.uniform(-2, 2);
      for (int i = 1; i <= nk; ++i) { k(i) = t; t += r.uniform(0.1, 2); m(i) = 1; }
      m(1) = m(nk) = deg + 1;
      int np = BSplCLib::NbPoles(deg, false, m);
      NCollection_Array1<gp_Pnt2d> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt2d(r.uniform(u1, u2), r.uniform(v1, v2));
      return new Geom2d_BSplineCurve(p, k, m, deg);
    }
    default: {
      occ::handle<Geom2d_Curve> b = r.next() % 2 ? occ::handle<Geom2d_Curve>(new Geom2d_Line(c, d))
                                                  : occ::handle<Geom2d_Curve>(new Geom2d_Circle(gp_Ax2d(c, d), rad));
      double a = r.uniform(-3, 3), e = a + r.uniform(0.1, 6);
      return new Geom2d_TrimmedCurve(b, a, e, r.next() % 4 != 0);
    }
  }
}

int main() {
  oracle::Out out;
  out.begin("brepb_pcurve");
  Rng r(0xb5eb2d);
  long nops = 0, ndone = 0, nthrown = 0;
  for (int ci = 0; ci < 300; ++ci) {
    TopoDS_Face F0;
    { TopExp_Explorer ex(face(r, (int)(r.next() % 8)), TopAbs_FACE); F0 = TopoDS::Face(ex.Current()); }
    occ::handle<Geom_Surface> S0 = BRep_Tool::Surface(F0);
    double u1, u2, v1, v2;
    BRepTools::UVBounds(F0, u1, u2, v1, v2);
    occ::handle<Geom2d_Curve> c0 = pcurve(r, u1, u2, v1, v2);
    BRep_Builder B;
    TopoDS_Face F;
    B.MakeFace(F, S0, 1e-7);
    TopoDS_Edge E;
    B.MakeEdge(E);
    B.UpdateEdge(E, c0, F, 1e-7);
    double f = c0->FirstParameter(), l = c0->LastParameter();
    double ff = Precision::IsInfinite(f) ? -r.uniform(1, 20) : f;
    double ll = Precision::IsInfinite(l) ? r.uniform(1, 20) : l;
    B.Range(E, F, ff, ll);
    std::vector<TopoDS_Shape> in{F, E};
    std::vector<double> vt;
    const int nv = 7;
    auto at = [&](const occ::handle<Geom2d_Curve> &c, const occ::handle<Geom_Surface> &s, double t) {
      gp_Pnt2d q = c->Value(t);
      return s->Value(q.X(), q.Y());
    };
    for (int k = 0; k < nv; ++k) {
      double t = k == 0 ? ff : k == 1 ? ll : r.uniform(ff, ll);
      gp_Pnt p;
      try { p = at(c0, S0, t); } catch (const Standard_Failure &) {}
      if (k == 5) p = p.Translated(gp_Vec(bdir(r)) * r.uniform(1, 10));
      else if (k == 6) p = BRep_Tool::Pnt(TopoDS::Vertex(in[2]));
      else if (k >= 2) p = noisy(r, p);
      TopoDS_Vertex v;
      B.MakeVertex(v, p, vtol(r));
      in.push_back(v);
      vt.push_back(t);
    }
    Inputs I(in);
    TopoDS_Face FR = TopoDS::Face(I.items[0]);
    occ::handle<Geom_Surface> S = BRep_Tool::Surface(FR);
    occ::handle<Geom2d_Curve> C;
    { double a, b; C = BRep_Tool::CurveOnSurface(I.e(1), FR, a, b); }
    if (C.IsNull() || S.IsNull()) { --ci; continue; }
    auto vi = [&]() { int k = (int)(r.next() % (nv + 1)); return k == nv ? -1 : k + 2; };
    auto pt = [&]() {
      double t = r.uniform(ff, ll);
      if (r.next() % 4 == 0) t = r.next() % 2 ? ff : ll;
      gp_Pnt p;
      try { p = at(C, S, t); } catch (const Standard_Failure &) {}
      return std::make_pair(t, noisy(r, p));
    };
    auto param = [&]() {
      double t = r.uniform(ff, ll);
      switch (r.next() % 12) {
        case 10: return Precision::IsInfinite(f) ? f : t;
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
    ops.op("s", {}, [&] { BRepLib_MakeEdge me(C, S); return edgeRes(me); });
    for (int k = 0; k < 5; ++k) {
      double p1 = param(), p2 = r.next() % 8 == 0 ? p1 : param();
      ops.op("sp", {p1, p2}, [&] { BRepLib_MakeEdge me(C, S, p1, p2); return edgeRes(me); });
    }
    for (int k = 0; k < 3; ++k) {
      auto a = pt(), b = pt();
      if (r.next() % 10 == 0) b = a;
      V args; put(args, a.second); put(args, b.second);
      ops.op("sP", args, [&] { BRepLib_MakeEdge me(C, S, a.second, b.second); return edgeRes(me); });
    }
    for (int k = 0; k < 5; ++k) {
      int i1 = vi(), i2 = r.next() % 8 == 0 ? i1 : vi();
      ops.op("sv", {(double)i1, (double)i2}, [&] { BRepLib_MakeEdge me(C, S, I.v(i1), I.v(i2)); return edgeRes(me); });
    }
    for (int k = 0; k < 4; ++k) {
      int i1 = vi(), i2 = vi();
      double p1 = i1 > 0 && r.next() % 3 ? vt[i1 - 2] : param(), p2 = i2 > 0 && r.next() % 3 ? vt[i2 - 2] : param();
      ops.op("svp", {(double)i1, (double)i2, p1, p2},
             [&] { BRepLib_MakeEdge me(C, S, I.v(i1), I.v(i2), p1, p2); return edgeRes(me); });
    }
    for (int k = 0; k < 2; ++k) {
      auto a = pt(), b = pt();
      double p1 = r.next() % 3 ? a.first : param(), p2 = r.next() % 3 ? b.first : param();
      V args; put(args, a.second); put(args, b.second); put(args, p1); put(args, p2);
      ops.op("sPp", args, [&] { BRepLib_MakeEdge me(C, S, a.second, b.second, p1, p2); return edgeRes(me); });
    }
    out.case_("{\"in\":" + jstr(I.brep) + ",\"ops\":[\n" + ops.s + "]}");
    nops += ops.n; ndone += ops.done; nthrown += ops.thrown;
  }
  out.end();
  std::fprintf(stderr, "brepb_pcurve: %ld ops, %ld done, %ld threw\n", nops, ndone, nthrown);
}
