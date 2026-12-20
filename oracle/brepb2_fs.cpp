// BRepLib_FindSurface, BRepLib_MakeFace(W, OnlyPlane), BRepBuilderAPI_FindPlane, BRepLib_MakeShell,
// BRepLib_MakeEdge2d and BRepLib_MakeWire::Add(list of edges). Every op runs on a fresh read of the input text.
//
// Case kinds (ci % 8) and their ops:
//   0 wires of faces of placed solids (pcurves on an existing surface; seams; reversed wires)
//   1 planar wires without pcurves: noisy polygons, rounded polygons of arcs, B-spline / Bezier / ellipse loops,
//     in either direction (FindSurface orients the plane by the wire)
//   2 non-planar or near-planar 3D polygons (tolerance 5x rule with Tol < 0)
//   3 compounds of the edges of a face (an existing surface without a wire), and of a few faces' edges
//      -> "fs" [tol, onlyPlane, onlyClosed]: e = Found + 2 Existed; s = compound [face on the surface (when
//         found) with the location, vertex (Tolerance, ToleranceReached, 0)]
//      -> "mfw" [onlyPlane] (wire inputs): e = BRepLib_FaceError; s = the face
//      -> "fp" [tol]: e = Found; s = face on the plane
//   4 surfaces (as a face on them): "msh" [segment] and "mshb" [u0,u1,v0,v1,segment]: e = BRepLib_ShellError,
//     s = the shell
//   5 2D curves (as the pcurve of an edge on the XOY plane, then free vertices): "e2c" [], "e2p" [p1,p2],
//     "e2pp" [x1,y1,x2,y2], "e2v" [] (vertices 1, 2 of the input), "e2vp" [p1,p2], "e2pt" [x1,y1,x2,y2,p1,p2],
//     "e2ll" [x1,y1,x2,y2] (MakeEdge2d(P1, P2)), "e2vv" [] (MakeEdge2d(V1, V2)): e = BRepLib_EdgeError,
//     s = the edge
//   6, 7 edges of polygons / face wires rebuilt independently with noisy, tolerant vertices, shuffled, some
//     disconnected: "mwl" [k]: Add(E) for the first k edges, then Add(list of the others): e = BRepLib_WireError
//     (+ 100 when IsDone), s = the wire when done
#include "brepb_common.hxx"
#include <BRepBuilderAPI_FindPlane.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepLib_MakeEdge2d.hxx>
#include <BRepLib_MakeFace.hxx>
#include <BRepLib_MakePolygon.hxx>
#include <BRepLib_MakeShell.hxx>
#include <BRepLib_MakeWire.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>

using namespace bb;

static TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

static TopoDS_Shape nth(const TopoDS_Shape &c, int i) {
  int k = 0;
  for (TopoDS_Iterator it(c); it.More(); it.Next(), ++k)
    if (k == i) return it.Value();
  return TopoDS_Shape();
}

static TopoDS_Shape compound(const std::vector<TopoDS_Shape> &v) {
  BRep_Builder B; TopoDS_Compound c; B.MakeCompound(c);
  for (auto &s : v) B.Add(c, s);
  return c;
}

// ---------- inputs ----------
static gp_Pnt onPlane(const gp_Ax2 &a, double x, double y) {
  return gp_Pnt(a.Location().XYZ() + x * a.XDirection().XYZ() + y * a.YDirection().XYZ());
}

static TopoDS_Shape planarWire(Rng &r) {
  gp_Ax2 a = axes(r);
  double R = len(r) + 1;
  int n = 3 + (int)(r.next() % 6);
  bool rev = r.next() % 2;
  switch (r.next() % 5) {
    case 0: case 1: {
      BRepLib_MakePolygon mp;
      static const double nz[] = {0, 0, 1e-9, 1e-7, 1e-5, 1e-3};
      double z = nz[r.next() % 6];
      for (int i = 0; i < n; ++i) {
        double t = 2 * M_PI * (rev ? n - i : i) / n, rr = R * r.uniform(0.6, 1.4);
        gp_Pnt p = onPlane(a, rr * std::cos(t), rr * std::sin(t));
        if (z > 0) p.Translate(gp_Vec(a.Direction()) * r.uniform(-z, z));
        mp.Add(p);
      }
      mp.Close();
      return mp.Wire();
    }
    case 2: {
      // A rounded polygon: arcs and segments.
      std::vector<gp_Pnt> c;
      for (int i = 0; i < n; ++i) { double t = 2 * M_PI * (rev ? n - i : i) / n; c.push_back(onPlane(a, R * std::cos(t), R * std::sin(t))); }
      double rad = R * r.uniform(0.05, 0.25);
      BRepBuilderAPI_MakeWire mw;
      std::vector<gp_Pnt> pin(n), pout(n), pmid(n);
      for (int i = 0; i < n; ++i) {
        gp_Vec dp(c[i], c[(i + n - 1) % n]), dn(c[i], c[(i + 1) % n]);
        dp.Normalize(); dn.Normalize();
        gp_Vec bis = dp + dn; bis.Normalize();
        double half = dp.Angle(dn) / 2, d = rad / std::tan(half);
        pin[i] = c[i].Translated(dp * d); pout[i] = c[i].Translated(dn * d);
        pmid[i] = c[i].Translated(bis * (rad / std::sin(half))).Translated(-bis * rad);
      }
      for (int i = 0; i < n; ++i) {
        mw.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(pin[i], pmid[i], pout[i]).Value()).Edge());
        mw.Add(BRepBuilderAPI_MakeEdge(pout[i], pin[(i + 1) % n]).Edge());
      }
      return mw.Wire();
    }
    case 3: {
      // A closed interpolated B-spline (one edge), or two Bezier halves.
      if (r.next() % 2) {
        occ::handle<TColgp_HArray1OfPnt> p = new TColgp_HArray1OfPnt(1, n + 2);
        for (int i = 1; i <= n + 2; ++i) { double t = 2 * M_PI * (rev ? n + 2 - i : i) / (n + 2), rr = R * r.uniform(0.7, 1.3); p->SetValue(i, onPlane(a, rr * std::cos(t), rr * std::sin(t))); }
        GeomAPI_Interpolate in(p, r.next() % 2 == 0, 1e-7);
        in.Perform();
        TopoDS_Edge e = BRepBuilderAPI_MakeEdge(in.Curve()).Edge();
        BRepBuilderAPI_MakeWire mw(e);
        if (!BRep_Tool::IsClosed(e)) mw.Add(BRepBuilderAPI_MakeEdge(TopExp::LastVertex(e), TopExp::FirstVertex(e)).Edge());
        return mw.Wire();
      }
      NCollection_Array1<gp_Pnt> p1(1, 4), p2(1, 4);
      p1(1) = onPlane(a, -R, 0); p1(2) = onPlane(a, -R, R); p1(3) = onPlane(a, R, R * 1.2); p1(4) = onPlane(a, R, 0);
      p2(1) = p1(4); p2(2) = onPlane(a, R, -R); p2(3) = onPlane(a, -R, -R * 0.7); p2(4) = p1(1);
      TopoDS_Edge e1 = BRepBuilderAPI_MakeEdge(occ::handle<Geom_Curve>(new Geom_BezierCurve(p1))).Edge();
      TopoDS_Edge e2 = BRepBuilderAPI_MakeEdge(occ::handle<Geom_Curve>(new Geom_BezierCurve(p2)), TopExp::LastVertex(e1), TopExp::FirstVertex(e1)).Edge();
      TopoDS_Wire w = BRepBuilderAPI_MakeWire(e1, e2).Wire();
      return rev ? w.Reversed() : w;
    }
    default: {
      // A full circle or ellipse edge.
      occ::handle<Geom_Curve> c;
      if (r.next() % 2) c = new Geom_Circle(a, R); else c = new Geom_Ellipse(a, R * 1.5, R);
      TopoDS_Wire w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c).Edge()).Wire();
      return rev ? w.Reversed() : w;
    }
  }
}

static TopoDS_Shape skewPolygon(Rng &r) {
  gp_Ax2 a = axes(r);
  double R = len(r) + 1;
  int n = 4 + (int)(r.next() % 5);
  static const double hz[] = {1e-6, 1e-4, 1e-3, 1e-2, 0.5};
  double h = hz[r.next() % 5];
  BRepLib_MakePolygon mp;
  for (int i = 0; i < n; ++i) {
    double t = 2 * M_PI * i / n;
    mp.Add(onPlane(a, R * std::cos(t), R * std::sin(t)).Translated(gp_Vec(a.Direction()) * (i % 2 ? h : -h)));
  }
  if (r.next() % 4) mp.Close();
  return mp.Wire();
}

static TopoDS_Shape faceWire(Rng &r, bool solidFace) {
  TopoDS_Shape s = solidFace ? place(r, solid(r)) : face(r);
  TopTools_IndexedMapOfShape fs; TopExp::MapShapes(s, TopAbs_FACE, fs);
  TopoDS_Face f = TopoDS::Face(fs(1 + (int)(r.next() % fs.Extent())));
  TopTools_IndexedMapOfShape ws; TopExp::MapShapes(f, TopAbs_WIRE, ws);
  TopoDS_Shape w = ws(1 + (int)(r.next() % ws.Extent()));
  if (r.next() % 4 == 0) w.Reverse();
  return w;
}

static TopoDS_Shape edgeCompound(Rng &r) {
  TopoDS_Shape s = r.next() % 2 ? place(r, solid(r)) : face(r);
  TopTools_IndexedMapOfShape fs; TopExp::MapShapes(s, TopAbs_FACE, fs);
  std::vector<TopoDS_Shape> es;
  int nf = r.next() % 3 == 0 ? fs.Extent() : 1;
  int f0 = (int)(r.next() % fs.Extent());
  for (int k = 0; k < nf; ++k)
    for (TopExp_Explorer ex(fs(1 + (f0 + k) % fs.Extent()), TopAbs_EDGE); ex.More(); ex.Next()) es.push_back(ex.Current());
  return compound(es);
}

static occ::handle<Geom_Surface> surf(Rng &r) {
  gp_Ax3 a = bax3(r);
  switch (r.next() % 7) {
    case 0: return new Geom_Plane(a);
    case 1: return new Geom_CylindricalSurface(a, len(r));
    case 2: return new Geom_ConicalSurface(a, r.uniform(0.1, 1.4), len(r));
    case 3: return new Geom_SphericalSurface(a, len(r));
    case 4: { double R = len(r) + 1; return new Geom_ToroidalSurface(a, R, R * r.uniform(0.05, 0.9)); }
    default: return bsurf(r);
  }
}

static occ::handle<Geom2d_Curve> curve2d(Rng &r) {
  gp_Pnt2d o(r.uniform(-10, 10), r.uniform(-10, 10));
  double t = r.uniform(0, 2 * M_PI);
  gp_Ax2d ax(o, gp_Dir2d(std::cos(t), std::sin(t)));
  double R = r.uniform(0.5, 10);
  switch (r.next() % 9) {
    case 0: return new Geom2d_Line(ax);
    case 1: case 2: return new Geom2d_Circle(ax, R);
    case 3: return new Geom2d_Ellipse(ax, R * 1.7, R);
    case 4: return new Geom2d_Parabola(ax, R);
    case 5: return new Geom2d_Hyperbola(ax, R * 1.3, R);
    case 6: {
      int n = 3 + (int)(r.next() % 4);
      NCollection_Array1<gp_Pnt2d> p(1, n);
      for (int i = 1; i <= n; ++i) p(i) = gp_Pnt2d(o.X() + i * R * 0.5, o.Y() + r.uniform(-R, R));
      return new Geom2d_BezierCurve(p);
    }
    case 7: {
      occ::handle<Geom2d_Curve> c = new Geom2d_Circle(ax, R);
      double u1 = r.uniform(0, 3), u2 = u1 + r.uniform(0.3, 3);
      return new Geom2d_TrimmedCurve(c, u1, u2);
    }
    default: {
      int n = 4 + (int)(r.next() % 5);
      bool per = r.next() % 3 == 0;
      occ::handle<TColgp_HArray1OfPnt2d> p = new TColgp_HArray1OfPnt2d(1, n);
      for (int i = 1; i <= n; ++i) {
        if (per) { double s = 2 * M_PI * (i - 1) / n, rr = R * r.uniform(0.7, 1.3); p->SetValue(i, gp_Pnt2d(o.X() + rr * std::cos(s), o.Y() + rr * std::sin(s))); }
        else p->SetValue(i, gp_Pnt2d(o.X() + i * R * 0.4, o.Y() + r.uniform(-R, R)));
      }
      Geom2dAPI_Interpolate in(p, per, 1e-7);
      in.Perform();
      return occ::handle<Geom2d_Curve>(in.Curve());
    }
  }
}

static TopoDS_Edge carrier(const occ::handle<Geom2d_Curve> &c) {
  BRep_Builder B; TopoDS_Edge e; B.MakeEdge(e);
  B.UpdateEdge(e, c, BRepLib::Plane(), TopLoc_Location(), 1e-7);
  double f = c->FirstParameter(), l = c->LastParameter();
  B.Range(e, Precision::IsInfinite(f) ? -1.0 : f, Precision::IsInfinite(l) ? 1.0 : l);
  return e;
}

static gp_Pnt2d c2val(const occ::handle<Geom2d_Curve> &c, double u) { return c->Value(u); }

/// Edges rebuilt independently (own vertices, nudged and tolerant), shuffled; sometimes a far edge.
static TopoDS_Shape looseEdges(Rng &r) {
  TopoDS_Shape w;
  if (r.next() % 2) {
    BRepLib_MakePolygon mp;
    gp_Ax2 a = axes(r);
    int n = 3 + (int)(r.next() % 6);
    double R = len(r) + 1;
    for (int i = 0; i < n; ++i) { double t = 2 * M_PI * i / n; mp.Add(onPlane(a, R * std::cos(t), R * std::sin(t)).Translated(gp_Vec(a.Direction()) * r.uniform(-1, 1))); }
    if (r.next() % 3) mp.Close();
    w = mp.Wire();
  } else {
    w = faceWire(r, true);
  }
  static const double nz[] = {0, 1e-9, 1e-8, 1e-6, 1e-5, 1e-3};
  std::vector<TopoDS_Shape> es;
  for (TopExp_Explorer ex(w, TopAbs_EDGE); ex.More(); ex.Next()) {
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    if (BRep_Tool::Degenerated(e)) continue;
    double f, l;
    occ::handle<Geom_Curve> c = BRep_Tool::Curve(e, f, l);
    if (c.IsNull()) continue;
    TopLoc_Location loc = e.Location();
    if (!loc.IsIdentity()) c = occ::down_cast<Geom_Curve>(c->Transformed(loc.Transformation()));
    double d = nz[r.next() % 6];
    gp_Pnt p1 = c->Value(f).Translated(gp_Vec(bdir(r)) * d), p2 = c->Value(l).Translated(gp_Vec(bdir(r)) * d);
    BRep_Builder B;
    TopoDS_Vertex v1, v2;
    double t1 = std::max(1e-7, 2 * d * r.uniform(1, 3)), t2 = std::max(1e-7, 2 * d * r.uniform(1, 3));
    B.MakeVertex(v1, p1, t1);
    if (p1.Distance(p2) < 1e-7) v2 = v1; else B.MakeVertex(v2, p2, t2);
    BRepLib_MakeEdge me(c, v1, v2, f, l);
    if (!me.IsDone()) continue;
    TopoDS_Shape ne = me.Edge();
    if (r.next() % 4 == 0) ne.Reverse();
    es.push_back(ne);
  }
  if (r.next() % 5 == 0 && !es.empty()) es.push_back(BRepBuilderAPI_MakeEdge(gp_Pnt(1e3, 1e3, 1e3), gp_Pnt(1e3 + 1, 1e3, 1e3)).Edge());
  for (size_t i = es.size(); i > 1; --i) std::swap(es[i - 1], es[r.next() % i]);
  return compound(es);
}

// ---------- ops ----------
static std::pair<int, TopoDS_Shape> fsResult(const BRepLib_FindSurface &fs) {
  BRep_Builder B;
  std::vector<TopoDS_Shape> v;
  if (fs.Found()) { TopoDS_Face f; B.MakeFace(f, fs.Surface(), fs.Location(), 1e-7); v.push_back(f); }
  TopoDS_Vertex tv; B.MakeVertex(tv, gp_Pnt(fs.Tolerance(), fs.ToleranceReached(), 0), 1e-7);
  v.push_back(tv);
  return {(int)fs.Found() + 2 * (int)fs.Existed(), compound(v)};
}

int main(int argc, char **argv) {
  int ncase = argc > 1 ? atoi(argv[1]) : 1000;
  oracle::Out out;
  out.begin("brepb2_fs");
  Rng r(0xb2f5c0d);
  long nops = 0, ndone = 0, nthrow = 0;
  static const double tols[] = {-1, -1, 1e-7, 1e-5, 1e-3, 1e-1};
  for (int ci = 0; ci < ncase; ++ci) {
    int kind = ci % 8;
    TopoDS_Shape s;
    for (;;) {
      try {
        switch (kind) {
          case 0: s = faceWire(r, r.next() % 2); break;
          case 1: s = planarWire(r); break;
          case 2: s = skewPolygon(r); break;
          case 3: s = edgeCompound(r); break;
          case 4: { BRep_Builder B; TopoDS_Face f; B.MakeFace(f, surf(r), 1e-7); s = f; break; }
          case 5: {
            occ::handle<Geom2d_Curve> c = curve2d(r);
            std::vector<TopoDS_Shape> v{carrier(c)};
            double f = c->FirstParameter(), l = c->LastParameter();
            if (Precision::IsInfinite(f)) f = -r.uniform(1, 10);
            if (Precision::IsInfinite(l)) l = r.uniform(1, 10);
            double u1 = r.uniform(f, l), u2 = r.uniform(f, l);
            if (r.next() % 4 == 0) { u1 = f; u2 = l; }
            BRep_Builder B;
            for (double u : {u1, u2}) {
              gp_Pnt2d p = c2val(c, u);
              TopoDS_Vertex vx; B.MakeVertex(vx, gp_Pnt(p.X(), p.Y(), r.next() % 3 == 0 ? r.uniform(-1, 1) : 0.0), vtol(r));
              v.push_back(vx);
            }
            if (r.next() % 6 == 0) v[2] = v[1];
            s = compound(v);
            break;
          }
          default: s = looseEdges(r); break;
        }
        if (!s.IsNull()) break;
      } catch (const Standard_Failure &) {}
    }
    std::string text0;
    TopoDS_Shape s0 = roundTrip(s, text0);
    Ops ops;
    auto fresh = [&] { return readText(text0); };
    if (kind <= 3) {
      for (int k = 0; k < 3; ++k) {
        double t = tols[r.next() % 6];
        int op = (int)(r.next() % 2), oc = (int)(r.next() % 2);
        if (kind == 3) oc = 0;
        ops.op("fs", {t, (double)op, (double)oc}, [&] { return fsResult(BRepLib_FindSurface(fresh(), t, op, oc)); });
      }
      if (s0.ShapeType() == TopAbs_WIRE)
        for (int op = 0; op <= 1; ++op)
          ops.op("mfw", {(double)op}, [&] {
            BRepLib_MakeFace mf(TopoDS::Wire(fresh()), op);
            return std::make_pair((int)mf.Error(), mf.IsDone() ? mf.Shape() : TopoDS_Shape());
          });
      double t = tols[2 + r.next() % 4];
      ops.op("fp", {t}, [&] {
        BRepBuilderAPI_FindPlane fp(fresh(), t);
        TopoDS_Shape f;
        if (fp.Found()) { BRep_Builder B; TopoDS_Face ff; B.MakeFace(ff, fp.Plane(), 1e-7); f = ff; }
        return std::make_pair((int)fp.Found(), f);
      });
    } else if (kind == 4) {
      occ::handle<Geom_Surface> S = BRep_Tool::Surface(TopoDS::Face(s0));
      bool bounded = !S->IsKind(STANDARD_TYPE(Geom_Plane)) && !S->IsKind(STANDARD_TYPE(Geom_CylindricalSurface)) && !S->IsKind(STANDARD_TYPE(Geom_ConicalSurface));
      for (int seg = 0; seg <= 1; ++seg) {
        if (bounded)
          ops.op("msh", {(double)seg}, [&] {
            BRepLib_MakeShell ms(BRep_Tool::Surface(TopoDS::Face(fresh())), seg);
            return std::make_pair((int)ms.Error(), ms.IsDone() ? ms.Shape() : TopoDS_Shape());
          });
        double u0, u1, v0, v1;
        S->Bounds(u0, u1, v0, v1);
        if (Precision::IsInfinite(u0)) u0 = -20; if (Precision::IsInfinite(u1)) u1 = 20;
        if (Precision::IsInfinite(v0)) v0 = -20; if (Precision::IsInfinite(v1)) v1 = 20;
        double a = r.uniform(u0, u1), b = r.uniform(u0, u1), c = r.uniform(v0, v1), d = r.uniform(v0, v1);
        if (r.next() % 3 == 0) { a = u0; b = u1; }
        if (a > b) std::swap(a, b);
        if (c > d) std::swap(c, d);
        if (b - a < 1e-3 || d - c < 1e-3) continue;
        ops.op("mshb", {a, b, c, d, (double)seg}, [&] {
          BRepLib_MakeShell ms(BRep_Tool::Surface(TopoDS::Face(fresh())), a, b, c, d, seg);
          return std::make_pair((int)ms.Error(), ms.IsDone() ? ms.Shape() : TopoDS_Shape());
        });
      }
    } else if (kind == 5) {
      auto C = [&] {
        TopoDS_Shape x = fresh(); double f, l; occ::handle<Geom2d_Curve> pc; occ::handle<Geom_Surface> S; TopLoc_Location L;
        BRep_Tool::CurveOnSurface(TopoDS::Edge(nth(x, 0)), pc, S, L, f, l, 1);
        return pc;
      };
      // myError is never set on success (uninitialised): read it only when not done.
      auto res = [](BRepLib_MakeEdge2d &&m) { return m.IsDone() ? std::make_pair(0, m.Shape()) : std::make_pair((int)m.Error(), TopoDS_Shape()); };
      occ::handle<Geom2d_Curve> c0 = C();
      double f = c0->FirstParameter(), l = c0->LastParameter();
      double lo = Precision::IsInfinite(f) ? -10 : f, hi = Precision::IsInfinite(l) ? 10 : l;
      double p1 = r.uniform(lo, hi), p2 = r.uniform(lo, hi);
      if (r.next() % 5 == 0) p2 = hi + r.uniform(0.1, 1);
      gp_Pnt2d q1(r.uniform(-10, 10), r.uniform(-10, 10)), q2(r.uniform(-10, 10), r.uniform(-10, 10));
      if (r.next() % 6 == 0) q2 = q1;
      gp_Pnt2d c1 = c0->Value(p1), c2 = c0->Value(p2);
      if (!Precision::IsInfinite(f) && !Precision::IsInfinite(l)) ops.op("e2c", {}, [&] { return res(BRepLib_MakeEdge2d(C())); });
      ops.op("e2p", {p1, p2}, [&] { return res(BRepLib_MakeEdge2d(C(), p1, p2)); });
      ops.op("e2pp", {c1.X(), c1.Y(), c2.X(), c2.Y()}, [&] { return res(BRepLib_MakeEdge2d(C(), c1, c2)); });
      ops.op("e2v", {}, [&] { TopoDS_Shape x = fresh(); return res(BRepLib_MakeEdge2d(C(), TopoDS::Vertex(nth(x, 1)), TopoDS::Vertex(nth(x, 2)))); });
      ops.op("e2vp", {p1, p2}, [&] { TopoDS_Shape x = fresh(); return res(BRepLib_MakeEdge2d(C(), TopoDS::Vertex(nth(x, 1)), TopoDS::Vertex(nth(x, 2)), p1, p2)); });
      ops.op("e2pt", {c1.X(), c1.Y(), c2.X(), c2.Y(), p1, p2}, [&] { return res(BRepLib_MakeEdge2d(C(), c1, c2, p1, p2)); });
      ops.op("e2ll", {q1.X(), q1.Y(), q2.X(), q2.Y()}, [&] { return res(BRepLib_MakeEdge2d(q1, q2)); });
      ops.op("e2vv", {}, [&] { TopoDS_Shape x = fresh(); return res(BRepLib_MakeEdge2d(TopoDS::Vertex(nth(x, 1)), TopoDS::Vertex(nth(x, 2)))); });
    } else {
      int ne = s0.NbChildren();
      for (int k : {0, 1, 2}) {
        if (k > 0 && k >= ne) break;
        ops.op("mwl", {(double)k}, [&] {
          TopoDS_Shape x = fresh();
          BRepLib_MakeWire mw;
          NCollection_List<TopoDS_Shape> L;
          int i = 0;
          for (TopoDS_Iterator it(x); it.More(); it.Next(), ++i) {
            if (i < k) mw.Add(TopoDS::Edge(it.Value()));
            else L.Append(it.Value());
          }
          mw.Add(L);
          return std::make_pair((int)mw.Error() + 100 * (int)mw.IsDone(), mw.IsDone() ? mw.Shape() : TopoDS_Shape());
        });
      }
    }
    nops += ops.n; ndone += ops.done; nthrow += ops.thrown;
    out.case_("{\"k\":" + std::to_string(kind) + ",\"in\":" + jstr(text0) + ",\"ops\":[\n" + ops.s + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_fs: %ld ops, %ld results, %ld thrown\n", nops, ndone, nthrow);
}
