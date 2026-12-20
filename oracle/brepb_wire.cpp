// BRepLib_MakePolygon and BRepLib_MakeWire (BRepBuilderAPI_MakePolygon / _MakeWire forward to them).
// Polygons: points (Add(gp_Pnt), vertices at Precision::Confusion) and vertices with tolerances 1e-7..1e-1,
// repeated points (the segment is skipped), a point back on the first vertex (closes), Close(); "e" packs the
// Added() flags (bit k = the k-th Add made an edge, bit 15 = Close() made one).
// Wires: chains of line and arc edges in any order and orientation, sharing vertices or with gaps under and over
// the vertex tolerances (the copy-edge path that merges vertices), closed chains, closed single edges, branches
// (non-manifold), disconnected edges, Add(wire) then edges; "e" packs the
// Error() after each Add in base 4 (first Add = lowest digit).
// Case: {"in": compound [vertices or edges and a wire...], "ops": [...]} (brepb_common.hxx).
#include "brepb_common.hxx"
#include <GC_MakeArcOfCircle.hxx>

using namespace bb;

static gp_Pnt rpt(Rng &r) { return gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10)); }

static void polygonCase(Rng &r, oracle::Out &out, long &nops, long &ndone) {
  BRep_Builder B;
  std::vector<TopoDS_Shape> in;
  std::vector<gp_Pnt> pos;
  const int nv = 8;
  for (int k = 0; k < nv; ++k) {
    gp_Pnt p = k >= 5 && r.next() % 2 ? noisy(r, pos[r.next() % pos.size()]) : rpt(r);
    TopoDS_Vertex v;
    B.MakeVertex(v, p, vtol(r));
    in.push_back(v);
    pos.push_back(p);
  }
  Inputs I(in);
  Ops ops;
  for (int k = 0; k < 6; ++k) {
    bool pts = k % 2 == 0;
    int n = (int)(r.next() % 7);
    bool close = r.next() % 2;
    V a{(double)close, (double)n};
    std::vector<int> idx;
    std::vector<gp_Pnt> P;
    for (int j = 0; j < n; ++j) {
      int i = (int)(r.next() % nv);
      if (j > 0 && r.next() % 6 == 0) i = idx[j - 1];        // repeated
      if (j > 1 && r.next() % 5 == 0) i = idx[0];            // back to the first
      idx.push_back(i);
      if (pts) {
        gp_Pnt p = BRep_Tool::Pnt(I.v(i));
        if (r.next() % 4 == 0) p = noisy(r, p);
        P.push_back(p);
        put(a, p);
      } else {
        a.push_back((double)i);
      }
    }
    ops.op(pts ? "polyP" : "polyV", a, [&] {
      BRepLib_MakePolygon mp;
      int bits = 0;
      for (int j = 0; j < n; ++j) {
        if (pts) mp.Add(P[j]); else mp.Add(I.v(idx[j]));
        if (mp.Added()) bits |= 1 << j;
      }
      if (close) { mp.Close(); if (mp.Added()) bits |= 1 << 15; }
      return std::make_pair(bits, mp.IsDone() ? mp.Shape() : TopoDS_Shape());
    });
  }
  out.case_("{\"in\":" + jstr(I.brep) + ",\"ops\":[\n" + ops.s + "]}");
  nops += ops.n; ndone += ops.done;
}

static TopoDS_Edge edgeBetween(Rng &r, const TopoDS_Vertex &a, const TopoDS_Vertex &b) {
  gp_Pnt pa = BRep_Tool::Pnt(a), pb = BRep_Tool::Pnt(b);
  if (r.next() % 3 == 0 && pa.Distance(pb) > 1e-3) {
    gp_Pnt m((pa.XYZ() + pb.XYZ()) / 2);
    m.Translate(gp_Vec(bdir(r)) * pa.Distance(pb) * r.uniform(0.1, 0.5));
    try {
      GC_MakeArcOfCircle arc(pa, m, pb);
      if (arc.IsDone()) {
        BRepLib_MakeEdge me(arc.Value(), a, b);
        if (me.IsDone()) return me.Edge();
      }
    } catch (const Standard_Failure &) {}
  }
  BRepLib_MakeEdge me(a, b);
  return me.IsDone() ? me.Edge() : TopoDS_Edge();
}

static void wireCase(Rng &r, oracle::Out &out, long &nops, long &ndone) {
  BRep_Builder B;
  std::vector<TopoDS_Shape> in;
  int n = 2 + (int)(r.next() % 5);
  bool closed = r.next() % 2;
  std::vector<TopoDS_Vertex> vs;
  for (int k = 0; k < n; ++k) {
    TopoDS_Vertex v;
    B.MakeVertex(v, rpt(r), vtol(r));
    vs.push_back(v);
  }
  if (closed) vs.push_back(vs[0]);
  for (size_t k = 0; k + 1 < vs.size(); ++k) {
    TopoDS_Vertex a = vs[k];
    if (r.next() % 4 == 0) { // a gap: a new vertex near the chain's one
      static const double f[] = {0.3, 0.9, 1.5, 10};
      double tol = BRep_Tool::Tolerance(a);
      TopoDS_Vertex w;
      B.MakeVertex(w, BRep_Tool::Pnt(a).Translated(gp_Vec(bdir(r)) * tol * f[r.next() % 4]), vtol(r));
      a = w;
    }
    TopoDS_Edge e = edgeBetween(r, a, vs[k + 1]);
    if (!e.IsNull()) in.push_back(e);
  }
  if (r.next() % 3 == 0) { // branch from an inner vertex
    TopoDS_Vertex w;
    B.MakeVertex(w, rpt(r), vtol(r));
    TopoDS_Edge e = edgeBetween(r, vs[1], w);
    if (!e.IsNull()) in.push_back(e);
  }
  if (r.next() % 4 == 0) { // disconnected
    TopoDS_Vertex w1, w2;
    B.MakeVertex(w1, rpt(r), 1e-7);
    B.MakeVertex(w2, rpt(r), 1e-7);
    TopoDS_Edge e = edgeBetween(r, w1, w2);
    if (!e.IsNull()) in.push_back(e);
  }
  if (r.next() % 5 == 0) { // a closed single edge (a circle) through the first vertex
    gp_Pnt p = BRep_Tool::Pnt(vs[0]);
    gp_Dir d = bdir(r);
    gp_Dir d2 = bdir(r);
    if (!d.IsParallel(d2, 1e-3)) {
      gp_Ax2 ax(p.Translated(gp_Vec(d) * 2), d.Crossed(d2), d.Reversed());
      occ::handle<Geom_Circle> c = new Geom_Circle(ax, 2);
      BRepLib_MakeEdge me(c, vs[0], vs[0]);
      if (me.IsDone()) in.push_back(me.Edge());
    }
  }
  int ne = (int)in.size();
  if (ne == 0) return;
  { // a wire of the first edges, made by OCCT
    BRepLib_MakeWire mw;
    for (int k = 0; k < std::min(ne, 2); ++k) mw.Add(TopoDS::Edge(in[k]));
    if (mw.IsDone()) in.push_back(mw.Wire());
  }
  Inputs I(in);
  bool haveWire = (int)I.items.size() > ne;
  Ops ops;
  for (int k = 0; k < 6; ++k) {
    std::vector<int> order(ne);
    for (int j = 0; j < ne; ++j) order[j] = j;
    if (k == 1) std::reverse(order.begin(), order.end());
    if (k >= 2) for (int j = ne - 1; j > 0; --j) std::swap(order[j], order[r.next() % (j + 1)]);
    bool useWire = haveWire && k == 4;
    V a{0.0, useWire ? (double)ne : -1.0};
    for (int j : order) a.push_back((r.next() % 4 == 0 ? -1.0 : 1.0) * (j + 1));
    ops.op("wire", a, [&] {
      BRepLib_MakeWire mw;
      int code = 0, mul = 1;
      if (useWire) { mw.Add(TopoDS::Wire(I.items[ne])); code += mul * (int)mw.Error(); mul *= 4; }
      for (size_t j = 2; j < a.size(); ++j) {
        int i = (int)std::abs(a[j]) - 1;
        TopoDS_Edge e = I.e(i);
        if (a[j] < 0) e.Reverse();
        mw.Add(e);
        code += mul * (int)mw.Error();
        mul *= 4;
      }
      return std::make_pair(code, mw.IsDone() ? mw.Shape() : TopoDS_Shape());
    });
  }
  out.case_("{\"in\":" + jstr(I.brep) + ",\"ops\":[\n" + ops.s + "]}");
  nops += ops.n; ndone += ops.done;
}

int main() {
  oracle::Out out;
  out.begin("brepb_wire");
  Rng r(0xb5eb3e);
  long nops = 0, ndone = 0;
  for (int ci = 0; ci < 600; ++ci) {
    if (ci % 3 == 0) polygonCase(r, out, nops, ndone);
    else wireCase(r, out, nops, ndone);
  }
  out.end();
  std::fprintf(stderr, "brepb_wire: %ld ops, %ld done\n", nops, ndone);
}
