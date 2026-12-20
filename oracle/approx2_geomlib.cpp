// GeomLib oracle: BuildCurve3d (planes take To3d, axis-parallel pcurves the isoline path, the rest AdvApprox
// with the C2/C3 preferred cuts), To3d and SameRange on 2D curves of every kind (translated/rotated copies, trimmed
// bases, B-spline reparametrisation, segments of periodic and bounded curves), RemovePointsFromArray,
// DensifyArray1OfReal, FuseIntervals, EvalMaxParametricDistance and EvalMaxDistanceAlongParameter (3D curve
// against its curve on surface). 2D inputs travel as pcurves of an edge on a plane ("in").
// Records: {"q": op, ...inputs, ...outputs} or "x":1 when OCCT threw.
#include "approx2_common.hxx"
#include <GeomLib.hxx>
#include <Adaptor3d_CurveOnSurface.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <NCollection_Sequence.hxx>

static int nrec = 0;

// GeomLib::DensifyArray1OfReal leaves entries of its new array unset when the walk over the input ends before
// the requested count is reached (uneven input): reading them is undefined. This replays the walk and says so.
static bool densifyLeavesHoles(int MinNumPoints, const NCollection_Array1<double> &In) {
  if (MinNumPoints <= In.Length()) return false;
  for (int ii = In.Lower(); ii < In.Upper(); ii++) if (In(ii) > In(ii + 1)) return false;
  int num_points = MinNumPoints, add = MinNumPoints - In.Length();
  double delta = (In(In.Upper()) - In(In.Lower())) / (double)(add + 1);
  std::vector<int> set(num_points + 1, 0);
  int index = 1;
  double cur = In(In.Lower());
  set[index] = 1; index++; cur += delta;
  for (int ii = In.Lower() + 1; index <= num_points && ii <= In.Upper(); ii++) {
    while (cur < In(ii) && index <= num_points) { set[index] = 1; index++; cur += delta; }
    if (index <= num_points) set[index] = 1;
    index++;
  }
  set[num_points] = 1;
  for (int i = 1; i <= num_points; ++i) if (!set[i]) return true;
  return false;
}
static void emit(const ax2::Obj &o) { std::printf("%s%s", nrec++ ? ",\n" : "", o.done().c_str()); }

/// A 2D curve as the pcurve of an edge on a plane face, read back.
static occ::handle<Geom2d_Curve> pc2(const occ::handle<Geom2d_Curve> &c, double f, double l, std::string &text) {
  BRep_Builder B;
  TopoDS_Face F; B.MakeFace(F, new Geom_Plane(gp::XOY()), 1e-7);
  TopoDS_Edge E; B.MakeEdge(E);
  B.UpdateEdge(E, c, F, 1e-7);
  B.Range(E, F, f, l);
  TopoDS_Compound cc; B.MakeCompound(cc); B.Add(cc, E); B.Add(cc, F);
  TopoDS_Shape rb = ba::roundTrip(cc, text);
  TopoDS_Iterator it(rb);
  TopoDS_Edge E2 = TopoDS::Edge(it.Value()); it.Next();
  TopoDS_Face F2 = TopoDS::Face(it.Value());
  double a, b;
  return BRep_Tool::CurveOnSurface(E2, F2, a, b);
}

int main() {
  oracle::Rng r(0x9e0u);
  std::printf("{\"cases\":[\n");
  static const GeomAbs_Shape conts[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2};
  // BuildCurve3d
  for (int c = 0; c < 700; ++c) {
    int sk = (int)(r.next() % 8);
    int pk = r.next() % 3 == 0 ? (r.next() % 2 ? 0 : 3) : (int)(r.next() % 5);
    ax2::EdgeCase ec = ax2::edgeCase(r, sk, pk, false);
    if (!ec.ok) continue;
    double tol = std::pow(10.0, r.uniform(-8, -1));
    int ci = (int)(r.next() % 3), maxdeg = r.next() % 3 == 0 ? 14 : 3 + (int)(r.next() % 12), maxseg = r.next() % 3 == 0 ? 30 : 1 + (int)(r.next() % 60);
    double first = ec.f, last = ec.l;
    if (r.next() % 4 == 0) { double d = last - first; first += r.uniform(0, 0.3) * d; last -= r.uniform(0, 0.3) * d; }
    ax2::Obj o;
    o.str("q", "bc3").raw("in", ba::jstr(ec.brep)).ia("prm", {ci, maxdeg, maxseg}).a("a", {tol, first, last});
    try {
      Adaptor3d_CurveOnSurface cos(new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l), new GeomAdaptor_Surface(ec.S));
      occ::handle<Geom_Curve> nc;
      double md = -1, ad = -1;
      GeomLib::BuildCurve3d(tol, cos, first, last, nc, md, ad, conts[ci], maxdeg, maxseg);
      o.a("dev", {md, ad});
      ax2::putCurve3(o, "c", nc);
    } catch (const Standard_Failure &) { o.i("x", 1); }
    emit(o);
  }
  // To3d / SameRange on 2D curves
  for (int c = 0; c < 900; ++c) {
    int kind = (int)(r.next() % 9);
    occ::handle<Geom2d_Curve> c0 = ax2::anyCurve2d(r, kind);
    double f = c0->FirstParameter(), l = c0->LastParameter();
    if (Precision::IsInfinite(f) || Precision::IsInfinite(l) || c0->IsPeriodic()) { f = r.uniform(-3, 1); l = f + r.uniform(0.5, 5); }
    std::string text;
    occ::handle<Geom2d_Curve> cv = pc2(c0, f, l, text);
    {
      ax2::Obj o;
      o.str("q", "to3d").raw("in", ba::jstr(text));
      // the axes from raw inputs, so both sides build them the same way
      double px = r.uniform(-10, 10), py = r.uniform(-10, 10), pz = r.uniform(-10, 10);
      double nx = r.uniform(-1, 1), ny = r.uniform(-1, 1), nz = r.uniform(-1, 1) + 1.5;
      double xx = r.uniform(-1, 1) + 1.5, xy = r.uniform(-1, 1), xz = r.uniform(-1, 1);
      gp_Ax2 ax(gp_Pnt(px, py, pz), gp_Dir(nx, ny, nz), gp_Dir(xx, xy, xz));
      o.a("ax", {px, py, pz, nx, ny, nz, xx, xy, xz});
      try { ax2::putCurve3(o, "c", GeomLib::To3d(ax, cv)); } catch (const Standard_Failure &) { o.i("x", 1); }
      emit(o);
    }
    for (int t = 0; t < 2; ++t) {
      ax2::Obj o;
      double tol = r.next() % 2 ? 1e-9 : std::pow(10.0, r.uniform(-7, -2));
      double fo = f + (l - f) * (r.next() % 2 ? 0.0 : r.uniform(0, 0.3)), lo = l - (l - f) * (r.next() % 2 ? 0.0 : r.uniform(0, 0.3));
      double rf, rl;
      switch (r.next() % 4) {
        case 0: rf = fo + r.uniform(-5, 5); rl = rf + (lo - fo); break;         // same length: shift
        case 1: rf = fo; rl = lo; if (r.next() % 2) rl += tol * 0.5; break;     // already in range
        case 2: rf = r.uniform(-5, 5); rl = rf + (lo - fo) * r.uniform(0.2, 5); break;  // segment + reparam
        default: rf = -fo; rl = -fo + (lo - fo); break;
      }
      o.str("q", "srange").raw("in", ba::jstr(text)).a("a", {tol, fo, lo, rf, rl});
      try {
        occ::handle<Geom2d_Curve> nc;
        GeomLib::SameRange(tol, cv, fo, lo, rf, rl, nc);
        ax2::putC2d(o, "c", nc);
      } catch (const Standard_Failure &) { o.i("x", 1); }
      emit(o);
    }
  }
  // parameter arrays
  for (int c = 0; c < 400; ++c) {
    int n = 1 + (int)(r.next() % 40);
    apx::V in;
    double t = r.uniform(-5, 5);
    for (int i = 0; i < n; ++i) { in.push_back(t); t += r.next() % 5 == 0 ? r.uniform(0, 1e-3) : r.uniform(0.01, 2); }
    if (r.next() % 10 == 0 && n > 2) std::swap(in[1], in[2]);
    NCollection_Array1<double> a(1, n);
    for (int i = 0; i < n; ++i) a(i + 1) = in[i];
    int np = (int)(r.next() % 60);
    {
      ax2::Obj o;
      o.str("q", "rem").a("a", in).i("n", np);
      if (n >= 2) {
        occ::handle<NCollection_HArray1<double>> out;
        GeomLib::RemovePointsFromArray(np, a, out);
        o.a("v", apx::V(out->Array1().begin(), out->Array1().end()));
        emit(o);
      }
    }
    {
      ax2::Obj o;
      o.str("q", "dens").a("a", in).i("n", np);
      if (densifyLeavesHoles(np, a)) o.i("ub", 1);
      else {
        occ::handle<NCollection_HArray1<double>> out;
        GeomLib::DensifyArray1OfReal(np, a, out);
        o.a("v", apx::V(out->Array1().begin(), out->Array1().end()));
      }
      emit(o);
    }
    {
      int m = 1 + (int)(r.next() % 20);
      apx::V in2;
      double s = in[0] + r.uniform(-1, 1);
      for (int i = 0; i < m; ++i) { in2.push_back(r.next() % 3 == 0 && i < n ? in[i] + r.uniform(-1e-9, 1e-9) : s); s += r.uniform(0.01, 2); }
      std::sort(in2.begin(), in2.end());
      NCollection_Array1<double> b(1, m);
      for (int i = 0; i < m; ++i) b(i + 1) = in2[i];
      double eps = r.next() % 2 ? Precision::PConfusion() : r.uniform(0, 0.1);
      bool adj = r.next() % 2;
      NCollection_Sequence<double> seq;
      GeomLib::FuseIntervals(a, b, seq, eps, adj);
      ax2::Obj o;
      o.str("q", "fuse").a("a", in).a("b", in2).f("eps", eps).i("adj", adj).a("v", apx::V(seq.begin(), seq.end()));
      emit(o);
    }
  }
  // EvalMax*Distance*: the 3D curve against its curve on surface
  for (int c = 0; c < 400; ++c) {
    int sk = (int)(r.next() % 8), pk = (int)(r.next() % 5);
    ax2::EdgeCase ec = ax2::edgeCase(r, sk, pk, true);
    if (!ec.ok) continue;
    double tol = std::pow(10.0, r.uniform(-7, -1));
    int np = 2 + (int)(r.next() % 40);
    apx::V prm;
    for (int i = 0; i < np; ++i) prm.push_back(ec.a + (ec.b - ec.a) * i / (np - 1));
    NCollection_Array1<double> pa(1, np);
    for (int i = 0; i < np; ++i) pa(i + 1) = prm[i];
    ax2::Obj o;
    o.str("q", "dist").raw("in", ba::jstr(ec.brep)).f("tol", tol).a("a", prm);
    try {
      GeomAdaptor_Curve c3(ec.c3d, ec.a, ec.b);
      Adaptor3d_CurveOnSurface cos(new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l), new GeomAdaptor_Surface(ec.S));
      double d1 = -1, d2 = -1;
      GeomLib::EvalMaxParametricDistance(c3, cos, tol, pa, d1);
      GeomLib::EvalMaxDistanceAlongParameter(c3, cos, tol, pa, d2);
      o.a("v", {d1, d2});
    } catch (const Standard_Failure &) { o.i("x", 1); }
    emit(o);
  }
  std::printf("\n]}\n");
  return 0;
}
