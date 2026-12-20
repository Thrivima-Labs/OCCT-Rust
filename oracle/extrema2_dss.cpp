// Oracle for occt-extrema2 BRepExtrema: BRepExtrema_DistShapeShape (single-threaded, as OCCT runs it by default,
// over the task split of 1, 3 and 16 pool threads: OSD_ThreadPool::DefaultPool()->Init(n)), and on sub-shape pairs
// BRepExtrema_ExtPC / ExtPF (every Extrema_ExtFlag and both algorithms) / ExtCC / ExtCF / ExtFF,
// BRepExtrema_DistanceSS and BRepBndLib::Add (the boxes DistShapeShape prunes with).
//
// Shapes are read back from their .brep text (ba::roundTrip), as the Rust test does. Pairs are weighted to the hard
// cases: overlapping and touching solids (coincident faces, infinitely many solutions), a vertex or an edge inside a
// solid (the inner-solid check), faces on every surface kind against points, edges and faces (lines through the
// vertices and along the edges of B-spline faces, lines tangent to a face, moved copies: parallel planes, coaxial
// cylinders, offset free-form patches), parallel / crossing / coaxial edges, C0 B-spline edges (PERFORM_C0),
// infinite and semi-infinite lines and planes (TRIM_INFINIT_EDGE / FACE), compounds.
//
// A case is {"name","brep1","brep2","recs"}; records (ba::Rec):
//   "dss" i = [nt, flag, algo, deflected]: done, inner, n, value, then per solution and side: kind, the support's
//         index in that side's map of its kind (negative: index in the other shape's map; 0: a trimmed copy),
//         point, edge parameter or face parameters. Then queries that throw when OCCT says so: Value,
//         SupportOnShape1(1), ParOnEdgeS1(1), ParOnFaceS2(1).
//   "box" i = [side, type, index]: void, xmin, ymin, zmin, xmax, ymax, zmax, gap
//   "pc" / "pf" / "cc" / "cf" / "ff" i = [type1, index1, type2, index2, flag, algo]: the BRepExtrema_Ext* results
//   "ss" i = [type1, index1, type2, index2, flag, algo, dstref class]: BRepExtrema_DistanceSS
#include "extrema2_common.hxx"
#include "classify_common.hxx"
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepExtrema_DistanceSS.hxx>
#include <BRepExtrema_ExtCC.hxx>
#include <BRepExtrema_ExtCF.hxx>
#include <BRepExtrema_ExtFF.hxx>
#include <BRepExtrema_ExtPC.hxx>
#include <BRepExtrema_ExtPF.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <Bnd_Box.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Line.hxx>
#include <OSD_ThreadPool.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <chrono>
#include <cstdlib>

using namespace e2;

static const TopAbs_ShapeEnum kTypes[3] = {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_FACE};

struct Maps {
  TopTools_IndexedMapOfShape m[3];
  void load(const TopoDS_Shape &s) {
    for (int t = 0; t < 3; ++t) TopExp::MapShapes(s, kTypes[t], m[t]);
  }
};

static int tcode(TopAbs_ShapeEnum t) { return t == TopAbs_VERTEX ? 0 : t == TopAbs_EDGE ? 1 : 2; }

static bool firstVertex(const TopoDS_Shape &s, gp_Pnt &p) {
  TopExp_Explorer ex(s, TopAbs_VERTEX);
  if (!ex.More()) return false;
  p = BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()));
  return true;
}


static TopoDS_Shape vertex(const gp_Pnt &p) { return BRepBuilderAPI_MakeVertex(p).Shape(); }
static TopoDS_Shape segment(const gp_Pnt &a, const gp_Pnt &b) { return BRepBuilderAPI_MakeEdge(a, b).Shape(); }

/// A C0 B-spline curve edge: an interior knot of multiplicity = degree (a kink), sometimes two.
static TopoDS_Shape c0Edge(Rng &r, const gp_Pnt &near) {
  int deg = 1 + (int)(r.next() % 3);
  int nk = 3 + (int)(r.next() % 2);
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  int np = 0;
  for (int i = 1; i <= nk; ++i) {
    k(i) = i - 1;
    m(i) = (i == 1 || i == nk) ? deg + 1 : deg;
    np += m(i);
  }
  np -= deg + 1;
  NCollection_Array1<gp_Pnt> p(1, np);
  for (int i = 1; i <= np; ++i)
    p(i) = gp_Pnt(near.X() + r.uniform(-4, 4), near.Y() + r.uniform(-4, 4), near.Z() + r.uniform(-4, 4));
  occ::handle<Geom_BSplineCurve> c = new Geom_BSplineCurve(p, k, m, deg);
  return BRepBuilderAPI_MakeEdge(c).Shape();
}

static TopoDS_Compound compound(std::initializer_list<TopoDS_Shape> l) {
  BRep_Builder B;
  TopoDS_Compound C;
  B.MakeCompound(C);
  for (const TopoDS_Shape &s : l) B.Add(C, s);
  return C;
}

/// A point of the shape: a vertex, a point on an edge, or a point on a face.
static gp_Pnt pointOn(Rng &r, const TopoDS_Shape &s, gp_Vec *normal = nullptr) {
  Maps M;
  M.load(s);
  int t = (int)(r.next() % 3);
  if (normal) *normal = gp_Vec(gpo::dir(r));
  if (t == 2 && M.m[2].Extent()) {
    const TopoDS_Face &f = TopoDS::Face(M.m[2](1 + (int)(r.next() % M.m[2].Extent())));
    double u1, u2, v1, v2;
    BRepTools::UVBounds(f, u1, u2, v1, v2);
    BRepAdaptor_Surface a(f, false);
    double u = r.uniform(clampLo(u1), clampHi(u2)), v = r.uniform(clampLo(v1), clampHi(v2));
    gp_Pnt p;
    gp_Vec du, dv;
    a.D1(u, v, p, du, dv);
    if (normal && du.Crossed(dv).Magnitude() > 1e-9) *normal = du.Crossed(dv).Normalized();
    return p;
  }
  if (t >= 1 && M.m[1].Extent()) {
    const TopoDS_Edge &e = TopoDS::Edge(M.m[1](1 + (int)(r.next() % M.m[1].Extent())));
    if (!BRep_Tool::Degenerated(e)) {
      BRepAdaptor_Curve c(e);
      double f = clampLo(c.FirstParameter()), l = clampHi(c.LastParameter());
      gp_Pnt p;
      gp_Vec d;
      c.D1(r.next() % 2 ? 0.5 * (f + l) : r.uniform(f, l), p, d);
      if (normal && d.Magnitude() > 1e-9) *normal = d.Normalized();
      return p;
    }
  }
  if (M.m[0].Extent()) return BRep_Tool::Pnt(TopoDS::Vertex(M.m[0](1 + (int)(r.next() % M.m[0].Extent()))));
  return gp_Pnt(0, 0, 0);
}

/// B moved so that its box centre is near A's (most random pairs would otherwise be far apart).
static TopoDS_Shape near(Rng &r, const TopoDS_Shape &A, const TopoDS_Shape &B) {
  Bnd_Box a, b;
  BRepBndLib::Add(A, a);
  BRepBndLib::Add(B, b);
  if (a.IsVoid() || b.IsVoid() || a.IsOpen() || b.IsOpen()) return B;
  double x0, y0, z0, x1, y1, z1, X0, Y0, Z0, X1, Y1, Z1;
  a.Get(x0, y0, z0, x1, y1, z1);
  b.Get(X0, Y0, Z0, X1, Y1, Z1);
  double s = 0.5 * std::max(x1 - x0, std::max(y1 - y0, z1 - z0));
  gp_Vec v(0.5 * (x0 + x1 - X0 - X1), 0.5 * (y0 + y1 - Y0 - Y1), 0.5 * (z0 + z1 - Z0 - Z1));
  v += gp_Vec(gpo::dir(r)) * (s * r.uniform(0, 1.5));
  gp_Trsf t;
  t.SetTranslation(v);
  return B.Moved(TopLoc_Location(t));
}

static TopoDS_Shape anySolid(Rng &r) {
  if (r.next() % 3 == 0) {
    std::vector<cls::Named> v = cls::solids(r, 1);
    if (!v.empty()) return v[r.next() % v.size()].shape;
  }
  return ba::solid(r);
}

static TopoDS_Shape anyFace(Rng &r) {
  static const int fams[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16};
  FaceInfo info;
  return face(r, fams[r.next() % 17], info);
}

/// The two shapes of case `k`.
static bool makePair(Rng &r, int k, std::string &name, TopoDS_Shape &A, TopoDS_Shape &B) {
  switch (k % 14) {
    case 0: {  // overlapping solids: a solid and a slightly moved copy
      name = "solid_overlap";
      A = anySolid(r);
      gp_Trsf t;
      t.SetTranslation(gp_Vec(gpo::dir(r)) * r.uniform(0, 0.3));
      B = A.Moved(TopLoc_Location(t));
      return true;
    }
    case 1: {  // touching boxes: coincident faces, a shared edge or a shared vertex
      name = "boxes_touching";
      gp_Ax2 a = ba::axes(r);
      double dx = 1 + (int)r.uniform(0, 4), dy = 1 + (int)r.uniform(0, 4), dz = 1 + (int)r.uniform(0, 4);
      A = BRepPrimAPI_MakeBox(a, dx, dy, dz).Shape();
      gp_Vec off = gp_Vec(a.XDirection()) * dx;
      if (r.next() % 2) off += gp_Vec(a.YDirection()) * (r.next() % 2 ? dy : 0.5 * dy);
      if (r.next() % 3 == 0) off += gp_Vec(a.Direction()) * dz;
      if (r.next() % 4 == 0) off += gp_Vec(a.XDirection()) * r.uniform(1e-9, 1e-3);
      gp_Ax2 b(a.Location().Translated(off), a.Direction(), a.XDirection());
      B = BRepPrimAPI_MakeBox(b, 1 + (int)r.uniform(0, 4), 1 + (int)r.uniform(0, 4), 1 + (int)r.uniform(0, 4)).Shape();
      return true;
    }
    case 2: {  // a solid and a vertex inside, on or near it
      name = "solid_vertex";
      A = anySolid(r);
      gp_Vec n;
      gp_Pnt p = pointOn(r, A, &n);
      static const double offs[] = {0, 1e-9, 1e-7, 1e-4, 1e-3, 2e-3, 0.1, 1, -1e-7, -1e-3, -0.1, -1};
      p.Translate(n * offs[r.next() % 12]);
      B = vertex(p);
      if (r.next() % 2) std::swap(A, B);
      return true;
    }
    case 3: {  // a solid and an edge through or near it
      name = "solid_edge";
      A = anySolid(r);
      gp_Vec n;
      gp_Pnt p = pointOn(r, A, &n), q = pointOn(r, A);
      if (p.Distance(q) < 1e-3) q = p.Translated(gp_Vec(gpo::dir(r)));
      if (r.next() % 2) {  // a line along the normal / tangent at p
        q = p.Translated(n * r.uniform(0.5, 5));
        p.Translate(-n * r.uniform(0, 2));
      }
      B = r.next() % 4 == 0 ? c0Edge(r, p) : segment(p, q);
      return true;
    }
    case 4: {  // a face and a vertex
      name = "face_vertex";
      A = anyFace(r);
      gp_Vec n;
      gp_Pnt p = pointOn(r, A, &n);
      static const double offs[] = {0, 1e-9, 1e-6, 0.01, 0.5, 3, -0.5, -3};
      p.Translate(n * offs[r.next() % 8]);
      B = vertex(p);
      return true;
    }
    case 5: {  // a face and an edge through its vertices / along its edges / tangent to it
      name = "face_edge";
      A = anyFace(r);
      gp_Vec n;
      gp_Pnt p = pointOn(r, A, &n), q;
      switch (r.next() % 3) {
        case 0: q = pointOn(r, A); break;
        case 1: {
          gp_Vec t(gpo::dir(r));
          t = t - n * t.Dot(n);
          if (t.Magnitude() < 1e-6) t = gp_Vec(gpo::dir(r));
          q = p.Translated(t.Normalized() * r.uniform(1, 6));
          p.Translate(-t.Normalized() * r.uniform(0, 3));
          break;
        }
        default: q = p.Translated(n * r.uniform(0.5, 4)); p.Translate(n * r.uniform(-0.2, 0.4));
      }
      if (p.Distance(q) < 1e-4) q = p.Translated(gp_Vec(gpo::dir(r)));
      B = r.next() % 4 == 0 ? c0Edge(r, p) : segment(p, q);
      return true;
    }
    case 6: {  // two faces, often a face and a moved copy
      name = "face_face";
      A = anyFace(r);
      if (r.next() % 2) {
        gp_Trsf t;
        switch (r.next() % 3) {
          case 0: t.SetTranslation(gp_Vec(gpo::dir(r)) * r.uniform(0, 2)); break;
          case 1: t.SetRotation(gp_Ax1(pointOn(r, A), gpo::dir(r)), r.uniform(-0.3, 0.3)); break;
          default: break;
        }
        B = A.Moved(TopLoc_Location(t));
      } else {
        B = near(r, A, anyFace(r));
      }
      return true;
    }
    case 7: {  // edges: parallel, crossing, coaxial circles, C0 B-splines
      name = "edge_edge";
      gp_Ax2 a = ba::axes(r);
      double L = r.uniform(1, 8);
      gp_Pnt o = a.Location();
      switch (r.next() % 5) {
        case 0: {
          A = segment(o, o.Translated(gp_Vec(a.XDirection()) * L));
          gp_Vec d = gp_Vec(a.YDirection()) * r.uniform(0, 2) + gp_Vec(a.XDirection()) * r.uniform(-L, L);
          B = segment(o.Translated(d), o.Translated(d + gp_Vec(a.XDirection()) * r.uniform(0.5, 8)));
          break;
        }
        case 1: {
          A = segment(o, o.Translated(gp_Vec(a.XDirection()) * L));
          gp_Pnt m = o.Translated(gp_Vec(a.XDirection()) * r.uniform(-0.5, 1.5) * L + gp_Vec(a.Direction()) * r.uniform(0, 1));
          gp_Vec d(a.YDirection());
          B = segment(m.Translated(-d * r.uniform(0, 3)), m.Translated(d * r.uniform(0.1, 3)));
          break;
        }
        case 2: {
          double R = r.uniform(1, 5);
          gp_Ax2 b(o.Translated(gp_Vec(a.Direction()) * r.uniform(0, 2)), a.Direction(), a.XDirection());
          A = BRepBuilderAPI_MakeEdge(gp_Circ(a, R)).Shape();
          B = r.next() % 2 ? BRepBuilderAPI_MakeEdge(gp_Circ(b, R * r.uniform(0.5, 1.5)), 0, r.uniform(0.5, 6)).Shape()
                           : segment(o.Translated(gp_Vec(a.Direction()) * -2), o.Translated(gp_Vec(a.Direction()) * 3));
          break;
        }
        case 3: A = c0Edge(r, o); B = c0Edge(r, o); break;
        default: {
          A = c0Edge(r, o);
          gp_Pnt p = pointOn(r, A);
          B = segment(p.Translated(gp_Vec(gpo::dir(r)) * -2), p.Translated(gp_Vec(gpo::dir(r)) * 2));
        }
      }
      return true;
    }
    case 8: {  // infinite and semi-infinite lines against solids, faces and edges
      name = "infinite_line";
      B = r.next() % 2 ? anySolid(r) : r.next() % 2 ? anyFace(r) : c0Edge(r, gpo::pnt(r));
      gp_Vec n;
      gp_Pnt p = pointOn(r, B, &n);
      gp_Dir d = r.next() % 2 ? gp_Dir(n) : gpo::dir(r);
      p.Translate(gp_Vec(gpo::dir(r)) * r.uniform(0, 1));
      occ::handle<Geom_Line> l = new Geom_Line(p, d);
      switch (r.next() % 3) {
        case 0: A = BRepBuilderAPI_MakeEdge(l).Shape(); break;
        case 1: A = BRepBuilderAPI_MakeEdge(l, r.uniform(-3, 0), Precision::Infinite()).Shape(); break;
        default: A = BRepBuilderAPI_MakeEdge(l, -Precision::Infinite(), r.uniform(0, 3)).Shape();
      }
      return true;
    }
    case 9: {  // an infinite plane or cylinder face against edges and vertices
      name = "infinite_face";
      gp_Ax3 ax(ba::axes(r));
      A = r.next() % 3 ? BRepBuilderAPI_MakeFace(gp_Pln(ax)).Shape()
                       : BRepBuilderAPI_MakeFace(gp_Cylinder(ax, r.uniform(0.5, 4)), 0, 2 * M_PI, -Precision::Infinite(), Precision::Infinite()).Shape();
      gp_Pnt p = ax.Location().Translated(gp_Vec(gpo::xyz(r)) * 0.3);
      switch (r.next() % 3) {
        case 0: B = vertex(p); break;
        case 1: B = segment(p, p.Translated(gp_Vec(gpo::dir(r)) * r.uniform(0.5, 5))); break;
        default: B = c0Edge(r, p);
      }
      return true;
    }
    case 10: {  // compounds
      name = "compound";
      TopoDS_Shape s = anySolid(r), f = anyFace(r);
      A = compound({s, f});
      B = r.next() % 2 ? near(r, A, anySolid(r)) : compound({vertex(pointOn(r, s)), segment(pointOn(r, f), pointOn(r, s))});
      return true;
    }
    case 11: {  // a solid and a face
      name = "solid_face";
      A = anySolid(r);
      B = r.next() % 4 ? near(r, A, anyFace(r)) : anyFace(r);
      if (r.next() % 2) std::swap(A, B);
      return true;
    }
    case 12: {  // two solids apart
      name = "solid_solid";
      A = anySolid(r);
      B = r.next() % 4 ? near(r, A, anySolid(r)) : anySolid(r);
      return true;
    }
    default: {  // the classify_common solids (B-spline prisms, revolutions with holes) against inner points
      name = "cls_solid";
      std::vector<cls::Named> v = cls::solids(r, 1);
      if (v.empty()) return false;
      A = v[r.next() % v.size()].shape;
      gp_Pnt p = pointOn(r, A);
      Bnd_Box bb;
      BRepBndLib::Add(A, bb);
      double x0, y0, z0, x1, y1, z1;
      bb.Get(x0, y0, z0, x1, y1, z1);
      gp_Pnt c(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1));
      B = r.next() % 2 ? vertex(c) : segment(p, c);
      return true;
    }
  }
}

static int sideIndex(const Maps &mine, const Maps &other, const TopoDS_Shape &s) {
  int t = tcode(s.ShapeType());
  int i = mine.m[t].FindIndex(s);
  if (i) return i;
  return -other.m[t].FindIndex(s);
}

static void putSol(V &o, const BRepExtrema_SolutionElem &e, const Maps &mine, const Maps &other) {
  TopoDS_Shape sup = e.SupportKind() == BRepExtrema_IsVertex ? TopoDS_Shape(e.Vertex())
                     : e.SupportKind() == BRepExtrema_IsOnEdge ? TopoDS_Shape(e.Edge())
                                                                 : TopoDS_Shape(e.Face());
  put(o, (double)e.SupportKind(), (double)sideIndex(mine, other, sup), e.Dist(), e.Point());
  if (e.SupportKind() == BRepExtrema_IsOnEdge) {
    double t;
    e.EdgeParameter(t);
    put(o, t);
  } else if (e.SupportKind() == BRepExtrema_IsInFace) {
    double u, v;
    e.FaceParameter(u, v);
    put(o, u, v);
  }
}

static void putBox(V &o, const Bnd_Box &b) {
  if (b.IsVoid()) {
    put(o, 1.0);
    return;
  }
  double x0, y0, z0, x1, y1, z1;
  b.Get(x0, y0, z0, x1, y1, z1);
  put(o, 0.0, x0, y0, z0);
  put(o, x1, y1, z1, b.GetGap());
}

static const Extrema_ExtFlag kFlags[3] = {Extrema_ExtFlag_MIN, Extrema_ExtFlag_MAX, Extrema_ExtFlag_MINMAX};
static const Extrema_ExtAlgo kAlgos[2] = {Extrema_ExtAlgo_Grad, Extrema_ExtAlgo_Tree};

struct BenchJob {
  TopoDS_Shape a, b;
};

int main(int argc, char **argv) {
  int ncases = argc > 1 ? atoi(argv[1]) : 520;
  Rng r(0xD155);
  oracle::Out out;
  out.begin("extrema2_dss");
  std::vector<BenchJob> bench;
  for (int k = 0; k < ncases; ++k) {
    std::string name;
    TopoDS_Shape A0, B0;
    try {
      if (!makePair(r, k, name, A0, B0)) continue;
    } catch (const Standard_Failure &) {
      continue;
    }
    if (A0.IsNull() || B0.IsNull()) continue;
    if (r.next() % 3 == 0) {  // both shapes moved together: located sub-shapes, same configuration
      TopLoc_Location L(ba::rigid(r));
      A0 = A0.Moved(L);
      B0 = B0.Moved(L);
    }
    std::string t1, t2;
    TopoDS_Shape S1 = ba::roundTrip(A0, t1), S2 = ba::roundTrip(B0, t2);
    Maps M1, M2;
    M1.load(S1);
    M2.load(S2);
    std::string recs;
    auto add = [&](const std::string &j) {
      if (!recs.empty()) recs += ",\n";
      recs += j;
    };
    // DistShapeShape over three task splits; the flag / algorithm and a coarser deflection on the side.
    static const int nts[3] = {1, 3, 16};
    for (int ti = 0; ti < 3; ++ti) {
      int nt = nts[ti];
      OSD_ThreadPool::DefaultPool()->Init(nt);
      int fl = (int)(r.next() % 3), al = (int)(r.next() % 2);
      bool defl = ti == 1 && r.next() % 3 == 0;
      Rec R;
      BRepExtrema_DistShapeShape *D = nullptr;
      R.q([&](V &o) {
        D = defl ? new BRepExtrema_DistShapeShape(S1, S2, 1e-3, kFlags[fl], kAlgos[al])
                 : new BRepExtrema_DistShapeShape(S1, S2, kFlags[fl], kAlgos[al]);
        put(o, D->IsDone() ? 1.0 : 0.0, D->InnerSolution() ? 1.0 : 0.0, (double)D->NbSolution());
        if (!D->IsDone()) return;
        put(o, D->Value());
        for (int i = 1; i <= D->NbSolution(); ++i) {
          // SolutionElem through the public accessors: support, point, type, parameters.
          for (int side = 1; side <= 2; ++side) {
            const Maps &mine = side == 1 ? M1 : M2, &other = side == 1 ? M2 : M1;
            BRepExtrema_SupportType st = side == 1 ? D->SupportTypeShape1(i) : D->SupportTypeShape2(i);
            TopoDS_Shape sup = side == 1 ? D->SupportOnShape1(i) : D->SupportOnShape2(i);
            put(o, (double)st, (double)sideIndex(mine, other, sup), side == 1 ? D->PointOnShape1(i) : D->PointOnShape2(i));
            if (st == BRepExtrema_IsOnEdge) {
              double t;
              if (side == 1) D->ParOnEdgeS1(i, t); else D->ParOnEdgeS2(i, t);
              put(o, t);
            } else if (st == BRepExtrema_IsInFace) {
              double u, v;
              if (side == 1) D->ParOnFaceS1(i, u, v); else D->ParOnFaceS2(i, u, v);
              put(o, u, v);
            }
          }
        }
      });
      if (D) {
        R.q([&](V &o) { put(o, D->Value()); });
        R.q([&](V &o) { put(o, (double)tcode(D->SupportOnShape1(1).ShapeType())); });
        R.q([&](V &o) { double t; D->ParOnEdgeS1(1, t); put(o, t); });
        R.q([&](V &o) { double u, v; D->ParOnFaceS2(1, u, v); put(o, u, v); });
        delete D;
      }
      add(R.json("dss", {nt, fl, al, defl ? 1 : 0}));
    }
    if (bench.size() < 60) bench.push_back({S1, S2});
    // Boxes of the sub-shapes (BRepBndLib::Add as DistShapeShape's BoxCalculation calls it).
    std::vector<Bnd_Box> boxes[2][3];
    for (int side = 0; side < 2; ++side) {
      const Maps &M = side == 0 ? M1 : M2;
      for (int t = 0; t < 3; ++t) {
        for (int i = 1; i <= M.m[t].Extent(); ++i) {
          Bnd_Box b;
          Rec R;
          R.q([&](V &o) {
            BRepBndLib::Add(M.m[t](i), b);
            putBox(o, b);
          });
          boxes[side][t].push_back(b);
          if (t > 0 || i <= 4) add(R.json("box", {side, t, i}));
        }
      }
    }
    // Sub-shape pairs: the Ext* tools and DistanceSS.
    for (int j = 0; j < 8; ++j) {
      int t1 = (int)(r.next() % 3), t2 = (int)(r.next() % 3);
      if (!M1.m[t1].Extent() || !M2.m[t2].Extent()) continue;
      int i1 = 1 + (int)(r.next() % M1.m[t1].Extent()), i2 = 1 + (int)(r.next() % M2.m[t2].Extent());
      const TopoDS_Shape &s1 = M1.m[t1](i1), &s2 = M2.m[t2](i2);
      int fl = (int)(r.next() % 3), al = (int)(r.next() % 2);
      std::vector<int> ids{t1, i1, t2, i2, fl, al};
      Rec R;
      const char *kind = nullptr;
      if (t1 == 0 && t2 == 1) {
        kind = "pc";
        R.q([&](V &o) {
          BRepExtrema_ExtPC E(TopoDS::Vertex(s1), TopoDS::Edge(s2));
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i), E.Parameter(i), E.Point(i));
        });
      } else if (t1 == 0 && t2 == 2) {
        kind = "pf";
        R.q([&](V &o) {
          BRepExtrema_ExtPF E(TopoDS::Vertex(s1), TopoDS::Face(s2), kFlags[fl], kAlgos[al]);
          put(o, E.IsDone() ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) {
            double u, v;
            E.Parameter(i, u, v);
            put(o, E.SquareDistance(i), u, v, E.Point(i));
          }
        });
      } else if (t1 == 1 && t2 == 1) {
        kind = "cc";
        R.q([&](V &o) {
          BRepExtrema_ExtCC E(TopoDS::Edge(s1), TopoDS::Edge(s2));
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, E.IsParallel() ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i));
          if (E.IsParallel()) return;
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.ParameterOnE1(i), E.PointOnE1(i), E.ParameterOnE2(i), E.PointOnE2(i));
        });
      } else if (t1 == 1 && t2 == 2) {
        kind = "cf";
        R.q([&](V &o) {
          BRepExtrema_ExtCF E(TopoDS::Edge(s1), TopoDS::Face(s2));
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, E.IsParallel() ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i));
          if (E.IsParallel()) return;
          for (int i = 1; i <= E.NbExt(); ++i) {
            double u, v;
            E.ParameterOnFace(i, u, v);
            put(o, E.ParameterOnEdge(i), E.PointOnEdge(i), u, v, E.PointOnFace(i));
          }
        });
      } else if (t1 == 2 && t2 == 2) {
        kind = "ff";
        R.q([&](V &o) {
          BRepExtrema_ExtFF E(TopoDS::Face(s1), TopoDS::Face(s2));
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          put(o, E.IsParallel() ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i));
          if (E.IsParallel()) return;
          for (int i = 1; i <= E.NbExt(); ++i) {
            double u1, v1, u2, v2;
            E.ParameterOnFace1(i, u1, v1);
            E.ParameterOnFace2(i, u2, v2);
            put(o, u1, v1, E.PointOnFace1(i), u2, v2, E.PointOnFace2(i));
          }
        });
      }
      if (kind) add(R.json(kind, ids));
      // DistanceSS from a generous reference distance (1e30), the distance between the first vertices, or 0.
      int dc = (int)(r.next() % 3);
      double dref = 1e30;
      gp_Pnt f1, f2;
      if (dc == 1 && firstVertex(s1, f1) && firstVertex(s2, f2)) dref = f1.Distance(f2);
      if (dc == 2) dref = 0;
      std::vector<int> ids2 = ids;
      ids2.push_back(dc);
      Rec Q;
      Q.q([&](V &o) {
        BRepExtrema_DistanceSS D(s1, s2, boxes[0][t1][i1 - 1], boxes[1][t2][i2 - 1], dref, Precision::Confusion(), kFlags[fl], kAlgos[al]);
        const NCollection_Sequence<BRepExtrema_SolutionElem> &q1 = D.Seq1Value(), &q2 = D.Seq2Value();
        put(o, D.IsDone() ? 1.0 : 0.0, D.DistValue(), (double)q1.Length(), (double)q2.Length());
        for (int i = 1; i <= q1.Length(); ++i) putSol(o, q1(i), M1, M2);
        for (int i = 1; i <= q2.Length(); ++i) putSol(o, q2(i), M2, M1);
      });
      add(Q.json("ss", ids2));
    }
    out.case_("{\"name\":" + ba::jstr(name) + ",\"brep1\":" + ba::jstr(t1) + ",\"brep2\":" + ba::jstr(t2) + ",\"recs\":[" + recs + "]}");
  }
  out.end();
  if (std::getenv("E2_BENCH")) {
    OSD_ThreadPool::DefaultPool()->Init(1);
    double best = 1e300, sum = 0;
    for (int run = 0; run < 5; ++run) {
      auto t0 = std::chrono::steady_clock::now();
      double s = 0;
      for (BenchJob &j : bench) {
        try {
          BRepExtrema_DistShapeShape D(j.a, j.b);
          if (D.IsDone()) s += D.Value();
        } catch (const Standard_Failure &) {
        }
      }
      auto t1 = std::chrono::steady_clock::now();
      double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / double(bench.size());
      if (ns < best) best = ns;
      sum = s;
    }
    std::fprintf(stderr, "%-30s %11.0f  %.17e\n", "DistShapeShape (first 60)", best, sum);
  }
}
