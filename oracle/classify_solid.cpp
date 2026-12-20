// Golden data for occt-classify: BRepClass3d_SolidClassifier on 3D points.
//
// Solids: the classify_common.hxx set (box, wedge, full and partial cylinders, cones, spheres, tori, prisms of
// plates with holes and of B-spline loops, revolutions of plates), each also moved by a rotation + translation
// (TopLoc_Location on the solid, so the faces carry locations). OCCT classifies on the solid read back from its
// .brep text, as the Rust test does.
//
// One classifier per solid runs over the whole point sequence, because BRepClass3d_SolidExplorer keeps state from
// one point to the next (myParamOnEdge, the unrestricted intersectors of its aTestInvert pass, each face's
// lazily built FClass2d). Points are weighted to the hard cases: the vertices, points on the edges and offsets from
// them, points on the faces and offsets along the normal across the tolerance (1e-12 .. 0.5, both sides), points on
// axes of revolution, then random points in the enlarged bounding box. Each point gets a tolerance.
//
// Per point: the state, the raw SClassifier state (0 .. 4), IsOnAFace, the face found (index in
// TopExp::MapShapes(solid, FACE), 0 when none), and the explorer's myFirstFace and myParamOnEdge afterwards. At the
// end the same classifier runs PerformInfinitePoint. A point where OCCT throws records "err".
#include "classify_common.hxx"
#include <BRepBndLib.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <Bnd_Box.hxx>
// The classifier's state is private; open it to record the raw state and the explorer's counters.
#define private public
#define protected public
#include <BRepClass3d_SolidClassifier.hxx>
#undef private
#undef protected

using namespace cls;

static std::string one(BRepClass3d_SolidClassifier &sc, const TopTools_IndexedMapOfShape &faces, const V &q,
                       double tol, bool infinite) {
  std::string s = "{";
  if (!infinite) s += "\"q\":" + arr(q) + ",\"t\":" + num(tol) + ",";
  try {
    if (infinite)
      sc.PerformInfinitePoint(tol);
    else
      sc.Perform(gp_Pnt(q[0], q[1], q[2]), tol);
    int fi = sc.myFace.IsNull() ? 0 : faces.FindIndex(sc.myFace);
    s += "\"s\":" + std::to_string(state_code(sc.State())) + ",\"m\":" + std::to_string(sc.myState) +
         ",\"f\":" + std::to_string(fi) + ",\"ff\":" + std::to_string(sc.explorer.myFirstFace) +
         ",\"pe\":" + num(sc.explorer.myParamOnEdge);
  } catch (Standard_Failure &e) {
    s += "\"err\":" + jstr(typeid(e).name());
  }
  return s + "}";
}

int main() {
  Rng r(0x501D5011ULL);
  oracle::Out out;
  out.begin("classify_solid");

  std::vector<Named> base = solids(r, 4);
  std::vector<Named> shapes;
  int k = 0;
  for (const Named &b : base) {
    shapes.push_back(b);
    if (k++ % 2 == 0) {
      gp_Trsf t;
      t.SetRotation(gp_Ax1(gp_Pnt(1, -2, 0.5), rdir(r)), r.uniform(0.1, 3));
      t.SetTranslationPart(gp_Vec(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5)));
      TopoDS_Shape m = b.shape.Moved(TopLoc_Location(t));
      shapes.push_back(named(b.name + "_moved", m));
    }
  }

  const double tols[] = {1e-7, 1e-7, 1e-9, 1e-4, 0.01};
  const double offs[] = {1e-12, 1e-9, 5e-8, 1e-7, 2e-7, 1e-6, 1e-4, 1e-3, 0.05, 0.5};
  int ncase = 0, npts = 0;
  for (const Named &sh : shapes) {
    const TopoDS_Shape &S = sh.shape;
    TopTools_IndexedMapOfShape faces, edges, verts;
    TopExp::MapShapes(S, TopAbs_FACE, faces);
    TopExp::MapShapes(S, TopAbs_EDGE, edges);
    TopExp::MapShapes(S, TopAbs_VERTEX, verts);
    std::vector<V> pts;
    auto off = [&](const gp_Pnt &p, const gp_Vec &n) {
      pts.push_back({p.X(), p.Y(), p.Z()});
      if (n.Magnitude() > 1e-12) {
        gp_Vec u = n.Normalized();
        double o = offs[r.next() % 10];
        double sg = (r.next() % 2) ? 1.0 : -1.0;
        pts.push_back({p.X() + sg * o * u.X(), p.Y() + sg * o * u.Y(), p.Z() + sg * o * u.Z()});
        if (r.next() % 3 == 0) pts.push_back({p.X() - sg * o * u.X(), p.Y() - sg * o * u.Y(), p.Z() - sg * o * u.Z()});
      }
    };
    try {
      for (int i = 1; i <= verts.Extent(); ++i) {
        gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(verts(i)));
        pts.push_back({p.X(), p.Y(), p.Z()});
      }
      for (int i = 1; i <= edges.Extent(); ++i) {
        const TopoDS_Edge &e = TopoDS::Edge(edges(i));
        if (BRep_Tool::Degenerated(e)) continue;
        BRepAdaptor_Curve c(e);
        double f = c.FirstParameter(), l = c.LastParameter();
        double t = (r.next() % 2) ? 0.5 * (f + l) : r.uniform(f, l);
        gp_Pnt p;
        gp_Vec d;
        c.D1(t, p, d);
        gp_Vec n = d.Crossed(gp_Vec(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)));
        off(p, n);
      }
      for (int i = 1; i <= faces.Extent(); ++i) {
        const TopoDS_Face &f = TopoDS::Face(faces(i));
        double u1, u2, v1, v2;
        BRepTools::UVBounds(f, u1, u2, v1, v2);
        BRepAdaptor_Surface as(f, false);
        for (int j = 0; j < 4; ++j) {
          double u = r.uniform(u1, u2), v = r.uniform(v1, v2);
          gp_Pnt p;
          gp_Vec du, dv;
          as.D1(u, v, p, du, dv);
          off(p, du.Crossed(dv));
        }
      }
    } catch (Standard_Failure &) {
    }
    Bnd_Box bb;
    BRepBndLib::Add(S, bb);
    double x0, y0, z0, x1, y1, z1;
    bb.Get(x0, y0, z0, x1, y1, z1);
    double dx = 0.2 * (x1 - x0), dy = 0.2 * (y1 - y0), dz = 0.2 * (z1 - z0);
    pts.push_back({0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)});
    for (int j = 0; j < 30; ++j)
      pts.push_back({r.uniform(x0 - dx, x1 + dx), r.uniform(y0 - dy, y1 + dy), r.uniform(z0 - dz, z1 + dz)});

    std::string ps = "[";
    BRepClass3d_SolidClassifier sc(S);
    int np = 0;
    for (const V &q : pts) {
      double tol = tols[r.next() % 5];
      ps += (np ? ",\n" : "") + one(sc, faces, q, tol, false);
      ++np;
    }
    std::string inf = one(sc, faces, {}, 1e-7, true);
    ps += "]";
    out.case_("{\"name\":" + jstr(sh.name) + ",\"brep\":" + jstr(sh.text) + ",\"pts\":" + ps + ",\"inf\":" + inf + "}");
    ++ncase;
    npts += np;
  }
  out.end();
  fprintf(stderr, "classify_solid: %d solids, %d points\n", ncase, npts);
  return 0;
}
