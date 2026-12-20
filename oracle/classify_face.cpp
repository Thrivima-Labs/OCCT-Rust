// Golden data for occt-classify: BRepClass_FaceClassifier on 2D (UV) and 3D points.
//
// Faces: every face of the classify_common.hxx solids (box, wedge, full and partial cylinders, cones with and
// without apex, spheres and tori, prisms of plates with holes and of B-spline loops, revolutions of plates), planar
// plates with circle / ellipse / B-spline / square holes (some reversed, some moved), and faces of OCCT's data/occ
// files (face.brep, face2.brep, bottle.brep, mal_ecrou.brep, Pump_TopCover.brep). Each face case carries its
// .brep text; OCCT classifies on the face read back from that text, as the Rust test does.
//
// Points are weighted to the hard cases: the pcurve ends (vertices, also on seams and degenerated edges), points on
// edges and offsets from them across the tolerance zone (1e-12 .. 1e-3, both sides), points on periodic seams and on
// the UV box border, then random points in the extended UV box. Each point gets a tolerance (1e-9 .. 0.05), the
// UseBndBox flag and a gap tolerance.
//
// Per point: state, rejected, the closest edge (index in TopExp::MapShapes(face, EDGE), orientation), the edge
// parameter and the position on the edge. Every third point also records the classifier's intermediate values:
// the first segment of BRepClass_FaceExplorer (line and length) and BRepClass_Intersector's result for every edge
// against that segment (points, parameters, transitions, segments).
// 3D points (on and off the faces of elementary surfaces) go through Perform(face, gp_Pnt) (Extrema_ExtPS).
#include "classify_common.hxx"
#include <BRepClass_FaceClassifier.hxx>
#include <BRepClass_FaceExplorer.hxx>
#include <BRepClass_Intersector.hxx>
#include <BRepClass_Edge.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <IntRes2d_IntersectionSegment.hxx>
#include <IntRes2d_Transition.hxx>
#include <Geom2d_Curve.hxx>
#include <gp_Lin2d.hxx>

using namespace cls;

static void put_trans(V &v, const IntRes2d_Transition &t) {
  v.push_back((double)t.TransitionType());
  v.push_back((double)t.PositionOnCurve());
  v.push_back(t.TransitionType() == IntRes2d_Touch ? (double)t.Situation() : -1.0);
}
static void put_ip(V &v, const IntRes2d_IntersectionPoint &p) {
  v.push_back(p.ParamOnFirst());
  v.push_back(p.ParamOnSecond());
  v.push_back(p.Value().X());
  v.push_back(p.Value().Y());
  put_trans(v, p.TransitionOfFirst());
  put_trans(v, p.TransitionOfSecond());
}

/// The intermediate values: the explorer's first segment and every edge's intersection with it.
static std::string trace(const TopoDS_Face &face, const gp_Pnt2d &p0, double tol, bool bnd, double gap) {
  BRepClass_FaceExplorer fex(face);
  fex.SetMaxTolerance(gap);
  fex.SetUseBndBox(bnd);
  gp_Pnt2d p(p0);
  while (!fex.CheckPoint(p)) {
  }
  gp_Lin2d L;
  double par = 0;
  bool ok = fex.Segment(p, L, par);
  V seg{p.X(), p.Y(), L.Location().X(), L.Location().Y(), L.Direction().X(), L.Direction().Y(), par, ok ? 1.0 : 0.0};
  std::string ix = "[";
  bool first = true;
  for (fex.InitWires(); fex.MoreWires(); fex.NextWire()) {
    for (fex.InitEdges(); fex.MoreEdges(); fex.NextEdge()) {
      BRepClass_Edge e;
      TopAbs_Orientation o;
      fex.CurrentEdge(e, o);
      V v;
      try {
        BRepClass_Intersector in;
        in.Perform(L, par, tol, e);
        v.push_back(in.IsDone() ? 1.0 : 0.0);
        if (in.IsDone()) {
          v.push_back(in.NbPoints());
          v.push_back(in.NbSegments());
          for (int i = 1; i <= in.NbPoints(); ++i) put_ip(v, in.Point(i));
          for (int i = 1; i <= in.NbSegments(); ++i) {
            const IntRes2d_IntersectionSegment &s = in.Segment(i);
            v.push_back(s.HasFirstPoint() ? 1.0 : 0.0);
            if (s.HasFirstPoint()) put_ip(v, s.FirstPoint());
            v.push_back(s.HasLastPoint() ? 1.0 : 0.0);
            if (s.HasLastPoint()) put_ip(v, s.LastPoint());
          }
        }
      } catch (Standard_Failure &) {
        v.clear();
        v.push_back(-1.0);
      }
      ix += (first ? "" : ",") + arr(v);
      first = false;
    }
  }
  ix += "]";
  return "\"seg\":" + arr(seg) + ",\"ix\":" + ix;
}

static std::string classify(const TopoDS_Face &face, const TopTools_IndexedMapOfShape &edges, bool is3d,
                            const V &pt, double tol, bool bnd, double gap, bool with_trace) {
  std::string s = std::string("{") + (is3d ? "\"q\":" : "\"p\":") + arr(pt) + ",\"t\":" + num(tol) +
                  ",\"b\":" + (bnd ? "1" : "0") + ",\"g\":" + num(gap);
  try {
    BRepClass_FaceClassifier fc;
    if (is3d)
      fc.Perform(face, gp_Pnt(pt[0], pt[1], pt[2]), tol, bnd, gap);
    else
      fc.Perform(face, gp_Pnt2d(pt[0], pt[1]), tol, bnd, gap);
    s += ",\"s\":" + std::to_string(state_code(fc.State())) + ",\"r\":" + (fc.Rejected() ? "1" : "0");
    if (!fc.Rejected()) {
      const TopoDS_Edge &e = fc.Edge().Edge();
      int ei = e.IsNull() ? 0 : edges.FindIndex(e);
      s += ",\"e\":" + std::to_string(ei) + ",\"eo\":" + std::to_string(e.IsNull() ? -1 : (int)e.Orientation()) +
           ",\"ep\":" + num(fc.EdgeParameter()) + ",\"pos\":" +
           // Position() is only written with the edge; without one it is uninitialised (UB to read).
           std::to_string(e.IsNull() ? -1 : (int)fc.Position());
    }
  } catch (Standard_Failure &) {
    s += ",\"err\":1";
  }
  if (with_trace && !is3d) s += "," + trace(face, gp_Pnt2d(pt[0], pt[1]), tol, bnd, gap);
  return s + "}";
}

int main() {
  Rng r(0xC1A551F7ULL);
  oracle::Out out;
  out.begin("classify_face");

  std::vector<Named> shapes = solids(r, 3);
  for (auto &p : plates(r, 16)) shapes.push_back(p);
  for (auto &p : data_faces("face.brep", 1, 1)) shapes.push_back(p);
  for (auto &p : data_faces("face2.brep", 1, 1)) shapes.push_back(p);
  for (auto &p : data_faces("bottle.brep", 12, 3)) shapes.push_back(p);
  for (auto &p : data_faces("mal_ecrou.brep", 10, 1)) shapes.push_back(p);
  for (auto &p : data_faces("Pump_TopCover.brep", 10, 7)) shapes.push_back(p);

  const double tols[] = {1e-7, 1e-9, 1e-4, 0.05, 1e-7, 1e-7};
  const double offs[] = {1e-12, 1e-9, 5e-8, 1e-7, 1.5e-7, 1e-6, 1e-4, 1e-3};
  int nface = 0;
  for (const Named &sh : shapes) {
    TopTools_IndexedMapOfShape faces;
    TopExp::MapShapes(sh.shape, TopAbs_FACE, faces);
    for (int fi = 1; fi <= faces.Extent(); ++fi) {
      // The face alone, as its own text (location and orientation kept).
      Named nf = named(sh.name + "/" + std::to_string(fi), faces(fi));
      TopoDS_Face face = TopoDS::Face(nf.shape);
      TopTools_IndexedMapOfShape edges;
      TopExp::MapShapes(face, TopAbs_EDGE, edges);
      double u1, u2, v1, v2;
      try {
        BRepTools::UVBounds(face, u1, u2, v1, v2);
      } catch (Standard_Failure &) {
        continue;
      }
      if (!(std::isfinite(u1) && std::isfinite(u2) && std::isfinite(v1) && std::isfinite(v2))) continue;
      std::vector<V> pts;
      // Points on the edges: ends, middle, random parameters, and offsets across the tolerance zone.
      for (int ei = 1; ei <= edges.Extent(); ++ei) {
        const TopoDS_Edge &e = TopoDS::Edge(edges(ei));
        for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
          if (!ex.Current().IsSame(e)) continue;
          double f, l;
          occ::handle<Geom2d_Curve> c = BRep_Tool::CurveOnSurface(TopoDS::Edge(ex.Current()), face, f, l);
          if (c.IsNull() || Precision::IsInfinite(f) || Precision::IsInfinite(l)) continue;
          double ts[4] = {f, l, 0.5 * (f + l), r.uniform(f, l)};
          for (double t : ts) {
            gp_Pnt2d q;
            gp_Vec2d d;
            c->D1(t, q, d);
            pts.push_back({q.X(), q.Y()});
            if (d.Magnitude() > 1e-12) {
              gp_Dir2d n(-d.Y(), d.X());
              double o = offs[r.next() % 8];
              double sg = (r.next() % 2) ? 1.0 : -1.0;
              pts.push_back({q.X() + sg * o * n.X(), q.Y() + sg * o * n.Y()});
              if (r.next() % 2) pts.push_back({q.X() - sg * o * n.X(), q.Y() - sg * o * n.Y()});
            }
          }
          break;
        }
      }
      // Seam lines and the UV box border.
      for (int k = 0; k < 4; ++k) {
        double t = r.uniform(0, 1);
        pts.push_back({u1, v1 + t * (v2 - v1)});
        pts.push_back({u2, v1 + t * (v2 - v1)});
        pts.push_back({u1 + t * (u2 - u1), v1});
        pts.push_back({u1 + t * (u2 - u1), v2});
      }
      // Random points in the extended box.
      double du = (u2 - u1) * 0.1, dv = (v2 - v1) * 0.1;
      for (int k = 0; k < 30; ++k) pts.push_back({r.uniform(u1 - du, u2 + du), r.uniform(v1 - dv, v2 + dv)});

      std::string ps = "[";
      int np = 0;
      for (const V &p : pts) {
        double tol = tols[r.next() % 6];
        bool bnd = r.next() % 4 == 0;
        double gap = (r.next() % 3 == 0) ? r.uniform(1e-4, 0.5) : 0.1;
        ps += (np ? ",\n" : "") + classify(face, edges, false, p, tol, bnd, gap, np % 3 == 0);
        ++np;
      }
      // 3D points on elementary surfaces: on the surface at UV points, and off it along the normal.
      BRepAdaptor_Surface as(face, false);
      GeomAbs_SurfaceType st = as.GetType();
      if (st == GeomAbs_Plane || st == GeomAbs_Cylinder || st == GeomAbs_Cone || st == GeomAbs_Sphere || st == GeomAbs_Torus) {
        for (int k = 0; k < 12 && k < (int)pts.size(); ++k) {
          const V &p = pts[(k * 7) % pts.size()];
          gp_Pnt q;
          gp_Vec d1u, d1v;
          as.D1(p[0], p[1], q, d1u, d1v);
          gp_Vec n = d1u.Crossed(d1v);
          if (n.Magnitude() > 1e-9 && k % 2) q.Translate(n.Normalized() * r.uniform(-0.5, 0.5));
          double tol = tols[r.next() % 6];
          ps += ",\n" + classify(face, edges, true, {q.X(), q.Y(), q.Z()}, tol, r.next() % 4 == 0, 0.1, false);
        }
      }
      ps += "]";
      out.case_("{\"name\":" + jstr(nf.name) + ",\"brep\":" + jstr(nf.text) + ",\"uv\":" + arr({u1, u2, v1, v2}) +
                ",\"pts\":" + ps + "}");
      ++nface;
    }
  }
  out.end();
  fprintf(stderr, "classify_face: %d faces\n", nface);
  return 0;
}
