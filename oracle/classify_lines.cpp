// Golden data for occt-classify: the line queries under BRepClass3d_SClassifier, value by value.
//
// For every face of the classify_common.hxx solids (also moved by a location), one IntCurvesFace_Intersector
// (Precision::Confusion(), restricted, UseBToler false, as BRepClass3d_SolidExplorer builds it) runs over a
// sequence of lines: through points of the face along the normal, along a random direction and along a tangent
// (the parallel and tangent cases), through the face's vertices, and random lines through the solid's box. Each
// line is performed on a parameter range (-inf..inf or a random window). Per line: NbPnt, IsParallel and for each
// point W, U, V, the point, the transition and the state.
//
// For every edge, Extrema_ExtCC(edge curve, line on [-PConfusion, Par]) as BRepClass3d_BndBoxTreeSelectorLine
// calls it, on lines through the edge (crossing, along the tangent, near-parallel) and random lines: IsDone,
// IsParallel, and each extremum's square distance and parameters.
//
// For every solid, BRepClass3d_SolidPassiveClassifier (with BRepClass3d_Intersector3d) on random lines and lines
// along face normals: Reset, then Compare with each face in turn; after each Compare the classifier's
// HasIntersection, Parameter, State and face, and the intersector's IsDone, HasAPoint and its point.
//
// A query where OCCT throws records "err".
#include "classify_common.hxx"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <Extrema_ExtCC.hxx>
#include <Extrema_POnCurv.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_Line.hxx>
#include <IntCurvesFace_Intersector.hxx>
#include <gp_Lin.hxx>
#include <BRepClass3d_Intersector3d.hxx>
// The passive classifier's face is private; open it to record which face it kept.
#define private public
#include <BRepClass3d_SolidPassiveClassifier.hxx>
#undef private

using namespace cls;

static gp_Dir rand_dir(Rng &r) {
  for (;;) {
    gp_Vec v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
    if (v.Magnitude() > 0.1) return gp_Dir(v);
  }
}

int main() {
  Rng r(0x11AE5C55ULL);
  oracle::Out out;
  out.begin("classify_lines");

  std::vector<Named> base = solids(r, 2);
  std::vector<Named> shapes;
  int k = 0;
  for (const Named &b : base) {
    shapes.push_back(b);
    if (k++ % 2 == 0) {
      gp_Trsf t;
      t.SetRotation(gp_Ax1(gp_Pnt(0.5, 1, -2), rdir(r)), r.uniform(0.1, 3));
      t.SetTranslationPart(gp_Vec(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5)));
      shapes.push_back(named(b.name + "_moved", b.shape.Moved(TopLoc_Location(t))));
    }
  }
  const double inf = Precision::Infinite();
  int nfq = 0, neq = 0;
  for (const Named &sh : shapes) {
    const TopoDS_Shape &S = sh.shape;
    TopTools_IndexedMapOfShape faces, edges;
    TopExp::MapShapes(S, TopAbs_FACE, faces);
    TopExp::MapShapes(S, TopAbs_EDGE, edges);
    Bnd_Box bb;
    BRepBndLib::Add(S, bb);
    double x0, y0, z0, x1, y1, z1;
    bb.Get(x0, y0, z0, x1, y1, z1);
    auto rand_pt = [&]() { return gp_Pnt(r.uniform(x0, x1), r.uniform(y0, y1), r.uniform(z0, z1)); };

    std::string fs = "[";
    for (int fi = 1; fi <= faces.Extent(); ++fi) {
      const TopoDS_Face &f = TopoDS::Face(faces(fi));
      std::vector<gp_Lin> lines;
      try {
        double u1, u2, v1, v2;
        BRepTools::UVBounds(f, u1, u2, v1, v2);
        BRepAdaptor_Surface as(f, false);
        for (int j = 0; j < 5; ++j) {
          double u = r.uniform(u1, u2), v = r.uniform(v1, v2);
          gp_Pnt p;
          gp_Vec du, dv;
          as.D1(u, v, p, du, dv);
          gp_Vec n = du.Crossed(dv);
          if (n.Magnitude() > 1e-9) lines.push_back(gp_Lin(p.Translated(gp_Vec(n).Normalized() * r.uniform(-3, 3)), gp_Dir(n)));
          lines.push_back(gp_Lin(p, rand_dir(r)));
          if (du.Magnitude() > 1e-9) lines.push_back(gp_Lin(p, gp_Dir(du)));
          if (dv.Magnitude() > 1e-9 && j % 2) lines.push_back(gp_Lin(p, gp_Dir(dv)));
        }
      } catch (Standard_Failure &) {
      }
      for (TopExp_Explorer ex(f, TopAbs_VERTEX); ex.More(); ex.Next())
        lines.push_back(gp_Lin(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())), rand_dir(r)));
      for (int j = 0; j < 4; ++j) lines.push_back(gp_Lin(rand_pt(), rand_dir(r)));

      IntCurvesFace_Intersector it(f, Precision::Confusion(), true, false);
      std::string ls = "[";
      int nl = 0;
      for (const gp_Lin &L : lines) {
        double pmin = -inf, pmax = inf;
        if (r.next() % 3 == 0) {
          pmin = r.uniform(-5, 0);
          pmax = r.uniform(0, 5);
        }
        std::string q = "{\"l\":" + arr({L.Location().X(), L.Location().Y(), L.Location().Z(), L.Direction().X(),
                                         L.Direction().Y(), L.Direction().Z(), pmin, pmax});
        try {
          it.Perform(L, pmin, pmax);
          q += ",\"d\":" + std::to_string(it.IsDone() ? 1 : 0) + ",\"par\":" + std::to_string(it.IsParallel() ? 1 : 0);
          V v;
          std::vector<int> ti;
          for (int i = 1; i <= it.NbPnt(); ++i) {
            v.push_back(it.WParameter(i));
            v.push_back(it.UParameter(i));
            v.push_back(it.VParameter(i));
            v.push_back(it.Pnt(i).X());
            v.push_back(it.Pnt(i).Y());
            v.push_back(it.Pnt(i).Z());
            ti.push_back((int)it.Transition(i));
            ti.push_back(state_code(it.State(i)));
          }
          q += ",\"v\":" + arr(v) + ",\"ts\":" + iarr(ti);
        } catch (Standard_Failure &) {
          q += ",\"err\":1";
        }
        ls += (nl++ ? ",\n" : "") + q + "}";
        ++nfq;
      }
      fs += (fi > 1 ? ",\n" : "") + ls + "]";
    }
    fs += "]";

    std::string es = "[";
    for (int ei = 1; ei <= edges.Extent(); ++ei) {
      const TopoDS_Edge &e = TopoDS::Edge(edges(ei));
      std::string qs = "[";
      int nq = 0;
      if (!BRep_Tool::Degenerated(e)) {
        BRepAdaptor_Curve c(e);
        double f, l;
        BRep_Tool::Range(e, f, l);
        std::vector<std::pair<gp_Lin, double>> lines;
        for (int j = 0; j < 4; ++j) {
          double t = r.uniform(f, l);
          gp_Pnt p;
          gp_Vec d;
          c.D1(t, p, d);
          gp_Dir dir = rand_dir(r);
          double back = r.uniform(0.1, 4);
          lines.push_back({gp_Lin(p.Translated(gp_Vec(dir) * -back), dir), back + r.uniform(-0.5, 3)});
          if (d.Magnitude() > 1e-9) {
            gp_Dir td(d);
            gp_Pnt s = p.Translated(gp_Vec(td) * -r.uniform(0, 3));
            if (j % 2) s.Translate(gp_Vec(rand_dir(r)) * r.uniform(0, 1e-3));
            lines.push_back({gp_Lin(s, td), r.uniform(0.5, 6)});
          }
        }
        lines.push_back({gp_Lin(rand_pt(), rand_dir(r)), r.uniform(1, 10)});
        for (auto &lp : lines) {
          const gp_Lin &L = lp.first;
          double par = lp.second;
          std::string q = "{\"l\":" + arr({L.Location().X(), L.Location().Y(), L.Location().Z(), L.Direction().X(),
                                           L.Direction().Y(), L.Direction().Z(), par});
          try {
            GeomAdaptor_Curve lc;
            lc.Load(new Geom_Line(L), -Precision::PConfusion(), par);
            Extrema_ExtCC ext(c, lc, f, l, lc.FirstParameter(), lc.LastParameter());
            q += ",\"d\":" + std::to_string(ext.IsDone() ? 1 : 0);
            if (ext.IsDone()) {
              q += ",\"par\":" + std::to_string(ext.IsParallel() ? 1 : 0);
              V v;
              if (ext.IsParallel()) {
                v.push_back(ext.SquareDistance(1));
              } else {
                for (int i = 1; i <= ext.NbExt(); ++i) {
                  Extrema_POnCurv p1, p2;
                  ext.Points(i, p1, p2);
                  v.push_back(ext.SquareDistance(i));
                  v.push_back(p1.Parameter());
                  v.push_back(p2.Parameter());
                }
              }
              q += ",\"v\":" + arr(v);
            }
          } catch (Standard_Failure &x) {
            q += ",\"err\":" + jstr(typeid(x).name());
          }
          qs += (nq++ ? ",\n" : "") + q + "}";
          ++neq;
        }
      }
      es += (ei > 1 ? ",\n" : "") + qs + "]";
    }
    es += "]";
    // BRepClass3d_SolidPassiveClassifier: Reset, then Compare with every face (explorer order).
    std::string ps = "[";
    for (int j = 0; j < 10; ++j) {
      gp_Lin L(rand_pt(), rand_dir(r));
      if (j % 3 == 0 && faces.Extent() > 0) {
        // Through a point of a face, along its normal.
        const TopoDS_Face &f = TopoDS::Face(faces(1 + (int)(r.next() % faces.Extent())));
        try {
          double u1, u2, v1, v2;
          BRepTools::UVBounds(f, u1, u2, v1, v2);
          BRepAdaptor_Surface as(f, false);
          gp_Pnt p;
          gp_Vec du, dv;
          as.D1(r.uniform(u1, u2), r.uniform(v1, v2), p, du, dv);
          gp_Vec n = du.Crossed(dv);
          if (n.Magnitude() > 1e-9) L = gp_Lin(p.Translated(gp_Vec(n).Normalized() * r.uniform(-2, 2)), gp_Dir(n));
        } catch (Standard_Failure &) {
        }
      }
      double tol = (r.next() % 2) ? 1e-7 : 1e-4;
      std::string q = "{\"l\":" + arr({L.Location().X(), L.Location().Y(), L.Location().Z(), L.Direction().X(),
                                       L.Direction().Y(), L.Direction().Z(), tol}) + ",\"c\":[";
      BRepClass3d_SolidPassiveClassifier pc;
      pc.Reset(L, 0, tol);
      int nc = 0;
      for (TopExp_Explorer ex(S, TopAbs_FACE); ex.More(); ex.Next()) {
        const TopoDS_Face &f = TopoDS::Face(ex.Current());
        std::string c;
        try {
          pc.Compare(f, f.Orientation());
          const BRepClass3d_Intersector3d &I = pc.Intersector();
          V v{pc.HasIntersection() ? 1.0 : 0.0, pc.Parameter(), (double)state_code(pc.State()),
              (double)(pc.myFace.IsNull() ? 0 : faces.FindIndex(pc.myFace)), I.IsDone() ? 1.0 : 0.0,
              I.HasAPoint() ? 1.0 : 0.0};
          if (I.HasAPoint()) {
            v.push_back(I.UParameter());
            v.push_back(I.VParameter());
            v.push_back(I.WParameter());
            v.push_back((double)I.Transition());
            v.push_back((double)state_code(I.State()));
            v.push_back((double)faces.FindIndex(I.Face()));
          }
          c = arr(v);
        } catch (Standard_Failure &) {
          c = "\"err\"";
        }
        q += (nc++ ? "," : "") + c;
      }
      ps += (j ? ",\n" : "") + q + "]}";
    }
    ps += "]";
    out.case_("{\"name\":" + jstr(sh.name) + ",\"brep\":" + jstr(sh.text) + ",\"faces\":" + fs + ",\"edges\":" + es +
              ",\"passive\":" + ps + "}");
  }
  out.end();
  fprintf(stderr, "classify_lines: %d solids, %d face queries, %d edge queries\n", (int)shapes.size(), nfq, neq);
  return 0;
}
