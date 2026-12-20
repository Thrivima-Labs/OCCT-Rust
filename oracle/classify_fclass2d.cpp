// Golden data for occt-classify: BRepTopAdaptor_FClass2d (sampled boundary polygons, CSLib_Class2d) on the faces of
// classify_common.hxx (solids, plates with holes, data/occ faces).
//
// Per face and UV tolerance: the constructor's state (TabOrien, Umin/Umax/Vmin/Vmax, U1/U2/V1/V2) or its throw,
// PerformInfinitePoint, then per point: Perform(P, true), Perform(P, false), TestOnRestriction(P, tol, true/false)
// and every CSLib_Class2d's SiDans / SiDans_OnMode answer.
#include "classify_common.hxx"
#include <Geom2d_Curve.hxx>
#include <NCollection_Sequence.hxx>
#include <NCollection_Array1.hxx>
// The constructor's tables are private: opened for the oracle only (standard headers are already in).
#define private public
#include <BRepTopAdaptor_FClass2d.hxx>
#include <CSLib_Class2d.hxx>
#undef private

using namespace cls;

int main() {
  Rng r(0xF1A552D0ULL);
  oracle::Out out;
  out.begin("classify_fclass2d");

  std::vector<Named> shapes = solids(r, 2);
  for (auto &p : plates(r, 10)) shapes.push_back(p);
  for (auto &p : data_faces("face.brep", 1, 1)) shapes.push_back(p);
  for (auto &p : data_faces("face2.brep", 1, 1)) shapes.push_back(p);
  for (auto &p : data_faces("bottle.brep", 12, 3)) shapes.push_back(p);
  for (auto &p : data_faces("mal_ecrou.brep", 10, 1)) shapes.push_back(p);
  for (auto &p : data_faces("Pump_TopCover.brep", 10, 7)) shapes.push_back(p);

  const double toluvs[] = {1e-7, 1e-9, 1e-4, 0.01, 5.0};
  const double tols[] = {1e-7, 1e-9, 1e-4, 0.05};
  const double offs[] = {1e-12, 1e-9, 5e-8, 1e-7, 1.5e-7, 1e-6, 1e-4, 1e-3};
  int nface = 0, nerr = 0;
  for (const Named &sh : shapes) {
    TopTools_IndexedMapOfShape faces;
    TopExp::MapShapes(sh.shape, TopAbs_FACE, faces);
    for (int fi = 1; fi <= faces.Extent(); ++fi) {
      Named nf = named(sh.name + "/" + std::to_string(fi), faces(fi));
      TopoDS_Face face = TopoDS::Face(nf.shape);
      double u1, u2, v1, v2;
      try {
        BRepTools::UVBounds(face, u1, u2, v1, v2);
      } catch (Standard_Failure &) {
        continue;
      }
      if (!(std::isfinite(u1) && std::isfinite(u2) && std::isfinite(v1) && std::isfinite(v2))) continue;
      std::vector<V> pts;
      for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
        double f, l;
        occ::handle<Geom2d_Curve> c = BRep_Tool::CurveOnSurface(TopoDS::Edge(ex.Current()), face, f, l);
        if (c.IsNull() || Precision::IsInfinite(f) || Precision::IsInfinite(l)) continue;
        double ts[3] = {f, 0.5 * (f + l), r.uniform(f, l)};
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
          }
        }
      }
      for (int k = 0; k < 3; ++k) {
        double t = r.uniform(0, 1);
        pts.push_back({u1, v1 + t * (v2 - v1)});
        pts.push_back({u2, v1 + t * (v2 - v1)});
        pts.push_back({u1 + t * (u2 - u1), v1});
      }
      double du = (u2 - u1) * 0.1, dv = (v2 - v1) * 0.1;
      for (int k = 0; k < 20; ++k) pts.push_back({r.uniform(u1 - du, u2 + du), r.uniform(v1 - dv, v2 + dv)});
      // Periodic shifts: the same points one period away (recadrage).
      for (int k = 0; k < 6; ++k) {
        V p = pts[(k * 5) % pts.size()];
        pts.push_back({p[0] + ((k % 2) ? 2 * M_PI : -2 * M_PI), p[1] + ((k % 3 == 0) ? 2 * M_PI : 0.0)});
      }

      double toluv = toluvs[r.next() % 5];
      std::string s = "{\"name\":" + jstr(nf.name) + ",\"brep\":" + jstr(nf.text) + ",\"toluv\":" + num(toluv);
      try {
        BRepTopAdaptor_FClass2d fc(face, toluv);
        V orien;
        for (int i = 1; i <= fc.TabOrien.Length(); ++i) orien.push_back(fc.TabOrien(i));
        s += ",\"orien\":" + arr(orien) + ",\"bounds\":" + arr({fc.Umin, fc.Umax, fc.Vmin, fc.Vmax}) +
             ",\"uv12\":" + arr({fc.U1, fc.U2, fc.V1, fc.V2});
        try {
          s += ",\"inf\":" + std::to_string(state_code(fc.PerformInfinitePoint()));
        } catch (Standard_Failure &) {
          s += ",\"inf\":-1";
        }
        std::string ps = "[";
        for (size_t i = 0; i < pts.size(); ++i) {
          const V &p = pts[i];
          gp_Pnt2d P(p[0], p[1]);
          double tol = tols[r.next() % 4];
          V res;
          auto st = [&](auto f) {
            try {
              res.push_back(state_code(f()));
            } catch (Standard_Failure &) {
              res.push_back(-1);
            }
          };
          st([&] { return fc.Perform(P, true); });
          st([&] { return fc.Perform(P, false); });
          st([&] { return fc.TestOnRestriction(P, tol, true); });
          st([&] { return fc.TestOnRestriction(P, tol, false); });
          V cl;
          for (int n = 1; n <= fc.TabClass.Length(); ++n) {
            cl.push_back((double)fc.TabClass(n).SiDans(P));
            cl.push_back((double)fc.TabClass(n).SiDans_OnMode(P, tol));
          }
          ps += std::string(i ? ",\n" : "") + "{\"p\":" + arr(p) + ",\"t\":" + num(tol) + ",\"s\":" + arr(res) +
                ",\"c\":" + arr(cl) + "}";
        }
        s += ",\"pts\":" + ps + "]";
      } catch (Standard_Failure &e) {
        s += ",\"err\":" + jstr(e.GetMessageString());
        ++nerr;
      }
      out.case_(s + "}");
      ++nface;
    }
  }
  out.end();
  fprintf(stderr, "classify_fclass2d: %d faces, %d constructor errors\n", nface, nerr);
  return 0;
}
