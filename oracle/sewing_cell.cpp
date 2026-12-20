// NCollection_CellFilter<BRepBuilderAPI_VertexInspector> differential oracle.
// Tests exact matching of cell partitioning, box queries, inspection order (latest-added first, last dim outermost),
// negative coordinates, exact tolerance boundaries, and Reset().
//   make -C oracle bin/sewing_cell && oracle/bin/sewing_cell > goldens/sewing_cell.json
#include "oracle.hxx"
#include <BRepBuilderAPI_VertexInspector.hxx>
#include <NCollection_CellFilter.hxx>
#include <gp_XYZ.hxx>
#include <vector>

using oracle::Rng;

int main() {
  oracle::Out out;
  out.begin("sewing_cell");
  Rng r(0x5e31c1);

  for (int c = 0; c < 40; ++c) {
    double tol = (c % 4 == 0) ? 1e-6 : (c % 4 == 1 ? 1e-3 : (c % 4 == 2 ? 0.5 : 2.5));
    double scale = (c % 5 == 0) ? 1e-4 : (c % 5 == 1 ? 10.0 : (c % 5 == 2 ? 1e5 : 1.0));
    int npts = 10 + (int)(r.next() % 50);
    int nq = 15 + (int)(r.next() % 20);

    BRepBuilderAPI_VertexInspector ins(tol);
    NCollection_CellFilter<BRepBuilderAPI_VertexInspector> cf(tol);

    std::string ptsJson = "[";
    std::vector<gp_XYZ> pts;
    for (int i = 0; i < npts; ++i) {
      gp_XYZ p;
      if (i > 0 && r.next() % 3 == 0) {
        // Near a previous point (below, at, or above tolerance).
        gp_XYZ b = pts[r.next() % pts.size()];
        double k = (r.next() % 4 == 0) ? 1.0 : r.uniform(-1.5, 1.5);
        p = gp_XYZ(b.X() + k * tol, b.Y() + r.uniform(-1.2, 1.2) * tol, b.Z() + r.uniform(-1.2, 1.2) * tol);
      } else {
        p = gp_XYZ(r.uniform(-scale, scale), r.uniform(-scale, scale), r.uniform(-scale, scale));
      }
      pts.push_back(p);
      ins.Add(p);
      cf.Add(i + 1, p);
      if (i) ptsJson += ",";
      ptsJson += oracle::arr({p.X(), p.Y(), p.Z()});
    }
    ptsJson += "]";

    std::string qsJson = "[";
    for (int j = 0; j < nq; ++j) {
      gp_XYZ q;
      if (j < npts && r.next() % 2 == 0) {
        gp_XYZ b = pts[r.next() % pts.size()];
        double k = (r.next() % 5 == 0) ? 1.0 : r.uniform(-1.1, 1.1);
        q = gp_XYZ(b.X() + k * tol, b.Y() + r.uniform(-1.1, 1.1) * tol, b.Z() + r.uniform(-1.1, 1.1) * tol);
      } else {
        q = gp_XYZ(r.uniform(-scale, scale), r.uniform(-scale, scale), r.uniform(-scale, scale));
      }
      gp_XYZ pmin = ins.Shift(q, -tol);
      gp_XYZ pmax = ins.Shift(q, tol);
      ins.ClearResList();
      ins.SetCurrent(q);
      cf.Inspect(pmin, pmax, ins);
      std::string res = "[";
      int k = 0;
      for (NCollection_List<int>::Iterator it(ins.ResInd()); it.More(); it.Next(), ++k) {
        if (k) res += ",";
        res += std::to_string(it.Value());
      }
      res += "]";
      if (j) qsJson += ",";
      qsJson += "{\"q\":" + oracle::arr({q.X(), q.Y(), q.Z()}) + ",\"r\":" + res + "}";
    }
    qsJson += "]";

    out.case_("{\"tol\":" + oracle::num(tol) + ",\"pts\":" + ptsJson + ",\"qs\":" + qsJson + "}");
  }

  out.end();
  return 0;
}
