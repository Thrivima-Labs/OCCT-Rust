// BRepBuilderAPI_Sewing on primitive solids split into faces (each face copied on its own: new vertices and edges),
// then disturbed: faces moved by gaps below, at and above the sewing tolerance (as new geometry or as a location),
// shuffled, reversed, duplicated (same TShape twice, or a copy), dropped (free edges). Solids: box, wedge,
// cylinders and cones (whole, partial, apex), spheres (poles: degenerated edges), tori, prisms of polygons,
// circles and B-splines, revolutions of profiles, NurbsConvert'ed solids (B-spline faces). Each case runs 3 to 5
// option sets (tolerance, non-manifold, cutting, analysis, sewing, face mode, same-parameter mode, min/max
// tolerance). Output format: oracle/sewing_common.hxx.
//   make -C oracle bin/sewing && oracle/bin/sewing > goldens/sewing.json
#include "sewing_common.hxx"
#include <BRepBuilderAPI_MakeWire.hxx>
#include <GC_MakeCircle.hxx>
#include <GeomAPI_PointsToBSpline.hxx>

using namespace sw;

static TopoDS_Shape polygonFace(Rng &r, double size) {
  int n = 3 + (int)(r.next() % 4);
  BRepBuilderAPI_MakePolygon mp;
  for (int i = 0; i < n; ++i) {
    double a = 2 * M_PI * i / n + r.uniform(-0.2, 0.2);
    double rr = size * r.uniform(0.6, 1.0);
    mp.Add(gp_Pnt(rr * cos(a), rr * sin(a), 0));
  }
  mp.Close();
  return BRepBuilderAPI_MakeFace(mp.Wire(), true).Shape();
}

static TopoDS_Shape splineFace(Rng &r, double size) {
  int n = 5 + (int)(r.next() % 4);
  NCollection_Array1<gp_Pnt> p(1, n + 1);
  for (int i = 1; i <= n; ++i) {
    double a = 2 * M_PI * (i - 1) / n;
    double rr = size * r.uniform(0.7, 1.0);
    p(i) = gp_Pnt(rr * cos(a), rr * sin(a), 0);
  }
  p(n + 1) = p(1);
  GeomAPI_PointsToBSpline ap(p, 3, 3, GeomAbs_C2, 1e-6);
  TopoDS_Edge e = BRepBuilderAPI_MakeEdge(ap.Curve()).Edge();
  return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e).Wire(), true).Shape();
}

/// A profile in the XZ plane (x > 0), as a closed polygon face, for revolutions.
static TopoDS_Shape profile(Rng &r, double size) {
  BRepBuilderAPI_MakePolygon mp;
  double x0 = size * r.uniform(0.2, 1.0), x1 = x0 + size * r.uniform(0.2, 1.0);
  double z1 = size * r.uniform(0.3, 1.5);
  mp.Add(gp_Pnt(x0, 0, 0));
  mp.Add(gp_Pnt(x1, 0, 0));
  mp.Add(gp_Pnt(x1 * r.uniform(0.8, 1.2), 0, z1));
  if (r.next() % 2) mp.Add(gp_Pnt(x0 * r.uniform(0.8, 1.2), 0, z1 * r.uniform(0.9, 1.3)));
  mp.Close();
  return BRepBuilderAPI_MakeFace(mp.Wire(), true).Shape();
}

static TopoDS_Shape base(Rng &r, int kind) {
  double s = r.uniform(1, 20);
  gp_Ax2 ax = axes(r);
  switch (kind) {
    case 0: return BRepPrimAPI_MakeBox(ax, s, s * r.uniform(0.3, 2), s * r.uniform(0.3, 2)).Shape();
    case 1: return BRepPrimAPI_MakeWedge(ax, s, s * r.uniform(0.3, 2), s * r.uniform(0.3, 2), s * r.uniform(0, 0.8)).Shape();
    case 2: return BRepPrimAPI_MakeCylinder(ax, s * r.uniform(0.2, 1), s).Shape();
    case 3: return BRepPrimAPI_MakeCylinder(ax, s * r.uniform(0.2, 1), s, r.uniform(0.5, 6)).Shape();
    case 4: return BRepPrimAPI_MakeCone(ax, s * r.uniform(0.2, 1), 0, s).Shape();
    case 5: return BRepPrimAPI_MakeCone(ax, s * r.uniform(0.2, 1), s * r.uniform(0.1, 0.5), s, r.next() % 2 ? 2 * M_PI : r.uniform(0.5, 6)).Shape();
    case 6: return BRepPrimAPI_MakeSphere(ax, s).Shape();
    case 7: return BRepPrimAPI_MakeSphere(ax, s, r.uniform(-1.5, 0), r.uniform(0.1, 1.5), r.uniform(0.5, 6)).Shape();
    case 8: return BRepPrimAPI_MakeTorus(ax, s, s * r.uniform(0.1, 0.6), r.next() % 2 ? 2 * M_PI : r.uniform(0.5, 6)).Shape();
    case 9: return BRepPrimAPI_MakePrism(polygonFace(r, s).Moved(TopLoc_Location(rigid(r))), gp_Vec(bdir(r)) * s).Shape();
    case 10: return BRepPrimAPI_MakePrism(splineFace(r, s), gp_Vec(0, 0, s * r.uniform(0.3, 2))).Shape();
    case 11: return BRepPrimAPI_MakeRevol(profile(r, s), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), r.next() % 2 ? 2 * M_PI : r.uniform(0.5, 6)).Shape();
    default: {
      // NurbsConvert of one of the above: B-spline faces and pcurves.
      int k = (int)(r.next() % 9);
      return BRepBuilderAPI_NurbsConvert(base(r, k)).Shape();
    }
  }
}

int main() {
  oracle::Out out;
  out.begin("sewing");
  Rng r(0x5e3100);
  static const double tols[] = {1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1};
  static const double gapk[] = {0, 0, 0, 0.3, 0.5, 0.9, 0.99, 1.01, 1.5, 3};
  const int nCases = 230;
  for (int c = 0; c < nCases; ++c) {
    int kind = c % 13;
    TopoDS_Shape S;
    try {
      S = base(r, kind);
    } catch (const Standard_Failure &) {
      continue;
    }
    if (S.IsNull()) continue;
    double tol = tols[r.next() % 6];
    std::vector<TopoDS_Shape> faces = explode(S);
    // Disturb.
    int mode = (int)(r.next() % 8);
    std::vector<TopoDS_Shape> kids;
    for (size_t i = 0; i < faces.size(); ++i) {
      TopoDS_Shape f = faces[i];
      double k = gapk[r.next() % 10];
      if (k > 0) f = shift(f, gp_Vec(bdir(r)) * (k * tol), r.next() % 4 == 0);
      if (mode == 1 && r.next() % 3 == 0) f.Reverse();
      kids.push_back(f);
    }
    if (mode == 2 && kids.size() > 2) kids.erase(kids.begin() + (long)(r.next() % kids.size()));  // free edges
    if (mode == 3) kids.push_back(kids[r.next() % kids.size()]);                                   // same TShape twice
    if (mode == 4) kids.push_back(lone(kids[r.next() % kids.size()]));                             // a copy: multiple edges
    if (mode == 5) {
      // The solid itself (already sewn) among loose faces.
      kids.push_back(S);
    }
    if (r.next() % 2) shuffle(r, kids);
    std::string in = compoundText(kids);
    int n = (int)kids.size();
    std::string ops;
    int nops = 3 + (int)(r.next() % 3);
    for (int o = 0; o < nops; ++o) {
      Op op;
      op.tol = o == 0 ? tol : tols[r.next() % 6];
      op.adds = iota(n);
      switch (o) {
        case 0: break;
        case 1: op.nonmanifold = true; break;
        case 2: {
          int v = (int)(r.next() % 8);
          if (v == 0) op.cutting = false;
          if (v == 1) op.analysis = false;
          if (v == 2) op.sewing = false;
          if (v == 3) op.sameParMode = false;
          if (v == 4) op.faceMode = false;
          if (v == 5) op.maxTol = op.tol * r.uniform(0.5, 3);
          if (v == 6) op.minTol = op.tol * r.uniform(0.01, 0.5);
          if (v == 7) op.localTolMode = true;
          break;
        }
        default: {
          op.nonmanifold = r.next() % 2;
          op.cutting = r.next() % 3 != 0;
          if (r.next() % 2) shuffle(r, op.adds);
          if (r.next() % 3 == 0 && n > 1) op.adds.erase(op.adds.begin());
          break;
        }
      }
      ops += (o ? ",\n" : "") + run(in, op);
    }
    out.case_("{\"k\":" + std::to_string(kind) + ",\"m\":" + std::to_string(mode) + ",\"in\":" + jstr(in) + ",\"ops\":[" + ops + "]}");
  }
  out.end();
  return 0;
}
