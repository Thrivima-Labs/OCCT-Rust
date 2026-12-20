// BRepLib_MakeFace (BRepBuilderAPI_MakeFace forwards to it): faces bounded by iso lines between parameters on
// every surface kind (planes, cylinders, cones through the apex, spheres to the poles, tori, B-spline and Bezier
// surfaces, extrusions, revolutions, rectangular trimmed surfaces, offset surfaces) with parameters in range,
// swapped, out of range, shifted by periods, infinite, and degeneracy tolerances 1e-7..1 (degenerated edges,
// seams, shared vertices); whole surfaces (Bound = true); plane + wire with and without Inside (CheckInside
// reverses clockwise wires); a face copied with more wires. Case: {"in": compound [face carrying the surface,
// wires...], "ops": [...]} (brepb_common.hxx).
#include "brepb_common.hxx"
#include <BRepLib_MakeFace.hxx>
#include <ElSLib.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <GC_MakeArcOfCircle.hxx>

using namespace bb;

static occ::handle<Geom_Surface> surf(Rng &r, int kind) {
  switch (kind) {
    case 0: return new Geom_Plane(gp_Pln(bax3(r)));
    case 1: return new Geom_CylindricalSurface(gp_Cylinder(bax3(r), len(r)));
    case 2: return new Geom_ConicalSurface(gp_Cone(bax3(r), r.uniform(0.1, 1.4), len(r)));
    case 3: return new Geom_SphericalSurface(gp_Sphere(bax3(r), len(r)));
    case 4: { double R = len(r) + 1; return new Geom_ToroidalSurface(gp_Torus(bax3(r), R, R * r.uniform(0.05, 0.9))); }
    case 5: return bsurf(r);
    case 6: { // Bezier
      int nu = 2 + (int)(r.next() % 3), nv = 2 + (int)(r.next() % 3);
      NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
      bool collapse = r.next() % 3 == 0; // a row of equal poles: a degenerated side
      gp_Pnt apex(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5));
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j)
          p(i, j) = collapse && i == 1 ? apex : gp_Pnt(i * 2 + r.uniform(-0.5, 0.5), j * 2 + r.uniform(-0.5, 0.5), r.uniform(-1, 1));
      return new Geom_BezierSurface(p);
    }
    case 7: case 8: {
      TopExp_Explorer ex(face(r, kind == 7 ? 6 : 7), TopAbs_FACE);
      return BRep_Tool::Surface(TopoDS::Face(ex.Current()));
    }
    case 9: {
      occ::handle<Geom_Surface> b = surf(r, (int)(r.next() % 6));
      double u1, u2, v1, v2; b->Bounds(u1, u2, v1, v2);
      if (Precision::IsInfinite(u1)) u1 = -10; if (Precision::IsInfinite(u2)) u2 = 10;
      if (Precision::IsInfinite(v1)) v1 = -10; if (Precision::IsInfinite(v2)) v2 = 10;
      double a = r.uniform(u1, u2), c = r.uniform(v1, v2);
      try { return new Geom_RectangularTrimmedSurface(b, a, a + r.uniform(0.1, u2 - a + 0.2), c, c + r.uniform(0.1, v2 - c + 0.2)); }
      catch (const Standard_Failure &) { return b; }
    }
    default: return new Geom_OffsetSurface(surf(r, 1 + (int)(r.next() % 3)), r.uniform(0.1, 1));
  }
}

int main() {
  oracle::Out out;
  out.begin("brepb_face");
  Rng r(0xb5eb4f);
  long nops = 0, ndone = 0, nthrown = 0;
  for (int ci = 0; ci < 400; ++ci) {
    int kind = (int)(r.next() % 11);
    bool planeCase = ci % 4 == 3;
    if (planeCase) kind = 0;
    occ::handle<Geom_Surface> S0;
    try { S0 = surf(r, kind); } catch (const Standard_Failure &) { --ci; continue; }
    BRep_Builder B;
    TopoDS_Face F0;
    B.MakeFace(F0, S0, 1e-7);
    std::vector<TopoDS_Shape> in{F0};
    if (planeCase) { // wires on the plane: polygons both ways, a circle, a hole inside the first
      for (int k = 0; k < 3; ++k) {
        int n = 3 + (int)(r.next() % 4);
        double cu = r.uniform(-5, 5), cv = r.uniform(-5, 5), rad = r.uniform(0.5, 4) / (k == 2 ? 4 : 1);
        if (k == 2) { cu = 0; cv = 0; }
        bool cw = r.next() % 2;
        BRepLib_MakePolygon mp;
        if (r.next() % 4 == 0) {
          gp_Pln pl = occ::down_cast<Geom_Plane>(S0)->Pln();
          gp_Ax2 ax(ElSLib::Value(cu, cv, pl), pl.Axis().Direction());
          if (cw) ax.SetDirection(ax.Direction().Reversed());
          BRepLib_MakeEdge me(new Geom_Circle(ax, rad));
          in.push_back(BRepLib_MakeWire(me.Edge()).Wire());
          continue;
        }
        for (int j = 0; j < n; ++j) {
          double a = 2 * M_PI * j / n * (cw ? -1 : 1);
          mp.Add(S0->Value(cu + rad * std::cos(a), cv + rad * std::sin(a)));
        }
        mp.Close();
        in.push_back(mp.Wire());
      }
    }
    Inputs I(in);
    TopoDS_Face FR = TopoDS::Face(I.items[0]);
    occ::handle<Geom_Surface> S = BRep_Tool::Surface(FR);
    double u1, u2, v1, v2;
    S->Bounds(u1, u2, v1, v2);
    double fu1 = Precision::IsInfinite(u1) ? -r.uniform(1, 20) : u1, fu2 = Precision::IsInfinite(u2) ? r.uniform(1, 20) : u2;
    double fv1 = Precision::IsInfinite(v1) ? -r.uniform(1, 20) : v1, fv2 = Precision::IsInfinite(v2) ? r.uniform(1, 20) : v2;
    if (kind == 2 && r.next() % 2) { // through the apex
      occ::handle<Geom_ConicalSurface> c = occ::down_cast<Geom_ConicalSurface>(S);
      fv1 = -c->RefRadius() / std::sin(c->SemiAngle());
    }
    auto par = [&](double lo, double hi, double inf, bool periodic, double period) {
      double t = r.uniform(lo, hi);
      switch (r.next() % 10) {
        case 0: return lo;
        case 1: return hi;
        case 2: return lo - (r.next() % 2 ? 1e-10 : r.uniform(0.01, 2));
        case 3: return hi + (r.next() % 2 ? 1e-10 : r.uniform(0.01, 2));
        case 4: return periodic ? t + period * (double)((int)(r.next() % 5) - 2) : t;
        case 5: return Precision::IsInfinite(inf) ? inf : t;
        default: return t;
      }
    };
    Ops ops;
    auto faceRes = [](BRepLib_MakeFace &mf) {
      return std::make_pair((int)mf.Error(), mf.IsDone() ? mf.Shape() : TopoDS_Shape());
    };
    static const double tols[] = {1e-7, 1e-7, 1e-3, 1e-1, 1};
    if (!planeCase) {
      double td = tols[r.next() % 5];
      ops.op("s", {td}, [&] { BRepLib_MakeFace mf(S, td); return faceRes(mf); });
      for (int k = 0; k < 10; ++k) {
        double a = k < 2 ? fu1 : par(fu1, fu2, k % 2 ? u1 : u2, S->IsUPeriodic(), S->IsUPeriodic() ? S->UPeriod() : 0);
        double b = k < 2 ? fu2 : par(fu1, fu2, k % 2 ? u2 : u1, S->IsUPeriodic(), S->IsUPeriodic() ? S->UPeriod() : 0);
        double c = k < 2 ? fv1 : par(fv1, fv2, k % 2 ? v1 : v2, S->IsVPeriodic(), S->IsVPeriodic() ? S->VPeriod() : 0);
        double d = k < 2 ? fv2 : par(fv1, fv2, k % 2 ? v2 : v1, S->IsVPeriodic(), S->IsVPeriodic() ? S->VPeriod() : 0);
        if (k == 1) { a = u1; b = u2; c = v1; d = v2; }
        double tol = tols[r.next() % 5];
        ops.op("sb", {a, b, c, d, tol}, [&] { BRepLib_MakeFace mf(S, a, b, c, d, tol); return faceRes(mf); });
      }
    } else {
      int nw = (int)I.items.size() - 1;
      for (int k = 1; k <= nw; ++k)
        for (int inside = 0; inside < 2; ++inside) {
          TopoDS_Wire W = TopoDS::Wire(I.items[k]);
          if (r.next() % 4 == 0) W.Reverse();
          bool rev = W.Orientation() == TopAbs_REVERSED;
          ops.op("sw", {(double)k, (double)inside, (double)rev}, [&] {
            BRepLib_MakeFace mf(S, W, inside != 0);
            return faceRes(mf);
          });
        }
      ops.op("fw", {1, 3}, [&] {
        BRepLib_MakeFace mf0(S, TopoDS::Wire(I.items[1]), true);
        BRepLib_MakeFace mf(mf0.Face(), TopoDS::Wire(I.items[3]));
        return faceRes(mf);
      });
      ops.op("f", {}, [&] {
        BRepLib_MakeFace mf(FR);
        return faceRes(mf);
      });
    }
    out.case_("{\"kind\":" + std::to_string(kind) + ",\"in\":" + jstr(I.brep) + ",\"ops\":[\n" + ops.s + "]}");
    nops += ops.n; ndone += ops.done; nthrown += ops.thrown;
  }
  out.end();
  std::fprintf(stderr, "brepb_face: %ld ops, %ld done, %ld threw\n", nops, ndone, nthrown);
}
