// Oracle for OCCT 8.0.2 ShapeUpgrade tools:
//   - ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve (3D & 2D)
//   - ShapeUpgrade_Tool
//   - ShapeUpgrade_SplitCurve3dContinuity / SplitCurve2dContinuity
//   - ShapeUpgrade_SplitSurfaceAngle / SplitSurfaceContinuity
//   - ShapeUpgrade_ShapeDivideClosed / ShapeDivideAngle / ShapeDivideContinuity
//   - ShapeUpgrade_RemoveInternalWires
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Precision.hxx>
#include <ShapeExtend_Status.hxx>
#include <ShapeUpgrade.hxx>
#include <ShapeUpgrade_RemoveInternalWires.hxx>
#include <ShapeUpgrade_ShapeDivideAngle.hxx>
#include <ShapeUpgrade_ShapeDivideClosed.hxx>
#include <ShapeUpgrade_ShapeDivideContinuity.hxx>
#include <ShapeUpgrade_SplitCurve2dContinuity.hxx>
#include <ShapeUpgrade_SplitCurve3dContinuity.hxx>
#include <ShapeUpgrade_SplitSurfaceAngle.hxx>
#include <ShapeUpgrade_SplitSurfaceContinuity.hxx>
#include <ShapeUpgrade_Tool.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <sstream>
#include <string>

static int countSub(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static double shapeArea(const TopoDS_Shape& s) {
  GProp_GProps p;
  BRepGProp::SurfaceProperties(s, p);
  return p.Mass();
}

static occ::handle<Geom_BSplineCurve> makeC0Curve3d() {
  NCollection_Array1<gp_Pnt> poles(1, 7);
  poles(1) = gp_Pnt(0, 0, 0);
  poles(2) = gp_Pnt(1, 2, 0);
  poles(3) = gp_Pnt(2, 0, 0);
  poles(4) = gp_Pnt(3, 0, 1);
  poles(5) = gp_Pnt(4, 2, 1);
  poles(6) = gp_Pnt(5, 0, 1);
  poles(7) = gp_Pnt(6, 1, 0);
  NCollection_Array1<double> knots(1, 3);
  knots(1) = 0.0; knots(2) = 1.0; knots(3) = 2.0;
  NCollection_Array1<int> mults(1, 3);
  mults(1) = 4; mults(2) = 3; mults(3) = 4;
  return new Geom_BSplineCurve(poles, knots, mults, 3);
}

static occ::handle<Geom2d_BSplineCurve> makeC0Curve2d() {
  NCollection_Array1<gp_Pnt2d> poles(1, 7);
  poles(1) = gp_Pnt2d(0, 0);
  poles(2) = gp_Pnt2d(1, 2);
  poles(3) = gp_Pnt2d(2, 0);
  poles(4) = gp_Pnt2d(3, 1);
  poles(5) = gp_Pnt2d(4, 2);
  poles(6) = gp_Pnt2d(5, 0);
  poles(7) = gp_Pnt2d(6, 1);
  NCollection_Array1<double> knots(1, 3);
  knots(1) = 0.0; knots(2) = 1.0; knots(3) = 2.0;
  NCollection_Array1<int> mults(1, 3);
  mults(1) = 4; mults(2) = 3; mults(3) = 4;
  return new Geom2d_BSplineCurve(poles, knots, mults, 3);
}

static occ::handle<Geom_BSplineCurve> makeC1Curve3d() {
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = gp_Pnt(0, 0, 0);
  poles(2) = gp_Pnt(1, 2, 0);
  poles(3) = gp_Pnt(2, 2, 1);
  poles(4) = gp_Pnt(3, 0, 0);
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0.0; knots(2) = 1.0;
  NCollection_Array1<int> mults(1, 2);
  mults(1) = 4; mults(2) = 4;
  return new Geom_BSplineCurve(poles, knots, mults, 3);
}

static occ::handle<Geom_BSplineSurface> makeC0BSplineSurf() {
  NCollection_Array2<gp_Pnt> poles(1, 5, 1, 2);
  for (int v = 1; v <= 2; ++v) {
    double y = (v - 1) * 5.0;
    poles(1, v) = gp_Pnt(0, y, 0);
    poles(2, v) = gp_Pnt(1, y, 2);
    poles(3, v) = gp_Pnt(2, y, 0);
    poles(4, v) = gp_Pnt(3, y, 2);
    poles(5, v) = gp_Pnt(4, y, 0);
  }
  NCollection_Array1<double> uknots(1, 3), vknots(1, 2);
  uknots(1) = 0.0; uknots(2) = 0.5; uknots(3) = 1.0;
  vknots(1) = 0.0; vknots(2) = 1.0;
  NCollection_Array1<int> umults(1, 3), vmults(1, 2);
  umults(1) = 3; umults(2) = 2; umults(3) = 3;
  vmults(1) = 2; vmults(2) = 2;
  return new Geom_BSplineSurface(poles, uknots, vknots, umults, vmults, 2, 1);
}

static TopoDS_Shape makePlateWithHoles() {
  gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  TopoDS_Wire outer = BRepBuilderAPI_MakeWire(
    BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(100, 0, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 0), gp_Pnt(100, 100, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(100, 100, 0), gp_Pnt(0, 100, 0)),
    BRepBuilderAPI_MakeEdge(gp_Pnt(0, 100, 0), gp_Pnt(0, 0, 0))).Wire();
  BRepBuilderAPI_MakeFace mf(pln, outer);
  // Three holes with radii 1.0 (area ~3.14), 3.0 (area ~28.27), 8.0 (area ~201.06)
  double radii[3] = {1.0, 3.0, 8.0};
  double cx[3] = {20.0, 50.0, 75.0};
  for (int i = 0; i < 3; ++i) {
    gp_Circ c(gp_Ax2(gp_Pnt(cx[i], 50.0, 0.0), gp_Dir(0, 0, 1)), radii[i]);
    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(c).Edge();
    TopoDS_Wire w = BRepBuilderAPI_MakeWire(e).Wire();
    w.Reverse();
    mf.Add(w);
  }
  return mf.Shape();
}

static void emitDivideClosed(oracle::Out& out, const std::string& name, const TopoDS_Shape& s, int nSplit) {
  ShapeUpgrade_ShapeDivideClosed div(s);
  div.SetNbSplitPoints(nSplit);
  bool ok = div.Perform();
  TopoDS_Shape res = div.Result();
  std::ostringstream os;
  os << "{\"op\":\"divide_closed\",\"name\":" << oracle::str(name)
     << ",\"n_split\":" << nSplit
     << ",\"ok\":" << (ok ? "true" : "false")
     << ",\"in_f\":" << countSub(s, TopAbs_FACE)
     << ",\"out_f\":" << countSub(res, TopAbs_FACE)
     << ",\"out_e\":" << countSub(res, TopAbs_EDGE)
     << ",\"out_v\":" << countSub(res, TopAbs_VERTEX)
     << ",\"out_area\":" << oracle::num(shapeArea(res)) << "}";
  out.case_(os.str());
}

static void emitDivideAngle(oracle::Out& out, const std::string& name, const TopoDS_Shape& s, double maxAng) {
  ShapeUpgrade_ShapeDivideAngle div(maxAng, s);
  bool ok = div.Perform();
  TopoDS_Shape res = div.Result();
  std::ostringstream os;
  os << "{\"op\":\"divide_angle\",\"name\":" << oracle::str(name)
     << ",\"max_ang\":" << oracle::num(maxAng)
     << ",\"ok\":" << (ok ? "true" : "false")
     << ",\"in_f\":" << countSub(s, TopAbs_FACE)
     << ",\"out_f\":" << countSub(res, TopAbs_FACE)
     << ",\"out_e\":" << countSub(res, TopAbs_EDGE)
     << ",\"out_v\":" << countSub(res, TopAbs_VERTEX)
     << ",\"out_area\":" << oracle::num(shapeArea(res)) << "}";
  out.case_(os.str());
}

int main() {
  oracle::Out out;
  out.begin("shapeupgrade_tools");

  // 1. ShapeUpgrade_Tool
  {
    occ::handle<ShapeUpgrade_Tool> t = new ShapeUpgrade_Tool();
    double d_prec = t->Precision(), d_min = t->MinTolerance(), d_max = t->MaxTolerance();
    t->SetPrecision(2.0);
    std::ostringstream os;
    os << "{\"op\":\"tool\",\"d_prec\":" << oracle::num(d_prec)
       << ",\"d_min\":" << oracle::num(d_min)
       << ",\"d_max\":" << oracle::num(d_max)
       << ",\"after_max\":" << oracle::num(t->MaxTolerance())
       << ",\"limit_low\":" << oracle::num(t->LimitTolerance(1e-9))
       << ",\"limit_high\":" << oracle::num(t->LimitTolerance(100.0)) << "}";
    out.case_(os.str());
  }

  // 2. C0BSplineToSequenceOfC1BSplineCurve 3D & 2D
  {
    occ::handle<Geom_BSplineCurve> c0 = makeC0Curve3d();
    occ::handle<NCollection_HSequence<occ::handle<Geom_BoundedCurve>>> seq;
    bool ok = ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve(c0, seq);
    int len = ok ? seq->Length() : 0;
    std::ostringstream os;
    os << "{\"op\":\"c0_to_c1_3d\",\"ok\":" << (ok ? "true" : "false") << ",\"len\":" << len << ",\"mids\":[";
    for (int i = 1; i <= len; ++i) {
      if (i > 1) os << ",";
      auto b = seq->Value(i);
      gp_Pnt p = b->Value(0.5 * (b->FirstParameter() + b->LastParameter()));
      os << oracle::arr({p.X(), p.Y(), p.Z()});
    }
    os << "]}";
    out.case_(os.str());

    occ::handle<Geom_BSplineCurve> c1 = makeC1Curve3d();
    occ::handle<NCollection_HSequence<occ::handle<Geom_BoundedCurve>>> seq1;
    bool ok1 = ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve(c1, seq1);
    std::ostringstream os1;
    os1 << "{\"op\":\"c0_to_c1_3d_already_c1\",\"ok\":" << (ok1 ? "true" : "false") << "}";
    out.case_(os1.str());

    occ::handle<Geom2d_BSplineCurve> c0_2d = makeC0Curve2d();
    occ::handle<NCollection_HSequence<occ::handle<Geom2d_BoundedCurve>>> seq2d;
    bool ok2d = ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve(c0_2d, seq2d);
    int len2d = ok2d ? seq2d->Length() : 0;
    std::ostringstream os2;
    os2 << "{\"op\":\"c0_to_c1_2d\",\"ok\":" << (ok2d ? "true" : "false") << ",\"len\":" << len2d << ",\"mids\":[";
    for (int i = 1; i <= len2d; ++i) {
      if (i > 1) os2 << ",";
      auto b = seq2d->Value(i);
      gp_Pnt2d p = b->Value(0.5 * (b->FirstParameter() + b->LastParameter()));
      os2 << oracle::arr({p.X(), p.Y()});
    }
    os2 << "]}";
    out.case_(os2.str());
  }

  // 3. SplitCurve3dContinuity / SplitCurve2dContinuity
  {
    ShapeUpgrade_SplitCurve3dContinuity spc;
    spc.Init(makeC0Curve3d());
    spc.SetCriterion(GeomAbs_C1);
    spc.SetTolerance(1e-7);
    spc.Perform(true);
    std::vector<double> sv;
    for (int i = 1; i <= spc.SplitValues()->Length(); ++i) sv.push_back(spc.SplitValues()->Value(i));
    std::ostringstream os;
    os << "{\"op\":\"split_c3d_cont\",\"n_curves\":" << spc.GetCurves()->Length()
       << ",\"split_vals\":" << oracle::arr(sv)
       << ",\"done1\":" << (spc.Status(ShapeExtend_DONE1) ? "true" : "false") << "}";
    out.case_(os.str());

    ShapeUpgrade_SplitCurve2dContinuity spc2;
    spc2.Init(makeC0Curve2d());
    spc2.SetCriterion(GeomAbs_C1);
    spc2.SetTolerance(1e-7);
    spc2.Perform(true);
    std::vector<double> sv2;
    for (int i = 1; i <= spc2.SplitValues()->Length(); ++i) sv2.push_back(spc2.SplitValues()->Value(i));
    std::ostringstream os2;
    os2 << "{\"op\":\"split_c2d_cont\",\"n_curves\":" << spc2.GetCurves()->Length()
        << ",\"split_vals\":" << oracle::arr(sv2)
        << ",\"done1\":" << (spc2.Status(ShapeExtend_DONE1) ? "true" : "false") << "}";
    out.case_(os2.str());
  }

  // 4. SplitSurfaceAngle
  {
    occ::handle<Geom_Surface> surfs[4] = {
      new Geom_CylindricalSurface(gp_Ax3(), 5.0),
      new Geom_ConicalSurface(gp_Ax3(), 0.3, 5.0),
      new Geom_SphericalSurface(gp_Ax3(), 5.0),
      new Geom_ToroidalSurface(gp_Ax3(), 10.0, 2.0),
    };
    const char* names[4] = {"cyl", "cone", "sphere", "torus"};
    double angles[3] = {M_PI, M_PI / 2.0, M_PI / 3.0};
    for (int si = 0; si < 4; ++si) {
      for (int ai = 0; ai < 3; ++ai) {
        ShapeUpgrade_SplitSurfaceAngle ssa(angles[ai]);
        ssa.Init(surfs[si], 0.0, 2.0 * M_PI, 0.0, 1.0);
        ssa.Compute(true);
        std::vector<double> uv;
        for (int i = 1; i <= ssa.USplitValues()->Length(); ++i) uv.push_back(ssa.USplitValues()->Value(i));
        std::ostringstream os;
        os << "{\"op\":\"split_surf_angle\",\"surf\":" << oracle::str(names[si])
           << ",\"max_ang\":" << oracle::num(angles[ai])
           << ",\"u_splits\":" << oracle::arr(uv) << "}";
        out.case_(os.str());
      }
    }
  }

  // 5. SplitSurfaceContinuity on C0 B-spline surface
  {
    ShapeUpgrade_SplitSurfaceContinuity ssc;
    ssc.Init(makeC0BSplineSurf());
    ssc.SetCriterion(GeomAbs_C1);
    ssc.SetTolerance(1e-7);
    ssc.Compute(true);
    std::vector<double> uv, vv;
    for (int i = 1; i <= ssc.USplitValues()->Length(); ++i) uv.push_back(ssc.USplitValues()->Value(i));
    for (int i = 1; i <= ssc.VSplitValues()->Length(); ++i) vv.push_back(ssc.VSplitValues()->Value(i));
    std::ostringstream os;
    os << "{\"op\":\"split_surf_cont\",\"u_splits\":" << oracle::arr(uv)
       << ",\"v_splits\":" << oracle::arr(vv)
       << ",\"done1\":" << (ssc.Status(ShapeExtend_DONE1) ? "true" : "false") << "}";
    out.case_(os.str());
  }

  // 6. ShapeDivideClosed & ShapeDivideAngle on primitives
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(5.0, 10.0).Shape();
  TopoDS_Shape cone = BRepPrimAPI_MakeCone(5.0, 2.0, 10.0).Shape();
  TopoDS_Shape sphere = BRepPrimAPI_MakeSphere(5.0).Shape();
  TopoDS_Shape torus = BRepPrimAPI_MakeTorus(10.0, 2.0).Shape();

  emitDivideClosed(out, "cyl_1", cyl, 1);
  emitDivideClosed(out, "cone_1", cone, 1);
  emitDivideClosed(out, "sphere_1", sphere, 1);
  emitDivideClosed(out, "torus_1", torus, 1);

  emitDivideAngle(out, "cyl_pi", cyl, M_PI);
  emitDivideAngle(out, "cyl_pi2", cyl, M_PI / 2.0);
  emitDivideAngle(out, "cone_pi", cone, M_PI);
  emitDivideAngle(out, "sphere_pi2", sphere, M_PI / 2.0);
  emitDivideAngle(out, "torus_pi", torus, M_PI);

  // 7. ShapeDivideContinuity on C0 BSpline face
  {
    TopoDS_Face c0f = BRepBuilderAPI_MakeFace(makeC0BSplineSurf(), 1e-6).Face();
    ShapeUpgrade_ShapeDivideContinuity sdc(c0f);
    sdc.SetSurfaceCriterion(GeomAbs_C1);
    sdc.SetTolerance(1e-7);
    bool ok = sdc.Perform();
    TopoDS_Shape res = sdc.Result();
    std::ostringstream os;
    os << "{\"op\":\"divide_cont\",\"name\":\"c0_bspl_face\""
       << ",\"ok\":" << (ok ? "true" : "false")
       << ",\"in_f\":" << countSub(c0f, TopAbs_FACE)
       << ",\"out_f\":" << countSub(res, TopAbs_FACE)
       << ",\"out_e\":" << countSub(res, TopAbs_EDGE)
       << ",\"out_area\":" << oracle::num(shapeArea(res)) << "}";
    out.case_(os.str());
  }

  // 8. RemoveInternalWires on plate with 3 hole sizes
  {
    double thresholds[4] = {1.0, 10.0, 50.0, 300.0};
    for (int i = 0; i < 4; ++i) {
      TopoDS_Shape plate = makePlateWithHoles();
      ShapeUpgrade_RemoveInternalWires riw(plate);
      riw.MinArea() = thresholds[i];
      riw.RemoveFaceMode() = true;
      bool ok = riw.Perform();
      TopoDS_Shape res = riw.GetResult();
      std::ostringstream os;
      os << "{\"op\":\"remove_internal_wires\",\"min_area\":" << oracle::num(thresholds[i])
         << ",\"ok\":" << (ok ? "true" : "false")
         << ",\"in_w\":" << countSub(plate, TopAbs_WIRE)
         << ",\"out_w\":" << countSub(res, TopAbs_WIRE)
         << ",\"out_f\":" << countSub(res, TopAbs_FACE)
         << ",\"rem_w\":" << riw.RemovedWires().Length()
         << ",\"rem_f\":" << riw.RemovedFaces().Length()
         << ",\"done1\":" << (riw.Status(ShapeExtend_DONE1) ? "true" : "false")
         << ",\"done2\":" << (riw.Status(ShapeExtend_DONE2) ? "true" : "false")
         << ",\"out_area\":" << oracle::num(shapeArea(res)) << "}";
      out.case_(os.str());
    }
  }

  out.end();
  return 0;
}
