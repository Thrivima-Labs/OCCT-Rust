// Oracle for OCCT 8.0.2 TKFillet/BRepBlend primitives & evaluators.
// Covers BRepBlend_PointOnRst, BRepBlend_Extremity, BRepBlend_Line,
// BRepBlend_Walking, BRepBlend_SurfPointConstRadInv, BRepBlend_CurvPointRadInv.
#include "oracle.hxx"

#include <Adaptor3d_TopolTool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBlend_CurvPointRadInv.hxx>
#include <BRepBlend_Extremity.hxx>
#include <BRepBlend_Line.hxx>
#include <BRepBlend_PointOnRst.hxx>
#include <BRepBlend_SurfPointConstRadInv.hxx>
#include <BRepBlend_Walking.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BlendFunc_ConstRad.hxx>
#include <BlendFunc_ConstRadInv.hxx>
#include <Blend_Point.hxx>
#include <ChFiDS_ElSpine.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <TopAbs_State.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

#include <sstream>
#include <string>

int main() {
  oracle::Out out;
  out.begin("fillet_blend");

  // 1. BRepBlend_Extremity + Line
  {
    gp_Pnt p(1.0, 2.0, 3.0);
    gp_Vec t(0.0, 1.0, 0.0);
    BRepBlend_Extremity ext(p, 1.5, 2.5, 0.25, 1e-4);
    ext.SetTangent(t);
    occ::handle<BRepBlend_Line> line = new BRepBlend_Line();
    line->SetStartPoints(ext, ext);
    Blend_Point bp(gp_Pnt(0, 2, 0), gp_Pnt(2, 0, 0), 0.5, 2.0, 0.5, 2.0, 0.5);
    line->Append(bp);
    double eu = 0.0, ev = 0.0;
    ext.Parameters(eu, ev);
    std::ostringstream os;
    os << "{\"op\":\"ext_line\",\"nb_pts\":" << line->NbPoints()
       << ",\"u\":" << oracle::num(eu)
       << ",\"v\":" << oracle::num(ev)
       << ",\"p\":" << oracle::arr({ext.Value().X(), ext.Value().Y(), ext.Value().Z()})
       << ",\"t\":" << oracle::arr({ext.Tangent().X(), ext.Tangent().Y(), ext.Tangent().Z()})
       << ",\"tol\":" << oracle::num(ext.Tolerance())
       << ",\"param\":" << oracle::num(line->StartPointOnFirst().Parameter())
       << "}";
    out.case_(os.str());
  }

  // 2. BRepBlend_CurvPointRadInv
  {
    gp_Lin lin(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Curve> c = new GeomAdaptor_Curve(new Geom_Line(lin));
    BRepBlend_CurvPointRadInv inv(c, c);
    inv.Set(1);
    inv.Set(gp_Pnt(3.0, 0.0, 5.0));
    math_Vector x(1, 2), f(1, 2);
    math_Matrix d(1, 2, 1, 2);
    x(1) = 4.0;
    x(2) = 5.0;
    bool vok = inv.Value(x, f);
    bool dok = inv.Derivatives(x, d);
    std::ostringstream os;
    os << "{\"op\":\"curv_point_rad_inv\",\"vok\":" << (vok ? "true" : "false")
       << ",\"dok\":" << (dok ? "true" : "false")
       << ",\"x\":" << oracle::arr({x(1), x(2)})
       << ",\"f\":" << oracle::arr({f(1), f(2)})
       << ",\"d\":" << oracle::arr({d(1, 1), d(1, 2), d(2, 1), d(2, 2)})
       << "}";
    out.case_(os.str());
  }

  // 3. BRepBlend_SurfPointConstRadInv
  {
    gp_Pln pln(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
    occ::handle<GeomAdaptor_Surface> s = new GeomAdaptor_Surface(new Geom_Plane(pln));
    gp_Lin lin(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Curve> c = new GeomAdaptor_Curve(new Geom_Line(lin));
    BRepBlend_SurfPointConstRadInv inv(s, c);
    inv.Set(2.0, 1);
    inv.Set(gp_Pnt(0.0, 2.0, 5.0));
    math_Vector x(1, 3), f(1, 3);
    math_Matrix d(1, 3, 1, 3);
    x(1) = 4.5;
    x(2) = 1.5;
    x(3) = 4.0;
    bool vok = inv.Value(x, f);
    bool dok = inv.Derivatives(x, d);
    std::ostringstream os;
    os << "{\"op\":\"surf_point_const_rad_inv\",\"vok\":" << (vok ? "true" : "false")
       << ",\"dok\":" << (dok ? "true" : "false")
       << ",\"x\":" << oracle::arr({x(1), x(2), x(3)})
       << ",\"f\":" << oracle::arr({f(1), f(2), f(3)})
       << ",\"d\":" << oracle::arr({d(1, 1), d(1, 2), d(1, 3), d(2, 1), d(2, 2), d(2, 3), d(3, 1), d(3, 2), d(3, 3)})
       << "}";
    out.case_(os.str());
  }

  // 4. BRepBlend_Walking (plane-plane constant radius along Z axis)
  {
    occ::handle<Geom_Plane> p1 = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0)));
    occ::handle<Geom_Plane> p2 = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0), gp_Dir(0, 0, 1)));
    TopoDS_Face f1 = BRepBuilderAPI_MakeFace(p1, 0, 10, 0, 10, 1e-7).Face();
    TopoDS_Face f2 = BRepBuilderAPI_MakeFace(p2, 0, 10, 0, 10, 1e-7).Face();
    occ::handle<BRepAdaptor_Surface> bs1 = new BRepAdaptor_Surface(f1);
    occ::handle<BRepAdaptor_Surface> bs2 = new BRepAdaptor_Surface(f2);
    occ::handle<Adaptor3d_TopolTool> dom1 = new Adaptor3d_TopolTool(bs1);
    occ::handle<Adaptor3d_TopolTool> dom2 = new Adaptor3d_TopolTool(bs2);

    gp_Lin lin(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<ChFiDS_ElSpine> hguide = new ChFiDS_ElSpine();
    hguide->SetCurve(new Geom_Line(lin));
    hguide->FirstParameter(0.0);
    hguide->LastParameter(10.0);

    BlendFunc_ConstRad func(bs1, bs2, hguide);
    func.Set(2.0, 1);
    func.Set(0.0, 10.0);

    BRepBlend_Walking walk(bs1, bs2, dom1, dom2, hguide);
    math_Vector sol(1, 4);
    sol(1) = 2.0; // u1 (y on p1)
    sol(2) = 0.5; // v1 (z on p1)
    sol(3) = 0.5; // u2 (z on p2)
    sol(4) = 2.0; // v2 (x on p2)
    TopAbs_State pos1 = TopAbs_UNKNOWN, pos2 = TopAbs_UNKNOWN;
    bool done = walk.PerformFirstSection(func, 0.5, sol, 1e-4, 1e-4, pos1, pos2);
    std::ostringstream os;
    os << "{\"op\":\"walking_first\",\"ok\":" << (done ? "true" : "false")
       << ",\"pos1\":" << (int)pos1 << ",\"pos2\":" << (int)pos2;
    if (done) {
      os << ",\"sol\":" << oracle::arr({sol(1), sol(2), sol(3), sol(4)});
    }
    os << "}";
    out.case_(os.str());
  }

  out.end();
  return 0;
}
