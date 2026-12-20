// Oracle for ShapeExtend (Status, CompositeSurface, WireData) and ShapeBuild (Vertex, Edge, ReShape).
#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_HArray2.hxx>
#include <Precision.hxx>
#include <ShapeBuild_Edge.hxx>
#include <ShapeBuild_ReShape.hxx>
#include <ShapeBuild_Vertex.hxx>
#include <ShapeExtend.hxx>
#include <ShapeExtend_CompositeSurface.hxx>
#include <ShapeExtend_WireData.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf.hxx>
#include <gp_Trsf2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#include <sstream>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::Rng;
using oracle::str;

static std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 16);
  for (char c : s) {
    if (c == '\\') out += "\\\\";
    else if (c == '"') out += "\\\"";
    else if (c == '\n') out += "\\n";
    else if (c == '\r') out += "\\r";
    else out += c;
  }
  return out;
}

static std::string brep_str(const TopoDS_Shape& s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return str(json_escape(os.str()));
}

static void emit_status(Out& out) {
  const ShapeExtend_Status all[] = {
    ShapeExtend_OK, ShapeExtend_DONE1, ShapeExtend_DONE2, ShapeExtend_DONE3,
    ShapeExtend_DONE4, ShapeExtend_DONE5, ShapeExtend_DONE6, ShapeExtend_DONE7,
    ShapeExtend_DONE8, ShapeExtend_DONE, ShapeExtend_FAIL1, ShapeExtend_FAIL2,
    ShapeExtend_FAIL3, ShapeExtend_FAIL4, ShapeExtend_FAIL5, ShapeExtend_FAIL6,
    ShapeExtend_FAIL7, ShapeExtend_FAIL8, ShapeExtend_FAIL
  };
  for (int i = 0; i < 19; ++i) {
    int enc = ShapeExtend::EncodeStatus(all[i]);
    std::string decs = "[";
    int flags[] = {0, 1, 2, 0x00ff, 0x0100, 0x8000, 0xff00, 0x0102, 0xffff};
    for (int f = 0; f < 9; ++f) {
      if (f) decs += ",";
      decs += ShapeExtend::DecodeStatus(flags[f], all[i]) ? "1" : "0";
    }
    decs += "]";
    out.case_("{\"op\":\"status\",\"idx\":" + std::to_string(i) +
              ",\"enc\":" + std::to_string(enc) + ",\"dec\":" + decs + "}");
  }
}

static void emit_composite_surface(Out& out, Rng& rng) {
  occ::handle<NCollection_HArray2<occ::handle<Geom_Surface>>> grid = new NCollection_HArray2<occ::handle<Geom_Surface>>(1, 2, 1, 2);
  // 2x2 connected bilinear Bezier patches in [0,2]x[0,2]
  for (int i = 1; i <= 2; ++i) {
    for (int j = 1; j <= 2; ++j) {
      NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
      double x0 = (i - 1) * 1.0, x1 = i * 1.0;
      double y0 = (j - 1) * 1.0, y1 = j * 1.0;
      poles(1, 1) = gp_Pnt(x0, y0, 0.1 * (i - 1) + 0.2 * (j - 1));
      poles(2, 1) = gp_Pnt(x1, y0, 0.1 * i + 0.2 * (j - 1));
      poles(1, 2) = gp_Pnt(x0, y1, 0.1 * (i - 1) + 0.2 * j);
      poles(2, 2) = gp_Pnt(x1, y1, 0.1 * i + 0.2 * j);
      grid->SetValue(i, j, new Geom_BezierSurface(poles));
    }
  }
  const ShapeExtend_Parametrisation params[] = {ShapeExtend_Natural, ShapeExtend_Uniform, ShapeExtend_Unitary};
  for (int pm = 0; pm < 3; ++pm) {
    ShapeExtend_CompositeSurface cs(grid, params[pm]);
    if (pm == 1) cs.SetUFirstValue(2.5);
    if (pm == 2) cs.SetVFirstValue(-1.25);
    double u1, u2, v1, v2;
    cs.Bounds(u1, u2, v1, v2);
    std::vector<double> uj, vj;
    for (int i = 1; i <= cs.NbUPatches() + 1; ++i) uj.push_back(cs.UJointValue(i));
    for (int i = 1; i <= cs.NbVPatches() + 1; ++i) vj.push_back(cs.VJointValue(i));
    for (int k = 0; k < 20; ++k) {
      double u = rng.uniform(u1 - 0.1, u2 + 0.1);
      double v = rng.uniform(v1 - 0.1, v2 + 0.1);
      int pi = cs.LocateUParameter(u);
      int pj = cs.LocateVParameter(v);
      gp_Pnt2d loc = cs.GlobalToLocal(pi, pj, gp_Pnt2d(u, v));
      gp_Pnt2d glb = cs.LocalToGlobal(pi, pj, loc);
      gp_Pnt p = cs.EvalD0(u, v);
      gp_Pnt pv = cs.Value(gp_Pnt2d(u, v));
      Geom_Surface::ResD1 d1 = cs.EvalD1(u, v);
      Geom_Surface::ResD2 d2 = cs.EvalD2(u, v);
      double ufact = 0.0;
      gp_Trsf2d tr;
      bool chg = cs.GlobalToLocalTransformation(pi, pj, ufact, tr);
      out.case_("{\"op\":\"comp_surf\",\"pm\":" + std::to_string(pm) +
                ",\"u\":" + num(u) + ",\"v\":" + num(v) +
                ",\"bounds\":" + arr({u1, u2, v1, v2}) +
                ",\"uj\":" + arr(uj) + ",\"vj\":" + arr(vj) +
                ",\"uc\":" + (cs.IsUClosed() ? "1" : "0") +
                ",\"vc\":" + (cs.IsVClosed() ? "1" : "0") +
                ",\"pi\":" + std::to_string(pi) + ",\"pj\":" + std::to_string(pj) +
                ",\"loc\":" + arr({loc.X(), loc.Y()}) +
                ",\"glb\":" + arr({glb.X(), glb.Y()}) +
                ",\"p\":" + arr({p.X(), p.Y(), p.Z()}) +
                ",\"pv\":" + arr({pv.X(), pv.Y(), pv.Z()}) +
                ",\"d1\":" + arr({d1.D1U.X(), d1.D1U.Y(), d1.D1U.Z(), d1.D1V.X(), d1.D1V.Y(), d1.D1V.Z()}) +
                ",\"d2\":" + arr({d2.D2U.X(), d2.D2U.Y(), d2.D2U.Z(), d2.D2V.X(), d2.D2V.Y(), d2.D2V.Z(), d2.D2UV.X(), d2.D2UV.Y(), d2.D2UV.Z()}) +
                ",\"ufact\":" + num(ufact) + ",\"chg\":" + (chg ? "1" : "0") + "}");
    }
  }
  // Custom joints (valid and invalid)
  NCollection_Array1<double> u_ok(1, 3), v_ok(1, 3), u_bad(1, 3);
  u_ok(1) = -1.0; u_ok(2) = 0.5; u_ok(3) = 4.0;
  v_ok(1) = 0.0;  v_ok(2) = 2.0; v_ok(3) = 5.0;
  u_bad(1) = 1.0; u_bad(2) = 1.0; u_bad(3) = 2.0;
  ShapeExtend_CompositeSurface cs1;
  bool ok1 = cs1.Init(grid, u_ok, v_ok);
  double u1, u2, v1, v2;
  cs1.Bounds(u1, u2, v1, v2);
  gp_Pnt p1 = cs1.EvalD0(0.25, 1.5);
  ShapeExtend_CompositeSurface cs2;
  bool ok2 = cs2.Init(grid, u_bad, v_ok);
  double bu1, bu2, bv1, bv2;
  cs2.Bounds(bu1, bu2, bv1, bv2);
  out.case_("{\"op\":\"comp_surf_joints\",\"ok1\":" + std::to_string(ok1 ? 1 : 0) +
            ",\"b1\":" + arr({u1, u2, v1, v2}) +
            ",\"p1\":" + arr({p1.X(), p1.Y(), p1.Z()}) +
            ",\"ok2\":" + std::to_string(ok2 ? 1 : 0) +
            ",\"b2\":" + arr({bu1, bu2, bv1, bv2}) + "}");
}

static void emit_combine_vertex(Out& out, Rng& rng) {
  ShapeBuild_Vertex sbv;
  // Random cases
  for (int i = 0; i < 200; ++i) {
    gp_Pnt p1(rng.uniform(-10, 10), rng.uniform(-10, 10), rng.uniform(-10, 10));
    gp_Pnt p2(rng.uniform(-10, 10), rng.uniform(-10, 10), rng.uniform(-10, 10));
    double t1 = rng.uniform(1e-7, 5.0);
    double t2 = rng.uniform(1e-7, 5.0);
    double tf = rng.uniform(0.5, 2.0);
    TopoDS_Vertex v = sbv.CombineVertex(p1, p2, t1, t2, tf);
    gp_Pnt pr = BRep_Tool::Pnt(v);
    double tr = BRep_Tool::Tolerance(v);
    out.case_("{\"op\":\"combine_vtx\",\"p1\":" + arr({p1.X(), p1.Y(), p1.Z()}) +
              ",\"p2\":" + arr({p2.X(), p2.Y(), p2.Z()}) +
              ",\"t1\":" + num(t1) + ",\"t2\":" + num(t2) + ",\"tf\":" + num(tf) +
              ",\"out\":" + arr({pr.X(), pr.Y(), pr.Z(), tr}) + "}");
  }
  // Edge cases: nested spheres, identical points, zero distance
  struct EC { double x1, y1, z1, x2, y2, z2, t1, t2, tf; };
  EC ecs[] = {
    {0, 0, 0, 0.1, 0, 0, 1.0, 0.2, 1.0},
    {0, 0, 0, 0.1, 0, 0, 0.2, 1.0, 1.0},
    {1, 2, 3, 1, 2, 3, 0.5, 0.5, 1.0001},
    {1, 2, 3, 1, 2, 3, 0.0, 0.0, 1.0},
    {0, 0, 0, 1, 0, 0, 0.5, 0.5, 1.5},
  };
  for (auto& e : ecs) {
    gp_Pnt p1(e.x1, e.y1, e.z1), p2(e.x2, e.y2, e.z2);
    TopoDS_Vertex v = sbv.CombineVertex(p1, p2, e.t1, e.t2, e.tf);
    gp_Pnt pr = BRep_Tool::Pnt(v);
    double tr = BRep_Tool::Tolerance(v);
    out.case_("{\"op\":\"combine_vtx\",\"p1\":" + arr({p1.X(), p1.Y(), p1.Z()}) +
              ",\"p2\":" + arr({p2.X(), p2.Y(), p2.Z()}) +
              ",\"t1\":" + num(e.t1) + ",\"t2\":" + num(e.t2) + ",\"tf\":" + num(e.tf) +
              ",\"out\":" + arr({pr.X(), pr.Y(), pr.Z(), tr}) + "}");
  }
}

static void emit_wire_data_and_build(Out& out, Rng& rng) {
  // Cylinder face has seam edge
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(2.0, 5.0).Shape();
  TopExp_Explorer ef(cyl, TopAbs_FACE);
  for (; ef.More(); ef.Next()) {
    TopoDS_Face f = TopoDS::Face(ef.Current());
    TopExp_Explorer ew(f, TopAbs_WIRE);
    if (!ew.More()) continue;
    TopoDS_Wire w = TopoDS::Wire(ew.Current());
    occ::handle<ShapeExtend_WireData> wd = new ShapeExtend_WireData(w, false, true);
    int nbe = wd->NbEdges();
    int nbnm = wd->NbNonManifoldEdges();
    std::vector<double> seams;
    for (int i = 1; i <= nbe; ++i) seams.push_back(wd->IsSeam(i) ? 1.0 : 0.0);
    int idx1 = wd->Index(wd->Edge(1));
    wd->Reverse();
    std::vector<double> rev_ori;
    for (int i = 1; i <= nbe; ++i) rev_ori.push_back((int)wd->Edge(i).Orientation());
    out.case_("{\"op\":\"wire_data\",\"brep\":" + brep_str(f) +
              ",\"nbe\":" + std::to_string(nbe) + ",\"nbnm\":" + std::to_string(nbnm) +
              ",\"seams\":" + arr(seams) + ",\"idx1\":" + std::to_string(idx1) +
              ",\"rev_ori\":" + arr(rev_ori) + "}");
  }

  // TransformPCurve (line + bezier)
  ShapeBuild_Edge sbe;
  for (int i = 0; i < 40; ++i) {
    gp_Pnt2d p0(rng.uniform(-5, 5), rng.uniform(-5, 5));
    double dx = rng.uniform(-1, 1), dy = rng.uniform(-1, 1);
    gp_Dir2d d0(dx, dy);
    occ::handle<Geom2d_Curve> l2d = new Geom2d_Line(gp_Ax2d(p0, d0));
    gp_Pnt2d rp(rng.uniform(-2, 2), rng.uniform(-2, 2));
    double ang = rng.uniform(-3.0, 3.0);
    gp_Trsf2d tr;
    tr.SetRotation(rp, ang);
    double f = rng.uniform(-2, 0), l = rng.uniform(0.5, 4.0);
    double ufact = rng.uniform(0.3, 3.0);
    double cf = f, cl = l;
    occ::handle<Geom2d_Curve> res = sbe.TransformPCurve(l2d, tr, ufact, cf, cl);
    gp_Pnt2d rp0 = res->Value(cf), rp1 = res->Value(cl);
    gp_Pnt2d rpm = res->Value(0.5 * (cf + cl));
    out.case_("{\"op\":\"transform_pcurve_line\",\"p0\":" + arr({p0.X(), p0.Y()}) +
              ",\"d0\":" + arr({dx, dy}) +
              ",\"rot_p\":" + arr({rp.X(), rp.Y()}) +
              ",\"ang\":" + num(ang) +
              ",\"ufact\":" + num(ufact) + ",\"f\":" + num(f) + ",\"l\":" + num(l) +
              ",\"out\":" + arr({cf, cl, rp0.X(), rp0.Y(), rpm.X(), rpm.Y(), rp1.X(), rp1.Y()}) + "}");
  }

  // Error case: TransformPCurve on a line with degenerate (equal) first and last parameters
  {
    gp_Pnt2d p0(1.0, 2.0);
    gp_Dir2d d0(1.0, 0.0);
    occ::handle<Geom2d_Curve> l2d = new Geom2d_Line(gp_Ax2d(p0, d0));
    gp_Trsf2d tr;
    double cf = 1.0, cl = 1.0;
    int err = 0;
    try {
      occ::handle<Geom2d_Curve> res = sbe.TransformPCurve(l2d, tr, 2.0, cf, cl);
      (void)res;
    } catch (const Standard_Failure&) {
      err = 1;
    }
    out.case_("{\"op\":\"transform_pcurve_err\",\"e\":" + std::to_string(err) + "}");
  }

  // Error case: ShapeBuild_Edge::MakeEdge on a line with out-of-order / degenerate range
  {
    occ::handle<Geom_Curve> l3d = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
    int err = 0;
    try {
      TopoDS_Edge e;
      sbe.MakeEdge(e, l3d, TopLoc_Location(), 2.0, 2.0);
      (void)e;
    } catch (const Standard_Failure&) {
      err = 1;
    }
    out.case_("{\"op\":\"make_edge_err\",\"e\":" + std::to_string(err) + "}");
  }

  // TransformPCurve on a 2D Bezier curve
  for (int i = 0; i < 10; ++i) {
    NCollection_Array1<gp_Pnt2d> poles(1, 4);
    for (int k = 1; k <= 4; ++k) {
      poles(k) = gp_Pnt2d(rng.uniform(-3, 3), rng.uniform(-3, 3));
    }
    occ::handle<Geom2d_Curve> bz = new Geom2d_BezierCurve(poles);
    gp_Pnt2d rp(rng.uniform(-1, 1), rng.uniform(-1, 1));
    double ang = rng.uniform(-2.0, 2.0);
    gp_Trsf2d tr;
    tr.SetRotation(rp, ang);
    double ufact = rng.uniform(0.4, 2.5);
    double cf = 0.0, cl = 1.0;
    occ::handle<Geom2d_Curve> res = sbe.TransformPCurve(bz, tr, ufact, cf, cl);
    gp_Pnt2d rp0 = res->Value(cf), rpm = res->Value(0.5 * (cf + cl)), rp1 = res->Value(cl);
    std::vector<double> pv;
    for (int k = 1; k <= 4; ++k) { pv.push_back(poles(k).X()); pv.push_back(poles(k).Y()); }
    out.case_("{\"op\":\"transform_pcurve_bezier\",\"poles\":" + arr(pv) +
              ",\"rot_p\":" + arr({rp.X(), rp.Y()}) +
              ",\"ang\":" + num(ang) + ",\"ufact\":" + num(ufact) +
              ",\"out\":" + arr({cf, cl, rp0.X(), rp0.Y(), rpm.X(), rpm.Y(), rp1.X(), rp1.Y()}) + "}");
  }

  // ShapeBuild_ReShape on a box
  TopoDS_Shape box = BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape();
  TopExp_Explorer ex_f(box, TopAbs_FACE);
  TopoDS_Shape first_face = ex_f.Current();
  ShapeBuild_ReShape rs;
  rs.Remove(first_face);
  TopoDS_Shape res = rs.Apply(box, TopAbs_SHAPE);
  int nf_before = 0, nf_after = 0;
  for (TopExp_Explorer e(box, TopAbs_FACE); e.More(); e.Next()) ++nf_before;
  for (TopExp_Explorer e(res, TopAbs_FACE); e.More(); e.Next()) ++nf_after;
  out.case_("{\"op\":\"reshape\",\"brep\":" + brep_str(box) +
            ",\"nf_before\":" + std::to_string(nf_before) +
            ",\"nf_after\":" + std::to_string(nf_after) +
            ",\"done3\":" + (rs.Status(ShapeExtend_DONE3) ? "1" : "0") +
            ",\"done4\":" + (rs.Status(ShapeExtend_DONE4) ? "1" : "0") + "}");
}

int main() {
  Out out;
  out.begin("shapeanalysis_extend");
  Rng rng(0x5EED'0001'1001'AA01ull);
  emit_status(out);
  emit_composite_surface(out, rng);
  emit_combine_vertex(out, rng);
  emit_wire_data_and_build(out, rng);
  out.end();
  return 0;
}
