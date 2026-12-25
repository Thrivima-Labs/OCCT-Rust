// Oracle for ShapeConstruct_ProjectCurveOnSurface: curves drawn on analytic, swept, clamped, closed and collapsed
// surfaces, one after the other on one surface analysis (the cache) and alone.
#include "oracle.hxx"

#include <BRep_Builder.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepTools.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <NCollection_HArray1.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <ShapeConstruct_ProjectCurveOnSurface.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>

#include <functional>
#include <sstream>

using namespace oracle;
using Path = std::function<gp_Pnt2d(double)>;

static std::string esc(const std::string& s) {
  std::string o;
  for (char c : s) { if (c == '\n') o += "\\n"; else if (c == '"') o += "\\\""; else o += c; }
  return o;
}

static occ::handle<Geom_BSplineSurface> patch(int nu, int nv, const std::function<gp_Pnt(double, double)>& f) {
  NCollection_Array2<gp_Pnt> p(1, nu, 1, nv);
  for (int i = 1; i <= nu; i++) for (int j = 1; j <= nv; j++) p(i, j) = f(double(i - 1) / (nu - 1), double(j - 1) / (nv - 1));
  auto knots = [](int n, NCollection_Array1<double>& k, NCollection_Array1<int>& m) { int nk = k.Length(); for (int i = 1; i <= nk; i++) { k(i) = double(i - 1) / (nk - 1); m(i) = (i == 1 || i == nk) ? 4 : 1; } (void)n; };
  NCollection_Array1<double> ku(1, nu - 2), kv(1, nv - 2);
  NCollection_Array1<int> mu(1, nu - 2), mv(1, nv - 2);
  knots(nu, ku, mu); knots(nv, kv, mv);
  return new Geom_BSplineSurface(p, ku, kv, mu, mv, 3, 3);
}

// a curve through points of the surface, at chosen parameters
static occ::handle<Geom_Curve> along(const occ::handle<Geom_Surface>& s, const Path& p, int n, double t0, double t1, double squeeze) {
  occ::handle<NCollection_HArray1<gp_Pnt>> q = new NCollection_HArray1<gp_Pnt>(1, n);
  occ::handle<NCollection_HArray1<double>> t = new NCollection_HArray1<double>(1, n);
  for (int i = 1; i <= n; i++) {
    double r = double(i - 1) / (n - 1);
    gp_Pnt2d uv = p(r);
    q->SetValue(i, s->Value(uv.X(), uv.Y()));
    t->SetValue(i, t0 + (t1 - t0) * std::pow(r, squeeze));
  }
  GeomAPI_Interpolate g(q, t, false, 1e-9);
  g.Perform();
  return occ::handle<Geom_Curve>(g.Curve());
}

// two smooth pieces joined at a knot: the first half of the way in 1/5000 of the range
static occ::handle<Geom_Curve> two_speeds(const occ::handle<Geom_Surface>& s, const Path& p) {
  auto a = occ::down_cast<Geom_BSplineCurve>(along(s, [&](double r) { return p(0.5 * r); }, 9, 0, 2e-4, 1));
  auto b = occ::down_cast<Geom_BSplineCurve>(along(s, [&](double r) { return p(0.5 + 0.5 * r); }, 9, 2e-4, 1, 1));
  int na = a->NbPoles(), nb = b->NbPoles(), ka = a->NbKnots(), kb = b->NbKnots();
  NCollection_Array1<gp_Pnt> poles(1, na + nb - 1);
  NCollection_Array1<double> k(1, ka + kb - 1);
  NCollection_Array1<int> m(1, ka + kb - 1);
  for (int i = 1; i <= na; i++) poles(i) = a->Pole(i);
  for (int i = 2; i <= nb; i++) poles(na + i - 1) = b->Pole(i);
  for (int i = 1; i <= ka; i++) { k(i) = a->Knot(i); m(i) = a->Multiplicity(i); }
  for (int i = 2; i <= kb; i++) { k(ka + i - 1) = b->Knot(i); m(ka + i - 1) = b->Multiplicity(i); }
  m(ka) = 3;
  return new Geom_BSplineCurve(poles, k, m, 3);
}

struct Item { occ::handle<Geom_Curve> c; double a, b; };

static void emit(Out& out, const char* name, const occ::handle<Geom_Surface>& surf, const std::vector<Item>& items, double preci, bool shared) {
  BRep_Builder B;
  TopoDS_Compound all;
  B.MakeCompound(all);
  TopoDS_Face face;
  B.MakeFace(face, surf, 1e-7);
  B.Add(all, face);
  for (auto& i : items) { TopoDS_Edge e; B.MakeEdge(e, i.c, 1e-7); B.Range(e, i.a, i.b); B.Add(all, e); }
  std::ostringstream os;
  BRepTools::Write(all, os);
  occ::handle<ShapeAnalysis_Surface> sas = new ShapeAnalysis_Surface(surf);
  occ::handle<ShapeConstruct_ProjectCurveOnSurface> p = new ShapeConstruct_ProjectCurveOnSurface;
  std::string res = "[";
  bool first = true;
  for (auto& i : items) {
    if (!shared) { sas = new ShapeAnalysis_Surface(surf); p = new ShapeConstruct_ProjectCurveOnSurface; }
    p->Init(sas, preci);
    occ::handle<Geom2d_Curve> c;
    bool ok = p->Perform(i.c, i.a, i.b, c, 1e-7, 1e-7);
    int kind = c.IsNull() ? -1 : c->IsKind(STANDARD_TYPE(Geom2d_Line)) ? 0 : c->IsKind(STANDARD_TYPE(Geom2d_BSplineCurve)) ? 1 : 2;
    std::vector<double> uv;
    int poles = 0, degree = 0;
    if (!c.IsNull()) {
      for (int k = 0; k <= 40; k++) { gp_Pnt2d q = c->Value(i.a + (i.b - i.a) * k / 40.0); uv.push_back(q.X()); uv.push_back(q.Y()); }
      if (kind == 1) { auto b = occ::down_cast<Geom2d_BSplineCurve>(c); poles = b->NbPoles(); degree = b->Degree(); }
    }
    std::string st;
    for (auto s : {ShapeExtend_DONE1, ShapeExtend_DONE2, ShapeExtend_DONE4, ShapeExtend_FAIL}) st += p->Status(s) ? "1" : "0";
    if (!first) res += ",";
    first = false;
    res += "{\"ok\":" + std::string(ok ? "true" : "false") + ",\"kind\":" + std::to_string(kind) + ",\"poles\":" + std::to_string(poles) + ",\"degree\":" + std::to_string(degree) + ",\"status\":\"" + st + "\",\"uv\":" + arr(uv) + "}";
  }
  out.case_("{\"name\":\"" + std::string(name) + (shared ? "\",\"shared\":true" : "\",\"shared\":false") + ",\"preci\":" + num(preci) + ",\"brep\":\"" + esc(os.str()) + "\",\"curves\":" + res + "]}");
}

int main() {
  Out out;
  out.begin("shapefix_project");
  const double PI = M_PI;
  gp_Ax3 ax(gp_Pnt(1, -2, 0.5), gp_Dir(0.2, 0.3, 1), gp_Dir(1, 0.1, -0.23));
  std::vector<std::pair<const char*, occ::handle<Geom_Surface>>> surfs;
  surfs.push_back({"plane", new Geom_Plane(ax)});
  surfs.push_back({"cylinder", new Geom_CylindricalSurface(ax, 3)});
  surfs.push_back({"cone", new Geom_ConicalSurface(ax, 0.4, 2)});
  surfs.push_back({"sphere", new Geom_SphericalSurface(ax, 2.5)});
  surfs.push_back({"torus", new Geom_ToroidalSurface(ax, 5, 1.2)});
  auto wave = patch(8, 7, [](double u, double v) { return gp_Pnt(6 * u, 4 * v, std::sin(4 * u) * std::cos(3 * v)); });
  surfs.push_back({"patch", wave});
  // clamped, its u ends meet (a tube), not periodic
  surfs.push_back({"tube", patch(13, 6, [PI](double u, double v) { double a = 2 * PI * u; return gp_Pnt((2 + 0.3 * v) * std::cos(a), (2 + 0.3 * v) * std::sin(a), 5 * v + 0.2 * std::sin(2 * a) * v); })});
  // one side shrunk to a point
  surfs.push_back({"collapsed", patch(7, 7, [](double u, double v) { return gp_Pnt(5 * v * std::cos(1.4 * u), 5 * v * std::sin(1.4 * u), v * (1 - v) * 2); })});
  // a dome: closed in u, collapsed at v = 1
  surfs.push_back({"dome", patch(13, 7, [PI](double u, double v) { double a = 2 * PI * u, r = 3 * std::cos(v * PI / 2); return gp_Pnt(r * std::cos(a), r * std::sin(a), 2 * std::sin(v * PI / 2)); })});
  auto prof = along(new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0))), [](double r) { return gp_Pnt2d(2 + std::sin(3 * r), 4 * r); }, 7, 0, 1, 1);
  surfs.push_back({"revolution", new Geom_SurfaceOfRevolution(prof, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)))});
  surfs.push_back({"extrusion", new Geom_SurfaceOfLinearExtrusion(prof, gp_Dir(0.1, 1, 0.2))});
  for (auto& [name, s] : surfs) {
    double uf, ul, vf, vl;
    s->Bounds(uf, ul, vf, vl);
    if (Precision::IsInfinite(uf)) { uf = -3; ul = 3; }
    if (Precision::IsInfinite(vf)) { vf = -1.5; vl = 3; }
    auto P = [&](double x, double y) { return gp_Pnt2d(uf + (ul - uf) * x, vf + (vl - vf) * y); };
    std::vector<Item> it;
    auto add = [&](const Path& p, int n, double a, double b, double squeeze) { try { it.push_back({along(s, p, n, a, b, squeeze), a, b}); } catch (Standard_Failure const&) {} };
    add([&](double r) { return P(0.2 + 0.5 * r, 0.3 + 0.4 * r); }, 9, 0, 1, 1);                               // slanting
    add([&](double r) { return P(0.7 - 0.4 * r, 0.7 - 0.5 * r * r); }, 12, -0.75, 0.004, 1);                  // bent, starts where that ended
    add([&](double r) { return P(0.3 + 0.1 * std::sin(6 * r), 0.2 + 0.6 * r); }, 15, 2, 7, 1);                // wavy
    add([&](double r) { return P(0.4 + 0.5 * r, 0.8 - 0.6 * r * r); }, 11, -0.75, 0.004, 3);                  // uneven parameters
    it.push_back({two_speeds(s, [&](double r) { return P(0.4 + 0.5 * r, 0.8 - 0.6 * r * r); }), 0, 1});       // over 1500 times faster in one part
    add([&](double r) { return P(0.6 + 0.8 * r, 0.3 + 0.3 * std::sin(3 * r)); }, 17, 0, 2, 1);                // over the seam in u, where there is one
    add([&](double r) { return P(0.25 + 0.3 * r, 0.7 + 0.6 * r); }, 17, 0, 2, 1);                             // over the end in v
    add([&](double r) { return P(0.35 + 0.2 * r * (1 - r), 0.4 + 0.6 * r); }, 13, 0, 1, 1);                   // up to v = 1
    add([&](double r) { return P(0.35 + 0.2 * r * (1 - r), 0.4 - 0.4 * r); }, 13, 0, 1, 1);                   // down to v = 0
    // the borders themselves, whole and in part, and both ways
    for (auto [u, w] : {std::pair(true, uf), std::pair(true, ul), std::pair(false, vf), std::pair(false, vl), std::pair(false, 0.5 * (vf + vl))}) {
      occ::handle<Geom_Curve> c = u ? s->UIso(w) : s->VIso(w);
      if (c.IsNull()) continue;
      double a = u ? vf : uf, b = u ? vl : ul;
      it.push_back({c, a, b});
      it.push_back({c, a + 0.3 * (b - a), a + 0.8 * (b - a)});
      add([&](double r) { return u ? gp_Pnt2d(w, b + (a - b) * r) : gp_Pnt2d(b + (a - b) * r, w); }, 9, 0, 1, 1.3);
    }
    if (std::string(name) != "plane")
      for (bool shared : {true, false}) emit(out, name, s, it, 1e-7, shared);
    emit(out, name, s, it, 1e-4, true);
  }
  out.end();
}
