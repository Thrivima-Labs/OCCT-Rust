// Oracle for occt-intss "tools": IntPatch_TheSearchInside (IntStart_SearchInside) with IntPatch_TheSurfFunction
// (IntImp_ZerImpFunc) of a quadric on a bounded surface, both Perform overloads. The quadrics are those of
// intss_tools_sob.cpp (own quadric, tangent, through the axis, through a surface point, random).
#include "intss_tools_common.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_HVertex.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <IntPatch_ArcFunction.hxx>
#include <IntPatch_TheSearchInside.hxx>
#include <IntPatch_TheSurfFunction.hxx>
#include <IntSurf_InteriorPoint.hxx>
#include <IntSurf_Quadric.hxx>

using namespace tools;

static Frame toFrame(const gp_Ax3 &a) {
  Frame f;
  f.p[0] = a.Location().X(); f.p[1] = a.Location().Y(); f.p[2] = a.Location().Z();
  f.n[0] = a.Direction().X(); f.n[1] = a.Direction().Y(); f.n[2] = a.Direction().Z();
  f.vx[0] = a.XDirection().X(); f.vx[1] = a.XDirection().Y(); f.vx[2] = a.XDirection().Z();
  f.indirect = !a.Direct();
  return f;
}

struct QSpec {
  int k = 0;
  Frame fr;
  double p1 = 0, p2 = 0;
  IntSurf_Quadric make() const {
    gp_Ax3 a = fr.ax3();
    IntSurf_Quadric Q;
    switch (k) {
      case 0: Q.SetValue(gp_Pln(a)); break;
      case 1: Q.SetValue(gp_Cylinder(a, p1)); break;
      case 2: Q.SetValue(gp_Cone(a, p2, p1)); break;
      case 3: Q.SetValue(gp_Sphere(a, p1)); break;
      default: Q.SetValue(gp_Torus(a, p1, p2)); break;
    }
    return Q;
  }
  std::string json() const {
    return "{\"k\":" + std::to_string(k) + ",\"a\":" + fr.json() + ",\"r\":" + oracle::arr({p1, p2}) + "}";
  }
};

static QSpec randomQuadric(Rng &r) {
  QSpec q;
  q.k = (int)(r.next() % 5);
  q.fr = rframe(r, 3);
  switch (q.k) {
    case 1: q.p1 = r.uniform(0.3, 4); break;
    case 2: q.p2 = r.uniform(0.1, 1.3) * (r.next() % 2 ? 1 : -1); q.p1 = r.uniform(0, 3); break;
    case 3: q.p1 = r.uniform(0.3, 5); break;
    case 4: q.p1 = r.uniform(1, 5); q.p2 = r.uniform(0.2, q.p1 * 0.8); break;
    default: break;
  }
  return q;
}

/// A quadric related to the surface: its own, tangent, through its axis, or through one of its points.
static QSpec relatedQuadric(Rng &r, const Handle(GeomAdaptor_Surface) &A, double b[4]) {
  QSpec q;
  int m = (int)(r.next() % 4);
  try {
    switch (A->GetType()) {
      case GeomAbs_Plane: {
        gp_Ax3 a = A->Plane().Position();
        if (m == 0) { q.k = 0; q.fr = toFrame(a); return q; }
        if (m == 1) { a.Rotate(gp_Ax1(a.Location(), a.XDirection()), r.uniform(0.2, 1.4)); q.k = 0; q.fr = toFrame(a); return q; }
        if (m == 2) {
          double R = r.uniform(0.3, 3);
          gp_Ax3 c(a.Location().Translated(gp_Vec(a.Direction()) * R), a.XDirection(), a.Direction());
          q.k = 1; q.fr = toFrame(c); q.p1 = R; return q;
        }
        break;
      }
      case GeomAbs_Cylinder: {
        gp_Cylinder C = A->Cylinder();
        gp_Ax3 a = C.Position();
        if (m == 0) { q.k = 1; q.fr = toFrame(a); q.p1 = C.Radius(); return q; }
        if (m == 1) {
          gp_Ax3 p(a.Location().Translated(gp_Vec(a.XDirection()) * C.Radius()), a.XDirection(), a.Direction());
          q.k = 0; q.fr = toFrame(p); return q;
        }
        if (m == 2) { gp_Ax3 p(a.Location(), a.YDirection(), a.Direction()); q.k = 0; q.fr = toFrame(p); return q; }
        break;
      }
      case GeomAbs_Cone: {
        gp_Cone C = A->Cone();
        gp_Ax3 a = C.Position();
        if (m == 0) { q.k = 2; q.fr = toFrame(a); q.p1 = C.RefRadius(); q.p2 = C.SemiAngle(); return q; }
        if (m == 1) { gp_Ax3 p(a.Location(), a.YDirection(), a.Direction()); q.k = 0; q.fr = toFrame(p); return q; }
        if (m == 2) { q.k = 0; q.fr = toFrame(a); return q; }
        break;
      }
      case GeomAbs_Sphere: {
        gp_Sphere S = A->Sphere();
        gp_Ax3 a = S.Position();
        if (m == 0) { q.k = 3; q.fr = toFrame(a); q.p1 = S.Radius(); return q; }
        if (m == 1) {
          gp_Ax3 p(a.Location().Translated(gp_Vec(a.Direction()) * S.Radius()), a.Direction(), a.XDirection());
          q.k = 0; q.fr = toFrame(p); return q;
        }
        if (m == 2) { q.k = 0; q.fr = toFrame(a); return q; }
        break;
      }
      case GeomAbs_Torus: {
        gp_Torus T = A->Torus();
        gp_Ax3 a = T.Position();
        if (m == 0) { q.k = 4; q.fr = toFrame(a); q.p1 = T.MajorRadius(); q.p2 = T.MinorRadius(); return q; }
        if (m == 1) { q.k = 0; q.fr = toFrame(a); return q; }
        break;
      }
      default: break;
    }
    // Through a point of the surface (a corner or an interior point).
    double u = r.next() % 2 ? b[0] : b[0] + r.uniform(0, 1) * (b[1] - b[0]);
    double v = r.next() % 2 ? b[2] : b[2] + r.uniform(0, 1) * (b[3] - b[2]);
    gp_Pnt P; gp_Vec du, dv;
    A->D1(u, v, P, du, dv);
    gp_Vec n = du.Crossed(dv);
    if (n.Magnitude() > 1e-9 && r.next() % 2) {
      gp_Ax3 p(P, gp_Dir(n), gp_Dir(du.Magnitude() > 1e-9 ? du : dv));
      q.k = r.next() % 2 ? 0 : 3;
      if (q.k == 3) {  // a sphere tangent to the surface at P
        double R = r.uniform(0.3, 3);
        p.SetLocation(P.Translated(gp_Vec(p.Direction()) * R));
        q.p1 = R;
      }
      q.fr = toFrame(p);
      return q;
    }
    Frame f = rframe(r, 3);
    f.p[0] = P.X(); f.p[1] = P.Y(); f.p[2] = P.Z();
    q.k = 0; q.fr = f;
    return q;
  } catch (Standard_Failure &) {
    return randomQuadric(r);
  }
}

static void points(const IntPatch_TheSearchInside &si, V &v) {
  v << (double)si.IsDone() << (double)si.NbPoints();
  for (int i = 1; i <= si.NbPoints(); ++i) {
    const IntSurf_InteriorPoint &p = si.Value(i);
    v << p.Value() << p.UParameter() << p.VParameter() << p.Direction() << p.Direction2d();
  }
}

int main() {
  oracle::Out out;
  out.begin("intss_tools_inside");
  Rng r(0x1e51);
  for (int c = 0; c < 700; ++c) {
    int k = c % 14;
    std::string name, text;
    Handle(Geom_Surface) S = roundTrip(rsurface(r, k, name), text);
    double b[4];
    S->Bounds(b[0], b[1], b[2], b[3]);
    auto fin = [](double x, double d) { return Precision::IsInfinite(x) ? d : x; };
    int bm = (int)(r.next() % 3);
    if (bm >= 1) {
      double a1 = fin(b[0], -10), a2 = fin(b[1], 10), c1 = fin(b[2], -10), c2 = fin(b[3], 10);
      b[0] = a1 + r.uniform(0, 0.4) * (a2 - a1); b[1] = a1 + r.uniform(0.6, 1) * (a2 - a1);
      b[2] = c1 + r.uniform(0, 0.4) * (c2 - c1); b[3] = c1 + r.uniform(0.6, 1) * (c2 - c1);
    }
    for (int j = 0; j < 4; ++j) b[j] = fin(b[j], j % 2 ? 10 : -10);
    Handle(GeomAdaptor_Surface) A = new GeomAdaptor_Surface(S, b[0], b[1], b[2], b[3]);
    QSpec q = r.next() % 4 == 0 ? randomQuadric(r) : relatedQuadric(r, A, b);
    IntSurf_Quadric Q = q.make();
    double tol = std::pow(10.0, -7 + (int)(r.next() % 3));
    double us = b[0] + r.uniform(-0.05, 1.05) * (b[1] - b[0]);
    double vs = b[2] + r.uniform(-0.05, 1.05) * (b[3] - b[2]);
    V v;
    std::vector<int> x;
    try {
      Handle(Adaptor3d_TopolTool) T = new Adaptor3d_TopolTool(A);
      IntPatch_TheSurfFunction F(A, Q);
      F.Set(tol);
      IntPatch_TheSearchInside si;
      si.Perform(F, A, T, tol);
      points(si, v);
    } catch (Standard_Failure &) { v = V(); x.push_back(0); }
    V w;
    try {
      IntPatch_TheSurfFunction F(Q);
      F.Set(tol);
      IntPatch_TheSearchInside si;
      si.Perform(F, A, us, vs);
      points(si, w);
    } catch (Standard_Failure &) { w = V(); x.push_back(1); }
    if (hasNaN(v.v)) { v = V(); x.push_back(0); }
    if (hasNaN(w.v)) { w = V(); x.push_back(1); }
    v.v.insert(v.v.end(), w.v.begin(), w.v.end());
    out.case_("{\"op\":\"inside\",\"name\":\"" + name + "\",\"brep\":" + jstr(text) + ",\"b\":" +
              oracle::arr({b[0], b[1], b[2], b[3]}) + ",\"q\":" + q.json() + ",\"tol\":" + oracle::arr({tol, us, vs}) +
              ",\"v\":" + v.str() + ",\"x\":" + ints(x) + "}");
  }
  out.end();
}
