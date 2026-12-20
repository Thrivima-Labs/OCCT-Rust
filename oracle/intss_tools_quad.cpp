// Oracle for occt-intss "tools" (quadrics and transitions; intss_tools_surf.cpp has the surface tools): IntSurf_Quadric (every query) and IntSurf_QuadricTool::Tolerance,
// IntSurf::MakeTransition, Adaptor3d_HSurfaceTool sample counts and Adaptor3d_TopolTool (restrictions, vertices,
// Classify / IsThePointOn, sample counts and points, SamplePnts / BSplSamplePnts, cone apex) on every surface kind.
//
// Release OCCT builds gp_Dir with No_Exception, so a zero vector gives NaN where a checked build throws: a query
// whose output holds a NaN is recorded as failed ("x" lists its id), the port returns Err there.
#include "intss_tools_common.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor2d_Line2d.hxx>
#include <Adaptor3d_HSurfaceTool.hxx>
#include <Adaptor3d_HVertex.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <IntSurf.hxx>
#include <IntSurf_Quadric.hxx>
#include <IntSurf_QuadricTool.hxx>
#include <IntSurf_Transition.hxx>
#include <ElSLib.hxx>

using namespace tools;

/// Runs queries in order; each appends its values or, when it throws or yields NaN, its id to x.
struct Rec {
  V v;
  std::vector<int> x;
  int id = 0;
  template <class F> void q(F f) {
    V t;
    bool ok = true;
    try { f(t); } catch (Standard_Failure &) { ok = false; }
    if (ok && hasNaN(t.v)) ok = false;
    if (ok) v.v.insert(v.v.end(), t.v.begin(), t.v.end());
    else x.push_back(id);
    ++id;
  }
  std::string json() const { return "\"v\":" + v.str() + ",\"x\":" + ints(x); }
};

static void quadrics(oracle::Out &out) {
  Rng r(0x51ad1c);
  for (int c = 0; c < 1000; ++c) {
    int k = c % 5;
    Frame fr = rframe(r);
    gp_Ax3 a = fr.ax3();
    double p1 = 0, p2 = 0;
    IntSurf_Quadric Q;
    switch (k) {
      case 0: Q.SetValue(gp_Pln(a)); break;
      case 1: p1 = r.uniform(0.1, 5); Q.SetValue(gp_Cylinder(a, p1)); break;
      case 2: {
        int m = (int)(r.next() % 6);
        p2 = m == 0 ? r.uniform(0.001, 0.02) : m == 1 ? r.uniform(1.5, 1.5707) : r.uniform(0.02, 1.5);
        if (r.next() % 2) p2 = -p2;
        p1 = r.next() % 4 == 0 ? 0.0 : r.uniform(0.1, 4);
        Q.SetValue(gp_Cone(a, p2, p1));
        break;
      }
      case 3: p1 = r.uniform(0.1, 5); Q.SetValue(gp_Sphere(a, p1)); break;
      default: p1 = r.uniform(0.5, 6); p2 = r.uniform(0.05, p1 * 1.2); Q.SetValue(gp_Torus(a, p1, p2)); break;
    }
    // Points: random, on the surface, on the axis, apex / centre / poles, on the torus major circle.
    std::vector<gp_Pnt> pts;
    for (int i = 0; i < 6; ++i) pts.push_back(gp_Pnt(r.uniform(-8, 8), r.uniform(-8, 8), r.uniform(-8, 8)));
    for (int i = 0; i < 6; ++i) pts.push_back(Q.Value(r.uniform(-1, 7), r.uniform(-1.5, 1.5) * (k == 3 ? 1 : 3)));
    gp_Pnt O = a.Location();
    gp_XYZ D = a.Direction().XYZ();
    pts.push_back(O);
    pts.push_back(gp_Pnt(O.XYZ() + r.uniform(-3, 3) * D));
    if (k == 2) pts.push_back(gp_Cone(a, p2, p1).Apex());
    if (k == 3) { pts.push_back(Q.Value(1.0, M_PI / 2)); pts.push_back(Q.Value(2.0, -M_PI / 2)); }
    if (k == 4) pts.push_back(gp_Pnt(O.XYZ() + p1 * a.XDirection().XYZ()));
    std::vector<double> uvs;
    for (int i = 0; i < 6; ++i) { uvs.push_back(r.uniform(-1, 7)); uvs.push_back(r.uniform(-1.6, 1.6) * (k == 3 ? 1 : 3)); }
    if (k == 2) { uvs.push_back(1.0); uvs.push_back(-p1 / std::sin(p2)); }
    if (k == 3) { uvs.push_back(0.5); uvs.push_back(M_PI / 2); }
    Rec rec;
    for (const gp_Pnt &P : pts) {
      rec.q([&](V &t) { t << Q.Distance(P); });
      rec.q([&](V &t) { t << Q.Gradient(P); });
      rec.q([&](V &t) { double d; gp_Vec g; Q.ValAndGrad(P, d, g); t << d << g; });
      rec.q([&](V &t) { t << Q.Normale(P); });
      rec.q([&](V &t) { double u, v; Q.Parameters(P, u, v); t << u << v; });
      rec.q([&](V &t) { t << IntSurf_QuadricTool::Value(Q, P.X(), P.Y(), P.Z()); });
    }
    for (size_t i = 0; i < uvs.size(); i += 2) {
      double u = uvs[i], v = uvs[i + 1];
      rec.q([&](V &t) { t << Q.Value(u, v); });
      rec.q([&](V &t) { gp_Pnt p; gp_Vec d1, d2; Q.D1(u, v, p, d1, d2); t << p << d1 << d2; });
      rec.q([&](V &t) { t << Q.DN(u, v, 1, 0) << Q.DN(u, v, 0, 1) << Q.DN(u, v, 1, 1) << Q.DN(u, v, 2, 1); });
      rec.q([&](V &t) { t << Q.Normale(u, v); });
    }
    rec.q([&](V &t) { t << IntSurf_QuadricTool::Tolerance(Q); });
    std::vector<double> pv;
    for (auto &P : pts) { pv.push_back(P.X()); pv.push_back(P.Y()); pv.push_back(P.Z()); }
    out.case_("{\"op\":\"quad\",\"k\":" + std::to_string(k) + ",\"a\":" + fr.json() + ",\"r\":" + oracle::arr({p1, p2}) +
              ",\"p\":" + oracle::arr(pv) + ",\"uv\":" + oracle::arr(uvs) + "," + rec.json() + "}");
  }
}

static void transV(const IntSurf_Transition &t, std::vector<int> &o) {
  o.push_back((int)t.TransitionType());
  if (t.TransitionType() != IntSurf_Undecided) o.push_back(t.IsTangent());
  if (t.TransitionType() == IntSurf_Touch) { o.push_back((int)t.Situation()); o.push_back(t.IsOpposite()); }
}

static void transitions(oracle::Out &out) {
  Rng r(0x7a2a5);
  for (int c = 0; c < 3000; ++c) {
    gp_Vec t1(rdir(r)), t2(rdir(r));
    t1 *= r.uniform(0.01, 10);
    t2 *= r.uniform(0.01, 10);
    gp_Dir n = rdir(r);
    switch (c % 10) {
      case 0: t1 *= 1e-8; break;                                       // TgFirst <= Confusion
      case 1: t2 *= 1e-8; break;                                       // TgSecond <= Confusion
      case 2: t2 = t1 * r.uniform(-3, 3); break;                       // parallel / opposite
      case 3: t2 = t1 * r.uniform(0.5, 2) + gp_Vec(rdir(r)) * (t1.Magnitude() * 1e-13); break;  // near parallel
      case 4: { n = gp_Dir(t1.Crossed(t2)); gp_Vec w = t2 + gp_Vec(n) * 0.3; t2 = w; break; }  // yu sign
      case 5: {                                                        // |yu| near 1e-4
        gp_Dir m(t1.Crossed(t2));
        gp_Vec perp = gp_Vec(m).Crossed(t1).Normalized();
        double s = r.uniform(0.5e-4, 2e-4);
        t2 = gp_Vec(t1).Normalized() * std::cos(s) + perp * std::sin(s);
        n = m;
        break;
      }
      case 6: n = gp_Dir(t1.Crossed(t2).Crossed(t1)); break;          // normal in the tangents' plane: yu = 0
      default: break;
    }
    IntSurf_Transition a, b;
    IntSurf::MakeTransition(t1, t2, n, a, b);
    std::vector<int> o;
    transV(a, o);
    transV(b, o);
    V in;
    in << t1 << t2 << n;
    out.case_("{\"op\":\"trans\",\"in\":" + in.str() + ",\"t\":" + ints(o) + "}");
  }
}

int main() {
  oracle::Out out;
  out.begin("intss_tools_quad");
  quadrics(out);
  transitions(out);
  out.end();
}
