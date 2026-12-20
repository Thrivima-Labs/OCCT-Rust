// Oracle for occt-intss "tools" (surface tools; intss_tools_quad.cpp has the quadrics): IntSurf_Quadric (every query) and IntSurf_QuadricTool::Tolerance,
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

static int stateI(TopAbs_State s) { return (int)s; }

static void surfaces(oracle::Out &out) {
  Rng r(0x70901);
  for (int c = 0; c < 500; ++c) {
    int k = c % 14;
    std::string name, text;
    Handle(Geom_Surface) S0 = rsurface(r, k, name);
    Handle(Geom_Surface) S = roundTrip(S0, text);
    double U1, U2, V1, V2;
    S->Bounds(U1, U2, V1, V2);
    // Adaptor bounds: natural, sub-range, half-infinite, RealFirst/RealLast exactly.
    int bm = (int)(r.next() % 6);
    double b[4] = {U1, U2, V1, V2};
    auto fin = [](double x, double d) { return Precision::IsInfinite(x) ? d : x; };
    if (bm == 1 || bm == 2) {
      double a1 = fin(U1, -10), a2 = fin(U2, 10), c1 = fin(V1, -10), c2 = fin(V2, 10);
      double s = r.uniform(0, 0.4), e = r.uniform(0.6, 1);
      b[0] = a1 + s * (a2 - a1); b[1] = a1 + e * (a2 - a1);
      s = r.uniform(0, 0.4); e = r.uniform(0.6, 1);
      b[2] = c1 + s * (c2 - c1); b[3] = c1 + e * (c2 - c1);
    } else if (bm == 3 && (k == 0 || k == 1 || k == 2 || k == 8)) {
      if (k == 0) { b[0] = -Precision::Infinite(); b[1] = r.uniform(-1, 3); }
      b[2] = r.uniform(-2, 0);
      b[3] = r.next() % 2 ? Precision::Infinite() : V2;
    } else if (bm == 4 && (k == 0 || k == 1 || k == 2 || k == 8)) {
      if (k == 0) { b[0] = RealFirst(); b[1] = r.next() % 2 ? RealLast() : 2.0; }
      b[2] = r.next() % 2 ? RealFirst() : -1.0;
      b[3] = RealLast();
    } else if (bm == 5 && k == 2) {
      b[2] = 0.5; b[3] = Precision::Infinite();  // cone bounded in U only below: apex line
      if (r.next() % 2) { b[2] = -Precision::Infinite(); b[3] = 0.5; }
    }
    Handle(GeomAdaptor_Surface) A = new GeomAdaptor_Surface(S, b[0], b[1], b[2], b[3]);
    Rec rec;
    // HSurfaceTool
    rec.q([&](V &t) { t << Adaptor3d_HSurfaceTool::NbSamplesU(A) << Adaptor3d_HSurfaceTool::NbSamplesV(A); });
    for (int i = 0; i < 4; ++i) {
      double f = A->FirstUParameter(), l = A->LastUParameter();
      double u1 = i == 0 ? f : fin(f, -10) + r.uniform(0, 0.5) * (fin(l, 10) - fin(f, -10));
      double u2 = i == 0 ? l : u1 + r.uniform(0.01, 1) * (fin(l, 10) - u1);
      double fv = A->FirstVParameter(), lv = A->LastVParameter();
      double v1 = i == 0 ? fv : fin(fv, -10) + r.uniform(0, 0.5) * (fin(lv, 10) - fin(fv, -10));
      double v2 = i == 0 ? lv : v1 + r.uniform(0.01, 1) * (fin(lv, 10) - v1);
      rec.q([&](V &t) {
        t << u1 << u2 << v1 << v2 << Adaptor3d_HSurfaceTool::NbSamplesU(A, u1, u2)
          << Adaptor3d_HSurfaceTool::NbSamplesV(A, v1, v2);
      });
    }
    // TopolTool
    Handle(Adaptor3d_TopolTool) T = new Adaptor3d_TopolTool(A);
    std::vector<Handle(Adaptor2d_Curve2d)> arcs;
    for (T->Init(); T->More(); T->Next()) arcs.push_back(T->Value());
    rec.q([&](V &t) { t << (double)arcs.size(); });
    for (auto &arc : arcs) {
      rec.q([&](V &t) {
        gp_Lin2d l = arc->Line();
        t << l.Location() << l.Direction() << arc->FirstParameter() << arc->LastParameter();
      });
      T->Initialize(arc);
      rec.q([&](V &t) {
        int n = 0;
        for (T->InitVertexIterator(); T->MoreVertex(); T->NextVertex()) ++n;
        t << (double)n;
        for (T->InitVertexIterator(); T->MoreVertex(); T->NextVertex()) {
          Handle(Adaptor3d_HVertex) vx = T->Vertex();
          t << vx->Value() << (double)T->Orientation(vx) << vx->Resolution(arc) << vx->Parameter(arc);
        }
      });
    }
    // Classify on random points, on and near each bound.
    std::vector<double> cl;
    double cb[4] = {fin(b[0], -50), fin(b[1], 50), fin(b[2], -50), fin(b[3], 50)};
    if (cb[1] - cb[0] > 1e4) { cb[0] = -50; cb[1] = 50; }
    if (cb[3] - cb[2] > 1e4) { cb[2] = -50; cb[3] = 50; }
    for (int i = 0; i < 24; ++i) {
      double tol = (i % 3 == 0) ? 1e-7 : (i % 3 == 1) ? 1e-3 : 0.1;
      double u = r.uniform(cb[0] - 1, cb[1] + 1), v = r.uniform(cb[2] - 1, cb[3] + 1);
      int m = i % 8;
      double off = (r.next() % 2 ? 1 : -1) * tol * (m < 4 ? r.uniform(0, 0.99) : r.uniform(1.01, 3));
      if (m == 0 || m == 4) u = cb[0] + off;
      if (m == 1 || m == 5) u = cb[1] + off;
      if (m == 2 || m == 6) v = cb[2] + off;
      if (m == 3 || m == 7) v = cb[3] + off;
      if (i == 23) { u = cb[0]; v = cb[2]; }
      cl.push_back(u); cl.push_back(v); cl.push_back(tol);
      rec.q([&](V &t) {
        gp_Pnt2d P(u, v);
        t << (double)stateI(T->Classify(P, tol)) << (double)T->IsThePointOn(P, tol);
      });
    }
    rec.q([&](V &t) { t << (double)T->DomainIsInfinite() << (double)T->IsUniformSampling(); });
    rec.q([&](V &t) { t << (double)T->NbSamplesU() << (double)T->NbSamplesV() << (double)T->NbSamples(); });
    int ns = T->NbSamples();
    for (int i = 1; i <= std::min(ns, 150); i += (ns > 150 ? 3 : 1))
      rec.q([&](V &t) { gp_Pnt2d p2; gp_Pnt p3; T->SamplePoint(i, p2, p3); t << (double)i << p2 << p3; });
    if (A->GetType() == GeomAbs_Cone)
      rec.q([&](V &t) { double u, v; Adaptor3d_TopolTool::GetConeApexParam(A->Cone(), u, v); t << u << v; });
    std::vector<double> sp;
    for (int pass = 0; pass < 2; ++pass) {
      double defl = pass == 0 ? r.uniform(0.001, 0.2) : r.uniform(0.2, 2);
      int nu = 5 + (int)(r.next() % 8), nv = 5 + (int)(r.next() % 8);
      sp.push_back(defl); sp.push_back(nu); sp.push_back(nv);
      bool ok = true;
      rec.q([&](V &t) {
        try { T->SamplePnts(defl, nu, nv); } catch (Standard_Failure &) { ok = false; throw; }
        int nsu = T->NbSamplesU(), nsv = T->NbSamplesV();
        t << (double)nsu << (double)nsv;
        NCollection_Array1<double> up(1, nsu), vp(1, nsv);
        T->UParameters(up);
        T->VParameters(vp);
        for (int i = 1; i <= nsu; ++i) t << up(i);
        for (int i = 1; i <= nsv; ++i) t << vp(i);
      });
      if (!ok) break;
      int n = T->NbSamples();
      for (int i = 1; i <= n; i += 1 + n / 60)
        rec.q([&](V &t) { gp_Pnt2d p2; gp_Pnt p3; T->SamplePoint(i, p2, p3); t << (double)i << p2 << p3; });
    }
    out.case_("{\"op\":\"surf\",\"name\":\"" + name + "\",\"brep\":" + jstr(text) + ",\"b\":" +
              oracle::arr({b[0], b[1], b[2], b[3]}) + ",\"cl\":" + oracle::arr(cl) + ",\"sp\":" + oracle::arr(sp) +
              "," + rec.json() + "}");
  }
}

int main() {
  oracle::Out out;
  out.begin("intss_tools_surf");
  surfaces(out);
  out.end();
}
