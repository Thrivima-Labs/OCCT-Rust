// Oracle for occt-intss "tools": IntPatch_HInterTool (surface sampling, arc sampling, Project), IntPatch_HCurve2dTool
// (NbSamples) and IntPatch_ArcFunction (Value, Derivative, Values, NbSamples, GetStateNumber / Valpoint) on the
// natural restrictions of every surface kind and on random 2D curves (lines, conics, Bezier, B-spline).
#include "intss_tools_common.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <IntPatch_ArcFunction.hxx>
#include <IntPatch_HCurve2dTool.hxx>
#include <IntPatch_HInterTool.hxx>
#include <IntSurf_Quadric.hxx>

using namespace tools;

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

/// A random quadric: kind, frame, radii, as in intss_tools_quad.cpp.
static IntSurf_Quadric rquadric(Rng &r, int k, std::string &js) {
  Frame fr = rframe(r, 3);
  gp_Ax3 a = fr.ax3();
  double p1 = 0, p2 = 0;
  IntSurf_Quadric Q;
  switch (k) {
    case 0: Q.SetValue(gp_Pln(a)); break;
    case 1: p1 = r.uniform(0.3, 4); Q.SetValue(gp_Cylinder(a, p1)); break;
    case 2: p2 = r.uniform(0.1, 1.3) * (r.next() % 2 ? 1 : -1); p1 = r.uniform(0, 3); Q.SetValue(gp_Cone(a, p2, p1)); break;
    case 3: p1 = r.uniform(0.3, 5); Q.SetValue(gp_Sphere(a, p1)); break;
    default: p1 = r.uniform(1, 5); p2 = r.uniform(0.2, p1 * 0.8); Q.SetValue(gp_Torus(a, p1, p2)); break;
  }
  js = "{\"k\":" + std::to_string(k) + ",\"a\":" + fr.json() + ",\"r\":" + oracle::arr({p1, p2}) + "}";
  return Q;
}

static void surfaces(oracle::Out &out) {
  Rng r(0xa2c5);
  for (int c = 0; c < 280; ++c) {
    int k = c % 14;
    std::string name, text;
    Handle(Geom_Surface) S = roundTrip(rsurface(r, k, name), text);
    double b[4];
    S->Bounds(b[0], b[1], b[2], b[3]);
    auto fin = [](double x, double d) { return Precision::IsInfinite(x) ? d : x; };
    int bm = (int)(r.next() % 4);
    if (bm == 1 || bm == 2) {
      double a1 = fin(b[0], -10), a2 = fin(b[1], 10), c1 = fin(b[2], -10), c2 = fin(b[3], 10);
      b[0] = a1 + r.uniform(0, 0.4) * (a2 - a1); b[1] = a1 + r.uniform(0.6, 1) * (a2 - a1);
      b[2] = c1 + r.uniform(0, 0.4) * (c2 - c1); b[3] = c1 + r.uniform(0.6, 1) * (c2 - c1);
    } else if (bm == 3 && (k == 0 || k == 1 || k == 2)) {
      if (k == 0) { b[0] = RealFirst(); b[1] = r.uniform(-1, 3); }
      b[2] = r.uniform(-2, 0);
      b[3] = RealLast();
    }
    Handle(GeomAdaptor_Surface) A = new GeomAdaptor_Surface(S, b[0], b[1], b[2], b[3]);
    Rec rec;
    IntPatch_HInterTool H;
    rec.q([&](V &t) {
      t << (double)IntPatch_HInterTool::NbSamplesU(A, 0, 0) << (double)IntPatch_HInterTool::NbSamplesV(A, 0, 0);
    });
    int m = 0;
    rec.q([&](V &t) { m = H.NbSamplePoints(A); t << (double)m; });
    for (int i = 1; i <= m; i += 1 + m / 80)
      rec.q([&](V &t) { double u, v; H.SamplePoint(A, i, u, v); t << (double)i << u << v; });
    // ArcFunction against a random quadric on each natural restriction.
    std::string qjs;
    IntSurf_Quadric Q = rquadric(r, (int)(r.next() % 5), qjs);
    Handle(Adaptor3d_TopolTool) T = new Adaptor3d_TopolTool(A);
    IntPatch_ArcFunction F;
    F.SetQuadric(Q);
    F.Set(Handle(Adaptor3d_Surface)(A));
    std::vector<double> prm;
    for (T->Init(); T->More(); T->Next()) {
      Handle(Adaptor2d_Curve2d) arc = T->Value();
      F.Set(arc);
      double f = arc->FirstParameter(), l = arc->LastParameter();
      double f2 = std::max(f, -20.0), l2 = std::min(l, 20.0);
      rec.q([&](V &t) {
        t << (double)IntPatch_HInterTool::NbSamplesOnArc(arc) << (double)F.NbSamples()
          << (double)IntPatch_HCurve2dTool::NbSamples(arc, f2, l2);
      });
      for (int i = 0; i < 5; ++i) {
        double x = f2 + r.uniform(0, 1) * (l2 - f2);
        prm.push_back(x);
        rec.q([&](V &t) { double y; F.Value(x, y); t << y << F.LastComputedPoint(); });
        rec.q([&](V &t) { double y; F.Derivative(x, y); t << y; });
        rec.q([&](V &t) { double y, d; F.Values(x, y, d); t << y << d; });
        rec.q([&](V &t) { int n = F.GetStateNumber(); t << (double)n << F.Valpoint(n); });
      }
      for (int i = 0; i < 3; ++i) {
        gp_Pnt2d P(r.uniform(fin(b[0], -10) - 1, fin(b[1], 10) + 1), r.uniform(fin(b[2], -10) - 1, fin(b[3], 10) + 1));
        prm.push_back(P.X()); prm.push_back(P.Y());
        rec.q([&](V &t) {
          double w; gp_Pnt2d pp;
          bool ok = IntPatch_HInterTool::Project(arc, P, w, pp);
          t << (double)ok;
          if (ok) t << w << pp;
        });
      }
    }
    out.case_("{\"op\":\"surf\",\"name\":\"" + name + "\",\"brep\":" + jstr(text) + ",\"b\":" +
              oracle::arr({b[0], b[1], b[2], b[3]}) + ",\"q\":" + qjs + ",\"prm\":" + oracle::arr(prm) + "," +
              rec.json() + "}");
  }
}

static void curves(oracle::Out &out) {
  Rng r(0xc2d);
  for (int c = 0; c < 1200; ++c) {
    int k = c % 8;
    Handle(Geom2d_Curve) C;
    V a;
    std::vector<double> kn;
    std::vector<int> mu;
    int deg = 0;
    gp_Pnt2d O(r.uniform(-3, 3), r.uniform(-3, 3));
    double ang = r.uniform(0, 6.28);
    gp_Ax2d ax(O, gp_Dir2d(std::cos(ang), std::sin(ang)));
    double R1 = r.uniform(0.5, 4), R2 = r.uniform(0.2, R1);
    a << O.X() << O.Y() << ax.Direction().X() << ax.Direction().Y() << R1 << R2;
    double f = 0, l = 0;
    switch (k) {
      case 0: C = new Geom2d_Line(ax); f = r.uniform(-5, 0); l = f + r.uniform(0.1, 8); break;
      case 1: C = new Geom2d_Circle(ax, R1); f = r.uniform(0, 3); l = f + r.uniform(0.1, 6.28); break;
      case 2: C = new Geom2d_Ellipse(ax, R1, R2); f = r.uniform(0, 3); l = f + r.uniform(0.1, 6.28); break;
      case 3: C = new Geom2d_Hyperbola(ax, R1, R2); f = r.uniform(-2, 0); l = f + r.uniform(0.1, 3); break;
      case 4: C = new Geom2d_Parabola(ax, R2); f = r.uniform(-3, 0); l = f + r.uniform(0.1, 5); break;
      case 5: case 6: {
        int np = 2 + (int)(r.next() % 7);
        bool rat = r.next() % 3 == 0;
        NCollection_Array1<gp_Pnt2d> poles(1, np);
        NCollection_Array1<double> w(1, np);
        for (int i = 1; i <= np; ++i) {
          poles(i) = gp_Pnt2d(i + r.uniform(-0.5, 0.5), r.uniform(-2, 2));
          w(i) = rat ? r.uniform(0.5, 2) : 1.0;
          a << poles(i).X() << poles(i).Y() << w(i);
        }
        if (k == 5) {
          C = rat ? new Geom2d_BezierCurve(poles, w) : new Geom2d_BezierCurve(poles);
          f = 0; l = 1;
        } else {
          deg = 1 + (int)(r.next() % std::min(np - 1, 4));
          int nk = np - deg + 1;
          NCollection_Array1<double> K(1, nk);
          NCollection_Array1<int> M(1, nk);
          double t = 0;
          for (int i = 1; i <= nk; ++i) { K(i) = t; t += r.uniform(0.2, 2); M(i) = 1; kn.push_back(K(i)); }
          M(1) = M(nk) = deg + 1;
          for (int i = 1; i <= nk; ++i) mu.push_back(M(i));
          C = rat ? new Geom2d_BSplineCurve(poles, w, K, M, deg) : new Geom2d_BSplineCurve(poles, K, M, deg);
          f = K(1); l = K(nk);
        }
        a << (rat ? 1.0 : 0.0);
        double d = l - f;
        if (r.next() % 2) { f += r.uniform(0, 0.3) * d; l -= r.uniform(0, 0.3) * d; }
        break;
      }
      default: C = new Geom2d_Line(ax); f = -Precision::Infinite(); l = r.next() % 2 ? 3.0 : Precision::Infinite(); break;
    }
    Handle(Geom2dAdaptor_Curve) A = new Geom2dAdaptor_Curve(C, f, l);
    Rec rec;
    rec.q([&](V &t) { t << (double)IntPatch_HInterTool::NbSamplesOnArc(A); });
    std::vector<double> in;
    for (int i = 0; i < 3; ++i) {
      double u0 = std::max(f, -50.0) + r.uniform(0, 0.5) * (std::min(l, 50.0) - std::max(f, -50.0));
      double u1 = i == 0 ? std::min(l, 50.0) : u0 + r.uniform(0, 1) * (std::min(l, 50.0) - u0);
      in.push_back(u0); in.push_back(u1);
      rec.q([&](V &t) { t << (double)IntPatch_HCurve2dTool::NbSamples(A, u0, u1); });
    }
    for (int i = 0; i < 6; ++i) {
      gp_Pnt2d P;
      if (i < 2 && !Precision::IsInfinite(f)) {
        gp_Pnt2d Q = A->Value(f + r.uniform(0, 1) * (std::min(l, 50.0) - f));
        P = gp_Pnt2d(Q.X() + r.uniform(-0.01, 0.01), Q.Y() + r.uniform(-0.01, 0.01));
      } else P = gp_Pnt2d(r.uniform(-6, 6), r.uniform(-6, 6));
      in.push_back(P.X()); in.push_back(P.Y());
      rec.q([&](V &t) {
        double w; gp_Pnt2d pp;
        bool ok = IntPatch_HInterTool::Project(A, P, w, pp);
        t << (double)ok;
        if (ok) t << w << pp;
      });
    }
    out.case_("{\"op\":\"c2d\",\"k\":" + std::to_string(k) + ",\"a\":" + a.str() + ",\"kn\":" + oracle::arr(kn) +
              ",\"mu\":" + ints(mu) + ",\"deg\":" + std::to_string(deg) + ",\"b\":" + oracle::arr({f, l}) +
              ",\"in\":" + oracle::arr(in) + "," + rec.json() + "}");
  }
}

int main() {
  oracle::Out out;
  out.begin("intss_tools_arc");
  surfaces(out);
  curves(out);
  out.end();
}
