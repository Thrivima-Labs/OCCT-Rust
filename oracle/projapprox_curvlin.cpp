// Oracle for Approx_CurvlinFunc and Approx_CurvilinearParameter (cases 1, 2, 3).
#include "projapprox_common.hxx"
#include <Approx_CurvlinFunc.hxx>
#include <Approx_CurvilinearParameter.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>

using namespace pa;

int main() {
  Writer w("projapprox_curvlin");
  Runner run{w};
  Rng r(0xC047141Cu);
  static const GeomAbs_Shape orders[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2};

  // Case 1: 3D curve (circle arc, ellipse arc, BSpline)
  for (int n = 0; n < 60; ++n) {
    V enc;
    occ::handle<Geom_Curve> c;
    int kind = n % 3;
    if (kind == 0) {
      gp_Ax2 ax(pnt(r), dir(r));
      double rad = r.uniform(1, 10);
      put(enc, 1.0); put(enc, ax); put(enc, rad);
      c = new Geom_TrimmedCurve(new Geom_Circle(ax, rad), 0.2, 3.8);
    } else if (kind == 1) {
      gp_Ax2 ax(pnt(r), dir(r));
      double a = r.uniform(3, 10), b = r.uniform(0.5, a - 0.2);
      put(enc, 2.0); put(enc, ax); put(enc, a, b);
      c = new Geom_TrimmedCurve(new Geom_Ellipse(ax, a, b), 0.1, 4.5);
    } else {
      int deg = 3, np = 5;
      NCollection_Array1<gp_Pnt> p(1, np);
      NCollection_Array1<double> kn(1, 3);
      NCollection_Array1<int> mu(1, 3);
      kn(1) = 0.0; kn(2) = 0.4; kn(3) = 1.0;
      mu(1) = 4; mu(2) = 1; mu(3) = 4;
      for (int i = 1; i <= np; ++i) p(i) = gp_Pnt((i - 1) * 2.0 + r.uniform(-0.3, 0.3), r.uniform(-2, 2), r.uniform(-2, 2));
      occ::handle<Geom_BSplineCurve> bs = new Geom_BSplineCurve(p, kn, mu, deg, false);
      encBS(enc, bs);
      c = bs;
    }
    double f = c->FirstParameter(), l = c->LastParameter();
    double tol = std::pow(10.0, r.uniform(-5, -2));
    int oi = (int)(r.next() % 3);
    int max_deg = 6 + (int)(r.next() % 5);
    int max_seg = 10 + (int)(r.next() % 15);
    V in;
    put(in, f, l, tol, (double)oi, (double)max_deg, (double)max_seg);
    in.insert(in.end(), enc.begin(), enc.end());
    run("curvlin_case1", in, [&] {
      double cf = in[0], cl = in[1], t = in[2];
      int ord = (int)in[3], md = (int)in[4], ms = (int)in[5];
      V cenc(in.begin() + 6, in.end());
      auto cc = decode(cenc);
      occ::handle<GeomAdaptor_Curve> hac = new GeomAdaptor_Curve(cc, cf, cl);
      Approx_CurvlinFunc fn(hac, t / 10.0);
      Approx_CurvilinearParameter cp(hac, t, orders[ord], md, ms);
      V o;
      put(o, fn.GetLength(), cp.IsDone() ? 1.0 : 0.0, cp.HasResult() ? 1.0 : 0.0, cp.MaxError3d());
      if (cp.HasResult() && !cp.Curve3d().IsNull()) put3dBS(o, cp.Curve3d());
      return o;
    });
  }

  // Case 2: 2D line on cylinder / sphere / cone
  for (int n = 0; n < 45; ++n) {
    int k = 1 + (n % 3); // 1 cyl, 2 cone, 3 sphere
    gp_Ax3 ax; double r1, r2;
    genSurface(r, k, ax, r1, r2);
    double x0 = r.uniform(0, 3), y0 = (k == 3) ? r.uniform(-0.8, 0.8) : r.uniform(-2, 2);
    double ang = r.uniform(-M_PI, M_PI);
    double dx = std::cos(ang), dy = std::sin(ang);
    double t1 = 0.0, t2 = (k == 3) ? r.uniform(0.3, 0.6) : r.uniform(0.5, 2.5);
    double tol = std::pow(10.0, r.uniform(-5, -2));
    int oi = (int)(r.next() % 3);
    int md = 6 + (int)(r.next() % 5), ms = 10 + (int)(r.next() % 15);
    V in;
    put(in, (double)k, ax, r1, r2, x0, y0, dx, dy, t1, t2, tol, (double)oi, (double)md, (double)ms);
    run("curvlin_case2", in, [&] {
      int sk = (int)in[0];
      gp_Ax3 a = rdAx3(&in[1]);
      double rr1 = in[13], rr2 = in[14];
      double px = in[15], py = in[16], ddx = in[17], ddy = in[18];
      double u1 = in[19], u2 = in[20], t = in[21];
      int ord = (int)in[22], mdeg = (int)in[23], mseg = (int)in[24];
      occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(surface(sk, a, rr1, rr2));
      occ::handle<Geom2d_Curve> c2 = new Geom2d_Line(gp_Pnt2d(px, py), gp_Dir2d(ddx, ddy));
      occ::handle<Geom2dAdaptor_Curve> hc2 = new Geom2dAdaptor_Curve(c2, u1, u2);
      Approx_CurvilinearParameter cp(hc2, hs, t, orders[ord], mdeg, mseg);
      V o;
      put(o, cp.IsDone() ? 1.0 : 0.0, cp.HasResult() ? 1.0 : 0.0, cp.MaxError3d(), cp.MaxError2d1());
      if (cp.HasResult() && !cp.Curve3d().IsNull()) put3dBS(o, cp.Curve3d());
      if (cp.HasResult() && !cp.Curve2d1().IsNull()) put2dBS(o, cp.Curve2d1());
      return o;
    });
  }

  // Case 3: curve on two surfaces (cyl + plane)
  for (int n = 0; n < 30; ++n) {
    gp_Ax3 a1, a2; double r1, r2, p1, p2;
    genSurface(r, 1, a1, r1, r2);
    genSurface(r, 0, a2, p1, p2);
    double x0 = r.uniform(0, 3), y0 = r.uniform(-2, 2);
    double ang1 = r.uniform(-M_PI, M_PI), ang2 = r.uniform(-M_PI, M_PI);
    double t1 = 0.0, t2 = r.uniform(0.5, 2.0);
    double tol = std::pow(10.0, r.uniform(-4, -2));
    int oi = (int)(r.next() % 3);
    V in;
    put(in, a1, r1, a2, x0, y0, std::cos(ang1), std::sin(ang1), std::cos(ang2), std::sin(ang2), t1, t2, tol, (double)oi);
    run("curvlin_case3", in, [&] {
      size_t i = 0;
      auto nextAx3 = [&] { gp_Ax3 ax = rdAx3(&in[i]); i += 12; return ax; };
      gp_Ax3 ax1 = nextAx3(); double rad1 = in[i++];
      gp_Ax3 ax2 = nextAx3();
      double px = in[i++], py = in[i++], dx1 = in[i++], dy1 = in[i++], dx2 = in[i++], dy2 = in[i++];
      double u1 = in[i++], u2 = in[i++], t = in[i++];
      int ord = (int)in[i++];
      occ::handle<GeomAdaptor_Surface> hs1 = new GeomAdaptor_Surface(surface(1, ax1, rad1, 0));
      occ::handle<GeomAdaptor_Surface> hs2 = new GeomAdaptor_Surface(surface(0, ax2, 0, 0));
      occ::handle<Geom2dAdaptor_Curve> hc1 = new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(px, py), gp_Dir2d(dx1, dy1)), u1, u2);
      occ::handle<Geom2dAdaptor_Curve> hc2 = new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(px, py), gp_Dir2d(dx2, dy2)), u1, u2);
      Approx_CurvilinearParameter cp(hc1, hs1, hc2, hs2, t, orders[ord], 8, 12);
      V o;
      put(o, cp.IsDone() ? 1.0 : 0.0, cp.HasResult() ? 1.0 : 0.0, cp.MaxError3d(), cp.MaxError2d1(), cp.MaxError2d2());
      if (cp.HasResult() && !cp.Curve3d().IsNull()) put3dBS(o, cp.Curve3d());
      if (cp.HasResult() && !cp.Curve2d1().IsNull()) put2dBS(o, cp.Curve2d1());
      if (cp.HasResult() && !cp.Curve2d2().IsNull()) put2dBS(o, cp.Curve2d2());
      return o;
    });
  }
  return 0;
}
