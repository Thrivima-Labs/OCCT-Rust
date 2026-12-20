// Oracle for GeomLib_CheckCurveOnSurface: Line/Line, Circle/Circle, Ellipse/Ellipse (exact analytic branches),
// free-form BSpline 3D + BSpline/Line 2D on planes/cylinders/spheres/B-spline surfaces (PSO + NewtonMinimum),
// and range-error cases (error_status == 2).
#include "projapprox_common.hxx"
#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <GeomLib_CheckCurveOnSurface.hxx>
#include <Geom_BSplineSurface.hxx>

using namespace pa;

namespace {
occ::handle<Geom_Surface> makeBSurf(Rng &r, V &senc) {
  int du = 2 + (int)(r.next() % 2), dv = 2 + (int)(r.next() % 2);
  int nu = du + 1 + (int)(r.next() % 2), nv = dv + 1 + (int)(r.next() % 2);
  int nku = nu - du + 1, nkv = nv - dv + 1;
  NCollection_Array1<double> ku(1, nku), kv(1, nkv);
  NCollection_Array1<int> mu(1, nku), mv(1, nkv);
  for (int i = 1; i <= nku; ++i) { ku(i) = (double)(i - 1) / (nku - 1); mu(i) = (i == 1 || i == nku) ? du + 1 : 1; }
  for (int i = 1; i <= nkv; ++i) { kv(i) = (double)(i - 1) / (nkv - 1); mv(i) = (i == 1 || i == nkv) ? dv + 1 : 1; }
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j)
      poles(i, j) = gp_Pnt((i - 1) * 2.0, (j - 1) * 2.0, r.uniform(-1.5, 1.5));
  put(senc, 5.0, (double)du, (double)dv, (double)nu, (double)nv, (double)nku, (double)nkv);
  for (int i = 1; i <= nku; ++i) put(senc, ku(i), (double)mu(i));
  for (int i = 1; i <= nkv; ++i) put(senc, kv(i), (double)mv(i));
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) put(senc, poles(i, j));
  return new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
}

occ::handle<Geom_Surface> decSurf(const V &a, size_t &idx) {
  int k = (int)a[idx++];
  if (k == 5) {
    int du = (int)a[idx++], dv = (int)a[idx++], nu = (int)a[idx++], nv = (int)a[idx++];
    int nku = (int)a[idx++], nkv = (int)a[idx++];
    NCollection_Array1<double> ku(1, nku), kv(1, nkv);
    NCollection_Array1<int> mu(1, nku), mv(1, nkv);
    for (int i = 1; i <= nku; ++i) { ku(i) = a[idx++]; mu(i) = (int)a[idx++]; }
    for (int i = 1; i <= nkv; ++i) { kv(i) = a[idx++]; mv(i) = (int)a[idx++]; }
    NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
    for (int i = 1; i <= nu; ++i)
      for (int j = 1; j <= nv; ++j) {
        double x = a[idx++], y = a[idx++], z = a[idx++];
        poles(i, j) = gp_Pnt(x, y, z);
      }
    return new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
  }
  gp_Ax3 ax = rdAx3(&a[idx]); idx += 12;
  double r1 = a[idx++], r2 = a[idx++];
  return surface(k, ax, r1, r2);
}

void enc2dLine(V &e, double x, double y, double dx, double dy) { put(e, 0.0, x, y, dx, dy); }
void enc2dBS(V &e, const occ::handle<Geom2d_BSplineCurve> &b) {
  put(e, 1.0, (double)b->Degree(), (double)b->NbKnots(), (double)b->NbPoles());
  for (int i = 1; i <= b->NbKnots(); ++i) put(e, b->Knot(i), (double)b->Multiplicity(i));
  for (int i = 1; i <= b->NbPoles(); ++i) put(e, b->Pole(i).X(), b->Pole(i).Y());
}
occ::handle<Geom2d_Curve> dec2d(const V &a, size_t &idx) {
  int k = (int)a[idx++];
  if (k == 0) {
    double x = a[idx++], y = a[idx++], dx = a[idx++], dy = a[idx++];
    return new Geom2d_Line(gp_Pnt2d(x, y), gp_Dir2d(dx, dy));
  }
  int deg = (int)a[idx++], nk = (int)a[idx++], np = (int)a[idx++];
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  for (int i = 1; i <= nk; ++i) { knots(i) = a[idx++]; mults(i) = (int)a[idx++]; }
  NCollection_Array1<gp_Pnt2d> poles(1, np);
  for (int i = 1; i <= np; ++i) { double x = a[idx++], y = a[idx++]; poles(i) = gp_Pnt2d(x, y); }
  return new Geom2d_BSplineCurve(poles, knots, mults, deg, false);
}
} // namespace

int main() {
  Writer w("projapprox_check_cos");
  Runner run{w};
  Rng r(0xC05C4ECCu);

  // 1. Line/Line on Plane (analytic exact branch)
  for (int n = 0; n < 80; ++n) {
    gp_Ax3 ax = ax3(r);
    double t1 = r.uniform(-5, 0), t2 = t1 + r.uniform(0.5, 10);
    gp_Pnt p = ElSLib::Value(r.uniform(-5, 5), r.uniform(-5, 5), gp_Pln(ax)).Translated(r.uniform(-1, 1) * gp_Vec(ax.Direction()));
    gp_Dir d = dir(r);
    double a2 = r.uniform(-M_PI, M_PI);
    double dx = std::cos(a2), dy = std::sin(a2);
    double px = r.uniform(-5, 5), py = r.uniform(-5, 5);
    double tol_range = 1e-7;
    V in;
    put(in, 0.0, ax, 0.0, 0.0);
    enc2dLine(in, px, py, dx, dy);
    put(in, t1, t2, t1, t2, tol_range);
    put(in, 0.0, gp_Ax1(p, d));
    run("cos_line_plane", in, [&] {
      size_t idx = 0;
      auto s = decSurf(in, idx);
      auto c2d = dec2d(in, idx);
      double c2f = in[idx++], c2l = in[idx++], c3f = in[idx++], c3l = in[idx++], tr = in[idx++];
      V cenc(in.begin() + idx, in.end());
      auto c3d = decode(cenc);
      auto hs = new GeomAdaptor_Surface(s);
      auto h2 = new Geom2dAdaptor_Curve(c2d, c2f, c2l);
      auto h3 = new GeomAdaptor_Curve(c3d, c3f, c3l);
      auto hcos = new Adaptor3d_CurveOnSurface(h2, hs);
      GeomLib_CheckCurveOnSurface chk(h3, tr);
      chk.Perform(hcos);
      V o;
      put(o, (double)chk.ErrorStatus(), chk.IsDone() ? 1.0 : 0.0);
      if (chk.IsDone()) put(o, chk.MaxDistance(), chk.MaxParameter());
      return o;
    });
  }

  // 2. Circle/Circle on Plane (trig roots exact branch)
  for (int n = 0; n < 80; ++n) {
    gp_Ax3 ax = ax3(r);
    double rad = r.uniform(1, 10);
    double t1 = r.uniform(-2, 2), t2 = t1 + r.uniform(0.3, 6.0);
    gp_Pnt o3 = ax.Location().Translated(r.uniform(-1, 1) * gp_Vec(ax.Direction()) + r.uniform(-0.5, 0.5) * gp_Vec(ax.XDirection()));
    double rad3 = rad + r.uniform(-0.5, 0.5);
    double a2 = r.uniform(-M_PI, M_PI);
    double t1_2 = (n % 10 == 0) ? t1 + 0.1 : t1; // include range error cases
    V in;
    put(in, 0.0, ax, 0.0, 0.0);
    enc2dLine(in, 0.0, 0.0, 1.0, 0.0); // unused marker; we encode circle via op
    put(in, rad, a2, t1, t2, t1_2, t2, 1e-7);
    put(in, o3, ax.Direction(), ax.XDirection(), rad3);
    run("cos_circle_plane", in, [&] {
      size_t idx = 0;
      auto s = decSurf(in, idx);
      idx += 5;
      double rc = in[idx++], aa = in[idx++];
      double c2f = in[idx++], c2l = in[idx++], c3f = in[idx++], c3l = in[idx++], tr = in[idx++];
      gp_Pnt oo(in[idx], in[idx + 1], in[idx + 2]); idx += 3;
      gp_Dir zz = rdDir(&in[idx]); idx += 3;
      gp_Dir xx = rdDir(&in[idx]); idx += 3;
      double r3 = in[idx++];
      occ::handle<Geom2d_Curve> c2d = new Geom2d_Circle(gp_Ax22d(gp_Pnt2d(0, 0), gp_Dir2d(std::cos(aa), std::sin(aa))), rc);
      occ::handle<Geom_Curve> c3d = new Geom_Circle(gp_Ax2(oo, zz, xx), r3);
      auto hs = new GeomAdaptor_Surface(s);
      auto h2 = new Geom2dAdaptor_Curve(c2d, c2f, c2l);
      auto h3 = new GeomAdaptor_Curve(c3d, c3f, c3l);
      auto hcos = new Adaptor3d_CurveOnSurface(h2, hs);
      GeomLib_CheckCurveOnSurface chk(h3, tr);
      chk.Perform(hcos);
      V o;
      put(o, (double)chk.ErrorStatus(), chk.IsDone() ? 1.0 : 0.0);
      if (chk.IsDone()) put(o, chk.MaxDistance(), chk.MaxParameter());
      return o;
    });
  }

  // 3. Free-form BSpline 3D vs BSpline 2D on Cylinder/Sphere/BSplineSurface (PSO + NewtonMinimum)
  for (int n = 0; n < 80; ++n) {
    V senc;
    int sk = n % 3;
    occ::handle<Geom_Surface> s;
    if (sk == 2) {
      s = makeBSurf(r, senc);
    } else {
      gp_Ax3 ax = ax3(r);
      double r1 = r.uniform(2, 10), r2 = 0.0;
      int k = sk == 0 ? 1 : 3;
      put(senc, (double)k, ax, r1, r2);
      s = surface(k, ax, r1, r2);
    }
    int deg = 2 + (int)(r.next() % 2);
    int np = deg + 2;
    NCollection_Array1<gp_Pnt2d> p2(1, np);
    NCollection_Array1<gp_Pnt> p3(1, np);
    NCollection_Array1<double> kn(1, np - deg + 1);
    NCollection_Array1<int> mu(1, np - deg + 1);
    for (int i = 1; i <= kn.Length(); ++i) {
      kn(i) = (double)(i - 1) / (kn.Length() - 1);
      mu(i) = (i == 1 || i == kn.Length()) ? deg + 1 : 1;
    }
    for (int i = 1; i <= np; ++i) {
      double u = (sk == 2) ? r.uniform(0.05, 0.95) : r.uniform(0.1, 5.0);
      double v = (sk == 2) ? r.uniform(0.05, 0.95) : (sk == 1 ? r.uniform(-1.0, 1.0) : r.uniform(-3.0, 3.0));
      p2(i) = gp_Pnt2d(u, v);
      gp_Pnt sp = s->Value(u, v);
      p3(i) = gp_Pnt(sp.X() + r.uniform(-0.2, 0.2), sp.Y() + r.uniform(-0.2, 0.2), sp.Z() + r.uniform(-0.2, 0.2));
    }
    auto c2d = new Geom2d_BSplineCurve(p2, kn, mu, deg, false);
    auto c3d = new Geom_BSplineCurve(p3, kn, mu, deg, false);
    V in = senc;
    enc2dBS(in, c2d);
    put(in, 0.0, 1.0, 0.0, 1.0, 1e-7);
    encBS(in, c3d);
    run("cos_bspline", in, [&] {
      size_t idx = 0;
      auto ss = decSurf(in, idx);
      auto cc2 = dec2d(in, idx);
      double c2f = in[idx++], c2l = in[idx++], c3f = in[idx++], c3l = in[idx++], tr = in[idx++];
      V cenc(in.begin() + idx, in.end());
      auto cc3 = decode(cenc);
      auto hs = new GeomAdaptor_Surface(ss);
      auto h2 = new Geom2dAdaptor_Curve(cc2, c2f, c2l);
      auto h3 = new GeomAdaptor_Curve(cc3, c3f, c3l);
      auto hcos = new Adaptor3d_CurveOnSurface(h2, hs);
      GeomLib_CheckCurveOnSurface chk(h3, tr);
      chk.Perform(hcos);
      V o;
      put(o, (double)chk.ErrorStatus(), chk.IsDone() ? 1.0 : 0.0);
      if (chk.IsDone()) put(o, chk.MaxDistance(), chk.MaxParameter());
      return o;
    });
  }
  return 0;
}
