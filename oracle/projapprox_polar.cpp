// Oracle for ProjLib_ComputeApproxOnPolarSurface: curves on cylinders, cones, spheres, tori, and B-spline
// surfaces (with and without explicit initial 2D curves).
#include "projapprox_common.hxx"
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BSplineSurface.hxx>
#include <ProjLib_ComputeApproxOnPolarSurface.hxx>

using namespace pa;

namespace {
occ::handle<Geom_BSplineSurface> genBSurf(Rng &r, V &senc) {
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
      poles(i, j) = gp_Pnt((i - 1) * 2.0, (j - 1) * 2.0, r.uniform(-1.0, 1.0));
  put(senc, (double)du, (double)dv, (double)nu, (double)nv, (double)nku, (double)nkv);
  for (int i = 1; i <= nku; ++i) put(senc, ku(i), (double)mu(i));
  for (int i = 1; i <= nkv; ++i) put(senc, kv(i), (double)mv(i));
  for (int i = 1; i <= nu; ++i)
    for (int j = 1; j <= nv; ++j) put(senc, poles(i, j));
  return new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
}
} // namespace

int main() {
  Writer w("projapprox_polar");
  Runner run{w};
  Rng r(0x901A45CFu);

  // Analytic surfaces: cyl, cone, sphere, torus with B-spline curves on surface
  for (int k = 1; k <= 4; ++k) {
    for (int n = 0; n < 35; ++n) {
      gp_Ax3 a; double r1, r2;
      genSurface(r, k, a, r1, r2);
      V enc;
      bool ok = false;
      for (int tries = 0; tries < 20 && !ok; ++tries) {
        enc.clear();
        ok = genSurfaceBSpline(r, enc, k, a, r1, r2, 0.0);
      }
      if (!ok) continue;
      double tol = std::pow(10.0, r.uniform(-5, -2));
      V in;
      put(in, (double)k, a, r1, r2, tol);
      in.insert(in.end(), enc.begin(), enc.end());
      run("polar_elem", in, [&] {
        int sk = (int)in[0];
        gp_Ax3 ax = rdAx3(&in[1]);
        double rr1 = in[13], rr2 = in[14], t = in[15];
        V cenc(in.begin() + 16, in.end());
        auto cc = decode(cenc);
        occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(cc);
        occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(surface(sk, ax, rr1, rr2));
        ProjLib_ComputeApproxOnPolarSurface p;
        p.SetTolerance(t);
        p.SetMaxSegments(50);
        p.Perform(hc, hs);
        V o;
        put(o, p.IsDone() ? 1.0 : 0.0, p.BSpline().IsNull() ? 1.0 : 0.0, p.Tolerance());
        if (!p.BSpline().IsNull()) put2dBS(o, p.BSpline());
        return o;
      });
    }
  }

  // B-spline surfaces with B-spline curves interpolated on them
  for (int n = 0; n < 40; ++n) {
    V senc;
    auto bs = genBSurf(r, senc);
    int np = 6;
    double u0 = r.uniform(0.1, 0.35), v0 = r.uniform(0.1, 0.35);
    double u1 = r.uniform(0.65, 0.9), v1 = r.uniform(0.65, 0.9);
    occ::handle<TColgp_HArray1OfPnt> pts = new TColgp_HArray1OfPnt(1, np);
    for (int i = 1; i <= np; ++i) {
      double s = (i - 1) / double(np - 1);
      pts->SetValue(i, bs->Value(u0 + (u1 - u0) * s, v0 + (v1 - v0) * s + 0.05 * std::sin(5.0 * s)));
    }
    GeomAPI_Interpolate interp(pts, false, 1e-8);
    interp.Perform();
    if (!interp.IsDone()) continue;
    auto c = interp.Curve();
    double tol = std::pow(10.0, r.uniform(-4, -2));
    V in = senc;
    put(in, tol);
    encBS(in, c);
    run("polar_bspline", in, [&] {
      size_t idx = 0;
      int du = (int)in[idx++], dv = (int)in[idx++], nu = (int)in[idx++], nv = (int)in[idx++];
      int nku = (int)in[idx++], nkv = (int)in[idx++];
      NCollection_Array1<double> ku(1, nku), kv(1, nkv);
      NCollection_Array1<int> mu(1, nku), mv(1, nkv);
      for (int i = 1; i <= nku; ++i) { ku(i) = in[idx++]; mu(i) = (int)in[idx++]; }
      for (int i = 1; i <= nkv; ++i) { kv(i) = in[idx++]; mv(i) = (int)in[idx++]; }
      NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
      for (int i = 1; i <= nu; ++i)
        for (int j = 1; j <= nv; ++j) {
          double x = in[idx++], y = in[idx++], z = in[idx++];
          poles(i, j) = gp_Pnt(x, y, z);
        }
      double t = in[idx++];
      V cenc(in.begin() + idx, in.end());
      auto cc = decode(cenc);
      auto bss = new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
      occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(cc);
      occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(bss);
      ProjLib_ComputeApproxOnPolarSurface p;
      p.SetTolerance(t);
      p.SetMaxSegments(50);
      p.Perform(hc, hs);
      V o;
      put(o, p.IsDone() ? 1.0 : 0.0, p.BSpline().IsNull() ? 1.0 : 0.0, p.Tolerance());
      if (!p.BSpline().IsNull()) put2dBS(o, p.BSpline());
      return o;
    });
  }
  return 0;
}
