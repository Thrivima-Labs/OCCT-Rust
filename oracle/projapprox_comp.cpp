// Oracle for ProjLib_PrjResolve and ProjLib_CompProjectedCurve on cylinders, spheres, and B-spline surfaces.
#include "projapprox_common.hxx"
#include <Geom_BSplineSurface.hxx>
#include <ProjLib_CompProjectedCurve.hxx>
#include <ProjLib_PrjResolve.hxx>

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
  Writer w("projapprox_comp");
  Runner run{w};
  Rng r(0xC039701Du);

  // 1. ProjLib_PrjResolve (Fix = 1) on B-spline surfaces with lines close to them
  for (int n = 0; n < 60; ++n) {
    V senc;
    auto bs = genBSurf(r, senc);
    double u = r.uniform(0.15, 0.85), v = r.uniform(0.15, 0.85);
    gp_Pnt p = bs->Value(u, v);
    gp_Pnt p_off(p.X() + r.uniform(-0.1, 0.1), p.Y() + r.uniform(-0.1, 0.1), p.Z() + r.uniform(-0.2, 0.2));
    gp_Dir d = dir(r);
    double u0 = u + r.uniform(-0.08, 0.08), v0 = v + r.uniform(-0.08, 0.08);
    V in = senc;
    put(in, p_off, d, 0.0, u0, v0);
    run("prj_resolve", in, [&] {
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
      gp_Pnt po(in[idx], in[idx+1], in[idx+2]); idx += 3;
      gp_Dir dd = rdDir(&in[idx]); idx += 3;
      double t = in[idx++], iu = in[idx++], iv = in[idx++];
      auto bss = new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
      GeomAdaptor_Surface gs(bss);
      GeomAdaptor_Curve gc(new Geom_Line(gp_Ax1(po, dd)), -2.0, 2.0);
      ProjLib_PrjResolve pr(gc, gs, 1);
      pr.Perform(t, iu, iv, gp_Pnt2d(1e-7, 1e-7), gp_Pnt2d(0, 0), gp_Pnt2d(1, 1), 1e-10, true);
      V o;
      put(o, pr.IsDone() ? 1.0 : 0.0);
      if (pr.IsDone()) {
        auto s = pr.Solution();
        put(o, s.X(), s.Y());
      }
      return o;
    });
  }

  // 2. ProjLib_CompProjectedCurve on B-spline surfaces (no periodic splits)
  for (int n = 0; n < 30; ++n) {
    V senc;
    auto bs = genBSurf(r, senc);
    double u0 = r.uniform(0.15, 0.35), v0 = r.uniform(0.15, 0.35);
    double u1 = r.uniform(0.65, 0.85), v1 = r.uniform(0.65, 0.85);
    gp_Pnt a = bs->Value(u0, v0), b = bs->Value(u1, v1);
    gp_Vec ab(a, b);
    double len = ab.Magnitude();
    if (len < 1e-3) continue;
    gp_Dir d(ab);
    V in = senc;
    put(in, a, d, 0.0, len, 1e-5, 1e-5);
    run("comp_bspline", in, [&] {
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
      gp_Pnt pa(in[idx], in[idx+1], in[idx+2]); idx += 3;
      gp_Dir dd = rdDir(&in[idx]); idx += 3;
      double t1 = in[idx++], t2 = in[idx++], tu = in[idx++], tv = in[idx++];
      auto bss = new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv);
      occ::handle<GeomAdaptor_Surface> hs = new GeomAdaptor_Surface(bss);
      occ::handle<GeomAdaptor_Curve> hc = new GeomAdaptor_Curve(new Geom_Line(gp_Ax1(pa, dd)), t1, t2);
      ProjLib_CompProjectedCurve cp(hs, hc, tu, tv, -1.0);
      V o;
      put(o, (double)cp.NbCurves());
      for (int k = 1; k <= cp.NbCurves(); ++k) {
        double ud, uf;
        cp.Bounds(k, ud, uf);
        gp_Pnt2d sp; double ui, vi;
        put(o, ud, uf, cp.IsSinglePnt(k, sp) ? 1.0 : 0.0, cp.IsUIso(k, ui) ? 1.0 : 0.0, cp.IsVIso(k, vi) ? 1.0 : 0.0, cp.MaxDistance(k));
        for (int s = 0; s <= 4; ++s) {
          double tt = ud + (uf - ud) * s / 4.0;
          gp_Pnt2d p2 = cp.Value(tt);
          gp_Vec2d d1; gp_Pnt2d pp;
          cp.D1(tt, pp, d1);
          put(o, p2.X(), p2.Y(), d1.X(), d1.Y());
        }
      }
      return o;
    });
  }
  return 0;
}
