// Oracle for occt-convert, GeomConvert surfaces (encodings in convert_geom.hxx).
#include "convert_geom.hxx"
#include <GeomConvert_CompBezierSurfacesToBSplineSurface.hxx>

int main() {
  Writer w;
  oracle::Rng r(0xc0c2);
  const Convert_ParameterisationType P[8] = {Convert_TgtThetaOver2, Convert_TgtThetaOver2_1, Convert_TgtThetaOver2_2,
                                             Convert_TgtThetaOver2_3, Convert_TgtThetaOver2_4, Convert_QuasiAngular,
                                             Convert_RationalC1, Convert_Polynomial};
  w.out.begin("convert_geom_surf");

  // s2b: SurfaceToBSplineSurface. in = [surface]
  for (int n = 0; n < 1400; ++n) {
    V in = genSurface(r);
    w("s2b", in, [&] {
      V o;
      Rd rd{in, 0};
      putS(o, GeomConvert::SurfaceToBSplineSurface(surface(rd)));
      return o;
    });
  }

  // ssplit: in = [form, a, b, c, d, flag1, flag2, tol, bspline surface]
  //   form 0: knots (FromUK1 ToUK2 FromVK1 ToVK2 SameU SameV); 1: knots one direction (K1 K2 USplit Same);
  //   form 2: parameters (U1 U2 V1 V2 SameU SameV, tol); 3: parameters one direction (P1 P2 USplit Same, tol)
  for (int n = 0; n < 800; ++n) {
    double uf, ul, vf, vl;
    V s = genBSurface(r, true, uf, ul, vf, vl);
    int form = (int)(r.next() % 4);
    int nuk = (int)s[8 + (size_t)(s[6] * s[7]) * 3 + (s[5] != 0 ? (size_t)(s[6] * s[7]) : 0)];
    size_t vki = 8 + (size_t)(s[6] * s[7]) * 3 + (s[5] != 0 ? (size_t)(s[6] * s[7]) : 0) + 1 + 2 * nuk;
    int nvk = (int)s[vki];
    V in = {(double)form};
    auto rb = [&] { return r.uniform(0, 1) < 0.5 ? 1.0 : 0.0; };
    if (form == 0) {
      put(in, (double)(int)(r.next() % (nuk + 1))); put(in, (double)(int)(r.next() % (nuk + 1)));
      put(in, (double)(int)(r.next() % (nvk + 1))); put(in, (double)(int)(r.next() % (nvk + 1)));
      put(in, rb()); put(in, rb()); put(in, 0);
    } else if (form == 1) {
      double us = rb();
      int nk = us != 0 ? nuk : nvk;
      put(in, (double)(int)(r.next() % (nk + 1))); put(in, (double)(int)(r.next() % (nk + 1))); put(in, 0); put(in, 0);
      put(in, us); put(in, rb()); put(in, 0);
    } else if (form == 2) {
      put(in, r.uniform(uf, ul)); put(in, r.uniform(uf, ul)); put(in, r.uniform(vf, vl)); put(in, r.uniform(vf, vl));
      put(in, rb()); put(in, rb()); put(in, 1e-9);
    } else {
      double us = rb();
      put(in, us != 0 ? r.uniform(uf, ul) : r.uniform(vf, vl)); put(in, us != 0 ? r.uniform(uf, ul) : r.uniform(vf, vl));
      put(in, 0); put(in, 0); put(in, us); put(in, rb()); put(in, r.uniform(0, 1) < 0.5 ? 1e-9 : 0.2);
    }
    in.insert(in.end(), s.begin(), s.end());
    w("ssplit", in, [&] {
      V o;
      Rd rd{in, 8};
      occ::handle<Geom_BSplineSurface> b = occ::down_cast<Geom_BSplineSurface>(surface(rd));
      occ::handle<Geom_BSplineSurface> res;
      switch (form) {
      case 0: res = GeomConvert::SplitBSplineSurface(b, (int)in[1], (int)in[2], (int)in[3], (int)in[4], in[5] != 0, in[6] != 0); break;
      case 1: res = GeomConvert::SplitBSplineSurface(b, (int)in[1], (int)in[2], in[5] != 0, in[6] != 0); break;
      case 2: res = GeomConvert::SplitBSplineSurface(b, in[1], in[2], in[3], in[4], in[7], in[5] != 0, in[6] != 0); break;
      default: res = GeomConvert::SplitBSplineSurface(b, in[1], in[2], in[5] != 0, in[7], in[6] != 0); break;
      }
      putS(o, res);
      return o;
    });
  }

  // sksplit: in = [ucont, vcont, bspline surface]; out = [nu, u indices, vnull, nv, v indices]
  for (int n = 0; n < 300; ++n) {
    double uf, ul, vf, vl;
    V s = genBSurface(r, true, uf, ul, vf, vl);
    V in = {(double)((int)(r.next() % 4) - (n % 50 == 0 ? 1 : 0)), (double)(int)(r.next() % 4)};
    in.insert(in.end(), s.begin(), s.end());
    w("sksplit", in, [&] {
      V o;
      Rd rd{in, 2};
      GeomConvert_BSplineSurfaceKnotSplitting ks(occ::down_cast<Geom_BSplineSurface>(surface(rd)), (int)in[0], (int)in[1]);
      put(o, ks.NbUSplits());
      for (int i = 1; i <= ks.NbUSplits(); ++i) put(o, ks.USplitValue(i));
      // The V array stays null when OCCT's V branch writes the U array instead (see the Rust doc).
      bool vnull = true;
      {
        Rd rd2{in, 2};
        occ::handle<Geom_BSplineSurface> b = occ::down_cast<Geom_BSplineSurface>(surface(rd2));
        int vd = b->VDegree();
        int mmax = BSplCLib::MaxKnotMult(b->VMultiplicities(), b->FirstVKnotIndex(), b->LastVKnotIndex());
        vnull = (int)in[1] != 0 && vd - mmax >= (int)in[1];
      }
      put(o, vnull ? 1 : 0);
      if (!vnull) {
        put(o, ks.NbVSplits());
        for (int i = 1; i <= ks.NbVSplits(); ++i) put(o, ks.VSplitValue(i));
      }
      return o;
    });
  }

  // stobez: in = [form, u1, u2, v1, v2, tol, bspline surface]; out = [nu, nv, per patch (u-major): udeg vdeg
  // poles weights]
  for (int n = 0; n < 250; ++n) {
    double uf, ul, vf, vl;
    V s = genBSurface(r, false, uf, ul, vf, vl);
    int form = (int)(r.next() % 2);
    double u1 = r.uniform(uf, ul), u2 = r.uniform(uf, ul), v1 = r.uniform(vf, vl), v2 = r.uniform(vf, vl);
    if (u2 < u1) std::swap(u1, u2);
    if (v2 < v1) std::swap(v1, v2);
    double tol = r.uniform(0, 1) < 0.5 ? 1e-9 : 0.3;
    V in = {(double)form, u1, u2, v1, v2, tol};
    in.insert(in.end(), s.begin(), s.end());
    w("stobez", in, [&] {
      V o;
      Rd rd{in, 6};
      occ::handle<Geom_BSplineSurface> b = occ::down_cast<Geom_BSplineSurface>(surface(rd));
      std::unique_ptr<GeomConvert_BSplineSurfaceToBezierSurface> cv(
        form == 0 ? new GeomConvert_BSplineSurfaceToBezierSurface(b)
                  : new GeomConvert_BSplineSurfaceToBezierSurface(b, u1, u2, v1, v2, tol));
      put(o, cv->NbUPatches());
      put(o, cv->NbVPatches());
      for (int i = 1; i <= cv->NbUPatches(); ++i)
        for (int j = 1; j <= cv->NbVPatches(); ++j) {
          occ::handle<Geom_BezierSurface> p = cv->Patch(i, j);
          put(o, p->UDegree()); put(o, p->VDegree());
          for (int a = 1; a <= p->NbUPoles(); ++a) for (int c = 1; c <= p->NbVPoles(); ++c) put(o, p->Pole(a, c));
          for (int a = 1; a <= p->NbUPoles(); ++a) for (int c = 1; c <= p->NbVPoles(); ++c) put(o, p->Weight(a, c));
        }
      return o;
    });
  }

  // compbs: GeomConvert_CompBezierSurfacesToBSplineSurface. in = [variant, nbu, nbv, tol, remove, ucont, vcont,
  // uknots (nbu+1), vknots (nbv+1), patches (row-major, surface encoding 5)]; variant 0 plain, 1 tolerance,
  // 2 knots + continuities (0..3 = C0..C3, 4 = G1). out = [done udeg vdeg nup nvp poles nuk uknots umults nvk
  // vknots vmults]
  for (int n = 0; n < 500; ++n) {
    int variant = (int)(r.next() % 3);
    int nbu = 1 + (int)(r.next() % 3), nbv = 1 + (int)(r.next() % 3);
    double tol = r.uniform(0, 1) < 0.5 ? 1e-7 : 1e-3;
    int remove = r.uniform(0, 1) < 0.5, uc = (int)(r.next() % 5), vc = (int)(r.next() % 5);
    if (r.uniform(0, 1) < 0.9) { uc = std::min(uc, 3); vc = std::min(vc, 3); }
    V in = {(double)variant, (double)nbu, (double)nbv, tol, (double)remove, (double)uc, (double)vc};
    double k = 0;
    for (int i = 0; i <= nbu; ++i) { put(in, k); k += r.uniform(0.3, 2); }
    k = r.uniform(-2, 2);
    for (int i = 0; i <= nbv; ++i) { put(in, k); k += r.uniform(0.3, 2); }
    bool smooth = r.uniform(0, 1) < 0.5, rational = false;
    if (smooth) {
      // Bezier pieces of one smooth B-spline surface: joints that knot removal can undo.
      int ud = 2 + (int)(r.next() % 3), vd = 2 + (int)(r.next() % 3);
      NCollection_Array1<double> UK(1, nbu + 1), VK(1, nbv + 1);
      NCollection_Array1<int> UM(1, nbu + 1), VM(1, nbv + 1);
      for (int i = 1; i <= nbu + 1; ++i) { UK(i) = i - 1; UM(i) = (i == 1 || i == nbu + 1) ? ud + 1 : 1 + (int)(r.next() % 2); }
      for (int i = 1; i <= nbv + 1; ++i) { VK(i) = i - 1; VM(i) = (i == 1 || i == nbv + 1) ? vd + 1 : 1 + (int)(r.next() % 2); }
      int nu = -ud - 1, nv = -vd - 1;
      for (int i = 1; i <= nbu + 1; ++i) nu += UM(i);
      for (int i = 1; i <= nbv + 1; ++i) nv += VM(i);
      NCollection_Array2<gp_Pnt> P(1, nu, 1, nv);
      for (int a = 1; a <= nu; ++a) for (int b = 1; b <= nv; ++b) P(a, b) = gp_Pnt(r.uniform(-10, 10), r.uniform(-10, 10), r.uniform(-10, 10));
      occ::handle<Geom_BSplineSurface> S = new Geom_BSplineSurface(P, UK, VK, UM, VM, ud, vd);
      GeomConvert_BSplineSurfaceToBezierSurface cv(S);
      for (int i = 1; i <= nbu; ++i)
        for (int j = 1; j <= nbv; ++j) {
          occ::handle<Geom_BezierSurface> b = cv.Patch(i, j);
          put(in, 5); put(in, b->NbUPoles()); put(in, b->NbVPoles()); put(in, 0);
          for (int a = 1; a <= b->NbUPoles(); ++a) for (int c = 1; c <= b->NbVPoles(); ++c) put(in, b->Pole(a, c));
        }
    } else {
      for (int i = 0; i < nbu * nbv; ++i) {
        int nu = 2 + (int)(r.next() % 4), nv = 2 + (int)(r.next() % 4);
        bool rat = r.uniform(0, 1) < 0.03;
        rational = rational || rat;
        put(in, 5); put(in, nu); put(in, nv); put(in, rat ? 1 : 0);
        for (int j = 0; j < nu * nv * 3; ++j) put(in, r.uniform(-10, 10));
        if (rat) for (int j = 0; j < nu * nv; ++j) put(in, r.uniform(0.5, 2));
      }
    }
    // Checks compiled out of release OCCT: rational patches, and continuities the degrees cannot hold.
    if (rational) { w.refuse("compbs", in); continue; }
    if (variant == 2 && uc < 4 && vc < 4) {
      Rd rd{in, 7 + (size_t)(nbu + nbv + 2)};
      int ud = 1, vd = 1;
      for (int i = 0; i < nbu * nbv; ++i) {
        occ::handle<Geom_BezierSurface> b = occ::down_cast<Geom_BezierSurface>(surface(rd));
        ud = std::max(ud, b->UDegree()); vd = std::max(vd, b->VDegree());
      }
      if ((uc > 0 || vc > 0) && ((ud - uc <= 0 && nbu > 1) || (vd - vc <= 0 && nbv > 1))) { w.refuse("compbs", in); continue; }
    }
    w("compbs", in, [&] {
      V o;
      Rd rd{in, 7 + (size_t)(nbu + nbv + 2)};
      NCollection_Array2<occ::handle<Geom_BezierSurface>> B(1, nbu, 1, nbv);
      for (int i = 1; i <= nbu; ++i) for (int j = 1; j <= nbv; ++j) B(i, j) = occ::down_cast<Geom_BezierSurface>(surface(rd));
      std::unique_ptr<GeomConvert_CompBezierSurfacesToBSplineSurface> c;
      const GeomAbs_Shape SH[5] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2, GeomAbs_C3, GeomAbs_G1};
      if (variant == 0) c.reset(new GeomConvert_CompBezierSurfacesToBSplineSurface(B));
      else if (variant == 1) c.reset(new GeomConvert_CompBezierSurfacesToBSplineSurface(B, tol, remove != 0));
      else {
        NCollection_Array1<double> UK(1, nbu + 1), VK(1, nbv + 1);
        for (int i = 0; i <= nbu; ++i) UK(i + 1) = in[7 + i];
        for (int i = 0; i <= nbv; ++i) VK(i + 1) = in[8 + nbu + i];
        c.reset(new GeomConvert_CompBezierSurfacesToBSplineSurface(B, UK, VK, SH[uc], SH[vc], tol));
      }
      put(o, c->IsDone() ? 1 : 0); put(o, c->UDegree()); put(o, c->VDegree());
      put(o, c->NbUPoles()); put(o, c->NbVPoles());
      for (int a = 1; a <= c->NbUPoles(); ++a) for (int b = 1; b <= c->NbVPoles(); ++b) put(o, c->Poles()->Value(a, b));
      put(o, c->NbUKnots());
      for (int i = 1; i <= c->NbUKnots(); ++i) put(o, c->UKnots()->Value(i));
      for (int i = 1; i <= c->NbUKnots(); ++i) put(o, c->UMultiplicities()->Value(i));
      put(o, c->NbVKnots());
      for (int i = 1; i <= c->NbVKnots(); ++i) put(o, c->VKnots()->Value(i));
      for (int i = 1; i <= c->NbVKnots(); ++i) put(o, c->VMultiplicities()->Value(i));
      return o;
    });
  }

  w.out.end();
  std::fprintf(stderr, "convert_geom_surf: %ld cases, %ld errors\n", w.n, w.e);
}
