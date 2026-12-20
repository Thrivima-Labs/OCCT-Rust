// Oracle for occt-convert, GeomConvert / Geom2dConvert curves (encodings in convert_geom.hxx).
#include "convert_geom.hxx"

int main() {
  Writer w;
  oracle::Rng r(0xc0c1);
  const Convert_ParameterisationType P[8] = {Convert_TgtThetaOver2, Convert_TgtThetaOver2_1, Convert_TgtThetaOver2_2,
                                             Convert_TgtThetaOver2_3, Convert_TgtThetaOver2_4, Convert_QuasiAngular,
                                             Convert_RationalC1, Convert_Polynomial};
  w.out.begin("convert_geom");

  // c2b / c2b2: CurveToBSplineCurve. in = [param, curve]
  for (int dim = 3; dim >= 2; --dim)
    for (int n = 0; n < 2000; ++n) {
      int p = (int)(r.next() % 8);
      V in = {(double)p};
      V c = genCurve(r, dim);
      in.insert(in.end(), c.begin(), c.end());
      w(dim == 3 ? "c2b" : "c2b2", in, [&] {
        V o;
        Rd rd{in, 1};
        if (dim == 3) putB(o, GeomConvert::CurveToBSplineCurve(curve3(rd), P[p]));
        else putB(o, Geom2dConvert::CurveToBSplineCurve(curve2(rd), P[p]));
        return o;
      });
    }

  // split / split2: in = [form, a, b, same, (tol), bspline]; form 0 knots, 1 parameters
  for (int dim = 3; dim >= 2; --dim)
    for (int n = 0; n < 800; ++n) {
      double kf, kl;
      V c = genBSpline(r, dim, true, kf, kl);
      int form = (int)(r.next() % 2);
      int nk = (int)c[polesAt(c) + (size_t)c[4] * dim + (c[3] != 0 ? (size_t)c[4] : 0)];
      V in = {(double)form};
      if (form == 0) {
        put(in, (double)(int)(r.next() % (nk + 2))); put(in, (double)(int)(r.next() % (nk + 2)));
      } else {
        put(in, r.uniform(kf, kl)); put(in, r.uniform(kf, kl));
      }
      put(in, r.uniform(0, 1) < 0.5 ? 1 : 0);
      in.insert(in.end(), c.begin(), c.end());
      w(dim == 3 ? "split" : "split2", in, [&] {
        V o;
        Rd rd{in, 4};
        if (dim == 3) {
          occ::handle<Geom_BSplineCurve> b = occ::down_cast<Geom_BSplineCurve>(curve3(rd));
          putB(o, form == 0 ? GeomConvert::SplitBSplineCurve(b, (int)in[1], (int)in[2], in[3] != 0)
                            : GeomConvert::SplitBSplineCurve(b, in[1], in[2], 1e-9, in[3] != 0));
        } else {
          occ::handle<Geom2d_BSplineCurve> b = occ::down_cast<Geom2d_BSplineCurve>(curve2(rd));
          putB(o, form == 0 ? Geom2dConvert::SplitBSplineCurve(b, (int)in[1], (int)in[2], in[3] != 0)
                            : Geom2dConvert::SplitBSplineCurve(b, in[1], in[2], 1e-9, in[3] != 0));
        }
        return o;
      });
    }

  // ksplit / ksplit2: in = [continuity, bspline]; out = indices
  for (int dim = 3; dim >= 2; --dim)
    for (int n = 0; n < 500; ++n) {
      double kf, kl;
      V c = genBSpline(r, dim, true, kf, kl);
      V in = {(double)((int)(r.next() % 6) - (n % 50 == 0 ? 2 : 0))};
      in.insert(in.end(), c.begin(), c.end());
      w(dim == 3 ? "ksplit" : "ksplit2", in, [&] {
        V o;
        Rd rd{in, 1};
        if (dim == 3) {
          GeomConvert_BSplineCurveKnotSplitting ks(occ::down_cast<Geom_BSplineCurve>(curve3(rd)), (int)in[0]);
          for (int i = 1; i <= ks.NbSplits(); ++i) put(o, ks.SplitValue(i));
        } else {
          Geom2dConvert_BSplineCurveKnotSplitting ks(occ::down_cast<Geom2d_BSplineCurve>(curve2(rd)), (int)in[0]);
          for (int i = 1; i <= ks.NbSplits(); ++i) put(o, ks.SplitValue(i));
        }
        return o;
      });
    }

  // tobez / tobez2: in = [form, u1, u2, tol, bspline]; out = [narcs, per arc: deg rat poles weights, knots]
  for (int dim = 3; dim >= 2; --dim)
    for (int n = 0; n < 600; ++n) {
      double kf, kl;
      V c = genBSpline(r, dim, dim == 2, kf, kl);
      int form = (int)(r.next() % 2);
      double u1 = r.uniform(kf, kl), u2 = r.uniform(kf, kl);
      if (u2 < u1) std::swap(u1, u2);
      double tol = r.uniform(0, 1) < 0.5 ? 1e-9 : 0.3;
      V in = {(double)form, u1, u2, tol};
      in.insert(in.end(), c.begin(), c.end());
      w(dim == 3 ? "tobez" : "tobez2", in, [&] {
        V o;
        Rd rd{in, 4};
        if (dim == 3) {
          occ::handle<Geom_BSplineCurve> b = occ::down_cast<Geom_BSplineCurve>(curve3(rd));
          std::unique_ptr<GeomConvert_BSplineCurveToBezierCurve> cv(
            form == 0 ? new GeomConvert_BSplineCurveToBezierCurve(b) : new GeomConvert_BSplineCurveToBezierCurve(b, u1, u2, tol));
          put(o, cv->NbArcs());
          for (int i = 1; i <= cv->NbArcs(); ++i) {
            occ::handle<Geom_BezierCurve> a = cv->Arc(i);
            put(o, a->Degree()); put(o, a->IsRational() ? 1 : 0);
            for (int j = 1; j <= a->NbPoles(); ++j) put(o, a->Pole(j));
            for (int j = 1; j <= a->NbPoles(); ++j) put(o, a->Weight(j));
          }
          NCollection_Array1<double> K(1, cv->NbArcs() + 1);
          cv->Knots(K);
          for (int i = 1; i <= K.Length(); ++i) put(o, K(i));
        } else {
          occ::handle<Geom2d_BSplineCurve> b = occ::down_cast<Geom2d_BSplineCurve>(curve2(rd));
          std::unique_ptr<Geom2dConvert_BSplineCurveToBezierCurve> cv(
            form == 0 ? new Geom2dConvert_BSplineCurveToBezierCurve(b) : new Geom2dConvert_BSplineCurveToBezierCurve(b, u1, u2, tol));
          put(o, cv->NbArcs());
          for (int i = 1; i <= cv->NbArcs(); ++i) {
            occ::handle<Geom2d_BezierCurve> a = cv->Arc(i);
            put(o, a->Degree()); put(o, a->IsRational() ? 1 : 0);
            for (int j = 1; j <= a->NbPoles(); ++j) put(o, a->Pole(j));
            for (int j = 1; j <= a->NbPoles(); ++j) put(o, a->Weight(j));
          }
          NCollection_Array1<double> K(1, cv->NbArcs() + 1);
          cv->Knots(K);
          for (int i = 1; i <= K.Length(); ++i) put(o, K(i));
        }
        return o;
      });
    }

  // comp / comp2: chains of B-spline or Bezier pieces sharing end points (some reversed, some prepended).
  // in = [param, ncurves, after, withratio, minm, tol, curves...]; out = [added flags..., result bspline]
  for (int dim = 3; dim >= 2; --dim)
    for (int n = 0; n < 400; ++n) {
      int p = (int)(r.next() % 8);
      int nc = 2 + (int)(r.next() % 3);
      int after = r.uniform(0, 1) < 0.5, withRatio = r.uniform(0, 1) < 0.7, minm = (int)(r.next() % 3);
      double tol = r.uniform(0, 1) < 0.7 ? 1e-7 : 1e-3;
      V in = {(double)p, (double)nc, (double)after, (double)withRatio, (double)minm, tol};
      std::vector<V> cs;
      for (int k = 0; k < nc; ++k) {
        double kf, kl;
        V c = r.uniform(0, 1) < 0.7 ? genBSpline(r, dim, false, kf, kl) : genBezier(r, dim);
        cs.push_back(c);
      }
      // Chain: piece k touches the first or the last pole of the chain so far, in either direction.
      std::vector<double> head(cs[0].begin() + polesAt(cs[0]), cs[0].begin() + polesAt(cs[0]) + dim);
      size_t np0 = (size_t)cs[0][polesAt(cs[0]) - (cs[0][0] == 6 ? 1 : 2)];
      std::vector<double> tail(cs[0].begin() + polesAt(cs[0]) + (np0 - 1) * dim, cs[0].begin() + polesAt(cs[0]) + np0 * dim);
      for (int k = 1; k < nc; ++k) {
        V &c = cs[k];
        size_t np = (size_t)c[polesAt(c) - (c[0] == 6 ? 1 : 2)];
        size_t first = polesAt(c), last = polesAt(c) + (np - 1) * dim;
        bool toTail = r.uniform(0, 1) < 0.7, rev = r.uniform(0, 1) < 0.3, miss = r.uniform(0, 1) < 0.05;
        const std::vector<double> &at = toTail ? tail : head;
        size_t j = rev ? last : first;
        for (int d = 0; d < dim; ++d) c[j + d] = at[d] + (miss ? 1.0 : r.uniform(-1e-9, 1e-9));
        size_t other = rev ? first : last;
        std::vector<double> nw(c.begin() + other, c.begin() + other + dim);
        if (toTail) tail = nw; else head = nw;
      }
      for (auto &c : cs) in.insert(in.end(), c.begin(), c.end());
      w(dim == 3 ? "comp" : "comp2", in, [&] {
        V o;
        Rd rd{in, 6};
        if (dim == 3) {
          GeomConvert_CompCurveToBSplineCurve cc(P[p]);
          for (int k = 0; k < nc; ++k) {
            occ::handle<Geom_BoundedCurve> c = occ::down_cast<Geom_BoundedCurve>(curve3(rd));
            put(o, cc.Add(c, tol, after != 0, withRatio != 0, minm) ? 1 : 0);
          }
          putB(o, cc.BSplineCurve());
        } else {
          Geom2dConvert_CompCurveToBSplineCurve cc(P[p]);
          for (int k = 0; k < nc; ++k) {
            occ::handle<Geom2d_BoundedCurve> c = occ::down_cast<Geom2d_BoundedCurve>(curve2(rd));
            put(o, cc.Add(c, tol, after != 0) ? 1 : 0);
          }
          putB(o, cc.BSplineCurve());
        }
        return o;
      });
    }

  w.out.end();
  std::fprintf(stderr, "convert_geom: %ld cases, %ld errors\n", w.n, w.e);
}
