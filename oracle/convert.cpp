// Oracle for occt-convert, TKMath/Convert: conics (circle, ellipse, hyperbola, parabola) in every
// parametrisation, elementary surfaces (cylinder, cone, sphere, torus) in every constructor, composite Bezier
// curves (3D and 2D), composite polynomials and polynomial grids.
//
// Case layout ({"k", "in", "out"} or "e":1) is documented per kind below; crates/occt-convert/tests/convert.rs
// reads the same layout.
#include "convert_common.hxx"
#include <Convert_CircleToBSplineCurve.hxx>
#include <Convert_CompBezierCurves2dToBSplineCurve2d.hxx>
#include <Convert_CompBezierCurvesToBSplineCurve.hxx>
#include <Convert_CompPolynomialToPoles.hxx>
#include <Convert_ConeToBSplineSurface.hxx>
#include <Convert_CylinderToBSplineSurface.hxx>
#include <Convert_EllipseToBSplineCurve.hxx>
#include <Convert_GridPolynomialToPoles.hxx>
#include <Convert_HyperbolaToBSplineCurve.hxx>
#include <Convert_ParabolaToBSplineCurve.hxx>
#include <Convert_SphereToBSplineSurface.hxx>
#include <Convert_TorusToBSplineSurface.hxx>
#include <NCollection_HArray1.hxx>
#include <NCollection_HArray2.hxx>
#include <Precision.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

using namespace cvo;

static void putConic(V &o, const Convert_ConicToBSplineCurve &c) {
  put(o, c.Degree());
  put(o, c.IsPeriodic() ? 1 : 0);
  put(o, c.NbPoles());
  for (int i = 1; i <= c.NbPoles(); ++i) put(o, c.Poles()(i));
  for (int i = 1; i <= c.NbPoles(); ++i) put(o, c.Weights()(i));
  put(o, c.NbKnots());
  for (int i = 1; i <= c.NbKnots(); ++i) put(o, c.Knots()(i));
  for (int i = 1; i <= c.NbKnots(); ++i) put(o, c.Multiplicities()(i));
}

static void putElem(V &o, const Convert_ElementarySurfaceToBSplineSurface &s) {
  put(o, s.UDegree()); put(o, s.VDegree()); put(o, s.NbUPoles()); put(o, s.NbVPoles());
  put(o, s.IsUPeriodic() ? 1 : 0); put(o, s.IsVPeriodic() ? 1 : 0);
  for (int i = 1; i <= s.NbUPoles(); ++i)
    for (int j = 1; j <= s.NbVPoles(); ++j) put(o, s.Poles()(i, j));
  for (int i = 1; i <= s.NbUPoles(); ++i)
    for (int j = 1; j <= s.NbVPoles(); ++j) put(o, s.Weights()(i, j));
  put(o, s.NbUKnots());
  for (int i = 1; i <= s.NbUKnots(); ++i) put(o, s.UKnots()(i));
  for (int i = 1; i <= s.NbUKnots(); ++i) put(o, s.UMultiplicities()(i));
  put(o, s.NbVKnots());
  for (int i = 1; i <= s.NbVKnots(); ++i) put(o, s.VKnots()(i));
  for (int i = 1; i <= s.NbVKnots(); ++i) put(o, s.VMultiplicities()(i));
}

// conic: in = [type (0 circle, 1 ellipse, 2 hyperbola, 3 parabola), ox, oy, dx, dy, sense, r1, r2, form (0 whole,
// 1 arc), u1, u2, parametrisation]
static void conic(Writer &w, const V &in) {
  int type = (int)in[0], form = (int)in[8], par = (int)in[11];
  gp_Ax2d ax(gp_Pnt2d(in[1], in[2]), gp_Dir2d(in[3], in[4]));
  bool sense = in[5] != 0;
  double r1 = in[6], r2 = in[7], u1 = in[9], u2 = in[10];
  Convert_ParameterisationType p = (Convert_ParameterisationType)par;
  // Checks compiled out of release OCCT: the port raises them, the oracle refuses the same inputs.
  if (type == 1 && form == 1) {
    double d = u2 - u1;
    if (d > 2 * M_PI + Precision::PConfusion() || d <= 0) return w.refuse("conic", in);
  }
  if ((type == 2 || type == 3) && std::abs(u2 - u1) < Epsilon(0.)) return w.refuse("conic", in);
  w("conic", in, [&] {
    V o;
    if (type == 0) {
      gp_Circ2d c(ax, r1, sense);
      if (form == 0) putConic(o, Convert_CircleToBSplineCurve(c, p));
      else putConic(o, Convert_CircleToBSplineCurve(c, u1, u2, p));
    } else if (type == 1) {
      gp_Elips2d e(ax, r1, r2, sense);
      if (form == 0) putConic(o, Convert_EllipseToBSplineCurve(e, p));
      else putConic(o, Convert_EllipseToBSplineCurve(e, u1, u2, p));
    } else if (type == 2) {
      putConic(o, Convert_HyperbolaToBSplineCurve(gp_Hypr2d(ax, r1, r2, sense), u1, u2));
    } else {
      putConic(o, Convert_ParabolaToBSplineCurve(gp_Parab2d(ax, r1, sense), u1, u2));
    }
    return o;
  });
}

// elem: in = [type (0 cylinder, 1 cone, 2 sphere, 3 torus), form (0 four parameters, 1 two parameters, 2 whole),
// ax3 (10 values), r1, r2, p1, p2, p3, p4, utrim]
static void elem(Writer &w, const V &in) {
  int type = (int)in[0], form = (int)in[1];
  gp_Ax3 ax = ax3(in, 2);
  double r1 = in[12], r2 = in[13], p1 = in[14], p2 = in[15], p3 = in[16], p4 = in[17];
  bool utrim = in[18] != 0;
  double du = p2 - p1, dv = p4 - p3;
  // Standard_DomainError_Raise_if checks (compiled out of release OCCT).
  if (form == 0) {
    if ((type == 0 || type == 1) && (std::abs(p4 - p3) <= std::abs(Epsilon(p3)) || du > 2 * M_PI || du < 0)) return w.refuse("elem", in);
    if (type == 2 && (du > 2 * M_PI || du < 0 || p3 < -M_PI / 2.0 || p4 > M_PI / 2)) return w.refuse("elem", in);
    if (type == 3 && (du > 2 * M_PI || du < 0 || dv > 2 * M_PI || dv < 0)) return w.refuse("elem", in);
  } else if (form == 1) {
    if ((type == 0 || type == 1) && std::abs(p2 - p1) <= std::abs(Epsilon(p1))) return w.refuse("elem", in);
    if ((type == 2 || type == 3) && (du > 2 * M_PI || du < 0)) return w.refuse("elem", in);
    // Sphere trimmed in V over more than two spans overflows OCCT's 5-column pole array (undefined behaviour).
    if (type == 2 && !utrim && (int)std::trunc(1.2 * du / M_PI) + 1 > 2) return w.refuse("elem", in);
  }
  w("elem", in, [&] {
    V o;
    if (type == 0) {
      gp_Cylinder c(ax, r1);
      if (form == 0) putElem(o, Convert_CylinderToBSplineSurface(c, p1, p2, p3, p4));
      else putElem(o, Convert_CylinderToBSplineSurface(c, p1, p2));
    } else if (type == 1) {
      gp_Cone c(ax, r2, r1);
      if (form == 0) putElem(o, Convert_ConeToBSplineSurface(c, p1, p2, p3, p4));
      else putElem(o, Convert_ConeToBSplineSurface(c, p1, p2));
    } else if (type == 2) {
      gp_Sphere s(ax, r1);
      if (form == 0) putElem(o, Convert_SphereToBSplineSurface(s, p1, p2, p3, p4));
      else if (form == 1) putElem(o, Convert_SphereToBSplineSurface(s, p1, p2, utrim));
      else putElem(o, Convert_SphereToBSplineSurface(s));
    } else {
      gp_Torus t(ax, r1, r2);
      if (form == 0) putElem(o, Convert_TorusToBSplineSurface(t, p1, p2, p3, p4));
      else if (form == 1) putElem(o, Convert_TorusToBSplineSurface(t, p1, p2, utrim));
      else putElem(o, Convert_TorusToBSplineSurface(t));
    }
    return o;
  });
}

// compbez3 / compbez2: in = [angular tolerance, number of curves, then per curve: number of poles, coordinates]
template <class Conv, class Pnt, int D>
static void compbez(Writer &w, const char *kind, const V &in) {
  w(kind, in, [&] {
    Conv c(in[0]);
    size_t i = 2;
    int nc = (int)in[1];
    for (int k = 0; k < nc; ++k) {
      int np = (int)in[i++];
      NCollection_Array1<Pnt> poles(1, np);
      for (int j = 1; j <= np; ++j) {
        if constexpr (D == 3) poles(j) = Pnt(in[i], in[i + 1], in[i + 2]);
        else poles(j) = Pnt(in[i], in[i + 1]);
        i += D;
      }
      c.AddCurve(poles);
    }
    c.Perform();
    V o;
    put(o, c.Degree());
    put(o, c.NbPoles());
    NCollection_Array1<Pnt> poles(1, std::max(1, c.NbPoles()));
    if (c.NbPoles() > 0) c.Poles(poles);
    for (int j = 1; j <= c.NbPoles(); ++j) put(o, poles(j));
    put(o, c.NbKnots());
    if (c.NbKnots() > 0) {
      NCollection_Array1<double> k(1, c.NbKnots());
      NCollection_Array1<int> m(1, c.NbKnots());
      c.KnotsAndMults(k, m);
      for (int j = 1; j <= c.NbKnots(); ++j) put(o, k(j));
      for (int j = 1; j <= c.NbKnots(); ++j) put(o, m(j));
    }
    return o;
  });
}

// comppoly: in = [variant (0 one continuity, 1 continuity per knot, 2 single), numcurves, dim, maxdeg,
// continuity (variant 0) | numcurves+1 continuities (variant 1) | degree (variant 2), numcoeff per curve
// (variants 0, 1), coefficient count, coefficients, numcurves x 2 polynomial intervals, numcurves + 1 true
// intervals]
static void comppoly(Writer &w, const V &in) {
  w("comppoly", in, [&] {
    int variant = (int)in[0], nc = (int)in[1], dim = (int)in[2], maxdeg = (int)in[3];
    size_t i = 4;
    int cont = 0, degree = 0;
    NCollection_Array1<int> conts(1, nc + 1);
    if (variant == 0) cont = (int)in[i++];
    else if (variant == 1) for (int k = 1; k <= nc + 1; ++k) conts(k) = (int)in[i++];
    else degree = (int)in[i++];
    occ::handle<NCollection_HArray1<int>> numc = new NCollection_HArray1<int>(1, nc);
    if (variant != 2) for (int k = 1; k <= nc; ++k) numc->SetValue(k, (int)in[i++]);
    int ncoef = (int)in[i++];
    occ::handle<NCollection_HArray1<double>> coefs = new NCollection_HArray1<double>(1, ncoef);
    for (int k = 1; k <= ncoef; ++k) coefs->SetValue(k, in[i++]);
    occ::handle<NCollection_HArray2<double>> pint = new NCollection_HArray2<double>(1, nc, 1, 2);
    for (int k = 1; k <= nc; ++k) { pint->SetValue(k, 1, in[i++]); pint->SetValue(k, 2, in[i++]); }
    occ::handle<NCollection_HArray1<double>> tint = new NCollection_HArray1<double>(1, nc + 1);
    for (int k = 1; k <= nc + 1; ++k) tint->SetValue(k, in[i++]);
    V o;
    auto putc = [&](const Convert_CompPolynomialToPoles &c) {
      put(o, c.Degree());
      put(o, c.NbPoles());
      const NCollection_Array2<double> &p = c.Poles();
      for (int r = p.LowerRow(); r <= p.UpperRow(); ++r)
        for (int s = p.LowerCol(); s <= p.UpperCol(); ++s) put(o, p(r, s));
      put(o, c.NbKnots());
      for (int k = 1; k <= c.NbKnots(); ++k) put(o, c.Knots()(k));
      for (int k = 1; k <= c.NbKnots(); ++k) put(o, c.Multiplicities()(k));
    };
    if (variant == 0) {
      putc(Convert_CompPolynomialToPoles(nc, cont, dim, maxdeg, numc, coefs, pint, tint));
    } else if (variant == 1) {
      putc(Convert_CompPolynomialToPoles(nc, dim, maxdeg, conts, numc->Array1(), coefs->Array1(), pint->Array2(), tint->Array1()));
    } else {
      NCollection_Array1<double> pi(1, 2);
      pi(1) = pint->Value(1, 1);
      pi(2) = pint->Value(1, 2);
      putc(Convert_CompPolynomialToPoles(dim, maxdeg, degree, coefs->Array1(), pi, tint->Array1()));
    }
    return o;
  });
}

// grid: in = [variant (0 single patch, 1 grid), nbu, nbv, ucont, vcont, maxu, maxv, nbu*nbv x (nu, nv), coefficient
// count, coefficients, poly u (2), poly v (2), true u (nbu + 1, variant 1), true v (nbv + 1, variant 1)]
static void grid(Writer &w, const V &in) {
  w("grid", in, [&] {
    int variant = (int)in[0], nbu = (int)in[1], nbv = (int)in[2], uc = (int)in[3], vc = (int)in[4], mu = (int)in[5], mv = (int)in[6];
    size_t i = 7;
    occ::handle<NCollection_HArray2<int>> numc = new NCollection_HArray2<int>(1, nbu * nbv, 1, 2);
    for (int k = 1; k <= nbu * nbv; ++k) { numc->SetValue(k, 1, (int)in[i++]); numc->SetValue(k, 2, (int)in[i++]); }
    int ncoef = (int)in[i++];
    occ::handle<NCollection_HArray1<double>> coefs = new NCollection_HArray1<double>(1, ncoef);
    for (int k = 1; k <= ncoef; ++k) coefs->SetValue(k, in[i++]);
    occ::handle<NCollection_HArray1<double>> pu = new NCollection_HArray1<double>(1, 2), pv = new NCollection_HArray1<double>(1, 2);
    pu->SetValue(1, in[i++]); pu->SetValue(2, in[i++]);
    pv->SetValue(1, in[i++]); pv->SetValue(2, in[i++]);
    V o;
    auto putg = [&](const Convert_GridPolynomialToPoles &g) {
      put(o, g.IsDone() ? 1 : 0);
      if (!g.IsDone()) return;
      put(o, g.UDegree()); put(o, g.VDegree()); put(o, g.NbUPoles()); put(o, g.NbVPoles());
      for (int r = 1; r <= g.NbUPoles(); ++r)
        for (int s = 1; s <= g.NbVPoles(); ++s) put(o, g.Poles()(r, s));
      put(o, g.NbUKnots());
      for (int k = 1; k <= g.NbUKnots(); ++k) put(o, g.UKnots()(k));
      for (int k = 1; k <= g.NbUKnots(); ++k) put(o, g.UMultiplicities()(k));
      put(o, g.NbVKnots());
      for (int k = 1; k <= g.NbVKnots(); ++k) put(o, g.VKnots()(k));
      for (int k = 1; k <= g.NbVKnots(); ++k) put(o, g.VMultiplicities()(k));
    };
    if (variant == 0) {
      occ::handle<NCollection_HArray1<int>> nc1 = new NCollection_HArray1<int>(1, 2);
      nc1->SetValue(1, numc->Value(1, 1));
      nc1->SetValue(2, numc->Value(1, 2));
      putg(Convert_GridPolynomialToPoles(mu, mv, nc1, coefs, pu, pv));
    } else {
      occ::handle<NCollection_HArray1<double>> tu = new NCollection_HArray1<double>(1, nbu + 1), tv = new NCollection_HArray1<double>(1, nbv + 1);
      for (int k = 1; k <= nbu + 1; ++k) tu->SetValue(k, in[i++]);
      for (int k = 1; k <= nbv + 1; ++k) tv->SetValue(k, in[i++]);
      putg(Convert_GridPolynomialToPoles(nbu, nbv, uc, vc, mu, mv, numc, coefs, pu, pv, tu, tv));
    }
    return o;
  });
}

// Angles from a spread of magnitudes plus special values.
static double angle(oracle::Rng &r) {
  int k = (int)(r.next() % 10);
  if (k == 0) return 0.0;
  if (k == 1) return M_PI * (double)((int)(r.next() % 9) - 4) / 2.0;
  if (k == 2) return r.uniform(-1e-9, 1e-9);
  if (k == 3) return r.uniform(-30, 30);
  return r.uniform(-7, 7);
}
static double span(oracle::Rng &r) {
  int k = (int)(r.next() % 12);
  if (k == 0) return 2 * M_PI;
  if (k == 1) return M_PI;
  if (k == 2) return M_PI / 2;
  if (k == 3) return r.uniform(1e-9, 1e-6);
  if (k == 4) return 0.9999 * M_PI;
  if (k == 5) return 1.9999 * M_PI;
  if (k == 6) return 2 * M_PI + r.uniform(-2e-9, 2e-9);
  if (k == 7) return r.uniform(5.9, 6.4);
  return r.uniform(0.001, 2 * M_PI);
}

int main() {
  Writer w;
  w.out.begin("convert");
  oracle::Rng r(0xc0c0);
  // Conics: every type, frame, parametrisation and form.
  for (int n = 0; n < 4000; ++n) {
    int type = (int)(r.next() % 4);
    double a = r.uniform(-M_PI, M_PI);
    double s = r.uniform(0, 1) < 0.3 ? 1000.0 : 5.0;
    double r1 = r.uniform(0, 1) < 0.1 ? r.uniform(1e-6, 1e-3) : r.uniform(0.1, 50.0);
    double r2 = r.uniform(0, 1) < 0.1 ? r.uniform(1e-6, 1e-3) : r.uniform(0.1, 50.0);
    if (type == 1 && r2 > r1) std::swap(r1, r2);
    int form = (type >= 2) ? 1 : (int)(r.next() % 2);
    double u1 = angle(r), u2;
    if (type >= 2) {
      u1 = r.uniform(-4, 4);
      u2 = (r.next() % 10 == 0) ? u1 : (r.next() % 3 == 0 ? u1 - r.uniform(0.01, 3) : u1 + r.uniform(1e-6, 4));
    } else {
      u2 = u1 + span(r);
      if (r.next() % 25 == 0) u2 = u1 - r.uniform(0, 1);
    }
    double par = (double)(r.next() % 8);
    conic(w, {(double)type, r.uniform(-s, s), r.uniform(-s, s), std::cos(a), std::sin(a), r.uniform(0, 1) < 0.3 ? 0.0 : 1.0, r1, r2,
              (double)form, u1, u2, par});
  }
  // Elementary surfaces.
  for (int n = 0; n < 1500; ++n) {
    int type = (int)(r.next() % 4);
    int form = (int)(r.next() % (type >= 2 ? 3 : 2));
    V ax = rax3(r);
    double r1 = r.uniform(0.1, 30), r2;
    if (type == 1) r2 = r.uniform(-1.5, 1.5);
    else if (type == 3) { r2 = r.uniform(0.05, 1.0) * r1; if (r.next() % 8 == 0) r2 = r1 * r.uniform(1.0, 2.0); }
    else r2 = 0;
    if (type == 1 && std::abs(r2) < 1e-3) r2 = 0.3;
    double p1, p2, p3, p4;
    p1 = angle(r);
    p2 = p1 + span(r);
    if (r.next() % 20 == 0) p2 = p1 - r.uniform(0, 0.5);
    if (type == 2) {
      p3 = r.uniform(-M_PI / 2, M_PI / 2);
      p4 = r.uniform(p3, M_PI / 2);
      int k = (int)(r.next() % 6);
      if (k == 0) { p3 = -M_PI / 2; p4 = M_PI / 2; }
      if (k == 1) p3 = -M_PI / 2;
      if (k == 2) p4 = M_PI / 2;
      if (r.next() % 25 == 0) p4 = M_PI / 2 + 0.1;
      if (form == 1 && r.next() % 2 == 0) { p1 = p3; p2 = p4; }  // V-trimmed form
    } else if (type == 3) {
      p3 = angle(r);
      p4 = p3 + span(r);
    } else {
      p3 = r.uniform(-50, 50);
      p4 = r.next() % 4 == 0 ? p3 - r.uniform(0.1, 20) : p3 + r.uniform(1e-6, 60);
      if (r.next() % 30 == 0) p4 = p3;
      if (form == 1) { p1 = p3; p2 = p4; }
    }
    double utrim = (double)(r.next() % 2);
    V in = {(double)type, (double)form};
    in.insert(in.end(), ax.begin(), ax.end());
    in.insert(in.end(), {r1, r2, p1, p2, p3, p4, utrim});
    elem(w, in);
  }
  // Composite Bezier curves, 3D then 2D: random arcs, tangent joins (G1 with ratios, tiny segments),
  // degenerate (coincident) poles.
  for (int dim = 3; dim >= 2; --dim) {
    for (int n = 0; n < 800; ++n) {
      int nc = 1 + (int)(r.next() % 6);
      double ang = r.next() % 5 == 0 ? r.uniform(1e-10, 1e-2) : 1.0e-4;
      V in = {ang, (double)nc};
      double last[3] = {0, 0, 0}, prev[3] = {0, 0, 0};
      for (int c = 0; c < nc; ++c) {
        int np = 1 + (int)(r.next() % 7);
        if (np == 1) np = 2;
        in.push_back(np);
        int mode = (int)(r.next() % 4);
        for (int j = 0; j < np; ++j) {
          double p[3];
          for (int d = 0; d < dim; ++d) p[d] = r.uniform(-10, 10);
          if (c > 0 && j == 0) for (int d = 0; d < dim; ++d) p[d] = last[d];
          if (c > 0 && j == 1 && mode >= 1) {
            // tangent continuation: along last - prev, with a ratio (sometimes tiny)
            double lam = mode == 3 ? r.uniform(1e-14, 1e-10) : r.uniform(0.1, 3);
            for (int d = 0; d < dim; ++d) p[d] = last[d] + lam * (last[d] - prev[d]);
          }
          if (r.next() % 30 == 0 && j > 0) for (int d = 0; d < dim; ++d) p[d] = in[in.size() - dim + d];
          for (int d = 0; d < dim; ++d) in.push_back(p[d]);
          if (j == np - 2) for (int d = 0; d < dim; ++d) prev[d] = p[d];
          if (j == np - 1) for (int d = 0; d < dim; ++d) last[d] = p[d];
        }
      }
      if (dim == 3) compbez<Convert_CompBezierCurvesToBSplineCurve, gp_Pnt, 3>(w, "compbez3", in);
      else compbez<Convert_CompBezierCurves2dToBSplineCurve2d, gp_Pnt2d, 2>(w, "compbez2", in);
    }
  }
  // Composite polynomials.
  for (int n = 0; n < 1000; ++n) {
    int variant = (int)(r.next() % 3);
    int nc = variant == 2 ? 1 : 1 + (int)(r.next() % 4);
    int dim = 1 + (int)(r.next() % 4);
    int maxdeg = 1 + (int)(r.next() % 9);
    V in = {(double)variant, (double)nc, (double)dim, (double)maxdeg};
    std::vector<int> numc(nc);
    int degree = 0;
    for (int k = 0; k < nc; ++k) { numc[k] = 1 + (int)(r.next() % (maxdeg + 1)); degree = std::max(degree, numc[k] - 1); }
    if (degree == 0) { numc[0] = 2; degree = 1; }
    if (variant == 0) {
      int c = (int)(r.next() % std::max(1, degree));
      if (r.next() % 30 == 0) c = degree + 1;
      in.push_back(c);
    } else if (variant == 1) {
      for (int k = 0; k <= nc; ++k) in.push_back((double)(r.next() % std::max(1, degree)));
      if (r.next() % 30 == 0) in[4 + (nc > 1 ? 1 : 0)] = degree + 2;
    } else {
      degree = (int)(r.next() % (maxdeg + 1));
      if (degree == 0) degree = 1;
      in.push_back(degree);
      numc[0] = degree + 1;
    }
    if (variant != 2) for (int k = 0; k < nc; ++k) in.push_back(numc[k]);
    int ncoef = nc * dim * (std::max(maxdeg, degree) + 1);
    in.push_back(ncoef);
    for (int k = 0; k < ncoef; ++k) in.push_back(r.uniform(-5, 5));
    for (int k = 0; k < nc; ++k) {
      double a = r.next() % 2 ? -1.0 : 0.0, b = r.next() % 3 ? 1.0 : r.uniform(0.5, 3);
      in.push_back(a); in.push_back(b);
    }
    double t = r.uniform(-3, 3);
    for (int k = 0; k <= nc; ++k) { in.push_back(t); t += r.uniform(0.05, 2); }
    comppoly(w, in);
  }
  // Polynomial grids.
  for (int n = 0; n < 250; ++n) {
    int variant = (int)(r.next() % 2);
    int nbu = variant ? 1 + (int)(r.next() % 3) : 1, nbv = variant ? 1 + (int)(r.next() % 3) : 1;
    int uc = variant ? (int)(r.next() % 3) : 0, vc = variant ? (int)(r.next() % 3) : 0;
    int mu = std::max(1 + (int)(r.next() % 6), variant ? 2 * uc + 1 : 0), mv = std::max(1 + (int)(r.next() % 6), variant ? 2 * vc + 1 : 0);
    V in = {(double)variant, (double)nbu, (double)nbv, (double)uc, (double)vc, (double)mu, (double)mv};
    int ru = variant ? std::max(mu, 2 * uc + 1) : mu, rv = variant ? std::max(mv, 2 * vc + 1) : mv;
    int needu = uc + 2, needv = vc + 2;
    for (int k = 0; k < nbu * nbv; ++k) {
      int a = 1 + (int)(r.next() % (ru + 1)), b = 1 + (int)(r.next() % (rv + 1));
      if (k == 0) { a = std::max(a, std::min(needu, ru + 1)); b = std::max(b, std::min(needv, rv + 1)); }
      in.push_back(a); in.push_back(b);
    }
    int ncoef = 3 * nbu * nbv * (ru + 1) * (rv + 1);
    in.push_back(ncoef);
    for (int k = 0; k < ncoef; ++k) in.push_back(r.uniform(-4, 4));
    in.push_back(r.next() % 2 ? -1.0 : 0.0); in.push_back(1.0);
    in.push_back(r.next() % 2 ? -1.0 : 0.0); in.push_back(1.0);
    if (variant) {
      double t = r.uniform(-2, 2);
      for (int k = 0; k <= nbu; ++k) { in.push_back(t); t += r.uniform(0.1, 2); }
      t = r.uniform(-2, 2);
      for (int k = 0; k <= nbv; ++k) { in.push_back(t); t += r.uniform(0.1, 2); }
    }
    grid(w, in);
  }
  w.out.end();
  std::fprintf(stderr, "convert: %ld cases, %ld errors\n", w.n, w.e);
}
