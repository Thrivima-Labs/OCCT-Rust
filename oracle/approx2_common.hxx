// Shared by the occt-approx2 oracles (oracle/approx2*.cpp): JSON object building (apx::Obj from
// approx_common.hxx), the analytic test functions AdvApprox approximates (identical arithmetic in
// crates/occt-approx2/tests/common), and edge + face round trips through BRepTools text (badapt_common.hxx), so
// both sides start from the very same curves and surfaces.
#pragma once
#include "approx_common.hxx"
#include "badapt_common.hxx"
#include <AdvApprox_EvaluatorFunction.hxx>
#include <cmath>

namespace ax2 {
using apx::Obj;
using apx::V;
using apx::I;
using oracle::Rng;

/// One scalar test function: kind + 5 parameters. Value / first / second derivative; a negative return asks the
/// evaluator to report an error code. Each order computes one transcendental only (no sin+cos pair GCC could
/// fuse into sincos).
struct Fn {
  int kind;
  double p[5];
  // returns false when the function "fails" at t (ErrorCode path)
  bool eval(double t, int order, double &out) const {
    double a = p[0], b = p[1], c = p[2], d = p[3], e = p[4];
    switch (kind) {
      case 0:  // cubic polynomial
        if (order == 0) out = ((d * t + c) * t + b) * t + a;
        else if (order == 1) out = (3.0 * d * t + 2.0 * c) * t + b;
        else out = 6.0 * d * t + 2.0 * c;
        return true;
      case 1: {  // a * sin(b t + c)
        double x = b * t + c;
        if (order == 0) out = a * std::sin(x);
        else if (order == 1) out = a * b * std::cos(x);
        else out = -a * b * b * std::sin(x);
        return true;
      }
      case 2: {  // a / (1 + b (t - c)^2)
        double u = t - c, q = 1.0 + b * u * u;
        if (order == 0) out = a / q;
        else if (order == 1) out = -2.0 * a * b * u / (q * q);
        else out = a * (6.0 * b * b * u * u - 2.0 * b) / (q * q * q);
        return true;
      }
      case 3: {  // a * exp(b t)
        double x = std::exp(b * t);
        if (order == 0) out = a * x;
        else if (order == 1) out = a * b * x;
        else out = a * b * b * x;
        return true;
      }
      case 4: {  // a * |t - c|^d   (d in 1.5, 2.5, 3.5: a kink of limited continuity)
        double u = t - c, s = u < 0 ? -1.0 : 1.0, w = std::fabs(u);
        if (order == 0) out = a * std::pow(w, d);
        else if (order == 1) out = a * d * s * std::pow(w, d - 1.0);
        else out = a * d * (d - 1.0) * std::pow(w, d - 2.0);
        return true;
      }
      case 5: {  // a * sqrt(t - c + b): steep near c - b
        double x = t - c + b;
        double r = std::sqrt(x);
        if (order == 0) out = a * r;
        else if (order == 1) out = a * 0.5 / r;
        else out = -a * 0.25 / (r * x);
        return true;
      }
      case 6:  // b t + a, failing past c
        if (t > c) return false;
        out = order == 0 ? b * t + a : order == 1 ? b : 0.0;
        return true;
      default: {  // a * tanh(b (t - c)) + e t
        double th = std::tanh(b * (t - c));
        if (order == 0) out = a * th + e * t;
        else if (order == 1) out = a * b * (1.0 - th * th) + e;
        else out = -2.0 * a * b * b * th * (1.0 - th * th);
        (void)d;
        return true;
      }
    }
  }
};

inline Fn randFn(Rng &r, double first, double last) {
  Fn f;
  f.kind = (int)(r.next() % 8);
  for (double &x : f.p) x = r.uniform(-3, 3);
  double mid = 0.5 * (first + last), span = last - first;
  switch (f.kind) {
    case 1: f.p[1] = r.uniform(0.1, 3) * (r.next() % 4 == 0 ? 20.0 : 1.0) / (std::fabs(span) + 1e-3); break;
    case 2: f.p[1] = std::pow(10.0, r.uniform(-1, 4)) / (span * span + 1e-6); f.p[2] = mid + r.uniform(-0.6, 0.6) * span; break;
    case 3: f.p[1] = r.uniform(-4, 4) / (std::fabs(span) + 1e-3); break;
    case 4: { static const double pw[] = {1.5, 2.5, 3.5, 2.0}; f.p[3] = pw[r.next() % 4]; f.p[2] = mid + r.uniform(-0.4, 0.4) * span; break; }
    case 5: f.p[2] = first; f.p[1] = std::pow(10.0, r.uniform(-6, 0)) * (std::fabs(span) + 1e-3); break;
    case 6: f.p[2] = r.next() % 2 ? last + 1.0 : first + r.uniform(0.3, 0.9) * span; break;
    case 7: f.p[1] = std::pow(10.0, r.uniform(-1, 2.5)) / (std::fabs(span) + 1e-3); f.p[2] = mid + r.uniform(-0.4, 0.4) * span; break;
    default: break;
  }
  return f;
}

/// An AdvApprox evaluator over a list of scalar functions (one per coordinate), counting its calls.
struct FnEval : public AdvApprox_EvaluatorFunction {
  std::vector<Fn> fns;
  long calls = 0;
  void Evaluate(int *Dimension, double /*StartEnd*/[2], double *Parameter, int *DerivativeRequest, double *Result,
                int *ErrorCode) override {
    ++calls;
    *ErrorCode = 0;
    for (int i = 0; i < *Dimension; ++i) {
      double v = 0;
      if (!fns[i].eval(*Parameter, *DerivativeRequest, v)) { *ErrorCode = 1; return; }
      Result[i] = v;
    }
  }
};

inline void putFns(Obj &o, const std::vector<Fn> &fns) {
  V v;
  for (auto &f : fns) { v.push_back(f.kind); for (double x : f.p) v.push_back(x); }
  o.a("fn", v);
}
}  // namespace ax2

// ---- edge-on-face cases for Approx_SameParameter / Approx_CurveOnSurface
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_Plane.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>

namespace ax2 {

/// Where the pcurve lives on each surface kind: a UV box (periodic directions cross the seam).
struct Box { double u0, u1, v0, v1; };

/// A 3D B-spline profile (extrusion basis / revolution meridian).
inline occ::handle<Geom_BSplineCurve> profile(Rng &r, bool meridian) {
  int deg = 2 + (int)(r.next() % 2), np = deg + 1 + (int)(r.next() % 4);
  NCollection_Array1<gp_Pnt> p(1, np);
  for (int i = 1; i <= np; ++i) {
    double t = (i - 1.0) / (np - 1);
    p(i) = meridian ? gp_Pnt(r.uniform(1, 5), 0, 8 * t + r.uniform(-0.3, 0.3)) : gp_Pnt(8 * t, r.uniform(-3, 3), r.uniform(-1, 1));
  }
  int nk = np - deg + 1;
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  for (int i = 1; i <= nk; ++i) { k(i) = (i - 1) * r.uniform(0.5, 2.0) + (i > 1 ? k(i - 1) : 0.0); m(i) = 1; }
  for (int i = 2; i <= nk; ++i) if (k(i) <= k(i - 1)) k(i) = k(i - 1) + 0.5;
  m(1) = m(nk) = deg + 1;
  return new Geom_BSplineCurve(p, k, m, deg);
}

inline occ::handle<Geom_Surface> surface(Rng &r, int kind, Box &b) {
  gp_Ax3 ax = ba::bax3(r);
  const double P = 2 * M_PI;
  switch (kind) {
    case 0: b = {-10, 10, -10, 10}; return new Geom_Plane(ax);
    case 1: b = {-1, P + 1.5, -5, 5}; return new Geom_CylindricalSurface(ax, r.uniform(0.5, 10));
    case 2: b = {-1, P + 1.5, 0, 5}; return new Geom_ConicalSurface(ax, r.uniform(0.2, 0.9), r.uniform(2, 6));
    case 3: {
      double hi = r.next() % 3 == 0 ? M_PI / 2 : 1.4;
      b = {-1, P + 1.5, -hi, hi};
      return new Geom_SphericalSurface(ax, r.uniform(0.5, 10));
    }
    case 4: { double R = r.uniform(3, 10); b = {-1, P + 1.5, -1, P + 1.5}; return new Geom_ToroidalSurface(ax, R, R * r.uniform(0.1, 0.8)); }
    case 5: {
      occ::handle<Geom_BSplineSurface> s = ba::bsurf(r);
      double u0, u1, v0, v1; s->Bounds(u0, u1, v0, v1);
      b = {u0, u1, v0, v1};
      return s;
    }
    case 6: {
      occ::handle<Geom_BSplineCurve> c = profile(r, false);
      b = {c->FirstParameter(), c->LastParameter(), -5, 5};
      return new Geom_SurfaceOfLinearExtrusion(c, ba::bdir(r));
    }
    default: {
      occ::handle<Geom_BSplineCurve> c = profile(r, true);
      b = {-1, P + 1.5, c->FirstParameter(), c->LastParameter()};
      return new Geom_SurfaceOfRevolution(c, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)));
    }
  }
}

inline gp_Pnt2d inBox(Rng &r, const Box &b, double m = 0.0) {
  double du = (b.u1 - b.u0) * m, dv = (b.v1 - b.v0) * m;
  return gp_Pnt2d(r.uniform(b.u0 + du, b.u1 - du), r.uniform(b.v0 + dv, b.v1 - dv));
}

/// A pcurve inside the box: kind 0 line (iso half the time), 1 circle arc, 2 B-spline (sometimes C0),
/// 3 degree-1 two-pole B-spline (iso half the time), 4 Bezier. Its range in [f, l].
inline occ::handle<Geom2d_Curve> pcurve(Rng &r, int kind, const Box &b, double &f, double &l) {
  switch (kind) {
    case 0: case 3: {
      gp_Pnt2d p0 = inBox(r, b), p1 = inBox(r, b);
      int iso = (int)(r.next() % 4);  // 0 U-iso (x fixed), 1 V-iso, else oblique
      if (iso == 0) p1.SetX(p0.X());
      if (iso == 1) p1.SetY(p0.Y());
      if (p0.Distance(p1) < 1e-2) p1 = gp_Pnt2d(p0.X() + (iso == 1 || iso > 1 ? 0.5 : 0.0), p0.Y() + (iso == 0 || iso > 1 ? 0.5 : 0.0));
      if (kind == 0) {
        gp_Dir2d d(gp_Vec2d(p0, p1));
        double s0 = r.next() % 2 ? 0.0 : r.uniform(-5, 5);
        gp_Pnt2d base(p0.X() - s0 * d.X(), p0.Y() - s0 * d.Y());
        f = s0; l = s0 + p0.Distance(p1);
        return new Geom2d_Line(base, d);
      }
      NCollection_Array1<gp_Pnt2d> p(1, 2); p(1) = p0; p(2) = p1;
      NCollection_Array1<double> k(1, 2); k(1) = r.uniform(-2, 2); k(2) = k(1) + r.uniform(0.5, 5);
      NCollection_Array1<int> m(1, 2); m(1) = m(2) = 2;
      occ::handle<Geom2d_BSplineCurve> c = new Geom2d_BSplineCurve(p, k, m, 1);
      f = c->FirstParameter(); l = c->LastParameter();
      return c;
    }
    case 1: {
      gp_Pnt2d c = inBox(r, b, 0.3);
      double rad = std::min(std::min(c.X() - b.u0, b.u1 - c.X()), std::min(c.Y() - b.v0, b.v1 - c.Y())) * r.uniform(0.3, 0.95);
      gp_Ax2d ax(c, gp_Dir2d(std::cos(r.uniform(0, 6)), std::sin(r.uniform(0, 6))));
      f = r.uniform(-1, 3); l = f + r.uniform(0.5, 2 * M_PI);
      return new Geom2d_Circle(ax, rad, r.next() % 2 == 0);
    }
    case 4: {
      int np = 2 + (int)(r.next() % 6);
      NCollection_Array1<gp_Pnt2d> p(1, np);
      for (int i = 1; i <= np; ++i) p(i) = inBox(r, b);
      occ::handle<Geom2d_BezierCurve> c = new Geom2d_BezierCurve(p);
      f = 0; l = 1;
      if (r.next() % 3 == 0) { f = r.uniform(0, 0.3); l = r.uniform(0.7, 1); }
      return c;
    }
    default: {
      int deg = 1 + (int)(r.next() % 5), nint = (int)(r.next() % 5);
      bool c0 = r.next() % 3 == 0;
      std::vector<double> kv{r.uniform(-3, 3)};
      std::vector<int> mv{deg + 1};
      int np = deg + 1;
      for (int i = 0; i < nint; ++i) {
        kv.push_back(kv.back() + r.uniform(0.1, 2));
        int mu = c0 && i == 0 ? deg : 1 + (int)(r.next() % std::max(1, deg - 1));
        mv.push_back(mu); np += mu;
      }
      kv.push_back(kv.back() + r.uniform(0.1, 2)); mv.push_back(deg + 1);
      NCollection_Array1<gp_Pnt2d> p(1, np);
      // a wandering walk (more realistic than independent poles): each pole near the last
      gp_Pnt2d q = inBox(r, b, 0.2);
      double su = (b.u1 - b.u0) * 0.15, sv = (b.v1 - b.v0) * 0.15;
      for (int i = 1; i <= np; ++i) {
        p(i) = q;
        q.SetX(std::min(b.u1, std::max(b.u0, q.X() + r.uniform(-su, su))));
        q.SetY(std::min(b.v1, std::max(b.v0, q.Y() + r.uniform(-sv, sv))));
      }
      NCollection_Array1<double> k(1, (int)kv.size());
      NCollection_Array1<int> m(1, (int)kv.size());
      for (size_t i = 0; i < kv.size(); ++i) { k((int)i + 1) = kv[i]; m((int)i + 1) = mv[i]; }
      occ::handle<Geom2d_BSplineCurve> c;
      if (r.next() % 4 == 0) {
        NCollection_Array1<double> w(1, np);
        for (int i = 1; i <= np; ++i) w(i) = r.uniform(0.5, 2);
        c = new Geom2d_BSplineCurve(p, w, k, m, deg);
      } else c = new Geom2d_BSplineCurve(p, k, m, deg);
      f = c->FirstParameter(); l = c->LastParameter();
      if (r.next() % 4 == 0) { double d = l - f; f += r.uniform(0, 0.2) * d; l -= r.uniform(0, 0.2) * d; }
      return c;
    }
  }
}

/// The reparametrisation phi: [a, b] -> [f, l]. kind 0 affine, 1 affine + sine, 2 power, 3 identity (a=f, b=l).
struct Phi {
  int kind; double a, b, f, l, w, p;
  double operator()(double t) const {
    double x = (t - a) / (b - a);
    switch (kind) {
      case 1: x = x + w * std::sin(2 * M_PI * x) / (2 * M_PI); break;
      case 2: x = std::pow(x, p); break;
      default: break;
    }
    return f + (l - f) * x;
  }
};

/// One edge on one face: c3d on [a, b] fitted (GeomAPI_PointsToBSpline) through S(pcurve(phi(t))), sometimes
/// pushed off the surface along its normal by `noise`. Inputs in "brep"; read back.
struct EdgeCase {
  std::string brep;
  TopoDS_Edge E;
  TopoDS_Face F;
  occ::handle<Geom_Curve> c3d;
  occ::handle<Geom2d_Curve> c2d;
  occ::handle<Geom_Surface> S;
  double a = 0, b = 0, f = 0, l = 0;
  int skind = 0, pkind = 0, phik = 0;
  double noise = 0;
  bool ok = false;
};

inline EdgeCase edgeCase(Rng &r, int skind, int pkind, bool allowNoise = true) {
  EdgeCase ec;
  ec.skind = skind; ec.pkind = pkind;
  Box box;
  occ::handle<Geom_Surface> S = surface(r, skind, box);
  double f, l;
  occ::handle<Geom2d_Curve> c2d = pcurve(r, pkind, box, f, l);
  Phi phi;
  phi.kind = (int)(r.next() % 4);
  phi.f = f; phi.l = l;
  if (phi.kind == 3) { phi.a = f; phi.b = l; }
  else { phi.a = r.next() % 3 == 0 ? f : r.uniform(-10, 10); phi.b = phi.a + (l - f) * std::pow(10.0, r.uniform(-1, 1)); }
  phi.w = r.uniform(-0.9, 0.9); phi.p = r.uniform(0.5, 2.0);
  ec.phik = phi.kind;
  double noise = 0;
  if (allowNoise && r.next() % 4 == 0) noise = std::pow(10.0, r.uniform(-6, -1));
  ec.noise = noise;
  int n = 12 + (int)(r.next() % 50);
  NCollection_Array1<gp_Pnt> pts(1, n);
  NCollection_Array1<double> prm(1, n);
  for (int i = 1; i <= n; ++i) {
    double t = phi.a + (phi.b - phi.a) * (i - 1.0) / (n - 1);
    gp_Pnt2d uv = c2d->Value(phi(t));
    gp_Pnt p; gp_Vec du, dv;
    S->D1(uv.X(), uv.Y(), p, du, dv);
    if (noise > 0) {
      gp_Vec nn = du.Crossed(dv);
      if (nn.Magnitude() > 1e-9) p.Translate(nn.Normalized() * (noise * std::sin(3.0 * i)));
    }
    pts(i) = p; prm(i) = t;
  }
  try {
    GeomAPI_PointsToBSpline fit(pts, prm, 3, 8, GeomAbs_C2, 1e-7);
    if (!fit.IsDone()) return ec;
    ec.c3d = fit.Curve();
  } catch (const Standard_Failure &) { return ec; }
  BRep_Builder B;
  TopoDS_Face F; B.MakeFace(F, S, 1e-7);
  TopoDS_Edge E; B.MakeEdge(E, ec.c3d, 1e-7);
  B.Range(E, phi.a, phi.b, true);
  B.UpdateEdge(E, c2d, F, 1e-7);
  B.Range(E, F, f, l);
  B.SameParameter(E, false);
  B.SameRange(E, false);
  TopoDS_Compound c; B.MakeCompound(c);
  B.Add(c, E); B.Add(c, F);
  TopoDS_Shape rb = ba::roundTrip(c, ec.brep);
  TopoDS_Iterator it(rb);
  ec.E = TopoDS::Edge(it.Value()); it.Next();
  ec.F = TopoDS::Face(it.Value());
  double ea, eb;
  ec.c3d = BRep_Tool::Curve(ec.E, ea, eb);
  ec.c2d = BRep_Tool::CurveOnSurface(ec.E, ec.F, ec.f, ec.l);
  ec.S = BRep_Tool::Surface(ec.F);
  ec.a = ea; ec.b = eb;
  ec.ok = !ec.c3d.IsNull() && !ec.c2d.IsNull() && !ec.S.IsNull();
  return ec;
}

/// A 2D curve's data: "t" type (0 B-spline, 1 Bezier, 2 line, 3 circle, 4 trimmed, 5 other) and for B-splines
/// degree, rational, periodic, knots, mults, poles (x y pairs), weights; always "r" (first, last) and 9 values.
inline void putC2d(Obj &o, const char *key, const occ::handle<Geom2d_Curve> &c) {
  Obj q;
  if (c.IsNull()) { o.raw(key, "null"); return; }
  int t = 5;
  if (c->IsKind(STANDARD_TYPE(Geom2d_BSplineCurve))) t = 0;
  else if (c->IsKind(STANDARD_TYPE(Geom2d_BezierCurve))) t = 1;
  else if (c->IsKind(STANDARD_TYPE(Geom2d_Line))) t = 2;
  else if (c->IsKind(STANDARD_TYPE(Geom2d_Circle))) t = 3;
  else if (c->IsKind(STANDARD_TYPE(Geom2d_TrimmedCurve))) t = 4;
  q.i("t", t);
  double f = c->FirstParameter(), l = c->LastParameter();
  q.a("r", {f, l});
  if (t == 0) {
    occ::handle<Geom2d_BSplineCurve> b = occ::down_cast<Geom2d_BSplineCurve>(c);
    q.i("d", b->Degree()).i("rat", b->IsRational()).i("per", b->IsPeriodic());
    V k, p, w; I m;
    for (int i = 1; i <= b->NbKnots(); ++i) { k.push_back(b->Knot(i)); m.push_back(b->Multiplicity(i)); }
    for (int i = 1; i <= b->NbPoles(); ++i) { p.push_back(b->Pole(i).X()); p.push_back(b->Pole(i).Y()); w.push_back(b->Weight(i)); }
    q.a("k", k).ia("m", m).a("p", p);
    if (b->IsRational()) q.a("w", w);
  }
  double ff = Precision::IsInfinite(f) ? -10 : f, ll = Precision::IsInfinite(l) ? 10 : l;
  V v;
  for (int i = 0; i <= 8; ++i) {
    gp_Pnt2d p = c->Value(ff + (ll - ff) * i / 8.0);
    v.push_back(p.X()); v.push_back(p.Y());
  }
  q.a("v", v);
  o.raw(key, q.done());
}

inline void putC3d(Obj &o, const char *key, const occ::handle<Geom_BSplineCurve> &b) {
  if (b.IsNull()) { o.raw(key, "null"); return; }
  Obj q;
  q.i("d", b->Degree()).i("rat", b->IsRational()).i("per", b->IsPeriodic());
  V k, p, w; I m;
  for (int i = 1; i <= b->NbKnots(); ++i) { k.push_back(b->Knot(i)); m.push_back(b->Multiplicity(i)); }
  for (int i = 1; i <= b->NbPoles(); ++i) { gp_Pnt x = b->Pole(i); p.push_back(x.X()); p.push_back(x.Y()); p.push_back(x.Z()); w.push_back(b->Weight(i)); }
  q.a("k", k).ia("m", m).a("p", p);
  if (b->IsRational()) q.a("w", w);
  o.raw(key, q.done());
}
}  // namespace ax2

// ---- any 3D curve / random 2D curves (GeomLib oracle)
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_Parabola.hxx>

namespace ax2 {
/// "t" type (0 B-spline, 1 Bezier, 2 line, 3 circle, 4 ellipse, 5 hyperbola, 6 parabola, 7 trimmed, 8 offset),
/// "r" range, 9 values over the range (infinite ends clamped to -10 / 10), B-spline data.
inline void putCurve3(Obj &o, const char *key, const occ::handle<Geom_Curve> &c) {
  if (c.IsNull()) { o.raw(key, "null"); return; }
  Obj q;
  int t = 9;
  if (c->IsKind(STANDARD_TYPE(Geom_BSplineCurve))) t = 0;
  else if (c->IsKind(STANDARD_TYPE(Geom_BezierCurve))) t = 1;
  else if (c->IsKind(STANDARD_TYPE(Geom_Line))) t = 2;
  else if (c->IsKind(STANDARD_TYPE(Geom_Circle))) t = 3;
  else if (c->IsKind(STANDARD_TYPE(Geom_Ellipse))) t = 4;
  else if (c->IsKind(STANDARD_TYPE(Geom_Hyperbola))) t = 5;
  else if (c->IsKind(STANDARD_TYPE(Geom_Parabola))) t = 6;
  else if (c->IsKind(STANDARD_TYPE(Geom_TrimmedCurve))) t = 7;
  else if (c->IsKind(STANDARD_TYPE(Geom_OffsetCurve))) t = 8;
  q.i("t", t);
  double f = c->FirstParameter(), l = c->LastParameter();
  q.a("r", {f, l});
  if (t == 0) {
    occ::handle<Geom_BSplineCurve> b = occ::down_cast<Geom_BSplineCurve>(c);
    V k, p, w; I m;
    for (int i = 1; i <= b->NbKnots(); ++i) { k.push_back(b->Knot(i)); m.push_back(b->Multiplicity(i)); }
    for (int i = 1; i <= b->NbPoles(); ++i) { gp_Pnt x = b->Pole(i); p.push_back(x.X()); p.push_back(x.Y()); p.push_back(x.Z()); w.push_back(b->Weight(i)); }
    q.i("d", b->Degree()).i("rat", b->IsRational()).i("per", b->IsPeriodic()).a("k", k).ia("m", m).a("p", p);
    if (b->IsRational()) q.a("w", w);
  }
  double ff = Precision::IsInfinite(f) ? -10 : f, ll = Precision::IsInfinite(l) ? 10 : l;
  V v;
  for (int i = 0; i <= 8; ++i) { gp_Pnt p = c->Value(ff + (ll - ff) * i / 8.0); v.push_back(p.X()); v.push_back(p.Y()); v.push_back(p.Z()); }
  q.a("v", v);
  o.raw(key, q.done());
}

/// A random 2D curve of every kind (line, circle, ellipse, hyperbola, parabola, Bezier, B-spline, trimmed,
/// offset), in [-10, 10]^2.
inline occ::handle<Geom2d_Curve> anyCurve2d(Rng &r, int kind) {
  Box b{-10, 10, -10, 10};
  gp_Ax22d ax(gp_Pnt2d(r.uniform(-5, 5), r.uniform(-5, 5)), gp_Dir2d(std::cos(r.uniform(0, 6.28)), std::sin(r.uniform(0, 6.28))), r.next() % 2 == 0);
  double f, l;
  switch (kind) {
    case 0: return pcurve(r, 0, b, f, l);
    case 1: return new Geom2d_Circle(ax, r.uniform(0.5, 5));
    case 2: { double a = r.uniform(1, 5); return new Geom2d_Ellipse(ax, a, a * r.uniform(0.2, 1)); }
    case 3: return new Geom2d_Hyperbola(ax, r.uniform(0.5, 3), r.uniform(0.5, 3));
    case 4: return new Geom2d_Parabola(ax, r.uniform(0.2, 3));
    case 5: return pcurve(r, 4, b, f, l);
    case 6: return pcurve(r, 2, b, f, l);
    case 7: {
      occ::handle<Geom2d_Curve> c = anyCurve2d(r, (int)(r.next() % 7));
      double c0 = Precision::IsInfinite(c->FirstParameter()) ? r.uniform(-3, 0) : c->FirstParameter();
      double c1 = Precision::IsInfinite(c->LastParameter()) ? r.uniform(0.5, 3) : c->LastParameter();
      if (c->IsPeriodic()) { c0 = r.uniform(-2, 2); c1 = c0 + r.uniform(0.5, 6); }
      double u0 = c0 + (c1 - c0) * r.uniform(0, 0.4), u1 = c1 - (c1 - c0) * r.uniform(0, 0.4);
      return new Geom2d_TrimmedCurve(c, u0, u1);
    }
    default: {
      occ::handle<Geom2d_Curve> c = anyCurve2d(r, 1 + (int)(r.next() % 2));
      return new Geom2d_OffsetCurve(c, r.uniform(-0.4, 2));
    }
  }
}
}  // namespace ax2
