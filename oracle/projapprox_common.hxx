// Shared by the occt-projapprox oracles (oracle/projapprox*.cpp): a counting Adaptor3d_Curve, a fork-per-case
// runner that keeps OCCT crashes out of the goldens (and counts them), elementary surfaces, and generators of curves
// on (or near) surfaces, weighted to hard cases: seams, poles, apexes, curves off the surface, C0 knots.
#pragma once
#include "extrema_common.hxx"
#include <Adaptor3d_Curve.hxx>
#include <ElSLib.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <csignal>
#include <sys/wait.h>
#include <unistd.h>

using namespace ext;

namespace pa {

/// Counts EvalD0..EvalDN on a GeomAdaptor_Curve; Trim and ShallowCopy return the inner adaptor's (not counted), as a
/// subclass would have to.
class CountingCurve : public Adaptor3d_Curve {
public:
  GeomAdaptor_Curve c;
  mutable long n[5] = {0, 0, 0, 0, 0};
  explicit CountingCurve(const GeomAdaptor_Curve &g) : c(g) {}
  occ::handle<Adaptor3d_Curve> ShallowCopy() const override { return c.ShallowCopy(); }
  double FirstParameter() const override { return c.FirstParameter(); }
  double LastParameter() const override { return c.LastParameter(); }
  GeomAbs_Shape Continuity() const override { return c.Continuity(); }
  int NbIntervals(const GeomAbs_Shape S) const override { return c.NbIntervals(S); }
  void Intervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { c.Intervals(T, S); }
  occ::handle<Adaptor3d_Curve> Trim(const double a, const double b, const double t) const override { return c.Trim(a, b, t); }
  bool IsClosed() const override { return c.IsClosed(); }
  bool IsPeriodic() const override { return c.IsPeriodic(); }
  double Period() const override { return c.Period(); }
  double Resolution(const double r) const override { return c.Resolution(r); }
  GeomAbs_CurveType GetType() const override { return c.GetType(); }
  gp_Lin Line() const override { return c.Line(); }
  gp_Circ Circle() const override { return c.Circle(); }
  gp_Elips Ellipse() const override { return c.Ellipse(); }
  gp_Hypr Hyperbola() const override { return c.Hyperbola(); }
  gp_Parab Parabola() const override { return c.Parabola(); }
  int Degree() const override { return c.Degree(); }
  bool IsRational() const override { return c.IsRational(); }
  int NbPoles() const override { return c.NbPoles(); }
  int NbKnots() const override { return c.NbKnots(); }
  occ::handle<Geom_BezierCurve> Bezier() const override { return c.Bezier(); }
  occ::handle<Geom_BSplineCurve> BSpline() const override { return c.BSpline(); }
  occ::handle<Geom_OffsetCurve> OffsetCurve() const override { return c.OffsetCurve(); }
  gp_Pnt EvalD0(const double u) const override { n[0]++; return c.EvalD0(u); }
  Geom_Curve::ResD1 EvalD1(const double u) const override { n[1]++; return c.EvalD1(u); }
  Geom_Curve::ResD2 EvalD2(const double u) const override { n[2]++; return c.EvalD2(u); }
  Geom_Curve::ResD3 EvalD3(const double u) const override { n[3]++; return c.EvalD3(u); }
  gp_Vec EvalDN(const double u, const int k) const override { n[4]++; return c.EvalDN(u, k); }
};

/// Runs f in a child process. Returns 0 with r filled, 1 when OCCT threw, 2 when the child crashed (signal) or hung.
template <class F> int forked(F &&f, V &r) {
  int fd[2];
  if (pipe(fd) != 0) return 2;
  std::fflush(stdout);
  pid_t pid = fork();
  if (pid == 0) {
    close(fd[0]);
    alarm(60);
    int st = 0;
    V out;
    try { out = f(); } catch (const Standard_Failure &) { st = 1; } catch (const std::exception &) { st = 1; }
    long n = st ? -1 : (long)out.size();
    if (write(fd[1], &n, sizeof n) < 0) _exit(3);
    if (n > 0) {
      const char *p = (const char *)out.data();
      size_t left = out.size() * sizeof(double);
      while (left) { ssize_t k = write(fd[1], p, left); if (k <= 0) _exit(3); p += k; left -= k; }
    }
    _exit(0);
  }
  close(fd[1]);
  long n = -2;
  ssize_t k = read(fd[0], &n, sizeof n);
  if (k == (ssize_t)sizeof n && n >= 0) {
    r.resize(n);
    char *p = (char *)r.data();
    size_t left = n * sizeof(double);
    while (left) { ssize_t m = read(fd[0], p, left); if (m <= 0) break; p += m; left -= m; }
  }
  close(fd[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) return 2;
  if (k != (ssize_t)sizeof n) return 2;
  return n < 0 ? 1 : 0;
}

/// Writes one case through the Writer, unless OCCT crashed (counted per op in `crashes`).
struct Runner {
  Writer &w;
  std::map<std::string, int> crashes;
  template <class F> void operator()(const std::string &op, const V &in, F &&f) {
    V r;
    int st = forked(f, r);
    if (st == 2) { crashes[op]++; return; }
    if (st == 1) w(op, in, [] () -> V { throw Standard_Failure("recorded"); });
    else w(op, in, [&] { return r; });
  }
  ~Runner() { for (auto &c : crashes) std::fprintf(stderr, "CRASH %-30s %d\n", c.first.c_str(), c.second); }
};

// Surfaces: 0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus (inputs: kind, Ax3, r1, r2).
inline occ::handle<Geom_Surface> surface(int k, const gp_Ax3 &a, double r1, double r2) {
  switch (k) {
    case 0: return new Geom_Plane(a);
    case 1: return new Geom_CylindricalSurface(a, r1);
    case 2: return new Geom_ConicalSurface(a, r2, r1);
    case 3: return new Geom_SphericalSurface(a, r1);
    default: return new Geom_ToroidalSurface(a, r1, r2);
  }
}
inline void genSurface(Rng &r, int k, gp_Ax3 &a, double &r1, double &r2) {
  a = (r.next() % 4 == 0) ? gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)) : ax3(r);
  r1 = r.uniform(1, 20);
  r2 = 0;
  if (k == 2) r2 = (r.next() % 2 ? 1 : -1) * r.uniform(0.1, 1.3);
  if (k == 4) r2 = r1 * r.uniform(0.1, 0.9);
}
inline gp_Pnt sval(int k, const gp_Ax3 &a, double r1, double r2, double u, double v) {
  switch (k) {
    case 0: return ElSLib::Value(u, v, gp_Pln(a));
    case 1: return ElSLib::Value(u, v, gp_Cylinder(a, r1));
    case 2: return ElSLib::Value(u, v, gp_Cone(a, r2, r1));
    case 3: return ElSLib::Value(u, v, gp_Sphere(a, r1));
    default: return ElSLib::Value(u, v, gp_Torus(a, r1, r2));
  }
}
inline gp_Vec snormal(const occ::handle<Geom_Surface> &s, double u, double v) {
  gp_Pnt p; gp_Vec du, dv;
  s->D1(u, v, p, du, dv);
  gp_Vec n = du.Crossed(dv);
  if (n.Magnitude() < 1e-12) return gp_Vec(0, 0, 0);
  return n.Normalized();
}

/// A B-spline through points of a uv path mapped on surface k (sometimes lifted off it by `off` along the normal).
/// Paths: straight uv segments (often crossing the U seam or reaching a pole / apex), sinusoids, loops around.
inline bool genSurfaceBSpline(Rng &r, V &e, int k, const gp_Ax3 &a, double r1, double r2, double off) {
  occ::handle<Geom_Surface> s = surface(k, a, r1, r2);
  double u0 = r.uniform(-7, 7), u1 = u0 + r.uniform(-8, 8);
  double vlo = -10, vhi = 10;
  if (k == 3) { vlo = -M_PI / 2; vhi = M_PI / 2; }
  if (k == 4) { vlo = -7; vhi = 7; }
  double v0 = r.uniform(vlo, vhi), v1 = r.uniform(vlo, vhi);
  int mode = (int)(r.next() % 6);
  if (k == 3 && mode == 0) { v1 = (r.next() % 2 ? 1 : -1) * M_PI / 2; } // to a pole
  if (k == 2 && mode == 0) { v1 = -r1 / std::sin(r2); }                // to the apex
  if (mode == 1) { u1 = u0 + 2 * M_PI; }                                   // once around
  if (mode == 2) { u0 = 2 * M_PI * std::floor(u0 / (2 * M_PI)) + 1e-9 * (r.next() % 3); u1 = u0 + r.uniform(-3, 3); } // start on the seam
  int np = 4 + (int)(r.next() % 20);
  double amp = (mode == 3) ? r.uniform(0.1, 1.0) : 0.0;
  occ::handle<TColgp_HArray1OfPnt> pts = new TColgp_HArray1OfPnt(1, np);
  for (int i = 1; i <= np; ++i) {
    double t = (i - 1) / double(np - 1);
    double u = u0 + (u1 - u0) * t, v = v0 + (v1 - v0) * t + amp * std::sin(6 * t);
    gp_Pnt p = sval(k, a, r1, r2, u, v);
    if (off != 0) p.Translate(off * snormal(s, u, v));
    pts->SetValue(i, p);
  }
  for (int i = 2; i <= np; ++i) if (pts->Value(i).Distance(pts->Value(i - 1)) < 1e-6) return false;
  try {
    occ::handle<Geom_BSplineCurve> bs;
    if (r.next() % 3 == 0) {
      GeomAPI_PointsToBSpline app(pts->Array1(), 3, 8, GeomAbs_C2, 1e-6);
      if (!app.IsDone()) return false;
      bs = app.Curve();
    } else {
      GeomAPI_Interpolate in(pts, false, 1e-9);
      in.Perform();
      if (!in.IsDone()) return false;
      bs = in.Curve();
    }
    if (r.next() % 5 == 0 && bs->NbKnots() > 2) { // a C0 knot
      int ki = 2 + (int)(r.next() % (bs->NbKnots() - 2));
      bs->IncreaseMultiplicity(ki, bs->Degree());
    }
    encBS(e, bs);
  } catch (const Standard_Failure &) {
    return false;
  }
  return true;
}

/// A conic on (or near) surface k that the closed-form projectors do not handle: plane sections of cylinders and
/// cones (ellipses, parabolas, hyperbolas), circles tilted on spheres (through the poles sometimes), torus circles
/// off the isos, lines through a cone's apex, and conics lifted off the surface.
inline void genConicOn(Rng &r, V &e, int k, const gp_Ax3 &a, double r1, double r2) {
  gp_Pnt O = a.Location();
  gp_Dir Z = a.Direction(), X = a.XDirection();
  switch (k) {
    case 0: { // tilted conics over a plane, offset curves in it
      gp_Ax2 a2(O.Translated(r.uniform(-5, 5) * gp_Vec(X)), dir(r), X);
      for (;;) { try { a2 = gp_Ax2(O.Translated(r.uniform(-5, 5) * gp_Vec(X)), dir(r)); break; } catch (const Standard_Failure &) {} }
      switch (r.next() % 4) {
        case 0: put(e, 1.0); put(e, a2); put(e, r.uniform(0.5, 10)); break;
        case 1: { double p = r.uniform(0.5, 10), q = r.uniform(0.1, 10); put(e, 2.0); put(e, a2); put(e, std::max(p, q), std::min(p, q)); break; }
        case 2: put(e, 4.0); put(e, a2); put(e, r.uniform(0.5, 10)); break;
        default: { // offset of a circle in the plane
          put(e, 6.0, r.uniform(-3, 3)); put(e, Z, 0.0);
          put(e, 1.0); put(e, gp_Ax2(O, Z, X)); put(e, r.uniform(4, 10));
        }
      }
      return;
    }
    case 1: { // plane sections of the cylinder: ellipses; skew lines
      double tilt = r.uniform(0.05, 1.3);
      gp_Dir n = Z.Rotated(gp_Ax1(O, X), tilt);
      gp_Pnt c = O.Translated(r.uniform(-5, 5) * gp_Vec(Z));
      double maj = r1 / std::cos(tilt);
      if (r.next() % 6 == 0) { put(e, 0.0, gp_Ax1(O.Translated(r1 * 1.001 * gp_Vec(X)), Z.Rotated(gp_Ax1(O, X), 0.3))); return; }
      gp_Dir xd = gp_Dir(gp_Vec(n).Crossed(gp_Vec(X)).Crossed(gp_Vec(n)));
      gp_Ax2 a2(c, n, xd);
      double eps = (r.next() % 4 == 0) ? r.uniform(1e-4, 1e-2) : 0.0;
      put(e, 2.0); put(e, a2); put(e, std::max(maj + eps, r1 + eps), std::min(maj + eps, r1 + eps));
      return;
    }
    case 2: { // cone: lines through the apex; plane sections
      gp_Cone co(a, r2, r1);
      gp_Pnt ap = co.Apex();
      if (r.next() % 3 == 0) {
        double u = r.uniform(-7, 7);
        gp_Pnt P = ElSLib::Value(u, 1.0, co);
        gp_Dir d(gp_Vec(ap, P));
        if (r.next() % 2) d.Reverse();
        put(e, 0.0, gp_Ax1(ap.Translated(r.uniform(-1, 1) * gp_Vec(d)), d));
        return;
      }
      // a plane through a point of the axis, tilted: ellipse-like sections are not ProjLib_Cone's iso circles
      double tilt = r.uniform(0.05, 1.5);
      gp_Dir n = Z.Rotated(gp_Ax1(O, X), tilt);
      gp_Pnt c = O.Translated(r.uniform(1, 5) * gp_Vec(Z));
      double rad = std::abs(r1 + gp_Vec(O, c).Dot(gp_Vec(Z)) * std::tan(r2));
      gp_Dir xd = gp_Dir(gp_Vec(n).Crossed(gp_Vec(X)).Crossed(gp_Vec(n)));
      switch (r.next() % 3) {
        case 0: put(e, 2.0); put(e, gp_Ax2(c, n, xd)); put(e, rad * 1.5 + 0.1, rad + 0.05); break;
        case 1: put(e, 4.0); put(e, gp_Ax2(c, n, xd)); put(e, rad * 0.5 + 0.1); break;
        default: put(e, 3.0); put(e, gp_Ax2(c, n, xd)); put(e, rad + 0.1, rad * 0.5 + 0.1); break;
      }
      return;
    }
    case 3: { // sphere: tilted circles (great or small), some through the poles, some off the sphere
      double tilt = r.uniform(-1.5, 1.5);
      if (r.next() % 4 == 0) tilt = M_PI / 2; // meridian plane
      gp_Dir n = Z.Rotated(gp_Ax1(O, X.Rotated(gp_Ax1(O, Z), r.uniform(-7, 7))), tilt);
      double h = (r.next() % 3 == 0) ? 0.0 : r.uniform(-0.9, 0.9) * r1;
      double rr = std::sqrt(r1 * r1 - h * h);
      double eps = (r.next() % 4 == 0) ? r.uniform(1e-5, 1e-2) : 0.0;
      put(e, 1.0); put(e, gp_Ax2(O.Translated(h * gp_Vec(n)), r.next() % 2 ? n : n.Reversed())); put(e, rr + eps);
      return;
    }
    default: { // torus: circles tilted off the isos, small and large
      double tilt = r.uniform(0.02, 1.0);
      gp_Dir xu = X.Rotated(gp_Ax1(O, Z), r.uniform(-7, 7));
      gp_Dir n = Z.Rotated(gp_Ax1(O, xu), tilt);
      put(e, 1.0); put(e, gp_Ax2(O.Translated(r.uniform(-0.5, 0.5) * r2 * gp_Vec(Z)), n)); put(e, r1 + r.uniform(-0.9, 0.9) * r2);
      return;
    }
  }
}

/// Flattens a 2D or 3D B-spline result compactly: degree, periodic, rational, nbknots, nbpoles; the knots and
/// multiplicities (first and last 30 when there are more than 60, then their sums); the poles (and weights) the same
/// way; then Value at 9 parameters over the range. Sums run in index order (Rust does the same).
template <class B, class P> void putBSCompact(V &o, const occ::handle<B> &b, void (*pp)(V &, const P &)) {
  int nk = b->NbKnots(), np = b->NbPoles();
  put(o, (double)b->Degree(), b->IsPeriodic() ? 1.0 : 0.0, b->IsRational() ? 1.0 : 0.0, (double)nk, (double)np);
  auto pick = [](int n, int i) { return n <= 60 || i <= 30 || i > n - 30; };
  double ks = 0, ms = 0;
  for (int i = 1; i <= nk; ++i) { if (pick(nk, i)) put(o, b->Knot(i), (double)b->Multiplicity(i)); ks += b->Knot(i); ms += b->Multiplicity(i); }
  put(o, ks, ms);
  for (int i = 1; i <= np; ++i) if (pick(np, i)) { pp(o, b->Pole(i)); if (b->IsRational()) put(o, b->Weight(i)); }
  double f = b->FirstParameter(), l = b->LastParameter();
  for (int i = 0; i <= 8; ++i) pp(o, b->Value(f + (l - f) * i / 8.0));
}
inline void pp2(V &o, const gp_Pnt2d &p) { put(o, p.X(), p.Y()); }
inline void pp3(V &o, const gp_Pnt &p) { put(o, p); }
inline void put2dBS(V &o, const occ::handle<Geom2d_BSplineCurve> &b) { putBSCompact<Geom2d_BSplineCurve, gp_Pnt2d>(o, b, pp2); }
inline void put3dBS(V &o, const occ::handle<Geom_BSplineCurve> &b) { putBSCompact<Geom_BSplineCurve, gp_Pnt>(o, b, pp3); }

/// Raw-bit decoders matching Rust's `In::dir` / `In::ax3` (no re-normalization / re-orthogonalization).
inline gp_Dir rdDir(const double *p) {
  gp_Dir d;
  *reinterpret_cast<gp_XYZ *>(&d) = gp_XYZ(p[0], p[1], p[2]);
  return d;
}
inline gp_Ax3 rdAx3(const double *p) {
  gp_Ax3 a;
  struct A3 { gp_Ax1 axis; gp_Dir vydir; gp_Dir vxdir; };
  A3 *r = reinterpret_cast<A3 *>(&a);
  r->axis = gp_Ax1(gp_Pnt(p[0], p[1], p[2]), rdDir(p + 3));
  r->vxdir = rdDir(p + 6);
  r->vydir = rdDir(p + 9);
  return a;
}
} // namespace pa
