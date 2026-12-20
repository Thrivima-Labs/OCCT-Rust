// Goldens for IntAna2d: IntAna2d_AnaIntersection (every Perform) and IntAna2d_Conic, weighted toward parallel,
// coincident, concentric and tangent configurations.
//
// 2D layouts: Ax22d [loc(2), xdir(2), ydir(2)]; Lin2d [loc(2), dir(2)]; Circ2d [Ax22d, r]; Elips2d/Hypr2d
//   [Ax22d, R, r]; Parab2d [Ax22d, focal]. Curve kinds: 0 line, 1 circle, 2 ellipse, 3 parabola, 4 hyperbola.
// AnaIntersection result: done, guarded IsEmpty, guarded IdenticalElements, guarded ParallelElements,
//   guarded NbPoints, then for n in 1..nb+1 guarded Point(n): x, y, ParamOnFirst, SecondIsImplicit, guarded
//   ParamOnSecond.
#include "oracle.hxx"
#include <IntAna2d_AnaIntersection.hxx>
#include <IntAna2d_Conic.hxx>
#include <IntAna2d_IntPoint.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax22d.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab2d.hxx>
#include <functional>
#include <map>
#include <string>
#include <vector>

using oracle::Rng;
using V = std::vector<double>;

static void put(V &v, double x) { v.push_back(x); }
static void put(V &v, const gp_Pnt2d &p) { put(v, p.X()); put(v, p.Y()); }
static void put(V &v, const gp_Dir2d &p) { put(v, p.X()); put(v, p.Y()); }
static void put(V &v, const gp_XY &p) { put(v, p.X()); put(v, p.Y()); }
static void put(V &v, const gp_Ax22d &a) { put(v, a.Location()); put(v, a.XDirection()); put(v, a.YDirection()); }
static void put(V &v, const gp_Ax2d &a) { put(v, a.Location()); put(v, a.Direction()); }
static void put(V &v, const gp_Lin2d &l) { put(v, l.Location()); put(v, l.Direction()); }
static void put(V &v, const gp_Circ2d &c) { put(v, c.Axis()); put(v, c.Radius()); }
static void put(V &v, const gp_Elips2d &c) { put(v, c.Axis()); put(v, c.MajorRadius()); put(v, c.MinorRadius()); }
static void put(V &v, const gp_Hypr2d &c) { put(v, c.Axis()); put(v, c.MajorRadius()); put(v, c.MinorRadius()); }
static void put(V &v, const gp_Parab2d &c) { put(v, c.Axis()); put(v, c.Focal()); }

template <class F> static void guarded(V &v, F f) {
  V tmp;
  try { f(tmp); } catch (const Standard_Failure &) { v.push_back(-1); return; }
  v.push_back(1);
  v.insert(v.end(), tmp.begin(), tmp.end());
}

struct Writer {
  oracle::Out out;
  std::map<std::string, int> counts;
  explicit Writer(const char *name) { out.begin(name); }
  ~Writer() { out.end(); for (auto &c : counts) std::fprintf(stderr, "%-24s %d\n", c.first.c_str(), c.second); }
  void operator()(const std::string &op, const V &a, const std::function<V()> &f) {
    std::string s = "{\"op\":" + oracle::str(op) + ",\"a\":" + oracle::arr(a);
    try { V r = f(); s += ",\"r\":" + oracle::arr(r) + "}"; } catch (const Standard_Failure &) { s += ",\"e\":1}"; }
    out.case_(s);
    counts[op]++;
  }
};

static void dump(V &o, const IntAna2d_AnaIntersection &x) {
  put(o, x.IsDone() ? 1.0 : 0.0);
  guarded(o, [&](V &v) { put(v, x.IsEmpty() ? 1.0 : 0.0); });
  guarded(o, [&](V &v) { put(v, x.IdenticalElements() ? 1.0 : 0.0); });
  guarded(o, [&](V &v) { put(v, x.ParallelElements() ? 1.0 : 0.0); });
  int nb = 0;
  try { nb = x.NbPoints(); } catch (const Standard_Failure &) {}
  guarded(o, [&](V &v) { put(v, (double)x.NbPoints()); });
  for (int n = 1; n <= nb + 1; ++n) {
    guarded(o, [&](V &v) {
      const IntAna2d_IntPoint &p = x.Point(n);
      put(v, p.Value());
      put(v, p.ParamOnFirst());
      put(v, p.SecondIsImplicit() ? 1.0 : 0.0);
      guarded(v, [&](V &w) { put(w, p.ParamOnSecond()); });
    });
  }
}

// ---- generators ---------------------------------------------------------------------------------------------
static double pick(Rng &r, std::initializer_list<double> l) { return *(l.begin() + r.next() % l.size()); }
static double crd(Rng &r) {
  switch (r.next() % 8) {
    case 0: return 0.0;
    case 1: return (double)((int)(r.next() % 11) - 5);
    case 2: return r.uniform(-1e4, 1e4);
    default: return r.uniform(-10, 10);
  }
}
static gp_Pnt2d pnt(Rng &r) { return gp_Pnt2d(crd(r), crd(r)); }
static gp_Dir2d dir(Rng &r) {
  switch (r.next() % 4) {
    case 0: { static const gp_Dir2d s[4] = {gp_Dir2d(1, 0), gp_Dir2d(0, 1), gp_Dir2d(-1, 0), gp_Dir2d(0, -1)}; return s[r.next() % 4]; }
    case 1: return gp_Dir2d(1, pick(r, {1.0, -1.0, 1e-17, 1e-9}));
    default: { double a = r.uniform(0, 2 * M_PI); return gp_Dir2d(std::cos(a), std::sin(a)); }
  }
}
static double rad(Rng &r) {
  switch (r.next() % 6) {
    case 0: return pick(r, {1.0, 2.0, 0.5, 3.0});
    case 1: return r.uniform(1e-4, 1e-2);
    default: return r.uniform(0.1, 20);
  }
}
static gp_Ax2d ax(Rng &r, const gp_Pnt2d &p) { return gp_Ax2d(p, dir(r)); }
static bool sense(Rng &r) { return r.next() % 3 != 0; }

struct Curve {
  int kind;
  gp_Lin2d lin;
  gp_Circ2d circ;
  gp_Elips2d elips;
  gp_Parab2d parab;
  gp_Hypr2d hypr;
  void desc(V &v) const {
    put(v, (double)kind);
    switch (kind) {
      case 0: put(v, lin); break;
      case 1: put(v, circ); break;
      case 2: put(v, elips); break;
      case 3: put(v, parab); break;
      default: put(v, hypr);
    }
  }
  IntAna2d_Conic conic() const {
    switch (kind) {
      case 0: return IntAna2d_Conic(lin);
      case 1: return IntAna2d_Conic(circ);
      case 2: return IntAna2d_Conic(elips);
      case 3: return IntAna2d_Conic(parab);
      default: return IntAna2d_Conic(hypr);
    }
  }
};
/// A curve of a random kind, often related to (centred on, through, tangent to) the point p.
static Curve curve(Rng &r, const gp_Pnt2d &p, int kind = -1) {
  Curve c;
  c.kind = kind >= 0 ? kind : (int)(r.next() % 5);
  gp_Ax2d a = ax(r, p);
  double R = rad(r);
  c.lin = gp_Lin2d(a);
  c.circ = gp_Circ2d(a, R, sense(r));
  c.elips = gp_Elips2d(a, R * pick(r, {1.0, 1.5, 3.0}), R, sense(r));
  c.parab = gp_Parab2d(a, R, sense(r));
  c.hypr = gp_Hypr2d(a, R, rad(r), sense(r));
  return c;
}

int main() {
  Writer w("intana2d");
  Rng r(0x1a7a2d01);
  const int N = 800;

  // ---- Lin / Lin --------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d p = pnt(r);
    gp_Dir2d d = dir(r);
    gp_Lin2d l1(p, d);
    gp_Dir2d d2;
    switch (r.next() % 4) {
      case 0: d2 = d; break;
      case 1: d2 = d.Reversed(); break;
      case 2: d2 = d.Rotated(pick(r, {1e-16, 1e-12, 1e-8, M_PI / 2})); break;
      default: d2 = dir(r);
    }
    gp_Pnt2d q = r.next() % 2 ? gp_Pnt2d(p.XY() + pick(r, {0.0, 1e-16, 1.0, r.uniform(-5, 5)}) * gp_XY(-d.Y(), d.X()) + r.uniform(-5, 5) * d.XY()) : pnt(r);
    gp_Lin2d l2(q, d2);
    V a; put(a, l1); put(a, l2);
    w("lin_lin", a, [&] { V o; dump(o, IntAna2d_AnaIntersection(l1, l2)); return o; });
  }

  // ---- Circ / Circ ------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d c1 = pnt(r);
    double r1 = rad(r), r2 = pick(r, {r1, r1 * 0.5, r1 * 2, rad(r)});
    gp_Circ2d C1(ax(r, c1), r1, sense(r));
    double d = pick(r, {0.0, 1e-17, r1 + r2, std::abs(r1 - r2), (r1 + r2) * (1 + 1e-16), std::abs(r1 - r2) * (1 - 1e-15), r.uniform(0, 2 * (r1 + r2))});
    gp_Dir2d u = dir(r);
    gp_Circ2d C2(ax(r, gp_Pnt2d(c1.XY() + d * u.XY())), r2, sense(r));
    V a; put(a, C1); put(a, C2);
    w("circ_circ", a, [&] { V o; dump(o, IntAna2d_AnaIntersection(C1, C2)); return o; });
  }

  // ---- Lin / Circ -------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d c = pnt(r);
    double R = rad(r);
    gp_Circ2d C(ax(r, c), R, sense(r));
    gp_Dir2d d = dir(r);
    double off = pick(r, {0.0, R, -R, R * (1 + 1e-16), R * (1 - 1e-15), R * 0.5, r.uniform(-2 * R, 2 * R)});
    gp_Lin2d L(gp_Pnt2d(c.XY() + off * gp_XY(-d.Y(), d.X()) + r.uniform(-5, 5) * d.XY()), d);
    V a; put(a, L); put(a, C);
    w("lin_circ", a, [&] { V o; dump(o, IntAna2d_AnaIntersection(L, C)); return o; });
  }

  // ---- curves / conics --------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    gp_Pnt2d p = pnt(r);
    Curve c2 = curve(r, r.next() % 2 ? p : pnt(r));
    if (r.next() % 8 == 0) c2 = curve(r, p, 0);
    // the first element: same location (concentric/coaxial), or the very same curve, or random
    for (int k = 0; k < 5; ++k) {
      Curve c1 = curve(r, r.next() % 2 ? p : pnt(r), k);
      if (r.next() % 10 == 0 && c2.kind == k) c1 = c2;  // identical
      static const char *names[5] = {"lin_conic", "circ_conic", "elips_conic", "parab_conic", "hypr_conic"};
      V a; c1.desc(a); c2.desc(a);
      w(names[k], a, [&] {
        V o;
        IntAna2d_Conic C = c2.conic();
        switch (k) {
          case 0: dump(o, IntAna2d_AnaIntersection(c1.lin, C)); break;
          case 1: dump(o, IntAna2d_AnaIntersection(c1.circ, C)); break;
          case 2: dump(o, IntAna2d_AnaIntersection(c1.elips, C)); break;
          case 3: dump(o, IntAna2d_AnaIntersection(c1.parab, C)); break;
          default: dump(o, IntAna2d_AnaIntersection(c1.hypr, C));
        }
        return o;
      });
    }
  }

  // ---- Conic ------------------------------------------------------------------------------------------------
  for (int i = 0; i < N; ++i) {
    Curve c = curve(r, pnt(r));
    double x = crd(r), y = crd(r);
    gp_Ax2d a2 = r.next() % 4 == 0 ? gp_Ax2d() : ax(r, pnt(r));
    V a; c.desc(a); put(a, x); put(a, y); put(a, a2);
    w("conic", a, [&] {
      V o;
      IntAna2d_Conic C = c.conic();
      double A, B, Cc, D, E, F;
      C.Coefficients(A, B, Cc, D, E, F);
      put(o, A); put(o, B); put(o, Cc); put(o, D); put(o, E); put(o, F);
      put(o, C.Value(x, y));
      put(o, C.Grad(x, y));
      double val; gp_XY g;
      C.ValAndGrad(x, y, val, g);
      put(o, val); put(o, g);
      C.NewCoefficients(A, B, Cc, D, E, F, a2);
      put(o, A); put(o, B); put(o, Cc); put(o, D); put(o, E); put(o, F);
      return o;
    });
  }
  return 0;
}
