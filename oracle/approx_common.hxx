// Shared helpers for the occt-approx oracles (approx*.cpp): JSON object building, integer arrays, random point
// sets weighted to the hard cases (collinear, coincident within tolerance, very uneven spacing, closed loops).
#pragma once
#include "oracle.hxx"
#include <Standard_Failure.hxx>
#include <string>
#include <vector>

namespace apx {
using V = std::vector<double>;
using I = std::vector<int>;

inline std::string iarr(const I &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}

// A JSON object under construction: o.f("k", 1.5).a("v", vec).i("n", 3) ... o.str()
struct Obj {
  std::string s = "{";
  bool first = true;
  Obj &key(const char *k) { if (!first) s += ","; first = false; s += "\""; s += k; s += "\":"; return *this; }
  Obj &f(const char *k, double v) { key(k); s += oracle::num(v); return *this; }
  Obj &i(const char *k, long v) { key(k); s += std::to_string(v); return *this; }
  Obj &a(const char *k, const V &v) { key(k); s += oracle::arr(v); return *this; }
  Obj &ia(const char *k, const I &v) { key(k); s += iarr(v); return *this; }
  Obj &str(const char *k, const std::string &v) { key(k); s += "\"" + v + "\""; return *this; }
  Obj &raw(const char *k, const std::string &v) { key(k); s += v; return *this; }
  std::string done() const { return s + "}"; }
};

// n points in `dim` dimensions, flat. Kinds: 0 random cloud, 1 smooth curve samples, 2 collinear, 3 very uneven
// spacing (geometric), 4 near-coincident pairs (spacing just above `tol`), 5 closed loop (circle-ish), 6 zig-zag.
inline V points(oracle::Rng &r, int n, int dim, int kind, double tol) {
  V p;
  double sc = r.uniform(0, 1) < 0.2 ? 1000.0 : (r.uniform(0, 1) < 0.2 ? 0.01 : 10.0);
  double a = r.uniform(0.5, 2.0), b = r.uniform(0.5, 2.0), c = r.uniform(-1, 1);
  double ox = r.uniform(-sc, sc), oy = r.uniform(-sc, sc), oz = r.uniform(-sc, sc);
  double dx = r.uniform(-1, 1), dy = r.uniform(-1, 1), dz = r.uniform(-1, 1);
  double t = 0;
  for (int k = 0; k < n; ++k) {
    double x, y, z;
    switch (kind) {
      case 0: x = r.uniform(-sc, sc); y = r.uniform(-sc, sc); z = r.uniform(-sc, sc); break;
      case 1: { double u = (double)k / (n - 1 > 0 ? n - 1 : 1) * 3.0; x = ox + sc * u; y = oy + sc * std::sin(a * u); z = oz + sc * c * std::cos(b * u); break; }
      case 2: { double u = r.uniform(0, 1) < 0.5 ? k : k + r.uniform(0, 0.9); x = ox + dx * u * sc; y = oy + dy * u * sc; z = oz + dz * u * sc; break; }
      case 3: { t += std::pow(10.0, r.uniform(-4, 1)); x = ox + sc * t; y = oy + sc * std::sin(t); z = oz + sc * 0.3 * t * t; break; }
      case 4: { t += (k % 2) ? 3.0 * tol : 1.0; x = ox + sc * 0 + t; y = oy + std::sin(t); z = oz + 0.1 * t; break; }
      case 5: { double u = 2 * M_PI * k / n; x = ox + sc * std::cos(u); y = oy + sc * b * std::sin(u); z = oz + sc * 0.2 * c * std::sin(2 * u); break; }
      default: { x = ox + k * sc * 0.1; y = oy + ((k % 2) ? sc * 0.05 : -sc * 0.05); z = oz + c * k; break; }
    }
    p.push_back(x);
    if (dim > 1) p.push_back(y);
    if (dim > 2) p.push_back(z);
  }
  return p;
}
}  // namespace apx

// ---- MultiLines (AppDef_MultiLine) ----
#include <AppDef_MultiLine.hxx>
#include <AppDef_MultiPointConstraint.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

namespace apx {
// A MultiLine in JSON form: "n3", "n2", "pts" (per multipoint: n3 3D points then n2 2D points, flat), "tg" (indices
// with tangents) + "tv" (their vectors, same layout), "cg" + "cv" for curvatures. Tangents and curvatures are
// always set for both 3D and 2D points (OCCT dereferences a null array otherwise).
struct ML {
  int n3 = 1, n2 = 0, np = 0;
  V pts, tv, cv;
  I tg, cg;
  int ncol() const { return 3 * n3 + 2 * n2; }
  AppDef_MultiLine build() const {
    AppDef_MultiLine ml(np);
    const int nc = ncol();
    auto vecs = [&](const V &v, size_t k, AppDef_MultiPointConstraint &m, bool curv) {
      int c = (int)k * nc;
      for (int i = 1; i <= n3; ++i, c += 3) {
        gp_Vec t(v[c], v[c + 1], v[c + 2]);
        if (curv) m.SetCurv(i, t); else m.SetTang(i, t);
      }
      for (int i = 1; i <= n2; ++i, c += 2) {
        gp_Vec2d t(v[c], v[c + 1]);
        if (curv) m.SetCurv2d(n3 + i, t); else m.SetTang2d(n3 + i, t);
      }
    };
    for (int j = 1; j <= np; ++j) {
      AppDef_MultiPointConstraint m(n3, n2);
      int c = (j - 1) * nc;
      for (int i = 1; i <= n3; ++i, c += 3) m.SetPoint(i, gp_Pnt(pts[c], pts[c + 1], pts[c + 2]));
      for (int i = 1; i <= n2; ++i, c += 2) m.SetPoint2d(n3 + i, gp_Pnt2d(pts[c], pts[c + 1]));
      for (size_t k = 0; k < tg.size(); ++k) if (tg[k] == j) vecs(tv, k, m, false);
      for (size_t k = 0; k < cg.size(); ++k) if (cg[k] == j) vecs(cv, k, m, true);
      ml.SetValue(j, m);
    }
    return ml;
  }
  bool has_tan(int j) const { for (int x : tg) if (x == j) return true; return false; }
  bool has_curv(int j) const { for (int x : cg) if (x == j) return true; return false; }
  void json(Obj &o) const {
    o.i("n3", n3).i("n2", n2).a("pts", pts).ia("tg", tg).a("tv", tv).ia("cg", cg).a("cv", cv);
  }
};

// np multipoints with n3 3D and n2 2D curves; each curve from apx::points with the same kind. Tangents (chord
// direction, scaled, sometimes reversed or zero) at the ends with probability ptan and at some interior points;
// curvatures likewise with pcurv.
inline ML multiline(oracle::Rng &r, int np, int n3, int n2, int kind, double tol, double ptan, double pcurv) {
  ML m;
  m.n3 = n3; m.n2 = n2; m.np = np;
  std::vector<V> c3, c2;
  for (int i = 0; i < n3; ++i) c3.push_back(points(r, np, 3, kind, tol));
  for (int i = 0; i < n2; ++i) c2.push_back(points(r, np, 2, kind, tol));
  for (int j = 0; j < np; ++j) {
    for (int i = 0; i < n3; ++i) for (int k = 0; k < 3; ++k) m.pts.push_back(c3[i][3 * j + k]);
    for (int i = 0; i < n2; ++i) for (int k = 0; k < 2; ++k) m.pts.push_back(c2[i][2 * j + k]);
  }
  const int nc = m.ncol();
  auto vec_at = [&](int j, bool curv) {
    int a = j > 1 ? j - 1 : j, b = j < np ? j + 1 : j;
    double s = r.uniform(0, 1) < 0.2 ? -1.0 : r.uniform(0.1, 3.0);
    if (r.uniform(0, 1) < 0.05) s = 0.0;
    V v;
    for (int k = 0; k < nc; ++k) {
      double d = m.pts[(b - 1) * nc + k] - m.pts[(a - 1) * nc + k];
      v.push_back(curv ? r.uniform(-1, 1) * std::fabs(d) * s + r.uniform(-0.1, 0.1) : d * s + r.uniform(-1e-3, 1e-3) * d);
    }
    return v;
  };
  for (int j = 1; j <= np; ++j) {
    bool end = j == 1 || j == np;
    if (r.uniform(0, 1) < (end ? ptan : ptan * 0.2)) { m.tg.push_back(j); V v = vec_at(j, false); m.tv.insert(m.tv.end(), v.begin(), v.end()); }
    if (r.uniform(0, 1) < (end ? pcurv : pcurv * 0.2)) { m.cg.push_back(j); V v = vec_at(j, true); m.cv.insert(m.cv.end(), v.begin(), v.end()); }
  }
  return m;
}
}  // namespace apx
