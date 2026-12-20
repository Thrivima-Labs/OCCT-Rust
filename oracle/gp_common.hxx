// Shared helpers for the gp oracles (owned by the occt-gp port): flattening gp objects into double arrays the Rust
// tests rebuild exactly, deterministic generators, and a case writer that records OCCT exceptions as "e":1.
#pragma once
#include "oracle.hxx"
#include <Standard_Failure.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Mat.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <gp_XYZ.hxx>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace gpo {
using V = std::vector<double>;
using oracle::Rng;

inline void put(V &v, double x) { v.push_back(x); }
inline void put(V &v, const gp_XYZ &p) { v.push_back(p.X()); v.push_back(p.Y()); v.push_back(p.Z()); }
inline void put(V &v, const gp_Pnt &p) { put(v, p.XYZ()); }
inline void put(V &v, const gp_Vec &p) { put(v, p.XYZ()); }
inline void put(V &v, const gp_Dir &p) { put(v, p.XYZ()); }
inline void put(V &v, const gp_Mat &m) { for (int i = 1; i <= 3; ++i) for (int j = 1; j <= 3; ++j) v.push_back(m(i, j)); }
inline void put(V &v, const gp_Ax1 &a) { put(v, a.Location()); put(v, a.Direction()); }
// Ax2 / Ax3: location, main direction, X direction, Y direction.
inline void put(V &v, const gp_Ax2 &a) { put(v, a.Location()); put(v, a.Direction()); put(v, a.XDirection()); put(v, a.YDirection()); }
inline void put(V &v, const gp_Ax3 &a) { put(v, a.Location()); put(v, a.Direction()); put(v, a.XDirection()); put(v, a.YDirection()); }
// Trsf: scale, form, matrix (without scale) row by row, translation.
inline void put(V &v, const gp_Trsf &t) { v.push_back(t.ScaleFactor()); v.push_back((double)t.Form()); put(v, t.HVectorialPart()); put(v, t.TranslationPart()); }
template <class A, class B, class... R> void put(V &v, const A &a, const B &b, const R &...r) { put(v, a); put(v, b, r...); }
template <class... R> V vals(const R &...r) { V v; put(v, r...); return v; }

/// Writes one case: op name, inputs, OCCT's outputs (or "e":1 when OCCT threw).
struct Writer {
  oracle::Out out;
  std::map<std::string, int> counts;
  explicit Writer(const char *name) { out.begin(name); }
  ~Writer() { out.end(); for (auto &c : counts) std::fprintf(stderr, "%-36s %d\n", c.first.c_str(), c.second); }
  void operator()(const std::string &op, const V &a, const std::function<V()> &f) {
    std::string s = "{\"op\":" + oracle::str(op) + ",\"a\":" + oracle::arr(a);
    try {
      V r = f();
      s += ",\"r\":" + oracle::arr(r) + "}";
    } catch (const Standard_Failure &) {
      s += ",\"e\":1}";
    }
    out.case_(s);
    counts[op]++;
  }
};

// Generators
inline double coord(Rng &r) {
  switch (r.next() % 8) {
    case 0: return r.uniform(-1e6, 1e6);
    case 1: return r.uniform(-1e-6, 1e-6);
    default: return r.uniform(-100, 100);
  }
}
inline gp_Pnt pnt(Rng &r) { return gp_Pnt(coord(r), coord(r), coord(r)); }
inline gp_XYZ xyz(Rng &r) { return gp_XYZ(coord(r), coord(r), coord(r)); }
inline gp_Vec vec(Rng &r) { return gp_Vec(xyz(r)); }
inline gp_Dir dir(Rng &r) {
  switch (r.next() % 10) {
    case 0: { static const gp_Dir s[6] = {gp_Dir(1, 0, 0), gp_Dir(0, 1, 0), gp_Dir(0, 0, 1), gp_Dir(-1, 0, 0), gp_Dir(0, -1, 0), gp_Dir(0, 0, -1)}; return s[r.next() % 6]; }
    case 1: return gp_Dir(r.uniform(-1, 1), r.uniform(-1e-9, 1e-9), r.uniform(-1e-9, 1e-9));
    default: {
      for (;;) {
        double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
        if (x * x + y * y + z * z > 1e-3) return gp_Dir(x, y, z);
      }
    }
  }
}
inline double angle(Rng &r) {
  static const double s[] = {0.0, M_PI, -M_PI, 2 * M_PI, M_PI / 2, -M_PI / 2, 1e-13, M_PI / 4, 3 * M_PI / 2, 1e-7};
  // Angles where glibc's sincos and its sin/cos differ by 1 ulp, and their doubles (for half-angle users): OCCT's
  // binary calls sincos in places (gp_Mat::SetRotation, gp_Quaternion, inline gp_Mat2d::SetRotation), so these
  // tell the two apart.
  static const double sc[] = {0.46800651464815513, 0.52421466832561148, 1.8234198388525265, -2.9645729165234949,
                              1.7902839659624927, 1.0868350907699966, -5.5026343935898616, -3.2377979954365417};
  if (r.next() % 5 == 0) return s[r.next() % 10];
  if (r.next() % 5 == 0) { double a = sc[r.next() % 8]; return r.next() % 2 ? a : 2 * a; }
  return r.uniform(-7, 7);
}
inline gp_Ax1 ax1(Rng &r) { return gp_Ax1(pnt(r), dir(r)); }
inline gp_Ax2 ax2(Rng &r) {
  gp_Dir n = dir(r);
  for (;;) {
    gp_Dir x = dir(r);
    if (!n.IsParallel(x, 1e-3)) return gp_Ax2(pnt(r), n, x);
  }
}
inline gp_Ax3 ax3(Rng &r) {
  gp_Ax3 a(ax2(r));
  if (r.next() % 3 == 0) a.YReverse();
  return a;
}
/// A transformation of a random form.
inline gp_Trsf trsf(Rng &r) {
  gp_Trsf t;
  switch (r.next() % 10) {
    case 0: break;
    case 1: t.SetRotation(ax1(r), angle(r)); break;
    case 2: t.SetTranslation(vec(r)); break;
    case 3: t.SetMirror(pnt(r)); break;
    case 4: t.SetMirror(ax1(r)); break;
    case 5: t.SetMirror(ax2(r)); break;
    case 6: t.SetScale(pnt(r), r.next() % 3 == 0 ? -r.uniform(0.1, 10) : r.uniform(0.1, 10)); break;
    case 7: t.SetTransformation(ax3(r), ax3(r)); break;
    case 8: { t.SetRotation(ax1(r), angle(r)); gp_Trsf s; s.SetScale(pnt(r), r.uniform(0.2, 5)); t.Multiply(s); break; }
    default: t.SetDisplacement(ax3(r), ax3(r)); break;
  }
  return t;
}
}  // namespace gpo
