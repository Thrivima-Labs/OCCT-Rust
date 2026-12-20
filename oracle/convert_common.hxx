// Shared helpers for the occt-convert oracles (convert*.cpp): a case writer that records OCCT exceptions as
// "e":1, value packing, and random frames.
#pragma once
#include "oracle.hxx"
#include <Standard_Failure.hxx>
#include <cstdlib>
#include <functional>
#include <gp_Ax2d.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <string>
#include <vector>

namespace cvo {
using V = std::vector<double>;

struct Writer {
  oracle::Out out;
  long n = 0, e = 0;
  // One case: inputs, and the outputs `f` computes (or "e":1 when it throws a Standard_Failure).
  void operator()(const char *kind, const V &in, const std::function<V()> &f) {
    std::string s = std::string("{\"k\":\"") + kind + "\",\"in\":" + oracle::arr(in);
    if (std::getenv("CVO_TRACE")) std::fprintf(stderr, "%s\n", s.c_str());
    try {
      V o = f();
      s += ",\"out\":" + oracle::arr(o) + "}";
    } catch (Standard_Failure &) {
      s += ",\"e\":1}";
      ++e;
    }
    out.case_(s);
    ++n;
  }
  // A case the oracle itself refuses (a check compiled out of release OCCT): recorded as an error.
  void refuse(const char *kind, const V &in) {
    out.case_(std::string("{\"k\":\"") + kind + "\",\"in\":" + oracle::arr(in) + ",\"e\":1}");
    ++n;
    ++e;
  }
};

inline void put(V &o, double x) { o.push_back(x); }
inline void put(V &o, const gp_Pnt &p) { o.push_back(p.X()); o.push_back(p.Y()); o.push_back(p.Z()); }
inline void put(V &o, const gp_Pnt2d &p) { o.push_back(p.X()); o.push_back(p.Y()); }

// A random unit direction, sometimes an axis.
inline gp_Dir rdir(oracle::Rng &r) {
  int k = (int)(r.next() % 8);
  if (k == 0) return gp_Dir(0, 0, 1);
  if (k == 1) return gp_Dir(1, 0, 0);
  if (k == 2) return gp_Dir(0, -1, 0);
  for (;;) {
    double x = r.uniform(-1, 1), y = r.uniform(-1, 1), z = r.uniform(-1, 1);
    if (x * x + y * y + z * z > 0.05) return gp_Dir(x, y, z);
  }
}
// A random frame: location, main direction, a reference X direction (not parallel), handedness.
inline V rax3(oracle::Rng &r) {
  gp_Dir n = rdir(r), x;
  do { x = rdir(r); } while (n.IsParallel(x, 0.1));
  double s = r.uniform(0, 1) < 0.25 ? 100.0 : 5.0;
  return {r.uniform(-s, s), r.uniform(-s, s), r.uniform(-s, s), n.X(), n.Y(), n.Z(), x.X(), x.Y(), x.Z(),
          r.uniform(0, 1) < 0.2 ? 0.0 : 1.0};
}
inline gp_Ax3 ax3(const V &a, size_t i) {
  gp_Ax3 ax(gp_Pnt(a[i], a[i + 1], a[i + 2]), gp_Dir(a[i + 3], a[i + 4], a[i + 5]), gp_Dir(a[i + 6], a[i + 7], a[i + 8]));
  if (a[i + 9] == 0.0) ax.YReverse();
  return ax;
}
}  // namespace cvo
