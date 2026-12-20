// Random B-spline inputs shared by the occt-bspl oracles (bspl*.cpp). Deterministic: splitmix64 from oracle.hxx.
#pragma once
#include "oracle.hxx"
#include <BSplCLib.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <vector>
#include <algorithm>

namespace bspl {
using oracle::Rng;
inline int irand(Rng &r, int a, int b) { return a + (int)(r.next() % (uint64_t)(b - a + 1)); }
inline bool chance(Rng &r, double p) { return r.uniform(0, 1) < p; }

struct Curve {
  int deg = 1;
  bool periodic = false;
  bool rational = false;
  std::vector<double> knots;
  std::vector<int> mults;
  std::vector<double> poles; // 3 per pole
  std::vector<double> weights;
  int nbPoles() const { return (int)poles.size() / 3; }
};

inline NCollection_Array1<double> A(const std::vector<double> &v) {
  NCollection_Array1<double> a(1, (int)v.size());
  for (size_t i = 0; i < v.size(); ++i) a((int)i + 1) = v[i];
  return a;
}
inline NCollection_Array1<int> AI(const std::vector<int> &v) {
  NCollection_Array1<int> a(1, (int)v.size());
  for (size_t i = 0; i < v.size(); ++i) a((int)i + 1) = v[i];
  return a;
}
inline std::vector<double> V(const NCollection_Array1<double> &a) {
  std::vector<double> v;
  for (int i = a.Lower(); i <= a.Upper(); ++i) v.push_back(a(i));
  return v;
}
inline std::vector<int> VI(const NCollection_Array1<int> &a) {
  std::vector<int> v;
  for (int i = a.Lower(); i <= a.Upper(); ++i) v.push_back(a(i));
  return v;
}
inline std::string arri(const std::vector<int> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += std::to_string(v[i]); }
  return s + "]";
}
inline std::string boolean(bool b) { return b ? "true" : "false"; }

// Knots: increasing, gaps mostly O(1), sometimes tiny.
inline std::vector<double> randomKnots(Rng &r, int n) {
  std::vector<double> k(n);
  k[0] = r.uniform(-5, 5);
  for (int i = 1; i < n; ++i) {
    double gap = chance(r, 0.1) ? r.uniform(1e-3, 1e-2) : r.uniform(0.05, 3.0);
    k[i] = k[i - 1] + gap;
  }
  if (chance(r, 0.2)) { // uniform knots on [0,1] or integers
    bool integers = chance(r, 0.5);
    for (int i = 0; i < n; ++i) k[i] = integers ? double(i) : double(i) / (n - 1);
  }
  return k;
}

inline std::vector<double> flatKnotsOf(const std::vector<double> &k, const std::vector<int> &m, int deg, bool periodic) {
  NCollection_Array1<double> K = A(k);
  NCollection_Array1<int> M = AI(m);
  NCollection_Array1<double> F(1, BSplCLib::KnotSequenceLength(M, deg, periodic));
  BSplCLib::KnotSequence(K, M, deg, periodic, F);
  return V(F);
}

inline Curve randomCurve(Rng &r, int deg, bool periodic, bool rational) {
  Curve c;
  c.deg = deg;
  c.periodic = periodic;
  for (;;) {
    int nk = irand(r, 2, 8);
    std::vector<int> m(nk);
    for (int i = 1; i + 1 < nk; ++i) m[i] = chance(r, 0.6) ? 1 : irand(r, 1, deg);
    if (periodic) {
      m[0] = m[nk - 1] = chance(r, 0.6) ? 1 : irand(r, 1, deg);
    } else {
      m[0] = chance(r, 0.7) ? deg + 1 : irand(r, 1, deg + 1);
      m[nk - 1] = chance(r, 0.7) ? deg + 1 : irand(r, 1, deg + 1);
    }
    NCollection_Array1<int> M = AI(m);
    int nb = BSplCLib::NbPoles(deg, periodic, M);
    if (nb < deg + 1) continue;
    if (!periodic && BSplCLib::FirstUKnotIndex(deg, M) >= BSplCLib::LastUKnotIndex(deg, M)) continue;
    c.mults = m;
    c.knots = randomKnots(r, nk);
    if (!periodic) {
      // A domain end inside a run of equal flat knots makes OCCT's flat-knot LocateParameter walk past the last
      // span and read beyond the array (undefined behaviour): not a meaningful golden.
      std::vector<double> fk = flatKnotsOf(c.knots, m, deg, periodic);
      int first = deg + 1, last = (int)fk.size() - deg;
      if (fk[first - 1] == fk[first] || fk[last - 1] == fk[last - 2]) continue;
    }
    c.poles.resize(3 * nb);
    for (auto &p : c.poles) p = r.uniform(-10, 10);
    if (rational) {
      c.rational = true;
      c.weights.resize(nb);
      double w0 = r.uniform(0.3, 3);
      for (auto &w : c.weights) w = chance(r, 0.25) ? w0 : r.uniform(0.3, 3);
    }
    return c;
  }
}

inline NCollection_Array1<gp_Pnt> P3(const Curve &c) {
  NCollection_Array1<gp_Pnt> a(1, c.nbPoles());
  for (int i = 0; i < c.nbPoles(); ++i) a(i + 1) = gp_Pnt(c.poles[3 * i], c.poles[3 * i + 1], c.poles[3 * i + 2]);
  return a;
}
inline NCollection_Array1<gp_Pnt2d> P2(const Curve &c) {
  NCollection_Array1<gp_Pnt2d> a(1, c.nbPoles());
  for (int i = 0; i < c.nbPoles(); ++i) a(i + 1) = gp_Pnt2d(c.poles[3 * i], c.poles[3 * i + 1]);
  return a;
}
inline NCollection_Array1<double> P1(const Curve &c) {
  NCollection_Array1<double> a(1, c.nbPoles());
  for (int i = 0; i < c.nbPoles(); ++i) a(i + 1) = c.poles[3 * i];
  return a;
}
inline std::vector<double> flatKnots(const Curve &c) {
  NCollection_Array1<double> K = A(c.knots);
  NCollection_Array1<int> M = AI(c.mults);
  NCollection_Array1<double> F(1, BSplCLib::KnotSequenceLength(M, c.deg, c.periodic));
  BSplCLib::KnotSequence(K, M, c.deg, c.periodic, F);
  return V(F);
}

// Parameters: random inside, every knot, the doubles around each knot, ends, and outside.
inline std::vector<double> params(Rng &r, const Curve &c, int nrand) {
  NCollection_Array1<int> M = AI(c.mults);
  int f = c.periodic ? 1 : BSplCLib::FirstUKnotIndex(c.deg, M);
  int l = c.periodic ? (int)c.knots.size() : BSplCLib::LastUKnotIndex(c.deg, M);
  double a = c.knots[f - 1], b = c.knots[l - 1];
  std::vector<double> u;
  for (int i = 0; i < nrand; ++i) u.push_back(r.uniform(a, b));
  for (int i = f; i <= l; ++i) {
    double k = c.knots[i - 1];
    u.push_back(k);
    if (chance(r, 0.5)) { u.push_back(std::nextafter(k, 1e300)); u.push_back(std::nextafter(k, -1e300)); }
  }
  u.push_back(a + (b - a) * 1e-12);
  u.push_back(b - (b - a) * 1e-12);
  if (c.periodic) {
    u.push_back(a - (b - a) * r.uniform(0, 3));
    u.push_back(b + (b - a) * r.uniform(0, 3));
  } else {
    u.push_back(a - r.uniform(0, 0.5));
    u.push_back(b + r.uniform(0, 0.5));
  }
  return u;
}

inline std::string curveJson(const Curve &c) {
  std::string s = "\"deg\":" + std::to_string(c.deg) + ",\"periodic\":" + boolean(c.periodic) +
                  ",\"knots\":" + oracle::arr(c.knots) + ",\"mults\":" + arri(c.mults) + ",\"poles\":" + oracle::arr(c.poles);
  if (c.rational) s += ",\"weights\":" + oracle::arr(c.weights);
  return s;
}
} // namespace bspl
