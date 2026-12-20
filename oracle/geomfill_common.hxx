// Shared JSON and geometry helpers for oracle/geomfill*.cpp
#pragma once
#include "oracle.hxx"

#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Law_BSpline.hxx>
#include <Law_Function.hxx>
#include <NCollection_Array1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <cstdio>
#include <string>
#include <vector>

namespace gf {
using oracle::num;
using oracle::Rng;

struct JObj {
  std::string s = "{";
  bool first = true;
  void sep() { if (!first) s += ","; first = false; }
  void key(const char* k) { sep(); s += '"'; s += k; s += "\":"; }
  void str(const char* k, const char* v) { key(k); s += '"'; s += v; s += '"'; }
  void i(const char* k, int v) { key(k); s += std::to_string(v); }
  void b(const char* k, bool v) { key(k); s += (v ? "1" : "0"); }
  void d(const char* k, double v) { key(k); s += num(v); }
  void raw(const char* k, const std::string& v) { key(k); s += v; }
  void da(const char* k, const std::vector<double>& v) {
    key(k);
    s += oracle::arr(v);
  }
  void da(const char* k, const double* v, int n) {
    key(k);
    s += '[';
    for (int idx = 0; idx < n; ++idx) {
      if (idx) s += ',';
      s += num(v[idx]);
    }
    s += ']';
  }
  void ia(const char* k, const std::vector<int>& v) {
    key(k);
    s += '[';
    for (size_t idx = 0; idx < v.size(); ++idx) {
      if (idx) s += ',';
      s += std::to_string(v[idx]);
    }
    s += ']';
  }
  void p3(const char* k, const gp_Pnt& p) {
    double a[3] = {p.X(), p.Y(), p.Z()};
    da(k, a, 3);
  }
  void v3(const char* k, const gp_Vec& v) {
    double a[3] = {v.X(), v.Y(), v.Z()};
    da(k, a, 3);
  }
  void dir3(const char* k, const gp_Dir& d) {
    double a[3] = {d.X(), d.Y(), d.Z()};
    da(k, a, 3);
  }
  std::string done() { s += '}'; return s; }
};

inline std::string lawBSToJson(const occ::handle<Law_BSpline>& b) {
  int np = b->NbPoles(), nk = b->NbKnots();
  std::vector<double> poles(np), weights(np), knots(nk);
  std::vector<int> mults(nk);
  for (int i = 1; i <= np; ++i) {
    poles[i - 1] = b->Pole(i);
    weights[i - 1] = b->Weight(i);
  }
  for (int i = 1; i <= nk; ++i) {
    knots[i - 1] = b->Knot(i);
    mults[i - 1] = b->Multiplicity(i);
  }
  JObj j;
  j.i("deg", b->Degree());
  j.b("per", b->IsPeriodic());
  j.b("rat", b->IsRational());
  j.i("cont", (int)b->Continuity());
  j.da("p", poles);
  j.da("w", weights);
  j.da("k", knots);
  j.ia("m", mults);
  return j.done();
}

inline std::string geomBSToJson(const occ::handle<Geom_BSplineCurve>& b) {
  int np = b->NbPoles(), nk = b->NbKnots();
  std::vector<double> poles(np * 3), weights(np), knots(nk);
  std::vector<int> mults(nk);
  for (int i = 1; i <= np; ++i) {
    gp_Pnt p = b->Pole(i);
    poles[(i - 1) * 3] = p.X();
    poles[(i - 1) * 3 + 1] = p.Y();
    poles[(i - 1) * 3 + 2] = p.Z();
    weights[i - 1] = b->Weight(i);
  }
  for (int i = 1; i <= nk; ++i) {
    knots[i - 1] = b->Knot(i);
    mults[i - 1] = b->Multiplicity(i);
  }
  JObj j;
  j.i("deg", b->Degree());
  j.b("per", b->IsPeriodic());
  j.b("rat", b->IsRational());
  j.da("p", poles);
  j.da("w", weights);
  j.da("k", knots);
  j.ia("m", mults);
  return j.done();
}

inline std::string geomBezToJson(const occ::handle<Geom_BezierCurve>& b) {
  int np = b->NbPoles();
  std::vector<double> poles(np * 3), weights(np);
  for (int i = 1; i <= np; ++i) {
    gp_Pnt p = b->Pole(i);
    poles[(i - 1) * 3] = p.X();
    poles[(i - 1) * 3 + 1] = p.Y();
    poles[(i - 1) * 3 + 2] = p.Z();
    weights[i - 1] = b->Weight(i);
  }
  JObj j;
  j.i("deg", b->Degree());
  j.b("rat", b->IsRational());
  j.da("p", poles);
  j.da("w", weights);
  return j.done();
}

inline std::string trsfToJson(const gp_Trsf& t) {
  double a[12];
  for (int r = 1; r <= 3; ++r)
    for (int c = 1; c <= 4; ++c)
      a[(r - 1) * 4 + (c - 1)] = t.Value(r, c);
  return '[' + num(a[0]) + ',' + num(a[1]) + ',' + num(a[2]) + ',' + num(a[3]) + ','
             + num(a[4]) + ',' + num(a[5]) + ',' + num(a[6]) + ',' + num(a[7]) + ','
             + num(a[8]) + ',' + num(a[9]) + ',' + num(a[10]) + ',' + num(a[11]) + ']';
}

inline gp_Dir randDir(Rng& r) {
  double x, y, z, n2;
  do {
    x = r.uniform(-1.0, 1.0);
    y = r.uniform(-1.0, 1.0);
    z = r.uniform(-1.0, 1.0);
    n2 = x * x + y * y + z * z;
  } while (n2 < 0.01);
  return gp_Dir(x, y, z);
}

inline occ::handle<Geom_BSplineCurve> randGeomBS3d(Rng& r, bool allowRat = true, bool allowPer = false,
                                                     int minDeg = 1, int maxDeg = 4) {
  int deg = minDeg + (int)(r.next() % (maxDeg - minDeg + 1));
  bool per = allowPer && (r.next() % 3 == 0);
  int nk = per ? (deg + 2 + (int)(r.next() % 4)) : (2 + (int)(r.next() % 4));
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int> mults(1, nk);
  double t = r.uniform(-2.0, 2.0);
  for (int i = 1; i <= nk; ++i) {
    knots(i) = t;
    t += r.uniform(0.3, 1.5);
  }
  if (per) {
    int m0 = 1;
    mults(1) = m0;
    mults(nk) = m0;
    for (int i = 2; i < nk; ++i) mults(i) = 1;
  } else {
    mults(1) = deg + 1;
    mults(nk) = deg + 1;
    for (int i = 2; i < nk; ++i) mults(i) = 1 + (int)(r.next() % std::min(deg, 2));
  }
  int np = 0;
  if (per) {
    for (int i = 1; i < nk; ++i) np += mults(i);
  } else {
    for (int i = 1; i <= nk; ++i) np += mults(i);
    np -= deg + 1;
  }
  NCollection_Array1<gp_Pnt> poles(1, np);
  for (int i = 1; i <= np; ++i) {
    poles(i) = gp_Pnt(r.uniform(-5.0, 5.0), r.uniform(-5.0, 5.0), r.uniform(-5.0, 5.0));
  }
  bool rat = allowRat && (r.next() % 2 == 0);
  if (rat) {
    NCollection_Array1<double> weights(1, np);
    for (int i = 1; i <= np; ++i) weights(i) = r.uniform(0.3, 3.0);
    return new Geom_BSplineCurve(poles, weights, knots, mults, deg, per);
  }
  return new Geom_BSplineCurve(poles, knots, mults, deg, per);
}

}  // namespace gf
