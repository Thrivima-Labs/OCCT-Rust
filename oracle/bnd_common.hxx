// Shared helpers for the occt-bnd oracles: box "recipes" (a list of Bnd_Box / Bnd_Box2d calls the Rust test replays
// exactly) and raw access to the private box fields (so the goldens hold the exact stored state, not only what the
// getters show).
#pragma once
#include "gp_common.hxx"
#include <Standard_Failure.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Vec2d.hxx>
#include <gp_Trsf2d.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Mat2d.hxx>
#include <array>
#include <optional>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <iostream>
#include <list>
#define private public
#define protected public
#include <Bnd_Box.hxx>
#include <Bnd_Box2d.hxx>
#include <Bnd_B2.hxx>
#include <Bnd_B3.hxx>
#undef private
#undef protected

namespace bndo {
using gpo::V;
using gpo::put;
using oracle::Rng;

inline void raw(V &v, const Bnd_Box &b) {
  for (double x : {b.Xmin, b.Xmax, b.Ymin, b.Ymax, b.Zmin, b.Zmax, b.Gap}) v.push_back(x);
  v.push_back((double)b.Flags);
}
inline void raw(V &v, const Bnd_Box2d &b) {
  for (double x : {b.Xmin, b.Xmax, b.Ymin, b.Ymax, b.Gap}) v.push_back(x);
  v.push_back((double)b.Flags);
}
inline void put2(V &v, const gp_XY &p) { v.push_back(p.X()); v.push_back(p.Y()); }
inline void put2(V &v, const gp_Trsf2d &t) {
  v.push_back(t.ScaleFactor()); v.push_back((double)t.Form());
  const gp_Mat2d &m = t.HVectorialPart();
  for (int i = 1; i <= 2; ++i) for (int j = 1; j <= 2; ++j) v.push_back(m(i, j));
  put2(v, t.TranslationPart());
}

// A coordinate in a box-friendly range: mostly ±100, sometimes huge or tiny, sometimes a "special" value.
inline double bc(Rng &r) {
  switch (r.next() % 16) {
    case 0: return r.uniform(-1e6, 1e6);
    case 1: return r.uniform(-1e-6, 1e-6);
    case 2: return r.uniform(-1e90, 1e90);
    case 3: return (double)(int)r.uniform(-5, 5);
    default: return r.uniform(-100, 100);
  }
}
inline double tol(Rng &r) {
  switch (r.next() % 6) {
    case 0: return 0.0;
    case 1: return r.uniform(-1e-3, 1e-3);
    case 2: return 1e-7;
    case 3: return r.uniform(0, 10);
    default: return r.uniform(0, 1e-2);
  }
}

/// Builds a random Bnd_Box and records the calls: [n, op, args..., op, args...].
///  ops: 0 SetVoid, 1 SetWhole, 2 Update(6), 3 Update(3), 4 SetGap, 5 Enlarge, 6 Add(P), 7 Add(D), 8 Open side k,
///       9 Set(P), 10 Set(P, D), 11 Add(P, D)
struct Box3 {
  Bnd_Box b;
  V rec;
  int n = 0;
  void op(int code, std::initializer_list<double> args) { rec.push_back(code); for (double a : args) rec.push_back(a); ++n; }
  V recipe() const { V v{(double)n}; v.insert(v.end(), rec.begin(), rec.end()); return v; }
};

inline gp_Dir bdir(Rng &r) {
  switch (r.next() % 6) {
    case 0: { static const double c[3] = {-1, 0, 1}; for (;;) { double x = c[r.next() % 3], y = c[r.next() % 3], z = c[r.next() % 3]; if (x || y || z) return gp_Dir(x, y, z); } }
    case 1: return gp_Dir(1, 1e-17, -1e-17);  // components below RealEpsilon
    default: return gpo::dir(r);
  }
}

inline Box3 box3(Rng &r) {
  Box3 B;
  int kind = r.next() % 12;
  if (kind == 0) return B;  // void
  if (kind == 1) { B.b.SetWhole(); B.op(1, {}); }
  if (kind == 2) { double x = bc(r), y = bc(r), z = bc(r); B.b.Set(gp_Pnt(x, y, z)); B.op(9, {x, y, z}); }
  if (kind == 3) { double x = bc(r), y = bc(r), z = bc(r); gp_Dir d = bdir(r); B.b.Set(gp_Pnt(x, y, z), d); B.op(10, {x, y, z, d.X(), d.Y(), d.Z()}); }
  int npts = kind == 1 ? (int)(r.next() % 2) : 1 + (int)(r.next() % 4);
  double base[3] = {bc(r), bc(r), bc(r)};
  double size = r.next() % 4 == 0 ? r.uniform(0, 1e-6) : r.uniform(0, 50);
  for (int i = 0; i < npts; ++i) {
    if (r.next() % 3 == 0) {
      double a[6];
      for (int k = 0; k < 3; ++k) { a[k] = base[k] + r.uniform(-size, size); a[k + 3] = a[k] + (r.next() % 8 == 0 ? -r.uniform(0, 1) : r.uniform(0, size)); }
      B.b.Update(a[0], a[1], a[2], a[3], a[4], a[5]);
      B.op(2, {a[0], a[1], a[2], a[3], a[4], a[5]});
    } else if (r.next() % 2) {
      double x = base[0] + r.uniform(-size, size), y = base[1] + r.uniform(-size, size), z = base[2] + r.uniform(-size, size);
      B.b.Update(x, y, z);
      B.op(3, {x, y, z});
    } else {
      double x = base[0] + r.uniform(-size, size), y = base[1] + r.uniform(-size, size), z = base[2] + r.uniform(-size, size);
      B.b.Add(gp_Pnt(x, y, z));
      B.op(6, {x, y, z});
    }
  }
  if (r.next() % 2) { double t = tol(r); B.b.SetGap(t); B.op(4, {t}); }
  if (r.next() % 3 == 0) { double t = tol(r); B.b.Enlarge(t); B.op(5, {t}); }
  if (r.next() % 5 == 0) { int k = (int)(r.next() % 6); switch (k) { case 0: B.b.OpenXmin(); break; case 1: B.b.OpenXmax(); break; case 2: B.b.OpenYmin(); break; case 3: B.b.OpenYmax(); break; case 4: B.b.OpenZmin(); break; default: B.b.OpenZmax(); } B.op(8, {(double)k}); }
  if (r.next() % 6 == 0) { gp_Dir d = bdir(r); B.b.Add(d); B.op(7, {d.X(), d.Y(), d.Z()}); }
  if (r.next() % 10 == 0) { double x = bc(r), y = bc(r), z = bc(r); gp_Dir d = bdir(r); B.b.Add(gp_Pnt(x, y, z), d); B.op(11, {x, y, z, d.X(), d.Y(), d.Z()}); }
  if (r.next() % 25 == 0) { B.b.SetVoid(); B.op(0, {}); }
  return B;
}

/// The same for Bnd_Box2d: ops 0 SetVoid, 1 SetWhole, 2 Update(4), 3 Update(2), 4 SetGap, 5 Enlarge, 6 Add(P),
/// 7 Add(D), 8 Open side k (0..3), 9 Set(P), 10 Set(P, D), 11 Add(P, D)
struct Box2 {
  Bnd_Box2d b;
  V rec;
  int n = 0;
  void op(int code, std::initializer_list<double> args) { rec.push_back(code); for (double a : args) rec.push_back(a); ++n; }
  V recipe() const { V v{(double)n}; v.insert(v.end(), rec.begin(), rec.end()); return v; }
};

inline gp_Dir2d bdir2(Rng &r) {
  switch (r.next() % 6) {
    case 0: { static const double c[3] = {-1, 0, 1}; for (;;) { double x = c[r.next() % 3], y = c[r.next() % 3]; if (x || y) return gp_Dir2d(x, y); } }
    case 1: return gp_Dir2d(1, 1e-17);
    default: for (;;) { double x = r.uniform(-1, 1), y = r.uniform(-1, 1); if (x * x + y * y > 1e-3) return gp_Dir2d(x, y); }
  }
}

inline Box2 box2(Rng &r) {
  Box2 B;
  int kind = r.next() % 12;
  if (kind == 0) return B;
  if (kind == 1) { B.b.SetWhole(); B.op(1, {}); }
  if (kind == 2) { double x = bc(r), y = bc(r); B.b.Set(gp_Pnt2d(x, y)); B.op(9, {x, y}); }
  if (kind == 3) { double x = bc(r), y = bc(r); gp_Dir2d d = bdir2(r); B.b.Set(gp_Pnt2d(x, y), d); B.op(10, {x, y, d.X(), d.Y()}); }
  int npts = kind == 1 ? (int)(r.next() % 2) : 1 + (int)(r.next() % 4);
  double base[2] = {bc(r), bc(r)};
  double size = r.next() % 4 == 0 ? r.uniform(0, 1e-6) : r.uniform(0, 50);
  for (int i = 0; i < npts; ++i) {
    if (r.next() % 3 == 0) {
      double a[4];
      for (int k = 0; k < 2; ++k) { a[k] = base[k] + r.uniform(-size, size); a[k + 2] = a[k] + (r.next() % 8 == 0 ? -r.uniform(0, 1) : r.uniform(0, size)); }
      B.b.Update(a[0], a[1], a[2], a[3]);
      B.op(2, {a[0], a[1], a[2], a[3]});
    } else if (r.next() % 2) {
      double x = base[0] + r.uniform(-size, size), y = base[1] + r.uniform(-size, size);
      B.b.Update(x, y);
      B.op(3, {x, y});
    } else {
      double x = base[0] + r.uniform(-size, size), y = base[1] + r.uniform(-size, size);
      B.b.Add(gp_Pnt2d(x, y));
      B.op(6, {x, y});
    }
    // Update after opening a side leaves that side alone in 2D: interleave openings with updates.
    if (r.next() % 8 == 0) { int k = (int)(r.next() % 4); switch (k) { case 0: B.b.OpenXmin(); break; case 1: B.b.OpenXmax(); break; case 2: B.b.OpenYmin(); break; default: B.b.OpenYmax(); } B.op(8, {(double)k}); }
  }
  if (r.next() % 2) { double t = tol(r); B.b.SetGap(t); B.op(4, {t}); }
  if (r.next() % 3 == 0) { double t = tol(r); B.b.Enlarge(t); B.op(5, {t}); }
  if (r.next() % 5 == 0) { int k = (int)(r.next() % 4); switch (k) { case 0: B.b.OpenXmin(); break; case 1: B.b.OpenXmax(); break; case 2: B.b.OpenYmin(); break; default: B.b.OpenYmax(); } B.op(8, {(double)k}); }
  if (r.next() % 6 == 0) { gp_Dir2d d = bdir2(r); B.b.Add(d); B.op(7, {d.X(), d.Y()}); }
  if (r.next() % 10 == 0) { double x = bc(r), y = bc(r); gp_Dir2d d = bdir2(r); B.b.Add(gp_Pnt2d(x, y), d); B.op(11, {x, y, d.X(), d.Y()}); }
  if (r.next() % 25 == 0) { B.b.SetVoid(); B.op(0, {}); }
  return B;
}

inline gp_Trsf2d trsf2(Rng &r) {
  gp_Trsf2d t;
  auto p = [&] { return gp_Pnt2d(gpo::coord(r), gpo::coord(r)); };
  switch (r.next() % 8) {
    case 0: break;
    case 1: t.SetRotation(p(), gpo::angle(r)); break;
    case 2: t.SetTranslation(gp_Vec2d(gpo::coord(r), gpo::coord(r))); break;
    case 3: t.SetMirror(p()); break;
    case 4: t.SetMirror(gp_Ax2d(p(), bdir2(r))); break;
    case 5: t.SetScale(p(), r.next() % 3 == 0 ? -r.uniform(0.1, 10) : r.uniform(0.1, 10)); break;
    case 6: { t.SetRotation(p(), gpo::angle(r)); gp_Trsf2d s; s.SetScale(p(), r.uniform(0.2, 5)); t.Multiply(s); break; }
    default: { t.SetRotation(p(), gpo::angle(r)); gp_Trsf2d s; s.SetTranslation(gp_Vec2d(gpo::coord(r), gpo::coord(r))); t.Multiply(s); break; }
  }
  return t;
}
}  // namespace bndo
