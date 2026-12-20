// Shared by oracle/intss_inter.cpp and oracle/intss_bench.cpp: the surface pairs IntPatch_Intersection is run on.
// Quadric pairs in "hard" relations (the generator of intss_impimp.cpp, with near-degenerate cones added), and
// the parametric kinds intss_common.hxx lacks: extrusions, revolutions and offsets (JSON below), placed near the
// other surface of the pair so that they meet, touch or nearly touch.
//
// Extra surface JSON (rebuilt by crates/occt-intss/tests/intss_inter.rs):
//   {"k":"ext","c":curve,"d":[3]}, {"k":"rev","c":curve,"ax":[p3,d3]}, {"k":"off","s":surface,"o":offset}
//   curve: {"k":"lin","p":[3],"d":[3]} | {"k":"cir","ax":[p3,n3,x3],"r"} | {"k":"eli","ax":[p3,n3,x3],"r","r2"}
//          | {"k":"bsc","p":[3n],"w"?,"kn":[..],"m":[..],"deg","per"} | {"k":"bzc","p":[3n],"w"?}
//          | {"k":"trm","c":curve,"u":[u1,u2]}
//   gp_Ax2(P, N, Vx) and gp_Dir(x, y, z) are built from the printed raw values.
#pragma once
#include "intss_common.hxx"
#include <GC_MakeSegment.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <gp.hxx>
#include <gp_Ax2.hxx>

namespace iss {
inline gp_XYZ operator-(const gp_XYZ &v) { return v.Reversed(); }
enum K { PLN = 0, CYL = 1, CON = 2, SPH = 3, TOR = 4, BSP = 5, BEZ = 6, EXT = 7, REV = 8, OFF = 9 };

// ------------------------------------------------------------------------------------------------------------
// Quadric pairs (as oracle/intss_impimp.cpp)
// ------------------------------------------------------------------------------------------------------------

// Local frame -> world: o, n, x given in the coordinates of `a`.
inline AxIn rel(const AxIn &a, const gp_XYZ &o, const gp_XYZ &n, const gp_XYZ &x, bool ind) {
  gp_Ax3 f = a.ax3();
  gp_XYZ X = f.XDirection().XYZ(), Y = f.YDirection().XYZ(), Z = f.Direction().XYZ(), P = f.Location().XYZ();
  auto w = [&](const gp_XYZ &v) { return X * v.X() + Y * v.Y() + Z * v.Z(); };
  gp_XYZ wo = P + w(o), wn = w(n), wx = w(x);
  AxIn r;
  for (int k = 0; k < 3; ++k) { r.p[k] = wo.Coord(k + 1); r.n[k] = wn.Coord(k + 1); r.x[k] = wx.Coord(k + 1); }
  r.ind = ind;
  return r;
}

// The gp_Ax3(P, N, Vx) checks made explicitly (the ASan build has No_Exception).
inline bool valid(const AxIn &a) {
  gp_XYZ n(a.n[0], a.n[1], a.n[2]), x(a.x[0], a.x[1], a.x[2]);
  if (n.Modulus() <= gp::Resolution() || x.Modulus() <= gp::Resolution()) return false;
  gp_XYZ N = n / n.Modulus(), X = x / x.Modulus();
  return N.CrossCrossed(X, N).Modulus() > gp::Resolution();
}

struct Spec {
  int kind;
  AxIn ax;
  double r = 1, r2 = 0.5, ang = 0.5;
};

// dom: 0 unbounded (natural bounds), 1 trimmed box, 2 trimmed box crossing the seam region.
inline Surf build(Rng &r, const Spec &s, int dom) {
  double bnd[4];
  const double *pb = nullptr;
  if (s.kind == PLN) {
    if (dom) {
      double u0 = r.uniform(-12, 0), v0 = r.uniform(-12, 0);
      bnd[0] = u0; bnd[1] = u0 + r.uniform(2, 24); bnd[2] = v0; bnd[3] = v0 + r.uniform(2, 24); pb = bnd;
    }
    return plane(s.ax, pb);
  }
  if (dom) {
    pb = bnd;
    if (dom == 1) { bnd[0] = r.next() % 2 ? 0.0 : r.uniform(0, 3); bnd[1] = r.next() % 2 ? 2 * M_PI : bnd[0] + r.uniform(0.5, 2 * M_PI - bnd[0]); }
    else { bnd[0] = r.uniform(-2, 0); bnd[1] = bnd[0] + r.uniform(1, 2 * M_PI); }
  }
  switch (s.kind) {
    case CYL:
      if (dom) { bnd[2] = r.uniform(-12, 0); bnd[3] = bnd[2] + r.uniform(1, 24); }
      return cylinder(s.ax, s.r, pb);
    case CON:
      if (dom) {
        double vapex = -s.r / sin(s.ang);
        if (r.next() % 2) { bnd[2] = vapex + r.uniform(0.01, 2); bnd[3] = bnd[2] + r.uniform(1, 15); }
        else { bnd[2] = vapex - r.uniform(0.5, 12); bnd[3] = vapex + r.uniform(0.5, 12); }
      }
      return cone(s.ax, s.ang, s.r, pb);
    case SPH:
      if (dom) {
        bnd[2] = r.next() % 2 ? -M_PI / 2 : r.uniform(-1.5, 0); bnd[3] = r.next() % 2 ? M_PI / 2 : r.uniform(0.1, 1.5);
        if (bnd[1] - bnd[0] > 2 * M_PI) bnd[1] = bnd[0] + 2 * M_PI;
      }
      return sphere(s.ax, s.r, pb);
    default:
      if (dom) { bnd[2] = r.uniform(-1, 3); bnd[3] = bnd[2] + r.uniform(0.5, 2 * M_PI); }
      return torus(s.ax, s.r, s.r2, pb);
  }
}

inline double pick(Rng &r, std::initializer_list<double> v) { return *(v.begin() + r.next() % v.size()); }
inline double eps(Rng &r) {
  double e = pick(r, {0.0, 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5});
  return r.next() % 2 ? e : -e;
}
// `degen`: one cone in three has a semi-angle below 0.02 or above 1.55 (TreatAsBiParametric), and one torus in
// four has R <= r (no bToCheck).
inline Spec rnd(Rng &r, int kind, bool degen = false) {
  Spec s;
  s.kind = kind;
  s.ax = randomAx(r);
  switch (kind) {
    case CYL: s.r = r.uniform(0.5, 6); break;
    case CON:
      s.ang = r.next() % 4 == 0 ? M_PI / 4 : r.uniform(0.1, 1.3);
      if (degen && r.next() % 3 == 0) s.ang = r.next() % 2 ? r.uniform(0.004, 0.0199) : r.uniform(1.5501, 1.565);
      s.r = r.next() % 3 == 0 ? 0.0 : r.uniform(0.5, 6);
      break;
    case SPH: s.r = r.uniform(0.5, 8); break;
    case TOR:
      s.r = r.uniform(2, 8); s.r2 = s.r * r.uniform(0.05, 0.9);
      if (degen && r.next() % 4 == 0) s.r2 = s.r * r.uniform(1.0, 1.3);
      break;
    default: break;
  }
  return s;
}

// The second surface in a "hard" relation to the first (mode 1..7); mode 0: independent. See intss_impimp.cpp.
inline Spec relate(Rng &r, const Spec &a, int kind, int mode, bool degen = false) {
  Spec b = rnd(r, kind, degen);
  if (mode == 0) return b;
  gp_XYZ Z(0, 0, 1), X(1, 0, 0), Y(0, 1, 0);
  bool flip = r.next() % 2;
  bool ind = r.next() % 4 == 0;
  double e = eps(r);
  auto radAt = [&](double h) {
    switch (a.kind) {
      case CYL: return a.r;
      case CON: return a.r + h * tan(a.ang);
      case SPH: return sqrt(std::max(0.0, a.r * a.r - h * h));
      case TOR: return a.r + a.r2;
      default: return 0.0;
    }
  };
  double h = r.uniform(-3, 3);
  switch (mode) {
    case 1: {
      double sh = r.next() % 3 == 0 ? 0.0 : r.uniform(-4, 4);
      b.ax = rel(a.ax, Z * sh, flip ? -Z : Z, r.next() % 2 ? X : Y, ind);
      break;
    }
    case 2:
    case 3: {
      double off = mode == 2 ? e : e * 1e3;
      if (a.kind == PLN) {
        double d = 0;
        gp_XYZ n = Z, x = X;
        switch (kind) {
          case PLN: d = 0; n = Z; break;
          case CYL: d = b.r; n = X; x = Y; break;
          case SPH: d = b.r; break;
          case CON: {
            double vap = -b.r / sin(b.ang);
            n = gp_XYZ(sin(b.ang), 0, cos(b.ang));
            x = gp_XYZ(cos(b.ang), 0, -sin(b.ang));
            gp_XYZ loc = gp_XYZ(0, 0, 0) - n * (vap * cos(b.ang));
            b.ax = rel(a.ax, loc + Z * off, n, x, ind);
            return b;
          }
          case TOR: d = r.next() % 2 ? b.r2 : b.r + b.r2; if (d > b.r2) { n = X; x = Y; } break;
        }
        b.ax = rel(a.ax, Z * ((flip ? -1 : 1) * (d + off)), n, x, ind);
        break;
      }
      double ra = radAt(h);
      switch (kind) {
        case PLN: {
          if (a.kind == SPH) { gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)); if (n.Modulus() < 0.1) n = Z; n.Normalize(); gp_XYZ x = n.Crossed(n.X() < 0.9 && n.X() > -0.9 ? X : Y); b.ax = rel(a.ax, n * (a.r + off), n, x, ind); }
          else if (a.kind == CON) {
            gp_XYZ n(cos(a.ang), 0, -sin(a.ang));
            gp_XYZ apex = Z * (-a.r / sin(a.ang) * cos(a.ang));
            b.ax = rel(a.ax, apex + n * off, n, Z, ind);
          } else if (a.kind == TOR) {
            if (r.next() % 2) b.ax = rel(a.ax, Z * (a.r2 + off), flip ? -Z : Z, X, ind);
            else b.ax = rel(a.ax, X * (a.r + a.r2 + off), X, Y, ind);
          } else b.ax = rel(a.ax, X * (ra + off), X, Z, ind);
          break;
        }
        case SPH: {
          bool inside = r.next() % 2 && b.r < ra;
          if (a.kind == SPH) {
            gp_XYZ dir(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
            if (dir.Modulus() < 0.1) dir = X;
            dir.Normalize();
            double d = inside ? fabs(a.r - b.r) : a.r + b.r;
            if (r.next() % 5 == 0) { b.r = a.r; d = 0; }
            b.ax = rel(a.ax, dir * (d + off), Z, X, ind);
          } else if (a.kind == CYL || a.kind == TOR) {
            if (r.next() % 3 == 0) { b.r = (a.kind == CYL ? a.r : a.r + a.r2) + off; b.ax = rel(a.ax, Z * h, Z, X, ind); }
            else { double d = (a.kind == CYL ? a.r : a.r + a.r2) + (inside ? -b.r : b.r) + off; b.ax = rel(a.ax, X * d + Z * h, Z, X, ind); }
          } else {
            double zapex = -a.r / sin(a.ang) * cos(a.ang);
            double zc = zapex + r.uniform(1, 6) * (flip ? -1 : 1);
            if (r.next() % 3 == 0) b.r = fabs(zc - zapex) + off;
            else b.r = fabs(zc - zapex) * sin(a.ang) + off;
            b.ax = rel(a.ax, Z * zc, Z, X, ind);
          }
          break;
        }
        case CYL: {
          if (a.kind == CYL) {
            int sub = (int)(r.next() % 4);
            if (sub == 0) { double d = a.r + b.r + off; b.ax = rel(a.ax, X * d, flip ? -Z : Z, X, ind); }
            else if (sub == 1) { if (b.r > a.r) b.r = a.r * 0.5; double d = a.r - b.r + off; b.ax = rel(a.ax, X * d, Z, Y, ind); }
            else if (sub == 2) { b.r = a.r + off; b.ax = rel(a.ax, Z * h, X, Y, ind); }
            else { double d = a.r + b.r + off; b.ax = rel(a.ax, X * d, Y, Z, ind); }
          } else if (a.kind == SPH) {
            if (r.next() % 2) { b.r = a.r + off; b.ax = rel(a.ax, Z * h, flip ? -Z : Z, X, ind); }
            else { double d = a.r + b.r + off; b.ax = rel(a.ax, X * d, Z, X, ind); }
          } else if (a.kind == TOR) {
            b.r = (r.next() % 2 ? a.r + a.r2 : a.r - a.r2) + off;
            b.ax = rel(a.ax, Z * h, Z, X, ind);
          } else {
            double vap = -a.r / sin(a.ang);
            if (r.next() % 2) b.ax = rel(a.ax, Z * h, Z, X, ind);
            else b.ax = rel(a.ax, Z * (vap * cos(a.ang)) + X * (b.r + off), r.next() % 2 ? Z : X, r.next() % 2 ? X : Y, ind);
          }
          break;
        }
        case CON: {
          if (a.kind == CON) {
            int sub = (int)(r.next() % 3);
            gp_XYZ apex = Z * (-a.r / sin(a.ang) * cos(a.ang));
            if (sub == 0) { b.ang = a.ang; b.r = 0; b.ax = rel(a.ax, apex + Z * off, flip ? -Z : Z, X, ind); }
            else if (sub == 1) { b.r = 0; b.ax = rel(a.ax, apex, gp_XYZ(sin(a.ang + b.ang), 0, cos(a.ang + b.ang)), gp_XYZ(cos(a.ang + b.ang), 0, -sin(a.ang + b.ang)), ind); }
            else { b.r = 0; b.ax = rel(a.ax, X * radAt(h) + Z * h, Z, X, ind); }
          } else {
            double rb = a.kind == TOR ? a.r + a.r2 : a.r;
            b.r = 0;
            if (a.kind == SPH) { double d = rb / sin(b.ang) + off; b.ax = rel(a.ax, -Z * d, Z, X, ind); }
            else if (r.next() % 2) b.ax = rel(a.ax, Z * h, flip ? -Z : Z, X, ind);
            else b.ax = rel(a.ax, X * (rb + off) + Z * h, Z, X, ind);
          }
          break;
        }
        case TOR: {
          if (a.kind == TOR) {
            int sub = (int)(r.next() % 3);
            if (sub == 0) { b.r = a.r; b.r2 = a.r2 + off; b.ax = rel(a.ax, Z * (r.next() % 2 ? 0.0 : 2 * a.r2), flip ? -Z : Z, X, ind); }
            else if (sub == 1) b.ax = rel(a.ax, Z * h, Z, X, ind);
            else { b.r = a.r; b.r2 = a.r2; b.ax = rel(a.ax, X * (2 * a.r + off), Z, X, ind); }
          } else {
            double rr = a.kind == CON ? radAt(h) : a.r;
            if (a.kind == SPH) { b.r2 = std::min(b.r2, b.r * 0.9); b.r = a.r + b.r2 + off; b.ax = rel(a.ax, gp_XYZ(0, 0, 0), flip ? -Z : Z, X, ind); }
            else { if (b.r2 >= b.r) b.r2 = b.r * 0.5; b.r = rr + b.r2 + off; b.ax = rel(a.ax, Z * h, Z, X, ind); }
          }
          break;
        }
      }
      break;
    }
    case 4: {
      b = a;
      if (r.next() % 2) b.ax = rel(a.ax, gp_XYZ(0, 0, 0), flip ? -Z : Z, r.next() % 2 ? X : Y, ind);
      if (kind != a.kind) b = relate(r, a, kind, 1, degen);
      break;
    }
    case 5: {
      gp_XYZ p(0, 0, 0);
      if (a.kind == CON) p = Z * (-a.r / sin(a.ang) * cos(a.ang));
      else if (a.kind == SPH) p = Z * (flip ? a.r : -a.r);
      else if (a.kind == TOR) p = X * (a.r - a.r2);
      gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      if (n.Modulus() < 0.1) n = Z;
      n.Normalize();
      gp_XYZ x = n.Crossed(fabs(n.X()) < 0.9 ? X : Y);
      if (kind == PLN || kind == CON) {
        if (kind == CON) b.r = 0;
        b.ax = rel(a.ax, p, n, x, ind);
      } else if (kind == CYL) b.ax = rel(a.ax, p + x.Normalized() * b.r, n, x, ind);
      else if (kind == SPH) b.ax = rel(a.ax, p + n * b.r, Z, X, ind);
      else b.ax = rel(a.ax, p + x.Normalized() * (b.r + b.r2), n, x, ind);
      break;
    }
    case 6: b.ax = rel(a.ax, Z * h + X * (r.next() % 2 ? 0.0 : r.uniform(-2, 2)), X, Y, ind); break;
    default: {
      gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      if (n.Modulus() < 0.1) n = Y;
      gp_XYZ x = n.Crossed(fabs(n.X() / n.Modulus()) < 0.9 ? X : Y);
      b.ax = rel(a.ax, gp_XYZ(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)), n, x, ind);
      break;
    }
  }
  return b;
}

// ------------------------------------------------------------------------------------------------------------
// Curves and the parametric kinds
// ------------------------------------------------------------------------------------------------------------

struct Crv {
  occ::handle<Geom_Curve> geom;
  std::string json;
};
inline std::string xyz(const gp_XYZ &p) { return oracle::arr({p.X(), p.Y(), p.Z()}); }
inline gp_XYZ rvec(Rng &r) {
  for (;;) {
    gp_XYZ v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
    if (v.Modulus() > 0.2) return v;
  }
}
// A frame P, N, Vx (Vx not parallel to N), printed raw.
inline std::string frame(const gp_XYZ &p, const gp_XYZ &n, const gp_XYZ &x) {
  return oracle::arr({p.X(), p.Y(), p.Z(), n.X(), n.Y(), n.Z(), x.X(), x.Y(), x.Z()});
}

// A planar-ish profile curve in the local plane (x, y) of frame (o, X, Y): kinds 0 line, 1 circle, 2 ellipse,
// 3 B-spline (maybe periodic, maybe rational), 4 Bezier; trimmed when `trim` (conics and lines always bounded by
// the adaptor in V/U anyway).
inline Crv profile(Rng &r, int kind, const gp_XYZ &o, const gp_XYZ &X, const gp_XYZ &Y, bool trim, double size = 4) {
  Crv c;
  gp_XYZ N = X.Crossed(Y);
  switch (kind) {
    case 0: {
      gp_XYZ d = X * r.uniform(-1, 1) + Y * r.uniform(0.3, 1);
      gp_Lin l{gp_Pnt(o), gp_Dir(d)};
      c.geom = new Geom_Line(l);
      c.json = "{\"k\":\"lin\",\"p\":" + xyz(o) + ",\"d\":" + xyz(d) + "}";
      break;
    }
    case 1:
    case 2: {
      double R = r.uniform(1, size), R2 = R * r.uniform(0.3, 0.95);
      gp_XYZ x = X * cos(0.3) + Y * sin(0.3);
      gp_Ax2 a{gp_Pnt(o), gp_Dir(N), gp_Dir(x)};
      if (kind == 1) { c.geom = new Geom_Circle(a, R); c.json = "{\"k\":\"cir\",\"ax\":" + frame(o, N, x) + ",\"r\":" + num(R) + "}"; }
      else { c.geom = new Geom_Ellipse(a, R, R2); c.json = "{\"k\":\"eli\",\"ax\":" + frame(o, N, x) + ",\"r\":" + num(R) + ",\"r2\":" + num(R2) + "}"; }
      break;
    }
    case 3: {
      int deg = 1 + (int)(r.next() % 3);
      bool per = r.next() % 4 == 0;
      int np = deg + 1 + (int)(r.next() % 4);
      if (per) np = std::max(np, deg + 2);
      int nk = per ? np + 1 : np - deg + 1;
      NCollection_Array1<gp_Pnt> p(1, np);
      NCollection_Array1<double> w(1, np), kn(1, nk);
      NCollection_Array1<int> m(1, nk);
      bool rat = r.next() % 3 == 0;
      std::vector<double> pv, wv, kv;
      std::vector<int> mv;
      for (int k = 1; k <= np; ++k) {
        gp_XYZ q;
        if (per) { double an = 2 * M_PI * (k - 1) / np, rr = size * r.uniform(0.6, 1.0); q = o + X * (rr * cos(an)) + Y * (rr * sin(an)); }
        else q = o + X * (size * (k - 1) / (np - 1) - size / 2) + Y * r.uniform(-size / 2, size / 2);
        p(k) = gp_Pnt(q); w(k) = rat ? r.uniform(0.5, 2) : 1.0;
        put(pv, q); wv.push_back(w(k));
      }
      double t = 0;
      for (int k = 1; k <= nk; ++k) { kn(k) = t; m(k) = 1; t += r.next() % 3 == 0 ? r.uniform(0.3, 2) : 1.0; kv.push_back(kn(k)); }
      if (!per) { m(1) = m(nk) = deg + 1; }
      for (int k = 1; k <= nk; ++k) mv.push_back(m(k));
      if (rat) c.geom = new Geom_BSplineCurve(p, w, kn, m, deg, per);
      else c.geom = new Geom_BSplineCurve(p, kn, m, deg, per);
      c.json = "{\"k\":\"bsc\",\"p\":" + nums(pv) + (rat ? ",\"w\":" + nums(wv) : std::string()) + ",\"kn\":" + nums(kv) +
               ",\"m\":" + ints(mv) + ",\"deg\":" + i(deg) + ",\"per\":" + b(per) + "}";
      break;
    }
    default: {
      int np = 2 + (int)(r.next() % 4);
      NCollection_Array1<gp_Pnt> p(1, np);
      NCollection_Array1<double> w(1, np);
      bool rat = r.next() % 3 == 0;
      std::vector<double> pv, wv;
      for (int k = 1; k <= np; ++k) {
        gp_XYZ q = o + X * (size * (k - 1) / (np - 1) - size / 2) + Y * r.uniform(-size / 2, size / 2);
        p(k) = gp_Pnt(q); w(k) = rat ? r.uniform(0.5, 2) : 1.0;
        put(pv, q); wv.push_back(w(k));
      }
      if (rat) c.geom = new Geom_BezierCurve(p, w);
      else c.geom = new Geom_BezierCurve(p);
      c.json = "{\"k\":\"bzc\",\"p\":" + nums(pv) + (rat ? ",\"w\":" + nums(wv) : std::string()) + "}";
      break;
    }
  }
  if (trim && kind <= 2) {
    double u1 = kind == 0 ? r.uniform(-size, 0) : r.uniform(0, 3), u2 = kind == 0 ? r.uniform(1, size) : u1 + r.uniform(1, 3);
    c.geom = new Geom_TrimmedCurve(c.geom, u1, u2);
    c.json = "{\"k\":\"trm\",\"c\":" + c.json + ",\"u\":" + oracle::arr({u1, u2}) + "}";
  }
  return c;
}

inline void finishBox(Surf &s, const std::string &body, const double *bnd) { finish(s, body, bnd); }

// Extrusion of a profile in the plane normal-ish to `d`; bounded in V to [v0, v1] unless `inf`.
inline Surf extrusion(Rng &r, const gp_XYZ &o, bool inf, const gp_XYZ *dir = nullptr) {
  gp_XYZ d = rvec(r), X = rvec(r);
  if (r.next() % 3 == 0) d = gp_XYZ(0, 0, 1);
  if (dir) d = *dir;
  gp_XYZ Xp = (X - d * (X.Dot(d) / d.SquareModulus()));
  if (Xp.Modulus() < 0.1) Xp = d.Crossed(gp_XYZ(1, 0, 0)).Modulus() > 0.1 ? d.Crossed(gp_XYZ(1, 0, 0)) : d.Crossed(gp_XYZ(0, 1, 0));
  Xp.Normalize();
  gp_XYZ Yp = d.Normalized().Crossed(Xp);
  if (r.next() % 3 == 0) Yp = (Yp + d.Normalized() * 0.3).Normalized();  // profile not normal to d
  int ck = (int)(r.next() % 5);
  Crv c = profile(r, ck, o, Xp, Yp, ck <= 2 && !inf ? true : r.next() % 2 == 0);
  Surf s; s.kind = EXT;
  s.geom = new Geom_SurfaceOfLinearExtrusion(c.geom, gp_Dir(d));
  std::string body = "\"k\":\"ext\",\"c\":" + c.json + ",\"d\":" + xyz(d);
  if (inf) { finish(s, body, nullptr); return s; }
  double u0, u1, v0, v1; s.geom->Bounds(u0, u1, v0, v1);
  double bnd[4] = {u0, u1, r.uniform(-8, -1), r.uniform(1, 8)};
  if (Precision::IsInfinite(u0) || Precision::IsInfinite(u1)) { bnd[0] = r.uniform(-6, -1); bnd[1] = r.uniform(1, 6); }
  finish(s, body, bnd);
  return s;
}

// Revolution of a profile around the axis (o, a): the profile lies in a half plane through the axis.
inline Surf revolution(Rng &r, const gp_XYZ &o, const gp_XYZ &a) {
  gp_XYZ A = a.Normalized(), X = rvec(r);
  gp_XYZ Xp = X - A * X.Dot(A);
  if (Xp.Modulus() < 0.1) Xp = A.Crossed(gp_XYZ(1, 0, 0)).Modulus() > 0.1 ? A.Crossed(gp_XYZ(1, 0, 0)) : A.Crossed(gp_XYZ(0, 1, 0));
  Xp.Normalize();
  int ck = (int)(r.next() % 4);  // line, circle (torus-like), ellipse, B-spline
  double off = r.uniform(1.5, 5);
  Crv c;
  if (ck == 0) {  // a segment not parallel to the axis
    gp_XYZ p0 = o + Xp * off, d = Xp * r.uniform(-0.5, 0.5) + A * r.uniform(0.5, 1);
    c.geom = new Geom_Line(gp_Pnt(p0), gp_Dir(d));
    c.json = "{\"k\":\"lin\",\"p\":" + xyz(p0) + ",\"d\":" + xyz(d) + "}";
    double u1 = r.uniform(-5, -1), u2 = r.uniform(1, 5);
    c.geom = new Geom_TrimmedCurve(c.geom, u1, u2);
    c.json = "{\"k\":\"trm\",\"c\":" + c.json + ",\"u\":" + oracle::arr({u1, u2}) + "}";
  } else if (ck == 3) c = profile(r, 3, o + Xp * (off + 2.5), A, Xp, false, 2.0);
  else c = profile(r, ck, o + Xp * off, Xp, A, true, std::min(1.4, off * 0.8));
  Surf s; s.kind = REV;
  s.geom = new Geom_SurfaceOfRevolution(c.geom, gp_Ax1(gp_Pnt(o), gp_Dir(A)));
  std::string body = "\"k\":\"rev\",\"c\":" + c.json + ",\"ax\":" + oracle::arr({o.X(), o.Y(), o.Z(), A.X(), A.Y(), A.Z()});
  double u0, u1, v0, v1; s.geom->Bounds(u0, u1, v0, v1);
  double bnd[4] = {u0, u1, v0, v1};
  if (r.next() % 2) { bnd[0] = r.uniform(0, 2); bnd[1] = bnd[0] + r.uniform(1, 4); }
  finish(s, body, bnd);
  return s;
}

// Offset of a B-spline patch, a cylinder or a sphere (bounded).
inline Surf offsetSurf(Rng &r) {
  int bk = (int)(r.next() % 3);
  Surf base = bk == 0 ? randomSurf(r, 5, false) : randomSurf(r, bk == 1 ? 1 : 3, false);
  double d = r.next() % 2 ? r.uniform(0.2, 1.5) : -r.uniform(0.1, 0.4);
  Surf s; s.kind = OFF;
  s.geom = new Geom_OffsetSurface(base.geom, d);
  // the base JSON without its own bounds
  std::string bj = base.json;
  size_t pb = bj.find(",\"b\":");
  if (pb != std::string::npos) bj = bj.substr(0, pb) + "}";
  double u0, u1, v0, v1; base.geom->Bounds(u0, u1, v0, v1);
  if (bk == 1) { v0 = r.uniform(-8, -1); v1 = r.uniform(1, 8); }
  double bnd[4] = {u0, u1, v0, v1};
  finish(s, "\"k\":\"off\",\"s\":" + bj + ",\"o\":" + num(d), bnd);
  return s;
}

// A random parametric surface of kind BSP..OFF near the point `o`.
inline Surf paramSurf(Rng &r, int kind, const gp_XYZ &o) {
  switch (kind) {
    case BSP: return randomSurf(r, 5, r.next() % 2);
    case BEZ: return randomSurf(r, 6, r.next() % 2);
    case EXT: return extrusion(r, o, false);
    case REV: return revolution(r, o, rvec(r));
    default: return offsetSurf(r);
  }
}
}  // namespace iss
