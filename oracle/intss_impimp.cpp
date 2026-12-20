// IntPatch_ImpImpIntersection on pairs of quadrics / tori (GeomAdaptor_Surface + Adaptor3d_TopolTool), the golden
// of crates/occt-intss/tests/intss_impimp.rs. Usage: intss_impimp <part> (0: plane/cylinder/sphere pairs, 1: pairs
// with a cone or a torus, 2: cylinder/cylinder). Every ordered pair of types, weighted to the hard cases: coaxial,
// tangent inside and outside, nearly tangent (offsets 1e-12 .. 1e-5), coincident (same and opposite normals),
// through an apex or a pole, perpendicular and skew axes, seams crossed; unbounded, natural and trimmed domains;
// theIsReqToKeepRLine both ways.
//
// A case: {"s1","s2" (intss_common.hxx surfaces),"ta","tt","kr","mode", then "e":1 when Perform threw, else
// "st" (GetStatus), "dn" (IsDone), "em","tg","op" (-1 when the accessor throws), "pts":[point], "lines":[line]}.
#include "intss_common.hxx"
#include <IntPatch_ImpImpIntersection.hxx>
#include <gp.hxx>
#include <gp_Ax3.hxx>
#include <chrono>
#include <cstdlib>

using namespace iss;

namespace {
inline gp_XYZ operator-(const gp_XYZ &v) { return v.Reversed(); }
enum K { PLN = 0, CYL = 1, CON = 2, SPH = 3, TOR = 4 };

// Local frame -> world: o, n, x given in the coordinates of `a` (n, x need not be unit).
AxIn rel(const AxIn &a, const gp_XYZ &o, const gp_XYZ &n, const gp_XYZ &x, bool ind) {
  gp_Ax3 f = a.ax3();
  gp_XYZ X = f.XDirection().XYZ(), Y = f.YDirection().XYZ(), Z = f.Direction().XYZ(), P = f.Location().XYZ();
  auto w = [&](const gp_XYZ &v) { return X * v.X() + Y * v.Y() + Z * v.Z(); };
  gp_XYZ wo = P + w(o), wn = w(n), wx = w(x);
  AxIn r;
  for (int k = 0; k < 3; ++k) { r.p[k] = wo.Coord(k + 1); r.n[k] = wn.Coord(k + 1); r.x[k] = wx.Coord(k + 1); }
  r.ind = ind;
  return r;
}

// The gp_Ax3(P, N, Vx) checks (gp_Dir of a null vector, N parallel to Vx), made explicitly: the oracle body is
// built without No_Exception, the ASan build with it, and both must skip the same cases.
bool valid(const AxIn &a) {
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

// The domain: 0 unbounded (the adaptor's natural bounds), 1 trimmed box, 2 trimmed box crossing the seam region.
Surf build(Rng &r, const Spec &s, int dom) {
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

double pick(Rng &r, std::initializer_list<double> v) {
  size_t k = r.next() % v.size();
  return *(v.begin() + k);
}
// A tiny offset, signed: 0 or 1e-12 .. 1e-5.
double eps(Rng &r) {
  double e = pick(r, {0.0, 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5});
  return r.next() % 2 ? e : -e;
}
Spec rnd(Rng &r, int kind) {
  Spec s;
  s.kind = kind;
  s.ax = randomAx(r);
  switch (kind) {
    case CYL: s.r = r.uniform(0.5, 6); break;
    case CON: s.ang = r.next() % 4 == 0 ? M_PI / 4 : r.uniform(0.1, 1.3); s.r = r.next() % 3 == 0 ? 0.0 : r.uniform(0.5, 6); break;
    case SPH: s.r = r.uniform(0.5, 8); break;
    case TOR: s.r = r.uniform(2, 8); s.r2 = s.r * r.uniform(0.05, 0.9); break;
    default: break;
  }
  return s;
}

// The second surface in a "hard" relation to the first (mode 1..7); mode 0: independent.
Spec relate(Rng &r, const Spec &a, int kind, int mode) {
  Spec b = rnd(r, kind);
  if (mode == 0) return b;
  gp_XYZ Z(0, 0, 1), X(1, 0, 0), Y(0, 1, 0);
  bool flip = r.next() % 2;
  bool ind = r.next() % 4 == 0;
  double e = eps(r);
  // The "radius" of the first surface seen from its axis at height h.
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
    case 1: {  // coaxial (or parallel / normal-aligned), shifted along the axis
      double sh = r.next() % 3 == 0 ? 0.0 : r.uniform(-4, 4);
      b.ax = rel(a.ax, Z * sh, flip ? -Z : Z, r.next() % 2 ? X : Y, ind);
      break;
    }
    case 2:    // tangent (outside, or inside), offset by e
    case 3: {  // tangent with a larger relative offset
      double off = mode == 2 ? e : e * 1e3;
      if (a.kind == PLN) {
        // plane z = 0: the other surface touches it from one side
        double d = 0;
        gp_XYZ n = Z, x = X;
        switch (kind) {
          case PLN: d = 0; n = Z; break;
          case CYL: d = b.r; n = X; x = Y; break;  // axis parallel to the plane
          case SPH: d = b.r; break;
          case CON: {  // the plane contains a generatrix: apex on the plane, axis tilted by the half-angle
            double vap = -b.r / sin(b.ang);  // apex at v = vap on the cone axis
            n = gp_XYZ(sin(b.ang), 0, cos(b.ang));
            x = gp_XYZ(cos(b.ang), 0, -sin(b.ang));
            gp_XYZ apex(0, 0, 0);
            gp_XYZ loc = apex - n * (vap * cos(b.ang));  // location = apex - V*axis with V = vap*cos(ang)
            b.ax = rel(a.ax, loc + Z * off, n, x, ind);
            return b;
          }
          case TOR: d = r.next() % 2 ? b.r2 : b.r + b.r2; if (d > b.r2) { n = X; x = Y; } break;
        }
        b.ax = rel(a.ax, Z * ((flip ? -1 : 1) * (d + off)), n, x, ind);
        break;
      }
      // a is a revolution surface around Z: put b outside or inside, touching at height h
      double ra = radAt(h);
      switch (kind) {
        case PLN: {  // plane tangent to a along a generatrix / at a point
          if (a.kind == SPH) { gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)); if (n.Modulus() < 0.1) n = Z; n.Normalize(); gp_XYZ x = n.Crossed(n.X() < 0.9 && n.X() > -0.9 ? X : Y); b.ax = rel(a.ax, n * (a.r + off), n, x, ind); }
          else if (a.kind == CON) {
            gp_XYZ n(cos(a.ang), 0, -sin(a.ang));
            double vap = -a.r / sin(a.ang);
            gp_XYZ apex = Z * (vap * cos(a.ang));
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
          } else {  // cone: sphere centred on the axis, tangent along a circle, or through the apex
            double vap = -a.r / sin(a.ang);
            double zapex = vap * cos(a.ang);
            double zc = zapex + r.uniform(1, 6) * (flip ? -1 : 1);
            if (r.next() % 3 == 0) { b.r = fabs(zc - zapex) + off; }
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
            else if (sub == 2) { b.r = a.r + off; b.ax = rel(a.ax, Z * h, X, Y, ind); }  // perpendicular, equal radii
            else { double d = a.r + b.r + off; b.ax = rel(a.ax, X * d, Y, Z, ind); }    // perpendicular, touching
          } else if (a.kind == SPH) {
            if (r.next() % 2) { b.r = a.r + off; b.ax = rel(a.ax, Z * h, flip ? -Z : Z, X, ind); }
            else { double d = a.r + b.r + off; b.ax = rel(a.ax, X * d, Z, X, ind); }
          } else if (a.kind == TOR) {
            b.r = (r.next() % 2 ? a.r + a.r2 : a.r - a.r2) + off;
            b.ax = rel(a.ax, Z * h, Z, X, ind);
          } else {  // cone: coaxial cylinder, or cylinder through the apex
            double vap = -a.r / sin(a.ang);
            if (r.next() % 2) b.ax = rel(a.ax, Z * h, Z, X, ind);
            else { b.ax = rel(a.ax, Z * (vap * cos(a.ang)) + X * (b.r + off), r.next() % 2 ? Z : X, r.next() % 2 ? X : Y, ind); }
          }
          break;
        }
        case CON: {
          if (a.kind == CON) {
            int sub = (int)(r.next() % 3);
            double vap = -a.r / sin(a.ang);
            gp_XYZ apex = Z * (vap * cos(a.ang));
            if (sub == 0) { b.ang = a.ang; b.r = 0; b.ax = rel(a.ax, apex + Z * off, flip ? -Z : Z, X, ind); }  // same apex
            else if (sub == 1) { b.r = 0; b.ax = rel(a.ax, apex, gp_XYZ(sin(a.ang + b.ang), 0, cos(a.ang + b.ang)), gp_XYZ(cos(a.ang + b.ang), 0, -sin(a.ang + b.ang)), ind); }  // tangent along a generatrix
            else { b.r = 0; b.ax = rel(a.ax, X * radAt(h) + Z * h, Z, X, ind); }  // apex on a
          } else {
            // the cone's apex on the axis of a, coaxial, or tangent to a sphere/cylinder/torus along a circle
            double rb = a.kind == TOR ? a.r + a.r2 : (a.kind == SPH ? a.r : a.r);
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
            double rr = a.kind == CON ? radAt(h) : (a.kind == SPH ? a.r : a.r);
            if (a.kind == SPH) { b.r2 = std::min(b.r2, b.r * 0.9); b.r = a.r + b.r2 + off; b.ax = rel(a.ax, gp_XYZ(0, 0, 0), flip ? -Z : Z, X, ind); }
            else { if (b.r2 >= b.r) b.r2 = b.r * 0.5; b.r = rr + b.r2 + off; b.ax = rel(a.ax, Z * h, Z, X, ind); }
          }
          break;
        }
      }
      break;
    }
    case 4: {  // the same surface, maybe with the opposite normal or another X direction
      b = a;
      if (r.next() % 2) b.ax = rel(a.ax, gp_XYZ(0, 0, 0), flip ? -Z : Z, r.next() % 2 ? X : Y, ind);
      if (kind != a.kind) b = relate(r, a, kind, 1);
      break;
    }
    case 5: {  // through the apex / a pole / the centre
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
    case 6: {  // perpendicular axes crossing a's axis
      b.ax = rel(a.ax, Z * h + X * (r.next() % 2 ? 0.0 : r.uniform(-2, 2)), X, Y, ind);
      break;
    }
    default: {  // skew axes near a
      gp_XYZ n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
      if (n.Modulus() < 0.1) n = Y;
      gp_XYZ x = n.Crossed(fabs(n.X() / n.Modulus()) < 0.9 ? X : Y);
      b.ax = rel(a.ax, gp_XYZ(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)), n, x, ind);
      break;
    }
  }
  return b;
}

std::string acc(const IntPatch_ImpImpIntersection &I, int which) {
  try {
    switch (which) {
      case 0: return I.IsEmpty() ? "1" : "0";
      case 1: return I.TangentFaces() ? "1" : "0";
      default: return I.OppositeFaces() ? "1" : "0";
    }
  } catch (Standard_Failure &) { return "-1"; }
}
}  // namespace

int main(int argc, char **argv) {
  int part = argc > 1 ? atoi(argv[1]) : 0;
  int ncase = argc > 2 ? atoi(argv[2]) : 0;
  oracle::Out out;
  std::string name = "intss_impimp" + std::string(part == 0 ? "" : part == 1 ? "_ct" : part == 2 ? "_cycy" : "_cycy2");
  out.begin(name.c_str());
  Rng r(0x1A9ABBull + (uint64_t)part * 7919);
  std::vector<std::pair<int, int>> pairs;
  for (int a = 0; a < 5; ++a)
    for (int b = 0; b < 5; ++b) {
      bool cycy = a == CYL && b == CYL;
      bool ct = a == CON || a == TOR || b == CON || b == TOR;
      int p = cycy ? 2 : ct ? 1 : 0;
      if (p == (part == 3 ? 2 : part)) pairs.push_back({a, b});
    }
  int per = ncase ? ncase : (part == 3 ? 100 : part == 2 ? 130 : part == 1 ? 140 : 180);
  for (auto [ka, kb] : pairs) {
    for (int c = 0; c < per; ++c) {
      Spec sa, sb;
      Surf s1, s2;
      int mode = 0;
      try {
      mode = (int)(r.next() % 8);
      sa = rnd(r, ka);
      // the relation is built from either side so both orders occur with each construction
      bool swap = r.next() % 2;
      if (swap) { sb = rnd(r, kb); sa = relate(r, sb, ka, mode); }
      else sb = relate(r, sa, kb, mode);
      int dom1 = (int)(r.next() % 3), dom2 = (int)(r.next() % 3);
      s1 = build(r, sa, dom1);
      if (!valid(sa.ax)) continue;
      s2 = build(r, sb, dom2);
      if (!valid(sb.ax)) continue;
      } catch (Standard_Failure &) { continue; }  // a degenerate construction (zero axis): no case
      double ta = pick(r, {1e-7, 1e-6, 1e-4}), tt = pick(r, {1e-7, 1e-8, 1e-6});
      bool kr = r.next() % 2;
      std::string j = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"ta\":" + num(ta) + ",\"tt\":" + num(tt) +
                      ",\"kr\":" + b(kr) + ",\"mode\":" + i(mode);
      if (getenv("IMPIMP_TRACE")) { fprintf(stderr, "%d %d %d %s\n", ka, kb, c, j.c_str()); fflush(stderr); }
      auto t0 = std::chrono::steady_clock::now();
      // Kept out: OCCT takes 20 s (part 3, cyl/cyl #4) and 119 s (part 1, cone/cone #32) in
      // IntPatch_TheSOnBounds on unbounded arcs; see docs/intss/impimp.md.
      if ((part == 3 && ka == CYL && kb == CYL && c == 4) || (part == 1 && ka == CON && kb == CON && c == 32)) continue;
      IntPatch_ImpImpIntersection I;
      try {
        I.Perform(s1.adaptor, s1.tool, s2.adaptor, s2.tool, ta, tt, kr);
      } catch (Standard_Failure &) {
        out.case_(j + ",\"e\":1}");
        continue;
      }
      j += ",\"st\":" + i((int)I.GetStatus()) + ",\"dn\":" + b(I.IsDone());
      j += ",\"em\":" + acc(I, 0) + ",\"tg\":" + acc(I, 1) + ",\"op\":" + acc(I, 2);
      if (I.IsDone()) {
        j += ",\"pts\":[";
        for (int k = 1; k <= I.NbPnts(); ++k) { if (k > 1) j += ","; j += point(I.Point(k), s1.tool, s2.tool); }
        j += "],\"lines\":[";
        for (int k = 1; k <= I.NbLines(); ++k) { if (k > 1) j += ","; j += line(I.Line(k), s1.tool, s2.tool); }
        j += "]";
      }
      if (getenv("IMPIMP_TRACE")) {
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (dt > 0.2) fprintf(stderr, "SLOW %d %d %d %.2f s\n", ka, kb, c, dt);
      }
      out.case_(j + "}");
    }
  }
  out.end();
}
