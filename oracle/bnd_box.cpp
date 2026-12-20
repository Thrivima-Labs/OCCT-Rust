// Bnd_Box and Bnd_Box2d: construction calls (recipes), raw stored state, getters, openness, gaps, Transformed, Add,
// every IsOut overload and Distance.
#include "bnd_common.hxx"

using namespace bndo;

static double b(bool x) { return x ? 1.0 : 0.0; }

static V state3(const Bnd_Box &bx, double t) {
  V v;
  raw(v, bx);
  for (double x : {bx.GetXMin(), bx.GetXMax(), bx.GetYMin(), bx.GetYMax(), bx.GetZMin(), bx.GetZMax()}) v.push_back(x);
  for (bool x : {bx.IsVoid(), bx.IsWhole(), bx.IsOpen(), bx.IsXThin(t), bx.IsYThin(t), bx.IsZThin(t), bx.IsThin(t), bx.HasFinitePart()}) v.push_back(b(x));
  v.push_back(bx.SquareExtent());
  auto c = bx.Center();
  if (c) put(v, *c); else { v.push_back(NAN); v.push_back(NAN); v.push_back(NAN); }
  raw(v, bx.FinitePart());
  return v;
}

static V state2(const Bnd_Box2d &bx) {
  V v;
  raw(v, bx);
  for (double x : {bx.GetXMin(), bx.GetXMax(), bx.GetYMin(), bx.GetYMax()}) v.push_back(x);
  for (bool x : {bx.IsVoid(), bx.IsWhole()}) v.push_back(b(x));
  v.push_back(bx.SquareExtent());
  auto c = bx.Center();
  if (c) { v.push_back(c->X()); v.push_back(c->Y()); } else { v.push_back(NAN); v.push_back(NAN); }
  return v;
}

// A point near the box (corners +- a little, inside, far), for IsOut tests.
static gp_Pnt near3(Rng &r, const Bnd_Box &bx) {
  if (bx.IsVoid() || r.next() % 6 == 0) return gpo::pnt(r);
  auto L = bx.Get();
  auto pick = [&](double lo, double hi) {
    lo = std::max(lo, -1e6); hi = std::min(hi, 1e6);
    switch (r.next() % 5) {
      case 0: return lo;
      case 1: return hi;
      case 2: return lo - r.uniform(0, 1e-3);
      case 3: return hi + r.uniform(0, 1e-3);
      default: return r.uniform(lo, hi);
    }
  };
  return gp_Pnt(pick(L.Xmin, L.Xmax), pick(L.Ymin, L.Ymax), pick(L.Zmin, L.Zmax));
}
static gp_Pnt2d near2(Rng &r, const Bnd_Box2d &bx) {
  if (bx.IsVoid() || r.next() % 6 == 0) return gp_Pnt2d(gpo::coord(r), gpo::coord(r));
  auto L = bx.Get();
  auto pick = [&](double lo, double hi) {
    lo = std::max(lo, -1e6); hi = std::min(hi, 1e6);
    switch (r.next() % 5) {
      case 0: return lo;
      case 1: return hi;
      case 2: return lo - r.uniform(0, 1e-3);
      case 3: return hi + r.uniform(0, 1e-3);
      default: return r.uniform(lo, hi);
    }
  };
  return gp_Pnt2d(pick(L.Xmin, L.Xmax), pick(L.Ymin, L.Ymax));
}

// A second box near the first: shifted copies (touching within the gap) or random.
static Box3 other3(Rng &r, const Box3 &A) {
  if (r.next() % 3 || A.b.IsVoid() || A.b.IsWhole()) return box3(r);
  Box3 B;
  auto L = A.b.Get();
  double dx = (r.next() % 2 ? 1 : -1) * (L.Xmax - L.Xmin + r.uniform(-1e-3, 1e-3));
  if (!std::isfinite(dx) || std::abs(dx) > 1e7) dx = r.uniform(-1, 1);
  double a[6] = {A.b.Xmin + dx, A.b.Ymin, A.b.Zmin, A.b.Xmax + dx, A.b.Ymax, A.b.Zmax};
  B.b.Update(a[0], a[1], a[2], a[3], a[4], a[5]);
  B.op(2, {a[0], a[1], a[2], a[3], a[4], a[5]});
  double t = tol(r); B.b.SetGap(t); B.op(4, {t});
  return B;
}

int main() {
  gpo::Writer w("bnd_box");
  Rng r(0xb0b0);
  for (int i = 0; i < 1100; ++i) {
    Box3 A = box3(r);
    double t = r.next() % 2 ? 1e-7 : r.uniform(0, 10);
    V a = A.recipe();
    a.push_back(t);
    w("state", a, [&] { return state3(A.b, t); });
    w("get", A.recipe(), [&] { double x0, y0, z0, x1, y1, z1; A.b.Get(x0, y0, z0, x1, y1, z1); gp_Pnt c0 = A.b.CornerMin(), c1 = A.b.CornerMax(); return V{x0, y0, z0, x1, y1, z1, c0.X(), c0.Y(), c0.Z(), c1.X(), c1.Y(), c1.Z()}; });
    gp_Trsf T = gpo::trsf(r);
    {
      V a2 = A.recipe(); put(a2, T);
      w("transformed", a2, [&] { V v; raw(v, A.b.Transformed(T)); return v; });
    }
    Box3 B = other3(r, A);
    {
      V a2 = A.recipe(); V rb = B.recipe(); a2.insert(a2.end(), rb.begin(), rb.end());
      w("add_box", a2, [&] { Bnd_Box c = A.b; c.Add(B.b); V v; raw(v, c); return v; });
      w("is_out_box", a2, [&] { return V{b(A.b.IsOut(B.b)), b(B.b.IsOut(A.b)), A.b.Distance(B.b)}; });
      gp_Trsf T2 = gpo::trsf(r);
      V a3 = a2; put(a3, T); put(a3, T2);
      w("is_out_box_trsf", a3, [&] { return V{b(A.b.IsOut(B.b, T)), b(A.b.IsOut(T, B.b, T2))}; });
    }
    for (int k = 0; k < 3; ++k) {
      gp_Pnt p = near3(r, A.b);
      V a2 = A.recipe(); put(a2, p);
      w("is_out_pnt", a2, [&] { return V{b(A.b.IsOut(p))}; });
    }
    {
      gp_Pnt p = near3(r, A.b);
      gp_Dir d = bdir(r);
      V a2 = A.recipe(); put(a2, p, d);
      w("is_out_lin", a2, [&] { return V{b(A.b.IsOut(gp_Lin(p, d)))}; });
      w("is_out_pln", a2, [&] { return V{b(A.b.IsOut(gp_Pln(p, d)))}; });
      gp_Pnt p2 = near3(r, A.b);
      V a3 = A.recipe(); put(a3, p, p2, d);
      w("is_out_seg_dir", a3, [&] { return V{b(A.b.IsOut(p, p2, d))}; });
    }
  }
  Rng r2(0xb0b2);
  for (int i = 0; i < 1100; ++i) {
    Box2 A = box2(r2);
    w("state2", A.recipe(), [&] { return state2(A.b); });
    w("get2", A.recipe(), [&] { double x0, y0, x1, y1; A.b.Get(x0, y0, x1, y1); return V{x0, y0, x1, y1}; });
    gp_Trsf2d T = trsf2(r2);
    V at = A.recipe(); put2(at, T);
    w("transformed2", at, [&] { V v; raw(v, A.b.Transformed(T)); return v; });
    Box2 B = box2(r2);
    if (r2.next() % 3 == 0 && !A.b.IsVoid() && !A.b.IsWhole()) {
      B = Box2();
      double dx = A.b.Xmax - A.b.Xmin + r2.uniform(-1e-3, 1e-3);
      if (!std::isfinite(dx) || std::abs(dx) > 1e7) dx = r2.uniform(-1, 1);
      double a4[4] = {A.b.Xmin + dx, A.b.Ymin, A.b.Xmax + dx, A.b.Ymax};
      B.b.Update(a4[0], a4[1], a4[2], a4[3]); B.op(2, {a4[0], a4[1], a4[2], a4[3]});
      double t = tol(r2); B.b.SetGap(t); B.op(4, {t});
    }
    V a2 = A.recipe(); V rb = B.recipe(); a2.insert(a2.end(), rb.begin(), rb.end());
    w("add_box2", a2, [&] { Bnd_Box2d c = A.b; c.Add(B.b); V v; raw(v, c); return v; });
    w("is_out_box2", a2, [&] { return V{b(A.b.IsOut(B.b)), b(B.b.IsOut(A.b)), A.b.Distance(B.b)}; });
    gp_Trsf2d T2 = trsf2(r2);
    V a3 = a2; put2(a3, T); put2(a3, T2);
    w("is_out_box2_trsf", a3, [&] { return V{b(A.b.IsOut(B.b, T)), b(A.b.IsOut(T, B.b, T2))}; });
    for (int k = 0; k < 3; ++k) {
      gp_Pnt2d p = near2(r2, A.b), p2 = near2(r2, A.b);
      gp_Dir2d d = bdir2(r2);
      V ap = A.recipe(); put2(ap, p.XY()); put2(ap, p2.XY()); put2(ap, d.XY());
      w("is_out2", ap, [&] { return V{b(A.b.IsOut(p)), b(A.b.IsOut(gp_Lin2d(p, d))), b(A.b.IsOut(p, p2))}; });
    }
  }
}
