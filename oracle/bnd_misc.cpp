// Bnd_B3d/B3f, Bnd_B2d/B2f, Bnd_Sphere, Bnd_Range.
#include "bnd_common.hxx"
#include <Bnd_Sphere.hxx>
#include <Bnd_Range.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax3.hxx>

using namespace bndo;
static double b(bool x) { return x ? 1.0 : 0.0; }

// Recipe ops: 0 Add(xyz), 1 Enlarge(d), 2 SetCenter + SetHSize, 3 Clear.
template <class Box, int N> struct BR {
  Box bx;
  V rec;
  int n = 0;
  void op(int c, std::initializer_list<double> a) { rec.push_back(c); for (double x : a) rec.push_back(x); ++n; }
  V recipe() const { V v{(double)n}; v.insert(v.end(), rec.begin(), rec.end()); return v; }
};

template <class Box> BR<Box, 3> mk3(Rng &r) {
  BR<Box, 3> B;
  int kind = r.next() % 8;
  if (kind == 0) return B;
  if (kind == 1) { double c[3] = {bc(r), bc(r), bc(r)}, h[3] = {r.uniform(0, 30), r.uniform(0, 30), r.uniform(0, 30)}; B.bx.SetCenter(gp_XYZ(c[0], c[1], c[2])); B.bx.SetHSize(gp_XYZ(h[0], h[1], h[2])); B.op(2, {c[0], c[1], c[2], h[0], h[1], h[2]}); }
  double base[3] = {bc(r), bc(r), bc(r)}, sz = r.next() % 4 == 0 ? r.uniform(0, 1e-6) : r.uniform(0, 50);
  int np = (int)(r.next() % 5);
  for (int i = 0; i < np; ++i) { double p[3]; for (int k = 0; k < 3; ++k) p[k] = base[k] + r.uniform(-sz, sz); B.bx.Add(gp_XYZ(p[0], p[1], p[2])); B.op(0, {p[0], p[1], p[2]}); }
  if (r.next() % 3 == 0) { double d = tol(r); B.bx.Enlarge(d); B.op(1, {d}); }
  if (r.next() % 30 == 0) { B.bx.Clear(); B.op(3, {}); }
  return B;
}
template <class Box> BR<Box, 2> mk2(Rng &r) {
  BR<Box, 2> B;
  int kind = r.next() % 8;
  if (kind == 0) return B;
  if (kind == 1) { double c[2] = {bc(r), bc(r)}, h[2] = {r.uniform(0, 30), r.uniform(0, 30)}; B.bx.SetCenter(gp_XY(c[0], c[1])); B.bx.SetHSize(gp_XY(h[0], h[1])); B.op(2, {c[0], c[1], h[0], h[1]}); }
  double base[2] = {bc(r), bc(r)}, sz = r.next() % 4 == 0 ? r.uniform(0, 1e-6) : r.uniform(0, 50);
  int np = (int)(r.next() % 5);
  for (int i = 0; i < np; ++i) { double p[2]; for (int k = 0; k < 2; ++k) p[k] = base[k] + r.uniform(-sz, sz); B.bx.Add(gp_XY(p[0], p[1])); B.op(0, {p[0], p[1]}); }
  if (r.next() % 3 == 0) { double d = tol(r); B.bx.Enlarge(d); B.op(1, {d}); }
  if (r.next() % 30 == 0) { B.bx.Clear(); B.op(3, {}); }
  return B;
}
template <class Box> void raw3b(V &v, const Box &x) { for (int i = 0; i < 3; ++i) v.push_back((double)x.Center()[i]); for (int i = 0; i < 3; ++i) v.push_back((double)x.HSize()[i]); }
template <class Box> void raw2b(V &v, const Box &x) { for (int i = 0; i < 2; ++i) v.push_back((double)x.Center()[i]); for (int i = 0; i < 2; ++i) v.push_back((double)x.HSize()[i]); }

template <class Box> void run3(gpo::Writer &w, const char *tag, Rng &r, int count) {
  std::string t(tag);
  for (int i = 0; i < count; ++i) {
    auto A = mk3<Box>(r), B = mk3<Box>(r);
    if (r.next() % 3 == 0 && !A.bx.IsVoid()) {  // a near copy of A
      B = BR<Box, 3>();
      gp_XYZ c(A.bx.Center()[0], A.bx.Center()[1], A.bx.Center()[2]);
      double s = r.uniform(-1, 1) * (2 * (double)A.bx.HSize()[0] + 1e-3);
      gp_XYZ h(A.bx.HSize()[0], A.bx.HSize()[1], A.bx.HSize()[2]);
      c.SetX(c.X() + s);
      B.bx.SetCenter(c); B.bx.SetHSize(h); B.op(2, {c.X(), c.Y(), c.Z(), h.X(), h.Y(), h.Z()});
    }
    V ab = A.recipe(); V rb = B.recipe(); ab.insert(ab.end(), rb.begin(), rb.end());
    w(t + "state", A.recipe(), [&] { V v; raw3b(v, A.bx); v.push_back(b(A.bx.IsVoid())); put(v, A.bx.CornerMin(), A.bx.CornerMax()); v.push_back(A.bx.SquareExtent()); return v; });
    w(t + "add_limit", ab, [&] { V v; Box c = A.bx; c.Add(B.bx); raw3b(v, c); Box d = A.bx; v.push_back(b(d.Limit(B.bx))); raw3b(v, d); v.push_back(b(A.bx.IsOut(B.bx))); v.push_back(b(A.bx.IsIn(B.bx))); return v; });
    gp_Trsf T = gpo::trsf(r);
    V at = ab; put(at, T);
    w(t + "trsf", at, [&] { V v; raw3b(v, A.bx.Transformed(T)); v.push_back(b(A.bx.IsOut(B.bx, T))); v.push_back(b(A.bx.IsIn(B.bx, T))); return v; });
    for (int k = 0; k < 2; ++k) {
      gp_XYZ p = gpo::xyz(r);
      if (!A.bx.IsVoid() && r.next() % 2) { for (int j = 1; j <= 3; ++j) p.SetCoord(j, (double)A.bx.Center()[j - 1] + r.uniform(-1.2, 1.2) * (double)A.bx.HSize()[j - 1]); }
      double rad = r.uniform(0, 40);
      gp_Dir d = bdir(r);
      double over = r.next() % 2 ? 0.0 : r.uniform(0, 2);
      V ap = A.recipe(); put(ap, p, d); ap.push_back(rad); ap.push_back(over);
      w(t + "is_out", ap, [&] {
        gp_Ax1 l(gp_Pnt(p), d);
        gp_Ax3 pl(gp_Pnt(p), d);
        return V{b(A.bx.IsOut(p)), b(A.bx.IsOut(p, rad, false)), b(A.bx.IsOut(p, rad, true)), b(A.bx.IsOut(l, false, over)), b(A.bx.IsOut(l, true, over)), b(A.bx.IsOut(pl))};
      });
    }
  }
}

template <class Box> void run2(gpo::Writer &w, const char *tag, Rng &r, int count) {
  std::string t(tag);
  for (int i = 0; i < count; ++i) {
    auto A = mk2<Box>(r), B = mk2<Box>(r);
    if (r.next() % 3 == 0 && !A.bx.IsVoid()) {
      B = BR<Box, 2>();
      gp_XY c(A.bx.Center()[0], A.bx.Center()[1]);
      double s = r.uniform(-1, 1) * (2 * (double)A.bx.HSize()[0] + 1e-3);
      gp_XY h(A.bx.HSize()[0], A.bx.HSize()[1]);
      c.SetX(c.X() + s);
      B.bx.SetCenter(c); B.bx.SetHSize(h); B.op(2, {c.X(), c.Y(), h.X(), h.Y()});
    }
    V ab = A.recipe(); V rb = B.recipe(); ab.insert(ab.end(), rb.begin(), rb.end());
    w(t + "state", A.recipe(), [&] { V v; raw2b(v, A.bx); v.push_back(b(A.bx.IsVoid())); put2(v, A.bx.CornerMin()); put2(v, A.bx.CornerMax()); v.push_back(A.bx.SquareExtent()); return v; });
    w(t + "add_limit", ab, [&] { V v; Box c = A.bx; c.Add(B.bx); raw2b(v, c); Box d = A.bx; v.push_back(b(d.Limit(B.bx))); raw2b(v, d); v.push_back(b(A.bx.IsOut(B.bx))); v.push_back(b(A.bx.IsIn(B.bx))); return v; });
    gp_Trsf2d T = trsf2(r);
    V at = ab; put2(at, T);
    w(t + "trsf", at, [&] { V v; raw2b(v, A.bx.Transformed(T)); v.push_back(b(A.bx.IsOut(B.bx, T))); v.push_back(b(A.bx.IsIn(B.bx, T))); return v; });
    for (int k = 0; k < 2; ++k) {
      gp_XY p(gpo::coord(r), gpo::coord(r)), p2(gpo::coord(r), gpo::coord(r));
      if (!A.bx.IsVoid() && r.next() % 2) {
        for (int j = 1; j <= 2; ++j) { p.SetCoord(j, (double)A.bx.Center()[j - 1] + r.uniform(-1.2, 1.2) * (double)A.bx.HSize()[j - 1]); p2.SetCoord(j, (double)A.bx.Center()[j - 1] + r.uniform(-1.2, 1.2) * (double)A.bx.HSize()[j - 1]); }
      }
      double rad = r.uniform(0, 40);
      gp_Dir2d d = bdir2(r);
      V ap = A.recipe(); put2(ap, p); put2(ap, p2); put2(ap, d.XY()); ap.push_back(rad);
      w(t + "is_out", ap, [&] {
        return V{b(A.bx.IsOut(p)), b(A.bx.IsOut(p, rad, false)), b(A.bx.IsOut(p, rad, true)), b(A.bx.IsOut(gp_Ax2d(gp_Pnt2d(p), d))), b(A.bx.IsOut(p, p2))};
      });
    }
  }
}

int main() {
  gpo::Writer w("bnd_misc");
  Rng r(0xb3b3);
  run3<Bnd_B3d>(w, "b3d_", r, 700);
  run3<Bnd_B3f>(w, "b3f_", r, 500);
  run2<Bnd_B2d>(w, "b2d_", r, 700);
  run2<Bnd_B2f>(w, "b2f_", r, 500);
  // Bnd_Sphere
  for (int i = 0; i < 1500; ++i) {
    auto sph = [&] { gp_XYZ c = gpo::xyz(r); double rad = r.next() % 10 == 0 ? -1.0 : (r.next() % 5 == 0 ? 0.0 : r.uniform(0, 50)); return Bnd_Sphere(c, rad, (int)(r.next() % 5), (int)(r.next() % 5)); };
    Bnd_Sphere s1 = sph(), s2 = sph();
    if (r.next() % 4 == 0) { s2 = Bnd_Sphere(s1.Center() + gp_XYZ(r.uniform(-1, 1), 0, 0), s1.Radius() * r.uniform(0, 2), 1, 2); }
    bool valid = r.next() % 2;
    s1.SetValid(valid);
    gp_XYZ p = gpo::xyz(r);
    if (r.next() % 2) p = s1.Center() + gp_XYZ(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)) * s1.Radius();
    double maxd = r.uniform(0, 100);
    V a; put(a, s1.Center()); a.push_back(s1.Radius()); a.push_back(s1.U()); a.push_back(s1.V()); a.push_back(valid);
    put(a, s2.Center()); a.push_back(s2.Radius()); a.push_back(s2.U()); a.push_back(s2.V());
    put(a, p); a.push_back(maxd);
    w("sphere", a, [&] {
      V v;
      double mn, mx; s1.Distances(p, mn, mx); v.push_back(mn); v.push_back(mx);
      s1.SquareDistances(p, mn, mx); v.push_back(mn); v.push_back(mx);
      gp_XYZ pr; double dd; bool in; s1.Project(p, pr, dd, in); put(v, pr); v.push_back(dd); v.push_back(b(in));
      v.push_back(s1.Distance(p)); v.push_back(s1.SquareDistance(p)); v.push_back(s1.SquareExtent());
      v.push_back(b(s1.IsOut(s2)));
      double m = maxd; v.push_back(b(s1.IsOut(p, m))); v.push_back(m);
      Bnd_Sphere s3 = s1; s3.Add(s2); put(v, s3.Center()); v.push_back(s3.Radius()); v.push_back(b(s3.IsValid())); v.push_back(s3.U()); v.push_back(s3.V());
      return v;
    });
  }
  // Bnd_Range
  auto rng = [&]() -> Bnd_Range {
    switch (r.next() % 8) {
      case 0: return Bnd_Range();
      case 1: { double x = (double)(int)r.uniform(-10, 10); return Bnd_Range(x, x); }
      case 2: { double a = (double)(int)r.uniform(-10, 10); return Bnd_Range(a, a + (double)(int)r.uniform(0, 10)); }
      default: { double a = r.uniform(-20, 20); return Bnd_Range(a, a + r.uniform(0, 20)); }
    }
  };
  auto putr = [](V &v, const Bnd_Range &x) { double f = 0, l = -1; x.GetBounds(f, l); v.push_back(x.IsVoid() ? NAN : f); v.push_back(x.IsVoid() ? NAN : l); v.push_back(b(x.IsVoid())); };
  for (int i = 0; i < 2000; ++i) {
    Bnd_Range a = rng(), c = rng();
    double val = r.next() % 3 ? r.uniform(-25, 25) : (double)(int)r.uniform(-10, 10);
    static const double periods[] = {0.0, 2 * M_PI, 1.0, 5.0, -3.0, 0.5};
    double per = periods[r.next() % 6];
    double lam = r.uniform(-0.5, 1.5), d = r.uniform(-3, 3);
    V in{a.IsVoid() ? 0.0 : a.Delta() + 0.0, 0};
    in.clear();
    double af = 0, al = -1, cf = 0, cl = -1; a.GetBounds(af, al); c.GetBounds(cf, cl);
    in = {a.IsVoid() ? 0.0 : 1.0, af, al, c.IsVoid() ? 0.0 : 1.0, cf, cl, val, per, lam, d};
    w("range", in, [&] {
      V v;
      { Bnd_Range x = a; x.Common(c); putr(v, x); }
      { Bnd_Range x = a; bool ok = x.Union(c); v.push_back(b(ok)); putr(v, x); }
      v.push_back((double)a.IsIntersected(val, per));
      { NCollection_List<Bnd_Range> L; a.Split(val, L, per); v.push_back((double)L.Size()); for (auto it = L.cbegin(); it != L.cend(); ++it) putr(v, *it); }
      { Bnd_Range x = a; x.Add(val); putr(v, x); }
      { Bnd_Range x = a; x.Add(c); putr(v, x); }
      { double p = NAN; a.GetIntermediatePoint(lam, p); v.push_back(p); }
      v.push_back(a.Center() ? *a.Center() : NAN);
      v.push_back(a.Delta());
      { Bnd_Range x = a; x.Enlarge(d); putr(v, x); }
      putr(v, a.Shifted(d));
      { Bnd_Range x = a; x.TrimFrom(val); putr(v, x); }
      { Bnd_Range x = a; x.TrimTo(val); putr(v, x); }
      v.push_back(b(a.IsOut(val))); v.push_back(b(a.IsOut(c)));
      return v;
    });
  }
  // The checked constructor.
  for (double pr : {1.0, 0.0, -1.0}) {
    w("range_ctor", V{0.5, 0.5 + pr}, [&] { Bnd_Range x(0.5, 0.5 + pr); return V{x.Delta()}; });
  }
}
