// Oracle for occt-extrema2 curve/curve (3D): Extrema_ExtCC (Extrema_ExtElC for a line against a conic and for
// coplanar circles, Extrema_ECC = Extrema_GGenExtCC with math_GlobOptMin for the rest, PrepareResults /
// PrepareParallelResult), its evaluation count, and GeomAPI_ExtremaCurveCurve (with the Total* queries).
//
// A case is {"kind":k,"c1":[curve],"c2":[curve],"recs":[...]} with curves in extrema_common.hxx's encoding.
// Records (ba::Rec, "a" = arguments):
//   "cc"  i = [ranges given]  a = [u1,u2,v1,v2,tol1,tol2]  Perform; done, parallel, n, (sq)*, then the points
//         when not parallel (OCCT reads out of its sequence for a parallel result), TrimmedSquareDistances
//   "ccn" same arguments on curves wrapped to count EvalD0..DN: count, done, (D0, D1, D2, DN counts), n
//   "api" i = [ranges given]  a = [u1,u2,v1,v2]             GeomAPI_ExtremaCurveCurve: n, parallel, per extremum
//         distance (+ parameters and points when not parallel), lower distance (+ parameters), Total*
#include "extrema2_common.hxx"
#include "extrema_common.hxx"
#include <Extrema_ExtCC.hxx>
#include <GeomAPI_ExtremaCurveCurve.hxx>
#include <ElSLib.hxx>
#include <GeomConvert.hxx>
#include <Geom_Conic.hxx>

using namespace e2;

/// A GeomAdaptor_Curve that counts its evaluations.
class CountCurve : public Adaptor3d_Curve {
public:
  explicit CountCurve(const GeomAdaptor_Curve &c) : myC(c) {}
  mutable long n = 0, k0 = 0, k1 = 0, k2 = 0, kn = 0;
  double FirstParameter() const override { return myC.FirstParameter(); }
  double LastParameter() const override { return myC.LastParameter(); }
  GeomAbs_Shape Continuity() const override { return myC.Continuity(); }
  int NbIntervals(const GeomAbs_Shape S) const override { return myC.NbIntervals(S); }
  void Intervals(NCollection_Array1<double> &T, const GeomAbs_Shape S) const override { myC.Intervals(T, S); }
  bool IsClosed() const override { return myC.IsClosed(); }
  bool IsPeriodic() const override { return myC.IsPeriodic(); }
  double Period() const override { return myC.Period(); }
  double Resolution(const double R) const override { return myC.Resolution(R); }
  GeomAbs_CurveType GetType() const override { return myC.GetType(); }
  gp_Lin Line() const override { return myC.Line(); }
  gp_Circ Circle() const override { return myC.Circle(); }
  gp_Elips Ellipse() const override { return myC.Ellipse(); }
  gp_Hypr Hyperbola() const override { return myC.Hyperbola(); }
  gp_Parab Parabola() const override { return myC.Parabola(); }
  int Degree() const override { return myC.Degree(); }
  bool IsRational() const override { return myC.IsRational(); }
  int NbPoles() const override { return myC.NbPoles(); }
  int NbKnots() const override { return myC.NbKnots(); }
  occ::handle<Geom_BezierCurve> Bezier() const override { return myC.Bezier(); }
  occ::handle<Geom_BSplineCurve> BSpline() const override { return myC.BSpline(); }
  occ::handle<Geom_OffsetCurve> OffsetCurve() const override { return myC.OffsetCurve(); }
  gp_Pnt EvalD0(const double u) const override { ++n; ++k0; return myC.EvalD0(u); }
  Geom_Curve::ResD1 EvalD1(const double u) const override { ++n; ++k1; return myC.EvalD1(u); }
  Geom_Curve::ResD2 EvalD2(const double u) const override { ++n; ++k2; return myC.EvalD2(u); }
  Geom_Curve::ResD3 EvalD3(const double u) const override { ++n; return myC.EvalD3(u); }
  gp_Vec EvalDN(const double u, const int k) const override { ++n; ++kn; return myC.EvalDN(u, k); }

private:
  GeomAdaptor_Curve myC;
};

static void encode(V &e, const occ::handle<Geom_Curve> &c) {
  if (auto l = occ::down_cast<Geom_Line>(c)) { put(e, 0.0, l->Position()); return; }
  if (auto k = occ::down_cast<Geom_Circle>(c)) { put(e, 1.0, k->Position(), k->Radius()); return; }
  if (auto k = occ::down_cast<Geom_Ellipse>(c)) { put(e, 2.0, k->Position(), k->MajorRadius(), k->MinorRadius()); return; }
  if (auto k = occ::down_cast<Geom_Hyperbola>(c)) { put(e, 3.0, k->Position(), k->MajorRadius(), k->MinorRadius()); return; }
  if (auto k = occ::down_cast<Geom_Parabola>(c)) { put(e, 4.0, k->Position(), k->Focal()); return; }
  if (auto b = occ::down_cast<Geom_BSplineCurve>(c)) { ext::encBS(e, b); return; }
  if (auto b = occ::down_cast<Geom_BezierCurve>(c)) {
    put(e, 8.0, (double)b->NbPoles(), b->IsRational() ? 1.0 : 0.0);
    for (int i = 1; i <= b->NbPoles(); ++i) put(e, b->Pole(i));
    if (b->IsRational()) for (int i = 1; i <= b->NbPoles(); ++i) put(e, b->Weight(i));
    return;
  }
  throw Standard_Failure("encode: unsupported curve");
}

static gp_Dir perpTo(Rng &r, const gp_Dir &d) {
  for (;;) {
    gp_Vec v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
    gp_Vec p = v - gp_Vec(d) * v.Dot(gp_Vec(d));
    if (p.Magnitude() > 0.1) return gp_Dir(p);
  }
}

/// A planar (z = 0 in `a`) non-periodic B-spline.
static occ::handle<Geom_BSplineCurve> planarBS(Rng &r, const gp_Ax3 &a) {
  occ::handle<Geom_BSplineCurve> c = ext::genBS(r, true);
  occ::handle<Geom_BSplineCurve> p = occ::down_cast<Geom_BSplineCurve>(c->Copy());
  for (int i = 1; i <= p->NbPoles(); ++i) {
    gp_Pnt q = p->Pole(i);
    double s = std::abs(q.X()) > 1e3 ? 1e-4 : 1.0;
    p->SetPole(i, ElSLib::PlaneValue(q.X() * s, q.Y() * s, a));
  }
  return p;
}

struct Pair {
  occ::handle<Geom_Curve> c1, c2;
  bool ranges = false;
  double u1 = 0, u2 = 0, v1 = 0, v2 = 0;
};

static void finiteRange(Rng &r, const occ::handle<Geom_Curve> &c, double &a, double &b) {
  double f = c->FirstParameter(), l = c->LastParameter();
  bool hyp = !occ::down_cast<Geom_Hyperbola>(c).IsNull();
  if (Precision::IsInfinite(f)) f = hyp ? -r.uniform(0.5, 3) : -r.uniform(1, 30);
  if (Precision::IsInfinite(l)) l = hyp ? r.uniform(0.5, 3) : r.uniform(1, 30);
  if (r.next() % 3 == 0) { a = f; b = l; return; }
  a = r.uniform(f, l); b = r.uniform(f, l);
  if (b < a) std::swap(a, b);
  if (b - a < 1e-3) { a = f; b = l; }
}

static Pair make(Rng &r, int kind) {
  Pair P;
  gp_Ax2 A = ax2(r);
  switch (kind) {
    case 0: { // line / line
      gp_Pnt o = A.Location();
      gp_Dir d = A.Direction();
      P.c1 = new Geom_Line(o, d);
      int v = (int)(r.next() % 7);
      gp_Dir n = perpTo(r, d);
      double off = r.next() % 5 == 0 ? 0.0 : r.uniform(1e-3, 20);
      switch (v) {
        case 0: P.c2 = new Geom_Line(o.Translated(gp_Vec(n) * off + gp_Vec(d) * r.uniform(-10, 10)), d); break;
        case 1: P.c2 = new Geom_Line(o.Translated(gp_Vec(n) * off + gp_Vec(d) * r.uniform(-10, 10)), d.Reversed()); break;
        case 2: P.c2 = new Geom_Line(o.Translated(gp_Vec(d) * r.uniform(-10, 10)), dir(r)); break;
        case 3: {
          double t = r.next() % 2 ? r.uniform(1e-14, 1e-11) : r.uniform(1e-9, 1e-6);
          gp_Dir d2(gp_Vec(d) + gp_Vec(n) * t);
          P.c2 = new Geom_Line(o.Translated(gp_Vec(n) * off), d2);
          break;
        }
        case 4: P.c2 = new Geom_Line(o, d); break;
        default: P.c2 = new Geom_Line(ax1(r)); break;
      }
      P.ranges = r.next() % 5 != 0;
      if (P.ranges) {
        int rv = (int)(r.next() % 4);
        P.u1 = r.uniform(-10, 5); P.u2 = P.u1 + r.uniform(0.1, 10);
        P.v1 = r.uniform(-10, 5); P.v2 = P.v1 + r.uniform(0.1, 10);
        if (rv == 0) { P.u1 = -Precision::Infinite(); }
        if (rv == 1) { P.v2 = Precision::Infinite(); P.v1 = -Precision::Infinite(); }
        if (rv == 2 && (v == 0 || v == 4)) { // touching projected ranges
          gp_Lin l1(P.c1->Value(0), d);
          gp_Lin l2 = occ::down_cast<Geom_Line>(P.c2)->Lin();
          P.v1 = ElCLib::Parameter(l2, ElCLib::Value(P.u2, l1)); P.v2 = P.v1 + r.uniform(0.1, 5);
        }
      }
      break;
    }
    case 1: { // line / circle (either order)
      double R = ext::rad(r);
      occ::handle<Geom_Circle> C = new Geom_Circle(A, R);
      occ::handle<Geom_Line> L;
      gp_Pnt c = A.Location();
      gp_Dir z = A.Direction();
      int v = (int)(r.next() % 6);
      if (v == 0) { // in the circle's plane
        gp_Dir x = perpTo(r, z);
        L = new Geom_Line(ElSLib::PlaneValue(r.uniform(-2, 2) * R, r.uniform(-2, 2) * R, gp_Ax3(A)), x);
      } else if (v == 1) { // the axis
        L = new Geom_Line(c.Translated(gp_Vec(z) * r.uniform(-5, 5)), r.next() % 2 ? z : z.Reversed());
      } else if (v == 2) { // parallel to the plane, above it
        L = new Geom_Line(c.Translated(gp_Vec(z) * r.uniform(0.01, 5) + gp_Vec(perpTo(r, z)) * r.uniform(0, 2) * R), perpTo(r, z));
      } else if (v == 3) { // through the centre
        L = new Geom_Line(c, dir(r));
      } else {
        L = new Geom_Line(ax1(r));
      }
      bool swap = r.next() % 2;
      P.c1 = swap ? (occ::handle<Geom_Curve>)C : (occ::handle<Geom_Curve>)L;
      P.c2 = swap ? (occ::handle<Geom_Curve>)L : (occ::handle<Geom_Curve>)C;
      P.ranges = r.next() % 4 != 0;
      if (P.ranges) { finiteRange(r, P.c1, P.u1, P.u2); finiteRange(r, P.c2, P.v1, P.v2); }
      break;
    }
    case 2: { // line / ellipse, hyperbola, parabola
      int t = 2 + (int)(r.next() % 3);
      V e; ext::genElem(r, e, t);
      occ::handle<Geom_Curve> C = ext::decode(e);
      occ::handle<Geom_Conic> K = occ::down_cast<Geom_Conic>(C);
      occ::handle<Geom_Line> L;
      int v = (int)(r.next() % 4);
      if (v == 0) {
        gp_Ax3 a3(K->Position());
        L = new Geom_Line(ElSLib::PlaneValue(r.uniform(-10, 10), r.uniform(-10, 10), a3), perpTo(r, a3.Direction()));
      } else if (v == 1) {
        L = new Geom_Line(K->Location().Translated(gp_Vec(K->Axis().Direction()) * r.uniform(-5, 5)), K->Axis().Direction());
      } else {
        L = new Geom_Line(ax1(r));
      }
      bool swap = r.next() % 2;
      P.c1 = swap ? C : (occ::handle<Geom_Curve>)L;
      P.c2 = swap ? (occ::handle<Geom_Curve>)L : C;
      P.ranges = true;
      finiteRange(r, P.c1, P.u1, P.u2);
      finiteRange(r, P.c2, P.v1, P.v2);
      break;
    }
    case 3: { // circle / circle
      double r1 = ext::rad(r), r2 = ext::rad(r);
      int v = (int)(r.next() % 8);
      gp_Ax2 B = A;
      if (v <= 1) { // concentric coplanar
        if (r.next() % 4 == 0) r2 = r1;
        if (v == 1) B = gp_Ax2(A.Location(), A.Direction().Reversed(), A.XDirection());
        B.Rotate(A.Axis(), r.uniform(0, 6));
      } else if (v <= 5) { // coplanar, centres apart
        gp_Dir x = perpTo(r, A.Direction());
        double d;
        switch (v) {
          case 2: d = r.uniform(std::abs(r1 - r2) * 1.01, (r1 + r2) * 0.99); break; // intersecting
          case 3: d = r1 + r2; break;                                              // tangent
          case 4: d = std::abs(r1 - r2) * r.uniform(0.01, 0.9); break;           // nested
          default: d = (r1 + r2) * r.uniform(1.1, 5); break;                    // apart
        }
        B.SetLocation(A.Location().Translated(gp_Vec(x) * d));
        if (r.next() % 3 == 0) B = gp_Ax2(B.Location(), B.Direction().Reversed(), B.XDirection());
      } else if (v == 6) { // same axis, different planes
        B.SetLocation(A.Location().Translated(gp_Vec(A.Direction()) * r.uniform(0.01, 5)));
      } else {
        B = ax2(r);
      }
      P.c1 = new Geom_Circle(A, r1);
      P.c2 = new Geom_Circle(B, r2);
      P.ranges = r.next() % 3 != 0;
      if (P.ranges) {
        P.u1 = r.uniform(-4, 4); P.u2 = P.u1 + (r.next() % 3 == 0 ? 2 * M_PI : r.uniform(0.1, 2 * M_PI));
        P.v1 = r.uniform(-4, 4); P.v2 = P.v1 + (r.next() % 3 == 0 ? 2 * M_PI : r.uniform(0.1, 2 * M_PI));
        if (v >= 6) {
          // Extrema_ECC: a box centre outside [0, 2pi] makes math_GlobOptMin::ComputeInitSol read an
          // uninitialised value (the function refuses the point), so these ranges stay inside the circles.
          P.u1 = r.uniform(0, 3); P.u2 = P.u1 + r.uniform(0.1, 2 * M_PI - P.u1);
          P.v1 = r.uniform(0, 3); P.v2 = P.v1 + r.uniform(0.1, 2 * M_PI - P.v1);
        }
      }
      break;
    }
    case 4: { // generic pairs (Extrema_ECC)
      int f1 = 1 + (int)(r.next() % 9), f2 = 5 + (int)(r.next() % 5);
      // An untrimmed hyperbola never returns: its adaptor's interval is +-2e100, cosh overflows, and the NaN
      // distance makes math_GlobOptMin's step NaN (docs/occt-extrema2.md). The Rust port does the same.
      if (f1 == 3) f1 = 2;
      V e1, e2;
      ext::genCurve(r, e1, f1);
      ext::genCurve(r, e2, f2);
      P.c1 = ext::decode(e1);
      P.c2 = ext::decode(e2);
      if (r.next() % 2) std::swap(P.c1, P.c2);
      P.ranges = Precision::IsInfinite(P.c1->FirstParameter()) || Precision::IsInfinite(P.c1->LastParameter()) ||
                 Precision::IsInfinite(P.c2->FirstParameter()) || Precision::IsInfinite(P.c2->LastParameter()) ||
                 r.next() % 3 == 0;
      if (P.ranges) { finiteRange(r, P.c1, P.u1, P.u2); finiteRange(r, P.c2, P.v1, P.v2); }
      break;
    }
    case 5: { // parallel and coincident free-form curves
      gp_Ax3 a3(A);
      occ::handle<Geom_BSplineCurve> b = planarBS(r, a3);
      int v = (int)(r.next() % 5);
      P.c1 = b;
      if (v == 0) P.c2 = occ::down_cast<Geom_Curve>(b->Translated(gp_Vec(a3.Direction()) * r.uniform(0.01, 10)));
      else if (v == 1) P.c2 = b;
      else if (v == 2) P.c2 = new Geom_OffsetCurve(b, r.uniform(-3, 3), a3.Direction());
      else if (v == 3) { // circle and a B-spline copy of a concentric circle above it
        occ::handle<Geom_Circle> c = new Geom_Circle(A, ext::rad(r));
        P.c1 = c;
        occ::handle<Geom_Circle> c2 = new Geom_Circle(A.Translated(gp_Vec(A.Direction()) * r.uniform(0.1, 3)), c->Radius());
        P.c2 = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(c2, 0, r.uniform(1, 6)));
      } else {
        P.c2 = occ::down_cast<Geom_Curve>(b->Reversed());
      }
      if (r.next() % 2) std::swap(P.c1, P.c2);
      P.ranges = r.next() % 2;
      if (P.ranges) { finiteRange(r, P.c1, P.u1, P.u2); finiteRange(r, P.c2, P.v1, P.v2); }
      break;
    }
    default: { // length rebalancing, closed curves, conic against free-form
      int v = (int)(r.next() % 4);
      V e1, e2;
      if (v == 0) { ext::genCurve(r, e1, 7); ext::genBz(r, e2); }
      else if (v == 1) { ext::genElem(r, e1, 1 + (int)(r.next() % 2)); ext::genCurve(r, e2, 7); }
      else if (v == 2) { ext::genElem(r, e1, 0); ext::genCurve(r, e2, 5 + (int)(r.next() % 3)); }
      else { ext::genCurve(r, e1, 8); ext::genCurve(r, e2, 9); }
      P.c1 = ext::decode(e1);
      P.c2 = ext::decode(e2);
      if (v == 0) { // a tiny Bezier against a long B-spline
        occ::handle<Geom_BezierCurve> bz = occ::down_cast<Geom_BezierCurve>(P.c2);
        gp_Trsf t; t.SetScale(gp_Pnt(0, 0, 0), r.uniform(1e-3, 0.05));
        bz->Transform(t);
      }
      if (r.next() % 2) std::swap(P.c1, P.c2);
      P.ranges = Precision::IsInfinite(P.c1->FirstParameter()) || Precision::IsInfinite(P.c1->LastParameter()) ||
                 Precision::IsInfinite(P.c2->FirstParameter()) || Precision::IsInfinite(P.c2->LastParameter());
      if (P.ranges) { finiteRange(r, P.c1, P.u1, P.u2); finiteRange(r, P.c2, P.v1, P.v2); }
      break;
    }
  }
  return P;
}

static double tolPick(Rng &r) {
  switch (r.next() % 4) {
    case 0: return 1e-9;
    case 1: return 1e-7;
    default: return 1e-10;
  }
}

int main(int argc, char **argv) {
  int perKind = argc > 1 ? atoi(argv[1]) : 30;
  Rng r(0xE2CC3);
  oracle::Out out;
  out.begin("extrema2_cc");
  static const int kinds[] = {0, 0, 1, 1, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6};
  const int nk = sizeof(kinds) / sizeof(kinds[0]);
  for (int ki = 0; ki < nk; ++ki) {
    for (int c = 0; c < perKind; ++c) {
      int kind = kinds[ki];
      if (getenv("E2_PROGRESS")) fprintf(stderr, "case %d kind %d\n", ki * perKind + c, kind);
      Pair P;
      V e1, e2;
      try {
        P = make(r, kind);
        encode(e1, P.c1);
        encode(e2, P.c2);
      } catch (const Standard_Failure &) {
        e1.clear(); e2.clear();
        P.c1 = new Geom_Line(ax1(r)); P.c2 = new Geom_Line(ax1(r));
        encode(e1, P.c1); encode(e2, P.c2);
      }
      // OCCT queries the curves decoded from the encoding, as the Rust side does.
      occ::handle<Geom_Curve> C1 = ext::decode(e1), C2 = ext::decode(e2);
      if (getenv("E2_PROGRESS")) fprintf(stderr, "  c1 %s c2 %s ranges %d %.17g %.17g %.17g %.17g\n", oracle::arr(e1).c_str(), oracle::arr(e2).c_str(), (int)P.ranges, P.u1, P.u2, P.v1, P.v2);
      GeomAdaptor_Curve A1(C1), A2(C2);
      double u1 = P.ranges ? P.u1 : A1.FirstParameter(), u2 = P.ranges ? P.u2 : A1.LastParameter();
      double v1 = P.ranges ? P.v1 : A2.FirstParameter(), v2 = P.ranges ? P.v2 : A2.LastParameter();
      double t1 = tolPick(r), t2 = tolPick(r);
      std::string recs;
      auto add = [&](const std::string &j) { if (!recs.empty()) recs += ","; recs += j; };
      V a{u1, u2, v1, v2, t1, t2};
      {
        Rec R;
        Extrema_ExtCC E;
        bool par = false;
        R.q([&](V &o) {
          E.Initialize(A1, A2, u1, u2, v1, v2, t1, t2);
          E.Perform();
          put(o, E.IsDone() ? 1.0 : 0.0);
          if (!E.IsDone()) return;
          par = E.IsParallel();
          put(o, par ? 1.0 : 0.0, (double)E.NbExt());
          for (int i = 1; i <= E.NbExt(); ++i) put(o, E.SquareDistance(i));
        });
        if (R.x.empty() && E.IsDone() && !par)
          R.q([&](V &o) {
            for (int i = 1; i <= E.NbExt(); ++i) {
              Extrema_POnCurv p1, p2;
              E.Points(i, p1, p2);
              put(o, p1.Parameter(), p1.Value(), p2.Parameter(), p2.Value());
            }
          });
        if (R.x.empty())
          R.q([&](V &o) {
            double d[4]; gp_Pnt p[4];
            E.TrimmedSquareDistances(d[0], d[1], d[2], d[3], p[0], p[1], p[2], p[3]);
            for (int i = 0; i < 4; ++i) put(o, d[i]);
            for (int i = 0; i < 4; ++i) put(o, p[i]);
          });
        std::string j = R.json("cc", {P.ranges ? 1 : 0});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        Rec R;
        CountCurve K1(A1), K2(A2);
        R.q([&](V &o) {
          Extrema_ExtCC E(K1, K2, u1, u2, v1, v2, t1, t2);
          put(o, (double)(K1.n + K2.n), E.IsDone() ? 1.0 : 0.0);
          put(o, (double)(K1.k0 + K2.k0), (double)(K1.k1 + K2.k1), (double)(K1.k2 + K2.k2), (double)(K1.kn + K2.kn));
          if (E.IsDone()) put(o, (double)E.NbExt());
        });
        std::string j = R.json("ccn", {P.ranges ? 1 : 0});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(a));
        add(j);
      }
      {
        Rec R;
        GeomAPI_ExtremaCurveCurve G;
        bool par = false, done = false;
        R.q([&](V &o) {
          if (P.ranges) G.Init(C1, C2, u1, u2, v1, v2);
          else G.Init(C1, C2);
          int n = G.NbExtrema();
          done = G.Extrema().IsDone();
          par = done && G.Extrema().IsParallel();
          put(o, (double)n, done ? 1.0 : 0.0, par ? 1.0 : 0.0);
          for (int i = 1; i <= n; ++i) {
            put(o, G.Distance(i));
            if (!par) {
              double a1, a2; gp_Pnt p1, p2;
              G.Parameters(i, a1, a2); G.Points(i, p1, p2);
              put(o, a1, a2, p1, p2);
            }
          }
          if (n > 0) {
            put(o, G.LowerDistance());
            if (!par) { double a1, a2; G.LowerDistanceParameters(a1, a2); put(o, a1, a2); }
          }
        });
        if (R.x.empty())
          R.q([&](V &o) {
            double d = G.TotalLowerDistance();
            gp_Pnt p1, p2; double a1 = 0, a2 = 0;
            bool ok = G.TotalNearestPoints(p1, p2);
            G.TotalLowerDistanceParameters(a1, a2);
            put(o, d, ok ? 1.0 : 0.0);
            if (ok) put(o, p1, p2, a1, a2);
          });
        std::string j = R.json("api", {P.ranges ? 1 : 0});
        j.insert(j.size() - 1, ",\"a\":" + oracle::arr(V{u1, u2, v1, v2}));
        add(j);
      }
      out.case_("{\"kind\":" + std::to_string(kind) + ",\"c1\":" + oracle::arr(e1) + ",\"c2\":" + oracle::arr(e2) +
                ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
}
