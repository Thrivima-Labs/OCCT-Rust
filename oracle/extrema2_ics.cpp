// Oracle for occt-extrema2 curve/surface intersection: IntCurveSurface_HInter::Perform (IntAna conics, the
// quadric/curve root finder and the polyhedral path), its pieces (ThePolyhedronOfHInter, ThePolygonOfHInter,
// TheInterferenceOfHInter), GeomAPI_IntCS and IntCurvesFace_Intersector (UseBToler false, restricted or not), on
// the faces of extrema2_ps read back from .brep text, weighted to non-analytic surfaces, and curves built to
// cross them: lines through and along surface points, normals, axes, circles and ellipses, hyperbolas, parabolas,
// free-form curves through near-surface points.
//
// A case is {"brep","fam","kind","c":[curve],"b":[t1,t2,inf],"recs":[...]}. Records (ba::Rec):
//   "hi"  a = []: done, parallel, n, (P, u, v, w, trans)*                      HInter::Perform(curve, surface)
//   "ph"  a = [nbu, nbv, u1, v1, u2, v2, np]: polyhedron deflection, border deflection, box, triangle count;
//         polygon (np points on [t1, t2]) deflection, box; interference section points (P, dims, indices, params)
//   "pp"  a = [nbu, nbv, u1, v1, u2, v2, np]: HInter::Perform(curve, polygon, surface, polyhedron) points
//   "api" a = [t1, t2]: GeomAPI_IntCS on (trimmed curve, BRep_Tool::Surface): n, (P, u, v, w)*
//   "ifs" a = [restr, pmin, pmax]: IntCurvesFace_Intersector: done, n, (P, u, v, w, trans, state)*, parallel,
//         polyhedron box (void flag, then the 6 values)
#include "extrema2_common.hxx"
#include "extrema_common.hxx"
#include <Geom_BSplineCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAPI_IntCS.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <IntCurveSurface_TheInterferenceOfHInter.hxx>
#include <IntCurveSurface_ThePolygonOfHInter.hxx>
#include <IntCurveSurface_ThePolyhedronOfHInter.hxx>
#include <IntCurveSurface_ThePolyhedronToolOfHInter.hxx>
#include <IntCurvesFace_Intersector.hxx>
#include <Intf_SectionPoint.hxx>

#include <chrono>
#include <cstdlib>

using namespace e2;

static gp_Dir anyDir(Rng &r) { return gpo::dir(r); }

static double trans(IntCurveSurface_TransitionOnCurve t) {
  return t == IntCurveSurface_Tangent ? 0.0 : t == IntCurveSurface_In ? 1.0 : 2.0;
}
static double pit(Intf_PIType t) { return (double)(int)t; }

static void putBox(V &o, const Bnd_Box &b) {
  put(o, b.IsVoid() ? 1.0 : 0.0);
  if (b.IsVoid()) return;
  double a[6];
  b.Get(a[0], a[1], a[2], a[3], a[4], a[5]);
  for (double x : a) put(o, x);
}

/// A curve meant to cross the face: see the kinds below.
static void genCurveFor(Rng &r, V &e, const BRepAdaptor_Surface &A, const FaceInfo &info, int kind) {
  std::vector<gp_Pnt> p = points(r, A, info, 4);
  switch (kind) {
    case 0: { // line through two points near the surface
      gp_Vec d(p[0], p[1]);
      gp_Dir dd = d.Magnitude() > 1e-6 ? gp_Dir(d) : anyDir(r);
      put(e, 0.0, gp_Ax1(p[0], dd));
      break;
    }
    case 1: { // line along the normal at a surface point, or along the axis
      double u = r.uniform(clampLo(A.FirstUParameter()), clampHi(A.LastUParameter()));
      double v = r.uniform(clampLo(A.FirstVParameter()), clampHi(A.LastVParameter()));
      gp_Pnt q; gp_Vec du, dv;
      A.D1(u, v, q, du, dv);
      gp_Vec n = du ^ dv;
      if (info.hasAxis && r.next() % 3 == 0) {
        put(e, 0.0, info.axis);
      } else if (n.Magnitude() > 1e-9) {
        gp_Dir nd(n);
        if (r.next() % 3 == 0) nd = gp_Dir(nd.XYZ() + anyDir(r).XYZ() * 0.5);
        put(e, 0.0, gp_Ax1(q.Translated(gp_Vec(nd) * r.uniform(-5, 5)), nd));
      } else {
        put(e, 0.0, gp_Ax1(q, anyDir(r)));
      }
      break;
    }
    case 2: { // circle through a surface point
      double R = r.uniform(0.3, 10);
      gp_Dir ad = info.hasAxis && r.next() % 3 == 0 ? info.axis.Direction() : anyDir(r);
      gp_Dir xd = gp_Dir(ad.XYZ() ^ anyDir(r).XYZ());
      gp_Pnt o = p[0].Translated(gp_Vec(xd) * -R);
      put(e, 1.0, gp_Ax2(o, ad, xd), R);
      break;
    }
    case 3: { // hyperbola near the face
      put(e, 3.0, gp_Ax2(p[0].Translated(gp_Vec(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2))), anyDir(r)),
          r.uniform(0.5, 6), r.uniform(0.5, 6));
      break;
    }
    case 4: // ellipse or parabola
      ext::genElem(r, e, r.next() % 2 ? 2 : 4);
      break;
    case 5: { // B-spline through near-surface points (its poles)
      int deg = 1 + (int)(r.next() % 3);
      int np = 4;
      int nk = np - deg + 1;
      put(e, 8.0);  // marker read by the decoder below
      put(e, (double)deg, (double)np);
      for (int i = 0; i < np; ++i) put(e, p[i]);
      (void)nk;
      break;
    }
    default: { // free form from extrema_common (Bezier, B-spline, trimmed, offset)
      static const int fams[] = {5, 6, 7, 8, 9};
      ext::genCurve(r, e, fams[r.next() % 5]);
      break;
    }
  }
}

/// The B-spline of kind 5: clamped, uniform knots.
static occ::handle<Geom_Curve> poleSpline(const V &e) {
  int deg = (int)e[1], np = (int)e[2];
  NCollection_Array1<gp_Pnt> p(1, np);
  for (int i = 0; i < np; ++i) p(i + 1) = gp_Pnt(e[3 + 3 * i], e[4 + 3 * i], e[5 + 3 * i]);
  int nk = np - deg + 1;
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  for (int i = 1; i <= nk; ++i) { k(i) = i - 1; m(i) = 1; }
  m(1) = m(nk) = deg + 1;
  return new Geom_BSplineCurve(p, k, m, deg);
}

int main(int argc, char **argv) {
  int perFam = argc > 1 ? atoi(argv[1]) : 24;
  Rng r(0xE21C5);
  oracle::Out out;
  out.begin("extrema2_ics");
  // Non-analytic faces weighted: torus, B-spline, prism, revolution, Bezier, extrusions, revolutions, degenerate,
  // bumps, periodic, offset, B-spline revolution; and the quadrics.
  static const int fams[] = {0, 1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 12, 13, 14, 15, 16};
  const int nf = sizeof(fams) / sizeof(fams[0]);
  struct IcsJob { occ::handle<GeomAdaptor_Curve> c; occ::handle<BRepAdaptor_Surface> s; };
  std::vector<IcsJob> benchJobs;
  bool doBench = std::getenv("E2_BENCH") != nullptr;
  for (int fi = 0; fi < nf; ++fi) {
    for (int c = 0; c < perFam; ++c) {
      int fam = fams[fi];
      FaceInfo info;
      TopoDS_Shape F0;
      try {
        F0 = face(r, fam, info);
      } catch (const Standard_Failure &) {
        --c;
        continue;
      }
      std::string text;
      TopoDS_Shape S = ba::roundTrip(F0, text);
      TopExp_Explorer ex(S, TopAbs_FACE);
      TopoDS_Face F = TopoDS::Face(ex.Current());
      occ::handle<BRepAdaptor_Surface> HS = new BRepAdaptor_Surface(F, true);
      const BRepAdaptor_Surface &A = *HS;
      occ::handle<Geom_Surface> GS = BRep_Tool::Surface(F);
      double u1 = A.FirstUParameter(), u2 = A.LastUParameter(), v1 = A.FirstVParameter(), v2 = A.LastVParameter();
      static const int kinds[] = {0, 0, 0, 1, 1, 1, 2, 2, 3, 4, 5, 5, 5, 6};
      int kind = kinds[r.next() % (sizeof(kinds) / sizeof(kinds[0]))];
      V e;
      occ::handle<Geom_Curve> C;
      try {
        genCurveFor(r, e, A, info, kind);
        C = kind == 5 ? poleSpline(e) : ext::decode(e);
      } catch (const Standard_Failure &) {
        --c;
        continue;
      }
      if (C.IsNull()) { --c; continue; }
      double f = C->FirstParameter(), l = C->LastParameter();
      bool inf = Precision::IsInfinite(f) || Precision::IsInfinite(l);
      bool keepInf = inf && kind <= 1 && r.next() % 2 == 0;
      bool hyp = !occ::down_cast<Geom_Hyperbola>(C).IsNull();
      if (Precision::IsInfinite(f)) f = hyp ? -2 : -r.uniform(5, 40);
      if (Precision::IsInfinite(l)) l = hyp ? 2 : r.uniform(5, 40);
      if (!(l > f)) { --c; continue; }
      occ::handle<GeomAdaptor_Curve> HC = keepInf ? new GeomAdaptor_Curve(C) : new GeomAdaptor_Curve(C, f, l);
      std::string recs;
      auto add = [&](const std::string &j, const V &a) {
        std::string s = j;
        s.insert(s.size() - 1, ",\"a\":" + oracle::arr(a));
        if (!recs.empty()) recs += ",";
        recs += s;
      };
      {
        if (doBench) benchJobs.push_back({HC, HS});
        Rec R;
        R.q([&](V &o) {
          IntCurveSurface_HInter H;
          H.Perform(HC, HS);
          put(o, H.IsDone() ? 1.0 : 0.0);
          if (!H.IsDone()) return;
          put(o, H.IsParallel() ? 1.0 : 0.0, (double)H.NbPoints());
          for (int i = 1; i <= H.NbPoints(); ++i) {
            const IntCurveSurface_IntersectionPoint &P = H.Point(i);
            put(o, P.Pnt(), P.U(), P.V(), P.W(), trans(P.Transition()));
          }
          put(o, (double)H.NbSegments());
        });
        add(R.json("hi", {}), V{});
      }
      // The pieces on a sub-rectangle (or the whole face) with a polygon of the curve's [f, l].
      for (int k = 0; k < 2; ++k) {
        int nbu = 3 + (int)(r.next() % 30), nbv = 3 + (int)(r.next() % 30);
        double a1 = clampLo(u1), a2 = clampHi(u2), b1 = clampLo(v1), b2 = clampHi(v2);
        if (k == 1) { a1 = r.uniform(a1, a2); a2 = r.uniform(a1, a2); b1 = r.uniform(b1, b2); b2 = r.uniform(b1, b2); }
        int np = r.next() % 3 == 0 ? 2 : 5 + (int)(r.next() % 40);
        V a{(double)nbu, (double)nbv, a1, b1, a2, b2, (double)np};
        Rec R;
        R.q([&](V &o) {
          IntCurveSurface_ThePolyhedronOfHInter PH(HS, nbu, nbv, a1, b1, a2, b2);
          put(o, PH.DeflectionOverEstimation(), IntCurveSurface_ThePolyhedronToolOfHInter::GetBorderDeflection(PH));
          putBox(o, PH.Bounding());
          put(o, (double)PH.NbTriangles());
          const NCollection_HArray1<Bnd_Box> &cb = *PH.ComponentsBounding();
          putBox(o, cb.Value(cb.Lower()));
          putBox(o, cb.Value(cb.Upper()));
          IntCurveSurface_ThePolygonOfHInter PG(HC, f, l, np);
          put(o, PG.DeflectionOverEstimation());
          putBox(o, PG.Bounding());
          IntCurveSurface_TheInterferenceOfHInter I(PG, PH);
          int n = I.NbSectionPoints();
          put(o, (double)n);
          for (int i = 1; i <= std::min(n, 40); ++i) {
            const Intf_SectionPoint &sp = I.PntValue(i);
            Intf_PIType d1, d2; int a1_, a2_, b1_, b2_; double p1, p2;
            sp.InfoFirst(d1, a1_, a2_, p1);
            sp.InfoSecond(d2, b1_, b2_, p2);
            put(o, sp.Pnt(), pit(d1), (double)a2_, p1, pit(d2), (double)b1_, (double)b2_);
          }
        });
        add(R.json("ph", {}), a);
        Rec R2;
        R2.q([&](V &o) {
          IntCurveSurface_ThePolyhedronOfHInter PH(HS, nbu, nbv, a1, b1, a2, b2);
          IntCurveSurface_ThePolygonOfHInter PG(HC, f, l, np);
          IntCurveSurface_HInter H;
          H.Perform(HC, PG, HS, PH);
          put(o, H.IsDone() ? 1.0 : 0.0, (double)H.NbPoints());
          for (int i = 1; i <= H.NbPoints(); ++i) {
            const IntCurveSurface_IntersectionPoint &P = H.Point(i);
            put(o, P.Pnt(), P.U(), P.V(), P.W(), trans(P.Transition()));
          }
        });
        add(R2.json("pp", {}), a);
      }
      {
        V a{f, l};
        Rec R;
        R.q([&](V &o) {
          occ::handle<Geom_Curve> TC = new Geom_TrimmedCurve(C, f, l);
          GeomAPI_IntCS G(TC, GS);
          put(o, G.IsDone() ? 1.0 : 0.0, (double)G.NbPoints());
          for (int i = 1; i <= G.NbPoints(); ++i) {
            double u, v, w; G.Parameters(i, u, v, w);
            put(o, G.Point(i), u, v, w);
          }
        });
        add(R.json("api", {}), a);
      }
      for (int restr = 1; restr >= 0; --restr) {
        double pmin = keepInf ? -Precision::Infinite() : f, pmax = keepInf ? Precision::Infinite() : l;
        if (r.next() % 3 == 0) { pmin = f; pmax = r.uniform(f, l); }
        V a{(double)restr, pmin, pmax};
        Rec R;
        R.q([&](V &o) {
          IntCurvesFace_Intersector I(F, 1e-7, restr == 1, false);
          if (HC->GetType() == GeomAbs_Line) I.Perform(HC->Line(), pmin, pmax);
          else I.Perform(HC, pmin, pmax);
          put(o, I.IsDone() ? 1.0 : 0.0, (double)(I.IsDone() ? I.NbPnt() : 0));
          if (I.IsDone())
            for (int i = 1; i <= I.NbPnt(); ++i)
              put(o, I.Pnt(i), I.UParameter(i), I.VParameter(i), I.WParameter(i), trans(I.Transition(i)), (double)(int)I.State(i));
          put(o, I.IsParallel() ? 1.0 : 0.0);
          putBox(o, I.Bounding());
        });
        add(R.json("ifs", {}), a);
      }
      out.case_("{\"brep\":" + ba::jstr(text) + ",\"fam\":" + std::to_string(fam) + ",\"kind\":" + std::to_string(kind) +
                ",\"c\":" + oracle::arr(e) + ",\"b\":" + oracle::arr(V{f, l, keepInf ? 1.0 : 0.0}) + ",\"recs\":[" + recs + "]}");
    }
  }
  out.end();
  if (doBench) {
    double best = 1e300, sum = 0;
    for (int run = 0; run < 5; ++run) {
      auto t0 = std::chrono::steady_clock::now();
      double s = 0;
      for (const IcsJob &j : benchJobs) {
        try {
          IntCurveSurface_HInter H;
          H.Perform(j.c, j.s);
          if (H.IsDone() && H.NbPoints() > 0) s += H.Point(1).W();
        } catch (const Standard_Failure &) {
        }
      }
      auto t1 = std::chrono::steady_clock::now();
      double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / double(benchJobs.size());
      if (ns < best) best = ns;
      sum = s;
    }
    std::fprintf(stderr, "%-30s %11.0f  %.17e\n", "HInter::Perform (576 cases)", best, sum);
  }
}
