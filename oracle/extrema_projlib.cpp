// Oracle for occt-extrema's ProjLib / GeomProjLib:
//  - "c2d_<surface>": GeomProjLib::Curve2d(C, S) for curves lying on planes, cylinders, cones, spheres and tori
//    (lines, rulings, iso circles, meridians, conics in planes, B-splines and Beziers on planes), sometimes trimmed,
//    and a few random curves (which OCCT approximates; not compared by the port).
//    Inputs: surface kind (0..4), Ax3, r1, r2, trimmed flag, t1, t2, curve encoding (extrema_common.hxx).
//    Outputs: null flag; else the 2D kind (geom2d codes of extrema_curveonplane.cpp), First, Last, Value + D1 at 5
//    parameters over [First, Last] (clamped to +-20 when infinite).
//  - "pop_<curve>_<keep>": GeomProjLib::ProjectOnPlane(C, Plane, Dir, Keep) for every curve kind, along the normal
//    or an oblique direction. Inputs: plane Ax3, Dir, keep, curve encoding. Outputs: null flag; else the 3D kind
//    (codes of the encoding), First, Last, Value + D1 at 5 parameters.
#include "extrema_common.hxx"
#include <ElSLib.hxx>
#include <GeomProjLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_OffsetCurve.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

using namespace ext;

namespace {
int kind2d(const occ::handle<Geom2d_Curve> &c) {
  if (!occ::down_cast<Geom2d_Line>(c).IsNull()) return 0;
  if (!occ::down_cast<Geom2d_Circle>(c).IsNull()) return 1;
  if (!occ::down_cast<Geom2d_Ellipse>(c).IsNull()) return 2;
  if (!occ::down_cast<Geom2d_Hyperbola>(c).IsNull()) return 3;
  if (!occ::down_cast<Geom2d_Parabola>(c).IsNull()) return 4;
  if (!occ::down_cast<Geom2d_TrimmedCurve>(c).IsNull()) return 5;
  if (!occ::down_cast<Geom2d_OffsetCurve>(c).IsNull()) return 6;
  if (!occ::down_cast<Geom2d_BSplineCurve>(c).IsNull()) return 7;
  if (!occ::down_cast<Geom2d_BezierCurve>(c).IsNull()) return 8;
  return 9;
}
int kind3d(const occ::handle<Geom_Curve> &c) {
  if (!occ::down_cast<Geom_Line>(c).IsNull()) return 0;
  if (!occ::down_cast<Geom_Circle>(c).IsNull()) return 1;
  if (!occ::down_cast<Geom_Ellipse>(c).IsNull()) return 2;
  if (!occ::down_cast<Geom_Hyperbola>(c).IsNull()) return 3;
  if (!occ::down_cast<Geom_Parabola>(c).IsNull()) return 4;
  if (!occ::down_cast<Geom_TrimmedCurve>(c).IsNull()) return 5;
  if (!occ::down_cast<Geom_OffsetCurve>(c).IsNull()) return 6;
  if (!occ::down_cast<Geom_BSplineCurve>(c).IsNull()) return 7;
  if (!occ::down_cast<Geom_BezierCurve>(c).IsNull()) return 8;
  return 9;
}
double clampInf(double x) { return Precision::IsInfinite(x) ? (x > 0 ? 20.0 : -20.0) : x; }

occ::handle<Geom_Surface> build(int k, const gp_Ax3 &a, double r1, double r2) {
  switch (k) {
    case 0: return new Geom_Plane(a);
    case 1: return new Geom_CylindricalSurface(a, r1);
    case 2: return new Geom_ConicalSurface(a, r2, r1);
    case 3: return new Geom_SphericalSurface(a, r1);
    default: return new Geom_ToroidalSurface(a, r1, r2);
  }
}

// Encodes an Ax2 the way extrema_common.hxx reads it (location, direction, X, Y).
void encAx2(V &e, const gp_Ax2 &a) { put(e, a); }

// A curve lying on surface k (or, rarely, a random one).
void genOnSurface(Rng &r, V &e, int k, const gp_Ax3 &a, double r1, double r2) {
  gp_Pnt O = a.Location();
  gp_Dir Z = a.Direction(), X = a.XDirection();
  bool rev = r.next() % 3 == 0;
  // (no random curves: OCCT approximates them, and its ComputeApprox crashes on some)
  switch (k) {
    case 0: { // plane: lines, conics, B-splines and Beziers in the plane
      gp_Ax2 a2(O.Translated(r.uniform(-5, 5) * gp_Vec(X)), rev ? Z.Reversed() : Z, X.Rotated(gp_Ax1(O, Z), r.uniform(-3, 3)));
      switch (r.next() % 7) {
        case 0: put(e, 0.0, gp_Ax1(a2.Location(), a2.XDirection())); break;
        case 1: put(e, 1.0); encAx2(e, a2); put(e, r.uniform(0.5, 10)); break;
        case 2: { double p = r.uniform(0.5, 10), q = r.uniform(0.5, 10); put(e, 2.0); encAx2(e, a2); put(e, std::max(p, q), std::min(p, q)); break; }
        case 3: put(e, 3.0); encAx2(e, a2); put(e, r.uniform(0.5, 10), r.uniform(0.5, 10)); break;
        case 4: put(e, 4.0); encAx2(e, a2); put(e, r.uniform(0.5, 10)); break;
        case 5: { // Bezier in the plane
          int np = 2 + (int)(r.next() % 6); bool rat = r.next() % 3 == 0;
          put(e, 8.0, (double)np, rat ? 1.0 : 0.0);
          for (int i = 0; i < np; ++i) put(e, ElSLib::Value(r.uniform(-5, 5), r.uniform(-5, 5), gp_Pln(a)));
          if (rat) for (int i = 0; i < np; ++i) put(e, r.uniform(0.3, 3));
          break;
        }
        default: { // B-spline from the generator, flattened into the plane
          occ::handle<Geom_BSplineCurve> bs = genBS(r, r.next() % 2 == 0);
          for (int i = 1; i <= bs->NbPoles(); ++i) {
            gp_Pnt p = bs->Pole(i);
            double u, v;
            ElSLib::Parameters(gp_Pln(a), p, u, v);
            bs->SetPole(i, ElSLib::Value(u, v, gp_Pln(a)));
          }
          encBS(e, bs);
          break;
        }
      }
      return;
    }
    case 1: { // cylinder: rulings and iso circles
      gp_Cylinder cy(a, r1);
      double u = r.uniform(-7, 7), v = r.uniform(-10, 10);
      if (r.next() % 2) put(e, 0.0, gp_Ax1(ElSLib::Value(u, v, cy), rev ? Z.Reversed() : Z));
      else { put(e, 1.0); encAx2(e, gp_Ax2(O.Translated(v * gp_Vec(Z)), rev ? Z.Reversed() : Z, X.Rotated(gp_Ax1(O, Z), u))); put(e, r1); }
      return;
    }
    case 2: { // cone: rulings and iso circles
      gp_Cone co(a, r2, r1);
      double u = r.uniform(-7, 7), v = r.uniform(-10, 10);
      if (r.next() % 2) {
        gp_Pnt P; gp_Vec du, dv;
        ElSLib::D1(u, v, co, P, du, dv);
        gp_Dir d(dv);
        put(e, 0.0, gp_Ax1(r.next() % 5 == 0 ? co.Apex() : P, rev ? d.Reversed() : d));
      } else {
        gp_Pnt P = ElSLib::Value(0, v, co);
        double rad = co.RefRadius() + v * std::sin(r2);
        if (std::abs(rad) < 1e-3) rad = 1.0;
        put(e, 1.0); encAx2(e, gp_Ax2(O.Translated(gp_Vec(O, P).Dot(gp_Vec(Z)) * gp_Vec(Z)), rev ? Z.Reversed() : Z, X.Rotated(gp_Ax1(O, Z), u))); put(e, std::abs(rad));
      }
      return;
    }
    case 3: { // sphere: parallels and meridians
      double u = r.uniform(-7, 7), v = r.uniform(-1.5, 1.5);
      if (r.next() % 2) {
        put(e, 1.0); encAx2(e, gp_Ax2(O.Translated(r1 * std::sin(v) * gp_Vec(Z)), rev ? Z.Reversed() : Z, X.Rotated(gp_Ax1(O, Z), u)));
        put(e, r1 * std::cos(v));
      } else {
        gp_Dir xu = X.Rotated(gp_Ax1(O, Z), u);
        gp_Dir n = Z.Crossed(xu);
        put(e, 1.0); encAx2(e, gp_Ax2(O, rev ? n.Reversed() : n, r.next() % 2 ? xu : Z)); put(e, r1);
      }
      return;
    }
    default: { // torus: iso V circles around the axis and meridians
      double u = r.uniform(-7, 7), v = r.uniform(-7, 7);
      if (r.next() % 2) {
        put(e, 1.0); encAx2(e, gp_Ax2(O.Translated(r2 * std::sin(v) * gp_Vec(Z)), rev ? Z.Reversed() : Z, X.Rotated(gp_Ax1(O, Z), u)));
        put(e, std::abs(r1 + r2 * std::cos(v)) < 1e-3 ? 1.0 : std::abs(r1 + r2 * std::cos(v)));
      } else {
        gp_Dir xu = X.Rotated(gp_Ax1(O, Z), u);
        gp_Dir n = Z.Crossed(xu);
        put(e, 1.0); encAx2(e, gp_Ax2(O.Translated(r1 * gp_Vec(xu)), rev ? n.Reversed() : n, r.next() % 2 ? xu : Z)); put(e, r2);
      }
      return;
    }
  }
}

void sample2d(V &o, const occ::handle<Geom2d_Curve> &c) {
  double f = clampInf(c->FirstParameter()), l = clampInf(c->LastParameter());
  put(o, (double)kind2d(c), c->FirstParameter(), c->LastParameter());
  for (int i = 0; i <= 4; ++i) {
    double u = f + (l - f) * i / 4.0;
    item(o, [&](V &t) { gp_Pnt2d p; gp_Vec2d d; c->D1(u, p, d); put(t, p.X(), p.Y(), d.X(), d.Y()); });
  }
}
void sample3d(V &o, const occ::handle<Geom_Curve> &c) {
  double f = clampInf(c->FirstParameter()), l = clampInf(c->LastParameter());
  put(o, (double)kind3d(c), c->FirstParameter(), c->LastParameter());
  for (int i = 0; i <= 4; ++i) {
    double u = f + (l - f) * i / 4.0;
    item(o, [&](V &t) { gp_Pnt p; gp_Vec d; c->D1(u, p, d); put(t, p, d); });
  }
}
} // namespace

int main() {
  Writer w("extrema_projlib");
  Rng r(0x9E0711Bu);
  static const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus"};
  for (int k = 0; k < 5; ++k) {
    for (int n = 0; n < 400; ++n) {
      gp_Ax3 a = ax3(r);
      double r1 = r.uniform(1, 20), r2 = 0;
      if (k == 2) r2 = (r.next() % 2 ? 1 : -1) * r.uniform(0.1, 1.3);
      if (k == 4) r2 = r1 * r.uniform(0.1, 0.9);
      V enc;
      occ::handle<Geom_Curve> c;
      for (;;) {
        try { enc.clear(); genOnSurface(r, enc, k, a, r1, r2); c = decode(enc); break; } catch (const Standard_Failure &) {}
      }
      bool trim = r.next() % 2 == 0;
      double t1 = 0, t2 = 1;
      {
        double f = clampInf(c->FirstParameter()), l = clampInf(c->LastParameter());
        t1 = r.uniform(f, l); t2 = r.uniform(f, l);
        if (t1 > t2) std::swap(t1, t2);
        if (t2 - t1 < 1e-3) t2 = l;
        if (c->IsPeriodic() && r.next() % 2) { t1 = r.uniform(-7, 7); t2 = t1 + r.uniform(0.3, 6.2); }
      }
      V in;
      put(in, (double)k, a, r1, r2, trim ? 1.0 : 0.0, t1, t2);
      in.insert(in.end(), enc.begin(), enc.end());
      w(std::string("c2d_") + kinds[k], in, [&] {
        occ::handle<Geom_Curve> cc = decode(enc);
        if (trim) cc = new Geom_TrimmedCurve(cc, t1, t2);
        occ::handle<Geom2d_Curve> p = GeomProjLib::Curve2d(cc, build(k, a, r1, r2));
        V o;
        put(o, p.IsNull() ? 1.0 : 0.0);
        if (!p.IsNull()) sample2d(o, p);
        return o;
      });
    }
  }
  static const char *fam[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "bspline_cp",
                              "trimmed", "offset"};
  static const int reps[] = {60, 60, 60, 40, 40, 50, 50, 40, 60, 0}; // offset curves: OCCT approximates (and can crash)
  for (int fi = 0; fi < 10; ++fi) {
    for (int n = 0; n < reps[fi]; ++n) {
      for (int keep = 0; keep < 2; ++keep) {
        V enc;
        occ::handle<Geom_Curve> c;
        for (;;) {
          try { enc.clear(); genCurve(r, enc, fi); c = decode(enc); break; } catch (const Standard_Failure &) {}
        }
        gp_Ax3 a = ax3(r);
        // the plane of a conic sometimes, so that circles stay circles
        occ::handle<Geom_Curve> b = c;
        while (auto t = occ::down_cast<Geom_TrimmedCurve>(b)) b = t->BasisCurve();
        if (auto cn = occ::down_cast<Geom_Conic>(b)) if (r.next() % 2) a = gp_Ax3(cn->Position().Location().Translated(gp_Vec(r.uniform(-5, 5), 0, 0)), cn->Axis().Direction(), cn->XAxis().Direction());
        gp_Dir d = a.Direction();
        if (r.next() % 3 == 0) {
          for (;;) { gp_Dir x = dir(r); if (!x.IsNormal(a.Direction(), 0.1)) { d = x; break; } }
        }
        V in;
        put(in, a, d, (double)keep);
        in.insert(in.end(), enc.begin(), enc.end());
        w(std::string("pop_") + fam[fi] + (keep ? "_keep" : "_free"), in, [&] {
          occ::handle<Geom_Curve> p = GeomProjLib::ProjectOnPlane(decode(enc), new Geom_Plane(a), d, keep != 0);
          V o;
          put(o, p.IsNull() ? 1.0 : 0.0);
          if (!p.IsNull()) sample3d(o, p);
          return o;
        });
      }
    }
  }
  return 0;
}
