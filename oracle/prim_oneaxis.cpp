// Golden data for occt-prim: BRepPrimAPI_MakeCylinder, MakeCone, MakeSphere, MakeTorus (every constructor), random
// sizes, placements and angles, plus edge cases: full turns and angles just below 2PI, tiny and huge sizes, cones
// with one radius 0 (either end) or R2 < R1, spheres cut at both poles, at one pole or between latitudes (also with
// inverted latitudes), tori with minor = major, minor > major and partial meridians. Each case records the inputs
// and the fingerprint (prim_fp.hxx) of the solid (or the lateral face / shell), or "err": 1 when OCCT throws.
#include "prim_fp.hxx"
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeRevolution.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Circle.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

using prim::W;

static void ax2_in(W &w, double v[9]) {
  for (int i = 0; i < 9; ++i) w.n(v[i]);
}
static gp_Ax2 ax2_of(double v[9]) {
  return gp_Ax2(gp_Pnt(v[0], v[1], v[2]), gp_Dir(v[3], v[4], v[5]), gp_Dir(v[6], v[7], v[8]));
}
static void rand_ax2(oracle::Rng &r, double v[9], double scale) {
  for (int i = 0; i < 3; ++i) v[i] = r.uniform(-scale, scale);
  for (;;) {
    for (int i = 3; i < 9; ++i) v[i] = r.uniform(-1, 1);
    gp_Vec n(v[3], v[4], v[5]), x(v[6], v[7], v[8]);
    if (n.Magnitude() > 0.1 && x.Magnitude() > 0.1 && n.CrossMagnitude(x) > 0.1 * n.Magnitude() * x.Magnitude()) break;
  }
}

// gp_Circ's radius check is compiled out of release OCCT (No_Exception), so a torus whose meridian crosses the
// axis at VMin or VMax gets a parallel circle of negative radius. The port keeps the check (it returns Err like a
// checked build); record those cases as errors.
static void check_negative_circles(const TopoDS_Shape &s) {
  for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) {
    double f, l;
    occ::handle<Geom_Curve> c = BRep_Tool::Curve(TopoDS::Edge(ex.Current()), f, l);
    occ::handle<Geom_Circle> ci = occ::down_cast<Geom_Circle>(c);
    if (!ci.IsNull() && ci->Radius() < 0) throw Standard_ConstructionError("negative radius");
  }
}

static oracle::Out out;
static int counter = 0;

// what: 0 solid, 1 shell, 2 lateral face
static void emit(const std::string &kind, const W &in, int what, const std::function<BRepPrimAPI_MakeOneAxis *()> &make) {
  std::string j = "{\"kind\":\"" + kind + "\",\"what\":" + std::to_string(what) + ",\"in\":" + in.arr();
  BRepPrimAPI_MakeOneAxis *m = nullptr;
  try {
    m = make();
    TopoDS_Shape s = what == 0 ? TopoDS_Shape(m->Solid()) : what == 1 ? TopoDS_Shape(m->Shell()) : TopoDS_Shape(m->Face());
    check_negative_circles(s);
    j += ",\"fp\":" + prim::fp(s);
    if (counter % 9 == 0) {
      std::string text = prim::brep_text(s);
      TopoDS_Shape rd = prim::brep_read(text);
      j += ",\"brep\":" + prim::jstr(text) + ",\"fpr\":" + prim::fp(rd);
    }
  } catch (Standard_Failure &) {
    j += ",\"err\":1";
  }
  delete m;
  ++counter;
  out.case_(j + "}");
}

static double angle_case(oracle::Rng &r, int k) {
  switch (k % 6) {
    case 0: return 2 * M_PI;
    case 1: return 2 * M_PI - 1e-13;  // within Precision::Angular of a full turn: no sides
    case 2: return 2 * M_PI - 1e-9;   // just a partial turn
    case 3: return r.uniform(0.01, M_PI);
    case 4: return r.uniform(M_PI, 2 * M_PI);
    default: return r.uniform(1e-6, 6.2);
  }
}

int main() {
  out.begin("prim_oneaxis");
  oracle::Rng r(0x0ae1);
  auto mag = [&](double lo, double hi) { return std::pow(10.0, r.uniform(std::log10(lo), std::log10(hi))); };

  // ---- cylinders
  for (int k = 0; k < 60; ++k) {
    double a[9];
    rand_ax2(r, a, k < 40 ? 100 : 1e4);
    double R = k == 0 ? 1e-6 : k == 1 ? 1e5 : mag(1e-3, 1e3), H = k == 2 ? 1e-7 : k == 3 ? -2 : mag(1e-3, 1e3);
    double ang = angle_case(r, k);
    int form = k % 4, what = (k / 4) % 3;
    W in; ax2_in(in, a); in.n(R); in.n(H); in.n(ang); in.i(form);
    emit("cylinder", in, what, [&]() -> BRepPrimAPI_MakeOneAxis * {
      switch (form) {
        case 0: return new BRepPrimAPI_MakeCylinder(R, H);
        case 1: return new BRepPrimAPI_MakeCylinder(R, H, ang);
        case 2: return new BRepPrimAPI_MakeCylinder(ax2_of(a), R, H);
        default: return new BRepPrimAPI_MakeCylinder(ax2_of(a), R, H, ang);
      }
    });
  }
  // ---- cones
  for (int k = 0; k < 80; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    double R1 = mag(1e-2, 1e2), R2 = mag(1e-2, 1e2), H = mag(1e-2, 1e2);
    int t = k % 8;
    if (t == 0) R1 = 0;
    if (t == 1) R2 = 0;
    if (t == 2) R2 = R1;               // two identic radii: throws
    if (t == 3) R1 = 5e-8;             // too small: throws
    if (t == 4) H = 1e-8;              // null height: throws
    if (t == 5) R2 = R1 * (1 + 1e-9);  // nearly identic
    double ang = angle_case(r, k / 8);
    int form = (k / 2) % 4, what = (k / 3) % 3;
    W in; ax2_in(in, a); in.n(R1); in.n(R2); in.n(H); in.n(ang); in.i(form);
    emit("cone", in, what, [&]() -> BRepPrimAPI_MakeOneAxis * {
      switch (form) {
        case 0: return new BRepPrimAPI_MakeCone(R1, R2, H);
        case 1: return new BRepPrimAPI_MakeCone(R1, R2, H, ang);
        case 2: return new BRepPrimAPI_MakeCone(ax2_of(a), R1, R2, H);
        default: return new BRepPrimAPI_MakeCone(ax2_of(a), R1, R2, H, ang);
      }
    });
  }
  // ---- spheres
  for (int k = 0; k < 120; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    double c[3] = {r.uniform(-50, 50), r.uniform(-50, 50), r.uniform(-50, 50)};
    double R = k == 0 ? 1e-6 : k == 1 ? 1e6 : mag(1e-2, 1e2);
    double a1 = r.uniform(-M_PI / 2, M_PI / 2), a2 = r.uniform(-M_PI / 2, M_PI / 2);
    if (a1 > a2) std::swap(a1, a2);
    int t = k % 6;
    if (t == 0) a1 = -M_PI / 2;                   // south pole kept
    if (t == 1) a2 = M_PI / 2;                    // north pole kept
    if (t == 2) { a1 = -M_PI / 2; a2 = M_PI / 2; } // both poles
    if (t == 3) std::swap(a1, a2);                // inverted latitudes
    if (t == 4) a2 = a1;                          // equal latitudes
    double ang = angle_case(r, k / 6);
    if (k % 13 == 7) ang = -ang;  // negative angle (MakeSphere(R, angle) flips the frame)
    int form = k % 11, what = (k / 5) % 3;
    W in; ax2_in(in, a); in.n(c[0]); in.n(c[1]); in.n(c[2]); in.n(R); in.n(a1); in.n(a2); in.n(ang); in.i(form);
    gp_Pnt C(c[0], c[1], c[2]);
    emit("sphere", in, what, [&]() -> BRepPrimAPI_MakeOneAxis * {
      switch (form) {
        case 0: return new BRepPrimAPI_MakeSphere(R);
        case 1: return new BRepPrimAPI_MakeSphere(R, ang);
        case 2: return new BRepPrimAPI_MakeSphere(R, a1, a2);
        case 3: return new BRepPrimAPI_MakeSphere(R, a1, a2, ang);
        case 4: return new BRepPrimAPI_MakeSphere(C, R);
        case 5: return new BRepPrimAPI_MakeSphere(C, R, ang);
        case 6: return new BRepPrimAPI_MakeSphere(C, R, a1, a2);
        case 7: return new BRepPrimAPI_MakeSphere(C, R, a1, a2, ang);
        case 8: return new BRepPrimAPI_MakeSphere(ax2_of(a), R);
        case 9: return new BRepPrimAPI_MakeSphere(ax2_of(a), R, ang);
        default: return new BRepPrimAPI_MakeSphere(ax2_of(a), R, a1, a2, ang);
      }
    });
  }
  // ---- tori
  for (int k = 0; k < 120; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    double R1 = mag(1e-1, 1e2), R2 = R1 * r.uniform(0.01, 0.99);
    int t = k % 7;
    if (t == 0) R2 = R1;          // minor = major
    if (t == 1) R2 = R1 * 1.5;    // minor > major (self-intersecting)
    double a1 = r.uniform(0, 2 * M_PI), a2 = r.uniform(0, 2 * M_PI);
    if (a1 > a2) std::swap(a1, a2);
    if (t == 2) { a1 = 0; a2 = 2 * M_PI; }
    if (t == 3) std::swap(a1, a2);
    if (t == 4) { a1 = -M_PI / 2; a2 = M_PI / 2; }
    double ang = angle_case(r, k / 7);
    int form = k % 8, what = (k / 3) % 3;
    W in; ax2_in(in, a); in.n(R1); in.n(R2); in.n(a1); in.n(a2); in.n(ang); in.i(form);
    emit("torus", in, what, [&]() -> BRepPrimAPI_MakeOneAxis * {
      switch (form) {
        case 0: return new BRepPrimAPI_MakeTorus(R1, R2);
        case 1: return new BRepPrimAPI_MakeTorus(R1, R2, ang);
        case 2: return new BRepPrimAPI_MakeTorus(R1, R2, a1, a2);
        case 3: return new BRepPrimAPI_MakeTorus(R1, R2, a1, a2, ang);
        case 4: return new BRepPrimAPI_MakeTorus(ax2_of(a), R1, R2);
        case 5: return new BRepPrimAPI_MakeTorus(ax2_of(a), R1, R2, ang);
        case 6: return new BRepPrimAPI_MakeTorus(ax2_of(a), R1, R2, a1, a2);
        default: return new BRepPrimAPI_MakeTorus(ax2_of(a), R1, R2, a1, a2, ang);
      }
    });
  }

  // ---- BRepPrimAPI_MakeRevolution of meridians in the XZ plane (the 2D meridian is their projection on it)
  for (int k = 0; k < 150; ++k) {
    double a[9];
    rand_ax2(r, a, 100);
    int t = k % 6;
    std::vector<double> cp;
    occ::handle<Geom_Curve> M;
    double s = (k % 13 == 5) ? 1e-3 : (k % 13 == 7) ? 1e3 : 10;
    switch (t) {
      case 0: {  // segment, sometimes from the axis, sometimes parallel or normal to it
        double px = (k % 4 == 0) ? 0 : s * r.uniform(0.1, 2), pz = s * r.uniform(-1, 1);
        double dx = r.uniform(-1, 1), dz = r.uniform(-1, 1);
        if (k % 5 == 1) dx = 0;
        if (k % 5 == 2) dz = 0;
        if (std::fabs(dx) + std::fabs(dz) < 0.1) dz = 1;
        double u1 = 0, u2 = s * r.uniform(0.2, 2);
        cp = {px, pz, dx, dz, u1, u2};
        M = new Geom_TrimmedCurve(new Geom_Line(gp_Ax1(gp_Pnt(px, 0, pz), gp_Dir(dx, 0, dz))), u1, u2);
        break;
      }
      case 1: {  // arc of circle, sometimes centred on the axis (a sphere zone)
        double cx = (k % 4 == 1) ? 0 : s * r.uniform(0.5, 2), cz = s * r.uniform(-1, 1), R = s * r.uniform(0.1, 0.5);
        double ny = (k % 3 == 0) ? -1 : 1;
        double u1 = r.uniform(-3, 3), u2 = u1 + r.uniform(0.3, 3);
        if (k % 4 == 1) { u1 = -M_PI / 2; u2 = M_PI / 2; }
        cp = {cx, cz, R, ny, u1, u2};
        M = new Geom_TrimmedCurve(new Geom_Circle(gp_Ax2(gp_Pnt(cx, 0, cz), gp_Dir(0, ny, 0), gp_Dir(1, 0, 0)), R), u1, u2);
        break;
      }
      case 2: {  // full circle away from the axis (a torus)
        double cx = s * r.uniform(1, 2), cz = s * r.uniform(-1, 1), R = s * r.uniform(0.1, 0.9);
        double ny = (k % 3 == 0) ? -1 : 1;
        cp = {cx, cz, R, ny};
        M = new Geom_Circle(gp_Ax2(gp_Pnt(cx, 0, cz), gp_Dir(0, ny, 0), gp_Dir(1, 0, 0)), R);
        break;
      }
      case 3: {  // B-spline
        TColgp_Array1OfPnt poles(1, 5);
        for (int i = 1; i <= 5; ++i) {
          double x = s * r.uniform(0.2, 2), z = s * (i + r.uniform(-0.3, 0.3));
          if (k % 4 == 3 && (i == 1 || i == 5)) x = 0;
          cp.push_back(x); cp.push_back(z);
          poles(i) = gp_Pnt(x, 0, z);
        }
        TColStd_Array1OfReal knots(1, 3);
        TColStd_Array1OfInteger mults(1, 3);
        knots(1) = 0; knots(2) = 0.4; knots(3) = 1;
        mults(1) = 4; mults(2) = 1; mults(3) = 4;
        M = new Geom_BSplineCurve(poles, knots, mults, 3);
        break;
      }
      case 4: {  // Bezier
        TColgp_Array1OfPnt poles(1, 4);
        for (int i = 1; i <= 4; ++i) {
          double x = s * r.uniform(0.2, 2), z = s * (i + r.uniform(-0.3, 0.3));
          cp.push_back(x); cp.push_back(z);
          poles(i) = gp_Pnt(x, 0, z);
        }
        M = new Geom_BezierCurve(poles);
        break;
      }
      default: {  // arc of ellipse
        double cx = s * r.uniform(1, 2), cz = s * r.uniform(-1, 1), A = s * r.uniform(0.3, 0.9), B = A * r.uniform(0.2, 1);
        double u1 = r.uniform(-3, 3), u2 = u1 + r.uniform(0.3, 6);
        cp = {cx, cz, A, B, u1, u2};
        M = new Geom_TrimmedCurve(new Geom_Ellipse(gp_Ax2(gp_Pnt(cx, 0, cz), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0)), A, B), u1, u2);
        break;
      }
    }
    int form = (k / 6) % 8;  // bit 0: axes, bit 1: VMin/VMax, bit 2: angle
    double f = M->FirstParameter(), l = M->LastParameter();
    double v1 = f + (l - f) * r.uniform(0, 0.4), v2 = f + (l - f) * r.uniform(0.6, 1);
    double ang = angle_case(r, k / 5);
    int what = (k / 2) % 3;
    W in; ax2_in(in, a); in.i(form); in.n(v1); in.n(v2); in.n(ang); in.i(t);
    for (double x : cp) in.n(x);
    emit("revolution", in, what, [&]() -> BRepPrimAPI_MakeOneAxis * {
      switch (form) {
        case 0: return new BRepPrimAPI_MakeRevolution(M);
        case 1: return new BRepPrimAPI_MakeRevolution(ax2_of(a), M);
        case 2: return new BRepPrimAPI_MakeRevolution(M, v1, v2);
        case 3: return new BRepPrimAPI_MakeRevolution(ax2_of(a), M, v1, v2);
        case 4: return new BRepPrimAPI_MakeRevolution(M, ang);
        case 5: return new BRepPrimAPI_MakeRevolution(ax2_of(a), M, ang);
        case 6: return new BRepPrimAPI_MakeRevolution(M, v1, v2, ang);
        default: return new BRepPrimAPI_MakeRevolution(ax2_of(a), M, v1, v2, ang);
      }
    });
  }
  out.end();
  return 0;
}
