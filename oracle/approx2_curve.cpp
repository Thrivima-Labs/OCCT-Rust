// Approx_Curve3d / Approx_Curve2d oracle on the curves of the edge-on-face cases (approx2_common.hxx): the 3D
// B-spline on its edge range (sometimes with an extra C0 knot), the pcurve on its surface as an
// Adaptor3d_CurveOnSurface, and the pcurve itself (2D, on its range or a part of it). Tolerances 1e-9..1e-1,
// continuity C0..CN (G1, G2, C3 and CN throw in AdvApprox), max degree 1..20, max segments 0..100.
// Output: "c" (curve), "done", "hr", errors, the B-spline, or "x":1.
#include "approx2_common.hxx"
#include <Approx_Curve3d.hxx>
#include <Approx_Curve2d.hxx>
#include <Adaptor3d_CurveOnSurface.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAdaptor_Curve.hxx>

int main(int argc, char **argv) {
  int n = argc > 1 ? std::atoi(argv[1]) : 1200;
  oracle::Rng r(0xc3du);
  std::printf("{\"cases\":[\n");
  int written = 0;
  static const GeomAbs_Shape conts[] = {GeomAbs_C0, GeomAbs_G1, GeomAbs_C1, GeomAbs_G2, GeomAbs_C2, GeomAbs_C3, GeomAbs_CN};
  for (int c = 0; c < n; ++c) {
    int sk = (int)(r.next() % 8), pk = (int)(r.next() % 5);
    ax2::EdgeCase ec = ax2::edgeCase(r, sk, pk, true);
    if (!ec.ok) continue;
    int kind = (int)(r.next() % 3);
    double tol = std::pow(10.0, r.uniform(-9, -1));
    static const int rare[] = {1, 3, 5, 6}, common[] = {0, 2, 4};
    int ci = r.next() % 10 == 0 ? rare[r.next() % 4] : common[r.next() % 3];
    int maxdeg = r.next() % 5 == 0 ? 1 + (int)(r.next() % 20) : 5 + (int)(r.next() % 10);
    int maxseg = r.next() % 4 == 0 ? (int)(r.next() % 4) : 5 + (int)(r.next() % 96);
    double first = ec.f, last = ec.l;
    if (kind == 2 && r.next() % 3 == 0) { double d = last - first; first += r.uniform(0, 0.3) * d; last -= r.uniform(0, 0.3) * d; }
    double tolv = std::pow(10.0, r.uniform(-9, -1));
    ax2::Obj o;
    o.raw("in", ba::jstr(ec.brep)).ia("prm", {kind, (int)conts[ci], maxdeg, maxseg}).a("t", {tol, tolv}).a("fl", {first, last});
    try {
      if (kind == 2) {
        occ::handle<Adaptor2d_Curve2d> c2 = new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l);
        Approx_Curve2d a(c2, first, last, tol, tolv, conts[ci], maxdeg, maxseg);
        o.i("done", a.IsDone()).i("hr", a.HasResult()).f("eu", a.MaxError2dU()).f("ev", a.MaxError2dV());
        ax2::putC2d(o, "c2", a.Curve());
      } else {
        occ::handle<Adaptor3d_Curve> c3;
        if (kind == 0) c3 = new GeomAdaptor_Curve(ec.c3d, ec.a, ec.b);
        else {
          occ::handle<Adaptor2d_Curve2d> c2 = new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l);
          occ::handle<Adaptor3d_Surface> s = new GeomAdaptor_Surface(ec.S);
          c3 = new Adaptor3d_CurveOnSurface(c2, s);
        }
        Approx_Curve3d a(c3, tol, conts[ci], maxseg, maxdeg);
        o.i("done", a.IsDone()).i("hr", a.HasResult()).f("e3", a.MaxError());
        ax2::putC3d(o, "c3", a.Curve());
      }
    } catch (const Standard_Failure &) {
      o.i("x", 1);
    }
    std::printf("%s%s", written++ ? ",\n" : "", o.done().c_str());
  }
  std::printf("\n]}\n");
  return 0;
}
