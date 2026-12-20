// Approx_CurveOnSurface oracle: the edge-on-face cases of approx2_common.hxx (pcurves on planes, seamed
// periodic surfaces, C0 B-spline surfaces, extrusions, revolutions), approximated on the whole pcurve range or a
// part of it, with tolerances 1e-7..1e-1, every continuity (C0..CN, G1, G2), max degree 1..14 and max segments
// 1..100, as 3D only (isoline fast path when the pcurve is an axis-parallel line or two-pole segment), 2D only or
// both. Output per case: "done", "hr" (HasResult), "e3", "eu", "ev" (max errors), "c3" (Curve3d), "c2" (Curve2d),
// or "x":1 when it threw.
#include "approx2_common.hxx"
#include <Approx_CurveOnSurface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAdaptor_Curve.hxx>

int main(int argc, char **argv) {
  int n = argc > 1 ? std::atoi(argv[1]) : 1200;
  oracle::Rng r(0xc05u);
  std::printf("{\"cases\":[\n");
  int written = 0;
  static const GeomAbs_Shape conts[] = {GeomAbs_C0, GeomAbs_G1, GeomAbs_C1, GeomAbs_G2, GeomAbs_C2, GeomAbs_C3, GeomAbs_CN};
  for (int c = 0; c < n; ++c) {
    int sk = (int)(r.next() % 8);
    int pk = r.next() % 3 == 0 ? (r.next() % 2 ? 0 : 3) : (int)(r.next() % 5);
    ax2::EdgeCase ec = ax2::edgeCase(r, sk, pk, false);
    if (!ec.ok) continue;
    static const double tols[] = {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1};
    double tol = tols[r.next() % 7];
    int ci = (int)(r.next() % 7);
    int maxdeg = r.next() % 6 == 0 ? 1 + (int)(r.next() % 4) : 5 + (int)(r.next() % 10);
    int maxseg = r.next() % 3 == 0 ? 1 + (int)(r.next() % 3) : 10 + (int)(r.next() % 91);
    if (r.next() % 5 == 0) { maxdeg = 5 + (int)(r.next() % 2); tol = 1e-7; }
    int mode = (int)(r.next() % 3);  // 0 both, 1 only3d, 2 only2d
    if (pk == 0 || pk == 3) mode = r.next() % 4 == 0 ? 0 : 1;
    double first = ec.f, last = ec.l;
    if (r.next() % 4 == 0) {
      double d = last - first;
      first += r.uniform(0, 0.4) * d;
      last -= r.uniform(0, 0.4) * d;
    }
    ax2::Obj o;
    o.raw("in", ba::jstr(ec.brep))
        .f("tol", tol)
        .ia("kind", {sk, pk, ec.phik})
        .ia("prm", {(int)conts[ci], maxdeg, maxseg, mode})
        .a("fl", {first, last});
    try {
      occ::handle<Adaptor2d_Curve2d> c2 = new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l);
      occ::handle<Adaptor3d_Surface> s = new GeomAdaptor_Surface(ec.S);
      Approx_CurveOnSurface a(c2, s, first, last, tol, conts[ci], maxdeg, maxseg, mode == 1, mode == 2);
      o.i("done", a.IsDone()).i("hr", a.HasResult()).f("e3", a.MaxError3d()).f("eu", a.MaxError2dU()).f("ev", a.MaxError2dV());
      ax2::putC3d(o, "c3", a.Curve3d());
      ax2::putC2d(o, "c2", a.Curve2d());
    } catch (const Standard_Failure &) {
      o.i("x", 1);
    }
    std::printf("%s%s", written++ ? ",\n" : "", o.done().c_str());
  }
  std::printf("\n]}\n");
  return 0;
}
