// Approx_SameParameter oracle: edges whose 3D curve and pcurve disagree in parameter (affine, sine-warped and
// power reparametrisations, sometimes off the surface by up to 0.1), on planes, cylinders and cones and spheres
// and tori across the seam, B-spline surfaces (some C0), extrusions and revolutions; pcurves that are lines,
// circles, B-splines (some C0 / rational / trimmed), Beziers. Tolerances from 1e-7 to 1e-1. Form 0: the adaptor
// constructor with the edge's ranges; form 1: the Geom handle constructor (bounded curves only).
// Output: {"in": brep text, "tol", "form", "done", "sp" (IsSameParameter), "tr" (TolReached), "c2" (Curve2d)}
// or "x":1 when it threw.
#include "approx2_common.hxx"
#include <Approx_SameParameter.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAdaptor_Curve.hxx>

// Approx_SameParameter::IncreaseInitialNbSamples (C0 pcurves) compares the pcurve's C1 breaks with the 3D
// curve's range; when the ranges differ it can walk past the 23 initialised samples into an uninitialised stack
// array (undefined behaviour). This replays its index walk and says whether it would.
static bool readsPastSamples(const occ::handle<Geom2d_Curve> &c2d, double f, double l, double pf, double pl) {
  Geom2dAdaptor_Curve a(c2d, f, l);
  if (a.Continuity() >= GeomAbs_C1) return false;
  const int NS = 22;
  const double dmin = Precision::PConfusion();
  double pc2d[NS + 1];
  double d = (l - f) / NS, w = f;
  for (int i = 0; i < NS; ++i) { pc2d[i] = w; w += d; }
  pc2d[NS] = l;
  int NbInt = a.NbIntervals(GeomAbs_C1) + 1;
  NCollection_Array1<double> iv(1, NbInt);
  a.Intervals(iv, GeomAbs_C1);
  int inter = 1;
  while (inter <= NbInt && iv(inter) <= pf + dmin) inter++;
  while (NbInt > 0 && iv(NbInt) >= pl - dmin) NbInt--;
  int ii = 1;
  while (inter <= NbInt || (ii < NS && inter <= iv.Length())) {
    if (ii > NS) return true;
    if (iv(inter) < pc2d[ii]) {
      if (pc2d[ii] - iv(inter) <= dmin) { ii++; if (ii > NS) ii = NS; }
      inter++;
    } else ii++;
  }
  return false;
}

int main(int argc, char **argv) {
  int n = argc > 1 ? std::atoi(argv[1]) : 1100;
  oracle::Rng r(0xa2a5u);
  std::printf("{\"cases\":[\n");
  int written = 0;
  for (int c = 0; c < n; ++c) {
    int sk = (int)(r.next() % 8), pk = (int)(r.next() % 5);
    ax2::EdgeCase ec = ax2::edgeCase(r, sk, pk);
    if (!ec.ok) continue;
    static const double tols[] = {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1};
    double tol = tols[r.next() % 7];
    bool bounded = !ec.c2d->IsKind(STANDARD_TYPE(Geom2d_Line)) && !ec.c2d->IsKind(STANDARD_TYPE(Geom2d_Circle));
    int form = bounded && r.next() % 5 == 0 ? 1 : 0;
    ax2::Obj o;
    o.raw("in", ba::jstr(ec.brep)).f("tol", tol).i("form", form).ia("kind", {sk, pk, ec.phik}).f("noise", ec.noise);
    double pf = form == 0 ? ec.a : ec.c3d->FirstParameter(), pl = form == 0 ? ec.b : ec.c3d->LastParameter();
    double f2 = form == 0 ? ec.f : ec.c2d->FirstParameter(), l2 = form == 0 ? ec.l : ec.c2d->LastParameter();
    if (readsPastSamples(ec.c2d, f2, l2, pf, pl)) {
      o.i("ub", 1);
      std::printf("%s%s", written++ ? ",\n" : "", o.done().c_str());
      continue;
    }
    try {
      std::unique_ptr<Approx_SameParameter> sp;
      if (form == 0) {
        occ::handle<Adaptor3d_Curve> c3 = new GeomAdaptor_Curve(ec.c3d, ec.a, ec.b);
        occ::handle<Adaptor2d_Curve2d> c2 = new Geom2dAdaptor_Curve(ec.c2d, ec.f, ec.l);
        occ::handle<Adaptor3d_Surface> s = new GeomAdaptor_Surface(ec.S);
        sp.reset(new Approx_SameParameter(c3, c2, s, tol));
      } else {
        sp.reset(new Approx_SameParameter(ec.c3d, ec.c2d, ec.S, tol));
      }
      o.i("done", sp->IsDone()).i("sp", sp->IsSameParameter()).f("tr", sp->TolReached());
      ax2::putC2d(o, "c2", sp->Curve2d());
    } catch (const Standard_Failure &) {
      o.i("x", 1);
    }
    std::printf("%s%s", written++ ? ",\n" : "", o.done().c_str());
  }
  std::printf("\n]}\n");
  return 0;
}
