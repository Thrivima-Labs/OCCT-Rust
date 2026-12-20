// Benchmark for occt-geomfill against OCCT 8.0.2 (pair: crates/occt-geomfill/examples/bench.rs).
// Same splitmix64 inputs (seed 0x9f11), best of 5 runs; prints "<op> <ns/op> <checksum>".
#include "oracle.hxx"

#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Line.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomFill_CorrectedFrenet.hxx>
#include <GeomFill_CurveAndTrihedron.hxx>
#include <GeomFill_Coons.hxx>
#include <GeomFill_Fixed.hxx>
#include <GeomFill_Frenet.hxx>
#include <GeomFill_NSections.hxx>
#include <GeomFill_Sweep.hxx>
#include <GeomFill_UniformSection.hxx>
#include <Law_BSpline.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

static const int N = 32;
static volatile double sink;

template <class F> static void bench(const char* name, int reps, const F& f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int r = 0; r < reps; ++r)
      for (int i = 0; i < N; ++i) s += f(i);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double(reps) * N);
    if (ns < best) best = ns;
    sum = s;
  }
  sink = sum;
  std::printf("%-24s %11.0f  %.17e\n", name, best, sum);
}

static occ::handle<Geom_BSplineCurve> makeHelix(oracle::Rng& r, int npts) {
  int deg = 3, nk = npts - deg + 1;
  NCollection_Array1<double> k(1, nk);
  NCollection_Array1<int> m(1, nk);
  for (int i = 1; i <= nk; ++i) k(i) = (double)(i - 1) / (nk - 1) * 4.0;
  m(1) = deg + 1; m(nk) = deg + 1;
  for (int i = 2; i < nk; ++i) m(i) = 1;
  NCollection_Array1<gp_Pnt> p(1, npts);
  for (int i = 1; i <= npts; ++i) {
    double t = (double)(i - 1) / (npts - 1) * 4.0;
    p(i) = gp_Pnt(2.5 * std::cos(t), 2.5 * std::sin(t), 0.8 * t + r.uniform(-0.1, 0.1));
  }
  return new Geom_BSplineCurve(p, k, m, deg, false);
}

int main() {
  oracle::Rng r(0x9f11ULL);

  // Law_BSpline inputs
  NCollection_Array1<double> lp(1, 8);
  NCollection_Array1<double> lk(1, 6);
  NCollection_Array1<int> lm(1, 6);
  for (int i = 1; i <= 8; ++i) lp(i) = r.uniform(-2.0, 2.0);
  for (int i = 1; i <= 6; ++i) lk(i) = (double)(i - 1) / 5.0;
  lm(1) = 4; lm(6) = 4;
  for (int i = 2; i < 6; ++i) lm(i) = 1;
  occ::handle<Law_BSpline> law = new Law_BSpline(lp, lk, lm, 3, false);

  std::vector<double> us(N);
  for (int i = 0; i < N; ++i) us[i] = r.uniform(0.05, 0.95);

  // Spine curves
  std::vector<occ::handle<GeomAdaptor_Curve>> spines(N);
  std::vector<occ::handle<GeomFill_Frenet>> frenets(N);
  std::vector<occ::handle<GeomFill_CorrectedFrenet>> cfrenets(N);
  for (int i = 0; i < N; ++i) {
    auto bs = makeHelix(r, 8);
    spines[i] = new GeomAdaptor_Curve(bs);
    frenets[i] = new GeomFill_Frenet();
    frenets[i]->SetCurve(spines[i]);
    cfrenets[i] = new GeomFill_CorrectedFrenet(false);
    cfrenets[i]->SetCurve(spines[i]);
  }
  std::vector<double> ts(N);
  for (int i = 0; i < N; ++i) ts[i] = r.uniform(0.2, 3.8);

  // Filling Coons poles
  std::vector<NCollection_Array1<gp_Pnt>> b1(N), b2(N), b3(N), b4(N);
  for (int i = 0; i < N; ++i) {
    b1[i] = NCollection_Array1<gp_Pnt>(1, 4);
    b2[i] = NCollection_Array1<gp_Pnt>(1, 4);
    b3[i] = NCollection_Array1<gp_Pnt>(1, 4);
    b4[i] = NCollection_Array1<gp_Pnt>(1, 4);
    for (int k = 1; k <= 4; ++k) {
      double s = (double)(k - 1) / 3.0;
      double z = r.uniform(-0.3, 0.3);
      b1[i](k) = gp_Pnt(s, 0.0, z * s * (1.0 - s));
      b2[i](k) = gp_Pnt(1.0, s, z * s * (1.0 - s));
      b3[i](k) = gp_Pnt(s, 1.0, -z * s * (1.0 - s));
      b4[i](k) = gp_Pnt(0.0, s, -z * s * (1.0 - s));
    }
  }

  // NSections
  NCollection_Sequence<occ::handle<Geom_Curve>> nseq;
  NCollection_Sequence<double> npar;
  for (int k = 0; k < 3; ++k) {
    int np = 5, deg = 3, nk = np - deg + 1;
    NCollection_Array1<double> kn(1, nk);
    NCollection_Array1<int> mu(1, nk);
    for (int i = 1; i <= nk; ++i) kn(i) = (double)(i - 1) / (nk - 1);
    mu(1) = 4; mu(nk) = 4;
    for (int i = 2; i < nk; ++i) mu(i) = 1;
    NCollection_Array1<gp_Pnt> po(1, np);
    for (int i = 1; i <= np; ++i) {
      double a = (double)(i - 1) / (np - 1) * M_PI;
      po(i) = gp_Pnt((1.0 + 0.3 * k) * std::cos(a), (1.0 + 0.3 * k) * std::sin(a), k * 1.5);
    }
    nseq.Append(new Geom_BSplineCurve(po, kn, mu, deg, false));
    npar.Append((double)k / 2.0);
  }
  GeomFill_NSections nsec(nseq, npar, 0.0, 1.0, 0.0, 1.0);
  NCollection_Array1<gp_Pnt> sp(1, 5);
  NCollection_Array1<gp_Vec> sdp(1, 5), sd2p(1, 5);
  NCollection_Array1<double> sw(1, 5), sdw(1, 5), sd2w(1, 5);

  bench("law_bspline_d2", 2000, [&](int i) {
    double v = 0, d1 = 0, d2 = 0;
    law->D2(us[i], v, d1, d2);
    return v + d1 + d2;
  });

  bench("filling_coons", 200, [&](int i) {
    GeomFill_Coons fill(b1[i], b2[i], b3[i], b4[i]);
    NCollection_Array2<gp_Pnt> pp(1, fill.NbUPoles(), 1, fill.NbVPoles());
    fill.Poles(pp);
    return pp(1, 1).Z() + pp(2, 2).Z() + pp(3, 3).Z();
  });

  bench("frenet_d2", 500, [&](int i) {
    gp_Vec T, DT, D2T, Nv, DN, D2N, B, DB, D2B;
    frenets[i]->D2(ts[i], T, DT, D2T, Nv, DN, D2N, B, DB, D2B);
    return T.X() + DT.Y() + D2T.Z() + Nv.X() + D2N.Y() + D2B.Z();
  });

  bench("corr_frenet_d2", 500, [&](int i) {
    gp_Vec T, DT, D2T, Nv, DN, D2N, B, DB, D2B;
    cfrenets[i]->D2(ts[i], T, DT, D2T, Nv, DN, D2N, B, DB, D2B);
    return T.X() + DT.Y() + D2T.Z() + Nv.X() + D2N.Y() + D2B.Z();
  });

  bench("nsections_d2", 500, [&](int i) {
    double v = us[i];
    nsec.D2(v, sp, sdp, sd2p, sw, sdw, sd2w);
    return sp(3).X() + sdp(3).Y() + sd2p(3).Z();
  });

  bench("sweep_kpart_cyl", 200, [&](int i) {
    occ::handle<Geom_Line> lin = new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    occ::handle<GeomAdaptor_Curve> ac = new GeomAdaptor_Curve(lin, 0.0, 5.0);
    occ::handle<GeomFill_Fixed> tri = new GeomFill_Fixed(gp_Vec(0, 0, 1), gp_Vec(1, 0, 0));
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(ac);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.0 + 0.05 * i);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(circ, 0.0, 5.0);
    GeomFill_Sweep sweep(loc, true);
    sweep.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    gp_Pnt p = sweep.Surface()->Value(1.0, 2.5);
    return p.X() + p.Y() + p.Z();
  });

  bench("sweep_all_frenet", 2, [&](int i) {
    occ::handle<GeomFill_Frenet> tri = new GeomFill_Frenet();
    occ::handle<GeomFill_CurveAndTrihedron> loc = new GeomFill_CurveAndTrihedron(tri);
    loc->SetCurve(spines[i]);
    occ::handle<Geom_Circle> circ = new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.5);
    occ::handle<GeomFill_UniformSection> sec = new GeomFill_UniformSection(circ, 0.0, 4.0);
    GeomFill_Sweep sweep(loc, false);
    sweep.SetTolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
    sweep.Build(sec, GeomFill_Location, GeomAbs_C2, 11, 20);
    gp_Pnt p = sweep.Surface()->Value(1.0, 2.0);
    return p.X() + p.Y() + p.Z();
  });

  return 0;
}
