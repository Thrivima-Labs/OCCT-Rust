// Oracle for ApproxInt_KnotTools, GeomInt_WLApprox, GeomInt::AdjustPeriodic, GeomLib_Check(2d)BSplineCurve.
#include "geomint_common.hxx"

#include <ApproxInt_KnotTools.hxx>
#include <Approx_ParametrizationType.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomInt.hxx>
#include <GeomInt_WLApprox.hxx>
#include <GeomLib_Check2dBSplineCurve.hxx>
#include <GeomLib_CheckBSplineCurve.hxx>
#include <IntPatch_Intersection.hxx>
#include <IntPatch_WLine.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <Standard_Failure.hxx>

using namespace gi;

static void emit_adjust_periodic(oracle::Out& out, Rng& rng) {
  for (int i = 0; i < 60; ++i) {
    double par_min = rng.uniform(-10.0, 5.0);
    double period = rng.uniform(0.5, 2.0 * M_PI);
    double par_max = par_min + rng.uniform(0.1, 2.0) * period;
    double par = rng.uniform(par_min - 3.0 * period, par_max + 3.0 * period);
    double eps = (i % 5 == 0) ? 0.0 : 1e-9;
    double new_par = 0.0, offset = 0.0;
    bool adj = GeomInt::AdjustPeriodic(par, par_min, par_max, period, new_par, offset, eps);
    out.case_("{\"op\":\"adjust_periodic\",\"par\":" + num(par) + ",\"pmin\":" + num(par_min) +
              ",\"pmax\":" + num(par_max) + ",\"per\":" + num(period) + ",\"eps\":" + num(eps) +
              ",\"adj\":" + (adj ? "true" : "false") + ",\"new_par\":" + num(new_par) +
              ",\"offset\":" + num(offset) + "}");
  }
}

static void emit_check_bspline(oracle::Out& out, Rng& rng) {
  for (int i = 0; i < 40; ++i) {
    int np = 4 + (int)(rng.next() % 5);
    int deg = 3;
    int nk = np - deg + 1;
    NCollection_Array1<gp_Pnt> poles(1, np);
    NCollection_Array1<double> knots(1, nk);
    NCollection_Array1<int> mults(1, nk);
    std::string ps = "[";
    for (int k = 1; k <= np; ++k) {
      gp_Pnt p;
      if (i % 3 == 0 && k == 2) {
        // Force reversed tangent at start.
        p = gp_Pnt(-1.0, 0.0, 0.0);
      } else if (i % 3 == 0 && k == 1) {
        p = gp_Pnt(0.0, 0.0, 0.0);
      } else if (i % 3 == 0 && k == 3) {
        p = gp_Pnt(2.0, 0.0, 0.0);
      } else if (i % 4 == 0 && k == np - 1) {
        p = gp_Pnt(np + 2.0, 0.0, 0.0);
      } else if (i % 4 == 0 && k == np) {
        p = gp_Pnt(np, 0.0, 0.0);
      } else {
        p = gp_Pnt(k + rng.uniform(-0.2, 0.2), rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5));
      }
      poles.SetValue(k, p);
      if (k > 1) ps += ",";
      ps += pnt(p);
    }
    ps += "]";
    std::vector<double> kv;
    std::vector<int> mv;
    for (int k = 1; k <= nk; ++k) {
      double v = (k - 1.0) / (nk - 1.0);
      int m = (k == 1 || k == nk) ? deg + 1 : 1;
      knots.SetValue(k, v);
      mults.SetValue(k, m);
      kv.push_back(v);
      mv.push_back(m);
    }
    occ::handle<Geom_BSplineCurve> bs = new Geom_BSplineCurve(poles, knots, mults, deg);
    double tol = 1e-7, atol = 1e-6;
    GeomLib_CheckBSplineCurve chk(bs, tol, atol);
    bool ff = false, fl = false;
    chk.NeedTangentFix(ff, fl);
    chk.FixTangent(true, true);
    out.case_("{\"op\":\"check_bspl3\",\"deg\":" + std::to_string(deg) + ",\"knots\":" + arr(kv) +
              ",\"mults\":" + iarr(mv) + ",\"poles\":" + ps + ",\"tol\":" + num(tol) + ",\"atol\":" + num(atol) +
              ",\"ff\":" + (ff ? "true" : "false") + ",\"fl\":" + (fl ? "true" : "false") +
              ",\"out\":" + dump_bspline3d(bs) + "}");
  }
  for (int i = 0; i < 40; ++i) {
    int np = 4 + (int)(rng.next() % 5);
    int deg = 3;
    int nk = np - deg + 1;
    NCollection_Array1<gp_Pnt2d> poles(1, np);
    NCollection_Array1<double> knots(1, nk);
    NCollection_Array1<int> mults(1, nk);
    std::string ps = "[";
    for (int k = 1; k <= np; ++k) {
      gp_Pnt2d p;
      if (i % 3 == 0 && k == 2) p = gp_Pnt2d(-1.0, 0.0);
      else if (i % 3 == 0 && k == 1) p = gp_Pnt2d(0.0, 0.0);
      else if (i % 3 == 0 && k == 3) p = gp_Pnt2d(2.0, 0.0);
      else p = gp_Pnt2d(k + rng.uniform(-0.2, 0.2), rng.uniform(-0.5, 0.5));
      poles.SetValue(k, p);
      if (k > 1) ps += ",";
      ps += pnt2(p);
    }
    ps += "]";
    std::vector<double> kv;
    std::vector<int> mv;
    for (int k = 1; k <= nk; ++k) {
      double v = (k - 1.0) / (nk - 1.0);
      int m = (k == 1 || k == nk) ? deg + 1 : 1;
      knots.SetValue(k, v);
      mults.SetValue(k, m);
      kv.push_back(v);
      mv.push_back(m);
    }
    occ::handle<Geom2d_BSplineCurve> bs = new Geom2d_BSplineCurve(poles, knots, mults, deg);
    double tol = 1e-7, atol = 1e-6;
    GeomLib_Check2dBSplineCurve chk(bs, tol, atol);
    bool ff = false, fl = false;
    chk.NeedTangentFix(ff, fl);
    chk.FixTangent(true, true);
    out.case_("{\"op\":\"check_bspl2\",\"deg\":" + std::to_string(deg) + ",\"knots\":" + arr(kv) +
              ",\"mults\":" + iarr(mv) + ",\"poles\":" + ps + ",\"tol\":" + num(tol) + ",\"atol\":" + num(atol) +
              ",\"ff\":" + (ff ? "true" : "false") + ",\"fl\":" + (fl ? "true" : "false") +
              ",\"out\":" + dump_bspline2d(bs) + "}");
  }
}

static void emit_wl_approx_direct(oracle::Out& out, Rng& rng) {
  // Synthetic smooth walking lines (no surfaces) covering both BSpl (<5 pts) and Bezier (>=5 pts) paths.
  Approx_ParametrizationType pars[] = {Approx_ChordLength, Approx_Centripetal, Approx_IsoParametric};
  for (int i = 0; i < 60; ++i) {
    int n;
    if (i < 15) n = 3 + (i % 3);        // 3, 4, 5
    else if (i < 45) n = 6 + (int)(rng.next() % 45);
    else n = 65 + (int)(rng.next() % 30);

    bool axyz = (i % 5 != 1);
    bool au1 = (i % 3 != 2);
    bool au2 = (i % 4 == 0);
    if (!axyz && !au1 && !au2) axyz = true;
    bool with_tang = (i % 2 == 0);
    Approx_ParametrizationType pt = pars[i % 3];
    double tol = std::pow(10.0, rng.uniform(-6.0, -3.0));
    int degmin = 4, degmax = 8;
    int nbiter = 0;
    int nbpntmax = 30;

    occ::handle<IntSurf_LineOn2S> lon = new IntSurf_LineOn2S();
    double freq = rng.uniform(0.5, 3.0);
    double ph = rng.uniform(0.0, 6.0);
    double amp = rng.uniform(0.2, 2.0);
    for (int k = 0; k < n; ++k) {
      double t = (double)k / (n - 1);
      double x = 3.0 * t + amp * std::sin(freq * t + ph);
      double y = 2.0 * t * t + amp * 0.5 * std::cos(freq * t);
      double z = amp * 0.3 * std::sin(2.0 * freq * t);
      double u1 = t * 2.0 + 0.1 * std::sin(t * 3.0);
      double v1 = t * 1.5 + 0.1 * std::cos(t * 2.5);
      double u2 = -t + 0.05 * std::sin(t * 4.0);
      double v2 = t * 0.8 + 0.05 * std::cos(t * 3.5);
      IntSurf_PntOn2S p;
      p.SetValue(gp_Pnt(x, y, z), u1, v1, u2, v2);
      lon->Add(p);
    }
    occ::handle<IntPatch_WLine> wl = new IntPatch_WLine(lon, false);
    Approx_ParametrizationType def_pt = ApproxInt_KnotTools::DefineParType(wl, 1, n, axyz, au1, au2);

    GeomInt_WLApprox app;
    app.SetParameters(tol, tol, degmin, degmax, nbiter, nbpntmax, with_tang, pt);
    std::string j = "{\"op\":\"wl_approx_line\",\"id\":" + std::to_string(i) + ",\"pts\":" + dump_wline(wl) +
                    ",\"axyz\":" + (axyz ? "true" : "false") + ",\"au1\":" + (au1 ? "true" : "false") +
                    ",\"au2\":" + (au2 ? "true" : "false") + ",\"tang\":" + (with_tang ? "true" : "false") +
                    ",\"pt\":" + std::to_string((int)pt) + ",\"tol\":" + num(tol) +
                    ",\"def_pt\":" + std::to_string((int)def_pt);
    try {
      app.Perform(wl, axyz, au1, au2, 1, n);
      bool done = app.IsDone();
      j += ",\"done\":" + std::string(done ? "true" : "false");
      if (done) {
        j += ",\"t3\":" + num(app.TolReached3d()) + ",\"t2\":" + num(app.TolReached2d()) +
             ",\"val\":" + dump_mbspc(app.Value(1));
      }
    } catch (const Standard_Failure&) {
      j += ",\"e\":1";
    }
    j += "}";
    out.case_(j);
  }
}

static void emit_wl_approx_surfs(oracle::Out& out, Rng& rng) {
  // Real surface-surface walking lines passed into GeomInt_WLApprox::Perform(S1, S2, WL, ...).
  // Covers ImpPrm (plane/cyl/sph/cone vs bezier/bspline) AND PrmPrm (bezier/bezier, bspline/bspline).
  for (int i = 0; i < 40; ++i) {
    SurfDesc s1, s2;
    if (i < 10) {
      // cyl/cyl (quadric/quadric walking line -> ImpPrmSvSurfaces path)
      s1 = make_cyl(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0 + rng.uniform(0.0, 1.0), true);
      double ox = rng.uniform(0.2, 1.2);
      s2 = make_cyl(gp_Ax3(gp_Pnt(ox, 0, 0), gp_Dir(0, 1, 0.2)), 1.0 + rng.uniform(0.0, 0.8), true);
    } else if (i < 22) {
      // plane/bezier (ImpPrmSvSurfaces path)
      s1 = make_plane(gp_Ax3(gp_Pnt(0, 0, rng.uniform(-0.3, 0.3)), gp_Dir(rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), 1.0)), true);
      s2 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false);
    } else if (i < 30) {
      // sphere/bspline (ImpPrmSvSurfaces path with non-plane quadric)
      s1 = make_sphere(gp_Ax3(gp_Pnt(rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), 0), gp_Dir(0, 0, 1)), 1.5 + rng.uniform(0.0, 0.8), true);
      s2 = make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.5, false);
    } else if (i < 35) {
      // bezier/bezier (PrmPrmSvSurfaces path!)
      s1 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false);
      s2 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, true);
    } else {
      // bspline/bspline (PrmPrmSvSurfaces path!)
      s1 = make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, false);
      s2 = make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, true);
    }
    occ::handle<GeomAdaptor_Surface> hs1 = new GeomAdaptor_Surface(s1.s);
    occ::handle<GeomAdaptor_Surface> hs2 = new GeomAdaptor_Surface(s2.s);
    occ::handle<Adaptor3d_TopolTool> d1 = new Adaptor3d_TopolTool(hs1);
    occ::handle<Adaptor3d_TopolTool> d2 = new Adaptor3d_TopolTool(hs2);
    IntPatch_Intersection inter;
    inter.SetTolerances(1e-7, 1e-7, 0.001, (i >= 35) ? 0.01 : 0.1);
    inter.Perform(hs1, d1, hs2, d2, 1e-7, 1e-7, true, false, true);
    if (!inter.IsDone()) continue;
    int emitted = 0;
    for (int li = 1; li <= inter.NbLines() && emitted < 1; ++li) {
      occ::handle<IntPatch_Line> l = inter.Line(li);
      if (l->ArcType() != IntPatch_Walking) continue;
      occ::handle<IntPatch_WLine> wl = occ::down_cast<IntPatch_WLine>(l);
      int n = wl->NbPnts();
      if (n < 2) continue;
      bool au1 = (i % 2 == 0) || (i >= 10 && i < 22);
      bool au2 = (i % 3 == 0);
      bool axyz = (i < 10 || i >= 22);
      if (!axyz && !au1 && !au2) axyz = true;
      Approx_ParametrizationType def_pt = ApproxInt_KnotTools::DefineParType(wl, 1, n, axyz, au1, au2);
      GeomInt_WLApprox app;
      app.SetParameters(1e-7, 1e-7, 4, 8, 0, 30, true, def_pt);
      std::string j = "{\"op\":\"wl_approx_surf\",\"id\":" + std::to_string(i) + ",\"li\":" + std::to_string(li) +
                      ",\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"pts\":" + dump_wline(wl) +
                      ",\"axyz\":" + (axyz ? "true" : "false") + ",\"au1\":" + (au1 ? "true" : "false") +
                      ",\"au2\":" + (au2 ? "true" : "false") + ",\"pt\":" + std::to_string((int)def_pt);
      try {
        app.Perform(hs1, hs2, wl, axyz, au1, au2, 1, n);
        bool done = app.IsDone();
        j += ",\"done\":" + std::string(done ? "true" : "false");
        if (done) {
          j += ",\"t3\":" + num(app.TolReached3d()) + ",\"t2\":" + num(app.TolReached2d()) +
               ",\"val\":" + dump_mbspc(app.Value(1));
        }
      } catch (const Standard_Failure&) {
        j += ",\"e\":1";
      }
      j += "}";
      out.case_(j);
      emitted++;
    }
  }
}

int main() {
  Rng rng(0x6E01A990ull);
  oracle::Out out;
  out.begin("geomint_approx");
  emit_adjust_periodic(out, rng);
  emit_check_bspline(out, rng);
  emit_wl_approx_direct(out, rng);
  emit_wl_approx_surfs(out, rng);
  out.end();
  return 0;
}
