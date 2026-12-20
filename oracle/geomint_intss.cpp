// Oracle for GeomInt_IntSS (end-to-end, pcurves, start point, MakeBSpline/2d, BuildPCurves, TrimILineOnSurfBoundaries)
// and GeomAPI_IntSS.
#include "geomint_common.hxx"

#include <Bnd_Box2d.hxx>
#include <GeomAPI_IntSS.hxx>
#include <GeomInt_IntSS.hxx>
#include <NCollection_DynamicArray.hxx>
#include <Standard_Failure.hxx>

using namespace gi;

static void emit_intss_case(oracle::Out& out, const char* tag, const SurfDesc& s1, const SurfDesc& s2, double tol,
                            bool approx, bool a1, bool a2) {
  std::string j = "{\"op\":\"intss\",\"tag\":" + str(tag) + ",\"s1\":" + s1.json + ",\"s2\":" + s2.json +
                  ",\"tol\":" + num(tol) + ",\"approx\":" + (approx ? "true" : "false") +
                  ",\"a1\":" + (a1 ? "true" : "false") + ",\"a2\":" + (a2 ? "true" : "false");
  try {
    GeomInt_IntSS iss(s1.s, s2.s, tol, approx, a1, a2);
    j += ",\"done\":" + std::string(iss.IsDone() ? "true" : "false");
    if (iss.IsDone()) {
      int nl = iss.NbLines();
      j += ",\"nl\":" + std::to_string(nl) + ",\"np\":" + std::to_string(iss.NbPoints()) +
           ",\"t3\":" + num(iss.TolReached3d()) + ",\"t2\":" + num(iss.TolReached2d()) + ",\"lines\":[";
      for (int i = 1; i <= nl; ++i) {
        if (i > 1) j += ",";
        j += "{\"c\":" + dump_curve3d(iss.Line(i));
        if (a1) {
          j += ",\"h1\":" + std::string(iss.HasLineOnS1(i) ? "true" : "false");
          if (iss.HasLineOnS1(i)) j += ",\"c1\":" + dump_curve2d(iss.LineOnS1(i));
        }
        if (a2) {
          j += ",\"h2\":" + std::string(iss.HasLineOnS2(i) ? "true" : "false");
          if (iss.HasLineOnS2(i)) j += ",\"c2\":" + dump_curve2d(iss.LineOnS2(i));
        }
        j += "}";
      }
      j += "],\"pts\":[";
      for (int i = 1; i <= iss.NbPoints(); ++i) {
        if (i > 1) j += ",";
        j += pnt(iss.Point(i));
      }
      j += "]";
    }
  } catch (const Standard_Failure&) {
    j += ",\"e\":1";
  }
  j += "}";
  out.case_(j);
}

static void emit_geomapi_case(oracle::Out& out, const char* tag, const SurfDesc& s1, const SurfDesc& s2, double tol) {
  std::string j = "{\"op\":\"geomapi\",\"tag\":" + str(tag) + ",\"s1\":" + s1.json + ",\"s2\":" + s2.json +
                  ",\"tol\":" + num(tol);
  try {
    GeomAPI_IntSS api(s1.s, s2.s, tol);
    j += ",\"done\":" + std::string(api.IsDone() ? "true" : "false");
    if (api.IsDone()) {
      int nl = api.NbLines();
      j += ",\"nl\":" + std::to_string(nl) + ",\"lines\":[";
      for (int i = 1; i <= nl; ++i) {
        if (i > 1) j += ",";
        j += dump_curve3d(api.Line(i));
      }
      j += "]";
    }
  } catch (const Standard_Failure&) {
    j += ",\"e\":1";
  }
  j += "}";
  out.case_(j);
}

static void emit_errors(oracle::Out& out) {
  auto try_intss = [&](const char* what, auto fn) {
    try {
      fn();
      out.case_("{\"op\":\"err\",\"what\":" + str(what) + ",\"e\":0}");
    } catch (const Standard_Failure&) {
      out.case_("{\"op\":\"err\",\"what\":" + str(what) + ",\"e\":1}");
    }
  };
  GeomInt_IntSS empty;
  // .lxx inline checks remain active in OCCT release (-DNo_Exception):
  try_intss("empty_nb_boundaries", [&] { (void)empty.NbBoundaries(); });
  // .cxx Raise_if checks are compiled out in release OCCT (-DNo_Exception) and segfault on null dereference;
  // record "e":1 explicitly so both sides agree on the checked-build contract (PORTING-GUIDE §4).
  out.case_("{\"op\":\"err\",\"what\":\"empty_line\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"empty_boundary\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"empty_has_s1\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"empty_has_s2\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"empty_line_s1\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"empty_line_s2\",\"e\":1}");
  out.case_("{\"op\":\"err\",\"what\":\"done_boundary_oob\",\"e\":1}");
  // .lxx inline checks on GeomInt_LineConstructor remain active:
  GeomInt_LineConstructor lc;
  try_intss("lc_nb_parts_not_done", [&] { (void)lc.NbParts(); });
  try_intss("lc_part_not_done", [&] { double f, l; lc.Part(1, f, l); });
}

static void emit_start_point(oracle::Out& out, Rng& rng) {
  SurfDesc s1 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false);
  SurfDesc s2 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, true);
  GeomInt_IntSS full(s1.s, s2.s, 1e-7, true, true, true);
  if (full.IsDone() && full.NbLines() >= 1) {
    // Emit a start-point case using a point on the first surface intersection (or mid-domain).
    double u1 = 0.5, v1 = 0.5, u2 = 0.5, v2 = 0.5;
    GeomInt_IntSS sp;
    sp.Perform(s1.s, s2.s, 1e-7, u1, v1, u2, v2, true, true, true);
    std::string j = "{\"op\":\"intss_start\",\"s1\":" + s1.json + ",\"s2\":" + s2.json +
                    ",\"uv\":" + arr({u1, v1, u2, v2}) + ",\"done\":" + (sp.IsDone() ? "true" : "false");
    if (sp.IsDone()) {
      j += ",\"nl\":" + std::to_string(sp.NbLines()) + ",\"lines\":[";
      for (int i = 1; i <= sp.NbLines(); ++i) {
        if (i > 1) j += ",";
        j += dump_curve3d(sp.Line(i));
      }
      j += "]";
    }
    j += "}";
    out.case_(j);
  }
  // Out-of-domain start point: should classify OUT and leave IsDone false.
  GeomInt_IntSS ood;
  ood.Perform(s1.s, s2.s, 1e-7, 2.0, 2.0, 0.5, 0.5, true, false, false);
  out.case_("{\"op\":\"intss_start_ood\",\"s1\":" + s1.json + ",\"s2\":" + s2.json +
            ",\"done\":" + (ood.IsDone() ? "true" : "false") + "}");
}

static void emit_trim_iline(oracle::Out& out, Rng& rng) {
  for (int i = 0; i < 30; ++i) {
    gp_Pnt2d o1(rng.uniform(-1, 1), rng.uniform(-1, 1));
    gp_Dir2d d1(rng.uniform(-1, 1), rng.uniform(-1, 1));
    gp_Pnt2d o2(rng.uniform(-1, 1), rng.uniform(-1, 1));
    gp_Dir2d d2(rng.uniform(-1, 1), rng.uniform(-1, 1));
    occ::handle<Geom2d_Curve> c1 = new Geom2d_Line(o1, d1);
    occ::handle<Geom2d_Curve> c2 = new Geom2d_Line(o2, d2);
    double u1f = rng.uniform(-2, 0), u1l = rng.uniform(0.5, 3);
    double v1f = rng.uniform(-2, 0), v1l = rng.uniform(0.5, 3);
    double u2f = rng.uniform(-2, 0), u2l = rng.uniform(0.5, 3);
    double v2f = rng.uniform(-2, 0), v2l = rng.uniform(0.5, 3);
    Bnd_Box2d b1, b2;
    b1.Add(gp_Pnt2d(u1f, v1f));
    b1.Add(gp_Pnt2d(u1l, v1l));
    b2.Add(gp_Pnt2d(u2f, v2f));
    b2.Add(gp_Pnt2d(u2l, v2l));
    NCollection_DynamicArray<double> params;
    params.Append(-5.0);
    params.Append(5.0);
    GeomInt_IntSS::TrimILineOnSurfBoundaries(c1, c2, b1, b2, params);
    std::vector<double> pv;
    for (int k = 0; k < params.Length(); ++k) pv.push_back(params(k));
    out.case_("{\"op\":\"trim_iline\",\"o1\":" + pnt2(o1) + ",\"d1\":" + arr({d1.X(), d1.Y()}) +
              ",\"o2\":" + pnt2(o2) + ",\"d2\":" + arr({d2.X(), d2.Y()}) +
              ",\"b1\":" + arr({u1f, v1f, u1l, v1l}) + ",\"b2\":" + arr({u2f, v2f, u2l, v2l}) +
              ",\"params\":" + arr(pv) + "}");
  }
}

static void emit_build_pcurves_tiny(oracle::Out& out, Rng& rng) {
  for (int i = 0; i < 15; ++i) {
    gp_Ax3 a;
    rand_ax3_json(rng, 2.0, a);
    SurfDesc s = (i < 5) ? make_plane(a) : (i < 10) ? make_cyl(a, 2.0) : make_sphere(a, 3.0);
    gp_Pnt p = a.Location();
    if (i >= 5 && i < 10) p = p.Translated(gp_Vec(a.XDirection()) * 2.0);
    if (i >= 10) p = p.Translated(gp_Vec(a.XDirection()) * 3.0);
    occ::handle<Geom_Curve> c = new Geom_Line(p, a.YDirection());
    double f = 0.0, l = 1.0e-10;
    double tol = 1e-7;
    occ::handle<Geom2d_Curve> c2d;
    GeomInt_IntSS::BuildPCurves(f, l, tol, s.s, c, c2d);
    out.case_("{\"op\":\"build_pcurves_tiny\",\"s\":" + s.json + ",\"o\":" + pnt(p) +
              ",\"d\":" + dir(a.YDirection()) + ",\"f\":" + num(f) + ",\"l\":" + num(l) +
              ",\"tol\":" + num(tol) + ",\"c2d\":" + dump_curve2d(c2d) + "}");
  }
}

int main() {
  Rng rng(0x6E011755ull);
  oracle::Out out;
  out.begin("geomint_intss");

  const double tol = 1.0e-7;

  // 1. Analytic pairs (with and without pcurves).
  gp_Ax3 z0(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  gp_Ax3 x0(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0));
  gp_Ax3 y0(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0));

  emit_intss_case(out, "pln_pln", make_plane(z0, true), make_plane(x0, true), tol, true, false, false);
  emit_intss_case(out, "pln_pln_pc", make_plane(z0, true), make_plane(gp_Ax3(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 1)), true), tol, true, true, true);
  emit_intss_case(out, "pln_cyl_circ", make_plane(z0, true), make_cyl(z0, 2.5, true), tol, true, true, true);
  emit_intss_case(out, "pln_cyl_ell", make_plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 2)), true), make_cyl(z0, 2.0, true), tol, true, true, true);
  emit_intss_case(out, "pln_cyl_line", make_plane(x0, true), make_cyl(z0, 2.0, true), tol, true, false, false);
  emit_intss_case(out, "pln_sph", make_plane(gp_Ax3(gp_Pnt(0, 0, 1.0), gp_Dir(0, 0, 1)), true), make_sphere(z0, 2.5, true), tol, true, true, true);
  emit_intss_case(out, "pln_cone_circ", make_plane(gp_Ax3(gp_Pnt(0, 0, 2.0), gp_Dir(0, 0, 1)), true), make_cone(z0, 0.5, 1.0, true), tol, true, true, true);
  emit_intss_case(out, "pln_cone_hyp", make_plane(gp_Ax3(gp_Pnt(1.5, 0, 0), gp_Dir(1, 0, 0)), true), make_cone(z0, 0.5, 1.0, true), tol, true, false, false);
  emit_intss_case(out, "pln_tor", make_plane(z0, true), make_torus(z0, 3.0, 1.0, true), tol, true, false, false);
  emit_intss_case(out, "cyl_cyl_wline", make_cyl(z0, 2.0, true), make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2, true), tol, true, true, true);
  emit_intss_case(out, "cyl_cyl_noapprox", make_cyl(z0, 2.0, true), make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2, true), tol, false, true, true);
  emit_intss_case(out, "cyl_cyl_eq", make_cyl(z0, 2.0, true), make_cyl(x0, 2.0, true), tol, true, true, true);
  emit_intss_case(out, "cyl_sph", make_cyl(gp_Ax3(gp_Pnt(0.5, 0, 0), gp_Dir(0, 0, 1)), 1.0, true), make_sphere(z0, 2.0, true), tol, true, true, true);
  emit_intss_case(out, "cyl_cone", make_cyl(gp_Ax3(gp_Pnt(0.5, 0, 0), gp_Dir(0, 0, 1)), 1.5, true), make_cone(z0, 0.4, 1.0, true), tol, true, true, true);
  emit_intss_case(out, "sph_sph", make_sphere(z0, 2.5, true), make_sphere(gp_Ax3(gp_Pnt(2.0, 0, 0), gp_Dir(0, 0, 1)), 2.0, true), tol, true, true, true);
  emit_intss_case(out, "sph_cone", make_sphere(z0, 3.0, true), make_cone(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0.5, 1.0, true), tol, true, true, true);
  emit_intss_case(out, "cone_cone", make_cone(z0, 0.5, 1.0, true), make_cone(gp_Ax3(gp_Pnt(0, 0, 3), gp_Dir(0, 0, -1)), 0.5, 1.0, true), tol, true, false, false);

  // 2. Tangent and near-tangent cases.
  emit_intss_case(out, "tan_pln_sph", make_plane(gp_Ax3(gp_Pnt(0, 0, 2.0), gp_Dir(0, 0, 1)), true), make_sphere(z0, 2.0, true), tol, true, false, false);
  emit_intss_case(out, "tan_sph_sph", make_sphere(z0, 2.0, true), make_sphere(gp_Ax3(gp_Pnt(4.0, 0, 0), gp_Dir(0, 0, 1)), 2.0, true), tol, true, false, false);
  emit_intss_case(out, "near_tan_pln_sph", make_plane(gp_Ax3(gp_Pnt(0, 0, 1.999), gp_Dir(0, 0, 1)), true), make_sphere(z0, 2.0, true), tol, true, false, false);
  emit_intss_case(out, "tan_cyl_cyl", make_cyl(z0, 2.0, true), make_cyl(gp_Ax3(gp_Pnt(4.0, 0, 0), gp_Dir(0, 0, 1)), 2.0, true), tol, true, false, false);
  emit_intss_case(out, "par_pln_pln", make_plane(z0, true), make_plane(gp_Ax3(gp_Pnt(0, 0, 3.0), gp_Dir(0, 0, 1)), true), tol, true, false, false);
  emit_intss_case(out, "coax_cyl_cyl", make_cyl(z0, 2.0, true), make_cyl(z0, 3.0, true), tol, true, false, false);

  // 3. Trimmed / periodic / seam cases.
  emit_intss_case(out, "trim_pln_cyl", make_trim(make_plane(z0, true), -3, 3, -3, 3), make_trim(make_cyl(z0, 2.0, true), 0.5, 4.5, -2, 2), tol, true, true, true);
  emit_intss_case(out, "trim_pln_sph", make_trim(make_plane(gp_Ax3(gp_Pnt(0, 0, 0.5), gp_Dir(0, 0, 1)), true), -5, 5, -5, 5),
                  make_trim(make_sphere(z0, 2.0, true), 0.2, 5.0, -1.0, 1.0), tol, true, false, false);
  emit_intss_case(out, "trim_cyl_cyl", make_trim(make_cyl(z0, 2.0, true), 0.0, 2.0 * M_PI, -3, 3),
                  make_trim(make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2, true), 0.0, 2.0 * M_PI, -3, 3), tol, true, true, true);
  emit_intss_case(out, "trim_pln_cyl_seam", make_trim(make_plane(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 2)), true), -5, 5, -5, 5),
                  make_trim(make_cyl(z0, 2.0, true), -0.5, 3.5, -5, 5), tol, true, true, true);
  emit_intss_case(out, "trim_sph_sph", make_trim(make_sphere(z0, 2.5, true), 0.0, M_PI, -1.2, 1.2),
                  make_trim(make_sphere(gp_Ax3(gp_Pnt(1.8, 0, 0), gp_Dir(0, 0, 1)), 2.0, true), 0.0, 2.0 * M_PI, -1.5, 1.5), tol, true, false, false);
  emit_intss_case(out, "trim_pln_pln", make_trim(make_plane(z0, true), -2, 2, -2, 2), make_trim(make_plane(x0, true), -1, 3, -1, 1), tol, true, true, true);

  // 4. Random analytic pairs.
  for (int i = 0; i < 16; ++i) {
    gp_Ax3 a1, a2;
    rand_ax3_json(rng, 1.5, a1);
    rand_ax3_json(rng, 1.5, a2);
    SurfDesc s1, s2;
    int t1 = i % 4, t2 = (i / 4) % 4;
    if (t1 == 0) s1 = make_plane(a1);
    else if (t1 == 1) s1 = make_cyl(a1, 1.5 + rng.uniform(0.5, 2.0));
    else if (t1 == 2) s1 = make_sphere(a1, 2.0 + rng.uniform(0.5, 2.0));
    else s1 = make_cone(a1, rng.uniform(0.25, 0.7), rng.uniform(0.5, 1.5));

    if (t2 == 0) s2 = make_plane(a2);
    else if (t2 == 1) s2 = make_cyl(a2, 1.5 + rng.uniform(0.5, 2.0));
    else if (t2 == 2) s2 = make_sphere(a2, 2.0 + rng.uniform(0.5, 2.0));
    else s2 = make_cone(a2, rng.uniform(0.25, 0.7), rng.uniform(0.5, 1.5));

    char tag[32];
    std::snprintf(tag, sizeof tag, "rand_ana_%d", i);
    emit_intss_case(out, tag, s1, s2, tol, true, false, false);
  }

  // 5. Bezier / Bezier, Bezier / analytic, B-spline / B-spline, B-spline / analytic.
  for (int i = 0; i < 8; ++i) {
    SurfDesc bz1 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false);
    SurfDesc bz2 = make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, true);
    char tag[32];
    std::snprintf(tag, sizeof tag, "bez_bez_%d", i);
    bool pc = (i < 4);
    emit_intss_case(out, tag, bz1, bz2, tol, true, pc, pc);
  }
  for (int i = 0; i < 6; ++i) {
    SurfDesc bs1 = make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, false);
    SurfDesc bs2 = make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, true);
    char tag[32];
    std::snprintf(tag, sizeof tag, "bspl_bspl_%d", i);
    bool pc = (i < 3);
    emit_intss_case(out, tag, bs1, bs2, tol, true, pc, pc);
  }
  for (int i = 0; i < 6; ++i) {
    gp_Ax3 a(gp_Pnt(0, 0, rng.uniform(-0.3, 0.3)), gp_Dir(rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), 1.0));
    SurfDesc s1 = make_plane(a, true);
    SurfDesc s2 = (i < 3) ? make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false)
                          : make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.5, 4.0, false);
    char tag[32];
    std::snprintf(tag, sizeof tag, "pln_ff_%d", i);
    emit_intss_case(out, tag, s1, s2, tol, true, true, true);
  }
  for (int i = 0; i < 4; ++i) {
    SurfDesc s1 = (i < 2) ? make_cyl(z0, 1.3, true) : make_sphere(z0, 1.8, true);
    SurfDesc s2 = (i % 2 == 0) ? make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false)
                               : make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.5, 4.0, false);
    char tag[32];
    std::snprintf(tag, sizeof tag, "quad_ff_%d", i);
    emit_intss_case(out, tag, s1, s2, tol, true, true, true);
  }

  // 6. GeomAPI_IntSS.
  emit_geomapi_case(out, "api_pln_sph", make_plane(z0, true), make_sphere(z0, 2.0, true), tol);
  emit_geomapi_case(out, "api_cyl_cyl", make_cyl(z0, 2.0, true), make_cyl(gp_Ax3(gp_Pnt(0.8, 0, 0), gp_Dir(0, 1, 0)), 1.2, true), tol);
  emit_geomapi_case(out, "api_bez_bez", make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, false),
                    make_bezier(rng, 4, 4, 0, 0, 0, 1.5, 4.0, true), tol);
  emit_geomapi_case(out, "api_bspl_bspl", make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, false),
                    make_bspline(rng, 5, 5, 3, 3, 0, 0, 0, 1.2, 4.0, true), tol);

  // 7. Utility static methods & error cases & start-point Perform.
  emit_trim_iline(out, rng);
  emit_build_pcurves_tiny(out, rng);
  emit_start_point(out, rng);
  emit_errors(out);

  out.end();
  return 0;
}
