// Shared surface / curve / WLine builders and JSON serialisers for geomint* oracles.
#pragma once
#include "oracle.hxx"

#include <AppParCurves_MultiBSpCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_Surface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntSurf_PntOn2S.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Elips.hxx>
#include <gp_Hypr.hxx>
#include <gp_Lin.hxx>
#include <gp_Parab.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace gi {
using oracle::arr;
using oracle::num;
using oracle::Rng;
using oracle::str;

inline std::string iarr(const std::vector<int>& v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) s += ",";
    s += std::to_string(v[i]);
  }
  return s + "]";
}

inline std::string pnt(const gp_Pnt& p) { return arr({p.X(), p.Y(), p.Z()}); }
inline std::string pnt2(const gp_Pnt2d& p) { return arr({p.X(), p.Y()}); }
inline std::string dir(const gp_Dir& d) { return arr({d.X(), d.Y(), d.Z()}); }
inline std::string ax3(const gp_Ax3& a) {
  return "{\"o\":" + pnt(a.Location()) + ",\"n\":" + dir(a.Direction()) + ",\"x\":" + dir(a.XDirection()) +
         ",\"y\":" + dir(a.YDirection()) + "}";
}
inline std::string ax3_2(const gp_Ax3& a) {
  return "{\"o\":" + pnt(a.Location()) + ",\"n\":" + dir(a.Direction()) + "}";
}
inline std::string ax2(const gp_Ax2& a) {
  return "{\"o\":" + pnt(a.Location()) + ",\"n\":" + dir(a.Direction()) + ",\"x\":" + dir(a.XDirection()) + "}";
}

inline std::string rand_ax3_json(Rng& r, double scale, gp_Ax3& out) {
  gp_Pnt o(r.uniform(-scale, scale), r.uniform(-scale, scale), r.uniform(-scale, scale));
  gp_Dir n(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
  gp_Vec t(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
  while (t.Crossed(gp_Vec(n)).Magnitude() < 0.2) {
    t = gp_Vec(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1));
  }
  gp_Dir x(t.Crossed(gp_Vec(n)));
  out = gp_Ax3(o, n, x);
  return ax3(out);
}

inline std::string dump_wline(const occ::handle<IntPatch_WLine>& wl) {
  std::string s = "[";
  for (int i = 1; i <= wl->NbPnts(); ++i) {
    if (i > 1) s += ",";
    const IntSurf_PntOn2S& p = wl->Point(i);
    double u1, v1, u2, v2;
    p.Parameters(u1, v1, u2, v2);
    s += arr({p.Value().X(), p.Value().Y(), p.Value().Z(), u1, v1, u2, v2});
  }
  return s + "]";
}

inline std::string dump_mbspc(const AppParCurves_MultiBSpCurve& m) {
  std::string s = "{\"deg\":" + std::to_string(m.Degree()) + ",\"np\":" + std::to_string(m.NbPoles()) +
                  ",\"nc\":" + std::to_string(m.NbCurves());
  std::vector<double> knots;
  for (int i = m.Knots().Lower(); i <= m.Knots().Upper(); ++i) knots.push_back(m.Knots().Value(i));
  std::vector<int> mults;
  for (int i = m.Multiplicities().Lower(); i <= m.Multiplicities().Upper(); ++i)
    mults.push_back(m.Multiplicities().Value(i));
  s += ",\"knots\":" + arr(knots) + ",\"mults\":" + iarr(mults) + ",\"curves\":[";
  for (int c = 1; c <= m.NbCurves(); ++c) {
    if (c > 1) s += ",";
    int dim = m.Dimension(c);
    s += "{\"dim\":" + std::to_string(dim) + ",\"poles\":[";
    if (dim == 3) {
      NCollection_Array1<gp_Pnt> p(1, m.NbPoles());
      m.Curve(c, p);
      for (int i = 1; i <= m.NbPoles(); ++i) {
        if (i > 1) s += ",";
        s += pnt(p(i));
      }
    } else {
      NCollection_Array1<gp_Pnt2d> p(1, m.NbPoles());
      m.Curve(c, p);
      for (int i = 1; i <= m.NbPoles(); ++i) {
        if (i > 1) s += ",";
        s += pnt2(p(i));
      }
    }
    s += "]}";
  }
  return s + "]}";
}

inline std::string dump_bspline3d(const occ::handle<Geom_BSplineCurve>& b) {
  std::vector<double> knots;
  std::vector<int> mults;
  for (int i = 1; i <= b->NbKnots(); ++i) {
    knots.push_back(b->Knot(i));
    mults.push_back(b->Multiplicity(i));
  }
  std::string s = "{\"t\":\"bspl\",\"deg\":" + std::to_string(b->Degree()) + ",\"per\":" + (b->IsPeriodic() ? "true" : "false") +
                  ",\"knots\":" + arr(knots) + ",\"mults\":" + iarr(mults) + ",\"poles\":[";
  for (int i = 1; i <= b->NbPoles(); ++i) {
    if (i > 1) s += ",";
    s += pnt(b->Pole(i));
  }
  s += "]";
  if (b->IsRational()) {
    std::vector<double> w;
    for (int i = 1; i <= b->NbPoles(); ++i) w.push_back(b->Weight(i));
    s += ",\"weights\":" + arr(w);
  }
  return s + "}";
}

inline std::string dump_bspline2d(const occ::handle<Geom2d_BSplineCurve>& b) {
  std::vector<double> knots;
  std::vector<int> mults;
  for (int i = 1; i <= b->NbKnots(); ++i) {
    knots.push_back(b->Knot(i));
    mults.push_back(b->Multiplicity(i));
  }
  std::string s = "{\"t\":\"bspl2\",\"deg\":" + std::to_string(b->Degree()) + ",\"per\":" + (b->IsPeriodic() ? "true" : "false") +
                  ",\"knots\":" + arr(knots) + ",\"mults\":" + iarr(mults) + ",\"poles\":[";
  for (int i = 1; i <= b->NbPoles(); ++i) {
    if (i > 1) s += ",";
    s += pnt2(b->Pole(i));
  }
  s += "]";
  if (b->IsRational()) {
    std::vector<double> w;
    for (int i = 1; i <= b->NbPoles(); ++i) w.push_back(b->Weight(i));
    s += ",\"weights\":" + arr(w);
  }
  return s + "}";
}

inline std::string dump_curve3d(const occ::handle<Geom_Curve>& c) {
  if (c.IsNull()) return "null";
  double f = c->FirstParameter(), l = c->LastParameter();
  if (auto tc = occ::down_cast<Geom_TrimmedCurve>(c)) {
    return "{\"t\":\"trim\",\"f\":" + num(f) + ",\"l\":" + num(l) + ",\"basis\":" + dump_curve3d(tc->BasisCurve()) + "}";
  }
  if (auto b = occ::down_cast<Geom_BSplineCurve>(c)) {
    return dump_bspline3d(b);
  }
  if (auto ln = occ::down_cast<Geom_Line>(c)) {
    return "{\"t\":\"lin\",\"o\":" + pnt(ln->Lin().Location()) + ",\"d\":" + dir(ln->Lin().Direction()) + "}";
  }
  if (auto ci = occ::down_cast<Geom_Circle>(c)) {
    return "{\"t\":\"circ\",\"ax\":" + ax2(ci->Circ().Position()) + ",\"r\":" + num(ci->Circ().Radius()) + "}";
  }
  if (auto el = occ::down_cast<Geom_Ellipse>(c)) {
    return "{\"t\":\"elips\",\"ax\":" + ax2(el->Elips().Position()) + ",\"rmaj\":" + num(el->Elips().MajorRadius()) +
           ",\"rmin\":" + num(el->Elips().MinorRadius()) + "}";
  }
  if (auto hy = occ::down_cast<Geom_Hyperbola>(c)) {
    return "{\"t\":\"hypr\",\"ax\":" + ax2(hy->Hypr().Position()) + ",\"rmaj\":" + num(hy->Hypr().MajorRadius()) +
           ",\"rmin\":" + num(hy->Hypr().MinorRadius()) + "}";
  }
  if (auto pa = occ::down_cast<Geom_Parabola>(c)) {
    return "{\"t\":\"parab\",\"ax\":" + ax2(pa->Parab().Position()) + ",\"f\":" + num(pa->Parab().Focal()) + "}";
  }
  // Fallback: sample 5 points.
  std::vector<double> pts;
  if (std::isfinite(f) && std::isfinite(l)) {
    for (int i = 0; i <= 4; ++i) {
      gp_Pnt p = c->Value(f + (l - f) * i / 4.0);
      pts.push_back(p.X());
      pts.push_back(p.Y());
      pts.push_back(p.Z());
    }
  }
  return "{\"t\":\"other\",\"f\":" + num(f) + ",\"l\":" + num(l) + ",\"pts\":" + arr(pts) + "}";
}

inline std::string dump_curve2d(const occ::handle<Geom2d_Curve>& c) {
  if (c.IsNull()) return "null";
  double f = c->FirstParameter(), l = c->LastParameter();
  if (auto tc = occ::down_cast<Geom2d_TrimmedCurve>(c)) {
    return "{\"t\":\"trim2\",\"f\":" + num(f) + ",\"l\":" + num(l) + ",\"basis\":" + dump_curve2d(tc->BasisCurve()) + "}";
  }
  if (auto b = occ::down_cast<Geom2d_BSplineCurve>(c)) {
    return dump_bspline2d(b);
  }
  if (auto ln = occ::down_cast<Geom2d_Line>(c)) {
    gp_Lin2d g = ln->Lin2d();
    return "{\"t\":\"lin2\",\"o\":" + pnt2(g.Location()) + ",\"d\":" + arr({g.Direction().X(), g.Direction().Y()}) + "}";
  }
  if (auto ci = occ::down_cast<Geom2d_Circle>(c)) {
    gp_Circ2d g = ci->Circ2d();
    return "{\"t\":\"circ2\",\"o\":" + pnt2(g.Location()) + ",\"x\":" +
           arr({g.XAxis().Direction().X(), g.XAxis().Direction().Y()}) + ",\"r\":" + num(g.Radius()) + "}";
  }
  if (auto el = occ::down_cast<Geom2d_Ellipse>(c)) {
    gp_Elips2d g = el->Elips2d();
    return "{\"t\":\"elips2\",\"o\":" + pnt2(g.Location()) + ",\"x\":" +
           arr({g.XAxis().Direction().X(), g.XAxis().Direction().Y()}) + ",\"rmaj\":" + num(g.MajorRadius()) +
           ",\"rmin\":" + num(g.MinorRadius()) + "}";
  }
  if (auto hy = occ::down_cast<Geom2d_Hyperbola>(c)) {
    gp_Hypr2d g = hy->Hypr2d();
    return "{\"t\":\"hypr2\",\"o\":" + pnt2(g.Location()) + ",\"x\":" +
           arr({g.XAxis().Direction().X(), g.XAxis().Direction().Y()}) + ",\"rmaj\":" + num(g.MajorRadius()) +
           ",\"rmin\":" + num(g.MinorRadius()) + "}";
  }
  if (auto pa = occ::down_cast<Geom2d_Parabola>(c)) {
    gp_Parab2d g = pa->Parab2d();
    return "{\"t\":\"parab2\",\"o\":" + pnt2(g.Location()) + ",\"x\":" +
           arr({g.MirrorAxis().Direction().X(), g.MirrorAxis().Direction().Y()}) + ",\"f\":" + num(g.Focal()) + "}";
  }
  if (auto bz = occ::down_cast<Geom2d_BezierCurve>(c)) {
    std::string s = "{\"t\":\"bez2\",\"deg\":" + std::to_string(bz->Degree()) + ",\"poles\":[";
    for (int i = 1; i <= bz->NbPoles(); ++i) {
      if (i > 1) s += ",";
      s += pnt2(bz->Pole(i));
    }
    return s + "]}";
  }
  return "{\"t\":\"other2\",\"f\":" + num(f) + ",\"l\":" + num(l) + "}";
}

struct SurfDesc {
  occ::handle<Geom_Surface> s;
  std::string json;
};

inline SurfDesc make_plane(const gp_Ax3& a, bool two_arg = false) {
  return {new Geom_Plane(a), "{\"t\":\"pln\",\"ax\":" + (two_arg ? ax3_2(a) : ax3(a)) + "}"};
}
inline SurfDesc make_cyl(const gp_Ax3& a, double r, bool two_arg = false) {
  return {new Geom_CylindricalSurface(a, r), "{\"t\":\"cyl\",\"ax\":" + (two_arg ? ax3_2(a) : ax3(a)) + ",\"r\":" + num(r) + "}"};
}
inline SurfDesc make_sphere(const gp_Ax3& a, double r, bool two_arg = false) {
  return {new Geom_SphericalSurface(a, r), "{\"t\":\"sph\",\"ax\":" + (two_arg ? ax3_2(a) : ax3(a)) + ",\"r\":" + num(r) + "}"};
}
inline SurfDesc make_cone(const gp_Ax3& a, double ang, double r, bool two_arg = false) {
  return {new Geom_ConicalSurface(a, ang, r), "{\"t\":\"cone\",\"ax\":" + (two_arg ? ax3_2(a) : ax3(a)) + ",\"ang\":" + num(ang) + ",\"r\":" + num(r) + "}"};
}
inline SurfDesc make_torus(const gp_Ax3& a, double r1, double r2, bool two_arg = false) {
  return {new Geom_ToroidalSurface(a, r1, r2), "{\"t\":\"tor\",\"ax\":" + (two_arg ? ax3_2(a) : ax3(a)) + ",\"r1\":" + num(r1) + ",\"r2\":" + num(r2) + "}"};
}
inline SurfDesc make_trim(const SurfDesc& b, double u1, double u2, double v1, double v2) {
  return {new Geom_RectangularTrimmedSurface(b.s, u1, u2, v1, v2),
          "{\"t\":\"trim\",\"u1\":" + num(u1) + ",\"u2\":" + num(u2) + ",\"v1\":" + num(v1) + ",\"v2\":" + num(v2) +
              ",\"basis\":" + b.json + "}"};
}

inline SurfDesc make_bezier(Rng& rng, int nu, int nv, double cx, double cy, double cz, double amp, double span, bool tilt) {
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  std::string ps = "[";
  for (int i = 1; i <= nu; ++i) {
    if (i > 1) ps += ",";
    ps += "[";
    for (int j = 1; j <= nv; ++j) {
      if (j > 1) ps += ",";
      double u = (i - 1.0) / (nu - 1.0) - 0.5;
      double v = (j - 1.0) / (nv - 1.0) - 0.5;
      double x = cx + span * u;
      double y = cy + span * v;
      double z = cz + amp * rng.uniform(-1.0, 1.0);
      if (tilt) {
        double tx = x, tz = z;
        x = cx + (tx - cx) * 0.6 - (tz - cz) * 0.8;
        z = cz + (tx - cx) * 0.8 + (tz - cz) * 0.6;
      }
      gp_Pnt p(x, y, z);
      poles.SetValue(i, j, p);
      ps += pnt(p);
    }
    ps += "]";
  }
  ps += "]";
  return {new Geom_BezierSurface(poles), "{\"t\":\"bez\",\"poles\":" + ps + "}"};
}

inline SurfDesc make_bspline(Rng& rng, int nu, int nv, int du, int dv, double cx, double cy, double cz, double amp, double span,
                             bool tilt) {
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  int nku = nu - du + 1;
  int nkv = nv - dv + 1;
  NCollection_Array1<double> ku(1, nku), kv(1, nkv);
  NCollection_Array1<int> mu(1, nku), mv(1, nkv);
  std::vector<double> kuv, kvv;
  std::vector<int> muv, mvv;
  for (int i = 1; i <= nku; ++i) {
    double val = (i - 1.0) / (nku - 1.0);
    int m = (i == 1 || i == nku) ? du + 1 : 1;
    ku.SetValue(i, val);
    mu.SetValue(i, m);
    kuv.push_back(val);
    muv.push_back(m);
  }
  for (int i = 1; i <= nkv; ++i) {
    double val = (i - 1.0) / (nkv - 1.0);
    int m = (i == 1 || i == nkv) ? dv + 1 : 1;
    kv.SetValue(i, val);
    mv.SetValue(i, m);
    kvv.push_back(val);
    mvv.push_back(m);
  }
  std::string ps = "[";
  for (int i = 1; i <= nu; ++i) {
    if (i > 1) ps += ",";
    ps += "[";
    for (int j = 1; j <= nv; ++j) {
      if (j > 1) ps += ",";
      double u = (i - 1.0) / (nu - 1.0) - 0.5;
      double v = (j - 1.0) / (nv - 1.0) - 0.5;
      double x = cx + span * u;
      double y = cy + span * v;
      double z = cz + amp * rng.uniform(-1.0, 1.0);
      if (tilt) {
        double ty = y, tz = z;
        y = cy + (ty - cy) * 0.5 - (tz - cz) * 0.8660254037844386;
        z = cz + (ty - cy) * 0.8660254037844386 + (tz - cz) * 0.5;
      }
      gp_Pnt p(x, y, z);
      poles.SetValue(i, j, p);
      ps += pnt(p);
    }
    ps += "]";
  }
  ps += "]";
  return {new Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv),
          "{\"t\":\"bspl\",\"du\":" + std::to_string(du) + ",\"dv\":" + std::to_string(dv) + ",\"ku\":" + arr(kuv) +
              ",\"kv\":" + arr(kvv) + ",\"mu\":" + iarr(muv) + ",\"mv\":" + iarr(mvv) + ",\"poles\":" + ps + "}"};
}

}  // namespace gi
