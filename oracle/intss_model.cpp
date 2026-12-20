// Oracle for the IntPatch data model (occt-intss, docs/intss/model.md): IntPatch_Point, IntPatch_GLine / ALine /
// RLine / WLine built from recipes (vertices on and near the line, on restriction arcs of two surfaces, seam and
// 2*PI duplicates), edited with AddVertex / Replace / SetFirstPoint / SetLastPoint / RemoveVertex /
// InsertVertexBefore / ClearVertexes / ReverseTransition and ComputeVertexParameters, then dumped whole; ALine
// Value / D1 / FindParameter; IntPatch_PointLine::CurvatureRadiusOfIntersLine.
//
// Each case prints its recipe ("in") so the test replays exactly the same calls, and the line dump ("out").
#include "intss_common.hxx"
#include <IntAna_IntQuadQuad.hxx>
#include <IntAna_Quadric.hxx>
#include <IntPatch_PointLine.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>
#include <type_traits>
#include <Bnd_Box2d.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <IntPatch_PolyArc.hxx>
#include <IntPatch_PolyLine.hxx>

using namespace iss;
using oracle::arr;

// ---------------------------------------------------------------------------------------------------------------
// Vertex recipes
// ---------------------------------------------------------------------------------------------------------------

struct TrIn {
  int ty = 3, tg = 0, si = 2, op = 0;
  IntSurf_Transition make() const {
    IntSurf_Transition t;
    if (ty == 0 || ty == 1) t.SetValue(tg != 0, (IntSurf_TypeTrans)ty);
    else if (ty == 2) t.SetValue(tg != 0, (IntSurf_Situation)si, op != 0);
    return t;
  }
  std::string json() const { return ints({ty, tg, si, op}); }
};
inline TrIn randomTr(Rng &r) {
  TrIn t;
  t.ty = (int)(r.next() % 4);
  t.tg = (int)(r.next() % 2);
  t.si = (int)(r.next() % 3);
  t.op = (int)(r.next() % 2);
  return t;
}

struct SideIn {
  int arc = -100;  // -100: no SetArc; -1: SetArc with a null arc; else the arc index in the tool
  double pa = 0;
  TrIn tl, ta;
  bool vtx = false;  // SetVertex
  bool vnull = false;
  double vu = 0, vv = 0;
  int vori = 0;
};

struct VtxIn {
  double p[7] = {0, 0, 0, 0, 0, 0, 0};
  double par = 0, tol = 0;
  bool tg = false, mu = false;
  SideIn s[2];
  std::string json() const {
    std::string j = "{\"p\":" + arr({p[0], p[1], p[2], p[3], p[4], p[5], p[6]}) + ",\"par\":" + num(par) + ",\"tol\":" + num(tol) +
                    ",\"tg\":" + b(tg) + ",\"mu\":" + b(mu);
    for (int k = 0; k < 2; ++k) {
      const SideIn &x = s[k];
      j += ",\"s" + i(k + 1) + "\":{\"arc\":" + i(x.arc) + ",\"pa\":" + num(x.pa) + ",\"tl\":" + x.tl.json() + ",\"ta\":" + x.ta.json() +
           ",\"vx\":" + b(x.vtx) + ",\"vnull\":" + b(x.vnull) + ",\"hv\":" + arr({x.vu, x.vv, (double)x.vori}) + "}";
    }
    return j + "}";
  }
  // Same call order as the test: SetValue(P, Tol, Tg), SetParameters, SetParameter, SetVertex, SetArc, SetMultiple.
  IntPatch_Point make(const occ::handle<Adaptor3d_TopolTool> &d1, const occ::handle<Adaptor3d_TopolTool> &d2) const {
    IntPatch_Point P;
    P.SetValue(gp_Pnt(p[0], p[1], p[2]), tol, tg);
    P.SetParameters(p[3], p[4], p[5], p[6]);
    P.SetParameter(par);
    for (int k = 0; k < 2; ++k) {
      const SideIn &x = s[k];
      const occ::handle<Adaptor3d_TopolTool> &d = k == 0 ? d1 : d2;
      if (x.vtx) {
        occ::handle<Adaptor3d_HVertex> hv;
        if (!x.vnull) hv = new Adaptor3d_HVertex(gp_Pnt2d(x.vu, x.vv), (TopAbs_Orientation)x.vori, 1e-7);
        P.SetVertex(k == 0, hv);
      }
      if (x.arc != -100) {
        occ::handle<Adaptor2d_Curve2d> a;
        if (x.arc >= 0) { int n = 0; for (d->Init(); d->More(); d->Next(), ++n) if (n == x.arc) { a = d->Value(); break; } }
        P.SetArc(k == 0, a, x.pa, x.tl.make(), x.ta.make());
      }
    }
    P.SetMultiple(mu);
    return P;
  }
};

/// Number of arcs of a tool.
inline int nbArcs(const occ::handle<Adaptor3d_TopolTool> &d) {
  int n = 0;
  for (d->Init(); d->More(); d->Next()) ++n;
  return n;
}

/// A random side: off the domain, on an arc (from a small set of arc parameters, so equal ones occur), on a
/// vertex, or both.
inline SideIn randomSide(Rng &r, int nArcs, const std::vector<double> &paSet) {
  SideIn x;
  int m = (int)(r.next() % 6);
  if (m == 0 || m == 1) return x;
  if (nArcs > 0 && m != 5) x.arc = (int)(r.next() % nArcs);
  else x.arc = r.next() % 4 == 0 ? -1 : (nArcs > 0 ? 0 : -1);
  if (r.next() % 8 == 0) x.arc = -1;
  x.pa = r.next() % 3 ? paSet[r.next() % paSet.size()] : r.uniform(-5, 5);
  if (r.next() % 4 == 0) x.pa += r.uniform(-2e-5, 2e-5);
  x.tl = randomTr(r);
  x.ta = randomTr(r);
  if (m >= 4) {
    x.vtx = true;
    x.vnull = r.next() % 5 == 0;
    x.vu = r.uniform(-3, 3); x.vv = r.uniform(-3, 3); x.vori = (int)(r.next() % 4);
    if (m == 5 && r.next() % 2) x.arc = -100;  // SetVertex without SetArc: arc stays null
  }
  return x;
}

inline VtxIn randomVtx(Rng &r, const gp_Pnt &P, double par, int n1, int n2, const std::vector<double> &paSet) {
  VtxIn v;
  v.p[0] = P.X(); v.p[1] = P.Y(); v.p[2] = P.Z();
  for (int k = 3; k < 7; ++k) v.p[k] = r.uniform(-4, 4);
  v.par = par;
  v.tol = r.next() % 3 ? 1e-7 : r.uniform(1e-6, 1e-2);
  v.tg = r.next() % 4 == 0;
  v.mu = r.next() % 6 == 0;
  v.s[0] = randomSide(r, n1, paSet);
  v.s[1] = randomSide(r, n2, paSet);
  return v;
}

/// A near-copy of `o`: same parameters (or shifted by 2*PI in one of u1 / u2, the seam cases of
/// GLine::ComputeVertexParameters), the parameter on the line equal or within 1e-6, other domain data.
inline VtxIn twin(Rng &r, const VtxIn &o, int n1, int n2, const std::vector<double> &paSet) {
  VtxIn v = o;
  switch (r.next() % 4) {
    case 0: v.p[3] += 2 * M_PI; break;  // flag 14
    case 1: v.p[5] += 2 * M_PI; break;  // flag 11
    default: break;
  }
  if (r.next() % 2) v.par += r.uniform(-9e-7, 9e-7);
  if (r.next() % 2) { v.s[0] = randomSide(r, n1, paSet); v.s[1] = randomSide(r, n2, paSet); }
  if (r.next() % 3 == 0) { v.p[0] += r.uniform(-1e-6, 1e-6); }
  return v;
}

// ---------------------------------------------------------------------------------------------------------------
// Edit scripts: ["add", v], ["addp", v] (prepend), ["first", k], ["last", k], ["replace", k, v], ["remove", k],
// ["insert", k, v], ["clear"], ["rev", k], ["cvp", tol]
// ---------------------------------------------------------------------------------------------------------------

struct Op {
  std::string name;
  int k = 0;
  double tol = 0;
  int v = -1;  // index into the vertex list
};

std::string opsJson(const std::vector<Op> &ops) {
  std::string s = "[";
  for (size_t n = 0; n < ops.size(); ++n) {
    const Op &o = ops[n];
    if (n) s += ",";
    s += "{\"op\":\"" + o.name + "\",\"k\":" + i(o.k) + ",\"tol\":" + num(o.tol) + ",\"v\":" + i(o.v) + "}";
  }
  return s + "]";
}

template <class L, class Add>
void runOps(L &line, const std::vector<Op> &ops, const std::vector<VtxIn> &vs, const occ::handle<Adaptor3d_TopolTool> &d1,
            const occ::handle<Adaptor3d_TopolTool> &d2, Add add, std::string &errs) {
  for (size_t n = 0; n < ops.size(); ++n) {
    const Op &o = ops[n];
    try {
      if (o.name == "add") add(line, vs[o.v].make(d1, d2), false);
      else if (o.name == "addp") add(line, vs[o.v].make(d1, d2), true);
      else if (o.name == "first") line.SetFirstPoint(o.k);
      else if (o.name == "last") line.SetLastPoint(o.k);
      else if (o.name == "replace") line.Replace(o.k, vs[o.v].make(d1, d2));
      else if (o.name == "cvp") line.ComputeVertexParameters(o.tol);
      else if (o.name == "rev") {
        if constexpr (std::is_same_v<L, IntPatch_GLine>) throw Standard_Failure("no ChangeVertex");
        else line.ChangeVertex(o.k).ReverseTransition();
      } else if (o.name == "remove") {
        if constexpr (std::is_same_v<L, IntPatch_RLine> || std::is_same_v<L, IntPatch_WLine>) line.RemoveVertex(o.k);
      } else if (o.name == "clear") {
        if constexpr (std::is_same_v<L, IntPatch_RLine> || std::is_same_v<L, IntPatch_WLine>) line.ClearVertexes();
      } else if (o.name == "insert") {
        if constexpr (std::is_same_v<L, IntPatch_WLine>) line.InsertVertexBefore(o.k, vs[o.v].make(d1, d2));
      }
    } catch (Standard_Failure &) {
      errs += (errs.empty() ? "" : ",") + i((long)n);
    }
  }
}

/// Indices valid for Replace/rev/remove at op time are not tracked: the script uses indices within the count
/// of vertices it has added so far minus removals, which the generators keep below.
inline std::string vertsJson(const std::vector<VtxIn> &vs) {
  std::string s = "[";
  for (size_t n = 0; n < vs.size(); ++n) { if (n) s += ","; s += vs[n].json(); }
  return s + "]";
}

static std::vector<double> paSet() { return {0.0, 1.0, 2.5, M_PI, 2 * M_PI, -1.5}; }

/// Two bounded surfaces giving the arcs of the vertices.
static void twoSurfs(Rng &r, Surf &a, Surf &b) {
  // Mostly analytic surfaces (their arcs are what matters here); patches now and then.
  auto kind = [&]() { return r.next() % 8 == 0 ? 5 + (int)(r.next() % 2) : (int)(r.next() % 5); };
  a = randomSurf(r, kind(), true);
  b = randomSurf(r, kind(), true);
}

// ---------------------------------------------------------------------------------------------------------------
// GLine
// ---------------------------------------------------------------------------------------------------------------

struct LtIn {
  int mode = 2, a = 0, c = 0;  // 0 trans (a, c TypeTrans), 1 situ (a, c Situation), 2 tang only
  bool tang = false;
  std::string json() const { return ints({mode, a, c, tang ? 1 : 0}); }
};
inline LtIn randomLt(Rng &r) {
  LtIn t;
  t.mode = (int)(r.next() % 3);
  t.a = (int)(r.next() % (t.mode == 0 ? 4 : 3));
  t.c = (int)(r.next() % (t.mode == 0 ? 4 : 3));
  t.tang = r.next() % 2;
  return t;
}

static void caseGLine(Rng &r, oracle::Out &out, int id) {
  Surf s1, s2; twoSurfs(r, s1, s2);
  int n1 = nbArcs(s1.tool), n2 = nbArcs(s2.tool);
  int gt = (int)(r.next() % 5);
  if (r.next() % 2) gt = r.next() % 2 ? 1 : 2;  // closed conics: the seam code
  AxIn ax = randomAx(r);
  double r1 = r.uniform(0.5, 8), r2 = r1 * r.uniform(0.2, 1.0);
  LtIn lt = randomLt(r);
  gp_Ax2 a2(gp_Pnt(ax.p[0], ax.p[1], ax.p[2]), gp_Dir(ax.n[0], ax.n[1], ax.n[2]), gp_Dir(ax.x[0], ax.x[1], ax.x[2]));
  occ::handle<IntPatch_GLine> g;
  auto mk = [&](auto geo) -> occ::handle<IntPatch_GLine> {
    if (lt.mode == 0) return new IntPatch_GLine(geo, lt.tang, (IntSurf_TypeTrans)lt.a, (IntSurf_TypeTrans)lt.c);
    if (lt.mode == 1) return new IntPatch_GLine(geo, lt.tang, (IntSurf_Situation)lt.a, (IntSurf_Situation)lt.c);
    return new IntPatch_GLine(geo, lt.tang);
  };
  switch (gt) {
    case 0: g = mk(gp_Lin(gp_Pnt(ax.p[0], ax.p[1], ax.p[2]), gp_Dir(ax.n[0], ax.n[1], ax.n[2]))); break;
    case 1: g = mk(gp_Circ(a2, r1)); break;
    case 2: g = mk(gp_Elips(a2, r1, r2)); break;
    case 3: g = mk(gp_Parab(a2, r1)); break;
    default: g = mk(gp_Hypr(a2, r1, r2)); break;
  }
  // Vertices: parameters on the line from a set (0, PI, 2PI, ...) with twins, plus random ones.
  std::vector<VtxIn> vs;
  std::vector<double> pas = paSet();
  int nv = 1 + (int)(r.next() % 7);
  std::vector<double> parSet = {0.0, M_PI / 2, M_PI, 2 * M_PI, -1.0, 3.0};
  for (int k = 0; k < nv; ++k) {
    double par = r.next() % 2 ? parSet[r.next() % parSet.size()] : r.uniform(-2, 8);
    gp_Pnt P(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5));
    vs.push_back(randomVtx(r, P, par, n1, n2, pas));
    if (r.next() % 2) vs.push_back(twin(r, vs.back(), n1, n2, pas));
  }
  std::vector<Op> ops;
  int count = 0;
  bool firstSet = false;
  for (size_t k = 0; k < vs.size(); ++k) {
    ops.push_back({"add", 0, 0, (int)k});
    ++count;
    if (!firstSet && count >= 2 && r.next() % 3 == 0) {
      ops.push_back({"first", 1 + (int)(r.next() % count), 0, -1});
      ops.push_back({"last", 1 + (int)(r.next() % count), 0, -1});
      firstSet = true;
    }
  }
  if (r.next() % 5 == 0) ops.push_back({"replace", 1, 0, 0});
  ops.push_back({"cvp", 0, 1e-7, -1});
  std::string errs;
  runOps(*g, ops, vs, s1.tool, s2.tool, [](IntPatch_GLine &l, const IntPatch_Point &p, bool) { l.AddVertex(p); }, errs);
  std::string in = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"gt\":" + i(gt) + ",\"ax\":" + ax.json() + ",\"r\":" + arr({r1, r2}) +
                   ",\"lt\":" + lt.json() + ",\"vs\":" + vertsJson(vs) + ",\"ops\":" + opsJson(ops) + "}";
  out.case_("{\"op\":\"gline\",\"id\":" + i(id) + ",\"in\":" + in + ",\"errs\":[" + errs + "],\"out\":" + line(g, s1.tool, s2.tool) + "}");
}

// ---------------------------------------------------------------------------------------------------------------
// ALine (curves of IntAna_IntQuadQuad)
// ---------------------------------------------------------------------------------------------------------------

/// The quadric pair: a cylinder or a cone (`c` 0/1) against a sphere, a cylinder or a cone (`q` 0/1/2).
struct QuadIn {
  int c = 0, q = 0;
  AxIn a1, a2;
  double r1 = 1, ang1 = 0.5, r2 = 1, ang2 = 0.5, tol = 1e-7;
  std::string json() const {
    return "{\"c\":" + i(c) + ",\"q\":" + i(q) + ",\"a1\":" + a1.json() + ",\"a2\":" + a2.json() + ",\"v\":" + arr({r1, ang1, r2, ang2, tol}) + "}";
  }
  IntAna_Quadric quad() const {
    if (q == 0) return IntAna_Quadric(gp_Sphere(a2.ax3(), r2));
    if (q == 1) return IntAna_Quadric(gp_Cylinder(a2.ax3(), r2));
    return IntAna_Quadric(gp_Cone(a2.ax3(), ang2, r2));
  }
};
inline QuadIn randomQuad(Rng &r) {
  QuadIn x;
  x.c = (int)(r.next() % 2);
  x.q = (int)(r.next() % 3);
  x.a1 = randomAx(r, 2);
  x.a2 = randomAx(r, 2);
  x.r1 = r.uniform(0.5, 4);
  x.ang1 = r.uniform(0.2, 1.2);
  x.r2 = r.uniform(0.5, 4);
  x.ang2 = r.uniform(0.2, 1.2);
  if (x.q == 0) {  // sphere centred near the cylinder/cone axis, radius larger: closed curves through poles
    gp_Ax3 a = x.a1.ax3();
    gp_Pnt c = a.Location().Translated(gp_Vec(a.Direction()) * r.uniform(-2, 2) + gp_Vec(a.XDirection()) * (r.next() % 3 ? r.uniform(-1, 1) : 0.0));
    x.a2.p[0] = c.X(); x.a2.p[1] = c.Y(); x.a2.p[2] = c.Z();
    x.r2 = x.r1 + r.uniform(0.1, 3);
  }
  return x;
}

static void caseALine(Rng &r, oracle::Out &out, int id) {
  for (int attempt = 0; attempt < 50; ++attempt) {
    QuadIn qi = randomQuad(r);
    IntAna_IntQuadQuad iqq;
    try {
      if (qi.c == 0) iqq.Perform(gp_Cylinder(qi.a1.ax3(), qi.r1), qi.quad(), qi.tol);
      else iqq.Perform(gp_Cone(qi.a1.ax3(), qi.ang1, qi.r1), qi.quad(), qi.tol);
    } catch (Standard_Failure &) { continue; }
    if (!iqq.IsDone() || iqq.IdenticalElements() || iqq.NbCurve() == 0) continue;
    int ci = 1 + (int)(r.next() % iqq.NbCurve());
    IntAna_Curve C = iqq.Curve(ci);
    if (!C.IsOpen()) continue;
    double f, l; C.Domain(f, l);
    Surf s1, s2; twoSurfs(r, s1, s2);
    int n1 = nbArcs(s1.tool), n2 = nbArcs(s2.tool);
    LtIn lt = randomLt(r);
    occ::handle<IntPatch_ALine> al;
    if (lt.mode == 0) al = new IntPatch_ALine(C, lt.tang, (IntSurf_TypeTrans)lt.a, (IntSurf_TypeTrans)lt.c);
    else if (lt.mode == 1) al = new IntPatch_ALine(C, lt.tang, (IntSurf_Situation)lt.a, (IntSurf_Situation)lt.c);
    else al = new IntPatch_ALine(C, lt.tang);
    // Queries: Value, D1, FindParameter at the ends, inside, 2PI apart.
    std::string q = "[";
    for (int k = 0; k < 6; ++k) {
      double t = k == 0 ? f : k == 1 ? l : r.uniform(f, l);
      if (k == 5) t = l + 0.1;  // outside: DomainError
      if (k) q += ",";
      try {
        gp_Pnt P = al->Value(t);
        gp_Pnt P1; gp_Vec D;
        bool ok = al->D1(t, P1, D);
        NCollection_List<double> ps;
        al->FindParameter(P, ps);
        std::vector<double> pv(ps.begin(), ps.end());
        q += "{\"t\":" + num(t) + ",\"v\":" + pnt(P) + ",\"d1ok\":" + b(ok) + ",\"d1p\":" + pnt(P1) + (ok ? ",\"d1\":" + arr({D.X(), D.Y(), D.Z()}) : std::string()) + ",\"fp\":" + nums(pv) + "}";
      } catch (Standard_Failure &) { q += "{\"t\":" + num(t) + ",\"e\":1}"; }
    }
    q += "]";
    // Vertices on the curve (Value of a parameter, 2PI shifts, ends) and near it.
    std::vector<VtxIn> vs;
    std::vector<double> pas = paSet();
    int nv = 1 + (int)(r.next() % 6);
    for (int k = 0; k < nv; ++k) {
      double t;
      switch (r.next() % 5) {
        case 0: t = f; break;
        case 1: t = l; break;
        case 2: t = std::min(l, f + 2 * M_PI); break;
        default: t = r.uniform(f, l);
      }
      gp_Pnt P = C.Value(t);
      if (r.next() % 4 == 0) P.SetX(P.X() + r.uniform(-1e-8, 1e-8));
      vs.push_back(randomVtx(r, P, t, n1, n2, pas));
      if (r.next() % 3 == 0) vs.push_back(twin(r, vs.back(), n1, n2, pas));
    }
    std::vector<Op> ops;
    for (size_t k = 0; k < vs.size(); ++k) ops.push_back({"add", 0, 0, (int)k});
    if (r.next() % 3 == 0 && vs.size() >= 2) { ops.push_back({"first", 1, 0, -1}); ops.push_back({"last", (int)vs.size(), 0, -1}); }
    if (r.next() % 5 == 0) ops.push_back({"replace", 1, 0, (int)vs.size() - 1});
    if (r.next() % 5 == 0) ops.push_back({"rev", 1, 0, -1});
    ops.push_back({"cvp", 0, r.next() % 2 ? 1e-7 : 1e-4, -1});
    std::string errs;
    runOps(*al, ops, vs, s1.tool, s2.tool, [](IntPatch_ALine &l2, const IntPatch_Point &p, bool) { l2.AddVertex(p); }, errs);
    std::string in = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"quad\":" + qi.json() + ",\"ci\":" + i(ci) + ",\"lt\":" + lt.json() +
                     ",\"vs\":" + vertsJson(vs) + ",\"ops\":" + opsJson(ops) + "}";
    out.case_("{\"op\":\"aline\",\"id\":" + i(id) + ",\"in\":" + in + ",\"q\":" + q + ",\"errs\":[" + errs + "],\"out\":" + line(al, s1.tool, s2.tool) + "}");
    return;
  }
}

// ---------------------------------------------------------------------------------------------------------------
// RLine and WLine
// ---------------------------------------------------------------------------------------------------------------

/// A polyline of `n` points on both surfaces (3D along a helix-like curve, UV arbitrary), with exact duplicates.
static std::vector<double> randomPolyline(Rng &r, int n, int ndup) {
  std::vector<double> v;
  gp_Pnt c(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3));
  double R = r.uniform(0.5, 4), h = r.uniform(0.1, 1), u0 = r.uniform(-1, 1);
  std::vector<int> dups;
  for (int k = 0; k < ndup; ++k) dups.push_back(2 + (int)(r.next() % std::max(1, n - 2)));
  for (int k = 1; k <= n; ++k) {
    double t = 0.3 * k;
    double q[7] = {c.X() + R * cos(t), c.Y() + R * sin(t), c.Z() + h * t, u0 + t, 0.1 * k, u0 + 2 * t, -0.2 * k};
    for (double x : q) v.push_back(x);
    for (int d : dups)
      if (d == k) for (int m = 0; m < 7; ++m) v.push_back(q[m] + (m < 3 ? 1e-9 : 0.0));
  }
  return v;
}
static occ::handle<IntSurf_LineOn2S> lineOf(const std::vector<double> &v) {
  occ::handle<IntSurf_LineOn2S> L = new IntSurf_LineOn2S();
  for (size_t k = 0; k + 6 < v.size(); k += 7) {
    IntSurf_PntOn2S p;
    p.SetValue(gp_Pnt(v[k], v[k + 1], v[k + 2]), v[k + 3], v[k + 4], v[k + 5], v[k + 6]);
    L->Add(p);
  }
  return L;
}

static void casePointLine(Rng &r, oracle::Out &out, int id, bool wline) {
  Surf s1, s2; twoSurfs(r, s1, s2);
  int n1 = nbArcs(s1.tool), n2 = nbArcs(s2.tool);
  LtIn lt = randomLt(r);
  int np = 2 + (int)(r.next() % 12);
  int ndup = r.next() % 3 == 0 ? 1 + (int)(r.next() % 2) : 0;
  bool hasPoly = wline || r.next() % 3;
  std::vector<double> pts = hasPoly ? randomPolyline(r, np, ndup) : std::vector<double>();
  int npts = (int)pts.size() / 7;
  // Vertices: on points of the line (exact or within their tolerance), between points, before the start.
  std::vector<VtxIn> vs;
  std::vector<double> pas = paSet();
  int nv = 1 + (int)(r.next() % 6);
  int maxPar = std::max(1, npts - ndup);
  for (int k = 0; k < nv; ++k) {
    double par;
    switch (r.next() % 5) {
      case 0: par = 1 + (int)(r.next() % maxPar); break;
      case 1: par = r.uniform(1, maxPar); break;
      case 2: par = r.uniform(0, 1); break;
      case 3: par = maxPar; break;
      default: par = 1 + (int)(r.next() % maxPar) + 0.5 * (r.next() % 2);
    }
    if (par > maxPar) par = maxPar;
    gp_Pnt P;
    int ip = std::max(1, std::min(npts, (int)par + (int)(r.next() % 3) - 1));
    if (npts > 0 && r.next() % 3) P = gp_Pnt(pts[7 * (ip - 1)], pts[7 * (ip - 1) + 1], pts[7 * (ip - 1) + 2]);
    else P = gp_Pnt(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5));
    if (r.next() % 4 == 0) P.SetY(P.Y() + r.uniform(-1e-7, 1e-7));
    vs.push_back(randomVtx(r, P, par, n1, n2, pas));
    if (r.next() % 3 == 0) {
      VtxIn t = twin(r, vs.back(), n1, n2, pas);
      t.par = vs.back().par;
      if (r.next() % 3 == 0) t.par = std::min((double)maxPar, t.par + 1);
      vs.push_back(t);
    }
  }
  std::vector<Op> ops;
  int count = 0;
  for (size_t k = 0; k < vs.size(); ++k) { ops.push_back({r.next() % 4 == 0 ? "addp" : "add", 0, 0, (int)k}); ++count; }
  if (r.next() % 4 == 0) { ops.push_back({"first", 1, 0, -1}); ops.push_back({"last", count, 0, -1}); }
  if (r.next() % 5 == 0) ops.push_back({"replace", 1 + (int)(r.next() % count), 0, (int)(r.next() % vs.size())});
  if (r.next() % 5 == 0) ops.push_back({"rev", 1 + (int)(r.next() % count), 0, -1});
  if (r.next() % 6 == 0) { ops.push_back({"remove", (int)(r.next() % (count + 2)), 0, -1}); }
  if (wline && r.next() % 6 == 0) ops.push_back({"insert", 1 + (int)(r.next() % (count + 1)), 0, (int)(r.next() % vs.size())});
  if (r.next() % 25 == 0) ops.push_back({"clear", 0, 0, -1});
  bool cvp = r.next() % 8 != 0;
  if (cvp) ops.push_back({"cvp", 0, r.next() % 2 ? 1e-7 : 1e-3, -1});
  std::string errs, extra;
  occ::handle<IntPatch_Line> L;
  if (wline) {
    occ::handle<IntPatch_WLine> w;
    occ::handle<IntSurf_LineOn2S> c = lineOf(pts);
    if (lt.mode == 0) w = new IntPatch_WLine(c, lt.tang, (IntSurf_TypeTrans)lt.a, (IntSurf_TypeTrans)lt.c);
    else if (lt.mode == 1) w = new IntPatch_WLine(c, lt.tang, (IntSurf_Situation)lt.a, (IntSurf_Situation)lt.c);
    else w = new IntPatch_WLine(c, lt.tang);
    double per[4] = {0, 0, 0, 0};
    for (double &p : per) if (r.next() % 3 == 0) p = r.next() % 2 ? 2 * M_PI : r.uniform(1, 5);
    w->SetPeriod(per[0], per[1], per[2], per[3]);
    int way = (int)(r.next() % 4);
    w->SetCreatingWayInfo((IntPatch_WLine::IntPatch_WLType)way);
    int a1 = -100, a2 = -100;
    if (r.next() % 3 == 0 && n1) { a1 = (int)(r.next() % n1); int k = 0; for (s1.tool->Init(); s1.tool->More(); s1.tool->Next(), ++k) if (k == a1) { w->SetArcOnS1(s1.tool->Value()); break; } }
    if (r.next() % 3 == 0 && n2) { a2 = (int)(r.next() % n2); int k = 0; for (s2.tool->Init(); s2.tool->More(); s2.tool->Next(), ++k) if (k == a2) { w->SetArcOnS2(s2.tool->Value()); break; } }
    bool purge = r.next() % 4 != 0;
    w->EnablePurging(purge);
    extra = ",\"per\":" + arr({per[0], per[1], per[2], per[3]}) + ",\"way\":" + i(way) + ",\"a1\":" + i(a1) + ",\"a2\":" + i(a2) + ",\"purge\":" + b(purge);
    runOps(*w, ops, vs, s1.tool, s2.tool, [](IntPatch_WLine &l2, const IntPatch_Point &p, bool pre) { l2.AddVertex(p, pre); }, errs);
    // IsOutBox / IsOutSurf1Box / IsOutSurf2Box on a few points.
    std::string ob = "[";
    for (int k = 0; k < 4; ++k) {
      gp_Pnt P(r.uniform(-8, 8), r.uniform(-8, 8), r.uniform(-8, 8));
      gp_Pnt2d Q(r.uniform(-4, 8), r.uniform(-4, 4));
      if (k) ob += ",";
      ob += "{\"p\":" + pnt(P) + ",\"q\":" + arr({Q.X(), Q.Y()}) + ",\"r\":" + ints({w->IsOutBox(P), w->IsOutSurf1Box(Q), w->IsOutSurf2Box(Q)}) + "}";
    }
    extra += ",\"box\":" + ob + "]";
    L = w;
  } else {
    occ::handle<IntPatch_RLine> rl;
    if (lt.mode == 0) rl = new IntPatch_RLine(lt.tang, (IntSurf_TypeTrans)lt.a, (IntSurf_TypeTrans)lt.c);
    else if (lt.mode == 1) rl = new IntPatch_RLine(lt.tang, (IntSurf_Situation)lt.a, (IntSurf_Situation)lt.c);
    else rl = new IntPatch_RLine(lt.tang);
    if (hasPoly) rl->Add(lineOf(pts));
    int a1 = -100, a2 = -100;
    if (r.next() % 2 && n1) { a1 = (int)(r.next() % n1); int k = 0; for (s1.tool->Init(); s1.tool->More(); s1.tool->Next(), ++k) if (k == a1) { rl->SetArcOnS1(s1.tool->Value()); break; } }
    if (r.next() % 2 && n2) { a2 = (int)(r.next() % n2); int k = 0; for (s2.tool->Init(); s2.tool->More(); s2.tool->Next(), ++k) if (k == a2) { rl->SetArcOnS2(s2.tool->Value()); break; } }
    extra = ",\"a1\":" + i(a1) + ",\"a2\":" + i(a2) + ",\"poly\":" + b(hasPoly);
    runOps(*rl, ops, vs, s1.tool, s2.tool, [](IntPatch_RLine &l2, const IntPatch_Point &p, bool pre) { l2.AddVertex(p, pre); }, errs);
    L = rl;
  }
  std::string in = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"lt\":" + lt.json() + ",\"pts\":" + nums(pts) + extra +
                   ",\"vs\":" + vertsJson(vs) + ",\"ops\":" + opsJson(ops) + "}";
  out.case_(std::string("{\"op\":\"") + (wline ? "wline" : "rline") + "\",\"id\":" + i(id) + ",\"in\":" + in + ",\"errs\":[" + errs + "],\"out\":" + line(L, s1.tool, s2.tool) + "}");
}

// ---------------------------------------------------------------------------------------------------------------
// IntPatch_Point alone and CurvatureRadiusOfIntersLine
// ---------------------------------------------------------------------------------------------------------------

static void casePoint(Rng &r, oracle::Out &out, int id) {
  Surf s1, s2; twoSurfs(r, s1, s2);
  std::vector<double> pas = paSet();
  VtxIn v = randomVtx(r, gp_Pnt(r.uniform(-5, 5), r.uniform(-5, 5), r.uniform(-5, 5)), r.uniform(-3, 3), nbArcs(s1.tool), nbArcs(s2.tool), pas);
  IntPatch_Point P = v.make(s1.tool, s2.tool);
  std::string before = point(P, s1.tool, s2.tool);
  P.ReverseTransition();
  // A SetValue(P, Tol, Tg) after the arcs: the flags go, the arcs stay (seen again after SetArc of one side).
  IntPatch_Point Q = P;
  Q.SetValue(gp_Pnt(1, 2, 3), 0.5, true);
  std::string reset = point(Q, s1.tool, s2.tool);
  out.case_("{\"op\":\"point\",\"id\":" + i(id) + ",\"in\":{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"v\":" + v.json() + "},\"out\":" + before +
            ",\"rev\":" + point(P, s1.tool, s2.tool) + ",\"reset\":" + reset + "}");
}

static void caseCurvature(Rng &r, oracle::Out &out, int id) {
  Surf s1 = randomSurf(r, (int)(r.next() % 7), r.next() % 2);
  Surf s2 = randomSurf(r, (int)(r.next() % 7), r.next() % 2);
  std::string q = "[";
  for (int k = 0; k < 6; ++k) {
    double u1 = r.uniform(s1.adaptor->FirstUParameter(), std::min(s1.adaptor->LastUParameter(), s1.adaptor->FirstUParameter() + 20));
    double v1 = r.uniform(std::max(-20.0, s1.adaptor->FirstVParameter()), std::min(s1.adaptor->LastVParameter(), 20.0));
    double u2 = r.uniform(s2.adaptor->FirstUParameter(), std::min(s2.adaptor->LastUParameter(), s2.adaptor->FirstUParameter() + 20));
    double v2 = r.uniform(std::max(-20.0, s2.adaptor->FirstVParameter()), std::min(s2.adaptor->LastVParameter(), 20.0));
    if (k == 0) { u2 = u1; v2 = v1; }  // same surface parameters (tangent when the surfaces are alike)
    IntSurf_PntOn2S p;
    p.SetValue(gp_Pnt(0, 0, 0), u1, v1, u2, v2);
    double rad = IntPatch_PointLine::CurvatureRadiusOfIntersLine(s1.adaptor, s2.adaptor, p);
    if (k) q += ",";
    q += arr({u1, v1, u2, v2, rad});
  }
  out.case_("{\"op\":\"curv\",\"id\":" + i(id) + ",\"in\":{\"s1\":" + s1.json + ",\"s2\":" + s2.json + "},\"q\":" + q + "]}");
}


// ---------------------------------------------------------------------------------------------------------------
// IntPatch_PolyLine and IntPatch_PolyArc
// ---------------------------------------------------------------------------------------------------------------

inline std::string box2d(const Bnd_Box2d &bx) {
  if (bx.IsVoid()) return "null";
  double a, b2, c, d;
  bx.Get(a, b2, c, d);
  return arr({a, b2, c, d, bx.GetGap()});
}
template <class P> inline std::string polyPts(const P &p) {
  std::vector<double> v;
  for (int k = 1; k <= p.NbPoints(); ++k) { gp_Pnt2d q = p.Point(k); v.push_back(q.X()); v.push_back(q.Y()); }
  return nums(v);
}

/// A polyline whose UV points wander on an ellipse with noise (so the parabola deflection branch runs), with
/// repeated and collinear stretches.
static std::vector<double> wigglyPolyline(Rng &r, int n) {
  std::vector<double> v;
  double a = r.uniform(0.5, 5), bb = r.uniform(0.5, 5), dt = r.uniform(0.05, 0.8), noise = r.next() % 2 ? 0.0 : r.uniform(0, 0.2);
  bool straight = r.next() % 5 == 0;
  for (int k = 1; k <= n; ++k) {
    double t = dt * k;
    double q[7] = {cos(t), sin(t), 0.1 * t, a * cos(t) + r.uniform(-noise, noise), bb * sin(t) + r.uniform(-noise, noise), straight ? t : t * t * 0.1, straight ? 2 * t : -t};
    if (k > 1 && r.next() % 10 == 0) for (int m = 3; m < 7; ++m) q[m] = v[v.size() - 7 + m];  // repeated UV point
    for (double x : q) v.push_back(x);
  }
  return v;
}

static void casePolyLine(Rng &r, oracle::Out &out, int id) {
  bool w = r.next() % 2;
  int n = 2 + (int)(r.next() % 25);
  std::vector<double> pts = wigglyPolyline(r, n);
  bool onfirst = r.next() % 2;
  double defl = r.next() % 2 ? -1.0 : r.uniform(1e-9, 0.05);
  IntPatch_PolyLine pl = defl < 0 ? IntPatch_PolyLine() : IntPatch_PolyLine(defl);
  if (w) pl.SetWLine(onfirst, new IntPatch_WLine(lineOf(pts), false));
  else { occ::handle<IntPatch_RLine> rl = new IntPatch_RLine(false); rl->Add(lineOf(pts)); pl.SetRLine(onfirst, rl); }
  std::string o = "{\"n\":" + i(pl.NbPoints()) + ",\"ns\":" + i(pl.NbSegments()) + ",\"pts\":" + polyPts(pl) + ",\"err\":" + num(pl.Error()) +
                  ",\"defl\":" + num(pl.DeflectionOverEstimation()) + ",\"box\":" + box2d(pl.Bounding()) + ",\"closed\":" + b(pl.Closed());
  pl.ResetError();
  o += ",\"reset\":" + num(pl.Error()) + "}";
  out.case_("{\"op\":\"polyline\",\"id\":" + i(id) + ",\"in\":{\"w\":" + b(w) + ",\"pts\":" + nums(pts) + ",\"first\":" + b(onfirst) + ",\"defl\":" + num(defl) + "},\"out\":" + o + "}");
}

static void casePolyArc(Rng &r, oracle::Out &out, int id) {
  // The arc: a restriction of a surface's tool, a circle or an ellipse.
  occ::handle<Adaptor2d_Curve2d> A;
  std::string arcJson;
  double p0, p1;
  int kind = (int)(r.next() % 3);
  if (kind == 0) {
    Surf s = randomSurf(r, (int)(r.next() % 5), true);
    int na = nbArcs(s.tool), k = (int)(r.next() % na), m = 0;
    for (s.tool->Init(); s.tool->More(); s.tool->Next(), ++m) if (m == k) A = s.tool->Value();
    p0 = A->FirstParameter(); p1 = A->LastParameter();
    if (r.next() % 3 == 0) { double t = r.uniform(p0, p1); if (r.next() % 2) p0 = t; else p1 = t; if (p1 <= p0) p1 = p0 + 0.5; }
    arcJson = "{\"k\":\"tool\",\"s\":" + s.json + ",\"i\":" + i(k) + "}";
  } else {
    double c[4] = {r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-1, 1), r.uniform(-1, 1)};
    double R = r.uniform(0.2, 5), R2 = R * r.uniform(0.2, 1);
    bool sense = r.next() % 2;
    gp_Ax2d ax(gp_Pnt2d(c[0], c[1]), gp_Dir2d(c[2], c[3]));
    occ::handle<Geom2d_Curve> g;
    if (kind == 1) g = new Geom2d_Circle(ax, R, sense);
    else g = new Geom2d_Ellipse(ax, R, R2, sense);
    A = new Geom2dAdaptor_Curve(g);
    p0 = r.uniform(-1, 3); p1 = r.next() % 3 == 0 ? p0 + 2 * M_PI : p0 + r.uniform(0.2, 6);
    arcJson = "{\"k\":\"" + std::string(kind == 1 ? "circ" : "elips") + "\",\"v\":" + arr({c[0], c[1], c[2], c[3], R, R2, (double)sense}) + "}";
  }
  int ns = r.next() % 15 == 0 ? (int)(r.next() % 2) : 2 + (int)(r.next() % 40);
  // The other polygon's box: around part of the arc, far away, tiny, or void.
  Bnd_Box2d bx;
  int bk = (int)(r.next() % 6);
  double bv[5] = {0, 0, 0, 0, 0};
  if (bk != 5) {
    gp_Pnt2d c = A->Value(r.uniform(p0, p1));
    double hw = bk == 0 ? r.uniform(1e-4, 1e-2) : r.uniform(0.05, 3);
    if (bk == 1) c.SetX(c.X() + r.uniform(5, 50));
    bv[0] = c.X() - hw; bv[1] = c.Y() - hw * r.uniform(0.2, 2); bv[2] = c.X() + hw; bv[3] = c.Y() + hw;
    bx.Update(bv[0], bv[1], bv[2], bv[3]);
    if (r.next() % 3 == 0) { bv[4] = r.uniform(0, 0.1); bx.SetGap(bv[4]); }
  }
  std::string in = "{\"arc\":" + arcJson + ",\"ns\":" + i(ns) + ",\"p\":" + arr({p0, p1}) + ",\"box\":" + (bx.IsVoid() ? std::string("null") : arr({bv[0], bv[1], bv[2], bv[3], bv[4]}));
  double ox = r.uniform(-2, 2), oy = r.next() % 2 ? 0.0 : r.uniform(-2, 2);
  in += ",\"off\":" + arr({ox, oy}) + "}";
  std::string o;
  try {
    IntPatch_PolyArc pa(A, ns, p0, p1, bx);
    std::vector<double> prm;
    for (int k = 1; k <= pa.NbPoints(); ++k) prm.push_back(pa.Parameter(k));
    o = "{\"n\":" + i(pa.NbPoints()) + ",\"pts\":" + polyPts(pa) + ",\"prm\":" + nums(prm) + ",\"err\":" + num(pa.Error()) +
        ",\"closed\":" + b(pa.Closed()) + ",\"box\":" + box2d(pa.Bounding());
    pa.SetOffset(ox, oy);
    o += ",\"opts\":" + polyPts(pa) + ",\"obox\":" + box2d(pa.Bounding()) + "}";
  } catch (Standard_Failure &) { o = "{\"e\":1}"; }
  out.case_("{\"op\":\"polyarc\",\"id\":" + i(id) + ",\"in\":" + in + ",\"out\":" + o + "}");
}

// intss_model > goldens/intss_model.json (points, GLine, ALine, curvature);
// intss_model pl > goldens/intss_model_pl.json (RLine, WLine);
// intss_model poly > goldens/intss_model_poly.json (PolyLine, PolyArc).
int main(int argc, char **argv) {
  bool pl = argc > 1 && std::string(argv[1]) == "pl";
  if (argc > 1 && std::string(argv[1]) == "poly") {
    oracle::Out out;
    out.begin("intss_model_poly");
    Rng r(0x1257A11DA7Cull);
    int id = 0;
    for (int k = 0; k < 1500; ++k) casePolyLine(r, out, id++);
    for (int k = 0; k < 2000; ++k) casePolyArc(r, out, id++);
    out.end();
    return 0;
  }
  oracle::Out out;
  out.begin(pl ? "intss_model_pl" : "intss_model");
  int id = 0;
  if (!pl) {
    Rng r(0x1257A11DA7Aull);
    for (int k = 0; k < 300; ++k) casePoint(r, out, id++);
    for (int k = 0; k < 900; ++k) caseGLine(r, out, id++);
    for (int k = 0; k < 500; ++k) caseALine(r, out, id++);
    for (int k = 0; k < 300; ++k) caseCurvature(r, out, id++);
  } else {
    Rng r(0x1257A11DA7Bull);
    for (int k = 0; k < 600; ++k) casePointLine(r, out, id++, false);
    for (int k = 0; k < 900; ++k) casePointLine(r, out, id++, true);
  }
  out.end();
}
