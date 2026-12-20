// IntPatch_ALineToWLine (OCCT 8.0.2): analytic lines of IntAna_IntQuadQuad (cylinder or cone with a sphere,
// cylinder or cone) with vertices on them, sampled into walking lines; some put a sphere pole or a cone apex on
// the line.
//
// intss_model_a2w > goldens/intss_model_a2w.json
//
// Case in: quad {c (0 cylinder, 1 cone), q (0 sphere, 1 cylinder, 2 cone), a1, a2, v:[r1, ang1, r2, ang2, tol]},
// ci (curve index), lt (line transition), vs ([t, tol] per vertex, in order of addition), nb (points),
// tol3d (-1: default), range ([f, l] or null for MakeWLine(aline, lines)).
// out: {lines: [iss::line of each WLine], vt: the vertices' tolerances after the call} or {e:1}.
#include "intss_common.hxx"
#include <IntAna_IntQuadQuad.hxx>
#include <IntAna_Quadric.hxx>
#include <IntPatch_ALine.hxx>
#include <IntPatch_ALineToWLine.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_Quadric.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>

using namespace iss;

struct QuadIn {
  int c = 0, q = 0;
  AxIn a1, a2;
  double r1 = 1, ang1 = 0.5, r2 = 1, ang2 = 0.5, tol = 1e-7;
  std::string json() const {
    return "{\"c\":" + i(c) + ",\"q\":" + i(q) + ",\"a1\":" + a1.json() + ",\"a2\":" + a2.json() + ",\"v\":" + oracle::arr({r1, ang1, r2, ang2, tol}) + "}";
  }
  IntAna_Quadric quad() const {
    if (q == 0) return IntAna_Quadric(gp_Sphere(a2.ax3(), r2));
    if (q == 1) return IntAna_Quadric(gp_Cylinder(a2.ax3(), r2));
    return IntAna_Quadric(gp_Cone(a2.ax3(), ang2, r2));
  }
  Surf s1() const { return c == 0 ? cylinder(a1, r1, nullptr) : cone(a1, ang1, r1, nullptr); }
  Surf s2() const { return q == 0 ? sphere(a2, r2, nullptr) : q == 1 ? cylinder(a2, r2, nullptr) : cone(a2, ang2, r2, nullptr); }
};

static void setP(AxIn &a, const gp_Pnt &p) { a.p[0] = p.X(); a.p[1] = p.Y(); a.p[2] = p.Z(); }

static QuadIn randomQuad(Rng &r) {
  QuadIn x;
  x.c = (int)(r.next() % 2);
  x.q = (int)(r.next() % 3);
  x.a1 = randomAx(r, 2);
  x.a2 = randomAx(r, 2);
  x.r1 = r.uniform(0.5, 4);
  x.ang1 = r.uniform(0.2, 1.2);
  x.r2 = r.uniform(0.5, 4);
  x.ang2 = r.uniform(0.2, 1.2);
  int mode = (int)(r.next() % 4);
  gp_Ax3 a = x.a1.ax3();
  if (mode == 0 && x.q == 0) {  // sphere around the axis: closed curves
    gp_Pnt c = a.Location().Translated(gp_Vec(a.Direction()) * r.uniform(-2, 2) + gp_Vec(a.XDirection()) * (r.next() % 3 ? r.uniform(-1, 1) : 0.0));
    setP(x.a2, c);
    x.r2 = x.r1 + r.uniform(0.1, 3);
  } else if (mode == 1) {  // the second surface's pole/apex on the first surface
    Surf s1 = x.s1();
    gp_Pnt T = s1.adaptor->Value(r.uniform(0, 2 * M_PI), r.uniform(0.2, 3));
    gp_Dir N = x.a2.ax3().Direction();
    if (x.q == 0) setP(x.a2, T.Translated(gp_Vec(N) * -x.r2));
    else if (x.q == 2) { if (r.next() % 2) x.r2 = 0; setP(x.a2, T.Translated(gp_Vec(N) * (x.r2 / std::tan(x.ang2)))); }
  } else if (mode == 2 && x.c == 1) {  // the cone's apex on the second surface
    gp_Pnt apex = gp_Cone(a, x.ang1, x.r1).Apex();
    Surf s2 = x.s2();
    gp_Pnt T = s2.adaptor->Value(r.uniform(0, 2 * M_PI), x.q == 0 ? r.uniform(-1, 1) : r.uniform(0.2, 3));
    gp_Vec d(apex, T);
    for (int k = 0; k < 3; ++k) x.a1.p[k] += d.Coord(k + 1);
  }
  return x;
}

struct LtIn {
  int mode = 2, a = 0, c = 0;
  bool tang = false;
  std::string json() const { return "[" + i(mode) + "," + i(a) + "," + i(c) + "," + b(tang) + "]"; }
};

static LtIn randomLt(Rng &r) {
  LtIn l;
  l.mode = (int)(r.next() % 3);
  l.tang = r.next() % 4 == 0;
  if (l.mode == 0) { l.a = (int)(r.next() % 4); l.c = (int)(r.next() % 4); if (l.a == 2) l.a = 0; }  // In/Out/Undecided (Touch goes with situations)
  if (l.mode == 1) { l.a = (int)(r.next() % 3); l.c = (int)(r.next() % 3); }
  return l;
}

/// The line dump with "pts" cut to at most 61 points (every stride-th from the first, and the last), plus "np", the
/// number of points: long lines would make the golden huge.
static std::string sampled(const std::string &js) {
  size_t a = js.find("\"pts\":[");
  if (a == std::string::npos) return js;
  size_t b0 = a + 7, b1 = js.find(']', b0);
  std::vector<std::string> v;
  size_t s = b0;
  while (s < b1) {
    size_t e = js.find(',', s);
    if (e == std::string::npos || e > b1) e = b1;
    v.push_back(js.substr(s, e - s));
    s = e + 1;
  }
  size_t n = v.size() / 7, stride = n <= 61 ? 1 : (n + 59) / 60;
  std::string o;
  for (size_t k = 0; k < n; ++k) {
    if (k % stride != 0 && k != n - 1) continue;
    for (int m = 0; m < 7; ++m) o += (o.empty() ? "" : ",") + v[k * 7 + m];
  }
  return js.substr(0, a) + "\"np\":" + i((long)n) + ",\"pts\":[" + o + js.substr(b1);
}

static void caseA2W(Rng &r, oracle::Out &out, int id) {
  for (int attempt = 0; attempt < 100; ++attempt) {
    QuadIn qi = randomQuad(r);
    IntAna_IntQuadQuad iqq;
    try {
      if (qi.c == 0) iqq.Perform(gp_Cylinder(qi.a1.ax3(), qi.r1), qi.quad(), qi.tol);
      else iqq.Perform(gp_Cone(qi.a1.ax3(), qi.ang1, qi.r1), qi.quad(), qi.tol);
    } catch (Standard_Failure &) { continue; }
    if (!iqq.IsDone() || iqq.IdenticalElements() || iqq.NbCurve() == 0) continue;
    int ci = 1 + (int)(r.next() % iqq.NbCurve());
    IntAna_Curve C = iqq.Curve(ci);
    double f, l;
    C.Domain(f, l);
    if (!(l > f) || l - f > 1e3) continue;
    Surf s1 = qi.s1(), s2 = qi.s2();
    IntSurf_Quadric q1, q2;
    if (qi.c == 0) q1.SetValue(gp_Cylinder(qi.a1.ax3(), qi.r1)); else q1.SetValue(gp_Cone(qi.a1.ax3(), qi.ang1, qi.r1));
    if (qi.q == 0) q2.SetValue(gp_Sphere(qi.a2.ax3(), qi.r2));
    else if (qi.q == 1) q2.SetValue(gp_Cylinder(qi.a2.ax3(), qi.r2));
    else q2.SetValue(gp_Cone(qi.a2.ax3(), qi.ang2, qi.r2));
    LtIn lt = randomLt(r);
    occ::handle<IntPatch_ALine> al;
    if (lt.mode == 0) al = new IntPatch_ALine(C, lt.tang, (IntSurf_TypeTrans)lt.a, (IntSurf_TypeTrans)lt.c);
    else if (lt.mode == 1) al = new IntPatch_ALine(C, lt.tang, (IntSurf_Situation)lt.a, (IntSurf_Situation)lt.c);
    else al = new IntPatch_ALine(C, lt.tang);
    // Vertices: the ends, interior points, the poles/apices met by the curve (FindParameter), duplicates.
    std::vector<std::pair<double, double>> vs;
    auto tolr = [&]() { int m = (int)(r.next() % 4); return m == 0 ? 1e-7 : m == 1 ? 1e-5 : std::pow(10.0, r.uniform(-8, -3)); };
    vs.push_back({f, tolr()});
    int ni = (int)(r.next() % 4);
    for (int k = 0; k < ni; ++k) vs.push_back({r.uniform(f, l), tolr()});
    std::vector<gp_Pnt> specials;
    if (qi.q == 0) { gp_Sphere sp(qi.a2.ax3(), qi.r2); gp_Vec n(sp.Position().Direction()); specials.push_back(sp.Location().Translated(n * qi.r2)); specials.push_back(sp.Location().Translated(n * -qi.r2)); }
    if (qi.q == 2) specials.push_back(gp_Cone(qi.a2.ax3(), qi.ang2, qi.r2).Apex());
    if (qi.c == 1) specials.push_back(gp_Cone(qi.a1.ax3(), qi.ang1, qi.r1).Apex());
    for (const gp_Pnt &sp : specials) {
      NCollection_List<double> ps;
      try { C.FindParameter(sp, ps); } catch (Standard_Failure &) { continue; }
      for (double t : ps) {
        if (t < f || t > l) continue;
        try { if (C.Value(t).Distance(sp) > 1e-6) continue; } catch (Standard_Failure &) { continue; }
        vs.push_back({t, tolr()});
      }
    }
    vs.push_back({l, tolr()});
    if (r.next() % 3 == 0) vs.push_back(vs[r.next() % vs.size()]), vs.back().second = tolr();
    // Sorted as ComputeVertexParameters leaves them: an unsorted vertex behind the current parameter makes
    // MakeWLine crawl at its 1e-5 minimal step (hundreds of thousands of points).
    std::stable_sort(vs.begin(), vs.end(), [](auto &x, auto &y) { return x.first < y.first; });
    std::string vj = "[";
    bool bad = false;
    for (size_t k = 0; k < vs.size(); ++k) {
      gp_Pnt P;
      try { P = C.Value(vs[k].first); } catch (Standard_Failure &) { bad = true; break; }
      double u1, v1, u2, v2;
      q1.Parameters(P, u1, v1);
      q2.Parameters(P, u2, v2);
      IntPatch_Point V;
      V.SetValue(P, vs[k].second, false);
      V.SetParameters(u1, v1, u2, v2);
      V.SetParameter(vs[k].first);
      al->AddVertex(V);
      vj += std::string(k ? "," : "") + nums({vs[k].first, vs[k].second});
    }
    if (bad) continue;
    vj += "]";
    int nb = r.next() % 3 == 0 ? 200 : 5 + (int)(r.next() % 40);
    double tol3d = r.next() % 2 ? -1.0 : std::pow(10.0, r.uniform(-6, -2));
    bool ranged = r.next() % 8 == 0;
    double rf = f, rl = l - (l - f) * r.uniform(0, 0.3);  // no vertex before the start: OCCT would crawl at 1e-5
    std::string in = "{\"quad\":" + qi.json() + ",\"ci\":" + i(ci) + ",\"lt\":" + lt.json() + ",\"vs\":" + vj + ",\"nb\":" + i(nb) + ",\"tol3d\":" + num(tol3d) +
                     ",\"range\":" + (ranged ? nums({rf, rl}) : std::string("null")) + "}";
    std::string o;
    try {
      IntPatch_ALineToWLine a2w(s1.adaptor, s2.adaptor, nb);
      if (tol3d > 0) a2w.SetTol3D(tol3d);
      NCollection_Sequence<occ::handle<IntPatch_Line>> lines;
      if (ranged) a2w.MakeWLine(al, rf, rl, lines);
      else a2w.MakeWLine(al, lines);
      o = "{\"lines\":[";
      for (int k = 1; k <= lines.Length(); ++k) o += std::string(k > 1 ? "," : "") + sampled(line(lines(k), s1.tool, s2.tool));
      std::vector<double> vt;
      for (int k = 1; k <= al->NbVertex(); ++k) vt.push_back(al->Vertex(k).Tolerance());
      o += "],\"vt\":" + nums(vt) + "}";
    } catch (Standard_Failure &) { o = "{\"e\":1}"; }
    out.case_("{\"op\":\"a2w\",\"id\":" + i(id) + ",\"in\":" + in + ",\"out\":" + o + "}");
    return;
  }
}

int main() {
  oracle::Out out;
  out.begin("intss_model_a2w");
  Rng r(0x1257A11DA7Eull);
  for (int k = 0; k < 600; ++k) caseA2W(r, out, k);
  out.end();
  return 0;
}
