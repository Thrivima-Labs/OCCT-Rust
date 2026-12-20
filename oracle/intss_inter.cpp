// IntPatch_Intersection::Perform on many surface pairs (GeomAdaptor_Surface + Adaptor3d_TopolTool), the goldens of
// crates/occt-intss/tests/intss_inter.rs. Usage: intss_inter <part> [cases per pair]:
//   0 gg   quadric/quadric pairs (plane, cylinder, cone, sphere, torus) in hard relations (coaxial, tangent, nearly
//          tangent, coincident, through apex/pole, crossing seams), near-degenerate cones (TreatAsBiParametric) and
//          tori with R <= r; bounded and unbounded; isGeomInt mostly true.
//   1 inf  infinite domains: two infinite surfaces (planes, cylinders, cones, extrusions) -> FUN_PL_Intersection or
//          FUN_TrimBothSurf; one infinite -> FUN_TrimInfSurf.
//   2 gp   a quadric (or a torus) against a parametric surface (B-spline, Bezier, extrusion, revolution, offset),
//          placed through, tangent to or near the parametric surface.
//   3 pp   two parametric surfaces, and quadric pairs with isGeomInt false.
//   4 aux  DefineUVMaxStep, CheckSingularPoints (both ways), PrepareSurfaces (quasi-planar cones split at the apex).
// A case (parts 0-3): {"s1","s2","ta","tt","gi" (isGeomInt),"kr" (keep RLine),"pw" (post WL processing),"ov"
// (0 Perform, 1 Perform with an empty ListOfPnts, 2 Perform with a start point "st":[u1,v1,u2,v2], 3 the
// self-intersection Perform(S1, D1, TolArc, TolTang), s2 = s1; 4 Perform with the ListOfPnts "lp"),"tol"
// ([UVMaxStep, Fleche] when SetTolerances was called),"mode", then "e":1 when Perform threw, else "dn" (IsDone),
// "em","tg","op" (-1 when the accessor throws), "pts":[point], "lines":[line]}.
#include "intss_inter_common.hxx"
#include <IntPatch_Intersection.hxx>
#include <NCollection_DynamicArray.hxx>
#include <NCollection_List.hxx>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <unistd.h>

using namespace iss;

namespace {

// Long point lists are cut down so the goldens stay small: lines of more than FULL points keep every k-th point
// (k = ceil(n / FULL)) and the last one in "pts", plus "npts" (the count) and "ph" (FNV-1a 64 over the bit patterns
// of all 7n numbers, as [hi32, lo32]); the test applies the same reduction to the port's line.
const int FULL = 80;
std::string reduce(const std::string &l, const occ::handle<IntPatch_Line> &L) {
  occ::handle<IntSurf_LineOn2S> c;
  if (auto w = occ::down_cast<IntPatch_WLine>(L)) c = w->Curve();
  else if (auto rl = occ::down_cast<IntPatch_RLine>(L)) { if (rl->HasPolygon()) c = rl->Curve(); }
  if (c.IsNull() || c->NbPoints() <= FULL) return l;
  int n = c->NbPoints(), k = (n + FULL - 1) / FULL;
  uint64_t h = 0xcbf29ce484222325ull;
  std::vector<double> v;
  for (int q = 1; q <= n; ++q) {
    const IntSurf_PntOn2S &p = c->Value(q);
    double u1, v1, u2, v2; p.Parameters(u1, v1, u2, v2);
    double a[7] = {p.Value().X(), p.Value().Y(), p.Value().Z(), u1, v1, u2, v2};
    for (double x : a) {
      uint64_t bits; memcpy(&bits, &x, 8);
      for (int byte = 0; byte < 8; ++byte) { h ^= (bits >> (8 * byte)) & 0xff; h *= 0x100000001b3ull; }
    }
    if ((q - 1) % k == 0 || q == n) for (double x : a) v.push_back(x);
  }
  size_t a = l.find("\"pts\":[");
  size_t e = l.find(']', a + 7);
  return l.substr(0, a) + "\"pts\":" + nums(v) + ",\"npts\":" + i(n) + ",\"ph\":" +
         "[" + std::to_string(h >> 32) + "," + std::to_string(h & 0xffffffffull) + "]" + l.substr(e + 1);
}

// OCCT prints debug text to stdout (IntPolyh: "Cote PT2PT3 nul1"): the JSON goes to a duplicate of fd 1 and
// stdout itself to /dev/null.
FILE *jout = nullptr;
struct JOut {
  bool first = true;
  void begin(const char *name) { std::fprintf(jout, "{\"oracle\":\"%s\",\"occt\":\"8.0.2\",\"cases\":[\n", name); }
  void case_(const std::string &j) { std::fprintf(jout, "%s%s", first ? "" : ",\n", j.c_str()); first = false; }
  void end() { std::fprintf(jout, "\n]}\n"); std::fflush(jout); }
};

std::string acc(const IntPatch_Intersection &I, int which) {
  try {
    switch (which) {
      case 0: return I.IsEmpty() ? "1" : "0";
      case 1: return I.TangentFaces() ? "1" : "0";
      default: return I.OppositeFaces() ? "1" : "0";
    }
  } catch (Standard_Failure &) { return "-1"; }
}

struct Opts {
  double ta, tt;
  bool gi = true, kr = false, pw = true;
  int ov = 0;
  double st[4] = {0, 0, 0, 0};
  bool settol = false;
  double step = 0, fleche = 0;
};

Opts options(Rng &r, bool param) {
  Opts o;
  o.ta = pick(r, {1e-7, 1e-6, 1e-4});
  o.tt = pick(r, {1e-7, 1e-8, 1e-6});
  o.kr = r.next() % 2;
  o.pw = r.next() % 6 != 0;
  o.ov = r.next() % 4 == 0 ? 1 : 0;
  if (param && r.next() % 3 == 0) { o.settol = true; o.step = pick(r, {0.0, 0.001, 0.01, 0.05}); o.fleche = pick(r, {0.0, 0.001, 0.01, 0.1}); }
  return o;
}

// Mid parameters of an adaptor (clamped to +-10 on infinite bounds).
void mid(const Surf &s, double &u, double &v) {
  auto c = [](double a, double b) { a = std::max(a, -10.0); b = std::min(b, 10.0); return 0.5 * (a + b); };
  u = c(s.adaptor->FirstUParameter(), s.adaptor->LastUParameter());
  v = c(s.adaptor->FirstVParameter(), s.adaptor->LastVParameter());
}

void run(JOut &out, const Surf &s1, const Surf &s2, const Opts &o, int mode, const char *tag) {
  std::string j = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"ta\":" + num(o.ta) + ",\"tt\":" + num(o.tt) +
                  ",\"gi\":" + b(o.gi) + ",\"kr\":" + b(o.kr) + ",\"pw\":" + b(o.pw) + ",\"ov\":" + i(o.ov) +
                  ",\"mode\":" + i(mode);
  if (o.ov == 2) j += ",\"st\":" + oracle::arr({o.st[0], o.st[1], o.st[2], o.st[3]});
  // ov 4: Perform with a non-empty ListOfPnts, taken from the first walking line of a plain Perform on fresh
  // topol tools (its first, middle and last points), "lp": [[x, y, z, u1, v1, u2, v2], ...]
  NCollection_List<IntSurf_PntOn2S> LP;
  if (o.ov == 4) {
    try {
      occ::handle<Adaptor3d_TopolTool> t1 = new Adaptor3d_TopolTool(s1.adaptor), t2 = new Adaptor3d_TopolTool(s2.adaptor);
      IntPatch_Intersection I0;
      I0.Perform(s1.adaptor, t1, s2.adaptor, t2, o.ta, o.tt);
      if (I0.IsDone())
        for (int k = 1; k <= I0.NbLines() && LP.IsEmpty(); ++k)
          if (auto w = occ::down_cast<IntPatch_WLine>(I0.Line(k))) {
            int n = w->NbPnts();
            for (int q : {1, (n + 1) / 2, n}) LP.Append(w->Point(q));
          }
    } catch (Standard_Failure &) { LP.Clear(); }
    j += ",\"lp\":[";
    bool f = true;
    for (const IntSurf_PntOn2S &P : LP) {
      double u1, v1, u2, v2;
      P.Parameters(u1, v1, u2, v2);
      j += std::string(f ? "" : ",") + oracle::arr({P.Value().X(), P.Value().Y(), P.Value().Z(), u1, v1, u2, v2});
      f = false;
    }
    j += "]";
  }
  if (o.settol) j += ",\"tol\":" + oracle::arr({o.step, o.fleche});
  if (getenv("INTER_TRACE")) { fprintf(stderr, "%s %s\n", tag, j.c_str()); fflush(stderr); }
  auto t0 = std::chrono::steady_clock::now();
  IntPatch_Intersection I;
  try {
    if (o.settol) I.SetTolerances(o.ta, o.tt, o.step, o.fleche);
    if (o.ov == 0) I.Perform(s1.adaptor, s1.tool, s2.adaptor, s2.tool, o.ta, o.tt, o.gi, o.kr, o.pw);
    else if (o.ov == 1) {
      NCollection_List<IntSurf_PntOn2S> L;
      I.Perform(s1.adaptor, s1.tool, s2.adaptor, s2.tool, o.ta, o.tt, L, o.gi, o.kr, o.pw);
    } else if (o.ov == 4) I.Perform(s1.adaptor, s1.tool, s2.adaptor, s2.tool, o.ta, o.tt, LP, o.gi, o.kr, o.pw);
    else if (o.ov == 2) I.Perform(s1.adaptor, s1.tool, s2.adaptor, s2.tool, o.st[0], o.st[1], o.st[2], o.st[3], o.ta, o.tt);
    else I.Perform(s1.adaptor, s1.tool, o.ta, o.tt);
  } catch (Standard_Failure &) {
    out.case_(j + ",\"e\":1}");
    return;
  }
  j += ",\"dn\":" + b(I.IsDone()) + ",\"em\":" + acc(I, 0) + ",\"tg\":" + acc(I, 1) + ",\"op\":" + acc(I, 2);
  if (I.IsDone()) {
    j += ",\"pts\":[";
    for (int k = 1; k <= I.NbPnts(); ++k) { if (k > 1) j += ","; j += point(I.Point(k), s1.tool, s2.tool); }
    j += "],\"lines\":[";
    for (int k = 1; k <= I.NbLines(); ++k) { if (k > 1) j += ","; j += reduce(line(I.Line(k), s1.tool, s2.tool), I.Line(k)); }
    j += "]";
  }
  double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (getenv("INTER_TRACE") && dt > 0.2) fprintf(stderr, "SLOW %s %.2f s\n", tag, dt);
  out.case_(j + "}");
}

// A quadric spec placed against a point P with normal N of another surface: through P, tangent at P (offset e),
// or nearly so. Kinds PLN..TOR.
Spec against(Rng &r, int kind, const gp_XYZ &P, const gp_XYZ &Nin, int &mode) {
  gp_XYZ N = Nin.Modulus() > 1e-9 ? Nin.Normalized() : gp_XYZ(0, 0, 1);
  gp_XYZ T = N.Crossed(fabs(N.X()) < 0.9 ? gp_XYZ(1, 0, 0) : gp_XYZ(0, 1, 0)).Normalized();
  Spec s = rnd(r, kind, true);
  mode = (int)(r.next() % 3);  // 0 through, 1 tangent (offset), 2 random near
  double e = eps(r);
  auto set = [&](const gp_XYZ &o, const gp_XYZ &n, const gp_XYZ &x) {
    for (int k = 0; k < 3; ++k) { s.ax.p[k] = o.Coord(k + 1); s.ax.n[k] = n.Coord(k + 1); s.ax.x[k] = x.Coord(k + 1); }
    s.ax.ind = r.next() % 4 == 0;
  };
  gp_XYZ rn = rvec(r).Normalized();
  gp_XYZ rx = rn.Crossed(fabs(rn.X()) < 0.9 ? gp_XYZ(1, 0, 0) : gp_XYZ(0, 1, 0));
  switch (kind) {
    case PLN:
      if (mode == 1) set(P + N * e, N, T);
      else set(P + rvec(r) * (mode == 2 ? 0.5 : 0.0), rn, rx);
      break;
    case CYL:
      if (mode == 1) set(P + N * (s.r + e), T, N);  // touching along a generatrix
      else set(P + rx.Normalized() * (mode == 0 ? s.r * 0.5 : s.r), rn, rx);
      break;
    case SPH:
      if (mode == 1) set(P + N * (s.r + e), gp_XYZ(0, 0, 1), gp_XYZ(1, 0, 0));
      else set(P + rvec(r) * (mode == 0 ? 0.0 : s.r), gp_XYZ(0, 0, 1), gp_XYZ(1, 0, 0));
      break;
    case CON: {
      // apex at P, or the cone's reference circle through P
      s.r = mode == 0 ? 0.0 : s.r;
      set(P - rn * (mode == 0 ? 0.0 : r.uniform(-1, 1)), rn, rx);
      break;
    }
    default:
      if (mode == 1) set(P + N * (s.r2 + e) - T * s.r, T.Crossed(N), T);  // tube touching P
      else set(P + rvec(r), rn, rx);
      break;
  }
  return s;
}

int domFor(Rng &r, int kind) { return kind == PLN ? 1 : (int)(1 + r.next() % 2); }
}  // namespace

int main(int argc, char **argv) {
  int part = argc > 1 ? atoi(argv[1]) : 0;
  int ncase = argc > 2 ? atoi(argv[2]) : 0;
  const char *names[] = {"intss_inter_gg", "intss_inter_inf", "intss_inter_gp", "intss_inter_pp", "intss_inter_aux"};
  jout = fdopen(dup(1), "w");
  if (!freopen("/dev/null", "w", stdout)) return 1;
  JOut out;
  out.begin(names[part]);
  Rng r(0x17E5ull + (uint64_t)part * 104729);
  if (part == 0) {
    int per = ncase ? ncase : 36;
    for (int ka = 0; ka < 5; ++ka)
      for (int kb = 0; kb < 5; ++kb)
        for (int c = 0; c < per; ++c) {
          Spec sa, sb;
          Surf s1, s2;
          int mode = (int)(r.next() % 8);
          try {
            bool swap = r.next() % 2;
            if (swap) { sb = rnd(r, kb, true); sa = relate(r, sb, ka, mode, true); }
            else { sa = rnd(r, ka, true); sb = relate(r, sa, kb, mode, true); }
            // bounded domains mostly: TreatAsBiParametric needs both finite
            int d1 = r.next() % 4 ? (int)(1 + r.next() % 2) : 0, d2 = r.next() % 4 ? (int)(1 + r.next() % 2) : 0;
            if (!valid(sa.ax) || !valid(sb.ax)) continue;
            s1 = build(r, sa, d1);
            s2 = build(r, sb, d2);
          } catch (Standard_Failure &) { continue; }
          Opts o = options(r, false);
          o.gi = r.next() % 8 != 0;
          std::string tag = "gg " + std::to_string(ka) + " " + std::to_string(kb) + " " + std::to_string(c);
          run(out, s1, s2, o, mode, tag.c_str());
        }
  } else if (part == 1) {
    int per = ncase ? ncase : 120;
    for (int c = 0; c < per; ++c) {
      // kinds: 0 plane, 1 cylinder, 2 cone, 3 extrusion (all infinite) ; one infinite in five
      int ka = (int)(r.next() % 4), kb = (int)(r.next() % 4);
      bool one = r.next() % 5 == 0;
      Surf s[2];
      Spec prev;
      bool havePrev = false;
      try {
        for (int k = 0; k < 2; ++k) {
          int kk = k ? kb : ka;
          bool inf = !(one && k == 1);
          gp_XYZ o(r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3));
          bool coll = k == 1 && havePrev && r.next() % 5;
          if (kk == 3) {
            gp_XYZ a(prev.ax.n[0], prev.ax.n[1], prev.ax.n[2]);
            s[k] = extrusion(r, o, inf, coll ? &a : nullptr);
            if (k == 0) {  // the extrusion direction as the axis to follow
              havePrev = true;
              occ::handle<Geom_SurfaceOfLinearExtrusion> e = occ::down_cast<Geom_SurfaceOfLinearExtrusion>(s[0].geom);
              gp_XYZ d = e->Direction().XYZ();
              for (int q = 0; q < 3; ++q) prev.ax.n[q] = d.Coord(q + 1);
            }
          } else {
            Spec sp = rnd(r, kk == 0 ? PLN : kk == 1 ? CYL : CON);
            if (coll) {
              // collinear isos: an axis parallel to the first axis; a plane containing that direction
              gp_XYZ a(prev.ax.n[0], prev.ax.n[1], prev.ax.n[2]);
              if (sp.kind == PLN) {
                gp_XYZ n = a.Crossed(rvec(r));
                for (int q = 0; q < 3; ++q) { sp.ax.n[q] = n.Coord(q + 1); sp.ax.x[q] = a.Coord(q + 1); }
              } else {
                gp_XYZ x = a.Crossed(rvec(r));
                for (int q = 0; q < 3; ++q) { sp.ax.n[q] = a.Coord(q + 1); sp.ax.x[q] = x.Coord(q + 1); }
              }
            }
            if (!valid(sp.ax)) throw Standard_Failure("axis");
            s[k] = build(r, sp, inf ? 0 : 1);
            if (sp.kind != PLN) { prev = sp; havePrev = true; }
            else if (k == 0) {  // a plane: its X direction (a line iso)
              prev = sp; havePrev = true;
              for (int q = 0; q < 3; ++q) prev.ax.n[q] = sp.ax.x[q];
            }
          }
        }
      } catch (Standard_Failure &) { continue; }
      Opts o = options(r, true);
      o.gi = r.next() % 4 == 0;
      run(out, s[0], s[1], o, ka * 4 + kb, "inf");
    }
    // self-intersection: Perform(S1, D1, TolArc, TolTang)
    for (int c = 0; c < (ncase ? ncase : 40); ++c) {
      int k = (int)(r.next() % 10);
      Surf s;
      try {
        if (k <= TOR) {
          Spec sp = rnd(r, k);
          if (!valid(sp.ax)) continue;
          s = build(r, sp, r.next() % 2 ? domFor(r, k) : 0);
        } else s = paramSurf(r, k, gp_XYZ(0, 0, 0));
      } catch (Standard_Failure &) { continue; }
      Opts o = options(r, true);
      o.ov = 3;
      run(out, s, s, o, k, "self");
    }
  } else if (part == 2) {
    int per = ncase ? ncase : 16;
    for (int kq = 0; kq < 5; ++kq)
      for (int kp = BSP; kp <= OFF; ++kp)
        for (int c = 0; c < per; ++c) {
          Surf sp, sq;
          int mode = 0;
          try {
            sp = paramSurf(r, kp, gp_XYZ(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)));
            double u, v; mid(sp, u, v);
            gp_Pnt P; gp_Vec du, dv; sp.adaptor->D1(u, v, P, du, dv);
            Spec q = against(r, kq, P.XYZ(), du.Crossed(dv).XYZ(), mode);
            if (!valid(q.ax)) continue;
            sq = build(r, q, domFor(r, kq));
          } catch (Standard_Failure &) { continue; }
          Opts o = options(r, true);
          bool swap = r.next() % 2;
          if (r.next() % 6 == 0) {
            o.ov = 2;
            double u1, v1, u2, v2; mid(swap ? sp : sq, u1, v1); mid(swap ? sq : sp, u2, v2);
            o.st[0] = u1; o.st[1] = v1; o.st[2] = u2; o.st[3] = v2;
          }
          std::string tag = "gp " + std::to_string(kq) + " " + std::to_string(kp) + " " + std::to_string(c);
          if (swap) run(out, sq, sp, o, mode, tag.c_str());
          else run(out, sp, sq, o, mode, tag.c_str());
        }
  } else if (part == 3) {
    int per = ncase ? ncase : 12;
    for (int ka = BSP; ka <= OFF; ++ka)
      for (int kb = BSP; kb <= OFF; ++kb)
        for (int c = 0; c < per; ++c) {
          Surf s1, s2;
          try {
            s1 = paramSurf(r, ka, gp_XYZ(r.uniform(-2, 2), r.uniform(-2, 2), r.uniform(-2, 2)));
            double u, v; mid(s1, u, v);
            gp_Pnt P = s1.adaptor->Value(u, v);
            s2 = paramSurf(r, kb, P.XYZ());
          } catch (Standard_Failure &) { continue; }
          Opts o = options(r, true);
          if (o.ov == 1 && r.next() % 2) o.ov = 4;
          if (r.next() % 6 == 0) {
            o.ov = 2;
            double u1, v1, u2, v2; mid(s1, u1, v1); mid(s2, u2, v2);
            o.st[0] = u1; o.st[1] = v1; o.st[2] = u2; o.st[3] = v2;
          }
          std::string tag = "pp " + std::to_string(ka) + " " + std::to_string(kb) + " " + std::to_string(c);
          run(out, s1, s2, o, 0, tag.c_str());
        }
    // quadric pairs through the Param-Param path
    for (int c = 0; c < (ncase ? ncase : 40); ++c) {
      int ka = (int)(r.next() % 5), kb = (int)(r.next() % 5), mode = (int)(r.next() % 8);
      Surf s1, s2;
      try {
        Spec sa = rnd(r, ka), sb = relate(r, sa, kb, mode);
        if (!valid(sa.ax) || !valid(sb.ax)) continue;
        s1 = build(r, sa, domFor(r, ka));
        s2 = build(r, sb, domFor(r, kb));
      } catch (Standard_Failure &) { continue; }
      Opts o = options(r, true);
      o.gi = false;
      run(out, s1, s2, o, mode, "ppq");
    }
  } else {
    int per = ncase ? ncase : 300;
    for (int c = 0; c < per; ++c) {
      int ka = (int)(r.next() % 5), kb = (int)(r.next() % 5), mode = (int)(r.next() % 8);
      Surf s1, s2;
      try {
        Spec sa = rnd(r, ka, true), sb = relate(r, sa, kb, mode, true);
        if (!valid(sa.ax) || !valid(sb.ax)) continue;
        s1 = build(r, sa, r.next() % 5 ? domFor(r, ka) : 0);
        s2 = build(r, sb, r.next() % 5 ? domFor(r, kb) : 0);
      } catch (Standard_Failure &) { continue; }
      double tol = pick(r, {1e-7, 0.01, 0.03, 0.1});
      std::string j = "{\"s1\":" + s1.json + ",\"s2\":" + s2.json + ",\"tol\":" + num(tol);
      try {
        double d1 = 0, d2 = 0;
        bool b1 = IntPatch_Intersection::CheckSingularPoints(s1.adaptor, s1.tool, s2.adaptor, d1);
        bool b2 = IntPatch_Intersection::CheckSingularPoints(s2.adaptor, s2.tool, s1.adaptor, d2);
        double st = IntPatch_Intersection::DefineUVMaxStep(s1.adaptor, s1.tool, s2.adaptor, s2.tool);
        j += ",\"cs1\":" + oracle::arr({(double)b1, d1}) + ",\"cs2\":" + oracle::arr({(double)b2, d2}) + ",\"step\":" + num(st);
      } catch (Standard_Failure &) { j += ",\"cse\":1"; }
      try {
        NCollection_DynamicArray<occ::handle<Adaptor3d_Surface>> v1, v2;
        IntPatch_Intersection::PrepareSurfaces(s1.adaptor, s1.tool, s2.adaptor, s2.tool, tol, v1, v2);
        auto bounds = [](const NCollection_DynamicArray<occ::handle<Adaptor3d_Surface>> &v) {
          std::vector<double> x;
          for (int k = 0; k < (int)v.Length(); ++k) {
            const occ::handle<Adaptor3d_Surface> &s = v.Value(k);
            x.push_back(s->FirstUParameter()); x.push_back(s->LastUParameter());
            x.push_back(s->FirstVParameter()); x.push_back(s->LastVParameter());
          }
          return oracle::arr(x);
        };
        j += ",\"ps1\":" + bounds(v1) + ",\"ps2\":" + bounds(v2);
      } catch (Standard_Failure &) { j += ",\"pse\":1"; }
      out.case_(j + "}");
    }
  }
  out.end();
}
