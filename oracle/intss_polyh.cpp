// Oracle for occt-intss IntPolyh: IntPolyh_Intersection (both public constructors: NbSU/NbSV and given
// sampling parameters) and the IntPolyh_MaillageAffinage pipeline step by step (the standard pass with its
// enlarged-zone retry, and the shifted "advanced" grids), on pairs of faces from intss_polyh_common.hxx.
//
// A case is {"fam", "b1", "b2", "ops":[...]}; an op {"k", "i":[ints in], "a":[doubles in], "x":[ints out],
// "v":[doubles out]} or with "e":1 when OCCT throws.
//   "std"  i = [nu1, nv1, nu2, nv2]               IntPolyh_Intersection(S1, nu1, nv1, S2, nu2, nv2)
//   "par"  i = [nu1, nv1, nu2, nv2]  a = U1 V1 U2 V2  IntPolyh_Intersection(S1, U1, V1, S2, U2, V2)
//      x = done, parallel, nlines, (npoints)*, ntz;  v = (x y z u1 v1 u2 v2 incidence)*, (x y z u1 v1 u2 v2)*
//   "mail" i = [nu1, nv1, nu2, nv2]               the standard meshing pass, then StartPointsChain
//   "msh"  i = [nu1, nv1, nu2, nv2, fwd1, fwd2]   the shifted meshing pass, then StartPointsChain
//      see putMaillage / putChain for x and v.
//
// OCCT prints debug text to stdout from IntPolyh (CheckSameSP, TriangleEdgeContact): stdout is sent to
// /dev/null and the JSON goes to the original descriptor.
#include "intss_polyh_common.hxx"
#include <IntPolyh_Intersection.hxx>
#include <IntPolyh_MaillageAffinage.hxx>
#include <IntPolyh_SectionLine.hxx>
#include <IntPolyh_StartPoint.hxx>
#include <IntPolyh_Tools.hxx>
#include <IntPolyh_Triangle.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <unistd.h>

#ifndef POLYH_MAIL
#define POLYH_MAIL 0  // 0: the "std"/"par" ops (goldens/intss_polyh.json); 1: "mail"/"msh" (intss_polyh_mail.json)
#endif

using oracle::num;
using oracle::Rng;

static FILE *jout = stdout;

struct Op {
  std::string k;
  std::vector<int> i;
  std::vector<double> a;
  std::vector<long long> x;
  std::vector<double> v;
  bool e = false;
  std::string json() const {
    std::string s = "{\"k\":\"" + k + "\",\"i\":[";
    for (size_t q = 0; q < i.size(); ++q) s += (q ? "," : "") + std::to_string(i[q]);
    s += "],\"a\":" + oracle::arr(a);
    if (e) return s + ",\"e\":1}";
    s += ",\"x\":[";
    for (size_t q = 0; q < x.size(); ++q) s += (q ? "," : "") + std::to_string(x[q]);
    s += "],\"v\":" + oracle::arr(v) + "}";
    return s;
  }
};

static void putSP(Op &o, const IntPolyh_StartPoint &sp) {
  double d[] = {sp.X(), sp.Y(), sp.Z(), sp.U1(), sp.V1(), sp.U2(), sp.V2(), sp.Lambda1(), sp.Lambda2(), sp.GetAngle()};
  for (double q : d) o.v.push_back(q);
  long long n[] = {sp.T1(), sp.E1(), sp.T2(), sp.E2(), sp.ChainList()};
  for (long long q : n) o.x.push_back(q);
}

static void putResult(Op &o, const IntPolyh_Intersection &I) {
  o.x.push_back(I.IsDone());
  o.x.push_back(I.IsParallel());
  if (!I.IsDone()) return;
  int nl = I.NbSectionLines();
  o.x.push_back(nl);
  for (int l = 1; l <= nl; ++l) {
    int np = I.NbPointsInLine(l);
    o.x.push_back(np);
    for (int p = 1; p <= np; ++p) {
      double x, y, z, u1, v1, u2, v2, inc;
      I.GetLinePoint(l, p, x, y, z, u1, v1, u2, v2, inc);
      for (double q : {x, y, z, u1, v1, u2, v2, inc}) o.v.push_back(q);
    }
  }
  int nt = I.NbTangentZones();
  o.x.push_back(nt);
  for (int t = 1; t <= nt; ++t) {
    double x, y, z, u1, v1, u2, v2;
    I.GetTangentZonePoint(t, 1, x, y, z, u1, v1, u2, v2);
    for (double q : {x, y, z, u1, v1, u2, v2}) o.v.push_back(q);
  }
}

/// The state of one surface's mesh: counts, sums over the stored items, the box and the deflection range.
static void putMesh(Op &o, IntPolyh_MaillageAffinage &M, int id) {
  const IntPolyh_ArrayOfPoints &P = M.GetArrayOfPoints(id);
  const IntPolyh_ArrayOfEdges &E = M.GetArrayOfEdges(id);
  const IntPolyh_ArrayOfTriangles &T = M.GetArrayOfTriangles(id);
  o.x.push_back(P.NbItems());
  o.x.push_back(E.NbItems());
  o.x.push_back(T.NbItems());
  double sx = 0, sy = 0, sz = 0, su = 0, sv = 0;
  long long spoc = 0, ndeg = 0;
  for (int i = 0; i < P.NbItems(); ++i) {
    const IntPolyh_Point &p = P[i];
    sx += p.X(); sy += p.Y(); sz += p.Z(); su += p.U(); sv += p.V();
    spoc += p.PartOfCommon();
    ndeg += p.Degenerated();
  }
  long long se[4] = {0, 0, 0, 0};
  for (int i = 0; i < E.NbItems(); ++i) {
    se[0] += E[i].FirstPoint(); se[1] += E[i].SecondPoint(); se[2] += E[i].FirstTriangle(); se[3] += E[i].SecondTriangle();
  }
  double sdef = 0;
  long long nposs = 0, ntdeg = 0, nint = 0, spts = 0, sedg = 0, sor = 0;
  for (int i = 0; i < T.NbItems(); ++i) {
    const IntPolyh_Triangle &t = T[i];
    sdef += t.Deflection();
    nposs += t.IsIntersectionPossible();
    ntdeg += t.IsDegenerated();
    nint += t.HasIntersection();
    spts += t.FirstPoint() + 3LL * t.SecondPoint() + 7LL * t.ThirdPoint();
    sedg += t.FirstEdge() + 3LL * t.SecondEdge() + 7LL * t.ThirdEdge();
    sor += t.FirstEdgeOrientation() + 3 * t.SecondEdgeOrientation() + 9 * t.ThirdEdgeOrientation();
  }
  for (long long q : {spoc, ndeg, se[0], se[1], se[2], se[3], nposs, ntdeg, nint, spts, sedg, sor}) o.x.push_back(q);
  for (double q : {sx, sy, sz, su, sv, sdef}) o.v.push_back(q);
  double b[6];
  M.GetBox(id).Get(b[0], b[1], b[2], b[3], b[4], b[5]);
  for (double q : b) o.v.push_back(q);
  o.v.push_back(M.GetMinDeflection(id));
  o.v.push_back(M.GetMaxDeflection(id));
}

static void putCouples(Op &o, IntPolyh_MaillageAffinage &M) {
  const NCollection_List<IntPolyh_Couple> &C = M.GetCouples();
  o.x.push_back(C.Extent());
  for (NCollection_List<IntPolyh_Couple>::Iterator it(C); it.More(); it.Next()) {
    o.x.push_back(it.Value().FirstValue());
    o.x.push_back(it.Value().SecondValue());
    o.x.push_back(it.Value().IsAnalyzed());
    o.v.push_back(it.Value().Angle());
  }
}

static void putChain(Op &o, IntPolyh_MaillageAffinage &M) {
  IntPolyh_ArrayOfSectionLines SL;
  IntPolyh_ArrayOfTangentZones TZ;
  SL.Init(1000);
  TZ.Init(10000);
  M.StartPointsChain(SL, TZ);
  o.x.push_back(SL.NbItems());
  for (int l = 0; l < SL.NbItems(); ++l) {
    int n = SL[l].NbStartPoints();
    o.x.push_back(n);
    for (int p = 0; p < n; ++p) putSP(o, SL[l][p]);
  }
  o.x.push_back(TZ.NbItems());
  for (int t = 0; t < TZ.NbItems(); ++t) putSP(o, TZ[t]);
  putCouples(o, M);  // with the analysed flags after chaining
}

static int compute(IntPolyh_MaillageAffinage &M) {
  M.CommonBox();
  M.FillArrayOfTriangles(1);
  M.FillArrayOfTriangles(2);
  M.FillArrayOfEdges(1);
  M.FillArrayOfEdges(2);
  M.TrianglesDeflectionsRefinementBSB();
  return M.TriangleCompare();
}

static NCollection_Array1<double> params(Rng &r, double a, double b, int n) {
  std::vector<double> t(n);
  t[0] = 0; t[n - 1] = 1;
  for (int i = 1; i < n - 1; ++i) t[i] = r.uniform(0, 1);
  std::sort(t.begin(), t.end());
  NCollection_Array1<double> p(1, n);
  for (int i = 0; i < n; ++i) p(i + 1) = (i == n - 1) ? b : a + (b - a) * t[i];
  return p;
}

static void pushArr(Op &o, const NCollection_Array1<double> &p) {
  for (int i = p.Lower(); i <= p.Upper(); ++i) o.a.push_back(p(i));
}

int main(int argc, char **argv) {
  int perFam = argc > 1 ? atoi(argv[1]) : 10;
  int jfd = dup(1);
  jout = fdopen(jfd, "w");
  if (!freopen("/dev/null", "w", stdout)) return 1;
  Rng r(0x9017A5);
  std::fprintf(jout, "{\"oracle\":\"%s\",\"occt\":\"8.0.2\",\"cases\":[\n", POLYH_MAIL ? "intss_polyh_mail" : "intss_polyh");
  bool first = true;
  for (int fam = 0; fam <= 18; ++fam) {
    for (int c = 0; c < perFam; ++c) {
      TopoDS_Face F1, F2;
      if (!ph::pair(r, fam, F1, F2)) continue;
      if (r.next() % 2) std::swap(F1, F2);
      std::string t1, t2;
      TopoDS_Shape S1 = ba::roundTrip(F1, t1), S2 = ba::roundTrip(F2, t2);
      TopExp_Explorer e1(S1, TopAbs_FACE), e2(S2, TopAbs_FACE);
      occ::handle<Adaptor3d_Surface> A1 = new BRepAdaptor_Surface(TopoDS::Face(e1.Current()));
      occ::handle<Adaptor3d_Surface> A2 = new BRepAdaptor_Surface(TopoDS::Face(e2.Current()));
      std::vector<Op> ops;
      auto nb = [&]() { return 3 + (int)(r.next() % 22); };
      for (int k = 0; k < 4; ++k) {
        Op o;
        int n[4] = {nb(), nb(), nb(), nb()};
        if (k == 0 && r.next() % 2) n[0] = n[1] = n[2] = n[3] = 10;
        if (fam >= 16 && r.next() % 2) n[0] = n[1] = n[2] = n[3] = 11;  // nodes on whole coordinates
        o.i.assign(n, n + 4);
        int kind = k % 4;
        try {
          if (kind == 0) {
            o.k = "std";
            IntPolyh_Intersection I(A1, n[0], n[1], A2, n[2], n[3]);
            putResult(o, I);
          } else if (kind == 1) {
            o.k = "par";
            NCollection_Array1<double> U1 = params(r, A1->FirstUParameter(), A1->LastUParameter(), n[0]);
            NCollection_Array1<double> V1 = params(r, A1->FirstVParameter(), A1->LastVParameter(), n[1]);
            NCollection_Array1<double> U2 = params(r, A2->FirstUParameter(), A2->LastUParameter(), n[2]);
            NCollection_Array1<double> V2 = params(r, A2->FirstVParameter(), A2->LastVParameter(), n[3]);
            pushArr(o, U1); pushArr(o, V1); pushArr(o, U2); pushArr(o, V2);
            IntPolyh_Intersection I(A1, U1, V1, A2, U2, V2);
            putResult(o, I);
          } else if (kind == 2) {
            o.k = "mail";
            NCollection_Array1<double> U1, V1, U2, V2;
            IntPolyh_Tools::MakeSampling(A1, n[0], n[1], false, U1, V1);
            IntPolyh_Tools::MakeSampling(A2, n[2], n[3], false, U2, V2);
            double d1 = IntPolyh_Tools::ComputeDeflection(A1, U1, V1);
            double d2 = IntPolyh_Tools::ComputeDeflection(A2, U2, V2);
            o.v.push_back(d1);
            o.v.push_back(d2);
            IntPolyh_MaillageAffinage M(A1, n[0], n[1], A2, n[2], n[3], 0);
            M.FillArrayOfPnt(1, U1, V1, &d1);
            M.FillArrayOfPnt(2, U2, V2, &d2);
            int fin = compute(M);
            o.x.push_back(fin);
            int fin2 = -1;
            if (fin == 0) {
              bool a, b, cc, d;
              IntPolyh_Tools::IsEnlargePossible(A1, a, b);
              IntPolyh_Tools::IsEnlargePossible(A2, cc, d);
              if (a || b || cc || d) {
                M.SetEnlargeZone(true);
                M.FillArrayOfPnt(1);
                M.FillArrayOfPnt(2);
                fin2 = compute(M);
                M.SetEnlargeZone(false);
              }
            }
            o.x.push_back(fin2);
            putMesh(o, M, 1);
            putMesh(o, M, 2);
            putChain(o, M);
          } else {
            o.k = "msh";
            bool f1 = r.next() % 2, f2 = r.next() % 2;
            o.i.push_back(f1);
            o.i.push_back(f2);
            NCollection_Array1<double> U1, V1, U2, V2;
            IntPolyh_Tools::MakeSampling(A1, n[0], n[1], false, U1, V1);
            IntPolyh_Tools::MakeSampling(A2, n[2], n[3], false, U2, V2);
            double d1 = IntPolyh_Tools::ComputeDeflection(A1, U1, V1);
            double d2 = IntPolyh_Tools::ComputeDeflection(A2, U2, V2);
            IntPolyh_ArrayOfPointNormal P1, P2;
            IntPolyh_Tools::FillArrayOfPointNormal(A1, U1, V1, P1);
            IntPolyh_Tools::FillArrayOfPointNormal(A2, U2, V2, P2);
            IntPolyh_MaillageAffinage M(A1, n[0], n[1], A2, n[2], n[3], 0);
            M.FillArrayOfPnt(1, f1, P1, U1, V1, d1);
            M.FillArrayOfPnt(2, f2, P2, U2, V2, d2);
            o.x.push_back(compute(M));
            putMesh(o, M, 1);
            putMesh(o, M, 2);
            putChain(o, M);
          }
        } catch (const Standard_Failure &) {
          o.e = true;
          o.x.clear();
          o.v.clear();
        }
        if ((kind >= 2) == (POLYH_MAIL != 0)) ops.push_back(o);
      }
      std::string s = "{\"fam\":" + std::to_string(fam) + ",\"b1\":" + ba::jstr(t1) + ",\"b2\":" + ba::jstr(t2) + ",\"ops\":[";
      for (size_t q = 0; q < ops.size(); ++q) s += (q ? "," : "") + ops[q].json();
      s += "]}";
      std::fprintf(jout, "%s%s", first ? "" : ",\n", s.c_str());
      first = false;
    }
  }
  std::fprintf(jout, "\n]}\n");
  std::fflush(jout);
  return 0;
}
