// Oracle for occt-intss "iwalk" (a): IntPatch_TheIWalking run directly, as IntPatch_ImpPrmIntersection runs it: the
// quadric's IntPatch_TheSurfFunction on the parametric surface, path points from IntPatch_TheSOnBounds through
// ComputeTangency, interior points from IntPatch_TheSearchInside (skipped for a plane meeting a restriction along
// a segment when the function keeps its sign on the samples). The inputs of the walk (path and interior points,
// tolerances) are written out so the test feeds the port the very same ones. Records every line (points, closed,
// first/last path point indices, passing points, tangent vector, tangency at the ends), the single points, and the
// Value/Derivatives/Values call counts of the function during the walk; "e":1 when the walk throws.
#include "intss_iwalk_common.hxx"

using namespace iwk;

/// IntPatch_TheSurfFunction counting its evaluations (the copy IsPointOnLine makes is sliced and not counted).
class CFunc : public IntPatch_TheSurfFunction {
public:
  long n[3] = {0, 0, 0};
  bool Value(const math_Vector &X, math_Vector &F) override { n[0]++; return IntPatch_TheSurfFunction::Value(X, F); }
  bool Derivatives(const math_Vector &X, math_Matrix &D) override { n[1]++; return IntPatch_TheSurfFunction::Derivatives(X, D); }
  bool Values(const math_Vector &X, math_Vector &F, math_Matrix &D) override { n[2]++; return IntPatch_TheSurfFunction::Values(X, F, D); }
};

int main() {
  oracle::Out out;
  out.begin("intss_iwalk");
  Rng r(0x1a3a1c);
  int kept = 0, tries = 0, empty = 0;
  while (kept < 400 && tries < 20000) {
    ++tries;
    Case c;
    if (!makeCase(r, c)) continue;
    double tolArc = 1e-7, tolTang = 1e-7;
    static const double fl[] = {0.01, 0.1, 1e-3}, ps[] = {0.05, 0.1, 0.2};
    double fleche = fl[r.next() % 3], pas = ps[r.next() % 3];
    bool reversed = r.next() % 4 == 0;
    bool fill = r.next() % 2 == 0;
    std::string j;
    try {
      IntSurf_Quadric Quad = quadricOf(c.qa);
      occ::handle<Adaptor3d_Surface> PA = c.pa;
      CFunc Func;
      IntPatch_ArcFunction AFunc;
      Func.SetImplicitSurface(Quad);
      Func.Set(IntSurf_QuadricTool::Tolerance(Quad));
      AFunc.SetQuadric(Quad);
      // The function keeps the handle's address: PA must outlive it.
      Func.Set(PA);
      AFunc.Set(c.pa);
      IntPatch_TheSOnBounds solrst;
      solrst.Perform(AFunc, c.pt, tolArc, tolTang);
      if (!solrst.IsDone()) continue;
      NCollection_Sequence<IntSurf_PathPoint> seqpdep;
      NCollection_Sequence<IntSurf_InteriorPoint> seqpins;
      int NbPointRst = solrst.NbPoints();
      NCollection_Array1<int> Destination(1, NbPointRst + 1);
      Destination.Init(0);
      if (NbPointRst) ComputeTangency(solrst, seqpdep, c.pt, Func, PA, Destination);
      bool SearchIns = true;
      if (Quad.TypeQuadric() == GeomAbs_Plane && solrst.NbSegments() > 0) {
        SearchIns = false;
        int aNbSamples = c.pt->NbSamples();
        gp_Pnt2d s2d; gp_Pnt s3d;
        math_Vector Valf(1, 1), UVap(1, 2);
        c.pt->SamplePoint(1, s2d, s3d);
        UVap(1) = s2d.X(); UVap(2) = s2d.Y();
        Func.Value(UVap, Valf);
        double rvalf = std::copysign(1., Valf(1));
        for (int i = 2; i <= aNbSamples; ++i) {
          c.pt->SamplePoint(i, s2d, s3d);
          UVap(1) = s2d.X(); UVap(2) = s2d.Y();
          Func.Value(UVap, Valf);
          if (rvalf * Valf(1) < 0.) { SearchIns = true; break; }
        }
      }
      if (SearchIns) {
        IntPatch_TheSearchInside solins;
        solins.Perform(Func, PA, c.pt, tolTang);
        for (int i = 1; i <= solins.NbPoints(); i++) seqpins.Append(solins.Value(i));
      }
      if (seqpdep.IsEmpty() && seqpins.IsEmpty()) {
        if (++empty > 20) continue;
      }
      V in;
      in << (double)seqpdep.Length();
      for (int i = 1; i <= seqpdep.Length(); ++i) {
        const IntSurf_PathPoint &p = seqpdep(i);
        double u, v;
        p.Value2d(u, v);
        in << p.Value() << (double)p.Multiplicity() << u << v;
        for (int m = 1; m <= p.Multiplicity(); ++m) { p.Parameters(m, u, v); in << u << v; }
        in << (double)p.IsPassingPnt() << (double)p.IsTangent();
        if (!p.IsTangent()) in << p.Direction3d() << p.Direction2d();
      }
      in << (double)seqpins.Length();
      for (int i = 1; i <= seqpins.Length(); ++i) {
        const IntSurf_InteriorPoint &p = seqpins(i);
        double u, v;
        p.Parameters(u, v);
        in << p.Value() << u << v << p.Direction() << p.Direction2d();
      }
      Func.n[0] = Func.n[1] = Func.n[2] = 0;
      V o;
      bool thrown = false;
      try {
        IntPatch_TheIWalking iwalk(tolTang, fleche, pas, fill);
        iwalk.Perform(seqpdep, seqpins, Func, PA, reversed);
        o << (double)iwalk.IsDone();
        if (iwalk.IsDone()) {
          o << (double)iwalk.NbLines();
          for (int l = 1; l <= iwalk.NbLines(); ++l) {
            const occ::handle<IntPatch_TheIWLineOfTheIWalking> &L = iwalk.Value(l);
            o << (double)L->NbPoints();
            for (int k = 1; k <= L->NbPoints(); ++k) {
              const IntSurf_PntOn2S &p = L->Value(k);
              double a, b, cc, d;
              p.Parameters(a, b, cc, d);
              o << p.Value() << a << b << cc << d;
            }
            o << (double)L->IsClosed() << (double)L->HasFirstPoint() << (double)L->HasLastPoint();
            o << (double)(L->HasFirstPoint() ? L->FirstPointIndex() : 0) << (double)(L->HasLastPoint() ? L->LastPointIndex() : 0);
            o << (double)L->NbPassingPoint();
            for (int k = 1; k <= L->NbPassingPoint(); ++k) {
              int a, b;
              L->PassingPoint(k, a, b);
              o << (double)a << (double)b;
            }
            int it;
            const gp_Vec &tv = L->TangentVector(it);
            o << tv << (double)it << (double)L->IsTangentAtBegining() << (double)L->IsTangentAtEnd();
          }
          o << (double)iwalk.NbSinglePnts();
          for (int k = 1; k <= iwalk.NbSinglePnts(); ++k) o << iwalk.SinglePnt(k).Value();
        }
      } catch (Standard_Failure &) {
        thrown = true;
      }
      j = "{" + c.json() + ",\"tol\":" + oracle::arr({tolArc, tolTang, fleche, pas}) + ",\"rev\":" + std::to_string(reversed) +
          ",\"fill\":" + std::to_string(fill) + ",\"in\":" + in.str() + ",\"e\":" + std::to_string(thrown) +
          ",\"v\":" + o.str() + ",\"c\":[" + std::to_string(Func.n[0]) + "," + std::to_string(Func.n[1]) + "," +
          std::to_string(Func.n[2]) + "]}";
    } catch (Standard_Failure &) {
      continue;
    }
    out.case_(j);
    ++kept;
  }
  out.end();
  std::fprintf(stderr, "intss_iwalk: %d cases from %d tries\n", kept, tries);
}
