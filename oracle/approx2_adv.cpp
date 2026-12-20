// AdvApprox_ApproxAFunction oracle: analytic functions (ax2::Fn: polynomials, fast sines, Runge bumps,
// exponentials, |t-c|^d kinks, steep square roots, steep tanh, an evaluator that fails past a point) in 1..3
// subspaces of each dimension, tolerances 1e-12..1e-1, continuity C0/C1/C2 (and C3/G1 to see the refusal), max
// degree 1..30, max segments 0..100, cut by dichotomy, preferred cuts or PrefAndRec.
// Output per case: inputs, "done", "hr", "deg", "k", "m", poles of every subspace, max and average errors, "calls"
// (evaluator calls: the iteration count), or "x":1 when the constructor threw.
#include "approx2_common.hxx"
#include <AdvApprox_ApproxAFunction.hxx>
#include <AdvApprox_DichoCutting.hxx>
#include <AdvApprox_PrefCutting.hxx>
#include <AdvApprox_PrefAndRec.hxx>

int main(int argc, char **argv) {
  int n = argc > 1 ? std::atoi(argv[1]) : 950;
  oracle::Rng r(0xadu);
  std::printf("{\"cases\":[\n");
  static const GeomAbs_Shape conts[] = {GeomAbs_C0, GeomAbs_C1, GeomAbs_C2, GeomAbs_C3, GeomAbs_G1};
  for (int c = 0; c < n; ++c) {
    int n1 = (int)(r.next() % 3), n2 = (int)(r.next() % 3), n3 = (int)(r.next() % 3);
    if (r.next() % 3 == 0) { n1 = 1; n2 = n3 = 0; }
    if (n1 + n2 + n3 == 0) n1 = 1;
    double first = r.uniform(-5, 5), last = first + std::pow(10.0, r.uniform(-2, 1.5));
    if (r.next() % 50 == 0) last = first - 1;  // refused
    int dim = n1 + 2 * n2 + 3 * n3;
    ax2::FnEval ev;
    for (int i = 0; i < dim; ++i) ev.fns.push_back(ax2::randFn(r, first, last));
    if (r.next() % 3 != 0) for (auto &f : ev.fns) if (f.kind == 6) f.p[2] = last + 1.0;  // rarer failures
    auto tol = [&]() { return std::pow(10.0, r.uniform(-12, -1)); };
    occ::handle<NCollection_HArray1<double>> t1, t2, t3;
    ax2::V tv1, tv2, tv3;
    if (n1) { t1 = new NCollection_HArray1<double>(1, n1); for (int i = 1; i <= n1; ++i) { double t = tol(); t1->SetValue(i, t); tv1.push_back(t); } }
    if (n2) { t2 = new NCollection_HArray1<double>(1, n2); for (int i = 1; i <= n2; ++i) { double t = tol(); t2->SetValue(i, t); tv2.push_back(t); } }
    if (n3) { t3 = new NCollection_HArray1<double>(1, n3); for (int i = 1; i <= n3; ++i) { double t = tol(); t3->SetValue(i, t); tv3.push_back(t); } }
    int ci = r.next() % 12 == 0 ? 3 + (int)(r.next() % 2) : (int)(r.next() % 3);
    int maxdeg = r.next() % 5 == 0 ? 1 + (int)(r.next() % 30) : 4 + (int)(r.next() % 11);
    int maxseg = r.next() % 4 == 0 ? (int)(r.next() % 4) : 5 + (int)(r.next() % 96);
    int cut = (int)(r.next() % 4);
    ax2::V cuts, rec;
    for (int i = 0, m = 2 + (int)(r.next() % 6); i < m; ++i) cuts.push_back(first + (last - first) * r.uniform(-0.1, 1.1));
    for (auto &f : ev.fns) if (f.kind == 4) cuts.push_back(f.p[2]);
    std::sort(cuts.begin(), cuts.end());
    for (int i = 0, m = 1 + (int)(r.next() % 4); i < m; ++i) rec.push_back(first + (last - first) * r.uniform(0, 1));
    std::sort(rec.begin(), rec.end());
    double weight = r.next() % 10 == 0 ? 1.0 : r.uniform(1.5, 10);
    ax2::Obj o;
    o.ia("n", {n1, n2, n3}).a("t1", tv1).a("t2", tv2).a("t3", tv3).a("fl", {first, last}).ia("prm", {ci, maxdeg, maxseg, cut});
    o.a("cuts", cuts).a("rec", rec).f("w", weight);
    ax2::putFns(o, ev.fns);
    try {
      std::unique_ptr<AdvApprox_Cutting> tool;
      NCollection_Array1<double> ca(1, (int)cuts.size()), ra(1, (int)rec.size());
      for (size_t i = 0; i < cuts.size(); ++i) ca((int)i + 1) = cuts[i];
      for (size_t i = 0; i < rec.size(); ++i) ra((int)i + 1) = rec[i];
      std::unique_ptr<AdvApprox_ApproxAFunction> a;
      if (cut == 0) a.reset(new AdvApprox_ApproxAFunction(n1, n2, n3, t1, t2, t3, first, last, conts[ci], maxdeg, maxseg, ev));
      else {
        if (cut == 1) tool.reset(new AdvApprox_DichoCutting());
        else if (cut == 2) tool.reset(new AdvApprox_PrefCutting(ca));
        else tool.reset(new AdvApprox_PrefAndRec(ra, ca, weight));
        a.reset(new AdvApprox_ApproxAFunction(n1, n2, n3, t1, t2, t3, first, last, conts[ci], maxdeg, maxseg, ev, *tool));
      }
      o.i("done", a->IsDone()).i("hr", a->HasResult()).i("calls", ev.calls);
      if (a->HasResult()) {
        o.i("deg", a->Degree());
        ax2::V k, p1, p2, p3, me, ae;
        ax2::I m;
        for (int i = 1; i <= a->NbKnots(); ++i) { k.push_back(a->Knots()->Value(i)); m.push_back(a->Multiplicities()->Value(i)); }
        int np = a->NbPoles();
        for (int s = 1; s <= n1; ++s) { NCollection_Array1<double> p(1, np); a->Poles1d(s, p); for (double x : p) p1.push_back(x); }
        for (int s = 1; s <= n2; ++s) { NCollection_Array1<gp_Pnt2d> p(1, np); a->Poles2d(s, p); for (auto &x : p) { p2.push_back(x.X()); p2.push_back(x.Y()); } }
        for (int s = 1; s <= n3; ++s) { NCollection_Array1<gp_Pnt> p(1, np); a->Poles(s, p); for (auto &x : p) { p3.push_back(x.X()); p3.push_back(x.Y()); p3.push_back(x.Z()); } }
        for (int d = 1; d <= 3; ++d) {
          int ns = d == 1 ? n1 : d == 2 ? n2 : n3;
          for (int s = 1; s <= ns; ++s) { me.push_back(a->MaxError(d, s)); ae.push_back(a->AverageError(d, s)); }
        }
        o.a("k", k).ia("m", m).a("p1", p1).a("p2", p2).a("p3", p3).a("me", me).a("ae", ae);
      }
    } catch (const Standard_Failure &) {
      o.i("x", 1).i("calls", ev.calls);
    }
    std::printf("%s%s", c ? ",\n" : "", o.done().c_str());
  }
  std::printf("\n]}\n");
  return 0;
}
