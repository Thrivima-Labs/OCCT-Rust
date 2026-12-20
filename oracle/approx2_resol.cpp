// math_Uzawa and AppParCurves_ResolConstraint (as AppDef_ResConstraintOfMyGradientOfCompute) oracle.
// Uzawa: random constraint systems (rows <= columns, sometimes rank-deficient), equalities only (direct solve)
// or with inequalities (dual iteration; tolerances 1e-12..1e-2, 1..500 iterations). ResolConstraint: multi-lines
// of 1..2 3D curves or 1..3 2D curves, 4..20 points, Bezier degree 2..9, PassPoint / TangencyPoint constraints at
// random points (ends included), then ConstraintDerivative. Cases where OCCT's math_Crout fails (its Inverse is
// then undefined) are marked "ub" (1), as are those with more constraint rows than unknowns (3: math_Uzawa
// writes past its Errinit array) and any case whose child process crashes (2). 2D lines are generated only where
// OCCT reads its arrays in range (no 3D curves, PassPoints <= 2D curves). Only the first rows of
// InitialError are written (OCCT sizes it by the columns and leaves the rest uninitialised).
#include "approx_common.hxx"
#include <AppDef_ResConstraintOfMyGradientOfCompute.hxx>
#include <AppParCurves.hxx>
#include <AppParCurves_MultiCurve.hxx>
#include <AppParCurves_MultiPoint.hxx>
#include <AppParCurves_ConstraintCouple.hxx>
#include <AppDef_MultiLine.hxx>
#include <AppDef_MultiPointConstraint.hxx>
#include <math_Crout.hxx>
#include <math_Uzawa.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>
#include <memory>
#include <string>
#include <sys/wait.h>
#include <unistd.h>

using apx::V;
using apx::I;
static int nrec = 0;
static void emit(const apx::Obj &o) { std::printf("%s%s", nrec++ ? ",\n" : "", o.done().c_str()); }
static V mat(const math_Matrix &m) {
  V v;
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i) for (int j = m.LowerCol(); j <= m.UpperCol(); ++j) v.push_back(m(i, j));
  return v;
}
static V lowmat(const math_Matrix &m) {  // lower triangle only (Crout leaves the rest unset)
  V v;
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i) for (int j = m.LowerCol(); j <= i - m.LowerRow() + m.LowerCol(); ++j) v.push_back(m(i, j));
  return v;
}
static V vec(const math_Vector &x) { V v; for (int i = x.Lower(); i <= x.Upper(); ++i) v.push_back(x(i)); return v; }
static V head(const math_Vector &x, int n) { V v; for (int i = x.Lower(); i < x.Lower() + n; ++i) v.push_back(x(i)); return v; }
static bool croutFails(const math_Matrix &C) {
  int n = C.RowNumber();
  math_Matrix M(1, n, 1, n, 0.0);
  for (int i = 1; i <= n; i++)
    for (int j = 1; j <= i; j++) {
      M(i, j) = C(i, 1) * C(j, 1);
      for (int k = 2; k <= C.ColNumber(); k++) M(i, j) += C(i, k) * C(j, k);
    }
  math_Crout inv(M);
  return !inv.IsDone();
}

int main() {
  oracle::Rng r(0x52e5u);
  std::printf("{\"cases\":[\n");
  for (int c = 0; c < 600; ++c) {
    int nl = 1 + (int)(r.next() % 8), nc = nl + (int)(r.next() % 8);
    math_Matrix C(1, nl, 1, nc);
    for (int i = 1; i <= nl; ++i) for (int j = 1; j <= nc; ++j) C(i, j) = r.next() % 4 == 0 ? 0.0 : r.uniform(-3, 3);
    if (r.next() % 10 == 0 && nl > 1) for (int j = 1; j <= nc; ++j) C(nl, j) = 2.0 * C(1, j);  // rank-deficient
    math_Vector S(1, nl), X0(1, nc);
    for (int i = 1; i <= nl; ++i) S(i) = r.uniform(-5, 5);
    for (int i = 1; i <= nc; ++i) X0(i) = r.uniform(-5, 5);
    int nci = r.next() % 2 ? 0 : (int)(r.next() % (nl + 1));
    double epsx = std::pow(10.0, r.uniform(-12, -2)), epsc = std::pow(10.0, r.uniform(-10, -3));
    int nit = r.next() % 3 == 0 ? 1 + (int)(r.next() % 20) : 500;
    apx::Obj o;
    o.str("q", "uza").ia("n", {nl, nc, nl - nci, nci, nit}).a("c", mat(C)).a("s", vec(S)).a("x0", vec(X0)).a("eps", {epsx, epsc});
    if (nci == 0 && croutFails(C)) { o.i("ub", 1); emit(o); continue; }
    math_Uzawa U(C, S, X0, nl - nci, nci, epsx, epsc, nit);
    o.i("done", U.IsDone());
    math_Vector D(1, nl); U.Duale(D);
    o.a("d", vec(D));
    if (U.IsDone()) {
      o.a("v", vec(U.Value())).a("e", vec(U.Error())).a("e0", head(U.InitialError(), nl)).i("it", U.NbIterations());
      if (nci == 0) o.a("inv", lowmat(U.InverseCont()));
    }
    emit(o);
  }
  for (int c = 0; c < 700; ++c) {
    bool two = r.next() % 4 == 0;
    int nb3d = two ? 0 : 1 + (int)(r.next() % 2), nb2d = two ? 1 + (int)(r.next() % 3) : 0;
    int np = 4 + (int)(r.next() % 17), deg = 2 + (int)(r.next() % 8);
    // constraints: distinct indices
    std::vector<int> idx;
    for (int i = 1; i <= np; ++i) if (r.next() % 4 == 0 || i == 1 || i == np) idx.push_back(i);
    std::vector<int> kind;
    for (size_t i = 0; i < idx.size(); ++i) kind.push_back((int)(r.next() % 3));
    if (two) { int pass = 0; for (auto &k : kind) { if (k >= 1) { if (pass >= nb2d) k = 0; else pass++; } } }
    AppDef_MultiLine ML(np);
    V pts, tg;
    for (int i = 1; i <= np; ++i) {
      AppDef_MultiPointConstraint M(nb3d, nb2d);
      double t = (i - 1.0) / (np - 1);
      for (int k = 1; k <= nb3d; ++k) { gp_Pnt p(10 * t + r.uniform(-.3, .3), std::sin(3 * t + k) + r.uniform(-.3, .3), r.uniform(-1, 1)); M.SetPoint(k, p); pts.push_back(p.X()); pts.push_back(p.Y()); pts.push_back(p.Z()); }
      for (int k = 1; k <= nb2d; ++k) { gp_Pnt2d p(10 * t + r.uniform(-.3, .3), std::cos(2 * t + k) + r.uniform(-.3, .3)); M.SetPoint2d(nb3d + k, p); pts.push_back(p.X()); pts.push_back(p.Y()); }
      bool tang = false;
      for (size_t q = 0; q < idx.size(); ++q) if (idx[q] == i && kind[q] == 2) tang = true;
      if (tang) {
        for (int k = 1; k <= nb3d; ++k) { gp_Vec v(r.uniform(-1, 1), r.uniform(-1, 1), r.uniform(-1, 1)); if (r.next() % 3 == 0) v.SetCoord(1 + (int)(r.next() % 3), 3.0); M.SetTang(k, v); tg.push_back(i); tg.push_back(k); tg.push_back(v.X()); tg.push_back(v.Y()); tg.push_back(v.Z()); }
        for (int k = 1; k <= nb2d; ++k) { gp_Vec2d v(r.uniform(-1, 1), r.uniform(-1, 1)); M.SetTang2d(nb3d + k, v); tg.push_back(i); tg.push_back(nb3d + k); tg.push_back(v.X()); tg.push_back(v.Y()); tg.push_back(0); }
      }
      ML.SetValue(i, M);
    }
    occ::handle<NCollection_HArray1<AppParCurves_ConstraintCouple>> cons = new NCollection_HArray1<AppParCurves_ConstraintCouple>(1, (int)idx.size());
    I ci;
    for (size_t q = 0; q < idx.size(); ++q) { cons->SetValue((int)q + 1, AppParCurves_ConstraintCouple(idx[q], (AppParCurves_Constraint)kind[q])); ci.push_back(idx[q]); ci.push_back(kind[q]); }
    math_Vector U(1, np);
    V uu;
    for (int i = 1; i <= np; ++i) { U(i) = (i - 1.0) / (np - 1) + (i > 1 && i < np ? r.uniform(-0.3, 0.3) / (np - 1) : 0.0); uu.push_back(U(i)); }
    math_Matrix A(1, np, 1, deg + 1), DA(1, np, 1, deg + 1);
    AppParCurves::Bernstein(deg + 1, U, A, DA);
    AppParCurves_MultiCurve SC(deg + 1);
    V start;
    for (int j = 1; j <= deg + 1; ++j) {
      AppParCurves_MultiPoint MP(nb3d, nb2d);
      for (int k = 1; k <= nb3d; ++k) { gp_Pnt p(r.uniform(-5, 15), r.uniform(-3, 3), r.uniform(-3, 3)); MP.SetPoint(k, p); start.push_back(p.X()); start.push_back(p.Y()); start.push_back(p.Z()); }
      for (int k = 1; k <= nb2d; ++k) { gp_Pnt2d p(r.uniform(-5, 15), r.uniform(-3, 3)); MP.SetPoint2d(nb3d + k, p); start.push_back(p.X()); start.push_back(p.Y()); }
      SC.SetValue(j, MP);
    }
    double tol = std::pow(10.0, r.uniform(-9, -3));
    apx::Obj o;
    o.str("q", "res").ia("n", {nb3d, nb2d, np, deg}).ia("cons", ci).a("pts", pts).a("tg", tg).a("u", uu).a("start", start).f("tol", tol);
    {  // math_Uzawa sizes Errinit by the columns and fills it by the rows: heap overflow when rows > columns
      int npass = 0, ntan = 0;
      for (auto k : kind) { if (k >= 1) npass++; if (k >= 2) ntan++; }
      int ccol = nb3d * 3 + nb2d * 2;
      if (npass > 0 && ccol * npass + ntan * (ccol - 1) > ccol * (deg + 1)) { o.i("ub", 3); emit(o); continue; }
    }
    // OCCT can crash inside math_Uzawa when math_Crout fails (undefined Inverse): run the case in a child.
    auto run = [&]() -> std::string {
      std::unique_ptr<AppDef_ResConstraintOfMyGradientOfCompute> R(new AppDef_ResConstraintOfMyGradientOfCompute(ML, SC, 1, np, cons, A, DA, tol));
      // the Crout of Uzawa's direct branch: undefined when it fails
      bool anyPass = false;
      for (auto k : kind) if (k >= 1) anyPass = true;
      if (anyPass && croutFails(R->ConstraintMatrix())) { o.i("ub", 1); return o.done(); }
      o.i("done", R->IsDone()).a("cont", mat(R->ConstraintMatrix()));
      if (R->IsDone() && anyPass) {
        o.a("inv", mat(R->InverseMatrix())).a("d", vec(R->Duale()));
      }
      V poles;
      for (int j = 1; j <= deg + 1; ++j) {
        for (int k = 1; k <= nb3d; ++k) { gp_Pnt p = SC.Value(j).Point(k); poles.push_back(p.X()); poles.push_back(p.Y()); poles.push_back(p.Z()); }
        for (int k = 1; k <= nb2d; ++k) { gp_Pnt2d p = SC.Value(j).Point2d(nb3d + k); poles.push_back(p.X()); poles.push_back(p.Y()); }
      }
      o.a("poles", poles);
      if (R->IsDone() && anyPass) {
        const math_Matrix &DC = R->ConstraintDerivative(ML, U, deg, DA);
        o.a("dc", mat(DC)).a("cont2", mat(R->ConstraintMatrix()));
      }
      return o.done();
    };
    int fd[2];
    if (pipe(fd) != 0) return 1;
    std::fflush(stdout);
    pid_t pid = fork();
    if (pid == 0) {
      close(fd[0]);
      std::string out = run();
      size_t w = 0;
      while (w < out.size()) { ssize_t k = write(fd[1], out.data() + w, out.size() - w); if (k <= 0) break; w += (size_t)k; }
      _exit(0);
    }
    close(fd[1]);
    std::string got;
    char buf[65536];
    ssize_t k;
    while ((k = read(fd[0], buf, sizeof buf)) > 0) got.append(buf, (size_t)k);
    close(fd[0]);
    int st = 0;
    waitpid(pid, &st, 0);
    if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) { o.i("ub", 2); std::printf("%s%s", nrec++ ? ",\n" : "", o.done().c_str()); continue; }
    std::printf("%s%s", nrec++ ? ",\n" : "", got.c_str());
    continue;
    emit(o);
  }
  std::printf("\n]}\n");
  return 0;
}
