// Goldens for occt-math linear algebra: math_Vector / math_Matrix arithmetic, math_Gauss, math_Crout, math_Jacobi,
// math_SVD, math_Householder, math_GaussLeastSquare, math_EigenValuesSearcher. Inputs are in each case; "r" is
// the flat list of every result in the order crates/occt-math/tests/linalg.rs recomputes it. Flags are 0/1.
#include "oracle.hxx"
#include <math_Crout.hxx>
#include <math_EigenValuesSearcher.hxx>
#include <math_Gauss.hxx>
#include <math_GaussLeastSquare.hxx>
#include <math_Householder.hxx>
#include <math_Jacobi.hxx>
#include <math_Matrix.hxx>
#include <math_Recipes.hxx>
#include <math_IntegerVector.hxx>
#include <math_SVD.hxx>
#include <math_Vector.hxx>
#include <NCollection_Array1.hxx>
#include <Standard_Failure.hxx>

using namespace oracle;
typedef std::vector<double> R;

static void pv(R &r, const math_Vector &v) { for (int i = v.Lower(); i <= v.Upper(); ++i) r.push_back(v(i)); }
static void pm(R &r, const math_Matrix &m) {
  for (int i = m.LowerRow(); i <= m.UpperRow(); ++i)
    for (int j = m.LowerCol(); j <= m.UpperCol(); ++j) r.push_back(m(i, j));
}
static R flat(const math_Matrix &m) { R r; pm(r, m); return r; }
static R flatv(const math_Vector &v) { R r; pv(r, v); return r; }

// kind: 0 well conditioned, 1 ill conditioned (graded Hilbert-like), 2 near singular, 3 singular.
static math_Matrix square(Rng &g, int n, int lr, int lc, int kind) {
  math_Matrix a(lr, lr + n - 1, lc, lc + n - 1);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double v;
      if (kind == 1) v = 1.0 / (i + j + 1.0) * (1.0 + 1e-3 * g.uniform(-1, 1));
      else v = g.uniform(-1, 1) + (kind == 0 && i == j ? n : 0.0);
      a(lr + i, lc + j) = v;
    }
  if (n >= 2 && kind >= 2) {
    // Last row = first row + second row (+ a tiny perturbation when near singular).
    for (int j = 0; j < n; ++j)
      a(lr + n - 1, lc + j) = a(lr, lc + j) + a(lr + 1, lc + j) + (kind == 2 ? 1e-13 * g.uniform(-1, 1) : 0.0);
  }
  return a;
}

int main() {
  Out o;
  o.begin("math_linalg");
  Rng g(0x6d61746831ull);
  const int lowers[] = {1, 0, -2, 5};
  // Vector arithmetic.
  for (int t = 0; t < 40; ++t) {
    int n = 1 + (int)(g.next() % 9);
    if (t % 10 == 9) n = 40;  // heap storage
    int l1 = lowers[g.next() % 4], l2 = lowers[g.next() % 4];
    math_Vector a(l1, l1 + n - 1), b(l2, l2 + n - 1);
    for (int i = 0; i < n; ++i) { a(l1 + i) = g.uniform(-10, 10); b(l2 + i) = g.uniform(-10, 10); }
    double s = g.uniform(-3, 3);
    R r;
    r.push_back(a.Norm()); r.push_back(a.Norm2()); r.push_back(a.Max()); r.push_back(a.Min());
    pv(r, a.Normalized());
    try { math_Vector inv = a.Inverse(); r.push_back(1); pv(r, inv); } catch (Standard_Failure &) { r.push_back(0); }
    pv(r, a.Multiplied(s)); pv(r, a.Divided(s));
    pv(r, a.Added(b)); pv(r, a.Subtracted(b)); r.push_back(a.Multiplied(b)); pv(r, a.Opposite());
    math_Vector c(a); c.Add(b); c.Multiply(s); c.Subtract(a); c.Divide(1.7); pv(r, c);
    c.Set(l1, l1, b.Slice(l2, l2)); pv(r, c);
    o.case_("{\"kind\":\"vec\",\"l1\":" + std::to_string(l1) + ",\"l2\":" + std::to_string(l2) + ",\"a\":" + arr(flatv(a)) +
            ",\"b\":" + arr(flatv(b)) + ",\"s\":" + num(s) + ",\"r\":" + arr(r) + "}");
  }
  // Square systems.
  const int sizes[] = {1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 20};
  for (int t = 0; t < 176; ++t) {
    int n = sizes[t % 11];
    int kind = (t / 11) % 4;
    int lr = lowers[g.next() % 4], lc = lowers[g.next() % 4], lb = lowers[g.next() % 4];
    math_Matrix a = square(g, n, lr, lc, kind);
    math_Vector b(lb, lb + n - 1);
    for (int i = 0; i < n; ++i) b(lb + i) = g.uniform(-5, 5);
    R r;
    // Matrix arithmetic.
    math_Matrix bm = square(g, n, lc, lr, 0);
    pm(r, a.Multiplied(bm)); pm(r, a.TMultiply(a)); pm(r, a.Transposed()); pm(r, a.Added(a)); pm(r, a.Subtracted(a.Multiplied(0.5)));
    pv(r, a.Multiplied(b)); pv(r, b.Multiplied(a.Transposed()));
    { math_Matrix p(lr, lr + n - 1, lr, lr + n - 1); p.Multiply(a, bm); pm(r, p); }
    { math_Vector v(1, n); v.Multiply(a, b); pv(r, v); v.TMultiply(a, b); pv(r, v); v.Multiply(b, a.Transposed()); pv(r, v); }
    r.push_back(a.Determinant());
    try { pm(r, a.Inverse()); r.push_back(1); } catch (Standard_Failure &) { r.push_back(0); }
    // Gauss.
    math_Gauss ga(a);
    r.push_back(ga.IsDone());
    if (ga.IsDone()) {
      math_Vector x(lc, lc + n - 1); ga.Solve(b, x); pv(r, x);
      r.push_back(ga.Determinant());
      math_Matrix inv(lc, lc + n - 1, lr, lr + n - 1); ga.Invert(inv); pm(r, inv);
    }
    // SVD.
    math_SVD sv(a);
    r.push_back(sv.IsDone());
    if (sv.IsDone()) {
      math_Vector x(1, n); sv.Solve(b, x); pv(r, x);
      math_Matrix pi(1, n, 1, n); sv.PseudoInverse(pi); pm(r, pi);
    }
    // Symmetric S = A^T A + I: Crout, Jacobi.
    math_Matrix sym = a.TMultiply(a);
    for (int i = 0; i < n; ++i) sym(sym.LowerRow() + i, sym.LowerCol() + i) += (kind == 3 ? 0.0 : 1.0);
    math_Crout cr(sym);
    r.push_back(cr.IsDone());
    if (cr.IsDone()) {
      math_Vector x(1, n); cr.Solve(b, x); pv(r, x); r.push_back(cr.Determinant());
      // Only the lower triangle of the inverse is written; OCCT leaves the rest uninitialised.
      const math_Matrix &ci = cr.Inverse();
      for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) r.push_back(ci(ci.LowerRow() + i, ci.LowerCol() + j));
    }
    math_Jacobi jc(sym);
    r.push_back(jc.IsDone());
    if (jc.IsDone()) { pv(r, jc.Values()); pm(r, jc.Vectors()); }
    // Householder, least squares (square case).
    math_Householder hh(a, b);
    r.push_back(hh.IsDone());
    if (hh.IsDone()) { math_Vector x(1, n); hh.Value(x); pv(r, x); }
    math_GaussLeastSquare gl(a);
    r.push_back(gl.IsDone());
    if (gl.IsDone()) { math_Vector x(1, n); gl.Solve(b, x); pv(r, x); }
    o.case_("{\"kind\":\"square\",\"n\":" + std::to_string(n) + ",\"type\":" + std::to_string(kind) + ",\"lr\":" + std::to_string(lr) +
            ",\"lc\":" + std::to_string(lc) + ",\"lb\":" + std::to_string(lb) + ",\"a\":" + arr(flat(a)) + ",\"bm\":" + arr(flat(bm)) +
            ",\"b\":" + arr(flatv(b)) + ",\"r\":" + arr(r) + "}");
  }
  // Rectangular: least squares and SVD.
  for (int t = 0; t < 60; ++t) {
    int n = 1 + (int)(g.next() % 6);
    int m = n + (int)(g.next() % 7);
    bool wide = t % 5 == 4;
    if (wide) { int k = m; m = n; n = k; }
    int lr = lowers[g.next() % 4], lc = lowers[g.next() % 4];
    math_Matrix a(lr, lr + m - 1, lc, lc + n - 1);
    for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) a(lr + i, lc + j) = g.uniform(-2, 2);
    math_Vector b(1, m);
    for (int i = 1; i <= m; ++i) b(i) = g.uniform(-3, 3);
    math_Matrix bb(1, m, 1, 2);
    for (int i = 1; i <= m; ++i) { bb(i, 1) = g.uniform(-1, 1); bb(i, 2) = g.uniform(-1, 1); }
    R r;
    math_SVD sv(a);
    r.push_back(sv.IsDone());
    if (sv.IsDone()) {
      math_Vector x(1, n); sv.Solve(b, x); pv(r, x);
      math_Matrix pi(1, n, 1, m); sv.PseudoInverse(pi); pm(r, pi);
    }
    if (m >= n) {
      math_Householder hh(a, b);
      r.push_back(hh.IsDone());
      if (hh.IsDone()) { math_Vector x(1, n); hh.Value(x); pv(r, x); }
      // math_Householder(A, matrix B) indexes Q from column 1 although Q takes A's column bounds: OCCT reads
      // out of range unless A.LowerCol() == 1, so give it a copy based at column 1.
      math_Matrix a1(lr, lr + m - 1, 1, n);
      for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) a1(lr + i, 1 + j) = a(lr + i, lc + j);
      math_Householder hm(a1, bb);
      r.push_back(hm.IsDone());
      if (hm.IsDone()) pm(r, hm.AllValues());
      math_GaussLeastSquare gl(a);
      r.push_back(gl.IsDone());
      if (gl.IsDone()) { math_Vector x(1, n); gl.Solve(b, x); pv(r, x); }
    }
    o.case_("{\"kind\":\"rect\",\"m\":" + std::to_string(m) + ",\"n\":" + std::to_string(n) + ",\"lr\":" + std::to_string(lr) +
            ",\"lc\":" + std::to_string(lc) + ",\"a\":" + arr(flat(a)) + ",\"b\":" + arr(flatv(b)) + ",\"bb\":" + arr(flat(bb)) +
            ",\"r\":" + arr(r) + "}");
  }
  // The rest of the math_Matrix / math_Vector API and the block math_Householder.
  for (int t = 0; t < 60; ++t) {
    int n = 2 + t % 5;
    if (t % 10 == 9) n = 9;  // heap storage
    int lr = lowers[g.next() % 4], lc = lowers[g.next() % 4], lb = lowers[g.next() % 4];
    math_Matrix a = square(g, n, lr, lc, 0), bm = square(g, n, lr, lc, 0);
    math_Vector v(lb, lb + n - 1), w(lb, lb + n - 1);
    for (int i = 0; i < n; ++i) { v(lb + i) = g.uniform(-3, 3); w(lb + i) = g.uniform(-3, 3); }
    double s = g.uniform(0.5, 2) * (t % 2 ? 1 : -1);
    R r;
    { math_Matrix m(a); m.Divide(s); pm(r, m); }
    pm(r, a.Divided(s)); pm(r, a.Opposite()); pm(r, a.TMultiplied(s));
    { math_Matrix m(a); m.Multiply(s); m.Add(bm); m.Subtract(a); pm(r, m); }
    { math_Matrix m(a); math_Matrix sub(1, n - 1, 1, n - 1);
      for (int i = 1; i < n; ++i) for (int j = 1; j < n; ++j) sub(i, j) = bm(lr + i - 1, lc + j - 1);
      m.Set(lr + 1, lr + n - 1, lc, lc + n - 2, sub); pm(r, m); }
    { math_Matrix m(a); try { m.SetDiag(s); r.push_back(1); } catch (Standard_Failure &) { r.push_back(0); } pm(r, m);
      try { m.Transpose(); r.push_back(1); r.push_back(m.LowerRow()); r.push_back(m.LowerCol()); pm(r, m); } catch (Standard_Failure &) { r.push_back(0); } }
    { math_Matrix m(a); m.Invert(); pm(r, m); }
    { math_Matrix m(a); m.Multiply(bm); pm(r, m); }
    { math_Matrix m(lr, lr + n - 1, lc, lc + n - 1); m.TMultiply(a, bm); pm(r, m); }
    { math_Matrix m(a); m.SetRow(lr, v); m.SetCol(lc + n - 1, w); pm(r, m); pv(r, m.Row(lr + 1)); pv(r, m.Col(lc));
      m.SwapRow(lr, lr + n - 1); m.SwapCol(lc, lc + 1); pm(r, m); }
    { // The outer product indexes the vectors with the matrix bounds: give them those bounds.
      math_Vector vr(lr, lr + n - 1), wc(lc, lc + n - 1);
      for (int i = 0; i < n; ++i) { vr(lr + i) = v(lb + i); wc(lc + i) = w(lb + i); }
      math_Matrix m(lr, lr + n - 1, lc, lc + n - 1); m.Multiply(vr, wc); pm(r, m); m.Add(a, bm); pm(r, m); m.Subtract(a, bm); pm(r, m); }
    { math_Vector u(v); try { u.Invert(); r.push_back(1); } catch (Standard_Failure &) { r.push_back(0); } pv(r, u); pv(r, v.TMultiplied(s));
      u.TMultiply(w, a); pv(r, u); u.Add(v, w); pv(r, u); u.Subtract(v, w); pv(r, u); u.Multiply(s, w); pv(r, u);
      u.Normalize(); pv(r, u); }
    // Block Householder on rows lr..lr+n-1 and columns lc+1..lc+n-1 of A, right-hand sides B (n x 2, 1-based).
    { math_Matrix bb(1, n, 1, 2);
      for (int i = 1; i <= n; ++i) { bb(i, 1) = v(lb + i - 1); bb(i, 2) = w(lb + i - 1); }
      math_Householder h(a, bb, lr, lr + n - 1, lc + 1, lc + n - 1);
      r.push_back(h.IsDone()); if (h.IsDone()) pm(r, h.AllValues()); }
    o.case_("{\"kind\":\"ops\",\"n\":" + std::to_string(n) + ",\"lr\":" + std::to_string(lr) + ",\"lc\":" + std::to_string(lc) +
            ",\"lb\":" + std::to_string(lb) + ",\"s\":" + num(s) + ",\"a\":" + arr(flat(a)) + ",\"bm\":" + arr(flat(bm)) +
            ",\"v\":" + arr(flatv(v)) + ",\"w\":" + arr(flatv(w)) + ",\"r\":" + arr(r) + "}");
  }
  // Skyline (profile) storage: DACTCL_Decompose / DACTCL_Solve of math_Recipes.
  for (int t = 0; t < 40; ++t) {
    int n = 1 + t % 9;
    math_IntegerVector ix(1, n);
    R heights;
    int pos = 0;
    for (int j = 1; j <= n; ++j) {
      int h = (t % 3 == 0) ? j : 1 + (int)(g.next() % j);  // full or random profile
      pos += h; ix(j) = pos; heights.push_back(h);
    }
    math_Vector a(1, pos), b(1, n);
    // Diagonally dominant entries: column j holds rows j - h + 1 .. j, diagonal last.
    for (int j = 1; j <= n; ++j) {
      int h = (int)heights[j - 1];
      for (int k = 0; k < h; ++k) a(ix(j) - h + 1 + k) = (k == h - 1) ? n + g.uniform(0.5, 2) : g.uniform(-1, 1);
      b(j) = g.uniform(-3, 3);
    }
    if (t % 13 == 12) a(ix(n)) = 0.0;  // a null pivot
    R a0 = flatv(a), b0 = flatv(b), r;
    r.push_back(DACTCL_Decompose(a, ix, 1e-20));
    pv(r, a);
    r.push_back(DACTCL_Solve(a, b, ix, 1e-20));
    pv(r, b);
    o.case_("{\"kind\":\"skyline\",\"h\":" + arr(heights) + ",\"a\":" + arr(a0) + ",\"b\":" + arr(b0) + ",\"r\":" + arr(r) + "}");
  }
  // Symmetric tridiagonal eigenproblems.
  for (int t = 0; t < 40; ++t) {
    int n = 1 + t % 12;
    if (t >= 36) n = 30 + t;
    NCollection_Array1<double> d(1, n), e(1, n);
    for (int i = 1; i <= n; ++i) { d(i) = g.uniform(-4, 4); e(i) = (i == 1 ? 0.0 : g.uniform(-2, 2)); }
    if (t % 7 == 3) for (int i = 1; i <= n; ++i) d(i) = 1.0;  // repeated eigenvalues
    R dd, ee, r;
    for (int i = 1; i <= n; ++i) { dd.push_back(d(i)); ee.push_back(e(i)); }
    math_EigenValuesSearcher es(d, e);
    r.push_back(es.IsDone());
    if (es.IsDone())
      for (int i = 1; i <= n; ++i) { r.push_back(es.EigenValue(i)); pv(r, es.EigenVector(i)); }
    o.case_("{\"kind\":\"tridiag\",\"d\":" + arr(dd) + ",\"e\":" + arr(ee) + ",\"r\":" + arr(r) + "}");
  }
  o.end();
}
