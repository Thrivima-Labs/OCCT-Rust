// Goldens for occt-math math_TrigonometricFunctionRoots: a cos^2 + 2b cos sin + c cos + d sin + e = 0 on a range,
// with random and degenerate coefficients and finite, half-infinite and infinite bounds.
#include "oracle.hxx"
#include <math_TrigonometricFunctionRoots.hxx>
#include <Precision.hxx>

using namespace oracle;
typedef std::vector<double> R;

int main() {
  Out o;
  o.begin("math_trig");
  Rng g(0x7472696721ull);
  for (int t = 0; t < 1200; ++t) {
    double c5[5];
    for (int i = 0; i < 5; ++i) c5[i] = g.uniform(-2, 2);
    int pat = t % 12;
    switch (pat) {
      case 1: c5[0] = c5[1] = c5[2] = 0; break;              // d sin + e
      case 2: c5[0] = c5[1] = c5[3] = 0; break;              // c cos + e
      case 3: c5[0] = c5[1] = 0; break;                      // c cos + d sin + e
      case 4: c5[0] = c5[4] = c5[2] = 0; break;              // 2b cos sin + d sin
      case 5: c5[0] = c5[4] = c5[3] = 0; break;              // 2b cos sin + c cos
      case 6: c5[4] = c5[2] - c5[0]; break;                  // a - c + e = 0: root at pi
      case 7: c5[0] = c5[1] = c5[2] = c5[3] = 0; if (t % 24 == 7) c5[4] = 0; break;  // constant
      case 8: c5[2] = c5[3] = 0; c5[4] = -c5[0]; break;      // a cos^2 + 2b cs - a: tangent roots
      case 9: c5[1] = 0; c5[3] = 0; c5[4] = -(c5[0] + c5[2]); break;  // root at 0
      default: break;
    }
    double inf, sup;
    switch (t % 5) {
      case 0: inf = RealFirst(); sup = RealLast(); break;
      case 1: inf = g.uniform(-7, 7); sup = RealLast(); break;
      case 2: inf = RealFirst(); sup = g.uniform(-7, 7); break;
      case 3: inf = g.uniform(-10, 10); sup = inf + g.uniform(0.1, 5); break;
      default: inf = g.uniform(-10, 10); sup = inf + g.uniform(6, 20); break;
    }
    R r;
    math_TrigonometricFunctionRoots tr(c5[0], c5[1], c5[2], c5[3], c5[4], inf, sup);
    r.push_back(tr.IsDone());
    r.push_back(tr.InfiniteRoots());
    if (tr.IsDone() && !tr.InfiniteRoots()) {
      r.push_back(tr.NbSolutions());
      for (int i = 1; i <= tr.NbSolutions(); ++i) r.push_back(tr.Value(i));
    }
    if (pat == 1) {
      math_TrigonometricFunctionRoots t2(c5[3], c5[4], inf, sup);
      r.push_back(t2.IsDone()); r.push_back(t2.InfiniteRoots());
      if (t2.IsDone() && !t2.InfiniteRoots()) { r.push_back(t2.NbSolutions()); for (int i = 1; i <= t2.NbSolutions(); ++i) r.push_back(t2.Value(i)); }
    }
    if (pat == 3) {
      math_TrigonometricFunctionRoots t3(c5[2], c5[3], c5[4], inf, sup);
      r.push_back(t3.IsDone()); r.push_back(t3.InfiniteRoots());
      if (t3.IsDone() && !t3.InfiniteRoots()) { r.push_back(t3.NbSolutions()); for (int i = 1; i <= t3.NbSolutions(); ++i) r.push_back(t3.Value(i)); }
    }
    o.case_("{\"pat\":" + std::to_string(pat) + ",\"c\":" + arr(R(c5, c5 + 5)) + ",\"inf\":" + num(inf) + ",\"sup\":" + num(sup) +
            ",\"r\":" + arr(r) + "}");
  }
  o.end();
}
