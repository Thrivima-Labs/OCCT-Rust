// Benchmark for occt-extrema2 against OCCT 8.0.2 (pair: crates/occt-extrema2/examples/bench.rs). Same inputs: the
// 510 curve pairs of oracle/extrema2_cc.cpp (regenerated here with its generator; the Rust side reads them from
// goldens/extrema2_cc.json), Extrema_ExtCC on each "cc" record's ranges and tolerances. Prints
// "<op> <ns/op> <checksum>" with the best of 5 runs. Not a golden:
//   make -C oracle bin/extrema2_bench && oracle/bin/extrema2_bench
#define main extrema2_cc_main
#include "extrema2_cc.cpp"
#undef main
#include <chrono>

static volatile double sink;

struct Job {
  occ::handle<Geom_Curve> c1, c2;
  double a[6];
};

template <class F> static void bench(const char *name, int reps, const std::vector<Job> &jobs, const F &f) {
  double best = 1e300, sum = 0;
  for (int run = 0; run < 5; ++run) {
    auto t0 = std::chrono::steady_clock::now();
    double s = 0;
    for (int r = 0; r < reps; ++r)
      for (const Job &j : jobs) s += f(j);
    auto t1 = std::chrono::steady_clock::now();
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (double(reps) * jobs.size());
    if (ns < best) best = ns;
    sum = s;
  }
  sink = sum;
  std::printf("%-30s %11.0f  %.17e\n", name, best, sum);
}

int main() {
  Rng r(0xE2CC3);
  static const int kinds[] = {0, 0, 1, 1, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6};
  std::vector<Job> elem, ecc;
  for (int ki = 0; ki < 17; ++ki)
    for (int c = 0; c < 30; ++c) {
      int kind = kinds[ki];
      Pair P;
      V e1, e2;
      try {
        P = make(r, kind);
        encode(e1, P.c1);
        encode(e2, P.c2);
      } catch (const Standard_Failure &) {
        e1.clear(); e2.clear();
        P.c1 = new Geom_Line(ax1(r)); P.c2 = new Geom_Line(ax1(r));
        encode(e1, P.c1); encode(e2, P.c2);
      }
      Job j;
      j.c1 = ext::decode(e1);
      j.c2 = ext::decode(e2);
      GeomAdaptor_Curve A1(j.c1), A2(j.c2);
      j.a[0] = P.ranges ? P.u1 : A1.FirstParameter(); j.a[1] = P.ranges ? P.u2 : A1.LastParameter();
      j.a[2] = P.ranges ? P.v1 : A2.FirstParameter(); j.a[3] = P.ranges ? P.v2 : A2.LastParameter();
      j.a[4] = tolPick(r); j.a[5] = tolPick(r);
      (kind <= 3 ? elem : ecc).push_back(j);
    }
  auto run = [](const Job &j) {
    GeomAdaptor_Curve A1(j.c1), A2(j.c2);
    Extrema_ExtCC E(A1, A2, j.a[0], j.a[1], j.a[2], j.a[3], j.a[4], j.a[5]);
    return E.IsDone() && E.NbExt() > 0 ? E.SquareDistance(1) : 0.0;
  };
  bench("ExtCC line/conic, circles", 20, elem, run);
  bench("ExtCC Extrema_ECC", 1, ecc, run);
}
