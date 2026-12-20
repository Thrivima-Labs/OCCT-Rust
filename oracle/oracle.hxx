// Tiny JSON writer for oracle programs. Doubles are printed with %.17g, which round-trips exactly: a Rust test
// parsing them gets the very bits OCCT computed. Non-finite values are written as strings "inf", "-inf", "nan".
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <string>
#include <vector>

namespace oracle {
inline std::string num(double v) {
  if (std::isnan(v)) return "\"nan\"";
  if (std::isinf(v)) return v > 0 ? "\"inf\"" : "\"-inf\"";
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", v);
  return b;
}
inline std::string arr(std::initializer_list<double> v) {
  std::string s = "[";
  bool f = true;
  for (double x : v) { if (!f) s += ","; s += num(x); f = false; }
  return s + "]";
}
inline std::string arr(const std::vector<double> &v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += num(v[i]); }
  return s + "]";
}
inline std::string str(const std::string &v) { return "\"" + v + "\""; }

/// Deterministic inputs: splitmix64, so every run (and every machine) gets the same cases.
struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed) {}
  uint64_t next() { uint64_t z = (s += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
  double uniform(double a, double b) { return a + (b - a) * ((next() >> 11) * (1.0 / 9007199254740992.0)); }
};

/// Streams `{"cases":[{...},{...}]}`: call begin(), case_(json) per case, end().
struct Out {
  bool first = true;
  void begin(const char *name) { std::printf("{\"oracle\":\"%s\",\"occt\":\"8.0.2\",\"cases\":[\n", name); }
  void case_(const std::string &json) { std::printf("%s%s", first ? "" : ",\n", json.c_str()); first = false; }
  void end() { std::printf("\n]}\n"); }
};
}  // namespace oracle
