// GeomAPI_Interpolate / Geom2dAPI_Interpolate (occt-approx, crates/occt-approx/tests/interp.rs).
// Each case: "d" dimension, "pts" flat points, "per" periodic, "tol", optional "par" (given parameters),
// "load" 0 none / 1 end tangents / 2 tangent array with flags "fl", "tan" flat tangents, "sc" scale.
// Output: "e": stage of the OCCT throw (1 constructor, 2 Load, 3 Perform, 4 Curve) or the curve: "done", "deg",
// "cper", "poles", "knots", "mults".
#include "approx_common.hxx"
#include <GeomAPI_Interpolate.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <NCollection_HArray1.hxx>
#include <cstdlib>
#include <BSplCLib.hxx>
#include <math_Matrix.hxx>

using namespace apx;

// BSplCLib::BuildBSpMatrix writes outside its row (heap corruption, see occt-bspl.md item 9) when a row's first
// non-zero basis function falls outside the band. GeomAPI_Interpolate reaches it with runs of interior tangent
// constraints. This rebuilds the arrays Perform gives BSplCLib::Interpolate (degree-3 branches) and tests that
// condition, so such cases are recorded as "ub":1 instead of being run.
static bool interp_ub(const V &mp, int n, bool per, bool treq, const std::vector<bool> &flags) {
  const int degree = 3;
  if (per && n == 2 && !treq) return false;
  if (!per && !treq && n <= 3) return false;
  V parameters, flatknots;
  I contact;
  if (per) {
    double period = mp.back() - mp.front();
    int np = (int)mp.size();
    flatknots = {mp[np - 2] - period, mp[np - 2] - period, mp[0], mp[0]};
    parameters = {mp[0], mp[0]};
    contact = {0, 1};
    if (treq) {
      for (int ii = 2; ii <= n; ++ii) {
        parameters.push_back(mp[ii - 1]); flatknots.push_back(mp[ii - 1]); contact.push_back(0);
        if (flags[ii - 1]) { parameters.push_back(mp[ii - 1]); flatknots.push_back(mp[ii - 1]); contact.push_back(1); }
      }
    } else {
      for (int ii = 2; ii <= np; ++ii) { parameters.push_back(mp[ii - 1]); contact.push_back(0); }
      for (int ii = 1; ii <= np; ++ii) flatknots.push_back(mp[ii - 1]);
      flatknots.resize(4 + n - 1);
    }
    // The last two rows (tangent and point at the end); the flat knots end with the period-shifted pair.
    int num_poles = (int)parameters.size() + 2;
    if (!treq) num_poles = n + 3;
    parameters.resize(num_poles, 0.0); contact.resize(num_poles, 0);
    contact[num_poles - 2] = 1;
    parameters[num_poles - 2] = mp.back();
    parameters[num_poles - 1] = mp.back();
    flatknots.resize(num_poles + degree + 1, 0.0);
    for (int ii = 1; ii <= 2; ++ii) {
      flatknots[num_poles + ii - 1] = mp.back();
      flatknots[num_poles + 2 + ii - 1] = mp[1] + period;
    }
    if (!treq) {
      // OCCT: flatknots(degree + 1 ...) = all parameters; poles 3.. = points.
      for (int ii = 1; ii <= np; ++ii) flatknots[degree + ii - 1] = mp[ii - 1];
    }
  } else {
    int num_poles = n + 2;
    if (treq) for (int ii = 2; ii < n; ++ii) if (flags[ii - 1]) num_poles++;
    flatknots.assign(num_poles + degree + 1, 0.0);
    parameters.assign(num_poles, 0.0);
    contact.assign(num_poles, 0);
    for (int ii = 1; ii <= degree + 1; ++ii) { flatknots[ii - 1] = mp[0]; flatknots[ii + num_poles - 1] = mp[n - 1]; }
    contact[1] = 1;
    parameters[0] = parameters[1] = mp[0];
    if (treq) {
      int index = 3, index3 = degree + 2;
      for (int ii = 2; ii < n; ++ii) {
        parameters[index - 1] = mp[ii - 1]; flatknots[index3 - 1] = mp[ii - 1]; index++; index3++;
        if (flags[ii - 1]) { contact[index - 1] = 1; flatknots[index3 - 1] = mp[ii - 1]; parameters[index - 1] = mp[ii - 1]; index++; index3++; }
      }
    } else {
      for (int ii = 1; ii <= n; ++ii) parameters[ii] = mp[ii - 1];
      for (int ii = 1; ii <= n; ++ii) flatknots[degree + ii - 1] = mp[ii - 1];
    }
    contact[num_poles - 2] = 1;
    parameters[num_poles - 1] = parameters[num_poles - 2] = mp[n - 1];
  }
  int np = (int)parameters.size();
  NCollection_Array1<double> fk(1, (int)flatknots.size());
  for (size_t k = 0; k < flatknots.size(); ++k) fk.SetValue((int)k + 1, flatknots[k]);
  math_Matrix basis(1, 26, 1, 26);
  for (int i = 1; i <= np; ++i) {
    int first = 0;
    if (contact[i - 1] >= degree + 1) return true;
    if (BSplCLib::EvalBsplineBasis(contact[i - 1], degree + 1, fk, parameters[i - 1], first, basis) != 0) return false;
    int index = degree + 1 + first - i;
    if (std::getenv("APX_DBG")) std::fprintf(stderr, "row %d u %.17g co %d first %d index %d\n", i, parameters[i - 1], contact[i - 1], first, index);
    if (index < 1 || index + degree > 2 * degree + 1) return true;
  }
  return false;
}

template <int DIM> struct Tr;
template <> struct Tr<3> {
  using P = gp_Pnt; using Vv = gp_Vec; using API = GeomAPI_Interpolate; using C = Geom_BSplineCurve;
  static P p(const V &a, size_t i) { return P(a[3 * i], a[3 * i + 1], a[3 * i + 2]); }
  static Vv v(const V &a, size_t i) { return Vv(a[3 * i], a[3 * i + 1], a[3 * i + 2]); }
  static void put(V &o, const P &q) { o.push_back(q.X()); o.push_back(q.Y()); o.push_back(q.Z()); }
};
template <> struct Tr<2> {
  using P = gp_Pnt2d; using Vv = gp_Vec2d; using API = Geom2dAPI_Interpolate; using C = Geom2d_BSplineCurve;
  static P p(const V &a, size_t i) { return P(a[2 * i], a[2 * i + 1]); }
  static Vv v(const V &a, size_t i) { return Vv(a[2 * i], a[2 * i + 1]); }
  static void put(V &o, const P &q) { o.push_back(q.X()); o.push_back(q.Y()); }
};

template <int DIM>
std::string run(const V &pts, bool per, double tol, const V *par, int load, const V &tan, const I &fl, bool sc) {
  using T = Tr<DIM>;
  int n = (int)pts.size() / DIM;
  Obj o;
  o.i("d", DIM).a("pts", pts).i("per", per).f("tol", tol);
  if (par) o.a("par", *par);
  o.i("load", load).a("tan", tan).ia("fl", fl).i("sc", sc);
  if (std::getenv("APX_TRACE")) std::fprintf(stderr, "%s\n", o.s.c_str());
  int stage = 1;
  try {
    occ::handle<NCollection_HArray1<typename T::P>> hp = new NCollection_HArray1<typename T::P>(1, n);
    for (int k = 0; k < n; ++k) hp->SetValue(k + 1, T::p(pts, k));
    std::unique_ptr<typename T::API> api;
    if (par && !per && (int)par->size() != n) {
      // OCCT does not check the parameter count of a non-periodic interpolation: Perform then reads or writes
      // past its arrays. Recorded as undefined behaviour, not run.
      o.i("ub", 2);
      return o.done();
    }
    if (par) {
      occ::handle<NCollection_HArray1<double>> hpar = new NCollection_HArray1<double>(1, (int)par->size());
      for (size_t k = 0; k < par->size(); ++k) hpar->SetValue((int)k + 1, (*par)[k]);
      api.reset(new typename T::API(hp, hpar, per, tol));
    } else {
      api.reset(new typename T::API(hp, per, tol));
    }
    stage = 2;
    if (load == 1) {
      api->Load(T::v(tan, 0), T::v(tan, 1), sc);
    } else if (load == 2) {
      NCollection_Array1<typename T::Vv> tv(1, n);
      occ::handle<NCollection_HArray1<bool>> hf = new NCollection_HArray1<bool>(1, n);
      for (int k = 0; k < n; ++k) { tv.SetValue(k + 1, T::v(tan, k)); hf->SetValue(k + 1, fl[k] != 0); }
      api->Load(tv, hf, sc);
    }
    stage = 3;
    {
      V mp;
      if (par) mp = *par;
      else {
        mp.push_back(0.0);
        for (int k = 0; k + 1 < n; ++k) mp.push_back(mp.back() + T::p(pts, k).Distance(T::p(pts, k + 1)));
        if (per) mp.push_back(mp.back() + T::p(pts, n - 1).Distance(T::p(pts, 0)));
      }
      std::vector<bool> flags(n, false);
      if (load == 1) { flags[0] = flags[n - 1] = true; }
      if (load == 2) for (int k = 0; k < n; ++k) flags[k] = fl[k] != 0;
      if (interp_ub(mp, n, per, load != 0, flags)) { o.i("ub", 1); return o.done(); }
    }
    api->Perform();
    o.i("done", api->IsDone());
    if (api->IsDone()) {
      stage = 4;
      occ::handle<typename T::C> c = api->Curve();
      V poles, knots;
      I mults;
      for (int k = 1; k <= c->NbPoles(); ++k) T::put(poles, c->Pole(k));
      for (int k = 1; k <= c->NbKnots(); ++k) { knots.push_back(c->Knot(k)); mults.push_back(c->Multiplicity(k)); }
      o.i("deg", c->Degree()).i("cper", c->IsPeriodic()).a("poles", poles).a("knots", knots).ia("mults", mults);
    }
  } catch (Standard_Failure &) {
    o.i("e", stage);
  }
  return o.done();
}

int main() {
  oracle::Rng r(0xA9910C01);
  oracle::Out out;
  out.begin("approx_interp");
  for (int dim = 2; dim <= 3; ++dim) {
    for (int c = 0; c < 1400; ++c) {
      int sel = (int)(r.next() % 10);
      int n = sel < 3 ? 2 + (int)(r.next() % 3) : 2 + (int)(r.next() % 40);
      int kind = (int)(r.next() % 7);
      bool per = r.uniform(0, 1) < 0.35;
      double tol = r.uniform(0, 1) < 0.1 ? 0.0 : (r.uniform(0, 1) < 0.5 ? 1e-7 : r.uniform(1e-6, 0.5));
      if (kind == 5) per = r.uniform(0, 1) < 0.7;
      V pts = points(r, n, dim, kind, kind == 4 ? (tol > 0 ? tol : 1e-7) : tol);
      // Sometimes make two points coincide or come within the tolerance (a throw in the constructor).
      if (r.uniform(0, 1) < 0.04 && n > 2) {
        int k = 1 + (int)(r.next() % (n - 1));
        for (int d = 0; d < dim; ++d) pts[k * dim + d] = pts[(k - 1) * dim + d] + (d == 0 ? tol * r.uniform(0, 1.5) : 0.0);
      }
      V par;
      bool usepar = r.uniform(0, 1) < 0.35;
      if (usepar) {
        int np = n + (per ? 1 : 0);
        if (r.uniform(0, 1) < 0.03) np += (r.uniform(0, 1) < 0.5 ? 1 : -1);
        double t = r.uniform(-5, 5);
        int mode = (int)(r.next() % 4);
        for (int k = 0; k < np; ++k) {
          par.push_back(t);
          t += mode == 0 ? 1.0 : mode == 1 ? std::pow(10.0, r.uniform(-6, 2)) : mode == 2 ? r.uniform(0.1, 1) : (r.uniform(0, 1) < 0.03 ? 0.0 : r.uniform(1e-3, 3));
        }
      }
      int load = (int)(r.next() % 3);
      V tan;
      I fl;
      if (load == 1) {
        for (int k = 0; k < 2 * dim; ++k) tan.push_back(r.uniform(0, 1) < 0.02 ? 0.0 : r.uniform(-3, 3));
      } else if (load == 2) {
        for (int k = 0; k < n; ++k) {
          int f = r.uniform(0, 1) < 0.4;
          fl.push_back(f);
          for (int d = 0; d < dim; ++d) tan.push_back(r.uniform(0, 1) < 0.01 ? 0.0 : r.uniform(-3, 3));
        }
      }
      bool sc = r.uniform(0, 1) < 0.5;
      static long idx = -1, only = std::getenv("APX_ONLY") ? std::atol(std::getenv("APX_ONLY")) : -1;
      ++idx;
      if (only >= 0 && idx != only) continue;
      static long from = std::getenv("APX_FROM") ? std::atol(std::getenv("APX_FROM")) : 0;
      if (idx < from) continue;
      std::string s = dim == 3 ? run<3>(pts, per, tol, usepar ? &par : nullptr, load, tan, fl, sc)
                               : run<2>(pts, per, tol, usepar ? &par : nullptr, load, tan, fl, sc);
      out.case_(s);
    }
  }
  out.end();
}
