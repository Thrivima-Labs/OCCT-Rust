// TopLoc_Location algebra: random sequences of Multiplied / Divided / Predivided / Powered / Inverted over a pool
// of locations made from a few datums. Each case is one operation on pool entries and records the result's item
// list (datum id, power), its Transformation and IsEqual against another pool entry. The Rust test replays the
// operations on the same pool.
#include "topo_common.hxx"
#include <vector>

using namespace topo;

int main() {
  oracle::Rng r(0x70910c);
  oracle::Out out;
  out.begin("topo_loc");
  Ids ids;
  const int ND = 7;
  std::vector<DatumSpec> specs;
  std::vector<occ::handle<TopLoc_Datum3D>> datums;
  for (int i = 0; i < ND; ++i) {
    DatumSpec s = random_spec(r, i == 5);
    if (i == 6) s = specs[1];  // same transformation as datum 1, but another datum: must not be equal to it
    specs.push_back(s);
    datums.push_back(new TopLoc_Datum3D(s.make()));
    ids.did(datums.back(), true);
  }
  {
    std::string d = "{\"datums\":[";
    for (int i = 0; i < ND; ++i) d += (i ? "," : "") + specs[i].json();
    out.case_(d + "]}");
  }
  std::vector<TopLoc_Location> pool;
  pool.push_back(TopLoc_Location());
  for (int i = 0; i < ND; ++i) pool.push_back(TopLoc_Location(datums[i]));
  const char *names[] = {"mul", "div", "prediv", "pow", "inv"};
  for (int k = 0; k < 3000; ++k) {
    int op = (int)(r.next() % 5);
    int a = (int)(r.next() % pool.size());
    int b = (r.next() % 8 == 0) ? a : (int)(r.next() % pool.size());
    int p = (int)(r.next() % 9) - 4;
    TopLoc_Location x;
    switch (op) {
      case 0: x = pool[a].Multiplied(pool[b]); break;
      case 1: x = pool[a].Divided(pool[b]); break;
      case 2: x = pool[a].Predivided(pool[b]); break;
      case 3: x = pool[a].Powered(p); break;
      default: x = pool[a].Inverted(); break;
    }
    int len = 0;
    for (TopLoc_Location y = x; !y.IsIdentity(); y = y.NextLocation()) ++len;
    int keep = len <= 12 ? 1 : 0;
    int c = (int)(r.next() % (pool.size() + 1));
    if (c == (int)pool.size()) c = a;
    std::string s = "{\"op\":\"" + std::string(names[op]) + "\",\"a\":" + std::to_string(a) + ",\"b\":" +
                    std::to_string(b) + ",\"p\":" + std::to_string(p) + ",\"keep\":" + std::to_string(keep) +
                    ",\"items\":" + ids.loc(x) + ",\"trsf\":" + trsf(x.Transformation()) +
                    ",\"identity\":" + std::to_string(x.IsIdentity() ? 1 : 0) + ",\"c\":" + std::to_string(c) +
                    ",\"eq\":" + std::to_string(x.IsEqual(pool[c]) ? 1 : 0) +
                    ",\"neq\":" + std::to_string(x.IsDifferent(pool[c]) ? 1 : 0) + "}";
    out.case_(s);
    if (keep) pool.push_back(x);
  }
  out.end();
}
