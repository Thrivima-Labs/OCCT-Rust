// TopoDS_Builder and TopoDS_Shape semantics on random scripts: Make*, Add (with its Free/compatibility checks and
// the child stored relative to a REVERSED or located parent), Remove, Reverse/Complement/Compose/Oriented,
// Moved/Located (with the scale check), EmptyCopied, flag setters. Every executed operation is printed with its
// result; at the end of each script every shape of the pool is described: flags, children through TopoDS_Iterator
// (all four cumOri/cumLoc combinations), TopExp_Explorer for every type, and IsPartner/IsSame/IsEqual on pairs.
// The Rust test executes the same operations and must print the same thing.
#include "topo_common.hxx"
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_CompSolid.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_FrozenShape.hxx>
#include <TopoDS_UnCompatibleShapes.hxx>
#include <Standard_DomainError.hxx>
#include <vector>

using namespace topo;

static TopoDS_Shape make(int k, int n) {
  BRep_Builder B;
  switch (k) {
    case 0: { TopoDS_Compound c; B.MakeCompound(c); return c; }
    case 1: { TopoDS_CompSolid c; B.MakeCompSolid(c); return c; }
    case 2: { TopoDS_Solid c; B.MakeSolid(c); return c; }
    case 3: { TopoDS_Shell c; B.MakeShell(c); return c; }
    case 4: { TopoDS_Face c; B.MakeFace(c); return c; }
    case 5: { TopoDS_Wire c; B.MakeWire(c); return c; }
    case 6: { TopoDS_Edge c; B.MakeEdge(c); return c; }
    default: { TopoDS_Vertex c; B.MakeVertex(c, gp_Pnt(n, 0, 0), 1e-7); return c; }
  }
}

static void set_flag(TopoDS_Shape &s, int f, bool b) {
  switch (f) {
    case 0: s.Free(b); break;
    case 1: s.Modified(b); break;
    case 2: s.Checked(b); break;
    case 3: s.Orientable(b); break;
    case 4: s.Closed(b); break;
    case 5: s.Infinite(b); break;
    case 6: s.Convex(b); break;
    default: s.Locked(b); break;
  }
}

int main() {
  oracle::Rng r(0xb111d);
  oracle::Out out;
  out.begin("topo_build");
  Ids ids;
  std::vector<DatumSpec> specs;
  std::vector<occ::handle<TopLoc_Datum3D>> datums;
  for (int i = 0; i < 4; ++i) {
    specs.push_back(random_spec(r, i == 3));
    datums.push_back(new TopLoc_Datum3D(specs.back().make()));
    ids.did(datums.back(), true);
  }
  {
    std::string d = "{\"datums\":[";
    for (int i = 0; i < 4; ++i) d += (i ? "," : "") + specs[i].json();
    out.case_(d + "]}");
  }
  // Location pool; the Rust test builds the same list.
  std::vector<TopLoc_Location> locs = {TopLoc_Location(), TopLoc_Location(datums[0]), TopLoc_Location(datums[1]),
                                       TopLoc_Location(datums[2]), TopLoc_Location(datums[3])};
  locs.push_back(locs[1] * locs[2]);
  locs.push_back(locs[2].Inverted());
  locs.push_back(locs[1].Powered(2));
  locs.push_back(locs[3] * locs[1] * locs[2]);

  // Ids are keyed by address: keep every script's shapes alive so that no later TShape reuses an address.
  std::vector<std::vector<TopoDS_Shape>> keep;
  for (int script = 0; script < 60; ++script) {
    std::vector<TopoDS_Shape> pool;
    std::string ops = "[";
    bool firstop = true;
    auto emit = [&](const std::string &s) { ops += (firstop ? "" : ",") + s; firstop = false; };
    auto pick = [&]() { return (int)(r.next() % pool.size()); };
    for (int k = 0; k < 4; ++k) {
      int kind = (int)(r.next() % 8);
      pool.push_back(make(kind, (int)pool.size()));
      emit("[\"new\"," + std::to_string(kind) + "," + ids.shape(pool.back()) + "]");
    }
    for (int step = 0; step < 80; ++step) {
      int op = (int)(r.next() % 100);
      if (op < 12) {
        int kind = (int)(r.next() % 8);
        pool.push_back(make(kind, (int)pool.size()));
        emit("[\"new\"," + std::to_string(kind) + "," + ids.shape(pool.back()) + "]");
      } else if (op < 45) {
        int s = pick(), c = pick();
        // Mostly a compatible component (the type table of TopoDS_Builder::Add), sometimes anything.
        static const int ok[8] = {0xFF, 0x04, 0x88 | 0x40 | 0x08, 0x10, 0x20, 0x40, 0x80, 0};
        for (int tries = 0; tries < 8 && r.next() % 5 != 0; ++tries) {
          int cc = pick();
          if ((ok[pool[s].ShapeType()] >> pool[cc].ShapeType()) & 1) { c = cc; break; }
        }
        if (ids.tid(pool[c]) >= ids.tid(pool[s])) continue;  // keep the graph acyclic
        int code = 0;
        try {
          BRep_Builder().Add(pool[s], pool[c]);
        } catch (TopoDS_FrozenShape &) {
          code = 1;
        } catch (TopoDS_UnCompatibleShapes &) {
          code = 2;
        }
        emit("[\"add\"," + std::to_string(s) + "," + std::to_string(c) + "," + std::to_string(code) + "," +
             std::to_string(flags(pool[s])) + "," + std::to_string(flags(pool[c])) + "," +
             std::to_string(pool[s].NbChildren()) + "]");
      } else if (op < 60) {
        int s = pick();
        int n = pool[s].NbChildren();
        if (n == 0) continue;
        int ci = (int)(r.next() % n);
        TopoDS_Iterator it(pool[s]);
        for (int i = 0; i < ci; ++i) it.Next();
        TopoDS_Shape c = it.Value();
        if (r.next() % 4 == 0) c.Reverse();  // a different orientation: Remove finds nothing
        int code = 0;
        if (!pool[s].Free()) code = 1;  // checked OCCT throws TopoDS_FrozenShape; release removes anyway
        else BRep_Builder().Remove(pool[s], c);
        emit("[\"remove\"," + std::to_string(s) + "," + std::to_string(ci) + "," +
             std::to_string(c.Orientation() != it.Value().Orientation() ? 1 : 0) + "," + std::to_string(code) + "," +
             std::to_string(flags(pool[s])) + "," + std::to_string(pool[s].NbChildren()) + "]");
      } else if (op < 70) {
        int s = pick(), w = (int)(r.next() % 4), o = (int)(r.next() % 4);
        TopoDS_Shape x;
        switch (w) {
          case 0: x = pool[s].Reversed(); break;
          case 1: x = pool[s].Complemented(); break;
          case 2: x = pool[s].Composed((TopAbs_Orientation)o); break;
          default: x = pool[s].Oriented((TopAbs_Orientation)o); break;
        }
        pool.push_back(x);
        emit("[\"orient\"," + std::to_string(s) + "," + std::to_string(w) + "," + std::to_string(o) + "," +
             ids.shape(x) + "]");
      } else if (op < 82) {
        int s = pick(), l = (int)(r.next() % locs.size()), w = (int)(r.next() % 4);
        TopoDS_Shape x;
        int code = 0;
        try {
          switch (w) {
            case 0: x = pool[s].Moved(locs[l]); break;
            case 1: x = pool[s].Located(locs[l]); break;
            case 2: x = pool[s].Moved(locs[l], true); break;
            default: x = pool[s].Located(locs[l], true); break;
          }
        } catch (Standard_DomainError &) {
          code = 1;
        }
        if (code == 0) pool.push_back(x);
        emit("[\"loc\"," + std::to_string(s) + "," + std::to_string(l) + "," + std::to_string(w) + "," +
             std::to_string(code) + "," + (code ? std::string("null") : ids.shape(x)) + "]");
      } else if (op < 86) {
        int s = pick();
        TopoDS_Shape x = pool[s].EmptyCopied();
        pool.push_back(x);
        emit("[\"emptycopied\"," + std::to_string(s) + "," + ids.shape(x) + "," + std::to_string(flags(x)) + "]");
      } else {
        int s = pick(), fl = (r.next() % 3 == 0) ? (int)(r.next() % 8) : 0;
        bool b = r.next() % 2 == 0 || fl == 0;
        set_flag(pool[s], fl, b);
        emit("[\"flag\"," + std::to_string(s) + "," + std::to_string(fl) + "," + std::to_string(b ? 1 : 0) + "," +
             std::to_string(flags(pool[s])) + "]");
      }
    }
    ops += "]";
    // Final description of every pool shape.
    std::string desc = "[";
    for (size_t i = 0; i < pool.size(); ++i) {
      const TopoDS_Shape &s = pool[i];
      std::string d = "{\"s\":" + ids.shape(s) + ",\"flags\":" + std::to_string(flags(s)) + ",\"n\":" +
                      std::to_string(s.NbChildren()) + ",\"it\":[";
      for (int m = 0; m < 4; ++m) {
        d += m ? ",[" : "[";
        bool f = true;
        for (TopoDS_Iterator it(s, (m & 1) != 0, (m & 2) != 0); it.More(); it.Next()) {
          d += (f ? "" : ",") + ids.shape(it.Value());
          f = false;
        }
        d += "]";
      }
      d += "],\"ex\":[";
      for (int t = 0; t <= 8; ++t) {
        int avoid = (int)(r.next() % 9);
        d += t ? ",[" : "[";
        d += std::to_string(avoid);
        TopExp_Explorer ex(s, (TopAbs_ShapeEnum)t, (TopAbs_ShapeEnum)avoid);
        for (; ex.More(); ex.Next()) d += "," + ids.shape(ex.Current());
        d += "]";
      }
      d += "]}";
      desc += (i ? "," : "") + d;
    }
    desc += "]";
    std::string rel = "[";
    for (int k = 0; k < 60; ++k) {
      int a = pick(), b = (r.next() % 5 == 0) ? a : pick();
      rel += std::string(k ? "," : "") + "[" + std::to_string(a) + "," + std::to_string(b) + "," +
             std::to_string(pool[a].IsPartner(pool[b])) + "," + std::to_string(pool[a].IsSame(pool[b])) + "," +
             std::to_string(pool[a].IsEqual(pool[b])) + "]";
    }
    rel += "]";
    keep.push_back(pool);
    out.case_("{\"script\":" + std::to_string(script) + ",\"ops\":" + ops + ",\"pool\":" + desc + ",\"rel\":" + rel +
              "}");
  }
  out.end();
}
