// BRepTools_GTrsfModification (through BRepTools_Modifier), BRepBuilderAPI_GTransform, BRepBuilderAPI_NurbsConvert,
// BRepTools_ReShape and BRepTools_Substitution. Every op runs on a fresh read of the input text.
//
// Case kinds (ci % 5):
//   0 shapes already converted by OCCT's NurbsConvert (B-spline surfaces, curves and pcurves): "gtm" [12 GTrsf
//     values] (Modifier + GTrsfModification), "gt" [12] (BRepBuilderAPI_GTransform), "nc" [] (NurbsConvert)
//   1 wires and edges: "nc", "gt"
//   2 solids and faces as built (elementary surfaces): "nc", "gt" (the port has no pcurve projection: gaps)
//   3 ReShape scripts: "rs" [considerLoc, until, n, (op, type, i, j, x) * n] applied to sub-shapes by
//     TopExp::MapShapes order; e = the status of Apply, s = the result; "rss" [..same.., type, i] the Status(sub,
//     last=true) code after the requests: e = code (+ 10), s = the new shape
//   4 Substitution scripts: "sub" [n, (type, i, mode, j) * n]: e = IsCopied(S), s = Copy(S).First() or S
#include "brepb_common.hxx"
#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepTools_GTrsfModification.hxx>
#include <BRepTools_Modifier.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRepTools_Substitution.hxx>
#include <gp_GTrsf.hxx>

using namespace bb;

static TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

static V gtrsfArgs(Rng &r) {
  // A random affine map: rotation x diagonal scale x rotation, plus shear, translation; sometimes a mirror.
  gp_Trsf r1, r2;
  r1.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), bdir(r)), r.uniform(-M_PI, M_PI));
  r2.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), bdir(r)), r.uniform(-M_PI, M_PI));
  double s[3] = {r.uniform(0.3, 3), r.uniform(0.3, 3), r.uniform(0.3, 3)};
  if (r.next() % 4 == 0) s[r.next() % 3] *= -1;
  if (r.next() % 5 == 0) s[1] = s[0], s[2] = s[0];
  V a;
  double sh = r.next() % 3 == 0 ? r.uniform(-0.5, 0.5) : 0.0;
  for (int i = 1; i <= 3; ++i) {
    for (int j = 1; j <= 3; ++j) {
      double v = 0;
      for (int k = 1; k <= 3; ++k) v += r1.Value(i, k) * s[k - 1] * r2.Value(k, j);
      if (i == 1 && j == 2) v += sh;
      a.push_back(v);
    }
    a.push_back(r.uniform(-20, 20));
  }
  return a;
}

static gp_GTrsf toGTrsf(const V &a, size_t o = 0) {
  gp_GTrsf t;
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j) t.SetValue(i, j, a[o + (i - 1) * 4 + (j - 1)]);
  return t;
}

static const TopAbs_ShapeEnum kTypes[] = {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_WIRE, TopAbs_FACE, TopAbs_SHELL};

static TopoDS_Shape sub(const TopoDS_Shape &s, int type, int i) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, kTypes[type], m);
  if (m.IsEmpty()) return TopoDS_Shape();
  return m(1 + i % m.Extent());
}

int main(int argc, char **argv) {
  int ncase = argc > 1 ? atoi(argv[1]) : 400;
  oracle::Out out;
  out.begin("brepb2_modif2");
  Rng r(0xb2d0f2a);
  long nops = 0, ndone = 0, nthrow = 0;
  for (int ci = 0; ci < ncase; ++ci) {
    int kind = ci % 5;
    TopoDS_Shape s;
    for (;;) {
      try {
        switch (kind) {
          case 0: {
            TopoDS_Shape x = r.next() % 2 ? place(r, solid(r)) : place(r, face(r));
            BRepBuilderAPI_NurbsConvert nc(x);
            if (nc.IsDone()) s = nc.Shape();
            break;
          }
          case 1: s = place(r, wireShape(r)); break;
          case 2: s = r.next() % 2 ? place(r, solid(r)) : place(r, face(r)); break;
          default: s = r.next() % 3 ? place(r, solid(r)) : place(r, face(r)); break;
        }
        if (!s.IsNull()) break;
      } catch (const Standard_Failure &) {}
    }
    std::string text0;
    TopoDS_Shape s0 = roundTrip(s, text0);
    Ops ops;
    auto fresh = [&] { return readText(text0); };
    if (kind <= 2) {
      for (int k = 0; k < 2; ++k) {
        V a = gtrsfArgs(r);
        if (kind == 0)
          ops.op("gtm", a, [&] {
            TopoDS_Shape x = fresh();
            BRepTools_Modifier M(x);
            M.Perform(new BRepTools_GTrsfModification(toGTrsf(a)));
            return std::make_pair((int)M.IsDone(), M.IsDone() ? M.ModifiedShape(x) : TopoDS_Shape());
          });
        ops.op("gt", a, [&] {
          BRepBuilderAPI_GTransform g(fresh(), toGTrsf(a), true);
          return std::make_pair((int)g.IsDone(), g.IsDone() ? g.Shape() : TopoDS_Shape());
        });
      }
      ops.op("nc", {}, [&] {
        BRepBuilderAPI_NurbsConvert nc(fresh());
        return std::make_pair((int)nc.IsDone(), nc.IsDone() ? nc.Shape() : TopoDS_Shape());
      });
    } else if (kind == 3) {
      for (int k = 0; k < 4; ++k) {
        V a{(double)(r.next() % 2), (double)(r.next() % 4)};
        int n = 1 + (int)(r.next() % 5);
        a.push_back(n);
        for (int q = 0; q < n; ++q) {
          int op = (int)(r.next() % 6);
          int type = op == 2 ? 0 : (int)(r.next() % 5);
          a.push_back(op); a.push_back(type); a.push_back((double)(r.next() % 50)); a.push_back((double)(r.next() % 50));
          static const double tl[] = {-1, 1e-7, 1e-4, 1e-2};
          a.push_back(tl[r.next() % 4]);
        }
        static const TopAbs_ShapeEnum untils[] = {TopAbs_SHAPE, TopAbs_FACE, TopAbs_EDGE, TopAbs_SHELL};
        auto script = [&](BRepTools_ReShape &rs, const TopoDS_Shape &x) {
          rs.ModeConsiderLocation() = a[0] != 0;
          for (int q = 0; q < (int)a[2]; ++q) {
            size_t o = 3 + 5 * q;
            int op = (int)a[o], type = (int)a[o + 1], i = (int)a[o + 2], j = (int)a[o + 3];
            TopoDS_Shape si = sub(x, type, i), sj = sub(x, type, j);
            if (si.IsNull()) continue;
            switch (op) {
              case 0: rs.Remove(si); break;
              case 1: rs.Replace(si, si.Reversed()); break;
              case 2: { TopoDS_Vertex v = TopoDS::Vertex(si); if (rs.IsRecorded(v) && rs.ValueLeaf(v).IsNull()) break; /* OCCT dereferences the null Apply result */ rs.CopyVertex(v, BRep_Tool::Pnt(v).Translated(gp_Vec(a[o + 4], 0, 0)), a[o + 4]); break; }
              case 3: rs.Replace(si, sj); break;
              case 4: { NCollection_List<TopoDS_Shape> l; l.Append(si); l.Append(sj); rs.Merge(l, si); break; }
              default: rs.Replace(si.Moved(TopLoc_Location(gp_Trsf())), sj.Reversed()); break;
            }
          }
        };
        ops.op("rs", a, [&] {
          TopoDS_Shape x = fresh();
          occ::handle<BRepTools_ReShape> rs = new BRepTools_ReShape;
          script(*rs, x);
          TopoDS_Shape res = rs->Apply(x, untils[(int)a[1]]);
          return std::make_pair(0, res);
        });
        int type = (int)(r.next() % 5), idx = (int)(r.next() % 50);
        V b = a; b.push_back(type); b.push_back(idx);
        ops.op("rss", b, [&] {
          TopoDS_Shape x = fresh();
          occ::handle<BRepTools_ReShape> rs = new BRepTools_ReShape;
          script(*rs, x);
          TopoDS_Shape ns;
          int st = rs->Status(sub(x, type, idx), ns, true);
          return std::make_pair(st + 10, ns);
        });
      }
    } else {
      for (int k = 0; k < 3; ++k) {
        int n = 1 + (int)(r.next() % 4);
        V a{(double)n};
        for (int q = 0; q < n; ++q) {
          a.push_back((double)(1 + r.next() % 4)); a.push_back((double)(r.next() % 50));
          a.push_back((double)(r.next() % 4)); a.push_back((double)(r.next() % 50));
        }
        ops.op("sub", a, [&] {
          TopoDS_Shape x = fresh();
          BRepTools_Substitution su;
          for (int q = 0; q < n; ++q) {
            size_t o = 1 + 4 * q;
            int type = (int)a[o], mode = (int)a[o + 2];
            TopoDS_Shape si = sub(x, type, (int)a[o + 1]), sj = sub(x, type, (int)a[o + 3]);
            if (si.IsNull()) continue;
            NCollection_List<TopoDS_Shape> l;
            if (mode == 1) l.Append(si.Reversed());
            else if (mode == 2) l.Append(sj);
            else if (mode == 3) { l.Append(sj); l.Append(si); }
            su.Substitute(si, l);
          }
          su.Build(x);
          bool c = su.IsCopied(x);
          TopoDS_Shape res = c ? (su.Copy(x).IsEmpty() ? TopoDS_Shape() : su.Copy(x).First()) : x;
          return std::make_pair((int)c, res);
        });
      }
    }
    nops += ops.n; ndone += ops.done; nthrow += ops.thrown;
    out.case_("{\"k\":" + std::to_string(kind) + ",\"in\":" + jstr(text0) + ",\"ops\":[\n" + ops.s + "]}");
  }
  out.end();
  std::fprintf(stderr, "brepb2_modif2: %ld ops, %ld results, %ld thrown\n", nops, ndone, nthrow);
}
