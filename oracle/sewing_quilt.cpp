// BRepTools_Quilt differential oracle.
// Modes:
//   0: faces sharing edges (from a solid, shuffled, optionally reversed) -> shell fusion in Shells()
//   1: copied faces of a solid glued with Bind(Eold, Enew) (both same and opposite edge orientation -> pcurve reversal)
//   2: copied faces glued with Bind(Vold, Vnew) (vertex-only binding -> NeedCopied + CopyShape)
//   3: chained Bind(e1, e0) then Add(f1) then Bind(e2, e1) (IsCopied branch inside Bind)
//   4: loose shapes (1 or 2..3 loose edges/wires/vertices) alongside faces (note: >=2 loose shapes are unordered in OCCT)
//   5: non-orientable binding (edges bound to force SH.Orientable(false))
//   6: duplicate Add() and multiple disjoint solids (multiple shells)
//   7: NurbsConvert solid faces glued with Bind(Eold, Enew) (B-spline pcurves reversed)
//   make -C oracle bin/sewing_quilt && oracle/bin/sewing_quilt > goldens/sewing_quilt.json
#include "sewing_common.hxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepTools_Quilt.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>

using namespace sw;

static TopoDS_Shape makeSolid(Rng &r, int kind) {
  double s = r.uniform(2, 15);
  gp_Ax2 ax = axes(r);
  switch (kind % 6) {
    case 0: return BRepPrimAPI_MakeBox(ax, s, s * r.uniform(0.4, 1.8), s * r.uniform(0.4, 1.8)).Shape();
    case 1: return BRepPrimAPI_MakeWedge(ax, s, s * r.uniform(0.4, 1.8), s * r.uniform(0.4, 1.8), s * r.uniform(0, 0.7)).Shape();
    case 2: return BRepPrimAPI_MakeCylinder(ax, s * r.uniform(0.3, 1.0), s).Shape();
    case 3: return BRepPrimAPI_MakeCone(ax, s * r.uniform(0.3, 1.0), s * r.uniform(0.1, 0.5), s).Shape();
    case 4: return BRepPrimAPI_MakeSphere(ax, s, r.uniform(-1.0, -0.2), r.uniform(0.2, 1.0), r.uniform(1.0, 5.0)).Shape();
    default: return BRepPrimAPI_MakeTorus(ax, s, s * r.uniform(0.15, 0.5), r.uniform(1.0, 5.0)).Shape();
  }
}

/// Record a quilt case: input compound "in", list of ops "ops":
///   ["a", idx]            Add(kids[idx])
///   ["be", eold, enew]    Bind(edge[eold] (with orient), edge[enew] (with orient))
///   ["bv", vold, vnew]    Bind(vertex[vold], vertex[vnew])
/// Edge/vertex indices are 0-based into MapShapes(in, EDGE/VERTEX) with explicit orientation char.
/// Output: "s" (Shells() BRepTools::Write text), "loose" (count of non-face children), "cp" (IsCopied flags for all
/// faces/edges/vertices of input), "crefs" (Copy ref when copied, "-" otherwise).
static std::string runQuilt(Rng &r, int mode) {
  BRep_Builder B;
  TopoDS_Shape solid = makeSolid(r, (int)(r.next() % 6));
  if (mode == 7) solid = BRepBuilderAPI_NurbsConvert(solid).Shape();

  std::vector<TopoDS_Shape> kids;
  std::string ops = "[";
  bool firstOp = true;
  auto pushOp = [&](const std::string &o) {
    if (!firstOp) ops += ",";
    firstOp = false;
    ops += o;
  };
  int loose = 0;

  if (mode == 0 || mode == 6) {
    std::vector<TopoDS_Shape> faces;
    for (TopExp_Explorer ex(solid, TopAbs_FACE); ex.More(); ex.Next()) {
      TopoDS_Shape f = ex.Current();
      if (r.next() % 3 == 0) f.Reverse();
      faces.push_back(f);
    }
    if (mode == 6) {
      TopoDS_Shape s2 = makeSolid(r, (int)(r.next() % 6));
      for (TopExp_Explorer ex(s2, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(ex.Current());
    }
    shuffle(r, faces);
    kids = faces;
    for (size_t i = 0; i < kids.size(); ++i) {
      pushOp("[\"a\"," + std::to_string(i) + "]");
      if (mode == 6 && r.next() % 4 == 0) pushOp("[\"a\"," + std::to_string(i) + "]"); // duplicate Add
    }
  } else if (mode == 4) {
    // 1 or 2..3 loose shapes alongside faces.
    std::vector<TopoDS_Shape> faces;
    for (TopExp_Explorer ex(solid, TopAbs_FACE); ex.More(); ex.Next()) faces.push_back(ex.Current());
    shuffle(r, faces);
    kids = faces;
    int nl = 1 + (int)(r.next() % 3);
    loose = nl;
    for (int i = 0; i < nl; ++i) {
      int t = (int)(r.next() % 3);
      if (t == 0) {
        kids.push_back(BRepBuilderAPI_MakeVertex(pnt(r)).Shape());
      } else if (t == 1) {
        gp_Pnt a = pnt(r), b = pnt(r);
        if (a.Distance(b) < 1e-3) b.SetX(b.X() + 1.0);
        kids.push_back(BRepBuilderAPI_MakeEdge(a, b).Shape());
      } else {
        gp_Pnt a = pnt(r), b = pnt(r), c = pnt(r);
        if (a.Distance(b) < 1e-3) b.SetX(b.X() + 1.0);
        if (b.Distance(c) < 1e-3) c.SetY(c.Y() + 1.0);
        BRepBuilderAPI_MakeWire mw;
        mw.Add(BRepBuilderAPI_MakeEdge(a, b).Edge());
        mw.Add(BRepBuilderAPI_MakeEdge(b, c).Edge());
        kids.push_back(mw.Shape());
      }
    }
    for (size_t i = 0; i < kids.size(); ++i) pushOp("[\"a\"," + std::to_string(i) + "]");
  } else {
    // Explode solid into independent face copies; record which original edges/vertices each pair shares.
    std::vector<TopoDS_Shape> origFaces;
    for (TopExp_Explorer ex(solid, TopAbs_FACE); ex.More(); ex.Next()) origFaces.push_back(ex.Current());
    if (origFaces.size() < 2) return "";
    // Build a map from original edge -> list of (faceIdx, copyEdgeWithOri).
    struct Ref { int fi; TopoDS_Shape s; };
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> edgeOwners, vertOwners;
    for (size_t fi = 0; fi < origFaces.size(); ++fi) {
      TopoDS_Shape origF = origFaces[fi];
      TopoDS_Shape copyF = lone(origF);
      kids.push_back(copyF);
      // Match original edges and vertices to copy edges/vertices in TopoDS_Iterator order.
      std::vector<TopoDS_Shape> oe, ce, ov, cv;
      for (TopExp_Explorer ex(origF, TopAbs_EDGE); ex.More(); ex.Next()) oe.push_back(ex.Current());
      for (TopExp_Explorer ex(copyF, TopAbs_EDGE); ex.More(); ex.Next()) ce.push_back(ex.Current());
      for (TopExp_Explorer ex(origF, TopAbs_VERTEX); ex.More(); ex.Next()) ov.push_back(ex.Current());
      for (TopExp_Explorer ex(copyF, TopAbs_VERTEX); ex.More(); ex.Next()) cv.push_back(ex.Current());
      for (size_t k = 0; k < oe.size() && k < ce.size(); ++k) {
        if (!edgeOwners.Contains(oe[k])) edgeOwners.Add(oe[k], NCollection_List<TopoDS_Shape>());
        edgeOwners.ChangeFromKey(oe[k]).Append(ce[k]);
      }
      for (size_t k = 0; k < ov.size() && k < cv.size(); ++k) {
        if (!vertOwners.Contains(ov[k])) vertOwners.Add(ov[k], NCollection_List<TopoDS_Shape>());
        vertOwners.ChangeFromKey(ov[k]).Append(cv[k]);
      }
    }

    // Build input compound and index all edges & vertices in it.
    std::string inText = compoundText(kids);
    // NOTE: We need the indices into the READ-BACK input compound, which is identical to kids's structure.
    // Reconstruct ops against the same shape references before write, then map to MapShapes(inCompound).
    TopoDS_Compound inComp;
    B.MakeCompound(inComp);
    for (auto &k : kids) B.Add(inComp, k);
    TopTools_IndexedMapOfShape inE, inV, inF;
    TopExp::MapShapes(inComp, TopAbs_FACE, inF);
    TopExp::MapShapes(inComp, TopAbs_EDGE, inE);
    TopExp::MapShapes(inComp, TopAbs_VERTEX, inV);

    if (mode == 2) {
      // Bind vertices only: first face's vertices become targets for subsequent faces.
      pushOp("[\"a\",0]");
      for (size_t fi = 1; fi < kids.size(); ++fi) {
        for (int vi = 1; vi <= vertOwners.Extent(); ++vi) {
          const auto &lst = vertOwners.FindFromIndex(vi);
          if (lst.Extent() < 2) continue;
          TopoDS_Shape vtarget;
          for (auto it = lst.cbegin(); it != lst.cend(); ++it) {
            // Check which face owns *it.
            bool inPrev = false, inCur = false;
            for (size_t pj = 0; pj < fi; ++pj) {
              for (TopExp_Explorer ex(kids[pj], TopAbs_VERTEX); ex.More(); ex.Next()) {
                if (ex.Current().IsSame(*it)) { inPrev = true; break; }
              }
              if (inPrev) break;
            }
            for (TopExp_Explorer ex(kids[fi], TopAbs_VERTEX); ex.More(); ex.Next()) {
              if (ex.Current().IsSame(*it)) { inCur = true; break; }
            }
            if (inPrev && vtarget.IsNull()) vtarget = *it;
            if (inCur && !vtarget.IsNull() && !(*it).IsSame(vtarget)) {
              int idxO = inV.FindIndex(*it) - 1;
              int idxN = inV.FindIndex(vtarget) - 1;
              if (idxO >= 0 && idxN >= 0) {
                pushOp("[\"bv\"," + std::to_string(idxO) + "," + std::to_string(idxN) + "]");
              }
            }
          }
        }
        pushOp("[\"a\"," + std::to_string(fi) + "]");
      }
    } else if (mode == 3) {
      // Chained Bind on a single shared edge duplicated across 3 faces: f0, f1 (bound to f0), f2 (bound to f1).
      // Pick the first shared edge.
      int picked = 0;
      for (int ei = 1; ei <= edgeOwners.Extent(); ++ei) {
        const auto &lst = edgeOwners.FindFromIndex(ei);
        if (lst.Extent() >= 2) {
          picked = ei;
          break;
        }
      }
      if (picked == 0) return "";
      const auto &lst = edgeOwners.FindFromIndex(picked);
      TopoDS_Shape e0 = lst.First();
      TopoDS_Shape e1 = lst.Last();
      // Find which faces own e0 and e1.
      int f0 = -1, f1 = -1;
      for (size_t fi = 0; fi < kids.size(); ++fi) {
        for (TopExp_Explorer ex(kids[fi], TopAbs_EDGE); ex.More(); ex.Next()) {
          if (ex.Current().IsSame(e0) && f0 < 0) f0 = (int)fi;
          if (ex.Current().IsSame(e1) && f1 < 0) f1 = (int)fi;
        }
      }
      if (f0 < 0 || f1 < 0 || f0 == f1) return "";
      // Make a 3rd copy of face f1 to bind e2 -> e1 -> e0.
      TopoDS_Shape copyF2 = lone(kids[f1]);
      std::vector<TopoDS_Shape> ce1, ce2;
      for (TopExp_Explorer ex(kids[f1], TopAbs_EDGE); ex.More(); ex.Next()) ce1.push_back(ex.Current());
      for (TopExp_Explorer ex(copyF2, TopAbs_EDGE); ex.More(); ex.Next()) ce2.push_back(ex.Current());
      TopoDS_Shape e2;
      for (size_t k = 0; k < ce1.size(); ++k) if (ce1[k].IsSame(e1)) e2 = ce2[k];
      int f2 = (int)kids.size();
      kids.push_back(copyF2);
      inText = compoundText(kids);
      B.MakeCompound(inComp);
      for (auto &k : kids) B.Add(inComp, k);
      inE.Clear(); inV.Clear(); inF.Clear();
      TopExp::MapShapes(inComp, TopAbs_FACE, inF);
      TopExp::MapShapes(inComp, TopAbs_EDGE, inE);
      TopExp::MapShapes(inComp, TopAbs_VERTEX, inV);
      int i0 = inE.FindIndex(e0) - 1, i1 = inE.FindIndex(e1) - 1, i2 = inE.FindIndex(e2) - 1;
      int flip1 = (r.next() % 2) ? 1 : 0;
      int flip2 = (r.next() % 2) ? 1 : 0;
      pushOp("[\"a\"," + std::to_string(f0) + "]");
      pushOp("[\"be\"," + std::to_string(i1) + "," + std::to_string(i0) + "," + std::to_string(flip1) + ",0]");
      pushOp("[\"a\"," + std::to_string(f1) + "]");
      pushOp("[\"be\"," + std::to_string(i2) + "," + std::to_string(i1) + "," + std::to_string(flip2) + ",0]");
      pushOp("[\"a\"," + std::to_string(f2) + "]");
    } else if (mode == 5) {
      // Force non-orientable shell by binding one shared edge with reversed orientation on a closed solid.
      std::vector<int> added(kids.size(), 0);
      pushOp("[\"a\",0]");
      added[0] = 1;
      bool flippedOne = false;
      for (size_t fi = 1; fi < kids.size(); ++fi) {
        for (int ei = 1; ei <= edgeOwners.Extent(); ++ei) {
          const auto &lst = edgeOwners.FindFromIndex(ei);
          if (lst.Extent() < 2) continue;
          TopoDS_Shape etarget, ecur;
          for (auto it = lst.cbegin(); it != lst.cend(); ++it) {
            for (size_t pj = 0; pj < fi; ++pj) {
              for (TopExp_Explorer ex(kids[pj], TopAbs_EDGE); ex.More(); ex.Next()) {
                if (ex.Current().IsSame(*it) && etarget.IsNull()) etarget = *it;
              }
            }
            for (TopExp_Explorer ex(kids[fi], TopAbs_EDGE); ex.More(); ex.Next()) {
              if (ex.Current().IsSame(*it)) ecur = *it;
            }
          }
          if (!etarget.IsNull() && !ecur.IsNull() && !etarget.IsSame(ecur)) {
            int iO = inE.FindIndex(ecur) - 1;
            int iN = inE.FindIndex(etarget) - 1;
            // Intentionally flip first binding to opposite of natural match to break orientability.
            int fo = (ecur.Orientation() == TopAbs_REVERSED) ? 1 : 0;
            int fn = (etarget.Orientation() == TopAbs_REVERSED) ? 1 : 0;
            if (!flippedOne) { fn ^= 1; flippedOne = true; }
            pushOp("[\"be\"," + std::to_string(iO) + "," + std::to_string(iN) + "," + std::to_string(fo) + "," + std::to_string(fn) + "]");
          }
        }
        pushOp("[\"a\"," + std::to_string(fi) + "]");
        added[fi] = 1;
      }
    } else {
      // mode 1 or 7: glue all pairs of faces sharing an edge in the original solid.
      // Only bind non-degenerated edges that have a pcurve on the face (OCCT segfaults otherwise on reversed bind).
      pushOp("[\"a\",0]");
      for (size_t fi = 1; fi < kids.size(); ++fi) {
        for (int ei = 1; ei <= edgeOwners.Extent(); ++ei) {
          const auto &lst = edgeOwners.FindFromIndex(ei);
          if (lst.Extent() < 2) continue;
          TopoDS_Shape etarget, ecur;
          for (auto it = lst.cbegin(); it != lst.cend(); ++it) {
            for (size_t pj = 0; pj < fi; ++pj) {
              for (TopExp_Explorer ex(kids[pj], TopAbs_EDGE); ex.More(); ex.Next()) {
                if (ex.Current().IsSame(*it) && etarget.IsNull()) etarget = *it;
              }
            }
            for (TopExp_Explorer ex(kids[fi], TopAbs_EDGE); ex.More(); ex.Next()) {
              if (ex.Current().IsSame(*it)) ecur = *it;
            }
          }
          if (!etarget.IsNull() && !ecur.IsNull() && !etarget.IsSame(ecur)) {
            if (BRep_Tool::Degenerated(TopoDS::Edge(ecur)) || BRep_Tool::Degenerated(TopoDS::Edge(etarget))) continue;
            double u1, u2;
            if (BRep_Tool::CurveOnSurface(TopoDS::Edge(ecur), TopoDS::Face(kids[fi]), u1, u2).IsNull()) continue;
            int iO = inE.FindIndex(ecur) - 1;
            int iN = inE.FindIndex(etarget) - 1;
            // Randomly exercise both same-orientation and opposite-orientation Bind() (the latter reverses pcurves!).
            int fo = (int)(r.next() % 2);
            int fn = (int)(r.next() % 2);
            pushOp("[\"be\"," + std::to_string(iO) + "," + std::to_string(iN) + "," + std::to_string(fo) + "," + std::to_string(fn) + "]");
          }
        }
        pushOp("[\"a\"," + std::to_string(fi) + "]");
      }
    }
    ops += "]";

    // Run on a freshly read-back input so OCCT matches the golden replay identically.
    TopoDS_Shape in = readText(inText);
    std::vector<TopoDS_Shape> rkids;
    for (TopoDS_Iterator it(in); it.More(); it.Next()) rkids.push_back(it.Value());
    Maps im(in);
    BRepTools_Quilt q;
    // Replay ops from the JSON we built — simplest: execute the exact same sequence using parsed helper? Better: keep parallel vector.
    // Re-parse ops string cleanly:
    for (size_t pos = 0; (pos = ops.find('[', pos + 1)) != std::string::npos;) {
      size_t end = ops.find(']', pos);
      std::string item = ops.substr(pos + 1, end - pos - 1);
      if (item.rfind("\"a\",", 0) == 0) {
        int idx = std::stoi(item.substr(4));
        q.Add(rkids[idx]);
      } else if (item.rfind("\"bv\",", 0) == 0) {
        int c1 = (int)item.find(',', 5);
        int iO = std::stoi(item.substr(5, c1 - 5));
        int iN = std::stoi(item.substr(c1 + 1));
        q.Bind(TopoDS::Vertex(im.v(iO + 1)), TopoDS::Vertex(im.v(iN + 1)));
      } else if (item.rfind("\"be\",", 0) == 0) {
        std::vector<int> vals;
        size_t p = 5;
        while (p < item.size()) {
          size_t cm = item.find(',', p);
          vals.push_back(std::stoi(item.substr(p, cm == std::string::npos ? item.size() - p : cm - p)));
          if (cm == std::string::npos) break;
          p = cm + 1;
        }
        TopoDS_Edge eo = TopoDS::Edge(im.e(vals[0] + 1).Oriented(vals[2] ? TopAbs_REVERSED : TopAbs_FORWARD));
        TopoDS_Edge en = TopoDS::Edge(im.e(vals[1] + 1).Oriented(vals[3] ? TopAbs_REVERSED : TopAbs_FORWARD));
        q.Bind(eo, en);
      }
      pos = end;
    }
    TopoDS_Shape res = q.Shells();
    Maps rm(res);
    auto R = [&](const TopoDS_Shape &s) { return ref(s, rm, im); };
    std::string cp = "[", crefs = "[";
    int n = 0;
    auto recMap = [&](const TopTools_IndexedMapOfShape &m) {
      for (int i = 1; i <= m.Extent(); ++i) {
        bool c = q.IsCopied(m(i));
        cp += std::string(n ? "," : "") + (c ? "1" : "0");
        crefs += std::string(n ? "," : "") + (c ? R(q.Copy(m(i))) : std::string("\"-\""));
        ++n;
      }
    };
    recMap(im.f); recMap(im.e); recMap(im.v);
    cp += "]"; crefs += "]";
    return "{\"m\":" + std::to_string(mode) + ",\"loose\":" + std::to_string(loose) +
           ",\"in\":" + jstr(inText) + ",\"ops\":" + ops +
           ",\"s\":" + jstr(res.IsNull() ? "" : text(res)) +
           ",\"cp\":" + cp + ",\"crefs\":" + crefs + "}";
  }

  ops += "]";
  std::string inText = compoundText(kids);
  TopoDS_Shape in = readText(inText);
  std::vector<TopoDS_Shape> rkids;
  for (TopoDS_Iterator it(in); it.More(); it.Next()) rkids.push_back(it.Value());
  Maps im(in);
  BRepTools_Quilt q;
  for (size_t pos = 0; (pos = ops.find('[', pos + 1)) != std::string::npos;) {
    size_t end = ops.find(']', pos);
    std::string item = ops.substr(pos + 1, end - pos - 1);
    if (item.rfind("\"a\",", 0) == 0) {
      int idx = std::stoi(item.substr(4));
      q.Add(rkids[idx]);
    }
    pos = end;
  }
  TopoDS_Shape res = q.Shells();
  Maps rm(res);
  auto R = [&](const TopoDS_Shape &s) { return ref(s, rm, im); };
  std::string cp = "[", crefs = "[";
  int n = 0;
  auto recMap = [&](const TopTools_IndexedMapOfShape &m) {
    for (int i = 1; i <= m.Extent(); ++i) {
      bool c = q.IsCopied(m(i));
      cp += std::string(n ? "," : "") + (c ? "1" : "0");
      crefs += std::string(n ? "," : "") + (c ? R(q.Copy(m(i))) : std::string("\"-\""));
      ++n;
    }
  };
  recMap(im.f); recMap(im.e); recMap(im.v);
  cp += "]"; crefs += "]";
  return "{\"m\":" + std::to_string(mode) + ",\"loose\":" + std::to_string(loose) +
         ",\"in\":" + jstr(inText) + ",\"ops\":" + ops +
         ",\"s\":" + jstr(res.IsNull() ? "" : text(res)) +
         ",\"cp\":" + cp + ",\"crefs\":" + crefs + "}";
}

int main() {
  oracle::Out out;
  out.begin("sewing_quilt");
  Rng r(0x5e31c0);
  int emitted = 0;
  for (int c = 0; c < 120 && emitted < 96; ++c) {
    int mode = c % 8;
    std::string js;
    try {
      js = runQuilt(r, mode);
    } catch (const Standard_Failure &) {
      continue;
    }
    if (js.empty()) continue;
    out.case_(js);
    ++emitted;
  }
  out.end();
  return 0;
}
