// Shared by the occt-sewing oracles (BRepBuilderAPI_Sewing, BRepTools_Quilt).
//
// A case carries its input as one compound written with BRepTools::Write ("in"); every op reads it back (OCCT and the
// port start from the very same bits, and an op never sees what a previous op changed: sewing runs SameParameter on
// the input's own edges). An op is a sewing run: options, which children of the input compound are Add()ed (and
// optionally which one is Load()ed as the context shape), then Perform. It records:
//   "s"   SewedShape() written with BRepTools::Write format 3 ("" when null);
//   "x"   1 when Perform threw;
//   "v"   BRepCheck_Analyzer(SewedShape()).IsValid() (-1 when null);
//   "q"   the query lists, as shape references (see ref()):
//         fe  free edges FreeEdge(1..n); wf WhichFace(free edge, 1) and (free edge, 2)
//         me  multiple edges; de degenerated shapes; df deleted faces
//         ce  contiguous edges, each [edge, [sections of ContigousEdgeCouple], [IsSectionBound(section) ...],
//             [SectionToBoundary(section) when bound ...]]
//         mo  per Add()ed child: [IsModified, Modified ref]
//         ss  per input sub-shape (MapShapes of the input compound: faces, then edges, then vertices):
//             [IsModifiedSubShape, ModifiedSubShape ref, IsDegenerated]
// A shape reference is a string: "-" null; "r<i><o>" index i (1-based) in TopExp::MapShapes(SewedShape, type) with
// orientation o (F, R, I, E); "i<i><o>" the same in the input compound's map when not in the result; otherwise
// "t<o>" + a fingerprint (type, vertex points, edge range and tolerance) of a shape in neither.
#pragma once
#include "brepb_common.hxx"
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_ReShape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <fstream>

namespace sw {
using namespace bb;

inline TopoDS_Shape readText(const std::string &t) {
  TopoDS_Shape S;
  std::istringstream is(t);
  BRep_Builder B;
  BRepTools::Read(S, is, B);
  return S;
}

inline char oc(TopAbs_Orientation o) { return "FRIE"[(int)o]; }

struct Maps {
  TopTools_IndexedMapOfShape f, e, v, w, sh;
  explicit Maps(const TopoDS_Shape &s) {
    if (s.IsNull()) return;
    TopExp::MapShapes(s, TopAbs_FACE, f);
    TopExp::MapShapes(s, TopAbs_EDGE, e);
    TopExp::MapShapes(s, TopAbs_VERTEX, v);
    TopExp::MapShapes(s, TopAbs_WIRE, w);
    TopExp::MapShapes(s, TopAbs_SHELL, sh);
  }
  const TopTools_IndexedMapOfShape *of(TopAbs_ShapeEnum t) const {
    switch (t) {
      case TopAbs_FACE: return &f;
      case TopAbs_EDGE: return &e;
      case TopAbs_VERTEX: return &v;
      case TopAbs_WIRE: return &w;
      case TopAbs_SHELL: return &sh;
      default: return nullptr;
    }
  }
};

inline std::string fp(const TopoDS_Shape &s) {
  std::string o = std::to_string((int)s.ShapeType());
  auto pt = [&](const gp_Pnt &p) { o += "," + oracle::num(p.X()) + "," + oracle::num(p.Y()) + "," + oracle::num(p.Z()); };
  if (s.ShapeType() == TopAbs_VERTEX) {
    pt(BRep_Tool::Pnt(TopoDS::Vertex(s)));
    o += "," + oracle::num(BRep_Tool::Tolerance(TopoDS::Vertex(s)));
  } else if (s.ShapeType() == TopAbs_EDGE) {
    const TopoDS_Edge &e = TopoDS::Edge(s);
    double f, l;
    BRep_Tool::Range(e, f, l);
    o += "," + oracle::num(f) + "," + oracle::num(l) + "," + oracle::num(BRep_Tool::Tolerance(e));
    o += BRep_Tool::Degenerated(e) ? ",d" : ",n";
    for (TopoDS_Iterator it(e, false); it.More(); it.Next()) {
      o += std::string(",") + oc(it.Value().Orientation());
      pt(BRep_Tool::Pnt(TopoDS::Vertex(it.Value())));
    }
  } else {
    int n = 0;
    for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) ++n;
    o += "," + std::to_string(n);
  }
  return o;
}

inline std::string ref(const TopoDS_Shape &s, const Maps &res, const Maps &in) {
  if (s.IsNull()) return "\"-\"";
  const TopTools_IndexedMapOfShape *m = res.of(s.ShapeType());
  if (m && m->Contains(s)) return "\"r" + std::to_string(m->FindIndex(s)) + oc(s.Orientation()) + "\"";
  m = in.of(s.ShapeType());
  if (m && m->Contains(s)) return "\"i" + std::to_string(m->FindIndex(s)) + oc(s.Orientation()) + "\"";
  return std::string("\"t") + oc(s.Orientation()) + fp(s) + "\"";
}

/// One sewing run. Options are "o": [tol, sewing, analysis, cutting, nonmanifold, faceMode, floatingEdgesMode,
/// sameParameterMode, localTolerancesMode, minTol (<0: keep), maxTol (<0: keep), load (-1: none)], "a": the indices
/// of the children Add()ed, in order.
struct Op {
  double tol = 1e-6;
  bool sewing = true, analysis = true, cutting = true, nonmanifold = false;
  bool faceMode = true, floatMode = false, sameParMode = true, localTolMode = false;
  double minTol = -1, maxTol = -1;
  int load = -1;
  std::vector<int> adds;
  std::string opts() const {
    return oracle::arr({tol, (double)sewing, (double)analysis, (double)cutting, (double)nonmanifold, (double)faceMode,
                        (double)floatMode, (double)sameParMode, (double)localTolMode, minTol, maxTol, (double)load});
  }
};

inline bool gValidate = true;

inline std::string run(const std::string &inText, const Op &op) {
  TopoDS_Shape in = readText(inText);
  std::vector<TopoDS_Shape> kids;
  for (TopoDS_Iterator it(in); it.More(); it.Next()) kids.push_back(it.Value());
  Maps inMaps(in);
  std::string rec = "{\"o\":" + op.opts() + ",\"a\":" + iarr(op.adds);
  occ::handle<BRepBuilderAPI_Sewing> sew;
  try {
    sew = new BRepBuilderAPI_Sewing(op.tol, op.sewing, op.analysis, op.cutting, op.nonmanifold);
    sew->SetFaceMode(op.faceMode);
    sew->SetFloatingEdgesMode(op.floatMode);
    sew->SetSameParameterMode(op.sameParMode);
    sew->SetLocalTolerancesMode(op.localTolMode);
    if (op.minTol >= 0) sew->SetMinTolerance(op.minTol);
    if (op.maxTol >= 0) sew->SetMaxTolerance(op.maxTol);
    if (op.load >= 0) sew->Load(kids[op.load]);
    for (int i : op.adds) sew->Add(kids[i]);
    sew->Perform();
  } catch (const Standard_Failure &) {
    return rec + ",\"x\":1}";
  }
  const TopoDS_Shape &res = sew->SewedShape();
  rec += ",\"s\":" + jstr(res.IsNull() ? "" : text(res));
  int valid = -1;
  if (!res.IsNull() && gValidate) {
    try {
      BRepCheck_Analyzer an(res);
      valid = an.IsValid() ? 1 : 0;
    } catch (const Standard_Failure &) {
      valid = -2;
    }
  }
  rec += ",\"v\":" + std::to_string(valid);
  Maps rm(res);
  auto R = [&](const TopoDS_Shape &s) { return ref(s, rm, inMaps); };
  std::string q = "{\"fe\":[";
  for (int i = 1; i <= sew->NbFreeEdges(); ++i) q += (i > 1 ? "," : "") + R(sew->FreeEdge(i));
  q += "],\"wf\":[";
  for (int i = 1; i <= sew->NbFreeEdges(); ++i) {
    q += (i > 1 ? ",[" : "[") + R(sew->WhichFace(sew->FreeEdge(i), 1)) + "," + R(sew->WhichFace(sew->FreeEdge(i), 2)) + "]";
  }
  q += "],\"me\":[";
  for (int i = 1; i <= sew->NbMultipleEdges(); ++i) q += (i > 1 ? "," : "") + R(sew->MultipleEdge(i));
  q += "],\"de\":[";
  for (int i = 1; i <= sew->NbDegeneratedShapes(); ++i) q += (i > 1 ? "," : "") + R(sew->DegeneratedShape(i));
  q += "],\"df\":[";
  for (int i = 1; i <= sew->NbDeletedFaces(); ++i) q += (i > 1 ? "," : "") + R(sew->DeletedFace(i));
  q += "],\"ce\":[";
  for (int i = 1; i <= sew->NbContigousEdges(); ++i) {
    q += (i > 1 ? ",[" : "[") + R(sew->ContigousEdge(i)) + ",[";
    std::string b = "[", sb = "[";
    int k = 0;
    for (NCollection_List<TopoDS_Shape>::Iterator it(sew->ContigousEdgeCouple(i)); it.More(); it.Next(), ++k) {
      const TopoDS_Edge &sec = TopoDS::Edge(it.Value());
      q += (k ? "," : "") + R(sec);
      bool isb = sew->IsSectionBound(sec);
      b += std::string(k ? "," : "") + (isb ? "1" : "0");
      sb += std::string(k ? "," : "") + (isb ? R(sew->SectionToBoundary(sec)) : std::string("\"-\""));
    }
    q += "]," + b + "]," + sb + "]]";
  }
  q += "],\"mo\":[";
  for (size_t j = 0; j < op.adds.size(); ++j) {
    const TopoDS_Shape &k = kids[op.adds[j]];
    q += std::string(j ? ",[" : "[") + (sew->IsModified(k) ? "1," : "0,") + R(sew->Modified(k)) + "]";
  }
  q += "],\"ss\":[";
  int n = 0;
  auto sub = [&](const TopTools_IndexedMapOfShape &m) {
    for (int i = 1; i <= m.Extent(); ++i) {
      const TopoDS_Shape &s = m(i);
      // In this order (each one runs the reshaper's Apply, which records what it rebuilds).
      bool im = sew->IsModifiedSubShape(s);
      TopoDS_Shape ms = sew->ModifiedSubShape(s);
      bool id = sew->IsDegenerated(s);
      q += std::string(n++ ? ",[" : "[") + (im ? "1," : "0,") + R(ms) + (id ? ",1]" : ",0]");
    }
  };
  sub(inMaps.f);
  sub(inMaps.e);
  sub(inMaps.v);
  q += "]}";
  return rec + ",\"q\":" + q + "}";
}

/// A face copied on its own: new vertices, edges and wires (BRepBuilderAPI_Copy), geometry shared.
inline TopoDS_Shape lone(const TopoDS_Shape &f) { return BRepBuilderAPI_Copy(f, false).Shape(); }

/// The faces of s, each copied on its own.
inline std::vector<TopoDS_Shape> explode(const TopoDS_Shape &s) {
  std::vector<TopoDS_Shape> v;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) v.push_back(lone(ex.Current()));
  return v;
}

/// s moved by d along dir: with the geometry rebuilt (copy) or as a location.
inline TopoDS_Shape shift(const TopoDS_Shape &s, const gp_Vec &d, bool asLocation) {
  gp_Trsf t;
  t.SetTranslation(d);
  if (asLocation) return s.Moved(TopLoc_Location(t));
  return BRepBuilderAPI_Transform(s, t, true).Shape();
}

/// The input compound of a case, written and read back.
inline std::string compoundText(const std::vector<TopoDS_Shape> &kids) {
  BRep_Builder B;
  TopoDS_Compound c;
  B.MakeCompound(c);
  for (auto &k : kids) B.Add(c, k);
  return text(c);
}

template <class T> inline void shuffle(Rng &r, std::vector<T> &v) {
  for (size_t i = v.size(); i > 1; --i) std::swap(v[i - 1], v[r.next() % i]);
}

inline std::vector<int> iota(int n) {
  std::vector<int> v(n);
  for (int i = 0; i < n; ++i) v[i] = i;
  return v;
}
}  // namespace sw
