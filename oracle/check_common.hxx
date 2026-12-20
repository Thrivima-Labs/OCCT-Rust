// Shared code of the occt-check oracles (check_*.cpp): run BRepCheck_Analyzer on a shape read back from its .brep
// text and print everything the port must reproduce.
//
// One case is a JSON object:
//   "name":  what the shape is
//   "brep":  the .brep text (BRepTools::Write, version 3, no triangulation); the analyzer runs on OCCT's reading of
//            it, the Rust test on occt-topo's
//   "throw": the exception class when the analyzer's construction throws (then nothing else)
//   "map":   the analyzer's entries in map order (Put's depth-first TopoDS_Iterator order, keys compared with
//            IsEqual): [shape type, orientation, TShape id (first-seen order in the map)]
//   "own":   per entry, its own status list (BRepCheck_Result::Status()), null for compounds
//   "ctx":   per entry, the lists in context, as [index of the first map entry IsSame the context shape, [status...]]
//            sorted by that index (OCCT iterates them in hash order)
//   "valid": per entry, BRepCheck_Analyzer::IsValid(key) (null when OCCT would read an empty own list)
//   "tol":   per entry, BRepCheck_Vertex::Tolerance() / BRepCheck_Edge::Tolerance(), "throw" when it throws, null
//            for the other kinds
//   "dev":   the BRepLib_ValidateEdge runs of BRepCheck_Edge::InContext(face), replayed here with the same inputs:
//            [edge entry, face entry, curve representation index, kind (0 pcurve, 1 second pcurve of a seam,
//            2 projection on a plane), IsDone, GetMaxDistance]
//   "devthrow": [edge entry, face entry] where the replay throws (the analyzer then records CheckFail)
#pragma once
#include "oracle.hxx"
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Edge.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepCheck_Vertex.hxx>
#include <BRepLib_ValidateEdge.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <BRep_GCurve.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_TFace.hxx>
#include <BRep_Tool.hxx>
#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom2dAdaptor.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomProjLib.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <ProjLib_ProjectedCurve.hxx>
#include <Standard_Failure.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <memory>
#include <TopoDS_Shape.hxx>
#include <algorithm>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace check {
using oracle::num;

inline std::string jstr(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '\n') o += "\\n";
    else if (c == '"') o += "\\\"";
    else if (c == '\\') o += "\\\\";
    else o += c;
  }
  return o + "\"";
}

inline std::string brep_text(const TopoDS_Shape &s) {
  std::ostringstream os;
  BRepTools::Write(s, os, false, false, TopTools_FormatVersion_VERSION_3);
  return os.str();
}

inline TopoDS_Shape brep_read(const std::string &text) {
  std::istringstream is(text);
  TopoDS_Shape s;
  BRep_Builder B;
  BRepTools::Read(s, is, B);
  return s;
}

inline std::string list_json(const BRepCheck_ListOfStatus &l) {
  std::string j = "[";
  bool f = true;
  for (BRepCheck_ListOfStatus::Iterator it(l); it.More(); it.Next()) {
    if (!f) j += ",";
    j += std::to_string((int)it.Value());
    f = false;
  }
  return j + "]";
}

// The analyzer map is private: rebuild its key order (Put: pre-order over TopoDS_Iterator, IsEqual keys).
inline void put_keys(const TopoDS_Shape &s, std::vector<TopoDS_Shape> &keys) {
  for (const TopoDS_Shape &k : keys)
    if (k.IsEqual(s)) return;
  keys.push_back(s);
  for (TopoDS_Iterator it(s); it.More(); it.Next()) put_keys(it.Value(), keys);
}

struct Dev {
  int rep, kind;
  bool done;
  double dist;
};

// BRepCheck_Edge::Minimum's reference curve and BRepCheck_Edge::InContext(face)'s BRepLib_ValidateEdge runs,
// written again with the same calls (BRepCheck_Edge keeps them private).
inline std::vector<Dev> edge_devs(const TopoDS_Edge &E, const TopoDS_Face &F) {
  std::vector<Dev> out;
  occ::handle<BRep_TEdge> &TE = *((occ::handle<BRep_TEdge> *)&E.TShape());
  occ::handle<BRep_CurveRepresentation> myCref;
  for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itcr(TE->Curves()); itcr.More(); itcr.Next()) {
    const occ::handle<BRep_CurveRepresentation> &cr = itcr.Value();
    if (cr->IsCurve3D() && myCref.IsNull() && !cr->Curve3D().IsNull()) myCref = cr;
  }
  if (myCref.IsNull() && !TE->Degenerated()) {
    for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itcr(TE->Curves()); itcr.More(); itcr.Next())
      if (itcr.Value()->IsCurveOnSurface()) {
        myCref = itcr.Value();
        break;
      }
  }
  if (myCref.IsNull()) return out;
  occ::handle<Adaptor3d_Curve> myHCurve;
  const double eps = Precision::PConfusion();
  {
    occ::handle<BRep_GCurve> GCref(occ::down_cast<BRep_GCurve>(myCref));
    double First, Last;
    GCref->Range(First, Last);
    if (Last <= First) return out;
    if (myCref->IsCurve3D()) {
      TopLoc_Location L = E.Location() * myCref->Location();
      occ::handle<Geom_Curve> C3d = occ::down_cast<Geom_Curve>(myCref->Curve3D()->Transformed(L.Transformation()));
      bool IsPeriodic = C3d->IsPeriodic();
      double aPeriod = RealLast();
      if (IsPeriodic) aPeriod = C3d->Period();
      double f = C3d->FirstParameter(), l = C3d->LastParameter();
      if (C3d->DynamicType() == STANDARD_TYPE(Geom_TrimmedCurve)) {
        const occ::handle<Geom_Curve> &aC = occ::down_cast<Geom_TrimmedCurve>(C3d)->BasisCurve();
        f = aC->FirstParameter();
        l = aC->LastParameter();
        IsPeriodic = aC->IsPeriodic();
        if (IsPeriodic) aPeriod = aC->Period();
      }
      if (IsPeriodic && (Last - First > aPeriod + eps)) return out;
      if (!IsPeriodic && (First < f - eps || Last > l + eps)) return out;
      GeomAdaptor_Curve GAC3d(C3d, C3d->TransformedParameter(First, L.Transformation()),
                              C3d->TransformedParameter(Last, L.Transformation()));
      myHCurve = new GeomAdaptor_Curve(GAC3d);
    } else {
      occ::handle<Geom_Surface> Sref = myCref->Surface();
      Sref = occ::down_cast<Geom_Surface>(Sref->Transformed(myCref->Location().Transformation()));
      const occ::handle<Geom2d_Curve> &PCref = myCref->PCurve();
      bool IsPeriodic = PCref->IsPeriodic();
      double aPeriod = RealLast();
      if (IsPeriodic) aPeriod = PCref->Period();
      double f = PCref->FirstParameter(), l = PCref->LastParameter();
      if (PCref->DynamicType() == STANDARD_TYPE(Geom2d_TrimmedCurve)) {
        const occ::handle<Geom2d_Curve> &aC = occ::down_cast<Geom2d_TrimmedCurve>(PCref)->BasisCurve();
        f = aC->FirstParameter();
        l = aC->LastParameter();
        IsPeriodic = aC->IsPeriodic();
        if (IsPeriodic) aPeriod = aC->Period();
      }
      if (IsPeriodic && (Last - First > aPeriod + eps)) return out;
      if (!IsPeriodic && (First < f - eps || Last > l + eps)) return out;
      occ::handle<GeomAdaptor_Surface> GAHSref = new GeomAdaptor_Surface(Sref);
      occ::handle<Geom2dAdaptor_Curve> GHPCref = new Geom2dAdaptor_Curve(PCref, First, Last);
      Adaptor3d_CurveOnSurface ACSref(GHPCref, GAHSref);
      myHCurve = new Adaptor3d_CurveOnSurface(ACSref);
    }
  }
  bool SameParameter = TE->SameParameter();
  bool SameRange = TE->SameRange();
  if (!SameParameter || !SameRange) return out;
  double Tol = BRep_Tool::Tolerance(E);
  double First = myHCurve->FirstParameter();
  double Last = myHCurve->LastParameter();
  occ::handle<BRep_TFace> &TF = *((occ::handle<BRep_TFace> *)&F.TShape());
  const TopLoc_Location &Floc = F.Location();
  const TopLoc_Location &TFloc = TF->Location();
  const occ::handle<Geom_Surface> &Su = TF->Surface();
  TopLoc_Location L = (Floc * TFloc).Predivided(E.Location());
  bool pcurvefound = false;
  int rep = 0;
  for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itcr(TE->Curves()); itcr.More();
       itcr.Next(), ++rep) {
    const occ::handle<BRep_CurveRepresentation> &cr = itcr.Value();
    if (cr != myCref && cr->IsCurveOnSurface(Su, L)) {
      pcurvefound = true;
      occ::handle<BRep_GCurve> GC(occ::down_cast<BRep_GCurve>(cr));
      double f, l;
      GC->Range(f, l);
      const occ::handle<Geom2d_Curve> &pc = cr->PCurve();
      bool IsPeriodic = pc->IsPeriodic();
      double aPeriod = RealLast();
      if (IsPeriodic) aPeriod = pc->Period();
      double fp = pc->FirstParameter(), lp = pc->LastParameter();
      if (pc->DynamicType() == STANDARD_TYPE(Geom2d_TrimmedCurve)) {
        const occ::handle<Geom2d_Curve> aC = occ::down_cast<Geom2d_TrimmedCurve>(pc)->BasisCurve();
        fp = aC->FirstParameter();
        lp = aC->LastParameter();
        IsPeriodic = aC->IsPeriodic();
        if (IsPeriodic) aPeriod = aC->Period();
      }
      if (IsPeriodic && (l - f > aPeriod + eps)) return out;
      if (!IsPeriodic && (f < fp - eps || l > lp + eps)) return out;
      occ::handle<Geom_Surface> Sb =
          occ::down_cast<Geom_Surface>(Su->Transformed((Floc * TFloc).Transformation()));
      occ::handle<Geom2d_Curve> PC = cr->PCurve();
      occ::handle<GeomAdaptor_Surface> GAHS = new GeomAdaptor_Surface(Sb);
      occ::handle<Geom2dAdaptor_Curve> GHPC = new Geom2dAdaptor_Curve(PC, f, l);
      occ::handle<Adaptor3d_CurveOnSurface> ACS = new Adaptor3d_CurveOnSurface(GHPC, GAHS);
      {
        BRepLib_ValidateEdge v(myHCurve, ACS, SameParameter);
        v.SetExitIfToleranceExceeded(Tol);
        v.SetExactMethod(false);
        v.Process();
        out.push_back({rep, 0, v.IsDone(), v.GetMaxDistance()});
      }
      if (cr->IsCurveOnClosedSurface()) {
        GHPC->Load(cr->PCurve2(), f, l);
        ACS->Load(GHPC, GAHS);
        BRepLib_ValidateEdge v(myHCurve, ACS, SameParameter);
        v.SetExitIfToleranceExceeded(Tol);
        v.SetExactMethod(false);
        v.Process();
        out.push_back({rep, 1, v.IsDone(), v.GetMaxDistance()});
      }
    }
  }
  if (!pcurvefound) {
    occ::handle<Geom_Plane> P;
    if (Su->DynamicType() == STANDARD_TYPE(Geom_RectangularTrimmedSurface))
      P = occ::down_cast<Geom_Plane>(occ::down_cast<Geom_RectangularTrimmedSurface>(Su)->BasisSurface());
    else
      P = occ::down_cast<Geom_Plane>(Su);
    if (!P.IsNull()) {
      P = occ::down_cast<Geom_Plane>(P->Transformed((Floc * TFloc).Transformation()));
      occ::handle<GeomAdaptor_Surface> GAHS = new GeomAdaptor_Surface(P);
      occ::handle<GeomAdaptor_Curve> Gac = occ::down_cast<GeomAdaptor_Curve>(myHCurve);
      if (Gac.IsNull()) return out;  // undefined behaviour in OCCT: the Rust port refuses the shape
      occ::handle<Geom_Curve> C3d = Gac->Curve();
      occ::handle<Geom_Curve> ProjOnPlane =
          GeomProjLib::ProjectOnPlane(new Geom_TrimmedCurve(C3d, First, Last), P, P->Position().Direction(), true);
      occ::handle<GeomAdaptor_Curve> aHCurve = new GeomAdaptor_Curve(ProjOnPlane);
      ProjLib_ProjectedCurve proj(GAHS, aHCurve);
      occ::handle<Geom2d_Curve> PC = Geom2dAdaptor::MakeCurve(proj);
      occ::handle<Geom2dAdaptor_Curve> GHPC =
          new Geom2dAdaptor_Curve(PC, myHCurve->FirstParameter(), myHCurve->LastParameter());
      occ::handle<Adaptor3d_CurveOnSurface> ACS = new Adaptor3d_CurveOnSurface(GHPC, GAHS);
      BRepLib_ValidateEdge v(myHCurve, ACS, SameParameter);
      v.SetExitIfToleranceExceeded(Tol);
      v.SetExactMethod(false);
      v.Process();
      out.push_back({-1, 2, v.IsDone(), v.GetMaxDistance()});
    }
  }
  return out;
}

inline const char *exc_name(const Standard_Failure &e) { return e.ExceptionType(); }

/// One case: analyze OCCT's reading of the shape's .brep text.
inline std::string analyze_case(const std::string &name, const TopoDS_Shape &shape0) {
  std::string text = brep_text(shape0);
  TopoDS_Shape s = brep_read(text);
  std::string j = "{\"name\":" + jstr(name) + ",\"brep\":" + jstr(text);
  std::unique_ptr<BRepCheck_Analyzer> an;
  try {
    an.reset(new BRepCheck_Analyzer(s, true, false, false));
  } catch (Standard_Failure &e) {
    return j + ",\"throw\":" + jstr(exc_name(e)) + "}";
  }
  std::vector<TopoDS_Shape> keys;
  put_keys(s, keys);
  std::map<const TopoDS_TShape *, int> tsid;
  std::string jm = "[", jo = "[", jc = "[", jv = "[", jt = "[", jd = "[", jdt = "[";
  bool fd = true, fdt = true;
  auto same_index = [&](const TopoDS_Shape &c) {
    for (size_t i = 0; i < keys.size(); ++i)
      if (keys[i].IsSame(c)) return (int)i;
    return -1;
  };
  for (size_t i = 0; i < keys.size(); ++i) {
    const TopoDS_Shape &k = keys[i];
    const TopoDS_TShape *t = k.TShape().get();
    if (!tsid.count(t)) {
      int n = (int)tsid.size();
      tsid[t] = n;
    }
    std::string sep = i ? "," : "";
    jm += sep + "[" + std::to_string((int)k.ShapeType()) + "," + std::to_string((int)k.Orientation()) + "," +
          std::to_string(tsid[t]) + "]";
    occ::handle<BRepCheck_Result> r = an->Result(k);
    if (r.IsNull()) {
      jo += sep + "null";
      jc += sep + "[]";
      jt += sep + "null";
    } else {
      jo += sep + list_json(r->Status());
      std::vector<std::pair<int, std::string>> ctx;
      for (r->InitContextIterator(); r->MoreShapeInContext(); r->NextShapeInContext())
        ctx.push_back({same_index(r->ContextualShape()), list_json(r->StatusOnShape())});
      std::sort(ctx.begin(), ctx.end());
      std::string c = "[";
      for (size_t q = 0; q < ctx.size(); ++q)
        c += (q ? ",[" : "[") + std::to_string(ctx[q].first) + "," + ctx[q].second + "]";
      jc += sep + c + "]";
      std::string tol = "null";
      try {
        if (k.ShapeType() == TopAbs_VERTEX) tol = num(occ::down_cast<BRepCheck_Vertex>(r)->Tolerance());
        if (k.ShapeType() == TopAbs_EDGE) tol = num(occ::down_cast<BRepCheck_Edge>(r)->Tolerance());
      } catch (Standard_Failure &) {
        tol = "\"throw\"";
      }
      jt += sep + tol;
      if (k.ShapeType() == TopAbs_EDGE) {
        // Faces in map order (OCCT's context order is the hash order of TShape addresses, not reproducible).
        std::vector<std::pair<int, TopoDS_Shape>> faces;
        for (r->InitContextIterator(); r->MoreShapeInContext(); r->NextShapeInContext()) {
          const TopoDS_Shape &c = r->ContextualShape();
          if (c.ShapeType() == TopAbs_FACE) faces.push_back({same_index(c), c});
        }
        std::stable_sort(faces.begin(), faces.end(),
                         [](const std::pair<int, TopoDS_Shape> &a, const std::pair<int, TopoDS_Shape> &b) {
                           return a.first < b.first;
                         });
        for (const auto &fc : faces) {
          const TopoDS_Shape &c = fc.second;
          int fi = fc.first;
          try {
            for (const Dev &d : edge_devs(TopoDS::Edge(k), TopoDS::Face(c))) {
              jd += std::string(fd ? "" : ",") + "[" + std::to_string(i) + "," + std::to_string(fi) + "," +
                    std::to_string(d.rep) + "," + std::to_string(d.kind) + "," + (d.done ? "true" : "false") + "," +
                    num(d.dist) + "]";
              fd = false;
            }
          } catch (Standard_Failure &) {
            jdt += std::string(fdt ? "" : ",") + "[" + std::to_string(i) + "," + std::to_string(fi) + "]";
            fdt = false;
          }
        }
      }
    }
    // IsValid reads the first status of each own list it meets; all lists are non-empty here.
    bool v = false;
    try {
      v = an->IsValid(k);
      jv += sep + (v ? "true" : "false");
    } catch (Standard_Failure &) {
      jv += sep + "\"throw\"";
    }
  }
  j += ",\"map\":" + jm + "],\"own\":" + jo + "],\"ctx\":" + jc + "],\"valid\":" + jv + "],\"tol\":" + jt +
       "],\"dev\":" + jd + "],\"devthrow\":" + jdt + "]";
  return j + "}";
}
}  // namespace check
